#include "solidmesh/validate.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>

#include "solidmesh/bvh.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/halfedge.hpp"
#include "solidmesh/intersect.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/predicates.hpp"

namespace solidmesh {

const char* issue_kind_name(IssueKind kind) {
    switch (kind) {
        case IssueKind::IndexOutOfRange: return "index out of range";
        case IssueKind::RepeatedIndex: return "face repeating a vertex";
        case IssueKind::ZeroArea: return "zero-area face";
        case IssueKind::DuplicateFace: return "duplicate face";
        case IssueKind::DuplicateVertex: return "duplicate vertex";
        case IssueKind::IsolatedVertex: return "unused vertex";
        case IssueKind::BoundaryEdge: return "boundary edge";
        case IssueKind::NonManifoldEdge: return "non-manifold edge";
        case IssueKind::InconsistentOrientation: return "inconsistently oriented edge";
        case IssueKind::NonManifoldVertex: return "non-manifold vertex";
        case IssueKind::SelfIntersection: return "self-intersecting face pair";
        case IssueKind::InsideOut: return "inside-out shell";
    }
    return "issue";
}

std::string issue_count_text(IssueKind kind, size_t n) {
    std::string name = issue_kind_name(kind);
    if (n != 1) {
        const std::string vertex = "vertex";
        if (name.size() >= vertex.size() && name.compare(name.size() - vertex.size(), vertex.size(), vertex) == 0)
            name = name.substr(0, name.size() - vertex.size()) + "vertices";
        else
            name += 's';
    }
    return std::to_string(n) + " " + name;
}

bool issue_is_fatal(IssueKind kind) {
    return kind != IssueKind::DuplicateVertex && kind != IssueKind::IsolatedVertex;
}

bool ValidationReport::is_solid() const {
    if (faces == 0 || !closed || !manifold || !oriented) return false;
    for (int k = 0; k < kIssueKindCount; ++k)
        if (issue_is_fatal(static_cast<IssueKind>(k)) && counts[static_cast<size_t>(k)] > 0)
            return false;
    return true;
}

std::string ValidationReport::summary() const {
    std::string out;
    if (faces == 0) out = "no faces";
    for (int k = 0; k < kIssueKindCount; ++k) {
        IssueKind kind = static_cast<IssueKind>(k);
        size_t n = counts[static_cast<size_t>(k)];
        if (n == 0 || !issue_is_fatal(kind)) continue;
        if (!out.empty()) out += ", ";
        out += issue_count_text(kind, n);
    }
    if (out.empty()) out = "no problems";
    return out;
}

namespace {

struct Collector {
    ValidationReport& report;
    size_t max_examples;
    std::array<size_t, kIssueKindCount> shown{};

    void add(IssueKind kind, std::vector<int> elements, const Vec3& where) {
        size_t k = static_cast<size_t>(kind);
        ++report.counts[k];
        if (shown[k] < max_examples) {
            ++shown[k];
            report.examples.push_back(Issue{kind, std::move(elements), where});
        }
    }
};

Vec3 normalized_zero(const Vec3& v) {
    // Treat -0.0 and 0.0 as the same position.
    return {v.x == 0.0 ? 0.0 : v.x, v.y == 0.0 ? 0.0 : v.y, v.z == 0.0 ? 0.0 : v.z};
}

int shared_vertices(const Tri& a, const Tri& b, int* shared_a, int* shared_b) {
    int n = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (a[i] == b[j]) {
                if (n < 3) {
                    shared_a[n] = i;
                    shared_b[n] = j;
                }
                ++n;
            }
    return n;
}

// Do two faces of one mesh intersect anywhere other than the vertices and
// edge they legitimately share?
bool faces_overlap(const TriMesh& mesh, size_t f, size_t g) {
    const Tri& a = mesh.faces[f];
    const Tri& b = mesh.faces[g];
    int sa[3], sb[3];
    int shared = shared_vertices(a, b, sa, sb);
    Triangle t1{mesh.corner(f, 0), mesh.corner(f, 1), mesh.corner(f, 2)};
    Triangle t2{mesh.corner(g, 0), mesh.corner(g, 1), mesh.corner(g, 2)};
    if (shared == 0) return triangles_intersect(t1, t2);
    if (shared == 1) {
        // The edges opposite the shared corner must stay clear of the other face.
        int i = sa[0], j = sb[0];
        const Vec3& p = t1[(i + 1) % 3];
        const Vec3& q = t1[(i + 2) % 3];
        const Vec3& r = t2[(j + 1) % 3];
        const Vec3& s = t2[(j + 2) % 3];
        return segment_intersects_triangle(p, q, t2[0], t2[1], t2[2]) ||
               segment_intersects_triangle(r, s, t1[0], t1[1], t1[2]);
    }
    if (shared == 2) {
        // Neighbors across an edge overlap only when folded flat onto each other.
        int oa = 3 - sa[0] - sa[1];
        int ob = 3 - sb[0] - sb[1];
        const Vec3& u = t1[sa[0]];
        const Vec3& v = t1[sa[1]];
        const Vec3& pa = t1[oa];
        const Vec3& pb = t2[ob];
        if (orient3d(u, v, pa, pb) != 0.0) return false;
        int axis = projection_axis(u, v, pa);
        if (axis < 0) return false;
        Vec2 U = project_drop_axis(u, axis), V = project_drop_axis(v, axis);
        int s1 = orient2d_sign(U, V, project_drop_axis(pa, axis));
        int s2 = orient2d_sign(U, V, project_drop_axis(pb, axis));
        return s1 == s2;
    }
    return false;  // same three vertices: reported as a duplicate face
}

}  // namespace

ValidationReport validate_mesh(const TriMesh& mesh, const ValidationOptions& options) {
    ValidationReport report;
    report.vertices = mesh.vertices.size();
    report.faces = mesh.faces.size();
    Collector col{report, options.max_examples_per_kind, {}};
    const int nv = static_cast<int>(mesh.vertices.size());

    bool indices_ok = true;
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        for (int v : mesh.faces[f]) {
            if (v < 0 || v >= nv) {
                col.add(IssueKind::IndexOutOfRange, {static_cast<int>(f)}, Vec3{});
                indices_ok = false;
                break;
            }
        }
    }
    if (!indices_ok) return report;

    // Per-face problems.
    std::vector<char> bad_face(mesh.faces.size(), 0);
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        const Tri& t = mesh.faces[f];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
            col.add(IssueKind::RepeatedIndex, {static_cast<int>(f)}, mesh.face_centroid(f));
            bad_face[f] = 1;
        } else if (collinear3d(mesh.corner(f, 0), mesh.corner(f, 1), mesh.corner(f, 2))) {
            col.add(IssueKind::ZeroArea, {static_cast<int>(f)}, mesh.face_centroid(f));
            bad_face[f] = 1;
        }
    }

    // Duplicate faces (same vertex set in any order or orientation).
    {
        std::vector<std::pair<Tri, int>> keyed;
        keyed.reserve(mesh.faces.size());
        for (size_t f = 0; f < mesh.faces.size(); ++f) {
            Tri k = mesh.faces[f];
            std::sort(k.begin(), k.end());
            keyed.push_back({k, static_cast<int>(f)});
        }
        std::sort(keyed.begin(), keyed.end());
        for (size_t i = 1; i < keyed.size(); ++i)
            if (keyed[i].first == keyed[i - 1].first)
                col.add(IssueKind::DuplicateFace, {keyed[i - 1].second, keyed[i].second},
                        mesh.face_centroid(static_cast<size_t>(keyed[i].second)));
    }

    // Distinct vertices at exactly the same position.
    {
        std::vector<int> order(mesh.vertices.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            Vec3 pa = normalized_zero(mesh.vertices[static_cast<size_t>(a)]);
            Vec3 pb = normalized_zero(mesh.vertices[static_cast<size_t>(b)]);
            if (pa != pb) return lex_less(pa, pb);
            return a < b;
        });
        for (size_t i = 1; i < order.size(); ++i) {
            const Vec3& p = mesh.vertices[static_cast<size_t>(order[i])];
            if (normalized_zero(p) == normalized_zero(mesh.vertices[static_cast<size_t>(order[i - 1])]))
                col.add(IssueKind::DuplicateVertex, {order[i - 1], order[i]}, p);
        }
    }

    HalfEdgeMesh he(mesh);
    for (int v = 0; v < nv; ++v)
        if (he.vertex_halfedge(v) == HalfEdgeMesh::kNone)
            col.add(IssueKind::IsolatedVertex, {v}, mesh.vertices[static_cast<size_t>(v)]);
    for (const HalfEdgeMesh::Edge& e : he.edges()) {
        Vec3 mid = (mesh.vertices[static_cast<size_t>(e.v0)] + mesh.vertices[static_cast<size_t>(e.v1)]) * 0.5;
        switch (e.kind) {
            case HalfEdgeMesh::EdgeKind::Boundary:
                col.add(IssueKind::BoundaryEdge, {e.v0, e.v1}, mid);
                break;
            case HalfEdgeMesh::EdgeKind::NonManifold:
                col.add(IssueKind::NonManifoldEdge, {e.v0, e.v1}, mid);
                break;
            case HalfEdgeMesh::EdgeKind::Inconsistent:
                col.add(IssueKind::InconsistentOrientation, {e.v0, e.v1}, mid);
                break;
            case HalfEdgeMesh::EdgeKind::Interior:
                break;
        }
    }
    // A vertex only counts as non-manifold when its edges are fine; otherwise
    // the broken edges already explain the broken fan.
    if (he.is_edge_manifold() && he.is_consistently_oriented()) {
        for (int v : he.nonmanifold_vertices())
            col.add(IssueKind::NonManifoldVertex, {v}, mesh.vertices[static_cast<size_t>(v)]);
    }

    report.edges = static_cast<size_t>(he.edge_count());
    report.closed = !mesh.faces.empty() && he.is_closed();
    report.manifold = he.is_edge_manifold() && report.count(IssueKind::NonManifoldVertex) == 0;
    report.oriented = he.is_consistently_oriented();
    report.euler = he.euler_characteristic();
    std::vector<int> shell_of;
    report.shells = he.connected_components(&shell_of);
    if (!he.is_closed()) report.boundary_loops = static_cast<int>(he.boundary_loops().size());
    report.volume = signed_volume(mesh);
    if (report.closed && report.manifold && report.oriented && (2 * report.shells - report.euler) % 2 == 0)
        report.genus = (2 * report.shells - report.euler) / 2;

    // Inside-out shells: a shell with negative volume is fine when it is a
    // cavity inside another shell, and wrong when it stands alone.
    if (report.closed && report.oriented && report.shells > 0) {
        std::vector<TriMesh> shells(static_cast<size_t>(report.shells));
        for (auto& s : shells) s.vertices = mesh.vertices;
        for (size_t f = 0; f < mesh.faces.size(); ++f)
            if (shell_of[f] >= 0) shells[static_cast<size_t>(shell_of[f])].faces.push_back(mesh.faces[f]);
        for (size_t s = 0; s < shells.size(); ++s) {
            if (signed_volume(shells[s]) >= 0.0) continue;
            const Vec3& probe = shells[s].corner(0, 0);
            double w = 0.0;
            bool enclosed = false;
            try {
                for (size_t o = 0; o < shells.size(); ++o)
                    if (o != s) w += winding_number(shells[o], probe);
                enclosed = w > 0.5;
            } catch (const Error&) {
                enclosed = false;
            }
            if (!enclosed) {
                int first_face = -1;
                for (size_t f = 0; f < mesh.faces.size() && first_face < 0; ++f)
                    if (shell_of[f] == static_cast<int>(s)) first_face = static_cast<int>(f);
                col.add(IssueKind::InsideOut, {first_face}, probe);
            }
        }
    }

    if (options.check_self_intersections && !mesh.faces.empty()) {
        report.self_intersections_checked = true;
        TriangleBvh bvh(mesh);
        std::vector<std::pair<int, int>> pairs;
        bvh.for_each_self_pair([&](int f, int g) { pairs.push_back({std::min(f, g), std::max(f, g)}); });
        std::sort(pairs.begin(), pairs.end());
        for (const auto& pr : pairs) {
            size_t f = static_cast<size_t>(pr.first), g = static_cast<size_t>(pr.second);
            if (bad_face[f] || bad_face[g]) continue;
            if (faces_overlap(mesh, f, g))
                col.add(IssueKind::SelfIntersection, {pr.first, pr.second},
                        (mesh.face_centroid(f) + mesh.face_centroid(g)) * 0.5);
        }
    }

    std::stable_sort(report.examples.begin(), report.examples.end(),
                     [](const Issue& a, const Issue& b) { return static_cast<int>(a.kind) < static_cast<int>(b.kind); });
    return report;
}

void require_solid(const TriMesh& mesh, const std::string& role) {
    ValidationReport r = validate_mesh(mesh);
    if (!r.is_solid())
        throw Error(ErrorCode::InvalidMesh,
                    role + " is not a closed, consistently oriented solid (" + r.summary() + ")");
}

}  // namespace solidmesh
