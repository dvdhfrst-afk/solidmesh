#include "solidmesh/boolean.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>

#include "solidmesh/bvh.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/halfedge.hpp"
#include "solidmesh/intersect.hpp"
#include "solidmesh/predicates.hpp"
#include "solidmesh/triangulate.hpp"
#include "solidmesh/validate.hpp"

namespace solidmesh {

const char* boolean_op_name(BooleanOp op) {
    switch (op) {
        case BooleanOp::Union: return "union";
        case BooleanOp::Intersection: return "intersection";
        case BooleanOp::Difference: return "difference";
    }
    return "boolean";
}

bool parse_boolean_op(const std::string& name, BooleanOp* op) {
    std::string n;
    for (char c : name) n += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (n == "union") *op = BooleanOp::Union;
    else if (n == "intersection" || n == "intersect") *op = BooleanOp::Intersection;
    else if (n == "difference" || n == "subtract") *op = BooleanOp::Difference;
    else return false;
    return true;
}

namespace {

const char* kOperandName[2] = {"first operand", "second operand"};

std::string point_text(const Vec3& p) {
    char buf[128];
    std::snprintf(buf, sizeof buf, "(%.6g, %.6g, %.6g)", p.x, p.y, p.z);
    return buf;
}

// A cut point is where an edge of one operand passes through a face of the
// other. The key identifies it exactly, so every face that contains the point
// refers to the same vertex.
struct CutKey {
    int owner;  // operand that owns the edge
    int v0;     // edge end with the lower index
    int v1;
    int face;   // face of the other operand
    bool operator<(const CutKey& o) const {
        return std::tie(owner, v0, v1, face) < std::tie(o.owner, o.v0, o.v1, o.face);
    }
};

struct CutPoint {
    Vec3 pos;
    double t;  // parameter along the owning edge from v0 to v1
    CutKey key;
};

struct FaceCuts {
    std::vector<int> interior;                  // cut point ids inside this face
    std::vector<std::pair<int, int>> segments;  // cut segments, as global vertex ids
};

struct Operand {
    const TriMesh* mesh = nullptr;
    int offset = 0;  // global id of vertex 0
    std::map<std::pair<int, int>, std::vector<int>> edge_points;  // edge -> cut point ids
    std::map<int, FaceCuts> cuts;                                  // face -> cut data
};

struct Piece {
    std::array<int, 3> v;  // global vertex ids
    int parent;            // face of the operand it came from
};

int find_root(std::vector<int>& parent, int x) {
    while (parent[static_cast<size_t>(x)] != x) {
        parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(parent[static_cast<size_t>(x)])];
        x = parent[static_cast<size_t>(x)];
    }
    return x;
}

void unite(std::vector<int>& parent, int a, int b) {
    a = find_root(parent, a);
    b = find_root(parent, b);
    if (a != b) parent[static_cast<size_t>(std::max(a, b))] = std::min(a, b);
}

class Engine {
public:
    Engine(const TriMesh& a, const TriMesh& b) {
        side_[0].mesh = &a;
        side_[1].mesh = &b;
        side_[0].offset = 0;
        side_[1].offset = static_cast<int>(a.vertices.size());
        cut_base_ = static_cast<int>(a.vertices.size() + b.vertices.size());
    }

    TriMesh run(BooleanOp op, BooleanReport& rep) {
        intersect(rep);
        std::vector<Piece> pieces[2];
        std::vector<char> inside[2];
        for (int s = 0; s < 2; ++s) {
            pieces[s] = split(s, rep);
            inside[s] = classify(s, pieces[s], s == 0 ? &rep.regions_a : &rep.regions_b);
        }
        TriMesh out;
        out.vertices.reserve(static_cast<size_t>(cut_base_) + cuts_.size());
        for (int s = 0; s < 2; ++s)
            out.vertices.insert(out.vertices.end(), side_[s].mesh->vertices.begin(),
                                side_[s].mesh->vertices.end());
        for (const CutPoint& c : cuts_) out.vertices.push_back(c.pos);
        for (int s = 0; s < 2; ++s) {
            for (size_t i = 0; i < pieces[s].size(); ++i) {
                bool in = inside[s][i] != 0;
                bool keep;
                if (op == BooleanOp::Union) keep = !in;
                else if (op == BooleanOp::Intersection) keep = in;
                else keep = (s == 0) ? !in : in;
                if (!keep) continue;
                const auto& v = pieces[s][i].v;
                if (op == BooleanOp::Difference && s == 1) out.faces.push_back({v[0], v[2], v[1]});
                else out.faces.push_back({v[0], v[1], v[2]});
                ++(s == 0 ? rep.kept_faces_a : rep.kept_faces_b);
            }
        }
        out.remove_unused_vertices();
        if (!out.faces.empty()) {
            HalfEdgeMesh he(out);
            if (!he.is_closed() || !he.is_edge_manifold() || !he.is_consistently_oriented())
                throw Error(ErrorCode::Internal,
                            "the result is not a closed, consistently oriented surface (" +
                                std::to_string(he.boundary_edge_count()) + " open edges, " +
                                std::to_string(he.nonmanifold_edge_count()) + " non-manifold edges)");
        }
        return out;
    }

private:
    Vec3 position(int gid) const {
        int na = static_cast<int>(side_[0].mesh->vertices.size());
        if (gid < na) return side_[0].mesh->vertices[static_cast<size_t>(gid)];
        if (gid < cut_base_) return side_[1].mesh->vertices[static_cast<size_t>(gid - na)];
        return cuts_[static_cast<size_t>(gid - cut_base_)].pos;
    }

    [[noreturn]] void refuse(int fa, int fb) const {
        const TriMesh& a = *side_[0].mesh;
        const TriMesh& b = *side_[1].mesh;
        Vec3 where = (a.face_centroid(static_cast<size_t>(fa)) + b.face_centroid(static_cast<size_t>(fb))) * 0.5;
        throw Error(ErrorCode::Degenerate,
                    "the operands touch without crossing cleanly near " + point_text(where) +
                        " (face " + std::to_string(fa) + " of the first operand, face " +
                        std::to_string(fb) +
                        " of the second): shared or coplanar faces, touching edges, or a vertex "
                        "lying on the other surface. Booleans need operands in general position; "
                        "move or rotate one of them slightly and try again");
    }

    void intersect(BooleanReport& rep) {
        const TriMesh& a = *side_[0].mesh;
        const TriMesh& b = *side_[1].mesh;
        TriangleBvh bvh_a(a), bvh_b(b);
        std::vector<std::pair<int, int>> pairs;
        bvh_a.for_each_pair(bvh_b, [&](int fa, int fb) { pairs.push_back({fa, fb}); });
        std::sort(pairs.begin(), pairs.end());
        rep.candidate_pairs = pairs.size();
        for (const auto& pr : pairs) {
            int fa = pr.first, fb = pr.second;
            Triangle ta{a.corner(static_cast<size_t>(fa), 0), a.corner(static_cast<size_t>(fa), 1), a.corner(static_cast<size_t>(fa), 2)};
            Triangle tb{b.corner(static_cast<size_t>(fb), 0), b.corner(static_cast<size_t>(fb), 1), b.corner(static_cast<size_t>(fb), 2)};
            PairClassification pc = classify_triangle_pair(ta, tb);
            if (pc.kind == PairKind::Disjoint) continue;
            if (pc.kind == PairKind::Degenerate) refuse(fa, fb);
            ++rep.crossing_pairs;
            int ids[2];
            for (int k = 0; k < 2; ++k) {
                const EdgeCrossing& ec = pc.crossing[k];
                int owner = ec.owner;
                int own_face = owner == 0 ? fa : fb;
                int other_face = owner == 0 ? fb : fa;
                const TriMesh& mo = *side_[owner].mesh;
                const TriMesh& mt = *side_[1 - owner].mesh;
                const Tri& tf = mo.faces[static_cast<size_t>(own_face)];
                int l0 = tf[ec.edge], l1 = tf[(ec.edge + 1) % 3];
                CutKey key{owner, std::min(l0, l1), std::max(l0, l1), other_face};
                auto it = index_.find(key);
                if (it != index_.end()) {
                    ids[k] = it->second;
                    continue;
                }
                double t = 0.0;
                Vec3 p = segment_plane_point(mo.vertices[static_cast<size_t>(key.v0)],
                                             mo.vertices[static_cast<size_t>(key.v1)],
                                             mt.corner(static_cast<size_t>(other_face), 0),
                                             mt.corner(static_cast<size_t>(other_face), 1),
                                             mt.corner(static_cast<size_t>(other_face), 2), &t);
                int id = static_cast<int>(cuts_.size());
                cuts_.push_back({p, t, key});
                index_.emplace(key, id);
                side_[owner].edge_points[{key.v0, key.v1}].push_back(id);
                side_[1 - owner].cuts[other_face].interior.push_back(id);
                ids[k] = id;
            }
            if (ids[0] == ids[1]) refuse(fa, fb);
            std::pair<int, int> seg{cut_base_ + ids[0], cut_base_ + ids[1]};
            side_[0].cuts[fa].segments.push_back(seg);
            side_[1].cuts[fb].segments.push_back(seg);
        }
        rep.cut_points = cuts_.size();

        // The cut segments must form closed curves: every cut point ends exactly
        // two segments on each surface.
        std::vector<int> degree(cuts_.size(), 0);
        std::vector<int> parent(cuts_.size());
        std::iota(parent.begin(), parent.end(), 0);
        for (const auto& fc : side_[0].cuts)
            for (const auto& s : fc.second.segments) {
                ++degree[static_cast<size_t>(s.first - cut_base_)];
                ++degree[static_cast<size_t>(s.second - cut_base_)];
                unite(parent, s.first - cut_base_, s.second - cut_base_);
            }
        for (size_t i = 0; i < degree.size(); ++i)
            if (degree[i] != 2)
                throw Error(ErrorCode::Internal, "intersection curve is not closed near " +
                                                     point_text(cuts_[i].pos));
        size_t curves = 0;
        for (size_t i = 0; i < parent.size(); ++i)
            if (find_root(parent, static_cast<int>(i)) == static_cast<int>(i)) ++curves;
        rep.intersection_curves = curves;
    }

    std::vector<Piece> split(int s, BooleanReport& rep) {
        const Operand& o = side_[s];
        const TriMesh& m = *o.mesh;
        std::vector<Piece> pieces;
        pieces.reserve(m.faces.size() + 4 * cuts_.size());
        for (size_t f = 0; f < m.faces.size(); ++f) {
            const Tri& t = m.faces[f];
            bool touched = o.cuts.count(static_cast<int>(f)) > 0;
            for (int k = 0; k < 3 && !touched; ++k) {
                int a = t[k], b = t[(k + 1) % 3];
                touched = o.edge_points.count({std::min(a, b), std::max(a, b)}) > 0;
            }
            if (!touched) {
                pieces.push_back({{o.offset + t[0], o.offset + t[1], o.offset + t[2]}, static_cast<int>(f)});
                continue;
            }
            ++(s == 0 ? rep.cut_faces_a : rep.cut_faces_b);
            split_face(s, static_cast<int>(f), pieces);
        }
        return pieces;
    }

    void split_face(int s, int f, std::vector<Piece>& pieces) {
        const Operand& o = side_[s];
        const TriMesh& m = *o.mesh;
        const Tri& t = m.faces[static_cast<size_t>(f)];
        Vec3 p3[3] = {m.vertices[static_cast<size_t>(t[0])], m.vertices[static_cast<size_t>(t[1])],
                      m.vertices[static_cast<size_t>(t[2])]};
        int axis = projection_axis(p3[0], p3[1], p3[2]);
        if (axis < 0) throw Error(ErrorCode::Internal, "an operand face is degenerate");
        bool swap = orient2d(project_drop_axis(p3[0], axis), project_drop_axis(p3[1], axis),
                             project_drop_axis(p3[2], axis)) < 0.0;
        auto to2d = [&](const Vec3& p) {
            Vec2 q = project_drop_axis(p, axis);
            return swap ? Vec2{q.y, q.x} : q;
        };
        TriangleSplitter ts(to2d(p3[0]), to2d(p3[1]), to2d(p3[2]));
        std::vector<int> global{o.offset + t[0], o.offset + t[1], o.offset + t[2]};
        std::map<int, int> local;
        for (int k = 0; k < 3; ++k) local[global[static_cast<size_t>(k)]] = k;

        for (int k = 0; k < 3; ++k) {
            int a = t[k], b = t[(k + 1) % 3];
            auto it = o.edge_points.find({std::min(a, b), std::max(a, b)});
            if (it == o.edge_points.end()) continue;
            std::vector<int> ids = it->second;
            std::sort(ids.begin(), ids.end(), [&](int x, int y) {
                double tx = cuts_[static_cast<size_t>(x)].t, ty = cuts_[static_cast<size_t>(y)].t;
                if (tx != ty) return tx < ty;
                return x < y;
            });
            for (size_t i = 1; i < ids.size(); ++i)
                if (cuts_[static_cast<size_t>(ids[i])].t == cuts_[static_cast<size_t>(ids[i - 1])].t)
                    throw Error(ErrorCode::Degenerate,
                                "two cut points coincide on an edge of the " + std::string(kOperandName[s]) +
                                    " near " + point_text(cuts_[static_cast<size_t>(ids[i])].pos));
            if (a > b) std::reverse(ids.begin(), ids.end());
            for (int id : ids) {
                int l = ts.add_edge_point(k, to2d(cuts_[static_cast<size_t>(id)].pos));
                global.push_back(cut_base_ + id);
                local[cut_base_ + id] = l;
            }
        }
        auto cit = o.cuts.find(f);
        if (cit != o.cuts.end()) {
            for (int id : cit->second.interior) {
                int l = ts.add_interior_point(to2d(cuts_[static_cast<size_t>(id)].pos));
                global.push_back(cut_base_ + id);
                local[cut_base_ + id] = l;
            }
            for (const auto& seg : cit->second.segments) {
                auto i0 = local.find(seg.first), i1 = local.find(seg.second);
                if (i0 == local.end() || i1 == local.end())
                    throw Error(ErrorCode::Internal, "a cut segment refers to a point outside its face");
                ts.add_constraint(i0->second, i1->second);
            }
        }
        try {
            ts.run();
        } catch (const Error& e) {
            if (e.code() != ErrorCode::Degenerate) throw;
            throw Error(ErrorCode::Degenerate,
                        "cannot cut face " + std::to_string(f) + " of the " + kOperandName[s] +
                            " near " + point_text(m.face_centroid(static_cast<size_t>(f))) + ": " +
                            e.what() + ". The operands are nearly degenerate there; move or rotate "
                            "one of them slightly and try again");
        }
        for (const auto& tri : ts.triangles())
            pieces.push_back({{global[static_cast<size_t>(tri[0])], global[static_cast<size_t>(tri[1])],
                               global[static_cast<size_t>(tri[2])]},
                              f});
    }

    // Labels every piece of side s as inside (1) or outside (0) the other operand.
    std::vector<char> classify(int s, const std::vector<Piece>& pieces, size_t* region_count) {
        struct EdgeUse {
            int lo, hi, piece, forward;
        };
        std::vector<EdgeUse> uses;
        uses.reserve(pieces.size() * 3);
        for (size_t i = 0; i < pieces.size(); ++i) {
            const auto& v = pieces[i].v;
            for (int k = 0; k < 3; ++k) {
                int a = v[static_cast<size_t>(k)], b = v[static_cast<size_t>((k + 1) % 3)];
                uses.push_back({std::min(a, b), std::max(a, b), static_cast<int>(i), a < b ? 1 : 0});
            }
        }
        std::sort(uses.begin(), uses.end(), [](const EdgeUse& x, const EdgeUse& y) {
            return std::tie(x.lo, x.hi, x.piece) < std::tie(y.lo, y.hi, y.piece);
        });
        std::set<std::pair<int, int>> curve_edges;
        for (const auto& fc : side_[s].cuts)
            for (const auto& seg : fc.second.segments)
                curve_edges.insert({std::min(seg.first, seg.second), std::max(seg.first, seg.second)});

        std::vector<int> parent(pieces.size());
        std::iota(parent.begin(), parent.end(), 0);
        std::vector<std::pair<int, int>> across;  // piece pairs on two sides of a curve edge
        for (size_t i = 0; i < uses.size();) {
            size_t j = i;
            while (j < uses.size() && uses[j].lo == uses[i].lo && uses[j].hi == uses[i].hi) ++j;
            if (j - i != 2 || uses[i].forward == uses[i + 1].forward)
                throw Error(ErrorCode::Internal,
                            "the cut surface of the " + std::string(kOperandName[s]) +
                                " is not watertight near " +
                                point_text((position(uses[i].lo) + position(uses[i].hi)) * 0.5));
            if (curve_edges.count({uses[i].lo, uses[i].hi}))
                across.push_back({uses[i].piece, uses[i + 1].piece});
            else
                unite(parent, uses[i].piece, uses[i + 1].piece);
            i = j;
        }
        std::vector<int> region(pieces.size());
        std::vector<int> root_region(pieces.size(), -1);
        int regions = 0;
        for (size_t i = 0; i < pieces.size(); ++i) {
            int r = find_root(parent, static_cast<int>(i));
            if (root_region[static_cast<size_t>(r)] < 0) root_region[static_cast<size_t>(r)] = regions++;
            region[i] = root_region[static_cast<size_t>(r)];
        }
        *region_count = static_cast<size_t>(regions);

        // Sample each region at the centroids of its largest pieces.
        std::vector<std::vector<int>> members(static_cast<size_t>(regions));
        for (size_t i = 0; i < pieces.size(); ++i) members[static_cast<size_t>(region[i])].push_back(static_cast<int>(i));
        const TriMesh& other = *side_[1 - s].mesh;
        std::vector<int> label(static_cast<size_t>(regions), -1);
        for (int r = 0; r < regions; ++r) {
            std::vector<std::pair<double, int>> by_area;
            for (int i : members[static_cast<size_t>(r)]) {
                const auto& v = pieces[static_cast<size_t>(i)].v;
                by_area.push_back({-triangle_area(position(v[0]), position(v[1]), position(v[2])), i});
            }
            std::sort(by_area.begin(), by_area.end());
            for (size_t k = 0; k < by_area.size() && k < 8 && label[static_cast<size_t>(r)] < 0; ++k) {
                const auto& v = pieces[static_cast<size_t>(by_area[k].second)].v;
                Vec3 c = (position(v[0]) + position(v[1]) + position(v[2])) / 3.0;
                double w;
                try {
                    w = winding_number(other, c);
                } catch (const Error&) {
                    continue;
                }
                if (w > 0.75 && w < 1.25) label[static_cast<size_t>(r)] = 1;
                else if (w > -0.25 && w < 0.25) label[static_cast<size_t>(r)] = 0;
            }
        }
        // Regions on two sides of an intersection curve are on opposite sides
        // of the other surface. Fill in any region the samples left open.
        bool changed = true;
        while (changed) {
            changed = false;
            for (const auto& pr : across) {
                int r1 = region[static_cast<size_t>(pr.first)], r2 = region[static_cast<size_t>(pr.second)];
                int& l1 = label[static_cast<size_t>(r1)];
                int& l2 = label[static_cast<size_t>(r2)];
                if (l1 >= 0 && l2 < 0) {
                    l2 = 1 - l1;
                    changed = true;
                } else if (l2 >= 0 && l1 < 0) {
                    l1 = 1 - l2;
                    changed = true;
                }
            }
        }
        for (int r = 0; r < regions; ++r)
            if (label[static_cast<size_t>(r)] < 0)
                throw Error(ErrorCode::Degenerate,
                            "cannot tell whether part of the " + std::string(kOperandName[s]) +
                                " is inside the other operand; the surfaces are too close");
        for (const auto& pr : across)
            if (label[static_cast<size_t>(region[static_cast<size_t>(pr.first)])] ==
                label[static_cast<size_t>(region[static_cast<size_t>(pr.second)])])
                throw Error(ErrorCode::Internal,
                            "inside and outside labels of the " + std::string(kOperandName[s]) +
                                " disagree across an intersection curve");
        std::vector<char> inside(pieces.size());
        for (size_t i = 0; i < pieces.size(); ++i)
            inside[i] = static_cast<char>(label[static_cast<size_t>(region[i])]);
        return inside;
    }

    Operand side_[2];
    int cut_base_ = 0;
    std::vector<CutPoint> cuts_;
    std::map<CutKey, int> index_;
};

}  // namespace

TriMesh mesh_boolean(const TriMesh& a, const TriMesh& b, BooleanOp op, BooleanReport* report) {
    require_solid(a, "the first operand");
    require_solid(b, "the second operand");
    BooleanReport rep;
    Engine engine(a, b);
    TriMesh out = engine.run(op, rep);
    if (report) *report = rep;
    return out;
}

}  // namespace solidmesh
