#include "solidmesh/halfedge.hpp"

#include <algorithm>
#include <numeric>
#include <tuple>

namespace solidmesh {

namespace {

int find_root(std::vector<int>& parent, int x) {
    while (parent[static_cast<size_t>(x)] != x) {
        int p = parent[static_cast<size_t>(x)];
        parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(p)];
        x = p;
    }
    return x;
}

void unite(std::vector<int>& parent, int a, int b) {
    a = find_root(parent, a);
    b = find_root(parent, b);
    if (a == b) return;
    if (a < b) parent[static_cast<size_t>(b)] = a;
    else parent[static_cast<size_t>(a)] = b;
}

}  // namespace

HalfEdgeMesh::HalfEdgeMesh(const TriMesh& mesh) {
    vertex_count_ = static_cast<int>(mesh.vertices.size());
    face_count_ = static_cast<int>(mesh.faces.size());
    he_.resize(mesh.faces.size() * 3);
    skipped_.assign(mesh.faces.size(), 0);
    vertex_faces_.assign(mesh.vertices.size(), 0);

    for (int f = 0; f < face_count_; ++f) {
        const Tri& t = mesh.faces[static_cast<size_t>(f)];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) skipped_[static_cast<size_t>(f)] = 1;
        for (int k = 0; k < 3; ++k) {
            HalfEdge& h = he_[static_cast<size_t>(3 * f + k)];
            h.to = t[(k + 1) % 3];
            h.next = 3 * f + (k + 1) % 3;
            h.prev = 3 * f + (k + 2) % 3;
            h.face = f;
        }
        if (!skipped_[static_cast<size_t>(f)])
            for (int v : t) ++vertex_faces_[static_cast<size_t>(v)];
    }

    // Group half-edges by undirected edge.
    struct Key {
        int lo, hi, h;
    };
    std::vector<Key> keys;
    keys.reserve(he_.size());
    for (int h = 0; h < halfedge_count(); ++h) {
        if (skipped_[static_cast<size_t>(he_[static_cast<size_t>(h)].face)]) continue;
        int a = from(h), b = to(h);
        keys.push_back({std::min(a, b), std::max(a, b), h});
    }
    std::sort(keys.begin(), keys.end(), [](const Key& x, const Key& y) {
        return std::tie(x.lo, x.hi, x.h) < std::tie(y.lo, y.hi, y.h);
    });

    edge_he_.reserve(keys.size());
    size_t i = 0;
    while (i < keys.size()) {
        size_t j = i;
        while (j < keys.size() && keys[j].lo == keys[i].lo && keys[j].hi == keys[i].hi) ++j;
        Edge e;
        e.v0 = keys[i].lo;
        e.v1 = keys[i].hi;
        e.first = static_cast<int>(edge_he_.size());
        e.count = static_cast<int>(j - i);
        int edge_index = static_cast<int>(edges_.size());
        for (size_t k = i; k < j; ++k) {
            edge_he_.push_back(keys[k].h);
            he_[static_cast<size_t>(keys[k].h)].edge = edge_index;
        }
        if (e.count == 1) {
            e.kind = EdgeKind::Boundary;
            ++boundary_edges_;
        } else if (e.count == 2) {
            int h0 = keys[i].h, h1 = keys[i + 1].h;
            if (from(h0) == to(h1) && to(h0) == from(h1)) {
                e.kind = EdgeKind::Interior;
                he_[static_cast<size_t>(h0)].twin = h1;
                he_[static_cast<size_t>(h1)].twin = h0;
            } else {
                e.kind = EdgeKind::Inconsistent;
                ++inconsistent_edges_;
            }
        } else {
            e.kind = EdgeKind::NonManifold;
            ++nonmanifold_edges_;
        }
        edges_.push_back(e);
        i = j;
    }

    // Pick an outgoing half-edge per vertex, preferring one without a twin so
    // that rotation from it covers a boundary fan completely.
    vertex_he_.assign(mesh.vertices.size(), kNone);
    for (int h = 0; h < halfedge_count(); ++h) {
        if (skipped_[static_cast<size_t>(he_[static_cast<size_t>(h)].face)]) continue;
        int v = from(h);
        int& slot = vertex_he_[static_cast<size_t>(v)];
        if (slot == kNone || (he_[static_cast<size_t>(h)].twin == kNone &&
                              he_[static_cast<size_t>(slot)].twin != kNone))
            slot = h;
    }

    for (int v = 0; v < vertex_count_; ++v) {
        int start = vertex_he_[static_cast<size_t>(v)];
        if (start == kNone) {
            ++isolated_vertices_;
            continue;
        }
        int fan = 0;
        int h = start;
        do {
            ++fan;
            h = rotate(h);
        } while (h != kNone && h != start && fan <= vertex_faces_[static_cast<size_t>(v)]);
        if (fan != vertex_faces_[static_cast<size_t>(v)]) nonmanifold_vertices_.push_back(v);
    }
}

int HalfEdgeMesh::rotate(int h) const {
    int t = twin(prev(h));
    return t;
}

int HalfEdgeMesh::euler_characteristic() const {
    int faces = 0;
    for (char s : skipped_)
        if (!s) ++faces;
    return referenced_vertex_count() - edge_count() + faces;
}

std::vector<int> HalfEdgeMesh::vertex_neighbors(int v) const {
    std::vector<int> out;
    int start = vertex_halfedge(v);
    if (start == kNone) return out;
    int h = start;
    int guard = 0;
    while (true) {
        out.push_back(to(h));
        int r = rotate(h);
        if (r == kNone) {
            out.push_back(from(prev(h)));
            break;
        }
        if (r == start || ++guard > vertex_face_count(v)) break;
        h = r;
    }
    return out;
}

std::vector<int> HalfEdgeMesh::vertex_faces(int v) const {
    std::vector<int> out;
    int start = vertex_halfedge(v);
    if (start == kNone) return out;
    int h = start;
    int guard = 0;
    while (h != kNone) {
        out.push_back(halfedge(h).face);
        h = rotate(h);
        if (h == start || ++guard >= vertex_face_count(v)) break;
    }
    return out;
}

std::vector<std::vector<int>> HalfEdgeMesh::boundary_loops() const {
    std::vector<std::vector<int>> loops;
    std::vector<char> visited(he_.size(), 0);
    for (const Edge& e : edges_) {
        if (e.kind != EdgeKind::Boundary) continue;
        int start = edge_he_[static_cast<size_t>(e.first)];
        if (visited[static_cast<size_t>(start)]) continue;
        std::vector<int> loop;
        int h = start;
        bool ok = true;
        int guard = 0;
        do {
            visited[static_cast<size_t>(h)] = 1;
            loop.push_back(from(h));
            int g = next(h);
            int spin = 0;
            while (twin(g) != kNone) {
                g = next(twin(g));
                if (++spin > face_count_) break;
            }
            const Edge& ge = edges_[static_cast<size_t>(halfedge(g).edge)];
            if (ge.kind != EdgeKind::Boundary || spin > face_count_) {
                ok = false;
                break;
            }
            h = g;
            if (++guard > halfedge_count()) {
                ok = false;
                break;
            }
        } while (h != start && !visited[static_cast<size_t>(h)]);
        if (ok && h == start) loops.push_back(loop);
        else if (!loop.empty()) loops.push_back(loop);  // open chain through a non-manifold spot
    }
    return loops;
}

int HalfEdgeMesh::connected_components(std::vector<int>* face_group) const {
    std::vector<int> parent(static_cast<size_t>(face_count_));
    std::iota(parent.begin(), parent.end(), 0);
    for (const Edge& e : edges_) {
        int f0 = halfedge(edge_he_[static_cast<size_t>(e.first)]).face;
        for (int k = 1; k < e.count; ++k)
            unite(parent, f0, halfedge(edge_he_[static_cast<size_t>(e.first + k)]).face);
    }
    std::vector<int> label(static_cast<size_t>(face_count_), kNone);
    std::vector<int> root_label(static_cast<size_t>(face_count_), kNone);
    int groups = 0;
    for (int f = 0; f < face_count_; ++f) {
        if (skipped_[static_cast<size_t>(f)]) continue;
        int r = find_root(parent, f);
        if (root_label[static_cast<size_t>(r)] == kNone) root_label[static_cast<size_t>(r)] = groups++;
        label[static_cast<size_t>(f)] = root_label[static_cast<size_t>(r)];
    }
    if (face_group) *face_group = std::move(label);
    return groups;
}

}  // namespace solidmesh
