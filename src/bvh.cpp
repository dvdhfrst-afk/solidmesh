#include "solidmesh/bvh.hpp"

#include <algorithm>
#include <numeric>

#include "solidmesh/geometry.hpp"

namespace solidmesh {

TriangleBvh::TriangleBvh(const TriMesh& mesh, int max_leaf_size) {
    size_t n = mesh.faces.size();
    if (n == 0) return;
    if (max_leaf_size < 1) max_leaf_size = 1;
    faces_.resize(n);
    std::iota(faces_.begin(), faces_.end(), 0);
    std::vector<Vec3> centroids(n);
    for (size_t f = 0; f < n; ++f) centroids[f] = mesh.face_centroid(f);
    nodes_.reserve(2 * n / static_cast<size_t>(max_leaf_size) + 2);
    build(0, static_cast<int>(n), max_leaf_size, centroids);
    tri_.resize(3 * n);
    boxes_.resize(n);
    for (size_t s = 0; s < n; ++s) {
        size_t f = static_cast<size_t>(faces_[s]);
        for (int k = 0; k < 3; ++k) tri_[3 * s + static_cast<size_t>(k)] = mesh.corner(f, k);
        boxes_[s] = Aabb::of_triangle(tri_[3 * s], tri_[3 * s + 1], tri_[3 * s + 2]);
    }
    // Fill node boxes bottom-up (children always have larger indices).
    for (size_t i = nodes_.size(); i-- > 0;) {
        Node& node = nodes_[i];
        node.box = Aabb{};
        if (node.leaf()) {
            for (int s = node.first; s < node.first + node.count; ++s)
                node.box.expand(boxes_[static_cast<size_t>(s)]);
        } else {
            node.box.expand(nodes_[static_cast<size_t>(node.left)].box);
            node.box.expand(nodes_[static_cast<size_t>(node.right)].box);
        }
    }
}

int TriangleBvh::build(int first, int count, int max_leaf, std::vector<Vec3>& centroids) {
    int index = static_cast<int>(nodes_.size());
    nodes_.push_back(Node{});
    Aabb cbox;
    for (int s = first; s < first + count; ++s)
        cbox.expand(centroids[static_cast<size_t>(faces_[static_cast<size_t>(s)])]);
    Vec3 extent = cbox.size();
    int axis = max_abs_axis(extent);
    if (count <= max_leaf || extent[axis] == 0.0) {
        nodes_[static_cast<size_t>(index)].first = first;
        nodes_[static_cast<size_t>(index)].count = count;
        return index;
    }
    int mid = first + count / 2;
    auto begin = faces_.begin() + first;
    std::nth_element(begin, faces_.begin() + mid, begin + count, [&](int a, int b) {
        double ca = centroids[static_cast<size_t>(a)][axis];
        double cb = centroids[static_cast<size_t>(b)][axis];
        if (ca != cb) return ca < cb;
        return a < b;
    });
    int left = build(first, mid - first, max_leaf, centroids);
    int right = build(mid, first + count - mid, max_leaf, centroids);
    nodes_[static_cast<size_t>(index)].left = left;
    nodes_[static_cast<size_t>(index)].right = right;
    return index;
}

int TriangleBvh::depth() const {
    if (nodes_.empty()) return 0;
    int best = 0;
    std::vector<std::pair<int, int>> stack{{0, 1}};
    while (!stack.empty()) {
        auto [n, d] = stack.back();
        stack.pop_back();
        best = std::max(best, d);
        const Node& node = nodes_[static_cast<size_t>(n)];
        if (!node.leaf()) {
            stack.push_back({node.left, d + 1});
            stack.push_back({node.right, d + 1});
        }
    }
    return best;
}

namespace {

// Ray-box slab test; returns the entry parameter or +inf when missed.
double ray_box(const Aabb& box, const Vec3& o, const Vec3& inv, double t_min, double t_max) {
    double t0 = t_min, t1 = t_max;
    for (int i = 0; i < 3; ++i) {
        double a = (box.lo[i] - o[i]) * inv[i];
        double b = (box.hi[i] - o[i]) * inv[i];
        if (a > b) std::swap(a, b);
        // NaN from 0 * inf (ray in the slab plane) must not reject the box.
        if (a == a) t0 = std::max(t0, a);
        if (b == b) t1 = std::min(t1, b);
        if (t0 > t1) return std::numeric_limits<double>::infinity();
    }
    return t0;
}

}  // namespace

bool TriangleBvh::raycast(const Vec3& origin, const Vec3& dir, double t_min, double t_max,
                          RayHit* hit) const {
    if (nodes_.empty()) return false;
    Vec3 inv{1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z};
    double best = t_max;
    RayHit found;
    bool any = false;
    std::vector<int> stack{0};
    while (!stack.empty()) {
        int n = stack.back();
        stack.pop_back();
        const Node& node = nodes_[static_cast<size_t>(n)];
        if (ray_box(node.box, origin, inv, t_min, best) == std::numeric_limits<double>::infinity())
            continue;
        if (node.leaf()) {
            for (int s = node.first; s < node.first + node.count; ++s) {
                double t, u, v;
                if (ray_triangle(origin, dir, corner(s, 0), corner(s, 1), corner(s, 2), t_min, &t,
                                 &u, &v) &&
                    t <= best) {
                    best = t;
                    found.face = faces_[static_cast<size_t>(s)];
                    found.t = t;
                    found.u = u;
                    found.v = v;
                    any = true;
                }
            }
        } else {
            stack.push_back(node.left);
            stack.push_back(node.right);
        }
    }
    if (any && hit) *hit = found;
    return any;
}

int TriangleBvh::count_hits(const Vec3& origin, const Vec3& dir, double t_min) const {
    if (nodes_.empty()) return 0;
    Vec3 inv{1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z};
    const double inf = std::numeric_limits<double>::infinity();
    int hits = 0;
    std::vector<int> stack{0};
    while (!stack.empty()) {
        int n = stack.back();
        stack.pop_back();
        const Node& node = nodes_[static_cast<size_t>(n)];
        if (ray_box(node.box, origin, inv, t_min, inf) == inf) continue;
        if (node.leaf()) {
            for (int s = node.first; s < node.first + node.count; ++s)
                if (ray_triangle(origin, dir, corner(s, 0), corner(s, 1), corner(s, 2), t_min,
                                 nullptr, nullptr, nullptr))
                    ++hits;
        } else {
            stack.push_back(node.left);
            stack.push_back(node.right);
        }
    }
    return hits;
}

TriangleBvh::Nearest TriangleBvh::closest_point(const Vec3& p) const {
    Nearest best;
    if (nodes_.empty()) return best;
    std::vector<std::pair<double, int>> stack{{nodes_[0].box.distance2(p), 0}};
    while (!stack.empty()) {
        auto [d2, n] = stack.back();
        stack.pop_back();
        if (d2 >= best.distance2) continue;
        const Node& node = nodes_[static_cast<size_t>(n)];
        if (node.leaf()) {
            for (int s = node.first; s < node.first + node.count; ++s) {
                if (boxes_[static_cast<size_t>(s)].distance2(p) >= best.distance2) continue;
                Vec3 q = closest_point_on_triangle(p, corner(s, 0), corner(s, 1), corner(s, 2));
                double qd = distance2(p, q);
                if (qd < best.distance2 ||
                    (qd == best.distance2 && faces_[static_cast<size_t>(s)] < best.face)) {
                    best.distance2 = qd;
                    best.point = q;
                    best.face = faces_[static_cast<size_t>(s)];
                }
            }
        } else {
            double dl = nodes_[static_cast<size_t>(node.left)].box.distance2(p);
            double dr = nodes_[static_cast<size_t>(node.right)].box.distance2(p);
            // Push the farther child first so the nearer one is searched first.
            if (dl < dr) {
                stack.push_back({dr, node.right});
                stack.push_back({dl, node.left});
            } else {
                stack.push_back({dl, node.left});
                stack.push_back({dr, node.right});
            }
        }
    }
    return best;
}

}  // namespace solidmesh
