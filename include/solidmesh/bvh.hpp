// Bounding volume hierarchy over the triangles of a mesh.
//
// The tree copies the triangle corners, so it stays valid after the mesh it
// was built from changes or goes away. Construction splits at the median of
// the longest centroid axis, with ties broken by face index, so the tree is
// the same on every run.
#ifndef SOLIDMESH_BVH_HPP
#define SOLIDMESH_BVH_HPP

#include <array>
#include <limits>
#include <utility>
#include <vector>

#include "solidmesh/mesh.hpp"
#include "solidmesh/vec.hpp"

namespace solidmesh {

class TriangleBvh {
public:
    struct Node {
        Aabb box;
        int left = -1;   // child node indices (inner nodes)
        int right = -1;
        int first = 0;   // first slot (leaves)
        int count = 0;   // number of slots; zero for inner nodes
        bool leaf() const { return count > 0; }
    };

    struct RayHit {
        int face = -1;
        double t = 0.0;
        double u = 0.0;  // barycentric weight of the second corner
        double v = 0.0;  // barycentric weight of the third corner
    };

    struct Nearest {
        int face = -1;
        Vec3 point;
        double distance2 = std::numeric_limits<double>::infinity();
    };

    TriangleBvh() = default;
    explicit TriangleBvh(const TriMesh& mesh, int max_leaf_size = 4);

    bool empty() const { return nodes_.empty(); }
    size_t size() const { return faces_.size(); }
    const std::vector<Node>& nodes() const { return nodes_; }
    Aabb bounds() const { return nodes_.empty() ? Aabb{} : nodes_[0].box; }
    int depth() const;

    // Calls fn(face) for every triangle whose box overlaps `box`.
    template <class F>
    void for_each_overlap(const Aabb& box, F&& fn) const;

    // Calls fn(face_here, face_other) for every pair of triangles, one from each
    // tree, whose boxes overlap.
    template <class F>
    void for_each_pair(const TriangleBvh& other, F&& fn) const;

    // Calls fn(f, g) once for every unordered pair of distinct triangles of
    // this tree whose boxes overlap.
    template <class F>
    void for_each_self_pair(F&& fn) const;

    // Nearest hit with t in (t_min, t_max]. Returns false when nothing is hit.
    bool raycast(const Vec3& origin, const Vec3& dir, double t_min, double t_max,
                 RayHit* hit) const;

    // Number of triangles the ray (t > t_min) passes through.
    int count_hits(const Vec3& origin, const Vec3& dir, double t_min) const;

    // Closest point on the mesh surface to p.
    Nearest closest_point(const Vec3& p) const;

private:
    int build(int first, int count, int max_leaf, std::vector<Vec3>& centroids);
    const Vec3& corner(int slot, int k) const { return tri_[static_cast<size_t>(3 * slot + k)]; }

    std::vector<Node> nodes_;
    std::vector<int> faces_;   // face index stored in each slot
    std::vector<Vec3> tri_;    // three corners per slot
    std::vector<Aabb> boxes_;  // box per slot
};

template <class F>
void TriangleBvh::for_each_overlap(const Aabb& box, F&& fn) const {
    if (nodes_.empty()) return;
    std::vector<int> stack{0};
    while (!stack.empty()) {
        int n = stack.back();
        stack.pop_back();
        const Node& node = nodes_[static_cast<size_t>(n)];
        if (!node.box.overlaps(box)) continue;
        if (node.leaf()) {
            for (int s = node.first; s < node.first + node.count; ++s)
                if (boxes_[static_cast<size_t>(s)].overlaps(box)) fn(faces_[static_cast<size_t>(s)]);
        } else {
            stack.push_back(node.right);
            stack.push_back(node.left);
        }
    }
}

template <class F>
void TriangleBvh::for_each_pair(const TriangleBvh& other, F&& fn) const {
    if (nodes_.empty() || other.nodes_.empty()) return;
    std::vector<std::pair<int, int>> stack{{0, 0}};
    while (!stack.empty()) {
        auto [i, j] = stack.back();
        stack.pop_back();
        const Node& a = nodes_[static_cast<size_t>(i)];
        const Node& b = other.nodes_[static_cast<size_t>(j)];
        if (!a.box.overlaps(b.box)) continue;
        if (a.leaf() && b.leaf()) {
            for (int s = a.first; s < a.first + a.count; ++s)
                for (int t = b.first; t < b.first + b.count; ++t)
                    if (boxes_[static_cast<size_t>(s)].overlaps(other.boxes_[static_cast<size_t>(t)]))
                        fn(faces_[static_cast<size_t>(s)], other.faces_[static_cast<size_t>(t)]);
        } else if (b.leaf() || (!a.leaf() && a.box.surface_area() >= b.box.surface_area())) {
            stack.push_back({a.right, j});
            stack.push_back({a.left, j});
        } else {
            stack.push_back({i, b.right});
            stack.push_back({i, b.left});
        }
    }
}

template <class F>
void TriangleBvh::for_each_self_pair(F&& fn) const {
    if (nodes_.empty()) return;
    std::vector<std::pair<int, int>> stack{{0, 0}};
    while (!stack.empty()) {
        auto [i, j] = stack.back();
        stack.pop_back();
        const Node& a = nodes_[static_cast<size_t>(i)];
        if (i == j) {
            if (a.leaf()) {
                for (int s = a.first; s < a.first + a.count; ++s)
                    for (int t = s + 1; t < a.first + a.count; ++t)
                        if (boxes_[static_cast<size_t>(s)].overlaps(boxes_[static_cast<size_t>(t)]))
                            fn(faces_[static_cast<size_t>(s)], faces_[static_cast<size_t>(t)]);
            } else {
                stack.push_back({a.left, a.right});
                stack.push_back({a.right, a.right});
                stack.push_back({a.left, a.left});
            }
            continue;
        }
        const Node& b = nodes_[static_cast<size_t>(j)];
        if (!a.box.overlaps(b.box)) continue;
        if (a.leaf() && b.leaf()) {
            for (int s = a.first; s < a.first + a.count; ++s)
                for (int t = b.first; t < b.first + b.count; ++t)
                    if (boxes_[static_cast<size_t>(s)].overlaps(boxes_[static_cast<size_t>(t)]))
                        fn(faces_[static_cast<size_t>(s)], faces_[static_cast<size_t>(t)]);
        } else if (b.leaf() || (!a.leaf() && a.box.surface_area() >= b.box.surface_area())) {
            stack.push_back({a.right, j});
            stack.push_back({a.left, j});
        } else {
            stack.push_back({i, b.right});
            stack.push_back({i, b.left});
        }
    }
}

}  // namespace solidmesh

#endif
