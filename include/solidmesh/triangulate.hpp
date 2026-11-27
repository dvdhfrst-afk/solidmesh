// Constrained triangulation of one triangle that has been cut.
//
// The input is a counterclockwise triangle, extra points on its three edges,
// points strictly inside it, and constraint segments between any of these
// points. The output covers the triangle exactly, uses every point, contains
// every constraint as an edge, and is otherwise Delaunay where the
// constraints allow.
//
// Points on an edge are treated as exactly collinear with that edge no matter
// how their coordinates were rounded, so no zero-area sliver ever forms along
// the boundary. Everything else is decided with the exact predicates on the
// given coordinates. Configurations that are degenerate after rounding (a
// constraint through a point, crossing constraints, an inner point outside
// the triangle) throw Error(Degenerate).
#ifndef SOLIDMESH_TRIANGULATE_HPP
#define SOLIDMESH_TRIANGULATE_HPP

#include <array>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "solidmesh/vec.hpp"

namespace solidmesh {

class TriangleSplitter {
public:
    // Corners get point indices 0, 1 and 2. They must be counterclockwise.
    TriangleSplitter(const Vec2& c0, const Vec2& c1, const Vec2& c2);

    // Adds a point on edge `edge` (from corner edge to corner (edge + 1) % 3).
    // Points on one edge must be added in order from its start corner.
    int add_edge_point(int edge, const Vec2& p);
    // Adds a point strictly inside the triangle.
    int add_interior_point(const Vec2& p);
    // Requires an edge between two points in the result.
    void add_constraint(int a, int b);

    // Builds the triangulation. Throws Error(Degenerate) when impossible.
    void run();

    size_t point_count() const { return pts_.size(); }
    const Vec2& point(int i) const { return pts_[static_cast<size_t>(i)]; }
    // Counterclockwise triangles, valid after run().
    const std::vector<std::array<int, 3>>& triangles() const { return out_; }

private:
    bool lies_on(int p, int edge) const;
    bool same_side(int a, int b, int c) const;
    double orient(int a, int b, int c) const;
    int add_tri(int a, int b, int c);
    void kill_tri(int t);
    int tri_with_edge(int u, int v) const;
    int third_vertex(int t, int u, int v) const;
    bool is_fixed(int u, int v) const;
    void build_boundary();
    void insert_interior(int p);
    void legalize(std::vector<std::pair<int, int>>& stack);
    bool try_flip(int u, int v);
    void insert_constraint(int a, int b);
    void fill_polygon(std::vector<int> poly);

    struct Tri {
        std::array<int, 3> v;
        bool alive;
    };

    std::vector<Vec2> pts_;
    std::vector<int> where_;  // -1 inside, 0..2 on that edge, 3..5 corner (index - 3)
    std::array<std::vector<int>, 3> edge_points_;
    std::vector<int> interior_;
    std::vector<std::pair<int, int>> constraints_;
    std::vector<Tri> tris_;
    std::map<std::pair<int, int>, int> directed_;  // directed edge -> live triangle
    std::set<std::pair<int, int>> fixed_;          // constrained edges (low, high)
    std::vector<std::array<int, 3>> out_;
    bool ran_ = false;
};

}  // namespace solidmesh

#endif
