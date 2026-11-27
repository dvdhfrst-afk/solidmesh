#include "solidmesh/triangulate.hpp"

#include <algorithm>
#include <string>

#include "solidmesh/error.hpp"
#include "solidmesh/predicates.hpp"

namespace solidmesh {

namespace {

[[noreturn]] void degenerate(const std::string& what) {
    throw Error(ErrorCode::Degenerate, what);
}

std::pair<int, int> key(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

}  // namespace

TriangleSplitter::TriangleSplitter(const Vec2& c0, const Vec2& c1, const Vec2& c2) {
    pts_ = {c0, c1, c2};
    where_ = {3, 4, 5};
    if (orient2d(c0, c1, c2) <= 0.0) degenerate("triangle to split is not counterclockwise");
}

int TriangleSplitter::add_edge_point(int edge, const Vec2& p) {
    if (edge < 0 || edge > 2) throw Error(ErrorCode::InvalidArgument, "edge must be 0, 1 or 2");
    // Points must advance along the edge, strictly between its corners.
    const Vec2& start = pts_[static_cast<size_t>(edge)];
    const Vec2 dir = pts_[static_cast<size_t>((edge + 1) % 3)] - start;
    std::vector<int>& on_edge = edge_points_[static_cast<size_t>(edge)];
    double prev = on_edge.empty() ? 0.0 : dot(pts_[static_cast<size_t>(on_edge.back())] - start, dir);
    double here = dot(p - start, dir);
    if (!(here > prev) || !(here < dot(dir, dir)))
        degenerate("points on an edge of a cut triangle coincide or are out of order");
    int id = static_cast<int>(pts_.size());
    pts_.push_back(p);
    where_.push_back(edge);
    on_edge.push_back(id);
    return id;
}

int TriangleSplitter::add_interior_point(const Vec2& p) {
    int id = static_cast<int>(pts_.size());
    pts_.push_back(p);
    where_.push_back(-1);
    interior_.push_back(id);
    return id;
}

void TriangleSplitter::add_constraint(int a, int b) {
    int n = static_cast<int>(pts_.size());
    if (a < 0 || b < 0 || a >= n || b >= n || a == b)
        throw Error(ErrorCode::InvalidArgument, "constraint refers to a missing point");
    constraints_.push_back({a, b});
}

bool TriangleSplitter::lies_on(int p, int edge) const {
    int w = where_[static_cast<size_t>(p)];
    if (w < 0) return false;
    if (w < 3) return w == edge;
    int corner = w - 3;
    return edge == corner || edge == (corner + 2) % 3;
}

bool TriangleSplitter::same_side(int a, int b, int c) const {
    for (int e = 0; e < 3; ++e)
        if (lies_on(a, e) && lies_on(b, e) && lies_on(c, e)) return true;
    return false;
}

double TriangleSplitter::orient(int a, int b, int c) const {
    if (same_side(a, b, c)) return 0.0;
    return orient2d(pts_[static_cast<size_t>(a)], pts_[static_cast<size_t>(b)],
                    pts_[static_cast<size_t>(c)]);
}

int TriangleSplitter::add_tri(int a, int b, int c) {
    int t = static_cast<int>(tris_.size());
    tris_.push_back(Tri{{a, b, c}, true});
    const int v[3] = {a, b, c};
    for (int k = 0; k < 3; ++k) {
        auto res = directed_.emplace(std::make_pair(v[k], v[(k + 1) % 3]), t);
        if (!res.second) degenerate("triangulation produced overlapping triangles");
    }
    return t;
}

void TriangleSplitter::kill_tri(int t) {
    Tri& tri = tris_[static_cast<size_t>(t)];
    if (!tri.alive) return;
    tri.alive = false;
    for (int k = 0; k < 3; ++k) directed_.erase({tri.v[static_cast<size_t>(k)], tri.v[static_cast<size_t>((k + 1) % 3)]});
}

int TriangleSplitter::tri_with_edge(int u, int v) const {
    auto it = directed_.find({u, v});
    return it == directed_.end() ? -1 : it->second;
}

int TriangleSplitter::third_vertex(int t, int u, int v) const {
    for (int x : tris_[static_cast<size_t>(t)].v)
        if (x != u && x != v) return x;
    return -1;
}

bool TriangleSplitter::is_fixed(int u, int v) const { return fixed_.count(key(u, v)) > 0; }

void TriangleSplitter::build_boundary() {
    add_tri(0, 1, 2);
    for (int e = 0; e < 3; ++e) {
        int cur = e;
        int end = (e + 1) % 3;
        for (int p : edge_points_[static_cast<size_t>(e)]) {
            int t = tri_with_edge(cur, end);
            if (t < 0) degenerate("lost the boundary while inserting edge points");
            int x = third_vertex(t, cur, end);
            kill_tri(t);
            add_tri(cur, p, x);
            add_tri(p, end, x);
            cur = p;
        }
    }
}

void TriangleSplitter::insert_interior(int p) {
    int found = -1;
    int zero_edge = -1;
    for (size_t t = 0; t < tris_.size(); ++t) {
        if (!tris_[t].alive) continue;
        const auto& v = tris_[t].v;
        double o[3] = {orient(v[0], v[1], p), orient(v[1], v[2], p), orient(v[2], v[0], p)};
        if (o[0] < 0.0 || o[1] < 0.0 || o[2] < 0.0) continue;
        int zeros = (o[0] == 0.0) + (o[1] == 0.0) + (o[2] == 0.0);
        if (zeros >= 2) degenerate("an inner cut point coincides with another point");
        found = static_cast<int>(t);
        zero_edge = -1;
        for (int k = 0; k < 3; ++k)
            if (o[k] == 0.0) zero_edge = k;
        break;
    }
    if (found < 0) degenerate("an inner cut point falls outside its triangle after rounding");
    std::array<int, 3> v = tris_[static_cast<size_t>(found)].v;
    std::vector<std::pair<int, int>> stack;
    if (zero_edge < 0) {
        kill_tri(found);
        add_tri(v[0], v[1], p);
        add_tri(v[1], v[2], p);
        add_tri(v[2], v[0], p);
        stack = {{v[0], v[1]}, {v[1], v[2]}, {v[2], v[0]}};
    } else {
        int u = v[static_cast<size_t>(zero_edge)];
        int w = v[static_cast<size_t>((zero_edge + 1) % 3)];
        int c = v[static_cast<size_t>((zero_edge + 2) % 3)];
        int other = tri_with_edge(w, u);
        if (other < 0) degenerate("an inner cut point lies on the boundary of its triangle");
        if (is_fixed(u, w)) degenerate("an inner cut point lies on a cut segment");
        int d = third_vertex(other, w, u);
        kill_tri(found);
        kill_tri(other);
        add_tri(w, c, p);
        add_tri(c, u, p);
        add_tri(u, d, p);
        add_tri(d, w, p);
        stack = {{w, c}, {c, u}, {u, d}, {d, w}};
    }
    legalize(stack);
}

bool TriangleSplitter::try_flip(int u, int v) {
    if (is_fixed(u, v)) return false;
    int t1 = tri_with_edge(u, v);
    int t2 = tri_with_edge(v, u);
    if (t1 < 0 || t2 < 0) return false;
    int a = third_vertex(t1, u, v);
    int b = third_vertex(t2, v, u);
    if (incircle(pts_[static_cast<size_t>(u)], pts_[static_cast<size_t>(v)],
                 pts_[static_cast<size_t>(a)], pts_[static_cast<size_t>(b)]) <= 0.0)
        return false;
    if (orient(a, u, b) <= 0.0 || orient(b, v, a) <= 0.0) return false;
    kill_tri(t1);
    kill_tri(t2);
    add_tri(a, u, b);
    add_tri(b, v, a);
    return true;
}

void TriangleSplitter::legalize(std::vector<std::pair<int, int>>& stack) {
    size_t budget = 64 + 32 * pts_.size() * pts_.size();
    while (!stack.empty()) {
        if (budget-- == 0) throw Error(ErrorCode::Internal, "triangulation flips did not settle");
        auto [u, v] = stack.back();
        stack.pop_back();
        int t1 = tri_with_edge(u, v);
        int t2 = tri_with_edge(v, u);
        if (t1 < 0 || t2 < 0) continue;
        int a = third_vertex(t1, u, v);
        int b = third_vertex(t2, v, u);
        if (try_flip(u, v)) {
            stack.push_back({u, b});
            stack.push_back({b, v});
            stack.push_back({v, a});
            stack.push_back({a, u});
        }
    }
}

void TriangleSplitter::fill_polygon(std::vector<int> poly) {
    // Ear clipping of a simple counterclockwise polygon.
    size_t guard = 0;
    while (poly.size() > 3) {
        size_t n = poly.size();
        bool clipped = false;
        for (size_t i = 0; i < n && !clipped; ++i) {
            int prev = poly[(i + n - 1) % n], cur = poly[i], next = poly[(i + 1) % n];
            if (orient(prev, cur, next) <= 0.0) continue;
            bool empty = true;
            for (size_t j = 0; j < n && empty; ++j) {
                int q = poly[j];
                if (q == prev || q == cur || q == next) continue;
                if (orient(prev, cur, q) >= 0.0 && orient(cur, next, q) >= 0.0 &&
                    orient(next, prev, q) >= 0.0)
                    empty = false;
            }
            if (!empty) continue;
            add_tri(prev, cur, next);
            poly.erase(poly.begin() + static_cast<std::ptrdiff_t>(i));
            clipped = true;
        }
        if (!clipped || ++guard > 100000) degenerate("cannot fill the region around a cut segment");
    }
    if (orient(poly[0], poly[1], poly[2]) <= 0.0) degenerate("cannot fill the region around a cut segment");
    add_tri(poly[0], poly[1], poly[2]);
}

void TriangleSplitter::insert_constraint(int a, int b) {
    if (tri_with_edge(a, b) >= 0 || tri_with_edge(b, a) >= 0) {
        fixed_.insert(key(a, b));
        return;
    }
    // Find the triangle around a that the segment a->b leaves through.
    int start = -1, right = -1, left = -1;
    for (size_t t = 0; t < tris_.size() && start < 0; ++t) {
        if (!tris_[t].alive) continue;
        const auto& v = tris_[t].v;
        for (int k = 0; k < 3; ++k) {
            if (v[static_cast<size_t>(k)] != a) continue;
            int u = v[static_cast<size_t>((k + 1) % 3)], w = v[static_cast<size_t>((k + 2) % 3)];
            double ou = orient(a, u, b);
            double ow = orient(a, b, w);
            const Vec2 ab = pts_[static_cast<size_t>(b)] - pts_[static_cast<size_t>(a)];
            if ((ou == 0.0 && dot(pts_[static_cast<size_t>(u)] - pts_[static_cast<size_t>(a)], ab) > 0.0) ||
                (ow == 0.0 && dot(pts_[static_cast<size_t>(w)] - pts_[static_cast<size_t>(a)], ab) > 0.0))
                degenerate("a cut segment passes through another cut point");
            if (ou > 0.0 && ow > 0.0) {
                start = static_cast<int>(t);
                right = u;
                left = w;
            }
            break;
        }
    }
    if (start < 0) degenerate("cannot trace a cut segment through its triangle");

    std::vector<int> dead{start};
    std::vector<int> left_chain{left}, right_chain{right};
    while (true) {
        if (is_fixed(right, left)) degenerate("two cut segments cross inside one triangle");
        int t = tri_with_edge(left, right);
        if (t < 0) degenerate("a cut segment leaves its triangle");
        int x = third_vertex(t, left, right);
        dead.push_back(t);
        if (x == b) break;
        double o = orient(a, b, x);
        if (o > 0.0) {
            left_chain.push_back(x);
            left = x;
        } else if (o < 0.0) {
            right_chain.push_back(x);
            right = x;
        } else {
            degenerate("a cut segment passes through another cut point");
        }
        if (dead.size() > tris_.size()) throw Error(ErrorCode::Internal, "cut segment walk did not end");
    }
    for (int t : dead) kill_tri(t);
    std::vector<int> left_poly{a, b};
    for (size_t i = left_chain.size(); i-- > 0;) left_poly.push_back(left_chain[i]);
    std::vector<int> right_poly{b, a};
    right_poly.insert(right_poly.end(), right_chain.begin(), right_chain.end());
    fill_polygon(left_poly);
    fill_polygon(right_poly);
    fixed_.insert(key(a, b));
}

void TriangleSplitter::run() {
    if (ran_) return;
    ran_ = true;
    build_boundary();
    std::vector<std::pair<int, int>> stack;
    for (const Tri& t : tris_) {
        if (!t.alive) continue;
        for (int k = 0; k < 3; ++k) stack.push_back({t.v[static_cast<size_t>(k)], t.v[static_cast<size_t>((k + 1) % 3)]});
    }
    legalize(stack);
    for (int p : interior_) insert_interior(p);
    for (const auto& c : constraints_) insert_constraint(c.first, c.second);
    stack.clear();
    for (const Tri& t : tris_) {
        if (!t.alive) continue;
        for (int k = 0; k < 3; ++k) stack.push_back({t.v[static_cast<size_t>(k)], t.v[static_cast<size_t>((k + 1) % 3)]});
    }
    legalize(stack);

    std::vector<char> used(pts_.size(), 0);
    for (const Tri& t : tris_) {
        if (!t.alive) continue;
        out_.push_back(t.v);
        for (int v : t.v) used[static_cast<size_t>(v)] = 1;
    }
    for (size_t i = 0; i < used.size(); ++i)
        if (!used[i]) throw Error(ErrorCode::Internal, "a cut point was left out of the triangulation");
    for (const auto& c : constraints_)
        if (tri_with_edge(c.first, c.second) < 0 && tri_with_edge(c.second, c.first) < 0)
            throw Error(ErrorCode::Internal, "a cut segment is missing from the triangulation");
}

}  // namespace solidmesh
