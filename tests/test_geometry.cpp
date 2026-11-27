// BVH queries against brute force, exact intersection tests, solid angles.
#include <algorithm>
#include <set>

#include "solidmesh/bvh.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/intersect.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/random.hpp"
#include "solidmesh/transform.hpp"
#include "testlib.hpp"

using namespace solidmesh;

namespace {

TriMesh random_soup(int n, uint64_t seed, double size) {
    SplitMix64 rng(seed);
    TriMesh m;
    for (int i = 0; i < n; ++i) {
        Vec3 c{rng.uniform(-5, 5), rng.uniform(-5, 5), rng.uniform(-5, 5)};
        int base = static_cast<int>(m.vertices.size());
        for (int k = 0; k < 3; ++k)
            m.vertices.push_back(c + Vec3{rng.uniform(-size, size), rng.uniform(-size, size), rng.uniform(-size, size)});
        m.faces.push_back({base, base + 1, base + 2});
    }
    return m;
}

Aabb face_box(const TriMesh& m, size_t f) { return Aabb::of_triangle(m.corner(f, 0), m.corner(f, 1), m.corner(f, 2)); }

Triangle tri(const Vec3& a, const Vec3& b, const Vec3& c) { return Triangle{a, b, c}; }

}  // namespace

TEST(bvh_pairs_match_brute_force) {
    TriMesh a = random_soup(400, 1, 0.8);
    TriMesh b = random_soup(300, 2, 0.8);
    TriangleBvh ta(a), tb(b);
    std::set<std::pair<int, int>> got, want;
    ta.for_each_pair(tb, [&](int f, int g) { got.insert({f, g}); });
    for (size_t f = 0; f < a.faces.size(); ++f)
        for (size_t g = 0; g < b.faces.size(); ++g)
            if (face_box(a, f).overlaps(face_box(b, g))) want.insert({static_cast<int>(f), static_cast<int>(g)});
    CHECK(got == want);
    CHECK(!want.empty());
    CHECK(ta.depth() > 3);
}

TEST(bvh_self_pairs_match_brute_force) {
    TriMesh a = random_soup(500, 3, 1.0);
    TriangleBvh t(a);
    std::set<std::pair<int, int>> got, want;
    size_t calls = 0;
    t.for_each_self_pair([&](int f, int g) {
        got.insert({std::min(f, g), std::max(f, g)});
        ++calls;
    });
    for (size_t f = 0; f < a.faces.size(); ++f)
        for (size_t g = f + 1; g < a.faces.size(); ++g)
            if (face_box(a, f).overlaps(face_box(a, g))) want.insert({static_cast<int>(f), static_cast<int>(g)});
    CHECK(got == want);
    CHECK_EQ(calls, want.size());  // each pair reported once
}

TEST(bvh_box_query_matches_brute_force) {
    TriMesh a = random_soup(300, 4, 0.5);
    TriangleBvh t(a);
    Aabb q;
    q.expand(Vec3{-1, -2, -1.5});
    q.expand(Vec3{2, 1, 0.5});
    std::set<int> got, want;
    t.for_each_overlap(q, [&](int f) { got.insert(f); });
    for (size_t f = 0; f < a.faces.size(); ++f)
        if (face_box(a, f).overlaps(q)) want.insert(static_cast<int>(f));
    CHECK(got == want);
}

TEST(bvh_closest_point_matches_brute_force) {
    TriMesh s = make_icosphere(2.0, 3);
    TriangleBvh t(s);
    SplitMix64 rng(9);
    for (int n = 0; n < 200; ++n) {
        Vec3 p{rng.uniform(-4, 4), rng.uniform(-4, 4), rng.uniform(-4, 4)};
        auto near = t.closest_point(p);
        double best = 1e300;
        for (size_t f = 0; f < s.faces.size(); ++f)
            best = std::min(best, distance2(p, closest_point_on_triangle(p, s.corner(f, 0), s.corner(f, 1), s.corner(f, 2))));
        CHECK_NEAR(near.distance2, best, 1e-12 * (1 + best));
        CHECK(near.face >= 0);
    }
}

TEST(bvh_raycast_matches_brute_force) {
    TriMesh s = make_torus(2.0, 0.7, 24, 12);
    TriangleBvh t(s);
    SplitMix64 rng(10);
    int hits = 0;
    for (int n = 0; n < 300; ++n) {
        Vec3 o{rng.uniform(-4, 4), rng.uniform(-4, 4), rng.uniform(-4, 4)};
        Vec3 d = normalized(Vec3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)});
        TriangleBvh::RayHit hit;
        bool any = t.raycast(o, d, 0.0, 1e30, &hit);
        double best = 1e300;
        int count = 0;
        for (size_t f = 0; f < s.faces.size(); ++f) {
            double tt;
            if (ray_triangle(o, d, s.corner(f, 0), s.corner(f, 1), s.corner(f, 2), 0.0, &tt, nullptr, nullptr)) {
                best = std::min(best, tt);
                ++count;
            }
        }
        CHECK_EQ(any, best < 1e300);
        if (any) {
            CHECK_NEAR(hit.t, best, 1e-12);
            ++hits;
        }
        CHECK_EQ(t.count_hits(o, d, 0.0), count);
    }
    CHECK(hits > 20);
}

TEST(geometry_closest_point_on_triangle_regions) {
    Vec3 a{0, 0, 0}, b{2, 0, 0}, c{0, 2, 0};
    CHECK(closest_point_on_triangle(Vec3{-1, -1, 3}, a, b, c) == a);
    CHECK(closest_point_on_triangle(Vec3{3, -1, 0}, a, b, c) == b);
    CHECK(closest_point_on_triangle(Vec3{-1, 5, 1}, a, b, c) == c);
    Vec3 e = closest_point_on_triangle(Vec3{1, -3, 0}, a, b, c);
    CHECK_NEAR(e.x, 1, 1e-15);
    CHECK_NEAR(e.y, 0, 1e-15);
    Vec3 hyp = closest_point_on_triangle(Vec3{2, 2, 0}, a, b, c);
    CHECK_NEAR(hyp.x, 1, 1e-15);
    CHECK_NEAR(hyp.y, 1, 1e-15);
    Vec3 in = closest_point_on_triangle(Vec3{0.5, 0.5, 7}, a, b, c);
    CHECK_NEAR(in.x, 0.5, 1e-15);
    CHECK_NEAR(in.z, 0.0, 1e-15);
}

TEST(geometry_winding_number_inside_outside) {
    TriMesh s = make_icosphere(1.0, 2);
    CHECK_NEAR(winding_number(s, Vec3{0, 0, 0}), 1.0, 1e-12);
    CHECK_NEAR(winding_number(s, Vec3{0.3, -0.2, 0.4}), 1.0, 1e-12);
    CHECK_NEAR(winding_number(s, Vec3{3, 0, 0}), 0.0, 1e-12);
    TriMesh torus = make_torus(2.0, 0.5, 24, 12);
    CHECK_NEAR(winding_number(torus, Vec3{0, 0, 0}), 0.0, 1e-12);
    CHECK_NEAR(winding_number(torus, Vec3{2, 0, 0}), 1.0, 1e-12);
    // Very close to the surface the exact sign keeps the answer right.
    TriMesh cube = make_box({2, 2, 2});
    CHECK_NEAR(winding_number(cube, Vec3{1.0 - 1e-15, 0.3, 0.2}), 1.0, 1e-9);
    CHECK_NEAR(winding_number(cube, Vec3{1.0 + 1e-15, 0.3, 0.2}), 0.0, 1e-9);
    CHECK_THROWS_CODE(winding_number(cube, Vec3{1.0, 0.3, 0.2}), ErrorCode::Degenerate);
    TriMesh inverted = cube;
    inverted.flip_orientation();
    CHECK_NEAR(winding_number(inverted, Vec3{0, 0, 0}), -1.0, 1e-12);
}

TEST(intersect_segment_triangle_cases) {
    Vec3 a{0, 0, 0}, b{4, 0, 0}, c{0, 4, 0};
    CHECK(segment_intersects_triangle(Vec3{1, 1, -1}, Vec3{1, 1, 1}, a, b, c));
    CHECK(!segment_intersects_triangle(Vec3{3, 3, -1}, Vec3{3, 3, 1}, a, b, c));
    CHECK(segment_intersects_triangle(Vec3{2, 0, -1}, Vec3{2, 0, 1}, a, b, c));     // through an edge
    CHECK(segment_intersects_triangle(Vec3{0, 0, -1}, Vec3{0, 0, 1}, a, b, c));     // through a corner
    CHECK(segment_intersects_triangle(Vec3{1, 1, 0}, Vec3{1, 1, 5}, a, b, c));      // endpoint on the face
    CHECK(!segment_intersects_triangle(Vec3{1, 1, 0.5}, Vec3{1, 1, 5}, a, b, c));   // stops short
    CHECK(segment_intersects_triangle(Vec3{-1, 1, 0}, Vec3{5, 1, 0}, a, b, c));     // coplanar, crossing
    CHECK(!segment_intersects_triangle(Vec3{-1, 5, 0}, Vec3{5, 5, 0}, a, b, c));    // coplanar, outside
    CHECK(segment_intersects_triangle(Vec3{1, 1, 0}, Vec3{1.5, 1, 0}, a, b, c));    // coplanar, inside
    CHECK(segment_intersects_triangle(Vec3{-2, 6, 0}, Vec3{6, -2, 0}, a, b, c));    // along the long edge
}

TEST(intersect_triangle_pair_classification) {
    Triangle t = tri({0, 0, 0}, {4, 0, 0}, {0, 4, 0});
    // Two edges of the second triangle pass through the first.
    PairClassification pc = classify_triangle_pair(t, tri({1, 1, -1}, {1, 1, 2}, {3, -1, 1.5}));
    CHECK(pc.kind == PairKind::Crossing);
    CHECK(pc.crossing[0].owner == 1 && pc.crossing[1].owner == 1);
    // One edge of each passes through the other.
    PairClassification sheet = classify_triangle_pair(t, tri({1, 1, -2}, {1, 1, 2}, {-5, 7, 0.5}));
    CHECK(sheet.kind == PairKind::Crossing);
    CHECK(sheet.crossing[0].owner == 0 && sheet.crossing[1].owner == 1);
    // The second crosses the plane of the first exactly on its edge.
    CHECK(classify_triangle_pair(t, tri({1, 1, -1}, {1, 1, 2}, {3, -1, 1})).kind == PairKind::Degenerate);
    CHECK(classify_triangle_pair(t, tri({0, 0, 5}, {1, 0, 5}, {0, 1, 5})).kind == PairKind::Disjoint);
    CHECK(classify_triangle_pair(t, tri({5, 5, -1}, {6, 5, 1}, {5, 6, 1})).kind == PairKind::Disjoint);
    // Touching configurations are degenerate.
    CHECK(classify_triangle_pair(t, tri({1, 1, 0}, {1, 1, 2}, {2, 1, 2})).kind == PairKind::Degenerate);
    CHECK(classify_triangle_pair(t, tri({2, 0, -1}, {2, 0, 1}, {3, -1, 0})).kind == PairKind::Degenerate);
    CHECK(classify_triangle_pair(t, tri({1, 1, 0}, {2, 1, 0}, {1, 2, 0})).kind == PairKind::Degenerate);
    CHECK(classify_triangle_pair(t, tri({0, 0, 0}, {-1, 0, 1}, {0, -1, 1})).kind == PairKind::Degenerate);
    // Coplanar but apart is fine.
    CHECK(classify_triangle_pair(t, tri({5, 5, 0}, {6, 5, 0}, {5, 6, 0})).kind == PairKind::Disjoint);
}

TEST(intersect_random_pairs_are_consistent) {
    // For random triangles (general position with probability one) the
    // classifier and the closed intersection test must agree.
    SplitMix64 rng(2025);
    int crossing = 0;
    for (int n = 0; n < 3000; ++n) {
        Triangle a, b;
        for (Vec3& v : a) v = Vec3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        for (Vec3& v : b) v = Vec3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        PairClassification pc = classify_triangle_pair(a, b);
        CHECK(pc.kind != PairKind::Degenerate);
        CHECK_EQ(pc.kind == PairKind::Crossing, triangles_intersect(a, b));
        CHECK_EQ(triangles_intersect(a, b), triangles_intersect(b, a));
        if (pc.kind == PairKind::Crossing) {
            ++crossing;
            // Both endpoints lie on both planes.
            for (const EdgeCrossing& ec : pc.crossing) {
                const Triangle& own = ec.owner == 0 ? a : b;
                const Triangle& oth = ec.owner == 0 ? b : a;
                Vec3 p = segment_plane_point(own[ec.edge], own[(ec.edge + 1) % 3], oth[0], oth[1], oth[2], nullptr);
                Vec3 n = normalized(cross(oth[1] - oth[0], oth[2] - oth[0]));
                CHECK_NEAR(dot(n, p - oth[0]), 0.0, 1e-12);
            }
        }
    }
    CHECK(crossing > 100);
}

TEST(intersect_segment_plane_point_is_accurate) {
    Vec3 a{0, 0, 1}, b{1, 0, 1}, c{0, 1, 1};
    double t;
    Vec3 p = segment_plane_point(Vec3{0.25, 0.5, 0}, Vec3{0.25, 0.5, 4}, a, b, c, &t);
    CHECK_EQ(p.z, 1.0);
    CHECK_EQ(t, 0.25);
    Vec3 q = segment_plane_point(Vec3{0.5, 0.5, 4}, Vec3{0.5, 0.5, 0}, a, b, c, &t);
    CHECK_EQ(q.z, 1.0);
    CHECK_EQ(t, 0.75);
}

TEST(geometry_triangle_angles_and_area) {
    CHECK_NEAR(triangle_area(Vec3{0, 0, 0}, Vec3{3, 0, 0}, Vec3{0, 4, 0}), 6.0, 1e-15);
    CHECK_NEAR(triangle_min_angle(Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0.5, 0.8660254037844386, 0}), kPi / 3, 1e-12);
    CHECK_NEAR(triangle_min_angle(Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0, 1, 0}), kPi / 4, 1e-15);
    CHECK_EQ(triangle_min_angle(Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 1, 0}), 0.0);
}
