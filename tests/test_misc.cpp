// Cut-triangle triangulation, surface comparison and the JSON writer.
#include <cmath>
#include <set>

#include "solidmesh/compare.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/json.hpp"
#include "solidmesh/predicates.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/random.hpp"
#include "solidmesh/transform.hpp"
#include "solidmesh/triangulate.hpp"
#include "solidmesh/version.hpp"
#include "testlib.hpp"

using namespace solidmesh;

namespace {

double area2(const Vec2& a, const Vec2& b, const Vec2& c) { return cross(b - a, c - a); }

// The output must tile the triangle: positive triangles, total area equal to
// the triangle's, every point used, every constraint present as an edge.
void check_tiling(const TriangleSplitter& s, const std::vector<std::pair<int, int>>& constraints) {
    const auto& tris = s.triangles();
    double total = 0.0;
    std::set<std::pair<int, int>> edges;
    std::set<int> used;
    for (const auto& t : tris) {
        double a = area2(s.point(t[0]), s.point(t[1]), s.point(t[2]));
        CHECK(a > 0.0);
        total += a;
        for (int k = 0; k < 3; ++k) {
            int u = t[k], v = t[(k + 1) % 3];
            edges.insert({std::min(u, v), std::max(u, v)});
            used.insert(u);
        }
    }
    CHECK_REL(total, area2(s.point(0), s.point(1), s.point(2)), 1e-12);
    CHECK_EQ(used.size(), s.point_count());
    for (const auto& c : constraints) CHECK(edges.count({std::min(c.first, c.second), std::max(c.first, c.second)}) == 1);
    // Euler for a triangulated disk with boundary points: T = 2n - b - 2.
    size_t boundary = 3;
    for (size_t i = 3; i < s.point_count(); ++i) {
        bool on_edge = false;
        for (int e = 0; e < 3; ++e) {
            const Vec2& a = s.point(e);
            const Vec2& b = s.point((e + 1) % 3);
            on_edge = on_edge || std::fabs(area2(a, b, s.point(static_cast<int>(i)))) <= 1e-9;
        }
        if (on_edge) ++boundary;
    }
    CHECK_EQ(tris.size(), 2 * s.point_count() - boundary - 2);
}

}  // namespace

TEST(triangulate_plain_triangle) {
    TriangleSplitter s({0, 0}, {1, 0}, {0, 1});
    s.run();
    CHECK_EQ(s.triangles().size(), static_cast<size_t>(1));
}

TEST(triangulate_cut_through_two_edges) {
    // A segment from edge 0 to edge 2: the usual cut of one face by another.
    TriangleSplitter s({0, 0}, {4, 0}, {0, 4});
    int a = s.add_edge_point(0, {1.5, 0});
    int b = s.add_edge_point(2, {0, 2.5});
    s.add_constraint(a, b);
    s.run();
    check_tiling(s, {{a, b}});
    CHECK_EQ(s.triangles().size(), static_cast<size_t>(3));
}

TEST(triangulate_polyline_through_interior) {
    TriangleSplitter s({0, 0}, {10, 0}, {0, 10});
    int a = s.add_edge_point(0, {2, 0});
    int p = s.add_interior_point({3, 2});
    int q = s.add_interior_point({2.5, 4});
    int r = s.add_interior_point({1, 5.5});
    int b = s.add_edge_point(2, {0, 7});
    std::vector<std::pair<int, int>> c = {{a, p}, {p, q}, {q, r}, {r, b}};
    for (auto& e : c) s.add_constraint(e.first, e.second);
    s.run();
    check_tiling(s, c);
}

TEST(triangulate_closed_loop_inside) {
    // An intersection curve that closes inside one face (a small part poking through).
    TriangleSplitter s({0, 0}, {6, 0}, {0, 6});
    int p0 = s.add_interior_point({1, 1});
    int p1 = s.add_interior_point({2.5, 1.2});
    int p2 = s.add_interior_point({2, 2.6});
    int p3 = s.add_interior_point({0.9, 2.2});
    std::vector<std::pair<int, int>> c = {{p0, p1}, {p1, p2}, {p2, p3}, {p3, p0}};
    for (auto& e : c) s.add_constraint(e.first, e.second);
    s.run();
    check_tiling(s, c);
}

TEST(triangulate_many_random_cuts) {
    SplitMix64 rng(31);
    int built = 0;
    for (int round = 0; round < 60; ++round) {
        TriangleSplitter s({0, 0}, {1, 0}, {0.3, 0.9});
        // Several chords between edge points, non-crossing: pair points on
        // edge 0 with points on edge 2 in matching order.
        int k = 1 + static_cast<int>(rng.below(5));
        std::vector<double> t0, t2;
        for (int i = 0; i < k; ++i) {
            t0.push_back(rng.uniform(0.05, 0.95));
            t2.push_back(rng.uniform(0.05, 0.95));
        }
        std::sort(t0.begin(), t0.end());
        std::sort(t2.begin(), t2.end());
        std::vector<int> e0, e2;
        for (int i = 0; i < k; ++i) e0.push_back(s.add_edge_point(0, {t0[static_cast<size_t>(i)], 0}));
        // Edge 2 runs from corner 2 back to corner 0, so small t comes first.
        for (int i = 0; i < k; ++i) {
            double t = t2[static_cast<size_t>(i)];
            e2.push_back(s.add_edge_point(2, {0.3 * (1 - t), 0.9 * (1 - t)}));
        }
        std::vector<std::pair<int, int>> c;
        for (int i = 0; i < k; ++i) c.push_back({e0[static_cast<size_t>(i)], e2[static_cast<size_t>(k - 1 - i)]});
        // A few points inside the triangle, by barycentric weights away from the edges.
        for (int i = 0; i < 3; ++i) {
            double b1 = rng.uniform(0.02, 0.48), b2 = rng.uniform(0.02, 0.48);
            s.add_interior_point(Vec2{1, 0} * b1 + Vec2{0.3, 0.9} * b2);
        }
        for (auto& e : c) s.add_constraint(e.first, e.second);
        try {
            s.run();
            check_tiling(s, c);
            ++built;
        } catch (const Error& e) {
            // Only allowed when a random point lands exactly on a chord.
            CHECK(e.code() == ErrorCode::Degenerate);
        }
    }
    CHECK_EQ(built, 60);
}

TEST(triangulate_refuses_bad_input) {
    {
        TriangleSplitter s({0, 0}, {4, 0}, {0, 4});
        int a = s.add_edge_point(0, {1, 0});
        int b = s.add_edge_point(1, {2, 2});
        int c = s.add_edge_point(0, {3, 0});
        int d = s.add_edge_point(2, {0, 3});
        s.add_constraint(a, b);
        s.add_constraint(c, d);  // crosses a-b
        CHECK_THROWS_CODE(s.run(), ErrorCode::Degenerate);
    }
    {
        TriangleSplitter s({0, 0}, {4, 0}, {0, 4});
        int a = s.add_edge_point(0, {2, 0});
        int b = s.add_edge_point(2, {0, 2});
        s.add_interior_point({1, 1});  // on the constraint
        s.add_constraint(a, b);
        CHECK_THROWS_CODE(s.run(), ErrorCode::Degenerate);
    }
    {
        TriangleSplitter s({0, 0}, {4, 0}, {0, 4});
        s.add_interior_point({5, 5});
        CHECK_THROWS_CODE(s.run(), ErrorCode::Degenerate);
    }
}

TEST(compare_identical_meshes_are_zero_apart) {
    TriMesh a = make_torus(2.0, 0.5, 24, 12);
    Comparison c = compare_meshes(a, a, 2000, 5);
    CHECK_NEAR(c.hausdorff, 0.0, 1e-14);
    CHECK_EQ(c.a_to_b.samples, a.vertices.size() + 2000);
    CHECK_EQ(c.volume_a, c.volume_b);
}

TEST(compare_scaled_box_has_known_hausdorff) {
    // [-1, 1]^3 against [-1.1, 1.1]^3: every point of the small box is 0.1
    // from the big one at most; the big box's corners are 0.1 sqrt(3) from the
    // small box. Both maxima are reached at vertices, so sampling finds them exactly.
    TriMesh small = make_box({2, 2, 2}, 2);
    TriMesh big = make_box({2.2, 2.2, 2.2}, 2);
    Comparison c = compare_meshes(small, big, 5000, 3);
    CHECK_NEAR(c.a_to_b.max, 0.1, 1e-15);
    CHECK_NEAR(c.b_to_a.max, 0.1 * std::sqrt(3.0), 1e-15);
    CHECK_NEAR(c.hausdorff, 0.1 * std::sqrt(3.0), 1e-15);
    CHECK(c.a_to_b.mean > 0.09 && c.a_to_b.mean <= 0.1 + 1e-15);
    // Moving one copy shifts every point by the same amount along x.
    TriMesh moved = small;
    transform_mesh(moved, Affine::translation({0.3, 0, 0}));
    Comparison m = compare_meshes(small, moved, 5000, 3);
    CHECK_NEAR(m.hausdorff, 0.3, 1e-15);
}

TEST(compare_sampling_is_deterministic_and_uniform) {
    TriMesh b = make_box({1, 2, 3});
    auto s1 = sample_surface(b, 30000, 42);
    auto s2 = sample_surface(b, 30000, 42);
    CHECK_EQ(s1.size(), static_cast<size_t>(30000));
    bool same = true;
    for (size_t i = 0; i < s1.size(); ++i) same = same && s1[i].point == s2[i].point;
    CHECK(same);
    // Share of samples on the two faces normal to z: area 2 * (1 * 2) of 22.
    size_t on_z = 0;
    for (const auto& s : s1)
        if (std::fabs(std::fabs(s.point.z) - 1.5) < 1e-12) ++on_z;
    CHECK_NEAR(static_cast<double>(on_z) / 30000.0, 4.0 / 22.0, 0.01);
    CHECK(sample_surface(TriMesh{}, 10, 1).empty());
    CHECK_THROWS_CODE(surface_distance(TriMesh{}, b, 10, 1), ErrorCode::InvalidArgument);
}

TEST(json_writer_output) {
    JsonWriter w;
    w.begin_object();
    w.field("name", "part \"A\"\n");
    w.field("count", 3);
    w.field("ok", true);
    w.field("volume", 0.1);
    w.field("center", Vec3{1, -0.5, 1e-20});
    w.key("list").begin_array().value(1).value(2.5).null().end_array();
    w.key("empty").begin_object().end_object();
    w.field("bad", std::nan(""));
    w.end_object();
    std::string want =
        "{\n"
        "  \"name\": \"part \\\"A\\\"\\n\",\n"
        "  \"count\": 3,\n"
        "  \"ok\": true,\n"
        "  \"volume\": 0.1,\n"
        "  \"center\": [1, -0.5, 1e-20],\n"
        "  \"list\": [\n"
        "    1,\n"
        "    2.5,\n"
        "    null\n"
        "  ],\n"
        "  \"empty\": {},\n"
        "  \"bad\": null\n"
        "}\n";
    CHECK_EQ(w.str(), want);
    CHECK_EQ(JsonWriter::number(1.0 / 3.0), std::string("0.3333333333333333"));
    CHECK_EQ(JsonWriter::number(-0.0), std::string("0"));
    CHECK_EQ(JsonWriter::escape(std::string("\x01", 1)), std::string("\"\\u0001\""));
    JsonWriter bad;
    bad.begin_object();
    CHECK_THROWS_CODE(bad.value(1), ErrorCode::Internal);
}

TEST(version_string_matches_numbers) {
    std::string v = version();
    CHECK_EQ(v, std::to_string(SOLIDMESH_VERSION_MAJOR) + "." + std::to_string(SOLIDMESH_VERSION_MINOR) + "." +
                    std::to_string(SOLIDMESH_VERSION_PATCH));
}
