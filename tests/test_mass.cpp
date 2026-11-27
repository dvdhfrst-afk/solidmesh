// Primitives, mass properties and transforms, checked against closed-form
// answers for the exact polyhedra the generators produce.
#include <cmath>
#include <vector>

#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/halfedge.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/random.hpp"
#include "solidmesh/transform.hpp"
#include "solidmesh/validate.hpp"
#include "testlib.hpp"

using namespace solidmesh;

namespace {

struct P2 {
    double rho, z;
};

// Volume of the solid swept by a closed profile polygon in the (rho, z)
// half-plane when it is revolved in n straight steps: each profile point
// traces a regular n-gon, so every cross section has n sin(2 pi / n) / 2 times
// the area of the swept circle's rho^2, which integrates to
// n sin(2 pi / n) times the first moment of the profile about the axis.
double revolve_volume(const std::vector<P2>& p, int n) {
    double moment = 0.0;
    for (size_t i = 0; i < p.size(); ++i) {
        const P2& a = p[i];
        const P2& b = p[(i + 1) % p.size()];
        moment += (a.rho + b.rho) * (a.rho * b.z - b.rho * a.z);
    }
    moment = std::fabs(moment) / 6.0;
    return n * std::sin(2.0 * kPi / n) * moment;
}

// Area of the same solid: each profile edge sweeps n planar trapezoids.
double revolve_area(const std::vector<P2>& p, int n) {
    double area = 0.0;
    double half = kPi / n;
    for (size_t i = 0; i < p.size(); ++i) {
        const P2& a = p[i];
        const P2& b = p[(i + 1) % p.size()];
        double dz = a.z - b.z, dr = (a.rho - b.rho) * std::cos(half);
        area += (a.rho + b.rho) * std::sin(half) * std::sqrt(dz * dz + dr * dr);
    }
    return n * area;
}

std::vector<P2> sphere_profile(double r, int rings) {
    std::vector<P2> p;
    for (int i = 0; i <= rings; ++i) {
        double t = kPi * i / rings;
        p.push_back({r * std::sin(t), r * std::cos(t)});
    }
    p.front().rho = 0.0;
    p.back().rho = 0.0;
    return p;
}

std::vector<P2> torus_profile(double big, double small, int n) {
    std::vector<P2> p;
    for (int j = 0; j < n; ++j) {
        double t = 2.0 * kPi * j / n;
        p.push_back({big + small * std::cos(t), small * std::sin(t)});
    }
    return p;
}

void check_mat_near(const Mat3& a, const Mat3& b, double tol) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) CHECK_NEAR(a.m[i][j], b.m[i][j], tol);
}

TriMesh unit_tetrahedron() {
    TriMesh m;
    m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    m.faces = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};
    return m;
}

}  // namespace

TEST(primitive_box_counts_and_exact_mass) {
    for (int d : {1, 2, 3, 5}) {
        TriMesh b = make_box({3, 4, 5}, d);
        CHECK_EQ(b.vertices.size(), static_cast<size_t>(6 * d * d + 2));
        CHECK_EQ(b.faces.size(), static_cast<size_t>(12 * d * d));
        ValidationReport r = validate_mesh(b);
        CHECK(r.is_solid());
        CHECK_EQ(r.euler, 2);
        MassProperties mp = mass_properties(b);
        CHECK_NEAR(mp.volume, 60.0, 1e-12);
        CHECK_NEAR(mp.area, 94.0, 1e-12);
        CHECK_NEAR(norm(mp.centroid), 0.0, 1e-14);
        // Ixx = V (h^2 + d^2) / 12 and so on.
        CHECK_NEAR(mp.inertia_centroid.m[0][0], 60.0 * (16 + 25) / 12.0, 1e-11);
        CHECK_NEAR(mp.inertia_centroid.m[1][1], 60.0 * (9 + 25) / 12.0, 1e-11);
        CHECK_NEAR(mp.inertia_centroid.m[2][2], 60.0 * (9 + 16) / 12.0, 1e-11);
        CHECK_NEAR(mp.inertia_centroid.m[0][1], 0.0, 1e-12);
        CHECK_NEAR(mp.inertia_centroid.m[1][2], 0.0, 1e-12);
    }
    Aabb bb = make_box({3, 4, 5}).bounds();
    CHECK(bb.lo == (Vec3{-1.5, -2, -2.5}));
    CHECK(bb.hi == (Vec3{1.5, 2, 2.5}));
}

TEST(primitive_uv_sphere_matches_revolved_polygon) {
    const int cases[][2] = {{3, 2}, {8, 4}, {32, 16}, {40, 21}};
    for (const auto& c : cases) {
        int n = c[0], m = c[1];
        TriMesh s = make_uv_sphere(1.75, n, m);
        CHECK_EQ(s.vertices.size(), static_cast<size_t>(n * (m - 1) + 2));
        CHECK_EQ(s.faces.size(), static_cast<size_t>(2 * n * (m - 1)));
        ValidationReport r = validate_mesh(s);
        CHECK(r.is_solid());
        CHECK_EQ(r.euler, 2);
        std::vector<P2> prof = sphere_profile(1.75, m);
        CHECK_REL(signed_volume(s), revolve_volume(prof, n), 1e-13);
        CHECK_REL(surface_area(s), revolve_area(prof, n), 1e-13);
    }
    // A fine sphere approaches the round one from inside.
    double v = signed_volume(make_uv_sphere(1.0, 128, 64));
    CHECK(v < 4.0 / 3.0 * kPi);
    CHECK_REL(v, 4.0 / 3.0 * kPi, 2e-3);
}

TEST(primitive_cylinder_exact_volume_area_and_inertia) {
    for (int n : {3, 4, 7, 24, 64}) {
        double r = 0.8, h = 2.5;
        TriMesh c = make_cylinder(r, h, n);
        CHECK_EQ(c.vertices.size(), static_cast<size_t>(2 * n + 2));
        CHECK_EQ(c.faces.size(), static_cast<size_t>(4 * n));
        CHECK(validate_mesh(c).is_solid());
        double th = 2.0 * kPi / n;
        double cap = 0.5 * n * r * r * std::sin(th);
        double side = n * 2.0 * r * std::sin(th / 2.0) * h;
        MassProperties mp = mass_properties(c);
        CHECK_REL(mp.volume, cap * h, 1e-13);
        CHECK_REL(mp.area, 2.0 * cap + side, 1e-13);
        CHECK_NEAR(norm(mp.centroid), 0.0, 1e-14);
        // Polar second moment of a regular n-gon of circumradius r.
        double polar = n * std::pow(r, 4) * std::sin(th) * (2.0 + std::cos(th)) / 12.0;
        CHECK_REL(mp.inertia_centroid.m[2][2], polar * h, 1e-12);
        CHECK_REL(mp.inertia_centroid.m[0][0], polar * h / 2.0 + cap * h * h * h / 12.0, 1e-12);
        CHECK_REL(mp.inertia_centroid.m[1][1], polar * h / 2.0 + cap * h * h * h / 12.0, 1e-12);
    }
}

TEST(primitive_torus_matches_revolved_polygon) {
    const int cases[][2] = {{3, 3}, {12, 6}, {48, 24}, {37, 11}};
    for (const auto& c : cases) {
        int big_n = c[0], small_n = c[1];
        TriMesh t = make_torus(3.0, 1.1, big_n, small_n);
        CHECK_EQ(t.vertices.size(), static_cast<size_t>(big_n * small_n));
        ValidationReport r = validate_mesh(t);
        CHECK(r.is_solid());
        CHECK_EQ(r.euler, 0);
        CHECK_EQ(r.genus, 1);
        std::vector<P2> prof = torus_profile(3.0, 1.1, small_n);
        CHECK_REL(signed_volume(t), revolve_volume(prof, big_n), 1e-13);
        CHECK_REL(surface_area(t), revolve_area(prof, big_n), 1e-13);
        // Pappus for the discrete revolve: the profile's centroid sits at the major radius.
        double profile_area = 0.5 * small_n * 1.1 * 1.1 * std::sin(2.0 * kPi / small_n);
        CHECK_REL(signed_volume(t), big_n * std::sin(2.0 * kPi / big_n) * 3.0 * profile_area, 1e-13);
    }
}

TEST(primitive_icosphere_vertices_on_sphere) {
    double prev = 0.0;
    for (int s = 0; s <= 4; ++s) {
        TriMesh ico = make_icosphere(2.5, s);
        size_t pow4 = static_cast<size_t>(1) << (2 * s);
        CHECK_EQ(ico.vertices.size(), 10 * pow4 + 2);
        CHECK_EQ(ico.faces.size(), 20 * pow4);
        for (const Vec3& v : ico.vertices) CHECK_NEAR(norm(v), 2.5, 1e-14);
        CHECK(validate_mesh(ico).is_solid());
        double v = signed_volume(ico);
        CHECK(v > prev);
        CHECK(v < 4.0 / 3.0 * kPi * 2.5 * 2.5 * 2.5);
        prev = v;
    }
    // The regular icosahedron: V = (5/12)(3 + sqrt 5) a^3 with edge a = R / sin(2 pi / 5).
    double a = 2.5 / std::sin(2.0 * kPi / 5.0);
    CHECK_REL(signed_volume(make_icosphere(2.5, 0)), 5.0 / 12.0 * (3.0 + std::sqrt(5.0)) * a * a * a, 1e-13);
    CHECK_REL(surface_area(make_icosphere(2.5, 0)), 5.0 * std::sqrt(3.0) * a * a, 1e-13);
}

TEST(primitive_rejects_bad_arguments) {
    CHECK_THROWS_CODE(make_box({1, 0, 1}), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_box({1, 1, 1}, 0), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_uv_sphere(-1.0), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_uv_sphere(1.0, 2, 8), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_uv_sphere(1.0, 8, 1), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_cylinder(1.0, std::nan(""), 8), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_torus(1.0, 1.0), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_torus(1.0, 0.5, 2, 8), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(make_icosphere(1.0, 9), ErrorCode::InvalidArgument);
}

TEST(mass_unit_tetrahedron_exact) {
    MassProperties mp = mass_properties(unit_tetrahedron());
    CHECK_NEAR(mp.volume, 1.0 / 6.0, 1e-16);
    CHECK_NEAR(mp.area, 1.5 + std::sqrt(3.0) / 2.0, 1e-15);
    CHECK_NEAR(mp.centroid.x, 0.25, 1e-16);
    CHECK_NEAR(mp.centroid.y, 0.25, 1e-16);
    CHECK_NEAR(mp.centroid.z, 0.25, 1e-16);
    // About the origin: integral of x^2 is 1/60 and of xy is 1/120.
    CHECK_NEAR(mp.inertia_origin.m[0][0], 2.0 / 60.0, 1e-16);
    CHECK_NEAR(mp.inertia_origin.m[0][1], -1.0 / 120.0, 1e-16);
    CHECK_NEAR(mp.inertia_origin.m[1][2], -1.0 / 120.0, 1e-16);
    // About the centroid: x^2 term 1/60 - V/16 = 1/160, xy term 1/120 - V/16 = -1/480.
    CHECK_NEAR(mp.covariance_centroid.m[0][0], 1.0 / 160.0, 1e-16);
    CHECK_NEAR(mp.covariance_centroid.m[0][1], -1.0 / 480.0, 1e-16);
    CHECK_NEAR(mp.inertia_centroid.m[2][2], 2.0 / 160.0, 1e-16);
}

TEST(mass_translation_and_parallel_axis) {
    TriMesh t = make_torus(2.0, 0.5, 24, 12);
    transform_mesh(t, Affine::rotation({1, 2, 3}, 33.0));
    MassProperties base = mass_properties(t);
    for (double far : {0.0, 10.0, 1e4, 1e6}) {
        TriMesh m = t;
        Vec3 shift{far, -0.5 * far, 0.25 * far + 1.0};
        transform_mesh(m, Affine::translation(shift));
        MassProperties mp = mass_properties(m);
        CHECK_REL(mp.volume, base.volume, 1e-10);
        CHECK_NEAR(distance(mp.centroid, base.centroid + shift), 0.0, 1e-9 * (1.0 + far));
        double scale = base.inertia_centroid.trace();
        check_mat_near(mp.inertia_centroid, base.inertia_centroid, 1e-8 * scale);
        // Steiner: I_origin = I_c + V (|c|^2 I - c c^T).
        Vec3 c = mp.centroid;
        Mat3 steiner = mp.inertia_centroid + (Mat3::identity() * dot(c, c) - Mat3::outer(c, c)) * mp.volume;
        double big = mp.inertia_origin.trace();
        check_mat_near(mp.inertia_origin, steiner, 1e-12 * big);
    }
}

TEST(mass_rotation_rotates_the_tensor) {
    TriMesh b = make_box({1, 2, 4});
    Affine rot = Affine::rotation({0.2, -0.5, 1.0}, 41.0);
    TriMesh r = b;
    transform_mesh(r, rot);
    MassProperties mb = mass_properties(b), mr = mass_properties(r);
    Mat3 expect = rot.linear * mb.inertia_centroid * rot.linear.transposed();
    check_mat_near(mr.inertia_centroid, expect, 1e-12);
    CHECK_NEAR(mr.principal_moments.x, mb.principal_moments.x, 1e-12);
    CHECK_NEAR(mr.principal_moments.y, mb.principal_moments.y, 1e-12);
    CHECK_NEAR(mr.principal_moments.z, mb.principal_moments.z, 1e-12);
    // Principal moments of the box, ascending.
    CHECK_NEAR(mb.principal_moments.x, 8.0 * (1 + 4) / 12.0, 1e-12);
    CHECK_NEAR(mb.principal_moments.y, 8.0 * (1 + 16) / 12.0, 1e-12);
    CHECK_NEAR(mb.principal_moments.z, 8.0 * (4 + 16) / 12.0, 1e-12);
    // The smallest moment is about the long axis, which the rotation moved.
    Vec3 axis = mr.principal_axes.col(0);
    Vec3 want = rot.apply_vector(Vec3{0, 0, 1});
    CHECK_NEAR(std::fabs(dot(axis, want)), 1.0, 1e-12);
}

TEST(mass_inside_out_is_negative) {
    TriMesh s = make_uv_sphere(1.0, 16, 8);
    TriMesh f = s;
    f.flip_orientation();
    MassProperties a = mass_properties(s), b = mass_properties(f);
    CHECK_NEAR(b.volume, -a.volume, 1e-15);
    CHECK_NEAR(b.area, a.area, 1e-15);
    CHECK_NEAR(distance(a.centroid, b.centroid), 0.0, 1e-15);
    MassProperties none = mass_properties(TriMesh{});
    CHECK_EQ(none.volume, 0.0);
    CHECK_EQ(none.area, 0.0);
}

TEST(mass_symmetric_eigen) {
    SplitMix64 rng(77);
    for (int n = 0; n < 200; ++n) {
        Mat3 a;
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j) a.m[i][j] = a.m[j][i] = rng.uniform(-3, 3);
        if (n % 10 == 0) a = Mat3::diagonal(2, 2, rng.uniform(-1, 1));  // repeated eigenvalue
        Vec3 w;
        Mat3 v;
        symmetric_eigen(a, &w, &v);
        CHECK(w.x <= w.y && w.y <= w.z);
        check_mat_near(v.transposed() * v, Mat3::identity(), 1e-13);
        for (int k = 0; k < 3; ++k) {
            Vec3 col = v.col(k);
            Vec3 lhs = a * col;
            CHECK_NEAR(distance(lhs, col * w[k]), 0.0, 1e-12);
        }
        CHECK_NEAR(w.x + w.y + w.z, a.trace(), 1e-12);
    }
}

TEST(transform_quarter_turns_are_exact) {
    Affine rz = Affine::rotation({0, 0, 1}, 90.0);
    CHECK(rz.apply(Vec3{1, 2, 3}) == (Vec3{-2, 1, 3}));
    Affine rx = Affine::rotation({1, 0, 0}, -270.0);
    CHECK(rx.apply(Vec3{1, 2, 3}) == (Vec3{1, -3, 2}));
    Affine ry = Affine::rotation({0, 1, 0}, 180.0);
    CHECK(ry.apply(Vec3{1, 2, 3}) == (Vec3{-1, 2, -3}));
    TriMesh b = make_box({1, 2, 3}, 2);
    TriMesh r = b;
    for (int k = 0; k < 4; ++k) transform_mesh(r, rz);
    CHECK(r.vertices == b.vertices);
    // A full turn about a skew axis comes back to rounding error.
    Affine skew = Affine::rotation({1, 1, 0.5}, 360.0);
    Vec3 p{0.3, -2, 7};
    CHECK_NEAR(distance(skew.apply(p), p), 0.0, 1e-14);
    // Rotations keep lengths and have determinant one.
    Affine any = Affine::rotation({-0.4, 0.1, 0.9}, 71.3);
    CHECK_NEAR(norm(any.apply(p)), norm(p), 1e-14);
    CHECK_NEAR(any.determinant(), 1.0, 1e-15);
    // Counterclockwise looking down the axis toward the origin.
    Vec3 q = Affine::rotation({0, 0, 1}, 30.0).apply(Vec3{1, 0, 0});
    CHECK(q.y > 0.0);
}

TEST(transform_composition_and_inverse) {
    Affine t = Affine::translation({1, 2, 3});
    Affine s = Affine::scaling({2, 2, 2});
    Vec3 p{1, 1, 1};
    CHECK((t * s).apply(p) == (Vec3{3, 4, 5}));
    CHECK((s * t).apply(p) == (Vec3{4, 6, 8}));
    Affine chain = Affine::rotation({0.3, 0.2, 1}, 25) * s * t * Affine::mirror(1);
    Affine inv;
    CHECK(chain.inverse(&inv));
    CHECK_NEAR(distance((inv * chain).apply(Vec3{5, -3, 2}), Vec3{5, -3, 2}), 0.0, 1e-13);
    Affine flat = Affine::scaling({1, 0, 1});
    CHECK(!flat.inverse(&inv));
}

TEST(transform_mirror_keeps_meshes_outward) {
    TriMesh c = make_cylinder(1.0, 2.0, 12);
    transform_mesh(c, Affine::translation({3, 0, 0}));
    double v = signed_volume(c);
    for (int axis = 0; axis < 3; ++axis) {
        TriMesh m = c;
        transform_mesh(m, Affine::mirror(axis));
        CHECK_NEAR(signed_volume(m), v, 1e-13);
        CHECK(validate_mesh(m).is_solid());
    }
    TriMesh n = c;
    transform_mesh(n, Affine::scaling({-1, 2, 0.5}));
    CHECK_NEAR(signed_volume(n), v, 1e-13);
    CHECK(validate_mesh(n).is_solid());
    TriMesh bad = c;
    CHECK_THROWS_CODE(transform_mesh(bad, Affine::scaling({1, 0, 1})), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(transform_mesh(bad, Affine::translation({std::nan(""), 0, 0})), ErrorCode::InvalidArgument);
}

TEST(transform_scaling_scales_mass_properties) {
    TriMesh s = make_icosphere(1.0, 2);
    MassProperties a = mass_properties(s);
    TriMesh e = s;
    transform_mesh(e, Affine::scaling({2, 3, 0.5}));
    MassProperties b = mass_properties(e);
    CHECK_REL(b.volume, a.volume * 3.0, 1e-13);
    // Second moments scale by the volume factor times the squared axis factors.
    CHECK_REL(b.covariance_centroid.m[0][0], a.covariance_centroid.m[0][0] * 3.0 * 4.0, 1e-12);
    CHECK_REL(b.covariance_centroid.m[1][1], a.covariance_centroid.m[1][1] * 3.0 * 9.0, 1e-12);
    CHECK_REL(b.covariance_centroid.m[2][2], a.covariance_centroid.m[2][2] * 3.0 * 0.25, 1e-12);
}
