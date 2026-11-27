// Boolean tests. Box results are checked against exact volumes and areas;
// curved operands are checked against the inclusion-exclusion identities,
// which hold exactly for the polyhedra whatever their resolution.
#include <cmath>

#include "solidmesh/boolean.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/halfedge.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/transform.hpp"
#include "solidmesh/validate.hpp"
#include "testlib.hpp"

using namespace solidmesh;

namespace {

TriMesh moved(TriMesh m, const Vec3& t) {
    transform_mesh(m, Affine::translation(t));
    return m;
}

TriMesh rotated(TriMesh m, const Vec3& axis, double deg) {
    transform_mesh(m, Affine::rotation(axis, deg));
    return m;
}

void check_solid(const TriMesh& m) {
    ValidationReport r = validate_mesh(m);
    CHECK(r.is_solid());
    if (!r.is_solid()) std::printf("    result problems: %s\n", r.summary().c_str());
}

int euler(const TriMesh& m) { return HalfEdgeMesh(m).euler_characteristic(); }

// Regular octahedron with vertices at distance s on the axes.
TriMesh octahedron(double s) {
    TriMesh m;
    m.vertices = {{s, 0, 0}, {-s, 0, 0}, {0, s, 0}, {0, -s, 0}, {0, 0, s}, {0, 0, -s}};
    m.faces = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4}, {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    return m;
}

}  // namespace

TEST(boolean_overlapping_boxes_exact_volumes) {
    // A = [-1, 1]^3; B = [0, 2] x [-0.5, 1.5] x [-0.75, 1.25].
    // Overlap = [0, 1] x [-0.5, 1] x [-0.75, 1] = 1 x 1.5 x 1.75 = 2.625.
    TriMesh a = make_box({2, 2, 2});
    TriMesh b = moved(make_box({2, 2, 2}), {1.0, 0.5, 0.25});
    BooleanReport rep;
    TriMesh u = mesh_boolean(a, b, BooleanOp::Union, &rep);
    TriMesh i = mesh_boolean(a, b, BooleanOp::Intersection);
    TriMesh d = mesh_boolean(a, b, BooleanOp::Difference);
    TriMesh e = mesh_boolean(b, a, BooleanOp::Difference);
    CHECK_NEAR(signed_volume(u), 13.375, 1e-12);
    CHECK_NEAR(signed_volume(i), 2.625, 1e-12);
    CHECK_NEAR(signed_volume(d), 5.375, 1e-12);
    CHECK_NEAR(signed_volume(e), 5.375, 1e-12);
    // Area of the intersection box: 2 (1*1.5 + 1.5*1.75 + 1.75*1) = 11.75.
    CHECK_NEAR(surface_area(i), 11.75, 1e-12);
    // Union area: 24 + 24 - 2 * 11.75 + 2 * (hidden overlap faces) ... checked by identity:
    // area(A u B) + area(A n B) = area(A) + area(B) for boxes in general position.
    CHECK_NEAR(surface_area(u) + surface_area(i), 48.0, 1e-11);
    for (const TriMesh* m : {&u, &i, &d, &e}) {
        check_solid(*m);
        CHECK_EQ(euler(*m), 2);
    }
    CHECK_EQ(rep.intersection_curves, static_cast<size_t>(1));
    CHECK(rep.cut_points > 0);
}

TEST(boolean_disjoint_and_nested_operands) {
    TriMesh a = make_box({2, 2, 2});
    TriMesh far = moved(make_box({1, 1, 1}), {5, 0, 0});
    TriMesh inner = moved(make_box({1, 1, 1}), {0.1, 0.2, 0.3});
    CHECK_NEAR(signed_volume(mesh_boolean(a, far, BooleanOp::Union)), 9.0, 1e-12);
    CHECK(mesh_boolean(a, far, BooleanOp::Intersection).empty());
    CHECK_NEAR(signed_volume(mesh_boolean(a, far, BooleanOp::Difference)), 8.0, 1e-12);
    TriMesh hollow = mesh_boolean(a, inner, BooleanOp::Difference);
    CHECK_NEAR(signed_volume(hollow), 7.0, 1e-12);
    ValidationReport r = validate_mesh(hollow);
    CHECK(r.is_solid());
    CHECK_EQ(r.shells, 2);
    CHECK_NEAR(signed_volume(mesh_boolean(a, inner, BooleanOp::Union)), 8.0, 1e-12);
    CHECK_NEAR(signed_volume(mesh_boolean(a, inner, BooleanOp::Intersection)), 1.0, 1e-12);
    CHECK(mesh_boolean(inner, a, BooleanOp::Difference).empty());
}

TEST(boolean_refuses_touching_and_coplanar_operands) {
    TriMesh a = make_box({2, 2, 2});
    // Shares the face x = 1.
    TriMesh touching = moved(make_box({2, 2, 2}), {2, 0, 0});
    CHECK_THROWS_CODE(mesh_boolean(a, touching, BooleanOp::Union), ErrorCode::Degenerate);
    // Coplanar faces at y = +-1 and z = +-1.
    TriMesh slid = moved(make_box({2, 2, 2}), {1, 0, 0});
    CHECK_THROWS_CODE(mesh_boolean(a, slid, BooleanOp::Union), ErrorCode::Degenerate);
    // Identical operands.
    CHECK_THROWS_CODE(mesh_boolean(a, a, BooleanOp::Intersection), ErrorCode::Degenerate);
    // A vertex of one exactly on a face of the other, and on an edge of the other.
    TriMesh tip = moved(octahedron(0.5), {1.5, 0.1, 0.2});
    CHECK_THROWS_CODE(mesh_boolean(a, tip, BooleanOp::Union), ErrorCode::Degenerate);
    TriMesh edge_tip = moved(octahedron(0.5), {1.5, 1.0, 0.2});
    CHECK_THROWS_CODE(mesh_boolean(a, edge_tip, BooleanOp::Union), ErrorCode::Degenerate);
    // Pushed in slightly, the same shape crosses cleanly.
    TriMesh dipped = moved(octahedron(0.5), {1.25, 0.1, 0.2});
    TriMesh u = mesh_boolean(a, dipped, BooleanOp::Union);
    check_solid(u);
    // The part of the octahedron inside x < 1 is a pyramid of height 0.25 with a
    // square base of diagonal 0.5: volume (0.5 * 0.5 / 2) * 0.25 / 3.
    CHECK_NEAR(signed_volume(mesh_boolean(a, dipped, BooleanOp::Intersection)), 0.125 * 0.25 / 3.0, 1e-14);
}

TEST(boolean_refuses_invalid_operands) {
    TriMesh a = make_box({2, 2, 2});
    TriMesh open = a;
    open.faces.pop_back();
    CHECK_THROWS_CODE(mesh_boolean(open, a, BooleanOp::Union), ErrorCode::InvalidMesh);
    TriMesh inside_out = a;
    inside_out.flip_orientation();
    CHECK_THROWS_CODE(mesh_boolean(a, inside_out, BooleanOp::Union), ErrorCode::InvalidMesh);
    CHECK_THROWS_CODE(mesh_boolean(TriMesh{}, a, BooleanOp::Union), ErrorCode::InvalidMesh);
}

TEST(boolean_spheres_satisfy_inclusion_exclusion) {
    TriMesh a = make_uv_sphere(1.0, 40, 20);
    TriMesh b = moved(rotated(make_uv_sphere(0.8, 36, 18), {0.3, 1, 0.2}, 17), {0.9, 0.13, 0.07});
    double va = signed_volume(a), vb = signed_volume(b);
    double aa = surface_area(a), ab = surface_area(b);
    TriMesh u = mesh_boolean(a, b, BooleanOp::Union);
    TriMesh i = mesh_boolean(a, b, BooleanOp::Intersection);
    TriMesh d = mesh_boolean(a, b, BooleanOp::Difference);
    TriMesh e = mesh_boolean(b, a, BooleanOp::Difference);
    double vu = signed_volume(u), vi = signed_volume(i), vd = signed_volume(d), ve = signed_volume(e);
    CHECK_REL(vu + vi, va + vb, 1e-12);
    CHECK_REL(vd + vi, va, 1e-12);
    CHECK_REL(ve + vi, vb, 1e-12);
    CHECK_REL(vu, vd + ve + vi, 1e-12);
    CHECK_REL(surface_area(u) + surface_area(i), aa + ab, 1e-12);
    CHECK(vi > 0.0);
    for (const TriMesh* m : {&u, &i, &d, &e}) {
        check_solid(*m);
        CHECK_EQ(euler(*m), 2);
    }
}

TEST(boolean_box_minus_cylinder_makes_a_hole) {
    // A 4 x 4 x 1 plate with a 24-sided prism through it: genus 1.
    TriMesh plate = make_box({4, 4, 1});
    TriMesh peg = moved(rotated(make_cylinder(0.75, 3.0, 24), {0, 0, 1}, 7.5), {0.13, -0.21, 0.05});
    TriMesh holed = mesh_boolean(plate, peg, BooleanOp::Difference);
    check_solid(holed);
    CHECK_EQ(euler(holed), 0);
    ValidationReport r = validate_mesh(holed);
    CHECK_EQ(r.genus, 1);
    // Hole volume = polygon area * plate thickness.
    double hole = 0.5 * 24 * 0.75 * 0.75 * std::sin(2.0 * 3.14159265358979323846 / 24) * 1.0;
    CHECK_NEAR(signed_volume(holed), 16.0 - hole, 1e-12);
}

TEST(boolean_torus_and_box) {
    TriMesh torus = make_torus(2.0, 0.6, 32, 16);
    TriMesh slab = moved(rotated(make_box({6, 6, 0.8}), {1, 0.2, 0}, 3), {0.05, 0.03, 0.31});
    double vt = signed_volume(torus), vs = signed_volume(slab);
    TriMesh u = mesh_boolean(torus, slab, BooleanOp::Union);
    TriMesh i = mesh_boolean(torus, slab, BooleanOp::Intersection);
    TriMesh d = mesh_boolean(torus, slab, BooleanOp::Difference);
    CHECK_REL(signed_volume(u) + signed_volume(i), vt + vs, 1e-12);
    CHECK_REL(signed_volume(d) + signed_volume(i), vt, 1e-12);
    check_solid(u);
    check_solid(i);
    check_solid(d);
    // The slab cuts the tube along two loops: the intersection is a ring (genus 1).
    CHECK_EQ(validate_mesh(i).genus, 1);
}

TEST(boolean_results_are_deterministic) {
    TriMesh a = make_uv_sphere(1.0, 24, 12);
    TriMesh b = moved(make_box({1.2, 1.1, 1.3}), {0.71, 0.33, 0.12});
    TriMesh r1 = mesh_boolean(a, b, BooleanOp::Difference);
    TriMesh r2 = mesh_boolean(a, b, BooleanOp::Difference);
    CHECK_EQ(r1.vertices.size(), r2.vertices.size());
    CHECK_EQ(r1.faces.size(), r2.faces.size());
    bool same = r1.vertices == r2.vertices && r1.faces == r2.faces;
    CHECK(same);
}
