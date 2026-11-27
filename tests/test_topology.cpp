// Half-edge structure and validation.
#include <algorithm>

#include "solidmesh/halfedge.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/transform.hpp"
#include "solidmesh/validate.hpp"
#include "testlib.hpp"

using namespace solidmesh;

namespace {

TriMesh tetra() {
    TriMesh m;
    m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    m.faces = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};
    return m;
}

TriMesh shifted(TriMesh m, const Vec3& t) {
    transform_mesh(m, Affine::translation(t));
    return m;
}

}  // namespace

TEST(halfedge_cube_counts) {
    TriMesh cube = make_box({2, 2, 2});
    HalfEdgeMesh he(cube);
    CHECK_EQ(he.vertex_count(), 8);
    CHECK_EQ(he.face_count(), 12);
    CHECK_EQ(he.edge_count(), 18);
    CHECK_EQ(he.halfedge_count(), 36);
    CHECK(he.is_closed());
    CHECK(he.is_manifold());
    CHECK(he.is_consistently_oriented());
    CHECK_EQ(he.euler_characteristic(), 2);
    CHECK_EQ(he.connected_components(nullptr), 1);
    for (int h = 0; h < he.halfedge_count(); ++h) {
        int t = he.twin(h);
        CHECK(t != HalfEdgeMesh::kNone);
        CHECK_EQ(he.twin(t), h);
        CHECK_EQ(he.from(t), he.to(h));
        CHECK_EQ(he.next(he.prev(h)), h);
    }
}

TEST(halfedge_vertex_rings) {
    TriMesh s = make_uv_sphere(1.0, 12, 6);
    HalfEdgeMesh he(s);
    // The north pole has every vertex of the first ring as a neighbor, in order.
    std::vector<int> ring = he.vertex_neighbors(0);
    CHECK_EQ(ring.size(), static_cast<size_t>(12));
    std::vector<int> faces = he.vertex_faces(0);
    CHECK_EQ(faces.size(), static_cast<size_t>(12));
    std::vector<int> sorted = ring;
    std::sort(sorted.begin(), sorted.end());
    for (int k = 0; k < 12; ++k) CHECK_EQ(sorted[static_cast<size_t>(k)], k + 1);
    // Consecutive neighbors share a face, so they are adjacent on the ring.
    for (size_t k = 0; k < ring.size(); ++k) {
        int a = ring[k] - 1, b = ring[(k + 1) % ring.size()] - 1;
        CHECK((a + 1) % 12 == b || (b + 1) % 12 == a);
    }
}

TEST(halfedge_open_surface_boundary_loop) {
    TriMesh cube = make_box({1, 1, 1});
    cube.faces.erase(cube.faces.begin() + 4, cube.faces.begin() + 6);  // remove one square
    HalfEdgeMesh he(cube);
    CHECK(!he.is_closed());
    CHECK_EQ(he.boundary_edge_count(), 4);
    auto loops = he.boundary_loops();
    CHECK_EQ(loops.size(), static_cast<size_t>(1));
    CHECK_EQ(loops[0].size(), static_cast<size_t>(4));
    CHECK_EQ(he.euler_characteristic(), 1);
    // A boundary vertex's fan is complete: its neighbor count is faces + 1.
    int v = loops[0][0];
    CHECK_EQ(static_cast<int>(he.vertex_neighbors(v).size()), he.vertex_face_count(v) + 1);
}

TEST(halfedge_detects_nonmanifold_and_inconsistent_edges) {
    TriMesh m = tetra();
    m.faces.push_back({0, 1, 2});  // a third face on edges of the tetrahedron
    HalfEdgeMesh he(m);
    CHECK(he.nonmanifold_edge_count() >= 1);
    CHECK(!he.is_edge_manifold());

    TriMesh flipped = tetra();
    std::swap(flipped.faces[3][1], flipped.faces[3][2]);
    HalfEdgeMesh hf(flipped);
    CHECK_EQ(hf.inconsistent_edge_count(), 3);
    CHECK(!hf.is_consistently_oriented());
    CHECK(hf.is_closed());
}

TEST(halfedge_detects_nonmanifold_vertex) {
    // Two tetrahedra sharing only vertex 0.
    TriMesh a = tetra();
    TriMesh b = tetra();
    for (Vec3& v : b.vertices) v = -v;
    b.flip_orientation();  // the point reflection turned it inside out
    TriMesh m = a;
    int off = static_cast<int>(m.vertices.size());
    m.vertices.insert(m.vertices.end(), b.vertices.begin() + 1, b.vertices.end());
    for (Tri t : b.faces) {
        for (int& v : t) v = v == 0 ? 0 : v - 1 + off;
        m.faces.push_back(t);
    }
    HalfEdgeMesh he(m);
    CHECK(he.is_edge_manifold());
    CHECK_EQ(he.nonmanifold_vertices().size(), static_cast<size_t>(1));
    CHECK_EQ(he.nonmanifold_vertices()[0], 0);
    CHECK(!he.is_manifold());
    ValidationReport r = validate_mesh(m);
    CHECK_EQ(r.count(IssueKind::NonManifoldVertex), static_cast<size_t>(1));
    CHECK(!r.is_solid());
}

TEST(halfedge_components_and_torus_genus) {
    TriMesh two = make_box({1, 1, 1});
    two.append(shifted(make_box({1, 1, 1}), {3, 0, 0}));
    HalfEdgeMesh he(two);
    std::vector<int> group;
    CHECK_EQ(he.connected_components(&group), 2);
    CHECK_EQ(group[0], 0);
    CHECK_EQ(group.back(), 1);
    CHECK_EQ(he.euler_characteristic(), 4);

    TriMesh torus = make_torus(3.0, 1.0, 20, 10);
    ValidationReport r = validate_mesh(torus);
    CHECK(r.is_solid());
    CHECK_EQ(r.euler, 0);
    CHECK_EQ(r.genus, 1);
    CHECK_EQ(r.shells, 1);
}

TEST(validate_primitives_are_solid) {
    std::vector<TriMesh> meshes = {make_box({1, 2, 3}), make_box({1, 1, 1}, 5), make_uv_sphere(1, 16, 8),
                                   make_icosphere(1, 2), make_cylinder(1, 2, 10), make_torus(2, 0.5, 16, 8)};
    for (const TriMesh& m : meshes) {
        ValidationReport r = validate_mesh(m);
        CHECK(r.is_solid());
        CHECK(r.self_intersections_checked);
        CHECK_EQ(r.count(IssueKind::SelfIntersection), static_cast<size_t>(0));
        CHECK(r.volume > 0.0);
    }
}

TEST(validate_reports_each_problem_kind) {
    TriMesh m = tetra();
    m.faces.push_back({0, 0, 1});
    m.vertices.push_back({5, 5, 5});        // unused
    m.vertices.push_back({0, 0, 0});        // duplicate of vertex 0, unused
    m.vertices.push_back({2, 0, 0});
    m.faces.push_back({1, 6, 1});           // repeated index
    ValidationReport r = validate_mesh(m);
    CHECK_EQ(r.count(IssueKind::RepeatedIndex), static_cast<size_t>(2));
    // Vertex 6 is only used by the face that repeats an index, so it counts as unused.
    CHECK_EQ(r.count(IssueKind::IsolatedVertex), static_cast<size_t>(3));
    CHECK_EQ(r.count(IssueKind::DuplicateVertex), static_cast<size_t>(1));
    CHECK(!r.is_solid());

    TriMesh z = tetra();
    z.vertices.push_back({0.5, 0.5, 0.0});
    z.vertices.push_back({0.25, 0.75, 0.0});
    z.faces.push_back({1, 4, 5});  // collinear corners on the line x + y = 1
    ValidationReport rz = validate_mesh(z);
    CHECK_EQ(rz.count(IssueKind::ZeroArea), static_cast<size_t>(1));

    TriMesh d = tetra();
    d.faces.push_back({1, 3, 2});  // same vertices as face 3, opposite order
    ValidationReport rd = validate_mesh(d);
    CHECK_EQ(rd.count(IssueKind::DuplicateFace), static_cast<size_t>(1));

    TriMesh oob = tetra();
    oob.faces.push_back({0, 1, 9});
    ValidationReport ro = validate_mesh(oob);
    CHECK_EQ(ro.count(IssueKind::IndexOutOfRange), static_cast<size_t>(1));
    CHECK(!ro.is_solid());
}

TEST(validate_self_intersection_and_touching) {
    TriMesh a = make_box({2, 2, 2});
    TriMesh crossing = a;
    crossing.append(shifted(make_box({2, 2, 2}), {1.0, 0.5, 0.25}));
    ValidationReport r = validate_mesh(crossing);
    CHECK(r.count(IssueKind::SelfIntersection) > 0);
    CHECK(!r.is_solid());
    ValidationOptions quick;
    quick.check_self_intersections = false;
    ValidationReport rq = validate_mesh(crossing, quick);
    CHECK(!rq.self_intersections_checked);
    CHECK_EQ(rq.count(IssueKind::SelfIntersection), static_cast<size_t>(0));

    // Two separate cubes that only touch along a face plane are flagged too.
    TriMesh touching = a;
    touching.append(shifted(make_box({2, 2, 2}), {2, 0.5, 0.5}));
    CHECK(validate_mesh(touching).count(IssueKind::SelfIntersection) > 0);

    TriMesh apart = a;
    apart.append(shifted(make_box({2, 2, 2}), {2.5, 0, 0}));
    ValidationReport ra = validate_mesh(apart);
    CHECK(ra.is_solid());
    CHECK_EQ(ra.shells, 2);
}

TEST(validate_folded_neighbors_and_shared_vertex_overlap) {
    // Two faces on the same edge folded flat onto each other.
    TriMesh fold;
    fold.vertices = {{0, 0, 0}, {1, 0, 0}, {0.3, 1, 0}, {0.6, 0.8, 0}};
    fold.faces = {{0, 1, 2}, {1, 0, 3}};
    // Face 1 reversed would be consistent; here both lie on the same side of the edge.
    ValidationReport r = validate_mesh(fold);
    CHECK_EQ(r.count(IssueKind::SelfIntersection), static_cast<size_t>(1));
    // Sharing one corner, overlapping in the plane.
    TriMesh fan;
    fan.vertices = {{0, 0, 0}, {2, 0, 0}, {0, 2, 0}, {2, 1, 0}, {1, 2, 0}};
    fan.faces = {{0, 1, 2}, {0, 3, 4}};
    CHECK_EQ(validate_mesh(fan).count(IssueKind::SelfIntersection), static_cast<size_t>(1));
    // Sharing one corner, not overlapping.
    TriMesh apart;
    apart.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}};
    apart.faces = {{0, 1, 2}, {0, 3, 4}};
    CHECK_EQ(validate_mesh(apart).count(IssueKind::SelfIntersection), static_cast<size_t>(0));
}

TEST(validate_inside_out_and_cavities) {
    TriMesh cube = make_box({2, 2, 2});
    TriMesh inverted = cube;
    inverted.flip_orientation();
    ValidationReport r = validate_mesh(inverted);
    CHECK_EQ(r.count(IssueKind::InsideOut), static_cast<size_t>(1));
    CHECK(!r.is_solid());
    CHECK_NEAR(r.volume, -8.0, 1e-12);

    // A cube with an inward-facing inner cube is a hollow part, not an error.
    TriMesh hollow = cube;
    TriMesh cavity = make_box({1, 1, 1});
    cavity.flip_orientation();
    hollow.append(cavity);
    ValidationReport rh = validate_mesh(hollow);
    CHECK(rh.is_solid());
    CHECK_EQ(rh.shells, 2);
    CHECK_NEAR(rh.volume, 7.0, 1e-12);
    CHECK_EQ(rh.genus, 0);
}

TEST(validate_summary_text) {
    TriMesh cube = make_box({1, 1, 1});
    CHECK_EQ(validate_mesh(cube).summary(), std::string("no problems"));
    cube.faces.pop_back();
    std::string s = validate_mesh(cube).summary();
    CHECK(s.find("3 boundary edges") != std::string::npos);
    CHECK_EQ(validate_mesh(TriMesh{}).summary(), std::string("no faces"));
    CHECK(!validate_mesh(TriMesh{}).is_solid());
}
