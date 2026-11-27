// Primitive solids. Every generator returns a closed, manifold mesh oriented
// outward and centered on the origin, with the z axis as the axis of symmetry
// where there is one.
//
// The polyhedra are exact objects in their own right, so their volume and
// area have closed forms (see docs/mass-properties.md). For example the
// cylinder is a regular prism whose cross section has circumradius `radius`.
#ifndef SOLIDMESH_PRIMITIVES_HPP
#define SOLIDMESH_PRIMITIVES_HPP

#include "solidmesh/mesh.hpp"

namespace solidmesh {

// Axis-aligned box with the given edge lengths. Each face is split into a
// divisions x divisions grid of squares, two triangles each.
TriMesh make_box(const Vec3& size, int divisions = 1);

// Latitude-longitude sphere: `segments` vertices around each ring, `rings`
// bands from pole to pole (rings - 1 vertex rings plus two poles).
TriMesh make_uv_sphere(double radius, int segments = 32, int rings = 16);

// Subdivided icosahedron with every vertex on the sphere.
// subdivisions = 0 is the icosahedron (20 faces); each level multiplies by 4.
TriMesh make_icosphere(double radius, int subdivisions = 3);

// Regular prism along z from -height/2 to height/2. Caps are fans around a
// center vertex.
TriMesh make_cylinder(double radius, double height, int segments = 32);

// Torus around the z axis: tube center at distance `major_radius` from the
// axis, tube cross section a regular polygon of circumradius `minor_radius`.
TriMesh make_torus(double major_radius, double minor_radius, int segments = 48,
                   int minor_segments = 24);

}  // namespace solidmesh

#endif
