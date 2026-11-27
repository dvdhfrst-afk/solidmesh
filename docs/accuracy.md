# Accuracy and limits

This page says which answers are exact, which are rounded and by how much,
and what solidmesh does not do.

## Exact

- The signs of `orient2d`, `orient3d` and `incircle`, for any finite double
  inputs that do not overflow.
- Every topological decision: whether two triangles touch or cross, whether
  a vertex lies on a plane, which edges are boundary, non-manifold or
  inconsistently oriented, which faces self-intersect, which edge of a cut
  triangle a point is on.
- The Euler characteristic, genus, shell count and boundary loop count.
- Coordinates through OBJ, OFF and ASCII STL round trips.
- Rotations by multiples of 90 degrees about a coordinate axis, mirrors and
  translations by values that add without rounding.

## Rounded

- **Cut points** in booleans are interpolated in doubles. Their error is a
  few units in the last place of the coordinates.
- **Volume, area, centroid and inertia** are sums over faces with
  compensated summation about the bounding box center. Relative error is
  about `1e-15` times the number of faces for well-shaped parts; parts with
  huge cancellation (a thin shell far from its own center) lose more.
- **Winding numbers** are sums of solid angles in doubles. They are used
  only to tell inside (near 1) from outside (near 0), with wide margins.
- **Closest points and Hausdorff distances.** Closest points on triangles
  are computed in doubles. The Hausdorff distance reported by `compare` is
  the maximum over sample points, so it is a lower bound on the true
  distance. It is exact when the farthest points are vertices, as for
  meshes that differ by a translation or by scaling a convex part.
- **Binary STL** stores floats: about 7 significant digits.
- **Rotations by other angles** use `sin` and `cos` from the C library and
  are accurate to a few units in the last place.

## Limits

- Booleans need operands in general position. Coplanar faces, touching
  edges and vertices on the other surface are refused with a message, not
  resolved. See [booleans.md](booleans.md).
- A boolean can also be refused when the exact inputs were fine but a cut
  point rounds onto the wrong side of an edge it is within about `1e-15` of.
  Nudging one operand resolves it.
- There is no mesh repair beyond welding. `check` reports holes, flipped
  faces, duplicates and T-junctions precisely, but fixing them is up to the
  modeling tool that made the mesh.
- Only triangles are stored. Polygons are fan-triangulated on import, which
  is wrong for polygons that are not star-shaped from their first corner.
- Only meshes are handled: no curves, no exact curved surfaces, no
  parametric history. A sphere is a polyhedron, and its volume is the
  polyhedron's.
- Self-intersection checks and booleans run in one thread. Meshes of a few
  hundred thousand faces take seconds; tens of millions are out of reach in
  memory as well as time.
- Coordinates must be finite. Values beyond about `1e150` can overflow in
  the predicates' products.

## What the tests pin down

The suites check answers against things known independently of the code:

| quantity | reference | tolerance |
|---|---|---|
| predicate signs | big-integer determinants | exact |
| box boolean volumes and areas | hand-computed (13.375, 2.625, 5.375, 11.75) | 1e-12 absolute |
| curved boolean volumes and areas | inclusion-exclusion identities | 1e-12 relative |
| primitive volumes and areas | closed forms for the polyhedra | 1e-13 relative |
| inertia of boxes and cylinders | closed forms | 1e-12 relative |
| BVH pairs, ray hits, closest points | brute force over all faces | exact sets, 1e-12 |
| file round trips | the original mesh | exact (float for binary STL) |
| written files | an independent Python reader | 1e-12 |
| enclosure walkthrough volume | 30272 - 512 sin(pi/16) - 163.84 sin(pi/8) | 1e-8 absolute |
