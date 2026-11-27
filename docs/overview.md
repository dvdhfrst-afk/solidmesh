# How solidmesh is put together

The library lives in `include/solidmesh/` (headers) and `src/` (sources) and
builds into one static library. The command in `cli/` is a thin layer over
it: every command parses its options, calls library functions and prints the
results. Nothing in the library prints or exits.

## Layers

From the bottom up:

| layer | headers | what it provides |
|---|---|---|
| numbers | `vec.hpp`, `random.hpp`, `error.hpp` | `Vec2`, `Vec3`, `Mat3`, `Aabb`; a seeded SplitMix64 generator; the `Error` type |
| exact arithmetic | `expansion.hpp`, `predicates.hpp` | floating-point expansions; `orient2d`, `orient3d` and `incircle` with exact signs |
| meshes | `mesh.hpp`, `halfedge.hpp` | the indexed `TriMesh`; a half-edge view with edge classification, boundary loops, components and Euler characteristic |
| geometry | `geometry.hpp`, `intersect.hpp`, `bvh.hpp` | closest points, ray hits, solid angles and winding numbers; exact segment and triangle intersection tests; a bounding volume hierarchy |
| analysis | `validate.hpp`, `mass.hpp`, `compare.hpp` | solid validation; volume, centroid and inertia; surface sampling and distances |
| construction | `primitives.hpp`, `transform.hpp`, `weld.hpp` | boxes, spheres, cylinders, tori; affine transforms; vertex welding |
| operations | `triangulate.hpp`, `boolean.hpp` | constrained triangulation of cut triangles; union, intersection and difference |
| files | `io.hpp`, `json.hpp` | OBJ, OFF and STL reading and writing; a JSON writer for reports |

`solidmesh.hpp` includes everything.

## The mesh type

`TriMesh` is deliberately plain: a vector of `Vec3` positions and a vector
of index triples. Faces are counterclockwise when seen from outside, so the
right-hand normal points out of the solid. Every function that needs more
structure builds it on demand:

- `HalfEdgeMesh` is a read-only view. Face `f` owns half-edges `3f`, `3f + 1`
  and `3f + 2`. Edges with two half-edges running in opposite directions are
  interior; one half-edge is a boundary; two running the same way are
  inconsistently oriented; three or more are non-manifold. Faces that repeat
  a vertex are skipped and left for validation to report.
- `TriangleBvh` copies the triangles into leaf order, so queries touch
  contiguous memory. It splits at the median of the longest axis of the
  centroid bounds, with ties broken by face index, so the tree and every
  query result are the same on every machine.

Neither keeps a pointer back into the mesh. Change the mesh and build a new
view.

## Errors

Library functions throw `solidmesh::Error`, which carries an `ErrorCode`:

| code | meaning | command exit status |
|---|---|---|
| `InvalidArgument` | a parameter is out of range | 2 |
| `Io` | a file could not be opened, read or written | 3 |
| `Parse` | a file's contents are malformed (the message has a line number) | 3 |
| `InvalidMesh` | an input is not a valid solid where one is required | 4 |
| `Degenerate` | the inputs are in a configuration the operation refuses | 5 |
| `Internal` | a result failed its own checks | 6 |

`Degenerate` is a normal outcome, not a crash: it is how booleans and the
triangulator say that the inputs touch in a way they do not handle.

## Determinism

The same inputs give byte-identical outputs. Nothing depends on hash order,
pointer values or threads. Random sampling uses SplitMix64 with an explicit
seed. The tests rely on this: they compare written files and printed numbers
directly.

## Tests

`make test` runs two suites:

- `tests/*.cpp` build into `build/run_tests`, a small self-contained runner.
  Results are checked against known answers: exact volumes of box booleans,
  closed-form volumes and areas of every primitive, the inclusion-exclusion
  identities for curved booleans, brute-force answers for every BVH query,
  and big-integer arithmetic for the predicates. `build/run_tests NAME`
  runs only the tests whose names contain `NAME`.
- `tests/cli_test.py` drives the `solidmesh` command against the samples and
  checks the files it writes with `tools/meshstat.py`, an independent pure
  Python reader.
