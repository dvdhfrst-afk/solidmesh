# Sample files

All sizes are in millimeters. Every number below is exact for the file as
written, and the tests check them.

## Parts

| file | what it is | known values |
|---|---|---|
| `cube.obj` | 10 mm cube written with quads | volume 1000, area 600, centroid (5, 5, 5) |
| `bracket.obj` | L bracket: 40 x 25 profile with 4 mm legs, 30 deep; hexagon and quad faces | volume 7320, area 4388, genus 0 |
| `sphere.stl` | binary STL, radius 20, 48 segments by 24 rings | 1106 vertices after welding, 2208 faces |
| `torus.obj` | major radius 30, minor radius 8, 48 by 24 segments | genus 1, volume 48 sin(2 pi/48) 30 (24/2) 8^2 sin(2 pi/24) |
| `peg.stl` | ASCII STL, 24-sided cylinder, radius 3, height 20 | volume 12 * 9 * sin(2 pi/24) * 20 |

`sphere.stl`, `torus.obj` and `peg.stl` were made with the command itself:

```sh
build/solidmesh make sphere --radius 20 --segments 48 --rings 24 -o examples/sphere.stl --name sphere_r20
build/solidmesh make torus --major-radius 30 --minor-radius 8 --segments 48 --minor-segments 24 -o examples/torus.obj
build/solidmesh make cylinder --radius 3 --height 20 --segments 24 -o examples/peg.stl --format stl-ascii --name peg
```

The sphere's coordinates went through 32-bit floats on the way into binary
STL, so its volume is the float mesh's, a little different from a freshly
made sphere.

## Broken meshes

Each fails `solidmesh check` in one particular way. Most are a 20 mm cube
from (0, 0, 0) to (20, 20, 20), whose volume when whole is 8000.

| file | problem |
|---|---|
| `broken/open_box.obj` | the two top triangles are missing: one square hole, 4 boundary edges |
| `broken/flipped_faces.obj` | the x = 20 side faces inward: 4 inconsistently oriented edges |
| `broken/inside_out.obj` | every face reversed: one inside-out shell, volume -8000 |
| `broken/duplicate_face.obj` | one face listed twice: a duplicate face and 3 non-manifold edges |
| `broken/t_junction.obj` | the front side uses a vertex in the middle of its bottom edge and the bottom does not: 3 boundary edges meeting at a T |
| `broken/split_vertices.obj` | each side has its own four corners: 24 vertices, every edge open |
| `broken/cracked.stl` | ASCII STL whose side corners along the top are 0.0002 off: welds only with `--weld-tol` |
| `broken/fin.obj` | an extra triangle hanging off the front bottom edge: a non-manifold edge |
| `broken/bowtie.obj` | two tetrahedra (volume 1000/6 each) sharing one vertex: a non-manifold vertex |
| `broken/overlap.obj` | two 20 mm cubes in one file that cross each other: self-intersections |
| `broken/sphere_holes.obj` | the radius 10 icosphere with 2 subdivisions (as `make icosphere --radius 10 --subdivisions 2`) with six separate faces removed: six triangular holes |

The removed faces of `sphere_holes.obj` are listed in a comment at the top
of the file. Put back, they give exactly the volume of the full icosphere.

## Point sets

Vertex-only OBJ files. `info` reads them as meshes with no faces.

| file | points | convex hull |
|---|---|---|
| `points/lattice.obj` | 5 x 5 x 5 grid, spacing 1 | the cube [0, 4]^3: volume 64, 8 corners |
| `points/duplicates.obj` | the corners of a 10 mm cube three times each, plus points on and inside it | volume 1000, 8 corners |
| `points/octahedron_faces.obj` | the octahedron \|x\| + \|y\| + \|z\| = 10 with 32 points on its faces and 12 on its edges | volume 4000/3, 6 corners |
| `points/flat.obj` | 41 points in the plane z = 2 | no volume |
| `points/collinear.obj` | 12 points on one line | no volume |

## Profiles

2D outlines as OBJ polylines (`l` lines). The mesh reader skips `l` lines
with a warning, so these load as vertices only.

| file | outline |
|---|---|
| `profiles/l_bracket.obj` | the bracket's L in the xy plane, area 244 |
| `profiles/washer.obj` | 32-gon of radius 15 with a 32-gon hole of radius 6; the hole runs clockwise |
| `profiles/knob.obj` | half section of a knob in the xz plane, closed along the z axis |

## Scripts

`enclosure.sh` builds an open electronics tray from primitives with
`make`, `transform`, `merge` and `boolean`, then checks it and reports its
mass in PLA. Run it from anywhere:

```sh
sh examples/enclosure.sh
```

It writes to `examples/out/`, which is ignored by git.

`tools/make_examples.py` regenerates the bracket, the cube, the broken
meshes, the point sets and the profiles.
