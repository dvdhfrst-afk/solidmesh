# Command reference

```text
solidmesh COMMAND [options] [files]
solidmesh help [COMMAND]
solidmesh --version
```

Options may be written `--name value` or `--name=value`. `--` ends the
options, so a file whose name starts with `-` can follow it. `-h` or
`--help` after a command prints its usage.

Commands that write a mesh take `-o PATH`; the format comes from the
extension unless `--format` is given. Status lines such as `wrote out.obj:
...` go to standard error, results to standard output, so output can be
piped. `-q` silences the status lines and reader warnings.

## Exit statuses

| status | meaning |
|---|---|
| 0 | success |
| 1 | the command ran and found problems: `check` on a mesh that is not a valid solid, `compare` beyond a limit |
| 2 | bad command line: unknown option, missing value, value out of range |
| 3 | a file could not be read, parsed or written; parse errors name the line |
| 4 | an input is not a valid solid where one is required (`boolean`, `mass`) |
| 5 | the inputs are in a configuration the operation refuses, such as touching boolean operands |
| 6 | internal error: a result failed its own checks |

## JSON output

`info`, `check`, `boolean`, `mass` and `compare` accept `--json`. The output
is one object, pretty-printed, with numbers written in the shortest form that
reads back to the same double. Keys are stable; new keys may be added.

## info

```text
usage: solidmesh info [options] FILE

Prints counts, topology, size, area and volume of a mesh. The topology
numbers come from the half-edge structure; self-intersections are not
searched for (use 'solidmesh check' for that).

options:
  --json            print the results as JSON
  --no-weld         keep STL triangle corners separate instead of merging them
  --weld-tol T      also merge vertices closer than T
  -q, --quiet       do not print reader warnings
```

## check

```text
usage: solidmesh check [options] FILE

Validates a mesh as a solid: indices, degenerate and duplicate faces,
open edges, non-manifold edges and vertices, inconsistent orientation,
inside-out shells and self-intersections (found with exact predicates).
Exits with status 0 when the mesh is a valid solid and 1 when it is not.
Unused and duplicate vertices are reported but do not fail the check.

options:
  --json                    print the report as JSON
  --no-self-intersections   skip the self-intersection search
  --max-issues N            examples to list per kind of problem (default 5)
  --no-weld, --weld-tol T   as for 'solidmesh info'
  -q, --quiet               do not print reader warnings
```

## convert

```text
usage: solidmesh convert [options] INPUT -o OUTPUT

Reads a mesh in one format and writes it in another. The output format
comes from the file extension (.obj, .off, .stl) unless --format is given;
STL output is binary unless the format is stl-ascii. STL input is welded
into an indexed mesh, so converting STL to OBJ recovers shared vertices.

options:
  -o, --output PATH   file to write
  --format F          obj, off, stl (binary), stl-binary or stl-ascii
  --name NAME         solid name stored in STL output (default solidmesh)
  --compact           drop unused vertices and faces that repeat a vertex
  --no-weld           keep STL triangle corners separate
  --weld-tol T        also merge vertices closer than T
  -q, --quiet         do not print reader warnings
```

## make

```text
usage: solidmesh make SHAPE [shape options] -o OUTPUT

Writes a closed, outward-oriented primitive centered on the origin.
Sizes are in model units. Curved shapes are polyhedra: their volume is
slightly below the round shape's and is reported exactly by 'info'.

shapes and their options (defaults in brackets):
  box, cube   --size X,Y,Z or --size S [1]   --divisions N [1]
  sphere      --radius R [1]   --segments N [32]   --rings N [16]
  icosphere   --radius R [1]   --subdivisions N [3]
  cylinder    --radius R [1]   --height H [2]   --segments N [32]
              (axis along z, from -H/2 to H/2)
  torus       --major-radius R [2]   --minor-radius r [0.5]
              --segments N [48]   --minor-segments N [24]
              (in the xy plane)

output options:
  -o, --output PATH   file to write
  --format F          obj, off, stl, stl-binary or stl-ascii
  --name NAME         STL solid name
  -q, --quiet         do not print the summary line
```

## transform

```text
usage: solidmesh transform INPUT [steps] -o OUTPUT

Applies transform steps in the order given on the command line. Each
step acts on the result of the steps before it, so '--rotate-z 90
--translate 10,0,0' turns the part and then moves it along x.
Rotations by multiples of 90 degrees about a coordinate axis are exact.
A mirror, or a scale with an odd number of negative factors, turns the
faces around as well so the result still faces outward.

steps:
  --translate X,Y,Z     move by the vector
  --scale S | X,Y,Z     scale about the origin
  --rotate-x DEG        rotate about the x axis (also --rotate-y, --rotate-z)
  --rotate AX,AY,AZ,DEG rotate about an axis through the origin
  --mirror x|y|z        reflect across the plane through the origin normal to the axis
  --center              move the bounding box center to the origin
  --drop                move the part so its lowest point sits on z = 0

options:
  -o, --output PATH, --format F, --name NAME   as for 'solidmesh convert'
  --no-weld, --weld-tol T, -q                  as for 'solidmesh convert'
```

## boolean

```text
usage: solidmesh boolean OP A B -o OUTPUT [options]

Combines two closed solids. OP is union, intersection or difference
(A minus B); intersect and subtract are accepted too.

Both inputs must be valid solids (see 'solidmesh check'), and they must
meet in general position: their surfaces may cross, but must not touch.
Shared or coplanar faces, edges lying on the other surface and vertices
on the other surface are found with exact arithmetic and refused with
exit status 5 and a message saying where. Moving or rotating one input
by a small amount resolves them. Inputs that are not valid solids give
exit status 4.

options:
  -o, --output PATH   file to write
  --stats             print what the operation did
  --json              print the statistics as JSON
  --format F, --name NAME, --no-weld, --weld-tol T, -q
                      as for 'solidmesh convert'
```

## mass

```text
usage: solidmesh mass [options] FILE

Prints volume, surface area, mass, centroid and the inertia tensor of a
closed solid, with its principal moments and axes. Inertia is about the
centroid unless --about-origin is given. Units follow the model: with
millimeters and a density in g/mm^3, mass is in grams and inertia in
g mm^2. The input must be closed and consistently oriented; open meshes
give exit status 4 because their volume means nothing.

options:
  --density D        mass per unit volume (default 1)
  --about-origin     report the inertia tensor about the coordinate origin
  --json             print the results as JSON
  --no-weld, --weld-tol T, -q   as for 'solidmesh info'
```

## compare

```text
usage: solidmesh compare [options] A B

Measures how far apart two surfaces are. Distances go from sample points
on one surface (all of its vertices plus area-weighted random points) to
the nearest point of the other, in both directions. The largest of these
is the sampled Hausdorff distance. The same seed always gives the same
samples. Also prints both volumes and areas and their differences.

options:
  --samples N         random points per surface (default 20000)
  --seed S            sampling seed (default 1)
  --max-distance D    exit with status 1 if the Hausdorff distance exceeds D
  --max-volume-change F
                      exit with status 1 if |V(B) - V(A)| / |V(A)| exceeds F
  --json              print the results as JSON
  --no-weld, --weld-tol T, -q   as for 'solidmesh info'
```

## merge

```text
usage: solidmesh merge [options] INPUT... -o OUTPUT

Writes several meshes into one file without combining their volumes:
the result simply holds all their faces. Use it to keep a part and its
fixtures together, or to build multi-shell test inputs. Use
'solidmesh boolean union' to fuse overlapping solids.

options:
  -o, --output PATH, --format F, --name NAME   as for 'solidmesh convert'
  --no-weld, --weld-tol T, -q                  as for 'solidmesh convert'
```
