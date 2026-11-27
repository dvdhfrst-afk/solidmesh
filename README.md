# solidmesh

solidmesh is a small C++17 library and command-line tool for triangle meshes
of solid parts: the kind of model you send to a 3D printer or use to design
an enclosure. It reads and writes OBJ, OFF and STL, tells you whether a mesh
is a valid closed solid (and exactly what is wrong when it is not), computes
volume, area, centroid and inertia, generates primitives, transforms parts,
and combines solids with union, intersection and difference.

Geometric decisions are made with adaptive exact predicates, so answers do
not depend on rounding luck. Booleans work for inputs in general position and
refuse touching or coplanar configurations with a clear message instead of
producing a broken mesh.

It has no dependencies beyond a C++17 compiler, the standard library and GNU
make. The test scripts and helper tools need Python 3.9 or newer, also with
nothing to install.

## Building

```sh
make            # builds build/libsolidmesh.a and build/solidmesh
make test       # builds everything and runs the unit and command-line tests
```

The build uses `-ffp-contract=off`, because the exact predicates rely on
plain IEEE double rounding. Do not build with `-ffast-math`. Override the
compiler with `make CXX=clang++` and the Python used by the tests with
`make test PYTHON=python3.11`.

## A walk through the samples

The `examples/` folder holds sample parts, broken meshes, point sets and 2D
outlines; [examples/README.md](examples/README.md) lists them with their
known volumes. All commands below run from the repository root after `make`.

**Look at a part.** `info` prints counts, topology, size, area and volume:

```console
$ build/solidmesh info examples/bracket.obj
file:           examples/bracket.obj
format:         OBJ
polygons:       8 split into triangles
vertices:       12
faces:          20
edges:          30
shells:         1
euler:          2
genus:          0
closed:         yes
manifold:       yes
oriented:       yes
bounds:         0 0 0  to  40 30 25
size:           40 x 30 x 25
area:           4388
volume:         7320
centroid:       13.80327869 15 6.303278689
edge length:    min 4, mean 27.18040221, max 50
min angle:      5.710593137 degrees
```

The bracket is an L-shaped profile of area 244 mm^2 extruded 30 mm, so 7320
mm^3 is exact. Add `--json` to any inspection command for machine-readable
output.

**Check a mesh before printing it.** `check` runs every validation, including
an exact self-intersection search, and exits with status 1 when the mesh is
not a valid solid:

```console
$ build/solidmesh check examples/broken/open_box.obj
examples/broken/open_box.obj: 8 vertices, 10 faces, 1 shell
  4 boundary edges
    edge 4-5 near 10 0 20
    edge 4-6 near 0 10 20
    edge 5-7 near 20 10 20
    edge 6-7 near 10 20 20
not a valid solid: 4 boundary edges
```

The other files in `examples/broken/` show flipped faces, an inside-out
shell, a duplicate face, a T-junction, a non-manifold edge and vertex,
crossing shells and a sphere with holes.

**Weld a sloppy export.** STL stores every triangle with its own corners;
solidmesh merges exactly equal corners on import. `cracked.stl` was written
with corners a fraction of a micrometer apart, so it needs a tolerance:

```console
$ build/solidmesh check examples/broken/cracked.stl | tail -1
not a valid solid: 24 boundary edges, 4 non-manifold vertices, 4 self-intersecting face pairs
$ build/solidmesh check --weld-tol 0.001 examples/broken/cracked.stl
examples/broken/cracked.stl: 8 vertices, 12 faces, 1 shell
ok: closed, manifold, outward-oriented solid, volume 8000, genus 0
```

**Mass and inertia.** With millimeters and a density in g/mm^3 (PLA is about
0.00124), `mass` reports grams and g mm^2:

```console
$ build/solidmesh mass examples/bracket.obj --density 0.00124
volume:         7320
area:           4388
density:        0.00124
mass:           9.0768
centroid:       13.80327869 15 6.303278689
...
```

**Build a part from primitives.** `examples/enclosure.sh` makes an open
electronics tray: an 80 x 60 x 40 mm box hollowed from the top, with a cable
hole through the front wall and four screw holes through the floor. Each step
is an ordinary command:

```sh
build/solidmesh make box --size 80,60,40 -o shell.obj
build/solidmesh make box --size 76,56,40 -o pocket.obj
build/solidmesh transform pocket.obj --translate 0,0,2 -o pocket.obj
build/solidmesh boolean difference shell.obj pocket.obj -o tray.obj
```

Run the whole script with `sh examples/enclosure.sh`; it writes to
`examples/out/` and ends with a closed tray of genus 5 whose volume,
30109.4149 mm^3, matches the value worked out by hand at the bottom of the
script.

**Booleans refuse touching inputs.** Two boxes that share a face are not in
general position. solidmesh finds that exactly and says where:

```console
$ build/solidmesh make box --size 20 -o a.obj
$ build/solidmesh make box --size 20 -o b.obj
$ build/solidmesh transform b.obj --translate 20,0,0 -o b.obj
$ build/solidmesh boolean union a.obj b.obj -o ab.obj
solidmesh boolean: the operands touch without crossing cleanly near (10, 0, 0)
(face 0 of the first operand, face 2 of the second): shared or coplanar faces,
touching edges, or a vertex lying on the other surface. Booleans need operands
in general position; move or rotate one of them slightly and try again
$ echo $?
5
```

(The message is one line; it is wrapped here.)

Moving one box by a small amount (`--translate 19.9,0.3,0.2`) gives a clean
union. See [docs/booleans.md](docs/booleans.md) for what counts as general
position.

**Compare two meshes.** `compare` samples both surfaces and reports the
volume change and the sampled Hausdorff distance, with optional limits that
set the exit status:

```console
$ build/solidmesh make sphere --radius 20 --segments 24 --rings 12 -o coarse.obj
$ build/solidmesh compare examples/sphere.stl coarse.obj --max-distance 0.5
volume A:       33271.77127
volume B:       32564.41889
volume change:  -707.3523829 (2.125983547%)
area A:         5008.624989
area B:         4955.096488
A to B:         max 0.3378760405, mean 0.1412568377, rms 0.1568893586 over 21106 points
B to A:         max 0.335201641, mean 0.1393249471, rms 0.1546933216 over 20266 points
hausdorff:      0.3378760405
```

The coarse sphere has a quarter of the faces and stays within 0.34 mm of the
fine one, so the command exits with status 0.

## Commands

| command | what it does |
|---|---|
| `info` | counts, topology, bounds, area, volume, edge lengths and angles |
| `check` | full validation as a solid; exit 1 when it is not one |
| `convert` | OBJ, OFF, STL ASCII and binary, with welding options |
| `make` | box, sphere, icosphere, cylinder, torus |
| `transform` | translate, scale, rotate, mirror, center, drop to z = 0, in order |
| `boolean` | union, intersection, difference of two solids |
| `mass` | volume, mass, centroid, inertia tensor, principal axes |
| `compare` | volumes and sampled surface distances between two meshes |
| `merge` | several meshes into one file, without fusing them |

`solidmesh help COMMAND` prints every option. [docs/cli.md](docs/cli.md) is
the full reference, including exit statuses.

## Using the library

```cpp
#include "solidmesh/solidmesh.hpp"

using namespace solidmesh;

int main() {
    TriMesh plate = make_box({40, 30, 3});
    TriMesh peg = make_cylinder(2.5, 10, 32);
    transform_mesh(peg, Affine::translation({8.25, 4.5, 0.0}));
    TriMesh drilled = mesh_boolean(plate, peg, BooleanOp::Difference);
    MassProperties mp = mass_properties(drilled);
    write_mesh("plate.stl", drilled);
    return mp.volume > 0 ? 0 : 1;
}
```

Link against `build/libsolidmesh.a` with `-Iinclude`. Errors are reported by
throwing `solidmesh::Error`, whose `code()` says what kind of failure it was.

## Documentation

- [docs/overview.md](docs/overview.md): how the library is put together
- [docs/predicates.md](docs/predicates.md): exact orientation tests and expansion arithmetic
- [docs/booleans.md](docs/booleans.md): how booleans work and what they refuse
- [docs/mass-properties.md](docs/mass-properties.md): the volume, centroid and inertia formulas
- [docs/file-formats.md](docs/file-formats.md): what is read and written, and how
- [docs/accuracy.md](docs/accuracy.md): what is exact, what is rounded, and known limits
- [docs/cli.md](docs/cli.md): command reference

## License

MIT. See [LICENSE](LICENSE).
