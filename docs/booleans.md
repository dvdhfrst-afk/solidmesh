# Booleans

`mesh_boolean(a, b, op)` computes the union, intersection or difference of
two closed solids. From the command line:

```sh
solidmesh boolean union A B -o OUT
solidmesh boolean intersection A B -o OUT
solidmesh boolean difference A B -o OUT    # A minus B
```

## What the inputs must be

Each operand must be a valid solid: closed, edge- and vertex-manifold,
consistently oriented with normals pointing out, free of self-intersections
and of zero-area or repeated faces. `solidmesh check` tells you whether a
file qualifies. Operands with several shells are fine, including shells
nested inside each other (a hollow part), as long as each shell is itself
valid and they do not cross.

The two operands must also be in **general position** with respect to each
other. Their surfaces may cross, but only cleanly: wherever they meet, an
edge of one passes through the interior of a face of the other. These all
break general position and are refused:

- two faces in the same plane that overlap (a shared or coplanar face);
- an edge of one lying on a face or an edge of the other;
- a vertex of one lying on the other's surface, including on an edge or a
  vertex;
- identical operands.

The test is exact, so "lying on" means exactly, not approximately. A box
moved by exactly its width touches its copy; moved by the width plus one
unit in the last place, it does not.

Refusal is an `Error(Degenerate)` (exit status 5 from the command) whose
message names a face of each operand and a point near the contact. Moving or
rotating one operand slightly is usually enough: `transform --translate
0.01,0.003,0.002` or `--rotate 1,2,3,0.1`.

## How it works

1. **Candidate pairs.** A bounding volume hierarchy over each operand gives
   every face pair whose boxes overlap.
2. **Classification.** Each pair is classified exactly (see
   [predicates.md](predicates.md)): disjoint, crossing, or degenerate. One
   degenerate pair stops the operation.
3. **Cut points.** A crossing pair meets along a segment whose ends are each
   an edge of one triangle passing through the other. Each end is identified
   by the edge (as a vertex pair) and the face it passes through, so the
   faces on both sides of that edge, and the face it pierces, all refer to
   the same new vertex. Its position is interpolated once.
4. **Closed curves.** Every cut point must end exactly two segments; the
   segments then form closed intersection curves. The number of curves is
   reported.
5. **Splitting faces.** Each face that was cut is triangulated again, in the
   2D projection that drops its normal's largest axis, with the cut segments
   as constraints. Points on the face's edges come in order along each edge,
   and edges of neighboring faces are split at the same points, so the result
   stays watertight.
6. **Regions.** The pieces of each operand are grouped by flood fill across
   edges that are not on an intersection curve. Each region lies entirely
   inside or entirely outside the other solid.
7. **Labels.** A region is labeled with the generalized winding number of the
   other solid at the centroid of one of its largest pieces: about 1 inside,
   about 0 outside. Sample points where the winding number is undefined
   (exactly on the other surface) are skipped. Regions on the two sides of a
   curve must get opposite labels; a region no sample could settle gets its
   label from a neighbor, and a contradiction is reported as an internal
   error.
8. **Assembly.** Union keeps the outside regions of both, intersection the
   inside regions of both, difference the outside of `a` and the inside of
   `b`, with `b`'s faces turned around. The result is checked to be closed,
   manifold and consistently oriented before it is returned.

## What is exact and what is not

All the decisions in steps 2, 4 and 6 are exact or combinatorial. The cut
point positions in step 3 are rounded to doubles, so the result's new
vertices are within a few units in the last place of the true intersection.
For axis-aligned boxes whose coordinates are small binary fractions the cut
points come out exact, and so does the result; the tests rely on that to
check box volumes exactly (13.375 for the union of two offset 2 mm cubes,
for instance).

Volume and area of the result obey the inclusion-exclusion identities

```
V(A u B) + V(A n B) = V(A) + V(B)
V(A - B) + V(A n B) = V(A)
S(A u B) + S(A n B) = S(A) + S(B)
```

to rounding error, whatever the resolution of the inputs. The tests check
these to 1e-12 relative on spheres, tori and rotated boxes.

## Limits

- Inputs that touch are refused, not resolved. There is no symbolic
  perturbation; the operation says where the contact is and stops.
- Cut points very close to an edge of the face they lie in can round onto
  the wrong side of it. The triangulator detects that and the operation is
  refused with exit status 5, even though the exact inputs were in general
  position. This needs surfaces that cross within about 1e-15 relative of an
  edge.
- Very thin slivers, where two surfaces cross at a grazing angle, produce
  thin triangles in the result. They are valid but may be poor for further
  processing.
- Faces are re-triangulated only where they are cut; the rest of each
  operand is copied unchanged.
