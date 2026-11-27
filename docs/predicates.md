# Exact geometric predicates

Mesh algorithms branch on questions like "is this point above or below that
plane?". Computed naively in floating point, the answer is wrong when the
point is close to the plane, and a wrong answer in one place contradicts a
right answer somewhere else: two faces disagree about whether they touch, a
cut curve fails to close, a triangulation folds over. solidmesh answers these
questions exactly for the coordinates it is given.

## The predicates

For points `a, b, c, d` in space,

```
orient3d(a, b, c, d) = det | ax - dx   ay - dy   az - dz |
                           | bx - dx   by - dy   bz - dz |
                           | cx - dx   cy - dy   cz - dz |
                     = (a - d) . ((b - d) x (c - d))
```

is positive when `d` lies below the plane through `a, b, c`, meaning on the
side opposite the normal `(b - a) x (c - a)`, negative when it lies above,
and zero when the four points are coplanar. Equivalently, it is six times
the signed volume of the tetrahedron `a b c d`, positive when `a, b, c` turn
counterclockwise as seen from `d`.

`orient2d(a, b, c)` is the 2D analogue: positive when `a, b, c` turn
counterclockwise. `incircle(a, b, c, d)` is positive when `d` lies inside
the circle through the counterclockwise triangle `a, b, c`; the triangulator
uses it for Delaunay edge flips.

Each returns a double whose sign is always correct. Its magnitude is an
approximation of the determinant, good enough to compare values from the
same configuration but not exact.

## How exactness is cheap

The approach is Shewchuk's adaptive predicates (Shewchuk, "Adaptive
Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates",
Discrete and Computational Geometry 18, 1997):

1. Evaluate the determinant in ordinary doubles, and bound its rounding
   error from the magnitudes of the terms. If the result is larger than the
   bound, its sign is right. This settles almost every call.
2. Otherwise recompute the leading terms exactly from the coordinate
   differences, assuming the differences themselves are exact, and check a
   tighter bound.
3. Otherwise add the first-order corrections from the rounding errors of the
   differences.
4. Otherwise compute the determinant exactly.

Exact values are **expansions**: sums of doubles whose magnitudes do not
overlap, so the sum represents a real number with no rounding at all. The
building blocks are error-free transformations: `two_sum(a, b)` returns `x`
and `y` with `x = fl(a + b)` and `x + y = a + b` exactly, and
`two_product(a, b)` does the same for products by splitting each factor
into two 26-bit halves (Dekker's method). Expansion sums, scaled sums and
products are built from these, with zero components dropped as they appear
so expansions stay short. `exact::Expansion` wraps them in a value type for
the rare code that needs it directly.

The bounds assume each operation is rounded once to the nearest double.
That rules out fused multiply-add, which skips a rounding, and anything that
reorders arithmetic. The makefile builds with `-ffp-contract=off`, and the
code must not be built with `-ffast-math`. On x86 the compiler must use SSE2
arithmetic rather than the x87 unit, which every 64-bit target does.

## Derived tests

Built from the predicates, `intersect.hpp` provides closed tests (touching
counts as intersecting) for segment against triangle and triangle against
triangle, and `classify_triangle_pair`, which the booleans rely on. For two
triangles it decides, exactly, one of:

- **disjoint**: the closed triangles share no point;
- **crossing**: they meet along a segment whose two ends are each an edge of
  one triangle passing strictly through the interior of the other. In this
  case it also says which two edges;
- **degenerate**: anything else that touches: coplanar overlap, an edge
  through an edge, a vertex on the other triangle.

Edge-through-triangle tests use the signs of `orient3d(u, v, p, q)` for the
segment `u v` and each edge `p q` of the other triangle (the Plucker
coordinate test), so no intersection point is ever computed to decide them.

## Where rounding comes back in

Intersection points themselves cannot be exact in doubles. A cut point is
computed by interpolating along the crossing edge, starting from the nearer
endpoint, with the interpolation parameter taken from the two `orient3d`
values. It is accurate to a few units in the last place of the coordinates,
but it is a rounded point.

Everything downstream is therefore careful about what it asks of cut
points. The triangulator treats points that lie on the same edge of a cut
triangle as collinear by construction, whatever their rounded coordinates
say, so no sliver can appear along the boundary. Decisions between points
that are not related this way use the exact predicates on the rounded
coordinates, and configurations that turn out degenerate after rounding are
refused with `Error(Degenerate)` rather than guessed at. See
[accuracy.md](accuracy.md) for what that means in practice.

## Tests

`tests/test_predicates.cpp` checks the predicates against a small
arbitrary-precision integer type (`tests/bigint.hpp`): every double is an
integer times a power of two, so a determinant of doubles can be computed
exactly in integers. The tests sweep points on and next to lines and planes,
including inputs one unit in the last place away, tiny and huge
magnitudes, and cases where the naive double formula gets the sign wrong.
