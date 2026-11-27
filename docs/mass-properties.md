# Mass properties

`mass_properties(mesh)` returns the area, signed volume, centroid, second
moments and inertia tensor of a closed, consistently oriented mesh, for unit
density. Multiply volume and inertia by the density for mass and inertia of
a real part.

## Volume and centroid

By the divergence theorem, the solid bounded by a closed outward-oriented
surface is the signed sum of the tetrahedra formed by each face and any
fixed reference point `r`. For face `(a, b, c)`:

```
V_f = ((a - r) . ((b - r) x (c - r))) / 6
V   = sum of V_f
C   = r + sum of V_f (a + b + c - 3r) / 4  /  V
```

A face seen counterclockwise from outside contributes positively when `r`
is inside, and the contributions of faces seen from behind cancel the parts
outside, so the sum is the same for any `r`. An inside-out mesh gives the
negative volume.

solidmesh uses the center of the bounding box as `r`. With `r` at the
origin, a 1 mm part placed 1 km away loses about six digits to cancellation;
centered, it loses almost none. Sums use Neumaier's compensated summation, so
long sums of small terms do not lose bits either.

## Second moments

For one tetrahedron with vertices `p0..p3` relative to a point, the
integral of `x x^T` over its volume is

```
V / 20 * ( sum_i p_i p_i^T  +  s s^T ),   s = p0 + p1 + p2 + p3
```

Summing over the face tetrahedra (with `p0 = r`) gives the covariance
matrix `M = integral of (x - r)(x - r)^T dV`. The library then moves it to
the centroid, `M_c = M - V (C - r)(C - r)^T`, and forms the inertia tensor

```
I = trace(M_c) * Id  -  M_c
```

whose diagonal entries are `Ixx = integral of (y^2 + z^2) dV` and so on, and
whose off-diagonal entries are the negative products of inertia, such as
`Ixy = -integral of x y dV`. The tensor about the origin follows from the
parallel axis theorem, `I_o = I_c + V (|C|^2 Id - C C^T)`.

Principal moments and axes are the eigenvalues and eigenvectors of `I_c`,
found by cyclic Jacobi rotations, returned smallest first with the axes as
matrix columns.

## Known answers used by the tests

The generators make exact polyhedra, so the tests compare against the
polyhedra's own closed forms, not the round shapes they approximate:

- **Box** `w x h x d`: volume `w h d`, area `2 (w h + h d + d w)`,
  `Ixx = V (h^2 + d^2) / 12`.
- **Cylinder** with `n` sides, circumradius `r`, height `h`: the cross
  section is a regular `n`-gon of area `A = (n / 2) r^2 sin(2 pi / n)` and
  polar moment `J = n r^4 sin(2 pi / n) (2 + cos(2 pi / n)) / 12`. Volume
  `A h`, `Izz = J h`, `Ixx = Iyy = J h / 2 + A h^3 / 12`.
- **Solids of revolution in `n` steps** (UV sphere, torus): each point of
  the profile at distance `rho` from the axis sweeps a regular `n`-gon, so
  every cross section has `(n / 2) sin(2 pi / n)` times `rho^2` of area, and
  `V = n sin(2 pi / n) * integral over the profile of rho dA`. This is a
  discrete Pappus theorem: for the torus, `V = n sin(2 pi / n) * R * A_tube`.
  The swept faces are planar trapezoids, so the area is a sum over profile
  edges, `n (rho_i + rho_j) sin(pi / n) sqrt((z_i - z_j)^2 + (rho_i -
  rho_j)^2 cos^2(pi / n))`.
- **Unit right tetrahedron**: volume 1/6, centroid (1/4, 1/4, 1/4), about the
  origin `integral of x^2 = 1/60` and `integral of x y = 1/120`.

Rotating a part must rotate its inertia tensor as `R I R^T`, translating it
must leave `I_c` alone, and scaling by `(sx, sy, sz)` must scale `M_c[0][0]`
by `sx^3 sy sz`; the tests check all three.

## When the numbers mean something

Volume is only meaningful for a closed, consistently oriented surface.
`solidmesh mass` refuses anything else (exit status 4). `solidmesh info`
prints a volume for any mesh but marks it "not a closed solid" when it is
open. Self-intersecting meshes have a well-defined signed volume that counts
overlapping regions twice, which is rarely what you want; run `check` first.
