// Robust geometric predicates.
//
// orient2d and orient3d are adaptive exact predicates in the style of
// Shewchuk: a fast floating-point evaluation is used when its error bound
// proves the sign, and progressively more exact stages run only when needed.
// The sign of the returned value is always exactly right for the given double
// inputs; the magnitude is an approximation of the determinant.
//
// Conventions (same as Shewchuk's predicates):
//   orient2d(a, b, c) > 0  when a, b, c are in counterclockwise order.
//   orient3d(a, b, c, d) > 0 when d lies below the plane through a, b, c,
//       where "below" means a, b, c appear counterclockwise seen from above.
//       Equivalently orient3d = (a - d) . ((b - d) x (c - d)), so a point on
//       the side the normal (b - a) x (c - a) points to gives a negative value.
//   incircle(a, b, c, d) > 0 when d is inside the circle through a, b, c,
//       which must be in counterclockwise order.
#ifndef SOLIDMESH_PREDICATES_HPP
#define SOLIDMESH_PREDICATES_HPP

#include "solidmesh/vec.hpp"

namespace solidmesh {

double orient2d(const Vec2& a, const Vec2& b, const Vec2& c);
double orient3d(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d);
double incircle(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d);

// Plain floating-point versions without any error control. Useful for
// comparison and in places where a wrong sign is harmless.
double orient2d_fast(const Vec2& a, const Vec2& b, const Vec2& c);
double orient3d_fast(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d);

// Exact signs computed with full expansion arithmetic and no filter. These
// are slower reference implementations of the same determinants.
int orient2d_exact_sign(const Vec2& a, const Vec2& b, const Vec2& c);
int orient3d_exact_sign(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d);
int incircle_exact_sign(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d);

inline int sign_of(double v) { return (v > 0.0) - (v < 0.0); }
inline int orient2d_sign(const Vec2& a, const Vec2& b, const Vec2& c) {
    return sign_of(orient2d(a, b, c));
}
inline int orient3d_sign(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    return sign_of(orient3d(a, b, c, d));
}

// Projection of a 3D point to 2D by dropping one axis. The kept axes are in
// cyclic order (axis 0 keeps (y, z), axis 1 keeps (z, x), axis 2 keeps (x, y)),
// so a triangle whose normal has a positive component along the dropped axis
// stays counterclockwise.
inline Vec2 project_drop_axis(const Vec3& p, int axis) {
    switch (axis) {
        case 0: return {p.y, p.z};
        case 1: return {p.z, p.x};
        default: return {p.x, p.y};
    }
}

// Exact test: are three 3D points collinear (or coincident)?
bool collinear3d(const Vec3& a, const Vec3& b, const Vec3& c);

// Picks an axis to drop such that the projected triangle is non-degenerate,
// preferring the largest normal component. Returns -1 for collinear points.
int projection_axis(const Vec3& a, const Vec3& b, const Vec3& c);

}  // namespace solidmesh

#endif
