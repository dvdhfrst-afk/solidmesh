// Floating-point geometry helpers: distances, rays, solid angles.
#ifndef SOLIDMESH_GEOMETRY_HPP
#define SOLIDMESH_GEOMETRY_HPP

#include <cmath>

#include "solidmesh/mesh.hpp"
#include "solidmesh/vec.hpp"

namespace solidmesh {

constexpr double kPi = 3.14159265358979323846;

// Compensated (Neumaier) summation. Keeps sums of many small terms accurate
// to a few ulps, which matters for volumes that should come out exact.
class CompensatedSum {
public:
    void add(double v) {
        double t = sum_ + v;
        if (std::fabs(sum_) >= std::fabs(v)) comp_ += (sum_ - t) + v;
        else comp_ += (v - t) + sum_;
        sum_ = t;
    }
    double value() const { return sum_ + comp_; }

private:
    double sum_ = 0.0;
    double comp_ = 0.0;
};

double triangle_area(const Vec3& a, const Vec3& b, const Vec3& c);

// Closest point to p on the closed triangle abc (Ericson, "Real-Time
// Collision Detection", section 5.1.5).
Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

// Ray-triangle intersection (Moller-Trumbore). On a hit with t > t_min,
// writes the ray parameter and the barycentric coordinates of b and c.
bool ray_triangle(const Vec3& origin, const Vec3& dir, const Vec3& a, const Vec3& b,
                  const Vec3& c, double t_min, double* t, double* u, double* v);

// Signed solid angle of triangle abc seen from p (Van Oosterom and Strackee).
// Positive when p is on the back side of the triangle, so the solid angles of
// an outward-oriented closed surface sum to 4 pi at an inside point. The sign
// is decided with the exact orient3d predicate. Returns 0 when p is in the
// plane of the triangle but outside it; throws Error(Degenerate) when p lies
// on the triangle.
double signed_solid_angle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

// Generalized winding number of a closed, outward-oriented mesh at p: 1 inside,
// 0 outside, up to rounding. Throws Error(Degenerate) when p is on the surface.
double winding_number(const TriMesh& mesh, const Vec3& p);

// Smallest interior angle of triangle abc in radians (0 for degenerate ones).
double triangle_min_angle(const Vec3& a, const Vec3& b, const Vec3& c);

}  // namespace solidmesh

#endif
