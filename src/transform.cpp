#include "solidmesh/transform.hpp"

#include <cmath>

#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"

namespace solidmesh {

Affine Affine::translation(const Vec3& t) {
    Affine a;
    a.offset = t;
    return a;
}

Affine Affine::scaling(const Vec3& s) {
    Affine a;
    a.linear = Mat3::diagonal(s.x, s.y, s.z);
    return a;
}

namespace {

// cos and sin of an angle in degrees, exact at multiples of 90.
void cos_sin_degrees(double degrees, double* c, double* s) {
    double r = std::fmod(degrees, 360.0);
    if (r < 0.0) r += 360.0;
    if (r == 0.0) {
        *c = 1.0;
        *s = 0.0;
    } else if (r == 90.0) {
        *c = 0.0;
        *s = 1.0;
    } else if (r == 180.0) {
        *c = -1.0;
        *s = 0.0;
    } else if (r == 270.0) {
        *c = 0.0;
        *s = -1.0;
    } else {
        double a = degrees * kPi / 180.0;
        *c = std::cos(a);
        *s = std::sin(a);
    }
}

}  // namespace

Affine Affine::rotation(const Vec3& axis, double degrees) {
    double len = norm(axis);
    if (!(len > 0.0) || !std::isfinite(len) || !std::isfinite(degrees))
        throw Error(ErrorCode::InvalidArgument, "rotation needs a finite angle and a non-zero axis");
    double c, s;
    cos_sin_degrees(degrees, &c, &s);
    Affine a;
    // Exact matrices for the coordinate axes.
    if (axis.y == 0.0 && axis.z == 0.0) {
        if (axis.x < 0.0) s = -s;
        a.linear = Mat3::identity();
        a.linear.m[1][1] = c;
        a.linear.m[1][2] = -s;
        a.linear.m[2][1] = s;
        a.linear.m[2][2] = c;
        return a;
    }
    if (axis.x == 0.0 && axis.z == 0.0) {
        if (axis.y < 0.0) s = -s;
        a.linear = Mat3::identity();
        a.linear.m[0][0] = c;
        a.linear.m[0][2] = s;
        a.linear.m[2][0] = -s;
        a.linear.m[2][2] = c;
        return a;
    }
    if (axis.x == 0.0 && axis.y == 0.0) {
        if (axis.z < 0.0) s = -s;
        a.linear = Mat3::identity();
        a.linear.m[0][0] = c;
        a.linear.m[0][1] = -s;
        a.linear.m[1][0] = s;
        a.linear.m[1][1] = c;
        return a;
    }
    // Rodrigues' formula: R = c I + s [k]x + (1 - c) k k^T.
    Vec3 k = axis / len;
    double t = 1.0 - c;
    a.linear.m[0][0] = c + t * k.x * k.x;
    a.linear.m[0][1] = t * k.x * k.y - s * k.z;
    a.linear.m[0][2] = t * k.x * k.z + s * k.y;
    a.linear.m[1][0] = t * k.y * k.x + s * k.z;
    a.linear.m[1][1] = c + t * k.y * k.y;
    a.linear.m[1][2] = t * k.y * k.z - s * k.x;
    a.linear.m[2][0] = t * k.z * k.x - s * k.y;
    a.linear.m[2][1] = t * k.z * k.y + s * k.x;
    a.linear.m[2][2] = c + t * k.z * k.z;
    return a;
}

Affine Affine::mirror(int axis) {
    if (axis < 0 || axis > 2) throw Error(ErrorCode::InvalidArgument, "mirror axis must be x, y or z");
    Affine a;
    a.linear.m[axis][axis] = -1.0;
    return a;
}

bool Affine::inverse(Affine* out) const {
    Mat3 inv;
    if (!linear.inverse(inv)) return false;
    out->linear = inv;
    out->offset = -(inv * offset);
    return true;
}

Affine operator*(const Affine& a, const Affine& b) {
    Affine r;
    r.linear = a.linear * b.linear;
    r.offset = a.linear * b.offset + a.offset;
    return r;
}

void transform_mesh(TriMesh& mesh, const Affine& t) {
    double det = t.determinant();
    if (det == 0.0 || !std::isfinite(det) || !is_finite(t.offset))
        throw Error(ErrorCode::InvalidArgument, "the transform is singular or not finite");
    for (Vec3& v : mesh.vertices) v = t.apply(v);
    if (det < 0.0) mesh.flip_orientation();
}

}  // namespace solidmesh
