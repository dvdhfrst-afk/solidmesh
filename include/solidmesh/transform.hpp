// Affine transforms of meshes.
#ifndef SOLIDMESH_TRANSFORM_HPP
#define SOLIDMESH_TRANSFORM_HPP

#include "solidmesh/mesh.hpp"
#include "solidmesh/vec.hpp"

namespace solidmesh {

// p -> linear * p + offset.
struct Affine {
    Mat3 linear = Mat3::identity();
    Vec3 offset;

    static Affine identity() { return Affine{}; }
    static Affine translation(const Vec3& t);
    static Affine scaling(const Vec3& s);
    // Rotation by `degrees` about `axis` through the origin, counterclockwise
    // looking down the axis toward the origin. Multiples of 90 degrees about
    // a coordinate axis are exact.
    static Affine rotation(const Vec3& axis, double degrees);
    // Reflection across the plane through the origin normal to the given axis (0, 1, 2).
    static Affine mirror(int axis);

    Vec3 apply(const Vec3& p) const { return linear * p + offset; }
    Vec3 apply_vector(const Vec3& v) const { return linear * v; }
    double determinant() const { return linear.determinant(); }
    bool inverse(Affine* out) const;
};

// Composition: (a * b).apply(p) == a.apply(b.apply(p)).
Affine operator*(const Affine& a, const Affine& b);

// Applies t to every vertex. A transform with negative determinant (a mirror)
// would turn the mesh inside out, so face orientation is flipped to keep
// normals pointing outward. Throws Error(InvalidArgument) for a singular or
// non-finite transform.
void transform_mesh(TriMesh& mesh, const Affine& t);

}  // namespace solidmesh

#endif
