// Mass properties of closed triangle meshes.
//
// Volume, centroid and second moments come from the divergence theorem: the
// solid is the signed sum of the tetrahedra formed by each face and a fixed
// reference point. The reference point is the bounding box center, which
// keeps cancellation small for parts far from the origin. All quantities are
// for unit density; multiply by the density for mass and inertia.
#ifndef SOLIDMESH_MASS_HPP
#define SOLIDMESH_MASS_HPP

#include "solidmesh/mesh.hpp"
#include "solidmesh/vec.hpp"

namespace solidmesh {

struct MassProperties {
    double area = 0.0;
    double volume = 0.0;        // signed; negative for an inside-out mesh
    Vec3 centroid;              // center of volume
    Mat3 covariance_centroid;   // integral of (x - c)(x - c)^T over the solid
    Mat3 inertia_centroid;      // inertia tensor about the centroid, unit density
    Mat3 inertia_origin;        // inertia tensor about the coordinate origin, unit density
    Vec3 principal_moments;     // eigenvalues of inertia_centroid, ascending
    Mat3 principal_axes;        // matching unit eigenvectors as columns
};

double surface_area(const TriMesh& mesh);
double signed_volume(const TriMesh& mesh);
MassProperties mass_properties(const TriMesh& mesh);

// Eigen-decomposition of a symmetric 3x3 matrix by cyclic Jacobi rotations.
// Eigenvalues come back ascending, eigenvectors as the matching columns.
void symmetric_eigen(const Mat3& m, Vec3* values, Mat3* vectors);

// Inertia tensor from a second-moment (covariance) matrix C: trace(C) I - C.
Mat3 inertia_from_covariance(const Mat3& c);

}  // namespace solidmesh

#endif
