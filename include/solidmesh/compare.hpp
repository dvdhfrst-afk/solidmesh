// Comparing two meshes: surface sampling and distances between surfaces.
//
// Distances are measured from sample points on one surface to the closest
// point of the other. The samples are every vertex plus a fixed number of
// area-weighted random points, drawn from a seeded generator so the same
// inputs always give the same numbers. The largest sampled distance is a
// lower bound on the true one-sided Hausdorff distance; for meshes whose
// farthest points are vertices (as when one mesh is a scaled or moved copy of
// a convex part) it is exact.
#ifndef SOLIDMESH_COMPARE_HPP
#define SOLIDMESH_COMPARE_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "solidmesh/mesh.hpp"
#include "solidmesh/vec.hpp"

namespace solidmesh {

struct SurfaceSample {
    Vec3 point;
    int face = -1;
};

// Area-weighted random points on the surface (vertices not included).
// Faces with zero area are never chosen. Returns nothing for an empty mesh.
std::vector<SurfaceSample> sample_surface(const TriMesh& mesh, size_t count, uint64_t seed);

struct DistanceStats {
    size_t samples = 0;
    double max = 0.0;
    double mean = 0.0;
    double rms = 0.0;
    Vec3 worst;  // sample point where the maximum was found
};

// Distances from points of `from` (its vertices plus `samples` random
// points) to the surface of `to`. Throws Error(InvalidArgument) when either
// mesh has no faces.
DistanceStats surface_distance(const TriMesh& from, const TriMesh& to, size_t samples, uint64_t seed);

struct Comparison {
    DistanceStats a_to_b;
    DistanceStats b_to_a;
    double hausdorff = 0.0;  // larger of the two one-sided maxima
    double volume_a = 0.0;
    double volume_b = 0.0;
    double area_a = 0.0;
    double area_b = 0.0;
};

Comparison compare_meshes(const TriMesh& a, const TriMesh& b, size_t samples = 20000, uint64_t seed = 1);

}  // namespace solidmesh

#endif
