// Vertex welding: merging vertices that sit at the same place.
#ifndef SOLIDMESH_WELD_HPP
#define SOLIDMESH_WELD_HPP

#include <cstddef>

#include "solidmesh/mesh.hpp"

namespace solidmesh {

struct WeldResult {
    size_t vertices_merged = 0;  // vertices removed by merging
    size_t faces_removed = 0;    // faces that collapsed (repeated a vertex) and were dropped
};

// Merges vertices closer than `tolerance` (Euclidean distance). A tolerance of
// zero merges only exactly equal positions (with -0.0 equal to 0.0).
//
// Merging is greedy in vertex order: each vertex joins the lowest-numbered
// earlier kept vertex within the tolerance, so the result does not depend on
// hashing or platform. Kept vertices keep their positions and relative order.
// Unused vertices are kept; call remove_unused_vertices for that.
WeldResult weld_vertices(TriMesh& mesh, double tolerance = 0.0);

}  // namespace solidmesh

#endif
