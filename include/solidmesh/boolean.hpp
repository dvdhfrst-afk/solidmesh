// Boolean operations (CSG) on closed triangle meshes.
//
// Both operands must be valid solids: closed, manifold, consistently oriented
// outward, without self-intersections. The operands must also be in general
// position with respect to each other: their surfaces may cross, but no
// vertex, edge or face of one may touch a vertex, edge or face of the other
// except by a clean transversal crossing. Shared or coplanar faces, touching
// edges and vertices lying on the other surface are detected exactly and
// refused with Error(Degenerate); the message says where.
//
// Method, in brief: candidate face pairs come from two bounding volume
// hierarchies; each pair is classified with exact predicates; every crossing
// edge-face pair gives one cut point, shared by all faces that contain it;
// each cut face is re-triangulated with its cut segments as constraints; the
// pieces of each surface are grouped into regions bounded by the
// intersection curves, and each region is labeled inside or outside the other
// solid with an exactly signed winding number; the regions an operation keeps
// are stitched into the result, which is validated before it is returned.
#ifndef SOLIDMESH_BOOLEAN_HPP
#define SOLIDMESH_BOOLEAN_HPP

#include <cstddef>
#include <string>

#include "solidmesh/mesh.hpp"

namespace solidmesh {

enum class BooleanOp { Union, Intersection, Difference };

const char* boolean_op_name(BooleanOp op);
// Accepts "union", "intersection" and "difference" (also "intersect", "subtract").
bool parse_boolean_op(const std::string& name, BooleanOp* op);

struct BooleanReport {
    size_t candidate_pairs = 0;     // face pairs whose boxes overlap
    size_t crossing_pairs = 0;      // face pairs whose surfaces cross
    size_t cut_points = 0;          // points on the intersection curves
    size_t cut_faces_a = 0;         // faces of the first operand that were split
    size_t cut_faces_b = 0;
    size_t regions_a = 0;           // surface regions of the first operand after cutting
    size_t regions_b = 0;
    size_t kept_faces_a = 0;        // output faces that came from the first operand
    size_t kept_faces_b = 0;
    size_t intersection_curves = 0; // closed loops of cut segments
};

// Computes a op b. Throws Error(InvalidMesh) when an operand is not a valid
// solid, Error(Degenerate) when the operands are not in general position, and
// Error(Internal) if the result fails validation.
TriMesh mesh_boolean(const TriMesh& a, const TriMesh& b, BooleanOp op,
                     BooleanReport* report = nullptr);

}  // namespace solidmesh

#endif
