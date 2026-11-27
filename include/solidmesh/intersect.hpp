// Exact intersection tests between segments and triangles in 3D.
//
// Every decision here is made with the exact predicates, so the answers are
// right for the given double coordinates, including touching and coplanar
// configurations. Only the intersection point coordinates are rounded.
#ifndef SOLIDMESH_INTERSECT_HPP
#define SOLIDMESH_INTERSECT_HPP

#include <array>

#include "solidmesh/vec.hpp"

namespace solidmesh {

using Triangle = std::array<Vec3, 3>;

// Is p inside or on the boundary of triangle abc? p must be coplanar with abc
// and abc must not be degenerate.
bool point_in_triangle_coplanar(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

// Do the closed segments pq and rs intersect? All four points must be coplanar.
bool segments_intersect_coplanar(const Vec3& p, const Vec3& q, const Vec3& r, const Vec3& s);

// Does the closed segment pq touch the closed triangle abc anywhere?
// abc must not be degenerate.
bool segment_intersects_triangle(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b,
                                 const Vec3& c);

// Do the closed triangles intersect anywhere (crossing, touching or
// overlapping)? Neither may be degenerate.
bool triangles_intersect(const Triangle& t1, const Triangle& t2);

// Classification of a triangle pair for mesh booleans.
//
// In general position two triangles either miss each other or cross
// transversally; the crossing is a segment whose two endpoints are each an edge
// of one triangle passing through the interior of the other. Anything else that
// touches (a vertex on the other triangle, edges meeting, coplanar overlap) is
// reported as Degenerate.
enum class PairKind { Disjoint, Crossing, Degenerate };

struct EdgeCrossing {
    int owner = 0;  // 0: an edge of the first triangle crosses the second; 1: the reverse
    int edge = 0;   // local edge k joins corners k and (k + 1) % 3 of the owning triangle
};

struct PairClassification {
    PairKind kind = PairKind::Disjoint;
    EdgeCrossing crossing[2];
};

PairClassification classify_triangle_pair(const Triangle& t1, const Triangle& t2);

// Point where segment uv meets the plane of triangle abc, and its parameter t
// in [0, 1] along uv. The endpoints must lie strictly on opposite sides.
Vec3 segment_plane_point(const Vec3& u, const Vec3& v, const Vec3& a, const Vec3& b,
                         const Vec3& c, double* t_out);

}  // namespace solidmesh

#endif
