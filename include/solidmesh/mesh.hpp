// Indexed triangle mesh: the interchange type of the library.
#ifndef SOLIDMESH_MESH_HPP
#define SOLIDMESH_MESH_HPP

#include <array>
#include <cstddef>
#include <vector>

#include "solidmesh/vec.hpp"

namespace solidmesh {

using Tri = std::array<int, 3>;

// A list of vertex positions and a list of triangles indexing them. Faces are
// oriented counterclockwise seen from outside, so the normal
// (b - a) x (c - a) points out of a solid.
struct TriMesh {
    std::vector<Vec3> vertices;
    std::vector<Tri> faces;

    size_t vertex_count() const { return vertices.size(); }
    size_t face_count() const { return faces.size(); }
    bool empty() const { return faces.empty(); }

    const Vec3& corner(size_t face, int k) const {
        return vertices[static_cast<size_t>(faces[face][static_cast<size_t>(k)])];
    }

    Aabb bounds() const;
    // Unnormalized normal (b - a) x (c - a); its length is twice the area.
    Vec3 face_normal(size_t face) const;
    Vec3 face_unit_normal(size_t face) const;
    double face_area(size_t face) const;
    Vec3 face_centroid(size_t face) const;

    // Appends another mesh, offsetting its indices.
    void append(const TriMesh& other);
    // Reverses the orientation of every face.
    void flip_orientation();
    // Removes vertices no face uses, keeping the order of the others.
    // Returns the number removed.
    size_t remove_unused_vertices();
    // Removes faces that use the same vertex index twice. Returns the number removed.
    size_t remove_repeated_index_faces();
    // Throws Error(InvalidMesh) if any face index is out of range.
    void check_indices() const;
};

// Every undirected edge of the mesh once, as (low, high) vertex index pairs,
// sorted.
std::vector<std::array<int, 2>> unique_edges(const TriMesh& mesh);

}  // namespace solidmesh

#endif
