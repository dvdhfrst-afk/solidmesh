#include "solidmesh/mesh.hpp"

#include <algorithm>
#include <string>

#include "solidmesh/error.hpp"

namespace solidmesh {

Aabb TriMesh::bounds() const {
    Aabb box;
    for (const Vec3& v : vertices) box.expand(v);
    return box;
}

Vec3 TriMesh::face_normal(size_t face) const {
    const Vec3& a = corner(face, 0);
    const Vec3& b = corner(face, 1);
    const Vec3& c = corner(face, 2);
    return cross(b - a, c - a);
}

Vec3 TriMesh::face_unit_normal(size_t face) const { return normalized(face_normal(face)); }

double TriMesh::face_area(size_t face) const { return 0.5 * norm(face_normal(face)); }

Vec3 TriMesh::face_centroid(size_t face) const {
    return (corner(face, 0) + corner(face, 1) + corner(face, 2)) / 3.0;
}

void TriMesh::append(const TriMesh& other) {
    int offset = static_cast<int>(vertices.size());
    vertices.insert(vertices.end(), other.vertices.begin(), other.vertices.end());
    faces.reserve(faces.size() + other.faces.size());
    for (const Tri& t : other.faces) faces.push_back({t[0] + offset, t[1] + offset, t[2] + offset});
}

void TriMesh::flip_orientation() {
    for (Tri& t : faces) std::swap(t[1], t[2]);
}

size_t TriMesh::remove_unused_vertices() {
    std::vector<int> remap(vertices.size(), -1);
    for (const Tri& t : faces)
        for (int v : t) remap[static_cast<size_t>(v)] = 0;
    std::vector<Vec3> kept;
    kept.reserve(vertices.size());
    for (size_t i = 0; i < vertices.size(); ++i) {
        if (remap[i] < 0) continue;
        remap[i] = static_cast<int>(kept.size());
        kept.push_back(vertices[i]);
    }
    size_t removed = vertices.size() - kept.size();
    for (Tri& t : faces)
        for (int& v : t) v = remap[static_cast<size_t>(v)];
    vertices.swap(kept);
    return removed;
}

size_t TriMesh::remove_repeated_index_faces() {
    size_t before = faces.size();
    faces.erase(std::remove_if(faces.begin(), faces.end(),
                               [](const Tri& t) {
                                   return t[0] == t[1] || t[1] == t[2] || t[2] == t[0];
                               }),
                faces.end());
    return before - faces.size();
}

void TriMesh::check_indices() const {
    int n = static_cast<int>(vertices.size());
    for (size_t f = 0; f < faces.size(); ++f) {
        for (int v : faces[f]) {
            if (v < 0 || v >= n) {
                throw Error(ErrorCode::InvalidMesh,
                            "face " + std::to_string(f) + " uses vertex " + std::to_string(v) +
                                " but the mesh has " + std::to_string(n) + " vertices");
            }
        }
    }
}

std::vector<std::array<int, 2>> unique_edges(const TriMesh& mesh) {
    std::vector<std::array<int, 2>> edges;
    edges.reserve(mesh.faces.size() * 3);
    for (const Tri& t : mesh.faces) {
        for (int k = 0; k < 3; ++k) {
            int a = t[static_cast<size_t>(k)];
            int b = t[static_cast<size_t>((k + 1) % 3)];
            if (a == b) continue;
            edges.push_back({std::min(a, b), std::max(a, b)});
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    return edges;
}

}  // namespace solidmesh
