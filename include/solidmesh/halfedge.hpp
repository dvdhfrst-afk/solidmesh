// Half-edge view of a triangle mesh, for adjacency queries and topology checks.
//
// The structure is built once from a TriMesh and is read-only. Face f owns
// half-edges 3f, 3f+1 and 3f+2, which run a->b, b->c and c->a for the face
// (a, b, c). Twins are linked only across edges shared by exactly two faces
// that traverse the edge in opposite directions; every other edge keeps
// kNone twins and is counted as boundary, non-manifold or inconsistently
// oriented.
#ifndef SOLIDMESH_HALFEDGE_HPP
#define SOLIDMESH_HALFEDGE_HPP

#include <array>
#include <vector>

#include "solidmesh/mesh.hpp"

namespace solidmesh {

class HalfEdgeMesh {
public:
    static constexpr int kNone = -1;

    struct HalfEdge {
        int to = kNone;    // vertex the half-edge points to
        int next = kNone;  // next half-edge in the same face
        int prev = kNone;  // previous half-edge in the same face
        int twin = kNone;  // opposite half-edge in the neighboring face, or kNone
        int face = kNone;  // face that owns the half-edge
        int edge = kNone;  // index into edges()
    };

    // How the faces around one undirected edge are arranged.
    enum class EdgeKind {
        Interior,      // two faces, opposite directions
        Boundary,      // one face
        Inconsistent,  // two faces traversing the edge the same way
        NonManifold    // three or more faces
    };

    struct Edge {
        int v0 = kNone;  // lower vertex index
        int v1 = kNone;  // higher vertex index
        int first = 0;   // first entry in edge_halfedges()
        int count = 0;   // number of half-edges on this edge
        EdgeKind kind = EdgeKind::Boundary;
    };

    // Faces that repeat a vertex index are skipped (they have no half-edges);
    // run validation first to see them. Indices must be in range.
    explicit HalfEdgeMesh(const TriMesh& mesh);

    int vertex_count() const { return vertex_count_; }
    int face_count() const { return face_count_; }
    int halfedge_count() const { return static_cast<int>(he_.size()); }
    int edge_count() const { return static_cast<int>(edges_.size()); }

    const HalfEdge& halfedge(int h) const { return he_[static_cast<size_t>(h)]; }
    int from(int h) const { return halfedge(halfedge(h).prev).to; }
    int to(int h) const { return halfedge(h).to; }
    int twin(int h) const { return halfedge(h).twin; }
    int next(int h) const { return halfedge(h).next; }
    int prev(int h) const { return halfedge(h).prev; }
    bool face_skipped(int f) const { return skipped_[static_cast<size_t>(f)] != 0; }

    const std::vector<Edge>& edges() const { return edges_; }
    // Half-edges grouped by edge: edges()[e] owns entries [first, first + count).
    const std::vector<int>& edge_halfedges() const { return edge_he_; }

    // An outgoing half-edge of v; on a boundary vertex it is the one whose
    // twin is missing, so rotating from it visits the whole fan. kNone when
    // no face uses v.
    int vertex_halfedge(int v) const { return vertex_he_[static_cast<size_t>(v)]; }
    // Number of faces that use v.
    int vertex_face_count(int v) const { return vertex_faces_[static_cast<size_t>(v)]; }

    int boundary_edge_count() const { return boundary_edges_; }
    int nonmanifold_edge_count() const { return nonmanifold_edges_; }
    int inconsistent_edge_count() const { return inconsistent_edges_; }
    // Vertices whose faces form more than one fan (for example two cones
    // touching at their tips). Only meaningful where the edges are manifold.
    const std::vector<int>& nonmanifold_vertices() const { return nonmanifold_vertices_; }
    int isolated_vertex_count() const { return isolated_vertices_; }
    int referenced_vertex_count() const { return vertex_count_ - isolated_vertices_; }

    bool is_closed() const { return boundary_edges_ == 0; }
    bool is_edge_manifold() const { return nonmanifold_edges_ == 0; }
    bool is_manifold() const { return nonmanifold_edges_ == 0 && nonmanifold_vertices_.empty(); }
    bool is_consistently_oriented() const { return inconsistent_edges_ == 0; }

    // V - E + F over the vertices that faces use.
    int euler_characteristic() const;

    // Neighbors of v in rotation order around it (complete for manifold vertices).
    std::vector<int> vertex_neighbors(int v) const;
    // Faces around v in rotation order (complete for manifold vertices).
    std::vector<int> vertex_faces(int v) const;

    // Boundary loops as vertex sequences. The faces lie to the left of each
    // loop's direction, so a hole in an outward-oriented surface runs clockwise
    // seen from outside.
    std::vector<std::vector<int>> boundary_loops() const;

    // Groups faces connected through shared edges. Writes the group of every
    // face to `face_group` (when given) and returns the number of groups.
    // Groups are numbered in order of their lowest face index.
    int connected_components(std::vector<int>* face_group) const;

private:
    int rotate(int h) const;  // next outgoing half-edge around from(h), or kNone

    int vertex_count_ = 0;
    int face_count_ = 0;
    std::vector<HalfEdge> he_;
    std::vector<char> skipped_;
    std::vector<Edge> edges_;
    std::vector<int> edge_he_;
    std::vector<int> vertex_he_;
    std::vector<int> vertex_faces_;
    std::vector<int> nonmanifold_vertices_;
    int boundary_edges_ = 0;
    int nonmanifold_edges_ = 0;
    int inconsistent_edges_ = 0;
    int isolated_vertices_ = 0;
};

}  // namespace solidmesh

#endif
