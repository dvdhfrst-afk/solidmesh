// Mesh validation: everything that decides whether a mesh is a usable solid.
#ifndef SOLIDMESH_VALIDATE_HPP
#define SOLIDMESH_VALIDATE_HPP

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "solidmesh/mesh.hpp"

namespace solidmesh {

enum class IssueKind {
    IndexOutOfRange,          // a face refers to a vertex that does not exist
    RepeatedIndex,            // a face uses the same vertex twice
    ZeroArea,                 // a face's three corners are collinear
    DuplicateFace,            // two faces use the same three vertices
    DuplicateVertex,          // two vertices have exactly the same position
    IsolatedVertex,           // a vertex no face uses
    BoundaryEdge,             // an edge with only one face: the surface is open
    NonManifoldEdge,          // an edge shared by three or more faces
    InconsistentOrientation,  // two faces traverse their shared edge the same way
    NonManifoldVertex,        // a vertex whose faces form more than one fan
    SelfIntersection,         // two faces that are not neighbors touch or cross
    InsideOut                 // a closed shell whose signed volume is negative
};

constexpr int kIssueKindCount = 12;

const char* issue_kind_name(IssueKind kind);
// "1 boundary edge", "3 non-manifold vertices".
std::string issue_count_text(IssueKind kind, size_t n);
// Problems that stop a mesh from being a valid solid. DuplicateVertex and
// IsolatedVertex are reported but tolerated.
bool issue_is_fatal(IssueKind kind);

struct Issue {
    IssueKind kind;
    std::vector<int> elements;  // faces, or vertices for vertex issues, or the two edge ends
    Vec3 location;              // a representative point near the problem
};

struct ValidationOptions {
    bool check_self_intersections = true;
    size_t max_examples_per_kind = 20;
};

struct ValidationReport {
    size_t vertices = 0;
    size_t faces = 0;
    size_t edges = 0;
    int shells = 0;            // connected groups of faces
    int euler = 0;             // V - E + F over used vertices
    int genus = -1;            // total genus when closed, manifold and oriented, else -1
    int boundary_loops = 0;
    bool closed = false;
    bool manifold = false;
    bool oriented = false;
    bool self_intersections_checked = false;
    double volume = 0.0;       // signed volume (meaningful when closed and oriented)
    std::array<size_t, kIssueKindCount> counts{};
    std::vector<Issue> examples;  // up to max_examples_per_kind of each kind

    size_t count(IssueKind kind) const { return counts[static_cast<size_t>(kind)]; }
    // True when nothing fatal was found: a closed, manifold, consistently
    // oriented, outward-facing surface without degenerate or crossing faces.
    bool is_solid() const;
    // One line listing the fatal problems, for error messages.
    std::string summary() const;
};

ValidationReport validate_mesh(const TriMesh& mesh, const ValidationOptions& options = {});

// Throws Error(InvalidMesh) naming `role` when the mesh is not a valid solid.
void require_solid(const TriMesh& mesh, const std::string& role);

}  // namespace solidmesh

#endif
