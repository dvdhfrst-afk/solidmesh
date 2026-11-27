// Reading and writing meshes: Wavefront OBJ, OFF and STL (ASCII and binary).
#ifndef SOLIDMESH_IO_HPP
#define SOLIDMESH_IO_HPP

#include <cstddef>
#include <string>
#include <vector>

#include "solidmesh/mesh.hpp"
#include "solidmesh/weld.hpp"

namespace solidmesh {

enum class MeshFormat { Unknown, Obj, Off, StlAscii, StlBinary };

const char* format_name(MeshFormat format);
// Accepts "obj", "off", "stl" (binary), "stl-binary" and "stl-ascii".
bool parse_format_name(const std::string& name, MeshFormat* format);
// Format implied by a file extension (.obj, .off, .stl; STL means binary).
MeshFormat format_from_extension(const std::string& path);

struct ReadOptions {
    MeshFormat format = MeshFormat::Unknown;  // Unknown: decide from extension and contents
    // STL stores every triangle with its own three corners. With this set the
    // reader merges exactly coincident corners so the result is an indexed mesh.
    bool weld_stl = true;
    // When positive, also merge vertices closer than this, in every format.
    double weld_tolerance = 0.0;
};

struct ReadInfo {
    MeshFormat format = MeshFormat::Unknown;
    std::string solid_name;       // STL solid name, if any
    size_t raw_vertices = 0;      // vertices as stored in the file
    size_t raw_faces = 0;         // faces as stored (polygons count once)
    size_t polygons_split = 0;    // faces with more than three corners, fan-triangulated
    WeldResult weld;              // what welding changed
    std::vector<std::string> warnings;
};

// Throws Error(Io) when the file cannot be read and Error(Parse) with a line
// number when its contents are malformed.
TriMesh read_mesh(const std::string& path, const ReadOptions& options = {}, ReadInfo* info = nullptr);

// Parses file contents already in memory. `source` names the data in messages.
TriMesh read_mesh_data(const std::string& data, const std::string& source,
                       const ReadOptions& options = {}, ReadInfo* info = nullptr);

struct WriteOptions {
    MeshFormat format = MeshFormat::Unknown;  // Unknown: from the extension
    std::string solid_name = "solidmesh";     // STL solid name
};

// Writes the mesh. OBJ, OFF and ASCII STL store coordinates with 17
// significant digits, so doubles survive a round trip exactly. Binary STL
// stores 32-bit floats.
void write_mesh(const std::string& path, const TriMesh& mesh, const WriteOptions& options = {});
std::string write_mesh_data(const TriMesh& mesh, MeshFormat format,
                            const std::string& solid_name = "solidmesh");

}  // namespace solidmesh

#endif
