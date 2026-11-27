// Wavefront OBJ: "v x y z" vertices and "f i j k ..." faces. Texture and
// normal indices are accepted and ignored; polygons are fan-triangulated.
#include <climits>

#include "io_internal.hpp"

namespace solidmesh {
namespace io_detail {

TriMesh read_obj(const std::string& data, const std::string& source, ReadInfo& info) {
    TriMesh mesh;
    LineReader lr(data);
    std::vector<std::string> tok;
    std::vector<int> face_line;
    std::vector<long long> idx;
    bool warned_elements = false;
    bool warned_unknown = false;
    while (lr.next(tok)) {
        if (tok.empty() || tok[0][0] == '#') continue;
        const std::string& kw = tok[0];
        if (kw == "v") {
            if (tok.size() < 4) parse_error(source, lr.line(), "a vertex needs three coordinates");
            double c[3];
            for (int k = 0; k < 3; ++k)
                if (!parse_double(tok[static_cast<size_t>(k + 1)], &c[k]))
                    parse_error(source, lr.line(),
                                "bad vertex coordinate '" + tok[static_cast<size_t>(k + 1)] + "'");
            mesh.vertices.push_back({c[0], c[1], c[2]});
        } else if (kw == "f") {
            if (tok.size() < 4) parse_error(source, lr.line(), "a face needs at least three vertices");
            idx.clear();
            for (size_t k = 1; k < tok.size(); ++k) {
                std::string head = tok[k].substr(0, tok[k].find('/'));
                long long v = 0;
                if (!parse_int(head, &v) || v == 0)
                    parse_error(source, lr.line(), "bad face index '" + tok[k] + "'");
                if (v < 0) v += static_cast<long long>(mesh.vertices.size());
                else v -= 1;
                if (v < 0) parse_error(source, lr.line(), "relative face index '" + tok[k] + "' points before the first vertex");
                if (v > INT_MAX) parse_error(source, lr.line(), "face index '" + tok[k] + "' is too large");
                idx.push_back(v);
            }
            ++info.raw_faces;
            if (idx.size() > 3) ++info.polygons_split;
            for (size_t k = 1; k + 1 < idx.size(); ++k) {
                mesh.faces.push_back({static_cast<int>(idx[0]), static_cast<int>(idx[k]),
                                      static_cast<int>(idx[k + 1])});
                face_line.push_back(lr.line());
            }
        } else if (kw == "l" || kw == "p") {
            if (!warned_elements) {
                info.warnings.push_back("line and point elements are ignored");
                warned_elements = true;
            }
        } else if (kw == "vt" || kw == "vn" || kw == "vp" || kw == "g" || kw == "o" || kw == "s" ||
                   kw == "usemtl" || kw == "mtllib") {
            // Grouping, material and texture data do not affect the geometry.
        } else if (!warned_unknown) {
            info.warnings.push_back("unknown statement '" + kw + "' on line " +
                                    std::to_string(lr.line()) + " ignored");
            warned_unknown = true;
        }
    }
    const long long nv = static_cast<long long>(mesh.vertices.size());
    for (size_t f = 0; f < mesh.faces.size(); ++f)
        for (int v : mesh.faces[f])
            if (v >= nv)
                parse_error(source, face_line[f],
                            "face refers to vertex " + std::to_string(v + 1) + " but the file has " +
                                std::to_string(nv) + " vertices");
    info.raw_vertices = mesh.vertices.size();
    return mesh;
}

std::string write_obj(const TriMesh& mesh) {
    std::string out;
    out.reserve(mesh.vertices.size() * 48 + mesh.faces.size() * 24 + 64);
    out += "# written by solidmesh\n";
    out += "# " + std::to_string(mesh.vertices.size()) + " vertices, " +
           std::to_string(mesh.faces.size()) + " faces\n";
    for (const Vec3& v : mesh.vertices) {
        out += "v ";
        out += format_double(v.x);
        out += ' ';
        out += format_double(v.y);
        out += ' ';
        out += format_double(v.z);
        out += '\n';
    }
    for (const Tri& t : mesh.faces) {
        out += "f " + std::to_string(t[0] + 1) + ' ' + std::to_string(t[1] + 1) + ' ' +
               std::to_string(t[2] + 1) + '\n';
    }
    return out;
}

}  // namespace io_detail
}  // namespace solidmesh
