// Object File Format: an "OFF" header, a counts line, vertex lines and face
// lines of the form "n i1 ... in". Comments start with '#'.
#include <climits>

#include "io_internal.hpp"

namespace solidmesh {
namespace io_detail {

namespace {

// Next non-empty line with comments removed.
bool next_content(LineReader& lr, std::vector<std::string>& tok) {
    while (lr.next(tok)) {
        for (size_t i = 0; i < tok.size(); ++i) {
            size_t hash = tok[i].find('#');
            if (hash != std::string::npos) {
                tok[i].erase(hash);
                tok.resize(tok[i].empty() ? i : i + 1);
                break;
            }
        }
        if (!tok.empty()) return true;
    }
    return false;
}

}  // namespace

TriMesh read_off(const std::string& data, const std::string& source, ReadInfo& info) {
    TriMesh mesh;
    LineReader lr(data);
    std::vector<std::string> tok;
    if (!next_content(lr, tok) || tok[0].rfind("OFF", 0) != 0)
        parse_error(source, lr.line(), "an OFF file must start with 'OFF'");
    std::vector<std::string> counts;
    if (tok[0].size() > 3) {
        counts.push_back(tok[0].substr(3));
        counts.insert(counts.end(), tok.begin() + 1, tok.end());
    } else {
        counts.assign(tok.begin() + 1, tok.end());
    }
    if (counts.empty()) {
        if (!next_content(lr, tok)) parse_error(source, lr.line(), "missing vertex and face counts");
        counts = tok;
    }
    long long nv = 0, nf = 0;
    if (counts.size() < 2 || !parse_int(counts[0], &nv) || !parse_int(counts[1], &nf) || nv < 0 ||
        nf < 0 || nv > INT_MAX || nf > INT_MAX)
        parse_error(source, lr.line(), "bad vertex and face counts");
    mesh.vertices.reserve(static_cast<size_t>(nv));
    for (long long i = 0; i < nv; ++i) {
        if (!next_content(lr, tok)) parse_error(source, lr.line(), "file ends before all vertices are read");
        if (tok.size() < 3) parse_error(source, lr.line(), "a vertex needs three coordinates");
        double c[3];
        for (int k = 0; k < 3; ++k)
            if (!parse_double(tok[static_cast<size_t>(k)], &c[k]))
                parse_error(source, lr.line(), "bad vertex coordinate '" + tok[static_cast<size_t>(k)] + "'");
        mesh.vertices.push_back({c[0], c[1], c[2]});
    }
    for (long long i = 0; i < nf; ++i) {
        if (!next_content(lr, tok)) parse_error(source, lr.line(), "file ends before all faces are read");
        long long n = 0;
        if (!parse_int(tok[0], &n) || n < 3)
            parse_error(source, lr.line(), "a face needs a corner count of at least 3");
        if (static_cast<long long>(tok.size()) < n + 1)
            parse_error(source, lr.line(), "face lists fewer corners than its count");
        std::vector<int> idx;
        for (long long k = 1; k <= n; ++k) {
            long long v = 0;
            if (!parse_int(tok[static_cast<size_t>(k)], &v) || v < 0 || v >= nv)
                parse_error(source, lr.line(),
                            "face index '" + tok[static_cast<size_t>(k)] + "' is out of range");
            idx.push_back(static_cast<int>(v));
        }
        ++info.raw_faces;
        if (n > 3) ++info.polygons_split;
        for (size_t k = 1; k + 1 < idx.size(); ++k) mesh.faces.push_back({idx[0], idx[k], idx[k + 1]});
    }
    info.raw_vertices = mesh.vertices.size();
    return mesh;
}

std::string write_off(const TriMesh& mesh) {
    std::string out = "OFF\n";
    out += std::to_string(mesh.vertices.size()) + ' ' + std::to_string(mesh.faces.size()) + " 0\n";
    for (const Vec3& v : mesh.vertices)
        out += format_double(v.x) + ' ' + format_double(v.y) + ' ' + format_double(v.z) + '\n';
    for (const Tri& t : mesh.faces)
        out += "3 " + std::to_string(t[0]) + ' ' + std::to_string(t[1]) + ' ' + std::to_string(t[2]) + '\n';
    return out;
}

}  // namespace io_detail
}  // namespace solidmesh
