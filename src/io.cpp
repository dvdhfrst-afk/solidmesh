#include "solidmesh/io.hpp"

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

#include "io_internal.hpp"

namespace solidmesh {

namespace io_detail {

bool LineReader::next(std::vector<std::string>& tokens) {
    tokens.clear();
    if (pos_ >= text_.size()) return false;
    ++line_;
    size_t end = pos_;
    while (end < text_.size() && text_[end] != '\n' && text_[end] != '\r') ++end;
    size_t i = pos_;
    while (i < end) {
        while (i < end && (text_[i] == ' ' || text_[i] == '\t' || text_[i] == '\f' || text_[i] == '\v'))
            ++i;
        size_t start = i;
        while (i < end && !(text_[i] == ' ' || text_[i] == '\t' || text_[i] == '\f' || text_[i] == '\v'))
            ++i;
        if (i > start) tokens.emplace_back(text_, start, i - start);
    }
    pos_ = end;
    if (pos_ < text_.size()) {
        if (text_[pos_] == '\r') {
            ++pos_;
            if (pos_ < text_.size() && text_[pos_] == '\n') ++pos_;
        } else {
            ++pos_;
        }
    }
    return true;
}

bool parse_double(const std::string& token, double* out) {
    if (token.empty()) return false;
    const char* s = token.c_str();
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(s, &end);
    if (end != s + token.size()) return false;
    if (!std::isfinite(v)) return false;
    *out = v;
    return true;
}

bool parse_int(const std::string& token, long long* out) {
    if (token.empty()) return false;
    const char* s = token.c_str();
    char* end = nullptr;
    errno = 0;
    long long v = std::strtoll(s, &end, 10);
    if (end != s + token.size() || errno == ERANGE) return false;
    *out = v;
    return true;
}

std::string format_double(double v) {
    // Shortest of 15, 16 or 17 significant digits that reads back exactly.
    char buf[64];
    for (int digits = 15; digits <= 17; ++digits) {
        std::snprintf(buf, sizeof buf, "%.*g", digits, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    if (std::strcmp(buf, "-0") == 0) return "0";
    return buf;
}

}  // namespace io_detail

using namespace io_detail;

const char* format_name(MeshFormat format) {
    switch (format) {
        case MeshFormat::Obj: return "OBJ";
        case MeshFormat::Off: return "OFF";
        case MeshFormat::StlAscii: return "STL (ASCII)";
        case MeshFormat::StlBinary: return "STL (binary)";
        case MeshFormat::Unknown: break;
    }
    return "unknown";
}

bool parse_format_name(const std::string& name, MeshFormat* format) {
    std::string n;
    for (char c : name) n += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (n == "obj") *format = MeshFormat::Obj;
    else if (n == "off") *format = MeshFormat::Off;
    else if (n == "stl" || n == "stl-binary") *format = MeshFormat::StlBinary;
    else if (n == "stl-ascii") *format = MeshFormat::StlAscii;
    else return false;
    return true;
}

namespace {

std::string lower_extension(const std::string& path) {
    size_t slash = path.find_last_of("/\\");
    size_t dot = path.find_last_of('.');
    if (dot == std::string::npos || (slash != std::string::npos && dot < slash)) return "";
    std::string ext = path.substr(dot + 1);
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return ext;
}

std::string first_token(const std::string& data) {
    size_t i = 0;
    while (i < data.size() && std::isspace(static_cast<unsigned char>(data[i]))) ++i;
    size_t start = i;
    while (i < data.size() && !std::isspace(static_cast<unsigned char>(data[i]))) ++i;
    return data.substr(start, i - start);
}

MeshFormat detect_format(const std::string& data, const std::string& source) {
    std::string ext = lower_extension(source);
    if (ext == "obj") return MeshFormat::Obj;
    if (ext == "off") return MeshFormat::Off;
    bool stl_ext = ext == "stl";
    if (looks_like_binary_stl(data)) return MeshFormat::StlBinary;
    std::string tok = first_token(data);
    if (tok == "solid") return MeshFormat::StlAscii;
    if (stl_ext) return MeshFormat::StlBinary;
    if (tok.rfind("OFF", 0) == 0) return MeshFormat::Off;
    if (tok == "v" || tok == "#" || tok == "o" || tok == "g" || tok == "mtllib") return MeshFormat::Obj;
    return MeshFormat::Unknown;
}

}  // namespace

MeshFormat format_from_extension(const std::string& path) {
    std::string ext = lower_extension(path);
    if (ext == "obj") return MeshFormat::Obj;
    if (ext == "off") return MeshFormat::Off;
    if (ext == "stl") return MeshFormat::StlBinary;
    return MeshFormat::Unknown;
}

TriMesh read_mesh_data(const std::string& data, const std::string& source,
                       const ReadOptions& options, ReadInfo* info_out) {
    ReadInfo info;
    MeshFormat fmt = options.format;
    if (fmt == MeshFormat::StlAscii || fmt == MeshFormat::StlBinary) {
        // Within STL the contents decide; many binary files start with "solid".
        if (looks_like_binary_stl(data)) fmt = MeshFormat::StlBinary;
        else if (first_token(data) == "solid") fmt = MeshFormat::StlAscii;
    }
    if (fmt == MeshFormat::Unknown) fmt = detect_format(data, source);
    TriMesh mesh;
    switch (fmt) {
        case MeshFormat::Obj: mesh = read_obj(data, source, info); break;
        case MeshFormat::Off: mesh = read_off(data, source, info); break;
        case MeshFormat::StlAscii: mesh = read_stl_ascii(data, source, info); break;
        case MeshFormat::StlBinary: mesh = read_stl_binary(data, source, info); break;
        case MeshFormat::Unknown:
            throw Error(ErrorCode::Parse,
                        source + ": cannot tell the file format (expected OBJ, OFF or STL)");
    }
    info.format = fmt;
    bool is_stl = fmt == MeshFormat::StlAscii || fmt == MeshFormat::StlBinary;
    if (is_stl && options.weld_stl) info.weld = weld_vertices(mesh, 0.0);
    if (options.weld_tolerance > 0.0) {
        WeldResult w = weld_vertices(mesh, options.weld_tolerance);
        info.weld.vertices_merged += w.vertices_merged;
        info.weld.faces_removed += w.faces_removed;
    }
    if (info_out) *info_out = info;
    return mesh;
}

TriMesh read_mesh(const std::string& path, const ReadOptions& options, ReadInfo* info) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw Error(ErrorCode::Io, "cannot open '" + path + "': " + std::strerror(errno));
    std::ostringstream ss;
    ss << in.rdbuf();
    if (in.bad()) throw Error(ErrorCode::Io, "cannot read '" + path + "'");
    return read_mesh_data(ss.str(), path, options, info);
}

std::string write_mesh_data(const TriMesh& mesh, MeshFormat format, const std::string& solid_name) {
    switch (format) {
        case MeshFormat::Obj: return write_obj(mesh);
        case MeshFormat::Off: return write_off(mesh);
        case MeshFormat::StlAscii: return write_stl_ascii(mesh, solid_name);
        case MeshFormat::StlBinary: return write_stl_binary(mesh, solid_name);
        case MeshFormat::Unknown: break;
    }
    throw Error(ErrorCode::InvalidArgument, "no output format given");
}

void write_mesh(const std::string& path, const TriMesh& mesh, const WriteOptions& options) {
    MeshFormat fmt = options.format;
    if (fmt == MeshFormat::Unknown) fmt = format_from_extension(path);
    if (fmt == MeshFormat::Unknown)
        throw Error(ErrorCode::InvalidArgument,
                    "cannot tell the output format from '" + path + "'; use .obj, .off or .stl");
    mesh.check_indices();
    std::string data = write_mesh_data(mesh, fmt, options.solid_name);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw Error(ErrorCode::Io, "cannot create '" + path + "': " + std::strerror(errno));
    out.write(data.data(), static_cast<std::streamsize>(data.size()));
    out.close();
    if (!out) throw Error(ErrorCode::Io, "cannot write '" + path + "'");
}

}  // namespace solidmesh
