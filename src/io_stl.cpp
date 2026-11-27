// STL, ASCII and binary. Every triangle carries its own three corners; the
// stored normals are ignored on read (orientation comes from the corner order)
// and recomputed on write.
#include <cmath>
#include <cstdint>
#include <cstring>

#include "io_internal.hpp"

namespace solidmesh {
namespace io_detail {

namespace {

struct Token {
    std::string text;
    int line;
};

uint32_t read_u32_le(const unsigned char* p) {
    return static_cast<uint32_t>(p[0]) | (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) | (static_cast<uint32_t>(p[3]) << 24);
}

float read_f32_le(const unsigned char* p) {
    uint32_t bits = read_u32_le(p);
    float f;
    std::memcpy(&f, &bits, sizeof f);
    return f;
}

void put_u32_le(std::string& out, uint32_t v) {
    out += static_cast<char>(v & 0xffu);
    out += static_cast<char>((v >> 8) & 0xffu);
    out += static_cast<char>((v >> 16) & 0xffu);
    out += static_cast<char>((v >> 24) & 0xffu);
}

void put_f32_le(std::string& out, float f) {
    uint32_t bits;
    std::memcpy(&bits, &f, sizeof bits);
    put_u32_le(out, bits);
}

}  // namespace

bool looks_like_binary_stl(const std::string& data) {
    if (data.size() < 84) return false;
    uint32_t n = read_u32_le(reinterpret_cast<const unsigned char*>(data.data()) + 80);
    return 84ull + 50ull * n == data.size();
}

TriMesh read_stl_ascii(const std::string& data, const std::string& source, ReadInfo& info) {
    std::vector<Token> toks;
    {
        LineReader lr(data);
        std::vector<std::string> line;
        while (lr.next(line))
            for (const std::string& t : line) toks.push_back({t, lr.line()});
    }
    TriMesh mesh;
    size_t i = 0;
    auto at_end = [&]() { return i >= toks.size(); };
    auto expect = [&](const char* word) {
        if (at_end()) parse_error(source, toks.empty() ? 1 : toks.back().line, std::string("expected '") + word + "' but the file ended");
        if (toks[i].text != word)
            parse_error(source, toks[i].line, std::string("expected '") + word + "' but found '" + toks[i].text + "'");
        ++i;
    };
    auto number = [&]() {
        if (at_end()) parse_error(source, toks.empty() ? 1 : toks.back().line, "expected a number but the file ended");
        double v;
        if (!parse_double(toks[i].text, &v)) parse_error(source, toks[i].line, "bad number '" + toks[i].text + "'");
        ++i;
        return v;
    };
    if (at_end()) parse_error(source, 1, "empty file");
    bool first_solid = true;
    while (!at_end()) {
        expect("solid");
        int solid_line = toks[i - 1].line;
        std::string name;
        while (!at_end() && toks[i].line == solid_line) {
            if (!name.empty()) name += ' ';
            name += toks[i].text;
            ++i;
        }
        if (first_solid) info.solid_name = name;
        first_solid = false;
        while (true) {
            if (at_end()) parse_error(source, toks.back().line, "missing 'endsolid'");
            if (toks[i].text == "endsolid") {
                int end_line = toks[i].line;
                ++i;
                while (!at_end() && toks[i].line == end_line) ++i;  // optional name
                break;
            }
            expect("facet");
            expect("normal");
            number();
            number();
            number();
            expect("outer");
            expect("loop");
            int base = static_cast<int>(mesh.vertices.size());
            for (int k = 0; k < 3; ++k) {
                expect("vertex");
                double x = number(), y = number(), z = number();
                mesh.vertices.push_back({x, y, z});
            }
            if (!at_end() && toks[i].text == "vertex")
                parse_error(source, toks[i].line, "facets with more than three vertices are not supported");
            expect("endloop");
            expect("endfacet");
            mesh.faces.push_back({base, base + 1, base + 2});
        }
    }
    info.raw_vertices = mesh.vertices.size();
    info.raw_faces = mesh.faces.size();
    return mesh;
}

TriMesh read_stl_binary(const std::string& data, const std::string& source, ReadInfo& info) {
    if (data.size() < 84) parse_error(source, 1, "too short for a binary STL file");
    const unsigned char* p = reinterpret_cast<const unsigned char*>(data.data());
    size_t name_len = 0;
    while (name_len < 80 && p[name_len] != 0) ++name_len;
    std::string name(data, 0, name_len);
    while (!name.empty() && (name.back() == ' ' || name.back() == '\t')) name.pop_back();
    info.solid_name = name;
    uint32_t n = read_u32_le(p + 80);
    uint64_t need = 84ull + 50ull * n;
    if (data.size() < need)
        parse_error(source, 1, "binary STL declares " + std::to_string(n) + " triangles but holds only " +
                                   std::to_string((data.size() - 84) / 50));
    if (data.size() > need)
        info.warnings.push_back(std::to_string(data.size() - need) + " bytes after the last triangle ignored");
    TriMesh mesh;
    mesh.vertices.reserve(3ull * n);
    mesh.faces.reserve(n);
    for (uint32_t t = 0; t < n; ++t) {
        const unsigned char* rec = p + 84 + 50ull * t;
        int base = static_cast<int>(mesh.vertices.size());
        for (int k = 0; k < 3; ++k) {
            const unsigned char* v = rec + 12 + 12 * k;
            double x = read_f32_le(v), y = read_f32_le(v + 4), z = read_f32_le(v + 8);
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
                parse_error(source, 1, "triangle " + std::to_string(t + 1) + " has a coordinate that is not a finite number");
            mesh.vertices.push_back({x, y, z});
        }
        mesh.faces.push_back({base, base + 1, base + 2});
    }
    info.raw_vertices = mesh.vertices.size();
    info.raw_faces = mesh.faces.size();
    return mesh;
}

std::string write_stl_ascii(const TriMesh& mesh, const std::string& name) {
    std::string out = "solid " + name + "\n";
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        Vec3 n = mesh.face_unit_normal(f);
        out += "  facet normal " + format_double(n.x) + ' ' + format_double(n.y) + ' ' + format_double(n.z) + "\n";
        out += "    outer loop\n";
        for (int k = 0; k < 3; ++k) {
            const Vec3& v = mesh.corner(f, k);
            out += "      vertex " + format_double(v.x) + ' ' + format_double(v.y) + ' ' + format_double(v.z) + "\n";
        }
        out += "    endloop\n  endfacet\n";
    }
    out += "endsolid " + name + "\n";
    return out;
}

std::string write_stl_binary(const TriMesh& mesh, const std::string& name) {
    std::string out;
    out.reserve(84 + 50 * mesh.faces.size());
    // The header must not start with "solid", or some readers take the file for ASCII.
    std::string header = "binary STL " + name;
    header.resize(80, ' ');
    out += header;
    put_u32_le(out, static_cast<uint32_t>(mesh.faces.size()));
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        Vec3 n = mesh.face_unit_normal(f);
        put_f32_le(out, static_cast<float>(n.x));
        put_f32_le(out, static_cast<float>(n.y));
        put_f32_le(out, static_cast<float>(n.z));
        for (int k = 0; k < 3; ++k) {
            const Vec3& v = mesh.corner(f, k);
            put_f32_le(out, static_cast<float>(v.x));
            put_f32_le(out, static_cast<float>(v.y));
            put_f32_le(out, static_cast<float>(v.z));
        }
        out += '\0';
        out += '\0';
    }
    return out;
}

}  // namespace io_detail
}  // namespace solidmesh
