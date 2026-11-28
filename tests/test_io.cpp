// File formats: round trips through every format, format detection, parse
// errors with line numbers, and vertex welding on import.
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>

#include "solidmesh/error.hpp"
#include "solidmesh/halfedge.hpp"
#include "solidmesh/io.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/primitives.hpp"
#include "solidmesh/transform.hpp"
#include "solidmesh/weld.hpp"
#include "testlib.hpp"

using namespace solidmesh;
namespace fs = std::filesystem;

namespace {

// A mesh whose coordinates use all 53 bits, so a lossy writer shows up.
TriMesh awkward_mesh() {
    TriMesh m = make_uv_sphere(1.0 / 3.0, 20, 10);
    transform_mesh(m, Affine::rotation({0.3, -0.7, 0.2}, 23.0));
    transform_mesh(m, Affine::translation({1e-3 / 7.0, -12345.678901234567, 0.1}));
    return m;
}

std::string error_message(const std::string& data, const std::string& source, ErrorCode* code) {
    try {
        read_mesh_data(data, source);
    } catch (const Error& e) {
        *code = e.code();
        return e.what();
    }
    *code = ErrorCode::Internal;
    return "";
}

bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

fs::path scratch_dir() {
    fs::path dir = fs::temp_directory_path() / "solidmesh-io-test";
    fs::create_directories(dir);
    return dir;
}

void put_f32(std::string& out, float f) {
    unsigned char b[4];
    std::memcpy(b, &f, 4);  // tests run on little-endian machines; checked below
    out.append(reinterpret_cast<const char*>(b), 4);
}

bool little_endian() {
    const uint32_t one = 1;
    unsigned char b;
    std::memcpy(&b, &one, 1);
    return b == 1;
}

}  // namespace

TEST(io_obj_round_trip_is_exact) {
    TriMesh m = awkward_mesh();
    std::string text = write_mesh_data(m, MeshFormat::Obj);
    ReadInfo info;
    TriMesh r = read_mesh_data(text, "round.obj", {}, &info);
    CHECK(info.format == MeshFormat::Obj);
    CHECK(r.vertices == m.vertices);
    CHECK(r.faces == m.faces);
    CHECK(info.warnings.empty());
    // Writing again gives the same bytes.
    CHECK(write_mesh_data(r, MeshFormat::Obj) == text);
}

TEST(io_off_round_trip_is_exact) {
    TriMesh m = awkward_mesh();
    std::string text = write_mesh_data(m, MeshFormat::Off);
    ReadInfo info;
    TriMesh r = read_mesh_data(text, "round.off", {}, &info);
    CHECK(info.format == MeshFormat::Off);
    CHECK(r.vertices == m.vertices);
    CHECK(r.faces == m.faces);
}

TEST(io_ascii_stl_round_trip_is_exact_after_welding) {
    TriMesh m = awkward_mesh();
    std::string text = write_mesh_data(m, MeshFormat::StlAscii, "ball");
    ReadInfo info;
    TriMesh r = read_mesh_data(text, "round.stl", {}, &info);
    CHECK(info.format == MeshFormat::StlAscii);
    CHECK_EQ(info.solid_name, std::string("ball"));
    CHECK_EQ(info.raw_vertices, 3 * m.faces.size());
    CHECK_EQ(r.vertices.size(), m.vertices.size());
    CHECK_EQ(r.faces.size(), m.faces.size());
    CHECK_EQ(info.weld.vertices_merged, 3 * m.faces.size() - m.vertices.size());
    HalfEdgeMesh he(r);
    CHECK(he.is_closed() && he.is_manifold() && he.is_consistently_oriented());
    CHECK_EQ(he.euler_characteristic(), 2);
    // Volumes agree to the last bits: the welded mesh has the same triangles.
    CHECK_REL(signed_volume(r), signed_volume(m), 1e-14);
    // Each output triangle has exactly the original corners.
    bool same = true;
    for (size_t f = 0; f < m.faces.size(); ++f)
        for (int k = 0; k < 3; ++k) same = same && r.corner(f, k) == m.corner(f, k);
    CHECK(same);
}

TEST(io_binary_stl_round_trip_stores_floats) {
    if (!little_endian()) SKIP_TEST("the hand-built binary data below assumes a little-endian machine");
    TriMesh m = make_torus(3.0, 1.0, 24, 12);
    std::string bytes = write_mesh_data(m, MeshFormat::StlBinary, "ring");
    CHECK_EQ(bytes.size(), static_cast<size_t>(84 + 50 * m.faces.size()));
    CHECK(bytes.compare(0, 5, "solid") != 0);
    ReadInfo info;
    TriMesh r = read_mesh_data(bytes, "ring.stl", {}, &info);
    CHECK(info.format == MeshFormat::StlBinary);
    CHECK_EQ(r.vertices.size(), m.vertices.size());
    CHECK_EQ(r.faces.size(), m.faces.size());
    for (size_t f = 0; f < m.faces.size(); ++f)
        for (int k = 0; k < 3; ++k) {
            Vec3 a = m.corner(f, k), b = r.corner(f, k);
            CHECK_EQ(b.x, static_cast<double>(static_cast<float>(a.x)));
            CHECK_EQ(b.y, static_cast<double>(static_cast<float>(a.y)));
            CHECK_EQ(b.z, static_cast<double>(static_cast<float>(a.z)));
        }
    CHECK_REL(signed_volume(r), signed_volume(m), 1e-6);
    HalfEdgeMesh he(r);
    CHECK(he.is_closed() && he.is_manifold());
    CHECK_EQ(he.euler_characteristic(), 0);
    // A second trip through binary STL changes nothing.
    TriMesh again = read_mesh_data(write_mesh_data(r, MeshFormat::StlBinary), "again.stl");
    CHECK(again.vertices == r.vertices);
    CHECK(again.faces == r.faces);
}

TEST(io_files_round_trip_through_every_format) {
    fs::path dir = scratch_dir();
    TriMesh m = make_box({3, 2, 1}, 2);
    const char* names[] = {"box.obj", "box.off", "box.stl"};
    for (const char* name : names) {
        std::string path = (dir / name).string();
        write_mesh(path, m);
        ReadInfo info;
        TriMesh r = read_mesh(path, {}, &info);
        CHECK_EQ(r.vertices.size(), m.vertices.size());
        CHECK_EQ(r.faces.size(), m.faces.size());
        CHECK_NEAR(signed_volume(r), 6.0, 1e-12);
        CHECK_NEAR(surface_area(r), 22.0, 1e-12);
    }
    std::string ascii = (dir / "box-ascii.stl").string();
    WriteOptions wo;
    wo.format = MeshFormat::StlAscii;
    write_mesh(ascii, m, wo);
    ReadInfo info;
    TriMesh r = read_mesh(ascii, {}, &info);
    CHECK(info.format == MeshFormat::StlAscii);
    CHECK_EQ(r.vertices.size(), m.vertices.size());
    fs::remove_all(dir);
}

TEST(io_detects_formats_from_contents) {
    TriMesh cube = make_box({1, 1, 1});
    ReadInfo info;
    read_mesh_data(write_mesh_data(cube, MeshFormat::Obj), "noext", {}, &info);
    CHECK(info.format == MeshFormat::Obj);
    read_mesh_data(write_mesh_data(cube, MeshFormat::Off), "noext", {}, &info);
    CHECK(info.format == MeshFormat::Off);
    read_mesh_data(write_mesh_data(cube, MeshFormat::StlAscii), "noext", {}, &info);
    CHECK(info.format == MeshFormat::StlAscii);
    read_mesh_data(write_mesh_data(cube, MeshFormat::StlBinary), "noext", {}, &info);
    CHECK(info.format == MeshFormat::StlBinary);
    // A binary file whose header starts with "solid" is still read as binary,
    // because its size matches the triangle count exactly.
    std::string bytes = write_mesh_data(cube, MeshFormat::StlBinary);
    bytes.replace(0, 11, "solid cube ");
    TriMesh r = read_mesh_data(bytes, "tricky.stl", {}, &info);
    CHECK(info.format == MeshFormat::StlBinary);
    CHECK_EQ(r.faces.size(), static_cast<size_t>(12));
    // An ASCII file named .stl is read as ASCII whatever the format asked for.
    ReadOptions ro;
    ro.format = MeshFormat::StlBinary;
    read_mesh_data(write_mesh_data(cube, MeshFormat::StlAscii), "x.stl", ro, &info);
    CHECK(info.format == MeshFormat::StlAscii);
    ErrorCode code;
    std::string msg = error_message("hello world\n", "mystery", &code);
    CHECK(code == ErrorCode::Parse);
    CHECK(contains(msg, "cannot tell the file format"));
}

TEST(io_format_names_and_extensions) {
    MeshFormat f;
    CHECK(parse_format_name("OBJ", &f) && f == MeshFormat::Obj);
    CHECK(parse_format_name("off", &f) && f == MeshFormat::Off);
    CHECK(parse_format_name("stl", &f) && f == MeshFormat::StlBinary);
    CHECK(parse_format_name("stl-ascii", &f) && f == MeshFormat::StlAscii);
    CHECK(!parse_format_name("ply", &f));
    CHECK(format_from_extension("a/b.c/part.STL") == MeshFormat::StlBinary);
    CHECK(format_from_extension("part.obj") == MeshFormat::Obj);
    CHECK(format_from_extension("dir.obj/part") == MeshFormat::Unknown);
    CHECK_EQ(std::string(format_name(MeshFormat::StlAscii)), std::string("STL (ASCII)"));
}

TEST(io_obj_reader_features) {
    const std::string text =
        "# a unit square pyramid with a quad base\r\n"
        "mtllib parts.mtl\r\n"
        "o pyramid\r\n"
        "v 0 0 0\r\n"
        "v 1 0 0\r\n"
        "v 1 1 0\r\n"
        "v 0 1 0\r\n"
        "v 0.5 0.5 1\r\n"
        "vt 0 0\r\n"
        "vn 0 0 1\r\n"
        "usemtl grey\r\n"
        "f 4/1/1 3/1/1 2/1/1 1/1/1\r\n"
        "f -5//1 -4//1 -1//1\r\n"
        "f 2 3 5\n"
        "f 3 4 5\r"
        "f 4 1 5\n"
        "l 1 2\n"
        "curv 0 1 2\n";
    ReadInfo info;
    TriMesh m = read_mesh_data(text, "pyramid.obj", {}, &info);
    CHECK_EQ(m.vertices.size(), static_cast<size_t>(5));
    CHECK_EQ(m.faces.size(), static_cast<size_t>(6));
    CHECK_EQ(info.raw_faces, static_cast<size_t>(5));
    CHECK_EQ(info.polygons_split, static_cast<size_t>(1));
    CHECK_EQ(info.warnings.size(), static_cast<size_t>(2));
    CHECK(m.faces[2] == (Tri{0, 1, 4}));
    CHECK_NEAR(signed_volume(m), 1.0 / 3.0, 1e-15);
    HalfEdgeMesh he(m);
    CHECK(he.is_closed() && he.is_consistently_oriented());
}

TEST(io_parse_errors_name_the_line) {
    struct Case {
        const char* data;
        const char* source;
        const char* where;
        const char* what;
    };
    const Case cases[] = {
        {"v 0 0 0\nv 1 0\n", "a.obj", "a.obj:2:", "three coordinates"},
        {"v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 x\n", "b.obj", "b.obj:4:", "bad face index"},
        {"v 0 0 0\nv 1 0 0\nv 0 1 0\n\nf 1 2 4\n", "c.obj", "c.obj:5:", "file has 3 vertices"},
        {"v 0 0 0\nf -2 1 1\n", "d.obj", "d.obj:2:", "before the first vertex"},
        {"v 0 0 nan\n", "e.obj", "e.obj:1:", "coordinate"},
        {"OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1\n", "f.off", "f.off:6:", "fewer corners"},
        {"OFF\n# comment\n4 1 0\n0 0 0\n1 0 0\n", "g.off", "g.off:5:", "file ends before all vertices"},
        {"PLY\n", "h.off", "h.off:1:", "must start with 'OFF'"},
        {"solid x\n facet normal 0 0 1\n  outer loop\n   vertex 0 0 0\n   vertex 1 0\n   vertex 0 1 0\n",
         "i.stl", "i.stl:6:", "bad number 'vertex'"},
        {"solid x\n facet normal 0 0 1\n  outer loop\n   vertex 0 0 0\n   vertex 1 0 0\n   vertex 0 1 0\n"
         "  endloop\n endfacet\n",
         "j.stl", "j.stl:8:", "missing 'endsolid'"},
    };
    for (const Case& c : cases) {
        ErrorCode code = ErrorCode::Internal;
        std::string msg = error_message(c.data, c.source, &code);
        CHECK(code == ErrorCode::Parse);
        CHECK(contains(msg, c.where));
        CHECK(contains(msg, c.what));
        if (!contains(msg, c.where) || !contains(msg, c.what)) std::printf("    got: %s\n", msg.c_str());
    }
}

TEST(io_binary_stl_errors) {
    if (!little_endian()) SKIP_TEST("the hand-built binary data below assumes a little-endian machine");
    ErrorCode code;
    std::string msg = error_message(std::string(40, 'x'), "short.stl", &code);
    CHECK(code == ErrorCode::Parse);
    CHECK(contains(msg, "too short"));
    std::string bytes = write_mesh_data(make_box({1, 1, 1}), MeshFormat::StlBinary);
    msg = error_message(bytes.substr(0, bytes.size() - 7), "cut.stl", &code);
    CHECK(code == ErrorCode::Parse);
    CHECK(contains(msg, "declares 12 triangles"));
    ReadInfo info;
    read_mesh_data(bytes + std::string(9, '\0'), "long.stl", {}, &info);
    CHECK_EQ(info.warnings.size(), static_cast<size_t>(1));
    CHECK(contains(info.warnings[0], "9 bytes"));
    // A NaN coordinate in the fourth triangle.
    std::string bad = bytes;
    std::string nan;
    put_f32(nan, std::numeric_limits<float>::quiet_NaN());
    bad.replace(84 + 3 * 50 + 12, 4, nan);
    msg = error_message(bad, "nan.stl", &code);
    CHECK(code == ErrorCode::Parse);
    CHECK(contains(msg, "triangle 4 "));
}

TEST(io_missing_and_unwritable_files) {
    CHECK_THROWS_CODE(read_mesh("definitely/not/here.obj"), ErrorCode::Io);
    CHECK_THROWS_CODE(write_mesh("part.step", make_box({1, 1, 1})), ErrorCode::InvalidArgument);
    CHECK_THROWS_CODE(write_mesh("definitely/not/here/part.obj", make_box({1, 1, 1})), ErrorCode::Io);
    TriMesh broken = make_box({1, 1, 1});
    broken.faces[0][1] = 99;
    CHECK_THROWS_CODE(write_mesh_data(broken, MeshFormat::Unknown), ErrorCode::InvalidArgument);
}

TEST(io_stl_multiple_solids_and_names) {
    const std::string text =
        "solid first part\n"
        "facet normal 0 0 0\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\n"
        "endsolid first part\n"
        "solid second\n"
        "facet normal 0 0 0\nouter loop\nvertex 5 0 0\nvertex 6 0 0\nvertex 5 1 0\nendloop\nendfacet\n"
        "endsolid\n";
    ReadInfo info;
    TriMesh m = read_mesh_data(text, "two.stl", {}, &info);
    CHECK_EQ(info.solid_name, std::string("first part"));
    CHECK_EQ(m.faces.size(), static_cast<size_t>(2));
    CHECK_EQ(m.vertices.size(), static_cast<size_t>(6));
}

TEST(io_stl_without_welding_keeps_corners) {
    TriMesh cube = make_box({1, 1, 1});
    ReadOptions ro;
    ro.weld_stl = false;
    ReadInfo info;
    TriMesh m = read_mesh_data(write_mesh_data(cube, MeshFormat::StlAscii), "cube.stl", ro, &info);
    CHECK_EQ(m.vertices.size(), static_cast<size_t>(36));
    CHECK_EQ(info.weld.vertices_merged, static_cast<size_t>(0));
    HalfEdgeMesh he(m);
    CHECK_EQ(he.boundary_edge_count(), 36);
}

TEST(weld_exact_merges_identical_positions) {
    TriMesh m;
    m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 0, 0}, {-0.0, 1, 0}, {1, 1, 0}, {7, 7, 7}};
    m.faces = {{0, 1, 2}, {3, 5, 4}};
    WeldResult w = weld_vertices(m);
    CHECK_EQ(w.vertices_merged, static_cast<size_t>(2));
    CHECK_EQ(w.faces_removed, static_cast<size_t>(0));
    CHECK_EQ(m.vertices.size(), static_cast<size_t>(5));
    CHECK(m.faces[1] == (Tri{1, 3, 2}));
    // The unused vertex stays, at the end.
    CHECK(m.vertices.back() == (Vec3{7, 7, 7}));
}

TEST(weld_tolerance_is_greedy_and_drops_collapsed_faces) {
    TriMesh m;
    m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1e-7, 0, 0}, {2e-7, 0, 0}, {1, 1e-7, 0}, {0, 1, 1}};
    m.faces = {{0, 1, 2}, {3, 5, 6}, {3, 4, 6}};
    WeldResult w = weld_vertices(m, 1.5e-7);
    // 3 joins 0; 4 is 2e-7 from 0, beyond the tolerance, so it stays even
    // though it is close to 3: merging is measured to kept vertices only.
    CHECK_EQ(w.vertices_merged, static_cast<size_t>(2));
    CHECK_EQ(m.vertices.size(), static_cast<size_t>(5));
    CHECK_EQ(m.faces.size(), static_cast<size_t>(3));
    WeldResult w2 = weld_vertices(m, 3e-7);
    CHECK_EQ(w2.vertices_merged, static_cast<size_t>(1));
    CHECK_EQ(w2.faces_removed, static_cast<size_t>(1));
    CHECK_EQ(m.faces.size(), static_cast<size_t>(2));
    CHECK(m.vertices[0] == (Vec3{0, 0, 0}));
}

TEST(weld_on_read_with_tolerance_closes_a_cracked_mesh) {
    // A cube whose top four corners were written twice, a hair apart.
    TriMesh cube = make_box({2, 2, 2});
    TriMesh cracked = cube;
    std::vector<int> copy(cube.vertices.size(), -1);
    for (size_t f = 0; f < cracked.faces.size(); ++f) {
        if (cracked.face_normal(f).z <= 0.5) continue;
        for (int& v : cracked.faces[f]) {
            if (copy[static_cast<size_t>(v)] < 0) {
                copy[static_cast<size_t>(v)] = static_cast<int>(cracked.vertices.size());
                cracked.vertices.push_back(cube.vertices[static_cast<size_t>(v)] + Vec3{3e-9, -2e-9, 1e-9});
            }
            v = copy[static_cast<size_t>(v)];
        }
    }
    std::string text = write_mesh_data(cracked, MeshFormat::Obj);
    TriMesh open = read_mesh_data(text, "cracked.obj");
    CHECK(!HalfEdgeMesh(open).is_closed());
    ReadOptions ro;
    ro.weld_tolerance = 1e-6;
    ReadInfo info;
    TriMesh closed = read_mesh_data(text, "cracked.obj", ro, &info);
    CHECK_EQ(info.weld.vertices_merged, static_cast<size_t>(4));
    CHECK(HalfEdgeMesh(closed).is_closed());
    CHECK_NEAR(signed_volume(closed), 8.0, 1e-12);
}
