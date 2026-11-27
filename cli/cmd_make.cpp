// solidmesh make: primitive solids.
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/primitives.hpp"

using namespace solidmesh;

namespace cli {

const char* const kMakeHelp =
    "usage: solidmesh make SHAPE [shape options] -o OUTPUT\n"
    "\n"
    "Writes a closed, outward-oriented primitive centered on the origin.\n"
    "Sizes are in model units. Curved shapes are polyhedra: their volume is\n"
    "slightly below the round shape's and is reported exactly by 'info'.\n"
    "\n"
    "shapes and their options (defaults in brackets):\n"
    "  box, cube   --size X,Y,Z or --size S [1]   --divisions N [1]\n"
    "  sphere      --radius R [1]   --segments N [32]   --rings N [16]\n"
    "  icosphere   --radius R [1]   --subdivisions N [3]\n"
    "  cylinder    --radius R [1]   --height H [2]   --segments N [32]\n"
    "              (axis along z, from -H/2 to H/2)\n"
    "  torus       --major-radius R [2]   --minor-radius r [0.5]\n"
    "              --segments N [48]   --minor-segments N [24]\n"
    "              (in the xy plane)\n"
    "\n"
    "output options:\n"
    "  -o, --output PATH   file to write\n"
    "  --format F          obj, off, stl, stl-binary or stl-ascii\n"
    "  --name NAME         STL solid name\n"
    "  -q, --quiet         do not print the summary line\n";

int run_make(const std::vector<std::string>& args) {
    OutputOptions out;
    std::string shape;
    bool quiet = false;
    Vec3 size{1, 1, 1};
    int divisions = 1;
    double radius = 1.0, height = 2.0, major = 2.0, minor = 0.5;
    int segments = -1, rings = 16, subdivisions = 3, minor_segments = 24;
    std::vector<std::string> given;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!shape.empty()) unexpected_argument(a);
            shape = a;
            continue;
        }
        if (take_output_option(cur, a, &out)) continue;
        if (a == "-q" || a == "--quiet") {
            cur.no_value(a);
            quiet = true;
            continue;
        }
        given.push_back(a);
        if (a == "--size") size = parse_vec3(cur.value(a), a, true);
        else if (a == "--divisions") divisions = static_cast<int>(parse_integer(cur.value(a), a, 1, 1000));
        else if (a == "--radius") radius = parse_positive(cur.value(a), a);
        else if (a == "--height") height = parse_positive(cur.value(a), a);
        else if (a == "--major-radius") major = parse_positive(cur.value(a), a);
        else if (a == "--minor-radius") minor = parse_positive(cur.value(a), a);
        else if (a == "--segments") segments = static_cast<int>(parse_integer(cur.value(a), a, 3, 100000));
        else if (a == "--rings") rings = static_cast<int>(parse_integer(cur.value(a), a, 2, 100000));
        else if (a == "--subdivisions") subdivisions = static_cast<int>(parse_integer(cur.value(a), a, 0, 8));
        else if (a == "--minor-segments") minor_segments = static_cast<int>(parse_integer(cur.value(a), a, 3, 100000));
        else unknown_option(a);
    }
    if (shape.empty()) throw UsageError("give a shape: box, sphere, icosphere, cylinder or torus");
    require_output(out);

    // Options that do not belong to the chosen shape are mistakes, not no-ops.
    std::vector<std::string> allowed;
    if (shape == "box" || shape == "cube") allowed = {"--size", "--divisions"};
    else if (shape == "sphere") allowed = {"--radius", "--segments", "--rings"};
    else if (shape == "icosphere") allowed = {"--radius", "--subdivisions"};
    else if (shape == "cylinder") allowed = {"--radius", "--height", "--segments"};
    else if (shape == "torus") allowed = {"--major-radius", "--minor-radius", "--segments", "--minor-segments"};
    else throw UsageError("unknown shape '" + shape + "' (use box, sphere, icosphere, cylinder or torus)");
    for (const std::string& g : given) {
        bool ok = false;
        for (const std::string& al : allowed) ok = ok || g == al;
        if (!ok) throw UsageError("option " + g + " does not apply to a " + shape);
    }

    TriMesh mesh;
    if (shape == "box" || shape == "cube") {
        if (!(size.x > 0 && size.y > 0 && size.z > 0)) throw UsageError("--size values must be positive");
        mesh = make_box(size, divisions);
    } else if (shape == "sphere") {
        mesh = make_uv_sphere(radius, segments < 0 ? 32 : segments, rings);
    } else if (shape == "icosphere") {
        mesh = make_icosphere(radius, subdivisions);
    } else if (shape == "cylinder") {
        mesh = make_cylinder(radius, height, segments < 0 ? 32 : segments);
    } else {
        if (!(minor < major)) throw UsageError("--minor-radius must be smaller than --major-radius");
        mesh = make_torus(major, minor, segments < 0 ? 48 : segments, minor_segments);
    }
    save_mesh(mesh, out);
    if (!quiet)
        std::fprintf(stderr, "wrote %s: %s, %zu vertices, %zu faces, volume %s\n", out.path.c_str(), shape.c_str(),
                     mesh.vertices.size(), mesh.faces.size(), fmt(signed_volume(mesh)).c_str());
    return kExitOk;
}

}  // namespace cli
