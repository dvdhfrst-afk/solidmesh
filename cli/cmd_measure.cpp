// solidmesh mass and solidmesh compare.
#include <cmath>
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/compare.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/json.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/validate.hpp"

using namespace solidmesh;

namespace cli {

const char* const kMassHelp =
    "usage: solidmesh mass [options] FILE\n"
    "\n"
    "Prints volume, surface area, mass, centroid and the inertia tensor of a\n"
    "closed solid, with its principal moments and axes. Inertia is about the\n"
    "centroid unless --about-origin is given. Units follow the model: with\n"
    "millimeters and a density in g/mm^3, mass is in grams and inertia in\n"
    "g mm^2. The input must be closed and consistently oriented; open meshes\n"
    "give exit status 4 because their volume means nothing.\n"
    "\n"
    "options:\n"
    "  --density D        mass per unit volume (default 1)\n"
    "  --about-origin     report the inertia tensor about the coordinate origin\n"
    "  --json             print the results as JSON\n"
    "  --no-weld, --weld-tol T, -q   as for 'solidmesh info'\n";

int run_mass(const std::vector<std::string>& args) {
    InputOptions in;
    std::string path;
    double density = 1.0;
    bool json = false, origin = false;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!path.empty()) unexpected_argument(a);
            path = a;
        } else if (a == "--density") {
            density = parse_positive(cur.value(a), a);
        } else if (a == "--json") {
            cur.no_value(a);
            json = true;
        } else if (a == "--about-origin") {
            cur.no_value(a);
            origin = true;
        } else if (!take_input_option(cur, a, &in)) {
            unknown_option(a);
        }
    }
    if (path.empty()) throw UsageError("give a mesh file");
    TriMesh mesh = load_mesh(path, in);
    ValidationOptions vo;
    vo.check_self_intersections = false;
    ValidationReport rep = validate_mesh(mesh, vo);
    if (!rep.closed || !rep.oriented || rep.faces == 0)
        throw Error(ErrorCode::InvalidMesh,
                    path + " is not a closed, consistently oriented surface (" + rep.summary() + ")");
    MassProperties mp = mass_properties(mesh);
    Mat3 inertia = (origin ? mp.inertia_origin : mp.inertia_centroid) * density;
    Vec3 principal = mp.principal_moments * density;

    if (json) {
        JsonWriter w;
        w.begin_object();
        w.field("file", path);
        w.field("density", density);
        w.field("volume", mp.volume);
        w.field("area", mp.area);
        w.field("mass", mp.volume * density);
        w.field("centroid", mp.centroid);
        w.field("inertia_about", origin ? "origin" : "centroid");
        w.field("inertia", inertia);
        w.field("principal_moments", principal);
        w.key("principal_axes").begin_array();
        for (int k = 0; k < 3; ++k) w.value(mp.principal_axes.col(k));
        w.end_array();
        w.end_object();
        std::fputs(w.str().c_str(), stdout);
        return kExitOk;
    }
    print_field("volume", fmt(mp.volume));
    print_field("area", fmt(mp.area));
    print_field("density", fmt(density));
    print_field("mass", fmt(mp.volume * density));
    print_field("centroid", fmt_vec(mp.centroid));
    std::printf("inertia about the %s:\n", origin ? "origin" : "centroid");
    for (int i = 0; i < 3; ++i) std::printf("  %s\n", fmt_vec(inertia.row(i)).c_str());
    print_field("principal", fmt_vec(principal));
    for (int k = 0; k < 3; ++k) print_field("  axis " + std::to_string(k + 1), fmt_vec(mp.principal_axes.col(k)));
    return kExitOk;
}

const char* const kCompareHelp =
    "usage: solidmesh compare [options] A B\n"
    "\n"
    "Measures how far apart two surfaces are. Distances go from sample points\n"
    "on one surface (all of its vertices plus area-weighted random points) to\n"
    "the nearest point of the other, in both directions. The largest of these\n"
    "is the sampled Hausdorff distance. The same seed always gives the same\n"
    "samples. Also prints both volumes and areas and their differences.\n"
    "\n"
    "options:\n"
    "  --samples N         random points per surface (default 20000)\n"
    "  --seed S            sampling seed (default 1)\n"
    "  --max-distance D    exit with status 1 if the Hausdorff distance exceeds D\n"
    "  --max-volume-change F\n"
    "                      exit with status 1 if |V(B) - V(A)| / |V(A)| exceeds F\n"
    "  --json              print the results as JSON\n"
    "  --no-weld, --weld-tol T, -q   as for 'solidmesh info'\n";

int run_compare(const std::vector<std::string>& args) {
    InputOptions in;
    std::vector<std::string> pos;
    size_t samples = 20000;
    uint64_t seed = 1;
    double max_distance = -1.0, max_volume_change = -1.0;
    bool json = false;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            pos.push_back(a);
        } else if (a == "--samples") {
            samples = static_cast<size_t>(parse_integer(cur.value(a), a, 0, 100000000));
        } else if (a == "--seed") {
            seed = parse_seed(cur.value(a), a);
        } else if (a == "--max-distance") {
            max_distance = parse_number(cur.value(a), a);
            if (max_distance < 0.0) throw UsageError("--max-distance must not be negative");
        } else if (a == "--max-volume-change") {
            max_volume_change = parse_number(cur.value(a), a);
            if (max_volume_change < 0.0) throw UsageError("--max-volume-change must not be negative");
        } else if (a == "--json") {
            cur.no_value(a);
            json = true;
        } else if (!take_input_option(cur, a, &in)) {
            unknown_option(a);
        }
    }
    if (pos.size() != 2) throw UsageError("give two mesh files");
    TriMesh ma = load_mesh(pos[0], in);
    TriMesh mb = load_mesh(pos[1], in);
    Comparison c = compare_meshes(ma, mb, samples, seed);
    double dv = c.volume_b - c.volume_a;
    double rel = c.volume_a != 0.0 ? std::fabs(dv) / std::fabs(c.volume_a) : (dv == 0.0 ? 0.0 : INFINITY);
    bool distance_ok = max_distance < 0.0 || c.hausdorff <= max_distance;
    bool volume_ok = max_volume_change < 0.0 || rel <= max_volume_change;

    if (json) {
        JsonWriter w;
        w.begin_object();
        w.field("a", pos[0]);
        w.field("b", pos[1]);
        w.field("samples", samples);
        w.field("seed", static_cast<long long>(seed));
        w.field("volume_a", c.volume_a);
        w.field("volume_b", c.volume_b);
        w.field("volume_change", dv);
        w.field("relative_volume_change", rel);
        w.field("area_a", c.area_a);
        w.field("area_b", c.area_b);
        auto side = [&](const char* name, const DistanceStats& d) {
            w.key(name).begin_object();
            w.field("points", d.samples);
            w.field("max", d.max);
            w.field("mean", d.mean);
            w.field("rms", d.rms);
            w.field("worst_point", d.worst);
            w.end_object();
        };
        side("a_to_b", c.a_to_b);
        side("b_to_a", c.b_to_a);
        w.field("hausdorff", c.hausdorff);
        w.field("within_limits", distance_ok && volume_ok);
        w.end_object();
        std::fputs(w.str().c_str(), stdout);
    } else {
        print_field("volume A", fmt(c.volume_a));
        print_field("volume B", fmt(c.volume_b));
        print_field("volume change", fmt(dv) + " (" + fmt(rel * 100.0) + "%)");
        print_field("area A", fmt(c.area_a));
        print_field("area B", fmt(c.area_b));
        print_field("A to B", "max " + fmt(c.a_to_b.max) + ", mean " + fmt(c.a_to_b.mean) + ", rms " +
                                  fmt(c.a_to_b.rms) + " over " + std::to_string(c.a_to_b.samples) + " points");
        print_field("B to A", "max " + fmt(c.b_to_a.max) + ", mean " + fmt(c.b_to_a.mean) + ", rms " +
                                  fmt(c.b_to_a.rms) + " over " + std::to_string(c.b_to_a.samples) + " points");
        print_field("hausdorff", fmt(c.hausdorff));
        if (!distance_ok) std::printf("distance limit exceeded: %s > %s\n", fmt(c.hausdorff).c_str(), fmt(max_distance).c_str());
        if (!volume_ok) std::printf("volume change limit exceeded: %s > %s\n", fmt(rel).c_str(), fmt(max_volume_change).c_str());
    }
    return distance_ok && volume_ok ? kExitOk : kExitProblems;
}

}  // namespace cli
