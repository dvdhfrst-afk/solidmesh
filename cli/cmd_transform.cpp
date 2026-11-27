// solidmesh transform: move, rotate, scale and mirror a mesh.
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/transform.hpp"

using namespace solidmesh;

namespace cli {

const char* const kTransformHelp =
    "usage: solidmesh transform INPUT [steps] -o OUTPUT\n"
    "\n"
    "Applies transform steps in the order given on the command line. Each\n"
    "step acts on the result of the steps before it, so '--rotate-z 90\n"
    "--translate 10,0,0' turns the part and then moves it along x.\n"
    "Rotations by multiples of 90 degrees about a coordinate axis are exact.\n"
    "A mirror, or a scale with an odd number of negative factors, turns the\n"
    "faces around as well so the result still faces outward.\n"
    "\n"
    "steps:\n"
    "  --translate X,Y,Z     move by the vector\n"
    "  --scale S | X,Y,Z     scale about the origin\n"
    "  --rotate-x DEG        rotate about the x axis (also --rotate-y, --rotate-z)\n"
    "  --rotate AX,AY,AZ,DEG rotate about an axis through the origin\n"
    "  --mirror x|y|z        reflect across the plane through the origin normal to the axis\n"
    "  --center              move the bounding box center to the origin\n"
    "  --drop                move the part so its lowest point sits on z = 0\n"
    "\n"
    "options:\n"
    "  -o, --output PATH, --format F, --name NAME   as for 'solidmesh convert'\n"
    "  --no-weld, --weld-tol T, -q                  as for 'solidmesh convert'\n";

namespace {

Vec3 bbox_center(const TriMesh& m) {
    Aabb b = m.bounds();
    if (b.empty()) throw UsageError("cannot center an empty mesh");
    return b.center();
}

}  // namespace

int run_transform(const std::vector<std::string>& args) {
    InputOptions in;
    OutputOptions out;
    std::string input;
    struct Step {
        std::string name, value;
    };
    std::vector<Step> steps;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!input.empty()) unexpected_argument(a);
            input = a;
        } else if (a == "--translate" || a == "--scale" || a == "--rotate-x" || a == "--rotate-y" ||
                   a == "--rotate-z" || a == "--rotate" || a == "--mirror") {
            steps.push_back({a, cur.value(a)});
        } else if (a == "--center" || a == "--drop") {
            cur.no_value(a);
            steps.push_back({a, ""});
        } else if (!take_input_option(cur, a, &in) && !take_output_option(cur, a, &out)) {
            unknown_option(a);
        }
    }
    if (input.empty()) throw UsageError("give an input file");
    require_output(out);
    // Parse every step before reading the file, so mistakes are caught early.
    std::vector<Affine> fixed(steps.size());
    for (size_t i = 0; i < steps.size(); ++i) {
        const Step& s = steps[i];
        if (s.name == "--translate") {
            fixed[i] = Affine::translation(parse_vec3(s.value, s.name));
        } else if (s.name == "--scale") {
            Vec3 f = parse_vec3(s.value, s.name, true);
            if (f.x == 0.0 || f.y == 0.0 || f.z == 0.0) throw UsageError("--scale factors must not be zero");
            fixed[i] = Affine::scaling(f);
        } else if (s.name == "--rotate-x" || s.name == "--rotate-y" || s.name == "--rotate-z") {
            Vec3 axis{s.name == "--rotate-x" ? 1.0 : 0.0, s.name == "--rotate-y" ? 1.0 : 0.0,
                      s.name == "--rotate-z" ? 1.0 : 0.0};
            fixed[i] = Affine::rotation(axis, parse_number(s.value, s.name));
        } else if (s.name == "--rotate") {
            std::vector<std::string> p = split_commas(s.value);
            if (p.size() != 4) throw UsageError("--rotate needs AX,AY,AZ,DEG");
            Vec3 axis{parse_number(p[0], s.name), parse_number(p[1], s.name), parse_number(p[2], s.name)};
            if (norm2(axis) == 0.0) throw UsageError("--rotate axis must not be zero");
            fixed[i] = Affine::rotation(axis, parse_number(p[3], s.name));
        } else if (s.name == "--mirror") {
            int axis = s.value == "x" ? 0 : s.value == "y" ? 1 : s.value == "z" ? 2 : -1;
            if (axis < 0) throw UsageError("--mirror takes x, y or z");
            fixed[i] = Affine::mirror(axis);
        }
    }
    TriMesh mesh = load_mesh(input, in);
    for (size_t i = 0; i < steps.size(); ++i) {
        if (steps[i].name == "--center") {
            transform_mesh(mesh, Affine::translation(-bbox_center(mesh)));
        } else if (steps[i].name == "--drop") {
            Aabb b = mesh.bounds();
            if (b.empty()) throw UsageError("cannot drop an empty mesh");
            transform_mesh(mesh, Affine::translation({0, 0, -b.lo.z}));
        } else {
            transform_mesh(mesh, fixed[i]);
        }
    }
    save_mesh(mesh, out);
    if (!in.quiet)
        std::fprintf(stderr, "wrote %s: %zu steps applied\n", out.path.c_str(), steps.size());
    return kExitOk;
}

}  // namespace cli
