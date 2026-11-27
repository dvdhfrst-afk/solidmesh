// solidmesh boolean: union, intersection and difference of two solids.
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/boolean.hpp"
#include "solidmesh/json.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/validate.hpp"

using namespace solidmesh;

namespace cli {

const char* const kBooleanHelp =
    "usage: solidmesh boolean OP A B -o OUTPUT [options]\n"
    "\n"
    "Combines two closed solids. OP is union, intersection or difference\n"
    "(A minus B); intersect and subtract are accepted too.\n"
    "\n"
    "Both inputs must be valid solids (see 'solidmesh check'), and they must\n"
    "meet in general position: their surfaces may cross, but must not touch.\n"
    "Shared or coplanar faces, edges lying on the other surface and vertices\n"
    "on the other surface are found with exact arithmetic and refused with\n"
    "exit status 5 and a message saying where. Moving or rotating one input\n"
    "by a small amount resolves them. Inputs that are not valid solids give\n"
    "exit status 4.\n"
    "\n"
    "options:\n"
    "  -o, --output PATH   file to write\n"
    "  --stats             print what the operation did\n"
    "  --json              print the statistics as JSON\n"
    "  --format F, --name NAME, --no-weld, --weld-tol T, -q\n"
    "                      as for 'solidmesh convert'\n";

int run_boolean(const std::vector<std::string>& args) {
    InputOptions in;
    OutputOptions out;
    std::vector<std::string> pos;
    bool stats = false, json = false;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            pos.push_back(a);
        } else if (a == "--stats") {
            cur.no_value(a);
            stats = true;
        } else if (a == "--json") {
            cur.no_value(a);
            json = true;
        } else if (!take_input_option(cur, a, &in) && !take_output_option(cur, a, &out)) {
            unknown_option(a);
        }
    }
    if (pos.size() != 3) throw UsageError("give an operation and two input files");
    BooleanOp op;
    if (!parse_boolean_op(pos[0], &op))
        throw UsageError("unknown operation '" + pos[0] + "' (use union, intersection or difference)");
    require_output(out);
    TriMesh a_mesh = load_mesh(pos[1], in);
    TriMesh b_mesh = load_mesh(pos[2], in);
    require_solid(a_mesh, "the first input (" + pos[1] + ")");
    require_solid(b_mesh, "the second input (" + pos[2] + ")");
    BooleanReport rep;
    TriMesh result = mesh_boolean(a_mesh, b_mesh, op, &rep);
    save_mesh(result, out);
    double volume = signed_volume(result);
    double area = surface_area(result);
    if (json) {
        ValidationOptions vo;
        vo.check_self_intersections = false;
        ValidationReport vr = validate_mesh(result, vo);
        JsonWriter w;
        w.begin_object();
        w.field("operation", boolean_op_name(op));
        w.field("output", out.path);
        w.field("vertices", result.vertices.size());
        w.field("faces", result.faces.size());
        w.field("shells", vr.shells);
        w.field("euler", vr.euler);
        w.field("genus", vr.genus);
        w.field("volume", volume);
        w.field("area", area);
        w.field("volume_a", signed_volume(a_mesh));
        w.field("volume_b", signed_volume(b_mesh));
        w.field("candidate_pairs", rep.candidate_pairs);
        w.field("crossing_pairs", rep.crossing_pairs);
        w.field("cut_points", rep.cut_points);
        w.field("intersection_curves", rep.intersection_curves);
        w.field("cut_faces_a", rep.cut_faces_a);
        w.field("cut_faces_b", rep.cut_faces_b);
        w.field("regions_a", rep.regions_a);
        w.field("regions_b", rep.regions_b);
        w.field("kept_faces_a", rep.kept_faces_a);
        w.field("kept_faces_b", rep.kept_faces_b);
        w.end_object();
        std::fputs(w.str().c_str(), stdout);
    } else if (stats) {
        print_field("operation", boolean_op_name(op));
        print_field("face pairs", std::to_string(rep.candidate_pairs) + " tested, " +
                                      std::to_string(rep.crossing_pairs) + " crossing");
        print_field("curves", std::to_string(rep.intersection_curves) + " (" + std::to_string(rep.cut_points) +
                                  " cut points)");
        print_field("cut faces", std::to_string(rep.cut_faces_a) + " of A, " + std::to_string(rep.cut_faces_b) +
                                     " of B");
        print_field("regions", std::to_string(rep.regions_a) + " of A, " + std::to_string(rep.regions_b) + " of B");
        print_field("kept faces", std::to_string(rep.kept_faces_a) + " from A, " + std::to_string(rep.kept_faces_b) +
                                      " from B");
        print_field("result", std::to_string(result.vertices.size()) + " vertices, " +
                                  std::to_string(result.faces.size()) + " faces");
        print_field("volume", fmt(volume));
        print_field("area", fmt(area));
    }
    if (!in.quiet && !json)
        std::fprintf(stderr, "wrote %s: %s, %zu faces, volume %s\n", out.path.c_str(), boolean_op_name(op),
                     result.faces.size(), fmt(volume).c_str());
    return kExitOk;
}

}  // namespace cli
