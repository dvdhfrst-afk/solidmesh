// solidmesh info and solidmesh check.
#include <algorithm>
#include <cmath>
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/json.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/validate.hpp"

using namespace solidmesh;

namespace cli {

namespace {

struct EdgeStats {
    size_t count = 0;
    double min = 0.0, mean = 0.0, max = 0.0;
};

EdgeStats edge_stats(const TriMesh& mesh) {
    EdgeStats st;
    CompensatedSum sum;
    bool first = true;
    for (const auto& e : unique_edges(mesh)) {
        double len = distance(mesh.vertices[static_cast<size_t>(e[0])], mesh.vertices[static_cast<size_t>(e[1])]);
        if (first) st.min = st.max = len;
        st.min = std::min(st.min, len);
        st.max = std::max(st.max, len);
        sum.add(len);
        ++st.count;
        first = false;
    }
    if (st.count) st.mean = sum.value() / static_cast<double>(st.count);
    return st;
}

double min_angle_degrees(const TriMesh& mesh) {
    double best = 180.0;
    for (size_t f = 0; f < mesh.faces.size(); ++f)
        best = std::min(best, triangle_min_angle(mesh.corner(f, 0), mesh.corner(f, 1), mesh.corner(f, 2)) * 180.0 / kPi);
    return mesh.faces.empty() ? 0.0 : best;
}

std::string elements_text(const Issue& issue) {
    std::string s;
    const char* noun = "faces";
    switch (issue.kind) {
        case IssueKind::DuplicateVertex:
        case IssueKind::IsolatedVertex:
        case IssueKind::NonManifoldVertex: noun = "vertices"; break;
        case IssueKind::BoundaryEdge:
        case IssueKind::NonManifoldEdge:
        case IssueKind::InconsistentOrientation: noun = "edge"; break;
        case IssueKind::InsideOut: noun = "shell with face"; break;
        default: break;
    }
    s = noun;
    for (size_t i = 0; i < issue.elements.size(); ++i) {
        s += (issue.kind == IssueKind::BoundaryEdge || issue.kind == IssueKind::NonManifoldEdge ||
              issue.kind == IssueKind::InconsistentOrientation) && i > 0
                 ? "-"
                 : " ";
        s += std::to_string(issue.elements[i]);
    }
    return s;
}

struct InfoOptions {
    InputOptions in;
    bool json = false;
    std::string path;
};

}  // namespace

const char* const kInfoHelp =
    "usage: solidmesh info [options] FILE\n"
    "\n"
    "Prints counts, topology, size, area and volume of a mesh. The topology\n"
    "numbers come from the half-edge structure; self-intersections are not\n"
    "searched for (use 'solidmesh check' for that).\n"
    "\n"
    "options:\n"
    "  --json            print the results as JSON\n"
    "  --no-weld         keep STL triangle corners separate instead of merging them\n"
    "  --weld-tol T      also merge vertices closer than T\n"
    "  -q, --quiet       do not print reader warnings\n";

int run_info(const std::vector<std::string>& args) {
    InfoOptions o;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!o.path.empty()) unexpected_argument(a);
            o.path = a;
        } else if (a == "--json") {
            cur.no_value(a);
            o.json = true;
        } else if (!take_input_option(cur, a, &o.in)) {
            unknown_option(a);
        }
    }
    if (o.path.empty()) throw UsageError("give a mesh file");
    ReadInfo ri;
    TriMesh mesh = load_mesh(o.path, o.in, &ri);
    ValidationOptions vo;
    vo.check_self_intersections = false;
    ValidationReport rep = validate_mesh(mesh, vo);
    Aabb box = mesh.bounds();
    Vec3 size = box.empty() ? Vec3{} : box.size();
    MassProperties mp = mass_properties(mesh);
    EdgeStats es = edge_stats(mesh);
    double angle = min_angle_degrees(mesh);
    bool solid_like = rep.closed && rep.oriented && rep.manifold;

    if (o.json) {
        JsonWriter w;
        w.begin_object();
        w.field("file", o.path);
        w.field("format", format_name(ri.format));
        if (!ri.solid_name.empty()) w.field("solid_name", ri.solid_name);
        w.field("vertices", rep.vertices);
        w.field("faces", rep.faces);
        w.field("edges", rep.edges);
        w.field("shells", rep.shells);
        w.field("euler", rep.euler);
        if (rep.genus >= 0) w.field("genus", rep.genus);
        else w.key("genus").null();
        w.field("boundary_loops", rep.boundary_loops);
        w.field("closed", rep.closed);
        w.field("manifold", rep.manifold);
        w.field("oriented", rep.oriented);
        w.key("bounds").begin_object();
        if (box.empty()) {
            w.key("min").null();
            w.key("max").null();
        } else {
            w.field("min", box.lo);
            w.field("max", box.hi);
        }
        w.end_object();
        w.field("size", size);
        w.field("area", mp.area);
        w.field("volume", mp.volume);
        if (solid_like && mp.volume != 0.0) w.field("centroid", mp.centroid);
        else w.key("centroid").null();
        w.key("edge_length").begin_object();
        w.field("min", es.min).field("mean", es.mean).field("max", es.max);
        w.end_object();
        w.field("min_angle_degrees", angle);
        w.key("weld").begin_object();
        w.field("vertices_merged", ri.weld.vertices_merged);
        w.field("faces_removed", ri.weld.faces_removed);
        w.end_object();
        w.key("warnings").begin_array();
        for (const std::string& s : ri.warnings) w.value(s);
        w.end_array();
        w.end_object();
        std::fputs(w.str().c_str(), stdout);
        return kExitOk;
    }

    print_field("file", o.path);
    std::string fmt_line = format_name(ri.format);
    if (!ri.solid_name.empty()) fmt_line += ", solid '" + ri.solid_name + "'";
    print_field("format", fmt_line);
    if (ri.weld.vertices_merged || ri.weld.faces_removed)
        print_field("welded", std::to_string(ri.weld.vertices_merged) + " vertices merged, " +
                                  std::to_string(ri.weld.faces_removed) + " faces dropped");
    if (ri.polygons_split) print_field("polygons", std::to_string(ri.polygons_split) + " split into triangles");
    print_field("vertices", std::to_string(rep.vertices));
    print_field("faces", std::to_string(rep.faces));
    print_field("edges", std::to_string(rep.edges));
    print_field("shells", std::to_string(rep.shells));
    print_field("euler", std::to_string(rep.euler));
    print_field("genus", rep.genus >= 0 ? std::to_string(rep.genus) : std::string("n/a"));
    print_field("closed", yes_no(rep.closed) + (rep.boundary_loops ? " (" + std::to_string(rep.boundary_loops) +
                                                                          " boundary loop" +
                                                                          (rep.boundary_loops == 1 ? "" : "s") + ")"
                                                                    : std::string()));
    print_field("manifold", yes_no(rep.manifold));
    print_field("oriented", yes_no(rep.oriented));
    if (!box.empty()) {
        print_field("bounds", fmt_vec(box.lo) + "  to  " + fmt_vec(box.hi));
        print_field("size", fmt(size.x) + " x " + fmt(size.y) + " x " + fmt(size.z));
    }
    print_field("area", fmt(mp.area));
    print_field("volume", fmt(mp.volume) + (solid_like ? "" : " (not a closed solid)"));
    if (solid_like && mp.volume != 0.0) print_field("centroid", fmt_vec(mp.centroid));
    if (es.count)
        print_field("edge length", "min " + fmt(es.min) + ", mean " + fmt(es.mean) + ", max " + fmt(es.max));
    if (!mesh.faces.empty()) print_field("min angle", fmt(angle) + " degrees");
    return kExitOk;
}

const char* const kCheckHelp =
    "usage: solidmesh check [options] FILE\n"
    "\n"
    "Validates a mesh as a solid: indices, degenerate and duplicate faces,\n"
    "open edges, non-manifold edges and vertices, inconsistent orientation,\n"
    "inside-out shells and self-intersections (found with exact predicates).\n"
    "Exits with status 0 when the mesh is a valid solid and 1 when it is not.\n"
    "Unused and duplicate vertices are reported but do not fail the check.\n"
    "\n"
    "options:\n"
    "  --json                    print the report as JSON\n"
    "  --no-self-intersections   skip the self-intersection search\n"
    "  --max-issues N            examples to list per kind of problem (default 5)\n"
    "  --no-weld, --weld-tol T   as for 'solidmesh info'\n"
    "  -q, --quiet               do not print reader warnings\n";

int run_check(const std::vector<std::string>& args) {
    InfoOptions o;
    ValidationOptions vo;
    vo.max_examples_per_kind = 5;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!o.path.empty()) unexpected_argument(a);
            o.path = a;
        } else if (a == "--json") {
            cur.no_value(a);
            o.json = true;
        } else if (a == "--no-self-intersections") {
            cur.no_value(a);
            vo.check_self_intersections = false;
        } else if (a == "--max-issues") {
            vo.max_examples_per_kind = static_cast<size_t>(parse_integer(cur.value(a), a, 0, 1000000));
        } else if (!take_input_option(cur, a, &o.in)) {
            unknown_option(a);
        }
    }
    if (o.path.empty()) throw UsageError("give a mesh file");
    TriMesh mesh = load_mesh(o.path, o.in);
    ValidationReport rep = validate_mesh(mesh, vo);
    bool ok = rep.is_solid();

    if (o.json) {
        JsonWriter w;
        w.begin_object();
        w.field("file", o.path);
        w.field("solid", ok);
        w.field("vertices", rep.vertices);
        w.field("faces", rep.faces);
        w.field("shells", rep.shells);
        w.field("euler", rep.euler);
        if (rep.genus >= 0) w.field("genus", rep.genus);
        else w.key("genus").null();
        w.field("closed", rep.closed);
        w.field("manifold", rep.manifold);
        w.field("oriented", rep.oriented);
        w.field("self_intersections_checked", rep.self_intersections_checked);
        w.field("volume", rep.volume);
        w.key("counts").begin_object();
        for (int k = 0; k < kIssueKindCount; ++k) {
            IssueKind kind = static_cast<IssueKind>(k);
            std::string name = issue_kind_name(kind);
            std::replace(name.begin(), name.end(), ' ', '_');
            std::replace(name.begin(), name.end(), '-', '_');
            w.field(name, rep.count(kind));
        }
        w.end_object();
        w.key("examples").begin_array();
        for (const Issue& is : rep.examples) {
            w.begin_object();
            w.field("kind", issue_kind_name(is.kind));
            w.field("fatal", issue_is_fatal(is.kind));
            w.key("elements").begin_array();
            for (int e : is.elements) w.value(e);
            w.end_array();
            w.field("location", is.location);
            w.end_object();
        }
        w.end_array();
        w.end_object();
        std::fputs(w.str().c_str(), stdout);
        return ok ? kExitOk : kExitProblems;
    }

    std::printf("%s: %zu vertices, %zu faces, %d shell%s\n", o.path.c_str(), rep.vertices, rep.faces, rep.shells,
                rep.shells == 1 ? "" : "s");
    for (int k = 0; k < kIssueKindCount; ++k) {
        IssueKind kind = static_cast<IssueKind>(k);
        size_t n = rep.count(kind);
        if (n == 0) continue;
        std::printf("  %s%s\n", issue_count_text(kind, n).c_str(), issue_is_fatal(kind) ? "" : " (tolerated)");
        for (const Issue& is : rep.examples) {
            if (is.kind != kind) continue;
            std::printf("    %s near %s\n", elements_text(is).c_str(), fmt_vec(is.location).c_str());
        }
    }
    if (!vo.check_self_intersections) std::printf("  self-intersections not checked\n");
    if (ok) {
        std::printf("ok: closed, manifold, outward-oriented solid, volume %s, genus %d\n", fmt(rep.volume).c_str(),
                    rep.genus);
    } else {
        std::printf("not a valid solid: %s\n", rep.summary().c_str());
    }
    return ok ? kExitOk : kExitProblems;
}

}  // namespace cli
