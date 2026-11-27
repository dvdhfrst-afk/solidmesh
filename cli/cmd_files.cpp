// solidmesh convert and solidmesh merge.
#include <cstdio>

#include "commands.hpp"
#include "common.hpp"

using namespace solidmesh;

namespace cli {

const char* const kConvertHelp =
    "usage: solidmesh convert [options] INPUT -o OUTPUT\n"
    "\n"
    "Reads a mesh in one format and writes it in another. The output format\n"
    "comes from the file extension (.obj, .off, .stl) unless --format is given;\n"
    "STL output is binary unless the format is stl-ascii. STL input is welded\n"
    "into an indexed mesh, so converting STL to OBJ recovers shared vertices.\n"
    "\n"
    "options:\n"
    "  -o, --output PATH   file to write\n"
    "  --format F          obj, off, stl (binary), stl-binary or stl-ascii\n"
    "  --name NAME         solid name stored in STL output (default solidmesh)\n"
    "  --compact           drop unused vertices and faces that repeat a vertex\n"
    "  --no-weld           keep STL triangle corners separate\n"
    "  --weld-tol T        also merge vertices closer than T\n"
    "  -q, --quiet         do not print reader warnings\n";

int run_convert(const std::vector<std::string>& args) {
    InputOptions in;
    OutputOptions out;
    std::string input;
    bool compact = false;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) {
            if (!input.empty()) unexpected_argument(a);
            input = a;
        } else if (a == "--compact") {
            cur.no_value(a);
            compact = true;
        } else if (!take_input_option(cur, a, &in) && !take_output_option(cur, a, &out)) {
            unknown_option(a);
        }
    }
    if (input.empty()) throw UsageError("give an input file");
    require_output(out);
    ReadInfo info;
    TriMesh mesh = load_mesh(input, in, &info);
    if (compact) {
        mesh.remove_repeated_index_faces();
        mesh.remove_unused_vertices();
    }
    save_mesh(mesh, out);
    if (!in.quiet)
        std::fprintf(stderr, "wrote %s: %zu vertices, %zu faces\n", out.path.c_str(), mesh.vertices.size(),
                     mesh.faces.size());
    return kExitOk;
}

const char* const kMergeHelp =
    "usage: solidmesh merge [options] INPUT... -o OUTPUT\n"
    "\n"
    "Writes several meshes into one file without combining their volumes:\n"
    "the result simply holds all their faces. Use it to keep a part and its\n"
    "fixtures together, or to build multi-shell test inputs. Use\n"
    "'solidmesh boolean union' to fuse overlapping solids.\n"
    "\n"
    "options:\n"
    "  -o, --output PATH, --format F, --name NAME   as for 'solidmesh convert'\n"
    "  --no-weld, --weld-tol T, -q                  as for 'solidmesh convert'\n";

int run_merge(const std::vector<std::string>& args) {
    InputOptions in;
    OutputOptions out;
    std::vector<std::string> inputs;
    ArgCursor cur(args);
    std::string a;
    bool opt;
    while (cur.next(&a, &opt)) {
        if (!opt) inputs.push_back(a);
        else if (!take_input_option(cur, a, &in) && !take_output_option(cur, a, &out)) unknown_option(a);
    }
    if (inputs.empty()) throw UsageError("give at least one input file");
    require_output(out);
    TriMesh all;
    for (const std::string& path : inputs) all.append(load_mesh(path, in));
    save_mesh(all, out);
    if (!in.quiet)
        std::fprintf(stderr, "wrote %s: %zu vertices, %zu faces from %zu files\n", out.path.c_str(),
                     all.vertices.size(), all.faces.size(), inputs.size());
    return kExitOk;
}

}  // namespace cli
