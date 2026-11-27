// solidmesh: command-line front end to the mesh library.
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#include "commands.hpp"
#include "common.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/version.hpp"

namespace cli {

const std::vector<Command>& command_table() {
    static const std::vector<Command> table = {
        {"info", "counts, topology, size, area and volume", kInfoHelp, run_info},
        {"check", "validate a mesh as a solid (exit 1 if it is not)", kCheckHelp, run_check},
        {"convert", "change file format (OBJ, OFF, STL ASCII or binary)", kConvertHelp, run_convert},
        {"make", "write a box, sphere, icosphere, cylinder or torus", kMakeHelp, run_make},
        {"transform", "translate, rotate, scale, mirror, center or drop", kTransformHelp, run_transform},
        {"boolean", "union, intersection or difference of two solids", kBooleanHelp, run_boolean},
        {"mass", "volume, mass, centroid and inertia tensor", kMassHelp, run_mass},
        {"compare", "volumes and sampled distances between two meshes", kCompareHelp, run_compare},
        {"merge", "put several meshes into one file", kMergeHelp, run_merge},
    };
    return table;
}

}  // namespace cli

namespace {

void print_usage(FILE* to) {
    std::fprintf(to,
                 "usage: solidmesh COMMAND [options] [files]\n"
                 "\n"
                 "Triangle-mesh tools for solid parts: inspect, validate, convert,\n"
                 "generate, transform and combine meshes in OBJ, OFF and STL.\n"
                 "\n"
                 "commands:\n");
    for (const cli::Command& c : cli::command_table()) std::fprintf(to, "  %-10s %s\n", c.name, c.summary);
    std::fprintf(to,
                 "\n"
                 "Run 'solidmesh help COMMAND' for the options of one command.\n"
                 "Exit status: 0 ok, 1 problems found, 2 bad command line, 3 file error,\n"
                 "4 input is not a valid solid, 5 degenerate configuration refused,\n"
                 "6 internal error.\n");
}

int exit_for(solidmesh::ErrorCode code) {
    switch (code) {
        case solidmesh::ErrorCode::InvalidArgument: return cli::kExitUsage;
        case solidmesh::ErrorCode::Io:
        case solidmesh::ErrorCode::Parse: return cli::kExitIo;
        case solidmesh::ErrorCode::InvalidMesh: return cli::kExitInvalidMesh;
        case solidmesh::ErrorCode::Degenerate: return cli::kExitDegenerate;
        case solidmesh::ErrorCode::Internal: return cli::kExitInternal;
    }
    return cli::kExitInternal;
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    if (args.empty()) {
        print_usage(stderr);
        return cli::kExitUsage;
    }
    const std::string& first = args[0];
    if (first == "--version" || first == "version") {
        std::printf("solidmesh %s\n", solidmesh::version());
        return cli::kExitOk;
    }
    if (first == "-h" || first == "--help") {
        print_usage(stdout);
        return cli::kExitOk;
    }
    if (first == "help") {
        if (args.size() == 1) {
            print_usage(stdout);
            return cli::kExitOk;
        }
        const cli::Command* c = cli::find_command(args[1]);
        if (!c) {
            std::fprintf(stderr, "solidmesh: no command named '%s'\n", args[1].c_str());
            return cli::kExitUsage;
        }
        std::fputs(c->help, stdout);
        return cli::kExitOk;
    }
    const cli::Command* cmd = cli::find_command(first);
    if (!cmd) {
        std::fprintf(stderr, "solidmesh: no command named '%s'\n\n", first.c_str());
        print_usage(stderr);
        return cli::kExitUsage;
    }
    std::vector<std::string> rest(args.begin() + 1, args.end());
    for (const std::string& a : rest) {
        if (a == "-h" || a == "--help") {
            std::fputs(cmd->help, stdout);
            return cli::kExitOk;
        }
        if (a == "--") break;
    }
    try {
        int status = cmd->run(rest);
        std::fflush(stdout);
        return status;
    } catch (const cli::UsageError& e) {
        std::fprintf(stderr, "solidmesh %s: %s\nRun 'solidmesh help %s' for usage.\n", cmd->name, e.what(), cmd->name);
        return cli::kExitUsage;
    } catch (const solidmesh::Error& e) {
        std::fprintf(stderr, "solidmesh %s: %s\n", cmd->name, e.what());
        return exit_for(e.code());
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "solidmesh %s: out of memory\n", cmd->name);
        return cli::kExitInternal;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "solidmesh %s: unexpected error: %s\n", cmd->name, e.what());
        return cli::kExitInternal;
    }
}
