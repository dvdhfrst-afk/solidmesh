// Pieces shared by the solidmesh commands: exit statuses, mesh input and
// output options, and number formatting.
#ifndef SOLIDMESH_CLI_COMMON_HPP
#define SOLIDMESH_CLI_COMMON_HPP

#include <string>
#include <vector>

#include "args.hpp"
#include "solidmesh/io.hpp"
#include "solidmesh/mesh.hpp"

namespace cli {

// Exit statuses. Documented in docs/cli.md; scripts depend on them.
enum Exit {
    kExitOk = 0,           // success
    kExitProblems = 1,     // the command ran and found problems (check, compare limits)
    kExitUsage = 2,        // bad command line
    kExitIo = 3,           // a file could not be read, parsed or written
    kExitInvalidMesh = 4,  // an input is not a valid solid where one is required
    kExitDegenerate = 5,   // the inputs are in a configuration the operation refuses
    kExitInternal = 6      // a result failed its own checks
};

struct Command {
    const char* name;
    const char* summary;
    const char* help;  // full usage text
    int (*run)(const std::vector<std::string>& args);
};

const std::vector<Command>& command_table();
const Command* find_command(const std::string& name);

// Options for reading meshes: --no-weld, --weld-tol T.
struct InputOptions {
    solidmesh::ReadOptions read;
    bool quiet = false;  // suppress reader warnings on stderr
};
// Consumes `opt` if it is an input option. Returns false otherwise.
bool take_input_option(ArgCursor& cur, const std::string& opt, InputOptions* in);

// Options for writing meshes: -o/--output PATH, --format F, --name NAME.
struct OutputOptions {
    std::string path;
    solidmesh::WriteOptions write;
};
bool take_output_option(ArgCursor& cur, const std::string& opt, OutputOptions* out);
// Fails with a usage error when no output path was given.
void require_output(const OutputOptions& out);

// Reads a mesh, printing reader warnings to stderr unless quiet.
solidmesh::TriMesh load_mesh(const std::string& path, const InputOptions& in,
                             solidmesh::ReadInfo* info = nullptr);
void save_mesh(const solidmesh::TriMesh& mesh, const OutputOptions& out);

[[noreturn]] void unknown_option(const std::string& opt);
[[noreturn]] void unexpected_argument(const std::string& arg);

// Numbers for people: 10 significant digits, no "-0".
std::string fmt(double v);
std::string fmt_vec(const solidmesh::Vec3& v);
std::string yes_no(bool b);

// Prints "label:" padded to a fixed width, then the value.
void print_field(const std::string& label, const std::string& value);

}  // namespace cli

#endif
