// The solidmesh commands. Each takes its own arguments (without the command
// name) and returns an exit status; usage mistakes throw UsageError and
// library failures throw solidmesh::Error, which main() turns into messages.
#ifndef SOLIDMESH_CLI_COMMANDS_HPP
#define SOLIDMESH_CLI_COMMANDS_HPP

#include <string>
#include <vector>

namespace cli {

extern const char* const kInfoHelp;
extern const char* const kCheckHelp;
extern const char* const kConvertHelp;
extern const char* const kMergeHelp;
extern const char* const kMakeHelp;
extern const char* const kTransformHelp;
extern const char* const kBooleanHelp;
extern const char* const kMassHelp;
extern const char* const kCompareHelp;

int run_info(const std::vector<std::string>& args);
int run_check(const std::vector<std::string>& args);
int run_convert(const std::vector<std::string>& args);
int run_merge(const std::vector<std::string>& args);
int run_make(const std::vector<std::string>& args);
int run_transform(const std::vector<std::string>& args);
int run_boolean(const std::vector<std::string>& args);
int run_mass(const std::vector<std::string>& args);
int run_compare(const std::vector<std::string>& args);

}  // namespace cli

#endif
