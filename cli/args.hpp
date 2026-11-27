// Command-line argument handling shared by the solidmesh commands.
#ifndef SOLIDMESH_CLI_ARGS_HPP
#define SOLIDMESH_CLI_ARGS_HPP

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "solidmesh/vec.hpp"

namespace cli {

// A mistake in how a command was invoked. Reported with exit status 2.
class UsageError : public std::runtime_error {
public:
    explicit UsageError(const std::string& what) : std::runtime_error(what) {}
};

// Walks the arguments of one command. Options may be written as
// "--name value" or "--name=value"; "--" ends option parsing.
class ArgCursor {
public:
    explicit ArgCursor(std::vector<std::string> args) : args_(std::move(args)) {}

    // Takes the next argument into *arg; false when none are left. Sets
    // *option when it is an option (starts with "-" and is not a lone "-" or
    // a negative number), in which case *arg is the option name without any
    // "=value" part.
    bool next(std::string* arg, bool* option);

    // The value for the option just returned by next(): the "=value" part if
    // there was one, otherwise the following argument.
    std::string value(const std::string& option);

    // Fails if the option just returned carried an "=value" it does not take.
    void no_value(const std::string& option);

private:
    std::vector<std::string> args_;
    size_t pos_ = 0;
    bool options_ended_ = false;
    bool has_inline_ = false;
    std::string inline_value_;
};

double parse_number(const std::string& text, const std::string& what);
double parse_positive(const std::string& text, const std::string& what);
long long parse_integer(const std::string& text, const std::string& what, long long lo, long long hi);
uint64_t parse_seed(const std::string& text, const std::string& what);

// "x,y,z". With allow_scalar, a single number means the same value three times.
solidmesh::Vec3 parse_vec3(const std::string& text, const std::string& what, bool allow_scalar = false);

// Splits "a,b,c" on commas.
std::vector<std::string> split_commas(const std::string& text);

}  // namespace cli

#endif
