// Helpers shared by the format readers and writers. Not part of the public API.
#ifndef SOLIDMESH_IO_INTERNAL_HPP
#define SOLIDMESH_IO_INTERNAL_HPP

#include <cstdlib>
#include <string>
#include <vector>

#include "solidmesh/error.hpp"
#include "solidmesh/io.hpp"

namespace solidmesh {
namespace io_detail {

// Splits text into lines (accepting \n, \r\n and \r) and lines into
// whitespace-separated tokens, remembering line numbers for messages.
class LineReader {
public:
    explicit LineReader(const std::string& text) : text_(text) {}

    // Reads the next line's tokens; returns false at the end of the data.
    bool next(std::vector<std::string>& tokens);
    int line() const { return line_; }

private:
    const std::string& text_;
    size_t pos_ = 0;
    int line_ = 0;
};

[[noreturn]] inline void parse_error(const std::string& source, int line, const std::string& what) {
    throw Error(ErrorCode::Parse, source + ":" + std::to_string(line) + ": " + what);
}

// Parses a whole token as a finite double.
bool parse_double(const std::string& token, double* out);
// Parses a whole token as an integer.
bool parse_int(const std::string& token, long long* out);

std::string format_double(double v);

TriMesh read_obj(const std::string& data, const std::string& source, ReadInfo& info);
TriMesh read_off(const std::string& data, const std::string& source, ReadInfo& info);
TriMesh read_stl_ascii(const std::string& data, const std::string& source, ReadInfo& info);
TriMesh read_stl_binary(const std::string& data, const std::string& source, ReadInfo& info);
// True when the data has exactly the size a binary STL with its triangle count would have.
bool looks_like_binary_stl(const std::string& data);

std::string write_obj(const TriMesh& mesh);
std::string write_off(const TriMesh& mesh);
std::string write_stl_ascii(const TriMesh& mesh, const std::string& name);
std::string write_stl_binary(const TriMesh& mesh, const std::string& name);

}  // namespace io_detail
}  // namespace solidmesh

#endif
