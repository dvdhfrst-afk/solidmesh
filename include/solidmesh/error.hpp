// Error type thrown by every solidmesh operation that can fail.
#ifndef SOLIDMESH_ERROR_HPP
#define SOLIDMESH_ERROR_HPP

#include <stdexcept>
#include <string>

namespace solidmesh {

enum class ErrorCode {
    InvalidArgument,  // a parameter is out of range or malformed
    Io,               // a file could not be opened, read or written
    Parse,            // a file was read but its contents are not valid
    InvalidMesh,      // the mesh does not meet the requirements of the operation
    Degenerate,       // the geometry is degenerate for the operation (coplanar, touching, ...)
    Internal          // an internal consistency check failed
};

inline const char* error_code_name(ErrorCode code) {
    switch (code) {
        case ErrorCode::InvalidArgument: return "invalid argument";
        case ErrorCode::Io: return "i/o error";
        case ErrorCode::Parse: return "parse error";
        case ErrorCode::InvalidMesh: return "invalid mesh";
        case ErrorCode::Degenerate: return "degenerate input";
        case ErrorCode::Internal: return "internal error";
    }
    return "error";
}

class Error : public std::runtime_error {
public:
    Error(ErrorCode code, const std::string& message) : std::runtime_error(message), code_(code) {}
    ErrorCode code() const noexcept { return code_; }

private:
    ErrorCode code_;
};

}  // namespace solidmesh

#endif
