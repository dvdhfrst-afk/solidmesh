// A small streaming JSON writer for machine-readable command output.
//
// Numbers are written with the shortest decimal form that reads back to the
// same double, so values survive a round trip through any JSON parser.
// Non-finite numbers, which JSON cannot represent, are written as null.
#ifndef SOLIDMESH_JSON_HPP
#define SOLIDMESH_JSON_HPP

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "solidmesh/vec.hpp"

namespace solidmesh {

class JsonWriter {
public:
    explicit JsonWriter(int indent = 2) : indent_(indent) {}

    JsonWriter& begin_object();
    JsonWriter& end_object();
    JsonWriter& begin_array();
    JsonWriter& end_array();
    // Inside an object, names the next value.
    JsonWriter& key(const std::string& name);

    JsonWriter& value(double v);
    JsonWriter& value(int v) { return value(static_cast<long long>(v)); }
    JsonWriter& value(long long v);
    JsonWriter& value(size_t v) { return value(static_cast<long long>(v)); }
    JsonWriter& value(bool v);
    JsonWriter& value(const std::string& v);
    JsonWriter& value(const char* v) { return value(std::string(v)); }
    JsonWriter& value(const Vec3& v);  // as [x, y, z]
    JsonWriter& value(const Mat3& m);  // as three rows
    JsonWriter& null();

    template <typename T>
    JsonWriter& field(const std::string& name, const T& v) {
        key(name);
        return value(v);
    }

    // The document so far, with a trailing newline once the outermost value is closed.
    std::string str() const;

    static std::string escape(const std::string& s);
    static std::string number(double v);

private:
    void before_value();
    void newline();

    struct Level {
        bool object = false;
        bool empty = true;
    };
    std::vector<Level> stack_;
    std::string out_;
    int indent_;
    bool after_key_ = false;
};

}  // namespace solidmesh

#endif
