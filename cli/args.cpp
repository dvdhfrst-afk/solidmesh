#include "args.hpp"

#include <cerrno>
#include <cmath>
#include <cstdlib>

namespace cli {

namespace {

bool looks_numeric(const std::string& s) {
    if (s.size() < 2 || s[0] != '-') return false;
    char c = s[1];
    return (c >= '0' && c <= '9') || c == '.';
}

}  // namespace

bool ArgCursor::next(std::string* arg, bool* option) {
    has_inline_ = false;
    inline_value_.clear();
    if (!options_ended_ && pos_ < args_.size() && args_[pos_] == "--") {
        options_ended_ = true;
        ++pos_;
    }
    if (pos_ >= args_.size()) return false;
    const std::string& a = args_[pos_++];
    if (options_ended_ || a.size() < 2 || a[0] != '-' || looks_numeric(a)) {
        *option = false;
        *arg = a;
        return true;
    }
    *option = true;
    size_t eq = a.find('=');
    if (a.compare(0, 2, "--") == 0 && eq != std::string::npos) {
        has_inline_ = true;
        inline_value_ = a.substr(eq + 1);
        *arg = a.substr(0, eq);
    } else {
        *arg = a;
    }
    return true;
}

std::string ArgCursor::value(const std::string& option) {
    if (has_inline_) {
        has_inline_ = false;
        return inline_value_;
    }
    if (pos_ >= args_.size()) throw UsageError("option " + option + " needs a value");
    return args_[pos_++];
}

void ArgCursor::no_value(const std::string& option) {
    if (has_inline_) throw UsageError("option " + option + " does not take a value");
}

double parse_number(const std::string& text, const std::string& what) {
    const char* s = text.c_str();
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(s, &end);
    if (text.empty() || end != s + text.size() || !std::isfinite(v))
        throw UsageError(what + " must be a number, not '" + text + "'");
    return v;
}

double parse_positive(const std::string& text, const std::string& what) {
    double v = parse_number(text, what);
    if (!(v > 0.0)) throw UsageError(what + " must be positive, not '" + text + "'");
    return v;
}

long long parse_integer(const std::string& text, const std::string& what, long long lo, long long hi) {
    const char* s = text.c_str();
    char* end = nullptr;
    errno = 0;
    long long v = std::strtoll(s, &end, 10);
    if (text.empty() || end != s + text.size() || errno == ERANGE)
        throw UsageError(what + " must be a whole number, not '" + text + "'");
    if (v < lo || v > hi)
        throw UsageError(what + " must be between " + std::to_string(lo) + " and " + std::to_string(hi));
    return v;
}

uint64_t parse_seed(const std::string& text, const std::string& what) {
    const char* s = text.c_str();
    char* end = nullptr;
    errno = 0;
    unsigned long long v = std::strtoull(s, &end, 10);
    if (text.empty() || text[0] == '-' || end != s + text.size() || errno == ERANGE)
        throw UsageError(what + " must be a whole number, not '" + text + "'");
    return static_cast<uint64_t>(v);
}

std::vector<std::string> split_commas(const std::string& text) {
    std::vector<std::string> parts;
    size_t start = 0;
    while (true) {
        size_t comma = text.find(',', start);
        parts.push_back(text.substr(start, comma == std::string::npos ? std::string::npos : comma - start));
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return parts;
}

solidmesh::Vec3 parse_vec3(const std::string& text, const std::string& what, bool allow_scalar) {
    std::vector<std::string> parts = split_commas(text);
    if (parts.size() == 1 && allow_scalar) {
        double v = parse_number(parts[0], what);
        return {v, v, v};
    }
    if (parts.size() != 3)
        throw UsageError(what + (allow_scalar ? " must be one number or three numbers like 1,2,3"
                                              : " must be three numbers like 1,2,3"));
    return {parse_number(parts[0], what), parse_number(parts[1], what), parse_number(parts[2], what)};
}

}  // namespace cli
