#include "common.hpp"

#include <cmath>
#include <cstdio>

namespace cli {

const Command* find_command(const std::string& name) {
    for (const Command& c : command_table())
        if (name == c.name) return &c;
    return nullptr;
}

bool take_input_option(ArgCursor& cur, const std::string& opt, InputOptions* in) {
    if (opt == "--no-weld") {
        cur.no_value(opt);
        in->read.weld_stl = false;
        return true;
    }
    if (opt == "--weld-tol") {
        double t = parse_number(cur.value(opt), "--weld-tol");
        if (t < 0.0) throw UsageError("--weld-tol must not be negative");
        in->read.weld_tolerance = t;
        return true;
    }
    if (opt == "--quiet" || opt == "-q") {
        cur.no_value(opt);
        in->quiet = true;
        return true;
    }
    return false;
}

bool take_output_option(ArgCursor& cur, const std::string& opt, OutputOptions* out) {
    if (opt == "-o" || opt == "--output") {
        out->path = cur.value(opt);
        if (out->path.empty()) throw UsageError("the output path is empty");
        return true;
    }
    if (opt == "--format") {
        std::string f = cur.value(opt);
        if (!solidmesh::parse_format_name(f, &out->write.format))
            throw UsageError("unknown format '" + f + "' (use obj, off, stl, stl-binary or stl-ascii)");
        return true;
    }
    if (opt == "--name") {
        out->write.solid_name = cur.value(opt);
        return true;
    }
    return false;
}

void require_output(const OutputOptions& out) {
    if (out.path.empty()) throw UsageError("give an output file with -o PATH");
}

solidmesh::TriMesh load_mesh(const std::string& path, const InputOptions& in, solidmesh::ReadInfo* info_out) {
    solidmesh::ReadInfo info;
    solidmesh::TriMesh mesh = solidmesh::read_mesh(path, in.read, &info);
    if (!in.quiet)
        for (const std::string& w : info.warnings) std::fprintf(stderr, "solidmesh: %s: %s\n", path.c_str(), w.c_str());
    if (info_out) *info_out = info;
    return mesh;
}

void save_mesh(const solidmesh::TriMesh& mesh, const OutputOptions& out) {
    solidmesh::write_mesh(out.path, mesh, out.write);
}

void unknown_option(const std::string& opt) { throw UsageError("unknown option " + opt); }

void unexpected_argument(const std::string& arg) { throw UsageError("unexpected argument '" + arg + "'"); }

std::string fmt(double v) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.10g", v);
    std::string s = buf;
    if (s == "-0") s = "0";
    return s;
}

std::string fmt_vec(const solidmesh::Vec3& v) { return fmt(v.x) + " " + fmt(v.y) + " " + fmt(v.z); }

std::string yes_no(bool b) { return b ? "yes" : "no"; }

void print_field(const std::string& label, const std::string& value) {
    std::string l = label + ":";
    if (l.size() < 16) l.append(16 - l.size(), ' ');
    else l += ' ';
    std::printf("%s%s\n", l.c_str(), value.c_str());
}

}  // namespace cli
