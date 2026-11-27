#include "solidmesh/primitives.hpp"

#include <cmath>
#include <map>
#include <string>
#include <utility>

#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"

namespace solidmesh {

namespace {

void require(bool ok, const std::string& what) {
    if (!ok) throw Error(ErrorCode::InvalidArgument, what);
}

bool positive(double v) { return std::isfinite(v) && v > 0.0; }

// Angle 2 pi k / n with exact values at the quarter turns.
void unit_circle(int k, int n, double* c, double* s) {
    if (4 * k % n == 0) {
        static const double cs[4][2] = {{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}};
        int q = (4 * k / n) % 4;
        *c = cs[q][0];
        *s = cs[q][1];
        return;
    }
    double a = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(n);
    *c = std::cos(a);
    *s = std::sin(a);
}

}  // namespace

TriMesh make_box(const Vec3& size, int divisions) {
    require(positive(size.x) && positive(size.y) && positive(size.z),
            "box edge lengths must be positive");
    require(divisions >= 1 && divisions <= 1000, "box divisions must be between 1 and 1000");
    const int n = divisions;
    const Vec3 lo = size * -0.5, hi = size * 0.5;
    auto coord = [&](int axis, int i) {
        if (i == 0) return lo[axis];
        if (i == n) return hi[axis];
        return lo[axis] + size[axis] * (static_cast<double>(i) / n);
    };
    TriMesh mesh;
    std::map<std::array<int, 3>, int> index;
    auto vertex = [&](int i, int j, int k) {
        std::array<int, 3> key{i, j, k};
        auto it = index.find(key);
        if (it != index.end()) return it->second;
        int id = static_cast<int>(mesh.vertices.size());
        mesh.vertices.push_back({coord(0, i), coord(1, j), coord(2, k)});
        index.emplace(key, id);
        return id;
    };
    // For each face: the fixed axis, its lattice value, and the in-plane axes
    // (u, v) ordered so that u x v points out of the box.
    struct FaceSpec {
        int axis, value, u, v;
    };
    const FaceSpec specs[6] = {{0, n, 1, 2}, {0, 0, 2, 1}, {1, n, 2, 0},
                               {1, 0, 0, 2}, {2, n, 0, 1}, {2, 0, 1, 0}};
    for (const FaceSpec& fs : specs) {
        for (int a = 0; a < n; ++a) {
            for (int b = 0; b < n; ++b) {
                int ids[4];
                const int du[4] = {0, 1, 1, 0}, dv[4] = {0, 0, 1, 1};
                for (int c = 0; c < 4; ++c) {
                    int l[3];
                    l[fs.axis] = fs.value;
                    l[fs.u] = a + du[c];
                    l[fs.v] = b + dv[c];
                    ids[c] = vertex(l[0], l[1], l[2]);
                }
                mesh.faces.push_back({ids[0], ids[1], ids[2]});
                mesh.faces.push_back({ids[0], ids[2], ids[3]});
            }
        }
    }
    return mesh;
}

TriMesh make_uv_sphere(double radius, int segments, int rings) {
    require(positive(radius), "sphere radius must be positive");
    require(segments >= 3 && segments <= 100000, "sphere segments must be at least 3");
    require(rings >= 2 && rings <= 100000, "sphere rings must be at least 2");
    TriMesh mesh;
    mesh.vertices.push_back({0.0, 0.0, radius});
    for (int i = 1; i < rings; ++i) {
        double theta = kPi * static_cast<double>(i) / rings;
        double z = radius * std::cos(theta), rho = radius * std::sin(theta);
        if (2 * i == rings) z = 0.0;
        for (int j = 0; j < segments; ++j) {
            double c, s;
            unit_circle(j, segments, &c, &s);
            mesh.vertices.push_back({rho * c, rho * s, z});
        }
    }
    int south = static_cast<int>(mesh.vertices.size());
    mesh.vertices.push_back({0.0, 0.0, -radius});
    auto ring = [&](int i, int j) { return 1 + (i - 1) * segments + (j % segments); };
    for (int j = 0; j < segments; ++j) mesh.faces.push_back({0, ring(1, j), ring(1, j + 1)});
    for (int i = 1; i + 1 < rings; ++i) {
        for (int j = 0; j < segments; ++j) {
            int u0 = ring(i, j), u1 = ring(i, j + 1), l0 = ring(i + 1, j), l1 = ring(i + 1, j + 1);
            mesh.faces.push_back({u0, l0, l1});
            mesh.faces.push_back({u0, l1, u1});
        }
    }
    for (int j = 0; j < segments; ++j)
        mesh.faces.push_back({south, ring(rings - 1, j + 1), ring(rings - 1, j)});
    return mesh;
}

TriMesh make_icosphere(double radius, int subdivisions) {
    require(positive(radius), "sphere radius must be positive");
    require(subdivisions >= 0 && subdivisions <= 8, "icosphere subdivisions must be between 0 and 8");
    const double t = (1.0 + std::sqrt(5.0)) / 2.0;
    TriMesh mesh;
    const double base[12][3] = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0},
                                {0, -1, t}, {0, 1, t}, {0, -1, -t}, {0, 1, -t},
                                {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
    for (const auto& b : base) mesh.vertices.push_back(normalized(Vec3{b[0], b[1], b[2]}) * radius);
    mesh.faces = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                  {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                  {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                  {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
    for (int level = 0; level < subdivisions; ++level) {
        std::map<std::pair<int, int>, int> mid;
        auto midpoint = [&](int a, int b) {
            std::pair<int, int> key{std::min(a, b), std::max(a, b)};
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            Vec3 m = normalized(mesh.vertices[static_cast<size_t>(a)] + mesh.vertices[static_cast<size_t>(b)]) * radius;
            int id = static_cast<int>(mesh.vertices.size());
            mesh.vertices.push_back(m);
            mid.emplace(key, id);
            return id;
        };
        std::vector<Tri> next;
        next.reserve(mesh.faces.size() * 4);
        for (const Tri& f : mesh.faces) {
            int ab = midpoint(f[0], f[1]), bc = midpoint(f[1], f[2]), ca = midpoint(f[2], f[0]);
            next.push_back({f[0], ab, ca});
            next.push_back({f[1], bc, ab});
            next.push_back({f[2], ca, bc});
            next.push_back({ab, bc, ca});
        }
        mesh.faces.swap(next);
    }
    return mesh;
}

TriMesh make_cylinder(double radius, double height, int segments) {
    require(positive(radius), "cylinder radius must be positive");
    require(positive(height), "cylinder height must be positive");
    require(segments >= 3 && segments <= 1000000, "cylinder segments must be at least 3");
    TriMesh mesh;
    const double z0 = -0.5 * height, z1 = 0.5 * height;
    for (int j = 0; j < segments; ++j) {
        double c, s;
        unit_circle(j, segments, &c, &s);
        mesh.vertices.push_back({radius * c, radius * s, z0});
    }
    for (int j = 0; j < segments; ++j) {
        double c, s;
        unit_circle(j, segments, &c, &s);
        mesh.vertices.push_back({radius * c, radius * s, z1});
    }
    int bottom = static_cast<int>(mesh.vertices.size());
    mesh.vertices.push_back({0.0, 0.0, z0});
    int top = bottom + 1;
    mesh.vertices.push_back({0.0, 0.0, z1});
    for (int j = 0; j < segments; ++j) {
        int b0 = j, b1 = (j + 1) % segments, t0 = segments + j, t1 = segments + (j + 1) % segments;
        mesh.faces.push_back({b0, b1, t1});
        mesh.faces.push_back({b0, t1, t0});
        mesh.faces.push_back({top, t0, t1});
        mesh.faces.push_back({bottom, b1, b0});
    }
    return mesh;
}

TriMesh make_torus(double major_radius, double minor_radius, int segments, int minor_segments) {
    require(positive(major_radius) && positive(minor_radius), "torus radii must be positive");
    require(minor_radius < major_radius, "the torus minor radius must be smaller than the major radius");
    require(segments >= 3 && minor_segments >= 3 && segments <= 100000 && minor_segments <= 100000,
            "torus segment counts must be at least 3");
    TriMesh mesh;
    for (int i = 0; i < segments; ++i) {
        double cp, sp;
        unit_circle(i, segments, &cp, &sp);
        for (int j = 0; j < minor_segments; ++j) {
            double ct, st;
            unit_circle(j, minor_segments, &ct, &st);
            double rho = major_radius + minor_radius * ct;
            mesh.vertices.push_back({rho * cp, rho * sp, minor_radius * st});
        }
    }
    auto id = [&](int i, int j) { return (i % segments) * minor_segments + (j % minor_segments); };
    for (int i = 0; i < segments; ++i) {
        for (int j = 0; j < minor_segments; ++j) {
            int p00 = id(i, j), p10 = id(i + 1, j), p11 = id(i + 1, j + 1), p01 = id(i, j + 1);
            mesh.faces.push_back({p00, p10, p11});
            mesh.faces.push_back({p00, p11, p01});
        }
    }
    return mesh;
}

}  // namespace solidmesh
