#include "solidmesh/weld.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>

#include "solidmesh/error.hpp"

namespace solidmesh {

namespace {

Vec3 canonical(const Vec3& v) {
    return {v.x == 0.0 ? 0.0 : v.x, v.y == 0.0 ? 0.0 : v.y, v.z == 0.0 ? 0.0 : v.z};
}

struct CellKey {
    int64_t x, y, z;
    bool operator==(const CellKey& o) const { return x == o.x && y == o.y && z == o.z; }
};

struct CellHash {
    size_t operator()(const CellKey& k) const {
        uint64_t h = static_cast<uint64_t>(k.x) * 0x9e3779b97f4a7c15ull;
        h ^= static_cast<uint64_t>(k.y) * 0xc2b2ae3d27d4eb4full + (h << 6) + (h >> 2);
        h ^= static_cast<uint64_t>(k.z) * 0x165667b19e3779f9ull + (h << 6) + (h >> 2);
        return static_cast<size_t>(h);
    }
};

// Applies a vertex remap (old index -> representative old index), compacts
// the vertex list to representatives in their original order and drops faces
// that collapsed.
WeldResult apply_remap(TriMesh& mesh, const std::vector<int>& rep) {
    WeldResult result;
    std::vector<int> new_index(mesh.vertices.size(), -1);
    std::vector<Vec3> kept;
    kept.reserve(mesh.vertices.size());
    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        if (rep[i] == static_cast<int>(i)) {
            new_index[i] = static_cast<int>(kept.size());
            kept.push_back(mesh.vertices[i]);
        }
    }
    result.vertices_merged = mesh.vertices.size() - kept.size();
    for (Tri& t : mesh.faces)
        for (int& v : t) v = new_index[static_cast<size_t>(rep[static_cast<size_t>(v)])];
    mesh.vertices.swap(kept);
    result.faces_removed = mesh.remove_repeated_index_faces();
    return result;
}

}  // namespace

WeldResult weld_vertices(TriMesh& mesh, double tolerance) {
    if (!(tolerance >= 0.0) || !std::isfinite(tolerance))
        throw Error(ErrorCode::InvalidArgument, "weld tolerance must be a finite number >= 0");
    mesh.check_indices();
    const size_t n = mesh.vertices.size();
    std::vector<int> rep(n);
    if (tolerance == 0.0) {
        std::vector<int> order(n);
        for (size_t i = 0; i < n; ++i) order[i] = static_cast<int>(i);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            Vec3 pa = canonical(mesh.vertices[static_cast<size_t>(a)]);
            Vec3 pb = canonical(mesh.vertices[static_cast<size_t>(b)]);
            if (pa != pb) return lex_less(pa, pb);
            return a < b;
        });
        size_t i = 0;
        while (i < n) {
            size_t j = i;
            Vec3 p = canonical(mesh.vertices[static_cast<size_t>(order[i])]);
            while (j < n && canonical(mesh.vertices[static_cast<size_t>(order[j])]) == p) ++j;
            for (size_t k = i; k < j; ++k) rep[static_cast<size_t>(order[k])] = order[i];
            i = j;
        }
        return apply_remap(mesh, rep);
    }

    std::unordered_map<CellKey, std::vector<int>, CellHash> grid;
    grid.reserve(n);
    const double tol2 = tolerance * tolerance;
    auto cell_of = [&](const Vec3& p) {
        return CellKey{static_cast<int64_t>(std::floor(p.x / tolerance)),
                       static_cast<int64_t>(std::floor(p.y / tolerance)),
                       static_cast<int64_t>(std::floor(p.z / tolerance))};
    };
    for (size_t i = 0; i < n; ++i) {
        const Vec3& p = mesh.vertices[i];
        CellKey c = cell_of(p);
        int best = -1;
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz) {
                    auto it = grid.find(CellKey{c.x + dx, c.y + dy, c.z + dz});
                    if (it == grid.end()) continue;
                    for (int r : it->second) {
                        if (distance2(p, mesh.vertices[static_cast<size_t>(r)]) <= tol2 &&
                            (best < 0 || r < best))
                            best = r;
                    }
                }
        if (best >= 0) {
            rep[i] = best;
        } else {
            rep[i] = static_cast<int>(i);
            grid[c].push_back(static_cast<int>(i));
        }
    }
    return apply_remap(mesh, rep);
}

}  // namespace solidmesh
