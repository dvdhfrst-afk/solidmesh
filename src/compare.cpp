#include "solidmesh/compare.hpp"

#include <algorithm>
#include <cmath>

#include "solidmesh/bvh.hpp"
#include "solidmesh/error.hpp"
#include "solidmesh/geometry.hpp"
#include "solidmesh/mass.hpp"
#include "solidmesh/random.hpp"

namespace solidmesh {

std::vector<SurfaceSample> sample_surface(const TriMesh& mesh, size_t count, uint64_t seed) {
    std::vector<SurfaceSample> out;
    if (mesh.faces.empty() || count == 0) return out;
    std::vector<double> cumulative(mesh.faces.size());
    CompensatedSum total;
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        total.add(mesh.face_area(f));
        cumulative[f] = total.value();
    }
    double area = total.value();
    if (!(area > 0.0)) return out;
    SplitMix64 rng(seed);
    out.reserve(count);
    for (size_t i = 0; i < count; ++i) {
        double pick = rng.next_double() * area;
        size_t f = static_cast<size_t>(std::upper_bound(cumulative.begin(), cumulative.end(), pick) -
                                       cumulative.begin());
        if (f >= mesh.faces.size()) f = mesh.faces.size() - 1;
        // Skip zero-area faces that share a cumulative value with the next one.
        while (f + 1 < mesh.faces.size() && mesh.face_area(f) == 0.0) ++f;
        // Uniform point in the triangle (square-root warp).
        double r1 = std::sqrt(rng.next_double());
        double r2 = rng.next_double();
        const Vec3& a = mesh.corner(f, 0);
        const Vec3& b = mesh.corner(f, 1);
        const Vec3& c = mesh.corner(f, 2);
        Vec3 p = a * (1.0 - r1) + b * (r1 * (1.0 - r2)) + c * (r1 * r2);
        out.push_back({p, static_cast<int>(f)});
    }
    return out;
}

DistanceStats surface_distance(const TriMesh& from, const TriMesh& to, size_t samples, uint64_t seed) {
    if (from.faces.empty() || to.faces.empty())
        throw Error(ErrorCode::InvalidArgument, "cannot measure distances to or from a mesh with no faces");
    TriangleBvh tree(to);
    DistanceStats st;
    double worst = -1.0;
    CompensatedSum sum, sum2;
    auto visit = [&](const Vec3& p) {
        TriangleBvh::Nearest n = tree.closest_point(p);
        double d = std::sqrt(n.distance2);
        sum.add(d);
        sum2.add(d * d);
        ++st.samples;
        if (d > worst) {
            worst = d;
            st.worst = p;
        }
    };
    std::vector<char> used(from.vertices.size(), 0);
    for (const Tri& t : from.faces)
        for (int v : t) used[static_cast<size_t>(v)] = 1;
    for (size_t v = 0; v < from.vertices.size(); ++v)
        if (used[v]) visit(from.vertices[v]);
    for (const SurfaceSample& s : sample_surface(from, samples, seed)) visit(s.point);
    st.max = std::max(0.0, worst);
    st.mean = sum.value() / static_cast<double>(st.samples);
    st.rms = std::sqrt(sum2.value() / static_cast<double>(st.samples));
    return st;
}

Comparison compare_meshes(const TriMesh& a, const TriMesh& b, size_t samples, uint64_t seed) {
    Comparison c;
    c.a_to_b = surface_distance(a, b, samples, seed);
    c.b_to_a = surface_distance(b, a, samples, seed + 1);
    c.hausdorff = std::max(c.a_to_b.max, c.b_to_a.max);
    c.volume_a = signed_volume(a);
    c.volume_b = signed_volume(b);
    c.area_a = surface_area(a);
    c.area_b = surface_area(b);
    return c;
}

}  // namespace solidmesh
