#include "solidmesh/mass.hpp"

#include <algorithm>
#include <cmath>

#include "solidmesh/geometry.hpp"

namespace solidmesh {

double surface_area(const TriMesh& mesh) {
    CompensatedSum s;
    for (size_t f = 0; f < mesh.faces.size(); ++f) s.add(mesh.face_area(f));
    return s.value();
}

double signed_volume(const TriMesh& mesh) {
    if (mesh.faces.empty()) return 0.0;
    Vec3 ref = mesh.bounds().center();
    CompensatedSum s;
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        Vec3 a = mesh.corner(f, 0) - ref, b = mesh.corner(f, 1) - ref, c = mesh.corner(f, 2) - ref;
        s.add(dot(a, cross(b, c)));
    }
    return s.value() / 6.0;
}

Mat3 inertia_from_covariance(const Mat3& c) {
    double tr = c.trace();
    Mat3 r = Mat3::diagonal(tr, tr, tr) - c;
    return r;
}

MassProperties mass_properties(const TriMesh& mesh) {
    MassProperties mp;
    if (mesh.faces.empty()) {
        mp.covariance_centroid = Mat3::zero();
        mp.inertia_centroid = Mat3::zero();
        mp.inertia_origin = Mat3::zero();
        mp.principal_axes = Mat3::identity();
        return mp;
    }
    Vec3 ref = mesh.bounds().center();
    CompensatedSum vol, area, mx, my, mz;
    CompensatedSum cov[3][3];
    for (size_t f = 0; f < mesh.faces.size(); ++f) {
        Vec3 a = mesh.corner(f, 0) - ref, b = mesh.corner(f, 1) - ref, c = mesh.corner(f, 2) - ref;
        double v6 = dot(a, cross(b, c));  // six times the signed tetrahedron volume
        double v = v6 / 6.0;
        vol.add(v6);
        area.add(0.5 * norm(cross(b - a, c - a)));
        Vec3 s = a + b + c;
        // First moment of the tetrahedron (0, a, b, c): v * (a + b + c) / 4.
        mx.add(v6 * s.x);
        my.add(v6 * s.y);
        mz.add(v6 * s.z);
        // Second moment: v / 20 * (a a^T + b b^T + c c^T + s s^T).
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j)
                cov[i][j].add(v / 20.0 * (a[i] * a[j] + b[i] * b[j] + c[i] * c[j] + s[i] * s[j]));
    }
    mp.area = area.value();
    mp.volume = vol.value() / 6.0;
    Mat3 c_ref = Mat3::zero();
    for (int i = 0; i < 3; ++i)
        for (int j = i; j < 3; ++j) {
            c_ref.m[i][j] = cov[i][j].value();
            c_ref.m[j][i] = c_ref.m[i][j];
        }
    Vec3 g_ref;  // centroid relative to the reference point
    if (mp.volume != 0.0) g_ref = Vec3{mx.value(), my.value(), mz.value()} / (24.0 * mp.volume);
    mp.centroid = ref + g_ref;
    // Parallel axis theorem for second moments: C_g = C_ref - V g g^T.
    mp.covariance_centroid = c_ref - Mat3::outer(g_ref, g_ref) * mp.volume;
    mp.inertia_centroid = inertia_from_covariance(mp.covariance_centroid);
    Mat3 c_origin = mp.covariance_centroid + Mat3::outer(mp.centroid, mp.centroid) * mp.volume;
    mp.inertia_origin = inertia_from_covariance(c_origin);
    symmetric_eigen(mp.inertia_centroid, &mp.principal_moments, &mp.principal_axes);
    return mp;
}

void symmetric_eigen(const Mat3& input, Vec3* values, Mat3* vectors) {
    Mat3 a = input;
    Mat3 v = Mat3::identity();
    for (int sweep = 0; sweep < 64; ++sweep) {
        double off = std::fabs(a.m[0][1]) + std::fabs(a.m[0][2]) + std::fabs(a.m[1][2]);
        double scale = std::fabs(a.m[0][0]) + std::fabs(a.m[1][1]) + std::fabs(a.m[2][2]);
        if (off == 0.0 || off <= 1e-300 || off < 1e-18 * scale) break;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                double apq = a.m[p][q];
                if (apq == 0.0) continue;
                double theta = (a.m[q][q] - a.m[p][p]) / (2.0 * apq);
                double t = (theta >= 0.0 ? 1.0 : -1.0) /
                           (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                double c = 1.0 / std::sqrt(t * t + 1.0);
                double s = t * c;
                // A' = J^T A J with the rotation J in the (p, q) plane.
                for (int k = 0; k < 3; ++k) {
                    double akp = a.m[k][p], akq = a.m[k][q];
                    a.m[k][p] = c * akp - s * akq;
                    a.m[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; ++k) {
                    double apk = a.m[p][k], aqk = a.m[q][k];
                    a.m[p][k] = c * apk - s * aqk;
                    a.m[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; ++k) {
                    double vkp = v.m[k][p], vkq = v.m[k][q];
                    v.m[k][p] = c * vkp - s * vkq;
                    v.m[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    int order[3] = {0, 1, 2};
    std::sort(order, order + 3, [&](int i, int j) { return a.m[i][i] < a.m[j][j]; });
    Vec3 vals;
    Mat3 vecs;
    for (int k = 0; k < 3; ++k) {
        vals[k] = a.m[order[k]][order[k]];
        for (int r = 0; r < 3; ++r) vecs.m[r][k] = v.m[r][order[k]];
    }
    if (values) *values = vals;
    if (vectors) *vectors = vecs;
}

}  // namespace solidmesh
