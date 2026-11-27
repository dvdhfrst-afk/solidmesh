#include "solidmesh/geometry.hpp"

#include <algorithm>

#include "solidmesh/error.hpp"
#include "solidmesh/intersect.hpp"
#include "solidmesh/predicates.hpp"

namespace solidmesh {

double triangle_area(const Vec3& a, const Vec3& b, const Vec3& c) {
    return 0.5 * norm(cross(b - a, c - a));
}

Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    Vec3 ab = b - a, ac = c - a, ap = p - a;
    double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return a;
    Vec3 bp = p - b;
    double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return b;
    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        double v = d1 / (d1 - d3);
        return a + ab * v;
    }
    Vec3 cp = p - c;
    double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return c;
    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        double w = d2 / (d2 - d6);
        return a + ac * w;
    }
    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + (c - b) * w;
    }
    double denom = va + vb + vc;
    if (denom == 0.0) {
        // Degenerate triangle: fall back to the closest of its edges.
        Vec3 best = a;
        double bd = distance2(p, a);
        const Vec3* pts[3] = {&a, &b, &c};
        for (int k = 0; k < 3; ++k) {
            const Vec3& s = *pts[k];
            const Vec3& e = *pts[(k + 1) % 3];
            Vec3 d = e - s;
            double len2 = norm2(d);
            double t = len2 > 0.0 ? std::min(1.0, std::max(0.0, dot(p - s, d) / len2)) : 0.0;
            Vec3 q = s + d * t;
            double qd = distance2(p, q);
            if (qd < bd) {
                bd = qd;
                best = q;
            }
        }
        return best;
    }
    double v = vb / denom, w = vc / denom;
    return a + ab * v + ac * w;
}

bool ray_triangle(const Vec3& origin, const Vec3& dir, const Vec3& a, const Vec3& b,
                  const Vec3& c, double t_min, double* t, double* u, double* v) {
    Vec3 e1 = b - a, e2 = c - a;
    Vec3 pvec = cross(dir, e2);
    double det = dot(e1, pvec);
    if (det == 0.0) return false;
    double inv = 1.0 / det;
    Vec3 tvec = origin - a;
    double uu = dot(tvec, pvec) * inv;
    if (uu < 0.0 || uu > 1.0) return false;
    Vec3 qvec = cross(tvec, e1);
    double vv = dot(dir, qvec) * inv;
    if (vv < 0.0 || uu + vv > 1.0) return false;
    double tt = dot(e2, qvec) * inv;
    if (!(tt > t_min)) return false;
    if (t) *t = tt;
    if (u) *u = uu;
    if (v) *v = vv;
    return true;
}

double signed_solid_angle(const Vec3& p, const Vec3& A, const Vec3& B, const Vec3& C) {
    // orient3d(A, B, C, p) = (A - p) . ((B - p) x (C - p)), the numerator of the
    // Van Oosterom and Strackee formula, with an exact sign.
    double num = orient3d(A, B, C, p);
    if (num == 0.0) {
        if (!collinear3d(A, B, C) && point_in_triangle_coplanar(p, A, B, C))
            throw Error(ErrorCode::Degenerate, "query point lies on the surface");
        return 0.0;
    }
    Vec3 a = A - p, b = B - p, c = C - p;
    double la = norm(a), lb = norm(b), lc = norm(c);
    double den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    return 2.0 * std::atan2(num, den);
}

double winding_number(const TriMesh& mesh, const Vec3& p) {
    CompensatedSum sum;
    for (size_t f = 0; f < mesh.faces.size(); ++f)
        sum.add(signed_solid_angle(p, mesh.corner(f, 0), mesh.corner(f, 1), mesh.corner(f, 2)));
    return sum.value() / (4.0 * kPi);
}

double triangle_min_angle(const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3* pts[3] = {&a, &b, &c};
    double best = kPi;
    for (int k = 0; k < 3; ++k) {
        Vec3 u = *pts[(k + 1) % 3] - *pts[k];
        Vec3 w = *pts[(k + 2) % 3] - *pts[k];
        double nu = norm(u), nw = norm(w);
        if (nu == 0.0 || nw == 0.0) return 0.0;
        double ang = std::atan2(norm(cross(u, w)), dot(u, w));
        best = std::min(best, ang);
    }
    return best;
}

}  // namespace solidmesh
