#include "solidmesh/intersect.hpp"

#include <algorithm>

#include "solidmesh/predicates.hpp"

namespace solidmesh {

namespace {

bool on_segment_2d(const Vec2& p, const Vec2& q, const Vec2& r) {
    // r is known to be collinear with pq.
    return std::min(p.x, q.x) <= r.x && r.x <= std::max(p.x, q.x) && std::min(p.y, q.y) <= r.y &&
           r.y <= std::max(p.y, q.y);
}

bool opposite(int a, int b) { return (a > 0 && b < 0) || (a < 0 && b > 0); }

}  // namespace

bool point_in_triangle_coplanar(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    int axis = projection_axis(a, b, c);
    if (axis < 0) return false;
    Vec2 P = project_drop_axis(p, axis), A = project_drop_axis(a, axis),
         B = project_drop_axis(b, axis), C = project_drop_axis(c, axis);
    int o1 = orient2d_sign(A, B, P);
    int o2 = orient2d_sign(B, C, P);
    int o3 = orient2d_sign(C, A, P);
    return (o1 >= 0 && o2 >= 0 && o3 >= 0) || (o1 <= 0 && o2 <= 0 && o3 <= 0);
}

bool segments_intersect_coplanar(const Vec3& p, const Vec3& q, const Vec3& r, const Vec3& s) {
    int axis = projection_axis(p, q, r);
    if (axis < 0) axis = projection_axis(p, q, s);
    if (axis < 0) axis = projection_axis(r, s, p);
    if (axis < 0) axis = projection_axis(r, s, q);
    if (axis < 0) {
        // All four points lie on one line (or coincide): compare intervals on
        // a coordinate along which the line is not constant.
        Vec3 d = (q != p) ? q - p : s - r;
        if (d == Vec3{}) return p == r;
        int k = max_abs_axis(d);
        double a0 = std::min(p[k], q[k]), a1 = std::max(p[k], q[k]);
        double b0 = std::min(r[k], s[k]), b1 = std::max(r[k], s[k]);
        return a0 <= b1 && b0 <= a1;
    }
    Vec2 P = project_drop_axis(p, axis), Q = project_drop_axis(q, axis),
         R = project_drop_axis(r, axis), S = project_drop_axis(s, axis);
    int d1 = orient2d_sign(P, Q, R);
    int d2 = orient2d_sign(P, Q, S);
    int d3 = orient2d_sign(R, S, P);
    int d4 = orient2d_sign(R, S, Q);
    if (opposite(d1, d2) && opposite(d3, d4)) return true;
    if (d1 == 0 && on_segment_2d(P, Q, R)) return true;
    if (d2 == 0 && on_segment_2d(P, Q, S)) return true;
    if (d3 == 0 && on_segment_2d(R, S, P)) return true;
    if (d4 == 0 && on_segment_2d(R, S, Q)) return true;
    return false;
}

bool segment_intersects_triangle(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b,
                                 const Vec3& c) {
    int sp = orient3d_sign(a, b, c, p);
    int sq = orient3d_sign(a, b, c, q);
    if (sp == sq && sp != 0) return false;
    if (sp == 0 && sq == 0) {
        if (point_in_triangle_coplanar(p, a, b, c) || point_in_triangle_coplanar(q, a, b, c))
            return true;
        return segments_intersect_coplanar(p, q, a, b) || segments_intersect_coplanar(p, q, b, c) ||
               segments_intersect_coplanar(p, q, c, a);
    }
    if (sp == 0) return point_in_triangle_coplanar(p, a, b, c);
    if (sq == 0) return point_in_triangle_coplanar(q, a, b, c);
    // p and q are strictly on opposite sides: the crossing point is inside the
    // closed triangle unless the line passes two of its edges on opposite sides.
    int s1 = orient3d_sign(p, q, a, b);
    int s2 = orient3d_sign(p, q, b, c);
    int s3 = orient3d_sign(p, q, c, a);
    bool pos = s1 > 0 || s2 > 0 || s3 > 0;
    bool neg = s1 < 0 || s2 < 0 || s3 < 0;
    return !(pos && neg);
}

bool triangles_intersect(const Triangle& t1, const Triangle& t2) {
    int s[3];
    for (int k = 0; k < 3; ++k) s[k] = orient3d_sign(t1[0], t1[1], t1[2], t2[k]);
    if (s[0] == s[1] && s[1] == s[2] && s[0] != 0) return false;
    for (int k = 0; k < 3; ++k) s[k] = orient3d_sign(t2[0], t2[1], t2[2], t1[k]);
    if (s[0] == s[1] && s[1] == s[2] && s[0] != 0) return false;
    for (int k = 0; k < 3; ++k) {
        if (segment_intersects_triangle(t1[k], t1[(k + 1) % 3], t2[0], t2[1], t2[2])) return true;
        if (segment_intersects_triangle(t2[k], t2[(k + 1) % 3], t1[0], t1[1], t1[2])) return true;
    }
    return false;
}

PairClassification classify_triangle_pair(const Triangle& t1, const Triangle& t2) {
    PairClassification out;
    int s2[3], s1[3];
    for (int k = 0; k < 3; ++k) s2[k] = orient3d_sign(t1[0], t1[1], t1[2], t2[k]);
    if (s2[0] == s2[1] && s2[1] == s2[2] && s2[0] != 0) return out;
    for (int k = 0; k < 3; ++k) s1[k] = orient3d_sign(t2[0], t2[1], t2[2], t1[k]);
    if (s1[0] == s1[1] && s1[1] == s1[2] && s1[0] != 0) return out;

    bool any_zero = false;
    for (int k = 0; k < 3; ++k) any_zero = any_zero || s1[k] == 0 || s2[k] == 0;
    if (any_zero) {
        out.kind = triangles_intersect(t1, t2) ? PairKind::Degenerate : PairKind::Disjoint;
        return out;
    }

    int count = 0;
    for (int owner = 0; owner < 2; ++owner) {
        const Triangle& t = owner == 0 ? t1 : t2;
        const Triangle& o = owner == 0 ? t2 : t1;
        const int* s = owner == 0 ? s1 : s2;
        for (int k = 0; k < 3; ++k) {
            if (s[k] == s[(k + 1) % 3]) continue;  // edge does not reach the other plane
            const Vec3& u = t[k];
            const Vec3& v = t[(k + 1) % 3];
            int e0 = orient3d_sign(u, v, o[0], o[1]);
            int e1 = orient3d_sign(u, v, o[1], o[2]);
            int e2 = orient3d_sign(u, v, o[2], o[0]);
            bool pos = e0 > 0 || e1 > 0 || e2 > 0;
            bool neg = e0 < 0 || e1 < 0 || e2 < 0;
            if (pos && neg) continue;  // passes outside the other triangle
            if (e0 == 0 || e1 == 0 || e2 == 0) {
                out.kind = PairKind::Degenerate;  // through an edge or a vertex
                return out;
            }
            if (count == 2) {
                out.kind = PairKind::Degenerate;
                return out;
            }
            out.crossing[count].owner = owner;
            out.crossing[count].edge = k;
            ++count;
        }
    }
    if (count == 0) {
        out.kind = PairKind::Disjoint;
    } else if (count == 2) {
        out.kind = PairKind::Crossing;
    } else {
        out.kind = PairKind::Degenerate;
    }
    return out;
}

Vec3 segment_plane_point(const Vec3& u, const Vec3& v, const Vec3& a, const Vec3& b,
                         const Vec3& c, double* t_out) {
    double du = orient3d(a, b, c, u);
    double dv = orient3d(a, b, c, v);
    double denom = du - dv;
    double t0 = denom != 0.0 ? du / denom : 0.5;
    t0 = std::min(1.0, std::max(0.0, t0));
    Vec3 x;
    if (t0 <= 0.5) {
        x = u + (v - u) * t0;
    } else {
        double t1 = denom != 0.0 ? -dv / denom : 0.5;
        t1 = std::min(1.0, std::max(0.0, t1));
        x = v + (u - v) * t1;
    }
    if (t_out) *t_out = t0;
    return x;
}

}  // namespace solidmesh
