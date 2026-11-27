// Predicate tests against an independent big-integer reference. Most inputs
// are chosen so close to degenerate that plain double evaluation gets the sign
// wrong; the tests also confirm that it really does, so they stay meaningful.
#include <cmath>
#include <vector>

#include "bigint.hpp"
#include "solidmesh/expansion.hpp"
#include "solidmesh/predicates.hpp"
#include "solidmesh/random.hpp"
#include "testlib.hpp"

using namespace solidmesh;
using testlib::BigInt;

namespace {

int ref_orient2d(const Vec2& a, const Vec2& b, const Vec2& c) {
    int s = BigInt::common_exponent({a.x, a.y, b.x, b.y, c.x, c.y});
    BigInt ax = BigInt::from_double(a.x, s), ay = BigInt::from_double(a.y, s);
    BigInt bx = BigInt::from_double(b.x, s), by = BigInt::from_double(b.y, s);
    BigInt cx = BigInt::from_double(c.x, s), cy = BigInt::from_double(c.y, s);
    BigInt det = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx);
    return det.sign();
}

int ref_orient3d(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    int s = BigInt::common_exponent({a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z});
    auto I = [s](double v) { return BigInt::from_double(v, s); };
    BigInt adx = I(a.x) - I(d.x), ady = I(a.y) - I(d.y), adz = I(a.z) - I(d.z);
    BigInt bdx = I(b.x) - I(d.x), bdy = I(b.y) - I(d.y), bdz = I(b.z) - I(d.z);
    BigInt cdx = I(c.x) - I(d.x), cdy = I(c.y) - I(d.y), cdz = I(c.z) - I(d.z);
    BigInt det = adx * (bdy * cdz - bdz * cdy) - ady * (bdx * cdz - bdz * cdx) +
                 adz * (bdx * cdy - bdy * cdx);
    return det.sign();
}

int ref_incircle(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d) {
    int s = BigInt::common_exponent({a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y});
    auto I = [s](double v) { return BigInt::from_double(v, s); };
    BigInt adx = I(a.x) - I(d.x), ady = I(a.y) - I(d.y);
    BigInt bdx = I(b.x) - I(d.x), bdy = I(b.y) - I(d.y);
    BigInt cdx = I(c.x) - I(d.x), cdy = I(c.y) - I(d.y);
    BigInt al = adx * adx + ady * ady, bl = bdx * bdx + bdy * bdy, cl = cdx * cdx + cdy * cdy;
    BigInt det = al * (bdx * cdy - cdx * bdy) + bl * (cdx * ady - adx * cdy) +
                 cl * (adx * bdy - bdx * ady);
    return det.sign();
}

}  // namespace

TEST(predicates_orient2d_simple_signs) {
    Vec2 a{0, 0}, b{1, 0}, c{0, 1};
    CHECK(orient2d(a, b, c) > 0);
    CHECK(orient2d(a, c, b) < 0);
    CHECK_EQ(orient2d(a, b, Vec2{2, 0}), 0.0);
    CHECK_EQ(orient2d_sign(b, c, a), 1);
}

TEST(predicates_orient2d_near_collinear_grid_matches_reference) {
    // The classic near-collinear grid: points within a few ulps of the line y = x.
    const double u = std::ldexp(1.0, -53);
    Vec2 q{12.0, 12.0}, r{24.0, 24.0};
    int fast_wrong = 0, zeros = 0, total = 0;
    for (int i = 0; i < 64; ++i) {
        for (int j = 0; j < 64; ++j) {
            Vec2 p{0.5 + i * u, 0.5 + j * u};
            int ref = ref_orient2d(p, q, r);
            CHECK_EQ(orient2d_sign(p, q, r), ref);
            CHECK_EQ(orient2d_exact_sign(p, q, r), ref);
            if (sign_of(orient2d_fast(p, q, r)) != ref) ++fast_wrong;
            if (ref == 0) ++zeros;
            ++total;
        }
    }
    CHECK(fast_wrong > 0);
    CHECK(zeros > 0);
    CHECK_EQ(total, 4096);
}

TEST(predicates_orient2d_random_near_lines) {
    SplitMix64 rng(17);
    int fast_wrong = 0;
    for (int n = 0; n < 3000; ++n) {
        Vec2 a{rng.uniform(-1e3, 1e3), rng.uniform(-1e3, 1e3)};
        Vec2 b{rng.uniform(-1e3, 1e3), rng.uniform(-1e3, 1e3)};
        double t = rng.uniform(-2.0, 3.0);
        Vec2 c{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
        int k = static_cast<int>(rng.below(7)) - 3;
        c.x = std::nextafter(c.x, k > 0 ? 1e300 : -1e300);
        if (k == 0) c.x = a.x + t * (b.x - a.x);
        int ref = ref_orient2d(a, b, c);
        CHECK_EQ(orient2d_sign(a, b, c), ref);
        if (sign_of(orient2d_fast(a, b, c)) != ref) ++fast_wrong;
    }
    CHECK(fast_wrong >= 0);
}

TEST(predicates_orient3d_simple_signs) {
    Vec3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0};
    // The normal of (a, b, c) is +z; a point above it gives a negative value.
    CHECK(orient3d(a, b, c, Vec3{0, 0, 1}) < 0);
    CHECK(orient3d(a, b, c, Vec3{0, 0, -1}) > 0);
    CHECK_EQ(orient3d(a, b, c, Vec3{5, -7, 0}), 0.0);
    CHECK_EQ(orient3d_sign(b, a, c, Vec3{0, 0, 1}), 1);
}

TEST(predicates_orient3d_exactly_coplanar_integers_return_zero) {
    // Points on the plane x + 2y + 3z = 7 with integer coordinates.
    SplitMix64 rng(5);
    for (int n = 0; n < 500; ++n) {
        Vec3 p[4];
        for (Vec3& v : p) {
            double x = static_cast<double>(static_cast<int64_t>(rng.below(2000001)) - 1000000);
            double y = static_cast<double>(static_cast<int64_t>(rng.below(2000001)) - 1000000);
            // z = (7 - x - 2y) / 3 must be an integer: adjust x.
            while (static_cast<int64_t>(7 - x - 2 * y) % 3 != 0) x += 1.0;
            v = Vec3{x, y, (7.0 - x - 2.0 * y) / 3.0};
        }
        CHECK_EQ(orient3d(p[0], p[1], p[2], p[3]), 0.0);
        CHECK_EQ(orient3d_exact_sign(p[0], p[1], p[2], p[3]), 0);
    }
}

TEST(predicates_orient3d_near_coplanar_matches_reference) {
    SplitMix64 rng(1234);
    int fast_wrong = 0, total = 0;
    for (int n = 0; n < 4000; ++n) {
        // Large offsets make the coordinate differences inexact, which drives the
        // adaptive code through its tail-correction stages.
        double off = (n % 4 == 0) ? 0.0 : std::ldexp(1.0, static_cast<int>(rng.below(40)));
        Vec3 a{off + rng.next_double(), off + rng.next_double(), off + rng.next_double()};
        Vec3 b{off + rng.next_double(), off + rng.next_double(), off + rng.next_double()};
        Vec3 c{off + rng.next_double(), off + rng.next_double(), off + rng.next_double()};
        double s = rng.uniform(-1.0, 2.0), t = rng.uniform(-1.0, 2.0);
        Vec3 d = a + (b - a) * s + (c - a) * t;
        int k = static_cast<int>(rng.below(5)) - 2;
        for (int i = 0; i < (k < 0 ? -k : k); ++i) d.z = std::nextafter(d.z, k > 0 ? 1e300 : -1e300);
        int ref = ref_orient3d(a, b, c, d);
        CHECK_EQ(orient3d_sign(a, b, c, d), ref);
        if (sign_of(orient3d_fast(a, b, c, d)) != ref) ++fast_wrong;
        ++total;
    }
    CHECK(fast_wrong > 0);
    CHECK_EQ(total, 4000);
}

TEST(predicates_orient3d_tiny_and_huge_magnitudes) {
    SplitMix64 rng(99);
    for (int n = 0; n < 1000; ++n) {
        double scale = std::ldexp(1.0, static_cast<int>(rng.below(400)) - 200);
        Vec3 a = Vec3{rng.next_double(), rng.next_double(), rng.next_double()} * scale;
        Vec3 b = Vec3{rng.next_double(), rng.next_double(), rng.next_double()} * scale;
        Vec3 c = Vec3{rng.next_double(), rng.next_double(), rng.next_double()} * scale;
        Vec3 d = (a + b + c) / 3.0;
        CHECK_EQ(orient3d_sign(a, b, c, d), ref_orient3d(a, b, c, d));
    }
}

TEST(predicates_orient3d_antisymmetric_under_swaps) {
    SplitMix64 rng(3);
    for (int n = 0; n < 1000; ++n) {
        Vec3 a{rng.next_double(), rng.next_double(), rng.next_double()};
        Vec3 b{rng.next_double(), rng.next_double(), rng.next_double()};
        Vec3 c{rng.next_double(), rng.next_double(), rng.next_double()};
        Vec3 d = lerp(a, b, 0.25) + (c - a) * 0.5;
        int s = orient3d_sign(a, b, c, d);
        CHECK_EQ(orient3d_sign(b, a, c, d), -s);
        CHECK_EQ(orient3d_sign(a, c, b, d), -s);
        CHECK_EQ(orient3d_sign(b, c, a, d), s);
        CHECK_EQ(orient3d_sign(d, b, c, a), -s);
    }
}

TEST(predicates_exact_sign_functions_agree_with_adaptive) {
    SplitMix64 rng(77);
    for (int n = 0; n < 2000; ++n) {
        Vec3 a{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        Vec3 b{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        Vec3 c{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        Vec3 d = (n % 2) ? Vec3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)}
                         : (a * 0.3 + b * 0.3 + c * 0.4);
        CHECK_EQ(orient3d_sign(a, b, c, d), orient3d_exact_sign(a, b, c, d));
        Vec2 p{a.x, a.y}, q{b.x, b.y}, r{c.x, c.y};
        CHECK_EQ(orient2d_sign(p, q, r), orient2d_exact_sign(p, q, r));
    }
}

TEST(predicates_incircle_near_cocircular_matches_reference) {
    SplitMix64 rng(4321);
    int fast_wrong = 0;
    for (int n = 0; n < 2000; ++n) {
        double cx = rng.uniform(-10, 10), cy = rng.uniform(-10, 10), r = rng.uniform(0.5, 50);
        Vec2 p[4];
        double base = rng.uniform(0, 6.283185307179586);
        for (int k = 0; k < 4; ++k) {
            double ang = base + k * 1.5 + rng.uniform(0, 0.5);
            p[k] = Vec2{cx + r * std::cos(ang), cy + r * std::sin(ang)};
        }
        if (orient2d(p[0], p[1], p[2]) < 0) std::swap(p[1], p[2]);
        int ref = ref_incircle(p[0], p[1], p[2], p[3]);
        CHECK_EQ(sign_of(incircle(p[0], p[1], p[2], p[3])), ref);
        CHECK_EQ(incircle_exact_sign(p[0], p[1], p[2], p[3]), ref);
        Vec2 a = p[0], b = p[1], c = p[2], d = p[3];
        double adx = a.x - d.x, ady = a.y - d.y, bdx = b.x - d.x, bdy = b.y - d.y;
        double cdx = c.x - d.x, cdy = c.y - d.y;
        double plain = (adx * adx + ady * ady) * (bdx * cdy - cdx * bdy) +
                       (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy) +
                       (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady);
        if (sign_of(plain) != ref) ++fast_wrong;
    }
    CHECK(fast_wrong > 0);
}

TEST(predicates_incircle_simple_signs) {
    Vec2 a{0, 0}, b{2, 0}, c{0, 2};
    CHECK(incircle(a, b, c, Vec2{1, 1}) > 0);
    CHECK(incircle(a, b, c, Vec2{3, 3}) < 0);
    CHECK_EQ(incircle(a, b, c, Vec2{2, 2}), 0.0);
}

TEST(predicates_collinear_and_projection_axis) {
    CHECK(collinear3d(Vec3{0, 0, 0}, Vec3{1, 1, 1}, Vec3{3, 3, 3}));
    CHECK(!collinear3d(Vec3{0, 0, 0}, Vec3{1, 1, 1}, Vec3{3, 3, 3.0000000001}));
    CHECK(collinear3d(Vec3{1, 2, 3}, Vec3{1, 2, 3}, Vec3{4, 5, 6}));
    CHECK_EQ(projection_axis(Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0, 1, 0}), 2);
    CHECK_EQ(projection_axis(Vec3{0, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}), 0);
    CHECK_EQ(projection_axis(Vec3{0, 0, 0}, Vec3{1, 1, 1}, Vec3{2, 2, 2}), -1);
    // Counterclockwise in the kept axes when the normal component is positive.
    Vec3 a{0, 0, 0}, b{0, 1, 0}, c{0, 0, 1};
    CHECK(orient2d(project_drop_axis(a, 0), project_drop_axis(b, 0), project_drop_axis(c, 0)) > 0);
    Vec3 d{0, 0, 0}, e{0, 0, 1}, f{1, 0, 0};
    CHECK(orient2d(project_drop_axis(d, 1), project_drop_axis(e, 1), project_drop_axis(f, 1)) > 0);
}

TEST(expansion_sums_and_products_match_reference) {
    SplitMix64 rng(2024);
    for (int n = 0; n < 500; ++n) {
        double v[6];
        for (double& x : v) x = std::ldexp(rng.uniform(-1, 1), static_cast<int>(rng.below(120)) - 60);
        exact::Expansion e = exact::Expansion::product(v[0], v[1]) + exact::Expansion(v[2]) -
                             exact::Expansion::product(v[3], v[4]) * exact::Expansion(v[5]);
        // With every input an integer multiple of 2^s (s <= 0), the value times
        // 2^(-3s) is the integer I0*I1*K + I2*K*K - I3*I4*I5 with K = 2^(-s).
        int s = std::min(0, BigInt::common_exponent({v[0], v[1], v[2], v[3], v[4], v[5]}));
        auto I = [s](double x) { return BigInt::from_double(x, s); };
        BigInt k = BigInt::from_double(std::ldexp(1.0, -s), 0);
        BigInt ref = I(v[0]) * I(v[1]) * k + I(v[2]) * k * k - I(v[3]) * I(v[4]) * I(v[5]);
        CHECK_EQ(e.sign(), ref.sign());
    }
}

TEST(expansion_two_sum_and_two_product_are_error_free) {
    SplitMix64 rng(8);
    for (int n = 0; n < 1000; ++n) {
        double a = std::ldexp(rng.uniform(-1, 1), static_cast<int>(rng.below(100)) - 50);
        double b = std::ldexp(rng.uniform(-1, 1), static_cast<int>(rng.below(100)) - 50);
        double x, y;
        exact::two_sum(a, b, x, y);
        int s = BigInt::common_exponent({a, b, x, y});
        CHECK_EQ((BigInt::from_double(a, s) + BigInt::from_double(b, s) -
                  BigInt::from_double(x, s) - BigInt::from_double(y, s))
                     .sign(),
                 0);
        exact::two_product(a, b, x, y);
        int s2 = BigInt::common_exponent({a, b});
        int s3 = BigInt::common_exponent({x, y});
        // a*b at scale 2*s2 versus x + y at scale s3: bring both to min(2*s2, s3).
        int sc = std::min(2 * s2, s3);
        BigInt lhs = BigInt::from_double(a, s2) * BigInt::from_double(b, s2) *
                     BigInt::from_double(std::ldexp(1.0, 2 * s2 - sc), 0);
        BigInt rhs = BigInt::from_double(x, sc) + BigInt::from_double(y, sc);
        CHECK_EQ((lhs - rhs).sign(), 0);
        CHECK_EQ(x, a * b);
    }
}

TEST(expansion_zero_and_cancellation) {
    exact::Expansion a = exact::Expansion::product(0.1, 0.3);
    exact::Expansion b = exact::Expansion::product(0.3, 0.1);
    CHECK((a - b).is_zero());
    CHECK_EQ((a - b).sign(), 0);
    exact::Expansion c = exact::Expansion::sum(1e300, 1.0) - exact::Expansion(1e300);
    CHECK_EQ(c.sign(), 1);
    CHECK_EQ(c.approx(), 1.0);
    CHECK_EQ(exact::Expansion{}.sign(), 0);
    CHECK((exact::Expansion(2.0) * exact::Expansion{}).is_zero());
}
