// Exact floating-point expansion arithmetic.
//
// An expansion represents a real number exactly as an unevaluated sum of
// doubles whose magnitudes do not overlap. The building blocks below are the
// error-free transformations described in "Adaptive Precision Floating-Point
// Arithmetic and Fast Robust Geometric Predicates" (Shewchuk, 1997): each one
// returns a rounded result together with the exact rounding error.
//
// Requirements: IEEE 754 binary64 with round-to-nearest-even, no extended
// precision registers and no fused multiply-add contraction. The Makefile
// builds with -ffp-contract=off for this reason.
#ifndef SOLIDMESH_EXPANSION_HPP
#define SOLIDMESH_EXPANSION_HPP

#include <vector>

namespace solidmesh {
namespace exact {

constexpr double kEpsilon = 1.1102230246251565404e-16;  // 2^-53, half an ulp of 1.0
constexpr double kSplitter = 134217729.0;               // 2^27 + 1

// x + y == a + b exactly, x = fl(a + b). Requires |a| >= |b|.
inline void fast_two_sum(double a, double b, double& x, double& y) {
    x = a + b;
    double bvirt = x - a;
    y = b - bvirt;
}

// x + y == a + b exactly, x = fl(a + b).
inline void two_sum(double a, double b, double& x, double& y) {
    x = a + b;
    double bvirt = x - a;
    double avirt = x - bvirt;
    double bround = b - bvirt;
    double around = a - avirt;
    y = around + bround;
}

// Rounding error y of x = fl(a - b), given x.
inline void two_diff_tail(double a, double b, double x, double& y) {
    double bvirt = a - x;
    double avirt = x + bvirt;
    double bround = bvirt - b;
    double around = a - avirt;
    y = around + bround;
}

// x + y == a - b exactly, x = fl(a - b).
inline void two_diff(double a, double b, double& x, double& y) {
    x = a - b;
    two_diff_tail(a, b, x, y);
}

// Splits a into two non-overlapping halves of at most 26 significant bits.
inline void split(double a, double& hi, double& lo) {
    double c = kSplitter * a;
    double abig = c - a;
    hi = c - abig;
    lo = a - hi;
}

// x + y == a * b exactly, x = fl(a * b).
inline void two_product(double a, double b, double& x, double& y) {
    x = a * b;
    double ahi, alo, bhi, blo;
    split(a, ahi, alo);
    split(b, bhi, blo);
    double err1 = x - (ahi * bhi);
    double err2 = err1 - (alo * bhi);
    double err3 = err2 - (ahi * blo);
    y = (alo * blo) - err3;
}

// two_product with b already split into bhi + blo.
inline void two_product_presplit(double a, double b, double bhi, double blo, double& x, double& y) {
    x = a * b;
    double ahi, alo;
    split(a, ahi, alo);
    double err1 = x - (ahi * bhi);
    double err2 = err1 - (alo * bhi);
    double err3 = err2 - (ahi * blo);
    y = (alo * blo) - err3;
}

// (a1 + a0) - b as a three-term expansion x2 + x1 + x0.
inline void two_one_diff(double a1, double a0, double b, double& x2, double& x1, double& x0) {
    double i;
    two_diff(a0, b, i, x0);
    two_sum(a1, i, x2, x1);
}

// (a1 + a0) - (b1 + b0) as a four-term expansion.
inline void two_two_diff(double a1, double a0, double b1, double b0, double& x3, double& x2,
                         double& x1, double& x0) {
    double j, z;
    two_one_diff(a1, a0, b0, j, z, x0);
    two_one_diff(j, z, b1, x3, x2, x1);
}

// (a1 + a0) + b as a three-term expansion.
inline void two_one_sum(double a1, double a0, double b, double& x2, double& x1, double& x0) {
    double i;
    two_sum(a0, b, i, x0);
    two_sum(a1, i, x2, x1);
}

// (a1 + a0) + (b1 + b0) as a four-term expansion.
inline void two_two_sum(double a1, double a0, double b1, double b0, double& x3, double& x2,
                        double& x1, double& x0) {
    double j, z;
    two_one_sum(a1, a0, b0, j, z, x0);
    two_one_sum(j, z, b1, x3, x2, x1);
}

// (a1 + a0) * b as a four-term expansion.
inline void two_one_product(double a1, double a0, double b, double& x3, double& x2, double& x1,
                            double& x0) {
    double bhi, blo, i, j, z, k;
    split(b, bhi, blo);
    two_product_presplit(a0, b, bhi, blo, i, x0);
    two_product_presplit(a1, b, bhi, blo, j, z);
    two_sum(i, z, k, x1);
    fast_two_sum(j, k, x3, x2);
}

// h = e + b. Returns the length of h; h needs room for elen + 1 terms.
int grow_expansion_zeroelim(int elen, const double* e, double b, double* h);

// h = e + f. Returns the length of h; h needs room for elen + flen terms.
// Both inputs must be non-empty.
int fast_expansion_sum_zeroelim(int elen, const double* e, int flen, const double* f, double* h);

// h = e * b. Returns the length of h; h needs room for 2 * elen terms.
int scale_expansion_zeroelim(int elen, const double* e, double b, double* h);

// Approximate value of an expansion (sum of its terms, smallest first).
double estimate(int elen, const double* e);

// A self-managing expansion for exact evaluation of polynomial expressions.
// Terms are stored in increasing order of magnitude; the value zero has no
// terms. The most significant term carries the sign.
class Expansion {
public:
    Expansion() = default;
    explicit Expansion(double a);

    static Expansion sum(double a, double b);
    static Expansion difference(double a, double b);
    static Expansion product(double a, double b);

    Expansion operator+(const Expansion& o) const;
    Expansion operator-(const Expansion& o) const;
    Expansion operator-() const;
    Expansion operator*(const Expansion& o) const;
    Expansion scaled(double b) const;

    int sign() const { return terms_.empty() ? 0 : (terms_.back() > 0.0 ? 1 : -1); }
    bool is_zero() const { return terms_.empty(); }
    double approx() const;
    const std::vector<double>& terms() const { return terms_; }

private:
    void normalize();
    std::vector<double> terms_;
};

}  // namespace exact
}  // namespace solidmesh

#endif
