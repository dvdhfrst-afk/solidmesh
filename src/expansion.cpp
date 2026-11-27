#include "solidmesh/expansion.hpp"

#include <cstddef>

namespace solidmesh {
namespace exact {

int grow_expansion_zeroelim(int elen, const double* e, double b, double* h) {
    double q = b;
    int hindex = 0;
    for (int eindex = 0; eindex < elen; ++eindex) {
        double qnew, hh;
        two_sum(q, e[eindex], qnew, hh);
        q = qnew;
        if (hh != 0.0) h[hindex++] = hh;
    }
    if (q != 0.0 || hindex == 0) h[hindex++] = q;
    return hindex;
}

int fast_expansion_sum_zeroelim(int elen, const double* e, int flen, const double* f, double* h) {
    // Merge the two expansions by magnitude while accumulating. Reads are
    // guarded so that an index never runs past the end of its input.
    int eindex = 0;
    int findex = 0;
    double enow = e[0];
    double fnow = f[0];
    double q, qnew, hh;
    if ((fnow > enow) == (fnow > -enow)) {
        q = enow;
        ++eindex;
        if (eindex < elen) enow = e[eindex];
    } else {
        q = fnow;
        ++findex;
        if (findex < flen) fnow = f[findex];
    }
    int hindex = 0;
    if (eindex < elen && findex < flen) {
        if ((fnow > enow) == (fnow > -enow)) {
            fast_two_sum(enow, q, qnew, hh);
            ++eindex;
            if (eindex < elen) enow = e[eindex];
        } else {
            fast_two_sum(fnow, q, qnew, hh);
            ++findex;
            if (findex < flen) fnow = f[findex];
        }
        q = qnew;
        if (hh != 0.0) h[hindex++] = hh;
        while (eindex < elen && findex < flen) {
            if ((fnow > enow) == (fnow > -enow)) {
                two_sum(q, enow, qnew, hh);
                ++eindex;
                if (eindex < elen) enow = e[eindex];
            } else {
                two_sum(q, fnow, qnew, hh);
                ++findex;
                if (findex < flen) fnow = f[findex];
            }
            q = qnew;
            if (hh != 0.0) h[hindex++] = hh;
        }
    }
    while (eindex < elen) {
        two_sum(q, enow, qnew, hh);
        ++eindex;
        if (eindex < elen) enow = e[eindex];
        q = qnew;
        if (hh != 0.0) h[hindex++] = hh;
    }
    while (findex < flen) {
        two_sum(q, fnow, qnew, hh);
        ++findex;
        if (findex < flen) fnow = f[findex];
        q = qnew;
        if (hh != 0.0) h[hindex++] = hh;
    }
    if (q != 0.0 || hindex == 0) h[hindex++] = q;
    return hindex;
}

int scale_expansion_zeroelim(int elen, const double* e, double b, double* h) {
    double bhi, blo;
    split(b, bhi, blo);
    double q, hh;
    two_product_presplit(e[0], b, bhi, blo, q, hh);
    int hindex = 0;
    if (hh != 0.0) h[hindex++] = hh;
    for (int eindex = 1; eindex < elen; ++eindex) {
        double product1, product0, sum;
        two_product_presplit(e[eindex], b, bhi, blo, product1, product0);
        two_sum(q, product0, sum, hh);
        if (hh != 0.0) h[hindex++] = hh;
        fast_two_sum(product1, sum, q, hh);
        if (hh != 0.0) h[hindex++] = hh;
    }
    if (q != 0.0 || hindex == 0) h[hindex++] = q;
    return hindex;
}

double estimate(int elen, const double* e) {
    double q = e[0];
    for (int i = 1; i < elen; ++i) q += e[i];
    return q;
}

Expansion::Expansion(double a) {
    if (a != 0.0) terms_.push_back(a);
}

Expansion Expansion::sum(double a, double b) {
    Expansion r;
    double x, y;
    two_sum(a, b, x, y);
    if (y != 0.0) r.terms_.push_back(y);
    if (x != 0.0) r.terms_.push_back(x);
    return r;
}

Expansion Expansion::difference(double a, double b) {
    Expansion r;
    double x, y;
    two_diff(a, b, x, y);
    if (y != 0.0) r.terms_.push_back(y);
    if (x != 0.0) r.terms_.push_back(x);
    return r;
}

Expansion Expansion::product(double a, double b) {
    Expansion r;
    double x, y;
    two_product(a, b, x, y);
    if (y != 0.0) r.terms_.push_back(y);
    if (x != 0.0) r.terms_.push_back(x);
    return r;
}

void Expansion::normalize() {
    if (terms_.size() == 1 && terms_[0] == 0.0) terms_.clear();
}

Expansion Expansion::operator+(const Expansion& o) const {
    if (terms_.empty()) return o;
    if (o.terms_.empty()) return *this;
    Expansion r;
    r.terms_.resize(terms_.size() + o.terms_.size());
    int n = fast_expansion_sum_zeroelim(static_cast<int>(terms_.size()), terms_.data(),
                                        static_cast<int>(o.terms_.size()), o.terms_.data(),
                                        r.terms_.data());
    r.terms_.resize(static_cast<size_t>(n));
    r.normalize();
    return r;
}

Expansion Expansion::operator-() const {
    Expansion r = *this;
    for (double& t : r.terms_) t = -t;
    return r;
}

Expansion Expansion::operator-(const Expansion& o) const { return *this + (-o); }

Expansion Expansion::scaled(double b) const {
    if (terms_.empty() || b == 0.0) return Expansion{};
    Expansion r;
    r.terms_.resize(terms_.size() * 2);
    int n = scale_expansion_zeroelim(static_cast<int>(terms_.size()), terms_.data(), b,
                                     r.terms_.data());
    r.terms_.resize(static_cast<size_t>(n));
    r.normalize();
    return r;
}

Expansion Expansion::operator*(const Expansion& o) const {
    Expansion r;
    for (double t : o.terms_) r = r + scaled(t);
    return r;
}

double Expansion::approx() const {
    double s = 0.0;
    for (double t : terms_) s += t;
    return s;
}

}  // namespace exact
}  // namespace solidmesh
