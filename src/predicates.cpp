// Adaptive exact orientation predicates.
//
// The staged structure, the error bounds and the order of operations follow
// "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
// Predicates" (Shewchuk, 1997). Each stage either proves the sign with an a
// priori error bound or falls through to a more exact one; the last stage is
// exact, so the sign returned is always correct.
#include "solidmesh/predicates.hpp"

#include <cmath>

#include "solidmesh/expansion.hpp"

namespace solidmesh {

using namespace exact;

namespace {

constexpr double kResultErrBound = (3.0 + 8.0 * kEpsilon) * kEpsilon;
constexpr double kCcwErrBoundA = (3.0 + 16.0 * kEpsilon) * kEpsilon;
constexpr double kCcwErrBoundB = (2.0 + 12.0 * kEpsilon) * kEpsilon;
constexpr double kCcwErrBoundC = (9.0 + 64.0 * kEpsilon) * kEpsilon * kEpsilon;
constexpr double kO3dErrBoundA = (7.0 + 56.0 * kEpsilon) * kEpsilon;
constexpr double kO3dErrBoundB = (3.0 + 28.0 * kEpsilon) * kEpsilon;
constexpr double kO3dErrBoundC = (26.0 + 288.0 * kEpsilon) * kEpsilon * kEpsilon;
constexpr double kIccErrBoundA = (10.0 + 96.0 * kEpsilon) * kEpsilon;

double orient2d_adapt(const Vec2& pa, const Vec2& pb, const Vec2& pc, double detsum) {
    double acx = pa.x - pc.x;
    double bcx = pb.x - pc.x;
    double acy = pa.y - pc.y;
    double bcy = pb.y - pc.y;

    double detleft, detlefttail, detright, detrighttail;
    two_product(acx, bcy, detleft, detlefttail);
    two_product(acy, bcx, detright, detrighttail);

    double b[4];
    two_two_diff(detleft, detlefttail, detright, detrighttail, b[3], b[2], b[1], b[0]);

    double det = estimate(4, b);
    double errbound = kCcwErrBoundB * detsum;
    if (det >= errbound || -det >= errbound) return det;

    double acxtail, bcxtail, acytail, bcytail;
    two_diff_tail(pa.x, pc.x, acx, acxtail);
    two_diff_tail(pb.x, pc.x, bcx, bcxtail);
    two_diff_tail(pa.y, pc.y, acy, acytail);
    two_diff_tail(pb.y, pc.y, bcy, bcytail);

    if (acxtail == 0.0 && acytail == 0.0 && bcxtail == 0.0 && bcytail == 0.0) return det;

    errbound = kCcwErrBoundC * detsum + kResultErrBound * std::fabs(det);
    det += (acx * bcytail + bcy * acxtail) - (acy * bcxtail + bcx * acytail);
    if (det >= errbound || -det >= errbound) return det;

    double s1, s0, t1, t0, u[4];
    double c1[8], c2[12], d[16];

    two_product(acxtail, bcy, s1, s0);
    two_product(acytail, bcx, t1, t0);
    two_two_diff(s1, s0, t1, t0, u[3], u[2], u[1], u[0]);
    int c1len = fast_expansion_sum_zeroelim(4, b, 4, u, c1);

    two_product(acx, bcytail, s1, s0);
    two_product(acy, bcxtail, t1, t0);
    two_two_diff(s1, s0, t1, t0, u[3], u[2], u[1], u[0]);
    int c2len = fast_expansion_sum_zeroelim(c1len, c1, 4, u, c2);

    two_product(acxtail, bcytail, s1, s0);
    two_product(acytail, bcxtail, t1, t0);
    two_two_diff(s1, s0, t1, t0, u[3], u[2], u[1], u[0]);
    int dlen = fast_expansion_sum_zeroelim(c2len, c2, 4, u, d);

    return d[dlen - 1];
}

// Appends w (length wlen) to the running sum held in fin/other, swapping the
// buffers so that `fin` always points at the current total.
inline void accumulate(int& finlength, double*& fin, double*& other, int wlen, const double* w) {
    finlength = fast_expansion_sum_zeroelim(finlength, fin, wlen, w, other);
    double* swap = fin;
    fin = other;
    other = swap;
}

double orient3d_adapt(const Vec3& pa, const Vec3& pb, const Vec3& pc, const Vec3& pd,
                      double permanent) {
    double adx = pa.x - pd.x;
    double bdx = pb.x - pd.x;
    double cdx = pc.x - pd.x;
    double ady = pa.y - pd.y;
    double bdy = pb.y - pd.y;
    double cdy = pc.y - pd.y;
    double adz = pa.z - pd.z;
    double bdz = pb.z - pd.z;
    double cdz = pc.z - pd.z;

    double bdxcdy1, bdxcdy0, cdxbdy1, cdxbdy0;
    double cdxady1, cdxady0, adxcdy1, adxcdy0;
    double adxbdy1, adxbdy0, bdxady1, bdxady0;
    double bc[4], ca[4], ab[4];
    double adet[8], bdet[8], cdet[8], abdet[16];
    double fin1[192], fin2[192];

    two_product(bdx, cdy, bdxcdy1, bdxcdy0);
    two_product(cdx, bdy, cdxbdy1, cdxbdy0);
    two_two_diff(bdxcdy1, bdxcdy0, cdxbdy1, cdxbdy0, bc[3], bc[2], bc[1], bc[0]);
    int alen = scale_expansion_zeroelim(4, bc, adz, adet);

    two_product(cdx, ady, cdxady1, cdxady0);
    two_product(adx, cdy, adxcdy1, adxcdy0);
    two_two_diff(cdxady1, cdxady0, adxcdy1, adxcdy0, ca[3], ca[2], ca[1], ca[0]);
    int blen = scale_expansion_zeroelim(4, ca, bdz, bdet);

    two_product(adx, bdy, adxbdy1, adxbdy0);
    two_product(bdx, ady, bdxady1, bdxady0);
    two_two_diff(adxbdy1, adxbdy0, bdxady1, bdxady0, ab[3], ab[2], ab[1], ab[0]);
    int clen = scale_expansion_zeroelim(4, ab, cdz, cdet);

    int ablen = fast_expansion_sum_zeroelim(alen, adet, blen, bdet, abdet);
    int finlength = fast_expansion_sum_zeroelim(ablen, abdet, clen, cdet, fin1);

    double det = estimate(finlength, fin1);
    double errbound = kO3dErrBoundB * permanent;
    if (det >= errbound || -det >= errbound) return det;

    double adxtail, bdxtail, cdxtail, adytail, bdytail, cdytail, adztail, bdztail, cdztail;
    two_diff_tail(pa.x, pd.x, adx, adxtail);
    two_diff_tail(pb.x, pd.x, bdx, bdxtail);
    two_diff_tail(pc.x, pd.x, cdx, cdxtail);
    two_diff_tail(pa.y, pd.y, ady, adytail);
    two_diff_tail(pb.y, pd.y, bdy, bdytail);
    two_diff_tail(pc.y, pd.y, cdy, cdytail);
    two_diff_tail(pa.z, pd.z, adz, adztail);
    two_diff_tail(pb.z, pd.z, bdz, bdztail);
    two_diff_tail(pc.z, pd.z, cdz, cdztail);

    if (adxtail == 0.0 && bdxtail == 0.0 && cdxtail == 0.0 && adytail == 0.0 &&
        bdytail == 0.0 && cdytail == 0.0 && adztail == 0.0 && bdztail == 0.0 &&
        cdztail == 0.0) {
        return det;
    }

    errbound = kO3dErrBoundC * permanent + kResultErrBound * std::fabs(det);
    det += (adz * ((bdx * cdytail + cdy * bdxtail) - (bdy * cdxtail + cdx * bdytail)) +
            adztail * (bdx * cdy - bdy * cdx)) +
           (bdz * ((cdx * adytail + ady * cdxtail) - (cdy * adxtail + adx * cdytail)) +
            bdztail * (cdx * ady - cdy * adx)) +
           (cdz * ((adx * bdytail + bdy * adxtail) - (ady * bdxtail + bdx * adytail)) +
            cdztail * (adx * bdy - ady * bdx));
    if (det >= errbound || -det >= errbound) return det;

    double* finnow = fin1;
    double* finother = fin2;

    double at_b[4], at_c[4], bt_c[4], bt_a[4], ct_a[4], ct_b[4];
    int at_blen, at_clen, bt_clen, bt_alen, ct_alen, ct_blen;
    double negate;

    if (adxtail == 0.0) {
        if (adytail == 0.0) {
            at_b[0] = 0.0;
            at_blen = 1;
            at_c[0] = 0.0;
            at_clen = 1;
        } else {
            negate = -adytail;
            two_product(negate, bdx, at_b[1], at_b[0]);
            at_blen = 2;
            two_product(adytail, cdx, at_c[1], at_c[0]);
            at_clen = 2;
        }
    } else {
        if (adytail == 0.0) {
            two_product(adxtail, bdy, at_b[1], at_b[0]);
            at_blen = 2;
            negate = -adxtail;
            two_product(negate, cdy, at_c[1], at_c[0]);
            at_clen = 2;
        } else {
            double adxt_bdy1, adxt_bdy0, adyt_bdx1, adyt_bdx0;
            double adyt_cdx1, adyt_cdx0, adxt_cdy1, adxt_cdy0;
            two_product(adxtail, bdy, adxt_bdy1, adxt_bdy0);
            two_product(adytail, bdx, adyt_bdx1, adyt_bdx0);
            two_two_diff(adxt_bdy1, adxt_bdy0, adyt_bdx1, adyt_bdx0, at_b[3], at_b[2], at_b[1],
                         at_b[0]);
            at_blen = 4;
            two_product(adytail, cdx, adyt_cdx1, adyt_cdx0);
            two_product(adxtail, cdy, adxt_cdy1, adxt_cdy0);
            two_two_diff(adyt_cdx1, adyt_cdx0, adxt_cdy1, adxt_cdy0, at_c[3], at_c[2], at_c[1],
                         at_c[0]);
            at_clen = 4;
        }
    }
    if (bdxtail == 0.0) {
        if (bdytail == 0.0) {
            bt_c[0] = 0.0;
            bt_clen = 1;
            bt_a[0] = 0.0;
            bt_alen = 1;
        } else {
            negate = -bdytail;
            two_product(negate, cdx, bt_c[1], bt_c[0]);
            bt_clen = 2;
            two_product(bdytail, adx, bt_a[1], bt_a[0]);
            bt_alen = 2;
        }
    } else {
        if (bdytail == 0.0) {
            two_product(bdxtail, cdy, bt_c[1], bt_c[0]);
            bt_clen = 2;
            negate = -bdxtail;
            two_product(negate, ady, bt_a[1], bt_a[0]);
            bt_alen = 2;
        } else {
            double bdxt_cdy1, bdxt_cdy0, bdyt_cdx1, bdyt_cdx0;
            double bdyt_adx1, bdyt_adx0, bdxt_ady1, bdxt_ady0;
            two_product(bdxtail, cdy, bdxt_cdy1, bdxt_cdy0);
            two_product(bdytail, cdx, bdyt_cdx1, bdyt_cdx0);
            two_two_diff(bdxt_cdy1, bdxt_cdy0, bdyt_cdx1, bdyt_cdx0, bt_c[3], bt_c[2], bt_c[1],
                         bt_c[0]);
            bt_clen = 4;
            two_product(bdytail, adx, bdyt_adx1, bdyt_adx0);
            two_product(bdxtail, ady, bdxt_ady1, bdxt_ady0);
            two_two_diff(bdyt_adx1, bdyt_adx0, bdxt_ady1, bdxt_ady0, bt_a[3], bt_a[2], bt_a[1],
                         bt_a[0]);
            bt_alen = 4;
        }
    }
    if (cdxtail == 0.0) {
        if (cdytail == 0.0) {
            ct_a[0] = 0.0;
            ct_alen = 1;
            ct_b[0] = 0.0;
            ct_blen = 1;
        } else {
            negate = -cdytail;
            two_product(negate, adx, ct_a[1], ct_a[0]);
            ct_alen = 2;
            two_product(cdytail, bdx, ct_b[1], ct_b[0]);
            ct_blen = 2;
        }
    } else {
        if (cdytail == 0.0) {
            two_product(cdxtail, ady, ct_a[1], ct_a[0]);
            ct_alen = 2;
            negate = -cdxtail;
            two_product(negate, bdy, ct_b[1], ct_b[0]);
            ct_blen = 2;
        } else {
            double cdxt_ady1, cdxt_ady0, cdyt_adx1, cdyt_adx0;
            double cdyt_bdx1, cdyt_bdx0, cdxt_bdy1, cdxt_bdy0;
            two_product(cdxtail, ady, cdxt_ady1, cdxt_ady0);
            two_product(cdytail, adx, cdyt_adx1, cdyt_adx0);
            two_two_diff(cdxt_ady1, cdxt_ady0, cdyt_adx1, cdyt_adx0, ct_a[3], ct_a[2], ct_a[1],
                         ct_a[0]);
            ct_alen = 4;
            two_product(cdytail, bdx, cdyt_bdx1, cdyt_bdx0);
            two_product(cdxtail, bdy, cdxt_bdy1, cdxt_bdy0);
            two_two_diff(cdyt_bdx1, cdyt_bdx0, cdxt_bdy1, cdxt_bdy0, ct_b[3], ct_b[2], ct_b[1],
                         ct_b[0]);
            ct_blen = 4;
        }
    }

    double bct[8], cat[8], abt[8];
    double w[16], v[12], u[4];
    int bctlen = fast_expansion_sum_zeroelim(bt_clen, bt_c, ct_blen, ct_b, bct);
    int wlength = scale_expansion_zeroelim(bctlen, bct, adz, w);
    accumulate(finlength, finnow, finother, wlength, w);

    int catlen = fast_expansion_sum_zeroelim(ct_alen, ct_a, at_clen, at_c, cat);
    wlength = scale_expansion_zeroelim(catlen, cat, bdz, w);
    accumulate(finlength, finnow, finother, wlength, w);

    int abtlen = fast_expansion_sum_zeroelim(at_blen, at_b, bt_alen, bt_a, abt);
    wlength = scale_expansion_zeroelim(abtlen, abt, cdz, w);
    accumulate(finlength, finnow, finother, wlength, w);

    if (adztail != 0.0) {
        int vlength = scale_expansion_zeroelim(4, bc, adztail, v);
        accumulate(finlength, finnow, finother, vlength, v);
    }
    if (bdztail != 0.0) {
        int vlength = scale_expansion_zeroelim(4, ca, bdztail, v);
        accumulate(finlength, finnow, finother, vlength, v);
    }
    if (cdztail != 0.0) {
        int vlength = scale_expansion_zeroelim(4, ab, cdztail, v);
        accumulate(finlength, finnow, finother, vlength, v);
    }

    if (adxtail != 0.0) {
        if (bdytail != 0.0) {
            double p1, p0;
            two_product(adxtail, bdytail, p1, p0);
            two_one_product(p1, p0, cdz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (cdztail != 0.0) {
                two_one_product(p1, p0, cdztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
        if (cdytail != 0.0) {
            double p1, p0;
            negate = -adxtail;
            two_product(negate, cdytail, p1, p0);
            two_one_product(p1, p0, bdz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (bdztail != 0.0) {
                two_one_product(p1, p0, bdztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
    }
    if (bdxtail != 0.0) {
        if (cdytail != 0.0) {
            double p1, p0;
            two_product(bdxtail, cdytail, p1, p0);
            two_one_product(p1, p0, adz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (adztail != 0.0) {
                two_one_product(p1, p0, adztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
        if (adytail != 0.0) {
            double p1, p0;
            negate = -bdxtail;
            two_product(negate, adytail, p1, p0);
            two_one_product(p1, p0, cdz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (cdztail != 0.0) {
                two_one_product(p1, p0, cdztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
    }
    if (cdxtail != 0.0) {
        if (adytail != 0.0) {
            double p1, p0;
            two_product(cdxtail, adytail, p1, p0);
            two_one_product(p1, p0, bdz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (bdztail != 0.0) {
                two_one_product(p1, p0, bdztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
        if (bdytail != 0.0) {
            double p1, p0;
            negate = -cdxtail;
            two_product(negate, bdytail, p1, p0);
            two_one_product(p1, p0, adz, u[3], u[2], u[1], u[0]);
            accumulate(finlength, finnow, finother, 4, u);
            if (adztail != 0.0) {
                two_one_product(p1, p0, adztail, u[3], u[2], u[1], u[0]);
                accumulate(finlength, finnow, finother, 4, u);
            }
        }
    }

    if (adztail != 0.0) {
        wlength = scale_expansion_zeroelim(bctlen, bct, adztail, w);
        accumulate(finlength, finnow, finother, wlength, w);
    }
    if (bdztail != 0.0) {
        wlength = scale_expansion_zeroelim(catlen, cat, bdztail, w);
        accumulate(finlength, finnow, finother, wlength, w);
    }
    if (cdztail != 0.0) {
        wlength = scale_expansion_zeroelim(abtlen, abt, cdztail, w);
        accumulate(finlength, finnow, finother, wlength, w);
    }

    return finnow[finlength - 1];
}

}  // namespace

double orient2d_fast(const Vec2& a, const Vec2& b, const Vec2& c) {
    return (a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x);
}

double orient2d(const Vec2& pa, const Vec2& pb, const Vec2& pc) {
    double detleft = (pa.x - pc.x) * (pb.y - pc.y);
    double detright = (pa.y - pc.y) * (pb.x - pc.x);
    double det = detleft - detright;
    double detsum;
    if (detleft > 0.0) {
        if (detright <= 0.0) return det;
        detsum = detleft + detright;
    } else if (detleft < 0.0) {
        if (detright >= 0.0) return det;
        detsum = -detleft - detright;
    } else {
        return det;
    }
    double errbound = kCcwErrBoundA * detsum;
    if (det >= errbound || -det >= errbound) return det;
    return orient2d_adapt(pa, pb, pc, detsum);
}

double orient3d_fast(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    double adx = a.x - d.x, bdx = b.x - d.x, cdx = c.x - d.x;
    double ady = a.y - d.y, bdy = b.y - d.y, cdy = c.y - d.y;
    double adz = a.z - d.z, bdz = b.z - d.z, cdz = c.z - d.z;
    return adx * (bdy * cdz - bdz * cdy) + bdx * (cdy * adz - cdz * ady) +
           cdx * (ady * bdz - adz * bdy);
}

double orient3d(const Vec3& pa, const Vec3& pb, const Vec3& pc, const Vec3& pd) {
    double adx = pa.x - pd.x;
    double bdx = pb.x - pd.x;
    double cdx = pc.x - pd.x;
    double ady = pa.y - pd.y;
    double bdy = pb.y - pd.y;
    double cdy = pc.y - pd.y;
    double adz = pa.z - pd.z;
    double bdz = pb.z - pd.z;
    double cdz = pc.z - pd.z;

    double bdxcdy = bdx * cdy;
    double cdxbdy = cdx * bdy;
    double cdxady = cdx * ady;
    double adxcdy = adx * cdy;
    double adxbdy = adx * bdy;
    double bdxady = bdx * ady;

    double det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);

    double permanent = (std::fabs(bdxcdy) + std::fabs(cdxbdy)) * std::fabs(adz) +
                       (std::fabs(cdxady) + std::fabs(adxcdy)) * std::fabs(bdz) +
                       (std::fabs(adxbdy) + std::fabs(bdxady)) * std::fabs(cdz);
    double errbound = kO3dErrBoundA * permanent;
    if (det > errbound || -det > errbound) return det;
    return orient3d_adapt(pa, pb, pc, pd, permanent);
}

int orient2d_exact_sign(const Vec2& a, const Vec2& b, const Vec2& c) {
    Expansion acx = Expansion::difference(a.x, c.x);
    Expansion acy = Expansion::difference(a.y, c.y);
    Expansion bcx = Expansion::difference(b.x, c.x);
    Expansion bcy = Expansion::difference(b.y, c.y);
    return (acx * bcy - acy * bcx).sign();
}

int orient3d_exact_sign(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    Expansion adx = Expansion::difference(a.x, d.x);
    Expansion ady = Expansion::difference(a.y, d.y);
    Expansion adz = Expansion::difference(a.z, d.z);
    Expansion bdx = Expansion::difference(b.x, d.x);
    Expansion bdy = Expansion::difference(b.y, d.y);
    Expansion bdz = Expansion::difference(b.z, d.z);
    Expansion cdx = Expansion::difference(c.x, d.x);
    Expansion cdy = Expansion::difference(c.y, d.y);
    Expansion cdz = Expansion::difference(c.z, d.z);
    Expansion det = adx * (bdy * cdz - bdz * cdy) + bdx * (cdy * adz - cdz * ady) +
                    cdx * (ady * bdz - adz * bdy);
    return det.sign();
}

int incircle_exact_sign(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d) {
    Expansion adx = Expansion::difference(a.x, d.x);
    Expansion ady = Expansion::difference(a.y, d.y);
    Expansion bdx = Expansion::difference(b.x, d.x);
    Expansion bdy = Expansion::difference(b.y, d.y);
    Expansion cdx = Expansion::difference(c.x, d.x);
    Expansion cdy = Expansion::difference(c.y, d.y);
    Expansion alift = adx * adx + ady * ady;
    Expansion blift = bdx * bdx + bdy * bdy;
    Expansion clift = cdx * cdx + cdy * cdy;
    Expansion det = alift * (bdx * cdy - cdx * bdy) + blift * (cdx * ady - adx * cdy) +
                    clift * (adx * bdy - bdx * ady);
    return det.sign();
}

double incircle(const Vec2& pa, const Vec2& pb, const Vec2& pc, const Vec2& pd) {
    double adx = pa.x - pd.x;
    double bdx = pb.x - pd.x;
    double cdx = pc.x - pd.x;
    double ady = pa.y - pd.y;
    double bdy = pb.y - pd.y;
    double cdy = pc.y - pd.y;

    double bdxcdy = bdx * cdy;
    double cdxbdy = cdx * bdy;
    double alift = adx * adx + ady * ady;
    double cdxady = cdx * ady;
    double adxcdy = adx * cdy;
    double blift = bdx * bdx + bdy * bdy;
    double adxbdy = adx * bdy;
    double bdxady = bdx * ady;
    double clift = cdx * cdx + cdy * cdy;

    double det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    double permanent = (std::fabs(bdxcdy) + std::fabs(cdxbdy)) * alift +
                       (std::fabs(cdxady) + std::fabs(adxcdy)) * blift +
                       (std::fabs(adxbdy) + std::fabs(bdxady)) * clift;
    double errbound = kIccErrBoundA * permanent;
    if (det > errbound || -det > errbound) return det;
    // The filter failed: settle the sign exactly. The magnitude returned is the
    // rough estimate, the sign is exact.
    int s = incircle_exact_sign(pa, pb, pc, pd);
    if (s == 0) return 0.0;
    double mag = std::fabs(det) > 0.0 ? std::fabs(det) : errbound;
    if (mag == 0.0) mag = 1e-300;
    return s > 0 ? mag : -mag;
}

bool collinear3d(const Vec3& a, const Vec3& b, const Vec3& c) {
    for (int axis = 0; axis < 3; ++axis) {
        if (orient2d(project_drop_axis(a, axis), project_drop_axis(b, axis),
                     project_drop_axis(c, axis)) != 0.0)
            return false;
    }
    return true;
}

int projection_axis(const Vec3& a, const Vec3& b, const Vec3& c) {
    int preferred = max_abs_axis(cross(b - a, c - a));
    for (int k = 0; k < 3; ++k) {
        int axis = (preferred + k) % 3;
        if (orient2d(project_drop_axis(a, axis), project_drop_axis(b, axis),
                     project_drop_axis(c, axis)) != 0.0)
            return axis;
    }
    return -1;
}

}  // namespace solidmesh
