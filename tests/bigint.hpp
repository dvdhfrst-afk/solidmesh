// Minimal signed big integer used as an independent exact reference in the
// predicate tests. Doubles are converted exactly by scaling every input of a
// determinant to a common power of two, so the determinant of the scaled
// integers has the same sign as the determinant of the doubles.
#ifndef SOLIDMESH_TEST_BIGINT_HPP
#define SOLIDMESH_TEST_BIGINT_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <vector>

namespace testlib {

class BigInt {
public:
    BigInt() = default;

    // Exact value of v / 2^scale_exp. v must be an integer multiple of 2^scale_exp,
    // which holds when scale_exp <= lowest_exponent(v).
    static BigInt from_double(double v, int scale_exp) {
        BigInt r;
        if (v == 0.0) return r;
        int exp = 0;
        double m = std::frexp(std::fabs(v), &exp);
        uint64_t mant = static_cast<uint64_t>(std::ldexp(m, 53));
        int e = exp - 53;
        int shift = e - scale_exp;
        // shift is >= 0 by the precondition, after removing trailing zero bits.
        while (shift < 0) {
            mant >>= 1;
            ++shift;
        }
        r.mag_.push_back(static_cast<uint32_t>(mant & 0xffffffffu));
        r.mag_.push_back(static_cast<uint32_t>(mant >> 32));
        r.shift_left(shift);
        r.neg_ = v < 0.0;
        r.trim();
        return r;
    }

    // Exponent of the lowest set bit of v: v is a multiple of 2^result.
    static int lowest_exponent(double v) {
        if (v == 0.0) return 1 << 20;
        int exp = 0;
        double m = std::frexp(std::fabs(v), &exp);
        uint64_t mant = static_cast<uint64_t>(std::ldexp(m, 53));
        int e = exp - 53;
        while ((mant & 1u) == 0) {
            mant >>= 1;
            ++e;
        }
        return e;
    }

    static int common_exponent(std::initializer_list<double> values) {
        int e = 1 << 20;
        for (double v : values) e = std::min(e, lowest_exponent(v));
        return e == (1 << 20) ? 0 : e;
    }

    int sign() const { return mag_.empty() ? 0 : (neg_ ? -1 : 1); }

    friend BigInt operator-(const BigInt& a) {
        BigInt r = a;
        if (!r.mag_.empty()) r.neg_ = !r.neg_;
        return r;
    }

    friend BigInt operator+(const BigInt& a, const BigInt& b) {
        if (a.neg_ == b.neg_) {
            BigInt r;
            r.mag_ = add_mag(a.mag_, b.mag_);
            r.neg_ = a.neg_;
            r.trim();
            return r;
        }
        int c = cmp_mag(a.mag_, b.mag_);
        if (c == 0) return BigInt{};
        BigInt r;
        if (c > 0) {
            r.mag_ = sub_mag(a.mag_, b.mag_);
            r.neg_ = a.neg_;
        } else {
            r.mag_ = sub_mag(b.mag_, a.mag_);
            r.neg_ = b.neg_;
        }
        r.trim();
        return r;
    }

    friend BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }

    friend BigInt operator*(const BigInt& a, const BigInt& b) {
        BigInt r;
        if (a.mag_.empty() || b.mag_.empty()) return r;
        r.mag_.assign(a.mag_.size() + b.mag_.size(), 0u);
        for (size_t i = 0; i < a.mag_.size(); ++i) {
            uint64_t carry = 0;
            for (size_t j = 0; j < b.mag_.size(); ++j) {
                uint64_t cur = static_cast<uint64_t>(a.mag_[i]) * b.mag_[j] + r.mag_[i + j] + carry;
                r.mag_[i + j] = static_cast<uint32_t>(cur & 0xffffffffu);
                carry = cur >> 32;
            }
            size_t k = i + b.mag_.size();
            while (carry != 0) {
                uint64_t cur = static_cast<uint64_t>(r.mag_[k]) + carry;
                r.mag_[k] = static_cast<uint32_t>(cur & 0xffffffffu);
                carry = cur >> 32;
                ++k;
            }
        }
        r.neg_ = a.neg_ != b.neg_;
        r.trim();
        return r;
    }

private:
    void trim() {
        while (!mag_.empty() && mag_.back() == 0u) mag_.pop_back();
        if (mag_.empty()) neg_ = false;
    }

    void shift_left(int bits) {
        if (bits <= 0 || mag_.empty()) return;
        size_t limbs = static_cast<size_t>(bits / 32);
        int rem = bits % 32;
        std::vector<uint32_t> out(mag_.size() + limbs + 1, 0u);
        for (size_t i = 0; i < mag_.size(); ++i) {
            uint64_t v = static_cast<uint64_t>(mag_[i]) << rem;
            out[i + limbs] |= static_cast<uint32_t>(v & 0xffffffffu);
            out[i + limbs + 1] |= static_cast<uint32_t>(v >> 32);
        }
        mag_.swap(out);
    }

    static int cmp_mag(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
        for (size_t i = a.size(); i-- > 0;) {
            if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
        }
        return 0;
    }

    static std::vector<uint32_t> add_mag(const std::vector<uint32_t>& a,
                                         const std::vector<uint32_t>& b) {
        std::vector<uint32_t> r(std::max(a.size(), b.size()) + 1, 0u);
        uint64_t carry = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            uint64_t s = carry;
            if (i < a.size()) s += a[i];
            if (i < b.size()) s += b[i];
            r[i] = static_cast<uint32_t>(s & 0xffffffffu);
            carry = s >> 32;
        }
        return r;
    }

    // a - b with |a| >= |b|.
    static std::vector<uint32_t> sub_mag(const std::vector<uint32_t>& a,
                                         const std::vector<uint32_t>& b) {
        std::vector<uint32_t> r(a.size(), 0u);
        int64_t borrow = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            int64_t d = static_cast<int64_t>(a[i]) - borrow - (i < b.size() ? static_cast<int64_t>(b[i]) : 0);
            if (d < 0) {
                d += (int64_t(1) << 32);
                borrow = 1;
            } else {
                borrow = 0;
            }
            r[i] = static_cast<uint32_t>(d);
        }
        return r;
    }

    bool neg_ = false;
    std::vector<uint32_t> mag_;  // little-endian limbs, no leading zero limbs
};

}  // namespace testlib

#endif
