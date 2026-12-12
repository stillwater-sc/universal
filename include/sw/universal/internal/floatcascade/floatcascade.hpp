#pragma once
// floatcascade.hpp: implementation of a multi-component floating-point number system
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>   // UNIVERSAL_TRUSTED_FMA (#1578)
#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>       // std::numeric_limits
#include <cstdio>       // fprintf(stderr,...) for the diagnostics (#1334)
#include <iosfwd>       // std::ostream in the operator<< friend declaration
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

// supporting types and functions
#include <universal/utility/bit_cast.hpp>
#include <universal/utility/decimal_to_binary.hpp>
#include <universal/native/ieee754_core.hpp>          // extractFields/ieee754_parameter (#1334)
#include <universal/native/manipulators_core.hpp>   // scale(), without the to_triple/to_hex text layer
#include <universal/numerics/error_free_ops.hpp>
#include <universal/numerics/range_limit_add.hpp>   // add_at_range_limit (#1891)
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>

namespace sw::universal {

// floatcascade: The fundamental building block for multi-component Real approximations
template<size_t N>
class floatcascade {
private:
    // Components stored in DECREASING order of magnitude: e[0] >= e[1] >= ... >= e[N-1]  
    // Most significant component at e[0], least significant at e[N-1]
    // Actual value = e[0] + e[1] + ... + e[N-1]
    // evaluation order = e[N-1] + e[N-2] + ... + e[0] to capture any non-trivial tail components
    std::array<double, N> e;

public:
    // Constructors
    constexpr floatcascade() : e{} {
        for (size_t i = 0; i < N; ++i) e[i] = 0.0;
    }
    
    explicit constexpr floatcascade(double x) : e{} {
        e[0] = x;
        for (size_t i = 1; i < N; ++i) e[i] = 0.0;
    }

    // Constructor from array of components
    explicit constexpr floatcascade(const std::array<double, N>& components) : e(components) {}

    // Constructor from smaller cascade (zero-extend)
    template<size_t M>
    explicit floatcascade(const floatcascade<M>& other) : e{} {
        static_assert(M <= N, "Cannot construct larger cascade from smaller one automatically");
        for (size_t i = 0; i < M; ++i) e[i] = other[i];
        for (size_t i = M; i < N; ++i) e[i] = 0.0;
    }

    // Assignment from smaller cascade
    template<size_t M>
    floatcascade& operator=(const floatcascade<M>& other) {
        static_assert(M <= N, "Cannot assign larger cascade to smaller one automatically");
        for (size_t i = 0; i < M; ++i) e[i] = other[i];
        for (size_t i = M; i < N; ++i) e[i] = 0.0;
        return *this;
    }

    // Component access
    constexpr double operator[](size_t i) const noexcept { return e[i]; }
    constexpr double& operator[](size_t i) { return e[i]; }
    
    // modifiers
    constexpr void clear() {
        for (size_t i = 0; i < N; ++i) e[i] = 0.0;
    }
    constexpr void set(double x) {
        e[0] = x;
        for (size_t i = 1; i < N; ++i) e[i] = 0.0;
    }
    constexpr void set(const std::array<double, N>& components) {
        e = components;
	}

    // selectors
    constexpr size_t size() const noexcept { return N; }
    const std::array<double, N>& data() const noexcept { return e; }
    std::array<double, N>& data() { return e; }

    constexpr bool iszero()   const noexcept { return testFirstComponent(0.0); }
    constexpr bool isone()    const noexcept { return testFirstComponent(1.0); }
    // std::signbit is not constexpr in C++20; use bit_cast at compile time
    // to preserve the IEEE-754 sign bit (so -0.0 and negative NaNs are
    // correctly classified).
	BIT_CAST_CONSTEXPR bool ispos()    const noexcept {
        if (std::is_constant_evaluated()) {
            return (std::bit_cast<std::uint64_t>(e[0]) >> 63) == 0;
        }
        return !std::signbit(e[0]);
    }
    BIT_CAST_CONSTEXPR bool isneg()    const noexcept {
        if (std::is_constant_evaluated()) {
            return (std::bit_cast<std::uint64_t>(e[0]) >> 63) != 0;
        }
        return std::signbit(e[0]);
    }
    constexpr bool isnan(int NaNType = NAN_TYPE_EITHER)  const noexcept {
        bool negative = isneg();
        int nan_type;
        bool isNaN = checkNaN(e[0], nan_type);
        bool isNegNaN = isNaN && negative;
        bool isPosNaN = isNaN && !negative;
        return (NaNType == NAN_TYPE_EITHER ? (isNegNaN || isPosNaN) :
            (NaNType == NAN_TYPE_SIGNALLING ? isNegNaN :
                (NaNType == NAN_TYPE_QUIET ? isPosNaN : false)));
    }
    constexpr bool isinf(int InfType = INF_TYPE_EITHER)  const noexcept {
        bool negative = isneg();
        int inf_type;
        bool isInf = checkInf(e[0], inf_type);
        bool isNegInf = isInf && negative;
        bool isPosInf = isInf && !negative;
        return (InfType == INF_TYPE_EITHER ? (isNegInf || isPosInf) :
            (InfType == INF_TYPE_NEGATIVE ? isNegInf :
                (InfType == INF_TYPE_POSITIVE ? isPosInf : false)));
	}  



    // Conversion to double: the exact sum of the components, rounded once to nearest even, for any
    // components, ordered or not. The components are first made into exact nonoverlapping partials,
    // which are then summed from the largest with the half-way correction of Shewchuk's msum (as in
    // Python's math.fsum). Adding the components in plain double rounded the tail first, so
    // {1, 2^-53, 2^-200} went to 1 instead of 1 + 2^-52 (#2205).
    constexpr double to_double() const {
        // a zero converts from its leading component, so -0 stays -0: (-0) + (+0) is +0 (#2107)
        if (e[0] == 0.0) {
            bool allZero = true;
            for (size_t i = 1; i < N; ++i) allZero = allZero && (e[i] == 0.0);
            if (allZero) return e[0];
        }
        if constexpr (1 == N) {
            return e[0];
        }
        else {
            constexpr double inf = std::numeric_limits<double>::infinity();
            bool finite = true;
            for (size_t k = 0; k < N; ++k) finite = finite && (e[k] == e[k]) && (e[k] != inf) && (e[k] != -inf);
            if (!finite) {
                // an infinity or a NaN decides the result, whatever the finite components sum to: adding
                // them could overflow to the opposite infinity, so {2^1023, 2^1023, -inf} gave NaN
                bool nan = false, posinf = false, neginf = false;
                for (size_t k = 0; k < N; ++k) {
                    nan = nan || (e[k] != e[k]);
                    posinf = posinf || (e[k] == inf);
                    neginf = neginf || (e[k] == -inf);
                }
                if (nan || (posinf && neginf)) return std::numeric_limits<double>::quiet_NaN();
                return posinf ? inf : -inf;
            }
            double p[N]{};
            size_t np = 0;
            if (exact_partials(e.data(), N, p, np)) return round_partials(p, np);
            // a partial sum passed the largest double although the components are finite. Redo it a
            // factor F = 2^s >= 2N smaller, so no scaled partial sum reaches 2^1023: x = F * xh + xl,
            // with xh exact after scaling and xl the low s bits a subnormal x loses, so the sum is
            // F * H + L, both parts exact. A fixed factor 16 still overflowed past 16 components
            constexpr int s = (std::bit_width(2 * N - 1) < 4) ? 4 : static_cast<int>(std::bit_width(2 * N - 1));
            constexpr double F = static_cast<double>(std::uint64_t(1) << s);
            constexpr double unscaledLimit = static_cast<double>(std::uint64_t(1) << s) * 0x1p-1022;   // F * 2^-1022: normal after scaling
            double scaled[N]{}, low[N]{};
            for (size_t k = 0; k < N; ++k) {
                const double x = e[k];
                if (x >= unscaledLimit || x <= -unscaledLimit) { scaled[k] = x / F; continue; }
                // x in units of 2^-1074, an integer below 2^56; two exact steps, as 2^1074 is not a double
                const std::int64_t m = static_cast<std::int64_t>(x * 0x1p537 * 0x1p537);
                const std::int64_t r = m % static_cast<std::int64_t>(F);
                scaled[k] = static_cast<double>((m - r) / static_cast<std::int64_t>(F)) * std::numeric_limits<double>::denorm_min();   // xh / F, exact
                low[k] = static_cast<double>(r) * std::numeric_limits<double>::denorm_min();               // xl, exact
            }
            double lp[N]{};
            size_t nlp = 0;
            exact_partials(low, N, lp, nlp);                // subnormal multiples: cannot overflow
            const double L = round_partials(lp, nlp);       // exact: a sum of a few units of 2^-1074
            double H[N]{};
            size_t nh = 0;
            exact_partials(scaled, N, H, nh);               // below N * 2^1024 / F <= 2^1023: cannot overflow
            const double top = H[nh - 1];
            if (top == 0.0) return L;                       // the large parts cancel exactly
            if (top < 0x1p1023 / F && top > -0x1p1023 / F) {
                // F * H fits: scale its partials back exactly and round them with L
                double u[N + 1]{};
                size_t nu = 0;
                for (size_t k = 0; k < nh; ++k) u[nu++] = H[k] * F;
                u[nu++] = L;
                double q[N + 1]{};
                size_t nq = 0;
                exact_partials(u, nu, q, nq);
                return round_partials(q, nq);
            }
            // the sum is in the top binades: r = RN(H) is the answer unless L / F carries H + L / F
            // across the midpoint next to r, which it can only do when H lies within a few units of
            // 2^-1074 of it. H's partials reach down to those units, so the sign of L alone does not
            // decide: the exact distance from H to each midpoint does
            double r = round_partials(H, nh);
            if (L != 0.0) {
                for (int side = 1; side >= -1; side -= 2) {
                    const double neighbor = step_toward(r, side);
                    const double half = (neighbor - r) * 0.5;       // exact: half an ulp, a power of two
                    double d[N + 2]{};
                    size_t nd = 0;
                    for (size_t k = 0; k < nh; ++k) d[nd++] = H[k];
                    d[nd++] = -r;
                    d[nd++] = -half;
                    double dp[N + 2]{};
                    size_t ndp = 0;
                    exact_partials(d, nd, dp, ndp);                  // D = H - midpoint, exact
                    double sign = round_partials(dp, ndp);           // RN(D): D's sign, and its size
                    if (sign < 0x1p-1000 && sign > -0x1p-1000) {
                        // D is small: F * D + L is exact, and its sign is that of H + L / F - midpoint
                        double w[N + 3]{};
                        size_t nw = 0;
                        for (size_t k = 0; k < ndp; ++k) w[nw++] = dp[k] * F;
                        w[nw++] = L;
                        double wp[N + 3]{};
                        size_t nwp = 0;
                        exact_partials(w, nw, wp, nwp);
                        sign = round_partials(wp, nwp);
                    }
                    // past the midpoint toward the neighbor: the neighbor; on it: the even one of the two
                    const bool past = (side > 0) ? (sign > 0.0) : (sign < 0.0);
                    if (past) { r = neighbor; break; }
                    if (sign == 0.0) {
                        if ((sw::bit_cast<std::uint64_t>(r) & 1u) != 0u) r = neighbor;
                        break;
                    }
                }
            }
            // exact scaling; a result at or past 2^1024 rounds to infinity, returned without overflowing
            const double overflowAt = 0x1p1023 / F * 2.0;   // 2^1024 / F, exact
            if (r >= overflowAt) return inf;
            if (r <= -overflowAt) return -inf;
            return r * F;
        }
    }

    // the next double after a finite nonzero x, toward +inf for side > 0 and toward -inf otherwise
    static constexpr double step_toward(double x, int side) {
        std::uint64_t bits = sw::bit_cast<std::uint64_t>(x);
        const bool away = ((x > 0.0) == (side > 0));
        bits = away ? bits + 1u : bits - 1u;
        return sw::bit_cast<double>(bits);
    }

    // the exact sum of n finite doubles as nonoverlapping partials p[0..np), in increasing magnitude
    // (Shewchuk's grow-expansion, as in Python's math.fsum). p holds at least n values. Returns false
    // when a partial sum passed the largest double: the partials are then not exact
    static constexpr bool exact_partials(const double* v, size_t n, double* p, size_t& np) {
        constexpr double inf = std::numeric_limits<double>::infinity();
        auto magnitude = [](double a) { return a < 0.0 ? -a : a; };
        np = 0;
        for (size_t k = 0; k < n; ++k) {
            double x = v[k];
            size_t i = 0;
            for (size_t j = 0; j < np; ++j) {
                double y = p[j];
                if (magnitude(x) < magnitude(y)) { const double t = x; x = y; y = t; }
                // decide before adding: an overflow is not a constant expression. Two values below 2^1023
                // sum to at most max, so only a larger one of the same sign can overflow
                if (magnitude(x) >= 0x1p1023 && y != 0.0 && ((x > 0.0) == (y > 0.0))) return false;
                double lo{ 0.0 };
                const double hi = sw::universal::quick_two_sum(x, y, lo);
                if (hi == inf || hi == -inf) return false;
                if (lo != 0.0) p[i++] = lo;
                x = hi;
            }
            // a zero partial is dropped: the top partial is then zero only when the whole sum is,
            // and the cancellation of {-2^1023, 2^1023} cannot hide the partials below it
            if (x != 0.0) p[i++] = x;
            np = i;
        }
        if (np == 0) { p[0] = 0.0; np = 1; }
        return true;
    }

    // the sum of nonoverlapping partials in increasing magnitude, rounded once to nearest even: summed
    // from the largest, with the half-way correction of Shewchuk's msum
    static constexpr double round_partials(const double* p, size_t np) {
        size_t k = np - 1;
        double hi = p[k];
        double lo = 0.0;
        while (k > 0) {
            const double x = hi;
            const double y = p[--k];
            hi = sw::universal::quick_two_sum(x, y, lo);
            if (lo != 0.0) break;
        }
        // a residual of exactly half an ulp is a tie only if nothing below it pulls the same way
        if (k > 0 && ((lo < 0.0 && p[k - 1] < 0.0) || (lo > 0.0 && p[k - 1] > 0.0))) {
            const double y = lo * 2.0;
            const double x = hi + y;
            if (y == x - hi) hi = x;
        }
        return hi;
    }

    // Basic properties

    constexpr int sign() const noexcept {
		return (e[0] > 0.0) ? 1 : ((e[0] < 0.0) ? -1 : 0);
    }

    constexpr int scale() const noexcept {
        return sw::universal::scale(e[0]); 
    }

    // Decimal conversion methods
    // Declaration only - implementations after expansion_ops namespace
    void to_digits(std::vector<char>& s, int& exponent, int precision) const;

    std::string to_string(
        std::streamsize precision = 7,
        std::streamsize width = 15,
        bool fixed = false,
        bool scientific = true,
        bool internal = false,
        bool left = false,
        bool showpos = false,
        bool uppercase = false,
        char fill = ' '
    ) const;

    // Parse a decimal string into this floatcascade
    // Returns true on success, false on parse error
    bool parse(const std::string& str);

    // Arithmetic operators (implementations after expansion_ops namespace)
    floatcascade& operator+=(const floatcascade& rhs) noexcept;
    floatcascade& operator-=(const floatcascade& rhs) noexcept;
    floatcascade& operator*=(const floatcascade& rhs) noexcept;
    floatcascade& operator/=(const floatcascade& rhs) noexcept;

    // Arithmetic operators with double
    floatcascade& operator+=(double rhs) noexcept { return *this += floatcascade(rhs); }
    floatcascade& operator-=(double rhs) noexcept { return *this -= floatcascade(rhs); }
    floatcascade& operator*=(double rhs) noexcept { return *this *= floatcascade(rhs); }
    floatcascade& operator/=(double rhs) noexcept { return *this /= floatcascade(rhs); }

    // Debug output
	template<size_t M>
    friend std::string to_tuple(const floatcascade<M>& fc);

    // Declared, not defined: the definition is in floatcascade/iostream.hpp so the
    // arithmetic core needs only <iosfwd> (#1334).
    template<size_t M>
    friend std::ostream& operator<<(std::ostream& os, const floatcascade<M>& fc);

private:

    // Helper methods for to_digits

    void round_string(std::vector<char>& s, int precision, int* decimalPoint) const {
        int nrDigits = precision;
        // round decimal string and propagate carry
        int lastDigit = nrDigits - 1;
        if (s[static_cast<unsigned>(lastDigit)] >= '5') {
            int i = nrDigits - 2;
            s[static_cast<unsigned>(i)]++;
            while (i > 0 && s[static_cast<unsigned>(i)] > '9') {
                s[static_cast<unsigned>(i)] -= 10;
                s[static_cast<unsigned>(--i)]++;
            }
        }

        // if first digit is 10, shift everything
        if (s[0] > '9') {
            for (int i = precision; i >= 2; --i)
                s[static_cast<unsigned>(i)] = s[static_cast<unsigned>(i - 1)];
            s[0u] = '1';
            s[1u] = '0';

            (*decimalPoint)++;  // increment decimal point
            ++precision;
        }
    }

    void append_exponent(std::string& str, int exp) const {
        str += (exp < 0 ? '-' : '+');
        exp = std::abs(exp);
        int k;
        if (exp >= 100) {
            k = (exp / 100);
            str += static_cast<char>('0' + k);
            exp -= 100 * k;
        }

        k = (exp / 10);
        str += static_cast<char>('0' + k);
        exp -= 10 * k;

        str += static_cast<char>('0' + exp);
    }

    constexpr bool testFirstComponent(double v) const noexcept {
        if constexpr (2 == N) {
            return e[0] == v && e[1] == 0.0;
        }
        else if constexpr (3 == N) {
            return e[0] == v && e[1] == 0.0 && e[2] == 0.0;
        }
        else if constexpr (4 == N) {
            return e[0] == v && e[1] == 0.0 && e[2] == 0.0 && e[3] == 0.0;
        }
        else if constexpr (5 == N) {
            return e[0] == v && e[1] == 0.0 && e[2] == 0.0 && e[3] == 0.0 && e[4] == 0.0;
        }
        else if constexpr (6 == N) {
            return e[0] == v && e[1] == 0.0 && e[2] == 0.0 && e[3] == 0.0 && e[4] == 0.0 && e[5] == 0.0;
        }
        else {
            // general case
            if (e[0] != v) return false;
            for (size_t i = 1; i < N; ++i) {
                if (e[i] != 0.0) return false;
            }
            return true;
        }
    }

};



// Core expansion operations - the "engine" for all cascade operations
namespace expansion_ops {

    // Knuth's TWO-SUM: computes a + b = x + y exactly
    // Volatile intermediates prevent compiler reordering at runtime; the
    // constexpr branch (selected during constant evaluation) drops volatile
    // since constexpr arithmetic is exact under IEEE-754 rules.
    constexpr inline void two_sum(double a, double b, double& x, double& y) {
        if (std::is_constant_evaluated()) {
            double vx = a + b;
            x = vx;
            double b_virtual = vx - a;
            double a_virtual = vx - b_virtual;
            double b_roundoff = b - b_virtual;
            double a_roundoff = a - a_virtual;
            double vy = a_roundoff + b_roundoff;
            y = vy;
        }
        else {
            volatile double vx = a + b;
            x = vx;
            volatile double b_virtual = vx - a;
            volatile double a_virtual = vx - b_virtual;
            volatile double b_roundoff = b - b_virtual;
            volatile double a_roundoff = a - a_virtual;
            volatile double vy = a_roundoff + b_roundoff;
            y = vy;
        }
    }

    // Dekker's FAST-TWO-SUM: assumes |a| >= |b|
    constexpr inline void fast_two_sum(double a, double b, double& x, double& y) {
        if (std::is_constant_evaluated()) {
            double vx = a + b;
            x = vx;
            double vy = b - (vx - a);
            y = vy;
        }
        else {
            volatile double vx = a + b;
            x = vx;
            volatile double vy = b - (vx - a);
            y = vy;
        }
    }

    // Add single double to N-component cascade, result in (N+1)-component cascade
    // Volatiles are handled inside two_sum, so locals don't need to be volatile
    template<size_t N>
    floatcascade<N+1> grow_expansion(const floatcascade<N>& e, double b) {
        floatcascade<N+1> result;
        double q = b;
        double h;

        // Process from least significant (end) to most significant (beginning)
        for (size_t i = N; i-- > 0; ) {
            two_sum(q, e[i], q, h);
            result[i + 1] = h;  // shift components right
        }
        result[0] = q;  // most significant component at [0]

        return result;
    }

    // Add two cascades of same size, result in double-size cascade
    template<size_t N>
    floatcascade<2 * N> add_cascades(const floatcascade<N>& a, const floatcascade<N>& b) {
        // Widths 2, 3 and 4 never reach this template - they have non-template
        // overloads below, which is where the corrected algorithms live. Anything
        // else lands here, and this code is the superseded formulation: the
        // uncompressed expansion universal#1317 fixed, and the sorted
        // accumulation universal#1322 and #1324 replaced. Rather than hand a new
        // width silently wrong arithmetic, refuse to compile it.
        //
        // Supporting another width is real work, not a generic fallback: the
        // multiplication schedule is derived from the eps^(i+j) ordering of the
        // partial products for that specific N, the division needs N+1 quotient
        // digits closed by an N+1-term renormalization, and whether the addition
        // needs compression has to be measured (N=2 and N=3 do not, N=4 does).
        static_assert(N == 2 || N == 3 || N == 4,
            "floatcascade arithmetic is derived per width; only 2, 3 and 4 components are "
            "implemented. See docs/assessments/multi-component-cascade-vs-direct.md before "
            "adding another.");

        // Merge the two N-component cascades
        std::array<double, 2 * N> merged;
        std::array<double, 2 * N> magnitudes;

        // Collect all components and their magnitudes
        for (size_t i = 0; i < N; ++i) {
            merged[2 * i] = a[i];
            merged[2 * i + 1] = b[i];
            magnitudes[2 * i] = std::abs(a[i]);
            magnitudes[2 * i + 1] = std::abs(b[i]);
        }

        // Sort by magnitude - LARGEST FIRST for decreasing order
        for (size_t i = 0; i < 2 * N - 1; ++i) {
            for (size_t j = 0; j < 2 * N - 1 - i; ++j) {
                if (magnitudes[j] < magnitudes[j + 1]) {  // Changed: < instead of >
                    std::swap(merged[j], merged[j + 1]);
                    std::swap(magnitudes[j], magnitudes[j + 1]);
                }
            }
        }

        // Accumulate from smallest to largest (reverse order of sorted array)
        // Volatiles are handled inside two_sum, so locals don't need to be volatile
        floatcascade<2 * N> result;
        double sum = 0.0;
        std::vector<double> corrections;

        // Process from end (smallest) to beginning (largest)
        for (int i = 2 * N - 1; i >= 0; --i) {  // Changed: reverse iteration
            double new_sum, error;
            two_sum(sum, merged[static_cast<size_t>(i)], new_sum, error);

            if (error != 0.0) {
                corrections.push_back(error);
            }
            sum = new_sum;
        }

        // Store most significant component first
        result[0] = sum;

        // Store corrections in decreasing order of significance
        for (size_t i = 0; i < std::min(corrections.size(), size_t(2 * N - 1)); ++i) {
            result[i + 1] = corrections[corrections.size() - 1 - i];  // Reverse order
        }

        return result;
    }

    // Compress cascade to remove unnecessary precision
    template<size_t N>
    floatcascade<N> compress(const floatcascade<N>& e) {
        // Simple compression - could be much more sophisticated
        floatcascade<N> result = e;

        // Remove tiny components that don't contribute significantly
        double threshold = std::abs(result.to_double()) * 1e-16;
        for (size_t i = 0; i < N; ++i) {
            if (std::abs(result[i]) < threshold) {
                result[i] = 0.0;
            }
        }

        return result;
    }

    // Priest's TWO-PROD: computes a * b = x + y exactly
    // Runtime path uses std::fma (hardware FMA on supported targets).
    // Constexpr branch falls back to a split-based product (FMA-free) since
    // std::fma is not constexpr in C++20.  sw::universal::dekker_residual is constexpr
    // (from error_free_ops.hpp): it splits a and b into exact a_hi/a_lo/b_hi/b_lo halves
    // and recovers the rounding error via
    //   y = ((a_hi*b_hi - p) + a_hi*b_lo + a_lo*b_hi) + a_lo*b_lo,
    // scaling the operands first where a split or a partial product would overflow (#1881).
    //
    // That same split-based path is taken at RUNTIME on a build whose fma is not
    // correctly rounded. y == fma(a, b, -x) is an error-free transformation only if fma
    // rounds once; mingw-w64's software fma does not, and gets 7.9% of random products'
    // roundoffs wrong, which silently costs the cascade its exactness (#1578).
    constexpr inline void two_prod(double a, double b, double& x, double& y) {
        if (std::is_constant_evaluated() || UNIVERSAL_TRUSTED_FMA == 0) {
            double p = a * b;
            x = p;
            if (sw::universal::is_finite_cx(p)) {
                y = sw::universal::dekker_residual(a, b, p);
            }
            else {
                y = 0.0;
            }
        }
        else {
            volatile double vx = a * b;
            x = vx;
            // Use FMA if available for exact error
            volatile double vy = std::fma(a, b, -vx);
            y = vy;
        }
    }

    // THREE-SUM: sum three doubles, accumulate errors
    // Volatiles are handled inside two_sum, so temporaries don't need to be volatile
    constexpr inline void three_sum(double& a, double& b, double& c) {
        double t1{}, t2{}, t3{};
        two_sum(a, b, t1, t2);
        two_sum(t1, c, a, t3);
        two_sum(t2, t3, b, c);
    }

    // THREE-SUM2: variant that doesn't reorder inputs
    // Volatiles are handled inside two_sum, so temporaries don't need to be volatile
    constexpr inline void three_sum2(double a, double b, double c, double& x, double& y, double& z) {
        double t1{}, t2{}, t3{};
        two_sum(a, b, t1, t2);
        two_sum(t1, c, x, t3);
        two_sum(t2, t3, y, z);
    }

    // Non-finite operands have to be taken out before the error-free transformations
    // run.  two_prod(inf, x) computes fma(inf, x, -inf), which is NaN, and every sum
    // downstream smears that NaN across the expansion: the old sort-based multiply
    // turned inf * 3 into a NaN, and a faithful transliteration of qd_mul returns the
    // right leading value with -nan trailing components (classic qd does this to this
    // day).  IEEE already defines the answer, and the trailing components of an
    // infinity or a NaN carry no information, so they are cleared.
    constexpr inline bool is_finite_product(double a, double b) {
        double p = a * b;
        if (std::is_constant_evaluated()) return sw::universal::is_finite_cx(p);
        return std::isfinite(p);
    }

    template<size_t M>
    constexpr inline floatcascade<M> nonfinite_product(double a, double b) {
        floatcascade<M> result;
        result[0] = a * b;
        for (size_t i = 1; i < M; ++i) result[i] = 0.0;
        return result;
    }

    // Renormalize N components to maintain non-overlapping property
    // Improved two-phase algorithm based on Hida-Li-Bailey QD library
    // Volatiles are handled inside quick_two_sum, so locals don't need to be volatile
    //
    // Phase 1: Compression - bottom-up accumulation using quick_two_sum
    // Phase 2: Conditional refinement - carry propagation with zero detection
    //
    // This ensures the non-overlapping property: |component[i+1]| <= ulp(component[i])/2
    // Fixes precision loss in iterative algorithms (e.g., pow() improved from 77-92 bits to 200+ bits)

    // Generic version for arbitrary N
    template<size_t N>
    floatcascade<N> renormalize(const floatcascade<N>& e) {
        floatcascade<N> result = e;
        if (std::isinf(result[0])) return result;

        // Phase 1: Compression
        std::array<double, N> s;
        volatile double sum = result[N-1];
        for (int i = static_cast<int>(N) - 2; i >= 0; --i) {
            sum = quick_two_sum(result[i], sum, s[i+1]);
        }
        s[0] = sum;

        // Phase 2: Simple linear propagation for arbitrary N
        for (size_t i = 0; i < N-1; ++i) {
            result[i] = quick_two_sum(s[i], s[i+1], result[i+1]);
        }
        result[N-1] = s[N-1];

        return result;
    }

    // Specialization for N=2 (double-double)
    // Replaces std::isinf with sw::universal::is_inf_cx (constexpr in C++20).
    template<>
    constexpr inline floatcascade<2> renormalize<2>(const floatcascade<2>& e) {
        floatcascade<2> result = e;
        if (sw::universal::is_inf_cx(result[0])) return result;

        result[0] = quick_two_sum(result[0], result[1], result[1]);
        return result;
    }

    // Specialization for N=3 (triple-double)
    // Replaces std::isinf with sw::universal::is_inf_cx (constexpr in C++20).
    template<>
    constexpr inline floatcascade<3> renormalize<3>(const floatcascade<3>& e) {
        floatcascade<3> result = e;
        if (sw::universal::is_inf_cx(result[0])) return result;

        double s0, s1, s2 = 0.0;

        // Phase 1: Compression
        s0 = quick_two_sum(result[1], result[2], result[2]);
        result[0] = quick_two_sum(result[0], s0, result[1]);

        // Phase 2: Conditional refinement
        s0 = result[0];
        s1 = result[1];

        if (s1 != 0.0) {
            s1 = quick_two_sum(s1, result[2], s2);
        } else {
            s0 = quick_two_sum(s0, result[2], s1);
        }

        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        return result;
    }

    // Specialization for N=4 (quad-double) - matches QD library exactly
    // Replaces std::isinf with sw::universal::is_inf_cx (constexpr in C++20).
    template<>
    constexpr inline floatcascade<4> renormalize<4>(const floatcascade<4>& e) {
        floatcascade<4> result = e;
        if (sw::universal::is_inf_cx(result[0])) return result;

        double s0, s1, s2 = 0.0, s3 = 0.0;

        // Phase 1: Compression
        s0 = quick_two_sum(result[2], result[3], result[3]);
        s0 = quick_two_sum(result[1], s0, result[2]);
        result[0] = quick_two_sum(result[0], s0, result[1]);

        // Phase 2: Conditional refinement (matches QD library algorithm exactly)
        s0 = result[0];
        s1 = result[1];

        if (s1 != 0.0) {
            s1 = quick_two_sum(s1, result[2], s2);
            if (s2 != 0.0)
                s2 = quick_two_sum(s2, result[3], s3);
            else
                s1 = quick_two_sum(s1, result[3], s2);
        } else {
            s0 = quick_two_sum(s0, result[2], s1);
            if (s1 != 0.0)
                s1 = quick_two_sum(s1, result[3], s2);
            else
                s0 = quick_two_sum(s0, result[3], s1);
        }

        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        result[3] = s3;
        return result;
    }

    /*
     * EXPANSION COMPRESSION FUNCTIONS
     * ================================
     *
     * Why Naive Compression Fails
     * ---------------------------
     * When adding two N-component cascades, add_cascades() produces a 2N-component expansion
     * that must be compressed back to N components. The naive approach:
     *
     *   compressed[last] = result[N-1] + result[N] + result[N+1] + ... + result[2N-1]
     *
     * is FUNDAMENTALLY BROKEN because it uses floating-point addition without capturing
     * rounding errors. Each '+' operation loses precision in the tail bits.
     *
     * Testing Insights
     * ----------------
     * The bug manifests most severely in the identity test: (a+b)-a = b
     *
     * For qd_cascade (8->4 compression):
     *   - Naive sum: result[3] + result[4] + result[5] + result[6] + result[7]
     *   - Loses cumulative rounding errors across 4 additions
     *   - Test FAILED: recovered b had wrong sign and magnitude in component[3]
     *   - Error: -1.5e-51 instead of 5e-52 (212-bit precision destroyed)
     *
     * For td_cascade (6->3 compression):
     *   - Naive sum: result[2] + result[3] + result[4] + result[5]
     *   - Loses cumulative rounding errors across 3 additions
     *   - Test PASSES but only because renormalize() afterward salvages precision
     *   - Still incorrect in principle - relies on post-processing to fix errors
     *
     * For dd_cascade (4->2 compression):
     *   - Naive sum: result[1] + result[2] + result[3]
     *   - Loses cumulative rounding errors across 2 additions
     *   - Test PASSES but same caveat as td_cascade
     *
     * The Proven Solution: Error-Free Compression
     * --------------------------------------------
     * Based on Hida, Li, Bailey "Library for Double-Double and Quad-Double Arithmetic"
     *
     * Two-phase algorithm:
     * 1. Bottom-up accumulation: Use fast_two_sum to capture all rounding errors
     * 2. Conditional extraction: Dynamically extract non-overlapping components
     *
     * Key insight: fast_two_sum(a, b, sum, error) guarantees a + b = sum + error EXACTLY
     * By chaining these operations and carefully managing where errors flow, we maintain
     * the non-overlapping property required for multi-component arithmetic.
     *
     * Why conditional extraction? Components may cancel to zero during accumulation.
     * The algorithm dynamically shifts remaining precision into available slots, ensuring
     * we extract the N most significant non-overlapping components.
     */

    // Compress 4-component cascade to 2 components following proven QD algorithm
    // Used by dd_cascade for (2+2)->2 compression after addition/subtraction
    constexpr inline floatcascade<2> compress_4to2(const floatcascade<4>& e) {
        double r0 = e[0];
        double r1 = e[1];
        double r2 = e[2];
        double r3 = e[3];

        double s0{}, s1{}, s2{};

        // Phase 1: Bottom-up accumulation using fast_two_sum
        fast_two_sum(r2, r3, s0, r3);  // s0 = r2+r3, error->r3
        fast_two_sum(r1, s0, s0, r2);  // s0 = r1+s0, error->r2
        fast_two_sum(r0, s0, r0, r1);  // r0 = r0+s0, error->r1

        // Phase 2: Extract 2 non-overlapping components with conditional logic
        fast_two_sum(r0, r1, s0, s1);
        if (s1 != 0.0) {
            fast_two_sum(s1, r2, s1, s2);
            if (s2 != 0.0)
                s2 += r3;  // Final residual absorbed
            else
                s1 += r3;
        } else {
            fast_two_sum(s0, r2, s0, s1);
            if (s1 != 0.0)
                s1 += r3;
            else
                s0 += r3;
        }

        floatcascade<2> result;
        result[0] = s0;
        result[1] = s1;
        return result;
    }

    // Compress 6-component cascade to 3 components following proven QD algorithm
    // Used by td_cascade for (3+3)->3 compression after addition/subtraction
    constexpr inline floatcascade<3> compress_6to3(const floatcascade<6>& e) {
        double r0 = e[0];
        double r1 = e[1];
        double r2 = e[2];
        double r3 = e[3];
        double r4 = e[4];
        double r5 = e[5];

        double s0{}, s1{}, s2 = 0.0, s3{};

        // Phase 1: Bottom-up accumulation using fast_two_sum
        fast_two_sum(r4, r5, s0, r5);  // s0 = r4+r5, error->r5
        fast_two_sum(r3, s0, s0, r4);  // s0 = r3+s0, error->r4
        fast_two_sum(r2, s0, s0, r3);  // s0 = r2+s0, error->r3
        fast_two_sum(r1, s0, s0, r2);  // s0 = r1+s0, error->r2
        fast_two_sum(r0, s0, r0, r1);  // r0 = r0+s0, error->r1

        // Phase 2: Extract 3 non-overlapping components with conditional logic
        fast_two_sum(r0, r1, s0, s1);
        if (s1 != 0.0) {
            fast_two_sum(s1, r2, s1, s2);
            if (s2 != 0.0) {
                fast_two_sum(s2, r3, s2, s3);
                if (s3 != 0.0)
                    s3 += r4 + r5;  // Final residual absorbed
                else
                    s2 += r4 + r5;
            } else {
                fast_two_sum(s1, r3, s1, s2);
                if (s2 != 0.0)
                    s2 += r4 + r5;
                else
                    s1 += r4 + r5;
            }
        } else {
            fast_two_sum(s0, r2, s0, s1);
            if (s1 != 0.0) {
                fast_two_sum(s1, r3, s1, s2);
                if (s2 != 0.0)
                    s2 += r4 + r5;
                else
                    s1 += r4 + r5;
            } else {
                fast_two_sum(s0, r3, s0, s1);
                if (s1 != 0.0)
                    s1 += r4 + r5;
                else
                    s0 += r4 + r5;
            }
        }

        floatcascade<3> result;
        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        return result;
    }

    // Compress 8-component cascade to 4 components following proven QD algorithm
    // Used by qd_cascade for (4+4)->4 compression after addition/subtraction
    // This implements the same algorithm as sw::universal::renorm(a0,a1,a2,a3,a4,...,a7)
    // Based on: Hida, Li, Bailey "Library for Double-Double and Quad-Double Arithmetic"
    constexpr inline floatcascade<4> compress_8to4(const floatcascade<8>& e) {
        // Note: Volatiles are used inside two_sum/fast_two_sum, so we don't need them here
        double r0 = e[0];
        double r1 = e[1];
        double r2 = e[2];
        double r3 = e[3];
        double r4 = e[4];
        double r5 = e[5];
        double r6 = e[6];
        double r7 = e[7];

        double s0{}, s1{}, s2 = 0.0, s3 = 0.0, s4{};

        // Phase 1: Bottom-up accumulation using fast_two_sum
        // Following proven QD algorithm: accumulate from least to most significant
        // Pattern: s0 = sum(a[i], s0), error goes back to a[i]
        fast_two_sum(r6, r7, s0, r7);  // s0 = r6+r7, error->r7
        fast_two_sum(r5, s0, s0, r6);  // s0 = r5+s0, error->r6
        fast_two_sum(r4, s0, s0, r5);  // s0 = r4+s0, error->r5
        fast_two_sum(r3, s0, s0, r4);  // s0 = r3+s0, error->r4
        fast_two_sum(r2, s0, s0, r3);  // s0 = r2+s0, error->r3
        fast_two_sum(r1, s0, s0, r2);  // s0 = r1+s0, error->r2
        fast_two_sum(r0, s0, r0, r1);  // r0 = r0+s0, error->r1

        // Now we have redistributed: r0 (most sig), r1, r2, r3, r4, r5, r6

        // Phase 2: Extract 4 non-overlapping components with conditional logic
        // This is the proven algorithm from QD library
        s0 = r0;
        s1 = r1;

        fast_two_sum(r0, r1, s0, s1);
        if (s1 != 0.0) {
            fast_two_sum(s1, r2, s1, s2);
            if (s2 != 0.0) {
                fast_two_sum(s2, r3, s2, s3);
                if (s3 != 0.0) {
                    fast_two_sum(s3, r4, s3, s4);
                    if (s4 != 0.0)
                        s4 += r5 + r6;  // Final residual absorbed (unavoidable precision loss)
                    else
                        s3 += r5 + r6;
                } else {
                    fast_two_sum(s2, r4, s2, s3);
                    if (s3 != 0.0)
                        s3 += r5 + r6;
                    else
                        s2 += r5 + r6;
                }
            } else {
                fast_two_sum(s1, r3, s1, s2);
                if (s2 != 0.0) {
                    fast_two_sum(s2, r4, s2, s3);
                    if (s3 != 0.0)
                        s3 += r5 + r6;
                    else
                        s2 += r5 + r6;
                } else {
                    fast_two_sum(s1, r4, s1, s2);
                    if (s2 != 0.0)
                        s2 += r5 + r6;
                    else
                        s1 += r5 + r6;
                }
            }
        } else {
            fast_two_sum(s0, r2, s0, s1);
            if (s1 != 0.0) {
                fast_two_sum(s1, r3, s1, s2);
                if (s2 != 0.0) {
                    fast_two_sum(s2, r4, s2, s3);
                    if (s3 != 0.0)
                        s3 += r5 + r6;
                    else
                        s2 += r5 + r6;
                } else {
                    fast_two_sum(s1, r4, s1, s2);
                    if (s2 != 0.0)
                        s2 += r5 + r6;
                    else
                        s1 += r5 + r6;
                }
            } else {
                fast_two_sum(s0, r3, s0, s1);
                if (s1 != 0.0) {
                    fast_two_sum(s1, r4, s1, s2);
                    if (s2 != 0.0)
                        s2 += r5 + r6;
                    else
                        s1 += r5 + r6;
                } else {
                    fast_two_sum(s0, r4, s0, s1);
                    if (s1 != 0.0)
                        s1 += r5 + r6;
                    else
                        s0 += r5 + r6;
                }
            }
        }

        floatcascade<4> result;
        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        result[3] = s3;

        return result;
    }

    // Multiply two N-component cascades using diagonal partitioning.
    //
    // PRECISION NOTE (2026-03-16): This generic multiply computes all N*N
    // partial products, sorts them by magnitude, and accumulates with
    // error-free transformations. For N=4 this is 16 products plus their
    // 16 error terms, which introduces more intermediate rounding than the
    // hand-tuned qd::operator*= (which uses only 10 products with explicit
    // accumulation chains). In algorithms that chain many multiplications
    // (e.g., the 16 squarings in exp()), this causes floatcascade<4> to
    // lose ~10 decimal digits compared to qd. The sqr() specialization
    // below partially addresses this for squaring, but a full fix would
    // require a specialized operator*= for floatcascade<4> mirroring qd's
    // accurate_multiplication() algorithm (qd_impl.hpp lines 619-675).
    template<size_t N>
    floatcascade<N> multiply_cascades(const floatcascade<N>& a, const floatcascade<N>& b) {
        // Widths 2, 3 and 4 never reach this template - they have non-template
        // overloads below, which is where the corrected algorithms live. Anything
        // else lands here, and this code is the superseded formulation: the
        // uncompressed expansion universal#1317 fixed, and the sorted
        // accumulation universal#1322 and #1324 replaced. Rather than hand a new
        // width silently wrong arithmetic, refuse to compile it.
        //
        // Supporting another width is real work, not a generic fallback: the
        // multiplication schedule is derived from the eps^(i+j) ordering of the
        // partial products for that specific N, the division needs N+1 quotient
        // digits closed by an N+1-term renormalization, and whether the addition
        // needs compression has to be measured (N=2 and N=3 do not, N=4 does).
        static_assert(N == 2 || N == 3 || N == 4,
            "floatcascade arithmetic is derived per width; only 2, 3 and 4 components are "
            "implemented. See docs/assessments/multi-component-cascade-vs-direct.md before "
            "adding another.");

        // Generate N*N products (partial products matrix)
        std::array<double, N * N> products;
        std::array<double, N * N> errors;

        // Compute all products with their errors using two_prod
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                two_prod(a[i], b[j], products[i * N + j], errors[i * N + j]);
            }
        }

        // Diagonal partitioning: diagonal k contains all products[i*N+j] where i+j == k
        // Diagonals represent significance levels: smaller k = more significant
        // We have 2*N-1 diagonals total (k = 0 to 2*N-2)

        // Accumulate each diagonal separately using stable two_sum chains
        // Each diagonal produces a sum and carries errors to the next diagonal
        std::array<double, 2 * N - 1> diagonal_sums;
        std::array<double, 2 * N - 1> diagonal_errors;

        // Initialize all to zero
        for (size_t k = 0; k < 2 * N - 1; ++k) {
            diagonal_sums[k] = 0.0;
            diagonal_errors[k] = 0.0;
        }

        // Process each diagonal: accumulate products and errors from previous diagonal
        for (size_t diag = 0; diag < 2 * N - 1; ++diag) {
            // Collect all terms for this diagonal
            std::vector<double> terms;

            // Add products where i+j == diag
            for (size_t i = 0; i <= diag && i < N; ++i) {
                size_t j = diag - i;
                if (j < N) {
                    terms.push_back(products[i * N + j]);
                }
            }

            // Add errors from previous diagonal (errors[i*N+j] where i+j == diag-1)
            if (diag > 0) {
                for (size_t i = 0; i <= diag - 1 && i < N; ++i) {
                    size_t j = diag - 1 - i;
                    if (j < N) {
                        terms.push_back(errors[i * N + j]);
                    }
                }
            }

            // Accumulate all terms using stable two_sum chain
            if (!terms.empty()) {
                double sum = terms[0];
                double accumulated_error = 0.0;

                for (size_t t = 1; t < terms.size(); ++t) {
                    double new_sum, err;
                    two_sum(sum, terms[t], new_sum, err);
                    sum = new_sum;
                    // Accumulate errors for propagation to next diagonal
                    double err_sum, err_err;
                    two_sum(accumulated_error, err, err_sum, err_err);
                    accumulated_error = err_sum;
                    // Higher-order errors go to next diagonal
                    if (diag + 1 < 2 * N - 1) {
                        diagonal_errors[diag + 1] += err_err;
                    }
                }

                diagonal_sums[diag] = sum;
                diagonal_errors[diag] = accumulated_error;
            }
        }

        // Extract top N components by merging diagonals from most to least significant
        // Build complete expansion including both diagonal sums and errors
        std::vector<double> expansion;
        expansion.reserve(2 * (2 * N - 1));

        for (size_t k = 0; k < 2 * N - 1; ++k) {
            if (std::abs(diagonal_sums[k]) > 0.0) {
                expansion.push_back(diagonal_sums[k]);
            }
            if (std::abs(diagonal_errors[k]) > 0.0) {
                expansion.push_back(diagonal_errors[k]);
            }
        }

        // Sort by decreasing absolute magnitude to get most significant terms first
        std::sort(expansion.begin(), expansion.end(),
                  [](double a, double b) { return std::abs(a) > std::abs(b); });

        // Now accumulate into result using proper two_sum chains to maintain precision
        floatcascade<N> result;

        // Initialize all components to zero explicitly
        for (size_t i = 0; i < N; ++i) {
            result[i] = 0.0;
        }

        // Accumulate expansion terms into result components
        if (!expansion.empty()) {
            result[0] = expansion[0];  // Most significant term

            // Accumulate remaining terms using two_sum cascade
            for (size_t i = 1; i < expansion.size(); ++i) {
                double carry = expansion[i];

                // Try to add carry into result components, propagating errors down
                for (size_t j = 0; j < N && std::abs(carry) > 0.0; ++j) {
                    double sum, err;
                    two_sum(result[j], carry, sum, err);
                    result[j] = sum;
                    carry = err;  // Error propagates to next component
                }

                // CRITICAL: If carry is still non-zero after exhausting all N components,
                // fold it into the least significant component to avoid silent data loss
                if (std::abs(carry) > 0.0) {
                    double sum, err;
                    two_sum(result[N-1], carry, sum, err);
                    result[N-1] = sum;
                    // Remaining err is truly sub-ULP for N components and can be safely discarded
                    // (it represents precision beyond what N floats can represent)
                }
            }
        }

        // Renormalize to maintain non-overlapping property
        return renormalize(result);
    }

    // Shewchuk's COMPRESS (Robust Adaptive Floating-Point Geometric Predicates,
    // Figure 22), adapted to the descending-significance convention used here.
    //
    // Why this is needed: accumulating a magnitude-sorted merge with a single
    // running sum and collecting the two_sum errors produces an expansion whose
    // *value* is exact but whose *components overlap* - consecutive errors can be
    // within a factor of two of each other.  Every downstream renormalization
    // (compress_4to2, compress_6to3, compress_8to4, renormalize) is built on
    // fast_two_sum chains that assume a non-overlapping input, and silently drops
    // the tail when that assumption is violated: for quad-double addition that
    // cost the entire fourth component on ~12% of ordinary operands, a relative
    // error of 2^-160 where the format carries 2^-212 (universal#1317).
    //
    // Compression is value-preserving.  Pass 1 sweeps down from the most
    // significant component, carrying each rounding remainder into the next slot;
    // pass 2 sweeps back up so the leading components come out correctly rounded.
    // The result is non-overlapping and represents exactly the same number.
    template<size_t M>
    constexpr inline floatcascade<M> compress_expansion(const floatcascade<M>& e) {
        double g[M]{};
        for (size_t i = 0; i < M; ++i) g[i] = e[i];

        // Pass 1: most significant downwards.  The input is magnitude sorted, so
        // |Q| >= |g[i]| holds and fast_two_sum's precondition is satisfied.
        double Q = g[0];
        size_t bottom = 0;
        for (size_t i = 1; i < M; ++i) {
            double s{}, q{};
            fast_two_sum(Q, g[i], s, q);
            if (q != 0.0) {
                g[bottom++] = s;
                Q = q;
            }
            else {
                Q = s;
            }
        }
        g[bottom] = Q;

        // Pass 2: least significant upwards, emitting each remainder as the next
        // less significant output component.
        double h[M]{};
        size_t idx = M;
        for (size_t i = bottom; i-- > 0; ) {
            double s{}, q{};
            fast_two_sum(g[i], Q, s, q);
            Q = s;
            if (q != 0.0 && idx > 0) h[--idx] = q;
        }
        if (idx > 0) h[--idx] = Q;

        // Shift the populated tail down so component 0 is the most significant.
        floatcascade<M> result;
        size_t k = 0;
        for (size_t i = idx; i < M; ++i) result[k++] = h[i];
        for (; k < M; ++k) result[k] = 0.0;
        return result;
    }

    // ---------------------------------------------------------------------
    // Constexpr-friendly overloads for floatcascade<2> (used by dd_cascade)
    // ---------------------------------------------------------------------
    //
    // The generic add_cascades<N> and multiply_cascades<N> templates use
    // std::sort and std::vector, neither of which is constexpr in C++20
    // (std::sort becomes constexpr in C++26).  These non-template overloads
    // pick up before the templates via overload resolution when called with
    // floatcascade<2> arguments, providing a constexpr path for dd_cascade.
    //
    // The algorithms mirror the proven qd_add / qd_mul implementations used
    // by classic dd (see error_free_ops.hpp); they produce a normalized
    // double-double result without going through the generic merge-sort-
    // accumulate-and-renormalize chain.

    // Add two floatcascade<2> -> floatcascade<4>.  Performs a magnitude-sorted
    // merge of the four limbs, then accumulates smallest-to-largest with
    // two_sum.  Bubble sort over 4 elements (3 passes) is constexpr-clean
    // once std::abs is replaced by a ternary.
    constexpr inline floatcascade<4> add_cascades(const floatcascade<2>& a, const floatcascade<2>& b) {
        // Merge components.
        double m0 = a[0];
        double m1 = b[0];
        double m2 = a[1];
        double m3 = b[1];

        // Constexpr-safe absolute-value (std::abs(double) is not constexpr in C++20).
        auto absv = [](double x) constexpr -> double { return x < 0.0 ? -x : x; };

        // Bubble sort 4 elements by descending magnitude (3 passes).
        if (absv(m0) < absv(m1)) { double t = m0; m0 = m1; m1 = t; }
        if (absv(m1) < absv(m2)) { double t = m1; m1 = m2; m2 = t; }
        if (absv(m2) < absv(m3)) { double t = m2; m2 = m3; m3 = t; }
        if (absv(m0) < absv(m1)) { double t = m0; m0 = m1; m1 = t; }
        if (absv(m1) < absv(m2)) { double t = m1; m1 = m2; m2 = t; }
        if (absv(m0) < absv(m1)) { double t = m0; m0 = m1; m1 = t; }

        // Accumulate from smallest (m3) to largest (m0) with two_sum.
        double sum = 0.0;
        double corrections[3] = { 0.0, 0.0, 0.0 };
        int nc = 0;

        double new_sum = 0.0, error = 0.0;
        two_sum(sum, m3, new_sum, error);
        if (error != 0.0 && nc < 3) corrections[nc++] = error;
        sum = new_sum;

        two_sum(sum, m2, new_sum, error);
        if (error != 0.0 && nc < 3) corrections[nc++] = error;
        sum = new_sum;

        two_sum(sum, m1, new_sum, error);
        if (error != 0.0 && nc < 3) corrections[nc++] = error;
        sum = new_sum;

        two_sum(sum, m0, new_sum, error);
        if (error != 0.0 && nc < 3) corrections[nc++] = error;
        sum = new_sum;

        floatcascade<4> result;
        result[0] = sum;
        // Store corrections in decreasing order of significance: latest captured
        // (from largest input) is the most significant correction.
        for (int i = 0; i < nc; ++i) {
            result[i + 1] = corrections[nc - 1 - i];
        }
        // result[nc+1..3] already zero (default-constructed).

        // NOTE: unlike the <3> and <4> overloads below, this one deliberately
        // does not call compress_expansion().  Four merged terms compressed into
        // two components leave enough slack that the overlap never reaches the
        // components that survive: over 400 random full-precision double-double
        // additions, compressed and uncompressed results are bit-identical to
        // each other and to classic dd.  Compressing anyway would double the
        // cost of dd_cascade addition for no accuracy gain.
        return result;
    }

    // Multiply two floatcascade<2> -> floatcascade<2>.  Mirrors classic dd's
    // operator*= (see error_free_ops.hpp / dd_impl.hpp): 4 products + 3
    // residuals, three_sum to fold them, take top 2 components.
    constexpr inline floatcascade<2> multiply_cascades(const floatcascade<2>& a, const floatcascade<2>& b) {
        double p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0, p5 = 0.0, p6 = 0.0;
        two_prod(a[0], b[0], p0, p1);

        bool p0_finite;
        if (std::is_constant_evaluated()) {
            p0_finite = sw::universal::is_finite_cx(p0);
        }
        else {
            p0_finite = std::isfinite(p0);
        }

        if (p0_finite) {
            two_prod(a[0], b[1], p2, p4);
            two_prod(a[1], b[0], p3, p5);
            p6 = a[1] * b[1];
            three_sum(p1, p2, p3);
            p2 += p4 + p5 + p6;
            three_sum(p0, p1, p2);
        }
        else {
            p1 = 0.0;
        }

        floatcascade<2> result;
        result[0] = p0;
        result[1] = p1;
        return result;
    }

    // ---------------------------------------------------------------------
    // Constexpr-friendly overloads for floatcascade<3> (used by td_cascade)
    // ---------------------------------------------------------------------
    //
    // Same rationale as the floatcascade<2> overloads above: the generic
    // templates use std::sort and std::vector and aren't constexpr in C++20.

    // Add two floatcascade<3> -> floatcascade<6>.  Magnitude-sorted merge
    // of the six limbs, then accumulates smallest-to-largest with two_sum.
    // Bubble sort over 6 elements (5 passes) using ternary abs.
    constexpr inline floatcascade<6> add_cascades(const floatcascade<3>& a, const floatcascade<3>& b) {
        double m[6] = { a[0], a[1], a[2], b[0], b[1], b[2] };

        auto absv = [](double x) constexpr -> double { return x < 0.0 ? -x : x; };

        // Bubble sort 6 elements by descending magnitude (5 passes).
        for (int pass = 0; pass < 5; ++pass) {
            for (int j = 0; j < 5 - pass; ++j) {
                if (absv(m[j]) < absv(m[j + 1])) {
                    double t = m[j]; m[j] = m[j + 1]; m[j + 1] = t;
                }
            }
        }

        // Accumulate from smallest (m[5]) to largest (m[0]) with two_sum.
        double sum = 0.0;
        double corrections[5] = { 0.0, 0.0, 0.0, 0.0, 0.0 };
        int nc = 0;

        double new_sum = 0.0, error = 0.0;
        for (int i = 5; i >= 0; --i) {
            two_sum(sum, m[i], new_sum, error);
            if (error != 0.0 && nc < 5) corrections[nc++] = error;
            sum = new_sum;
        }

        floatcascade<6> result;
        result[0] = sum;
        // Store corrections in decreasing order of significance.
        for (int i = 0; i < nc; ++i) {
            result[i + 1] = corrections[nc - 1 - i];
        }
        // result[nc+1..5] already zero (default-constructed).

        // NOTE: like the <2> overload above, and unlike <4> below, this one does
        // not need compress_expansion().  Six merged terms compressed into three
        // components leave enough slack that the overlap stays below the third
        // component's ulp: measured over 5000 random full-precision triple-double
        // additions, the worst error is 0.46 ulp of the 159-bit format either way.
        return result;
    }

    // Multiply two floatcascade<3> -> floatcascade<3>.  Adapted from the
    // Four-term renormalization into three components: the N=3 companion to
    // renorm5, same two-phase shape (bottom-up accumulation, then extraction
    // that shifts precision down whenever a component cancels to zero).
    constexpr inline void renorm4(double& a0, double& a1, double& a2, double& a3) {
        if (std::is_constant_evaluated()) {
            if (sw::universal::is_inf_cx(a0)) return;
        }
        else {
            if (std::isinf(a0)) return;
        }

        double s0{}, s1{}, s2{ 0.0 };

        fast_two_sum(a2, a3, s0, a3);
        fast_two_sum(a1, s0, s0, a2);
        fast_two_sum(a0, s0, a0, a1);

        fast_two_sum(a0, a1, s0, s1);
        if (s1 != 0.0) {
            fast_two_sum(s1, a2, s1, s2);
            if (s2 != 0.0) s2 += a3;
            else           fast_two_sum(s1, a3, s1, s2);
        }
        else {
            fast_two_sum(s0, a2, s0, s1);
            if (s1 != 0.0) fast_two_sum(s1, a3, s1, s2);
            else           fast_two_sum(s0, a3, s0, s1);
        }

        a0 = s0;
        a1 = s1;
        a2 = s2;
    }

    // Multiply a floatcascade<3> by a single double: the N=3 form of
    // multiply_cascade_by_double, and the shape division's initial quotient
    // estimate produces.
    constexpr inline floatcascade<3> multiply_cascade_by_double(const floatcascade<3>& a, double b) {
        if (!is_finite_product(a[0], b)) return nonfinite_product<3>(a[0], b);

        auto tsum = [](double x, double y, double& err) constexpr -> double {
            double s{}, e{};
            two_sum(x, y, s, e);
            err = e;
            return s;
        };
        auto tprod = [](double x, double y, double& err) constexpr -> double {
            double p{}, e{};
            two_prod(x, y, p, e);
            err = e;
            return p;
        };

        double q0{}, q1{};
        double p0 = tprod(a[0], b, q0);
        double p1 = tprod(a[1], b, q1);

        double s0 = p0;
        double s2{};
        double s1 = tsum(q0, p1, s2);

        // order eps^2: the carry out of the eps^1 sum, the error of a[1]*b, and
        // the last product.  That product needs its error term: the bits a plain
        // multiply drops land at the third component's ulp, the same defect the
        // 4-component form carried against the full schedule.
        double q2{};
        double p2 = tprod(a[2], b, q2);
        three_sum(s2, q1, p2);
        double s3 = q1 + p2 + q2;

        renorm4(s0, s1, s2, s3);

        floatcascade<3> result;
        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        return result;
    }

    // Multiply two floatcascade<3> -> floatcascade<3>.
    //
    // The same schedule as the floatcascade<4> multiply one order shorter (see
    // universal#1322 for the reasoning): a[i]*b[j] contributes at order
    // eps^(i+j), so the products come out in decreasing significance by
    // construction and no sorting is needed.  Terms at eps^3 and below cannot
    // move a 3-component result by more than a rounding of its last component,
    // so they are summed in plain arithmetic.
    //
    // The previous implementation sorted an 18-term expansion and folded it with
    // a carry loop that dropped each sub-ulp error term, which cost accuracy the
    // format was paying for: 5.5 ulps worst case over 400 random full-width
    // operand pairs, with a quarter of them past 1 ulp.
    constexpr inline floatcascade<3> multiply_cascades(const floatcascade<3>& a, const floatcascade<3>& b) {
        if (!is_finite_product(a[0], b[0])) return nonfinite_product<3>(a[0], b[0]);

        if (b[1] == 0.0 && b[2] == 0.0) return multiply_cascade_by_double(a, b[0]);
        if (a[1] == 0.0 && a[2] == 0.0) return multiply_cascade_by_double(b, a[0]);

        auto tsum = [](double x, double y, double& err) constexpr -> double {
            double s{}, e{};
            two_sum(x, y, s, e);
            err = e;
            return s;
        };
        auto tprod = [](double x, double y, double& err) constexpr -> double {
            double p{}, e{};
            two_prod(x, y, p, e);
            err = e;
            return p;
        };

        // order eps^0
        double q0{};
        double p0 = tprod(a[0], b[0], q0);

        // order eps^1
        double q1{}, q2{};
        double p1 = tprod(a[0], b[1], q1);
        double p2 = tprod(a[1], b[0], q2);

        // order eps^2
        double q3{}, q4{}, q5{};
        double p3 = tprod(a[0], b[2], q3);
        double p4 = tprod(a[1], b[1], q4);
        double p5 = tprod(a[2], b[0], q5);

        // settle eps^1: p1 becomes the component, p2 and q0 spill into eps^2
        three_sum(p1, p2, q0);

        // settle eps^2: seven terms (p2, q0, q1, q2, p3, p4, p5) reduced with
        // three_sum pairs, then combined
        three_sum(p2, q0, q1);
        three_sum(q2, p3, p4);
        double t0{}, t1{};
        double s2 = tsum(p2, q2, t0);
        s2 = tsum(s2, p5, t1);

        // eps^3 and below
        double s3 = q0 + q1 + p3 + p4 + t0 + t1 + q3 + q4 + q5
                  + a[1] * b[2] + a[2] * b[1] + a[2] * b[2];

        renorm4(p0, p1, s2, s3);

        floatcascade<3> result;
        result[0] = p0;
        result[1] = p1;
        result[2] = s2;
        return result;
    }

    // Add two floatcascade<4> -> floatcascade<8>.  Magnitude-sorted merge
    // of the eight limbs, then accumulates smallest-to-largest with two_sum.
    // Shewchuk's fast_expansion_sum (Geometric Predicates, Fig. 7).
    //
    // Both inputs are non-overlapping expansions already in decreasing magnitude, which is what
    // makes this cheap: merging two sorted sequences is linear, and a single two_sum chain over
    // the merged sequence produces a result that is exact and non-overlapping.
    //
    // What this replaces sorted the eight components with a bubble sort -- 28 comparisons on two
    // sequences that arrive sorted -- then accumulated them smallest-first and emitted the two_sum
    // errors in the order they fell out.
    //
    // The COMPRESS pass below stays, and it is worth being precise about why, because the
    // assessment that motivated this change guessed otherwise. Compression is not repairing
    // sloppiness that a better addition formulation avoids: the 2N -> N step needs a NONADJACENT
    // expansion, not merely a non-overlapping one, and feeding it the raw chain output costs a
    // factor of three on the composite identities (sqrt(x)^2 - x goes from 0.42 to 1.61 ulps).
    // Folding the compression into that step instead of running it here was measured too, and
    // came out both slower and less accurate. The redundant work was the sort, not the pass.
    //
    // The 2N result must stay exact, not merely accurate to N components: the division residual
    // and the digit subtraction in to_decimal_string both depend on it.
    //
    // Results are bit-identical to the formulation this replaces, over 40,000 random full-width
    // additions and subtractions, so this is a speed change and nothing else. Cost of a
    // qd_cascade addition, i7-12700K -O3, benchmark_hp_scalar, sort -> merge:
    //   gcc 13.3   69.6 -> 51.0 nsec/op     clang 18.1  80.1 -> 85.6   (2026-08, universal#1340)
    //   gcc 15.2   70.4 -> 50.8 nsec/op     clang 21.1  77.9 -> 77.7   (2026-11, universal#1342)
    // The clang 18 loss survived every formulation of the merge that was tried -- branchy,
    // branchless, register-resident, and with the operands ordered unconditionally. Clang 21
    // removes it: the two formulations tie, and the qd_cascade kernels move by 3% or less either
    // way. Clang still adds more slowly than gcc here, but the sort is not why: dd_cascade and
    // td_cascade, which still sort, show the same gap (24.3 vs 18.7 and 40.0 vs 36.2 nsec/op).
    // Clang compiles the old sort into mostly branchless packed code (119 packed-double
    // instructions and 53 branches, where gcc emits 189 branches), which is why it held up
    // under clang 18, but that is no longer an advantage over the merge.
    constexpr inline floatcascade<8> add_cascades(const floatcascade<4>& a, const floatcascade<4>& b) {
        // std::abs(double) is not constexpr in C++20; use a ternary helper.
        auto absv = [](double x) constexpr -> double { return x < 0.0 ? -x : x; };

        double a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];
        double b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3];

        // Six comparisons establish the merge's precondition. Operands that fail it are put in
        // order by a five-comparator network -- nothing in the library produces one, but
        // floatcascade exposes mutable component storage and the number types take raw limbs, so
        // a caller can build one, and it should sum correctly rather than silently give zero.
        auto ordered = [&absv](double x0, double x1, double x2, double x3) constexpr -> bool {
            return absv(x0) >= absv(x1) && absv(x1) >= absv(x2) && absv(x2) >= absv(x3);
        };
        auto ce = [&absv](double& p, double& q) constexpr {
            if (absv(p) < absv(q)) { double t = p; p = q; q = t; }
        };
        if (!ordered(a0, a1, a2, a3)) { ce(a0, a1); ce(a2, a3); ce(a0, a2); ce(a1, a3); ce(a1, a2); }
        if (!ordered(b0, b1, b2, b3)) { ce(b0, b1); ce(b2, b3); ce(b0, b2); ce(b1, b3); ce(b1, b2); }

        // Merge into increasing magnitude order, which is the direction the chain runs.
        const double av[4] = { a3, a2, a1, a0 };
        const double bv[4] = { b3, b2, b1, b0 };
        double g[8]{};
        int i = 0, j = 0;
        for (int n = 0; n < 8; ++n) {
            bool takeA = (j >= 4) || (i < 4 && absv(av[i]) < absv(bv[j]));
            g[n] = takeA ? av[i] : bv[j];
            i += takeA ? 1 : 0;
            j += takeA ? 0 : 1;
        }

        // One two_sum chain, smallest to largest. The first step can be a fast_two_sum because
        // the merge guarantees |g[1]| >= |g[0]|.
        double h[8]{};
        double Q{ 0.0 }, q{ 0.0 };
        fast_two_sum(g[1], g[0], Q, h[0]);
        for (int k = 2; k < 8; ++k) {
            two_sum(Q, g[k], Q, q);
            h[k - 1] = q;
        }
        h[7] = Q;

        // Store in decreasing magnitude. Zeros wherever the chain was exact are left in place:
        // compress_expansion eliminates them itself, and filtering them here measured slower
        // under both compilers.
        floatcascade<8> result;
        for (int k = 0; k < 8; ++k) result[k] = h[7 - k];
        return compress_expansion(result);
    }

    // Five-term renormalization (Hida/Li/Bailey QD renorm), written against the
    // hardened fast_two_sum above.  It is the companion to the multiplication
    // below: that accumulation delivers five terms in decreasing magnitude, each
    // within an ulp of the one before, which is the precondition a fast_two_sum
    // chain needs (see compress_expansion for what happens when it is missing).
    constexpr inline void renorm5(double& a0, double& a1, double& a2, double& a3, double& a4) {
        if (std::is_constant_evaluated()) {
            if (sw::universal::is_inf_cx(a0)) return;
        }
        else {
            if (std::isinf(a0)) return;
        }

        double s0{}, s1{}, s2{ 0.0 }, s3{ 0.0 };

        // Phase 1: bottom-up accumulation, carrying each remainder up one place.
        fast_two_sum(a3, a4, s0, a4);
        fast_two_sum(a2, s0, s0, a3);
        fast_two_sum(a1, s0, s0, a2);
        fast_two_sum(a0, s0, a0, a1);

        // Phase 2: extract four non-overlapping components, shifting the
        // remaining precision down whenever a component cancels to zero.
        fast_two_sum(a0, a1, s0, s1);
        if (s1 != 0.0) {
            fast_two_sum(s1, a2, s1, s2);
            if (s2 != 0.0) {
                fast_two_sum(s2, a3, s2, s3);
                if (s3 != 0.0) s3 += a4; else s2 += a4;
            }
            else {
                fast_two_sum(s1, a3, s1, s2);
                if (s2 != 0.0) fast_two_sum(s2, a4, s2, s3);
                else           fast_two_sum(s1, a4, s1, s2);
            }
        }
        else {
            fast_two_sum(s0, a2, s0, s1);
            if (s1 != 0.0) {
                fast_two_sum(s1, a3, s1, s2);
                if (s2 != 0.0) fast_two_sum(s2, a4, s2, s3);
                else           fast_two_sum(s1, a4, s1, s2);
            }
            else {
                fast_two_sum(s0, a3, s0, s1);
                if (s1 != 0.0) fast_two_sum(s1, a4, s1, s2);
                else           fast_two_sum(s0, a4, s0, s1);
            }
        }

        a0 = s0;
        a1 = s1;
        a2 = s2;
        a3 = s3;
    }

    // Multiply a floatcascade<4> by a single double.  Classic qd gets this from a
    // separate operator*=(double); the cascade framework needs it as a named
    // function because the general multiply is reached through one entry point.
    //
    // It is worth having: scaling by a double is common on its own, and it is
    // also the shape division produces internally, where the initial quotient
    // estimate is a one-component cascade. Running that through the full
    // 4x4 schedule wastes ten of the sixteen partial products.
    constexpr inline floatcascade<4> multiply_cascade_by_double(const floatcascade<4>& a, double b) {
        if (!is_finite_product(a[0], b)) return nonfinite_product<4>(a[0], b);

        auto tsum = [](double x, double y, double& err) constexpr -> double {
            double s{}, e{};
            two_sum(x, y, s, e);
            err = e;
            return s;
        };
        auto tprod = [](double x, double y, double& err) constexpr -> double {
            double p{}, e{};
            two_prod(x, y, p, e);
            err = e;
            return p;
        };

        double q0{}, q1{}, q2{};
        double p0 = tprod(a[0], b, q0);
        double p1 = tprod(a[1], b, q1);
        double p2 = tprod(a[2], b, q2);

        double s0 = p0;
        double s2{};
        double s1 = tsum(q0, p1, s2);

        three_sum(s2, q1, p2);

        // Everything left is at eps^3: the two residuals that just spilled out of
        // the eps^2 sum (q1, p2), the error of a[2]*b (q2), and the last partial
        // product a[3]*b.
        //
        // That last product needs its error term.  The schedule qd uses for its
        // own operator*=(double) computes it as a plain multiply, and the bits it
        // drops land exactly at the fourth component's ulp: 0.79 ulps of 2^-212
        // against 0.11 for the full 4x4 schedule, which is why qd routes a * double
        // through the full multiply and reaches 0.11 too.  Taking the error costs
        // one two_prod and closes the gap.
        double q3{};
        double p3 = tprod(a[3], b, q3);
        three_sum(q1, q2, p2);
        double t{};
        double s3 = tsum(q1, p3, t);
        double s4 = q2 + p2 + t + q3;

        renorm5(s0, s1, s2, s3, s4);

        floatcascade<4> result;
        result[0] = s0;
        result[1] = s1;
        result[2] = s2;
        result[3] = s3;
        return result;
    }

    // Multiply two floatcascade<4> -> floatcascade<4>.
    //
    // This is a transliteration of the classic qd_mul (Hida/Li/Bailey accurate
    // multiplication, as implemented by qd::accurate_multiplication), expressed
    // with the volatile-hardened error-free transformations above.
    //
    // The previous implementation computed the same 16 partial products but then
    // bubble sorted the resulting 32-term expansion - up to 496 compare-and-swap
    // steps - and folded it into 4 components with a carry loop that discarded
    // the error term of every sub-ulp carry.  That cost about two decimal digits
    // against qd (1.7e-63 vs 1.6e-65 worst case on full-width operands) and ran
    // 8x slower (universal#1322).
    //
    // The reference algorithm needs no sorting at all: the products are generated
    // in order of decreasing significance by construction, grouped by the total
    // order of their operands (a[i]*b[j] contributes at order eps^(i+j)), and the
    // groups are accumulated with three_sum / two_sum chains that keep every
    // error term.  Terms below eps^4 cannot affect a 4-component result and are
    // summed in plain arithmetic, exactly as the reference does.
    constexpr inline floatcascade<4> multiply_cascades(const floatcascade<4>& a, const floatcascade<4>& b) {
        if (!is_finite_product(a[0], b[0])) return nonfinite_product<4>(a[0], b[0]);

        // A one-component operand is common enough to be worth three comparisons:
        // scaling by a double lands here, and so does every division, whose
        // initial quotient estimate is a single double. The general schedule
        // would spend ten of its sixteen partial products multiplying by zero.
        if (b[1] == 0.0 && b[2] == 0.0 && b[3] == 0.0) return multiply_cascade_by_double(a, b[0]);
        if (a[1] == 0.0 && a[2] == 0.0 && a[3] == 0.0) return multiply_cascade_by_double(b, a[0]);

        // return-style wrappers so the body reads like the published algorithm
        auto tsum = [](double x, double y, double& err) constexpr -> double {
            double s{}, e{};
            two_sum(x, y, s, e);
            err = e;
            return s;
        };
        auto tprod = [](double x, double y, double& err) constexpr -> double {
            double p{}, e{};
            two_prod(x, y, p, e);
            err = e;
            return p;
        };

        // order eps^0 and eps^1
        double q0{}, q1{}, q2{}, q3{}, q4{}, q5{};
        double p0 = tprod(a[0], b[0], q0);

        double p1 = tprod(a[0], b[1], q1);
        double p2 = tprod(a[1], b[0], q2);

        // order eps^2
        double p3 = tprod(a[0], b[2], q3);
        double p4 = tprod(a[1], b[1], q4);
        double p5 = tprod(a[2], b[0], q5);

        // start accumulation
        three_sum(p1, p2, q0);

        // six-three sum of p2, q1, q2, p3, p4, p5
        three_sum(p2, q1, q2);
        three_sum(p3, p4, p5);
        double t0{}, t1{};
        double s0 = tsum(p2, p3, t0);
        double s1 = tsum(q1, p4, t1);
        double s2 = q2 + p5;
        s1 = tsum(s1, t0, t0);
        s2 += (t0 + t1);

        // order eps^3
        double q6{}, q7{}, q8{}, q9{};
        double p6 = tprod(a[0], b[3], q6);
        double p7 = tprod(a[1], b[2], q7);
        double p8 = tprod(a[2], b[1], q8);
        double p9 = tprod(a[3], b[0], q9);

        // nine-two sum of q0, s1, q3, q4, q5, p6, p7, p8, p9
        q0 = tsum(q0, q3, q3);
        q4 = tsum(q4, q5, q5);
        p6 = tsum(p6, p7, p7);
        p8 = tsum(p8, p9, p9);
        t0 = tsum(q0, q4, t1);
        t1 += (q3 + q5);
        double r1{};
        double r0 = tsum(p6, p8, r1);
        r1 += (p7 + p9);
        q3 = tsum(t0, r0, q4);
        q4 += (t1 + r1);
        t0 = tsum(q3, s1, t1);
        t1 += q4;

        // order eps^4 and below: too small to move a 4-component result, so a
        // plain sum is all the reference algorithm spends here
        t1 += a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + q6 + q7 + q8 + q9 + s2;

        renorm5(p0, p1, s0, t0, t1);

        floatcascade<4> result;
        result[0] = p0;
        result[1] = p1;
        result[2] = s0;
        result[3] = t0;
        return result;
    }

    // The sum of two N-component cascades, compressed back to N components: the + and - of
    // dd_cascade, td_cascade, qd_cascade and floatcascade<N> (#1889).
    //   - an infinite or NaN operand decides the result through the leading limbs alone, with a
    //     zero tail, as dd and qd do: the error-free sums would compute inf - inf there and
    //     return NaN. inf + finite is inf, inf - inf is NaN.
    //   - near the top of the range a sum of finite operands can overflow in an intermediate
    //     two_sum although the complete sum is finite (DBL_MAX - 2^969 plus 2^970), or stay
    //     finite in the leading limbs while the tail carries it past max(). So when an operand
    //     reaches 2^1022 the sum is formed at quarter scale, where every intermediate stays below
    //     DBL_MAX / 2 (half scale is not enough: max() + max() is max() there, and the error-free
    //     sums overflow on the way), and scaled back. The sum overflows, to (inf, 0, ...), when it
    //     reaches DBL_MAX + 2^970, half an ulp above DBL_MAX, where double itself rounds to inf.
    //     Only the limbs that quarter scaling keeps exact go through the scaled sum. A tail limb
    //     near the subnormal range would lose bits there, and when the leading limbs cancel those
    //     bits are the whole answer: (2^1022, 2^-1074) + (-2^1022, 2^-1074) is 2^-1073, not 0.
    //     Such limbs form a suffix of each operand, and are summed unscaled and added back, as
    //     expansion_sum_normalized does for the elastic expansions.
    template<size_t N>
    constexpr floatcascade<N> add_expansions(const floatcascade<N>& a, const floatcascade<N>& b) noexcept {
        static_assert(N == 2 || N == 3 || N == 4, "add_expansions is derived for 2, 3 and 4 components");
        auto add = [](const floatcascade<N>& x, const floatcascade<N>& y) {
            if constexpr (N == 2) return compress_4to2(add_cascades(x, y));
            else if constexpr (N == 3) return compress_6to3(add_cascades(x, y));
            else return compress_8to4(add_cascades(x, y));
        };
        floatcascade<N> r;
        if (!is_finite_cx(a[0]) || !is_finite_cx(b[0])) {
            r.clear();
            r[0] = a[0] + b[0];
            return r;
        }
        if (!reaches_range_limit(a[0], b[0])) return add(a, b);

        // the shared range-limit rule of the multi-double types (numerics/range_limit_add.hpp)
        auto to_array = [](const floatcascade<N>& x) {
            std::array<double, N> v{};
            for (size_t i = 0; i < N; ++i) v[i] = x[i];
            return v;
        };
        auto add_arrays = [&](const std::array<double, N>& x, const std::array<double, N>& y) {
            return to_array(add(floatcascade<N>(x), floatcascade<N>(y)));
        };
        r = floatcascade<N>(add_at_range_limit<N>(to_array(a), to_array(b), add_arrays));
        return r;
    }

} // namespace expansion_ops

///////////////////////////////////////////////////////////////////////////////
// Decimal conversion implementation (defined after expansion_ops)

template<size_t N>
void floatcascade<N>::to_digits(std::vector<char>& s, int& exponent, int precision) const {
    constexpr floatcascade<N> _one(1.0), _ten(10.0);
    constexpr double _log2(0.301029995663981);

    if (iszero()) {
        exponent = 0;
        for (int i = 0; i < precision; ++i)
            s[static_cast<unsigned>(i)] = '0';
        return;
    }

    // First determine the (approximate) exponent
    int exp;
    (void)std::frexp(e[0], &exp);  // Only need exponent, not mantissa
    --exp;  // adjust exp as frexp gives a binary exp that is 1 too big
    exp = static_cast<int>(_log2 * exp);  // estimate the power of ten exponent

    floatcascade<N> r = abs(*this);
    // Self-protect against non-canonical limb layouts (e.g. constructed via
    // the raw-limb constructors of dd_cascade / td_cascade / qd_cascade
    // without observing the |e[i+1]| <= ulp(e[i])/2 invariant).  The iterative
    // digit-extraction loop assumes canonical form and would otherwise drift
    // to NaN / spurious "to_digits() failed to compute exponent" warnings.
    // See issue #801.
    r = expansion_ops::renormalize(r);
    if (exp < 0) {
        if (exp < -300) {
            // Scale up by 2^106 first, which is exact and lifts subnormal components into the
            // normal range, then by 10^-exp in two factors: 10^-exp itself is inf once
            // -exp > 308, which turned every |x| below ~1e-308 into garbage (#2054)
            floatcascade<N> scaled;
            for (size_t i = 0; i < N; ++i) {
                scaled[i] = std::ldexp(r[i], 106);
            }
            r = scaled;
            r *= pown(_ten, 300);
            r *= pown(_ten, -exp - 300);
            // Scale back down
            for (size_t i = 0; i < N; ++i) {
                r[i] = std::ldexp(r[i], -106);
            }
        }
        else {
            r *= pown(_ten, -exp);
        }
    }
    else {
        if (exp > 0) {
            if (exp > 300) {
                // Scale down to avoid overflow
                floatcascade<N> scaled;
                for (size_t i = 0; i < N; ++i) {
                    scaled[i] = std::ldexp(r[i], -53);
                }
                r = scaled;
                r /= pown(_ten, exp);
                // Scale back up
                for (size_t i = 0; i < N; ++i) {
                    r[i] = std::ldexp(r[i], 53);
                }
            }
            else {
                r /= pown(_ten, exp);
            }
        }
    }

    // Fix exponent if we have gone too far
    if (r >= _ten) {
        r /= _ten;
        ++exp;
    }
    else {
        if (r < _one) {
            r *= _ten;
            --exp;
        }
    }

    // Use full floatcascade comparison (not just r[0]) to match dd behavior
    if ((r >= _ten) || (r < _one)) {
        std::fprintf(stderr, "to_digits() failed to compute exponent\n");
        return;
    }

    // at this point the value is normalized to a decimal value between [1.0, 10.0).
    // Defensive NaN guard: even after expansion_ops::renormalize at entry, the
    // iterative subtraction / multiplication in this loop can drift r[0] to
    // NaN for extreme input magnitudes.  Casting NaN to int is C++20
    // [conv.fpint] UB; coerce NaN to 0 to keep the cast well-defined.
    // Mirrors the qd / dd guards at qd_impl.hpp:1228 and dd_impl.hpp:1006.
    // See issue #801.
    int nrDigits = precision + 1;
    for (int i = 0; i < nrDigits; ++i) {
        double v = r[0];
        int mostSignificantDigit = (v != v) ? 0 : static_cast<int>(v);

        // Subtract the digit
        floatcascade<N> digit_value(static_cast<double>(mostSignificantDigit));

        // Negate and add using expansion_ops (since we don't have operator-= yet)
        floatcascade<N> neg_digit;
        for (size_t j = 0; j < N; ++j) {
            neg_digit[j] = -digit_value[j];
        }
        floatcascade<2*N> temp_expanded = expansion_ops::add_cascades(r, neg_digit);

        // Compress back to N components
        if constexpr (N == 2) {
            r = expansion_ops::compress_4to2(temp_expanded);
        }
        else if constexpr (N == 3) {
            r = expansion_ops::compress_6to3(temp_expanded);
        }
        else if constexpr (N == 4) {
            r = expansion_ops::compress_8to4(temp_expanded);
        }

        // Multiply by 10
        r *= _ten;

        s[static_cast<unsigned>(i)] = static_cast<char>(mostSignificantDigit + '0');
    }

    // Fix out of range digits
    for (int i = nrDigits - 1; i > 0; --i) {
        if (s[static_cast<unsigned>(i)] < '0') {
            s[static_cast<unsigned>(i - 1)]--;
            s[static_cast<unsigned>(i)] += 10;
        }
        else {
            if (s[static_cast<unsigned>(i)] > '9') {
                s[static_cast<unsigned>(i - 1)]++;
                s[static_cast<unsigned>(i)] -= 10;
            }
        }
    }

    if (s[0] <= '0') {
        std::fprintf(stderr, "to_digits() non-positive leading digit\n");
        return;
    }

    // Round and propagate carry
    int lastDigit = nrDigits - 1;
    if (s[static_cast<unsigned>(lastDigit)] >= '5') {
        int i = nrDigits - 2;
        s[static_cast<unsigned>(i)]++;
        while (i > 0 && s[static_cast<unsigned>(i)] > '9') {
            s[static_cast<unsigned>(i)] -= 10;
            s[static_cast<unsigned>(--i)]++;
        }
    }

    // If first digit is 10, shift left and increment exponent
    if (s[0] > '9') {
        ++exp;
        for (int i = precision; i >= 2; --i) {
            s[static_cast<unsigned>(i)] = s[static_cast<unsigned>(i - 1)];
        }
        s[0] = '1';
        s[1] = '0';
    }

    s[static_cast<unsigned>(precision)] = 0;  // termination null
    exponent = exp;
}

template<size_t N>
std::string floatcascade<N>::to_string(
    std::streamsize precision,
    std::streamsize width,
    bool fixed,
    bool scientific,
    bool internal,
    bool left,
    bool showpos,
    bool uppercase,
    char fill
) const {
    std::string s;
    bool negative = (e[0] < 0.0);
    int exponent_value = 0;

    if (fixed && scientific)
        fixed = false;  // scientific format takes precedence

    if (isnan()) {
        s = uppercase ? "NAN" : "nan";
        negative = false;
    }
    else {
        if (negative) {
            s += '-';
        }
        else {
            if (showpos)
                s += '+';
        }

        if (isinf()) {
            s += uppercase ? "INF" : "inf";
        }
        else if (iszero()) {
            s += '0';
            if (precision > 0) {
                s += '.';
                s.append(static_cast<unsigned int>(precision), '0');
            }
        }
        else {
            int powerOfTenScale = static_cast<int>(std::log10(std::fabs(e[0])));
            int integerDigits = (fixed ? (powerOfTenScale + 1) : 1);
            int nrDigits = integerDigits + static_cast<int>(precision);

            int nrDigitsForFixedFormat = nrDigits;
            if (fixed)
                nrDigitsForFixedFormat = std::max(60, nrDigits);

            // a number in the range of [0.5, 1.0) to be printed with zero precision
            // must be rounded up to 1 to print correctly
            if (fixed && (precision == 0) && (std::abs(e[0]) < 1.0)) {
                s += (std::abs(e[0]) >= 0.5) ? '1' : '0';
                return s;
            }

            if (fixed && nrDigits <= 0) {
                // process values that are near zero
                s += '0';
                if (precision > 0) {
                    s += '.';
                    s.append(static_cast<unsigned int>(precision), '0');
                }
            }
            else {
                std::vector<char> t;

                if (fixed) {
                    t.resize(static_cast<size_t>(nrDigitsForFixedFormat + 1));
                    to_digits(t, exponent_value, nrDigitsForFixedFormat);
                }
                else {
                    t.resize(static_cast<size_t>(nrDigits + 1));
                    to_digits(t, exponent_value, nrDigits);
                }

                if (fixed) {
                    // round the decimal string
                    round_string(t, nrDigits + 1, &integerDigits);

                    if (integerDigits > 0) {
                        int i;
                        for (i = 0; i < integerDigits; ++i)
                            s += t[static_cast<unsigned>(i)];
                        if (precision > 0) {
                            s += '.';
                            for (int j = 0; j < precision; ++j, ++i)
                                s += t[static_cast<unsigned>(i)];
                        }
                    }
                    else {
                        s += "0.";
                        if (integerDigits < 0)
                            s.append(static_cast<size_t>(-integerDigits), '0');
                        for (int i = 0; i < nrDigits; ++i)
                            s += t[static_cast<unsigned>(i)];
                    }
                }
                else {
                    s += t[0ull];
                    if (precision > 0)
                        s += '.';

                    for (int i = 1; i <= precision; ++i)
                        s += t[static_cast<unsigned>(i)];
                }
            }
        }

        // TBD: this is seriously broken and needs a redesign
        //
        // fix for improper offset with large values and small values
        // without this trap, output of values of the for 10^j - 1 fail for j > 28
        // and are output with the point in the wrong place, leading to a significant error
        if (fixed && (precision > 0)) {
            // make sure that the value isn't dramatically larger
            double from_string = atof(s.c_str());

            // if this ratio is large, then we've got problems
            if (std::fabs(from_string / e[0]) > 3.0) {
                // loop on the string, find the point, move it up one
                // don't act on the first character
                for (std::string::size_type i = 1; i < s.length(); ++i) {
                    if (s[i] == '.') {
                        s[i] = s[i - 1];
                        s[i - 1] = '.';  // this will destroy the leading 0 when s[i==1] == '.';
                        break;
                    }
                }
                // BUG: the loop above, in particular s[i-1] = '.', destroys the leading 0
                // in the fixed point representation if the point is located at i = 1;
                // it also breaks the precision request as it adds a new digit to the fixed representation

                from_string = atof(s.c_str());
                // if this ratio is large, then the string has not been fixed
                if (std::fabs(from_string / e[0]) > 3.0) {
                    std::fprintf(stderr, "re-rounding unsuccessful in fixed point fix\n");
                }
            }
        }

        if (!fixed && !isinf()) {
            // construct the exponent
            s += uppercase ? 'E' : 'e';
            append_exponent(s, exponent_value);
        }
    }

    // process any fill
    size_t strLength = s.length();
    if (strLength < static_cast<size_t>(width)) {
        size_t nrCharsToFill = (width - strLength);
        if (internal) {
            if (negative)
                s.insert(static_cast<std::string::size_type>(1), nrCharsToFill, fill);
            else
                s.insert(static_cast<std::string::size_type>(0), nrCharsToFill, fill);
        }
        else if (left) {
            s.append(nrCharsToFill, fill);
        }
        else {
            s.insert(static_cast<std::string::size_type>(0), nrCharsToFill, fill);
        }
    }

    return s;
}

template<size_t N>
bool floatcascade<N>::parse(const std::string& number) {
    const char* p = number.c_str();

    // Skip any leading spaces
    while (std::isspace(static_cast<unsigned char>(*p))) ++p;

    // Route the decimal payload through decimal_to_binary + distill<N> for
    // bit-exact correctly-rounded N-component cascade conversion. See
    // issue #848. This replaces the legacy `r *= pown(10, exp)` step,
    // which accumulated ULP-level error for large |exp|.
    std::string_view payload(p);
    auto d = ::sw::universal::decimal_to_binary::convert(
        payload, static_cast<unsigned>(53u * N + 20u));
    if (!d.valid) return false;

    if (d.is_zero) {
        for (size_t i = 0; i < N; ++i) (*this)[i] = 0.0;
        return true;
    }

    // Stack array of N doubles for distill output.
    // distill takes a reference-to-array; size matches floatcascade<N>.
    double comp[N];
    for (size_t i = 0; i < N; ++i) comp[i] = 0.0;
    ::sw::universal::decimal_to_binary::distill<
        ::sw::universal::decimal_to_binary::default_big_bits,
        static_cast<unsigned>(N)>(d, comp);
    for (size_t i = 0; i < N; ++i) (*this)[i] = comp[i];
    return true;
}

///////////////////////////////////////////////////////////////////////////////
// Arithmetic operator implementations

// Addition operator
template<size_t N>
floatcascade<N>& floatcascade<N>::operator+=(const floatcascade<N>& rhs) noexcept {
    *this = expansion_ops::add_expansions(*this, rhs);
    return *this;
}

// Subtraction operator
template<size_t N>
floatcascade<N>& floatcascade<N>::operator-=(const floatcascade<N>& rhs) noexcept {
    // Negate rhs and add
    floatcascade<N> neg_rhs;
    for (size_t i = 0; i < N; ++i) {
        neg_rhs[i] = -rhs[i];
    }
    return *this += neg_rhs;
}

// Multiplication operator
template<size_t N>
floatcascade<N>& floatcascade<N>::operator*=(const floatcascade<N>& rhs) noexcept {
    *this = expansion_ops::multiply_cascades(*this, rhs);
    return *this;
}

// Division operator (Newton-Raphson method, generalized from dd_cascade)
template<size_t N>
floatcascade<N>& floatcascade<N>::operator/=(const floatcascade<N>& rhs) noexcept {
    if (isnan())
        return *this;
    if (rhs.isnan())
        return *this = rhs;
    if (rhs.isinf()) {
        if (isinf()) {
            e[0] = std::numeric_limits<double>::quiet_NaN();
            for (size_t i = 1; i < N; ++i) e[i] = 0.0;
            return *this;
        }
        e[0] = (isneg() == rhs.isneg()) ? 0.0 : -0.0;
        for (size_t i = 1; i < N; ++i) e[i] = 0.0;
        return *this;
    }
    if (rhs.iszero()) {
        if (iszero()) {
            // Set to NaN
            e[0] = std::numeric_limits<double>::quiet_NaN();
            for (size_t i = 1; i < N; ++i) e[i] = 0.0;
        } else {
            // infinity with the sign of the quotient: from the sign BITS, because sign() is 0
            // for a zero and +x / +0 compared 1 with 0 and came out -inf (#2054)
            double inf_val = (std::signbit(e[0]) == std::signbit(rhs.e[0])) ? INFINITY : -INFINITY;
            e[0] = inf_val;
            for (size_t i = 1; i < N; ++i) e[i] = 0.0;
        }
        return *this;
    }
    if (iszero()) {
        // a zero dividend over a nonzero finite divisor: a zero with the XOR of the signs, from the
        // sign bits as x / +-0 does above; the long division gave (-0) / 3 = +0 (#2107)
        e[0] = (std::signbit(e[0]) != std::signbit(rhs.e[0])) ? -0.0 : 0.0;
        for (size_t i = 1; i < N; ++i) e[i] = 0.0;
        return *this;
    }

    // Long division, one quotient digit at a time, as qd_cascade does: each digit is the leading
    // component of the running residual over the leading component of the divisor, and the
    // residual is then reduced by that digit's product. An N-component quotient needs N + 1
    // digits, the last only to round the N-th. Two digits, as this used to take, left
    // floatcascade<3> and <4> division at double-double accuracy (#2054).
    const double q0 = e[0] / rhs.e[0];
    if (!std::isfinite(q0)) {
        // an infinite dividend or an overflowing quotient has no residual to refine: every
        // subtraction below would be inf - inf, which left NaN in the tail
        e[0] = q0;
        for (size_t i = 1; i < N; ++i) e[i] = 0.0;
        return *this;
    }
    double q[N + 1]{};
    q[0] = q0;
    floatcascade<N> residual(*this);
    for (size_t k = 1; k <= N; ++k) {
        floatcascade<N> digit;
        digit[0] = q[k - 1];
        for (size_t i = 1; i < N; ++i) digit[i] = 0.0;
        residual -= expansion_ops::multiply_cascades(digit, rhs);
        q[k] = residual.e[0] / rhs.e[0];
    }

    floatcascade<N> result_cascade;
    if constexpr (N == 4) {
        expansion_ops::renorm5(q[0], q[1], q[2], q[3], q[4]);
        for (size_t i = 0; i < 4; ++i) result_cascade[i] = q[i];
    }
    else if constexpr (N == 3) {
        expansion_ops::renorm4(q[0], q[1], q[2], q[3]);
        for (size_t i = 0; i < 3; ++i) result_cascade[i] = q[i];
    }
    else if constexpr (N == 2) {
        double s{ 0.0 }, t{ 0.0 };
        expansion_ops::fast_two_sum(q[0], q[1], s, t);
        t += q[2];
        expansion_ops::fast_two_sum(s, t, result_cascade[0], result_cascade[1]);
    }
    else {
        for (size_t i = 0; i < N; ++i) result_cascade[i] = q[i];
        result_cascade = expansion_ops::renormalize(result_cascade);
    }
    *this = result_cascade;
    return *this;
}

///////////////////////////////////////////////////////////////////////////////
// Helper functions for decimal conversion and mathematical operations

// absolute value
template<size_t N>
inline floatcascade<N> abs(const floatcascade<N>& a) {
    floatcascade<N> result(a);
    if (a[0] < 0.0) {
        // Negate all components
        for (size_t i = 0; i < N; ++i) {
            result[i] = -result[i];
        }
    }
    return result;
}

// square: x^2 (generic version)
template<size_t N>
inline floatcascade<N> sqr(const floatcascade<N>& a) {
    return expansion_ops::multiply_cascades(a, a);
}

// square: x^2 (specialized for 4-component cascade)
// This mirrors the qd sqr() algorithm from Hida/Li/Bailey which
// exploits the symmetry of a*a to use only 6 partial products
// instead of 16, achieving higher precision through fewer
// intermediate rounding steps.
template<>
inline floatcascade<4> sqr(const floatcascade<4>& a) {
    using namespace expansion_ops;

    // local two_sqr: p = a*a exactly, error in r. Routed through the two_prod above rather
    // than calling std::fma directly, so it inherits the split fallback on a build whose
    // fma is not correctly rounded (#1578).
    auto two_sqr_local = [](double a, double& r) -> double {
        double p{};
        two_prod(a, a, p, r);
        return p;
    };
    // local quick_two_sum: assumes |a| >= |b|
    auto qts = [](double a, double b, double& r) -> double {
        volatile double s = a + b;
        r = (std::isfinite(static_cast<double>(s)) ? b - (static_cast<double>(s) - a) : 0.0);
        return static_cast<double>(s);
    };

    double q0, q1, q2, q3;
    double p0 = two_sqr_local(a[0], q0);
    double p1, p2, p3;
    two_prod(2.0 * a[0], a[1], p1, q1);
    two_prod(2.0 * a[0], a[2], p2, q2);
    p3 = two_sqr_local(a[1], q3);

    double t0, t1;
    two_sum(q0, p1, p1, q0);

    two_sum(q0, q1, q0, q1);
    two_sum(p2, p3, p2, p3);

    double s0, s1;
    two_sum(q0, p2, s0, t0);
    two_sum(q1, p3, s1, t1);

    two_sum(s1, t0, s1, t0);
    t0 += t1;

    s1 = qts(s1, t0, t0);
    p2 = qts(s0, s1, t1);
    p3 = qts(t1, t0, q0);

    double p4 = 2.0 * a[0] * a[3];
    double p5 = 2.0 * a[1] * a[2];

    two_sum(p4, p5, p4, p5);
    two_sum(q2, q3, q2, q3);

    two_sum(p4, q2, t0, t1);
    t1 = t1 + p5 + q3;

    two_sum(p3, t0, p3, p4);
    p4 = p4 + q0 + t1;

    // renormalize: two passes of quick_two_sum
    double s;
    s = qts(p0, p1, p1); p0 = s;
    s = qts(p1, p2, p2); p1 = s;
    s = qts(p2, p3, p3); p2 = s;
    s = qts(p3, p4, p4); p3 = s;

    s = qts(p0, p1, p1); p0 = s;
    s = qts(p1, p2, p2); p1 = s;
    s = qts(p2, p3, p3); p2 = s;

    floatcascade<4> result;
    result[0] = p0;
    result[1] = p1;
    result[2] = p2;
    result[3] = p3;
    return result;
}

// reciprocal: 1/x
template<size_t N>
inline floatcascade<N> reciprocal(const floatcascade<N>& a) {
    if (a.iszero()) {
        floatcascade<N> result;
        result[0] = std::signbit(a[0]) ? -INFINITY : INFINITY;   // 1 / -0 is -inf (#2107)
        for (size_t i = 1; i < N; ++i) result[i] = 0.0;
        return result;
    }

    if (a.isinf()) {
        floatcascade<N> result;
        for (size_t i = 0; i < N; ++i) result[i] = 0.0;
        return result;
    }

    // Use division operator: 1.0 / a
    floatcascade<N> one(1.0);
    floatcascade<N> result = one;
    result /= a;
    return result;
}

// power to integer exponent using binary exponentiation
template<size_t N>
inline floatcascade<N> pown(const floatcascade<N>& a, int n) {
    if (a.isnan()) return a;

    int abs_n = (n < 0) ? -n : n;
    floatcascade<N> result;

    // Handle special cases
    if (abs_n == 0) {
        if (a.iszero()) {
            std::fprintf(stderr, "pown: 0^0 is undefined\n");
            result[0] = std::numeric_limits<double>::quiet_NaN();
            for (size_t i = 1; i < N; ++i) result[i] = 0.0;
            return result;
        }
        // x^0 = 1
        result[0] = 1.0;
        for (size_t i = 1; i < N; ++i) result[i] = 0.0;
        return result;
    }

    if (abs_n == 1) {
        result = a;
    }
    else if (abs_n == 2) {
        result = sqr(a);
    }
    else {
        // Binary exponentiation
        floatcascade<N> base = a;
        result[0] = 1.0;
        for (size_t i = 1; i < N; ++i) result[i] = 0.0;

        int exp = abs_n;
        while (exp > 0) {
            if (exp % 2 == 1) {
                result = expansion_ops::multiply_cascades(result, base);
            }
            exp /= 2;
            if (exp > 0) {
                base = sqr(base);
            }
        }
    }

    // If exponent was negative, return reciprocal
    if (n < 0) {
        result = reciprocal(result);
    }

    return result;
}

///////////////////////////////////////////////////////////////////////////////
// Comparison operators

// Equality: compare all components
template<size_t N>
inline bool operator==(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    for (size_t i = 0; i < N; ++i) {
        if (lhs[i] != rhs[i]) return false;
    }
    return true;
}

template<size_t N>
inline bool operator!=(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    return !(lhs == rhs);
}

// Less than: lexicographic comparison (compare high to low components)
template<size_t N>
inline bool operator<(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    for (size_t i = 0; i < N; ++i) {
        if (lhs[i] < rhs[i]) return true;
        if (lhs[i] > rhs[i]) return false;
    }
    return false; // equal
}

template<size_t N>
inline bool operator>(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    return rhs < lhs;
}

template<size_t N>
inline bool operator<=(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    return !(rhs < lhs);
}

template<size_t N>
inline bool operator>=(const floatcascade<N>& lhs, const floatcascade<N>& rhs) {
    return !(lhs < rhs);
}

// Comparison with double (convert double to floatcascade<N>)
template<size_t N>
inline bool operator==(const floatcascade<N>& lhs, double rhs) {
    return lhs == floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator!=(const floatcascade<N>& lhs, double rhs) {
    return lhs != floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator<(const floatcascade<N>& lhs, double rhs) {
    return lhs < floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator>(const floatcascade<N>& lhs, double rhs) {
    return lhs > floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator<=(const floatcascade<N>& lhs, double rhs) {
    return lhs <= floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator>=(const floatcascade<N>& lhs, double rhs) {
    return lhs >= floatcascade<N>(rhs);
}

template<size_t N>
inline bool operator==(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) == rhs;
}

template<size_t N>
inline bool operator!=(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) != rhs;
}

template<size_t N>
inline bool operator<(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) < rhs;
}

template<size_t N>
inline bool operator>(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) > rhs;
}

template<size_t N>
inline bool operator<=(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) <= rhs;
}

template<size_t N>
inline bool operator>=(double lhs, const floatcascade<N>& rhs) {
    return floatcascade<N>(lhs) >= rhs;
}

} // namespace sw::universal
