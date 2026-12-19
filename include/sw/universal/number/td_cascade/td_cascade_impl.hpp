#pragma once
// td_cascade_impl.hpp: Triple-double cascade implementation using floatcascade<3>
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <concepts>
#include <type_traits>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>      // std::uint64_t
#include <limits>       // std::numeric_limits
#include <ios>          // std::streamsize / std::ios_base, in the to_string() signature
#include <iosfwd>       // std::ostream/std::istream in the forward declarations (#1334)
#include <cstdio>       // fprintf(stderr,...) for the diagnostics
#include <string>
#include <type_traits>
#include <vector>
#include <universal/numerics/integer_split.hpp>   // exact 64-bit integers (#2205)
#include <universal/utility/bit_cast.hpp>
#include <universal/internal/floatcascade/floatcascade.hpp>   // the arithmetic substrate; its text and
                                                              // stream layers are separate headers now (#1334)

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw::universal {

// Forward declarations
inline bool signbit(const class td_cascade&);
constexpr td_cascade operator-(const td_cascade&, const td_cascade&);
constexpr td_cascade operator*(const td_cascade&, const td_cascade&);
inline td_cascade pow(const td_cascade&, const td_cascade&);
inline td_cascade frexp(const td_cascade&, int*);
inline td_cascade ldexp(const td_cascade&, int);
inline bool parse(const std::string&, td_cascade&);

// Triple-Double (td_cascade) number system using floatcascade<3>
class td_cascade {
private:
    floatcascade<3> cascade;

public:
    static constexpr unsigned nbits = 192;
    static constexpr unsigned es = 11;
    static constexpr unsigned fbits = 159; // number of fraction digits
    // exponent characteristics are the same as native double precision floating-point
    static constexpr int      EXP_BIAS = ((1 << (es - 1u)) - 1l);
    static constexpr int      MAX_EXP = (es == 1) ? 1 : ((1 << es) - EXP_BIAS - 1);
    static constexpr int      MIN_EXP_NORMAL = 1 - EXP_BIAS;
    static constexpr int      MIN_EXP_SUBNORMAL = 1 - EXP_BIAS - int(fbits); // the scale of smallest ULP

    // Constructors

    /// trivial constructor
    td_cascade() = default;

    td_cascade(const td_cascade&) = default;
    td_cascade(td_cascade&&) = default;

    // decorated constructors
    explicit constexpr td_cascade(const floatcascade<3>& fc) : cascade(fc) {}

    // Constructor from dd_cascade (zero-extends to 3 components)
    explicit constexpr td_cascade(const floatcascade<2>& dd_cascade) : cascade() {
        cascade[0] = dd_cascade[0];
        cascade[1] = dd_cascade[1];
        cascade[2] = 0.0;
    }

    // converting constructors
    td_cascade(const std::string& stringRep) : cascade{} { assign(stringRep); }

    // specific value constructor
    constexpr td_cascade(const SpecificValue code) noexcept : cascade{} {
        switch (code) {
        case SpecificValue::maxpos:
            maxpos();
            break;
        case SpecificValue::minpos:
            minpos();
            break;
        case SpecificValue::zero:
        default:
            zero();
            break;
        case SpecificValue::minneg:
            minneg();
            break;
        case SpecificValue::maxneg:
            maxneg();
            break;
        case SpecificValue::infpos:
            setinf(false);
            break;
        case SpecificValue::infneg:
            setinf(true);
            break;
        case SpecificValue::nar: // approximation as td_cascades don't have a NaR
        case SpecificValue::qnan:
            setnan(NAN_TYPE_QUIET);
            break;
        case SpecificValue::snan:
            setnan(NAN_TYPE_SIGNALLING);
            break;
        }
    }

    // raw limb constructor: no argument checking, arguments need to be properly aligned
    constexpr td_cascade(float h)                           noexcept : cascade{} { cascade[0] = h; }
    // C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
    // carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
    template<stdfloat_type Real>
    constexpr td_cascade(Real v) noexcept : td_cascade(static_cast<stdfloat_carrier_t<Real>>(v)) {}
    template<stdfloat_type Real>
    constexpr td_cascade& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
    template<stdfloat_type Real> requires stdfloat_convertible<td_cascade, Real, true>
    explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
    constexpr td_cascade(double h)                          noexcept : cascade{} { cascade[0] = h; }
    constexpr td_cascade(double h, double m)                noexcept : cascade{} { cascade[0] = h; cascade[1] = m; }
    constexpr td_cascade(double h, double m, double l)      noexcept : cascade{} { cascade[0] = h; cascade[1] = m; cascade[2] = l; }

    // initializers for native types
    constexpr td_cascade(signed char iv)                    noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(short iv)                          noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(int iv)                            noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(long iv)                           noexcept : cascade{} { convert_signed(iv); }   // exact past 2^53 (#2205)
    constexpr td_cascade(long long iv)                      noexcept : cascade{} { convert_signed(iv); }   // exact past 2^53 (#2205)
    constexpr td_cascade(char iv)                           noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(unsigned short iv)                 noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(unsigned int iv)                   noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr td_cascade(unsigned long iv)                  noexcept : cascade{} { convert_unsigned(iv); }   // exact past 2^53 (#2205)
    constexpr td_cascade(unsigned long long iv)             noexcept : cascade{} { convert_unsigned(iv); }   // exact past 2^53 (#2205)

    // assignment operators for native types
    constexpr td_cascade& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
    constexpr td_cascade& operator=(short rhs)              noexcept { return convert_signed(rhs); }
    constexpr td_cascade& operator=(int rhs)                noexcept { return convert_signed(rhs); }
    constexpr td_cascade& operator=(long rhs)               noexcept { return convert_signed(rhs); }
    constexpr td_cascade& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
    constexpr td_cascade& operator=(unsigned char rhs)      noexcept { return convert_unsigned(rhs); }
    constexpr td_cascade& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
    constexpr td_cascade& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
    constexpr td_cascade& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
    constexpr td_cascade& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
    constexpr td_cascade& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
    constexpr td_cascade& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

private:
    // Helper templates used by the conversion operators below.  Defined before
    // the operators so the constexpr call chain is fully resolved at the point
    // of operator declaration (clang requires this; gcc is more permissive).
    //
    // For triple-double, collapse the lower two limbs (mid + lo) into a single
    // representative double via two_sum (sub-ULP error discarded), then apply
    // the dd-style limb-separated truncation.  This produces exact integer
    // values across the td_cascade's full 159-bit range on every platform.
    template<typename Unsigned>
    constexpr Unsigned convert_to_unsigned_impl() const noexcept {
        const double hi = cascade[0];
        // Collapse mid + lo into a single representative double.  The sub-ULP
        // error from this collapse cannot affect integer truncation.
        double lo_combined = 0.0, lo_err = 0.0;
        expansion_ops::two_sum(cascade[1], cascade[2], lo_combined, lo_err);
        (void)lo_err;
        const double lo = lo_combined;

        bool hi_finite;
        if (std::is_constant_evaluated()) {
            constexpr double inf = std::numeric_limits<double>::infinity();
            hi_finite = !(hi != hi) && hi != inf && hi != -inf;
        }
        else {
            hi_finite = std::isfinite(hi);
        }
        if (!hi_finite) {
            return hi < 0.0 ? Unsigned(0) : (std::numeric_limits<Unsigned>::max)();
        }
        if (hi < 0.0) return Unsigned(0);

        constexpr double unsigned_max_d = static_cast<double>((std::numeric_limits<Unsigned>::max)());
        if (hi > unsigned_max_d) return (std::numeric_limits<Unsigned>::max)();
        if (hi == unsigned_max_d) {
            if (lo >= 0.0) return (std::numeric_limits<Unsigned>::max)();
            double abs_lo = -lo;
            if (abs_lo >= unsigned_max_d) return Unsigned(0);
            Unsigned abs_lo_int = static_cast<Unsigned>(abs_lo);
            double abs_lo_frac = abs_lo - static_cast<double>(abs_lo_int);
            Unsigned result = (std::numeric_limits<Unsigned>::max)();
            if (abs_lo_frac == 0.0) return result - (abs_lo_int - 1);
            return result - abs_lo_int;
        }

        Unsigned hi_int = static_cast<Unsigned>(hi);
        double hi_frac = hi - static_cast<double>(hi_int);

        if (lo >= 0.0) {
            if (lo >= unsigned_max_d) return (std::numeric_limits<Unsigned>::max)();
            Unsigned lo_int = static_cast<Unsigned>(lo);
            double lo_frac = lo - static_cast<double>(lo_int);
            double frac_sum = hi_frac + lo_frac;
            if (lo_int > (std::numeric_limits<Unsigned>::max)() - hi_int) {
                return (std::numeric_limits<Unsigned>::max)();
            }
            Unsigned sum = hi_int + lo_int;
            if (frac_sum >= 1.0) {
                if (sum == (std::numeric_limits<Unsigned>::max)()) return sum;
                return sum + 1;
            }
            return sum;
        }
        else {
            double abs_lo = -lo;
            if (abs_lo >= unsigned_max_d) return Unsigned(0);
            Unsigned abs_lo_int = static_cast<Unsigned>(abs_lo);
            double abs_lo_frac = abs_lo - static_cast<double>(abs_lo_int);
            if (hi_int < abs_lo_int) return Unsigned(0);
            if (hi_int == abs_lo_int) return Unsigned(0);
            Unsigned diff = hi_int - abs_lo_int;
            if (hi_frac < abs_lo_frac) return diff - 1;
            return diff;
        }
    }

    template<typename Signed>
    constexpr Signed convert_to_signed_impl() const noexcept {
        const double hi = cascade[0];
        double lo_combined = 0.0, lo_err = 0.0;
        expansion_ops::two_sum(cascade[1], cascade[2], lo_combined, lo_err);
        (void)lo_err;
        const double lo = lo_combined;

        bool hi_finite;
        if (std::is_constant_evaluated()) {
            constexpr double inf = std::numeric_limits<double>::infinity();
            hi_finite = !(hi != hi) && hi != inf && hi != -inf;
        }
        else {
            hi_finite = std::isfinite(hi);
        }
        if (!hi_finite) {
            return hi < 0.0 ? (std::numeric_limits<Signed>::min)() : (std::numeric_limits<Signed>::max)();
        }

        constexpr double signed_max_d = static_cast<double>((std::numeric_limits<Signed>::max)());
        constexpr double signed_min_d = static_cast<double>((std::numeric_limits<Signed>::min)());

        if (hi > signed_max_d) return (std::numeric_limits<Signed>::max)();
        if (hi == signed_max_d) {
            if (lo >= 0.0) return (std::numeric_limits<Signed>::max)();
            double abs_lo = -lo;
            if (abs_lo >= signed_max_d) return (std::numeric_limits<Signed>::min)();
            Signed abs_lo_int = static_cast<Signed>(abs_lo);
            double abs_lo_frac = abs_lo - static_cast<double>(abs_lo_int);
            Signed result = (std::numeric_limits<Signed>::max)();
            if (abs_lo_frac == 0.0) return result - (abs_lo_int - 1);
            return result - abs_lo_int;
        }
        if (hi < signed_min_d) return (std::numeric_limits<Signed>::min)();

        Signed hi_int = static_cast<Signed>(hi);
        if (lo >= signed_max_d) return (std::numeric_limits<Signed>::max)();
        if (lo < signed_min_d) return (std::numeric_limits<Signed>::min)();
        Signed lo_int = static_cast<Signed>(lo);
        if (lo_int > 0 && hi_int > (std::numeric_limits<Signed>::max)() - lo_int) {
            return (std::numeric_limits<Signed>::max)();
        }
        if (lo_int < 0 && hi_int < (std::numeric_limits<Signed>::min)() - lo_int) {
            return (std::numeric_limits<Signed>::min)();
        }
        Signed sum = hi_int + lo_int;

        double hi_frac = hi - static_cast<double>(hi_int);
        double lo_frac = lo - static_cast<double>(lo_int);
        double frac_sum = hi_frac + lo_frac;

        if (frac_sum >= 1.0) {
            if (sum == (std::numeric_limits<Signed>::max)()) return sum;
            return sum + 1;
        }
        if (frac_sum <= -1.0) {
            if (sum == (std::numeric_limits<Signed>::min)()) return sum;
            return sum - 1;
        }
        if (sum > 0 && frac_sum < 0.0) return sum - 1;
        if (sum < 0 && frac_sum > 0.0) return sum + 1;
        return sum;
    }

public:
    // conversion operators
    explicit constexpr operator int()                   const noexcept { return convert_to_signed_impl<int>(); }
    explicit constexpr operator long()                  const noexcept { return convert_to_signed_impl<long>(); }
    explicit constexpr operator long long()             const noexcept { return convert_to_signed_impl<long long>(); }
    explicit constexpr operator unsigned int()          const noexcept { return convert_to_unsigned_impl<unsigned int>(); }
    explicit constexpr operator unsigned long()         const noexcept { return convert_to_unsigned_impl<unsigned long>(); }
    explicit constexpr operator unsigned long long()    const noexcept { return convert_to_unsigned_impl<unsigned long long>(); }
    explicit constexpr operator float()                 const noexcept { return cascade.to_float(); }
    explicit constexpr operator double()                const noexcept { return cascade.to_double(); }

    td_cascade& operator=(const td_cascade&) = default;
    td_cascade& operator=(td_cascade&&) = default;

    // Assignment from floatcascade
    constexpr td_cascade& operator=(const floatcascade<3>& fc) {
        cascade = fc;
        return *this;
    }

    // Extract floatcascade
    constexpr const floatcascade<3>& get_cascade() const { return cascade; }
    constexpr operator floatcascade<3>() const { return cascade; }

    // Assignment from dd_cascade
    constexpr td_cascade& operator=(const floatcascade<2>& dd_cascade) {
        cascade[0] = dd_cascade[0];
        cascade[1] = dd_cascade[1];
        cascade[2] = 0.0;
        return *this;
    }

    // Arithmetic operations

    constexpr td_cascade operator-() const noexcept {
        floatcascade<3> neg;
        neg[0] = -cascade[0];
        neg[1] = -cascade[1];
        neg[2] = -cascade[2];
        return td_cascade(neg);
    }

    // Compound assignment operators
    CONSTEXPRESSION td_cascade& operator+=(const td_cascade& rhs) noexcept {
        cascade = expansion_ops::add_expansions(cascade, rhs.cascade);
        return *this;
    }

    CONSTEXPRESSION td_cascade& operator-=(const td_cascade& rhs) noexcept {
        floatcascade<3> neg_rhs;
        neg_rhs[0]   = -rhs.cascade[0];
        neg_rhs[1]   = -rhs.cascade[1];
        neg_rhs[2]   = -rhs.cascade[2];

        cascade = expansion_ops::add_expansions(cascade, neg_rhs);
        return *this;
    }

    CONSTEXPRESSION td_cascade& operator*=(const td_cascade& rhs) noexcept {
        *this = expansion_ops::multiply_cascades(cascade, rhs.cascade);
        return *this;
    }

    CONSTEXPRESSION td_cascade& operator/=(const td_cascade& rhs) noexcept {
        if (isnan())
            return *this;
        if (rhs.isnan())
            return *this = rhs;
        if (rhs.isinf()) {
            if (isinf())
                return *this = td_cascade(SpecificValue::qnan);
            cascade[0] = (cascade.isneg() == rhs.cascade.isneg()) ? 0.0 : -0.0;
            cascade[1] = cascade[2] = 0.0;
            return *this;
        }
        if (rhs.iszero()) {
            if (iszero()) {
                *this = td_cascade(SpecificValue::qnan);
            } else {
                // Determine sign of result.  At runtime use std::copysign;
                // during constant evaluation use std::bit_cast to extract
                // the IEEE-754 sign bit so -0.0 carries through correctly
                // (per #727 / #797 lessons).
                int sA, sB;
                if (std::is_constant_evaluated()) {
                    sA = (std::bit_cast<std::uint64_t>(cascade[0])     >> 63) ? -1 : 1;
                    sB = (std::bit_cast<std::uint64_t>(rhs.cascade[0]) >> 63) ? -1 : 1;
                }
                else {
                    sA = (std::copysign(1.0, cascade[0])     < 0.0) ? -1 : 1;
                    sB = (std::copysign(1.0, rhs.cascade[0]) < 0.0) ? -1 : 1;
                }
                *this = td_cascade((sA == sB) ? SpecificValue::infpos : SpecificValue::infneg);
            }
            return *this;
        }

        // Long division, one quotient digit at a time: each digit is the leading
        // component of the running residual divided by the leading component of
        // the divisor, and the residual is then reduced by that digit's product.
        //
        // A 3-component result needs FOUR digits, not three. The fourth carries
        // no weight of its own - it is discarded - but renorm4 needs it to round
        // the third component. Computing only three left that component
        // unrounded, which measured 3.16 ulps of 2^-159 against an exact oracle.
        double q0 = cascade[0] / rhs.cascade[0];
        // A non-finite leading quotient (an infinite dividend, or a quotient that
        // overflows) has no residual to refine: every subtraction below would be
        // inf - inf. Classic dd guards this the same way. The old code survived by
        // accident, because the renormalize() it ended with bails out on infinity.
        bool q0_finite;
        if (std::is_constant_evaluated()) {
        	q0_finite = is_finite_cx(q0);
        }
        else {
        	q0_finite = std::isfinite(q0);
        }
        if (!q0_finite) {
        	cascade[0] = q0;
        	cascade[1] = 0.0;
        	cascade[2] = 0.0;
        	return *this;
        }
        td_cascade residual = *this - td_cascade(q0) * rhs;

        double q1 = residual.cascade[0] / rhs.cascade[0];
        residual = residual - td_cascade(q1) * rhs;

        double q2 = residual.cascade[0] / rhs.cascade[0];
        residual = residual - td_cascade(q2) * rhs;

        double q3 = residual.cascade[0] / rhs.cascade[0];

        // renorm4 leaves q0..q2 normalized and non-overlapping; q3 is absorbed
        expansion_ops::renorm4(q0, q1, q2, q3);

        floatcascade<3> result_cascade;
        result_cascade[0] = q0;
        result_cascade[1] = q1;
        result_cascade[2] = q2;

        *this = result_cascade;
        return *this;
    }

    // Compound assignment with double
    CONSTEXPRESSION td_cascade& operator+=(double rhs) noexcept { return *this += td_cascade(rhs); }
    CONSTEXPRESSION td_cascade& operator-=(double rhs) noexcept { return *this -= td_cascade(rhs); }
    CONSTEXPRESSION td_cascade& operator*=(double rhs) noexcept { return *this *= td_cascade(rhs); }
    CONSTEXPRESSION td_cascade& operator/=(double rhs) noexcept { return *this /= td_cascade(rhs); }

    // modifiers
    constexpr void clear()                                         noexcept { cascade.clear(); }
    constexpr void setzero()                                       noexcept { cascade.clear(); }
    constexpr void setinf(bool sign = true)                        noexcept { cascade.clear(); cascade[0] = (sign ? -INFINITY : INFINITY); }
    constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING)       noexcept { cascade.clear(); cascade[0] = (NaNType == NAN_TYPE_SIGNALLING ? std::numeric_limits<double>::signaling_NaN() : std::numeric_limits<double>::quiet_NaN()); }
    constexpr void setsign(bool sign = true)                       noexcept {
        if (sign && cascade[0] > 0.0) {
            cascade[0] = -cascade[0];
            cascade[1] = -cascade[1];
            cascade[2] = -cascade[2];
        }
    }
    constexpr void set(double high, double mid, double low)        noexcept { cascade[0] = high, cascade[1] = mid, cascade[2] = low; }
    constexpr void setbit(unsigned index, bool b = true) noexcept {
        if (index < 64) {  // set bit in lower limb
            sw::universal::setbit(cascade[2], index, b);
        } else if (index < 128) {  // set bit in middle limb
            sw::universal::setbit(cascade[1], index - 64, b);
        } else if (index < 192) {  // set bit in upper limb
            sw::universal::setbit(cascade[0], index - 128, b);
        } else {
            // NOP if index out of bounds
        }
    }
    constexpr void setbits(uint64_t value) noexcept {
        cascade[0] = static_cast<double>(value);
        cascade[1] = 0.0;
        cascade[2] = 0.0;
    }

    // argument is not protected for speed
    constexpr double operator[](size_t index) const { return cascade[index]; }
    constexpr double& operator[](size_t index) { return cascade[index]; }

    // create specific number system values of interest
    // the largest normalized expansion: DBL_MAX, then each limb DBL_MAX * 2^-54k, the largest
    // double below half an ulp of the one before (#1882)
    constexpr td_cascade& maxpos() noexcept {
        cascade[0] = 0x1.fffffffffffffp+1023;
        cascade[1] = 0x1.fffffffffffffp+969;
        cascade[2] = 0x1.fffffffffffffp+915;
        return *this;
    }
    constexpr td_cascade& minpos() noexcept {
        cascade[0] = std::numeric_limits<double>::min();
        cascade[1] = cascade[2] = 0.0;
        return *this;
    }
    constexpr td_cascade& zero() noexcept {
        // the zero value
        clear();
        return *this;
    }
    constexpr td_cascade& minneg() noexcept {
        cascade[0] = -std::numeric_limits<double>::min();
        cascade[1] = cascade[2] = 0.0;
        return *this;
    }
    constexpr td_cascade& maxneg() noexcept {
        cascade[0] = -0x1.fffffffffffffp+1023;
        cascade[1] = -0x1.fffffffffffffp+969;
        cascade[2] = -0x1.fffffffffffffp+915;
        return *this;
    }

    td_cascade& assign(const std::string& txt) {
        td_cascade v;
        if (parse(txt, v)) *this = v;
        return *this; // Is this what we want? when the string is not valid, keep the current value?
    }

    // selectors
    constexpr bool iszero()   const noexcept { return cascade.iszero(); }
    constexpr bool isone()    const noexcept { return cascade.isone(); }
    constexpr bool ispos()    const noexcept { return cascade.ispos(); }
    constexpr bool isneg()    const noexcept { return cascade.isneg(); }
    BIT_CAST_CONSTEXPR bool isnan(int NaNType = NAN_TYPE_EITHER)  const noexcept {
        bool negative = isneg();
        int nan_type;
        bool isNaN = checkNaN(cascade[0], nan_type);
        bool isNegNaN = isNaN && negative;
        bool isPosNaN = isNaN && !negative;
        return (NaNType == NAN_TYPE_EITHER ? (isNegNaN || isPosNaN) :
            (NaNType == NAN_TYPE_SIGNALLING ? isNegNaN :
                (NaNType == NAN_TYPE_QUIET ? isPosNaN : false)));
    }
    BIT_CAST_CONSTEXPR bool isinf(int InfType = INF_TYPE_EITHER)  const noexcept {
        bool negative = isneg();
        int inf_type;
        bool isInf = checkInf(cascade[0], inf_type);
        bool isNegInf = isInf && negative;
        bool isPosInf = isInf && !negative;
        return (InfType == INF_TYPE_EITHER ? (isNegInf || isPosInf) :
            (InfType == INF_TYPE_NEGATIVE ? isNegInf :
                (InfType == INF_TYPE_POSITIVE ? isPosInf : false)));
    }
    // normal, subnormal or zero, but not infinite or NaN:
    BIT_CAST_CONSTEXPR bool isfinite() const noexcept {
        //return std::isfinite(hi); with C++23 std::isfinite is constexpr and can replace the code below
        return (!isnan() && !isinf());
    }

    constexpr int  sign()          const noexcept { return cascade.sign(); }
    constexpr bool signbit()       const noexcept { return cascade.sign() < 0; }
    constexpr int  scale()         const noexcept { return cascade.scale(); }
    constexpr int  exponent()      const noexcept { return cascade.scale(); }


protected:
    // HELPER methods

    constexpr td_cascade& convert_signed(int64_t v) noexcept {
        // every 64-bit integer exactly, in two limbs: double(v) alone dropped the low bits (#2205)
        const integer_split_limbs r = split_signed_integer(v);
        cascade.set(r.high);
        cascade[1] = r.low;
        return *this;
    }

    constexpr td_cascade& convert_unsigned(uint64_t v) noexcept {
        // every 64-bit integer exactly, in two limbs: double(v) alone dropped the low bits (#2205)
        const integer_split_limbs r = split_unsigned_integer(v);
        cascade.set(r.high);
        cascade[1] = r.low;
        return *this;
    }

    // no need to SFINAE this as it is an internal method that we ONLY call when we know the argument type is a native float
    constexpr td_cascade& convert_ieee754(float v) noexcept {
        cascade.set(static_cast<double>(v));
        return *this;
    }
    constexpr td_cascade& convert_ieee754(double v) noexcept {
        cascade.set(static_cast<double>(v));
        return *this;
    }
#if LONG_DOUBLE_SUPPORT
    td_cascade& convert_ieee754(long double v) {
        volatile long double truncated = static_cast<long double>(double(v));
        volatile double remainder = static_cast<double>(v - truncated);
        cascade[0] = static_cast<double>(truncated);
        cascade[1] = remainder;
        cascade[2] = 0.0;
        return *this;
    }
#endif

    // (convert_to_unsigned_impl / convert_to_signed_impl moved up next to the
    // conversion operators that call them, so the constexpr call chain is
    // fully resolved at the point of declaration.  The old int64_t-cast
    // helpers had two bugs: they ignored cascade[2] and could trigger UB
    // per C++20 [conv.fpint] for unnormalized inputs.)

public:
    // Decimal conversion - delegates to floatcascade base class
    std::string to_string(
        std::streamsize precision = 7,
        std::streamsize width = 15,
        bool fixed = false,
        bool scientific = true,
        bool internal = false,
        bool left = false,
        bool showpos = false,
        bool uppercase = false,
        char fill = ' ',
        bool showpoint = false
    ) const {
        return cascade.to_string(precision, width, fixed, scientific, internal, left, showpos, uppercase, fill, showpoint);
    }

private:
    // Stream output - uses to_string with formatting extraction
};

//////////////////////////////////////////////////////////////////////////////////////////////////////
// td_cascade - td_cascade binary arithmetic operators

constexpr td_cascade operator+(const td_cascade& lhs, const td_cascade& rhs) {
    td_cascade sum = lhs;
    sum += rhs;
    return sum;
}

constexpr td_cascade operator-(const td_cascade& lhs, const td_cascade& rhs) {
    td_cascade diff = lhs;
    diff -= rhs;
    return diff;
}

constexpr td_cascade operator*(const td_cascade& lhs, const td_cascade& rhs) {
    td_cascade mul = lhs;
    mul *= rhs;
    return mul;
}

constexpr td_cascade operator/(const td_cascade& lhs, const td_cascade& rhs) {
    td_cascade div = lhs;
    div /= rhs;
    return div;
}

// td_cascade-double mixed operations
constexpr td_cascade operator+(const td_cascade& lhs, double rhs) { return operator+(lhs, td_cascade(rhs)); }
constexpr td_cascade operator-(const td_cascade& lhs, double rhs) { return operator-(lhs, td_cascade(rhs)); }
constexpr td_cascade operator*(const td_cascade& lhs, double rhs) { return operator*(lhs, td_cascade(rhs)); }
constexpr td_cascade operator/(const td_cascade& lhs, double rhs) { return operator/(lhs, td_cascade(rhs)); }

// double-td_cascade mixed operations
constexpr td_cascade operator+(double lhs, const td_cascade& rhs) { return operator+(td_cascade(lhs), rhs); }
constexpr td_cascade operator-(double lhs, const td_cascade& rhs) { return operator-(td_cascade(lhs), rhs); }
constexpr td_cascade operator*(double lhs, const td_cascade& rhs) { return operator*(td_cascade(lhs), rhs); }
constexpr td_cascade operator/(double lhs, const td_cascade& rhs) { return operator/(td_cascade(lhs), rhs); }

// Comparison operators
constexpr bool operator==(const td_cascade& lhs, const td_cascade& rhs) {
    return lhs[0] == rhs[0] && lhs[1] == rhs[1] && lhs[2] == rhs[2];
}

constexpr bool operator!=(const td_cascade& lhs, const td_cascade& rhs) {
    return !(lhs == rhs);
}

constexpr bool operator<(const td_cascade& lhs, const td_cascade& rhs) {
    // a lower limb is compared only when the limbs above are equal: an unordered (NaN) pair returns
    // false, so NaN stays unordered against a value with nonzero lower limbs (#2227)
    if (lhs[0] < rhs[0]) return true;
    if (!(lhs[0] == rhs[0])) return false;
    if (lhs[1] < rhs[1]) return true;
    if (!(lhs[1] == rhs[1])) return false;
    return lhs[2] < rhs[2];
}

constexpr bool operator>(const td_cascade& lhs, const td_cascade& rhs) {
    return rhs < lhs;
}

constexpr bool operator<=(const td_cascade& lhs, const td_cascade& rhs) {
    // NOT !operator>: that returns true for unordered (NaN) operands. Use
    // operator< || operator== so NaN comparisons stay unordered (per #797).
    return operator<(lhs, rhs) || operator==(lhs, rhs);
}

constexpr bool operator>=(const td_cascade& lhs, const td_cascade& rhs) {
    return operator>(lhs, rhs) || operator==(lhs, rhs);
}

// Comparison with double
constexpr bool operator==(const td_cascade& lhs, double rhs) { return lhs == td_cascade(rhs); }
constexpr bool operator!=(const td_cascade& lhs, double rhs) { return lhs != td_cascade(rhs); }
constexpr bool operator<(const td_cascade& lhs, double rhs) { return lhs < td_cascade(rhs); }
constexpr bool operator>(const td_cascade& lhs, double rhs) { return lhs > td_cascade(rhs); }
constexpr bool operator<=(const td_cascade& lhs, double rhs) { return operator<(lhs, td_cascade(rhs)) || operator==(lhs, td_cascade(rhs)); }
constexpr bool operator>=(const td_cascade& lhs, double rhs) { return operator>(lhs, td_cascade(rhs)) || operator==(lhs, td_cascade(rhs)); }

constexpr bool operator==(double lhs, const td_cascade& rhs) { return td_cascade(lhs) == rhs; }
constexpr bool operator!=(double lhs, const td_cascade& rhs) { return td_cascade(lhs) != rhs; }
constexpr bool operator<(double lhs, const td_cascade& rhs) { return td_cascade(lhs) < rhs; }
constexpr bool operator>(double lhs, const td_cascade& rhs) { return td_cascade(lhs) > rhs; }
constexpr bool operator<=(double lhs, const td_cascade& rhs) { return operator<(td_cascade(lhs), rhs) || operator==(td_cascade(lhs), rhs); }
constexpr bool operator>=(double lhs, const td_cascade& rhs) { return operator>(td_cascade(lhs), rhs) || operator==(td_cascade(lhs), rhs); }


// standard attribute function overloads

inline bool signbit(const td_cascade& a) {
    return std::signbit(a[0]);
}

// pow() is defined in math/functions/pow.hpp

inline td_cascade reciprocal(const td_cascade& a) {
    return td_cascade(1.0) / a;
}

// Square function - delegates to floatcascade implementation
inline td_cascade sqr(const td_cascade& a) {
    floatcascade<3> fc = a;
    return td_cascade(sqr(fc));
}

// Round to Nearest integer
inline td_cascade nint(const td_cascade& a) {
    double hi = nint(a[0]);
    double mid, lo;

    if (hi == a[0]) {
        // High word is an integer already. Round the middle word.
        mid = nint(a[1]);

        if (mid == a[1]) {
            // Middle word is also an integer. Round the low word.
            lo = nint(a[2]);
            // Renormalize
            double t;
            hi = quick_two_sum(hi, mid, t);
            mid = quick_two_sum(t, lo, lo);
            hi = quick_two_sum(hi, mid, mid);
        } else {
            // Middle word is not an integer
            lo = 0.0;
            if (std::abs(mid - a[1]) == 0.5 && a[2] < 0.0) {
                mid -= 1.0;  // Break tie using low word
            }
            hi = quick_two_sum(hi, mid, mid);
        }
    } else {
        // High word is not an integer
        mid = 0.0;
        lo = 0.0;
        if (std::abs(hi - a[0]) == 0.5 && a[1] < 0.0) {
            hi -= 1.0;  // Break tie using middle word
        }
    }

    return td_cascade(hi, mid, lo);
}

// Note: add/sub/mul/div helper functions with (double, double) signatures
// have been removed to avoid namespace pollution when multiple cascade types
// are included together. Use operators or constructors instead:
//   td_cascade(a) + td_cascade(b)  instead of  add(a, b)

// sqrt() is defined in math/functions/sqrt.hpp

// Decimal string parsing - delegates to floatcascade base class for full precision
inline bool parse(const std::string& number, td_cascade& value) {
    // Detect nan / inf / infinity tokens (case-insensitive, optional sign)
    // before delegating to floatcascade -- the cascade digit-loop would
    // otherwise reject any alphabetic character outright.
    {
        const char* p = number.c_str();
        while (std::isspace(static_cast<unsigned char>(*p))) ++p;
        std::string t;
        for (const char* q = p; *q; ++q) {
            t.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(*q))));
        }
        bool negative = !t.empty() && t.front() == '-';
        std::string body = t;
        if (!body.empty() && (body.front() == '+' || body.front() == '-')) body.erase(0, 1);
        if (body == "nan") {
            value.setnan(NAN_TYPE_QUIET);
            return true;
        }
        if (body == "inf" || body == "infinity") {
            value.setinf(negative);
            return true;
        }
    }
    // Delegates to floatcascade base class for full precision parsing
    floatcascade<3> temp_cascade;
    if (temp_cascade.parse(number)) {
        value = td_cascade(temp_cascade);
        return true;
    }
    return false;
}


//////////////////////////////////////////////////////////////////////////////////////////////////////
// td_cascade constants

constexpr int tdc_max_precision = 159;  // in bits (53*3)

// simple constants
constexpr td_cascade tdc_third(0.33333333333333331, 1.8503717077085941e-17, 0.0);
constexpr double tdc_eps = 1.21437276958060737e-47;  // 2^-156 (approximate epsilon for triple-double)

//////////////////////////////////////////////////////////////////////////////////////////////////////
// td_cascade - integer operators (#2227)
// An integer operand converts exactly, through the 64-bit integer constructors (#2205): the double
// overloads rounded an integer past 2^53 first, so td_cascade(2^53 + 1) == 2^53 + 1 was false. An exact
// match, so td_cascade == 0 still chooses these over the double overloads without ambiguity.
template<std::integral Integer>
constexpr td_cascade td_cascade_from_integer(Integer v) {
	if constexpr (sizeof(Integer) > 8) return wide_integer_to_multidouble<td_cascade>(v);   // __int128 (#2259)
	else if constexpr (std::is_signed_v<Integer>) return td_cascade(static_cast<long long>(v));
	else return td_cascade(static_cast<unsigned long long>(v));
}

template<std::integral Integer> constexpr bool operator==(const td_cascade& lhs, Integer rhs) { return lhs == td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator!=(const td_cascade& lhs, Integer rhs) { return lhs != td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator< (const td_cascade& lhs, Integer rhs) { return lhs <  td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator> (const td_cascade& lhs, Integer rhs) { return lhs >  td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator<=(const td_cascade& lhs, Integer rhs) { return lhs <= td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator>=(const td_cascade& lhs, Integer rhs) { return lhs >= td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator==(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) == rhs; }
template<std::integral Integer> constexpr bool operator!=(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) != rhs; }
template<std::integral Integer> constexpr bool operator< (Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) <  rhs; }
template<std::integral Integer> constexpr bool operator> (Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) >  rhs; }
template<std::integral Integer> constexpr bool operator<=(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) <= rhs; }
template<std::integral Integer> constexpr bool operator>=(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) >= rhs; }

template<std::integral Integer> constexpr td_cascade operator+(const td_cascade& lhs, Integer rhs) { return lhs + td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade operator-(const td_cascade& lhs, Integer rhs) { return lhs - td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade operator*(const td_cascade& lhs, Integer rhs) { return lhs * td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade operator/(const td_cascade& lhs, Integer rhs) { return lhs / td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade operator+(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) + rhs; }
template<std::integral Integer> constexpr td_cascade operator-(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) - rhs; }
template<std::integral Integer> constexpr td_cascade operator*(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) * rhs; }
template<std::integral Integer> constexpr td_cascade operator/(Integer lhs, const td_cascade& rhs) { return td_cascade_from_integer(lhs) / rhs; }

template<std::integral Integer> constexpr td_cascade& operator+=(td_cascade& lhs, Integer rhs) { return lhs += td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade& operator-=(td_cascade& lhs, Integer rhs) { return lhs -= td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade& operator*=(td_cascade& lhs, Integer rhs) { return lhs *= td_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr td_cascade& operator/=(td_cascade& lhs, Integer rhs) { return lhs /= td_cascade_from_integer(rhs); }


} // namespace sw::universal
