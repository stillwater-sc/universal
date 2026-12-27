#pragma once
// dd_cascade_impl.hpp: implementation of double-double using floatcascade<2>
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
inline bool signbit(const class dd_cascade&);
constexpr dd_cascade operator-(const dd_cascade&, const dd_cascade&);
constexpr dd_cascade operator*(const dd_cascade&, const dd_cascade&);
constexpr bool       operator==(const dd_cascade&, const dd_cascade&);
constexpr bool       operator<(const dd_cascade&, const dd_cascade&);
constexpr bool       operator>=(const dd_cascade&, const dd_cascade&);
inline dd_cascade abs(const dd_cascade&);
inline dd_cascade pow(const dd_cascade&, const dd_cascade&);
inline dd_cascade pown(const dd_cascade&, int);
inline dd_cascade frexp(const dd_cascade&, int*);
inline dd_cascade ldexp(const dd_cascade&, int);
inline bool parse(const std::string&, dd_cascade&);

// Double-Double (dd_cascade) number system using floatcascade<2>
//
// This is a modernized implementation using the floatcascade framework.
// It provides the same functionality as the classic dd type but with:
// - Unified implementation with td/qd via floatcascade
// - Fortified error-free transformations with volatile modifiers
// - Compatible API with classic dd (high(), low() accessors)
//
// Features ported from classic dd via floatcascade base class:
// - OK Full to_string() with formatting support (via floatcascade)
// - OK Robust parse() for decimal strings (via floatcascade)
//
// TODO: Port remaining features from classic dd:
// - Advanced mathematical functions (sqrt, exp, log, trig)
// - Optimized special cases

// forward reference: operator/= forms its residual with a fused multiply-add,
// the way classic dd does, and fma is defined after the class
class dd_cascade;
constexpr dd_cascade fma(const dd_cascade&, const dd_cascade&, const dd_cascade&);

class dd_cascade {
private:
    floatcascade<2> cascade;

public:
    static constexpr unsigned nbits = 128;
    static constexpr unsigned es = 11;
    static constexpr unsigned fbits = 106; // number of fraction digits
    // exponent characteristics are the same as native double precision floating-point
    static constexpr int      EXP_BIAS = ((1 << (es - 1u)) - 1l);
    static constexpr int      MAX_EXP = (es == 1) ? 1 : ((1 << es) - EXP_BIAS - 1);
    static constexpr int      MIN_EXP_NORMAL = 1 - EXP_BIAS;
    static constexpr int      MIN_EXP_SUBNORMAL = 1 - EXP_BIAS - int(fbits); // the scale of smallest ULP

    // this is debug infrastructure: TODO: remove when decimal conversion is solved reliably
	static constexpr bool bTraceDecimalConversion = false;
	static constexpr bool bTraceDecimalRounding   = false;

    // Constructors

    /// trivial constructor
    dd_cascade() = default;

    dd_cascade(const dd_cascade&) = default;
    dd_cascade(dd_cascade&&) = default;

    // decorated constructors
    explicit constexpr dd_cascade(const floatcascade<2>& fc) : cascade(fc) {}

    // converting constructors
    dd_cascade(const std::string& stringRep) : cascade{} { assign(stringRep); }

    // specific value constructor
    constexpr dd_cascade(const SpecificValue code) noexcept : cascade{} {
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
        case SpecificValue::nar: // approximation as dds don't have a NaR
        case SpecificValue::qnan:
            setnan(NAN_TYPE_QUIET);
            break;
        case SpecificValue::snan:
            setnan(NAN_TYPE_SIGNALLING);
            break;
        }
    }

    // raw limb constructor: no argument checking, arguments need to be properly aligned
    constexpr dd_cascade(float h)                noexcept : cascade{} { cascade[0] = h; }
    // C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
    // carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
    template<stdfloat_type Real>
    constexpr dd_cascade(Real v) noexcept : dd_cascade(static_cast<stdfloat_carrier_t<Real>>(v)) {}
    template<stdfloat_type Real>
    constexpr dd_cascade& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
    template<stdfloat_type Real> requires stdfloat_convertible<dd_cascade, Real, true>
    explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
    constexpr dd_cascade(double h)               noexcept : cascade{} { cascade[0] = h; }
    constexpr dd_cascade(double h, double l)     noexcept : cascade{} { cascade[0] = h; cascade[1] = l; }

    // initializers for native types
    constexpr dd_cascade(signed char iv)         noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(short iv)               noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(int iv)                 noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(long iv)                noexcept : cascade{} { convert_signed(iv); }   // exact past 2^53 (#2205)
    constexpr dd_cascade(long long iv)           noexcept : cascade{} { convert_signed(iv); }   // exact past 2^53 (#2205)
    constexpr dd_cascade(char iv)                noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(unsigned short iv)      noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(unsigned int iv)        noexcept : cascade{} { cascade[0] = static_cast<double>(iv); }
    constexpr dd_cascade(unsigned long iv)       noexcept : cascade{} { convert_unsigned(iv); }   // exact past 2^53 (#2205)
    constexpr dd_cascade(unsigned long long iv)  noexcept : cascade{} { convert_unsigned(iv); }   // exact past 2^53 (#2205)

    // assignment operators for native types
    constexpr dd_cascade& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
    constexpr dd_cascade& operator=(short rhs)              noexcept { return convert_signed(rhs); }
    constexpr dd_cascade& operator=(int rhs)                noexcept { return convert_signed(rhs); }
    constexpr dd_cascade& operator=(long rhs)               noexcept { return convert_signed(rhs); }
    constexpr dd_cascade& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
    constexpr dd_cascade& operator=(unsigned char rhs)      noexcept { return convert_unsigned(rhs); }
    constexpr dd_cascade& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
    constexpr dd_cascade& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
    constexpr dd_cascade& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
    constexpr dd_cascade& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
    constexpr dd_cascade& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
    constexpr dd_cascade& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

private:
    // Helper templates used by the conversion operators below.  Defined before
    // the operators so the constexpr call chain is fully resolved at the point
    // of operator declaration (clang requires this; gcc is more permissive).
    //
    // Limb-separated truncation toward zero (see #727 / dd_impl.hpp): produces
    // exact integer values across the dd_cascade's full 106-bit range on every
    // platform, regardless of long-double width (long double maps to double on
    // MSVC, ARM, most macOS).
    template<typename Unsigned>
    constexpr Unsigned convert_to_unsigned_impl() const noexcept {
        const double hi = cascade[0];
        const double lo = cascade[1];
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
            // Defensive: an unnormalized dd_cascade (constructed via the raw
            // two-limb constructor) could carry a huge negative lo; saturate
            // before casting to avoid UB per C++20 [conv.fpint].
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
            // Saturate if lo is out of Unsigned range (defensive against
            // unnormalized dd_cascade -- normalized dd has |lo| <= ulp(hi)/2).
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
            // Saturate if |lo| is out of Unsigned range; the dd_cascade
            // value is far below 0, clamp to 0.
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
        const double lo = cascade[1];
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
            // Defensive: an unnormalized dd_cascade can carry a huge
            // negative lo; saturate before casting to avoid UB per C++20
            // [conv.fpint].  |lo| above signed_max means dd is far below
            // signed_min -- saturate.
            if (abs_lo >= signed_max_d) return (std::numeric_limits<Signed>::min)();
            Signed abs_lo_int = static_cast<Signed>(abs_lo);
            double abs_lo_frac = abs_lo - static_cast<double>(abs_lo_int);
            Signed result = (std::numeric_limits<Signed>::max)();
            if (abs_lo_frac == 0.0) return result - (abs_lo_int - 1);
            return result - abs_lo_int;
        }
        if (hi < signed_min_d) return (std::numeric_limits<Signed>::min)();

        Signed hi_int = static_cast<Signed>(hi);
        // Saturate if lo is out of Signed range; defensive against
        // unnormalized dd_cascade.  Normalized dd has |lo| <= ulp(hi)/2
        // so this never triggers for valid inputs.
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
    // through floatcascade::to_double(), as td_cascade and qd_cascade: the limb sum made -0 into +0,
    // since (-0) + (+0) is +0 (#2238)
    explicit constexpr operator float()                 const noexcept { return cascade.to_float(); }
    explicit constexpr operator double()                const noexcept { return cascade.to_double(); }

    dd_cascade& operator=(const dd_cascade&) = default;
    dd_cascade& operator=(dd_cascade&&) = default;

    // Assignment from floatcascade
    constexpr dd_cascade& operator=(const floatcascade<2>& fc) {
        cascade = fc;
        return *this;
    }

    // Extract floatcascade
    constexpr const floatcascade<2>& get_cascade() const { return cascade; }
    constexpr operator floatcascade<2>() const { return cascade; }

    // Classic dd API compatibility: high() and low() accessors
    constexpr double high() const { return cascade[0]; }
    constexpr double low() const { return cascade[1]; }
    constexpr double& high() { return cascade[0]; }
    constexpr double& low() { return cascade[1]; }

    // Arithmetic operations

	constexpr dd_cascade operator-() const noexcept {
		floatcascade<2> neg;
		neg[0] = -cascade[0];
		neg[1] = -cascade[1];
		return dd_cascade(neg);
	}

    // Compound assignment operators
    CONSTEXPRESSION dd_cascade& operator+=(const dd_cascade& rhs) noexcept {
		cascade = expansion_ops::add_expansions(cascade, rhs.cascade);
        return *this;
    }

    CONSTEXPRESSION dd_cascade& operator-=(const dd_cascade& rhs) noexcept {
		floatcascade<2> neg_rhs;
		neg_rhs[0] = -rhs.cascade[0];
		neg_rhs[1] = -rhs.cascade[1];

		cascade = expansion_ops::add_expansions(cascade, neg_rhs);
		return *this;
    }

    CONSTEXPRESSION dd_cascade& operator*=(const dd_cascade& rhs) noexcept {
		*this = expansion_ops::multiply_cascades(cascade, rhs.cascade);
        return *this;
    }

    CONSTEXPRESSION dd_cascade& operator/=(const dd_cascade& rhs) noexcept {
		if (isnan())
			return *this;
		if (rhs.isnan())
			return *this = rhs;
		if (rhs.isinf()) {
			if (isinf())
				return *this = dd_cascade(SpecificValue::qnan);
			cascade[0] = (cascade.isneg() == rhs.cascade.isneg()) ? 0.0 : -0.0;
			cascade[1] = 0.0;
			return *this;
		}
		if (rhs.iszero()) {
			if (iszero()) {
				*this = dd_cascade(SpecificValue::qnan);
			} else {
				// Determine sign of result.  At runtime use std::copysign;
				// during constant evaluation use std::bit_cast to extract
				// the IEEE-754 sign bit so -0.0 carries through correctly
				// (per #727).
				int sA, sB;
				if (std::is_constant_evaluated()) {
					sA = (std::bit_cast<std::uint64_t>(cascade[0])     >> 63) ? -1 : 1;
					sB = (std::bit_cast<std::uint64_t>(rhs.cascade[0]) >> 63) ? -1 : 1;
				}
				else {
					sA = (std::copysign(1.0, cascade[0])     < 0.0) ? -1 : 1;
					sB = (std::copysign(1.0, rhs.cascade[0]) < 0.0) ? -1 : 1;
				}
				*this = dd_cascade((sA == sB) ? SpecificValue::infpos : SpecificValue::infneg);
			}
			return *this;
		}

		// Long division, one quotient digit at a time: each digit is the leading
		// component of the running residual divided by the leading component of
		// the divisor, and the residual is then reduced by that digit's product.
		//
		// A 2-component result needs THREE digits, not two. The third carries no
		// weight of its own - it is discarded - but three_sum needs it to round
		// the second component, exactly as the direct dd::operator/= does.
		// Computing only two left that component unrounded, which measured
		// 2.21 ulps of 2^-106 against an exact oracle where dd measures 0.47.
		// The residual is formed with a fused multiply-add rather than a separate
		// multiply and subtract, which is what classic dd does here: the fused
		// form rounds once instead of twice, and that difference is visible at
		// this width (0.47 ulps of 2^-106 against 0.67 for the unfused chain).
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
			return *this;
		}
		dd_cascade residual = fma(dd_cascade(-q0), rhs, *this);

		double q1 = residual.cascade[0] / rhs.cascade[0];
		residual = fma(dd_cascade(-q1), rhs, residual);

		double q2 = residual.cascade[0] / rhs.cascade[0];

		// three_sum leaves q0, q1 normalized and non-overlapping; q2 is absorbed
		expansion_ops::three_sum(q0, q1, q2);

		floatcascade<2> result_cascade;
		result_cascade[0] = q0;
		result_cascade[1] = q1;

		*this = result_cascade;
        return *this;
    }

    // Compound assignment with double
    CONSTEXPRESSION dd_cascade& operator+=(double rhs) noexcept { return *this += dd_cascade(rhs); }
    CONSTEXPRESSION dd_cascade& operator-=(double rhs) noexcept { return *this -= dd_cascade(rhs); }
    CONSTEXPRESSION dd_cascade& operator*=(double rhs) noexcept { return *this *= dd_cascade(rhs); }
    CONSTEXPRESSION dd_cascade& operator/=(double rhs) noexcept { return *this /= dd_cascade(rhs); }

    // modifiers
    constexpr void clear()                                         noexcept { cascade.clear(); }
    constexpr void setzero()                                       noexcept { cascade.clear(); }
    constexpr void setinf(bool sign = true)                        noexcept { cascade.clear(); cascade[0] = (sign ? -INFINITY : INFINITY); }
    constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING)       noexcept { cascade.clear(); cascade[0] = (NaNType == NAN_TYPE_SIGNALLING ? std::numeric_limits<double>::signaling_NaN() : std::numeric_limits<double>::quiet_NaN()); }
    constexpr void setsign(bool sign = true)                       noexcept {
        if (sign && cascade[0] > 0.0) {
            cascade[0] = -cascade[0];
            cascade[1] = -cascade[1];
        }
    }
    constexpr void set(double high, double low)                    noexcept { cascade[0] = high; cascade[1] = low; }
	constexpr void setbit(unsigned index, bool b = true) noexcept {
		if (index < 64) {  // set bit in lower limb
			sw::universal::setbit(cascade[1], index, b);
		} else if (index < 128) {  // set bit in upper limb
			sw::universal::setbit(cascade[0], index - 64, b);
		} else {
			// NOP if index out of bounds
		}
	}
	constexpr void setbits(uint64_t value) noexcept {
		cascade[0] = static_cast<double>(value);
		cascade[1] = 0.0;
	}

    // argument is not protected for speed
    constexpr double operator[](size_t index) const { return cascade[index]; }
    constexpr double& operator[](size_t index) { return cascade[index]; }

    // create specific number system values of interest
    // the largest normalized expansion: DBL_MAX, then each limb DBL_MAX * 2^-54k, the largest
    // double below half an ulp of the one before (#1882)
    constexpr dd_cascade& maxpos() noexcept {
        cascade[0] = 0x1.fffffffffffffp+1023;
        cascade[1] = 0x1.fffffffffffffp+969;
        return *this;
    }
    constexpr dd_cascade& minpos() noexcept {
        cascade[0] = std::numeric_limits<double>::min();
        cascade[1] = 0.0;
        return *this;
    }
    constexpr dd_cascade& zero() noexcept {
        // the zero value
        clear();
        return *this;
    }
    constexpr dd_cascade& minneg() noexcept {
        cascade[0] = -std::numeric_limits<double>::min();
        cascade[1] = 0.0;
        return *this;
    }
    constexpr dd_cascade& maxneg() noexcept {
        cascade[0] = -0x1.fffffffffffffp+1023;
        cascade[1] = -0x1.fffffffffffffp+969;
        return *this;
    }

    dd_cascade& assign(const std::string& txt) {
        dd_cascade v;
        if (parse(txt, v)) *this = v;
        return *this; // Is this what we want? when the string is not valid, keep the current value?
    }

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
        return (!isnan() && !isinf());
    }

    constexpr int  sign()     const noexcept { return cascade.sign(); }
    constexpr bool signbit()  const noexcept { return cascade.sign() < 0; }
    constexpr int  scale()    const noexcept { return cascade.scale(); }
	constexpr int  exponent() const noexcept { return cascade.scale(); }  // alias for scale()

protected:
    // HELPER methods

    constexpr dd_cascade& convert_signed(int64_t v) noexcept {
        // every 64-bit integer exactly, in two limbs: double(v) alone dropped the low bits (#2205)
        const integer_split_limbs r = split_signed_integer(v);
        cascade.set(r.high);
        cascade[1] = r.low;
        return *this;
    }

    constexpr dd_cascade& convert_unsigned(uint64_t v) noexcept {
        // every 64-bit integer exactly, in two limbs: double(v) alone dropped the low bits (#2205)
        const integer_split_limbs r = split_unsigned_integer(v);
        cascade.set(r.high);
        cascade[1] = r.low;
        return *this;
    }

    // no need to SFINAE this as it is an internal method that we ONLY call when we know the argument type is a native float
    constexpr dd_cascade& convert_ieee754(float v) noexcept {
        cascade.set(static_cast<double>(v));
        return *this;
    }
    constexpr dd_cascade& convert_ieee754(double v) noexcept {
        cascade.set(static_cast<double>(v));
        return *this;
    }
#if LONG_DOUBLE_SUPPORT
    dd_cascade& convert_ieee754(long double v) {
        volatile long double truncated = static_cast<long double>(double(v));
        volatile double remainder = static_cast<double>(v - truncated);
        cascade[0] = static_cast<double>(truncated);
        cascade[1] = remainder;
        return *this;
    }
#endif

    // (convert_to_unsigned_impl / convert_to_signed_impl moved up next to the
    // conversion operators that call them, so the constexpr call chain is
    // fully resolved at the point of declaration.)

    // Stream output - uses floatcascade-based to_string with proper formatting
};

////////////////////////  precomputed constants of note  /////////////////////////////////

constexpr int ddc_max_precision = 106;  // in bits

// simple constants
constexpr dd_cascade ddc_third(0.33333333333333331, 1.8503717077085941e-17);

constexpr double     ddc_eps            = 4.93038065763132e-32;     // 2^-104
constexpr double     ddc_min_normalized = 2.0041683600089728e-292;  // = 2^(-1022 + 53)
constexpr dd_cascade ddc_max(1.79769313486231570815e+308, 9.97920154767359795037e+291);
constexpr dd_cascade ddc_safe_max(1.7976931080746007281e+308, 9.97920154767359795037e+291);

// precomputed double-double constants courtesy of Universal constants generator
// Author: Theodore Omtzigt
constexpr dd_cascade ddc_one(1.0, 0.0);

//////////////////////////////////////////////////////////////////////////////////////////////////////
// dd_cascade - dd_cascade binary arithmetic operators

constexpr dd_cascade operator+(const dd_cascade& lhs, const dd_cascade& rhs) {
	dd_cascade sum = lhs;
	sum += rhs;
	return sum;
}

constexpr dd_cascade operator-(const dd_cascade& lhs, const dd_cascade& rhs) {
	dd_cascade diff = lhs;
	diff -= rhs;
	return diff;
}

constexpr dd_cascade operator*(const dd_cascade& lhs, const dd_cascade& rhs) {
	dd_cascade mul = lhs;
	mul *= rhs;
	return mul;
}

constexpr dd_cascade operator/(const dd_cascade& lhs, const dd_cascade& rhs) {
	dd_cascade div = lhs;
	div /= rhs;
	return div;
}

// dd_cascade-double mixed operations
constexpr dd_cascade operator+(const dd_cascade& lhs, double rhs) { return operator+(lhs, dd_cascade(rhs)); }
constexpr dd_cascade operator-(const dd_cascade& lhs, double rhs) { return operator-(lhs, dd_cascade(rhs)); }
constexpr dd_cascade operator*(const dd_cascade& lhs, double rhs) { return operator*(lhs, dd_cascade(rhs)); }
constexpr dd_cascade operator/(const dd_cascade& lhs, double rhs) { return operator/(lhs, dd_cascade(rhs)); }

// double-dd_cascade mixed operations
constexpr dd_cascade operator+(double lhs, const dd_cascade& rhs) { return operator+(dd_cascade(lhs), rhs); }
constexpr dd_cascade operator-(double lhs, const dd_cascade& rhs) { return operator-(dd_cascade(lhs), rhs); }
constexpr dd_cascade operator*(double lhs, const dd_cascade& rhs) { return operator*(dd_cascade(lhs), rhs); }
constexpr dd_cascade operator/(double lhs, const dd_cascade& rhs) { return operator/(dd_cascade(lhs), rhs); }

// Comparison operators
constexpr bool operator==(const dd_cascade& lhs, const dd_cascade& rhs) { return lhs[0] == rhs[0] && lhs[1] == rhs[1]; }
constexpr bool operator!=(const dd_cascade& lhs, const dd_cascade& rhs) { return !(lhs == rhs); }
constexpr bool operator< (const dd_cascade& lhs, const dd_cascade& rhs) {
    // a lower limb is compared only when the limbs above are equal: an unordered (NaN) pair returns
    // false, so NaN stays unordered against a value with nonzero lower limbs (#2227)
    if (lhs[0] < rhs[0]) return true;
    if (!(lhs[0] == rhs[0])) return false;
    return lhs[1] < rhs[1];
}
constexpr bool operator> (const dd_cascade& lhs, const dd_cascade& rhs) {
    return rhs < lhs;
}
constexpr bool operator<=(const dd_cascade& lhs, const dd_cascade& rhs) {
    // NOT !operator>: that returns true for unordered (NaN) operands. Use
    // operator< || operator== so NaN comparisons stay unordered (per #727).
    return operator<(lhs, rhs) || operator==(lhs, rhs);
}
constexpr bool operator>=(const dd_cascade& lhs, const dd_cascade& rhs) {
    return operator>(lhs, rhs) || operator==(lhs, rhs);
}

// Comparison with double
constexpr bool operator==(const dd_cascade& lhs, double rhs) { return lhs == dd_cascade(rhs); }
constexpr bool operator!=(const dd_cascade& lhs, double rhs) { return lhs != dd_cascade(rhs); }
constexpr bool operator< (const dd_cascade& lhs, double rhs) { return lhs < dd_cascade(rhs); }
constexpr bool operator> (const dd_cascade& lhs, double rhs) { return lhs > dd_cascade(rhs); }
constexpr bool operator<=(const dd_cascade& lhs, double rhs) { return operator<(lhs, dd_cascade(rhs)) || operator==(lhs, dd_cascade(rhs)); }
constexpr bool operator>=(const dd_cascade& lhs, double rhs) { return operator>(lhs, dd_cascade(rhs)) || operator==(lhs, dd_cascade(rhs)); }

constexpr bool operator==(double lhs, const dd_cascade& rhs) { return dd_cascade(lhs) == rhs; }
constexpr bool operator!=(double lhs, const dd_cascade& rhs) { return dd_cascade(lhs) != rhs; }
constexpr bool operator< (double lhs, const dd_cascade& rhs) { return dd_cascade(lhs) < rhs; }
constexpr bool operator> (double lhs, const dd_cascade& rhs) { return dd_cascade(lhs) > rhs; }
constexpr bool operator<=(double lhs, const dd_cascade& rhs) { return operator<(dd_cascade(lhs), rhs) || operator==(dd_cascade(lhs), rhs); }
constexpr bool operator>=(double lhs, const dd_cascade& rhs) { return operator>(dd_cascade(lhs), rhs) || operator==(dd_cascade(lhs), rhs); }

// standard attribute function overloads

inline bool signbit(const dd_cascade& a) {
	return std::signbit(a[0]);
}

////////////////////////    math functions   /////////////////////////////////

inline dd_cascade ulp(const dd_cascade& a) {
	double hi{a.high()};
	double lo{a.low()};
	double nlo;
	if (lo == 0.0) {
		nlo                = std::numeric_limits<double>::epsilon() / 2.0;
		int binaryExponent = scale(hi) - 53;
		nlo /= std::pow(2.0, -binaryExponent);
	} else {
		nlo = (hi < 0.0 ? std::nextafter(lo, -INFINITY) : std::nextafter(lo, +INFINITY));
	}
	dd_cascade n(hi, nlo);

	return n - a;
}

inline dd_cascade abs(const dd_cascade& a) {
	double hi = a.high();
	double lo = a.low();
	if (hi < 0) {  // flip the pair with respect to 0
		hi = -hi;
		lo = -lo;
	}
	return dd_cascade(hi, lo);
}

// Round to Nearest integer
inline dd_cascade nint(const dd_cascade& a) {
	double hi = nint(a.high());
	double lo;

	if (hi == a.high()) {
		/* High word is an integer already.  Round the low word.*/
		lo = nint(a.low());

		/* Renormalize. This is needed if x[0] = some integer, x[1] = 1/2.*/
		hi = quick_two_sum(hi, lo, lo);
	} else {
		/* High word is not an integer. */
		lo = 0.0;
		if (std::abs(hi - a.high()) == 0.5 && a.low() < 0.0) {
			/* There is a tie in the high word, consult the low word
			   to break the tie. */
			hi -= 1.0; /* NOTE: This does not cause INEXACT. */
		}
	}

	return dd_cascade(hi, lo);
}

// Note: add/sub/mul/div helper functions with (double, double) signatures
// have been removed to avoid namespace pollution when multiple cascade types
// are included together. Use operators or constructors instead:
//   dd_cascade(a) + dd_cascade(b)  instead of  add(a, b)

// double-double * double, where double is a power of 2
inline dd_cascade mul_pwr2(const dd_cascade& a, double b) {
	return dd_cascade(a.high() * b, a.low() * b);
}

/////////////////////////////////////////////////////////////////////////////
// quad-double operators

// quad-double + double-double
constexpr inline void qd_add(double const a[4], const dd_cascade& b, double s[4]) {
	double t[5];
	s[0] = two_sum(a[0], b.high(), t[0]);  //	s0 - O( 1 ); t0 - O( e )
	s[1] = two_sum(a[1], b.low(), t[1]);   //	s1 - O( e ); t1 - O( e^2 )

	s[1] = two_sum(s[1], t[0], t[0]);  //	s1 - O( e ); t0 - O( e^2 )

	s[2] = a[2];                  //	s2 - O( e^2 )
	three_sum(s[2], t[0], t[1]);  //	s2 - O( e^2 ); t0 - O( e^3 ); t1 = O( e^4 )

	s[3] = two_sum(a[3], t[0], t[0]);  //	s3 - O( e^3 ); t0 - O( e^4 )
	t[0] += t[1];                      //	fl( t0 + t1 ) - accuracy less important

	renorm(s[0], s[1], s[2], s[3], t[0]);
}

// quad-double = double-double * double-double
constexpr inline void qd_mul(const dd_cascade& a, const dd_cascade& b, double p[4]) {
	double p4, p5, p6, p7;

	//	powers of e - 0, 1, 1, 1, 2, 2, 2, 3
	p[0] = two_prod(a.high(), b.high(), p[1]);
	// std::isfinite is not constexpr; is_finite_cx is the constant-evaluation path
	bool p0_finite;
	if (std::is_constant_evaluated()) {
		p0_finite = is_finite_cx(p[0]);
	}
	else {
		p0_finite = std::isfinite(p[0]);
	}
	if (p0_finite) {
		p[2] = two_prod(a.high(), b.low(), p4);
		p[3] = two_prod(a.low(), b.high(), p5);
		p6   = two_prod(a.low(), b.low(), p7);

		//	powers of e - 0, 1, 2, 3, 2, 2, 2, 3
		three_sum(p[1], p[2], p[3]);

		//	powers of e - 0, 1, 2, 3, 2, 3, 4, 3
		three_sum(p4, p5, p6);

		//	powers of e - 0, 1, 2, 3, 3, 3, 4, 3
		p[2] = two_sum(p[2], p4, p4);

		//	powers of e - 0, 1, 2, 3, 4, 5, 4, 3
		three_sum(p[3], p4, p5);

		//	powers of e - 0, 1, 2, 3, 4, 5, 4, 4
		p[3] = two_sum(p[3], p7, p7);

		p4 += (p6 + p7);

		renorm(p[0], p[1], p[2], p[3], p4);
	} else {
		p[1] = p[2] = p[3] = 0.0;
	}
}

constexpr inline dd_cascade fma(const dd_cascade& a, const dd_cascade& b, const dd_cascade& c) {
	double p[4]{};
	qd_mul(a, b, p);
	qd_add(p, c, p);
	p[0] = two_sum(p[0], p[1] + p[2] + p[3], p[1]);
	return dd_cascade(p[0], p[1]);
}

inline dd_cascade sqr(const dd_cascade& a) {
	if (a.isnan())
		return a;

	double p2, p1 = two_sqr(a.high(), p2);
	p2 += 2.0 * a.high() * a.low();
	p2 += a.low() * a.low();

	double s2{0}, s1 = quick_two_sum(p1, p2, s2);
	return dd_cascade(s1, s2);
}

inline dd_cascade reciprocal(const dd_cascade& a) {
	if (a.iszero())
		return dd_cascade(SpecificValue::infpos);

	if (a.isinf())
		return dd_cascade(0.0);

	double q1 = 1.0 / a.high(); /* approximate quotient */
	if (std::isfinite(q1)) {
		dd_cascade r = fma(-q1, a, 1.0);

		double q2 = r.high() / a.high();
		r         = fma(-q2, a, r);

		double q3 = r.high() / a.high();
		three_sum(q1, q2, q3);
		return dd_cascade(q1, q2);
	} else {
		return dd_cascade(q1, 0.0);
	}
}

/////////////////////////////////////////////////////////////////////////////
//	power functions

inline dd_cascade pown(const dd_cascade& a, int n) {
	if (a.isnan())
		return a;

	int        N = (n < 0) ? -n : n;
	dd_cascade s;

	switch (N) {
	case 0:
		if (a.iszero()) {
			std::fprintf(stderr, "pown: invalid argument\n");
			errno = EDOM;
			return dd_cascade(SpecificValue::qnan);
		}
		return dd_cascade(1.0);

	case 1:
		s = a;
		break;

	case 2:
		s = sqr(a);
		break;

	default:  // Use binary exponentiation
	{
		dd_cascade r{a};

		s = 1.0;
		while (N > 0) {
			if (N % 2 == 1) {
				s *= r;
			}
			N /= 2;
			if (N > 0)
				r = sqr(r);
		}
	} break;
	}

	// Compute the reciprocal if n is negative.
	return n < 0 ? reciprocal(s) : s;
}

////////////////////////  stream operators   /////////////////////////////////

// Parse decimal string with full dd_cascade precision
inline bool parse(const std::string& number, dd_cascade& value) {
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
	floatcascade<2> temp_cascade;
	if (temp_cascade.parse(number)) {
		value = dd_cascade(temp_cascade);
		return true;
	}
	return false;
}



//////////////////////////////////////////////////////////////////////////////////////////////////////
// dd_cascade - integer operators (#2227)
// An integer operand converts exactly, through the 64-bit integer constructors (#2205): the double
// overloads rounded an integer past 2^53 first, so dd_cascade(2^53 + 1) == 2^53 + 1 was false. An exact
// match, so dd_cascade == 0 still chooses these over the double overloads without ambiguity.
template<std::integral Integer>
constexpr dd_cascade dd_cascade_from_integer(Integer v) {
	if constexpr (sizeof(Integer) > 8) return wide_integer_to_multidouble<dd_cascade>(v);   // __int128 (#2259)
	else if constexpr (std::is_signed_v<Integer>) return dd_cascade(static_cast<long long>(v));
	else return dd_cascade(static_cast<unsigned long long>(v));
}

// An integer wider than 64 bits (__int128) can have more significant bits than dd_cascade holds, so it is
// compared, added and subtracted through an exact expansion instead of the rounded dd_cascade (#2325).
template<std::integral Integer>
constexpr dd_cascade dd_cascade_add_wide_integer(const dd_cascade& x, Integer w, bool subtract) {
	if (!is_finite_cx(x.high())) return subtract ? x - dd_cascade_from_integer(w) : x + dd_cascade_from_integer(w);
	const integer_split_limbs r = expansion_to_pair(wide_integer_sum(x.high(), x.low(), w, subtract));
	if (r.high == 0.0) {
		// a zero w: the type's own x - 0 or x + 0 decides the sign (-0 - 0 is -0 in IEEE 754);
		// an exact cancellation is +0, as x - x is
		if (w == 0) return subtract ? x - dd_cascade_from_integer(w) : x + dd_cascade_from_integer(w);
		return dd_cascade(0.0);
	}
	return dd_cascade(r.high, r.low);
}

template<std::integral Integer> constexpr bool operator==(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o == 0; } else return lhs == dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator!=(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o != 0; } else return lhs != dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator< (const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o == -1; } else return lhs < dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator> (const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o == 1; } else return lhs > dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator<=(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o == -1 || o == 0; } else return lhs <= dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator>=(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(lhs.high(), lhs.low(), rhs); return o == 0 || o == 1; } else return lhs >= dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr bool operator==(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o == 0; } else return dd_cascade_from_integer(lhs) == rhs; }
template<std::integral Integer> constexpr bool operator!=(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o != 0; } else return dd_cascade_from_integer(lhs) != rhs; }
template<std::integral Integer> constexpr bool operator< (Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o == 1; } else return dd_cascade_from_integer(lhs) < rhs; }
template<std::integral Integer> constexpr bool operator> (Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o == -1; } else return dd_cascade_from_integer(lhs) > rhs; }
template<std::integral Integer> constexpr bool operator<=(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o == 0 || o == 1; } else return dd_cascade_from_integer(lhs) <= rhs; }
template<std::integral Integer> constexpr bool operator>=(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const int o = wide_integer_order(rhs.high(), rhs.low(), lhs); return o == -1 || o == 0; } else return dd_cascade_from_integer(lhs) >= rhs; }

template<std::integral Integer> constexpr dd_cascade operator+(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) return dd_cascade_add_wide_integer(lhs, rhs, false); else return lhs + dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade operator-(const dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) return dd_cascade_add_wide_integer(lhs, rhs, true); else return lhs - dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade operator*(const dd_cascade& lhs, Integer rhs) { return lhs * dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade operator/(const dd_cascade& lhs, Integer rhs) { return lhs / dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade operator+(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) return dd_cascade_add_wide_integer(rhs, lhs, false); else return dd_cascade_from_integer(lhs) + rhs; }
template<std::integral Integer> constexpr dd_cascade operator-(Integer lhs, const dd_cascade& rhs) { if constexpr (sizeof(Integer) > 8) { const dd_cascade r = dd_cascade_add_wide_integer(rhs, lhs, true); return r.iszero() ? dd_cascade(0.0) : -r; } else return dd_cascade_from_integer(lhs) - rhs; }
template<std::integral Integer> constexpr dd_cascade operator*(Integer lhs, const dd_cascade& rhs) { return dd_cascade_from_integer(lhs) * rhs; }
template<std::integral Integer> constexpr dd_cascade operator/(Integer lhs, const dd_cascade& rhs) { return dd_cascade_from_integer(lhs) / rhs; }

template<std::integral Integer> constexpr dd_cascade& operator+=(dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) return lhs = dd_cascade_add_wide_integer(lhs, rhs, false); else return lhs += dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade& operator-=(dd_cascade& lhs, Integer rhs) { if constexpr (sizeof(Integer) > 8) return lhs = dd_cascade_add_wide_integer(lhs, rhs, true); else return lhs -= dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade& operator*=(dd_cascade& lhs, Integer rhs) { return lhs *= dd_cascade_from_integer(rhs); }
template<std::integral Integer> constexpr dd_cascade& operator/=(dd_cascade& lhs, Integer rhs) { return lhs /= dd_cascade_from_integer(rhs); }


} // namespace sw::universal
