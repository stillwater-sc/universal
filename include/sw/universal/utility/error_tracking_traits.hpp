#pragma once
// error_tracking_traits.hpp: type traits for error tracking capabilities
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project.
//
// Error tracking traits enable automatic selection of error tracking strategies
// based on the capabilities of different number types:
//
// - Exact: two_sum/two_prod for IEEE floats (perfect error computation)
// - Shadow: Higher precision shadow computation for posits, etc.
// - Bounded: Interval arithmetic for rigorous bounds
// - Statistical: ULP-based statistical model (fast, approximate)
// - Inherent: Type natively tracks uncertainty (interval, valid)
//
// Usage:
//   #include <universal/utility/error_tracking_traits.hpp>
//
//   using namespace sw::universal;
//
//   // Check type capabilities
//   static_assert(error_tracking_traits<float>::has_exact_errors);
//   static_assert(error_tracking_traits<posit<32,2>>::default_strategy == ErrorStrategy::Shadow);
//   static_assert(error_tracking_traits<lns<32,8>>::exact_multiplication);
//   static_assert(error_tracking_traits<interval<double>>::is_interval_type);
//
//   // Get shadow type for any number system
//   using ShadowType = typename error_tracking_traits<posit<32,2>>::shadow_type;

#include <type_traits>
#include <cfloat>    // LDBL_MANT_DIG
#include <cstdint>
#include <limits>
#include <ostream>
#include <universal/number/valid/valid_fwd.hpp>   // valid<nbits, es, bt>: one declaration, not a second one here
#include <universal/number/dd/dd_fwd.hpp>
#include <universal/number/qd/qd_fwd.hpp>
#include <universal/number/ereal/ereal_fwd.hpp>

namespace sw { namespace universal {

// ============================================================================
// Error Tracking Strategies
// ============================================================================

/// Enumeration of available error tracking strategies
enum class ErrorStrategy {
	Exact,       ///< two_sum/two_prod - IEEE floats only, perfect error tracking
	Shadow,      ///< Higher precision shadow computation
	Bounded,     ///< Interval arithmetic for rigorous bounds
	Statistical, ///< ULP-based statistical model (fast, approximate)
	Inherent     ///< Type natively tracks error (interval, valid)
};

// ============================================================================
// Forward declarations for Universal number types
// ============================================================================

// cfloat: classic floating-point
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
class cfloat;

// posit: tapered floating-point
template<unsigned nbits, unsigned es, typename bt>
class posit;

// lns: logarithmic number system
template<unsigned nbits, unsigned rbits, typename bt, auto...x>
class lns;

// areal: faithful floating-point with uncertainty bit
template<unsigned nbits, unsigned es, typename bt>
class areal;

// interval: classical interval arithmetic
template<typename Scalar>
class interval;

// valid: posit-based interval arithmetic. Declared by valid_fwd.hpp, with its block type: a
// second, two-parameter declaration here conflicted with it, so a translation unit that included
// valid.hpp and a tracker did not compile (#2203).

// ============================================================================
// Shadow type selection
// ============================================================================

namespace detail {

	/// A shadow strictly more precise than a type with `digits` significand bits: double below
	/// 53, dd below 106, qd below 212, and an ereal with enough double limbs past that (at most
	/// 19, ereal's safe limit, 1007 bits). The shadows used to be double or long double, which is
	/// narrower than the type it shadows for cfloat and posit past 32 bits -- long double has 64
	/// bits on x86 and 53 on MSVC and Apple arm64 -- and the unknown-type default gave dd and qd a
	/// long double shadow (#2203). These shadows have double's exponent range: posit past
	/// posit<64,3>, lns and areal with a range wider than double's are shadowed within it.
	template<int digits>
	struct shadow_for_digits {
		static constexpr unsigned limbs = (digits / 53 + 2 < 19) ? static_cast<unsigned>(digits / 53 + 2) : 19u;
		using type = std::conditional_t<(digits < 53), double,
		             std::conditional_t<(digits < 106), dd,
		             std::conditional_t<(digits < 212), qd, ereal<limbs, double>>>>;
	};

	template<int digits>
	using shadow_for_digits_t = typename shadow_for_digits<digits>::type;

	/// A shadow for a type whose exponent range is wider than double's (long double on x86 and
	/// aarch64, cfloat with es > 11): dd, qd and ereal have double's exponent range, so 2^-1100
	/// became 0 in them (CodeRabbit, #2216). A cfloat with one more exponent bit than the type,
	/// so products of in-range values stay in range, and more than twice its digits. Only types
	/// that convert to cfloat exactly (cfloat, long double) are given one.
	///
	/// cfloat stops at es = 20. A type at that width gets a shadow of the same width, with the
	/// max-exponent binade enabled so it reaches as high as the type can; its longer fraction
	/// reaches lower. That is enough for exact conversion, though products can leave its range.
	template<int digits, int typeExponentBits>
	struct wide_shadow {
		static constexpr unsigned maxEs = 20u;
		static constexpr unsigned es = (static_cast<unsigned>(typeExponentBits) + 1u <= maxEs)
			? static_cast<unsigned>(typeExponentBits) + 1u : maxEs;
		static constexpr bool capped = (static_cast<unsigned>(typeExponentBits) + 1u > maxEs);
		static constexpr unsigned fbits = 2u * static_cast<unsigned>(digits) + 1u;
		static constexpr unsigned nbits = ((1u + es + fbits + 31u) / 32u) * 32u;
		using type = cfloat<nbits, es, std::uint32_t, true, capped, false>;
	};

	template<int digits, int typeExponentBits>
	using wide_shadow_t = typename wide_shadow<digits, typeExponentBits>::type;

	/// Does a binary format with this many exponent and fraction bits fit double's range, its
	/// subnormals included? Then a multi-double shadow holds every value it can take.
	/// both ends of the range: the top binade 2^(2^(e-1) - 1) within double's 2^1023, and the
	/// smallest subnormal 2^(2 - 2^(e-1) - f) within double's 2^-1074. A narrow exponent with a
	/// long fraction reaches below it: cfloat<640,10>'s subnormals go down to 2^-1139.
	/// With maxExpValues the all-ones exponent holds finite values, one binade higher:
	/// cfloat<64,11,...,hasMaxExpValues> reaches 2^1024, past double.
	constexpr bool fits_double_range(int exponentBits, int fractionBits, bool maxExpValues = false) noexcept {
		if (exponentBits > 11) return false;
		const long long emax = (1ll << (exponentBits - 1)) - 1 + (maxExpValues ? 1 : 0);
		const long long emin = 2 - (1ll << (exponentBits - 1));
		return emax <= 1023 && emin - fractionBits >= -1074;
	}

	/// numeric_limits<T>::digits where T specializes it, else double's
	template<typename T>
	constexpr int shadow_digits_of() noexcept {
		if constexpr (std::numeric_limits<T>::is_specialized) return std::numeric_limits<T>::digits;
		else return 53;
	}

} // namespace detail

// ============================================================================
// Base error_tracking_traits template
// ============================================================================

/// Primary template for error tracking traits
/// Provides default values suitable for unknown types
template<typename T, typename = void>
struct error_tracking_traits {
	/// Does this type support exact error computation (two_sum/two_prod)?
	static constexpr bool has_exact_errors = false;

	/// Does this type support directed rounding for interval arithmetic?
	static constexpr bool has_directed_rounding = false;

	/// Is multiplication exact in this representation?
	/// (True for LNS where mult is just addition in log domain)
	static constexpr bool exact_multiplication = false;

	/// Does this type natively track uncertainty?
	/// (True for interval types; not for areal, whose ubit is a flag, #1970)
	static constexpr bool tracks_uncertainty = false;

	/// Is this an interval type that represents a range of values?
	static constexpr bool is_interval_type = false;

	/// Recommended default error tracking strategy
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Shadow;

	/// Type to use for shadow computation (higher precision reference): more precise than T,
	/// by T's numeric_limits digits (dd -> qd, qd -> ereal)
	using shadow_type = detail::shadow_for_digits_t<detail::shadow_digits_of<T>()>;

	/// Number of bits in the type (0 if unknown/variable)
	static constexpr unsigned nbits = 0;

	/// Number of fraction bits, where the type has a meaningful one (0 if not).
	/// nbits counts the whole encoding, so it is not a precision: an lns<32,8> is
	/// 32 bits wide but keeps only 8 fractional bits of the logarithm (#1546).
	static constexpr unsigned rbits = 0;
};

// ============================================================================
// IEEE float specialization
// ============================================================================

template<>
struct error_tracking_traits<float> {
	static constexpr bool has_exact_errors = true;       // two_sum/two_prod work
	static constexpr bool has_directed_rounding = true;  // fesetround available
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Exact;
	using shadow_type = double;
	static constexpr unsigned nbits = 32;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// IEEE double specialization
// ============================================================================

template<>
struct error_tracking_traits<double> {
	static constexpr bool has_exact_errors = true;       // two_sum/two_prod work
	static constexpr bool has_directed_rounding = true;  // fesetround available
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Exact;
	using shadow_type = dd;   // was long double, which is double itself on MSVC and Apple arm64
	static constexpr unsigned nbits = 64;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// IEEE long double specialization
// ============================================================================

template<>
struct error_tracking_traits<long double> {
	static constexpr bool has_exact_errors = true;       // two_sum/two_prod work
	static constexpr bool has_directed_rounding = true;  // fesetround available
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Exact;
	// long double the size of double (MSVC, Apple arm64) or IBM double-double: double's range, a
	// multi-double shadow; x87 and binary128: a wider range, a cfloat shadow with es 16
	using shadow_type = std::conditional_t<(LDBL_MAX_EXP <= 1024 && LDBL_MIN_EXP - LDBL_MANT_DIG >= -1074),
	                                       detail::shadow_for_digits_t<LDBL_MANT_DIG>,
	                                       detail::wide_shadow_t<LDBL_MANT_DIG, 15>>;
	static constexpr unsigned nbits = sizeof(long double) * 8;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// cfloat specialization
// Classic floating-point with configurable subnormals/max-exponent values
// Note: Uses Shadow strategy because TrackedExact relies on volatile/std::isfinite
// which don't work with custom types. Shadow provides accurate error tracking.
// ============================================================================

template<unsigned _nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
struct error_tracking_traits<cfloat<_nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> {
	static constexpr bool has_exact_errors = false;      // two_sum needs volatile/std::isfinite
	static constexpr bool has_directed_rounding = false; // Not yet implemented
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Shadow;

	// a shadow more precise than the nbits - es significand bits, with the exponent range too:
	// a multi-double within double's range, a wider cfloat past it
	using shadow_type = std::conditional_t<
		detail::fits_double_range(static_cast<int>(es), static_cast<int>(_nbits) - static_cast<int>(es) - 1, hasMaxExpValues),
		detail::shadow_for_digits_t<static_cast<int>(_nbits) - static_cast<int>(es)>,
		detail::wide_shadow_t<static_cast<int>(_nbits) - static_cast<int>(es), static_cast<int>(es)>>;
	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// posit specialization
// Tapered floating-point with variable precision
// No clean error separation possible due to tapered precision
// ============================================================================

template<unsigned _nbits, unsigned es, typename bt>
struct error_tracking_traits<posit<_nbits, es, bt>> {
	static constexpr bool has_exact_errors = false;      // No two_sum for posits
	static constexpr bool has_directed_rounding = false; // Not applicable
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Shadow;

	// a shadow more precise than the posit's best precision, nbits - es - 2 significand bits
	// next to 1
	using shadow_type = detail::shadow_for_digits_t<static_cast<int>(_nbits) - static_cast<int>(es) - 2>;
	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// lns specialization
// Logarithmic Number System
// KEY INSIGHT: Multiplication is EXACT (it's addition in log domain)
// Only addition/subtraction introduces error
// ============================================================================

template<unsigned _nbits, unsigned _rbits, typename bt, auto...x>
struct error_tracking_traits<lns<_nbits, _rbits, bt, x...>> {
	static constexpr bool has_exact_errors = false;      // No two_sum
	static constexpr bool has_directed_rounding = false;
	static constexpr bool exact_multiplication = true;   // KEY: Mult is exact!
	static constexpr bool tracks_uncertainty = false;
	static constexpr bool is_interval_type = false;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Shadow;

	// a shadow more precise than rbits + 1 significand bits
	using shadow_type = detail::shadow_for_digits_t<static_cast<int>(_rbits) + 1>;
	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned rbits = _rbits;   // fractional bits of the logarithm
};

// ============================================================================
// areal specialization
// Faithful floating-point with an uncertainty bit (ubit)
//
// Encoding: [sign | exponent | fraction | ubit]. The ubit is a flag: it records that a value was
// rounded, not an enclosure of the true value (user, #1970). After more than one operation the
// true result need not lie in (value, next_value), so areal is not an interval type, does not
// track uncertainty, and is tracked like any other approximation, with a shadow (#2203). It used
// to claim is_interval_type and tracks_uncertainty, with the Inherent strategy.
// ============================================================================

template<unsigned _nbits, unsigned es, typename bt>
struct error_tracking_traits<areal<_nbits, es, bt>> {
	static constexpr bool has_exact_errors = false;
	static constexpr bool has_directed_rounding = false;
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = false;    // the ubit flags rounding, it bounds nothing
	static constexpr bool is_interval_type = false;      // ubit is a flag, not an enclosure (#1970)
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Shadow;

	// a shadow more precise than the nbits - es - 1 significand bits (the ubit takes one)
	using shadow_type = detail::shadow_for_digits_t<static_cast<int>(_nbits) - static_cast<int>(es) - 1>;
	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// interval specialization
// Classical interval arithmetic [lo, hi]
// Provides rigorous mathematical bounds via directed rounding
// ============================================================================

template<typename Scalar>
struct error_tracking_traits<interval<Scalar>> {
	static constexpr bool has_exact_errors = false;
	static constexpr bool has_directed_rounding = error_tracking_traits<Scalar>::has_directed_rounding;
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = true;     // KEY: Native tracking!
	static constexpr bool is_interval_type = true;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Inherent;

	// Self-shadowing: interval bounds themselves
	using shadow_type = interval<Scalar>;
	static constexpr unsigned nbits = 2 * error_tracking_traits<Scalar>::nbits;
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// valid specialization
// Posit-based interval arithmetic with open/closed bounds
// ============================================================================

template<unsigned _nbits, unsigned es, typename bt>
struct error_tracking_traits<valid<_nbits, es, bt>> {
	static constexpr bool has_exact_errors = false;
	static constexpr bool has_directed_rounding = false;
	static constexpr bool exact_multiplication = false;
	static constexpr bool tracks_uncertainty = true;     // Has open/closed bounds
	static constexpr bool is_interval_type = true;
	static constexpr ErrorStrategy default_strategy = ErrorStrategy::Inherent;

	using shadow_type = valid<_nbits, es, bt>;  // Self-shadowing
	static constexpr unsigned nbits = 2 * (_nbits + 1);  // two posit<nbits> bounds and their ubits (#2001)
	static constexpr unsigned rbits = 0;   // not a fraction-bit encoding
};

// ============================================================================
// Convenience type aliases and helper metafunctions
// ============================================================================

/// Get the shadow type for a given number type
template<typename T>
using shadow_type_t = typename error_tracking_traits<T>::shadow_type;

/// Check if a type supports exact error tracking
template<typename T>
inline constexpr bool has_exact_errors_v = error_tracking_traits<T>::has_exact_errors;

/// Check if a type has exact multiplication (LNS)
template<typename T>
inline constexpr bool exact_multiplication_v = error_tracking_traits<T>::exact_multiplication;

/// Check if a type natively tracks uncertainty
template<typename T>
inline constexpr bool tracks_uncertainty_v = error_tracking_traits<T>::tracks_uncertainty;

/// Check if a type is an interval type
template<typename T>
inline constexpr bool is_interval_type_v = error_tracking_traits<T>::is_interval_type;

/// Get the default error strategy for a type
template<typename T>
inline constexpr ErrorStrategy default_strategy_v = error_tracking_traits<T>::default_strategy;

// ============================================================================
// Strategy name utilities
// ============================================================================

/// Get a string name for an error strategy
inline constexpr const char* strategy_name(ErrorStrategy s) {
	switch (s) {
		case ErrorStrategy::Exact:       return "Exact";
		case ErrorStrategy::Shadow:      return "Shadow";
		case ErrorStrategy::Bounded:     return "Bounded";
		case ErrorStrategy::Statistical: return "Statistical";
		case ErrorStrategy::Inherent:    return "Inherent";
		default:                         return "Unknown";
	}
}

// ============================================================================
// Traits summary output (for debugging/documentation)
// ============================================================================

/// Output a summary of error tracking traits for a type
template<typename T>
void report_error_tracking_traits(std::ostream& os) {
	using traits = error_tracking_traits<T>;
	os << "Error Tracking Traits Summary:\n";
	os << "  has_exact_errors:     " << (traits::has_exact_errors ? "yes" : "no") << '\n';
	os << "  has_directed_rounding:" << (traits::has_directed_rounding ? "yes" : "no") << '\n';
	os << "  exact_multiplication: " << (traits::exact_multiplication ? "yes" : "no") << '\n';
	os << "  tracks_uncertainty:   " << (traits::tracks_uncertainty ? "yes" : "no") << '\n';
	os << "  is_interval_type:     " << (traits::is_interval_type ? "yes" : "no") << '\n';
	os << "  default_strategy:     " << strategy_name(traits::default_strategy) << '\n';
	os << "  nbits:                " << traits::nbits << '\n';
}

}} // namespace sw::universal
