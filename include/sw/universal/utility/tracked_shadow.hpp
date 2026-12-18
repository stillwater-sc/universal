#pragma once
// tracked_shadow.hpp: error tracker using higher-precision shadow computation
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project.
//
// TrackedShadow<T> provides error tracking for types that don't support exact
// error decomposition (like posits) by maintaining a higher-precision "shadow"
// value that tracks the mathematically correct result.
//
// For each operation, both the target type and shadow type compute the result.
// Error is then: |shadow_value - double(computed_value)|
//
// This approach works for any arithmetic type, making it suitable for:
// - posit (tapered precision, no clean error separation)
// - lns (though multiplication is exact, additions need tracking)
// - Any custom number type
//
// The shadow type is determined by error_tracking_traits<T>::shadow_type,
// defaulting to double for small types and long double for larger ones.
//
// Usage:
//   #include <universal/utility/tracked_shadow.hpp>
//   #include <universal/number/posit/posit.hpp>
//
//   using namespace sw::universal;
//
//   TrackedShadow<posit<32,2>> a = 1.0;
//   TrackedShadow<posit<32,2>> b = 1e-8;
//   auto c = a + b;
//
//   std::cout << "Value: " << double(c.value()) << '\n';
//   std::cout << "Shadow: " << c.shadow() << '\n';
//   std::cout << "Error: " << c.error() << '\n';

#include <cmath>
#include <limits>
#include <cstdint>
#include <type_traits>
#include <ostream>
#include <iomanip>
#include <string>

#include "error_tracking_traits.hpp"
// the shadows error_tracking_traits picks past double: dd, qd, ereal, and cfloat for exponent
// ranges wider than double's (#2203)
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/ereal/ereal.hpp>

namespace sw { namespace universal {

namespace detail {

	template<typename S> struct is_multi_double_shadow : std::false_type { static constexpr int limbs = 1; };
	template<> struct is_multi_double_shadow<dd> : std::true_type { static constexpr int limbs = 2; };
	template<> struct is_multi_double_shadow<qd> : std::true_type { static constexpr int limbs = 4; };
	template<unsigned n, typename F> struct is_multi_double_shadow<ereal<n, F>> : std::true_type { static constexpr int limbs = static_cast<int>(n); };

	/// v in the shadow type, without losing what v carries (#2203, CodeRabbit #2216):
	///  - a native shadow: v's own conversion;
	///  - a multi-double shadow (dd, qd, ereal): v as a sum of doubles, the leading double taken
	///    off v in T, where the remainder is exact. dd(long double) went through double, and dd
	///    has no constructor from cfloat, posit or areal at all;
	///  - a cfloat shadow: cfloat's own converting constructor, exact from cfloat and long double.
	///  - an integer into a multi-double shadow: its two 32-bit halves, each exact in a double.
	///    Peeling a rounded double off an unsigned value wrapped when the double rounded up.
	/// constexpr, so a native shadow still constructs in a constant expression.
	/// A cfloat without subnormals flushes every remainder below its smallest normal to zero, so
	/// the multi-double peel cannot subtract in it: 1 + 2^-60 in cfloat<128,5> (min normal 2^-14)
	/// peeled to 1.0 and reported exact (CodeRabbit, #2216). Such a value is first moved, exactly,
	/// into a cfloat with the same fraction, subnormals, and enough exponent bits that every
	/// remainder is representable: normals down to 2^(emin - fbits - 1).
	template<typename T> struct peel_carrier { using type = T; };
	template<unsigned nbits, unsigned es, typename bt, bool hasMaxExp, bool isSat>
	struct peel_carrier<cfloat<nbits, es, bt, false, hasMaxExp, isSat>> {
		static constexpr unsigned fbits = nbits - 1u - es;
		static constexpr long long floor = (2ll - (1ll << (es - 1u))) - static_cast<long long>(fbits) - 1ll;
		static constexpr unsigned carrier_es() {
			unsigned e = es + 1u;
			while (e < 20u && (2ll - (1ll << (e - 1u))) > floor) ++e;
			return e;
		}
		static constexpr unsigned wes = carrier_es();
		static constexpr unsigned wnbits = ((1u + wes + fbits + 31u) / 32u) * 32u;
		using type = cfloat<wnbits, wes, std::uint32_t, true, true, false>;
	};

	template<typename S, typename T>
	constexpr S to_shadow_direct(const T& v);

	template<typename S, typename T>
	constexpr S to_shadow(const T& v) {
		if constexpr (is_multi_double_shadow<S>::value && !std::is_same_v<typename peel_carrier<T>::type, T>) {
			using W = typename peel_carrier<T>::type;
			return to_shadow_direct<S>(W(v));
		}
		else {
			return to_shadow_direct<S>(v);
		}
	}

	template<typename S, typename T>
	constexpr S to_shadow_direct(const T& v) {
		if constexpr (std::is_arithmetic_v<S>) {
			return static_cast<S>(v);
		}
		else if constexpr (is_multi_double_shadow<S>::value) {
			if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
				return S(static_cast<double>(v));
			}
			else if constexpr (std::is_same_v<T, bool>) {
				return S(v ? 1.0 : 0.0);
			}
			else if constexpr (std::is_integral_v<T>) {
				static_assert(sizeof(T) <= 8, "to_shadow: integers up to 64 bits");
				// straight to 64 bits: a signed value converts modulo 2^64, so 0 - x is |x| even for
				// the most negative value. Through a narrower unsigned type -1 became 2^64 - 2^32 + 1
				const bool negative = (v < T(0));
				const std::uint64_t bits = static_cast<std::uint64_t>(v);
				const std::uint64_t mag = negative ? (std::uint64_t(0) - bits) : bits;
				S acc = S(static_cast<double>(mag >> 32)) * S(4294967296.0);
				acc += S(static_cast<double>(mag & 0xFFFFFFFFull));
				return negative ? -acc : acc;
			}
			else {
				S acc(0.0);
				T rem = v;
				for (int i = 0; i <= is_multi_double_shadow<S>::limbs; ++i) {
					const double d = static_cast<double>(rem);
					if (d == 0.0) break;
					if (!std::isfinite(d)) { if (i == 0) acc = S(d); break; }
					acc += S(d);
					rem = rem - static_cast<T>(d);
				}
				return acc;
			}
		}
		else if constexpr (std::is_floating_point_v<T> && !std::is_constructible_v<S, const T&>) {
			// a native type the shadow has no constructor for (cfloat from long double without
			// LONG_DOUBLE_SUPPORT): peel it into the shadow a double at a time, each step exact
			// The significand is narrowed, never the value: 2^-1100 as a double is 0. Each piece is
			// frexp's mantissa in double, scaled into place in S by exact powers of two.
			if (!std::isfinite(v)) return S(static_cast<double>(v));
			auto scaled = [](S x, int e) {
				while (e > 512)  { x *= S(std::ldexp(1.0, 512));  e -= 512; }
				while (e < -512) { x *= S(std::ldexp(1.0, -512)); e += 512; }
				return x * S(std::ldexp(1.0, e));
			};
			S acc(0.0);
			T rem = v;
			for (int i = 0; i < 64 && rem != T(0); ++i) {   // 53 bits a step: any native type ends well before
				int e = 0;
				const T m = std::frexp(rem, &e);
				const double d = static_cast<double>(m);
				acc += scaled(S(d), e);
				// the residual of the mantissa, exact in T, scaled back: ldexp(T(d), e) itself can
				// overflow, when d rounds up to 1.0 at LDBL_MAX's exponent
				rem = std::ldexp(m - static_cast<T>(d), e);
			}
			return acc;
		}
		else {
			static_assert(std::is_constructible_v<S, const T&>, "to_shadow: no exact conversion from T to the shadow type");
			return S(v);
		}
	}

	template<typename S>
	S shadow_abs(const S& v) { return (v < S(0)) ? -v : v; }

} // namespace detail

// ============================================================================
// TrackedShadow Class
// ============================================================================

/// TrackedShadow provides error tracking via higher-precision shadow computation
/// Suitable for posits and other types without exact error decomposition
template<typename T, typename ShadowType = typename error_tracking_traits<T>::shadow_type>
class TrackedShadow {
	// a shadow that is not more precise than T measures nothing: its own rounding hides T's
	static_assert(!std::numeric_limits<T>::is_specialized || !std::numeric_limits<ShadowType>::is_specialized
	              || std::numeric_limits<ShadowType>::digits > std::numeric_limits<T>::digits,
	              "TrackedShadow: the shadow type must be more precise than the tracked type");
public:
	using value_type = T;
	using shadow_type = ShadowType;

private:
	T value_;               ///< The computed value in target type
	ShadowType shadow_;     ///< Higher-precision shadow for reference
	uint64_t op_count_;     ///< Number of operations performed
	uint64_t absorptions_;  ///< Count of absorption events (smaller operand lost)

	/// Detect absorption in shadow space: when smaller operand loses significant bits
	/// Returns the number of bits lost (0 if no significant absorption)
	/// Absorption is counted when at least half the mantissa bits are lost
	static double detect_absorption(ShadowType a, ShadowType b, ShadowType result) noexcept {
		if (result == ShadowType(0)) return 0.0;
		const ShadowType aa = (a < ShadowType(0)) ? -a : a;   // no std::abs: dd, qd and ereal shadows
		const ShadowType ab = (b < ShadowType(0)) ? -b : b;
		ShadowType larger = aa > ab ? aa : ab;
		ShadowType smaller = aa < ab ? aa : ab;
		if (smaller == ShadowType(0) || larger == ShadowType(0)) return 0.0;

		// Bits lost = log2(|larger| / |smaller|)
		double magnitude_ratio = static_cast<double>(larger) / static_cast<double>(smaller);
		if (magnitude_ratio <= 1.0) return 0.0;

		double bits_lost = std::log2(magnitude_ratio);

		// Only count as absorption if more than half the mantissa bits are lost
		constexpr double absorption_threshold = std::numeric_limits<ShadowType>::digits / 2.0;
		if (bits_lost > absorption_threshold) {
			return bits_lost;
		}
		return 0.0;
	}

public:
	// ========================================================================
	// Constructors
	// ========================================================================

	/// Default constructor: zero value
	constexpr TrackedShadow() noexcept
		: value_(T(0)), shadow_(ShadowType(0)), op_count_(0), absorptions_(0) {}

	/// Construct from a value (same value for both representations)
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U> || std::is_same_v<U, T>>>
	constexpr TrackedShadow(U v) noexcept
		: value_(static_cast<T>(v))
		, shadow_(detail::to_shadow<ShadowType>(v))
		, op_count_(0)
		, absorptions_(0) {}

	/// Construct with explicit shadow, op count, and absorptions (internal use)
	constexpr TrackedShadow(T v, ShadowType s, uint64_t ops, uint64_t absorb = 0) noexcept
		: value_(v), shadow_(s), op_count_(ops), absorptions_(absorb) {}

	// Copy and move
	constexpr TrackedShadow(const TrackedShadow&) noexcept = default;
	constexpr TrackedShadow(TrackedShadow&&) noexcept = default;
	constexpr TrackedShadow& operator=(const TrackedShadow&) noexcept = default;
	constexpr TrackedShadow& operator=(TrackedShadow&&) noexcept = default;

	/// Assign from raw value (resets shadow to match, clears absorptions)
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U> || std::is_same_v<U, T>>>
	constexpr TrackedShadow& operator=(U v) noexcept {
		value_ = static_cast<T>(v);
		shadow_ = detail::to_shadow<ShadowType>(v);
		op_count_ = 0;
		absorptions_ = 0;
		return *this;
	}

	// ========================================================================
	// Accessors
	// ========================================================================

	/// Get the computed value in target type
	constexpr T value() const noexcept { return value_; }

	/// Get the shadow value (higher precision reference)
	constexpr ShadowType shadow() const noexcept { return shadow_; }

	/// Get operation count
	constexpr uint64_t operations() const noexcept { return op_count_; }

	/// Get absorption count
	constexpr uint64_t absorptions() const noexcept { return absorptions_; }

	/// Did any absorption occur?
	constexpr bool had_absorption() const noexcept { return absorptions_ > 0; }

	/// Implicit conversion to underlying type
	constexpr operator T() const noexcept { return value_; }

	// ========================================================================
	// Error Metrics
	// ========================================================================

	/// |shadow - value|, the difference taken in the shadow type: in double, a value and a shadow
	/// that differ below double's precision both rounded to the same double, and the error
	/// came out 0 (CodeRabbit, #2216)
	ShadowType error_in_shadow() const {
		return detail::shadow_abs(ShadowType(shadow_ - detail::to_shadow<ShadowType>(value_)));
	}

	/// Absolute error: |shadow - value|, rounded to double at the end
	double error() const noexcept {
		return static_cast<double>(error_in_shadow());
	}

	/// Relative error: error / |shadow|, the ratio taken in the shadow type
	double relative_error() const noexcept {
		if (shadow_ == ShadowType(0)) return 0.0;
		return static_cast<double>(ShadowType(error_in_shadow() / detail::shadow_abs(shadow_)));
	}

	/// Estimate of valid bits remaining: -log2(relative_error), capped at type precision
	double valid_bits() const noexcept {
		// Cap at the value type's precision (use nbits as proxy for Universal types)
		constexpr double type_precision = static_cast<double>(
			std::numeric_limits<T>::digits > 0 ? std::numeric_limits<T>::digits
			                                    : error_tracking_traits<T>::nbits);
		double rel_err = relative_error();
		if (rel_err <= 0.0) return type_precision;
		return std::min(type_precision, std::max(0.0, -std::log2(rel_err)));
	}

	/// Is the result exact (shadow matches value)? Compared in the shadow type.
	bool is_exact() const noexcept {
		return shadow_ == detail::to_shadow<ShadowType>(value_);
	}

	/// Error in ULPs of the target type at the value's magnitude. A native float measures the gap
	/// above |value| (nextafter), with denorm_min at zero: |value| * epsilon was 2^-23 of a
	/// subnormal, so 1.5 denorm_min rounded to 2 denorm_min was 2.1e6 ulps, not 0.5, and a zero
	/// value returned 0 whatever its error, so 1e-30f * 1e-30f was exact (#2260). Other types keep
	/// |value| * epsilon (it used double's epsilon whatever T was), floored at denorm_min.
	double ulps_error() const noexcept {
		const ShadowType err = error_in_shadow();
		// an integer's ulp is 1 (its epsilon() is 0, which made an exact value 0/0)
		if constexpr (std::numeric_limits<T>::is_specialized && std::numeric_limits<T>::is_integer) {
			return static_cast<double>(err);
		}
		if (err == ShadowType(0)) return 0.0;
		ShadowType ulp;
		if constexpr (std::is_floating_point_v<T>) {
			const T mag = std::abs(value_);
			if (!std::isfinite(mag)) return std::numeric_limits<double>::infinity();
			T gap = (mag == T(0)) ? std::numeric_limits<T>::denorm_min()
			                      : std::nextafter(mag, std::numeric_limits<T>::infinity()) - mag;
			if (!std::isfinite(gap)) gap = mag - std::nextafter(mag, T(0));   // max(): the gap below
			ulp = detail::to_shadow<ShadowType>(gap);
		}
		else {
			const ShadowType v = detail::shadow_abs(detail::to_shadow<ShadowType>(value_));
			// epsilon in the shadow type: through double, a cfloat epsilon below 2^-1074 became 0
			ShadowType eps;
			if constexpr (std::numeric_limits<T>::is_specialized) eps = detail::to_shadow<ShadowType>(std::numeric_limits<T>::epsilon());
			else eps = ShadowType(std::numeric_limits<double>::epsilon());
			ulp = ShadowType(v * eps);
			ShadowType floor = ShadowType(0);
			if constexpr (std::numeric_limits<T>::is_specialized) {
				floor = detail::to_shadow<ShadowType>(std::numeric_limits<T>::denorm_min());
				if (!(floor > ShadowType(0))) floor = detail::to_shadow<ShadowType>(std::numeric_limits<T>::min());
			}
			if (!(floor > ShadowType(0))) floor = ShadowType(std::numeric_limits<double>::denorm_min());
			if (ulp < floor) ulp = floor;
		}
		return static_cast<double>(ShadowType(err / ulp));
	}

	// ========================================================================
	// Arithmetic Operators
	// ========================================================================

	/// Addition: compute in both types with absorption detection
	TrackedShadow operator+(const TrackedShadow& rhs) const {
		T result = value_ + rhs.value_;
		ShadowType exact = shadow_ + rhs.shadow_;

		// Detect absorption in the shadow computation
		uint64_t total_absorptions = absorptions_ + rhs.absorptions_;
		double bits_lost = detect_absorption(shadow_, rhs.shadow_, exact);
		if (bits_lost > 0.0) {
			++total_absorptions;
		}

		return TrackedShadow(result, exact, op_count_ + rhs.op_count_ + 1, total_absorptions);
	}

	/// Addition with scalar
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow operator+(U rhs) const {
		return *this + TrackedShadow(rhs);
	}

	/// Subtraction: compute in both types with absorption detection
	TrackedShadow operator-(const TrackedShadow& rhs) const {
		T result = value_ - rhs.value_;
		ShadowType exact = shadow_ - rhs.shadow_;

		// Detect absorption in the shadow computation
		uint64_t total_absorptions = absorptions_ + rhs.absorptions_;
		double bits_lost = detect_absorption(shadow_, rhs.shadow_, exact);
		if (bits_lost > 0.0) {
			++total_absorptions;
		}

		return TrackedShadow(result, exact, op_count_ + rhs.op_count_ + 1, total_absorptions);
	}

	/// Subtraction with scalar
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow operator-(U rhs) const {
		return *this - TrackedShadow(rhs);
	}

	/// Unary minus (preserves absorption count)
	TrackedShadow operator-() const {
		return TrackedShadow(-value_, -shadow_, op_count_, absorptions_);
	}

	/// Multiplication: compute in both types (propagates absorptions)
	TrackedShadow operator*(const TrackedShadow& rhs) const {
		T result = value_ * rhs.value_;
		ShadowType exact = shadow_ * rhs.shadow_;
		return TrackedShadow(result, exact, op_count_ + rhs.op_count_ + 1,
		                     absorptions_ + rhs.absorptions_);
	}

	/// Multiplication with scalar
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow operator*(U rhs) const {
		return *this * TrackedShadow(rhs);
	}

	/// Division: compute in both types (propagates absorptions)
	TrackedShadow operator/(const TrackedShadow& rhs) const {
		T result = value_ / rhs.value_;
		ShadowType exact = shadow_ / rhs.shadow_;
		return TrackedShadow(result, exact, op_count_ + rhs.op_count_ + 1,
		                     absorptions_ + rhs.absorptions_);
	}

	/// Division with scalar
	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow operator/(U rhs) const {
		return *this / TrackedShadow(rhs);
	}

	// ========================================================================
	// Compound Assignment Operators
	// ========================================================================

	TrackedShadow& operator+=(const TrackedShadow& rhs) {
		*this = *this + rhs;
		return *this;
	}

	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow& operator+=(U rhs) {
		*this = *this + TrackedShadow(rhs);
		return *this;
	}

	TrackedShadow& operator-=(const TrackedShadow& rhs) {
		*this = *this - rhs;
		return *this;
	}

	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow& operator-=(U rhs) {
		*this = *this - TrackedShadow(rhs);
		return *this;
	}

	TrackedShadow& operator*=(const TrackedShadow& rhs) {
		*this = *this * rhs;
		return *this;
	}

	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow& operator*=(U rhs) {
		*this = *this * TrackedShadow(rhs);
		return *this;
	}

	TrackedShadow& operator/=(const TrackedShadow& rhs) {
		*this = *this / rhs;
		return *this;
	}

	template<typename U, typename = std::enable_if_t<std::is_arithmetic_v<U>>>
	TrackedShadow& operator/=(U rhs) {
		*this = *this / TrackedShadow(rhs);
		return *this;
	}

	// ========================================================================
	// Comparison Operators
	// ========================================================================

	bool operator==(const TrackedShadow& rhs) const noexcept {
		return value_ == rhs.value_;
	}

	bool operator!=(const TrackedShadow& rhs) const noexcept {
		return value_ != rhs.value_;
	}

	bool operator<(const TrackedShadow& rhs) const noexcept {
		return value_ < rhs.value_;
	}

	bool operator<=(const TrackedShadow& rhs) const noexcept {
		return value_ <= rhs.value_;
	}

	bool operator>(const TrackedShadow& rhs) const noexcept {
		return value_ > rhs.value_;
	}

	bool operator>=(const TrackedShadow& rhs) const noexcept {
		return value_ >= rhs.value_;
	}

	// ========================================================================
	// Reporting
	// ========================================================================

	/// Output a detailed report of the tracked value
	void report(std::ostream& os) const {
		os << "TrackedShadow Report:\n";
		os << "  Value:          " << std::setprecision(17) << static_cast<double>(value_) << '\n';
		os << "  Shadow:         " << static_cast<double>(shadow_) << '\n';
		os << "  Abs Error:      " << std::scientific << error() << '\n';
		os << "  Rel Error:      " << relative_error() << '\n';
		os << "  Valid bits:     " << std::fixed << std::setprecision(1) << valid_bits() << '\n';
		os << "  Operations:     " << op_count_ << '\n';
		os << "  Absorptions:    " << absorptions_ << '\n';
		os << "  Is exact:       " << (is_exact() ? "yes" : "no") << '\n';
	}
};

// ============================================================================
// Stream Operators
// ============================================================================

template<typename T, typename S>
inline std::ostream& operator<<(std::ostream& os, const TrackedShadow<T, S>& v) {
	return os << static_cast<double>(v.value());
}

// ============================================================================
// Free Function Mathematical Operations
// ============================================================================

/// Absolute value (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> abs(const TrackedShadow<T, S>& v) {
	using std::abs;
	T val = v.value();
	S shad = v.shadow();
	// Handle abs properly for types that might not have std::abs
	T abs_val = (val < T(0)) ? -val : val;
	S abs_shad = (shad < S(0)) ? -shad : shad;
	return TrackedShadow<T, S>(abs_val, abs_shad, v.operations(), v.absorptions());
}

/// Square root (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> sqrt(const TrackedShadow<T, S>& v) {
	using std::sqrt;
	T result = sqrt(v.value());
	S exact = sqrt(v.shadow());
	return TrackedShadow<T, S>(result, exact, v.operations() + 1, v.absorptions());
}

/// Square (absorptions handled by multiplication)
template<typename T, typename S>
TrackedShadow<T, S> sqr(const TrackedShadow<T, S>& v) {
	return v * v;
}

/// Power (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> pow(const TrackedShadow<T, S>& base, int exp) {
	using std::pow;
	T result = pow(base.value(), exp);
	S exact = pow(base.shadow(), exp);
	return TrackedShadow<T, S>(result, exact, base.operations() + 1, base.absorptions());
}

/// Exponential (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> exp(const TrackedShadow<T, S>& v) {
	using std::exp;
	T result = exp(v.value());
	S exact = exp(v.shadow());
	return TrackedShadow<T, S>(result, exact, v.operations() + 1, v.absorptions());
}

/// Natural logarithm (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> log(const TrackedShadow<T, S>& v) {
	using std::log;
	T result = log(v.value());
	S exact = log(v.shadow());
	return TrackedShadow<T, S>(result, exact, v.operations() + 1, v.absorptions());
}

/// Sine (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> sin(const TrackedShadow<T, S>& v) {
	using std::sin;
	T result = sin(v.value());
	S exact = sin(v.shadow());
	return TrackedShadow<T, S>(result, exact, v.operations() + 1, v.absorptions());
}

/// Cosine (preserves absorptions)
template<typename T, typename S>
TrackedShadow<T, S> cos(const TrackedShadow<T, S>& v) {
	using std::cos;
	T result = cos(v.value());
	S exact = cos(v.shadow());
	return TrackedShadow<T, S>(result, exact, v.operations() + 1, v.absorptions());
}

// ============================================================================
// Scalar + TrackedShadow operations (for commutativity)
// ============================================================================

template<typename U, typename T, typename S,
         typename = std::enable_if_t<std::is_arithmetic_v<U>>>
TrackedShadow<T, S> operator+(U lhs, const TrackedShadow<T, S>& rhs) {
	return TrackedShadow<T, S>(lhs) + rhs;
}

template<typename U, typename T, typename S,
         typename = std::enable_if_t<std::is_arithmetic_v<U>>>
TrackedShadow<T, S> operator-(U lhs, const TrackedShadow<T, S>& rhs) {
	return TrackedShadow<T, S>(lhs) - rhs;
}

template<typename U, typename T, typename S,
         typename = std::enable_if_t<std::is_arithmetic_v<U>>>
TrackedShadow<T, S> operator*(U lhs, const TrackedShadow<T, S>& rhs) {
	return TrackedShadow<T, S>(lhs) * rhs;
}

template<typename U, typename T, typename S,
         typename = std::enable_if_t<std::is_arithmetic_v<U>>>
TrackedShadow<T, S> operator/(U lhs, const TrackedShadow<T, S>& rhs) {
	return TrackedShadow<T, S>(lhs) / rhs;
}

// ============================================================================
// Type tag for TrackedShadow
// ============================================================================

template<typename T, typename S>
inline std::string type_tag(const TrackedShadow<T, S>& = {}) {
	return "TrackedShadow<" + std::string(typeid(T).name()) + ">";
}

// ============================================================================
// Convenience alias for posit tracking
// ============================================================================

// Forward declaration
template<unsigned nbits, unsigned es, typename bt> class posit;

/// TrackedPosit is a convenience alias for TrackedShadow<posit<nbits,es,bt>>
template<unsigned nbits, unsigned es, typename bt = std::uint8_t>
using TrackedPosit = TrackedShadow<posit<nbits, es, bt>>;

}} // namespace sw::universal
