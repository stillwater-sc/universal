#pragma once
// tracked_exact.hpp: error tracker using exact two_sum/two_prod decomposition
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project.
//
// TrackedExact<T> provides perfect error tracking for IEEE-like floating-point
// types by using two_sum and two_prod to compute exact rounding errors.
//
// For each operation, the rounding error is captured exactly:
//   a + b = s + r   where s is the floating-point sum and r is the exact error
//   a * b = p + r   where p is the floating-point product and r is the exact error
//
// Error propagation:
//   Addition: cumulative_error += |error_from_this_op|
//   Multiplication: err(a*b) = |a|*err(b) + |b|*err(a) + |rounding_error|
//
// Usage:
//   #include <universal/utility/tracked_exact.hpp>
//
//   using namespace sw::universal;
//
//   TrackedExact<double> a = 1.0;
//   TrackedExact<double> b = 1e-16;
//   auto c = a + b;
//
//   std::cout << "Value: " << c.value() << '\n';
//   std::cout << "Error: " << c.error() << '\n';
//   std::cout << "Valid bits: " << c.valid_bits() << '\n';

#include <cmath>
#include <limits>
#include <type_traits>
#include <ostream>
#include <iomanip>
#include <string>

#include "error_tracking_traits.hpp"

namespace sw { namespace universal {

// ============================================================================
// Error-Free Operations
// Inline versions for use within TrackedExact (avoid dependency issues)
// ============================================================================

namespace detail {

/// two_sum: compute s + r = a + b exactly
/// Returns the floating-point sum s, and stores the exact error in r
/// The error of a rounded result that is not finite: infinite when the operands were finite
/// (the result overflowed, and the true value is finite), 0 when an operand was already
/// infinite or NaN and the result only propagates it. It was always 0, so max + max reported
/// inf as exact (#2203).
template<typename T>
inline T overflow_error(bool finiteOperands) {
	return finiteOperands ? std::numeric_limits<T>::infinity() : T(0);
}

template<typename T>
inline T tracked_two_sum(T a, T b, T& r) {
	volatile T s = a + b;
	if (std::isfinite(s)) {
		volatile T bb = s - a;
		r = (a - (s - bb)) + (b - bb);
	} else {
		r = overflow_error<T>(std::isfinite(a) && std::isfinite(b));
	}
	return s;
}

/// two_diff: compute s + r = a - b exactly
template<typename T>
inline T tracked_two_diff(T a, T b, T& r) {
	volatile T s = a - b;
	if (std::isfinite(s)) {
		volatile T bb = s - a;
		r = (a - (s - bb)) - (b + bb);
	} else {
		r = overflow_error<T>(std::isfinite(a) && std::isfinite(b));
	}
	return s;
}

/// split: split a into high and low parts for two_prod
template<typename T>
inline void tracked_split(T a, T& hi, T& lo) {
	// Dekker's split: ceil(digits / 2) bits in the high part -- 12 for float, 27 for double, 32
	// for x87 long double, 57 for binary128. A fixed 27 for everything but float got the
	// product error of a 64-bit long double wrong in 99% of samples (#2203).
	constexpr int BITS = (std::numeric_limits<T>::digits + 1) / 2;
	const T SPLITTER = T(1ull << BITS) + T(1);
	const T SPLIT_THRESHOLD = std::ldexp(std::numeric_limits<T>::max(), -BITS - 1);

	volatile T temp;
	if (std::abs(a) > SPLIT_THRESHOLD) {
		a = std::ldexp(a, -BITS - 1);
		temp = SPLITTER * a;
		hi = temp - (temp - a);
		lo = a - hi;
		hi = std::ldexp(hi, BITS + 1);
		lo = std::ldexp(lo, BITS + 1);
	} else {
		temp = SPLITTER * a;
		hi = temp - (temp - a);
		lo = a - hi;
	}
}

/// Dekker's product residual: a * b - p, exact for one binary format. The operands are scaled,
/// exactly, into [1, 2) first: splitting max() rescaled its high part past max(), and
/// 0 * max() got a NaN residual (0 * inf) for an exact zero product.
template<typename T>
inline T tracked_dekker_residual(T a, T b, T p) {
	if (a == T(0) || b == T(0)) return T(0);
	const int ea = std::ilogb(a);
	const int eb = std::ilogb(b);
	const T as = std::scalbn(a, -ea);
	const T bs = std::scalbn(b, -eb);
	const T ps = std::scalbn(p, -(ea + eb));
	T a_hi, a_lo, b_hi, b_lo;
	tracked_split(as, a_hi, a_lo);
	tracked_split(bs, b_hi, b_lo);
	const T rs = ((a_hi * b_hi - ps) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
	return std::scalbn(rs, ea + eb);
}

/// long double products use fma, except on MinGW, whose CRT fmal is not correctly rounded
/// (tracked_bounded.hpp's fma_is_trusted); MinGW's long double is x87, one binary format, so
/// Dekker's split is exact there. IBM double-double (ppc64le) is not one format and needs fma.
template<typename T>
inline T tracked_long_double_residual(T a, T b, T p) {
#if defined(__MINGW32__)
	return tracked_dekker_residual(a, b, p);
#else
	return std::fma(a, b, -p);
#endif
}

/// two_prod: compute p + r = a * b exactly
template<typename T>
inline T tracked_two_prod(T a, T b, T& r) {
	volatile T p = a * b;
	if (std::isfinite(p)) {
		if constexpr (std::is_same_v<T, long double>) {
			// long double gets fma whatever the target: Dekker's split assumes one binary format,
			// and IBM double-double (ppc64le) is a pair of doubles, where the split's products
			// are not exact (225 of 2000 errors wrong, #2203)
			r = tracked_long_double_residual(a, b, static_cast<T>(p));
			return p;
		}
#if defined(__FMA__) || defined(__AVX2__)
		// Use FMA if available
		r = std::fma(a, b, -p);
#else
		r = tracked_dekker_residual(a, b, static_cast<T>(p));
#endif
	} else {
		r = overflow_error<T>(std::isfinite(a) && std::isfinite(b));
	}
	return p;
}

/// two_sqr: compute p + r = a * a exactly (optimized for squaring)
template<typename T>
inline T tracked_two_sqr(T a, T& r) {
	volatile T p = a * a;
	if (std::isfinite(p)) {
		if constexpr (std::is_same_v<T, long double>) {
			r = tracked_long_double_residual(a, a, static_cast<T>(p));   // as in tracked_two_prod
			return p;
		}
#if defined(__FMA__) || defined(__AVX2__)
		r = std::fma(a, a, -p);
#else
		T hi, lo;
		tracked_split(a, hi, lo);
		r = ((hi * hi - p) + T(2) * hi * lo) + lo * lo;
#endif
	} else {
		r = overflow_error<T>(std::isfinite(a));
	}
	return p;
}

} // namespace detail

// ============================================================================
// TrackedExact Class
// ============================================================================

/// TrackedExact provides perfect error tracking for IEEE-like types
/// using two_sum/two_prod decomposition
template<typename T>
class TrackedExact {
	static_assert(error_tracking_traits<T>::has_exact_errors || std::is_floating_point_v<T>,
	              "TrackedExact requires type with exact error computation (IEEE-like floats)");

public:
	using value_type = T;
	/// the error is held in at least double, and in T when T is wider: a long double error of
	/// 2^2000 / 3 narrowed to inf in double, and one of 2^-2000 / 3 to denorm_min (#2260)
	using error_type = std::common_type_t<T, double>;

private:
	T value_;                     ///< The computed value
	error_type cumulative_error_; ///< Running sum of absolute errors
	uint64_t op_count_;       ///< Number of operations performed
	uint64_t absorptions_;    ///< Count of absorption events (smaller operand lost)

	/// Detect absorption: when smaller operand loses significant bits
	/// Returns the number of bits lost from the smaller operand (0 if no significant absorption)
	/// Absorption is counted when at least half the mantissa bits are lost
	static double detect_absorption(T a, T b, T result) noexcept {
		if (result == T(0)) return 0.0;
		T larger = std::abs(a) > std::abs(b) ? std::abs(a) : std::abs(b);
		T smaller = std::abs(a) < std::abs(b) ? std::abs(a) : std::abs(b);
		if (smaller == T(0) || larger == T(0)) return 0.0;

		// Bits lost = log2(|larger| / |smaller|) when |larger| > |smaller|
		// This represents how many bit positions the smaller operand is shifted
		// relative to the larger during alignment for addition
		double magnitude_ratio = static_cast<double>(larger) / static_cast<double>(smaller);
		if (magnitude_ratio <= 1.0) return 0.0;  // Operands are equal magnitude

		double bits_lost = std::log2(magnitude_ratio);

		// Only count as absorption if more than half the mantissa bits are lost
		// This means the smaller operand contributes less than sqrt(ULP) of its value
		constexpr double absorption_threshold = std::numeric_limits<T>::digits / 2.0;
		if (bits_lost > absorption_threshold) {
			return bits_lost;
		}
		return 0.0;  // Not significant absorption
	}

	/// The rounding error of a product a * b whose exact residual may underflow: below
	/// min() * 2^digits the fma (or Dekker) residual a * b - p is rounded, and 2^-600 * 2^-500
	/// was reported exact with p = 0 (#2260). The operands are scaled, exactly, into [1, 2), where
	/// the scaled product ps + rs is exact; p * 2^-(ea+eb) is exact and within a factor 2 of ps, or
	/// 0, so their difference is exact too (as division does, #2219). A nonzero error below
	/// error_type's range is stored as its denorm_min.
	// |v| e, for an error e carried into a product: a nonzero term below error_type's range is
	// denorm_min, not 0, as division keeps its residual. TrackedExact(2^-600) * 2^-500 is 0 with
	// error denorm_min, and times 0.5 its error rounded to 0 and read as exact (CodeRabbit on #2263).
	// An exact zero value, or no error, contributes nothing.
	static error_type propagated(T v, error_type e) {
		if (e == error_type(0) || v == T(0)) return error_type(0);
		const error_type term = std::abs(static_cast<error_type>(v)) * e;
		return (term == error_type(0)) ? std::numeric_limits<error_type>::denorm_min() : term;
	}

	static error_type product_error(T a, T b, T p, T residual) {
		if (!std::isfinite(a) || !std::isfinite(b) || a == T(0) || b == T(0)) return std::abs(static_cast<error_type>(residual));
		const int ea = std::ilogb(a);
		const int eb = std::ilogb(b);
		if (ea + eb >= std::numeric_limits<T>::min_exponent + std::numeric_limits<T>::digits) {
			return std::abs(static_cast<error_type>(residual));   // every bit of a * b at or above denorm_min
		}
		const T as = std::scalbn(a, -ea);
		const T bs = std::scalbn(b, -eb);
		T rs;
		const T ps = detail::tracked_two_prod(as, bs, rs);
		// ps - p is exact (p is ps rounded to fewer bits); the sum with rs is formed in error_type, where
		// T would drop rs: TrackedExact<float> of ((1 + 2^-23) 2^-80)^2 lost 2^-206 (CodeRabbit on #2263)
		const error_type err_s = static_cast<error_type>(ps - std::scalbn(p, -(ea + eb))) + static_cast<error_type>(rs);
		if (err_s == error_type(0)) return error_type(0);
		const error_type e = std::abs(std::ldexp(err_s, ea + eb));
		return (e == error_type(0)) ? std::numeric_limits<error_type>::denorm_min() : e;
	}

public:
	// ========================================================================
	// Constructors
	// ========================================================================

	/// Default constructor: zero value with no error
	constexpr TrackedExact() noexcept
		: value_(T(0)), cumulative_error_(error_type(0)), op_count_(0), absorptions_(0) {}

	/// Construct from a value (no error initially)
	constexpr TrackedExact(T v) noexcept
		: value_(v), cumulative_error_(error_type(0)), op_count_(0), absorptions_(0) {}

	/// Construct with explicit error, op count, and absorptions (internal use)
	constexpr TrackedExact(T v, error_type err, uint64_t ops, uint64_t absorb = 0) noexcept
		: value_(v), cumulative_error_(err), op_count_(ops), absorptions_(absorb) {}

	// Copy and move
	constexpr TrackedExact(const TrackedExact&) noexcept = default;
	constexpr TrackedExact(TrackedExact&&) noexcept = default;
	constexpr TrackedExact& operator=(const TrackedExact&) noexcept = default;
	constexpr TrackedExact& operator=(TrackedExact&&) noexcept = default;

	/// Assign from raw value (resets error and absorptions)
	constexpr TrackedExact& operator=(T v) noexcept {
		value_ = v;
		cumulative_error_ = error_type(0);
		op_count_ = 0;
		absorptions_ = 0;
		return *this;
	}

	// ========================================================================
	// Accessors
	// ========================================================================

	/// Get the computed value
	constexpr T value() const noexcept { return value_; }

	/// Get cumulative absolute error
	constexpr error_type error() const noexcept { return cumulative_error_; }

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

	/// Relative error (error / |value|)
	/// A zero value with a nonzero error has an infinite relative error, as for TrackedBounded
	/// and TrackedLNS (#1546): it returned 0, so valid_bits reported full precision for a
	/// cancellation that left nothing (#2203). A subnormal value is divided by, not treated as 0.
	/// The ratio is formed in common_type<T, double>: a long double of 2^1024 is inf in double.
	double relative_error() const noexcept {
		using P = std::common_type_t<T, double>;
		const P v = std::abs(static_cast<P>(value_));
		if (v == P(0)) return (cumulative_error_ == 0.0) ? 0.0 : std::numeric_limits<double>::infinity();
		return static_cast<double>(static_cast<P>(cumulative_error_) / v);
	}

	/// Estimate of valid bits remaining
	/// -log2(relative_error) gives bits of accuracy, capped at type precision
	double valid_bits() const noexcept {
		constexpr double type_precision = static_cast<double>(std::numeric_limits<T>::digits);
		double rel_err = relative_error();
		if (rel_err <= 0.0) return type_precision;
		return std::min(type_precision, std::max(0.0, -std::log2(rel_err)));
	}

	/// ULPs of error
	/// in ulps of |value|: the gap above |value|. nextafter(value, +inf) - value is the gap
	/// toward zero for a negative value, half an ulp at -1.0 (#2203).
	double ulps_error() const noexcept {
		// divided in common_type<T, double>: an x87 gap of 2^-1113 is 0 in double
		using P = std::common_type_t<T, double>;
		if (value_ == T(0)) return (cumulative_error_ == 0.0) ? 0.0 : static_cast<double>(static_cast<P>(cumulative_error_) / static_cast<P>(std::numeric_limits<T>::denorm_min()));
		const T mag = std::abs(value_);
		T ulp = std::nextafter(mag, std::numeric_limits<T>::infinity()) - mag;
		if (!std::isfinite(ulp)) ulp = mag - std::nextafter(mag, T(0));   // max(): the gap below
		return static_cast<double>(static_cast<P>(cumulative_error_) / static_cast<P>(ulp));
	}

	/// Is the result exact (no accumulated error)?
	bool is_exact() const noexcept {
		return cumulative_error_ == 0.0;
	}

	// ========================================================================
	// Arithmetic Operators
	// ========================================================================

	/// Addition with exact error tracking and absorption detection
	TrackedExact operator+(const TrackedExact& rhs) const {
		T err;
		T sum = detail::tracked_two_sum(value_, rhs.value_, err);
		error_type total_error = cumulative_error_ + rhs.cumulative_error_ + std::abs(static_cast<error_type>(err));

		// Detect absorption: when a small operand is swallowed by a large one
		uint64_t total_absorptions = absorptions_ + rhs.absorptions_;
		double bits_lost = detect_absorption(value_, rhs.value_, sum);
		if (bits_lost > 0.0) {
			++total_absorptions;
		}

		return TrackedExact(sum, total_error, op_count_ + rhs.op_count_ + 1, total_absorptions);
	}

	/// Addition with scalar
	TrackedExact operator+(T rhs) const {
		return *this + TrackedExact(rhs);
	}

	/// Subtraction with exact error tracking and absorption detection
	TrackedExact operator-(const TrackedExact& rhs) const {
		T err;
		T diff = detail::tracked_two_diff(value_, rhs.value_, err);
		error_type total_error = cumulative_error_ + rhs.cumulative_error_ + std::abs(static_cast<error_type>(err));

		// Detect absorption: when a small operand is swallowed by a large one
		// For subtraction a - b, absorption happens when |b| << |a| and result ~= a
		uint64_t total_absorptions = absorptions_ + rhs.absorptions_;
		double bits_lost = detect_absorption(value_, rhs.value_, diff);
		if (bits_lost > 0.0) {
			++total_absorptions;
		}

		return TrackedExact(diff, total_error, op_count_ + rhs.op_count_ + 1, total_absorptions);
	}

	/// Subtraction with scalar
	TrackedExact operator-(T rhs) const {
		return *this - TrackedExact(rhs);
	}

	/// Unary minus (preserves absorption count)
	TrackedExact operator-() const {
		return TrackedExact(-value_, cumulative_error_, op_count_, absorptions_);
	}

	/// Multiplication with exact error tracking
	/// Error propagation: (a + ea) * (b + eb) = ab + a*eb + b*ea + ea*eb
	/// We track: |a|*err(b) + |b|*err(a) + |rounding_error|
	/// Note: Multiplication doesn't cause absorption, but propagates absorption count
	TrackedExact operator*(const TrackedExact& rhs) const {
		T err;
		T prod = detail::tracked_two_prod(value_, rhs.value_, err);

		// Error propagation: |a| eb + |b| ea, in common_type<T, double> and only for a nonzero
		// error: a long double of 2^2000 narrowed to inf in double, and inf * 0 made an exact
		// product's error NaN
		error_type prop = error_type(0);
		prop += propagated(value_, rhs.cumulative_error_);
		prop += propagated(rhs.value_, cumulative_error_);
		error_type total_error = prop + product_error(value_, rhs.value_, prod, err);

		return TrackedExact(prod, total_error, op_count_ + rhs.op_count_ + 1,
		                    absorptions_ + rhs.absorptions_);
	}

	/// Multiplication with scalar
	TrackedExact operator*(T rhs) const {
		return *this * TrackedExact(rhs);
	}

	/// Division with exact error tracking: q = a / b correctly rounded, its rounding error from
	/// the exact residual a - q*b, and the operands' errors propagated
	/// Note: Division doesn't cause absorption, but propagates absorption count
	TrackedExact operator/(const TrackedExact& rhs) const {
		if (rhs.value_ == T(0)) {
			// Division by zero - return infinity with max error
			return TrackedExact(value_ / rhs.value_,
			                    std::numeric_limits<error_type>::infinity(),
			                    op_count_ + rhs.op_count_ + 1,
			                    absorptions_ + rhs.absorptions_);
		}

		// q = a / b, correctly rounded, and its rounding error from the residual a - q*b, which
		// is exactly representable and which fma forms exactly; the quotient's error is that
		// residual over b. Computing a * (1/b) never counted the rounding of 1/b (#2203). fma, not
		// two_prod: Dekker's split of a huge b (DBL_MAX) overflowed and gave a NaN error.
		const T quot = value_ / rhs.value_;
		const bool finiteOperands = std::isfinite(value_) && std::isfinite(rhs.value_);
		error_type round_error = error_type(0);
		if (finiteOperands && value_ != T(0)) {   // 0 / b is exact
			if (std::isfinite(quot)) {
				// the residual is exact only if nothing underflows: 3*min / 5*min has a residual of
				// 2^-1075, which fma rounded to 0. Both operands are scaled, exactly, into [1, 2);
				// the scaled quotient qs is normal and its residual rs exact. quot = qs * 2^d,
				// rounded once more when it is subnormal; scalbn(quot, -d) is exact and close to
				// qs, so their difference (Sterbenz) is exact too.
				const int ea = std::ilogb(value_);
				const int eb = std::ilogb(rhs.value_);
				const int d = ea - eb;
				const T as = std::scalbn(value_, -ea);
				const T bs = std::scalbn(rhs.value_, -eb);
				const T qs = as / bs;
				// as - qs*bs through two_prod (fma, or Dekker where fmal is untrusted): as - phi
				// is exact by Sterbenz, and the residual itself is representable
				T plo;
				const T phi = detail::tracked_two_prod(qs, bs, plo);
				const T rs = (as - phi) - plo;
				const T err_s = (qs - std::scalbn(quot, -d)) + rs / bs;   // quot's error * 2^-d
				round_error = std::abs(std::ldexp(static_cast<error_type>(err_s), d));
				// a nonzero error below double's range is stored as denorm_min, not 0: denorm_min/2
				// rounds to 0 with an error of 2^-1075, and the quotient claimed to be exact
				if (err_s != T(0) && round_error == error_type(0)) round_error = std::numeric_limits<error_type>::denorm_min();
			}
			else {
				round_error = std::numeric_limits<error_type>::infinity();   // overflow
			}
		}
		// an infinite operand: 1/inf = 0 and inf/2 = inf are exact; only propagation remains

		// propagation: d(a/b) = da / b - q db / b, taken as ea/|b| + |q| (eb/|b|) in at least
		// double, so b is never squared (b*b overflowed for b = 2^600, dropping the error, and underflowed to 0/0
		// for b = 2^-600) and nothing narrows to double before the ratio is formed
		// at least double: a float error of 2^-156 narrowed to float 0 before the division (#2203)
		using P = std::common_type_t<T, double>;
		const P ab = std::abs(static_cast<P>(rhs.value_));
		// x * y / z through exponent scaling: eb / |b| underflowed for 2^1000 / (2^600 +/- 2^-600),
		// whose propagated error 2^400 * 2^-600 / 2^600 = 2^-800 is representable
		auto scaled = [](P x, P y, P z) -> P {
			if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || x == P(0) || y == P(0)) return x * y / z;
			int ex = 0, ey = 0, ez = 0;
			const P mx = std::frexp(x, &ex), my = std::frexp(y, &ey), mz = std::frexp(z, &ez);
			return std::ldexp(mx * my / mz, ex + ey - ez);
		};
		P prop = P(0);
		if (cumulative_error_ != 0.0) prop += scaled(static_cast<P>(cumulative_error_), P(1), ab);
		if (rhs.cumulative_error_ != 0.0) prop += scaled(std::abs(static_cast<P>(quot)), static_cast<P>(rhs.cumulative_error_), ab);
		error_type total_error = prop + round_error;
		// a nonzero propagated error below double's range is stored as denorm_min, not 0, as the
		// rounding error is: an inexact operand never makes an exact quotient
		// (x +/- e) / inf is exactly 0: only a finite divisor leaves a propagated error to keep
		const bool propagates = std::isfinite(rhs.value_)
		    && (cumulative_error_ != 0.0 || (rhs.cumulative_error_ != 0.0 && quot != T(0)));
		if (propagates && total_error == error_type(0)) total_error = std::numeric_limits<error_type>::denorm_min();

		return TrackedExact(quot, total_error, op_count_ + rhs.op_count_ + 1,
		                    absorptions_ + rhs.absorptions_);
	}

	/// Division with scalar
	TrackedExact operator/(T rhs) const {
		return *this / TrackedExact(rhs);
	}

	// ========================================================================
	// Compound Assignment Operators
	// ========================================================================

	TrackedExact& operator+=(const TrackedExact& rhs) {
		*this = *this + rhs;
		return *this;
	}

	TrackedExact& operator+=(T rhs) {
		*this = *this + TrackedExact(rhs);
		return *this;
	}

	TrackedExact& operator-=(const TrackedExact& rhs) {
		*this = *this - rhs;
		return *this;
	}

	TrackedExact& operator-=(T rhs) {
		*this = *this - TrackedExact(rhs);
		return *this;
	}

	TrackedExact& operator*=(const TrackedExact& rhs) {
		*this = *this * rhs;
		return *this;
	}

	TrackedExact& operator*=(T rhs) {
		*this = *this * TrackedExact(rhs);
		return *this;
	}

	TrackedExact& operator/=(const TrackedExact& rhs) {
		*this = *this / rhs;
		return *this;
	}

	TrackedExact& operator/=(T rhs) {
		*this = *this / TrackedExact(rhs);
		return *this;
	}

	// ========================================================================
	// Comparison Operators
	// ========================================================================

	bool operator==(const TrackedExact& rhs) const noexcept {
		return value_ == rhs.value_;
	}

	bool operator!=(const TrackedExact& rhs) const noexcept {
		return value_ != rhs.value_;
	}

	bool operator<(const TrackedExact& rhs) const noexcept {
		return value_ < rhs.value_;
	}

	bool operator<=(const TrackedExact& rhs) const noexcept {
		return value_ <= rhs.value_;
	}

	bool operator>(const TrackedExact& rhs) const noexcept {
		return value_ > rhs.value_;
	}

	bool operator>=(const TrackedExact& rhs) const noexcept {
		return value_ >= rhs.value_;
	}

	// ========================================================================
	// Mathematical Functions
	// ========================================================================

	/// Square with optimized error tracking (propagates absorptions)
	TrackedExact sqr() const {
		T err;
		T sq = detail::tracked_two_sqr(value_, err);

		// Error propagation: (a + ea)^2 = a^2 + 2*a*ea + ea^2; only with an error to propagate:
		// 2 * |DBL_MAX| * 0 is inf * 0 = NaN, which hid sqr(DBL_MAX)'s infinite error
		error_type prop_error = error_type(2) * propagated(value_, cumulative_error_);
		error_type total_error = prop_error + product_error(value_, value_, sq, err);

		return TrackedExact(sq, total_error, op_count_ + 1, absorptions_);
	}

	// ========================================================================
	// Reporting
	// ========================================================================

	/// Output a detailed report of the tracked value
	void report(std::ostream& os) const {
		os << "TrackedExact Report:\n";
		os << "  Value:          " << std::setprecision(17) << value_ << '\n';
		os << "  Abs Error:      " << std::scientific << cumulative_error_ << '\n';
		os << "  Rel Error:      " << relative_error() << '\n';
		os << "  Valid bits:     " << std::fixed << std::setprecision(1) << valid_bits() << '\n';
		os << "  ULPs error:     " << std::scientific << ulps_error() << '\n';
		os << "  Operations:     " << op_count_ << '\n';
		os << "  Absorptions:    " << absorptions_ << '\n';
		os << "  Is exact:       " << (is_exact() ? "yes" : "no") << '\n';
	}
};

// ============================================================================
// Stream Operators
// ============================================================================

template<typename T>
inline std::ostream& operator<<(std::ostream& os, const TrackedExact<T>& v) {
	return os << v.value();
}

// ============================================================================
// Free Function Mathematical Operations
// ============================================================================

/// Absolute value (preserves absorptions)
template<typename T>
TrackedExact<T> abs(const TrackedExact<T>& v) {
	return TrackedExact<T>(std::abs(v.value()), v.error(), v.operations(), v.absorptions());
}

/// Square root with error propagation (preserves absorptions)
/// sqrt(a + ea) ~= sqrt(a) + ea/(2*sqrt(a))
template<typename T>
TrackedExact<T> sqrt(const TrackedExact<T>& v) {
	T result = std::sqrt(v.value());
	if (result == T(0)) {
		// sqrt(0) is exact, and an error e in the operand moves the root by up to sqrt(e): the
		// derivative 0.5 / 0 times an error of 0 was NaN (#2203)
		return TrackedExact<T>(result, std::sqrt(v.error()), v.operations() + 1, v.absorptions());
	}
	// Error propagation: d/da sqrt(a) = 1/(2*sqrt(a))
	using E = typename TrackedExact<T>::error_type;
	E derivative = E(0.5) / static_cast<E>(result);
	E prop_error = std::abs(derivative) * v.error();
	// Add rounding error estimate (0.5 ULP for sqrt)
	T ulp = std::abs(std::nextafter(result, std::numeric_limits<T>::infinity()) - result);
	E rounding_error = E(0.5) * static_cast<E>(ulp);
	return TrackedExact<T>(result, prop_error + rounding_error, v.operations() + 1, v.absorptions());
}

/// Square
template<typename T>
TrackedExact<T> sqr(const TrackedExact<T>& v) {
	return v.sqr();
}

// ============================================================================
// Scalar + TrackedExact operations (for commutativity)
// ============================================================================

template<typename T>
TrackedExact<T> operator+(T lhs, const TrackedExact<T>& rhs) {
	return TrackedExact<T>(lhs) + rhs;
}

template<typename T>
TrackedExact<T> operator-(T lhs, const TrackedExact<T>& rhs) {
	return TrackedExact<T>(lhs) - rhs;
}

template<typename T>
TrackedExact<T> operator*(T lhs, const TrackedExact<T>& rhs) {
	return TrackedExact<T>(lhs) * rhs;
}

template<typename T>
TrackedExact<T> operator/(T lhs, const TrackedExact<T>& rhs) {
	return TrackedExact<T>(lhs) / rhs;
}

// ============================================================================
// Type tag for TrackedExact
// ============================================================================

template<typename T>
inline std::string type_tag(const TrackedExact<T>& = {}) {
	return "TrackedExact<" + std::string(typeid(T).name()) + ">";
}

}} // namespace sw::universal
