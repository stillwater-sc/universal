#pragma once
// mathlib_benchmark.hpp: a harness that measures the math library of a number system on one scale (#2164)
//
// For one type T and one function (sqrt, exp, log, and since #2282 exp2, log2, atan, tanh, erf) it measures
//   * performance: evaluations per second over a fixed input set, the median over repeats;
//   * accuracy: each result against a reference computed in efloat well past T's precision,
//     reported as decimal digits of accuracy, -log10(|y - y_ref| / |y_ref|): the worst case,
//     the median and the mean, and, where T has neighbouring encodings to compare with, the
//     fraction of results that are correctly rounded.
//
// The reference. Every input and every result of T is converted to efloat EXACTLY (see
// to_oracle below), and the reference function is efloat's own, evaluated at T's precision
// plus at least 128 bits. efloat's functions, these among them, are checked bit for bit against MPFR
// (benchmark/accuracy/efloat/mpfr_check.cpp, #1782), which is what makes them independent of
// the function under test, including the posit math library, which uses efloat as its engine
// at the posit's own precision (#1855).
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <universal/number/efloat/efloat.hpp>

namespace sw { namespace universal { namespace mathlib_benchmark {

	// the functions measured: sqrt, exp and log (#2164), and exp2, log2, atan, tanh, erf, sin, cos,
	// tan and pow (#2282). A function's inputs are seeded by its place here: a new one goes at the
	// end, so the inputs of the others stay the same draws
	enum class Fn { Sqrt, Exp, Log, Exp2, Log2, Atan, Tanh, Erf, Sin, Cos, Tan, Pow };
	constexpr int kNrFns = 12;
	inline constexpr Fn kAllFns[kNrFns] = { Fn::Sqrt, Fn::Exp, Fn::Log, Fn::Exp2, Fn::Log2, Fn::Atan, Fn::Tanh, Fn::Erf,
	                                        Fn::Sin, Fn::Cos, Fn::Tan, Fn::Pow };
	inline const char* fn_name(Fn f) {
		switch (f) {
		case Fn::Sqrt: return "sqrt";
		case Fn::Exp:  return "exp";
		case Fn::Log:  return "log";
		case Fn::Exp2: return "exp2";
		case Fn::Log2: return "log2";
		case Fn::Atan: return "atan";
		case Fn::Tanh: return "tanh";
		case Fn::Erf:  return "erf";
		case Fn::Sin:  return "sin";
		case Fn::Cos:  return "cos";
		case Fn::Tan:  return "tan";
		case Fn::Pow:  return "pow";
		}
		return "?";
	}
	inline bool parse_fn(const std::string& name, Fn& f) {
		for (Fn g : kAllFns) if (name == fn_name(g)) { f = g; return true; }
		return false;
	}
	inline std::string fn_list() {
		std::string s;
		for (Fn g : kAllFns) s += (s.empty() ? "" : "|") + std::string(fn_name(g));
		return s;
	}

	// The five shapes of domain:
	//   exponential (exp, exp2): x of either sign, bounded so that the result stays in range
	//   logarithmic (log, log2): x > 0, with the result in range
	//   saturating (atan, tanh, erf): x of either sign, odd, and, past a magnitude that depends on
	//     the precision, +-1 (tanh, erf) or +-pi/2 (atan) to the last bit: saturation_log2()
	//   periodic (sin, cos, tan): x of either sign over the whole domain, so that the argument
	//     reduction is measured where x is far larger than pi; the result must be in range (tan
	//     next to a pole can pass maxpos, and sin next to a multiple of pi fall below min())
	//   power (pow): two arguments, x > 0 and y, with x, |y| and the result in the domain:
	//     make_pow_inputs()
	inline bool exponential(Fn f) { return f == Fn::Exp || f == Fn::Exp2; }
	inline bool logarithmic(Fn f) { return f == Fn::Log || f == Fn::Log2; }
	inline bool saturating(Fn f)  { return f == Fn::Atan || f == Fn::Tanh || f == Fn::Erf; }
	inline bool periodic(Fn f)    { return f == Fn::Sin || f == Fn::Cos || f == Fn::Tan; }
	inline bool binary(Fn f)      { return f == Fn::Pow; }

	// log2 |x| past which a saturating function is its limit to `bits` bits, plus one binade
	// of the saturated region, so that returning the limit exactly is measured too:
	//   atan:  pi/2 - atan x ~ 1/x           < 2^-(bits + 1) once x > 2^(bits + 1)
	//   tanh:  1 - tanh x    ~ 2 e^(-2x)     < 2^-(bits + 1) once x > (bits + 2) ln2 / 2
	//   erf:   1 - erf x     < e^(-x^2)      < 2^-(bits + 1) once x^2 > (bits + 1) ln2
	// The width-class driver passes the class width, which bounds every member's precision, so
	// a class shares one domain per function (Config::saturation_bits).
	inline double saturation_log2(Fn f, int bits) {
		const double p = static_cast<double>(std::max(bits, 2));
		const double ln2 = 0.69314718055994530942;
		switch (f) {
		case Fn::Atan: return p + 2.0;
		case Fn::Tanh: return std::log2(0.5 * (p + 2.0) * ln2) + 1.0;
		case Fn::Erf:  return 0.5 * std::log2((p + 1.0) * ln2) + 1.0;
		default:       return std::numeric_limits<double>::infinity();
		}
	}

	// How a value of T reaches the reference exactly.
	//   Binary:      radix 2 or 16, or a sum of binary limbs: peeled into doubles (to_oracle)
	//   Decimal:     dfloat: its significand digits and decimal exponent, parsed by efloat
	//   Logarithmic: lns holds 2^l and takum_log sqrt(e)^l, with l fixed-point, which no finite
	//                binary expansion holds: l is read exactly and the value computed by efloat's
	//                exp2 or exp at the reference precision (#2282; it went through double, which
	//                past 32 bits reached the last bits of a result near 1)
	enum class Kind { Binary, Decimal, Logarithmic };

	// How the neighbours of a result are found, and what nearest means, for the correctly
	// rounded count.
	//   None:     the type defines no correct rounding to check (multi-component, elastic, hfloat)
	//   Native:   std::nextafter; nearest in value
	//   Encoding: ++ and -- step the encoding by one; nearest in value, or, for a logarithmic
	//             type, which rounds its exponent, nearest in log2
	//   Tapered:  ++ and --, for posit and takum, which round the bit string: where the
	//             encoding still holds fraction bits that is nearest in value, and where it has
	//             run out of them and cuts exponent or regime bits, the midpoint between two
	//             neighbours is their geometric mean. A result nearest in value or in log2
	//             counts; the two disagree elsewhere only in a band about 2^-2p wide.
	enum class Step { None, Native, Encoding, Tapered };

	struct Config {
		unsigned uniform     = 256;      // inputs drawn uniformly in exponent over the domain
		unsigned hard        = 64;       // inputs drawn near the function's hard cases
		// exp and exp2 only: inputs drawn uniformly in x over the domain, on top of the draws
		// uniform in exponent, which crowd next to 0 and leave the far x of the domain to a few
		unsigned linear      = 0;
		unsigned reps        = 5;        // timing repeats; the median is reported
		double   rep_seconds = 0.02;     // each timed repeat runs the input set until it takes this long
		std::uint64_t seed   = 2164;
		// the width-class benchmark (#2277) samples every type of a class on one domain: when
		// set, the inputs are drawn from [2^domain_lo, 2^domain_hi] intersected with T's own range
		bool     has_domain  = false;
		double   domain_lo   = 0.0, domain_hi = 0.0;   // log2 of the magnitudes
		bool     keep_points = false;   // keep every scored result in Row::points
		int      saturation_bits = 0;   // the precision that bounds atan, tanh and erf's domain; 0: T's own
	};

	// one scored result: the input, its decimal digits of accuracy and its error in ULPs of T
	struct Point {
		double x{ 0 };        // the input's value, as a double
		double log2x{ 0 };    // log2 |input|, also where the input is past double's range
		double digits{ 0 };
		double ulps{ 0 };     // |y - ref| over the gap from y to its neighbour toward ref; inf for a NaN or inf result
		double y{ 0 };        // pow: the second argument, as a double
		double log2r{ 0 };    // log2 |reference result|
	};

	struct Row {
		std::string family, type;
		Fn          fn{ Fn::Sqrt };
		int         precision_bits{ 0 };
		unsigned    samples{ 0 };
		unsigned    requested{ 0 };        // uniform + hard: the domain and representability can leave fewer
		double      evals_per_s{ 0 };
		double      worst{ 0 }, median{ 0 }, mean{ 0 };
		double      cap{ 0 };              // the digits a result exact to the last bit scores
		double      correctly_rounded{ -1 };   // fraction; negative when the type defines none
		unsigned    nonfinite{ 0 };        // finite reference, NaN or inf result
		unsigned    inexact_inputs{ 0 };   // values that did not convert exactly (should be 0)
		std::string kind_note;
		double      worst_ulps{ 0 }, median_ulps{ 0 }, mean_ulps{ 0 };   // over the finite results
		double      range_lo{ 0 }, range_hi{ 0 };   // log2 of T's min() and max(), clipped to kExponentCap
		std::vector<Point> points;         // only when Config::keep_points is set
	};

	struct SpecialRow {
		std::string type;
		std::vector<std::pair<std::string, std::string>> cases;   // (expression, result)
	};

	// a point of the precision curve: log2 of a value v of T, and the decimal digits of
	// v / (0.5 ulp(v)), where ulp(v) is the gap from v to the next encoding above it
	struct PrecisionPoint {
		double log2v{ 0 };
		double digits{ 0 };
	};

	// one row of the exhaustive table of a narrow type: an encoding, its value, and per function
	// the result, the exact value, and whether no other encoding is closer
	struct ExhaustiveCell {
		bool        defined{ false };   // the input is in the function's domain
		std::string result, exact;
		bool        correctly_rounded{ false };
	};
	struct ExhaustiveRow {
		std::string bits, value;
		ExhaustiveCell cell[kNrFns];      // indexed by Fn; pow's is unused
		std::vector<ExhaustiveCell> pow;  // pow(this value, y) for every encoding y, in encoding order
	};

	using Runner          = std::function<Row(Fn, const Config&)>;
	using SpecialRunner   = std::function<SpecialRow()>;
	using RangeRunner     = std::function<std::pair<double, double>()>;
	using PrecisionRunner = std::function<std::vector<PrecisionPoint>(unsigned)>;
	using TableRunner     = std::function<std::vector<ExhaustiveRow>()>;
	struct Entry {
		std::string     family, name;
		Runner          run;
		SpecialRunner   specials;
		unsigned        width{ 0 };   // the encoding's width in bits, for the width classes (#2277)
		bool            sets_domain{ true };   // its range bounds its class's domain
		RangeRunner     range;        // log2 of min() and max()
		PrecisionRunner precision;
		TableRunner     table;        // only for the 4-bit class
	};
	struct Skipped {
		std::string family, name, reason;
		unsigned    width{ 0 };   // for a type of a width class (#2277)
	};

	inline std::vector<Entry>& registry() { static std::vector<Entry> r; return r; }
	inline std::vector<Skipped>& skipped() { static std::vector<Skipped> s; return s; }

	// keep a value alive without letting the optimizer see through it
	template<typename T>
	inline void keep(const T& v) {
#if defined(__GNUC__) || defined(__clang__)
		asm volatile("" : : "r"(&v) : "memory");
#else
		// read the value's bytes into a volatile: the result must exist before the read
		static volatile unsigned char sink;
		const unsigned char* bytes = reinterpret_cast<const unsigned char*>(&v);
		unsigned char folded = 0;
		for (std::size_t i = 0; i < sizeof(T); ++i) folded = static_cast<unsigned char>(folded ^ bytes[i]);
		sink = folded;
#endif
	}

	///////////////////////////////////////////////////////////////////////////////////
	// the precision of T in bits, and the reference that covers it

	template<typename T>
	constexpr int precision_bits() {
		using L = std::numeric_limits<T>;
		if constexpr (L::radix == 10) return static_cast<int>(L::digits * 3.3219280948873623) + 1;
		else if constexpr (L::radix == 16) return 4 * L::digits;
		else return L::digits;
	}

	// efloat limbs are 32 bits; the reference carries T's precision plus at least 128 bits
	template<int bits>
	constexpr unsigned oracle_limbs() {
		static_assert(bits + 128 <= 2560, "no reference tier covers this precision");
		if constexpr (bits + 128 <= 256) return 8;
		else if constexpr (bits + 128 <= 512) return 16;
		else if constexpr (bits + 128 <= 1024) return 32;
		else return 80;
	}

	template<typename T>
	using oracle_t = efloat<oracle_limbs<precision_bits<T>()>()>;

	// the sampled exponent range is clipped here; it covers every bounded type on the list
	// (fp256 reaches 2^262143) and keeps efloat, whose exponent is unbounded, finite
	constexpr int kExponentCap = 262144;

	///////////////////////////////////////////////////////////////////////////////////
	// value classification that works for natives and every Universal type

	template<typename T>
	bool is_finite_value(const T& v) {
		if constexpr (std::is_floating_point_v<T>) {
			return std::isfinite(v);
		}
		else {
			if constexpr (requires { v.isnar(); }) { if (v.isnar()) return false; }
			if constexpr (requires { v.isnan(); }) { if (v.isnan()) return false; }
			if constexpr (requires { v.isinf(); }) { if (v.isinf()) return false; }
			return true;
		}
	}

	template<typename T>
	bool is_zero_value(const T& v) { return v == T(0); }

	///////////////////////////////////////////////////////////////////////////////////
	// T to the reference, exactly

	// x is finite and nonzero. Peel it into doubles: h = double(r), r -= T(h), with r kept in
	// double's normal range by powers of 2, which are exact for every binary type (a tapered
	// type gains precision moving toward 1, never loses it). r is rescaled before every step,
	// because the residual of a value near the bottom of double's range soon falls below it.
	// T(h) is exact because h carries at most 53 bits and, when T carries fewer at that
	// magnitude, h == r. Each step removes the leading bits, so the loop ends with r == 0 after
	// about precision / 53 steps. A conversion that does not round to nearest still converges,
	// only more slowly; one that does not converge leaves r != 0, and the value is reported as
	// an inexact conversion.
	template<typename O, typename T>
	bool peel_to_oracle(T r, O& acc) {
		acc = O(0);
		std::int64_t e2 = 0;   // the value is r * 2^e2
		const T down = T(std::ldexp(1.0, -960));
		const T up   = T(std::ldexp(1.0, 960));
		const T sixteenth = T(0.0625);
		const bool wide = precision_bits<T>() > 53;
		const double dmax = double(std::numeric_limits<T>::max());   // inf when max() is past double
		// a value below min() 2^(precision + 8) is lifted by 2^lift_bits, a power of 16 at least
		// that large, before it is peeled; min() at or below 2^-900 is handled by `up` already
		const int lift_bits = 4 * ((precision_bits<T>() + 8 + 3) / 4);
		const double dmin = double(std::numeric_limits<T>::min());
		// (only when the range has room: a lifted value stays below min() 2^(2 lift_bits) < max())
		const double dlow = (wide && dmin > 0x1p-900 && std::ldexp(dmin, 2 * lift_bits) < dmax) ? std::ldexp(dmin, lift_bits) : 0.0;
		const T lift = T(std::ldexp(1.0, lift_bits));
		for (int k = 0; k < 4096; ++k) {
			if (is_zero_value(r)) break;
			const double a = std::fabs(double(r));
			if (std::isinf(a) || a > 0x1p960) { r = r * down; e2 += 960; continue; }
			if (a < 0x1p-900) { r = r * up; e2 -= 960; continue; }
			// a significand wider than double's can round up past max(): hfp64's max() is
			// 2^252 - 2^196, and double(max()) is 2^252. T(2^252) then saturates back to max(),
			// the residual reads 0, and the peel would add 2^196 that is not there. Scaling by
			// 1/16 first is exact for binary and hex formats, and moves a tapered one toward 1.
			if (wide && a >= dmax) { r = r * sixteenth; e2 += 4; continue; }
			// and near the bottom of a narrow exponent range, the residual r - h of a wide
			// significand can fall below min() and flush to zero: hfp128 keeps 112 bits down to
			// 2^-260, so the bits of a result near 2^-226 past the first 53 were lost (#2167).
			// Scaling by a power of 16 is exact for binary and hex formats.
			if (wide && a < dlow) { r = r * lift; e2 -= lift_bits; continue; }
			const double h = double(r);
			O term(h);
			term.setexponent(term.scale() + e2);
			acc += term;
			r = r - T(h);
		}
		return is_zero_value(r);
	}

	// A logarithmic value, nonzero and finite: its l exactly, and its value at the reference
	// precision. takum_log gives l = c + N / 2^q (to_log_value) and holds sqrt(e)^l; lns holds 2^l,
	// with l the two's complement field below the sign bit and rbits of it fraction bits.
	template<typename O, typename T>
	bool log_to_oracle(const T& x, O& out) {
		bool negative = false;
		O l(0);
		// the value carries the reference's precision relative to itself, which leaves an error
		// of |x| 2^-bits: for sin, cos and tan that error is in the phase, and past 2^(bits - p)
		// it reaches the result's last bit. So the exponent is widened by the value's binary
		// magnitude, and the value keeps every bit below 1 that the reference does (#2282)
		auto widen = [](O& e, double log2_magnitude) {
			if (!(log2_magnitude > 0.0)) return;
			const O probe;   // a default-constructed efloat carries the reference's precision
			e.set_precision(probe.get_precision() + static_cast<unsigned>(std::ceil(log2_magnitude)) + 32u);
		};
		if constexpr (requires { typename T::Codec; x.magnitude_bits(); }) {   // takum_log
			const auto lv = to_log_value(x);
			l = O(static_cast<long long>(lv.c)) + ldexp(O(static_cast<unsigned long long>(lv.N)), -static_cast<int>(lv.q));
			O e = ldexp(l, -1);   // the value is e^e
			widen(e, std::fabs(double(e)) * 1.4426950408889634);
			out = exp(e);
			negative = x.sign();
		}
		else if constexpr (requires { T::rbits; x.at(0u); x.sign(); }) {   // lns
			constexpr unsigned field = T::nbits - 1;   // the exponent's bits, below the sign
			for (unsigned b = field; b-- > 0; ) {
				l = l + l;
				if (x.at(b)) l = l + O(1);
			}
			if (x.at(field - 1)) l = l - ldexp(O(1), static_cast<int>(field));   // two's complement
			O e = ldexp(l, -static_cast<int>(T::rbits));   // the value is 2^e
			widen(e, std::fabs(double(e)));
			out = exp2(e);
			negative = x.sign();
		}
		else {
			static_assert(sizeof(T) == 0, "a logarithmic type the reference cannot read");
		}
		if (negative) out = -out;
		return true;
	}

	// returns false when the value did not convert exactly
	template<typename O, Kind kind, typename T>
	bool to_oracle(const T& x, O& out) {
		if (is_zero_value(x)) { out = O(0); return true; }
		if constexpr (std::is_same_v<T, float> || std::is_same_v<T, double>) {
			out = O(double(x));
			return true;
		}
		else if constexpr (kind == Kind::Logarithmic) {
			return log_to_oracle(x, out);
		}
		else if constexpr (kind == Kind::Decimal) {
			bool s; int e;
			typename T::significand_t sig;
			x.unpack(s, e, sig);
			std::string txt = (s ? "-" : "") + T::sig_to_string(sig) + "e" + std::to_string(e);
			return parse(txt, out);
		}
		else {
			return peel_to_oracle(x, out);
		}
	}

	// log2 |v| for a nonzero reference value, as a double
	template<typename O>
	double log2_of(const O& v) {
		O m = abs(v);
		const std::int64_t e = m.scale();
		m.setexponent(0);
		return static_cast<double>(e) + std::log2(double(m));
	}

	///////////////////////////////////////////////////////////////////////////////////
	// inputs

	// m * 2^e in T, m in [1, 2): one rounding when m * 2^e is a normal double, otherwise
	// scaled in steps of 2^960, which the types whose range reaches that far hold exactly. The
	// input is whatever value of T this produces; its exact value is what the reference sees.
	template<typename T>
	T make_value(double m, int e) {
		if (e > -1000 && e < 1000) return T(std::ldexp(m, e));
		T x = T(m);
		const T up = T(std::ldexp(1.0, 960)), down = T(std::ldexp(1.0, -960));
		while (e > 960) { x = x * up; e -= 960; }
		while (e < -960) { x = x * down; e += 960; }
		return x * T(std::ldexp(1.0, e));
	}

	template<typename T>
	T radix_power(int k) {
		const T b = T(std::numeric_limits<T>::radix);
		T x = T(1);
		if (k >= 0) for (int i = 0; i < k; ++i) x = x * b;
		else        for (int i = 0; i < -k; ++i) x = x / b;
		return x;
	}

	// the log2 range [lo, hi] of T's positive normal values, clipped to the exponent cap
	template<typename T, Kind kind>
	std::pair<double, double> log2_range() {
		using O = oracle_t<T>;
		using L = std::numeric_limits<T>;
		const double r2 = std::log2(static_cast<double>(L::radix));
		double lo = -static_cast<double>(kExponentCap), hi = static_cast<double>(kExponentCap);
		if (static_cast<double>(L::min_exponent) * r2 > -kExponentCap) {
			O v; to_oracle<O, kind>(L::min(), v);
			lo = std::max(lo, log2_of(v));
		}
		if (static_cast<double>(L::max_exponent) * r2 < kExponentCap) {
			O v; to_oracle<O, kind>(L::max(), v);
			hi = std::min(hi, log2_of(v));
		}
		return { lo, hi };
	}

	template<typename T>
	T step_up(const T& y) {
		if constexpr (std::is_floating_point_v<T>) return std::nextafter(y, std::numeric_limits<T>::infinity());
		else { T v = y; ++v; return v; }
	}
	template<typename T>
	T step_down(const T& y) {
		if constexpr (std::is_floating_point_v<T>) return std::nextafter(y, -std::numeric_limits<T>::infinity());
		else { T v = y; --v; return v; }
	}

	// v to T through its leading 53 bits: T(double(v)) inside double's range, and past it the
	// significand and the exponent apart, by make_value(), so that neither overflows nor
	// underflows a double on the way
	template<typename T, typename O>
	T leading_to(const O& v) {
		if (v.iszero()) return T(0);
		const double l = log2_of(v);
		if (l > -1000.0 && l < 1000.0) return T(double(v));
		const int e = static_cast<int>(std::floor(l));
		const T x = make_value<T>(double(ldexp(abs(v), -e)), e);
		return v.sign() < 0 ? T(-x) : x;
	}

	// the encoding of T nearest the reference value v: leading_to(v) refined by the residual, 53
	// bits a step, through T's own addition, then the closer of its neighbours if one is. The
	// steps are as many as T's precision needs (a 2048-bit efloat takes up to 43). A value past
	// T's range comes back as whatever T makes of it, and inside() drops it
	template<typename T, Kind kind, typename O>
	T nearest_to(const O& v) {
		constexpr int steps = precision_bits<T>() / 50 + 3;
		T x = leading_to<T>(v);
		for (int i = 0; i < steps && is_finite_value(x); ++i) {
			O X;
			if (!to_oracle<O, kind>(x, X)) break;
			const O r = v - X;
			if (r.iszero()) return x;
			const T dx = leading_to<T>(r);
			if (is_zero_value(dx)) break;
			const T next = x + dx;
			if (next == x) break;
			x = next;
		}
		// elastic types (efloat, ereal) have no next encoding: the refinement is all there is
		if constexpr (!std::is_floating_point_v<T> && !requires(T t) { ++t; --t; }) return x;
		else {
			if (!is_finite_value(x)) return x;
			O X;
			if (!to_oracle<O, kind>(x, X)) return x;
			T best = x;
			O dbest = abs(X - v);
			for (const T& n : { step_up(x), step_down(x) }) {
				O N;
				if (!is_finite_value(n) || !to_oracle<O, kind>(n, N)) continue;
				if (abs(N - v) < dbest) { best = n; dbest = abs(N - v); }
			}
			return best;
		}
	}

	template<typename T, Kind kind>
	std::vector<T> make_pow_inputs(const Config& cfg, std::vector<T>& ys);

	// the inputs of fn, and, for a function of two arguments, the second ones in ys
	template<typename T, Kind kind>
	std::vector<T> make_inputs(Fn fn, const Config& cfg, std::vector<T>* ys = nullptr) {
		using O = oracle_t<T>;
		if (binary(fn)) {
			std::vector<T> unused;
			return make_pow_inputs<T, kind>(cfg, ys ? *ys : unused);
		}
		std::mt19937_64 rng(cfg.seed ^ (static_cast<std::uint64_t>(fn) * 0x9E3779B97F4A7C15ull));
		std::uniform_real_distribution<double> mant(1.0, 2.0);
		std::bernoulli_distribution coin(0.5);
		auto [lo2, hi2] = log2_range<T, kind>();
		if (cfg.has_domain) {
			lo2 = std::max(lo2, cfg.domain_lo);
			hi2 = std::min(hi2, cfg.domain_hi);
		}
		const int  p = precision_bits<T>();
		if (saturating(fn)) hi2 = std::min(hi2, saturation_log2(fn, cfg.saturation_bits > 0 ? cfg.saturation_bits : p));
		std::vector<T> xs;
		if (!(lo2 < hi2)) return xs;
		xs.reserve(cfg.uniform + cfg.hard + (exponential(fn) ? cfg.linear : 0u));

		// is x inside the function's domain, by its exact value?
		const double ln2 = 0.69314718055994530942;
		// the smallest positive normal value of T, exactly: a result below it is an underflow,
		// decided at the reference precision (a log2 rounded through double can round up onto it)
		O tmin(0), tmax(0);
		const bool has_tmin = to_oracle<O, kind>(std::numeric_limits<T>::min(), tmin);
		const bool has_tmax = to_oracle<O, kind>(std::numeric_limits<T>::max(), tmax);
		auto inside = [&](const T& x) {
			if (!is_finite_value(x) || is_zero_value(x)) return false;
			O v;
			if (!to_oracle<O, kind>(x, v)) return false;
			if (exponential(fn)) {
				const double xv = double(v);   // |x| < 2^19 here
				const double scale = (fn == Fn::Exp) ? ln2 : 1.0;
				return xv > lo2 * scale && xv < hi2 * scale;
			}
			if (periodic(fn)) {
				const double l = log2_of(v);   // either sign
				if (l < lo2 || l > hi2) return false;
				// the result in T's range, decided at the reference precision: tan next to a pole
				// can pass maxpos, and sin and tan next to a multiple of pi fall below min()
				const O r = abs(apply_oracle(fn, v));
				if (has_tmin && r < tmin) return false;
				if (has_tmax && tmax < r) return false;
				return true;
			}
			if (saturating(fn)) {
				const double l = log2_of(v);   // odd: either sign
				if (l < lo2 || l > hi2) return false;
				// atan and tanh fall below x: next to the bottom of a narrow range the result can
				// underflow, which, as for log, is a special value with no relative error to score
				return !has_tmin || !(abs(apply_oracle(fn, v)) < tmin);
			}
			if (v.sign() < 0) return false;
			const double l = log2_of(v);
			if (l < lo2 || l > hi2) return false;
			if (logarithmic(fn)) {
				// a result below the normal range is an underflow, which is a special value
				// and has no relative error to score; log(1) = 0 is one too
				const O r = (fn == Fn::Log) ? log(v) : log2(v);
				if (r.iszero()) return false;
				const double lr = log2_of(r);
				return lr >= lo2 && lr <= hi2;
			}
			return true;
		};
		auto add = [&](const T& x) { if (inside(x)) { xs.push_back(x); return true; } return false; };

		auto uniform_int = [&](int a, int b) { return std::uniform_int_distribution<int>(a, std::max(a, b))(rng); };
		// the binades the domain meets: the bottom one can be partial (lns<8,6> starts at 2^-0.98, the
		// 48- and 64-bit classes at 2^-183.94), and inside() drops what falls below 2^lo2 or past max()
		const int elo = static_cast<int>(std::floor(lo2)), ehi = static_cast<int>(std::floor(hi2));

		// Every draw below takes the exponent before the significand, in its own statement: the
		// order in which a call's arguments are evaluated is unspecified (gcc right to left, clang
		// left to right), and a seeded input set must not depend on the compiler.

		// uniform in exponent over the domain
		for (unsigned i = 0, tries = 0; i < cfg.uniform && tries < 64 * cfg.uniform; ++tries) {
			T x = T(0);
			if (exponential(fn)) {
				const double xmax = std::max(-lo2, hi2) * ((fn == Fn::Exp) ? ln2 : 1.0);
				const int top = static_cast<int>(std::floor(std::log2(xmax)));
				const int e = uniform_int(std::min(-8, top), top);
				x = make_value<T>(mant(rng), e);
				if (coin(rng)) x = -x;
			}
			else {
				const int e = uniform_int(elo, ehi);
				x = make_value<T>(mant(rng), e);
				if ((saturating(fn) || periodic(fn)) && coin(rng)) x = -x;
			}
			if (add(x)) ++i;
		}
		// near the hard cases
		for (unsigned i = 0, tries = 0; i < cfg.hard && tries < 64 * cfg.hard; ++tries) {
			T x = T(0);
			switch (fn) {
			case Fn::Exp: { // near 0, where exp(x) = 1 + x + ...
				// below 2^-8 down to the precision, or, for a type whose resolution stops above
				// that (fixpnt<8,4> resolves 2^-4), its smallest exponents
				const int e = -uniform_int(std::min(8, -elo), std::max(std::min(8, -elo), std::min(p + 4, -elo)));
				x = make_value<T>(mant(rng), e);
				if (coin(rng)) x = -x;
				break;
			}
			case Fn::Log: case Fn::Log2: { // near 1, where log(x) = (x - 1) - ...
				const int e = -uniform_int(1, p + 2);
				const T d = make_value<T>(mant(rng), e);
				x = coin(rng) ? T(1) + d : T(1) - d;
				break;
			}
			case Fn::Exp2: { // near 0, and the integers, where the result is exact
				if (coin(rng)) {
					const int e = -uniform_int(std::min(8, -elo), std::max(std::min(8, -elo), std::min(p + 4, -elo)));
					x = make_value<T>(mant(rng), e);
				}
				else {
					const int k = uniform_int(static_cast<int>(std::ceil(lo2)) + 1, static_cast<int>(std::floor(hi2)) - 1);
					x = T(static_cast<double>(k));
				}
				if (coin(rng)) x = -x;
				break;
			}
			case Fn::Atan: case Fn::Tanh: case Fn::Erf: {
				// near 0, where f(x) = c x (1 - ...), and the transition from there to the
				// limit, 1/4 to 16, where neither asymptote holds
				if (coin(rng)) {
					const int e = -uniform_int(std::min(8, -elo), std::max(std::min(8, -elo), std::min(p + 4, -elo)));
					x = make_value<T>(mant(rng), e);
				}
				else {
					const int e = uniform_int(-2, 3);
					x = make_value<T>(mant(rng), e);
				}
				if (coin(rng)) x = -x;
				break;
			}
			case Fn::Sin: case Fn::Cos: case Fn::Tan: {
				// near 0, where sin x ~ tan x ~ x and cos x ~ 1, and the encoding nearest a
				// multiple k pi/2, where sin, cos or tan is next to 0 or a pole and the argument
				// reduction cancels the most. k pi/2 is taken up to 2^(p - 3), past which an ulp
				// of x spans pi/4 and no encoding lies near a multiple by design, and below 2^1000:
				// nearest_to() starts from a double, and a 2048-bit efloat (#2164) would otherwise
				// draw multiples past double's range, which come back infinite and are dropped
				if (coin(rng)) {
					const int e = -uniform_int(std::min(8, -elo), std::max(std::min(8, -elo), std::min(p + 4, -elo)));
					x = make_value<T>(mant(rng), e);
				}
				else {
					const int e = uniform_int(0, std::max(0, std::min({ ehi, p - 3, 1000 })));
					const double m = mant(rng);
					const O half_pi = atan(O(1)) * O(2);
					O k = round(ldexp(O(m), e) / half_pi);
					if (k.iszero()) k = O(1);
					x = nearest_to<T, kind>(k * half_pi);
				}
				if (coin(rng)) x = -x;
				break;
			}
			case Fn::Pow: break;   // make_pow_inputs()
			case Fn::Sqrt: { // powers of the radix: exact results at even powers
				const double r2 = std::log2(static_cast<double>(std::numeric_limits<T>::radix));
				const int k = uniform_int(static_cast<int>(std::ceil(lo2 / r2)), static_cast<int>(std::floor(hi2 / r2)) - 1);
				x = (kind == Kind::Decimal) ? radix_power<T>(std::clamp(k, -400, 400)) : make_value<T>(1.0, static_cast<int>(k * r2));
				break;
			}
			}
			if (add(x)) ++i;
		}
		// exp and exp2: uniform in x, drawn last so that the draws above do not depend on it
		if (exponential(fn)) {
			const double scale = (fn == Fn::Exp) ? ln2 : 1.0;
			std::uniform_real_distribution<double> lin(lo2 * scale, hi2 * scale);
			for (unsigned i = 0, tries = 0; i < cfg.linear && tries < 64 * cfg.linear; ++tries) {
				if (add(T(lin(rng)))) ++i;
			}
		}
		return xs;
	}

	// pow: x > 0 and y, with x, |y| and the result inside the domain [2^lo2, 2^hi2] and the result
	// inside T's normal range, decided at the reference precision. Two sets (#2282):
	//   uniform: x uniform in exponent, with y each of 0.5, 2.5, -1.75 and 1/3 (as T rounds it) in
	//     equal shares; x's exponent is drawn over the binades where y log2 x meets the domain
	//   hard: x next to 1 and |y| large. x = 1 +- d, d = m 2^-e, and y is the encoding nearest
	//     L / log2 x for a result near 2^L. The result inherits the error of log x times
	//     |y log x| = |L| ln 2: a pow that forms y log x at T's own precision loses about log2 |L|
	//     bits, and more where log x is formed from a rounded 1 - x
	template<typename T, Kind kind>
	std::vector<T> make_pow_inputs(const Config& cfg, std::vector<T>& ys) {
		using O = oracle_t<T>;
		std::mt19937_64 rng(cfg.seed ^ (static_cast<std::uint64_t>(Fn::Pow) * 0x9E3779B97F4A7C15ull));
		std::uniform_real_distribution<double> mant(1.0, 2.0);
		std::bernoulli_distribution coin(0.5);
		auto [lo2, hi2] = log2_range<T, kind>();
		if (cfg.has_domain) {
			lo2 = std::max(lo2, cfg.domain_lo);
			hi2 = std::min(hi2, cfg.domain_hi);
		}
		const int p = precision_bits<T>();
		std::vector<T> xs;
		ys.clear();
		if (!(lo2 < hi2)) return xs;
		xs.reserve(cfg.uniform + cfg.hard);
		ys.reserve(cfg.uniform + cfg.hard);
		const double ln2 = 0.69314718055994530942;
		O tmin(0), tmax(0);
		const bool has_tmin = to_oracle<O, kind>(std::numeric_limits<T>::min(), tmin);
		const bool has_tmax = to_oracle<O, kind>(std::numeric_limits<T>::max(), tmax);
		auto in_domain = [&](const O& v) { const double l = log2_of(v); return l >= lo2 && l <= hi2; };
		auto add = [&](const T& x, const T& y) {
			if (!is_finite_value(x) || is_zero_value(x) || !is_finite_value(y) || is_zero_value(y)) return false;
			O X, Y;
			if (!to_oracle<O, kind>(x, X) || !to_oracle<O, kind>(y, Y)) return false;
			if (X.sign() < 0 || !in_domain(X) || !in_domain(Y)) return false;
			const O r = pow(X, Y);
			if (r.iszero() || (has_tmin && r < tmin) || (has_tmax && tmax < r) || !in_domain(r)) return false;
			xs.push_back(x);
			ys.push_back(y);
			return true;
		};
		auto uniform_int = [&](int a, int b) { return std::uniform_int_distribution<int>(a, std::max(a, b))(rng); };

		// uniform in the exponent of x, for each fixed y in turn
		const double fixed_y[4] = { 0.5, 2.5, -1.75, 1.0 / 3.0 };
		for (unsigned j = 0; j < 4; ++j) {
			const unsigned share = cfg.uniform / 4 + (j < cfg.uniform % 4 ? 1u : 0u);
			const T y = T(fixed_y[j]);
			if (!is_finite_value(y) || is_zero_value(y)) continue;
			const double yv = double(y);
			double a = lo2 / yv, b = hi2 / yv;   // y log2 x inside [lo2, hi2]
			if (a > b) std::swap(a, b);
			a = std::max(a, lo2);
			b = std::min(b, hi2);
			if (!(a < b)) continue;
			for (unsigned i = 0, tries = 0; i < share && tries < 64 * share; ++tries) {
				// every binade [2^e, 2^(e+1)) that meets [a, b]; add() drops the part outside it
				const int e = uniform_int(static_cast<int>(std::floor(a)), static_cast<int>(std::floor(b)));
				const T x = make_value<T>(mant(rng), e);
				if (add(x, y)) ++i;
			}
		}
		// x next to 1, y large
		const double lmax = std::max(-lo2, hi2);
		const int ktop = std::max(0, static_cast<int>(std::floor(std::log2(lmax))));
		for (unsigned i = 0, tries = 0; i < cfg.hard && tries < 64 * cfg.hard; ++tries) {
			// the result's binary exponent L: |L| = m 2^k, uniform in k up to the domain's edge
			const int k = uniform_int(0, ktop);
			double L = std::ldexp(mant(rng), k);
			if (coin(rng)) L = -L;
			// |y| ~ |L| ln2 / d = |L| ln2 2^e / m stays inside the domain, and d inside T's precision
			const int emax = std::min(p + 2, static_cast<int>(std::floor(hi2 - std::log2(std::fabs(L) * ln2))) - 1);
			const int e = uniform_int(1, std::max(1, emax));
			const T d = make_value<T>(mant(rng), -e);
			const T x = coin(rng) ? T(1) + d : T(1) - d;
			if (L < lo2 || L > hi2 || emax < 1) continue;
			O X;
			if (!is_finite_value(x) || is_zero_value(x) || !to_oracle<O, kind>(x, X) || X.sign() < 0 || X == O(1)) continue;
			const T y = nearest_to<T, kind>(O(L) / log2(X));
			if (add(x, y)) ++i;
		}
		return xs;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// the functions

	// y is pow's second argument; the functions of one argument ignore it
	template<typename T>
	T apply(Fn fn, const T& x, const T& y = T(0)) {
		using std::sqrt; using std::exp; using std::log; using std::exp2; using std::log2;
		using std::atan; using std::tanh; using std::erf; using std::sin; using std::cos; using std::tan; using std::pow;
		switch (fn) {
		case Fn::Sqrt: return sqrt(x);
		case Fn::Exp:  return exp(x);
		case Fn::Log:  return log(x);
		case Fn::Exp2: return exp2(x);
		case Fn::Log2: return log2(x);
		case Fn::Atan: return atan(x);
		case Fn::Tanh: return tanh(x);
		case Fn::Erf:  return erf(x);
		case Fn::Sin:  return sin(x);
		case Fn::Cos:  return cos(x);
		case Fn::Tan:  return tan(x);
		case Fn::Pow:  return T(pow(x, y));
		}
		return x;
	}

	inline double median_of(std::vector<double> v) {
		if (v.empty()) return 0.0;
		std::sort(v.begin(), v.end());
		const std::size_t n = v.size();
		return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
	}

	template<typename T>
	double evals_per_second(Fn fn, const std::vector<T>& xs, const Config& cfg, const std::vector<T>& ys = {}) {
		if (xs.empty()) return 0.0;
		using clock = std::chrono::steady_clock;
		const bool two = binary(fn) && ys.size() == xs.size();
		auto pass = [&]() {
			for (std::size_t i = 0; i < xs.size(); ++i) { T r = apply(fn, xs[i], two ? ys[i] : T(0)); keep(r); }
		};
		// warm up, and size a repeat so it runs at least rep_seconds
		auto t0 = clock::now();
		pass();
		const double once = std::chrono::duration<double>(clock::now() - t0).count();
		const unsigned passes = once > 0.0 ? static_cast<unsigned>(std::max(1.0, std::ceil(cfg.rep_seconds / once))) : 1000u;
		std::vector<double> t;
		for (unsigned r = 0; r < std::max(1u, cfg.reps); ++r) {
			auto a = clock::now();
			for (unsigned k = 0; k < passes; ++k) pass();
			t.push_back(std::chrono::duration<double>(clock::now() - a).count());
		}
		const double m = median_of(t);
		return m > 0.0 ? static_cast<double>(passes) * static_cast<double>(xs.size()) / m : 0.0;
	}

	template<typename O>
	O apply_oracle(Fn fn, const O& x, const O& y = O(0)) {
		switch (fn) {
		case Fn::Sqrt: return sqrt(x);
		case Fn::Exp:  return exp(x);
		case Fn::Log:  return log(x);
		case Fn::Exp2: return exp2(x);
		case Fn::Log2: return log2(x);
		case Fn::Atan: return atan(x);
		case Fn::Tanh: return tanh(x);
		case Fn::Erf:  return erf(x);
		case Fn::Sin:  return sin(x);
		case Fn::Cos:  return cos(x);
		case Fn::Tan:  return tan(x);
		case Fn::Pow:  return pow(x, y);
		}
		return x;
	}

	// decimal digits of agreement, -log10(|y - ref| / |ref|), clamped to cap
	template<typename O>
	double digits_of(const O& y, const O& ref, double cap) {
		const O err = abs(y - ref);
		if (err.iszero()) return cap;
		if (ref.iszero()) return 0.0;
		const double d = -(log2_of(err) - log2_of(ref)) * 0.30102999566398120;
		return std::clamp(d, 0.0, cap);
	}

	// the error of a result in units in the last place of T: |Y - ref| over the gap from y to its
	// neighbour on the side of ref (the other neighbour where that one is not finite or is 0). A
	// type with no encoding step (Step::None) has a gap of epsilon() relative to |ref|.
	template<typename T, Kind kind, Step step, typename O>
	double ulps_of(const T& y, const O& Y, const O& ref) {
		const O err = abs(Y - ref);
		if (err.iszero()) return 0.0;
		if (ref.iszero()) return std::numeric_limits<double>::infinity();
		if constexpr (step == Step::None) {
			const double eps = double(std::numeric_limits<T>::epsilon());
			return std::exp2(log2_of(err) - log2_of(ref) - std::log2(eps));
		}
		else {
			const bool up = Y < ref;
			for (const T& n : { up ? step_up(y) : step_down(y), up ? step_down(y) : step_up(y) }) {
				if (!is_finite_value(n) || n == y || is_zero_value(n)) continue;
				O N;
				if (!to_oracle<O, kind>(n, N)) continue;
				const O gap = abs(N - Y);
				if (gap.iszero()) continue;
				return std::exp2(log2_of(err) - log2_of(gap));
			}
			return std::numeric_limits<double>::infinity();
		}
	}

	template<typename T, Kind kind, Step step>
	Row measure(const std::string& family, const std::string& name, Fn fn, const Config& cfg) {
		using O = oracle_t<T>;
		Row row;
		row.family = family;
		row.type = name;
		row.fn = fn;
		row.precision_bits = precision_bits<T>();
		row.cap = (row.precision_bits + 1) * 0.30102999566398120;
		{
			const auto [lo2, hi2] = log2_range<T, kind>();
			row.range_lo = lo2;
			row.range_hi = hi2;
		}

		std::vector<T> ys;   // pow's second arguments
		const std::vector<T> xs = make_inputs<T, kind>(fn, cfg, &ys);
		const bool two = binary(fn);
		row.samples = static_cast<unsigned>(xs.size());
		row.requested = cfg.uniform + cfg.hard + (exponential(fn) ? cfg.linear : 0u);

		std::vector<double> digits, ulps;
		digits.reserve(xs.size());
		ulps.reserve(xs.size());
		if (cfg.keep_points) row.points.reserve(xs.size());
		auto keep_point = [&](const O& X, const O& YARG, const O& REF, double d, double u) {
			if (!cfg.keep_points) return;
			row.points.push_back(Point{ double(X), log2_of(X), d, u, two ? double(YARG) : 0.0, REF.iszero() ? 0.0 : log2_of(REF) });
		};
		unsigned cr = 0, cr_checked = 0;
		for (std::size_t i = 0; i < xs.size(); ++i) {
			const T& x = xs[i];
			const T xarg2 = two ? ys[i] : T(0);
			O X, X2(0);
			if (!to_oracle<O, kind>(x, X)) { ++row.inexact_inputs; continue; }
			if (two && !to_oracle<O, kind>(xarg2, X2)) { ++row.inexact_inputs; continue; }
			const O ref = apply_oracle(fn, X, X2);
			const T y = apply(fn, x, xarg2);
			if (!is_finite_value(y)) {
				// a NaN or infinity for a finite reference is a result, and not a correctly rounded one
				++row.nonfinite;
				digits.push_back(0.0);
				keep_point(X, X2, ref, 0.0, std::numeric_limits<double>::infinity());
				if constexpr (step != Step::None) ++cr_checked;
				continue;
			}
			O Y;
			if (!to_oracle<O, kind>(y, Y)) ++row.inexact_inputs;
			digits.push_back(digits_of(Y, ref, row.cap));
			ulps.push_back(ulps_of<T, kind, step>(y, Y, ref));
			keep_point(X, X2, ref, digits.back(), ulps.back());
			if constexpr (step != Step::None) {
				// correctly rounded: no neighbour of y is closer to the reference, with "closer"
				// as the Step says. Zero is not a candidate: the domains keep every reference
				// inside the normal range, and a posit or takum never rounds a nonzero value to 0.
				const int p = row.precision_bits;
				// distances in log are taken at the reference's precision, |log(v / ref)|: a
				// tapered type's neighbours can be 2^-250 apart, and a logarithmic type's reach
				// 2^-192 at 256 bits. For a logarithmic type, two candidates closer than `tie`
				// are a tie: sqrt of an odd exponent lands exactly on a midpoint, which the
				// reference, at p + 128 bits, holds to far below the tie and far above a cell
				auto log_ratio = [&](const O& v) {
					if (v.iszero() || ref.iszero() || (v.sign() != ref.sign())) return O(-1);
					return abs(log(v / ref));
				};
				const O tie = ldexp(O(1), -(p + 32));
				const O d_lin = abs(Y - ref);
				const O d_ratio = (kind == Kind::Logarithmic || step == Step::Tapered) ? log_ratio(Y) : O(0);
				bool nearest_lin = true, nearest_log = true;
				for (const T& n : { step_up(y), step_down(y) }) {
					if (!is_finite_value(n) || n == y || is_zero_value(n)) continue;
					O N;
					if (!to_oracle<O, kind>(n, N)) continue;
					if (abs(N - ref) < d_lin) nearest_lin = false;
					if constexpr (kind == Kind::Logarithmic) {
						const O dn = log_ratio(N);
						if (d_ratio < O(0) || (!(dn < O(0)) && dn < d_ratio - tie)) nearest_log = false;
					}
					else if constexpr (step == Step::Tapered) {
						const O dn = log_ratio(N);
						if (d_ratio < O(0) || (!(dn < O(0)) && dn < d_ratio)) nearest_log = false;
					}
				}
				bool ok = nearest_lin;
				if constexpr (kind == Kind::Logarithmic) ok = nearest_log;
				else if constexpr (step == Step::Tapered) ok = nearest_lin || nearest_log;
				++cr_checked;
				if (ok) ++cr;
			}
		}
		if (!digits.empty()) {
			row.worst  = *std::min_element(digits.begin(), digits.end());
			row.median = median_of(digits);
			double s = 0.0;
			for (double d : digits) s += d;
			row.mean = s / static_cast<double>(digits.size());
		}
		if (!ulps.empty()) {
			row.worst_ulps  = *std::max_element(ulps.begin(), ulps.end());
			row.median_ulps = median_of(ulps);
			double s = 0.0;
			for (double u : ulps) s += u;
			row.mean_ulps = s / static_cast<double>(ulps.size());
		}
		if constexpr (step != Step::None) {
			row.correctly_rounded = cr_checked ? static_cast<double>(cr) / static_cast<double>(cr_checked) : 0.0;
		}
		row.evals_per_s = evals_per_second(fn, xs, cfg, ys);
		return row;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// special values: reported, not timed and not scored

	template<typename T>
	std::string show(const T& v) {
		if constexpr (requires { v.isnar(); }) { if (v.isnar()) return "NaR"; }
		if constexpr (std::is_floating_point_v<T>) {
			if (std::isnan(v)) return "nan";
			if (std::isinf(v)) return v < 0 ? "-inf" : "inf";
		}
		else {
			if constexpr (requires { v.isnan(); }) { if (v.isnan()) return "nan"; }
			if constexpr (requires { v.isinf(); }) { if (v.isinf()) return v < T(0) ? "-inf" : "inf"; }
		}
		if (v == std::numeric_limits<T>::max()) return "maxpos";
		if (v == -std::numeric_limits<T>::max()) return "-maxpos";
		if (v == T(0)) return "0";
		const double d = double(v);
		char buf[48];
		std::snprintf(buf, sizeof(buf), "%.6g", d);
		return buf;
	}

	template<typename T>
	SpecialRow specials(const std::string& name) {
		using L = std::numeric_limits<T>;
		SpecialRow s;
		s.type = name;
		auto add = [&](const std::string& e, const T& v) { s.cases.emplace_back(e, show(v)); };
		const T zero = T(0), one = T(1), minus1 = T(-1), maxv = L::max();
		add("sqrt(0)", apply(Fn::Sqrt, zero));
		add("sqrt(-1)", apply(Fn::Sqrt, minus1));
		add("exp(0)", apply(Fn::Exp, zero));
		add("exp(maxpos)", apply(Fn::Exp, maxv));
		add("exp(-maxpos)", apply(Fn::Exp, T(-maxv)));
		add("log(1)", apply(Fn::Log, one));
		add("log(0)", apply(Fn::Log, zero));
		add("log(-1)", apply(Fn::Log, minus1));
		add("exp2(0)", apply(Fn::Exp2, zero));
		add("exp2(maxpos)", apply(Fn::Exp2, maxv));
		add("exp2(-maxpos)", apply(Fn::Exp2, T(-maxv)));
		add("log2(1)", apply(Fn::Log2, one));
		add("log2(0)", apply(Fn::Log2, zero));
		add("log2(-1)", apply(Fn::Log2, minus1));
		for (Fn f : { Fn::Atan, Fn::Tanh, Fn::Erf, Fn::Sin, Fn::Cos, Fn::Tan }) {
			add(std::string(fn_name(f)) + "(0)", apply(f, zero));
			add(std::string(fn_name(f)) + "(maxpos)", apply(f, maxv));
			add(std::string(fn_name(f)) + "(-maxpos)", apply(f, T(-maxv)));
		}
		const T two = T(2), half = T(0.5);
		add("pow(0,2)", apply(Fn::Pow, zero, two));
		add("pow(0,-1)", apply(Fn::Pow, zero, minus1));
		add("pow(maxpos,0)", apply(Fn::Pow, maxv, zero));
		add("pow(1,maxpos)", apply(Fn::Pow, one, maxv));
		add("pow(2,maxpos)", apply(Fn::Pow, two, maxv));
		add("pow(0.5,maxpos)", apply(Fn::Pow, half, maxv));
		add("pow(-1,0.5)", apply(Fn::Pow, minus1, half));
		add("pow(-2,2)", apply(Fn::Pow, T(-2), two));
		if constexpr (L::has_infinity) {
			const T inf = L::infinity();
			add("pow(inf,-1)", apply(Fn::Pow, inf, minus1));
			add("pow(1,inf)", apply(Fn::Pow, one, inf));
			add("pow(0.5,inf)", apply(Fn::Pow, half, inf));
			add("sqrt(inf)", apply(Fn::Sqrt, inf));
			add("exp(inf)", apply(Fn::Exp, inf));
			add("exp(-inf)", apply(Fn::Exp, T(-inf)));
			add("log(inf)", apply(Fn::Log, inf));
			add("exp2(inf)", apply(Fn::Exp2, inf));
			add("exp2(-inf)", apply(Fn::Exp2, T(-inf)));
			add("log2(inf)", apply(Fn::Log2, inf));
			for (Fn f : { Fn::Atan, Fn::Tanh, Fn::Erf, Fn::Sin, Fn::Cos, Fn::Tan }) {
				add(std::string(fn_name(f)) + "(inf)", apply(f, inf));
				add(std::string(fn_name(f)) + "(-inf)", apply(f, T(-inf)));
			}
		}
		if constexpr (L::has_quiet_NaN) {
			const T nan = L::quiet_NaN();
			for (Fn f : kAllFns) if (!binary(f)) add(std::string(fn_name(f)) + "(nan)", apply(f, nan));
			add("pow(nan,0)", apply(Fn::Pow, nan, zero));
			add("pow(1,nan)", apply(Fn::Pow, one, nan));
		}
		return s;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// precision across the range (#2277)

	// The decimal digits of v / (0.5 ulp(v)) at up to n powers of 2 spread evenly over T's
	// positive normal range: how finely T resolves the values around v. At a power of 2 the gap
	// above v is widest relative to v within its binade, so the curve is the binade's worst case,
	// without the sawtooth within it. A fixed-precision format draws a flat line, a tapered one a
	// ridge, a fixed-point one a ramp. A type with no encoding step reports epsilon(): its
	// precision is that of its leading limbs, the same at every magnitude.
	template<typename T, Kind kind, Step step>
	std::vector<PrecisionPoint> precision_curve(unsigned n) {
		using O = oracle_t<T>;
		std::vector<PrecisionPoint> curve;
		const auto [lo2, hi2] = log2_range<T, kind>();
		if (n < 2 || !(lo2 < hi2)) return curve;
		const double log10_2 = 0.30102999566398120;
		for (unsigned i = 0; i < n; ++i) {
			const double e = std::round(lo2 + (hi2 - lo2) * static_cast<double>(i) / static_cast<double>(n - 1));
			if (e < lo2 || e > hi2) continue;
			const T v = make_value<T>(1.0, static_cast<int>(e));
			if (!is_finite_value(v) || is_zero_value(v) || v < T(0)) continue;
			O V;
			if (!to_oracle<O, kind>(v, V)) continue;
			PrecisionPoint pt;
			pt.log2v = log2_of(V);
			if (!curve.empty() && pt.log2v <= curve.back().log2v) continue;   // a narrow type repeats values
			if constexpr (step == Step::None) {
				pt.digits = -std::log10(0.5 * double(std::numeric_limits<T>::epsilon()));
			}
			else {
				T nb = step_up(v);
				if (!is_finite_value(nb) || nb == v) nb = step_down(v);
				if (!is_finite_value(nb) || nb == v || is_zero_value(nb)) continue;
				O N;
				if (!to_oracle<O, kind>(nb, N)) continue;
				const O gap = abs(N - V);
				if (gap.iszero()) continue;
				pt.digits = -(log2_of(gap) - 1.0 - pt.log2v) * log10_2;
			}
			curve.push_back(pt);
		}
		return curve;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// the exhaustive table of a narrow type (#2277, the 4-bit class)

	template<typename T>
	std::string show_value(const T& v) {
		if constexpr (requires { v.isnar(); }) { if (v.isnar()) return "NaR"; }
		if (!is_finite_value(v)) {
			const double d = double(v);
			if (std::isnan(d)) return "nan";
			return d < 0 ? "-inf" : "inf";
		}
		char buf[48];
		std::snprintf(buf, sizeof(buf), "%.6g", double(v));
		return buf;
	}

	// a reference value, to 6 digits: %g inside double's range, and m*2^e past it, where a double
	// would show 0 or inf (pow(1/256, 256) = 2^-2048 at 4 bits)
	template<typename O>
	std::string show_exact(const O& v) {
		char buf[64];
		if (v.iszero()) return "0";
		const double l = log2_of(v);
		if (l > -1000.0 && l < 1000.0) {
			std::snprintf(buf, sizeof(buf), "%.6g", double(v));
			return buf;
		}
		const int e = static_cast<int>(std::floor(l));
		const double m = double(ldexp(abs(v), -e));
		const char* sign = v.sign() < 0 ? "-" : "";
		if (m == 1.0) std::snprintf(buf, sizeof(buf), "%s2^%d", sign, e);
		else std::snprintf(buf, sizeof(buf), "%s%.6g*2^%d", sign, m, e);
		return buf;
	}

	// Every encoding of T, and for each function the result, the exact value, and
	// whether no other finite encoding is closer, with "closer" as the Step says. For a type with
	// an infinity, an infinite result is correctly rounded when the exact value is at least
	// maxpos + ulp(maxpos) / 2, where round to nearest leaves the finite range, and a finite one
	// is not; a type without one saturates at maxpos. Zero is a candidate except for a tapered
	// type, which never rounds a nonzero value to 0. Below minpos a logarithmic type has no
	// midpoint to 0 in log2, so 0 and minpos both count there. pow, a function of two arguments,
	// is tabulated over every pair: x > 0 a row, and each finite y a column.
	template<typename T, Kind kind, Step step>
	std::vector<ExhaustiveRow> exhaustive() {
		using O = oracle_t<T>;
		constexpr unsigned nbits = T::nbits;
		static_assert(nbits <= 8, "an exhaustive table is for narrow types");
		std::vector<T> values;
		for (unsigned i = 0; i < (1u << nbits); ++i) { T v; v.setbits(i); values.push_back(v); }
		std::vector<std::pair<T, O>> candidates;
		for (const T& v : values) {
			if (!is_finite_value(v)) continue;
			if (step == Step::Tapered && is_zero_value(v)) continue;
			O V;
			if (to_oracle<O, kind>(v, V)) candidates.emplace_back(v, V);
		}
		const T maxv = std::numeric_limits<T>::max();
		O MAXV, PREV;
		to_oracle<O, kind>(maxv, MAXV);
		to_oracle<O, kind>(step_down(maxv), PREV);
		const O overflow_at = MAXV + (MAXV - PREV) * O(0.5);
		constexpr bool has_inf = std::numeric_limits<T>::has_infinity;
		// the smallest positive value: below it a logarithmic type has no midpoint to 0 in log2
		O MINPOS = MAXV;
		for (const auto& cand : candidates) if (cand.second.sign() > 0 && !cand.second.iszero() && cand.second < MINPOS) MINPOS = cand.second;
		// log distances closer than this are a tie, as in measure(), where sqrt of an odd
		// exponent lands on a midpoint
		const O tie = ldexp(O(1), -(precision_bits<T>() + 32));
		auto distance_lin = [](const O& v, const O& ref) { return abs(v - ref); };
		auto distance_log = [](const O& v, const O& ref) {
			if (v.iszero() || ref.iszero() || v.sign() != ref.sign()) return O(-1);
			return abs(log(v / ref));
		};
		// the result y of f at an input, against the exact value ref, scored into c
		auto judge = [&](ExhaustiveCell& c, const T& y, const O& ref) {
			c.defined = true;
			c.result = show_value(y);
			c.exact = show_exact(ref);
			if (!is_finite_value(y)) {
				c.correctly_rounded = has_inf && !(abs(ref) < overflow_at);
				return;
			}
			O Y;
			if (!to_oracle<O, kind>(y, Y)) return;
			// an exact zero (sqrt(0), log(1), atan(0)) has one correct result: no distance in log2
			// exists to it, and the underflow rule below must not accept minpos for it
			if (ref.iszero()) { c.correctly_rounded = Y.iszero(); return; }
			if constexpr (kind == Kind::Logarithmic) {
				// an underflow: flushing to 0 and holding minpos are both the type's rounding
				if (abs(ref) < MINPOS) { c.correctly_rounded = Y.iszero() || abs(Y) == MINPOS; return; }
			}
			// nearest in value, and nearest in log2, as measure() decides them
			bool nearest_lin = true, nearest_log = true;
			const O dy_lin = distance_lin(Y, ref), dy_log = distance_log(Y, ref);
			for (const auto& cand : candidates) {
				if (cand.first == y) continue;
				if (distance_lin(cand.second, ref) < dy_lin) nearest_lin = false;
				const O dc = distance_log(cand.second, ref);
				const O margin = (kind == Kind::Logarithmic) ? tie : O(0);
				if (!(dc < O(0)) && (dy_log < O(0) || dc < dy_log - margin)) nearest_log = false;
			}
			bool ok = nearest_lin;
			if constexpr (kind == Kind::Logarithmic) ok = nearest_log;
			else if constexpr (step == Step::Tapered) ok = nearest_lin || nearest_log;
			c.correctly_rounded = ok && !(has_inf && overflow_at <= abs(ref));
		};
		std::vector<ExhaustiveRow> rows;
		for (unsigned i = 0; i < values.size(); ++i) {
			const T& v = values[i];
			ExhaustiveRow row;
			for (unsigned b = nbits; b-- > 0; ) row.bits += ((i >> b) & 1u) ? '1' : '0';
			row.value = show_value(v);
			O V;
			const bool finite = is_finite_value(v) && to_oracle<O, kind>(v, V);
			for (Fn fn : kAllFns) {
				ExhaustiveCell& c = row.cell[static_cast<int>(fn)];
				if (!finite || binary(fn)) continue;   // pow has a table of its own
				if (fn == Fn::Sqrt && v < T(0)) continue;
				if (logarithmic(fn) && !(v > T(0))) continue;
				judge(c, apply(fn, v), apply_oracle(fn, V));
			}
			// pow(v, y): defined, as in measure(), for v > 0 and every finite y
			row.pow.resize(values.size());
			if (finite && v > T(0)) {
				for (unsigned j = 0; j < values.size(); ++j) {
					const T& w = values[j];
					O W;
					if (!is_finite_value(w) || !to_oracle<O, kind>(w, W)) continue;
					judge(row.pow[j], apply(Fn::Pow, v, w), apply_oracle(Fn::Pow, V, W));
				}
			}
			rows.push_back(row);
		}
		return rows;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// registration

	template<typename T, Kind kind = Kind::Binary, Step step = Step::Encoding>
	void add(const std::string& family, const std::string& name) {
		registry().push_back(Entry{ family, name,
			[family, name](Fn fn, const Config& cfg) { return measure<T, kind, step>(family, name, fn, cfg); },
			[name]() { return specials<T>(name); } });
	}

	// a type of a width class (#2277): measured as add() measures it, with its range and its
	// precision curve available to the width-class driver
	// (sets_domain false: a fixed-range type, sampled on the part of the class domain it holds)
	template<typename T, Kind kind = Kind::Binary, Step step = Step::Encoding>
	void add_width(unsigned width, const std::string& family, const std::string& name, bool sets_domain = true) {
		add<T, kind, step>(family, name);
		Entry& e = registry().back();
		e.width = width;
		e.sets_domain = sets_domain;
		e.range = []() { return log2_range<T, kind>(); };
		e.precision = [](unsigned n) { return precision_curve<T, kind, step>(n); };
	}

	// a type narrow enough to tabulate every encoding
	template<typename T, Kind kind = Kind::Binary, Step step = Step::Encoding>
	void add_exhaustive(unsigned width, const std::string& family, const std::string& name, bool sets_domain = true) {
		add_width<T, kind, step>(width, family, name, sets_domain);
		registry().back().table = []() { return exhaustive<T, kind, step>(); };
	}

	inline void skip(const std::string& family, const std::string& name, const std::string& reason) {
		skipped().push_back(Skipped{ family, name, reason });
	}
	inline void skip_width(unsigned width, const std::string& family, const std::string& name, const std::string& reason) {
		skipped().push_back(Skipped{ family, name, reason, width });
	}

}}}  // namespace sw::universal::mathlib_benchmark
