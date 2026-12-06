#pragma once
// mathlib_benchmark.hpp: a harness that measures the math library of a number system on one scale (#2164)
//
// For one type T and one function (sqrt, exp, log) it measures
//   * performance: evaluations per second over a fixed input set, the median over repeats;
//   * accuracy: each result against a reference computed in efloat well past T's precision,
//     reported as decimal digits of accuracy, -log10(|y - y_ref| / |y_ref|): the worst case,
//     the median and the mean, and, where T has neighbouring encodings to compare with, the
//     fraction of results that are correctly rounded.
//
// The reference. Every input and every result of T is converted to efloat EXACTLY (see
// to_oracle below), and the reference function is efloat's own, evaluated at T's precision
// plus at least 128 bits. efloat's sqrt, exp and log are checked bit for bit against MPFR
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

	enum class Fn { Sqrt, Exp, Log };
	inline const char* fn_name(Fn f) {
		switch (f) {
		case Fn::Sqrt: return "sqrt";
		case Fn::Exp:  return "exp";
		case Fn::Log:  return "log";
		}
		return "?";
	}

	// How a value of T reaches the reference exactly.
	//   Binary:      radix 2 or 16, or a sum of binary limbs: peeled into doubles (to_oracle)
	//   Decimal:     dfloat: its significand digits and decimal exponent, parsed by efloat
	//   Logarithmic: lns and takum_log hold 2^(fixed-point), which no finite binary expansion
	//                holds; they go through double, 2^-53 relative, far below their precision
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
		unsigned reps        = 5;        // timing repeats; the median is reported
		double   rep_seconds = 0.02;     // each timed repeat runs the input set until it takes this long
		std::uint64_t seed   = 2164;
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
	};

	struct SpecialRow {
		std::string type;
		std::vector<std::pair<std::string, std::string>> cases;   // (expression, result)
	};

	using Runner        = std::function<Row(Fn, const Config&)>;
	using SpecialRunner = std::function<SpecialRow()>;
	struct Entry {
		std::string   family, name;
		Runner        run;
		SpecialRunner specials;
	};
	struct Skipped {
		std::string family, name, reason;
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

	// returns false when the value did not convert exactly
	template<typename O, Kind kind, typename T>
	bool to_oracle(const T& x, O& out) {
		if (is_zero_value(x)) { out = O(0); return true; }
		if constexpr (std::is_same_v<T, float> || std::is_same_v<T, double>) {
			out = O(double(x));
			return true;
		}
		else if constexpr (kind == Kind::Logarithmic) {
			out = O(double(x));
			return true;   // 2^-53 relative: below the precision of every logarithmic type here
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

	template<typename T, Kind kind>
	std::vector<T> make_inputs(Fn fn, const Config& cfg) {
		using O = oracle_t<T>;
		std::mt19937_64 rng(cfg.seed ^ (static_cast<std::uint64_t>(fn) * 0x9E3779B97F4A7C15ull));
		std::uniform_real_distribution<double> mant(1.0, 2.0);
		std::bernoulli_distribution coin(0.5);
		const auto [lo2, hi2] = log2_range<T, kind>();
		const int  p = precision_bits<T>();
		std::vector<T> xs;
		xs.reserve(cfg.uniform + cfg.hard);

		// is x inside the function's domain, by its exact value?
		const double ln2 = 0.69314718055994530942;
		auto inside = [&](const T& x) {
			if (!is_finite_value(x) || is_zero_value(x)) return false;
			O v;
			if (!to_oracle<O, kind>(x, v)) return false;
			if (fn == Fn::Exp) {
				const double xv = double(v);   // |x| < 2^19 here
				return xv > lo2 * ln2 && xv < hi2 * ln2;
			}
			if (v.sign() < 0) return false;
			const double l = log2_of(v);
			if (l < lo2 || l > hi2) return false;
			if (fn == Fn::Log) {
				// a result below the normal range is an underflow, which is a special value
				// and has no relative error to score; log(1) = 0 is one too
				const O r = log(v);
				if (r.iszero()) return false;
				const double lr = log2_of(r);
				return lr >= lo2 && lr <= hi2;
			}
			return true;
		};
		auto add = [&](const T& x) { if (inside(x)) { xs.push_back(x); return true; } return false; };

		auto uniform_int = [&](int a, int b) { return std::uniform_int_distribution<int>(a, std::max(a, b))(rng); };
		const int elo = static_cast<int>(std::ceil(lo2)), ehi = static_cast<int>(std::floor(hi2));   // inside() drops what lies past max()

		// uniform in exponent over the domain
		for (unsigned i = 0, tries = 0; i < cfg.uniform && tries < 64 * cfg.uniform; ++tries) {
			T x = T(0);
			if (fn == Fn::Exp) {
				const double xmax = std::max(-lo2, hi2) * ln2;
				const int top = static_cast<int>(std::floor(std::log2(xmax)));
				x = make_value<T>(mant(rng), uniform_int(std::min(-8, top), top));
				if (coin(rng)) x = -x;
			}
			else {
				x = make_value<T>(mant(rng), uniform_int(elo, ehi));
			}
			if (add(x)) ++i;
		}
		// near the hard cases
		for (unsigned i = 0, tries = 0; i < cfg.hard && tries < 64 * cfg.hard; ++tries) {
			T x = T(0);
			switch (fn) {
			case Fn::Exp:   // near 0, where exp(x) = 1 + x + ...
				// below 2^-8 down to the precision, or, for a type whose resolution stops above
				// that (fixpnt<8,4> resolves 2^-4), its smallest exponents
				x = make_value<T>(mant(rng), -uniform_int(std::min(8, -elo), std::max(std::min(8, -elo), std::min(p + 4, -elo))));
				if (coin(rng)) x = -x;
				break;
			case Fn::Log: { // near 1, where log(x) = (x - 1) - ...
				const T d = make_value<T>(mant(rng), -uniform_int(1, p + 2));
				x = coin(rng) ? T(1) + d : T(1) - d;
				break;
			}
			case Fn::Sqrt: { // powers of the radix: exact results at even powers
				const double r2 = std::log2(static_cast<double>(std::numeric_limits<T>::radix));
				const int k = uniform_int(static_cast<int>(std::ceil(lo2 / r2)), static_cast<int>(std::floor(hi2 / r2)) - 1);
				x = (kind == Kind::Decimal) ? radix_power<T>(std::clamp(k, -400, 400)) : make_value<T>(1.0, static_cast<int>(k * r2));
				break;
			}
			}
			if (add(x)) ++i;
		}
		return xs;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// the functions

	template<typename T>
	T apply(Fn fn, const T& x) {
		using std::sqrt; using std::exp; using std::log;
		switch (fn) {
		case Fn::Sqrt: return sqrt(x);
		case Fn::Exp:  return exp(x);
		case Fn::Log:  return log(x);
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
	double evals_per_second(Fn fn, const std::vector<T>& xs, const Config& cfg) {
		if (xs.empty()) return 0.0;
		using clock = std::chrono::steady_clock;
		auto pass = [&]() { for (const T& x : xs) { T y = apply(fn, x); keep(y); } };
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
	O apply_oracle(Fn fn, const O& x) {
		switch (fn) {
		case Fn::Sqrt: return sqrt(x);
		case Fn::Exp:  return exp(x);
		case Fn::Log:  return log(x);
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

	template<typename T, Kind kind, Step step>
	Row measure(const std::string& family, const std::string& name, Fn fn, const Config& cfg) {
		using O = oracle_t<T>;
		Row row;
		row.family = family;
		row.type = name;
		row.fn = fn;
		row.precision_bits = precision_bits<T>();
		row.cap = (row.precision_bits + 1) * 0.30102999566398120;
		if constexpr (kind == Kind::Logarithmic) row.kind_note = "values reach the reference through double";

		const std::vector<T> xs = make_inputs<T, kind>(fn, cfg);
		row.samples = static_cast<unsigned>(xs.size());
		row.requested = cfg.uniform + cfg.hard;

		std::vector<double> digits;
		digits.reserve(xs.size());
		unsigned cr = 0, cr_checked = 0;
		for (const T& x : xs) {
			O X;
			if (!to_oracle<O, kind>(x, X)) { ++row.inexact_inputs; continue; }
			const O ref = apply_oracle(fn, X);
			const T y = apply(fn, x);
			if (!is_finite_value(y)) {
				// a NaN or infinity for a finite reference is a result, and not a correctly rounded one
				++row.nonfinite;
				digits.push_back(0.0);
				if constexpr (step != Step::None) ++cr_checked;
				continue;
			}
			O Y;
			if (!to_oracle<O, kind>(y, Y)) ++row.inexact_inputs;
			digits.push_back(digits_of(Y, ref, row.cap));
			if constexpr (step != Step::None) {
				// correctly rounded: no neighbour of y is closer to the reference, with "closer"
				// as the Step says. Zero is not a candidate: the domains keep every reference
				// inside the normal range, and a posit or takum never rounds a nonzero value to 0.
				const int p = row.precision_bits;
				// a logarithmic value reaches the reference through double, so its log2 distances
				// are doubles too, and two candidates closer than `tie` are a tie: sqrt of an odd
				// exponent lands exactly on a midpoint
				auto log_distance = [&](const O& v) {
					if (v.iszero() || ref.iszero() || (v.sign() != ref.sign())) return std::numeric_limits<double>::max();
					return std::fabs(log2_of(v) - log2_of(ref));
				};
				const double tie = std::ldexp(1.0, -(p + 16));
				// a tapered type's neighbours can be 2^-250 apart: their log distance is taken at
				// the reference's precision, |log(v / ref)|
				auto log_ratio = [&](const O& v) {
					if (v.iszero() || ref.iszero() || (v.sign() != ref.sign())) return O(-1);
					return abs(log(v / ref));
				};
				const O d_lin = abs(Y - ref);
				const double d_log = log_distance(Y);
				const O d_ratio = (step == Step::Tapered) ? log_ratio(Y) : O(0);
				bool nearest_lin = true, nearest_log = true;
				for (const T& n : { step_up(y), step_down(y) }) {
					if (!is_finite_value(n) || n == y || is_zero_value(n)) continue;
					O N;
					if (!to_oracle<O, kind>(n, N)) continue;
					if (abs(N - ref) < d_lin) nearest_lin = false;
					if constexpr (kind == Kind::Logarithmic) {
						if (log_distance(N) < d_log - tie) nearest_log = false;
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
		if constexpr (step != Step::None) {
			row.correctly_rounded = cr_checked ? static_cast<double>(cr) / static_cast<double>(cr_checked) : 0.0;
		}
		row.evals_per_s = evals_per_second(fn, xs, cfg);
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
		if constexpr (L::has_infinity) {
			const T inf = L::infinity();
			add("sqrt(inf)", apply(Fn::Sqrt, inf));
			add("exp(inf)", apply(Fn::Exp, inf));
			add("exp(-inf)", apply(Fn::Exp, T(-inf)));
			add("log(inf)", apply(Fn::Log, inf));
		}
		if constexpr (L::has_quiet_NaN) {
			const T nan = L::quiet_NaN();
			add("sqrt(nan)", apply(Fn::Sqrt, nan));
			add("exp(nan)", apply(Fn::Exp, nan));
			add("log(nan)", apply(Fn::Log, nan));
		}
		return s;
	}

	///////////////////////////////////////////////////////////////////////////////////
	// registration

	template<typename T, Kind kind = Kind::Binary, Step step = Step::Encoding>
	void add(const std::string& family, const std::string& name) {
		registry().push_back(Entry{ family, name,
			[family, name](Fn fn, const Config& cfg) { return measure<T, kind, step>(family, name, fn, cfg); },
			[name]() { return specials<T>(name); } });
	}

	inline void skip(const std::string& family, const std::string& name, const std::string& reason) {
		skipped().push_back(Skipped{ family, name, reason });
	}

}}}  // namespace sw::universal::mathlib_benchmark
