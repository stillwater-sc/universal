// correct_rounding.cpp: the b-posit elementary functions are correctly rounded (#1653, phase 2)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Every result must EQUAL the true value rounded once into the b-posit, to nearest with
// ties to even, saturating at minpos and maxpos.  The oracle shares no code with the
// library's engine:
//
//   1. long double libm (x87's 64-bit significand on x86) evaluates the function at the
//      exact argument; if 64 ulps either side round to the same b-posit, that is the answer;
//   2. otherwise ereal<8>, about 420 bits, evaluates it, and the b-posit is chosen by
//      comparing that value with the midpoints of the neighboring b-posits, formed exactly
//      in ereal from the encodings.
//
// The library decides most inputs from libm in double, next in double-double (every function,
// the gamma functions and hypot since #2321), and the rest in quad-double.  Each function is run three ways: the
// default engine, the dd stage with libm off (engine::dd_then_qd), and the quad-double engine
// alone (engine::qd_only), so the dd and quad-double kernels are verified on every input and not
// only on the few the earlier stages leave them.  16-bit configurations are exhaustive, 32-bit
// ones sampled.  bposit<64,6,5> never takes the libm path, so its default engine starts at dd;
// it is sampled.  Of the 26 functions,
// erf, erfc and the gamma functions use the oracle's own series (ereal's are double stubs).
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include <universal/number/bposit/bposit.hpp>
#include <universal/number/ereal/ereal.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using sw::universal::SpecificValue;
using sw::universal::bposit_math::engine;
using Oracle = sw::universal::ereal<8>;

// what an infinity or a zero from the long double reference means
enum class Range { any, finite, nonzero };

// erf, erfc and the gamma functions of ereal are evaluated in double, so the oracle carries
// its own, at ereal<8>'s 400-odd bits: the positive-term series of erf, erfc = 1 - erf (which
// keeps 180 bits even where erfc reaches minpos), and Stirling's series for lgamma after a
// shift to 100, with exact Bernoulli numbers (B_2 .. B_60, from sympy).
const Oracle& oracle_pi() {
	static const Oracle p = sw::universal::ereal_pi<8, double>();
	return p;
}

Oracle oracle_erf_positive(const Oracle& a) {
	// beyond 26, erf is 1 - O(e^-676): 1 for any b-posit.  ereal's limbs are doubles, so the
	// series is lost there: from a = 26.6, exp(-a^2) underflows double and the sum overflows it
	if (a > Oracle(26.0)) return Oracle(1.0);
	const Oracle t = a * a * Oracle(2.0);
	Oracle term(1.0), sum(1.0);
	for (int n = 1; n < 4000; ++n) {
		term = term * t / Oracle(2.0 * n + 1.0);
		sum = sum + term;
		if (term < sum * Oracle(std::ldexp(1.0, -440))) break;
	}
	return Oracle(2.0) * a * exp(-(a * a)) * sum / sqrt(oracle_pi());
}
Oracle oracle_erf(const Oracle& v)  { return v < Oracle(0.0) ? -oracle_erf_positive(-v) : oracle_erf_positive(v); }
// erfc beyond 26 is below e^-676, far below any b-posit's minpos: a positive stand-in rounds to minpos
Oracle oracle_erfc(const Oracle& v) {
	if (v > Oracle(26.0)) return Oracle(std::ldexp(1.0, -1000));
	return v < Oracle(0.0) ? Oracle(1.0) + oracle_erf_positive(-v) : Oracle(1.0) - oracle_erf_positive(v);
}

struct fraction { const char* num; const char* den; };
constexpr fraction bernoulli[30] = {     // B_2k, k = 1 .. 30
	{ "1", "6" },
	{ "-1", "30" },
	{ "1", "42" },
	{ "-1", "30" },
	{ "5", "66" },
	{ "-691", "2730" },
	{ "7", "6" },
	{ "-3617", "510" },
	{ "43867", "798" },
	{ "-174611", "330" },
	{ "854513", "138" },
	{ "-236364091", "2730" },
	{ "8553103", "6" },
	{ "-23749461029", "870" },
	{ "8615841276005", "14322" },
	{ "-7709321041217", "510" },
	{ "2577687858367", "6" },
	{ "-26315271553053477373", "1919190" },
	{ "2929993913841559", "6" },
	{ "-261082718496449122051", "13530" },
	{ "1520097643918070802691", "1806" },
	{ "-27833269579301024235023", "690" },
	{ "596451111593912163277961", "282" },
	{ "-5609403368997817686249127547", "46410" },
	{ "495057205241079648212477525", "66" },
	{ "-801165718135489957347924991853", "1590" },
	{ "29149963634884862421418123812691", "798" },
	{ "-2479392929313226753685415739663229", "870" },
	{ "84483613348880041862046775994036021", "354" },
	{ "-1215233140483755572040304994079820246041491", "56786730" },
};

Oracle oracle_lgamma_positive(const Oracle& x) {
	Oracle y = x, product(1.0);
	while (y < Oracle(100.0)) { product = product * y; y = y + Oracle(1.0); }
	Oracle r = (y - Oracle(0.5)) * log(y) - y + log(Oracle(2.0) * oracle_pi()) * Oracle(0.5);
	const Oracle y2 = y * y;
	Oracle p = y;                                             // y^(2k - 1)
	for (int k = 1; k <= 30; ++k) {
		Oracle b, d;
		b.parse(bernoulli[k - 1].num);
		d.parse(bernoulli[k - 1].den);
		r = r + b / (d * Oracle(2.0 * k * (2.0 * k - 1.0)) * p);
		p = p * y2;
	}
	return r - log(product);
}
// reflection for x < 0, with sin(pi x) from the exact fractional part, which spares the oracle
// a reduction of pi x by 2 pi
Oracle oracle_lgamma(const Oracle& x) {
	if (x > Oracle(0.0)) return oracle_lgamma_positive(x);
	Oracle f = x - floor(x);
	if (f > Oracle(0.5)) f = Oracle(1.0) - f;
	return log(oracle_pi() / sin(oracle_pi() * f)) - oracle_lgamma_positive(Oracle(1.0) - x);
}
Oracle oracle_tgamma(const Oracle& x) {
	const Oracle g = exp(oracle_lgamma(x));
	if (x > Oracle(0.0)) return g;
	const double fl = double(floor(x));
	return (std::fmod(fl, 2.0) != 0.0) ? -g : g;
}

// the exact value of a b-posit in ereal
template<typename B>
Oracle exact(const B& x) {
	if (x.iszero()) return Oracle(0.0);
	const auto d = x.decode_fields();
	const std::uint64_t sig = (std::uint64_t(1) << d.nf) | d.frac;
	const int e = d.scale - static_cast<int>(d.nf);
	Oracle v = Oracle(std::ldexp(static_cast<double>(sig >> 32), e + 32)) + Oracle(std::ldexp(static_cast<double>(sig & 0xFFFF'FFFFu), e));
	return d.negative ? -v : v;
}

// round an ereal value to the b-posit by midpoint comparison
template<typename B>
B round_oracle(const Oracle& v, bool snap_ties = false) {
	if (v.iszero()) return B(0);
	const bool negative = v < Oracle(0.0);
	const Oracle a = negative ? -v : v;
	const B maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	// starting guess; the midpoint walk below corrects it.  ereal converts to long double only
	// where long double is its own format (not MSVC, where it is double)
#if LONG_DOUBLE_SUPPORT
	B c(static_cast<long double>(a));
#else
	B c(static_cast<double>(a));
#endif
	if (c.isnar() || c.iszero()) c = minpos;
	// For the functions with exact results (snap_ties), a value within 2^-300 of a midpoint is
	// taken to be on it: ereal<8>'s functions carry some 400 bits, and such a function only
	// comes that close to a midpoint by being on one, like exp10(4) = 10000 between two 16-bit
	// b-posits.  A transcendental value is never on one, but can come closer than 2^-300:
	// atan(q) for a tiny q that is itself a midpoint differs from it by q^3/3.
	auto on = [&](const Oracle& v, const Oracle& mid) { return snap_ties && abs(v - mid) <= mid * Oracle(std::ldexp(1.0, -300)); };
	for (int guard = 0; guard < 4096; ++guard) {
		if (c != maxpos) {
			B up(c); ++up;
			const Oracle mid = (exact(c) + exact(up)) * Oracle(0.5);
			const bool tie = on(a, mid);
			if ((!tie && a > mid) || (tie && (c.raw() & 1u))) { c = up; continue; }
		}
		if (c != minpos) {
			B down(c); --down;
			const Oracle mid = (exact(c) + exact(down)) * Oracle(0.5);
			const bool tie = on(a, mid);
			if ((!tie && a < mid) || (tie && (c.raw() & 1u))) { c = down; continue; }
		}
		break;
	}
	return negative ? -c : c;
}

template<typename B>
B saturate(long double r, Range range, bool negative) {
	if (r != r) return B(SpecificValue::nar);
	if (std::isinf(r)) {
		if (range == Range::any) return B(SpecificValue::nar);
		return B(r > 0 ? SpecificValue::maxpos : SpecificValue::maxneg);
	}
	if (r == 0.0l && range == Range::nonzero) return B(negative ? SpecificValue::minneg : SpecificValue::minpos);
	return B(r);
}

// The correctly rounded reference.  The long double stage needs the argument exactly in a
// long double, which holds unless long double is double and the b-posit is 64 bits.
template<typename B>
B reference(long double r, Range range, bool negative, const std::function<Oracle()>& high, bool snap_ties = false, double ld_floor = 0.0) {
	if (r != r || std::isinf(r) || r == 0.0l) return saturate<B>(r, range, negative);
	// far outside the range the rounding is saturation, whatever the last bits: this also
	// spares ereal arguments its double-based exponent cannot hold
	const long double maxpos = static_cast<long double>(B(SpecificValue::maxpos));
	const long double minpos = static_cast<long double>(B(SpecificValue::minpos));
	if (std::fabs(r) > 4 * maxpos || std::fabs(r) < minpos / 4) return B(r);
	const int ld_digits = std::numeric_limits<long double>::digits;
	if (ld_digits >= static_cast<int>(B::fbits) + 1 + 8) {
		const long double err = std::ldexp(64.0l, std::ilogb(std::fmax(std::fabs(r), static_cast<long double>(ld_floor))) - (ld_digits - 1));
		const B lo(r - err), hi(r + err);
		if (lo == hi) return lo;
	}
	return round_oracle<B>(high(), snap_ties);
}

// MSVC's tgamma returns +0 when the result of a negative argument underflows, losing the
// sign the reference needs.  For a negative non-integer x, gamma(x) < 0 exactly when
// floor(x) is odd.
long double ld_tgamma(long double v) {
	const long double r = std::tgamma(v);
	if (r != 0.0l || !(v < 0.0l)) return r;
	return (std::fmod(std::floor(v), 2.0l) != 0.0l) ? -0.0l : 0.0l;
}

template<typename B>
bool long_double_exact() { return std::numeric_limits<long double>::digits >= static_cast<int>(B::fbits) + 1; }

const char* engine_name(engine e) {
	return e == engine::qd_only ? " qd only" : (e == engine::dd_then_qd ? " dd then qd" : " libm then dd then qd");
}

struct Tally { int fails = 0; long checked = 0; };

template<typename B>
void judge(const char* name, const B& x, const B& got, const B& want, bool report, Tally& t) {
	++t.checked;
	if (got == want) return;
	++t.fails;
	if (report && t.fails < 12) {
		std::cerr << "FAIL " << sw::universal::type_tag(x) << ' ' << name << '(' << sw::universal::to_binary(x) << " = "
		          << std::setprecision(20) << static_cast<long double>(x) << ") = " << sw::universal::to_binary(got)
		          << ", want " << sw::universal::to_binary(want) << " (" << static_cast<long double>(want) << ")\n";
	}
}

// one unary function: the library at each engine, the long double reference, the ereal one
template<typename B>
struct Unary {
	const char* name;
	B (*fast)(const B&);
	B (*dd)(const B&);          // libm off: the dd stage where the function has one, then qd
	B (*qd)(const B&);
	long double (*ld)(long double);
	Oracle (*hi)(const Oracle&);
	Range range;
	bool snap_ties = false;     // the function has exact results at midpoints
	double ld_floor = 0.0;      // libm's error is absolute below this magnitude (lgamma)
	bool gamma_poles = false;   // NaR at 0 and the negative integers
};

template<typename B>
std::vector<Unary<B>> functions() {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::sqrt; using sw::universal::cbrt; using sw::universal::exp; using sw::universal::exp2;
	using sw::universal::exp10; using sw::universal::expm1; using sw::universal::log; using sw::universal::log2;
	using sw::universal::log10; using sw::universal::log1p; using sw::universal::sin; using sw::universal::cos;
	using sw::universal::tan; using sw::universal::asin; using sw::universal::acos; using sw::universal::atan;
	using sw::universal::sinh; using sw::universal::cosh; using sw::universal::tanh; using sw::universal::asinh;
	using sw::universal::acosh; using sw::universal::atanh;
#define BPOSIT_CR_ENTRY(f, range)                                                                     \
	Unary<B>{ #f, [](const B& x) { return bm::f<engine::libm_then_qd>(x); },                        \
	          [](const B& x) { return bm::f<engine::dd_then_qd>(x); },                             \
	          [](const B& x) { return bm::f<engine::qd_only>(x); },                                \
	          [](long double v) { return std::f(v); }, [](const Oracle& v) { return f(v); }, range, false }
#define BPOSIT_CR_EXACT(f, range)                                                                     \
	Unary<B>{ #f, [](const B& x) { return bm::f<engine::libm_then_qd>(x); },                        \
	          [](const B& x) { return bm::f<engine::dd_then_qd>(x); },                             \
	          [](const B& x) { return bm::f<engine::qd_only>(x); },                                \
	          [](long double v) { return std::f(v); }, [](const Oracle& v) { return f(v); }, range, true }
	return {
		BPOSIT_CR_EXACT(sqrt, Range::any),   BPOSIT_CR_EXACT(cbrt, Range::any),
		BPOSIT_CR_ENTRY(exp, Range::nonzero), BPOSIT_CR_EXACT(exp2, Range::nonzero),
		Unary<B>{ "exp10", [](const B& x) { return bm::exp10<engine::libm_then_qd>(x); }, [](const B& x) { return bm::exp10<engine::dd_then_qd>(x); },
		          [](const B& x) { return bm::exp10<engine::qd_only>(x); },
		          [](long double v) { return std::pow(10.0l, v); }, [](const Oracle& v) { return exp10(v); }, Range::nonzero, true },
		BPOSIT_CR_ENTRY(expm1, Range::finite),
		BPOSIT_CR_ENTRY(log, Range::any),    BPOSIT_CR_ENTRY(log2, Range::any),
		BPOSIT_CR_ENTRY(log10, Range::any),  BPOSIT_CR_ENTRY(log1p, Range::any),
		BPOSIT_CR_ENTRY(sin, Range::any),    BPOSIT_CR_ENTRY(cos, Range::any),
		BPOSIT_CR_ENTRY(tan, Range::finite), BPOSIT_CR_ENTRY(asin, Range::any),
		BPOSIT_CR_ENTRY(acos, Range::any),   BPOSIT_CR_ENTRY(atan, Range::any),
		BPOSIT_CR_ENTRY(sinh, Range::finite), BPOSIT_CR_ENTRY(cosh, Range::finite),
		BPOSIT_CR_ENTRY(tanh, Range::any),   BPOSIT_CR_ENTRY(asinh, Range::any),
		Unary<B>{ "erf", [](const B& x) { return bm::erf<engine::libm_then_qd>(x); }, [](const B& x) { return bm::erf<engine::dd_then_qd>(x); },
		          [](const B& x) { return bm::erf<engine::qd_only>(x); },
		          [](long double v) { return std::erf(v); }, oracle_erf, Range::any, false },
		Unary<B>{ "erfc", [](const B& x) { return bm::erfc<engine::libm_then_qd>(x); }, [](const B& x) { return bm::erfc<engine::dd_then_qd>(x); },
		          [](const B& x) { return bm::erfc<engine::qd_only>(x); },
		          [](long double v) { return std::erfc(v); }, oracle_erfc, Range::nonzero, false },
		Unary<B>{ "tgamma", [](const B& x) { return bm::tgamma<engine::libm_then_qd>(x); }, [](const B& x) { return bm::tgamma<engine::dd_then_qd>(x); },
		          [](const B& x) { return bm::tgamma<engine::qd_only>(x); },
		          ld_tgamma, oracle_tgamma, Range::nonzero, true, 0.0, true },
		Unary<B>{ "lgamma", [](const B& x) { return bm::lgamma<engine::libm_then_qd>(x); }, [](const B& x) { return bm::lgamma<engine::dd_then_qd>(x); },
		          [](const B& x) { return bm::lgamma<engine::qd_only>(x); },
		          [](long double v) { return std::lgamma(v); }, oracle_lgamma, Range::finite, false, 1.0, true },
		BPOSIT_CR_ENTRY(acosh, Range::any),  BPOSIT_CR_ENTRY(atanh, Range::any),
	};
#undef BPOSIT_CR_ENTRY
#undef BPOSIT_CR_EXACT
}

template<typename B>
void check(const Unary<B>& u, const B& x, engine e, bool report, Tally& t) {
	B want;
	if (x.isnar() || (u.gamma_poles && sw::universal::bposit_math::gamma_pole(x))) want = B(SpecificValue::nar);
	else {
		const long double v = long_double_exact<B>() ? static_cast<long double>(x) : std::numeric_limits<long double>::quiet_NaN();
		const long double r = long_double_exact<B>() ? u.ld(v) : std::numeric_limits<long double>::quiet_NaN();
		if (long_double_exact<B>()) want = reference<B>(r, u.range, std::signbit(r), [&]() { return u.hi(exact(x)); }, u.snap_ties, u.ld_floor);
		else {
			// no exact long double: domain from the double approximation, value from ereal
			const long double approx = u.ld(static_cast<long double>(x));
			want = (approx != approx || std::isinf(approx)) ? saturate<B>(approx, u.range, false) : round_oracle<B>(u.hi(exact(x)), u.snap_ties);
		}
	}
	judge(u.name, x, e == engine::qd_only ? u.qd(x) : (e == engine::dd_then_qd ? u.dd(x) : u.fast(x)), want, report, t);
}

template<typename B>
int VerifyExhaustive(engine e, bool report) {
	Tally t;
	const std::uint64_t N = std::uint64_t(1) << B::nbits;
	for (const auto& u : functions<B>()) {
		for (std::uint64_t i = 0; i < N; ++i) {
			B x; x.setbits(i);
			check(u, x, e, report, t);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << engine_name(e) << ": " << t.checked << " results\n";
	return t.fails;
}

std::uint64_t lcg(std::uint64_t& state) {
	state = state * 6364136223846793005ull + 1442695040888963407ull;
	return state;
}

// random encodings, and as many again of moderate magnitude, where the functions are not saturated
template<typename B>
B sample(std::uint64_t& state, unsigned k) {
	B x;
	if (k & 1u) { x.setbits(lcg(state) >> (64 - B::nbits)); return x; }
	const double m = static_cast<double>(lcg(state) >> 11) / 9007199254740992.0;   // [0, 1)
	const int e = static_cast<int>(lcg(state) >> 59) - 16;                        // [-16, 15]
	x = B(std::ldexp(1.0 + m, e));
	return (lcg(state) >> 63) ? -x : x;
}

template<typename B>
int VerifySampled(unsigned count, engine e, bool report) {
	Tally t;
	std::uint64_t state = 0x9E3779B97F4A7C15ull;
	for (const auto& u : functions<B>()) {
		for (unsigned k = 0; k < count; ++k) check(u, sample<B>(state, k), e, report, t);
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << engine_name(e) << ": " << t.checked << " results\n";
	return t.fails;
}

// pow, atan2 and hypot at one engine
template<typename B>
B pow_at(engine e, const B& x, const B& y) {
	namespace bm = sw::universal::bposit_math;
	const int p = bm::integer_parity(y);
	switch (e) {
	case engine::qd_only:    return bm::pow_exact<engine::qd_only>(x, bm::to_qd(y), p, double(y), false);
	case engine::dd_then_qd: return bm::pow_exact<engine::dd_then_qd>(x, bm::to_qd(y), p, double(y), false);
	default:                 return sw::universal::pow(x, y);
	}
}
template<typename B>
B atan2_at(engine e, const B& y, const B& x) {
	namespace bm = sw::universal::bposit_math;
	switch (e) {
	case engine::qd_only:    return bm::atan2<engine::qd_only>(y, x);
	case engine::dd_then_qd: return bm::atan2<engine::dd_then_qd>(y, x);
	default:                 return sw::universal::atan2(y, x);
	}
}
template<typename B>
B hypot_at(engine e, const B& x, const B& y) {
	namespace bm = sw::universal::bposit_math;
	switch (e) {
	case engine::qd_only:    return bm::hypot<engine::qd_only>(x, y);
	case engine::dd_then_qd: return bm::hypot<engine::dd_then_qd>(x, y);
	default:                 return sw::universal::hypot(x, y);
	}
}

template<typename B>
B hypot3_at(engine e, const B& x, const B& y, const B& z) {
	namespace bm = sw::universal::bposit_math;
	switch (e) {
	case engine::qd_only:    return bm::hypot<engine::qd_only>(x, y, z);
	case engine::dd_then_qd: return bm::hypot<engine::dd_then_qd>(x, y, z);
	default:                 return sw::universal::hypot(x, y, z);
	}
}

// pow, atan2 and hypot on random pairs, and hypot on triples
template<typename B>
int VerifyBinary(unsigned count, engine e, bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::pow; using sw::universal::atan2; using sw::universal::hypot;
	Tally t;
	std::uint64_t state = 0xD1B54A32D192ED03ull;
	const bool ld = long_double_exact<B>();
	for (unsigned k = 0; k < count; ++k) {
		const B x = sample<B>(state, k), y = sample<B>(state, k + 1);
		if (x.isnar() || y.isnar()) continue;
		const long double a = static_cast<long double>(x), b = static_cast<long double>(y);
		// pow: the special cases are pinned in mathlib.cpp; here a nonzero base
		if (!x.iszero() && !(x.isneg() && bm::integer_parity(y) < 0)) {
			const bool negative = x.isneg() && bm::integer_parity(y) == 1;
			const B got = pow_at(e, x, y);
			const B want = ld ? reference<B>(std::pow(a, b), Range::nonzero, negative, [&]() { return pow(exact(x), exact(y)); }, true)
			                  : round_oracle<B>(pow(exact(x), exact(y)), true);
			judge("pow", x, got, want, report, t);
		}
		if (!x.iszero() && !y.iszero()) {
			const B got = atan2_at(e, y, x);
			const B want = ld ? reference<B>(std::atan2(b, a), Range::any, false, [&]() { return atan2(exact(y), exact(x)); })
			                  : round_oracle<B>(atan2(exact(y), exact(x)));
			judge("atan2", x, got, want, report, t);
		}
		{
			const B got = hypot_at(e, x, y);
			const B want = ld ? reference<B>(std::hypot(a, b), Range::finite, false, [&]() { return hypot(exact(x), exact(y)); }, true)
			                  : round_oracle<B>(hypot(exact(x), exact(y)), true);
			judge("hypot", x, got, want, report, t);
		}
		{
			const B z = sample<B>(state, k + 2);
			if (z.isnar()) continue;
			const B got = hypot3_at(e, x, y, z);
			auto high = [&]() { const Oracle ex = exact(x), ey = exact(y), ez = exact(z); return sqrt(ex * ex + ey * ey + ez * ez); };
			const B want = ld ? reference<B>(std::hypot(a, b, static_cast<long double>(z)), Range::finite, false, high, true)
			                  : round_oracle<B>(high(), true);
			judge("hypot3", x, got, want, report, t);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << engine_name(e) << " pow/atan2/hypot: " << t.checked << " results\n";
	return t.fails;
}

// floor, ceil, trunc, round, fmod, remainder and frac are exact, at every width: checked
// against the same operations in ereal, which are exact on these dyadic values
template<typename B>
int VerifyExactFunctions(unsigned count, bool report) {
	using namespace sw::universal;
	Tally t;
	std::uint64_t state = 0x2545F4914F6CDD1Dull;
	for (unsigned k = 0; k < count; ++k) {
		const B x = sample<B>(state, k), y = sample<B>(state, k + 1);
		if (x.isnar() || y.isnar()) continue;
		const Oracle ex = exact(x), ey = exact(y);
		judge("floor", x, floor(x), round_oracle<B>(floor(ex)), report, t);
		judge("ceil",  x, ceil(x),  round_oracle<B>(ceil(ex)),  report, t);
		judge("trunc", x, trunc(x), round_oracle<B>(trunc(ex)), report, t);
		judge("round", x, round(x), round_oracle<B>(round(ex)), report, t);
		judge("frac",  x, frac(x),  round_oracle<B>(ex - trunc(ex)), report, t);
		// fmod and remainder are exact in long double when it holds the operands, and rounding
		// that once is the reference
		if (!y.iszero() && long_double_exact<B>()) {
			const long double a = static_cast<long double>(x), b = static_cast<long double>(y);
			judge("fmod", x, fmod(x, y), B(std::fmod(a, b)), report, t);
			judge("remainder", x, remainder(x, y), B(std::remainder(a, b)), report, t);
		}
	}
	if (report) std::cout << "  " << type_tag(B()) << " exact functions: " << t.checked << " results\n";
	return t.fails;
}

// pow at exact midpoints: x^2 with x of (p + 2) / 2 bits lands between two b-posits, and
// must go to the even one; x^2 and x^0.5 at exact results must be exact
template<typename B>
int VerifyPowTies(bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::pow;
	Tally t;
	for (int m = 3; m < 4096; m += 2) {
		const B x(m);
		if (double(x) != m) continue;
		const B sq(static_cast<long double>(m) * m);
		const Oracle e = exact(x) * exact(x);
		const B want = round_oracle<B>(e, true);
		judge("pow(x, 2)", x, pow(x, 2), want, report, t);
		judge("pow(x, 2) dd", x, bm::pow_exact<engine::dd_then_qd>(x, sw::universal::qd(2.0), 0, 2.0, true), want, report, t);
		judge("pow(x, 2) qd", x, bm::pow_exact<engine::qd_only>(x, sw::universal::qd(2.0), 0, 2.0, true), want, report, t);
		if (!want.isnar() && exact(want) == e) {
			judge("pow(x^2, 0.5)", want, pow(want, 0.5), x, report, t);
		}
		(void)sq;
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " pow ties and exact results: " << t.checked << " results\n";
	return t.fails;
}

// pow with x a few ulps from 1 and a large |y|: the result's range was screened in double, whose
// rounding of x - 1 |y| multiplies, and bposit<64,6,5> saturated in-range results (#2299).  The
// targets put y * log2(x) inside the range, near its ends and past them, for x above and below 1
// and both signs of y; a target past the range checks that the saturation stays.
template<typename B>
int VerifyPowNearOne(bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::pow;
	Tally t;
	const int ulp = -static_cast<int>(B::fbits);                    // the spacing just above 1
	const double targets[] = { 0.5 * B::maxscale, B::maxscale - 4.0, B::maxscale + 4.0, 2.0 * B::maxscale };
	for (int d : { 1, 3, 9 }) {
		for (int side : { 1, -1 }) {
			const double e = side * std::ldexp(static_cast<double>(d), side > 0 ? ulp : ulp - 1);
			const B x = B(1) + B(e);                                   // exact: below 1 the spacing halves
			const double lx = e / 0.6931471805599453;                  // log2(1 + e), not from double(x)
			for (double target : targets) {
				for (int sign : { 1, -1 }) {
					const B y = B(sign * target / lx);
					const B want = round_oracle<B>(pow(exact(x), exact(y)), true);
					judge("pow near 1", x, pow(x, y), want, report, t);
					judge("pow near 1 dd", x, bm::pow_exact<engine::dd_then_qd>(x, bm::to_qd(y), bm::integer_parity(y), double(y), false), want, report, t);
					judge("pow near 1 qd", x, bm::pow_exact<engine::qd_only>(x, bm::to_qd(y), bm::integer_parity(y), double(y), false), want, report, t);
				}
			}
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " pow near 1, large |y|: " << t.checked << " results\n";
	return t.fails;
}

// sin, cos and tan at the encodings nearest k pi/2 and their neighbors, where the result is
// as small as the distance from x to k pi/2: the dd stage evaluates them from the reduced
// argument rounded to dd, whose relative error is then the result's (#2315)
template<typename B>
int VerifyTrigNearPio2(bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::sin; using sw::universal::cos; using sw::universal::tan;
	Tally t;
	std::uint64_t state = 0x3C6EF372FE94F82Bull;
	for (int i = 0; i < 48; ++i) {
		// k = 1 .. 24, then k of up to 2^30
		const double k = (i < 24) ? i + 1.0 : static_cast<double>((lcg(state) >> 34) | 1u);
		// centered on the encoding nearest k pi/2: a double k pi/2 is several encodings off at 64 bits
		B x = round_oracle<B>(Oracle(k) * oracle_pi() * Oracle(0.5));
		for (int j = 0; j < 3; ++j) --x;
		for (int j = 0; j < 7; ++j, ++x) {
			// the oracle's sin and cos take nearly all of this test's time, so tan reuses them:
			// ereal's tan is sin(x) / cos(x) formed the same way, and cos is never 0 at a b-posit
			const Oracle ex = exact(x);
			const Oracle os = sin(ex), oc = cos(ex);
			const B ws = round_oracle<B>(os), wc = round_oracle<B>(oc), wt = round_oracle<B>(os / oc);
			judge("sin near k pi/2", x, sin(x), ws, report, t);
			judge("sin near k pi/2 dd", x, bm::sin<engine::dd_then_qd>(x), ws, report, t);
			judge("sin near k pi/2 qd", x, bm::sin<engine::qd_only>(x), ws, report, t);
			judge("cos near k pi/2", x, cos(x), wc, report, t);
			judge("cos near k pi/2 dd", x, bm::cos<engine::dd_then_qd>(x), wc, report, t);
			judge("cos near k pi/2 qd", x, bm::cos<engine::qd_only>(x), wc, report, t);
			judge("tan near k pi/2", x, tan(x), wt, report, t);
			judge("tan near k pi/2 dd", x, bm::tan<engine::dd_then_qd>(x), wt, report, t);
			judge("tan near k pi/2 qd", x, bm::tan<engine::qd_only>(x), wt, report, t);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " sin, cos, tan near k pi/2: " << t.checked << " results\n";
	return t.fails;
}

// asin and acos at the encodings next to -1 and 1, where 1 - x^2 cancels: the kernels form
// 1 - x and 1 + x exactly, in dd as in qd (#2315)
template<typename B>
int VerifyArcNearOne(bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::asin; using sw::universal::acos;
	Tally t;
	for (int side : { 1, -1 }) {
		B x(side);
		for (int d = 1; d <= 600; ++d) {
			if (side > 0) --x; else ++x;                              // d encodings inside +-1
			if (d > 40 && d % 37 != 0) continue;
			const Oracle ex = exact(x);
			const B wa = round_oracle<B>(asin(ex)), wc = round_oracle<B>(acos(ex));
			judge("asin near 1", x, asin(x), wa, report, t);
			judge("asin near 1 dd", x, bm::asin<engine::dd_then_qd>(x), wa, report, t);
			judge("asin near 1 qd", x, bm::asin<engine::qd_only>(x), wa, report, t);
			judge("acos near 1", x, acos(x), wc, report, t);
			judge("acos near 1 dd", x, bm::acos<engine::dd_then_qd>(x), wc, report, t);
			judge("acos near 1 qd", x, bm::acos<engine::qd_only>(x), wc, report, t);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " asin, acos near +-1: " << t.checked << " results\n";
	return t.fails;
}

// atan2(y, x) where y / x is exactly the midpoint of two neighboring b-posits c and c+, at the
// scale gaps around the atan2_tiny gate.  atan(q) lies just below q in magnitude, so the answer is
// the neighbor nearer zero; a quad-double result cannot be told from the midpoint, and the engine
// rounded it to even.  The gate at -86 left gaps -85 and -86 to the engine (#2324): half wrong.
template<typename B>
int VerifyAtan2Midpoints(engine e, bool report) {
	Tally t;
	long skipped = 0;
	for (int gap = -80; gap >= -88; --gap) {
		for (int xs : { 40, 70 }) {
			const B x(std::ldexp(1.0, xs));
			for (int k = 0; k < 24; ++k) {
				B c(std::ldexp(1.0 + 0.0371 * k + 0x1p-40 * k, gap));
				if (k % 2 == 1) ++c;                                 // odd and even c alike
				B cp(c); ++cp;
				// y = (c + c+) x / 2: exact, since y's binade holds a bit more than c's
				const B y = (c * x + cp * x) / B(2);
				if (!(exact(y) == (exact(c) + exact(cp)) * exact(x) * Oracle(0.5)) || y.scale() - x.scale() != gap) { ++skipped; continue; }
				judge("atan2 midpoint", y, atan2_at(e, y, x), c, report, t);
				judge("atan2 midpoint", y, atan2_at(e, -y, x), B(-c), report, t);
			}
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << engine_name(e) << " atan2 at exact midpoints: " << t.checked << " results, " << skipped << " skipped\n";
	if (t.checked < 300) { std::cerr << "FAIL atan2 midpoint construction: only " << t.checked << " cases\n"; ++t.fails; }
	return t.fails;
}

// The dd stage's error budget, checked directly: each dd kernel of #2315 and #2316 must lie within
// 2^BPOSIT_MATH_DD_ERROR_EXPONENT of the qd kernel, relative, and pow within 1 + |y log x| times
// that.  A kernel past its budget seldom changes a rounding (asin next to 1, where 1 - x^2 would
// cancel, is off by 2^-78 and rounds wrong once in 2^21), so the parity runs alone cannot see it.
template<typename B>
int VerifyDdBudget(unsigned count, bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::dd; using sw::universal::qd;
	Tally t;
	double worst = 0.0;
	const double budget = std::ldexp(1.0, BPOSIT_MATH_DD_ERROR_EXPONENT);
	auto within = [&](const char* name, const B& x, const dd& got, const qd& want, double scale) {
		++t.checked;
		if (want[0] == 0.0) return;
		const qd d = qd(got.high(), got.low(), 0.0, 0.0) - want;
		const double e = std::fabs(d[0] / want[0]) / scale;
		if (e > worst) worst = e;
		if (e <= budget) return;
		++t.fails;
		if (report && t.fails < 12) {
			std::cerr << "FAIL " << sw::universal::type_tag(x) << ' ' << name << '(' << std::setprecision(20) << static_cast<long double>(x)
			          << "): dd kernel off by 2^" << std::log2(e) << " relative, budget 2^" << BPOSIT_MATH_DD_ERROR_EXPONENT << '\n';
		}
	};
	auto trig = [&](const B& x) {
		const auto [q, r] = bm::reduce_pio2(x);
		qd s, c; bm::sincos_qd(q, r, s, c);
		dd sd, cd; bm::sincos_dd(q, r, sd, cd);
		within("sin", x, sd, s, 1.0); within("cos", x, cd, c, 1.0); within("tan", x, sd / cd, s / c, 1.0);
		within("atan", x, sw::universal::atan(bm::to_dd(x)), sw::universal::atan(bm::to_qd(x)), 1.0);
	};
	auto arc = [&](const B& a) {
		within("asin", a, bm::asin_dd(a), bm::asin_kernel(a), 1.0);
		within("acos", a, bm::acos_dd(a), bm::acos_kernel(a), 1.0);
	};
	// the hyperbolic and error functions (#2316), at x and, for acosh and atanh, at |x| or 1/|x|
	auto hyp = [&](const B& x) {
		const dd xd = bm::to_dd(x);
		const qd xq = bm::to_qd(x);
		const double v = double(x);
		if (!bm::above_range<B>(std::fabs(v) * 1.4426950408889634)) {
			within("sinh", x, bm::sinh_dd(xd), bm::sinh_qd(xq), 1.0);
			within("cosh", x, bm::cosh_dd(xd), bm::cosh_qd(xq), 1.0);
		}
		within("tanh", x, bm::tanh_dd(xd), bm::tanh_qd(xq), 1.0);
		within("asinh", x, bm::asinh_dd(xd), bm::asinh_qd(xq), 1.0);
		within("erf", x, bm::erf_dd(xd), sw::universal::erf(xq), 1.0);
		if (v < 26.0) within("erfc", x, bm::erfc_dd(xd), sw::universal::erfc(xq), 1.0);
		const B a = abs(x);
		if (a > B(1)) within("acosh", a, bm::acosh_dd(a), bm::acosh_kernel(a), 1.0);
		const B t = (a > B(1)) ? B(1) / x : x;
		if (abs(t) < B(1) && !t.iszero()) within("atanh", t, bm::atanh_dd(t), bm::atanh_kernel(t), 1.0);
	};
	// the roots and the exponential and logarithm families (#2281), against the qd kernels the
	// engine falls back to
	auto exps = [&](const B& x) {
		const dd xd = bm::to_dd(x);
		const qd xq = bm::to_qd(x);
		const double v = double(x);
		if (!x.isneg()) within("sqrt", x, sw::universal::sqrt(xd), sw::universal::sqrt(xq), 1.0);
		within("cbrt", x, sw::universal::cbrt(xd), bm::cbrt_qd(xq), 1.0);
		if (!bm::above_range<B>(v * 1.4426950408889634) && !bm::below_range<B>(v * 1.4426950408889634)) {
			within("exp", x, sw::universal::exp(xd), sw::universal::exp(xq), 1.0);
		}
		if (!bm::above_range<B>(v) && !bm::below_range<B>(v)) {
			within("exp2", x, sw::universal::exp2(xd), sw::universal::exp(xq * sw::universal::qd_ln2), 1.0);
		}
		if (!bm::above_range<B>(v * 3.3219280948873622) && !bm::below_range<B>(v * 3.3219280948873622)) {
			within("exp10", x, sw::universal::exp10(xd), sw::universal::exp(xq * sw::universal::qd_ln10), 1.0);
		}
		if (!bm::above_range<B>(v * 1.4426950408889634)) within("expm1", x, sw::universal::expm1(xd), bm::expm1_qd(xq), 1.0);
		if (x.ispos() && !x.isone()) within("log", x, bm::log_dd(xd), bm::log_kernel(x), 1.0);
		if (B(-1) < x) within("log1p", x, bm::log1p_dd(xd), bm::log1p_kernel(x), 1.0);
	};
	// the gamma functions (#2321): lgamma's error is counted in units of max(|lgamma|, floor), the
	// floor the kernel reports, 1 where its error is absolute
	auto gam = [&](const B& x) {
		if (bm::gamma_pole(x)) return;
		const qd xq = bm::to_qd(x);
		const qd l = sw::universal::lgamma(xq);
		if (bm::above_range<B>(std::log2(std::fabs(l[0])))) return;
		double floor = 0.0;
		const dd ld = bm::lgamma_dd(bm::to_dd(x), floor);
		within("lgamma", x, ld, l, std::fmax(std::fabs(l[0]), floor) / std::fabs(l[0]));
		const double l2 = l[0] * 1.4426950408889634;
		if (!bm::above_range<B>(l2) && !bm::below_range<B>(l2)) within("tgamma", x, bm::tgamma_dd(bm::to_dd(x)), sw::universal::tgamma(xq), 1.0);
	};
	auto hyp3 = [&](const B& x, const B& y, const B& z) {
		within("hypot", x, bm::hypot_dd(bm::to_dd(x), bm::to_dd(y)), bm::hypot_qd(bm::to_qd(x), bm::to_qd(y)), 1.0);
		within("hypot3", x, bm::hypot_dd(bm::to_dd(x), bm::to_dd(y), bm::to_dd(z)), bm::hypot_qd(bm::to_qd(x), bm::to_qd(y), bm::to_qd(z)), 1.0);
	};
	std::uint64_t state = 0x6A09E667F3BCC909ull;
	for (unsigned k = 0; k < count; ++k) {
		const B x = sample<B>(state, k), y = sample<B>(state, k + 1);
		if (x.isnar() || x.iszero() || y.isnar() || y.iszero()) continue;
		trig(x);
		hyp(x);
		exps(x);
		gam(x);
		hyp3(x, y, sample<B>(state, k + 2));
		const B a = (abs(x) > B(1)) ? B(1) / x : x;
		if (abs(a) < B(1) && !a.iszero()) arc(a);
		within("atan2", y, sw::universal::atan2(bm::to_dd(y), bm::to_dd(x)), sw::universal::atan2(bm::to_qd(y), bm::to_qd(x)), 1.0);
		const B ax = abs(x);
		if (!ax.isone()) {
			const dd z = bm::ylogx_dd(bm::to_dd(y), ax);
			const double l2 = z.high() * 1.4426950408889634;
			if (!bm::above_range<B>(l2) && !bm::below_range<B>(l2)) {
				within("pow", ax, sw::universal::exp(z), sw::universal::exp(bm::to_qd(y) * bm::log_kernel(ax)), 1.0 + std::fabs(z.high()));
			}
		}
	}
	// next to k pi/2, and next to -1 and 1
	for (int k = 1; k <= 64; ++k) {
		B x = round_oracle<B>(Oracle(static_cast<double>(k)) * oracle_pi() * Oracle(0.5));
		for (int j = 0; j < 3; ++j) --x;
		for (int j = 0; j < 7; ++j, ++x) trig(x);
	}
	for (int side : { 1, -1 }) {
		B a(side);
		for (int d = 1; d <= 64; ++d) { if (side > 0) --a; else ++a; arc(a); hyp(a); }
	}
	// just above 1 (acosh), where erfc changes form (2 and 3) and in its tail, and huge
	{ B a(1); for (int d = 1; d <= 64; ++d) { ++a; hyp(a); } }
	for (double c = 1.9; c < 3.2; c += 0.05) hyp(B(c));
	for (double c : { 0.5, 2.0, 3.0, 6.0 }) {                    // the switches of form, approached from below
		B a(c);
		for (int d = 0; d < 64; ++d) { --a; hyp(a); }
	}
	for (double c = 4.0; c < 26.0; c += 0.5) { hyp(B(c)); hyp(B(-c)); }
	for (double c : { 0x1p-40, 0x1p-6, 0x1p30, 0x1p59, 0x1p61, 0x1p100 }) { B a(c); for (int d = 0; d < 8; ++d, ++a) hyp(a); }
	// where the exp and log kernels change form: |x - 1| = 2^-6 for log, |x| = 2^-6 for log1p,
	// +-0.5 for expm1, and the ends of the exp family's range
	for (double c : { 1.0 - 0x1p-6, 1.0 + 0x1p-6, 0x1p-6, -0x1p-6, 0.5, -0.5, 1.0, 2.0 }) {
		B a(c);
		for (int d = 0; d < 4; ++d) --a;
		for (int d = 0; d < 8; ++d, ++a) exps(a);
	}
	{
		// the x whose exp2, exp and exp10 lie at maxpos's and minpos's binades
		for (double scale : { 1.0, 0.6931471805599453, 0.30102999566398120 }) {
			for (int end : { B::maxscale, B::minscale }) {
				B a(static_cast<double>(end) * scale);
				for (int d = 0; d < 4; ++d) --a;
				for (int d = 0; d < 8; ++d, ++a) exps(a);
			}
		}
	}
	// gamma: where lgamma's kernel changes form (|x - 1| and |x - 2| = 1/32, x = 30), on both sides,
	// at its negative zeros, -2.457 and -2.747 and, next to each pole -n, about -n +- 1/n!, next to
	// the poles themselves, and huge or tiny
	for (double c : { 1.0 - 0x1p-5, 1.0 + 0x1p-5, 2.0 - 0x1p-5, 2.0 + 0x1p-5, 30.0, 1.0, 2.0 }) {
		B a(c);
		for (int d = 0; d < 64; ++d) --a;
		for (int d = 0; d < 128; ++d, ++a) gam(a);
	}
	{
		double factorial = 2.0;
		std::vector<double> zeros{ -2.4570247382208006, -2.7476826467274127 };
		for (int n = 3; n <= 18; ++n) {
			factorial *= n;
			zeros.push_back(-n + 1.0 / factorial);
			zeros.push_back(-n - 1.0 / factorial);
		}
		for (double c : zeros) {
			B a(c);
			for (int d = 0; d < 32; ++d) --a;
			for (int d = 0; d < 64; ++d, ++a) gam(a);
		}
	}
	for (int n = 1; n <= 40; ++n) {
		B a(-n);
		for (int d = 1; d <= 8; ++d) { --a; gam(a); }
		a = B(-n);
		for (int d = 1; d <= 8; ++d) { ++a; gam(a); }
	}
	for (double c = -45.0; c < 45.0; c += 0.25) gam(B(c));
	for (double c : { 0x1p-60, -0x1p-60, 0x1p-30, -0x1p-30, 0x1p20, 0x1p100, 0x1p180 }) { B a(c); for (int d = 0; d < 8; ++d, ++a) gam(a); }
	// hypot at the ends of the range and with widely different magnitudes
	{
		const B maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
		for (const B& a : { maxpos, minpos, B(1), B(0x1p-100), B(0x1p100) }) {
			for (const B& b : { maxpos, minpos, B(1), B(3), B(0x1p-150) }) hyp3(a, b, minpos);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " dd kernels within budget: " << t.checked << " results, worst 2^" << std::log2(worst) << '\n';
	return t.fails;
}

// hypot near its ties (CodeRabbit on #2336): x^2 + y^2 = m^2 with m the midpoint of neighbors lo < hi,
// at x = (2^k - 1) 2^j, y = 2^((k+2)/2 + j) and m = (2^k + 1) 2^j, k = nf + 1 at m's scale, k even.
// hypot(x, y) and hypot(x, y, 0) are the tie, rounded to the even one; hypot(x, y, minpos) lies just
// above it, so it is hi. A Ziv loop, and quad-double's last stage, took that for the tie.
template<typename B>
int VerifyHypotNearTies(bool report) {
	namespace bm = sw::universal::bposit_math;
	using sw::universal::SpecificValue;
	int fails = 0, cases = 0;
	auto expect_eq = [&](const B& got, const B& want, const char* what, int s) {
		if (got == want) return;
		if (report && ++fails <= 6) std::cerr << "FAIL " << sw::universal::type_tag(got) << ' ' << what << " at scale " << s << '\n';
		else if (!report) ++fails;
	};
	for (int s = B::minscale + 2; s <= B::maxscale - 2; ++s) {
		const int nf = static_cast<int>(B::pow2(s).decode_fields().nf), k = nf + 1, j = s - k;
		if (k % 2 != 0 || k > 60 || (k + 2) / 2 + j < B::minscale) continue;
		const B x = B(static_cast<double>((std::uint64_t(1) << k) - 1u)) * B::pow2(j), y = B::pow2((k + 2) / 2 + j);
		const B lo = B::pow2(s), hi = B(static_cast<double>((std::uint64_t(1) << k) + 2u)) * B::pow2(j);
		B next(lo);
		++next;
		const auto dx = x.decode_fields();
		if (next != hi || dx.scale != s - 1 || static_cast<int>(dx.nf) < k - 1) continue;   // x not exact here
		++cases;
		const B tiny(SpecificValue::minpos), even = (lo.raw() & 1u) == 0u ? lo : hi;
		expect_eq(hypot(x, y, tiny), hi, "hypot(x, y, minpos)", s);
		expect_eq(bm::hypot<engine::qd_only>(x, y, tiny), hi, "hypot(x, y, minpos), qd only", s);
		expect_eq(bm::hypot<engine::dd_then_qd>(x, y, tiny), hi, "hypot(x, y, minpos), dd then qd", s);
		expect_eq(hypot(x, y, B(0)), even, "hypot(x, y, 0) on the tie", s);
		expect_eq(hypot(x, y), even, "hypot(x, y) on the tie", s);
		expect_eq(bm::hypot<engine::qd_only>(x, y), even, "hypot(x, y) on the tie, qd only", s);
	}
	if (cases == 0) { ++fails; if (report) std::cerr << "FAIL " << sw::universal::type_tag(B()) << " no tie scales found\n"; }
	return fails;
}

// lgamma's dd stage and the quad-double engine must agree where lgamma is hardest: next to its
// negative zeros, where the result is a cancellation, and next to the poles, where it is huge.
// VerifyDdBudget measures the dd kernel's error; this pins the rounded results to each other, so a
// dd decision that rounds the wrong way is caught on the inputs where it is most likely (#2336).
template<typename B>
int VerifyLgammaEngines(bool report) {
	namespace bm = sw::universal::bposit_math;
	Tally t;
	auto both = [&](const B& x) {
		if (x.isnar()) return;
		judge("lgamma dd vs qd", x, bm::lgamma<engine::dd_then_qd>(x), bm::lgamma<engine::qd_only>(x), report, t);
	};
	std::vector<double> centers{ -2.4570247382208006, -2.7476826467274127 };
	double factorial = 2.0;
	for (int n = 3; n <= 18; ++n) {
		factorial *= n;
		centers.push_back(-n + 1.0 / factorial);
		centers.push_back(-n - 1.0 / factorial);
	}
	for (double c : centers) {
		B a(c);
		for (int d = 0; d < 16; ++d) --a;
		for (int d = 0; d < 32; ++d, ++a) both(a);
	}
	for (int n = 1; n <= 40; ++n) {
		B a(-n);
		for (int d = 1; d <= 8; ++d) { --a; both(a); }
		a = B(-n);
		for (int d = 1; d <= 8; ++d) { ++a; both(a); }
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " lgamma dd == qd: " << t.checked << " results\n";
	return t.fails;
}

// The default engine end to end for the functions whose dd stage is newest (#2321): tgamma and
// lgamma on sampled arguments and at the negative zeros, hypot with two and three arguments
//
// The reference needs a long double that holds the 64-bit argument exactly (x87). Where long double
// is double (MSVC, ARM64 macOS) check() falls back to double for the domain and ereal for the value,
// and that fallback is wrong for these functions: a tgamma that saturates at minpos is taken for 0,
// and ereal's pow is not accurate at this precision. There the test is skipped, as level 2 and up
// would need to be.
template<typename B>
int VerifyGammaHypotDefault(unsigned count, bool report) {
	if (!long_double_exact<B>()) {
		if (report) std::cout << "  " << sw::universal::type_tag(B()) << " tgamma, lgamma, hypot: skipped, long double cannot hold the argument\n";
		return 0;
	}
	Tally t;
	std::uint64_t state = 0x2545F4914F6CDD1Dull;
	for (const auto& u : functions<B>()) {
		const std::string name(u.name);
		if (name != "tgamma" && name != "lgamma") continue;
#if defined(__MINGW32__)
		// MinGW's tgammal is the reference here, and it overflows for large negative non-integers,
		// where tgamma is tiny: CI showed maxpos wanted at x = -849182027167.19
		if (name == "tgamma") continue;
#endif
		for (unsigned k = 0; k < count; ++k) check(u, sample<B>(state, k), engine::libm_then_qd, report, t);
		for (double c : { -2.4570247382208006, -2.7476826467274127, -3.0 + 1.0 / 6.0, 0.5, 1.5, 2.5 }) {
			B a(c);
			for (int d = 0; d < 4; ++d) --a;
			for (int d = 0; d < 8; ++d, ++a) check(u, a, engine::libm_then_qd, report, t);
		}
	}
	if (report) std::cout << "  " << sw::universal::type_tag(B()) << " tgamma, lgamma, default engine: " << t.checked << " results\n";
	return t.fails + VerifyBinary<B>(count, engine::libm_then_qd, report);
}

}  // anonymous namespace

#define MANUAL_TESTING 0
#ifndef REGRESSION_LEVEL_OVERRIDE
#undef REGRESSION_LEVEL_1
#undef REGRESSION_LEVEL_2
#undef REGRESSION_LEVEL_3
#undef REGRESSION_LEVEL_4
#define REGRESSION_LEVEL_1 1
#define REGRESSION_LEVEL_2 1
#define REGRESSION_LEVEL_3 1
#define REGRESSION_LEVEL_4 1
#endif

int main()
try {
	using namespace sw::universal;
	std::string test_suite  = "bposit correct rounding";
	std::string test_tag    = "correctly rounded";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	using bposit16_42 = bposit<16, 4, 2, std::uint16_t>;
	using bposit16_52 [[maybe_unused]] = bposit<16, 5, 2, std::uint16_t>;
	using bposit32_42 [[maybe_unused]] = bposit<32, 4, 2, std::uint32_t>;

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_42>(engine::qd_only, true), "bposit<16,4,2>", "qd only");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	// light enough for the sanitizer and coverage builds, which run unoptimized: the 64-bit
	// samples need the ereal oracle every time, which is slow there, so they are at level 2.
	// Under UBSan -O0 the oracle's sin, cos and gamma series set this level's time (#2345):
	// tgamma and lgamma take 20 random samples here, 100 at level 2, and keep every
	// argument next to the zeros and the switches of form
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit16_42>(3000, engine::libm_then_qd, reportTestCases), "bposit<16,4,2>", "sampled");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit16_42>(400, engine::qd_only, reportTestCases), "bposit<16,4,2>", "sampled, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit16_42>(400, engine::dd_then_qd, reportTestCases), "bposit<16,4,2>", "sampled, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16_42>(1000, engine::qd_only, reportTestCases), "bposit<16,4,2>", "pow atan2 hypot, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16_42>(1000, engine::dd_then_qd, reportTestCases), "bposit<16,4,2>", "pow atan2 hypot, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyExactFunctions<bposit16_42>(1000, reportTestCases), "bposit<16,4,2>", "exact functions");
	nrOfFailedTestCases += ReportTestResult(VerifyPowTies<bposit16_42>(reportTestCases), "bposit<16,4,2>", "pow ties");
	nrOfFailedTestCases += ReportTestResult(VerifyExactFunctions<bposit64>(300, reportTestCases), "bposit<64,6,5>", "exact functions");
	nrOfFailedTestCases += ReportTestResult(VerifyPowNearOne<bposit64>(reportTestCases), "bposit<64,6,5>", "pow near 1");
	nrOfFailedTestCases += ReportTestResult(VerifyPowNearOne<bposit32>(reportTestCases), "bposit<32,6,5>", "pow near 1");
	nrOfFailedTestCases += ReportTestResult(VerifyTrigNearPio2<bposit64>(reportTestCases), "bposit<64,6,5>", "trig near k pi/2");
	nrOfFailedTestCases += ReportTestResult(VerifyTrigNearPio2<bposit32>(reportTestCases), "bposit<32,6,5>", "trig near k pi/2");
	nrOfFailedTestCases += ReportTestResult(VerifyArcNearOne<bposit64>(reportTestCases), "bposit<64,6,5>", "asin acos near +-1");
	nrOfFailedTestCases += ReportTestResult(VerifyDdBudget<bposit64>(4000, reportTestCases), "bposit<64,6,5>", "dd kernel budget");
	nrOfFailedTestCases += ReportTestResult(VerifyAtan2Midpoints<bposit64>(engine::libm_then_qd, reportTestCases), "bposit<64,6,5>", "atan2 midpoints");
	nrOfFailedTestCases += ReportTestResult(VerifyAtan2Midpoints<bposit64>(engine::qd_only, reportTestCases), "bposit<64,6,5>", "atan2 midpoints, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyArcNearOne<bposit32>(reportTestCases), "bposit<32,6,5>", "asin acos near +-1");
	nrOfFailedTestCases += ReportTestResult(VerifyLgammaEngines<bposit64>(reportTestCases), "bposit<64,6,5>", "lgamma dd == qd near zeros and poles");
	nrOfFailedTestCases += ReportTestResult(VerifyLgammaEngines<bposit32>(reportTestCases), "bposit<32,6,5>", "lgamma dd == qd near zeros and poles");
	nrOfFailedTestCases += ReportTestResult(VerifyGammaHypotDefault<bposit64>(20, reportTestCases), "bposit<64,6,5>", "tgamma lgamma hypot, default engine");
	nrOfFailedTestCases += ReportTestResult(VerifyHypotNearTies<bposit16>(reportTestCases), "bposit<16,6,5>", "hypot near its ties");
	nrOfFailedTestCases += ReportTestResult(VerifyHypotNearTies<bposit32>(reportTestCases), "bposit<32,6,5>", "hypot near its ties");
	nrOfFailedTestCases += ReportTestResult(VerifyHypotNearTies<bposit16_42>(reportTestCases), "bposit<16,4,2>", "hypot near its ties");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16_42>(1000, engine::libm_then_qd, reportTestCases), "bposit<16,4,2>", "pow atan2 hypot, default engine");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_42>(engine::libm_then_qd, reportTestCases), "bposit<16,4,2>", "exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16_42>(5000, engine::qd_only, reportTestCases), "bposit<16,4,2>", "pow atan2 hypot, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16_42>(5000, engine::dd_then_qd, reportTestCases), "bposit<16,4,2>", "pow atan2 hypot, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyExactFunctions<bposit16_42>(5000, reportTestCases), "bposit<16,4,2>", "exact functions");
	nrOfFailedTestCases += ReportTestResult(VerifyExactFunctions<bposit64>(2000, reportTestCases), "bposit<64,6,5>", "exact functions");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_42>(engine::qd_only, reportTestCases), "bposit<16,4,2>", "exhaustive, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_42>(engine::dd_then_qd, reportTestCases), "bposit<16,4,2>", "exhaustive, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16>(engine::dd_then_qd, reportTestCases), "bposit<16,6,5>", "exhaustive, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16>(engine::libm_then_qd, reportTestCases), "bposit<16,6,5>", "exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16>(engine::qd_only, reportTestCases), "bposit<16,6,5>", "exhaustive, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_52>(engine::libm_then_qd, reportTestCases), "bposit<16,5,2>", "exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<bposit16_52>(engine::qd_only, reportTestCases), "bposit<16,5,2>", "exhaustive, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16>(20000, engine::libm_then_qd, reportTestCases), "bposit<16,6,5>", "pow atan2 hypot");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit16>(20000, engine::dd_then_qd, reportTestCases), "bposit<16,6,5>", "pow atan2 hypot, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit64>(300, engine::libm_then_qd, reportTestCases), "bposit<64,6,5>", "pow atan2 hypot, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyPowTies<bposit16>(reportTestCases), "bposit<16,6,5>", "pow ties");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit64>(200, engine::qd_only, reportTestCases), "bposit<64,6,5>", "sampled, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit64>(200, engine::libm_then_qd, reportTestCases), "bposit<64,6,5>", "sampled, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyGammaHypotDefault<bposit64>(100, reportTestCases), "bposit<64,6,5>", "tgamma lgamma hypot, default engine");
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit32_42>(20000, engine::libm_then_qd, reportTestCases), "bposit<32,4,2>", "sampled");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit32_42>(5000, engine::qd_only, reportTestCases), "bposit<32,4,2>", "sampled, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit32>(5000, engine::qd_only, reportTestCases), "bposit<32,6,5>", "sampled, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit32>(5000, engine::dd_then_qd, reportTestCases), "bposit<32,6,5>", "sampled, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<bposit64>(2000, engine::libm_then_qd, reportTestCases), "bposit<64,6,5>", "sampled, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit32>(5000, engine::qd_only, reportTestCases), "bposit<32,6,5>", "pow atan2 hypot, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit32>(5000, engine::dd_then_qd, reportTestCases), "bposit<32,6,5>", "pow atan2 hypot, dd then qd");
	nrOfFailedTestCases += ReportTestResult(VerifyPowTies<bposit32_42>(reportTestCases), "bposit<32,4,2>", "pow ties");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit64>(1000, engine::qd_only, reportTestCases), "bposit<64,6,5>", "pow atan2 hypot, qd only");
	nrOfFailedTestCases += ReportTestResult(VerifyBinary<bposit64>(1000, engine::libm_then_qd, reportTestCases), "bposit<64,6,5>", "pow atan2 hypot, dd then qd");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
