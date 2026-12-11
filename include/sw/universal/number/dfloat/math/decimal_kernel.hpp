#pragma once
// decimal_kernel.hpp: decimal-native exponential and logarithm kernels for dfloat (#2166)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The dfloat exponentials and logarithms used to be dfloat(std::f(double(x))): about 16 decimal
// digits and the range of a double, so decimal128 kept 16 of its 34 digits and log(1e400) was inf.
// These kernels stay in decimal.  A value is an integer V read as V 10^-P, a decimal fixed point
// with P fraction digits, and every operation is integer arithmetic on V (blockbinary limbs):
// sums, products and quotients, each truncated, with a counted bound on the error in units of
// 10^-P.  A dfloat argument c 10^q enters exactly (its decimal exponent is never converted), and
// a result leaves as an integer times a power of ten that is rounded once to ndigits, to nearest,
// ties to even, by the dfloat's own rounding.
//
// Correct rounding (Ziv): a kernel returns V and a bound err with the exact result strictly
// inside (V - err, V + err).  Rounding is monotone, so when V - err and V + err round to the same
// dfloat, so does the exact result.  The first try uses P = ndigits + 16; the rare argument whose
// result lies too close to a rounding midpoint is evaluated again with P = 2 ndigits + 40, which
// is then rounded as it is (P is capped at max_precision; see ziv below).  Exact results (exp(0), log(1), log10(10^k), exp10(k), exp2(k),
// log2(2^k)) are produced exactly and never reach the check, since an exact midpoint would never
// be decided.
//
// The reductions work on the decimal exponent: log(c 10^k) = log(c) + k ln(10), and
// exp(x) = 10^k exp(x - k ln(10)), where k becomes the result's decimal exponent.  So the full
// exponent range of every dfloat is covered, decimal128's 10^+-6144 included.
//   log:   c in [1, 10) is halved j <= 3 times into [1, 2), divided by the exact decimal 1 + i/10
//          into t in [1, 1.1), and log(t) = 2 atanh((t - 1)/(t + 1)), each term gaining 2.6 digits.
//          Arguments in (0.9, 1.1) go through log1p of the exact difference x - 1.
//   log1p: for |x| < 0.1, log1p(x) = x * 2 R A(z^2), R = 1/(2 + x), z = x R, A the atanh series
//          over z: the factor x stays exact, so the relative accuracy holds for any tiny x.
//   exp:   |y| <= ln(10)/2 is divided by 2^8, its Taylor series summed, and squared 8 times.
//   expm1: for |x| < 0.1, expm1(x) = x * G(x), G = sum x^n/(n + 1)!, again with x exact.
// The constants ln(2), ln(10) and ln(1 + i/10), i = 1..9, are decimal digit strings of 224
// fraction digits, enough for P up to max_precision.
#include <cerrno>
#include <cstdint>
#include <array>
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/number/shared/nan_encoding.hpp>

namespace sw { namespace universal { namespace dfloat_kernel {

// ln(2)
inline constexpr char ln2_digits[] =
	"6931471805599453094172321214581765680755001343602552541206800094933936"
	"2196969471560586332699641868754200148102057068573368552023575813055703"
	"2670751635075961930727570828371435190307038623891673471123350115364497"
	"95523912047517";
inline constexpr unsigned ln2_int = 0;
// ln(10)
inline constexpr char ln10_digits[] =
	"2302585092994045684017991454684364207601101488628772976033327900967572"
	"6096773524802359972050895982983419677840422862486334095254650828067566"
	"6628736909878168948290720832555468084379989482623319852839350530896537"
	"773262884616336";
inline constexpr unsigned ln10_int = 1;
// ln(1.1)
inline constexpr char ln1p1_digits[] =
	"0953101798043248600439521232807650922206053653086441991852398081630010"
	"1423588423283905750291303649307274794184585174988884604369351298063868"
	"9015021702326375568734698355120415745660773111705048140661158496721909"
	"26276831999726";
inline constexpr unsigned ln1p1_int = 0;
// ln(1.2)
inline constexpr char ln1p2_digits[] =
	"1823215567939546262117180251545146331973893379144869839427264516567089"
	"2748064591784934520371697116553000520706481298857632951923236397417845"
	"1856004938647644981710702514569556716187881265911108317595765238559529"
	"69899498670472";
inline constexpr unsigned ln1p2_int = 0;
// ln(1.3)
inline constexpr char ln1p3_digits[] =
	"2623642644674910520354959868809543972041664561314341403857176096958920"
	"5764705769916357745835089119042729040805047647299812262902690378025715"
	"8980747873516062300789872152007363260766006353156795814346089430962126"
	"32876076247003";
inline constexpr unsigned ln1p3_int = 0;
// ln(1.4)
inline constexpr char ln1p4_digits[] =
	"3364722366212129305045934102169920901114833753133434665467422584634008"
	"7504441150315752462049469191619309539118413557801199974702835311064351"
	"5341477700195048355644830607091537728766492806125849355234818511252671"
	"99044585179804";
inline constexpr unsigned ln1p4_int = 0;
// ln(1.5)
inline constexpr char ln1p5_digits[] =
	"4054651081081643819780131154643491365719904234624941976140143241441006"
	"7124891425126775242781731340124596854804538718000868248399017238926402"
	"0131119132201448672435198355009931989066660220469286432619220201431413"
	"56590647144257";
inline constexpr unsigned ln1p5_int = 0;
// ln(1.6)
inline constexpr char ln1p6_digits[] =
	"4700036292457355536509370311483420647008990488122480404493921370060018"
	"7820142638218745610289607645182603814003999649430133255547794971547146"
	"4395637441522158240003074987931059917428259669333495356099895152492614"
	"08832763573732";
inline constexpr unsigned ln1p6_int = 0;
// ln(1.7)
inline constexpr char ln1p7_digits[] =
	"5306282510621703962315431631887623279871015239569718112639098369147199"
	"6612357880067609766294790464917638047800490080865798806737686393160763"
	"3467196643239581777005999746535798232671786898933461768215001600231436"
	"22871630313179";
inline constexpr unsigned ln1p7_int = 0;
// ln(1.8)
inline constexpr char ln1p8_digits[] =
	"5877866649021190081897311406188637697693797613769811815567407758008095"
	"9872956016911709763153428456677597375511020016858501200322253636344247"
	"1987124070849093654145900869579488705254541486380394750214985439990943"
	"26490145814730";
inline constexpr unsigned ln1p8_int = 0;
// ln(1.9)
inline constexpr char ln1p9_digits[] =
	"6418538861723947759910359772034893296362777726703558425046323354417200"
	"9238684480847816117872614159745507284917846388771561242832559851385459"
	"8345959438374741933791405456324032170262105894734071636328385313619431"
	"11618592623848";
inline constexpr unsigned ln1p9_int = 0;

// ln(1 + i/10) for i = 1..9 (all below 1, no integer digit)
inline constexpr const char* ln1p_table[10] = { nullptr,
	ln1p1_digits, ln1p2_digits, ln1p3_digits, ln1p4_digits, ln1p5_digits,
	ln1p6_digits, ln1p7_digits, ln1p8_digits, ln1p9_digits };

inline constexpr unsigned constant_fraction_digits = 224;
// the largest fixed-point precision: the constants are read with 7 more digits than P
inline constexpr unsigned max_precision = 210;

// The fixed-point arithmetic with P fraction digits, for a dfloat of ND digits.  Int holds
// 2 max(P, ND) + 36 decimal digits: a product of two fixed-point values below 10^18 (the largest
// argument an exponential range check lets through), an exact argument times a constant, or an
// ND-digit significand times a factor.  ND matters past max_precision, where P is capped below
// the dfloat's own width and the significand must still enter, and be rounded, whole.
template<unsigned P, unsigned ND = 0>
struct engine {
	static_assert(P + 7 <= constant_fraction_digits, "dfloat_kernel: precision exceeds the stored constants");
	static constexpr unsigned width = (P > ND) ? P : ND;
	static constexpr unsigned digits = 2 * width + 36;
	static constexpr unsigned nbits = ((digits * 3322u) / 1000u + 64u) / 32u * 32u;
	using Int = blockbinary<nbits, std::uint32_t, BinaryNumberType::Signed>;
	static constexpr unsigned Q = P + 7;                 // the reductions' wider precision

	// 10^n, n <= digits.  The table lives on the heap: for a wide dfloat it is megabytes
	// (dfloat<1600>: 3237 integers of 1348 bytes), too large for a stack temporary.  It is
	// allocated once and never freed, so it outlives every static object: a destructor that
	// calls exp or log during shutdown still finds it.  (The other cached constants are
	// blockbinary values, trivially destructible, so they stay valid too.)
	static const Int& p10(unsigned n) {
		static const Int* const table = [] {
			Int* t = new Int[digits + 1];
			t[0] = Int(1);
			const Int ten(10);
			for (unsigned i = 1; i <= digits; ++i) t[i] = t[i - 1] * ten;
			return t;
		}();
		return table[n];
	}
	static const Int& S() { return p10(P); }

	// the number of decimal digits of v > 0
	static unsigned count_digits(const Int& v) {
		unsigned d = 1;
		while (d <= digits && !(v < p10(d))) ++d;
		return d;
	}

	// a constant read to f fraction digits, truncated (an error below 1 unit)
	static Int constant(const char* d, unsigned intDigits, unsigned f) {
		Int r(0);
		const Int ten(10);
		for (unsigned i = 0; i < intDigits + f; ++i) r = r * ten + Int(static_cast<long long>(d[i] - '0'));
		return r;
	}
	static const Int& ln10_Q() { static const Int c = constant(ln10_digits, ln10_int, Q); return c; }
	static const Int& ln10_P() { static const Int c = constant(ln10_digits, ln10_int, P); return c; }
	static const Int& ln2_Q()  { static const Int c = constant(ln2_digits, ln2_int, Q); return c; }
	static const Int& ln2_P()  { static const Int c = constant(ln2_digits, ln2_int, P); return c; }
	static const Int& ln1p(unsigned i) {
		static const std::array<Int, 10> table = [] {
			std::array<Int, 10> t{};
			t[0] = Int(0);
			for (unsigned k = 1; k < 10; ++k) t[k] = constant(ln1p_table[k], 0, P);
			return t;
		}();
		return table[i];
	}

	// a significand blockbinary of any width and limb type, as an Int
	template<typename Sig>
	static Int from(const Sig& sig) {
		Int r(0);
		for (unsigned i = 0; i < Sig::nbits; ++i) if (sig.at(i)) r.setbit(i, true);
		return r;
	}

	// N 10^s, truncated when s < 0; inexact is set when nonzero digits were dropped
	static Int scale(const Int& N, int s, bool& inexact) {
		inexact = false;
		if (s >= 0) return N * p10(static_cast<unsigned>(s));
		if (static_cast<unsigned>(-s) > digits) { inexact = !N.iszero(); return Int(0); }
		const Int& d = p10(static_cast<unsigned>(-s));
		inexact = !(N % d).iszero();
		return N / d;
	}

	// a fixed-point product and quotient of nonnegative values, truncated
	static Int mul(const Int& a, const Int& b) { return (a * b) / S(); }
	static Int div(const Int& a, const Int& b) { return (a * S()) / b; }

	//////////////////////////////////////////////////////////////////////////////////////
	// log(m) for m = M 10^-P in [1, 10): the value and its error bound, in units of 10^-P
	static Int log_mantissa(Int M, unsigned long long eM, unsigned long long& err) {
		const Int two(2), ten(10);
		unsigned j = 0;
		while (!(M < two * S())) { M = M / two; ++j; }          // [1, 2): each halving keeps eM <= 2
		if (j > 0) eM = 2;
		const unsigned i = static_cast<unsigned>(static_cast<long long>(((M - S()) * ten) / S()));
		const Int C = S() + Int(static_cast<long long>(i)) * p10(P - 1);   // 1 + i/10, exact
		const Int T = div(M, C);                                 // t in [1, 1.1): error eM + 1
		const Int Z = ((T - S()) * S()) / (T + S());             // z <= 0.0477: error <= eM + 2
		const Int Z2 = mul(Z, Z);                                // error <= 2
		Int A(Z), pw(Z);
		unsigned long long nterms = 0;
		for (long long n = 3; ; n += 2) {
			pw = mul(pw, Z2);                                    // error <= 2
			const Int term = pw / Int(n);
			if (term.iszero()) break;
			A += term;
			++nterms;
		}
		// A: Z's error, 2 per term, and the tail below one unit; log(t) = 2A, plus the constants
		err = 2 * (eM + 2 + 2 * nterms + 3) + j + 1;
		return two * A + Int(static_cast<long long>(j)) * ln2_P() + ln1p(i);
	}

	// log(x), x = N 10^q > 0 not in (0.9, 1.1): |log(x)| >= 0.095, the magnitude and its sign
	static Int log(const Int& N, int q, bool& neg, unsigned long long& err) {
		const unsigned nd = count_digits(N);
		const long long k = static_cast<long long>(q) + nd - 1;      // x = m 10^k, m in [1, 10)
		bool inexact{ false };
		const Int M = scale(N, static_cast<int>(P) - static_cast<int>(nd - 1), inexact);
		unsigned long long eM = inexact ? 1 : 0;
		const Int L = log_mantissa(M, eM, err);
		const unsigned long long ak = static_cast<unsigned long long>(k < 0 ? -k : k);
		const Int K = (Int(static_cast<long long>(ak)) * ln10_Q()) / p10(7);   // |k| ln(10): error <= 2
		err += 2;
		neg = (k < 0);
		return neg ? K - L : K + L;      // |k| ln(10) > log(m) when k < 0
	}

	// the factor F with log1p(x) = x F, for |x| < 0.1, x = (-1)^neg N 10^q; F near 1
	static Int log1p_factor(const Int& N, int q, bool neg, unsigned long long& err) {
		bool inexact{ false };
		const Int X = scale(N, q + static_cast<int>(P), inexact);   // |x|: error <= 1
		const Int two(2);
		const Int D = neg ? two * S() - X : two * S() + X;          // 2 + x
		const Int R = div(S(), D);                                  // 1/(2 + x), near 0.5: error <= 2
		const Int Z = mul(X, R);                                    // |z| <= 0.053: error <= 2
		const Int Z2 = mul(Z, Z);                                   // error <= 2
		Int A(S()), pw(S());
		unsigned long long nterms = 0;
		for (long long n = 3; ; n += 2) {
			pw = mul(pw, Z2);
			const Int term = pw / Int(n);
			if (term.iszero()) break;
			A += term;
			++nterms;
		}
		err = 2 * nterms + 8 + 2 * (2 + nterms);                    // F = 2 R A: R's error and A's
		return (two * R * A) / S();
	}

	// the factor G with expm1(x) = x G, for |x| < 0.1; G near 1
	static Int expm1_factor(const Int& N, int q, bool neg, unsigned long long& err) {
		bool inexact{ false };
		const Int X = scale(N, q + static_cast<int>(P), inexact);
		Int pos(S()), negsum(0), t(S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = (t * X) / (S() * Int(n + 1));                       // x^n / (n + 1)!
			if (t.iszero()) break;
			if (neg && (n & 1)) negsum += t; else pos += t;
			++nterms;
		}
		err = 2 * nterms + 4;
		return pos - negsum;
	}

	// exp(y) for y = (-1)^neg Y 10^-P, |y| <= 1.2: the value E, in [0.3, 3.4], and its error
	static Int exp_core(const Int& Y, bool neg, unsigned long long eY, unsigned long long& err) {
		const Int U = Y / Int(256);                                 // error <= eY/256 + 1
		Int E(S()), t(S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = (t * U) / (S() * Int(n));
			if (t.iszero()) break;
			E += t;
			++nterms;
		}
		// the 8 squarings double the relative error each time, plus a unit, and E <= 3.4
		const unsigned long long e0 = 2 * nterms + eY / 256 + 3;
		for (int s = 0; s < 8; ++s) E = mul(E, E);
		err = 900 * (e0 + 1);
		if (neg) { E = (S() * S()) / E; err += 1; }                 // 1/E <= 1 <= E keeps the bound
		return E;
	}

	// exp(a) for a = (-1)^neg A 10^-Q with error eA (units of 10^-Q): E 10^-P 10^k
	static Int exp_reduced(const Int& A, bool neg, unsigned long long eA, long long& k, unsigned long long& err) {
		const Int& L = ln10_Q();
		const long long kk = static_cast<long long>((A + L / Int(2)) / L);   // nearest multiple of ln(10)
		const Int KL = Int(kk) * L;
		bool yneg = false;
		Int YQ;
		if (A < KL) { YQ = KL - A; yneg = true; } else { YQ = A - KL; }
		const unsigned long long eYQ = eA + static_cast<unsigned long long>(kk) + 1;
		const Int Y = YQ / p10(7);
		const unsigned long long eY = eYQ / 10000000ull + 1;
		k = neg ? -kk : kk;
		return exp_core(Y, yneg != neg, eY, err);
	}
};

// floor(sqrt(n)) for n >= 0: the restoring square root, two bits of n per step, as
// dfloat::square_root takes it (#2172)
template<typename Int>
inline Int isqrt(const Int& n) {
	if (n.iszero()) return n;
	Int F(0), bit(0), rem(n);
	int top = static_cast<int>(Int::nbits) - 2;                      // the sign bit stays clear
	while (top >= 0 && !rem.test(static_cast<unsigned>(top))) --top;
	bit.setbit(static_cast<unsigned>(top) & ~1u);
	while (!bit.iszero()) {
		const Int trial = F + bit;
		if (!(rem < trial)) { rem -= trial; F >>= 1; F += bit; }
		else F >>= 1;
		bit >>= 2;
	}
	return F;
}

// An integer of at least D decimal digits, for the exact computations of fmod, remainder, hypot
// and pow's integer powers, which do not use the fixed-point engine (#2172)
template<unsigned D>
using decimal_int = blockbinary<((D * 3322u) / 1000u + 64u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;

// 10^n as an Int
template<typename Int>
inline Int pow10_of(unsigned n) {
	Int r(1);
	const Int ten(10);
	for (unsigned i = 0; i < n; ++i) r *= ten;
	return r;
}

// the number of decimal digits of v > 0 (0 for v = 0)
template<typename Int>
inline unsigned digits_of(const Int& v) {
	unsigned d = 0;
	Int t(v);
	const Int ten(10);
	while (!t.iszero()) { t /= ten; ++d; }
	return d;
}

// 10^g mod m for m > 0, by squaring: g can be a whole exponent range, 10^g is never formed.
// Int must hold m^2.
template<typename Int>
inline Int pow10_mod(unsigned long long g, const Int& m) {
	Int r(1), b(10);
	r = r % m;
	b = b % m;
	while (g > 0) {
		if (g & 1u) r = (r * b) % m;
		b = (b * b) % m;
		g >>= 1;
	}
	return r;
}

// strip the trailing zeros of N, adding them to q
template<typename Int>
inline void strip(Int& N, int& q) {
	const Int ten(10);
	if (N.iszero()) return;
	while ((N % ten).iszero()) { N /= ten; ++q; }
}

// Round (-1)^neg V 10^e to the dfloat: V is first cut to ndigits + 2 digits, the dropped digits
// kept as a sticky bit, and then rounded once by the dfloat's own rounding.
template<typename Dfloat, typename Int>
inline Dfloat round_to(bool neg, int e, Int V) {
	const Int ten(10);
	const unsigned keep = Dfloat::ndigits + 2;
	unsigned d = 0;                                  // digits past keep, with p = 10^d
	Int p(1), bound(1);
	for (unsigned i = 0; i < keep; ++i) bound *= ten;
	while (!(V < bound)) { bound *= ten; p *= ten; ++d; }
	bool sticky = false;
	if (d > 0) {
		sticky = !(V % p).iszero();
		V /= p;
		e += static_cast<int>(d);
	}
	typename Dfloat::wide_significand_t w(0);
	for (unsigned i = 0; i < Int::nbits && i < Dfloat::wide_significand_t::nbits - 1; ++i) if (V.at(i)) w.setbit(i, true);
	Dfloat r;
	r.round_to_nearest(neg, e, w, sticky);
	return r;
}

// the result for a NaN argument: a quiet NaN, also for a signaling one
template<typename Dfloat>
inline Dfloat quiet_nan() {
	Dfloat r;
	r.setnan(NAN_TYPE_QUIET);
	return r;
}

// the significand of a dfloat as an engine integer, with its sign and exponent
template<typename Eng, typename Dfloat>
inline typename Eng::Int significand_of(const Dfloat& x, bool& s, int& q) {
	typename Dfloat::significand_t sig;
	x.unpack(s, q, sig);
	return Eng::from(sig);
}

// Ziv's test: the exact result lies strictly inside (V - err, V + err), times 10^e
template<typename Dfloat, typename Int>
inline bool decide(Dfloat& r, bool neg, int e, const Int& V, const Int& err, bool last) {
	if (last) { r = round_to<Dfloat>(neg, e, V); return true; }
	if (!(err < V)) return false;
	const Dfloat lo = round_to<Dfloat>(neg, e, V - err);
	const Dfloat hi = round_to<Dfloat>(neg, e, V + err);
	if (!(lo == hi)) return false;
	r = lo;
	return true;
}

// Evaluate at P = ndigits + 16, and again at the wider precision when that is not decided.  A
// decided evaluation is correctly rounded: its error bound proves it.  The second evaluation, at
// 2 ndigits + 40, is rounded as it is, without a test, so it is correctly rounded unless the exact
// result lies within about 10^-(2 ndigits + 30) of a rounding midpoint.  That is a bound on how
// close a result must be to round wrongly, not a proof that no argument comes that close; the
// exact cases the kernels know of (an exact result, or an exact midpoint such as a ratio in
// atan2) are produced or steered exactly before this point.  Up to 85 digits 2 ndigits + 40 fits
// max_precision.  From 86 to 194 digits the second evaluation is capped at max_precision, with
// only 210 - ndigits guard digits, so an argument built to land within that of a midpoint
// (cos(1e-75 + 1e-224) in 150 digits) can round the wrong way.  A
// dfloat wider than max_precision - 16 digits (195 or more) is evaluated once at max_precision
// and rounded as it is: about 200 correct digits, not correct rounding.
// A test hook: true skips the first evaluation, so a regression test can run its golden values
// through the second one, which otherwise runs only when the first cannot decide (#2204).  Never
// set it outside a test.
inline bool ziv_last_pass_only = false;

template<typename Dfloat, typename Kernel>
inline Dfloat ziv(const Kernel& kernel) {
	constexpr unsigned n = Dfloat::ndigits;
	Dfloat r;
	if constexpr (n + 16 > max_precision) {
		kernel.template operator()<max_precision>(r, true);
	}
	else {
		constexpr unsigned P1 = n + 16;
		constexpr unsigned P2 = (2 * n + 40 < max_precision) ? 2 * n + 40 : max_precision;
		if (!ziv_last_pass_only && kernel.template operator()<P1>(r, false)) return r;
		kernel.template operator()<P2>(r, true);
	}
	return r;
}

}}} // namespace sw::universal::dfloat_kernel
