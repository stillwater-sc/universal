#pragma once
// decimal_erf_gamma_kernel.hpp: decimal-native kernels for the dfloat error and gamma functions (#2173)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The kernels return an integer V and a bound on its error, read as V 10^e, for the Ziv test of
// decimal_kernel.hpp.  They work on decimal integers wider than the exp/log engine's, since erf
// cancels and the Stirling coefficients are long.
//
// erf, erfc for x^2 < 2.3 (P + 3): erf(x) = x (2/sqrt(pi)) sum (-1)^n x^(2n) / (n! (2n + 1)), with x
//   exact, so erf keeps its relative accuracy for any tiny x.  The terms grow to e^(x^2) before they
//   cancel, and 1 - erf cancels again, so the series runs at W = P + (k + 1) c + 30 digits,
//   c >= log10(e^(x^2)) + 1, chosen from x at run time.  2/sqrt(pi) = sqrt(2 (2/pi)) comes from the
//   stored digits of 2/pi, to any W.
// erfc for x^2 >= 2.3 (P + 3): the asymptotic series e^(-x^2) / (x sqrt(pi)) sum (-1)^n (2n - 1)!! /
//   (2x^2)^n, whose smallest term is below 10^-(P + 3) there; e^(-x^2) from the exp kernel on the
//   decimal exponent, so erfc keeps its relative accuracy until the dfloat's own underflow.
// lgamma for x > 0: Stirling, (z - 1/2) ln z - z + ln(2 pi)/2 + sum_k c_k / z^(2k - 1), with the 60
//   coefficients c_k = B_2k / (2k (2k - 1)) stored as exact fractions, after shifting x up to
//   z = x + s >= Z0, where 60 terms leave a remainder below 10^-(P + 3); the shift subtracts
//   ln(x (x + 1) ... (x + s - 1)), a product of exact decimals.
// For x < 0 both gamma functions use the reflection Gamma(x) Gamma(1 - x) = pi / sin(pi x), with
//   sin(pi x) from the exact distance of x to the nearest integer.
#include <cerrno>
#include <cstdint>
#include <array>
#include <universal/number/dfloat/math/decimal_kernel.hpp>
#include <universal/number/dfloat/math/decimal_trig_kernel.hpp>

namespace sw { namespace universal { namespace dfloat_kernel {

// c_k = B_2k / (2k (2k - 1)), k = 1..60, exact: the Stirling series of lgamma
inline constexpr const char* stirling_num[60] = {
	"1",
	"-1",
	"1",
	"-1",
	"1",
	"-691",
	"1",
	"-3617",
	"43867",
	"-174611",
	"77683",
	"-236364091",
	"657931",
	"-3392780147",
	"1723168255201",
	"-7709321041217",
	"151628697551",
	"-26315271553053477373",
	"154210205991661",
	"-261082718496449122051",
	"1520097643918070802691",
	"-2530297234481911294093",
	"25932657025822267968607",
	"-5609403368997817686249127547",
	"19802288209643185928499101",
	"-61628132164268458257532691681",
	"29149963634884862421418123812691",
	"-354198989901889536240773677094747",
	"2913228046513104891794716413587449",
	"-1215233140483755572040304994079820246041491",
	"396793078518930920708162576045270521",
	"-106783830147866529886385444979142647942017",
	"133872729284212332186510857141084758385627191",
	"-4633713579924631067171126424027918014373353",
	"43010895638096200108659330496510205957469661721",
	"-5827954961669944110438277244641067365282488301844260429",
	"923038305114085622008920911661422572613197507651",
	"-1297636253996598563562484002136063152861329885729779",
	"31911258890415448330398387349964774884015336567107729499",
	"-4603784299479457646935574969019046849794257872751288919656867",
	"40902784126466971629833036824055363419700878721225693045893",
	"-2024576195935290360231131160111731009989917391198090877281083932477",
	"15365456265527410548229019707587476657623969457055556552604581",
	"-119220589879456137090501038547210167576886388688366240390629080961277",
	"235811455804216559976824670249843016755050989933929423246309043145584507",
	"-56329823835110327303888166458198989115623542770410223609709405514345489",
	"25974761842122222757602163391770238382095923727716949392259895857120201",
	"-211600449597266513097597728109824233673043954389060234150638733420050668349987259",
	"1385882870875622359674512602987828685864126443438867092021917576530468307311",
	"-94598037819122125295227433069493721872702841533066936133385696204311395415197247711",
	"188471730050641592837824751889190692675989246891336320628176617710991854755098715223",
	"-24579510104910000868238719445859559590091508159867133717469497704834582181965363171081",
	"686300059860705932229279625501762776777949030954371510168505969401544903271437780124017",
	"-3469342247847828789552088659323852541399766785760491146870005891371501266319724897592306597338057",
	"1529198588096948578449626849344869500105750482682461581336718774151959521253917155995586043503",
	"-378697086022157101907513887812166002063307357027501413778826918240138108073553645052397314793228587",
	"1144096437861534912279513741402789025037955614688991124252953163943873972854452297416009927292771",
	"-10674272985235964721121153725304876443758763036701029111913932611069274397399033388668558606750163871",
	"6219713897791747653134697484501440791264514594588122106797617638583296356708584099819860616178255861",
	"-51507486535079109061843996857849983274095170353262675213092869167199297474922985358811329367077682677803282070131" };
inline constexpr const char* stirling_den[60] = {
	"12",
	"360",
	"1260",
	"1680",
	"1188",
	"360360",
	"156",
	"122400",
	"244188",
	"125400",
	"5796",
	"1506960",
	"300",
	"93960",
	"2492028",
	"505920",
	"396",
	"2418179400",
	"444",
	"21106800",
	"3109932",
	"118680",
	"25380",
	"104700960",
	"6468",
	"324360",
	"2283876",
	"382800",
	"40356",
	"201025024200",
	"732",
	"2056320",
	"25241580",
	"8040",
	"646668",
	"716195647440",
	"876",
	"9000",
	"1532916",
	"1453663200",
	"80676",
	"23734849320",
	"1020",
	"42741360",
	"435933036",
	"513240",
	"1116",
	"41056142400",
	"1164",
	"329967000",
	"2621556",
	"1310160",
	"134820",
	"2417419400760",
	"3640164",
	"2968175520",
	"28476",
	"814200",
	"1404",
	"33247494680400" };
// |c_61| < 10^102: the remainder after 60 terms is below 10^102 / z^121
inline constexpr int stirling_tail_exp10 = 102;
// ln(2 pi) / 2
inline constexpr char half_ln_2pi_digits[] =
	"9189385332046727417803297364056176398613974736377834128171515404827656"
	"9592726039769474329863595419762200564662463433744636686288184079357215"
	"5875915222681393603560742547358669046395905991380805630163234873094627"
	"37462551825169";
inline constexpr unsigned half_ln_2pi_int = 0;

// A call to this function stops a constant evaluation at once.  blockbinary is constexpr, so a
// compiler tries to constant-initialize every static below at compile time, and it would run
// the coefficient parsing, the square roots and the shift search in its constant evaluator,
// for every instantiation, before giving up: these tables are built at run time, once.
inline bool runtime_only() noexcept { return true; }

// a nonnegative integer in another blockbinary width (the value must fit)
template<typename To, typename From>
inline To recast(const From& v) {
	To r(0);
	for (unsigned i = 0; i < From::nbits && i < To::nbits; ++i) if (v.at(i)) r.setbit(i, true);
	return r;
}

// 10^n for an Int of any width, from a table built once (on the heap, never freed, like the
// engine's: it outlives every static object)
template<typename Int>
inline const Int& p10_cached(unsigned n) {
	static constexpr unsigned top = Int::nbits * 30103u / 100000u - 1;   // 10^top fits the signed Int
	static const Int* const table = [] {
		(void)runtime_only();
		Int* tb = new Int[top + 1];
		tb[0] = Int(1);
		const Int ten(10);
		for (unsigned i = 1; i <= top; ++i) tb[i] = tb[i - 1] * ten;
		return tb;
	}();
	return table[n <= top ? n : top];
}

// the number of decimal digits of v >= 0 (0 for v = 0), by bisection on the table
template<typename Int>
inline unsigned fast_digits(const Int& v) {
	static constexpr unsigned top = Int::nbits * 30103u / 100000u - 1;
	unsigned lo = 0, hi = top + 1;                                         // digits in [lo, hi]
	while (lo < hi) {
		const unsigned mid = (lo + hi) / 2;                                // v < 10^mid?
		if (v < p10_cached<Int>(mid)) hi = mid; else lo = mid + 1;
	}
	return lo;
}

// Ziv's test for a V and err in a wide Int: both are cut to ndigits + 30 digits first, keeping a
// sticky digit, so the rounding works on a short integer.  At the scale 10^(d - 1), the center is
// V' = 10 floor(V / 10^d), plus 1 when anything was dropped: it can sit up to 9 units from the
// exact center.  err' = floor(err / 10^(d - 1)) + 10 covers that displacement and the remainder
// of the division, so the cut interval contains the exact one and every midpoint it straddles.
template<typename Dfloat, typename Int>
inline bool decide_wide(Dfloat& r, bool neg, int e, const Int& V, const Int& err, bool last) {
	using Small = decimal_int<Dfloat::ndigits + 72>;
	constexpr unsigned keep = Dfloat::ndigits + 30;
	if (V.isneg() || V.iszero()) return decide(r, neg, e, recast<Small>(V), recast<Small>(err), last);
	const unsigned dv = fast_digits(V);
	if (dv <= keep) {
		if (fast_digits(err) > keep + 2) return last ? decide(r, neg, e, recast<Small>(V), Small(0), true) : false;
		return decide(r, neg, e, recast<Small>(V), recast<Small>(err), last);
	}
	const unsigned d = dv - keep;
	const Int& p = p10_cached<Int>(d);
	Int Vc = V / p;
	const bool sticky = !(V - Vc * p).iszero();
	Vc = Vc * Int(10) + Int(sticky ? 1 : 0);
	const Int ec = err / p10_cached<Int>(d - 1) + Int(10);
	if (fast_digits(ec) > keep + 2) return last ? decide(r, neg, e + static_cast<int>(d) - 1, recast<Small>(Vc), Small(0), true) : false;
	return decide(r, neg, e + static_cast<int>(d) - 1, recast<Small>(Vc), recast<Small>(ec), last);
}

// N 10^s for an Int of any width, truncated when s < 0
template<typename Int>
inline Int scale_any(const Int& N, int s, bool& inexact) {
	inexact = false;
	if (s >= 0) return N * p10_cached<Int>(static_cast<unsigned>(s));
	const unsigned d = static_cast<unsigned>(-s);
	if (d > fast_digits(N)) { inexact = !N.iszero(); return Int(0); }
	const Int p = p10_cached<Int>(d);
	inexact = !(N % p).iszero();
	return N / p;
}

// a decimal digit string as an Int, with its sign
template<typename Int>
inline Int from_digits(const char* s, bool& neg) {
	neg = (*s == '-');
	if (neg) ++s;
	Int r(0);
	const Int ten(10);
	for (; *s; ++s) r = r * ten + Int(static_cast<long long>(*s - '0'));
	return r;
}

// the first n fraction digits of 2/pi as an Int
template<typename Int>
inline Int two_over_pi_prefix(unsigned n) {
	Int D(0);
	const Int billion(1000000000), ten(10);
	unsigned j = 0;
	for (; j + 9 <= n; j += 9) {
		long long chunk = 0;
		for (unsigned t = 0; t < 9; ++t) chunk = chunk * 10 + (two_over_pi_digits[j + t] - '0');
		D = D * billion + Int(chunk);
	}
	for (; j < n; ++j) D = D * ten + Int(static_cast<long long>(two_over_pi_digits[j] - '0'));
	return D;
}

// 2/sqrt(pi) 10^W = sqrt(2 (2/pi) 10^(2W)), within 2 units: computed once at Wmax, cut to W
template<typename Int, unsigned Wmax>
inline Int two_over_sqrt_pi(unsigned W) {
	static const Int c = (runtime_only(), isqrt(Int(2) * two_over_pi_prefix<Int>(2 * Wmax)));
	return c / p10_cached<Int>(Wmax - W);
}

// erf(x) = x G 10^-W, for x = N 10^q with x^2 < 2.3 (P + 3) + 1; k = 2 when 1 - erf(x) is wanted,
// which cancels c more digits.  X is |x| 10^W (an error eX), G the factor with its error eG.
template<unsigned P, unsigned ND>
struct erf_series {
	// x^2 < L1 = 2.3026 (P + 3) + 1, so c <= 0.4343 L1 + 2 and W <= P + 3 c + 30.  The widest values
	// are t x^2 (2 W + c + 2 digits), the 2 Wmax digits of 2/pi under 2/sqrt(pi), and N^2.
	using Int = decimal_int<9 * P + 2 * ND + 120>;
	static constexpr unsigned L1 = static_cast<unsigned>((static_cast<unsigned long long>(P) + 3) * 2302585093ull / 1000000000ull) + 1;
	static constexpr unsigned Wmax = P + 3 * (L1 * 4343 / 10000 + 2) + 30;
	Int G, eG, X, eX, SP;
	unsigned W{ 0 };

	template<typename EInt>
	void evaluate(const EInt& N0, int q, unsigned k) {
		const Int N = recast<Int>(N0);
		bool inexact{ false };
		// c >= log10(e^(x^2)) + 1 from x^2 rounded up
		const Int N2 = N * N;
		long long x2c = 1;
		const int s2 = 2 * q;
		if (s2 >= 0) x2c = static_cast<long long>(N2 * p10_cached<Int>(static_cast<unsigned>(s2))) + 1;
		else if (static_cast<unsigned>(-s2) <= fast_digits(N2)) x2c = static_cast<long long>(scale_any(N2, s2, inexact)) + 1;
		const unsigned c = static_cast<unsigned>(x2c * 4343 / 10000) + 2;
		W = P + (k + 1) * c + 30;                                         // at most Wmax
		SP = p10_cached<Int>(W);
		X = scale_any(N, q + static_cast<int>(W), inexact);
		eX = Int(inexact ? 1 : 0);
		const Int X2 = (X * X) / SP;
		const Int eX2 = (Int(2) * X * eX) / SP + Int(2);
		Int pos(SP), negsum(0), t(SP);
		long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = ((t * X2) / SP) / Int(n);
			if (t.iszero()) break;
			const Int term = t / Int(2 * n + 1);
			if (n & 1) negsum += term; else pos += term;
			++nterms;
		}
		const Int F = pos - negsum;
		// each term's error grows by at most the largest ratio of terms, e^(x^2) < B = 10^c, from
		// 2 units and the error of x^2 per step
		const Int B = p10_cached<Int>(c);
		const Int T(nterms + 1);
		const Int eF = T * T * (Int(2) + (eX2 + Int(1)) * B) * B + T + Int(2);
		const Int C = two_over_sqrt_pi<Int, Wmax>(W);
		G = (C * F) / SP;
		eG = (C * eF) / SP + Int(4);
	}
};

// erfc(x) for x = N 10^q with x^2 >= 2.3 (P + 3) and below the exp limit: V 10^e, with error err
template<typename Eng>
inline typename Eng::Int erfc_asymptotic(const typename Eng::Int& N, int q, int& e, typename Eng::Int& err) {
	using Int = typename Eng::Int;
	constexpr unsigned P = Eng::Q - 7;
	const Int& S = Eng::S();
	const Int N2 = N * N;
	bool inexact{ false };
	const Int A = Eng::scale(N2, 2 * q + static_cast<int>(Eng::Q), inexact);   // x^2 at Q
	long long k{ 0 };
	unsigned long long eE{ 0 };
	const Int E = Eng::exp_reduced(A, true, inexact ? 1 : 0, k, eE);          // e^(-x^2) = E 10^(k - P)
	const Int X2 = Eng::scale(N2, 2 * q + static_cast<int>(P), inexact);      // x^2 10^P
	const Int twoX2 = Int(2) * X2;
	Int pos(S), negsum(0), u(S);
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		const Int next = (u * Int(2 * n - 1) * S) / twoX2;
		if (next.iszero() || u < next) break;                               // below a unit, or past its smallest
		u = next;
		if (n & 1) negsum += u; else pos += u;
		++nterms;
	}
	const Int Sa = pos - negsum;                                           // in [1 - 1/(2x^2), 1]
	const unsigned long long ea = 2 * nterms + 3;
	// 1/sqrt(pi) 10^P: half of 2/sqrt(pi) from the digits of 2/pi
	static const Int C = (runtime_only(), isqrt(Int(2) * two_over_pi_prefix<Int>(2 * P)) / Int(2));
	const Int W2 = (((E * C) / S) * Sa) / S;                                // erfc x = W2 10^(k - P)
	const unsigned m = Eng::count_digits(N) + 2;
	const Int V = (W2 * Eng::p10(m)) / N;
	e = static_cast<int>(k) - static_cast<int>(P) - static_cast<int>(m) - q;
	err = (V * Int(static_cast<long long>(4 * eE + 2 * ea + 12))) / S + Int(3);
	return V;
}

// the shift target Z0: the smallest z with z^121 >= 10^(stirling_tail_exp10 + P + 3), so the
// Stirling remainder after 60 terms, below |c_61| / z^121, is under 10^-(P + 3)
template<unsigned P>
inline long long stirling_shift() {
	static const long long z0 = [] {
		(void)runtime_only();
		using Int = decimal_int<P + 700>;
		const Int bound = p10_cached<Int>(static_cast<unsigned>(stirling_tail_exp10) + P + 3);
		auto big_enough = [&](long long z) {
			Int r(1), b(z);
			unsigned e = 121;
			while (e > 0) { if (e & 1u) r *= b; b *= b; e >>= 1; }
			return !(r < bound);
		};
		long long lo = 2, hi = 100000;
		while (lo < hi) {
			const long long mid = (lo + hi) / 2;
			if (big_enough(mid)) hi = mid; else lo = mid + 1;
		}
		return lo;
	}();
	return z0;
}

// log of a positive v = M 10^em, M of at most P + 10 digits with a relative error below a unit at
// P + 10 digits: the fixed-point value to P digits, its sign and error
template<typename Eng, typename Int>
inline Int log_of(const Int& M, int em, bool& neg, Int& err) {
	using EInt = typename Eng::Int;
	constexpr int ip = static_cast<int>(Eng::Q) - 7;
	const Int S = p10_cached<Int>(static_cast<unsigned>(ip));
	const int top = em + static_cast<int>(fast_digits(M)) - 1;
	bool inexact{ false };
	if (top == -1 || top == 0) {
		const Int V = scale_any(M, em + ip, inexact);
		const Int lo = (S * Int(9)) / Int(10), hi = (S * Int(11)) / Int(10);
		if (lo < V && V < hi) {                                            // log1p of the difference
			Int D = V - S;
			neg = D.isneg();
			if (neg) D = -D;
			if (D.iszero()) { err = Int(2); return Int(0); }
			unsigned long long ef{ 0 };
			const Int F = recast<Int>(Eng::log1p_factor(recast<EInt>(D), -ip, neg, ef));
			err = (D * Int(static_cast<long long>(ef))) / S + Int(4);
			return (D * F) / S;
		}
	}
	unsigned long long el{ 0 };
	const EInt L = Eng::log(recast<EInt>(M), em, neg, el);
	err = Int(static_cast<long long>(el + 2));
	return recast<Int>(L);
}

// lgamma(x) for x = N 10^q > 0, |x| < 10^(P + ND + 10), to P fraction digits: the value, its sign
// and error.  ln(2 pi)/2 enters with its own error.
template<unsigned P, unsigned ND>
struct gamma_kernel {
	using Eng = engine<P, ND>;
	using EInt = typename Eng::Int;
	using Int = decimal_int<3 * P + 2 * ND + 300>;
	static constexpr unsigned K = P + 10;                                  // digits kept in the shift product

	static Int half_ln_2pi() { static const Int c = (runtime_only(), recast<Int>(Eng::constant(half_ln_2pi_digits, half_ln_2pi_int, P))); return c; }

	// the Stirling coefficients c_k = num / den, parsed once
	struct coefficient { Int num, den; bool neg; };
	static const std::array<coefficient, 60>& stirling() {
		static const std::array<coefficient, 60> table = [] {
			(void)runtime_only();
			std::array<coefficient, 60> tb{};
			for (unsigned i = 0; i < 60; ++i) {
				bool dneg{ false };
				tb[i].num = from_digits<Int>(stirling_num[i], tb[i].neg);
				tb[i].den = from_digits<Int>(stirling_den[i], dneg);
			}
			return tb;
		}();
		return table;
	}

	// cut M to K digits, adding the dropped digits to em
	static void trim(Int& M, int& em) {
		const unsigned d = fast_digits(M);
		if (d > K) { M /= p10_cached<Int>(d - K); em += static_cast<int>(d - K); }
	}

	static Int lgamma(const EInt& N0, int q, bool& neg, Int& err) {
		const Int S = p10_cached<Int>(P);
		const Int N = recast<Int>(N0);
		const int top = q + static_cast<int>(fast_digits(N)) - 1;
		const long long Z0 = stirling_shift<P>();
		bool inexact{ false };
		long long xi = Z0;                                                 // floor(x), or Z0 when larger
		if (top < 9) xi = static_cast<long long>(scale_any(N, q, inexact));
		const long long s = (xi >= Z0) ? 0 : Z0 - xi;
		// z = x + s, at P fraction digits
		Int Zf = scale_any(N, q + static_cast<int>(P), inexact) + Int(s) * S;
		Int eZ(inexact ? 1 : 0);
		// ln z
		bool lneg{ false };
		unsigned long long el{ 0 };
		Int Lz;
		if (s == 0) Lz = recast<Int>(Eng::log(N0, q, lneg, el));
		else Lz = recast<Int>(Eng::log(recast<EInt>(Zf), -static_cast<int>(P), lneg, el));
		Int eLz(static_cast<long long>(el + 1));
		// (z - 1/2) ln z - z
		Int main = ((Zf - S / Int(2)) * Lz) / S - Zf;
		Int eMain = (Zf * eLz) / S + (Lz * eZ) / S + eZ + Int(3);
		// the Stirling sum, terms c_k / z^(2k - 1).  pw = z^-(2k - 1) is cut to a unit, and that unit is
		// multiplied by c_k, up to 10^113: so the sum runs GB = 125 digits past P, where (k + 1) |c_k|
		// units, summed over the 60 terms, stay below 10^117 units, a hundred-millionth of a unit at P
		constexpr unsigned GB = 125;
		const Int& S2 = p10_cached<Int>(P + GB);
		const Int Zinv = (S2 * S2) / (Zf * p10_cached<Int>(GB));
		const Int Zi2 = (Zinv * Zinv) / S2;
		Int pw = Zinv, pos(0), negsum(0);
		for (const coefficient& c : stirling()) {
			if (pw.iszero()) break;
			const Int term = (pw * c.num) / c.den;
			if (c.neg) negsum += term; else pos += term;
			pw = (pw * Zi2) / S2;
		}
		const Int& pG = p10_cached<Int>(GB);
		Int L = main + half_ln_2pi() + pos / pG - negsum / pG;
		err = eMain + Int(6);
		if (s > 0) {
			// minus ln(x (x + 1) ... (x + s - 1)): each factor an exact decimal, the product cut to K digits
			Int M = N;
			int em = q;
			trim(M, em);
			long long cuts = 1;
			for (long long i = 1; i < s; ++i) {
				Int Fct;
				int ef = 0;
				if (q >= 0) Fct = N * p10_cached<Int>(static_cast<unsigned>(q)) + Int(i);
				else if (static_cast<unsigned>(-q) <= K + ND + 5) { Fct = N + Int(i) * p10_cached<Int>(static_cast<unsigned>(-q)); ef = q; }
				else Fct = Int(i);                                         // x below 10^-(K + ND): x + i is i to K digits
				M *= Fct;
				em += ef;
				trim(M, em);
				++cuts;
			}
			bool pneg{ false };
			Int eP;
			const Int Lp = log_of<Eng>(M, em, pneg, eP);
			L = pneg ? L + Lp : L - Lp;
			err += eP + Int(cuts / 100000000 + 2);
		}
		neg = L.isneg();
		if (neg) L = -L;
		return L;
	}

	// |x| = N 10^q below 10^-(P + 2), N of at most ND digits: 10^-q is past the engine's powers of
	// ten, the nearest integer is 0, and 1 + |x| differs from 1 by less than 10^-(P + 2)
	static bool tiny_argument(int q) { return -q > static_cast<int>(P + ND + 2); }

	// sin(pi x) for x = -(N 10^q) < 0, q < 0, x not an integer: Sv 10^es with a relative error of
	// eS units of Sv, and its sign
	static EInt sin_pi(const EInt& N, int q, int& es, EInt& eS, bool& neg) {
		const unsigned m = static_cast<unsigned>(-q);
		const EInt piQ = EInt(2) * pi_half_Q<Eng>();                        // pi to Q digits, error <= 2
		EInt D(N);
		bool use_cos = false;
		if (!tiny_argument(q)) {
			const EInt& pm = Eng::p10(m);
			const EInt n = N / pm;                                         // floor(|x|)
			EInt f = N - n * pm;                                           // the fraction, f 10^-m
			bool up = false;
			long long nn = static_cast<long long>(n % EInt(2));
			if (pm < EInt(2) * f) { f = pm - f; up = true; nn ^= 1; }      // |x| = nn -+ d, d <= 1/2
			// sin(pi |x|) = (-1)^nn (up ? -1 : 1) sin(pi d), sin(pi x) = -sin(pi |x|)
			neg = !((nn != 0) != up);
			use_cos = (pm < EInt(4) * f);                                  // d > 1/4: cos(pi (1/2 - d))
			D = use_cos ? pm / EInt(2) - f : f;                            // exact, m >= 1
		}
		else neg = true;                                                   // |x| < 10^-(P + 2): d = |x|, sin(pi x) < 0
		// r = pi D 10^-m: R of P + 12 digits
		EInt R = D * piQ;
		int qR = q - static_cast<int>(Eng::Q);
		const unsigned nR = Eng::count_digits(R);
		EInt eR = EInt(2) * D + EInt(2);
		if (nR > P + 12) {
			const unsigned cut = nR - (P + 12);
			const EInt& pc = Eng::p10(cut);
			eR = (EInt(2) * D) / pc + EInt(2);
			R /= pc;
			qR += static_cast<int>(cut);
		}
		EInt Sf, C;
		unsigned long long esf{ 0 }, ec{ 0 };
		sin_cos_series<Eng>(R, qR, Sf, esf, C, ec);
		if (use_cos) { es = -static_cast<int>(P); eS = EInt(static_cast<long long>(ec)); return C; }
		es = qR - static_cast<int>(P);
		eS = R * EInt(static_cast<long long>(esf)) + eR * Eng::S();
		return R * Sf;
	}
};

}}} // namespace sw::universal::dfloat_kernel
