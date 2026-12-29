// accumulator_protocol.cpp: the quire as a pluggable super-accumulator
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The accumulator_* free functions let a linear-algebra library (MTL5's
// mtl::math::accumulator_traits) accumulate in a quire without either library
// including the other. The library finds them by argument-dependent lookup, so
// these tests call them the same way: unqualified, from outside sw::universal.
//
// Relates to stillwater-sc/mtl5#582
#include <universal/utility/directives.hpp>
#include <cmath>
#include <concepts>
#include <initializer_list>
#include <limits>
#include <utility>
#include <type_traits>
#include <universal/number/posit/posit.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/number/bposit/fdp.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/cfloat/fdp.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/lns/fdp.hpp>
#include <universal/number/dbns/dbns.hpp>
#include <universal/number/dbns/fdp.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/quire/quire.hpp>
#include <universal/verification/test_suite.hpp>

namespace client {

// The protocol as a client library checks it (MTL5's adl_accumulator).
template<typename Acc, typename Value>
concept adl_accumulator = requires(Acc& a, const Acc& ca, const Value& v) {
	accumulator_clear(a);
	accumulator_assign(a, v);
	accumulator_add_product(a, v, v);
	{ accumulator_value(ca, std::type_identity<Value>{}) } -> std::convertible_to<Value>;
};

template<typename Acc>
concept has_merge = requires(Acc& a, const Acc& b) { accumulator_merge(a, b); };

// Each operation through the protocol, for one element type. `big` is a power
// of two, so it's exact in every number system here; for the floating and
// tapered types the spacing at `big` exceeds 1, so 1 + big - big loses the 1
// unless the sum is exact.
template<typename Scalar>
int VerifyAccumulatorProtocol(double big, bool cancels, const std::string& tag) {
	using sw::universal::quire;
	using Quire = quire<Scalar>;
	int nrOfFailedTestCases = 0;

	static_assert(adl_accumulator<Quire, Scalar>);
	static_assert(has_merge<Quire>);

	const Scalar one(1), b(big), mb(-big);

	// clear / assign / value
	Quire q;
	accumulator_assign(q, Scalar(0.75));
	if (accumulator_value(q, std::type_identity<Scalar>{}) != Scalar(0.75)) {
		std::cerr << "FAIL: " << tag << " assign/value round trip\n";
		++nrOfFailedTestCases;
	}
	// to bool: a nonzero sum is true, also below 1 (CodeRabbit on #2208)
	if (!accumulator_value(q, std::type_identity<bool>{})) {
		std::cerr << "FAIL: " << tag << " value<bool> of 0.75 is false\n";
		++nrOfFailedTestCases;
	}
	accumulator_clear(q);
	if (!q.iszero()) {
		std::cerr << "FAIL: " << tag << " clear\n";
		++nrOfFailedTestCases;
	}
	if (accumulator_value(q, std::type_identity<bool>{})) {
		std::cerr << "FAIL: " << tag << " value<bool> of 0 is true\n";
		++nrOfFailedTestCases;
	}

	// add_product: 1*1 + big*1 + (-big)*1 is exactly 1
	accumulator_assign(q, one);
	accumulator_add_product(q, b, one);
	accumulator_add_product(q, mb, one);
	if (accumulator_value(q, std::type_identity<Scalar>{}) != one) {
		std::cerr << "FAIL: " << tag << " exact cancellation: got "
		          << accumulator_value(q, std::type_identity<Scalar>{}) << '\n';
		++nrOfFailedTestCases;
	}
	if (accumulator_value(q, std::type_identity<double>{}) != 1.0) {
		std::cerr << "FAIL: " << tag << " value<double>\n";
		++nrOfFailedTestCases;
	}
	// ...which the element arithmetic alone does not deliver
	if (cancels && Scalar((one + b) + mb) == one) {
		std::cerr << "FAIL: " << tag << " fixture does not cancel in element arithmetic\n";
		++nrOfFailedTestCases;
	}

	// merge: the same sum split across two partial quires
	Quire lo, hi;
	accumulator_clear(lo);
	accumulator_clear(hi);
	accumulator_add_product(lo, one, one);
	accumulator_add_product(lo, b, one);
	accumulator_add_product(hi, mb, one);
	accumulator_merge(lo, hi);
	if (accumulator_value(lo, std::type_identity<Scalar>{}) != one) {
		std::cerr << "FAIL: " << tag << " merge\n";
		++nrOfFailedTestCases;
	}
	return nrOfFailedTestCases;
}

// The functions accept only the quire's own element type, so they can't claim
// an unrelated accumulator. The native quires get the protocol from
// native/fdp.hpp, under the same rule.
int VerifyProtocolConstraints() {
	using namespace sw::universal;
	using P16 = posit<16, 1>;
	using P32 = posit<32, 2>;
	static_assert(adl_accumulator<quire<P16>, P16>);
	static_assert(!adl_accumulator<quire<P16>, P32>);
	static_assert(!adl_accumulator<quire<P16>, double>);
	static_assert(!adl_accumulator<double, P16>);
	static_assert(adl_accumulator<quire<float>, float>);
	static_assert(adl_accumulator<quire<double>, double>);
	static_assert(has_merge<quire<float>> && has_merge<quire<double>>);
	static_assert(!adl_accumulator<quire<float>, double>);
	static_assert(!adl_accumulator<quire<double>, float>);
	static_assert(!adl_accumulator<quire<double>, P16>);
	static_assert(!adl_accumulator<quire<P16>, float>);
	return 0;
}

// accumulator_value to float and double rounds to nearest even from the full
// quire, and so does convert_to<>() since #2058 (it kept only the leading 53 bits,
// truncating). These sums have their deciding bits further down.
int VerifyRoundOut() {
	using namespace sw::universal;
	using Scalar = cfloat<32, 8, uint32_t, true, false, false>;
	using Quire = quire<Scalar>;
	int nrOfFailedTestCases = 0;

	auto p2 = [](int e) { return Scalar(std::ldexp(1.0, e)); };
	// a quire holding the exact sum of the products a[i] * b[i]
	auto sum = [](std::initializer_list<std::pair<Scalar, Scalar>> terms) {
		Quire q;
		accumulator_clear(q);
		for (const auto& [a, b] : terms) accumulator_add_product(q, a, b);
		return q;
	};
	auto check = [&](const char* what, auto got, auto expected) {
		if (!(got == expected) || std::signbit(got) != std::signbit(expected)) {
			std::cerr << "FAIL: " << what << ": got " << got << ", expected " << expected << '\n';
			++nrOfFailedTestCases;
		}
	};
	constexpr std::type_identity<double> to_double{};
	constexpr std::type_identity<float>  to_float{};
	const Scalar one(1), three(3);

	// to bool: nonzero below double's range, where the double rounds to 0 (CodeRabbit on #2208)
	{
		quire<double> qd;
		accumulator_clear(qd);
		const double dmin = std::numeric_limits<double>::denorm_min();
		accumulator_add_product(qd, dmin, dmin);
		if (!accumulator_value(qd, std::type_identity<bool>{})) {
			std::cerr << "FAIL: quire<double> holding denorm_min^2 converts to false\n";
			++nrOfFailedTestCases;
		}
	}

	// 1 + 3*2^-54: nearest double is 1 + 2^-52; truncation gives 1
	Quire q = sum({ {one, one}, {three * p2(-27), p2(-27)} });
	check("1 + 3*2^-54 to double", accumulator_value(q, to_double), 1.0 + std::ldexp(1.0, -52));
	if (q.convert_to<double>() != accumulator_value(q, to_double)) {
		std::cerr << "FAIL: convert_to<double> does not round as accumulator_value does\n";
		++nrOfFailedTestCases;
	}
	// a tie goes to even; any bit below the tie breaks it
	check("1 + 2^-53 to double", accumulator_value(sum({ {one, one}, {p2(-27), p2(-26)} }), to_double), 1.0);
	check("1 + 2^-53 + 2^-80 to double",
	      accumulator_value(sum({ {one, one}, {p2(-27), p2(-26)}, {p2(-40), p2(-40)} }), to_double),
	      1.0 + std::ldexp(1.0, -52));
	check("1 + 2^-52 + 2^-53 to double",
	      accumulator_value(sum({ {one, one}, {p2(-26), p2(-26)}, {p2(-27), p2(-26)} }), to_double),
	      1.0 + std::ldexp(1.0, -51));
	// sign
	check("-(1 + 3*2^-54) to double",
	      accumulator_value(sum({ {-one, one}, {-three * p2(-27), p2(-27)} }), to_double),
	      -(1.0 + std::ldexp(1.0, -52)));
	// float: through double, 1 + 2^-24 + 2^-60 would become the tie 1 + 2^-24 and round to 1
	check("1 + 2^-24 + 2^-60 to float",
	      accumulator_value(sum({ {one, one}, {p2(-12), p2(-12)}, {p2(-30), p2(-30)} }), to_float),
	      1.0f + std::ldexp(1.0f, -23));
	// float gradual underflow: spacing 2^-149
	check("1.5 * 2^-149 to float", accumulator_value(sum({ {Scalar(1.5) * p2(-75), p2(-74)} }), to_float),
	      std::ldexp(1.0f, -148));
	check("2^-150 to float", accumulator_value(sum({ {p2(-75), p2(-75)} }), to_float), 0.0f);
	check("2^-150 + 2^-170 to float", accumulator_value(sum({ {p2(-75), p2(-75)}, {p2(-85), p2(-85)} }), to_float),
	      std::ldexp(1.0f, -149));
	check("-2^-150 to float", accumulator_value(sum({ {-p2(-75), p2(-75)} }), to_float), -0.0f);
	// beyond float's range, within double's
	check("2^200 to float", accumulator_value(sum({ {p2(100), p2(100)} }), to_float),
	      std::numeric_limits<float>::infinity());
	check("2^200 to double", accumulator_value(sum({ {p2(100), p2(100)} }), to_double), std::ldexp(1.0, 200));
	// a 64-bit significand (x87 long double): 2 - 2^-64 is 64 ones and a guard
	// bit, so rounding up carries out of the 64-bit integer to 2
	if constexpr (std::numeric_limits<long double>::digits == 64) {
		Quire c = sum({ {Scalar(2), one}, {-p2(-32), p2(-32)} });
		check("2 - 2^-64 to long double", quire_round_to<long double>(c), 2.0L);
	}
	// zero
	Quire z;
	accumulator_clear(z);
	check("0 to double", accumulator_value(z, to_double), 0.0);
	return nrOfFailedTestCases;
}

// accumulator_value to a result other than float, double or the element type rounds once, and
// accumulator_assign is exact for a type that cannot hold 1 (#2202)
int VerifyRoundOnce() {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	{
		// 1 + 2^-24 + 2^-60 to cfloat<32,8>: through the rounded double it is the tie 1 + 2^-24, which
		// goes to 1; rounded once it is 1 + 2^-23
		using P = posit<32, 2>;
		using C = cfloat<32, 8, uint32_t, true, false, false>;
		quire<P> q;
		accumulator_clear(q);
		accumulator_add_product(q, P(1), P(1));
		accumulator_add_product(q, P(std::ldexp(1.0, -12)), P(std::ldexp(1.0, -12)));
		accumulator_add_product(q, P(std::ldexp(1.0, -30)), P(std::ldexp(1.0, -30)));
		const C got = accumulator_value(q, std::type_identity<C>{});
		if (double(got) != 1.0 + std::ldexp(1.0, -23)) {
			std::cerr << "FAIL: 1 + 2^-24 + 2^-60 to cfloat<32,8> gives " << got << '\n';
			++nrOfFailedTestCases;
		}
		// an integral result reads every bit, not a 53-bit double: 2^60 + 1
		quire<P> w;
		accumulator_clear(w);
		accumulator_add_product(w, P(std::ldexp(1.0, 30)), P(std::ldexp(1.0, 30)));
		accumulator_add_product(w, P(1), P(1));
		const std::int64_t n = accumulator_value(w, std::type_identity<std::int64_t>{});
		if (n != (std::int64_t(1) << 60) + 1) {
			std::cerr << "FAIL: 2^60 + 1 to int64 gives " << n << '\n';
			++nrOfFailedTestCases;
		}
	}
	{
		// fixpnt<8,8> holds [-1/2, 1/2): 1 saturates, and v * 1 was not v
		using F = fixpnt<8, 8, Modulo, uint8_t>;
		for (double v : { 0.25, -0.5, 0.49609375, -0.00390625 }) {
			quire<F> q;
			accumulator_assign(q, F(v));
			if (accumulator_value(q, std::type_identity<double>{}) != v) {
				std::cerr << "FAIL: accumulator_assign(fixpnt<8,8>(" << v << ")) gives " << accumulator_value(q, std::type_identity<double>{}) << '\n';
				++nrOfFailedTestCases;
			}
		}
	}
	{
		// a saturating fixpnt<64,64> stores 0.5 as 0.5 - 2^-64, which reads as 0.5 in double: it is not
		// an exact scale, and 0.25 was assigned as 0.25 - 2^-65 (CodeRabbit on #2208)
		using F = fixpnt<64, 64, Saturate, uint32_t>;
		quire<F> q;
		accumulator_assign(q, F(0.25));
		for (int i = 0; i < 4; ++i) accumulator_add_product(q, F(-0.25), F(0.25));
		if (!q.iszero()) {
			std::cerr << "FAIL: accumulator_assign(fixpnt<64,64,Saturate>(0.25)) is not exact\n";
			++nrOfFailedTestCases;
		}
	}
	{
		// fixpnt<2,1> holds -1, -0.5, 0 and 0.5: its max() 0.5 is an exact scale
		using F = fixpnt<2, 1, Modulo, uint8_t>;
		quire<F> q;
		accumulator_assign(q, F(0.5));
		if (accumulator_value(q, std::type_identity<double>{}) != 0.5) {
			std::cerr << "FAIL: accumulator_assign(fixpnt<2,1>(0.5)) gives " << accumulator_value(q, std::type_identity<double>{}) << '\n';
			++nrOfFailedTestCases;
		}
	}
	{
		// the saturating fixpnt<2,1> too (CodeRabbit on #2208)
		using F = fixpnt<2, 1, Saturate, uint8_t>;
		quire<F> q;
		accumulator_assign(q, F(0.5));
		if (accumulator_value(q, std::type_identity<double>{}) != 0.5) {
			std::cerr << "FAIL: accumulator_assign(fixpnt<2,1,Saturate>(0.5)) gives " << accumulator_value(q, std::type_identity<double>{}) << '\n';
			++nrOfFailedTestCases;
		}
	}
	return nrOfFailedTestCases;
}

// A fixpnt read out of any quire is rounded once from the accumulator and saturates past its range,
// in Modulo too, as quire_resolve does (#2116). Through double a Modulo fixpnt wrapped: a sum of 20
// read as fixpnt<8,4,Modulo> was 4, and a fixpnt wider than double lost its low bits (#2258).
int VerifyFixpntRoundOut() {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const std::string& label) {
		if (!ok) {
			++nrOfFailedTestCases;
			std::cerr << "FAIL: " << label << '\n';
		}
	};
	using M = fixpnt<8, 4, Modulo, uint8_t>;
	using S = fixpnt<8, 4, Saturate, uint8_t>;
	{
		quire<S> q;
		accumulator_clear(q);
		accumulator_add_product(q, S(4), S(5));            // 20, past [-8, 8)
		check(accumulator_value(q, std::type_identity<M>{}) == M(SpecificValue::maxpos), "quire<fixpnt<8,4,Saturate>> 20 read as Modulo saturates to maxpos");
		check(accumulator_value(q, std::type_identity<S>{}) == S(SpecificValue::maxpos), "20 read as Saturate is maxpos");
		accumulator_add_product(q, S(-5), S(5));           // 20 - 25 = -5
		check(accumulator_value(q, std::type_identity<M>{}) == M(-5), "-5 read as Modulo is -5");
		accumulator_add_product(q, S(-4), S(4));           // -21
		check(accumulator_value(q, std::type_identity<M>{}) == M(SpecificValue::maxneg), "-21 read as Modulo saturates to maxneg");
	}
	{
		// another element type: cfloat products, read as a Modulo fixpnt with a different scale
		using C = cfloat<16, 5, uint16_t, true, false, false>;
		quire<C> q;
		accumulator_clear(q);
		accumulator_add_product(q, C(3.0), C(7.0));        // 21
		check(accumulator_value(q, std::type_identity<M>{}) == M(SpecificValue::maxpos), "quire<cfloat<16,5>> 21 read as fixpnt<8,4,Modulo> saturates");
		accumulator_add_product(q, C(-3.0), C(6.875));     // 21 - 20.625 = 0.375
		check(accumulator_value(q, std::type_identity<M>{}) == M(0.375), "0.375 read as fixpnt<8,4,Modulo>");
		accumulator_add_product(q, C(0.03125), C(1.0));    // 0.40625 = 0.375 + 1/32: a tie between 0.375 and 0.4375
		check(accumulator_value(q, std::type_identity<M>{}) == M(0.375), "a tie rounds to even (0.375, raw 6)");
	}
	{
		// a fixpnt wider than double keeps every bit of the sum
		using W = fixpnt<80, 8, Modulo, uint32_t>;
		quire<W> q;
		accumulator_clear(q);
		W big(1);
		big <<= 60;
		W ulp;
		ulp.setbits(1);
		accumulator_add_product(q, big, W(1));
		accumulator_add_product(q, ulp, W(1));             // 2^60 + 2^-8
		using W2 = fixpnt<96, 16, Modulo, uint32_t>;
		W2 expected(1);
		expected <<= 60;
		W2 e2;
		e2.setbits(256);                                    // 2^-8 with 16 fraction bits
		expected += e2;
		check(accumulator_value(q, std::type_identity<W2>{}) == expected, "2^60 + 2^-8 read as fixpnt<96,16> is exact");
	}
	return nrOfFailedTestCases;
}

// quire<float> and quire<double>: the products are exact, subnormals
// included, and the round-out reads the whole quire.
template<typename Real>
int VerifyNativeRoundOut(const std::string& tag) {
	using sw::universal::quire;
	using Quire = quire<Real>;
	int nrOfFailedTestCases = 0;
	constexpr int digits = std::numeric_limits<Real>::digits;   // 24 or 53
	constexpr std::type_identity<Real> to_real{};

	auto sum = [](std::initializer_list<std::pair<Real, Real>> terms) {
		Quire q;
		accumulator_clear(q);
		for (const auto& [a, b] : terms) accumulator_add_product(q, a, b);
		return q;
	};
	auto check = [&](const char* what, Real got, Real expected) {
		if (!(got == expected) || std::signbit(got) != std::signbit(expected)) {
			std::cerr << "FAIL: " << tag << ' ' << what << ": got " << std::hexfloat << got
			          << ", expected " << expected << std::defaultfloat << '\n';
			++nrOfFailedTestCases;
		}
	};
	auto p2 = [](int e) { return std::ldexp(Real(1), e); };
	const Real one(1);

	// (1 + u)(1 - u) = 1 - u^2 with u = 2^-(digits-1): the element arithmetic
	// rounds the product to 1, the quire keeps it and the final -1 leaves -u^2
	const Real u = p2(1 - digits);
	check("(1+u)(1-u) - 1", accumulator_value(sum({ {one + u, one - u}, {-one, one} }), to_real), -u * u);
	if ((one + u) * (one - u) - one != Real(0)) {
		std::cerr << "FAIL: " << tag << " fixture does not cancel in element arithmetic\n";
		++nrOfFailedTestCases;
	}
	// a tie goes to even; a bit far below the tie breaks it
	const Real half_ulp = p2(-digits);
	check("1 + half ulp", accumulator_value(sum({ {one, one}, {half_ulp, one} }), to_real), one);
	check("1 + half ulp + tiny",
	      accumulator_value(sum({ {one, one}, {half_ulp, one}, {p2(-60), p2(-60)} }), to_real), one + u);
	// quire_resolve rounds as accumulator_value and convert_to do
	const Quire t = sum({ {one, one}, {half_ulp, one}, {p2(-60), p2(-60)} });
	check("quire_resolve", quire_resolve(t), one + u);

	// subnormal operands and a product below the smallest subnormal
	const Real dmin = std::numeric_limits<Real>::denorm_min();
	check("denorm_min * 3", accumulator_value(sum({ {dmin, Real(3)} }), to_real), Real(3) * dmin);
	check("denorm_min^2", accumulator_value(sum({ {dmin, dmin} }), to_real), Real(0));
	check("denorm_min/2 + denorm_min^2", accumulator_value(sum({ {dmin, dmin}, {dmin, Real(0.5)} }), to_real), dmin);
	// the top of the range: max * 2 - max * 1 is max, though max * 2 overflows
	const Real mx = std::numeric_limits<Real>::max();
	check("max*2 - max", accumulator_value(sum({ {mx, Real(2)}, {-mx, one} }), to_real), mx);
	check("max*2", accumulator_value(sum({ {mx, Real(2)} }), to_real), std::numeric_limits<Real>::infinity());

	// an infinite product makes the quire that signed infinity (#2019)
	const Real inf = std::numeric_limits<Real>::infinity();
	const Real nan = std::numeric_limits<Real>::quiet_NaN();
	check("1*1 + inf*1", accumulator_value(sum({ {one, one}, {inf, one} }), to_real), inf);
	check("1*1 + inf*-2", accumulator_value(sum({ {one, one}, {inf, Real(-2)} }), to_real), -inf);

	// a NaN operand, opposite infinities, or 0 * inf (NaN in IEEE-754) make it NaN
	const std::pair<const char*, Quire> nar_cases[] = {
		{ "inf*1 + -inf*1", sum({ {inf, one}, {-inf, one} }) },
		{ "1*1 + 0*inf", sum({ {one, one}, {Real(0), inf} }) },
		{ "1*1 + -inf*0", sum({ {one, one}, {-inf, Real(0)} }) },
		{ "1*1 + 0*NaN", sum({ {one, one}, {Real(0), nan} }) },
	};
	for (const auto& [what, q] : nar_cases) {
		if (!std::isnan(accumulator_value(q, to_real))) {
			std::cerr << "FAIL: " << tag << ' ' << what << " does not give NaN\n";
			++nrOfFailedTestCases;
		}
	}

	// merge: the cancelling sum split over two partials
	Quire lo = sum({ {one + u, one - u} }), hi = sum({ {-one, one} });
	accumulator_merge(lo, hi);
	check("merge", accumulator_value(lo, to_real), -u * u);
	return nrOfFailedTestCases;
}

} // namespace client

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "quire accumulator protocol";
	int nrOfFailedTestCases = 0;

	std::cout << test_suite << '\n';

	using client::VerifyAccumulatorProtocol;
	nrOfFailedTestCases += ReportTestResult(client::VerifyProtocolConstraints(), "quire", "protocol constraints");
	nrOfFailedTestCases += ReportTestResult(client::VerifyRoundOut(), "quire<cfloat<32,8>>", "round-out to float/double");
	nrOfFailedTestCases += ReportTestResult(client::VerifyRoundOnce(), "quire", "round-out once, exact assign");
	nrOfFailedTestCases += ReportTestResult(client::VerifyFixpntRoundOut(), "quire", "round-out to a fixpnt saturates (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<posit<16, 1>>(4096.0, true, "posit<16,1>"), "quire<posit<16,1>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<posit<32, 2>>(1048576.0 * 1024.0 * 1024.0, true, "posit<32,2>"), "quire<posit<32,2>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<bposit<16, 6, 5, std::uint16_t>>(4096.0, true, "bposit<16,6,5>"), "quire<bposit<16,6,5>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<takum<16>>(4096.0, true, "takum<16>"), "quire<takum<16>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<takum<64>>(1152921504606846976.0, true, "takum<64>"), "quire<takum<64>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<cfloat<16, 5, uint16_t, true, false, false>>(4096.0, true, "cfloat<16,5>"), "quire<cfloat<16,5>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<cfloat<32, 8, uint32_t, true, false, false>>(134217728.0, true, "cfloat<32,8>"), "quire<cfloat<32,8>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<fixpnt<16, 8, Modulo, uint16_t>>(64.0, false, "fixpnt<16,8>"), "quire<fixpnt<16,8>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<lns<16, 8, uint16_t>>(1024.0, true, "lns<16,8>"), "quire<lns<16,8>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<dbns<8, 4, uint8_t>>(16.0, true, "dbns<8,4>"), "quire<dbns<8,4>>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<float>(33554432.0, true, "float"), "quire<float>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(VerifyAccumulatorProtocol<double>(18014398509481984.0, true, "double"), "quire<double>", "accumulator protocol");
	nrOfFailedTestCases += ReportTestResult(client::VerifyNativeRoundOut<float>("float"), "quire<float>", "exact products, round-out");
	nrOfFailedTestCases += ReportTestResult(client::VerifyNativeRoundOut<double>("double"), "quire<double>", "exact products, round-out");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
