// special_cases.cpp: fixpnt edge cases and helpers from the QA sweeps in #2103 (#2111) and #2257 (#2258)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>

#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

template<typename F>
int CheckValue(const F& got, const F& expected, const std::string& label) {
	if (got == expected) return 0;
	std::cout << "FAIL: " << label << ": " << to_binary(got) << " (" << got << "), expected " << to_binary(expected) << " (" << expected << ")\n";
	return 1;
}

int CheckTrue(bool ok, const std::string& label) {
	if (ok) return 0;
	std::cout << "FAIL: " << label << '\n';
	return 1;
}

// scale(maxneg) is -1 when there are no integer bits: maxneg is -1/2 (it returned 0)
int VerifyScaleOfMaxneg() {
	int fails = 0;
	fails += CheckTrue(scale(fixpnt<8, 8>(SpecificValue::maxneg)) == -1, "scale(fixpnt<8,8> maxneg) == -1");
	fails += CheckTrue(scale(fixpnt<8, 4>(SpecificValue::maxneg)) == 3, "scale(fixpnt<8,4> maxneg) == 3");
	fails += CheckTrue(scale(fixpnt<8, 8>(-0.25)) == -2, "scale(fixpnt<8,8>(-0.25)) == -2");
	return fails;
}

// |maxneg| does not fit: Saturate gives maxpos (it returned maxneg), Modulo wraps to maxneg
int VerifyAbsOfMaxneg() {
	int fails = 0;
	using S = fixpnt<8, 4, Saturate, std::uint8_t>;
	using M = fixpnt<8, 4, Modulo, std::uint8_t>;
	fails += CheckValue(abs(S(SpecificValue::maxneg)), S(SpecificValue::maxpos), "abs(Saturate maxneg)");
	fails += CheckValue(abs(M(SpecificValue::maxneg)), M(SpecificValue::maxneg), "abs(Modulo maxneg)");
	fails += CheckValue(abs(S(-2.5)), S(2.5), "abs(Saturate -2.5)");
	using W = fixpnt<64, 32, Saturate, std::uint32_t>;
	fails += CheckValue(abs(W(SpecificValue::maxneg)), W(SpecificValue::maxpos), "abs(fixpnt<64,32,Saturate> maxneg)");
	return fails;
}

// the arithmetic rounds to nearest even, which numeric_limits now says (it said round_toward_zero)
int VerifyRoundStyle() {
	int fails = 0;
	fails += CheckTrue(std::numeric_limits<fixpnt<8, 4, Modulo>>::round_style == std::round_to_nearest, "numeric_limits<fixpnt<8,4,Modulo>>::round_style");
	fails += CheckTrue(std::numeric_limits<fixpnt<32, 16, Saturate>>::round_style == std::round_to_nearest, "numeric_limits<fixpnt<32,16,Saturate>>::round_style");
	return fails;
}

// helpers that did not compile when used: nexttoward called isnar(), rsqrt called reciprocate(),
// fraction_value called reset()
int VerifyHelpers() {
	int fails = 0;
	using F = fixpnt<16, 8, Modulo, std::uint8_t>;
	F one(1), two(2), ulp;
	ulp.setbits(1);
	fails += CheckValue(nextafter(one, two), one + ulp, "nextafter(1, 2)");
	fails += CheckValue(nextafter(one, F(0)), one - ulp, "nextafter(1, 0)");
	fails += CheckValue(nextafter(one, one), one, "nextafter(1, 1)");
	fails += CheckValue(nexttoward(one, two), one + ulp, "nexttoward(1, 2)");
	fails += CheckValue(nexttoward(one, F(-3)), one - ulp, "nexttoward(1, -3)");
	fails += CheckValue(rsqrt(F(4)), F(0.5), "rsqrt(4)");
	fails += CheckValue(rsqrt(F(0.25)), F(2), "rsqrt(0.25)");
	fails += CheckTrue(fraction_value(fixpnt<8, 4>(2.75)) == 0.75L, "fraction_value(2.75) == 0.75");
	fails += CheckTrue(fraction_value(fixpnt<8, 4>(3.0)) == 0.0L, "fraction_value(3.0) == 0");
	// integer() is floor and fraction() is x - floor(x), from the encoding
	using W = fixpnt<72, 4, Modulo, std::uint32_t>;
	W x;
	x.setbits(0);
	x.setbit(4 + 60, true);   // 2^60
	x.setbit(4, true);        // + 1
	x.setbit(3, true);        // + 0.5
	W expectedInt(x);
	expectedInt.setbit(3, false);
	W expectedFrac;
	expectedFrac.setbits(0);
	expectedFrac.setbit(3, true);
	fails += CheckValue(x.integer(), expectedInt, "integer(2^60 + 1.5)");
	fails += CheckValue(x.fraction(), expectedFrac, "fraction(2^60 + 1.5)");
	fails += CheckValue(fixpnt<8, 4>(-2.5).integer(), fixpnt<8, 4>(-3), "integer(-2.5)");
	fails += CheckValue(fixpnt<8, 4>(-2.5).fraction(), fixpnt<8, 4>(0.5), "fraction(-2.5)");
	return fails;
}

// assign(string) parses decimals: the branch was a stub that set 6.90234375, and "-1.5" threw
int VerifyAssign() {
	int fails = 0;
	using F = fixpnt<8, 4, Modulo, std::uint8_t>;
	using S = fixpnt<8, 4, Saturate, std::uint8_t>;
	F f;
	fails += CheckValue(f.assign("-1.5"), F(-1.5), "assign(\"-1.5\")");
	fails += CheckValue(f.assign("2.25"), F(2.25), "assign(\"2.25\")");
	fails += CheckValue(f.assign("5"), F(5), "assign(\"5\")");
	fails += CheckValue(f.assign("+0.0625"), F(0.0625), "assign(\"+0.0625\")");
	fails += CheckValue(f.assign("0.03125"), F(0), "assign(\"0.03125\"), a tie to even");
	fails += CheckValue(f.assign("0.09375"), F(0.125), "assign(\"0.09375\"), a tie to even");
	fails += CheckValue(f.assign("0b0011.1000"), F(3.5), "assign(\"0b0011.1000\")");
	fails += CheckValue(f.assign("abc"), F(0), "assign(\"abc\") leaves 0");
	S s;
	fails += CheckValue(s.assign("100"), S(SpecificValue::maxpos), "Saturate assign(\"100\")");
	fails += CheckValue(s.assign("-100"), S(SpecificValue::maxneg), "Saturate assign(\"-100\")");
	return fails;
}

// fixpnt - integer comparisons are exact: the integer was converted to the fixpnt first, which
// wrapped in Modulo, so fixpnt<8,4,Modulo>(-8) == 8 was true
int VerifyIntegerComparisons() {
	int fails = 0;
	using M = fixpnt<8, 4, Modulo, std::uint8_t>;
	using S = fixpnt<8, 4, Saturate, std::uint8_t>;
	const M m(-8);
	fails += CheckTrue(!(m == 8), "Modulo -8 == 8 is false");
	fails += CheckTrue(m != 8, "Modulo -8 != 8");
	fails += CheckTrue(m < 8, "Modulo -8 < 8");
	fails += CheckTrue(!(8 == m), "8 == Modulo -8 is false");
	fails += CheckTrue(8 > m, "8 > Modulo -8");
	fails += CheckTrue(m == -8, "Modulo -8 == -8");
	fails += CheckTrue(M(7) < 100, "Modulo 7 < 100");
	fails += CheckTrue(M(7) > -100, "Modulo 7 > -100");
	fails += CheckTrue(M(7) <= 7 && M(7) >= 7, "Modulo 7 <= 7 and >= 7");
	fails += CheckTrue(!(S(SpecificValue::maxpos) == 8), "Saturate maxpos == 8 is false");
	fails += CheckTrue(S(SpecificValue::maxpos) < 8, "Saturate maxpos < 8");
	fails += CheckTrue(M(1.5) > 1 && M(1.5) < 2, "1 < 1.5 < 2");
	fails += CheckTrue(M(-1.5) < -1 && M(-1.5) > -2, "-2 < -1.5 < -1");
	fails += CheckTrue(M(3) == 3u && M(3) < 4ull && !(M(-1) == 4294967295u), "unsigned literals");
	using W = fixpnt<64, 0, Modulo, std::uint64_t>;
	fails += CheckTrue(W(-1) < 18446744073709551615ull, "fixpnt<64,0>(-1) < ULLONG_MAX");
	return fails;
}

// CodeRabbit on #2118: rsqrt built 1 in the destination, where a type with no integer bits wraps
// it to -1 (Modulo); parse() added its rounding ulp as raw bit 0, which is -1 in fixpnt<1,0>; and a
// negated bit pattern went through unary minus, which turns Modulo -maxneg into maxpos.
int VerifyReviewFindings() {
	int fails = 0;
	{
		using M = fixpnt<8, 7, Modulo, std::uint8_t>;   // [-1, 1): 1 is not representable
		const M r = rsqrt(M(0.5));                        // 1.41421..., wrapped mod 2: -0.5858
		fails += CheckTrue(double(r) < -0.57 && double(r) > -0.60, "rsqrt(fixpnt<8,7,Modulo>(0.5)) wraps 1.414 to -0.586, got " + std::to_string(double(r)));
		using S = fixpnt<8, 7, Saturate, std::uint8_t>;
		fails += CheckValue(rsqrt(S(0.5)), S(SpecificValue::maxpos), "rsqrt(fixpnt<8,7,Saturate>(0.5)) saturates");
		// the root itself does not fit: sqrt(0.25) = 0.5 is past fixpnt<8,8>'s range [-1/2, 1/2), so
		// it is taken in the wider type too; 1/0.5 = 2 wraps mod 1 to 0 (it gave 1/64)
		using M8 = fixpnt<8, 8, Modulo, std::uint8_t>;
		fails += CheckValue(rsqrt(M8(0.25)), M8(0), "rsqrt(fixpnt<8,8,Modulo>(0.25)) wraps 2 to 0");
		using S8 = fixpnt<8, 8, Saturate, std::uint8_t>;
		fails += CheckValue(rsqrt(S8(0.25)), S8(SpecificValue::maxpos), "rsqrt(fixpnt<8,8,Saturate>(0.25)) saturates");
	}
	{
		using S1 = fixpnt<1, 0, Saturate, std::uint8_t>;   // {-1, 0}
		S1 v;
		fails += CheckTrue(parse("0.6", v) && v.iszero(), "parse(\"0.6\") into fixpnt<1,0,Saturate> is maxpos, 0");
		fails += CheckTrue(parse("-0.6", v) && v == S1(SpecificValue::maxneg), "parse(\"-0.6\") into fixpnt<1,0,Saturate> is -1");
		using S2 = fixpnt<2, 0, Saturate, std::uint8_t>;   // {-2, -1, 0, 1}
		S2 w;
		fails += CheckTrue(parse("0.6", w) && w == S2(1), "parse(\"0.6\") into fixpnt<2,0,Saturate> is 1");
		fails += CheckTrue(parse("1.6", w) && w == S2(SpecificValue::maxpos), "parse(\"1.6\") into fixpnt<2,0,Saturate> is maxpos");
	}
	{
		using M = fixpnt<8, 0, Modulo, std::uint8_t>;
		using S = fixpnt<8, 0, Saturate, std::uint8_t>;
		M m;
		S t;
		fails += CheckTrue(parse("-0x80", m) && m == M(SpecificValue::maxneg), "parse(\"-0x80\") Modulo is maxneg");
		fails += CheckTrue(parse("-0b10000000", m) && m == M(SpecificValue::maxneg), "parse(\"-0b10000000\") Modulo is maxneg");
		fails += CheckTrue(parse("-0x01", m) && m == M(-1), "parse(\"-0x01\") Modulo is -1");
		fails += CheckTrue(parse("-0x80", t) && t == S(SpecificValue::maxpos), "parse(\"-0x80\") Saturate clamps -maxneg to maxpos");
	}
	return fails;
}

// -maxneg is 2^(ib-1), one past maxpos: Modulo wraps it to maxneg, as 0 - maxneg does, and Saturate
// clamps it to maxpos (#2258: both modes gave maxpos)
int VerifyNegateMaxneg() {
	int fails = 0;
	using M = fixpnt<8, 4, Modulo, std::uint8_t>;
	using S = fixpnt<8, 4, Saturate, std::uint8_t>;
	const M mn(SpecificValue::maxneg);
	fails += CheckValue(-mn, mn, "-(Modulo maxneg) wraps to maxneg");
	fails += CheckValue(-mn, M(0) - mn, "-(Modulo maxneg) == 0 - maxneg");
	fails += CheckValue(-S(SpecificValue::maxneg), S(SpecificValue::maxpos), "-(Saturate maxneg) clamps to maxpos");
	fails += CheckValue(-M(-2.5), M(2.5), "-(Modulo -2.5)");
	using W = fixpnt<72, 8, Modulo, std::uint32_t>;
	fails += CheckValue(-W(SpecificValue::maxneg), W(SpecificValue::maxneg), "-(fixpnt<72,8,Modulo> maxneg)");
	M m;
	fails += CheckTrue(parse("-0x80", m) && m == mn, "parse(\"-0x80\") Modulo is maxneg through unary minus");
	return fails;
}

// NaN converts to 0 in both modes; an infinity saturates in Saturate and is 0 in Modulo, as a NaN;
// a subnormal double converts exactly (#2258: the subnormal exponent was off by one, so its value halved)
int VerifyNonFiniteAndSubnormalConversion() {
	int fails = 0;
	using M = fixpnt<8, 4, Modulo, std::uint8_t>;
	using S = fixpnt<8, 4, Saturate, std::uint8_t>;
	const double nan = std::numeric_limits<double>::quiet_NaN();
	const double inf = std::numeric_limits<double>::infinity();
	fails += CheckValue(M(nan), M(0), "fixpnt<8,4,Modulo>(NaN)");
	fails += CheckValue(S(nan), S(0), "fixpnt<8,4,Saturate>(NaN)");
	fails += CheckValue(M(std::numeric_limits<float>::quiet_NaN()), M(0), "fixpnt<8,4,Modulo>(float NaN)");
	fails += CheckValue(M(inf), M(0), "fixpnt<8,4,Modulo>(inf)");
	fails += CheckValue(M(-inf), M(0), "fixpnt<8,4,Modulo>(-inf)");
	fails += CheckValue(S(inf), S(SpecificValue::maxpos), "fixpnt<8,4,Saturate>(inf)");
	fails += CheckValue(S(-inf), S(SpecificValue::maxneg), "fixpnt<8,4,Saturate>(-inf)");
	// float subnormals: 2^-149, 3 2^-149 and the largest, (2^23 - 1) 2^-149, in a fixpnt with 150 fraction bits
	using T = fixpnt<160, 150, Modulo, std::uint32_t>;
	T e1(0), e3(0), emax(0);                               // a default fixpnt is uninitialized
	e1.setbit(1);                                          // bit j is 2^(j - 150)
	e3.setbit(1); e3.setbit(2);
	for (unsigned j = 1; j <= 23; ++j) emax.setbit(j);
	fails += CheckValue(T(std::numeric_limits<float>::denorm_min()), e1, "fixpnt<160,150>(2^-149f)");
	fails += CheckValue(T(3.0f * std::numeric_limits<float>::denorm_min()), e3, "fixpnt<160,150>(3 2^-149f)");
	fails += CheckValue(T(std::nextafter(std::numeric_limits<float>::min(), 0.0f)), emax, "fixpnt<160,150>(largest float subnormal)");
	fails += CheckValue(T(-std::numeric_limits<float>::denorm_min()), -e1, "fixpnt<160,150>(-2^-149f)");
	return fails;
}

// to_binary's text parses back: parse() took no radix point (#2258), and assign() read any character
// that is not 0 as a 1 bit
int VerifyBinaryTextRoundTrip() {
	int fails = 0;
	using M = fixpnt<8, 4, Modulo, std::uint8_t>;
	for (unsigned i = 0; i < 256; ++i) {
		M x, y, z;
		x.setbits(i);
		const std::string text = to_binary(x);
		if (!parse(text, y) || y != x) fails += CheckTrue(false, "parse(" + text + ")");
		z.assign(text);
		if (z != x) fails += CheckTrue(false, "assign(" + text + ")");
	}
	// to_binary(x, true) marks nibbles with apostrophes, which parse() skips (CodeRabbit on #2258)
	using N = fixpnt<12, 4, Modulo, std::uint16_t>;
	for (unsigned i = 0; i < 4096; i += 7) {
		N a, b;
		a.setbits(i);
		const std::string text = to_binary(a, true);
		if (!parse(text, b) || b != a) fails += CheckTrue(false, "parse(" + text + ")");
	}
	N nb;
	fails += CheckTrue(parse("0b0000'0010.0100", nb) && nb == N(2.25), "parse(\"0b0000'0010.0100\")");
	fails += CheckTrue(!parse("0b0000'0010.01'00.", nb), "parse rejects a second radix point after a marker");
	using I = fixpnt<8, 0, Modulo, std::uint8_t>;          // no fraction bits: "0b00000101." has its point last
	I u;
	fails += CheckTrue(parse(to_binary(I(5)), u) && u == I(5), "parse(to_binary(fixpnt<8,0>(5)))");
	M v;
	fails += CheckTrue(!parse("0b0010.010", v), "parse rejects a radix point that is not rbits from the end");
	fails += CheckTrue(!parse("0b00.10.0100", v), "parse rejects two radix points");
	fails += CheckTrue(parse("0b00100100", v) && v == M(2.25), "parse of the bare bit pattern still reads the raw bits");
	M w;
	w.assign("0b0010.01x0");
	fails += CheckValue(w, M(0), "assign(\"0b0010.01x0\") rejects the stray character");
	w.assign("0b0010.0120");
	fails += CheckValue(w, M(0), "assign(\"0b0010.0120\") rejects the digit 2");
	return fails;
}

// exp and exp2 of a value far below 0 underflow to 0, as one just below does (#2258: d == 0 gave minpos)
int VerifyExpUnderflow() {
	int fails = 0;
	using F = fixpnt<16, 4, Modulo, std::uint16_t>;
	fails += CheckValue(exp(F(-20)), F(0), "exp(-20)");
	fails += CheckValue(exp(F(-1000)), F(0), "exp(-1000)");
	fails += CheckValue(exp2(F(-1100)), F(0), "exp2(-1100)");
	fails += CheckValue(exp(F(0)), F(1), "exp(0)");
	fails += CheckValue(exp2(F(3)), F(8), "exp2(3)");
	fails += CheckValue(exp10(F(-400)), F(0), "exp10(-400)");
	// a fixpnt with more fraction bits than double's range: the value below 2^-1074 is not 0
	// (CodeRabbit on #2258)
	using W = fixpnt<1100, 1075, Saturate, std::uint32_t>;
	const W minpos(SpecificValue::minpos);                 // 2^-1075
	fails += CheckValue(exp2(W(-1075)), minpos, "exp2(fixpnt<1100,1075>(-1075)) is minpos");
	fails += CheckValue(exp2(W(-1074.5)), minpos, "exp2(-1074.5) = 1.41 minpos rounds to minpos");
	fails += CheckValue(exp2(W(-1076)), W(0), "exp2(-1076) is half of minpos, a tie to 0");
	fails += CheckValue(exp2(W(-1075.5)), minpos, "exp2(-1075.5) = 0.71 minpos rounds to minpos");
	fails += CheckValue(exp2(W(-1077)), W(0), "exp2(-1077) is 0");
	fails += CheckValue(exp(W(-745.5)), minpos, "exp(-745.5) = 0.69 minpos rounds to minpos");
	fails += CheckValue(exp(W(-760)), W(0), "exp(-760) is 0");
	W two_minpos(0);
	two_minpos.setbit(1);
	fails += CheckValue(exp2(W(-1074)), two_minpos, "exp2(-1074) is 2 minpos, through double");
	fails += CheckValue(exp10(W(-323.6)), minpos, "exp10(-323.6) = 2^-1074.98 = 1.02 minpos, in double's subnormals");
	W three(0);
	three.setbit(0); three.setbit(1);
	fails += CheckValue(exp2(W(-1073.4)), three, "exp2(-1073.4) = 3.03 minpos; double's subnormal rounds it to 4 minpos");
	// -1076 + 2^-43 rounds to -1076 in double, an exact tie at half of minpos; the exact argument is
	// above it, so the value rounds up, and -1076 - 2^-43 rounds down (CodeRabbit on #2258)
	W eps(0);
	eps.setbit(1075u - 43u);                               // 2^-43
	fails += CheckValue(exp2(W(-1076) + eps), minpos, "exp2(-1076 + 2^-43) is just above the tie: minpos");
	fails += CheckValue(exp2(W(-1076) - eps), W(0), "exp2(-1076 - 2^-43) is just below the tie: 0");
	// the residual of a rounded argument is kept: in fixpnt<1200,1150>, -1076 + 2^-43 rounds to -1076
	// in double, and the exact value 2^-1076 2^(2^-43) is 2^-1076 + 0.69 2^-1119 (CodeRabbit on #2258)
	{
		using V = fixpnt<1200, 1150, Saturate, std::uint32_t>;
		auto pw = [](int k) { V p(0); p.setbit(static_cast<unsigned>(1150 + k)); return p; };
		V e43(0);
		e43.setbit(1150u - 43u);
		const V offset = exp2(V(-1076) + e43) - pw(-1076);
		fails += CheckTrue(offset > pw(-1120) && offset < pw(-1119), "exp2(fixpnt<1200,1150>(-1076 + 2^-43)) - 2^-1076 is 0.69 2^-1119");
		fails += CheckValue(exp2(V(-1076)), pw(-1076), "exp2(fixpnt<1200,1150>(-1076)) is exact");
		const V below = exp2(V(-1076) - e43) - pw(-1077);   // 2^-1077 (2 - 0.69 2^-43 ...)
		fails += CheckTrue(below < pw(-1077) && below > pw(-1078), "exp2(-1076 - 2^-43) is just below 2^-1076");
	}
	// a residual just below 1 rounds to 1 in double: 2^r is 2, and the carry moves into the exponent
	// (CodeRabbit on #2258: the 54th significand bit was dropped, and the result was 0)
	{
		using C = fixpnt<1200, 100, Saturate, std::uint32_t>;
		using CM = fixpnt<1200, 100, Modulo, std::uint32_t>;
		auto pw = [](unsigned k) { C p(0); p.setbit(100u + k); return p; };
		const C c = exp2(C(1025) - C(SpecificValue::minpos));   // 2^(1025 - 2^-100)
		fails += CheckTrue(c > pw(1024) + pw(1023) && c <= pw(1025), "exp2(fixpnt<1200,100,Saturate>(1025 - 2^-100)) is near 2^1025");
		const CM cm = exp2(CM(1025) - CM(SpecificValue::minpos));
		fails += CheckTrue(to_binary(cm) == to_binary(c), "exp2(fixpnt<1200,100,Modulo>(1025 - 2^-100)) is the Saturate value");
	}
	// past double's range: a wide fixpnt holds 2^1024 and more; Modulo wraps, Saturate clamps
	using B = fixpnt<1100, 0, Modulo, std::uint32_t>;
	B p1024(0);
	p1024.setbit(1024);
	fails += CheckValue(exp2(B(1024)), p1024, "exp2(fixpnt<1100,0,Modulo>(1024)) is 2^1024");
	fails += CheckValue(exp2(B(1100)), B(0), "exp2(fixpnt<1100,0,Modulo>(1100)) wraps to 0");
	using BS = fixpnt<1100, 0, Saturate, std::uint32_t>;
	fails += CheckValue(exp2(BS(1099)), BS(SpecificValue::maxpos), "exp2(fixpnt<1100,0,Saturate>(1099)) saturates");
	BS p1098(0);
	p1098.setbit(1098);
	fails += CheckValue(exp2(BS(1098)), p1098, "exp2(fixpnt<1100,0,Saturate>(1098)) is 2^1098");
	auto pow2 = [](unsigned k) { BS p(0); p.setbit(k); return p; };
	const BS e710 = exp(BS(710)), t310 = exp10(BS(310));
	fails += CheckTrue(e710 > pow2(1024) && e710 < pow2(1025), "exp(710) = 2^1024.3 is between 2^1024 and 2^1025");
	fails += CheckTrue(t310 > pow2(1029) && t310 < pow2(1030), "exp10(310) = 2^1029.8 is between 2^1029 and 2^1030");
	return fails;
}

// normalize() into a triple sets its radix: with the radix of a cleared triple, double(b) read the
// value at the wrong scale (#2258)
int VerifyNormalize() {
	int fails = 0;
	using F = fixpnt<8, 4, Modulo, std::uint8_t>;
	for (double v : { 2.25, -3.5, 0.0625, -8.0, 7.9375, 1.0 }) {
		blocktriple<8, BlockTripleOperator::REP, std::uint8_t> b;
		F(v).normalize(b);
		fails += CheckTrue(double(b) == v, "normalize(" + std::to_string(v) + ") reads back as " + std::to_string(double(b)));
	}
	using W = fixpnt<40, 20, Saturate, std::uint32_t>;
	blocktriple<40, BlockTripleOperator::REP, std::uint32_t> c;
	W(-1234.5678).normalize(c);
	fails += CheckTrue(double(c) == double(W(-1234.5678)), "normalize(fixpnt<40,20>(-1234.5678))");
	return fails;
}

// min() = radix^(min_exponent - 1), the standard's convention (#2258: min_exponent was -rbits)
int VerifyExponentLimits() {
	int fails = 0;
	using A = std::numeric_limits<fixpnt<8, 4, Modulo>>;
	using B = std::numeric_limits<fixpnt<16, 0, Saturate>>;
	using C = std::numeric_limits<fixpnt<32, 16, Modulo, std::uint32_t>>;
	fails += CheckTrue(A::min_exponent == -3, "fixpnt<8,4> min_exponent == -3");
	fails += CheckTrue(B::min_exponent == 1, "fixpnt<16,0> min_exponent == 1");
	fails += CheckTrue(double(A::min()) == std::ldexp(1.0, A::min_exponent - 1), "fixpnt<8,4> min() == 2^(min_exponent - 1)");
	fails += CheckTrue(double(B::min()) == std::ldexp(1.0, B::min_exponent - 1), "fixpnt<16,0> min() == 2^(min_exponent - 1)");
	fails += CheckTrue(double(C::min()) == std::ldexp(1.0, C::min_exponent - 1), "fixpnt<32,16> min() == 2^(min_exponent - 1)");
	// max() < 2^max_exponent, as the standard's radix^max_exponent bound
	fails += CheckTrue(double(A::max()) < std::ldexp(1.0, A::max_exponent) && double(A::max()) >= std::ldexp(1.0, A::max_exponent - 1), "fixpnt<8,4> max() in [2^(max_exponent - 1), 2^max_exponent)");
	return fails;
}

}} // namespace sw::universal

// Regression testing guards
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

	std::string test_suite  = "fixpnt special cases (#2111)";
	std::string test_tag    = "special cases";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	std::cout << "scale(fixpnt<8,8> maxneg) = " << scale(fixpnt<8, 8>(SpecificValue::maxneg)) << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyScaleOfMaxneg(), test_tag, "scale(maxneg)");
	nrOfFailedTestCases += ReportTestResult(VerifyAbsOfMaxneg(), test_tag, "abs(maxneg)");
	nrOfFailedTestCases += ReportTestResult(VerifyRoundStyle(), test_tag, "numeric_limits round_style");
	nrOfFailedTestCases += ReportTestResult(VerifyHelpers(), test_tag, "nextafter, nexttoward, rsqrt, fraction_value, integer, fraction");
	nrOfFailedTestCases += ReportTestResult(VerifyAssign(), test_tag, "assign(string)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerComparisons(), test_tag, "integer comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyReviewFindings(), test_tag, "rsqrt without integer bits, parse rounding and negated patterns");
	nrOfFailedTestCases += ReportTestResult(VerifyNegateMaxneg(), test_tag, "-maxneg (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyNonFiniteAndSubnormalConversion(), test_tag, "NaN, inf and subnormal conversion (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryTextRoundTrip(), test_tag, "binary text round trip (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyExpUnderflow(), test_tag, "exp and exp2 underflow (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyNormalize(), test_tag, "normalize into a blocktriple (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyExponentLimits(), test_tag, "numeric_limits exponents (#2258)");
#endif

#if REGRESSION_LEVEL_2
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
