// api.cpp: application programming interface of the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// arithmetic exceptions on: division by zero and NaR operands throw
#define BPOSIT_THROW_ARITHMETIC_EXCEPTION 1
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

int expect(bool ok, const char* what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

// The encoder is constexpr: these are the reference encodings of bposit<8,4,0> (docs/number-systems/bposit.md)
using B840 = sw::universal::bposit<8, 4, 0, std::uint8_t>;
static_assert(B840::encode(false, -4, 1ull, 3u, false) == 0x01, "minpos = 9/128 is 0x01");
static_assert(B840::encode(false, 0, 0ull, 0u, false) == 0x40, "1.0 is 0x40");
static_assert(B840::encode(false, 3, 7ull, 3u, false) == 0x7F, "maxpos = 15 is 0x7F");
static_assert(B840::encode(true, 0, 0ull, 0u, false) == 0xC0, "-1.0 is the two's complement of 0x40");
static_assert(B840::encode(false, -4, 0ull, 0u, false) == 0x01, "2^minscale is the zero pattern: clamps to minpos");
static_assert(B840::encode(false, 9, 0ull, 0u, false) == 0x7F, "above maxpos saturates to maxpos");
static_assert(B840::encode(false, -9, 0ull, 0u, false) == 0x01, "below minpos saturates to minpos");
static_assert(B840::encode(false, -3, 0b0011ull, 4u, false) == 0x0A, "9/128 + 5/64 = 19/128 ties to the even encoding 0x0A = 5/32");
static_assert(sw::universal::bposit16::minscale == -192 && sw::universal::bposit16::maxscale == 191, "rS = 6, eS = 5: 2^-192 .. 2^192");
static_assert(sw::universal::bposit16::fbitsmin == 4 && sw::universal::bposit32::fbitsmin == 20 && sw::universal::bposit64::fbitsmin == 52, "F_min = nbits - 12");

// epsilon() is the gap above 1, 2^-fbits, where that is representable; below the range it is minpos,
// the user's decision on #2336 (bposit/numeric_limits.hpp)
template<typename B>
int VerifyEpsilon(bool report) {
	using sw::universal::SpecificValue;
	const B one(1);
	B next(one);
	++next;
	const B eps = std::numeric_limits<B>::epsilon();
	const bool representable = -static_cast<int>(B::fbits) >= B::minscale;
	const bool ok = representable ? (eps == next - one && eps == B::pow2(-static_cast<int>(B::fbits))) : (eps == B(SpecificValue::minpos));
	return expect(ok, (sw::universal::type_tag(B{}) + " epsilon").c_str(), report);
}

// extraction of a value past long double's range saturates, as the conversions do (#2336): it set
// failbit and left the target unchanged
template<typename B>
int VerifyExtractionRange(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	auto read = [](const char* text, B& v) { std::istringstream in(text); in >> v; return !in.fail(); };
	B v(7);
	f += expect(read("1e5000", v) && v == B(SpecificValue::maxpos), "1e5000 reads as maxpos", report);
	v = 7; f += expect(read("-1e5000", v) && v == B(SpecificValue::maxneg), "-1e5000 reads as maxneg", report);
	v = 7; f += expect(read("1e-5000", v) && v == B(SpecificValue::minpos), "1e-5000 reads as minpos", report);
	v = 7; f += expect(read("-1e-5000", v) && v == B(SpecificValue::minneg), "-1e-5000 reads as minneg", report);
	v = 7; f += expect(read("0e-5000", v) && v.iszero(), "0e-5000 reads as 0", report);
	v = 7; f += expect(read("1.5", v) && v == B(1.5), "1.5 reads as 1.5", report);
	v = 7; f += expect(read("nar", v) && v.isnar(), "nar reads as NaR", report);
	v = 7; f += expect(!read("abc", v) && v == B(7), "a bad token sets failbit and leaves the target", report);
	return f;
}

// a decimal literal rounds once, to the nearest b-posit (#2360). bposit32 has 24 fraction bits at 1,
// so 1 + 2^-25 is the midpoint of 1 and 1 + 2^-24. 2^-80 above it, long double (64 bits) rounded the
// literal onto the midpoint, and the tie went to the even 1.
int VerifyCorrectReading(bool report) {
	using B = sw::universal::bposit32;
	int f = 0;
	auto read = [](const char* text) { std::istringstream in(text); B v(7); in >> v; return v; };
	const B one(1), up = B(1) + B::pow2(-24), up2 = B(1) + B::pow2(-23);
	f += expect(up > one && (up - one) == B::pow2(-24), "bposit32: the ulp at 1 is 2^-24", report);
	f += expect(read("1.00000002980232238769531332718061255302767487140869206996285356581211090087890625") == up,
	            "1 + 2^-25 + 2^-80 rounds up", report);
	f += expect(read("1.00000002980232238769531167281938744697232512859130793003714643418788909912109375") == one,
	            "1 + 2^-25 - 2^-80 rounds down", report);
	f += expect(read("1.0000000298023223876953125") == one, "the midpoint 1 + 2^-25 rounds to the even 1", report);
	f += expect(read("1.0000000894069671630859375") == up2, "the midpoint 1 + 3 * 2^-25 rounds to the even 1 + 2^-23", report);
	f += expect(read("-1.00000002980232238769531332718061255302767487140869206996285356581211090087890625") == -up,
	            "the negative literal rounds by magnitude", report);
	f += expect(read("0.1") == B(0.1) && read("1e-3") == B(1.0e-3), "short literals", report);
	return f;
}

// midpoints where the fraction is short, at bposit32's maxpos and minpos (20 fraction bits), and at 1
// in bposit<64,4,20> (41): each exact midpoint ties to the even encoding, and 2^-60 ulp above or below
// it rounds by the side. An exact midpoint ran all four of operator>>'s widening passes; it now stops
// at the first, where the parse is exact (#2371).
int VerifyExtremeReading(bool report) {
	using sw::universal::SpecificValue;
	using B = sw::universal::bposit32;
	using W = sw::universal::bposit<64, 4, 20, std::uint64_t>;
	int f = 0;
	auto read32 = [](const char* text) { std::istringstream in(text); B v(7); in >> v; return v; };
	auto read64 = [](const char* text) { std::istringstream in(text); W v(7); in >> v; return v; };
	const B maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	B below = maxpos, above = minpos;
	--below;   // 0x1.ffffep+191, even
	++above;   // 0x1.00002p-192, even
	f += expect(double(below) == std::ldexp(0x1.ffffep0, 191) && double(above) == std::ldexp(0x1.00002p0, -192), "bposit32: the neighbours of maxpos and minpos", report);
	f += expect(read32("6277097245653650883302024701487860311680919061439262490624") == below, "bposit32: the midpoint below maxpos ties to the even neighbour", report);
	f += expect(read32("6277097245653650883302027297636289579094733326687427100672") == maxpos, "bposit32: above the midpoint below maxpos rounds to maxpos", report);
	f += expect(read32("6277097245653650883302022105339431044267104796191097880576") == below, "bposit32: below the midpoint below maxpos rounds down", report);
	f += expect(read32("0.000000000000000000000000000000000000000000000000000000000159309419006871125938057979134585650046082156822441885486067776053336070047503351569776804266872631108024746925274327258303941334816045127809047698974609375") == above,
	            "bposit32: the midpoint above minpos ties to the even neighbour", report);
	f += expect(read32("0.00000000000000000000000000000000000000000000000000000000015930941900687112593805811091205994042762246117961752636130537242785334965384772754181461811867626823001965005496645787793630462441708800728999858085783305102457723469549220364493979928965927683748304843902587890625") == above,
	            "bposit32: above the midpoint above minpos rounds up", report);
	f += expect(read32("0.00000000000000000000000000000000000000000000000000000000015930941900687112593805784735711135966454185246526624461083017967881879044115897559773899041506899398602984379558219663867157804521500224832809681709138569897542276530450779635506020071034072316251695156097412109375") == minpos,
	            "bposit32: below the midpoint above minpos rounds to minpos", report);
	W one(1), next(1);
	++next;
	f += expect(double(next) == 1.0 + std::ldexp(1.0, -41), "bposit<64,4,20>: 41 fraction bits at 1", report);
	f += expect(read64("1.000000000000227373675443232059478759765625") == one, "bposit<64,4,20>: the midpoint 1 + 2^-42 ties to the even 1", report);
	f += expect(read64("1.00000000000022737367544323205987319021823550590270586428264139311483660321755451150238513946533203125") == next,
	            "bposit<64,4,20>: above 1 + 2^-42 rounds up", report);
	f += expect(read64("1.00000000000022737367544323205908432931301449409729413571735860688516339678244548849761486053466796875") == one,
	            "bposit<64,4,20>: below 1 + 2^-42 rounds down", report);
	// the efloat parse reports an exact conversion: the reader's stop (#2371)
	{
		using E = sw::universal::bposit_math::wide::efloat_t;
		E y(0);
		y.set_precision(71);
		sw::universal::clear_efloat_exceptions();
		f += expect(parse("1.000000000000227373675443232059478759765625", y) && !sw::universal::has_efloat_exception(sw::universal::ExceptionFlag::Inexact),
		            "efloat: an exact literal raises no Inexact", report);
		f += expect(parse("0.1", y) && sw::universal::has_efloat_exception(sw::universal::ExceptionFlag::Inexact), "efloat: 0.1 raises Inexact", report);
		// 2^-60 has 43 significant digits, more than parse() keeps at first: the dropped digits
		// complete it, so it is exact
		E z(0);
		z.set_precision(32);
		sw::universal::clear_efloat_exceptions();
		f += expect(parse("8.67361737988403547205962240695953369140625e-19", z) && !sw::universal::has_efloat_exception(sw::universal::ExceptionFlag::Inexact)
		            && z == ldexp(E(1), -60), "efloat: 2^-60 in 43 digits is exact at 32 bits", report);
		f += expect(parse("8.67361737988403547205962240695953369140626e-19", z) && sw::universal::has_efloat_exception(sw::universal::ExceptionFlag::Inexact),
		            "efloat: one unit more in the last digit raises Inexact", report);
		sw::universal::clear_efloat_exceptions();
	}
	return f;
}

// past long double's range a b-posit prints through efloat, in the stream's format: defaultfloat is
// %g, as the long double path prints (#2231). It printed %e there: 1.190e+4932 at precision 3 (#2371).
// pow2(16000) is in long double's range where long double is 80 bits or wider, and past it where long
// double is double: either path must print the same text.
int VerifyWidePrinting(bool report) {
	using W = sw::universal::bposit<64, 4, 20, std::uint64_t>;
	int f = 0;
	auto print = [](const W& v, int precision, std::ios_base::fmtflags flags = std::ios_base::fmtflags{}) {
		std::ostringstream o;
		o.flags(o.flags() | flags);
		o << std::setprecision(precision) << v;
		return o.str();
	};
	struct Case { int k; int precision; const char* text; };
	for (const Case c : { Case{ 16000, 3, "3.02e+4816" }, Case{ 16000, 6, "3.01947e+4816" }, Case{ 16384, 3, "1.19e+4932" }, Case{ 16384, 6, "1.18973e+4932" },
	                      Case{ -17000, 3, "3.09e-5118" }, Case{ 20000, 1, "4e+6020" }, Case{ 20000, 0, "4e+6020" } }) {
		const std::string got = print(W::pow2(c.k), c.precision);
		if (got != c.text) {
			++f;
			if (report) std::cerr << "  FAIL pow2(" << c.k << ") at precision " << c.precision << " printed " << got << ", expected " << c.text << '\n';
		}
	}
	f += expect(print(W::pow2(16384), 3, std::ios_base::scientific) == "1.190e+4932", "scientific keeps its digits", report);
	f += expect(print(-W::pow2(16384), 3, std::ios_base::uppercase | std::ios_base::showpos) == "-1.19E+4932", "uppercase, and the sign", report);
	f += expect(print(W::pow2(16384), 4) == "1.19e+4932" && print(W::pow2(16384), 4, std::ios_base::showpoint) == "1.190e+4932",
	            "showpoint keeps the trailing zeros", report);
	f += expect(print(W::pow2(16384), 1, std::ios_base::showpoint) == "1.e+4932", "showpoint keeps the point at precision 1 (%#g)", report);
	f += expect(print(W::pow2(16384), -1) == "1.18973e+4932", "a negative precision is the default 6", report);
	// width and fill: right, left, and internal between the sign and the digits, as a number pads
	auto padded = [](const W& v, std::ios_base::fmtflags adjust) {
		std::ostringstream o;
		o << std::scientific << std::setprecision(3) << std::setfill('_');
		o.setf(adjust, std::ios_base::adjustfield);
		o << std::setw(20) << v << '|' << std::setw(20) << v;   // the width applies to one insertion
		return o.str();
	};
	f += expect(padded(-W::pow2(16384), std::ios_base::internal) == "-________1.190e+4932|-________1.190e+4932", "internal padding after the sign", report);
	f += expect(padded(-W::pow2(16384), std::ios_base::left) == "-1.190e+4932________|-1.190e+4932________", "left padding", report);
	f += expect(padded(W::pow2(16384), std::ios_base::right) == "_________1.190e+4932|_________1.190e+4932", "right padding", report);
	{
		std::ostringstream o;
		o << std::setw(14) << W::pow2(16384) << '|' << W::pow2(16384);
		f += expect(o.str() == " 1.18973e+4932|1.18973e+4932", "the width is reset after one insertion", report);
	}
	// a precision past the exponent prints the fixed form: 2^16384 has 4933 digits, and no fraction.
	// Only the leading digits are compared: efloat's digits past its working precision are zeros (#1150).
	const std::string digits = print(W::pow2(16384), 4940);
	f += expect(digits.size() == 4933u && digits.find_first_of("e.") == std::string::npos && digits.compare(0, 20, "11897314953572317650") == 0,
	            "a precision past the exponent: the integer, trailing zeros dropped", report);
	return f;
}

// bposit<64,4,20> holds 2^+-4194303, past long double's 2^+-16383: its literals are read, and its
// values printed, exactly (#2360). Through strtold "1e5000" read as maxpos, and pow2(20000) printed
// inf, which read back as NaR.
int VerifyWideExtraction(bool report) {
	using sw::universal::SpecificValue;
	using W = sw::universal::bposit<64, 4, 20, std::uint64_t>;
	int f = 0;
	auto read = [](const std::string& text, W& v) { std::istringstream in(text); in >> v; return !in.fail(); };
	W v(7);
	// log2(10^5000) = 16609.64...
	f += expect(read("1e5000", v) && v.scale() == 16609 && v != W(SpecificValue::maxpos), "1e5000 reads in range", report);
	f += expect(read("-1e-5000", v) && v.scale() == -16610 && v != W(SpecificValue::minneg), "-1e-5000 reads in range", report);
	f += expect(read("1e2000000", v) && v == W(SpecificValue::maxpos), "1e2000000 saturates at maxpos", report);
	f += expect(read("1e-2000000", v) && v == W(SpecificValue::minpos), "1e-2000000 saturates at minpos", report);
	f += expect(read("inf", v) && v.isnar(), "inf reads as NaR", report);
	f += expect(read("0e5000", v) && v.iszero(), "0e5000 reads as 0", report);
	// print, then read back: the value comes back when the printed digits determine it
	for (int k : { 20000, -20000, 16384, -16446, 1000000, -1000000 }) {
		for (const W x : { W::pow2(k), W::pow2(k) * W(1.75), -W::pow2(k) * W(1.25) }) {
			std::ostringstream o;
			o << std::setprecision(std::numeric_limits<W>::max_digits10) << x;
			W back(7);
			const bool ok = read(o.str(), back) && back == x && o.str().find("inf") == std::string::npos;
			if (!ok && report) std::cerr << "  round trip of 2^" << k << " multiple: printed " << o.str() << '\n';
			f += ok ? 0 : 1;
		}
	}
	return f;
}

}  // anonymous namespace

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "bposit API";
	std::string test_tag    = "api";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	// triviality: no member initializers, defaulted special members
	ReportTrivialityOfType<bposit16>();
	ReportTrivialityOfType<bposit32>();
	ReportTrivialityOfType<bposit64>();
	ReportTrivialityOfType<B840>();

	{
		int f = 0;
		f += expect(type_tag(bposit16{}) == "bposit< 16, 6, 5, uint16_t>", "type_tag of bposit16", reportTestCases);
		f += expect(is_bposit<bposit32> && !is_bposit<double>, "is_bposit trait", reportTestCases);
		std::cout << bposit_range(bposit16{}) << '\n' << bposit_range(B840{}) << '\n';
		nrOfFailedTestCases += ReportTestResult(f, "bposit", "type tag and traits");
	}

	{
		int f = 0;
		const B840 a(3), b(3.0f), c(3.0), d(3.0l), e(3u);
		f += expect(a == b && b == c && c == d && d == e && double(a) == 3.0, "construction from int, float, double, long double, unsigned", reportTestCases);
		f += expect(B840(1).raw() == 0x40 && B840(-1).raw() == 0xC0, "1 and -1", reportTestCases);
		f += expect(B840(SpecificValue::maxpos).raw() == 0x7F && double(B840(SpecificValue::maxpos)) == 15.0, "maxpos", reportTestCases);
		f += expect(B840(SpecificValue::minpos).raw() == 0x01 && double(B840(SpecificValue::minpos)) == 9.0 / 128.0, "minpos", reportTestCases);
		f += expect(B840(SpecificValue::minneg).raw() == 0xFF && B840(SpecificValue::maxneg).raw() == 0x81, "minneg, maxneg", reportTestCases);
		f += expect(B840(SpecificValue::nar).isnar() && B840(SpecificValue::zero).iszero(), "nar and zero", reportTestCases);
		f += expect(B840(std::numeric_limits<double>::infinity()).isnar() && B840(std::nan("")).isnar(), "inf and NaN convert to NaR", reportTestCases);
		f += expect((-B840(5)).raw() == B840(-5).raw() && (-B840(SpecificValue::nar)).isnar() && (-B840(0)).iszero(), "negation", reportTestCases);
		f += expect(abs(B840(-5)) == B840(5), "abs", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit<8,4,0>", "construction and special values");
	}

	{
		// saturation per the posit standard: never 0, never NaR
		int f = 0;
		f += expect(B840(1.0e-30) == B840(SpecificValue::minpos) && B840(-1.0e-30) == B840(SpecificValue::minneg), "below minpos clamps to +/-minpos", reportTestCases);
		f += expect(B840(1.0e30) == B840(SpecificValue::maxpos) && B840(-1.0e30) == B840(SpecificValue::maxneg), "above maxpos clamps to +/-maxpos", reportTestCases);
		f += expect(B840(SpecificValue::maxpos) * B840(2) == B840(SpecificValue::maxpos), "overflowing product saturates", reportTestCases);
		f += expect(B840(SpecificValue::minpos) / B840(4) == B840(SpecificValue::minpos), "underflowing quotient saturates", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit<8,4,0>", "saturation");
	}

	{
		// regime cap: the extreme encodings keep F_min fraction bits
		int f = 0;
		f += expect(B840(SpecificValue::minpos).regime() == -4 && B840(SpecificValue::minpos).regime_size() == 4, "minpos uses the capped regime", reportTestCases);
		f += expect(B840(SpecificValue::maxpos).regime() == 3 && B840(SpecificValue::maxpos).regime_size() == 4, "maxpos uses the capped regime", reportTestCases);
		f += expect(fraction_bits(B840(SpecificValue::minpos)) == 3 && fraction_bits(B840(1)) == 5, "fraction bits at the extremes and at 1.0", reportTestCases);
		f += expect(to_binary(B840(1)) == "0b0.10..00000", "to_binary of 1.0", reportTestCases);
		f += expect(to_binary(bposit16(1)) == "0b0.10.00000.00000000", "to_binary of bposit16 1.0", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit", "regime cap and fields");
	}

	{
		int f = 0;
		using L = std::numeric_limits<bposit16>;
		f += expect(double(L::epsilon()) == std::ldexp(1.0, -8) && L::digits == 9, "epsilon and digits", reportTestCases);
		// every configuration the regression suite uses, two where 2^-fbits lies below minpos
		f += VerifyEpsilon<B840>(reportTestCases);
		f += VerifyEpsilon<bposit<8, 3, 1>>(reportTestCases);
		f += VerifyEpsilon<bposit<16, 4, 2>>(reportTestCases);
		f += VerifyEpsilon<bposit<16, 5, 2>>(reportTestCases);
		f += VerifyEpsilon<bposit32>(reportTestCases);
		f += VerifyEpsilon<bposit<32, 4, 2>>(reportTestCases);
		f += VerifyEpsilon<bposit<32, 5, 2>>(reportTestCases);
		f += VerifyEpsilon<bposit<32, 6, 8, std::uint32_t>>(reportTestCases);
		f += VerifyEpsilon<bposit64>(reportTestCases);
		f += VerifyEpsilon<bposit<64, 2, 0, std::uint32_t>>(reportTestCases);
		f += expect(std::numeric_limits<bposit<32, 4, 2>>::epsilon() == bposit<32, 4, 2>(SpecificValue::minpos), "bposit<32,4,2> epsilon is minpos", reportTestCases);
		f += expect(L::min() == bposit16(SpecificValue::minpos) && L::max() == bposit16(SpecificValue::maxpos) && L::lowest() == bposit16(SpecificValue::maxneg), "min, max, lowest", reportTestCases);
		f += expect(L::min_exponent == -191 && L::max_exponent == 192 && !L::has_infinity && L::quiet_NaN().isnar(), "exponent range, no infinity, NaR", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit16", "numeric_limits");
	}

	nrOfFailedTestCases += ReportTestResult(VerifyExtractionRange<bposit32>(reportTestCases), "bposit32", "operator>> past long double");
	nrOfFailedTestCases += ReportTestResult(VerifyExtractionRange<bposit<32, 6, 8, std::uint32_t>>(reportTestCases), "bposit<32,6,8>", "operator>> past long double");
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectReading(reportTestCases), "bposit32", "operator>> rounds once");
	nrOfFailedTestCases += ReportTestResult(VerifyWideExtraction(reportTestCases), "bposit<64,4,20>", "operator>> and << past long double");
	nrOfFailedTestCases += ReportTestResult(VerifyExtremeReading(reportTestCases), "bposit", "operator>> midpoints at the extremes");
	nrOfFailedTestCases += ReportTestResult(VerifyWidePrinting(reportTestCases), "bposit<64,4,20>", "operator<< %g past long double");

	{
		int f = 0;
		const bposit32 a(3.0), b(7.0);
		f += expect(double(a + b) == 10.0 && double(a * b) == 21.0 && double(b - a) == 4.0, "exact + * -", reportTestCases);
		f += expect(std::fabs(double(a / b) - 3.0 / 7.0) < 1.0e-7, "division", reportTestCases);
		f += expect(double(a + 1) == 4.0 && double(2.0 * a) == 6.0, "mixed with literals", reportTestCases);
		bposit32 c(1);
		++c;
		f += expect(c > bposit32(1) && (c - bposit32(1)) == std::numeric_limits<bposit32>::epsilon(), "++ steps by epsilon above 1.0", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit32", "arithmetic");
	}

	{
		int f = 0;
		bool threw = false;
		try { bposit16 x = bposit16(1) / bposit16(0); (void)x; } catch (const bposit_divide_by_zero&) { threw = true; }
		f += expect(threw, "division by zero throws bposit_divide_by_zero", reportTestCases);
		threw = false;
		try { bposit16 x = bposit16(SpecificValue::nar) + bposit16(1); (void)x; } catch (const bposit_operand_is_nar&) { threw = true; }
		f += expect(threw, "a NaR operand throws bposit_operand_is_nar", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit16", "arithmetic exceptions");
	}

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception: " << err.what() << std::endl;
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
