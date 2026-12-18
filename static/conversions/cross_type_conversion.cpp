// cross_type_conversion.cpp: test suite for cross-type conversions between Universal number types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <random>
// number system includes
#include <universal/number/posit/posit.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/integer/integer.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/bfloat16/bfloat16.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/hfloat/hfloat.hpp>
// cross-type conversion infrastructure
#include <universal/number/convert/convert.hpp>
// test infrastructure
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

// Verify that the UniversalNumber concept correctly identifies types
template<typename T>
bool VerifyConcept(const std::string& label, bool expected) {
	bool detected = UniversalNumber<T>;
	if (detected != expected) {
		std::cerr << "FAIL: " << label << " concept detection: expected "
		          << (expected ? "true" : "false") << ", got "
		          << (detected ? "true" : "false") << '\n';
		return false;
	}
	return true;
}

// Verify round-trip conversion: Source -> Target -> Source
template<typename Source, typename Target>
int VerifyRoundTrip(double testValue, bool reportTestCases) {
	int nrOfFailedTests = 0;
	Source src(testValue);
	Target tgt = universal_cast<Target>(src);
	Source roundTrip = universal_cast<Source>(tgt);

	double srcVal = static_cast<double>(src);
	double rtVal = static_cast<double>(roundTrip);

	// Allow for representation loss in the intermediate type
	double tgtVal = static_cast<double>(tgt);
	Source expected(tgtVal);  // what we expect after round-trip through Target

	if (static_cast<double>(roundTrip) != static_cast<double>(expected)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: round-trip " << typeid(Source).name()
			          << " -> " << typeid(Target).name()
			          << " -> " << typeid(Source).name()
			          << ": " << srcVal << " -> " << tgtVal
			          << " -> " << rtVal << '\n';
		}
	}
	return nrOfFailedTests;
}

// Verify mixed-type arithmetic
template<typename T1, typename T2>
int VerifyMixedArithmetic(double a, double b, bool reportTestCases) {
	int nrOfFailedTests = 0;
	T1 lhs(a);
	T2 rhs(b);

	double lhsVal = static_cast<double>(lhs);
	double rhsVal = static_cast<double>(rhs);

	using Result = promote_t<T1, T2>;

	// Test addition
	{
		auto result = lhs + rhs;
		double expected = static_cast<double>(Result(lhsVal + rhsVal));
		double got = static_cast<double>(result);
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases) {
				std::cerr << "FAIL: mixed add: " << lhsVal << " + " << rhsVal
				          << " = " << got << " (expected " << expected << ")\n";
			}
		}
	}

	// Test subtraction
	{
		auto result = lhs - rhs;
		double expected = static_cast<double>(Result(lhsVal - rhsVal));
		double got = static_cast<double>(result);
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases) {
				std::cerr << "FAIL: mixed sub: " << lhsVal << " - " << rhsVal
				          << " = " << got << " (expected " << expected << ")\n";
			}
		}
	}

	// Test multiplication
	{
		auto result = lhs * rhs;
		double expected = static_cast<double>(Result(lhsVal * rhsVal));
		double got = static_cast<double>(result);
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases) {
				std::cerr << "FAIL: mixed mul: " << lhsVal << " * " << rhsVal
				          << " = " << got << " (expected " << expected << ")\n";
			}
		}
	}

	// Test division
	if (rhsVal != 0.0) {
		auto result = lhs / rhs;
		double expected = static_cast<double>(Result(lhsVal / rhsVal));
		double got = static_cast<double>(result);
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases) {
				std::cerr << "FAIL: mixed div: " << lhsVal << " / " << rhsVal
				          << " = " << got << " (expected " << expected << ")\n";
			}
		}
	}

	return nrOfFailedTests;
}

// Verify mixed-type comparisons
template<typename T1, typename T2>
int VerifyMixedComparisons(double a, double b, bool reportTestCases) {
	int nrOfFailedTests = 0;
	T1 lhs(a);
	T2 rhs(b);

	double lhsVal = static_cast<double>(lhs);
	double rhsVal = static_cast<double>(rhs);

	if ((lhs == rhs) != (lhsVal == rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed ==: " << lhsVal << " == " << rhsVal << '\n';
		}
	}
	if ((lhs != rhs) != (lhsVal != rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed !=: " << lhsVal << " != " << rhsVal << '\n';
		}
	}
	if ((lhs < rhs) != (lhsVal < rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed <: " << lhsVal << " < " << rhsVal << '\n';
		}
	}
	if ((lhs <= rhs) != (lhsVal <= rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed <=: " << lhsVal << " <= " << rhsVal << '\n';
		}
	}
	if ((lhs > rhs) != (lhsVal > rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed >: " << lhsVal << " > " << rhsVal << '\n';
		}
	}
	if ((lhs >= rhs) != (lhsVal >= rhsVal)) {
		++nrOfFailedTests;
		if (reportTestCases) {
			std::cerr << "FAIL: mixed >=: " << lhsVal << " >= " << rhsVal << '\n';
		}
	}

	return nrOfFailedTests;
}

// Exhaustive cross-cfloat conversion: iterate all source bit patterns and verify
// universal_cast<Target>(src) matches direct construction from double.
// For small cfloat types (nbits <= 16) double is exact so this is a full oracle test.
template<typename Source, typename Target>
int VerifyExhaustiveCfloatConversion(bool reportTestCases) {
	using namespace sw::universal;
	constexpr unsigned NR_SRC = (1u << Source::nbits);
	int nrOfFailures = 0;
	Source src;
	for (unsigned i = 0; i < NR_SRC; ++i) {
		src.setbits(i);
		Target result   = universal_cast<Target>(src);
		Target expected(static_cast<double>(src));
		// NaN != NaN is always true in IEEE 754, so use isnan()
		// to detect matching NaN values instead of operator!=
		bool match = (result.isnan() && expected.isnan()) || (result == expected);
		if (!match) {
			++nrOfFailures;
			if (reportTestCases) {
				std::cerr << "FAIL: " << to_binary(src) << " : " << src
				          << " -> " << to_binary(result)
				          << "  expected " << to_binary(expected) << '\n';
			}
		}
	}
	return nrOfFailures;
}

// Spot-check special values (zero, +inf, -inf, qNaN) for cfloat<32,8> <-> cfloat<16,5>.
// Double is exact for these encodings so universal_cast must preserve them exactly.
int VerifyCfloatSpecialValueConversions(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailures = 0;

	// cfloat<32,8> -> cfloat<16,5>
	{
		using Src = cfloat<32, 8, uint8_t>;
		using Tgt = cfloat<16, 5, uint8_t>;

		// +zero
		{
			Src src(SpecificValue::zero);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.iszero()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<32,8> +zero -> cfloat<16,5>: " << result << '\n';
			}
		}
		// +inf
		{
			Src src(SpecificValue::infpos);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isinf() || result.sign()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<32,8> +inf -> cfloat<16,5>: " << result << '\n';
			}
		}
		// -inf
		{
			Src src(SpecificValue::infneg);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isinf() || !result.sign()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<32,8> -inf -> cfloat<16,5>: " << result << '\n';
			}
		}
		// qNaN
		{
			Src src(SpecificValue::qnan);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isnan()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<32,8> qNaN -> cfloat<16,5>: " << result << '\n';
			}
		}
	}

	// cfloat<16,5> -> cfloat<32,8>
	{
		using Src = cfloat<16, 5, uint8_t>;
		using Tgt = cfloat<32, 8, uint8_t>;

		// +zero
		{
			Src src(SpecificValue::zero);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.iszero()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<16,5> +zero -> cfloat<32,8>: " << result << '\n';
			}
		}
		// +inf
		{
			Src src(SpecificValue::infpos);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isinf() || result.sign()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<16,5> +inf -> cfloat<32,8>: " << result << '\n';
			}
		}
		// -inf
		{
			Src src(SpecificValue::infneg);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isinf() || !result.sign()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<16,5> -inf -> cfloat<32,8>: " << result << '\n';
			}
		}
		// qNaN
		{
			Src src(SpecificValue::qnan);
			Tgt result = universal_cast<Tgt>(src);
			if (!result.isnan()) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: cfloat<16,5> qNaN -> cfloat<32,8>: " << result << '\n';
			}
		}
	}

	return nrOfFailures;
}

// casts wider than the long double / double intermediate keep the source's bits (#2133): they used to
// keep at most 64 bits on every platform. The references are built from the source's own limbs.
// integer and fixed-point sources keep the plain path: their conversion from double saturates, and
// an unsigned kind's subtraction is domain checked (NaturalNumber 42 - 42 threw inside noexcept)
static_assert(!detail::double_expansion_castable<qd, integer<64, std::uint32_t>>, "integer source is not split");
static_assert(!detail::double_expansion_castable<qd, integer<16, std::uint8_t, IntegerNumberType::NaturalNumber>>, "NaturalNumber source is not split");
static_assert(detail::double_expansion_castable<qd, dd> && detail::double_expansion_castable<dd, qd>, "dd and qd are split");
// only binary types opt in: lns and hfloat keep the plain path (#2133)
static_assert(!detail::double_expansion_castable<qd, lns<16, 8>>, "lns source is not split");
static_assert(!detail::double_expansion_castable<hfloat<28, 7>, dd>, "hfloat target is not accumulated");

int VerifyWidePrecisionCast(bool reportTestCases) {
	int nrOfFailures = 0;
	auto fail = [&](const char* what) { ++nrOfFailures; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	const double values[] = { 1.0 / 3.0, -2.0 / 7.0, 1.0e10 / 3.0, 3.0e-200 / 7.0, 0.1 };
	for (double v : values) {
		// a dd with a full second limb: v / 3 at dd precision
		const dd x = dd(v) / dd(3.0);
		// dd -> qd: every bit, the qd sum of the two limbs
		const qd q = universal_cast<qd>(x);
		if (!(q == qd(x[0]) + qd(x[1]))) fail("dd -> qd keeps both limbs");
		// and back: dd -> qd -> dd is the identity
		if (!(universal_cast<dd>(q) == x)) fail("dd -> qd -> dd round trip");
		qd target;
		universal_assign(target, x);
		if (!(target == q)) fail("universal_assign<qd>(dd) matches universal_cast");
		// qd -> dd with three parts, the last below dd's precision: one rounding, at the end, so the
		// result is the dd nearest the qd value; with four parts it would round twice and takes the
		// plain path, never worse than it
		{
			const qd y = qd(x[0]) + qd(x[1]) + qd(std::ldexp(x[1], -60));
			const dd d = universal_cast<dd>(y);
			const qd err = abs(qd(d[0]) + qd(d[1]) - y);
			if (!(err <= abs(y) * qd(std::ldexp(1.0, -106)))) fail("qd(3 parts) -> dd rounds once, to nearest");
			const qd y4 = qd(v) / qd(3.0);
			const dd d4 = universal_cast<dd>(y4);
#if LONG_DOUBLE_SUPPORT
			// the plain path's value: the long double, as the sum of its two doubles
			const long double ld = static_cast<long double>(y4);
			const double ldHi = static_cast<double>(ld);
			const double ldLo = static_cast<double>(ld - static_cast<long double>(ldHi));
			const qd plainErr = abs(qd(ldHi) + qd(ldLo) - y4);
			if (!(abs(qd(d4[0]) + qd(d4[1]) - y4) <= plainErr)) fail("qd(4 parts) -> dd no worse than the plain path");
#else
			(void)d4;
#endif
		}
		// dd -> cfloat<128,15> -> dd: the cfloat holds 112 fraction bits, so the round trip is exact
		using C = cfloat<128, 15, std::uint32_t, true, false, false>;
		if (!(universal_cast<dd>(universal_cast<C>(x)) == x)) fail("dd -> cfloat<128,15> -> dd round trip");
	}
	// casts that do not take the expansion, where the plain long double path is exact on a 64-bit long
	// double. Neither an integer source nor an hfloat target is a binary expansion type (#2133; see the
	// static_asserts above), so these never enter the expansion; they pin the plain path's value on
	// inputs that fooled the expansion's earlier, structural admission test:
	//   an integer source: Source(2^63) saturates back to 2^63 - 1, so the split accepted the wrong part
	//   a part the target flushes: dd(2^-259 + 2^-319) -> hfloat<28,7>, whose min() is 2^-260, dropped
	//   2^-319 although the whole value, 2^-259 (1 + 2^-60), fits in its 112 fraction bits
#if LONG_DOUBLE_SUPPORT
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		const integer<64, std::uint32_t> big(0x7FFFFFFFFFFFFFFFll);
		if (!(universal_cast<qd>(big) == qd(std::ldexp(1.0, 63)) - qd(1.0))) fail("integer<64> 2^63 - 1 -> qd is exact");
		using H = hfloat<28, 7>;
		const dd tiny = dd(std::ldexp(1.0, -259)) + dd(std::ldexp(1.0, -319));
		const H expected(std::ldexp(1.0L, -259) + std::ldexp(1.0L, -319));
		if (!(to_hex(universal_cast<H>(tiny)) == to_hex(expected))) fail("dd(2^-259 + 2^-319) -> hfloat<28,7> keeps 2^-319");
	}
#endif
	// lns: sqrt(2) is not a sum of doubles; the plain long double path keeps 64 bits of it on x87, where
	// the expansion reported one exact part of 53 (#2133)
#if LONG_DOUBLE_SUPPORT
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		using L = lns<16, 8>;
		L r2;
		r2.setbits(0x80);   // 2^(128 / 256) = sqrt(2)
		const qd viaCast = universal_cast<qd>(r2);
		const long double ld = static_cast<long double>(r2);
		const double ldHi = static_cast<double>(ld);
		const qd viaLd = qd(ldHi) + qd(static_cast<double>(ld - static_cast<long double>(ldHi)));
		if (!(viaCast == viaLd)) fail("lns sqrt(2) -> qd keeps the long double path's bits");
	}
	// hfloat near its maxpos (plain path; hfloat is not an expansion target): hfloat<14,5> has maxpos
	// 16^15 (1 - 16^-14) = 2^60 - 2^4, whose double rounds up to 2^60; dd(2^60 - 1) saturates to that
	// maxpos on the plain path. When the expansion admitted hfloat, the part 2^60 saturated, read as
	// exact, and the sum gave maxpos - 1
	{
		using H14 = hfloat<14, 5>;
		const dd x60 = dd(std::ldexp(1.0, 60)) + dd(-1.0);
		const H14 expected(std::ldexp(1.0L, 60) - 1.0L);
		if (!(to_hex(universal_cast<H14>(x60)) == to_hex(expected))) fail("dd(2^60 - 1) -> hfloat<14,5> is the plain path's value");
	}
	// the target bound in cast_via_double_expansion, on a saturating cfloat (#2139): cfloat<72,5> holds
	// 66 fraction bits and has max() = 2^16 - 2^-51, whose double rounds up to 2^16. dd(2^16, -2^-42)
	// fits, 58 bits below max(), but its leading part 2^16 does not: Target(2^16) saturates to max(),
	// which reads back as 2^16, so without the bound the part passed as exact and the sum gave
	// max() - 2^-42 = 2^16 - 2^-42 - 2^-51. With the bound the expansion declines and the plain long
	// double path converts the value exactly. Only a 64-bit long double tells the two apart: through a
	// 53-bit intermediate the plain path rounds the value to 2^16 and saturates to max() as well.
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		using C72 = cfloat<72, 5, std::uint32_t, true, false, true>;
		static_assert(detail::double_expansion_castable<C72, dd>, "dd -> saturating cfloat takes the expansion");
		const dd x16(std::ldexp(1.0, 16), -std::ldexp(1.0, -42));
		const C72 expected(std::ldexp(1.0L, 16) - std::ldexp(1.0L, -42));
		const C72 cmax(SpecificValue::maxpos);
		if (!(static_cast<double>(cmax) == std::ldexp(1.0, 16))) fail("cfloat<72,5> max() reads back as 2^16 (test premise)");
		if (!(expected < cmax)) fail("dd(2^16 - 2^-42) lies below cfloat<72,5> max() (test premise)");
		if (!(universal_cast<C72>(x16) == expected)) fail("dd(2^16 - 2^-42) -> saturating cfloat<72,5> via universal_cast is exact");
		C72 assigned;
		universal_assign(assigned, x16);
		if (!(assigned == expected)) fail("dd(2^16 - 2^-42) -> saturating cfloat<72,5> via universal_assign is exact");
	}
#endif
	// plain path (hfloat is not an expansion target): dd(2^400, -2^340) -> hfloat<6,7> saturates. When
	// the expansion admitted hfloat, the parts summed maxpos and maxneg to 0
	{
		using H6 = hfloat<6, 7>;
		const dd huge = dd(std::ldexp(1.0, 400)) + dd(-std::ldexp(1.0, 340));
		if (!(to_hex(universal_cast<H6>(huge)) == to_hex(H6(SpecificValue::maxpos)))) fail("dd(2^400 - 2^340) -> hfloat<6,7> saturates to maxpos");
	}
	// plain path (hfloat is not an expansion target): qd(1, 2^-54, -2^-108) -> hfloat<14,7> is above 1,
	// and truncation gives 1. When the expansion admitted hfloat, it truncated 1 + 2^-54 to 1, then
	// 1 - 2^-108 to 1 - 2^-56
	{
		using H14 = hfloat<14, 7>;
		const qd q3 = qd(1.0) + qd(std::ldexp(1.0, -54)) + qd(-std::ldexp(1.0, -108));
		if (!(to_hex(universal_cast<H14>(q3)) == to_hex(H14(1.0)))) fail("qd(1 + 2^-54 - 2^-108) -> hfloat<14,7> truncates to 1");
	}
	// non-finite values keep the plain path
	if (!universal_cast<qd>(dd(std::numeric_limits<double>::infinity())).isinf()) fail("dd inf -> qd inf");
	if (!universal_cast<qd>(dd(std::numeric_limits<double>::quiet_NaN())).isnan()) fail("dd NaN -> qd NaN");
	if (!universal_cast<qd>(dd(0.0)).iszero()) fail("dd 0 -> qd 0");
	return nrOfFailures;
}

// Narrowing casts round once (#2149). Each case sits just off a target tie: the value is a target
// number f plus half its unit in the last place, plus or minus a part far below the intermediate's
// precision. Rounded once, the value goes to the neighbour on the side of that small part; the old
// path rounded to the long double or double first, landed on the tie, and rounded it to even, which
// is wrong for half of these cases.
template<typename Target, typename Source>
int VerifyNarrowingTies(const char* label, int targetFractionBits, int smallExponent, int binadeShift, bool reportTestCases) {
	int nrOfFailures = 0;
	const double unit = std::ldexp(1.0, -targetFractionBits);   // the unit in the last place of [1, 2)
	// f = 1 + k * unit: an even and an odd last bit, in [1, 2) and scaled by 2^-binadeShift and
	// 2^binadeShift, which stay inside the target's normal range
	const int ks[] = { 0, 1, 2, 3, 6, 7 };
	const int scales[] = { 0, -binadeShift, binadeShift };
	for (int scale : scales) {
		for (int k : ks) {
			for (int sign : { +1, -1 }) {
				for (int side : { +1, -1 }) {
					const double f = sign * std::ldexp(1.0 + k * unit, scale);
					const double half = sign * std::ldexp(0.5 * unit, scale);
					const double tiny = side * sign * std::ldexp(1.0, smallExponent + scale);
					const Source x = Source(f) + Source(half) + Source(tiny);   // exact in the source
					const double expected = (side > 0) ? sign * std::ldexp(1.0 + (k + 1) * unit, scale) : f;
					const Target viaCast = universal_cast<Target>(x);
					Target viaAssign;
					universal_assign(viaAssign, x);
					if (static_cast<double>(viaCast) != expected || static_cast<double>(viaAssign) != expected) {
						++nrOfFailures;
						if (reportTestCases) {
							std::cerr << "FAIL: " << label << " k " << k << " scale " << scale << " sign " << sign << " side " << side
							          << " : " << std::setprecision(17) << static_cast<double>(viaCast) << " expected " << expected << '\n';
						}
					}
				}
			}
		}
	}
	return nrOfFailures;
}

int VerifyNarrowingRoundsOnce(bool reportTestCases) {
	int nrOfFailures = 0;
	auto fail = [&](const char* what) { ++nrOfFailures; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	// the sweep's cases (#2147)
	{
		const dd x = dd(1.0 + std::ldexp(1.0, -24)) + dd(std::ldexp(1.0, -100));
		if (!(static_cast<double>(universal_cast<cfloat<32, 8>>(x)) == 1.0 + std::ldexp(1.0, -23))) fail("dd(1 + 2^-24 + 2^-100) -> cfloat<32,8> is 1 + 2^-23");
		const dd y = dd(1.0 + std::ldexp(1.0, -11)) + dd(std::ldexp(1.0, -100));
		if (!(static_cast<double>(universal_cast<cfloat<16, 5>>(y)) == 1.0 + std::ldexp(1.0, -10))) fail("dd(1 + 2^-11 + 2^-100) -> cfloat<16,5> is 1 + 2^-10");
		const qd z = qd(1.0 + std::ldexp(1.0, -24)) + qd(std::ldexp(1.0, -100));
		if (!(static_cast<double>(universal_cast<cfloat<32, 8>>(z)) == 1.0 + std::ldexp(1.0, -23))) fail("qd(1 + 2^-24 + 2^-100) -> cfloat<32,8> is 1 + 2^-23");
		using C128 = cfloat<128, 15, std::uint32_t, true, false, false>;
		C128 c(1.0);
		c += C128(std::ldexp(1.0, -53));
		c += C128(std::ldexp(1.0, -112));
		if (!(static_cast<double>(universal_cast<cfloat<64, 11, std::uint32_t, true, false, false>>(c)) == 1.0 + std::ldexp(1.0, -52))) fail("cfloat<128,15>(1 + 2^-53 + 2^-112) -> cfloat<64,11> is 1 + 2^-52");
	}
	// an exact source with non-canonical qd limbs: (1, 2^-23, 2^-24, 0) is 1 + 2^-23 + 2^-24 exactly, a
	// cfloat<32,8> tie that goes to even, 1 + 2^-22. The exactness test compared limbs and took the
	// inexact branch, which rounded to 1 + 2^-23
	{
		const qd raw(1.0, std::ldexp(1.0, -23), std::ldexp(1.0, -24), 0.0);
		if (!(static_cast<double>(universal_cast<cfloat<32, 8>>(raw)) == 1.0 + std::ldexp(1.0, -22))) fail("qd limbs (1, 2^-23, 2^-24, 0) -> cfloat<32,8> is the tie rounded to even, 1 + 2^-22");
	}
	// a no-subnormal cfloat source flushes the residual: cfloat<128,5> (min normal 2^-14) holding
	// 1 + 2^-24 + 2^-60 gave src - double(src) = 2^-60 -> 0, read as exact, and the tie went to even, 1
	{
		using C5 = cfloat<128, 5, std::uint32_t, false, false, false>;
		C5 c(1.0);
		c.setbit(122u - 24u);   // fraction bit for 2^-24 (122 fraction bits)
		c.setbit(122u - 60u);   // fraction bit for 2^-60
		if (!(static_cast<double>(c) == 1.0 + std::ldexp(1.0, -24))) fail("cfloat<128,5> 1 + 2^-24 + 2^-60 reads as 1 + 2^-24 in double (test premise)");
		if (!(static_cast<double>(universal_cast<cfloat<32, 8>>(c)) == 1.0 + std::ldexp(1.0, -23))) fail("cfloat<128,5>(1 + 2^-24 + 2^-60) -> cfloat<32,8> is 1 + 2^-23");
		cfloat<32, 8> assigned;
		universal_assign(assigned, c);
		if (!(static_cast<double>(assigned) == 1.0 + std::ldexp(1.0, -23))) fail("universal_assign cfloat<128,5>(1 + 2^-24 + 2^-60) -> cfloat<32,8> is 1 + 2^-23");
	}
	// at a no-subnormal source's min normal the midpoint's halves flush: cfloat<128,5> 2^-14 + 2^-68 ->
	// cfloat<58,5> (52 fraction bits, no subnormals) is 2^-14, below the midpoint 2^-14 + 2^-67, but
	// the halves of 2^-14 and 2^-14 + 2^-66 are below 2^-14, flushed, and the cast returned the upper end
	{
		using C5 = cfloat<128, 5, std::uint32_t, false, false, false>;
		using C58 = cfloat<58, 5, std::uint32_t, false, false, false>;
		C5 c(std::ldexp(1.0, -14));
		c.setbit(122u - 54u);   // 2^-14 * 2^-54 = 2^-68
		if (!(static_cast<double>(universal_cast<C58>(c)) == std::ldexp(1.0, -14))) fail("cfloat<128,5>(2^-14 + 2^-68) -> cfloat<58,5> is 2^-14");
		C5 up(std::ldexp(1.0, -14));
		up.setbit(122u - 53u);  // 2^-67, half a cfloat<58,5> ulp at 2^-14 ...
		up.setbit(122u - 60u);  // ... plus 2^-74: past the midpoint, rounds up
		if (!(static_cast<double>(universal_cast<C58>(up)) == std::ldexp(1.0, -14) + std::ldexp(1.0, -66))) fail("cfloat<128,5>(2^-14 + 2^-67 + 2^-74) -> cfloat<58,5> is 2^-14 + 2^-66");
	}
	// limbs out of magnitude order: qd(2^-60, 1, 2^-24, 0) is 1 + 2^-24 + 2^-60, just past a cfloat<32,8>
	// tie; adding zero ran qd's addition, which assumes the larger limb first, lost 2^-60, and the tie
	// went to even, 1
	{
		const qd raw(std::ldexp(1.0, -60), 1.0, std::ldexp(1.0, -24), 0.0);
		if (!(static_cast<double>(universal_cast<cfloat<32, 8>>(raw)) == 1.0 + std::ldexp(1.0, -23))) fail("qd limbs (2^-60, 1, 2^-24, 0) -> cfloat<32,8> is 1 + 2^-23");
		cfloat<32, 8> assigned;
		universal_assign(assigned, raw);
		if (!(static_cast<double>(assigned) == 1.0 + std::ldexp(1.0, -23))) fail("universal_assign qd limbs (2^-60, 1, 2^-24, 0) -> cfloat<32,8> is 1 + 2^-23");
	}
	// a qd whose limb sum rounds twice: qd(1, 2^-53, 2^-60, 0) sums to 1 in double (1 + 2^-53 is a tie),
	// while the value rounds to 1 + 2^-52; a double-precision target must get 1 + 2^-52
	{
		const qd raw(1.0, std::ldexp(1.0, -53), std::ldexp(1.0, -60), 0.0);
		if (!(static_cast<double>(universal_cast<cfloat<64, 11, std::uint32_t, true, false, false>>(raw)) == 1.0 + std::ldexp(1.0, -52))) fail("qd limbs (1, 2^-53, 2^-60, 0) -> cfloat<64,11> is 1 + 2^-52");
	}
	// a 51-fraction-bit target has one bit less than double: a double round to odd lacks a spare bit,
	// and where long double is double as well (MSVC, Apple arm64) it rounded twice. cfloat<128,15>(1 + 2^-52 + 2^-112)
	// -> cfloat<63,11> is just past the midpoint 1 + 2^-52 and rounds up to 1 + 2^-51, not to 1
	{
		using C128 = cfloat<128, 15, std::uint32_t, true, false, false>;
		using C63 = cfloat<63, 11, std::uint32_t, true, false, false>;
		static_assert(precision_bits_v<C63> == 51u, "cfloat<63,11> has 51 fraction bits");
		for (int sign : { +1, -1 }) {
			C128 c(sign * 1.0);
			c += C128(sign * std::ldexp(1.0, -52));
			c += C128(sign * std::ldexp(1.0, -112));
			const double expected = sign * (1.0 + std::ldexp(1.0, -51));
			C63 assigned;
			universal_assign(assigned, c);
			if (!(static_cast<double>(universal_cast<C63>(c)) == expected) || !(static_cast<double>(assigned) == expected)) fail("cfloat<128,15>(+-(1 + 2^-52 + 2^-112)) -> cfloat<63,11> is +-(1 + 2^-51)");
			// below the midpoint, and at it (a tie to even, 1)
			C128 below(sign * 1.0);
			below += C128(sign * std::ldexp(1.0, -52));
			below -= C128(sign * std::ldexp(1.0, -112));
			if (!(static_cast<double>(universal_cast<C63>(below)) == sign * 1.0)) fail("cfloat<128,15>(+-(1 + 2^-52 - 2^-112)) -> cfloat<63,11> is +-1");
			C128 tie(sign * 1.0);
			tie += C128(sign * std::ldexp(1.0, -52));
			if (!(static_cast<double>(universal_cast<C63>(tie)) == sign * 1.0)) fail("cfloat<128,15>(+-(1 + 2^-52)) -> cfloat<63,11> ties to even, +-1");
			// the grid rounding itself, directly: a tie to the odd neighbour's other side (1 + 3 * 2^-52 -> 1 + 2^-50)
			// and the step down at a power of two (2 - 2^-60 lies below h = 2)
			double r = 0.0;
			if (!detail::round_to_nearest_bits(c, 52, r) || r != expected) fail("round_to_nearest_bits(1 + 2^-52 + 2^-112, 52)");
			if (!detail::round_to_nearest_bits(below, 52, r) || r != sign * 1.0) fail("round_to_nearest_bits(1 + 2^-52 - 2^-112, 52)");
			if (!detail::round_to_nearest_bits(tie, 52, r) || r != sign * 1.0) fail("round_to_nearest_bits(1 + 2^-52, 52) ties to even");
			C128 tie3(sign * 1.0);
			tie3 += C128(sign * 3.0 * std::ldexp(1.0, -52));
			if (!detail::round_to_nearest_bits(tie3, 52, r) || r != sign * (1.0 + std::ldexp(1.0, -50))) fail("round_to_nearest_bits(1 + 3 * 2^-52, 52) ties to even, 1 + 2^-50");
			C128 justBelowTwo(sign * 2.0);
			justBelowTwo -= C128(sign * std::ldexp(1.0, -60));
			if (!detail::round_to_nearest_bits(justBelowTwo, 52, r) || r != sign * 2.0) fail("round_to_nearest_bits(2 - 2^-60, 52) is 2");
			C128 belowTwo(sign * 2.0);
			belowTwo -= C128(sign * (std::ldexp(1.0, -51) + std::ldexp(1.0, -60)));   // just below the grid point 2 - 2^-51
			if (!detail::round_to_nearest_bits(belowTwo, 52, r) || r != sign * (2.0 - std::ldexp(1.0, -51) * 1.0)) fail("round_to_nearest_bits(2 - 2^-51 - 2^-60, 52) is 2 - 2^-51");
		}
	}
	// a grid point past the source's max(): cfloat<128,5> 2^16 - 2^-40 lies between cfloat<57,5>'s
	// maxpos 2^16 - 2^-36 and 2^16, past their midpoint, so it rounds to 2^16, which overflows to
	// inf. Source(2^16) is infinite, and the midpoint test lost it: the cast gave maxpos
	{
		using C5 = cfloat<128, 5, std::uint32_t, false, false, false>;
		using C57 = cfloat<57, 5, std::uint32_t, false, false, false>;
		static_assert(precision_bits_v<C57> == 51u, "cfloat<57,5> has 51 fraction bits");
		C5 top(65536.0 - std::ldexp(1.0, -36));
		// + 2^-37 + 2^-38 + 2^-39 + 2^-40 = 2^16 - 2^-40, as fraction bits: those powers are below the
		// source's min normal 2^-14, so they cannot be added as values (the binade is 2^15, so bit
		// 122 - (15 + k) is 2^-k)
		for (int k = 37; k <= 40; ++k) top.setbit(static_cast<unsigned>(122 - (15 + k)));
#if LONG_DOUBLE_SUPPORT
		if constexpr (std::numeric_limits<long double>::digits >= 64) {
			if (!(static_cast<long double>(top) == 65536.0L - std::ldexp(1.0L, -40))) fail("cfloat<128,5> holds 2^16 - 2^-40 (test premise)");
		}
#endif
		C57 assigned;
		universal_assign(assigned, top);
		if (!universal_cast<C57>(top).isinf() || !assigned.isinf()) fail("cfloat<128,5>(2^16 - 2^-40) -> cfloat<57,5> overflows to inf");
		double r = 0.0;
		if (detail::round_to_nearest_bits(top, 52, r)) fail("round_to_nearest_bits declines when a grid point is past the source's max()");
	}
	// a target without subnormals flushes a value below its min normal before rounding: cfloat<128,15>
	// 2^-14 - 2^-69 -> cfloat<58,5> or cfloat<57,5> (no subnormals, min normal 2^-14) is 0, and the
	// round-to-nearest shortcuts rounded it up to 2^-14 first; 2^-14 itself stays 2^-14
	{
		using C128 = cfloat<128, 15, std::uint32_t, true, false, false>;
		using C58 = cfloat<58, 5, std::uint32_t, false, false, false>;
		using C57 = cfloat<57, 5, std::uint32_t, false, false, false>;
		for (int sign : { +1, -1 }) {
			C128 below(sign * std::ldexp(1.0, -14));
			below -= C128(sign * std::ldexp(1.0, -69));
			C58 a58;
			universal_assign(a58, below);
			if (!universal_cast<C58>(below).iszero() || !a58.iszero()) fail("cfloat<128,15>(+-(2^-14 - 2^-69)) -> cfloat<58,5> without subnormals flushes to 0");
			if (!universal_cast<C57>(below).iszero()) fail("cfloat<128,15>(+-(2^-14 - 2^-69)) -> cfloat<57,5> without subnormals flushes to 0");
			const C128 exact(sign * std::ldexp(1.0, -14));
			if (!(static_cast<double>(universal_cast<C58>(exact)) == sign * std::ldexp(1.0, -14))) fail("cfloat<128,15>(+-2^-14) -> cfloat<58,5> is +-2^-14");
			if (!(static_cast<double>(universal_cast<C57>(exact)) == sign * std::ldexp(1.0, -14))) fail("cfloat<128,15>(+-2^-14) -> cfloat<57,5> is +-2^-14");
		}
	}
	// ties at both parities, both signs, both sides, three binades
	nrOfFailures += VerifyNarrowingTies<cfloat<32, 8, std::uint32_t, true, false, false>, dd>("dd -> cfloat<32,8>", 23, -100, 40, reportTestCases);
	nrOfFailures += VerifyNarrowingTies<cfloat<16, 5, std::uint16_t, true, false, false>, dd>("dd -> cfloat<16,5>", 10, -100, 8, reportTestCases);
	nrOfFailures += VerifyNarrowingTies<cfloat<32, 8, std::uint32_t, true, false, false>, qd>("qd -> cfloat<32,8>", 23, -150, 40, reportTestCases);
	nrOfFailures += VerifyNarrowingTies<cfloat<64, 11, std::uint32_t, true, false, false>, cfloat<128, 15, std::uint32_t, true, false, false>>("cfloat<128,15> -> cfloat<64,11>", 52, -112, 40, reportTestCases);
	nrOfFailures += VerifyNarrowingTies<cfloat<64, 11, std::uint32_t, true, false, false>, dd>("dd -> cfloat<64,11>", 52, -100, 40, reportTestCases);
	// a zero and the non-finite values keep the plain path, the sign of a zero included
	if (!std::signbit(static_cast<double>(universal_cast<cfloat<32, 8>>(-dd(0.0))))) fail("dd -0 -> cfloat<32,8> is -0");
	if (!universal_cast<cfloat<32, 8>>(dd(std::numeric_limits<double>::infinity())).isinf()) fail("dd inf -> cfloat<32,8> inf");
	if (!universal_cast<cfloat<32, 8>>(dd(std::numeric_limits<double>::quiet_NaN())).isnan()) fail("dd NaN -> cfloat<32,8> NaN");
	// dd and qd are not fixed-precision targets: a round to odd is not undone by them, so they never
	// take the round-once path, whatever the long double (binary128 on aarch64 Linux admitted dd)
	static_assert(!detail::narrowing_round_once_v<dd, qd>, "dd is not a round-once target");
	static_assert(!detail::narrowing_round_once_v<qd, cfloat<256, 19, std::uint32_t, true, false, false>>, "qd is not a round-once target");
	static_assert(detail::narrowing_round_once_v<cfloat<32, 8, std::uint32_t, true, false, false>, dd>, "a cfloat narrower than double is");
	// a narrowing cast to a target wider than the intermediate accumulates every part: qd(1, 2^-80,
	// 2^-160, 2^-240) -> dd rounds at the third part with a fourth to come, and used to decline to the
	// plain path, which kept 64 bits (53 without long double) and returned 1, dropping 2^-80
	{
		const qd q = qd(1.0) + qd(std::ldexp(1.0, -80)) + qd(std::ldexp(1.0, -160)) + qd(std::ldexp(1.0, -240));
		const dd d = universal_cast<dd>(q);
		if (!(d[0] == 1.0 && d[1] == std::ldexp(1.0, -80))) fail("qd(1 + 2^-80 + 2^-160 + 2^-240) -> dd keeps 2^-80");
	}
	// outside double's normal range the round to odd goes through long double, where it has 64 bits:
	// through double it declined, and the plain path rounded twice. cfloat<128,15>(2^2000 + 2^1949 +
	// 2^1888) -> cfloat<64,13> (50 fraction bits): the long double drops 2^1888 and leaves the tie
	// 2^2000 + 2^1949, which went to even, 2^2000; rounded once it is 2^2000 + 2^1950. And
	// 2^-1023 + 2^-1075 + 2^-1135 -> cfloat<64,11> with subnormals, whose last place there is 2^-1074:
	// 2^-1023, not 2^-1023 + 2^-1074, through the tie
#if LONG_DOUBLE_SUPPORT
	if constexpr (std::numeric_limits<long double>::digits >= 64 && std::numeric_limits<long double>::max_exponent > 2001) {
		using C128 = cfloat<128, 15, std::uint32_t, true, false, false>;
		C128 big(std::ldexp(1.0L, 2000));
		big += C128(std::ldexp(1.0L, 1949));
		big += C128(std::ldexp(1.0L, 1888));
		using C64e13 = cfloat<64, 13, std::uint32_t, true, false, false>;
		const C64e13 expectedBig(std::ldexp(1.0L, 2000) + std::ldexp(1.0L, 1950));
		if (!(universal_cast<C64e13>(big) == expectedBig)) fail("cfloat<128,15>(2^2000 + 2^1949 + 2^1888) -> cfloat<64,13> is 2^2000 + 2^1950");
		C128 small(std::ldexp(1.0L, -1023));
		small += C128(std::ldexp(1.0L, -1075));
		small += C128(std::ldexp(1.0L, -1135));
		using C64 = cfloat<64, 11, std::uint32_t, true, false, false>;
		const double expectedSmall = std::ldexp(1.0, -1023) + std::ldexp(1.0, -1074);
		if (!(static_cast<double>(universal_cast<C64>(small)) == expectedSmall)) fail("cfloat<128,15>(2^-1023 + 2^-1075 + 2^-1135) -> cfloat<64,11> is 2^-1023 + 2^-1074");
	}
#endif
	// exactPart's read-back check: a part the target flushes to zero is not exact. cfloat<80,11> without
	// subnormals has min() = 2^-1022, so the part 2^-1060 of dd(2^-1000 + 2^-1060) flushes; without the
	// check it was summed as 0 and the cast returned 2^-1000. The expansion declines and the plain long
	// double path holds the whole value, 2^-1000 (1 + 2^-60), in its 64 bits.
#if LONG_DOUBLE_SUPPORT
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		using C80 = cfloat<80, 11, std::uint32_t, false, false, false>;
		const dd x = dd(std::ldexp(1.0, -1000)) + dd(std::ldexp(1.0, -1060));
		const C80 expected(std::ldexp(1.0L, -1000) + std::ldexp(1.0L, -1060));
		if (!(expected != C80(std::ldexp(1.0, -1000)))) fail("cfloat<80,11> holds 2^-1000 + 2^-1060 (test premise)");
		if (!(universal_cast<C80>(x) == expected)) fail("dd(2^-1000 + 2^-1060) -> cfloat<80,11> without subnormals keeps 2^-1060");
	}
#endif
	return nrOfFailures;
}

// Values past double's range (#2202): the cast and the mixed operators went through double, which
// overflowed or flushed them. posit<32,6> reaches 2^1920 and 2^-1920, cfloat<32,12> 2^2047 and
// (subnormal) 2^-2065.
int VerifyBeyondDoubleRange(bool reportTestCases) {
	using P = posit<32, 6>;
	using C = cfloat<32, 12, uint32_t, true, false, false>;
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	// 2^k in C, built exactly from doubles
	auto c2 = [](int k) { C v(1.0); const C step(std::ldexp(1.0, k >= 0 ? 512 : -512)); int r = k;
	                      while (r >= 512 || r <= -512) { v *= step; r += (r > 0 ? -512 : 512); }
	                      return v * C(std::ldexp(1.0, r)); };

	// casts
	const P pmax(SpecificValue::maxpos), pmin(SpecificValue::minpos);
	if (!(universal_cast<C>(pmax) == c2(1920))) fail("universal_cast<cfloat<32,12>>(posit<32,6> maxpos = 2^1920) is not 2^1920");
	if (!(universal_cast<C>(-pmax) == -c2(1920))) fail("universal_cast<cfloat<32,12>>(-2^1920) is not -2^1920");
	if (!(universal_cast<C>(pmin) == c2(-1920))) fail("universal_cast<cfloat<32,12>>(posit<32,6> minpos = 2^-1920) is not 2^-1920");
	const C cmax(SpecificValue::maxpos), cmin(SpecificValue::minpos);
	if (!(universal_cast<P>(cmax) == pmax)) fail("universal_cast<posit<32,6>>(cfloat<32,12> maxpos) is not maxpos");
	if (!(universal_cast<P>(-cmax) == -pmax)) fail("universal_cast<posit<32,6>>(-cfloat<32,12> maxpos) is not -maxpos");
	if (!(universal_cast<P>(cmin) == pmin)) fail("universal_cast<posit<32,6>>(cfloat<32,12> minpos) is not minpos");
	P assigned;
	universal_assign(assigned, cmax);
	if (!(assigned == pmax)) fail("universal_assign(posit<32,6>, cfloat<32,12> maxpos) is not maxpos");
	// a value past double's range that both types hold exactly, with more than one significant bit
	const C c1500 = c2(1500) * C(1.5);
	if (!(universal_cast<P>(c1500) == universal_cast<P>(c2(1500)) * P(1.5))) fail("universal_cast<posit<32,6>>(1.5 * 2^1500) is not 1.5 * 2^1500");

	// comparisons: in double both were inf, or both 0
	const C a = c2(1500);
	const P b = universal_cast<P>(c2(1600));
	if (a == b) fail("cfloat<32,12>(2^1500) == posit<32,6>(2^1600)");
	if (!(a != b)) fail("cfloat<32,12>(2^1500) != posit<32,6>(2^1600) is false");
	if (!(a < b) || a > b || !(a <= b) || a >= b) fail("cfloat<32,12>(2^1500) does not order below posit<32,6>(2^1600)");
	if (!(b > a) || b < a) fail("posit<32,6>(2^1600) does not order above cfloat<32,12>(2^1500)");
	const P same = universal_cast<P>(a);
	if (!(a == same) || a < same || same < a) fail("cfloat<32,12>(2^1500) does not equal posit<32,6>(2^1500)");
	if (c2(-1500) == universal_cast<P>(c2(-1600))) fail("cfloat<32,12>(2^-1500) == posit<32,6>(2^-1600)");

	// arithmetic: 2^1500 + 1 in cfloat<32,12> is 2^1500, not inf
	const auto sum = a + posit<16, 1>(1);
	if (!(sum == a)) fail("cfloat<32,12>(2^1500) + posit<16,1>(1) is not 2^1500");
	const auto product = cfloat<16, 5, uint16_t, true, false, false>(2) * a;
	if (!(product == c2(1501))) fail("cfloat<16,5>(2) * cfloat<32,12>(2^1500) is not 2^1501");
	return fails;
}

// The blocktriple bridge rounds at the target's width: every posit<32,6> and cfloat<32,12> value
// inside double's range converts as it does through the double, which holds it exactly and rounds it
// once. Rounding at the source's width gave posit<32,6>(1.5) -> cfloat<32,12> = 1 (CodeRabbit on #2208).
int VerifyBlocktripleBridgeRounding(bool reportTestCases) {
	using P = posit<32, 6>;
	using C = cfloat<32, 12, uint32_t, true, false, false>;
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	if (!(double(universal_cast<C>(P(1.5))) == 1.5)) fail("universal_cast<cfloat<32,12>>(posit<32,6>(1.5)) is not 1.5");
	C assigned;
	universal_assign(assigned, P(-2.75));
	if (!(double(assigned) == -2.75)) fail("universal_assign(cfloat<32,12>, posit<32,6>(-2.75)) is not -2.75");
	std::mt19937_64 rng(2208);
	for (int i = 0; i < 20000; ++i) {
		P p;
		p.setbits(rng() & 0xFFFF'FFFFull);
		const double dp = double(p);
		if (p.isnar() || p.iszero() || !(std::fabs(dp) < 1e300 && std::fabs(dp) > 1e-300)) continue;
		const C viaBridge = universal_cast<C>(p), viaDouble(dp);
		if (!(viaBridge == viaDouble)) { fail("posit<32,6> " + std::to_string(dp) + " -> cfloat<32,12> differs from the double route"); if (fails > 10) break; }
		C c;
		c.setbits(rng() & 0xFFFF'FFFFull);
		const double dc = double(c);
		if (c.isnan() || c.isinf() || c.iszero() || !(std::fabs(dc) < 1e300 && std::fabs(dc) > 1e-300)) continue;
		const P back = universal_cast<P>(c), backDouble(dc);
		if (!(back == backDouble)) { fail("cfloat<32,12> " + std::to_string(dc) + " -> posit<32,6> differs from the double route"); if (fails > 10) break; }
	}
	return fails;
}

// Second CodeRabbit round on #2208: a wide cfloat through the bridge, its subnormals, comparisons
// without the bridge, and compound assignments that keep the left operand's precision
int VerifyBridgeEdges(bool reportTestCases) {
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	using W32 = cfloat<128, 15, uint32_t, true, false, false>;
	using W8  = cfloat<128, 15, uint8_t, true, false, false>;
	// 1.5 * 2^2000 into the same format with byte blocks: the normalize used the target's block type
	W32 a(1.5);
	W8 b(1.5);
	for (int i = 0; i < 4; ++i) { a *= W32(std::ldexp(1.0, 500)); b *= W8(std::ldexp(1.0, 500)); }
	if (!(universal_cast<W8>(a) == b)) fail("universal_cast<cfloat<128,15,uint8_t>>(1.5 * 2^2000) is not 1.5 * 2^2000");
	W8 assigned;
	universal_assign(assigned, a);
	if (!(assigned == b)) fail("universal_assign(cfloat<128,15,uint8_t>, 1.5 * 2^2000) is not 1.5 * 2^2000");
	// a wide subnormal: only fraction bit 111 set is 2^-16383; its normalize lowered the scale
	W32 sub;
	sub.clear();
	sub.setbit(111);
	if (!(universal_cast<W32>(sub) == sub)) fail("universal_cast<cfloat<128,15>> of the subnormal 2^-16383 is not itself");
	if (!(universal_cast<W32>(universal_cast<W8>(sub)) == sub)) fail("cfloat<128,15> subnormal 2^-16383 through uint8_t blocks is not itself");
	// a cfloat with one fraction bit has no bridge: the comparison must not go through double
	using C1 = cfloat<14, 12, uint16_t, true, false, false>;
	using P  = posit<32, 6>;
	using C  = cfloat<32, 12, uint32_t, true, false, false>;
	C1 c1600(1.0);
	for (int i = 0; i < 1600 / 400; ++i) c1600 *= C1(std::ldexp(1.0, 400));
	C c1500(1.0);
	for (int i = 0; i < 1500 / 500; ++i) c1500 *= C(std::ldexp(1.0, 500));
	const P p1500 = universal_cast<P>(c1500);
	if (!(c1600 > p1500) || c1600 < p1500 || c1600 == p1500) fail("cfloat<14,12>(2^1600) does not order above posit<32,6>(2^1500)");
	if (!(p1500 < c1600)) fail("posit<32,6>(2^1500) does not order below cfloat<14,12>(2^1600)");
	// a saturating conversion back must not prove a tie: fixpnt<32,16> maxpos is 32768 - 2^-16
	{
		using C12 = cfloat<16, 12, uint16_t, true, false, false>;
		using F = fixpnt<32, 16, Saturate, uint32_t>;
		const C12 c(32768.0);
		const F f(SpecificValue::maxpos);
		if (c == f || !(c > f) || !(f < c) || c <= f) fail("cfloat<16,12>(32768) does not order above fixpnt<32,16> maxpos");
		const F g(32768.0 - std::ldexp(1.0, -16));
		if (!(g == f) || !(g == F(SpecificValue::maxpos))) fail("fixpnt<32,16> maxpos sanity");
		if (!(C12(4.0) == F(4.0)) || C12(4.0) < F(4.0)) fail("cfloat<16,12>(4) does not equal fixpnt<32,16>(4)");
		// the same, where both round to one double: fixpnt<64,16> maxpos is 2^47 - 2^-16
		using F64 = fixpnt<64, 16, Saturate, uint32_t>;
		const C12 c47(std::ldexp(1.0, 47));
		const F64 f64(SpecificValue::maxpos);
		if (c47 == f64 || !(c47 > f64) || !(f64 < c47)) fail("cfloat<16,12>(2^47) does not order above fixpnt<64,16> maxpos");
		if (!(-c47 < -f64) || -c47 == -f64) fail("cfloat<16,12>(-2^47) does not order below -fixpnt<64,16> maxpos");
		// a fixpnt's lowest() is -2^47 itself
		if (!(-c47 == F64(SpecificValue::maxneg))) fail("cfloat<16,12>(-2^47) does not equal fixpnt<64,16> maxneg");
		// in Modulo the conversion back wraps 2^47 to -2^47 instead of saturating
		using M64 = fixpnt<64, 16, Modulo, uint32_t>;
		const M64 m64(SpecificValue::maxpos);
		if (c47 == m64 || !(c47 > m64) || !(m64 < c47) || c47 < m64) fail("cfloat<16,12>(2^47) does not order above fixpnt<64,16,Modulo> maxpos");
		// lns<8,0> holds 2^63 itself, with max_exponent 63
		using L = lns<8, 0, uint8_t>;
		const L lmax(SpecificValue::maxpos);
		const C12 c63(std::ldexp(1.0, 63));
		if (!(c63 == lmax) || c63 > lmax || c63 < lmax) fail("cfloat<16,12>(2^63) does not equal lns<8,0> maxpos (2^63)");
		if (!(C12(std::ldexp(1.0, 64)) > lmax)) fail("cfloat<16,12>(2^64) does not order above lns<8,0> maxpos");
		const F64 f46(std::ldexp(1.0, 46));
		if (!(C12(std::ldexp(1.0, 46)) == f46)) fail("cfloat<16,12>(2^46) does not equal fixpnt<64,16>(2^46)");
	}
	// compound assignment keeps the left operand's precision: promote_t<dd, cfloat<32,12>> is the cfloat
	const dd x = dd(1.0) + dd(std::ldexp(1.0, -80));
	dd y = x;
	y += C(0.0);
	if (!(y == x)) fail("dd(1 + 2^-80) += cfloat<32,12>(0) lost the low limb");
	y *= C(1.0);
	if (!(y == x)) fail("dd(1 + 2^-80) *= cfloat<32,12>(1) lost the low limb");
	y /= C(1.0);
	if (!(y == x)) fail("dd(1 + 2^-80) /= cfloat<32,12>(1) lost the low limb");
	y -= C(0.0);
	if (!(y == x)) fail("dd(1 + 2^-80) -= cfloat<32,12>(0) lost the low limb");
	// an integer against a float is a constant expression, with a range bound past float's range
	static_assert(integer<256>(1) == 1.0f, "integer<256>(1) == 1.0f is not a constant expression");
	static_assert(integer<256>(1) < 1.5f, "integer<256>(1) < 1.5f is not a constant expression");
	return fails;
}

// The mixed operators compute in the promoted type, and compare exactly (#2202)
int VerifyMixedExactness(bool reportTestCases) {
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	using H = cfloat<16, 5, uint16_t, true, false, false>;
	// dd(1 + 2^-80) * cfloat<16,5>(1): the double product lost the low limb
	const dd x = dd(1.0) + dd(std::ldexp(1.0, -80));
	if (!(x * H(1) == x)) fail("dd(1 + 2^-80) * cfloat<16,5>(1) is not 1 + 2^-80");
	if (!(H(1) * x == x)) fail("cfloat<16,5>(1) * dd(1 + 2^-80) is not 1 + 2^-80");
	if (!(x - H(1) == dd(std::ldexp(1.0, -80)))) fail("dd(1 + 2^-80) - cfloat<16,5>(1) is not 2^-80");
	dd y = x;
	y += H(1);
	if (!(y == dd(2.0) + dd(std::ldexp(1.0, -80)))) fail("dd(1 + 2^-80) += cfloat<16,5>(1) is not 2 + 2^-80");
	// comparisons beyond double's precision: in double, 1 + 2^-80 and 1 were equal
	if (x == H(1)) fail("dd(1 + 2^-80) == cfloat<16,5>(1)");
	if (!(x > H(1)) || !(H(1) < x) || x <= H(1)) fail("dd(1 + 2^-80) does not order above cfloat<16,5>(1)");
	// infinities order before the conversion to the promoted type: posit has none (CodeRabbit on #2208)
	const posit<32, 6> one(1);
	const H pinf(SpecificValue::infpos), ninf(SpecificValue::infneg);
	if (!(one < pinf) || one > pinf || !(pinf > one)) fail("posit<32,6>(1) does not order below cfloat<16,5>(+inf)");
	if (!(one > ninf) || one < ninf || !(ninf < one)) fail("posit<32,6>(1) does not order above cfloat<16,5>(-inf)");
	// an exact type keeps the double route: converting 0.5 to integer<64> truncated it (CodeRabbit on #2208)
	const integer<64> two(2), four(4);
	const fixpnt<32, 16> half(0.5);
	if (!(double(two * half) == 1.0)) fail("integer<64>(2) * fixpnt<32,16>(0.5) is not 1");
	if (!(double(four / half) == 8.0)) fail("integer<64>(4) / fixpnt<32,16>(0.5) is not 8");
	if (!(two > half) || !(half < two) || two == half) fail("integer<64>(2) against fixpnt<32,16>(0.5)");
	if (!(integer<64>(1) > half) || !(integer<64>(0) < half)) fail("integer<64>(1), (0) against fixpnt<32,16>(0.5)");
	// an exact type keeps double only inside double's range, and compares exactly past 53 bits
	{
		using C12 = cfloat<32, 12, uint32_t, true, false, false>;
		// 2^1500, built in C12: std::ldexp(1.0, 1500) overflows double (CodeRabbit on #2208)
		const C12 p500(std::ldexp(1.0, 500));
		const C12 big = p500 * p500 * p500;
		if (big.isinf() || !(big > C12(std::ldexp(1.0, 1000)))) fail("cfloat<32,12>(2^1500) fixture is not finite");
		const integer<64> one(1);
		if (!(one + big == big) || !(big + one == big)) fail("integer<64>(1) + cfloat<32,12>(2^1500) is not 2^1500");
		if (!(one < big) || !(big > one) || one == big) fail("integer<64>(1) against cfloat<32,12>(2^1500)");
		using C8 = cfloat<32, 8, uint32_t, true, false, false>;
		integer<64> p53 = (integer<64>(1) << 53);
		const integer<64> p53plus1 = p53 + integer<64>(1);
		const C8 c53(std::ldexp(1.0, 53));
		if (p53plus1 == c53 || !(p53plus1 > c53) || !(c53 < p53plus1)) fail("integer<64>(2^53 + 1) against cfloat<32,8>(2^53)");
		if (!(p53 == c53) || p53 < c53 || p53 > c53) fail("integer<64>(2^53) does not equal cfloat<32,8>(2^53)");
	}
	// two narrow values compute in double: the promoted cfloat<16,12> (3 fraction bits) rounded 1.0625
	{
		using C12 = cfloat<16, 12, uint16_t, true, false, false>;
		using C5 = cfloat<16, 5, uint16_t, true, false, false>;
		const C12 one(1.0);
		const C5 x(1.0625);
		if (!(double(one - x) == -0.0625)) fail("cfloat<16,12>(1) - cfloat<16,5>(1.0625) is not -0.0625");
		if (!(double(x - one) == 0.0625)) fail("cfloat<16,5>(1.0625) - cfloat<16,12>(1) is not 0.0625");
		C12 a = one;
		a -= x;
		if (!(double(a) == -0.0625)) fail("cfloat<16,12>(1) -= cfloat<16,5>(1.0625) is not -0.0625");
		// a value past double's range still takes the promoted type
		const C12 p500(std::ldexp(1.0, 500));
		const C12 big = p500 * p500 * p500;
		if ((big - x).isinf() || !(big - x == big)) fail("cfloat<16,12>(2^1500) - cfloat<16,5>(1.0625) is not 2^1500");
		// a saturating maxpos converts to inf in double, and inf saturates back to it: not exact
		using S12 = cfloat<16, 12, uint16_t, true, true, true>;
		S12 s(SpecificValue::maxpos);
		const S12 half_max = S12(SpecificValue::maxpos) * S12(0.5);
		s *= C5(0.5);
		if (!(s == half_max)) fail("saturating cfloat<16,12> maxpos *= cfloat<16,5>(0.5) is not maxpos / 2");
		if (!(S12(SpecificValue::maxpos) * C5(0.5) == half_max)) fail("saturating cfloat<16,12> maxpos * cfloat<16,5>(0.5) is not maxpos / 2");
	}
	// an inexact double result rounds once: 1 + (2^-41 + 2^-64) is just above a midpoint of cfloat<53,12>
	{
		using W = cfloat<53, 12, uint16_t, true, false, false>;   // 40 fraction bits
		using N = cfloat<32, 8, uint32_t, true, false, false>;
		const N x(std::ldexp(1.0, -41) + std::ldexp(1.0, -64));
		const W expected(1.0 + std::ldexp(1.0, -40));
		W w(1.0);
		w += x;
		if (!(w == expected)) fail("cfloat<53,12>(1) += cfloat<32,8>(2^-41 + 2^-64) is not 1 + 2^-40");
		if (!(W(1.0) + x == expected) || !(x + W(1.0) == expected)) fail("cfloat<53,12>(1) + cfloat<32,8>(2^-41 + 2^-64) is not 1 + 2^-40");
		// and just below one rounds down
		const N y(std::ldexp(1.0, -41) - std::ldexp(1.0, -64));
		if (!(W(1.0) + y == W(1.0))) fail("cfloat<53,12>(1) + cfloat<32,8>(2^-41 - 2^-64) is not 1");
	}
	// a cfloat target with one fraction bit keeps a value past double's range
	{
		using C32 = cfloat<32, 12, uint32_t, true, false, false>;
		using C14 = cfloat<14, 12, uint16_t, true, false, false>;
		const C32 p500(std::ldexp(1.0, 500));
		const C32 big = p500 * p500 * p500;
		const C14 c = universal_cast<C14>(big);
		C14 d;
		universal_assign(d, big);
		if (c.isinf() || c.scale() != 1500 || !(c == d)) fail("cfloat<32,12>(2^1500) -> cfloat<14,12> is not 2^1500");
		// from a posit, rounded to nearest even at the one fraction bit
		using P = posit<32, 6>;
		const P pmax(SpecificValue::maxpos);   // 2^1920
		const C14 cm = universal_cast<C14>(pmax);
		C14 dm;
		universal_assign(dm, pmax);
		if (cm.isinf() || cm.scale() != 1920 || !(cm == dm)) fail("posit<32,6> maxpos -> cfloat<14,12> is not 2^1920");
		const P p100(std::ldexp(1.0, 100));
		const P p1000 = p100 * p100 * p100 * p100 * p100 * p100 * p100 * p100 * p100 * p100;   // 2^1000
		auto one_bit = [&](double m) { return universal_cast<C14>(P(m) * p1000 * p100); };   // m * 2^1100
		const C14 c1100 = one_bit(1.0), c1101 = one_bit(2.0), c1100h = one_bit(1.5);
		if (c1100.scale() != 1100 || c1101.scale() != 1101 || c1100h.scale() != 1100 || c1100 == c1100h) fail("posit -> cfloat<14,12> one-bit fixtures");
		if (!(one_bit(1.75) == c1101)) fail("posit 1.75 * 2^1100 -> cfloat<14,12> does not round up to 2^1101");
		if (!(one_bit(1.25) == c1100)) fail("posit 1.25 * 2^1100 -> cfloat<14,12> does not tie to even 2^1100");
		if (!(one_bit(1.375) == c1100h)) fail("posit 1.375 * 2^1100 -> cfloat<14,12> does not round to 1.5 * 2^1100");
		if (!(one_bit(1.125) == c1100)) fail("posit 1.125 * 2^1100 -> cfloat<14,12> does not round to 2^1100");
		// the subnormal range of cfloat<14,12>: emin = -2046, its one subnormal 2^-2047
		const C32 m500(std::ldexp(1.0, -500)), m47(std::ldexp(1.0, -47));
		const C32 tiny = m500 * m500 * m500 * m500 * m47;   // 2^-2047
		const C14 sub = universal_cast<C14>(tiny);
		if (sub.iszero() || sub.scale() != -2047) fail("cfloat<32,12>(2^-2047) -> cfloat<14,12> is not its subnormal 2^-2047");
		const C14 up = universal_cast<C14>(tiny * C32(1.5));   // a tie at the odd subnormal: up to 2^-2046
		if (up.scale() != -2046) fail("cfloat<32,12>(1.5 * 2^-2047) -> cfloat<14,12> does not round to 2^-2046");
		const C14 down = universal_cast<C14>(tiny * C32(0.5));   // a tie between 0 and the subnormal: 0
		if (!down.iszero()) fail("cfloat<32,12>(2^-2048) -> cfloat<14,12> does not round to 0");
		const C14 above = universal_cast<C14>(tiny * C32(0.75));
		if (!(above == sub)) fail("cfloat<32,12>(0.75 * 2^-2047) -> cfloat<14,12> does not round to 2^-2047");
	}
	// a posit target with one fraction bit keeps the plain path: cfloat<32,12>(6.125) -> posit<5,1> is 8
	{
		using C32x = cfloat<32, 12, uint32_t, true, false, false>;
		using P5x = posit<5, 1>;
		const C32x p500(std::ldexp(1.0, 500)), m500(std::ldexp(1.0, -500));
		const C32x big = p500 * p500 * p500, tiny = m500 * m500 * m500;
		const P5x mp(SpecificValue::maxpos), mn(SpecificValue::minpos);
		if (!(universal_cast<P5x>(big) == mp) || !(universal_cast<P5x>(-big) == -mp)) fail("cfloat<32,12>(+-2^1500) -> posit<5,1> is not +-maxpos");
		if (!(universal_cast<P5x>(tiny) == mn) || !(universal_cast<P5x>(-tiny) == -mn)) fail("cfloat<32,12>(+-2^-1500) -> posit<5,1> is not +-minpos");
		const C32x extremes[4] = { big, -big, tiny, -tiny };
		const P5x expected[4] = { mp, -mp, mn, -mn };
		for (int i = 0; i < 4; ++i) {
			P5x a;
			universal_assign(a, extremes[i]);
			if (!(a == expected[i])) fail("universal_assign of cfloat<32,12>(+-2^+-1500) to posit<5,1> is not +-maxpos/+-minpos");
		}
		// 2^1024 - 2^970 has scale 1023 but rounds to infinity in a double: the bridge saturates it
		// (CodeRabbit on #2208)
		using C80 = cfloat<80, 12, uint32_t, true, false, false>;
		const C80 edge = C80(std::numeric_limits<double>::max()) + C80(std::ldexp(1.0, 970));
		for (int sgn = 0; sgn < 2; ++sgn) {
			const C80 v = sgn ? -edge : edge;
			const P5x want = sgn ? -mp : mp;
			P5x a;
			universal_assign(a, v);
			if (!(universal_cast<P5x>(v) == want) || !(a == want)) fail("cfloat<80,12>(+-(2^1024 - 2^970)) -> posit<5,1> is not +-maxpos");
		}
		// posit<13,9> has one fraction bit and maxpos 2^5632: 2^1500 and 2^-1500 lie inside its range,
		// and round at its own regime, as its multiplication rounds them
		using P13 = posit<13, 9>;
		const P13 q500(std::ldexp(1.0, 500)), qm500(std::ldexp(1.0, -500));
		const P13 q1500 = q500 * q500 * q500, qm1500 = qm500 * qm500 * qm500;
		if (!(universal_cast<P13>(big) == q1500) || universal_cast<P13>(big).isnar()) fail("cfloat<32,12>(2^1500) -> posit<13,9> is not its 2^1500");
		if (!(universal_cast<P13>(tiny) == qm1500) || universal_cast<P13>(tiny).iszero()) fail("cfloat<32,12>(2^-1500) -> posit<13,9> is not its 2^-1500");
		if (!(universal_cast<P13>(-big) == -q1500)) fail("cfloat<32,12>(-2^1500) -> posit<13,9> is not its -2^1500");
	}
	{
		using C32 = cfloat<32, 12, uint32_t, true, false, false>;
		using P5 = posit<5, 1>;
		if (!(universal_cast<P5>(C32(6.125)) == P5(8.0))) fail("cfloat<32,12>(6.125) -> posit<5,1> is not 8");
		if (!(universal_cast<P5>(C32(6.0)) == P5(4.0))) fail("cfloat<32,12>(6) -> posit<5,1> does not tie to 4");
	}
	// a 52-bit operand with a narrow result computes in double: cfloat<16,12>(1) - cfloat<64,11>(1.0625)
	{
		using C12 = cfloat<16, 12, uint16_t, true, false, false>;
		using D = cfloat<64, 11, uint32_t, true, false, false>;
		if (!(double(C12(1.0) - D(1.0625)) == -0.0625)) fail("cfloat<16,12>(1) - cfloat<64,11>(1.0625) is not -0.0625");
	}
	// a quotient near double's top is not split: 1.1875 * 2^1010 ties to 1.25 * 2^1010 in cfloat<16,12>
	{
		using W = cfloat<60, 11, uint32_t, true, false, false>;   // 48 fraction bits, double's range
		using C12 = cfloat<16, 12, uint16_t, true, false, false>;
		const W a(1.1875 * std::ldexp(1.0, 990));
		const C12 b(std::ldexp(1.0, -20));
		const C12 p10(std::ldexp(1.0, 10)), p1000(std::ldexp(1.0, 1000));
		const C12 expected = C12(1.25) * p1000 * p10;
		if (!(a / b == expected)) fail("cfloat<60,11>(1.1875 * 2^990) / cfloat<16,12>(2^-20) is not 1.25 * 2^1010");
	}
	// the signed integer minimum against a cfloat holding it: integer<64> clamps -2^63 to -(2^63 - 1)
	{
		using C32 = cfloat<32, 12, uint32_t, true, false, false>;
		const integer<64> imin(SpecificValue::maxneg);
		const C32 cmin(-std::ldexp(1.0, 63));
		if (!(cmin == imin) || !(imin == cmin) || cmin < imin || cmin > imin) fail("cfloat<32,12>(-2^63) does not equal integer<64> maxneg");
		const integer<64> inext = imin + integer<64>(1);
		if (!(cmin < inext) || !(inext > cmin) || cmin == inext) fail("cfloat<32,12>(-2^63) does not order below integer<64> maxneg + 1");
	}
	// a negative zero against a fixpnt zero, in the promoted cfloat
	{
		using C12 = cfloat<16, 12, uint16_t, true, false, false>;
		using F8 = fixpnt<8, 8, Modulo, uint8_t>;
		C12 z;
		z.setzero();
		z.setsign(true);
		const F8 f0(0.0);
		if (!(z == f0) || z < f0 || z > f0 || !(f0 == z)) fail("cfloat<16,12>(-0) does not equal fixpnt<8,8>(0)");
	}
	// an enum literal by its value: below every WholeNumber
	{
		enum E { minusOne = -1 };
		const integer<8, uint8_t, IntegerNumberType::WholeNumber> w(255u);
		if (w == minusOne || !(w > minusOne) || !(minusOne < w)) fail("WholeNumber<8>(255) against enum -1");
	}
	// class-type literals keep literal_operand's checked conversion
	{
		struct D { operator double() const { return 1e300; } };
		if (!(integer<8>(127) == D{})) fail("integer<8>(127) == wrapper of 1e300 (saturating conversion)");
		struct U { operator unsigned long long() const { return std::numeric_limits<unsigned long long>::max(); } };
		const integer<64, uint8_t, IntegerNumberType::WholeNumber> wmax(std::numeric_limits<unsigned long long>::max());
		if (!(wmax == U{})) fail("WholeNumber<64>(ULLONG_MAX) == wrapper of ULLONG_MAX");
		// a wrapper of a negative value is below every WholeNumber
		struct S { operator long long() const { return -1; } };
		if (wmax == S{} || !(wmax > S{}) || !(S{} < wmax)) fail("WholeNumber<64>(ULLONG_MAX) against wrapper of -1");
		const integer<64, uint8_t, IntegerNumberType::WholeNumber> w0(0u);
		if (!(w0 > S{}) || w0 == S{} || w0 <= S{}) fail("WholeNumber<64>(0) against wrapper of -1");
	}
	// a minimal UniversalNumber: explicit double conversion, iszero, sign; no constructor from double
	{
		struct Minimal {
			explicit operator double() const { return 2.0; }
			bool iszero() const { return false; }
			bool sign() const { return false; }
		};
		// 12 exponent bits: past double's range, so op_in_double checks Minimal itself
		using C12m = cfloat<16, 12, uint16_t, true, false, false>;
		C12m c(1.0);
		c += Minimal{};
		if (!(double(c) == 3.0)) fail("cfloat<16,12>(1) += Minimal(2) is not 3");
	}
	// a literal operand that converts from an lvalue only
	{
		struct IntLike { operator int() & { return 7; } };
		if (!(integer<64>(7) == IntLike{})) fail("integer<64>(7) == IntLike{} (lvalue-qualified conversion)");
	}
	// a NaturalNumber's NaNN is unordered against a floating-point value
	{
		integer<8, uint8_t, IntegerNumberType::NaturalNumber> nann;
		nann.clear();
		if (nann == 0.5 || nann < 0.5 || nann > 0.5 || nann <= 0.5 || nann >= 0.5) fail("NaNN is ordered against 0.5");
		if (!(nann != 0.5)) fail("NaNN != 0.5 is false");
	}
	// fixpnt::normalize into a reused triple, with the block type named explicitly
	{
		blocktriple<7, BlockTripleOperator::REP, uint8_t> t;
		fixpnt<8, 4>(1.5).normalize<uint8_t>(t);
		fixpnt<8, 4>(0.0625).normalize(t);
		blocktriple<7, BlockTripleOperator::REP, uint8_t> fresh;
		fixpnt<8, 4>(0.0625).normalize(fresh);
		if (!(double(t) == double(fresh)) || t.scale() != fresh.scale()) fail("fixpnt<8,4>(0.0625) normalized into a reused triple differs from a fresh one");
	}
	return fails;
}

// An integer compared with a floating-point value, exactly: the value was converted to the integer
// type, which saturated and truncated it (#2202)
int VerifyIntegerRealComparison(bool reportTestCases) {
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	const integer<8> i127(127), i100(100), im100(-100), im128(-128);
	if (i127 == 1e300) fail("integer<8>(127) == 1e300");
	if (!(i127 < 1e300) || i127 > 1e300) fail("integer<8>(127) is not below 1e300");
	if (!(i127 < 200.0) || i127 >= 200.0) fail("integer<8>(127) is not below 200.0");
	if (!(i127 < 127.5)) fail("integer<8>(127) is not below 127.5");
	if (!(im128 > -128.5) || !(im128 > -1e300)) fail("integer<8>(-128) is not above -128.5 and -1e300");
	if (i100 == 100.5) fail("integer<8>(100) == 100.5");
	if (!(i100 < 100.5) || !(i100 > 99.5) || !(i100 == 100.0) || !(i100 <= 100.0) || !(i100 >= 100.0)) fail("integer<8>(100) against 100.5, 99.5, 100.0");
	if (!(im100 > -100.5) || !(im100 < -99.5)) fail("integer<8>(-100) against -100.5, -99.5");
	if (!(100.5 > i100) || !(99.5 < i100) || !(100.0 <= i100) || !(100.0 >= i100)) fail("100.5, 99.5, 100.0 against integer<8>(100)");
	if (!(i100 == 100.0f) || !(i100 < 100.25f)) fail("integer<8>(100) against float");
	const double nan = std::numeric_limits<double>::quiet_NaN();
	if (i100 == nan || i100 < nan || i100 > nan || i100 <= nan || i100 >= nan || !(i100 != nan)) fail("integer<8>(100) against NaN is ordered");
	if (nan <= i100 || nan >= i100) fail("NaN against integer<8>(100) is ordered");
	// unsigned kinds: a WholeNumber stores all ones from an unsigned value
	using W = integer<8, uint8_t, IntegerNumberType::WholeNumber>;
	const W w254(254), w255(255u);
	if (!(w254 == 254.0) || !(w254 < 254.5) || !(w254 < 255.0) || !(w254 > -0.5)) fail("WholeNumber<8>(254) against 254, 254.5, 255, -0.5");
	if (!(w255 == 255.0) || w255 < 255.0 || !(w255 < 255.5) || !(w255 < 256.0)) fail("WholeNumber<8>(255) against 255, 255.5, 256");
	// infinities, where the range bound itself overflows to infinity (2^2047 > DBL_MAX)
	const double inf = std::numeric_limits<double>::infinity();
	const integer<2048> zero2048(0);
	if (!(zero2048 > -inf) || zero2048 < -inf || !(zero2048 < inf) || zero2048 > inf) fail("integer<2048>(0) against +-inf");
	if (!(i127 < inf) || !(i127 > -inf)) fail("integer<8>(127) against +-inf");
	// a wide integer against a double past 2^63
	const integer<128> wide = integer<128>(1) << 100;
	if (!(wide == std::ldexp(1.0, 100)) || !(wide < std::ldexp(1.0, 101)) || !(wide > std::ldexp(1.0, 99))) fail("integer<128>(2^100) against 2^100, 2^101, 2^99");
#if LONG_DOUBLE_SUPPORT && defined(__LDBL_MANT_DIG__) && (__LDBL_MANT_DIG__ > 64)
	// and as a constant expression
	static_assert(!((integer<128>(1) << 63) == (9223372036854775808.0L + 0.5L)), "integer<128>(2^63) == 2^63 + 0.5L");
	static_assert((integer<128>(1) << 63) < (9223372036854775808.0L + 0.5L), "integer<128>(2^63) < 2^63 + 0.5L");
#endif
#if LONG_DOUBLE_SUPPORT
	// integer<16385> reaches the power search with LDBL_MAX; a run-time check, since building the
	// integer from it at compile time exceeds clang's constexpr step limit
	if (!(integer<16385>(0) < std::numeric_limits<long double>::max())) fail("integer<16385>(0) < LDBL_MAX");
#endif
#if LONG_DOUBLE_SUPPORT
	// a long double wider than 64 bits holds a fraction past 2^63 (binary128, double-double)
	if constexpr (std::numeric_limits<long double>::digits > 64) {
		const integer<128> p63 = integer<128>(1) << 63;
		const long double v = std::ldexp(1.0L, 63) + 0.5L;
		if (p63 == v || !(p63 < v)) fail("integer<128>(2^63) against long double 2^63 + 0.5");
	}
#endif
	return fails;
}

// A narrowing cast rounds once at the target's overflow and subnormal ties; these hold today, and
// pin the round-once path (#2149) where the target's range ends
int VerifyNarrowingRangeTies(bool reportTestCases) {
	using H  = cfloat<16, 5, uint16_t, true, false, false>;
	using HS = cfloat<16, 5, uint16_t, true, false, true>;   // saturating
	int fails = 0;
	auto check = [&](const char* what, double got, double expected) {
		if (!(got == expected)) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << " gives " << got << ", expected " << expected << '\n'; }
	};
	const dd tiny(std::ldexp(1.0, -100));
	check("dd(65520 - 2^-100) -> cfloat<16,5>", double(universal_cast<H>(dd(65520.0) - tiny)), 65504.0);
	check("dd(65520 + 2^-100) -> cfloat<16,5>", double(universal_cast<H>(dd(65520.0) + tiny)), std::numeric_limits<double>::infinity());
	check("dd(65520 + 2^-100) -> saturating cfloat<16,5>", double(universal_cast<HS>(dd(65520.0) + tiny)), 65504.0);
	const dd t2(std::ldexp(1.0, -130));
	check("dd(2^-25 + 2^-130) -> cfloat<16,5>", double(universal_cast<H>(dd(std::ldexp(1.0, -25)) + t2)), std::ldexp(1.0, -24));
	check("dd(2^-25 - 2^-130) -> cfloat<16,5>", double(universal_cast<H>(dd(std::ldexp(1.0, -25)) - t2)), 0.0);
	check("dd(1.5 * 2^-24 - 2^-130) -> cfloat<16,5>", double(universal_cast<H>(dd(1.5 * std::ldexp(1.0, -24)) - t2)), std::ldexp(1.0, -24));
	return fails;
}

// Mixed-type operations in the blocktriple intermediate, rounded once (#2209): the promoted type
// truncated or rounded one operand before the operation, and comparisons went through a conversion
int VerifyExactIntermediate(bool reportTestCases) {
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };

	// an integer past double's range with a fixpnt: the promoted integer truncated 0.5 to 0
	using I = integer<1100, uint32_t>;
	using F = fixpnt<32, 16>;
	if (!(I(4) / F(0.5) == I(8))) fail("integer<1100>(4) / fixpnt<32,16>(0.5) is not 8");
	if (!(I(2) * F(0.5) == I(1))) fail("integer<1100>(2) * fixpnt<32,16>(0.5) is not 1");
	if (!(I(3) * F(0.5) == I(1))) fail("integer<1100>(3) * fixpnt<32,16>(0.5) does not truncate 1.5 to 1");
	if (!(I(-3) * F(0.5) == I(-1))) fail("integer<1100>(-3) * fixpnt<32,16>(0.5) does not truncate -1.5 to -1");
	if (!(I(1) + F(0.75) == I(1)) || !(I(2) - F(0.75) == I(1))) fail("integer<1100> +- fixpnt<32,16>(0.75) does not truncate once");
	if (!(F(0.75) + F(0.75) + I(1) == I(2))) fail("fixpnt<32,16>(1.5) + integer<1100>(1) is not 2");
	{
		I x(2); x *= F(0.5);
		if (!(x == I(1))) fail("integer<1100>(2) *= fixpnt<32,16>(0.5) is not 1");
		I y(4); y /= F(0.5);
		if (!(y == I(8))) fail("integer<1100>(4) /= fixpnt<32,16>(0.5) is not 8");
	}
	{
		// the compound form inside double's range: 0.5 was converted to the integer first
		integer<64> x(2); x *= F(0.5);
		if (!(x == integer<64>(1))) fail("integer<64>(2) *= fixpnt<32,16>(0.5) is not 1");
		// and with two types double holds exactly (CodeRabbit on #2209)
		integer<32> y(2); y *= F(0.5);
		if (!(y == integer<32>(1))) fail("integer<32>(2) *= fixpnt<32,16>(0.5) is not 1");
		integer<32> z(3); z -= F(0.75);
		if (!(z == integer<32>(2))) fail("integer<32>(3) -= fixpnt<32,16>(0.75) is not 2");
	}
	{
		// a product past the integer's range saturates, as integer(double) does
		const I top = std::numeric_limits<I>::max();
		if (!(top * F(2.0) == top)) fail("integer<1100>(max) * fixpnt<32,16>(2) does not saturate");
	}
	{
		// 0 / b for a nonzero b: the promoted integer made fixpnt(0.5) a zero divisor (CodeRabbit on #2209)
		try {
			if (!(integer<64>(0) / F(0.5) == integer<64>(0))) fail("integer<64>(0) / fixpnt<32,16>(0.5) is not 0");
			integer<64> q(0); q /= F(-0.5);
			if (!(q == integer<64>(0))) fail("integer<64>(0) /= fixpnt<32,16>(-0.5) is not 0");
			if (!(I(0) / F(0.5) == I(0))) fail("integer<1100>(0) / fixpnt<32,16>(0.5) is not 0");
		}
		catch (...) { fail("integer(0) / fixpnt<32,16>(0.5) throws"); }
	}
	// comparisons from the normalized forms: the promoted integer read fixpnt(0.5) as 0
	if (I(0) == F(0.5) || !(I(0) < F(0.5)) || !(I(1) > F(0.5)) || !(F(0.5) > I(0))) fail("integer<1100> against fixpnt<32,16>(0.5)");
	if (!(I(-1) < F(-0.5)) || !(I(3) == F(3.0))) fail("integer<1100> against fixpnt<32,16>(-0.5) and 3");

	// a tiny operand and a narrow promoted type: 1.0625 was rounded to cfloat<16,12> (4 digits) first
	using A = cfloat<16, 12, uint16_t, true, false, false>;
	using B = cfloat<32, 8, uint32_t, true, false, false>;
	static_assert(std::is_same_v<promote_t<A, B>, A>, "cfloat<16,12> covers cfloat<32,8> by range");
	if (!(A(std::ldexp(1.5, -1000)) * B(1.0625) == A(std::ldexp(1.625, -1000)))) fail("cfloat<16,12>(1.5 * 2^-1000) * cfloat<32,8>(1.0625) is not 1.625 * 2^-1000");
	if (!(A(std::ldexp(1.5, 1000)) * B(1.0625) == A(std::ldexp(1.625, 1000)))) fail("cfloat<16,12>(1.5 * 2^1000) * cfloat<32,8>(1.0625) is not 1.625 * 2^1000");
	{
		// a zero times or over a huge operand: the residual's split overflowed and moved +0 to 2^-1074
		// (CodeRabbit on #2209)
		using B60 = cfloat<60, 11, uint32_t, true, false, false>;
		const B60 huge(std::ldexp(1.0, 1000));
		const A z0 = A(0) * huge, z1 = A(0) / huge;
		if (!z0.iszero() || z0.sign()) fail("cfloat<16,12>(0) * cfloat<60,11>(2^1000) is not +0");
		if (!z1.iszero() || z1.sign()) fail("cfloat<16,12>(0) / cfloat<60,11>(2^1000) is not +0");
	}
	{
		// a compound into a cfloat with one fraction bit, which the intermediate does not round into:
		// the right operand was rounded into the left type first (#2260, found by the oracle below)
		using C1 = cfloat<8, 6, uint8_t, true, false, false>;   // values 1.0 and 1.5 times 2^e
		using C2 = cfloat<9, 6, uint8_t, true, false, false>;
		C1 a(-24.0); a -= C2(56.0);       // -80 is the tie between -64 (even) and -96; 56 rounded to 64 gave -88 -> -96
		if (!(a == C1(-64.0))) fail("cfloat<8,6>(-24) -= cfloat<9,6>(56) is not -64");
		C1 m(-100663296.0); m *= C2(std::ldexp(-1.25, -18));   // 480 is nearer 512 than 384
		if (!(m == C1(512.0))) fail("cfloat<8,6>(-1.5 2^26) *= cfloat<9,6>(-1.25 2^-18) is not 512");
		if (!(C1(-24.0) - C2(56.0) == C2(-80.0))) fail("cfloat<8,6>(-24) - cfloat<9,6>(56) is not -80");
	}
	{
		// a modular fixpnt keeps no odd bit: the product wraps past the range, and the bits below the
		// double's last place round in the fixpnt (CodeRabbit on #2263). Exact: 2^51 + 6291456 + 1/256
		using F32 = fixpnt<32, 4, Modulo, uint32_t>;
		using F31 = fixpnt<31, 4, Modulo, uint32_t>;
		const F32 a(67108864.0625);
		const F31 b(33554432.0625);
		F32 c = a; c *= b;
		if (!(c == F32(6291456.0))) fail("fixpnt<32,4,Modulo> *= fixpnt<31,4,Modulo> past the range is not 6291456");
		if (!(F32(a * b) == F32(6291456.0))) fail("fixpnt<32,4,Modulo> * fixpnt<31,4,Modulo> past the range is not 6291456");
	}
	{
		// an infinite operand keeps the left type's own compound operator, as before #2260: a saturating
		// fixpnt converts inf to maxpos first (CodeRabbit on #2263)
		using F = fixpnt<8, 4, Saturate, uint8_t>;
		using H = cfloat<16, 5, uint16_t, true, false, false>;
		H inf; inf.setinf(false);
		F c(-1.0); c += inf;
		if (!(c == F(6.9375))) fail("fixpnt<8,4,Saturate>(-1) += binary16(inf) is not -1 + maxpos");
		F d(-1.0); d -= -inf;   // -inf converts to maxneg = -8
		if (!(d == F(7.0))) fail("fixpnt<8,4,Saturate>(-1) -= binary16(-inf) is not -1 - maxneg");
		F m(-1.0); m -= inf;
		if (!(m == F(-8.0))) fail("fixpnt<8,4,Saturate>(-1) -= binary16(inf) is not maxneg");
	}
	// 1.5 / 1.0625 = 1.4118 rounds to 1.375; rounding 1.0625 to 1 first gave 1.5
	if (!(A(std::ldexp(1.5, -1000)) / B(1.0625) == A(std::ldexp(1.375, -1000)))) fail("cfloat<16,12>(1.5 * 2^-1000) / cfloat<32,8>(1.0625) is not 1.375 * 2^-1000");

	// an lns in the exponent domain: lns<24,0>(2^1100) overflowed double and compared unordered
	using L = lns<24, 0, uint32_t>;
	using C = cfloat<32, 12, uint32_t, true, false, false>;
	L l1100; l1100.setbits(1100u);
	const C c1100(std::ldexp(1.0, 600)), c2(std::ldexp(1.0, 500));
	const C p1100 = c1100 * c2;   // 2^1100, exactly
	if (!(l1100 == p1100) || l1100 != p1100 || l1100 < p1100 || l1100 > p1100) fail("lns<24,0>(2^1100) against cfloat<32,12>(2^1100)");
	if (!(l1100 < p1100 * C(1.5)) || !(p1100 * C(1.5) > l1100)) fail("lns<24,0>(2^1100) against cfloat<32,12>(1.5 * 2^1100)");
	if (!(l1100 > p1100 * C(0.75))) fail("lns<24,0>(2^1100) against cfloat<32,12>(0.75 * 2^1100)");
	if (!(-l1100 < -(p1100 * C(0.75))) || !(-l1100 == -p1100)) fail("-lns<24,0>(2^1100) against negative cfloat<32,12>");
	// a fractional lns exponent: lns<16,4> with E = 1/2 is sqrt(2), between two cfloat<32,12> neighbours
	using L4 = lns<16, 4, uint16_t>;
	L4 r2; r2.setbits(8u);   // E = 8 / 2^4
	const C below(std::ldexp(std::floor(std::sqrt(2.0) * 524288.0), -19));   // 19 fraction bits
	const C above(std::ldexp(std::floor(std::sqrt(2.0) * 524288.0) + 1.0, -19));
	if (!(r2 > below) || !(r2 < above) || r2 == below || r2 == above) fail("lns<16,4>(sqrt 2) between its cfloat<32,12> neighbours");
	if (!(below < r2) || !(above > r2)) fail("cfloat<32,12> neighbours against lns<16,4>(sqrt 2)");
	{
		// inside double's range: the double image of sqrt(2) is rounded, and cfloat<64,11> holds it, so a
		// comparison in double read them as equal (CodeRabbit on #2209)
		using C64 = cfloat<64, 11, uint64_t, true, false, false>;
		const double d = static_cast<double>(r2);
		const C64 img{ d };
		if (r2 == img || !(r2 != img)) fail("lns<16,4>(sqrt 2) equals its rounded double image in cfloat<64,11>");
		// the image lies above sqrt 2 exactly when d * d > 2: the sign of (d * d - 2) + its fma residual
		const double p = d * d;
		const bool above2 = ((p - 2.0) + std::fma(d, d, -p)) > 0.0;
		if (!(r2 < img) == above2 || (r2 > img) == above2) fail("lns<16,4>(sqrt 2) against its rounded double image is misordered");
	}
	return fails;
}

// A seeded random oracle for the mixed-type operators (#2260): #2224 cited 200,000 pairs checked by
// hand, and the tree held only the hand-picked cases above. The reference is the exact result rounded
// to odd in a double -- TwoSum, or the fma residual for * and / -- which a result type of at most 51
// significand bits then rounds once, exactly as from the exact value: round-to-odd keeps the sticky
// bit two places below the result's last digit. Every operand is exact in a double and every
// result type lies inside double's range; past double's range the operands are scaled by exact
// powers of two (VerifyMixedOraclePastDouble).
namespace mixed_oracle {
	inline bool odd(double v) { return (sw::universal::BitCast<std::uint64_t>(v) & 1ull) != 0; }
	// the exact value s + e (|e| below half an ulp of s) rounded to odd
	inline double to_odd(double s, double e) {
		if (e == 0.0 || !std::isfinite(s) || odd(s)) return s;
		return std::nextafter(s, (e > 0.0) ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity());
	}
	inline double odd_add(double x, double y) {
		const double s = x + y, bp = s - x;
		return to_odd(s, (x - (s - bp)) + (y - bp));
	}
	inline double odd_mul(double x, double y) {
		const double p = x * y;
		return to_odd(p, std::fma(x, y, -p));
	}
	inline double odd_div(double x, double y) {
		const double q = x / y;
		const double r = std::fma(-q, y, x);   // exact: x - q y, with no underflow for these operands
		// the exact quotient is q + r / y: above q when r and y have the same sign
		return to_odd(q, (r == 0.0) ? 0.0 : (((r > 0.0) == (y > 0.0)) ? 1.0 : -1.0));
	}
	template<typename T>
	T draw(std::mt19937_64& rng, bool shortPattern) {
		T v;
		// a short pattern clears the low half of the encoding: few significant bits, so results land
		// on exact ties as well as between them
		const std::uint64_t bits = shortPattern ? (rng() & ~((1ull << (T::nbits / 2)) - 1ull)) : rng();
		v.setbits(bits);
		return v;
	}
	template<typename T>
	bool usable(const T& v) {
		if constexpr (requires { v.isnan(); }) { if (v.isnan()) return false; }
		if constexpr (requires { v.isinf(); }) { if (v.isinf()) return false; }
		if constexpr (requires { v.isnar(); }) { if (v.isnar()) return false; }   // posit NaR
		return true;
	}
	template<typename R>
	bool same(const R& got, const R& want) {
		if (!(got == want)) return false;
		if constexpr (requires { want.iszero(); want.sign(); }) {
			if (want.iszero() && got.sign() != want.sign()) return false;
		}
		return true;
	}
}

// a op b in promote_t<A, B>, and the compound a op= b in A when A is a cfloat or posit
template<typename A, typename B, bool compound>
int VerifyMixedOracle(const std::string& tag, std::uint64_t seed, int nrOfRandoms, bool reportTestCases) {
	using namespace mixed_oracle;
	using R = promote_t<A, B>;
	static_assert(std::numeric_limits<R>::digits <= 51 && std::numeric_limits<A>::digits <= 51, "round-to-odd needs two bits below the result");
	std::mt19937_64 rng(seed);
	int fails = 0;
	auto report = [&](const char* op, const A& a, const B& b, double got, double want) {
		if (++fails <= 10 && reportTestCases) {
			std::cerr << "FAIL: " << tag << ' ' << std::setprecision(17) << double(a) << ' ' << op << ' ' << double(b)
			          << " = " << got << ", expected " << want << '\n';
		}
	};
	for (int i = 0; i < nrOfRandoms; ++i) {
		const A a = draw<A>(rng, (i & 1) != 0);
		const B b = draw<B>(rng, (i & 2) != 0);
		if (!usable(a) || !usable(b)) continue;
		const double x = double(a), y = double(b);
		const double refs[4] = { odd_add(x, y), odd_add(x, -y), odd_mul(x, y), (y != 0.0) ? odd_div(x, y) : 0.0 };
		const char* ops[4] = { "+", "-", "*", "/" };
		for (int op = 0; op < 4; ++op) {
			if (op == 3 && y == 0.0) continue;
			R got;
			switch (op) {
			case 0: got = a + b; break;
			case 1: got = a - b; break;
			case 2: got = a * b; break;
			default: got = a / b; break;
			}
			const R want(refs[op]);
			if (!same(got, want)) report(ops[op], a, b, double(got), double(want));
			if constexpr (compound) {
				A c = a;
				switch (op) {
				case 0: c += b; break;
				case 1: c -= b; break;
				case 2: c *= b; break;
				default: c /= b; break;
				}
				const A cwant(refs[op]);
				if (!same(c, cwant)) report((std::string(ops[op]) + "=").c_str(), a, b, double(c), double(cwant));
			}
		}
	}
	return fails;
}

// past double's range: cfloat<32,12> operands scaled by 2^1200, exactly. A product or quotient with
// an in-range operand is the oracle's result scaled back; a sum with a binary16 lies within half an
// ulp of the large operand (ulp >= 2^1181), so rounds back to it, the sticky bit deciding nothing.
int VerifyMixedOraclePastDouble(std::uint64_t seed, int nrOfRandoms, bool reportTestCases) {
	using namespace mixed_oracle;
	using C = cfloat<32, 12, uint32_t, true, false, false>;
	using H = cfloat<16, 5, uint16_t, true, false, false>;
	static_assert(std::is_same_v<promote_t<C, H>, C>, "cfloat<32,12> holds binary16's range");
	const C scale = C(std::ldexp(1.0, 600)) * C(std::ldexp(1.0, 600));   // 2^1200
	std::mt19937_64 rng(seed);
	int fails = 0;
	auto fail = [&](const std::string& what) { if (++fails <= 10 && reportTestCases) std::cerr << "FAIL: " << what << '\n'; };
	for (int i = 0; i < nrOfRandoms; ++i) {
		// a cfloat<32,12> in [2^-40, 2^40), then 2^1200 times it
		C m;
		m.setbits((rng() & 0x7FFFFull) | ((static_cast<std::uint64_t>(2047 - 40 + (rng() % 80))) << 19) | ((rng() & 1ull) << 31));
		const C big = m * scale;   // exact: a power of two
		const H h = draw<H>(rng, (i & 1) != 0);
		if (!usable(h)) continue;
		const double x = double(m), y = double(h);
		if (y != 0.0) {
			const C want = C(odd_mul(x, y)) * scale;
			if (!same(C(big * h), want)) fail("cfloat<32,12>(" + std::to_string(x) + " 2^1200) * " + std::to_string(y));
			C c = big; c *= h;
			if (!same(c, want)) fail("cfloat<32,12>(" + std::to_string(x) + " 2^1200) *= " + std::to_string(y));
			const C wq = C(odd_div(x, y)) * scale;
			if (!same(C(big / h), wq)) fail("cfloat<32,12>(" + std::to_string(x) + " 2^1200) / " + std::to_string(y));
		}
		if (!same(C(big + h), big) || !same(C(big - h), big) || !same(C(h - big), C(-big))) fail("cfloat<32,12>(" + std::to_string(x) + " 2^1200) +- " + std::to_string(y));
		C s = big; s += h;
		if (!same(s, big)) fail("cfloat<32,12>(" + std::to_string(x) + " 2^1200) += " + std::to_string(y));
	}
	return fails;
}

int VerifyMixedOracles(bool reportTestCases) {
	int fails = 0;
	// a MinGW CRT fma is correctly rounded only where the toolchain enables fma (as the cfloat fma test)
#if !defined(__MINGW32__) || defined(__FMA__)
	using Half    = cfloat<16, 5, uint16_t, true, false, false>;
	using Half8   = cfloat<16, 5, uint8_t, true, false, false>;    // uint8 limbs
	using Quarter = cfloat<8, 2, uint8_t, true, false, false>;
	using HalfSat = cfloat<16, 5, uint16_t, true, true, true>;     // maxexp values, saturating
	using C8_4    = cfloat<8, 4, uint8_t, true, false, false>;
	using C9_6    = cfloat<9, 6, uint8_t, true, false, false>;     // 2 fraction bits
	using C8_6    = cfloat<8, 6, uint8_t, true, false, false>;     // 1 fraction bit
	constexpr int N = 20000;
	fails += VerifyMixedOracle<posit<16, 1>, fixpnt<16, 8>, true>("posit<16,1> op fixpnt<16,8>", 1, N, reportTestCases);
	fails += VerifyMixedOracle<posit<32, 2>, cfloat<12, 4, uint8_t, true, false, false>, true>("posit<32,2> op cfloat<12,4>", 2, N, reportTestCases);
	fails += VerifyMixedOracle<cfloat<12, 4, uint8_t, true, false, false>, posit<32, 2>, true>("cfloat<12,4> op posit<32,2>", 3, N, reportTestCases);
	fails += VerifyMixedOracle<Half, posit<8, 0>, true>("binary16 op posit<8,0>", 4, N, reportTestCases);
	fails += VerifyMixedOracle<posit<8, 0>, Half, true>("posit<8,0> op binary16", 5, N, reportTestCases);
	fails += VerifyMixedOracle<Half8, Quarter, true>("binary16 (uint8) op cfloat<8,2>", 6, N, reportTestCases);
	fails += VerifyMixedOracle<Quarter, Half8, true>("cfloat<8,2> op binary16 (uint8)", 7, N, reportTestCases);
	fails += VerifyMixedOracle<HalfSat, C8_4, true>("saturating cfloat<16,5> op cfloat<8,4>", 8, N, reportTestCases);
	fails += VerifyMixedOracle<C8_4, HalfSat, true>("cfloat<8,4> op saturating cfloat<16,5>", 9, N, reportTestCases);
	fails += VerifyMixedOracle<C9_6, C8_6, true>("cfloat<9,6> op cfloat<8,6>", 10, N, reportTestCases);
	fails += VerifyMixedOracle<C8_6, C9_6, true>("cfloat<8,6> op cfloat<9,6>", 11, N, reportTestCases);
	fails += VerifyMixedOracle<C9_6, fixpnt<8, 4>, true>("cfloat<9,6> op fixpnt<8,4>", 12, N, reportTestCases);
	fails += VerifyMixedOraclePastDouble(13, N, reportTestCases);
#else
	(void)reportTestCases;
#endif
	return fails;
}

// an accumulator with the compound operators and no binary ones: a mixed += keeps its own += (CodeRabbit
// on #2209: the fallback computed lhs + rhs, which does not compile for it)
struct compound_only_accumulator {
	double v;
	constexpr compound_only_accumulator() : v(0.0) {}
	explicit constexpr compound_only_accumulator(double d) : v(d) {}
	explicit constexpr operator double() const { return v; }
	constexpr bool iszero() const { return v == 0.0; }
	constexpr bool sign() const { return v < 0.0; }
	constexpr compound_only_accumulator& operator+=(const compound_only_accumulator& r) { v += r.v; return *this; }
	constexpr compound_only_accumulator& operator-=(const compound_only_accumulator& r) { v -= r.v; return *this; }
	constexpr compound_only_accumulator& operator*=(const compound_only_accumulator& r) { v *= r.v; return *this; }
	constexpr compound_only_accumulator& operator/=(const compound_only_accumulator& r) { v /= r.v; return *this; }
};

// an accumulator whose op= takes a temporary only: the converted operand is passed on as one
struct rvalue_only_accumulator {
	double v;
	constexpr rvalue_only_accumulator() : v(0.0) {}
	explicit constexpr rvalue_only_accumulator(double d) : v(d) {}
	explicit constexpr operator double() const { return v; }
	constexpr bool iszero() const { return v == 0.0; }
	constexpr bool sign() const { return v < 0.0; }
	constexpr rvalue_only_accumulator& operator+=(rvalue_only_accumulator&& r) { v += r.v; return *this; }
	constexpr rvalue_only_accumulator& operator-=(rvalue_only_accumulator&& r) { v -= r.v; return *this; }
	constexpr rvalue_only_accumulator& operator*=(rvalue_only_accumulator&& r) { v *= r.v; return *this; }
	constexpr rvalue_only_accumulator& operator/=(rvalue_only_accumulator&& r) { v /= r.v; return *this; }
};

// integer op= fixpnt in a constant expression: the intermediate reaches integer and fixpnt normalize()
constexpr integer<64> constexpr_integer_compound(unsigned fixbits) {
	integer<64> x(2);
	fixpnt<32, 16> h{};
	h.setbits(fixbits);
	x += h;
	return x;
}

// the lns comparison past int exponents and past 16 fraction bits, and the compound fallback
int VerifyExactIntermediateLns(bool reportTestCases) {
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; };

	{
		// an exponent field of 32 bits or more: scale() is an int and wrapped, so 2^(2^32) compared
		// equal to 1 and 2^(2^31) below it (CodeRabbit on #2209)
		using LW = lns<40, 0, uint64_t>;
		using C = cfloat<32, 8, uint32_t, true, false, false>;
		LW big32, big31, tiny32;
		big32.setbits(1ull << 32);                                   // 2^(2^32)
		big31.setbits(1ull << 31);                                   // 2^(2^31)
		tiny32.setbits(((1ull << 39) - 1) & ~((1ull << 32) - 1));    // 2^(-2^32)
		const C one(1.0), tiny(std::ldexp(1.0, -100));
		if (!(big32 > one) || big32 == one) fail("lns<40,0>(2^(2^32)) is not above cfloat<32,8>(1)");
		if (!(big31 > one)) fail("lns<40,0>(2^(2^31)) is not above cfloat<32,8>(1)");
		if (!(tiny32 < tiny) || !(tiny32 > C(0.0))) fail("lns<40,0>(2^(-2^32)) is not between 0 and 2^-100");
	}
	{
		// 20 fraction bits: the exact squares declined, and the fallback converted the cfloat to the lns,
		// which rounded the double image of sqrt 2 back to sqrt 2 (CodeRabbit on #2209)
		using L20 = lns<40, 20, uint64_t>;
		using C64 = cfloat<64, 11, uint64_t, true, false, false>;
		L20 r2;
		r2.setbits(1ull << 19);   // 2^(1/2)
		const double d = static_cast<double>(r2);
		const C64 img{ d };
		if (r2 == img || !(r2 != img)) fail("lns<40,20>(sqrt 2) equals its rounded double image in cfloat<64,11>");
		const double p = d * d;
		const bool above2 = ((p - 2.0) + std::fma(d, d, -p)) > 0.0;
		if (!(r2 < img) == above2 || (r2 > img) == above2) fail("lns<40,20>(sqrt 2) against its rounded double image is misordered");
		// and the neighbours of 2^(1/2^20) in a cfloat<64,11>
		L20 e1;
		e1.setbits(1ull);
		const double t = std::exp2(std::ldexp(1.0, -20));
		const C64 below{ std::nextafter(t, 0.0) }, above{ std::nextafter(t, 4.0) };
		if (!(e1 > below) || !(e1 < above)) fail("lns<40,20>(2^(2^-20)) against the doubles around it");
	}
	{
		// lns against a zero, in a constant expression (CodeRabbit on #2209)
		using L8 = lns<8, 0, uint8_t>;
		using C16 = cfloat<16, 5, uint16_t, true, false, false>;
		constexpr bool zeroEqual = [] { L8 a{}; a.setzero(); C16 b{}; b.setzero(); return a == b; }();
		static_assert(zeroEqual, "lns<8,0>(0) == cfloat<16,5>(0) in a constant expression");
		// a nonzero fraction reaches the squares: sqrt 2 against 1.5 (CodeRabbit on #2209)
		constexpr bool sqrt2Below = [] { lns<16, 4, uint16_t> a{}; a.setbits(8); C16 b{}; b.setbits(0x3E00); return a < b && b > a; }();
		static_assert(sqrt2Below, "lns<16,4>(sqrt 2) < cfloat<16,5>(1.5) in a constant expression");
		// and integer op= fixpnt, exact and fractional right operands (CodeRabbit on #2209)
		static_assert(constexpr_integer_compound(1u << 16) == integer<64>(3), "integer<64>(2) += fixpnt(1) in a constant expression");
		static_assert(constexpr_integer_compound(1u << 15) == integer<64>(2), "integer<64>(2) += fixpnt(0.5) in a constant expression");
	}
	{
		compound_only_accumulator acc(1.0);
		acc += cfloat<16, 5, uint16_t, true, false, false>(0.5);
		acc *= cfloat<16, 5, uint16_t, true, false, false>(2.0);
		if (static_cast<double>(acc) != 3.0) fail("compound_only_accumulator(1) += 0.5, *= 2 is not 3");
	}
	{
		rvalue_only_accumulator acc(1.0);
		acc += cfloat<16, 5, uint16_t, true, false, false>(0.5);
		acc -= cfloat<16, 5, uint16_t, true, false, false>(0.25);
		if (static_cast<double>(acc) != 1.25) fail("rvalue_only_accumulator(1) += 0.5, -= 0.25 is not 1.25");
	}
	{
		// a wide fixpnt counted only its 16 fraction bits and took the double route: maxpos = 2^47 - 2^-16
		// rounded to 2^47 there (CodeRabbit on #2209)
		using FX = fixpnt<64, 16, Saturate, uint32_t>;
		using C = cfloat<32, 8, uint32_t, true, false, false>;
		const FX mx = std::numeric_limits<FX>::max();
		const C p47(std::ldexp(1.0, 47));
		if (!(mx < p47) || mx == p47) fail("fixpnt<64,16>(maxpos) is not below cfloat<32,8>(2^47)");
		const auto d = mx - p47;
		if (!(d == decltype(d)(-std::ldexp(1.0, -16)))) fail("fixpnt<64,16>(maxpos) - cfloat<32,8>(2^47) is not -2^-16");
	}
	return fails;
}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
//#undef REGRESSION_LEVEL_OVERRIDE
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

	std::string test_suite = "cross-type conversion validation";
	std::string test_tag = "cross_type";
	bool reportTestCases = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	////////////////////////////////////////////////////////////////////
	// Section 1: Concept detection
	{
		// Universal number types should satisfy UniversalNumber
		nrOfFailedTestCases += !VerifyConcept<posit<32,2>>("posit<32,2>", true);
		nrOfFailedTestCases += !VerifyConcept<cfloat<32,8,uint32_t>>("cfloat<32,8>", true);
		nrOfFailedTestCases += !VerifyConcept<fixpnt<32,16>>("fixpnt<32,16>", true);
		nrOfFailedTestCases += !VerifyConcept<integer<32>>("integer<32>", true);
		nrOfFailedTestCases += !VerifyConcept<lns<32,16>>("lns<32,16>", true);

		// Native arithmetic types should NOT satisfy UniversalNumber
		nrOfFailedTestCases += !VerifyConcept<float>("float", false);
		nrOfFailedTestCases += !VerifyConcept<double>("double", false);
		nrOfFailedTestCases += !VerifyConcept<int>("int", false);
		nrOfFailedTestCases += !VerifyConcept<unsigned>("unsigned", false);

		if (nrOfFailedTestCases == 0) {
			std::cout << "PASS: concept detection\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 2: universal_cast conversions
	{
		int sectionFails = 0;
		double testValues[] = { 0.0, 1.0, -1.0, 0.5, -0.5, 3.14159, -2.71828, 100.0, -100.0, 0.001 };

		// posit <-> cfloat
		for (double v : testValues) {
			sectionFails += VerifyRoundTrip<posit<32,2>, cfloat<32,8,uint32_t>>(v, reportTestCases);
		}

		// posit <-> fixpnt
		for (double v : testValues) {
			sectionFails += VerifyRoundTrip<posit<32,2>, fixpnt<32,16>>(v, reportTestCases);
		}

		// cfloat <-> fixpnt
		for (double v : testValues) {
			sectionFails += VerifyRoundTrip<cfloat<32,8,uint32_t>, fixpnt<32,16>>(v, reportTestCases);
		}

		// posit <-> lns
		for (double v : testValues) {
			if (v == 0.0) continue; // lns cannot represent exact zero in all configs
			sectionFails += VerifyRoundTrip<posit<32,2>, lns<32,16>>(v, reportTestCases);
		}

		// integer -> posit (integer has no fractions)
		{
			integer<32> i(42);
			posit<32,2> p = universal_cast<posit<32,2>>(i);
			if (static_cast<double>(p) != 42.0) {
				++sectionFails;
				if (reportTestCases) std::cerr << "FAIL: integer(42) -> posit\n";
			}
		}

		// integer -> cfloat
		{
			integer<32> i(-17);
			cfloat<32,8,uint32_t> c = universal_cast<cfloat<32,8,uint32_t>>(i);
			if (static_cast<double>(c) != -17.0) {
				++sectionFails;
				if (reportTestCases) std::cerr << "FAIL: integer(-17) -> cfloat\n";
			}
		}

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: universal_cast conversions\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 3: Mixed-type arithmetic
	{
		int sectionFails = 0;

		// posit + cfloat
		sectionFails += VerifyMixedArithmetic<posit<32,2>, cfloat<32,8,uint32_t>>(3.14, 2.71, reportTestCases);

		// cfloat + fixpnt
		sectionFails += VerifyMixedArithmetic<cfloat<32,8,uint32_t>, fixpnt<32,16>>(1.5, 2.5, reportTestCases);

		// posit + fixpnt
		sectionFails += VerifyMixedArithmetic<posit<32,2>, fixpnt<32,16>>(10.0, 3.0, reportTestCases);

		// Test with negative values
		sectionFails += VerifyMixedArithmetic<posit<32,2>, cfloat<32,8,uint32_t>>(-5.0, 3.0, reportTestCases);

		// Test with very small values
		sectionFails += VerifyMixedArithmetic<posit<32,2>, cfloat<32,8,uint32_t>>(0.001, 0.002, reportTestCases);

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: mixed-type arithmetic\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 4: Mixed-type comparisons
	{
		int sectionFails = 0;

		sectionFails += VerifyMixedComparisons<posit<32,2>, cfloat<32,8,uint32_t>>(3.14, 2.71, reportTestCases);
		sectionFails += VerifyMixedComparisons<posit<32,2>, cfloat<32,8,uint32_t>>(1.0, 1.0, reportTestCases);
		sectionFails += VerifyMixedComparisons<cfloat<32,8,uint32_t>, fixpnt<32,16>>(5.0, 3.0, reportTestCases);
		sectionFails += VerifyMixedComparisons<posit<32,2>, fixpnt<32,16>>(-1.0, 1.0, reportTestCases);

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: mixed-type comparisons\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 5: Compound assignment operators
	{
		int sectionFails = 0;

		// posit += cfloat
		{
			posit<32,2> p(3.0);
			cfloat<32,8,uint32_t> c(2.0);
			p += c;
			double expected = static_cast<double>(posit<32,2>(3.0 + 2.0));
			if (static_cast<double>(p) != expected) {
				++sectionFails;
				if (reportTestCases) std::cerr << "FAIL: posit += cfloat\n";
			}
		}

		// cfloat *= posit
		{
			cfloat<32,8,uint32_t> c(4.0);
			posit<32,2> p(3.0);
			c *= p;
			double expected = static_cast<double>(cfloat<32,8,uint32_t>(4.0 * 3.0));
			if (static_cast<double>(c) != expected) {
				++sectionFails;
				if (reportTestCases) std::cerr << "FAIL: cfloat *= posit\n";
			}
		}

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: compound assignment operators\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 6: Promotion trait verification
	{
		int sectionFails = 0;

		// promote_t ranks by range, then precision, then a tie-break independent of operand order (#2059)
		using P32 = posit<32,2>;
		using P64 = posit<64,3>;
		using C16 = cfloat<16,5,uint16_t>;
		using C16w = cfloat<16,8,uint16_t>;   // bfloat16's range and precision
		using C32 = cfloat<32,8,uint32_t>;
		using I32 = integer<32>;
		using F16 = fixpnt<16,8>;

		auto expectPromotion = [&](bool same, const char* label) {
			if (!same) {
				++sectionFails;
				if (reportTestCases) std::cerr << "FAIL: promote_t " << label << '\n';
			}
		};
		// one operand covers the other in range and precision: it wins, in either order
		expectPromotion(std::is_same_v<promote_t<P32, C16>, P32>, "<posit<32,2>, cfloat<16,5>> is the posit");
		expectPromotion(std::is_same_v<promote_t<C16, P32>, P32>, "<cfloat<16,5>, posit<32,2>> is the posit");
		expectPromotion(std::is_same_v<promote_t<P64, C32>, P64>, "<posit<64,3>, cfloat<32,8>> is the posit");
		expectPromotion(std::is_same_v<promote_t<I32, F16>, I32>, "<integer<32>, fixpnt<16,8>> is the integer");
		// neither covers the other: range decides, so a sum past the narrow type's maxpos is kept
		expectPromotion(std::is_same_v<promote_t<C16w, C16>, C16w>, "<cfloat<16,8>, cfloat<16,5>> is the wide-range cfloat");
		expectPromotion(std::is_same_v<promote_t<C16, C16w>, C16w>, "<cfloat<16,5>, cfloat<16,8>> is the wide-range cfloat");
		// posit<32,2> has 28 digits to 24, but max_exponent 120 to 128: cfloat<32,8> covers the range
		expectPromotion(std::is_same_v<promote_t<P32, C32>, C32>, "<posit<32,2>, cfloat<32,8>> is the cfloat");
		expectPromotion(std::is_same_v<promote_t<C32, P32>, C32>, "<cfloat<32,8>, posit<32,2>> is the cfloat");
		// equal range, precision and size: the tie-break still gives one answer for both orders
		expectPromotion(std::is_same_v<promote_t<C16w, bfloat16>, promote_t<bfloat16, C16w>>,
			"<cfloat<16,8>, bfloat16> depends on operand order");

		// overload resolution forms promote_t for any operand pair ("-" + std::string in
		// blockbinary/to_decimal.hpp): it must stay well-formed for array operands, where
		// numeric_limits<char[2]> does not compile with libstdc++ 14
		expectPromotion(std::is_same_v<promote_t<char[2], std::string>, std::string>
		             || std::is_same_v<promote_t<char[2], std::string>, char[2]>, "<char[2], std::string> is ill-formed");

		// the value: 1e20 is past cfloat<16,5>'s maxpos (65504) but inside cfloat<16,8>'s
		{
			C16w big(1.0e20);
			C16 one(1.0);
			const double sums[2] = { static_cast<double>(big + one), static_cast<double>(one + big) };
			for (double sum : sums) {
				if (!(std::fabs(sum - static_cast<double>(big)) <= 1.0e18)) {
					++sectionFails;
					if (reportTestCases) std::cerr << "FAIL: cfloat<16,8>(1e20) + cfloat<16,5>(1) = " << sum << ", expected ~1e20\n";
				}
			}
		}

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: promotion traits\n";
		}
	}

	////////////////////////////////////////////////////////////////////
	// Section 7: Use case from issue #197 -- integer sequences to real
	{
		int sectionFails = 0;

		// Generate Fibonacci-like sequence with integers, convert to posit
		integer<32> fib_prev(1);
		integer<32> fib_curr(1);
		for (int i = 0; i < 10; ++i) {
			integer<32> next;
			next = fib_prev + fib_curr;
			fib_prev = fib_curr;
			fib_curr = next;
		}
		// fib_curr should be 144 (12th Fibonacci number)

		// Convert to posit for golden ratio approximation
		posit<32,2> ratio = universal_cast<posit<32,2>>(fib_curr);
		posit<32,2> prev = universal_cast<posit<32,2>>(fib_prev);
		posit<32,2> golden = ratio / prev;

		double goldenVal = static_cast<double>(golden);
		// Golden ratio is ~1.618, Fibonacci ratio at F(12)/F(11) = 144/89 ~= 1.6179
		if (goldenVal < 1.61 || goldenVal > 1.62) {
			++sectionFails;
			if (reportTestCases) {
				std::cerr << "FAIL: golden ratio approximation: " << goldenVal << '\n';
			}
		}

		// Convert golden ratio to cfloat for further computation
		cfloat<32,8,uint32_t> golden_cf = universal_cast<cfloat<32,8,uint32_t>>(golden);
		double cfVal = static_cast<double>(golden_cf);
		if (cfVal < 1.61 || cfVal > 1.62) {
			++sectionFails;
			if (reportTestCases) {
				std::cerr << "FAIL: golden ratio cfloat conversion: " << cfVal << '\n';
			}
		}

		nrOfFailedTestCases += sectionFails;
		if (sectionFails == 0) {
			std::cout << "PASS: issue #197 use case (integer -> posit -> cfloat)\n";
		}
	}

#if REGRESSION_LEVEL_1
	////////////////////////////////////////////////////////////////////
	// Section 7b: casts wider than the long double / double intermediate (#2133)
	nrOfFailedTestCases += ReportTestResult(VerifyWidePrecisionCast(reportTestCases), "dd/qd/cfloat<128,15>", "wide precision cast");
	nrOfFailedTestCases += ReportTestResult(VerifyNarrowingRoundsOnce(reportTestCases), "dd/qd/cfloat<128,15>", "narrowing cast rounds once");
	nrOfFailedTestCases += ReportTestResult(VerifyNarrowingRangeTies(reportTestCases), "dd -> cfloat<16,5>", "round once at overflow and subnormal ties");
	nrOfFailedTestCases += ReportTestResult(VerifyBeyondDoubleRange(reportTestCases), "posit<32,6>/cfloat<32,12>", "past double's range");
	nrOfFailedTestCases += ReportTestResult(VerifyBlocktripleBridgeRounding(reportTestCases), "posit<32,6>/cfloat<32,12>", "bridge rounds at the target's width");
	nrOfFailedTestCases += ReportTestResult(VerifyBridgeEdges(reportTestCases), "cfloat<128,15>/cfloat<14,12>/dd", "bridge edges, compound assignment");
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExactness(reportTestCases), "dd/cfloat/integer", "mixed operators in the promoted type");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerRealComparison(reportTestCases), "integer", "compared with floating-point values");
	nrOfFailedTestCases += ReportTestResult(VerifyExactIntermediate(reportTestCases), "integer/fixpnt/cfloat/lns", "blocktriple intermediate, exact compares");
	nrOfFailedTestCases += ReportTestResult(VerifyMixedOracles(reportTestCases), "cfloat/posit/fixpnt", "mixed operators against a round-to-odd oracle");
	nrOfFailedTestCases += ReportTestResult(VerifyExactIntermediateLns(reportTestCases), "lns/cfloat", "lns exponent domain, compound fallback");

	////////////////////////////////////////////////////////////////////
	// Section 8: Exhaustive cfloat-to-cfloat conversions (narrowing)
	//   cfloat<12,4> -> cfloat<8,3>: 4096 encodings
	nrOfFailedTestCases += ReportTestResult(
		VerifyExhaustiveCfloatConversion<cfloat<12,4,uint8_t>, cfloat<8,3,uint8_t>>(reportTestCases),
		"cfloat<12,4> -> cfloat<8,3>", "exhaustive narrowing conversion");

	////////////////////////////////////////////////////////////////////
	// Section 9: Exhaustive cfloat-to-cfloat conversions (widening)
	//   cfloat<8,2> -> cfloat<16,5>: 256 encodings
	nrOfFailedTestCases += ReportTestResult(
		VerifyExhaustiveCfloatConversion<cfloat<8,2,uint8_t>, cfloat<16,5,uint8_t>>(reportTestCases),
		"cfloat<8,2> -> cfloat<16,5>", "exhaustive widening conversion");

	//   cfloat<8,3> -> cfloat<12,4>: 256 encodings
	nrOfFailedTestCases += ReportTestResult(
		VerifyExhaustiveCfloatConversion<cfloat<8,3,uint8_t>, cfloat<12,4,uint8_t>>(reportTestCases),
		"cfloat<8,3> -> cfloat<12,4>", "exhaustive widening conversion");

	////////////////////////////////////////////////////////////////////
	// Section 10: Special value spot checks cfloat<32,8> <-> cfloat<16,5>
	nrOfFailedTestCases += ReportTestResult(
		VerifyCfloatSpecialValueConversions(reportTestCases),
		"cfloat<32,8> <-> cfloat<16,5>", "special value conversion (zero, inf, nan)");
#endif

#if REGRESSION_LEVEL_2
	////////////////////////////////////////////////////////////////////
	// Section 11: Exhaustive cfloat saturating + subnormals + max-exp
	//   cfloat<16,5,sat,sub,mxe> -> cfloat<8,3,sat,sub,mxe>: 65536 encodings
	nrOfFailedTestCases += ReportTestResult(
		(VerifyExhaustiveCfloatConversion<
			cfloat<16, 5, uint8_t, true, true, true>,
			cfloat< 8, 3, uint8_t, true, true, true>>(reportTestCases)),
		"cfloat<16,5,ttt> -> cfloat<8,3,ttt>", "exhaustive saturating narrowing conversion");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
