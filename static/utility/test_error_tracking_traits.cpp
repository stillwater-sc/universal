// test_error_tracking_traits.cpp: verify error_tracking_traits compile correctly
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <type_traits>
#include <universal/utility/error_tracking_traits.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/areal/areal.hpp>
#include <universal/number/interval/interval.hpp>
// valid.hpp together with the traits: a second, two-parameter declaration of valid in
// error_tracking_traits.hpp made this translation unit fail to compile (#2203)
#include <universal/number/valid/valid.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/ereal/ereal.hpp>
#include <universal/utility/tracked_shadow.hpp>

using namespace sw::universal;

// the shadow carries more significand bits than T
template<typename T>
constexpr bool shadow_is_wider() {
	return std::numeric_limits<shadow_type_t<T>>::digits > std::numeric_limits<T>::digits;
}

// the shadow reaches at least T's largest binade. (The small end is checked at run time below:
// a multi-double's numeric_limits::min_exponent is its full-precision floor, 2^(-1022 + 53),
// though it still holds every double down to 2^-1074.)
template<typename T>
constexpr bool shadow_covers_range() {
	return std::numeric_limits<shadow_type_t<T>>::max_exponent >= std::numeric_limits<T>::max_exponent;
}

int fail(const char* what) { std::cout << "FAIL: " << what << '\n'; return 1; }

// CodeRabbit on #2216: range, construction from T, and error in shadow precision
int verify_shadow_conversions() {
	int fails = 0;
	// 1. a shadow with T's exponent range: on x87, 2^-1100 * 2^100 is exact, and dd turned
	//    2^-1100 into 0
	{
		using L = long double;
		TrackedShadow<L> a(std::ldexp(L(1), -1100)), b(std::ldexp(L(1), 100));
		TrackedShadow<L> p = a * b;
		if (std::numeric_limits<L>::max_exponent > 1024) {
			if (!p.is_exact() || p.error() != 0.0) fails += fail("long double 2^-1100 * 2^100 is exact in its shadow");
		}
	}
	{
		using C = cfloat<128, 15, std::uint32_t, true, false, false>;
		// 2^-1100 built in cfloat: through long double it needs LONG_DOUBLE_SUPPORT (off on MSVC)
		const C half_way(std::ldexp(1.0, -550));
		const C tiny = half_way * half_way;
		TrackedShadow<C> a(tiny), b(C(std::ldexp(1.0, 100)));
		TrackedShadow<C> p = a * b;
		if (!p.is_exact() || p.error() != 0.0) fails += fail("cfloat<128,15> 2^-1100 * 2^100 is exact in its shadow");
	}
	// 2. construction and assignment from T itself, for every shadow kind
	{
		using C = cfloat<32, 8, std::uint32_t, true, false, false>;
		TrackedShadow<C> x(C(1.5)); x = C(2.5);
		if (!x.is_exact() || double(x.value()) != 2.5) fails += fail("TrackedShadow<cfloat<32,8>> from cfloat");
	}
	{
		using C = cfloat<64, 11, std::uint32_t, true, false, false>;   // dd shadow
		C third = C(1.0) / C(3.0);
		TrackedShadow<C> x(third);
		if (!x.is_exact()) fails += fail("TrackedShadow<cfloat<64,11>> from cfloat keeps every bit");
	}
	{
		// is_exact() converts value_ the same way the constructor did, so it cannot see a lost
		// bit: compare the shadow to an independently built dd. 1 + 2^-55 is exact in posit<64,3>
		using P = posit<64, 3>;   // dd shadow
		const double tiny = std::ldexp(1.0, -55);
		P v = P(1.0) + P(tiny);
		const dd want = dd(1.0) + dd(tiny);
		TrackedShadow<P> x(v);
		if (!(x.shadow() == want)) fails += fail("TrackedShadow<posit<64,3>> construction keeps 1 + 2^-55");
		x = P(2.0); x = v;
		if (!(x.shadow() == want)) fails += fail("TrackedShadow<posit<64,3>> assignment keeps 1 + 2^-55");
	}
	{
		// an unsigned integer whose leading double rounds up: 2^53 + 3 -> 2^53 + 4. Peeling it
		// off in the unsigned type wrapped the remainder
		const unsigned long long n = 9007199254740995ull;
		TrackedShadow<double> x(n);
		if (!(x.shadow() == dd(9007199254740992.0) + dd(3.0))) fails += fail("TrackedShadow<double>(2^53 + 3ull) shadow is exact");
		TrackedShadow<double> y(-9007199254740995ll);
		if (!(y.shadow() == -(dd(9007199254740992.0) + dd(3.0)))) fails += fail("TrackedShadow<double>(-(2^53 + 3)) shadow is exact");
	}
	{
		// small signed integers and bool: -1 went through a 32-bit unsigned and became
		// -(2^64 - 2^32 + 1); bool did not compile
		TrackedShadow<double> m(-1);
		if (!(m.shadow() == dd(-1.0))) fails += fail("TrackedShadow<double>(-1) shadow is -1");
		TrackedShadow<double> t(true);
		if (!(t.shadow() == dd(1.0))) fails += fail("TrackedShadow<double>(true) shadow is 1");
		TrackedShadow<double> lo(std::numeric_limits<long long>::min());
		if (!(lo.shadow() == dd(-9223372036854775808.0))) fails += fail("TrackedShadow<double>(LLONG_MIN) shadow is exact");
	}
	{
		// a narrow exponent with a long fraction has subnormals below double's: cfloat<640,10>
		// reaches 2^-1139, so a multi-double shadow lost 2^-1100
		using C = cfloat<640, 10, std::uint32_t, true, false, false>;
		static_assert(!detail::fits_double_range(10, 629), "cfloat<640,10> subnormals pass 2^-1074");
		const C half_way(std::ldexp(1.0, -550));
		TrackedShadow<C> a(half_way * half_way), b(C(std::ldexp(1.0, 100)));
		TrackedShadow<C> p = a * b;
		if (!p.is_exact() || p.error() != 0.0) fails += fail("cfloat<640,10> 2^-1100 * 2^100 is exact in its shadow");
	}
	{
		// cfloat's widest exponent, es = 20: the shadow stays at es = 20 (es = 21 does not exist)
		using C = cfloat<64, 20, std::uint32_t, true, false, false>;
		static_assert(error_tracking_traits<C>::shadow_type::es == 20, "es = 20 shadow");
		TrackedShadow<C> a(C(1.5)), b(C(2.0));
		TrackedShadow<C> p = a * b;
		if (!p.is_exact() || double(p.value()) != 3.0) fails += fail("TrackedShadow<cfloat<64,20>> 1.5 * 2 is exact");
	}
	{
		// max-exponent values: cfloat<64,11> with hasMaxExpValues reaches 2^1024, so its shadow
		// cannot be dd
		using C = cfloat<64, 11, std::uint32_t, true, true, false>;
		static_assert(!std::is_same_v<error_tracking_traits<C>::shadow_type, dd>, "maxExpValues widens the shadow");
		C top; top.setbits(0x7FF0000000000000ull);   // 2^1024, finite
		TrackedShadow<C> t(top);
		using SH = error_tracking_traits<C>::shadow_type;
		// compared with 2^512 * 2^512 formed in the shadow type, not with the same conversion
		const SH want = SH(std::ldexp(1.0, 512)) * SH(std::ldexp(1.0, 512));
		if (!t.is_exact() || !(t.shadow() == want) || isinf(t.shadow()) || t.shadow() != t.shadow())
			fails += fail("TrackedShadow<cfloat<64,11,maxExp>> keeps 2^1024");
	}
	{
		// a cfloat without subnormals flushes the peel's remainders below its smallest normal
		// (2^-14 for es = 5): 1 + 2^-60 peeled to 1.0 and reported exact
		using C = cfloat<128, 5, std::uint32_t, false, false, false>;
		using SH = error_tracking_traits<C>::shadow_type;
		C v(1.0); v.setbit(98); v.setbit(62);   // 1 + 2^-24 + 2^-60: fraction bits 122 - 24, 122 - 60
		// compared with a qd built independently, through construction and through assignment
		const SH want = SH(1.0) + SH(std::ldexp(1.0, -24)) + SH(std::ldexp(1.0, -60));
		TrackedShadow<C> x(v);
		if (!(x.shadow() == want)) fails += fail("TrackedShadow<cfloat<128,5,no subnormals>> constructed keeps 1 + 2^-24 + 2^-60");
		TrackedShadow<C> y;
		y = v;
		if (!(y.shadow() == want)) fails += fail("TrackedShadow<cfloat<128,5,no subnormals>> assigned keeps 1 + 2^-24 + 2^-60");
	}
	{
		// an integer's ulp is 1, not 0/0
		TrackedShadow<int> i(1);
		if (!(i.ulps_error() == 0.0)) fails += fail("TrackedShadow<int>(1) has 0 ulps");
	}
	{
		// a native shadow still constructs at compile time
		constexpr TrackedShadow<float> c(1.5f);
		static_assert(c.value() == 1.5f && c.shadow() == 1.5, "constexpr TrackedShadow<float>");
	}
	{
		// ulps in T's epsilon even when that epsilon is below double's range: cfloat<1200,11>'s is
		// 2^-1188; through double it became 0 and an exact value gave 0/0
		using W = cfloat<1200, 11, std::uint32_t, true, false, false>;
		TrackedShadow<W> w(W(1.5));
		const double u = w.ulps_error();
		if (!(u == 0.0)) fails += fail("TrackedShadow<cfloat<1200,11>> exact value has 0 ulps");
	}
	{
		using C = cfloat<128, 15, std::uint32_t, true, false, false>;   // cfloat shadow
		C third = C(1.0) / C(3.0);
		TrackedShadow<C> x(third);
		if (!x.is_exact()) fails += fail("TrackedShadow<cfloat<128,15>> from cfloat keeps every bit");
	}
	// 3. the error is taken in shadow precision: areal<64,8> truncates 1 + 2^-55 to 1, the dd
	//    shadow keeps it, and both rounded to 1.0 in double
	{
		using A = areal<64, 8>;
		TrackedShadow<A> a(1.0), b(std::ldexp(1.0, -55));
		auto c = a + b;
		if (c.is_exact() || !(c.error() > 0.0)) fails += fail("areal<64,8> 1 + 2^-55 is inexact in its shadow");
	}
	return fails;
}

template<typename T>
void test_traits(const char* name) {
	using traits = error_tracking_traits<T>;
	std::cout << name << ":\n";
	std::cout << "  has_exact_errors:     " << (traits::has_exact_errors ? "yes" : "no") << '\n';
	std::cout << "  exact_multiplication: " << (traits::exact_multiplication ? "yes" : "no") << '\n';
	std::cout << "  tracks_uncertainty:   " << (traits::tracks_uncertainty ? "yes" : "no") << '\n';
	std::cout << "  is_interval_type:     " << (traits::is_interval_type ? "yes" : "no") << '\n';
	std::cout << "  default_strategy:     " << strategy_name(traits::default_strategy) << '\n';
	std::cout << "  nbits:                " << traits::nbits << '\n';
	std::cout << '\n';
}

int main() {
	std::cout << "Error Tracking Traits Test\n";
	std::cout << "==========================\n\n";

	// Native types
	test_traits<float>("float");
	test_traits<double>("double");

	// Universal types
	test_traits<cfloat<32, 8>>("cfloat<32,8>");
	test_traits<posit<32, 2>>("posit<32,2>");
	test_traits<lns<32, 8>>("lns<32,8>");
	test_traits<areal<32, 8>>("areal<32,8>");
	test_traits<interval<double>>("interval<double>");
	test_traits<valid<16, 1>>("valid<16,1>");

	// Compile-time assertions
	static_assert(has_exact_errors_v<float>, "float should have exact errors");
	static_assert(has_exact_errors_v<double>, "double should have exact errors");
	static_assert(!has_exact_errors_v<cfloat<32,8>>, "cfloat uses Shadow (no volatile/isfinite)");
	static_assert(!has_exact_errors_v<posit<32,2>>, "posit should NOT have exact errors");

	static_assert(exact_multiplication_v<lns<32,8>>, "lns should have exact multiplication");
	static_assert(!exact_multiplication_v<float>, "float should NOT have exact multiplication");

	// areal's ubit is a flag, not an enclosure (user, #1970): not an interval, no native tracking
	static_assert(!tracks_uncertainty_v<areal<32,8>>, "areal's ubit bounds nothing");
	static_assert(tracks_uncertainty_v<interval<double>>, "interval should track uncertainty");
	static_assert(!tracks_uncertainty_v<float>, "float should NOT track uncertainty");

	static_assert(!is_interval_type_v<areal<32,8>>, "areal is NOT an interval type (#1970)");
	static_assert(is_interval_type_v<interval<double>>, "interval is an interval type");
	static_assert(!is_interval_type_v<float>, "float is NOT an interval type");

	static_assert(default_strategy_v<float> == ErrorStrategy::Exact, "float default is Exact");
	static_assert(default_strategy_v<posit<32,2>> == ErrorStrategy::Shadow, "posit default is Shadow");
	static_assert(default_strategy_v<areal<32,8>> == ErrorStrategy::Shadow, "areal default is Shadow");
	static_assert(is_interval_type_v<valid<16,1>>, "valid is an interval type");
	static_assert(default_strategy_v<valid<16,1>> == ErrorStrategy::Inherent, "valid default is Inherent");

	// every shadow is more precise than the type it shadows (#2203): cfloat and posit past 32
	// bits had long double, 64 bits on x86 and 53 on MSVC and Apple arm64, and dd and qd fell
	// to the primary template's long double
	static_assert(shadow_is_wider<float>(), "float");
	static_assert(shadow_is_wider<double>(), "double");
	static_assert(shadow_is_wider<long double>(), "long double");
	static_assert(shadow_is_wider<cfloat<16, 5>>(), "cfloat<16,5>");
	static_assert(shadow_is_wider<cfloat<32, 8>>(), "cfloat<32,8>");
	static_assert(shadow_is_wider<cfloat<64, 11>>(), "cfloat<64,11>");
	static_assert(shadow_is_wider<cfloat<80, 15>>(), "cfloat<80,15>");
	static_assert(shadow_is_wider<cfloat<128, 15>>(), "cfloat<128,15>");
	static_assert(shadow_is_wider<cfloat<256, 19>>(), "cfloat<256,19>");
	static_assert(shadow_is_wider<posit<32, 2>>(), "posit<32,2>");
	static_assert(shadow_is_wider<posit<64, 3>>(), "posit<64,3>");
	static_assert(shadow_is_wider<posit<128, 4>>(), "posit<128,4>");
	static_assert(shadow_is_wider<lns<32, 8>>(), "lns<32,8>");
	static_assert(shadow_is_wider<lns<64, 60>>(), "lns<64,60>");
	static_assert(shadow_is_wider<areal<32, 8>>(), "areal<32,8>");
	static_assert(shadow_is_wider<areal<64, 11>>(), "areal<64,11>");
	static_assert(shadow_is_wider<dd>(), "dd");
	static_assert(shadow_is_wider<qd>(), "qd");
	static_assert(std::is_same_v<shadow_type_t<double>, dd>, "double shadows in dd, not long double");
	static_assert(std::is_same_v<shadow_type_t<dd>, qd>, "dd shadows in qd");
	// and the shadow reaches T's exponent range (CodeRabbit, #2216)
	static_assert(shadow_covers_range<float>(), "float");
	static_assert(shadow_covers_range<double>(), "double");
	static_assert(shadow_covers_range<long double>(), "long double");
	static_assert(shadow_covers_range<cfloat<64, 11>>(), "cfloat<64,11>");
	static_assert(shadow_covers_range<cfloat<80, 15>>(), "cfloat<80,15>");
	static_assert(shadow_covers_range<cfloat<128, 15>>(), "cfloat<128,15>");
	if (verify_shadow_conversions() != 0) return 1;

	// the case the sweep reported: (1 + 2^-80) - 1 in cfloat<128,15> is exact, and the shadow
	// is now wide enough to say so. With a long double shadow, 1 + 2^-80 rounded to 1 there.
	{
		using C = cfloat<128, 15, std::uint32_t, true, false, false>;
		TrackedShadow<C> one(1.0), tiny(std::ldexp(1.0, -80));
		TrackedShadow<C> r = (one + tiny) - one;
		if (static_cast<double>(r.shadow()) != std::ldexp(1.0, -80) || r.error() != 0.0) {
			std::cout << "FAIL: TrackedShadow<cfloat<128,15>> (1 + 2^-80) - 1: shadow " << static_cast<double>(r.shadow())
			          << " error " << r.error() << '\n';
			return 1;
		}
	}

	std::cout << "All compile-time assertions passed!\n";
	std::cout << "error_tracking_traits: PASS\n";

	return 0;
}
