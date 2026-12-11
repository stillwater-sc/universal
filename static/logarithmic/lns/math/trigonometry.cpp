// trigonometry.cpp: test suite runner for trigonometric functions (sin/cos/tan/atan/acos/asin)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <random>
// use default library configuration
#include <universal/number/lns/lns.hpp>
#include <universal/verification/lns_test_suite_mathlib.hpp>

/* 
Writes result sine result sin(pia) to the location pointed to by sp
Writes result cosine result cos(pia) to the location pointed to by cp

In extensive testing, no errors > 0.97 ulp were found in either the sine
or cosine results, suggesting the results returned are faithfully rounded.

Reference:
https://stackoverflow.com/questions/42792939/implementation-of-sinpi-and-cospi-using-standard-c-math-library
*/
void my_sincospi(double a, double *sp, double *cp)
{
	double c, r, s, t, az;
	int64_t i;

	az = a * 0.0; // must be evaluated with IEEE-754 semantics
				  /* for |a| >= 2**53, cospi(a) = 1.0, but cospi(Inf) = NaN */
	a = (fabs(a) < 9.0071992547409920e+15) ? a : az;  // 0x1.0p53
													  /* reduce argument to primary approximation interval (-0.25, 0.25) */
	r = nearbyint(a + a); // must use IEEE-754 "to nearest" rounding
	i = (int64_t)r;
	t = fma(-0.5, r, a);
	/* compute core approximations */
	s = t * t;
	/* Approximate cos(pi*x) for x in [-0.25,0.25] */
	r = -1.0369917389758117e-4;
	r = fma(r, s, 1.9294935641298806e-3);
	r = fma(r, s, -2.5806887942825395e-2);
	r = fma(r, s, 2.3533063028328211e-1);
	r = fma(r, s, -1.3352627688538006e+0);
	r = fma(r, s, 4.0587121264167623e+0);
	r = fma(r, s, -4.9348022005446790e+0);
	c = fma(r, s, 1.0000000000000000e+0);
	/* Approximate sin(pi*x) for x in [-0.25,0.25] */
	r = 4.6151442520157035e-4;
	r = fma(r, s, -7.3700183130883555e-3);
	r = fma(r, s, 8.2145868949323936e-2);
	r = fma(r, s, -5.9926452893214921e-1);
	r = fma(r, s, 2.5501640398732688e+0);
	r = fma(r, s, -5.1677127800499516e+0);
	s = s * t;
	r = r * s;
	s = fma(t, 3.1415926535897931e+0, r);
	/* map results according to quadrant */
	if (i & 2) {
		s = 0.0 - s; // must be evaluated with IEEE-754 semantics
		c = 0.0 - c; // must be evaluated with IEEE-754 semantics
	}
	if (i & 1) {
		t = 0.0 - s; // must be evaluated with IEEE-754 semantics
		s = c;
		c = t;
	}
	/* IEEE-754: sinPi(+n) is +0 and sinPi(-n) is -0 for native integers n */
	if (a == floor(a)) s = az;
	*sp = s;
	*cp = c;
}

double sinpi(double arg) {
	double s, c;
	my_sincospi(arg, &s, &c);
	return s;
}

double cospi(double arg) {
	double s, c;
	my_sincospi(arg, &s, &c);
	return c;
}

#ifdef CPP17_HEXFLOAT_LITERALS
/* 
Writes result sine result sin(pia) to the location pointed to by sp
Writes result cosine result cos(pia) to the location pointed to by cp

In exhaustive testing, the maximum error in sine results was 0.96677 ulp,
the maximum error in cosine results was 0.96563 ulp, meaning results are
faithfully rounded.
*/
void my_sincospif(float a, float *sp, float *cp)
{
	float az, t, c, r, s;
	int32_t i;

	az = a * 0.0f; // must be evaluated with IEEE-754 semantics
				   /* for |a| > 2**24, cospi(a) = 1.0f, but cospi(Inf) = NaN */
	a = (fabsf(a) < 0x1.0p24f) ? a : az;
	r = nearbyintf(a + a); // must use IEEE-754 "to nearest" rounding
	i = (int32_t)r;
	t = fmaf(-0.5f, r, a);
	/* compute core approximations */
	s = t * t;
	/* Approximate cos(pi*x) for x in [-0.25,0.25] */
	r = 0x1.d9e000p-3f;
	r = fmaf(r, s, -0x1.55c400p+0f);
	r = fmaf(r, s, 0x1.03c1cep+2f);
	r = fmaf(r, s, -0x1.3bd3ccp+2f);
	c = fmaf(r, s, 0x1.000000p+0f);
	/* Approximate sin(pi*x) for x in [-0.25,0.25] */
	r = -0x1.310000p-1f;
	r = fmaf(r, s, 0x1.46737ep+1f);
	r = fmaf(r, s, -0x1.4abbfep+2f);
	r = (t * s) * r;
	s = fmaf(t, 0x1.921fb6p+1f, r);
	if (i & 2) {
		s = 0.0f - s; // must be evaluated with IEEE-754 semantics
		c = 0.0f - c; // must be evaluated with IEEE-754 semantics
	}
	if (i & 1) {
		t = 0.0f - s; // must be evaluated with IEEE-754 semantics
		s = c;
		c = t;
	}
	/* IEEE-754: sinPi(+n) is +0 and sinPi(-n) is -0 for native floats n */
	if (a == floorf(a)) s = az;
	*sp = s;
	*cp = c;
}
#endif

/* 
This function computes the great-circle distance of two points on earth
using the Haversine formula, assuming spherical shape of the planet. A
well-known numerical issue with the formula is reduced accuracy in the
case of near antipodal points.

lat1, lon1  latitude and longitude of first point, in degrees [-90,+90]
lat2, lon2  latitude and longitude of second point, in degrees [-180,+180]
radius      radius of the earth in user-defined units, e.g. 6378.2 km or
3963.2 miles

returns:    distance of the two points, in the same units as radius

Reference: http://en.wikipedia.org/wiki/Great-circle_distance
*/
double haversine(double lat1, double lon1, double lat2, double lon2, double radius) {
	double dlat, dlon, c1, c2, d1, d2, a, c, t;

	c1 = cospi(lat1 / 180.0);
	c2 = cospi(lat2 / 180.0);
	dlat = lat2 - lat1;
	dlon = lon2 - lon1;
	d1 = sinpi(dlat / 360.0);
	d2 = sinpi(dlon / 360.0);
	t = d2 * d2 * c1 * c2;
	a = d1 * d1 + t;
	c = 2.0 * asin(fmin(1.0, sqrt(a)));
	return radius * c;
}

// generate specific test case that you can trace with the trace conditions in lns.hpp
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCase(Ty a) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> pa{}, pref{}, psin{};
	pa = a;
	ref = std::sin(a);
	pref = ref;
	psin = sw::universal::sin(pa);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> sin(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(pa) << " -> sin( " << pa << ") = " << sw::universal::to_binary(psin) << " (reference: " << sw::universal::to_binary(pref) << ")   " ;
	std::cout << (pref == psin ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

// past double's range the trig functions evaluate in efloat (#2150): within one encoding of libm where
// libm can be trusted, and NaN, not a finite guess, for an argument whose evaluations at the 2048-bit cap
// still disagree (1.5 2^5000 is irrational in lns, so no precision up to the cap pins its sine)
template<typename Lns>
int VerifyTrigPastDouble(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto near = [](const Lns& got, double ref) {
		const Lns r(ref);
		Lns up(r), dn(r);
		++up;
		--dn;
		return got == r || got == up || got == dn;
	};
	for (double v : { -3.0, -0.4, 0.001, 0.7, 1.2, 2.5, 6.0 }) {
		const Lns x(v);
		const double d = double(x);
		if (!near(sin(x), std::sin(d)) || !near(cos(x), std::cos(d)) || !near(atan(x), std::atan(d))) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " trig at " << d << '\n';
		}
	}
	// huge arguments that the cap can still reduce: the argument carries its integer bits (W starts past
	// log2|x| + 2 rbits + 96), so the result matches a 2240-bit evaluation of the same lns value
	for (int j : { 100, 700, 1500 }) {
		const Lns x = Lns(1.5) * ldexp(Lns(1), j);
		Lns ref;
		lns_rounding::encodeValue(sin(lns_math::valueOf(x, 2240)), ref);
		if (!(sin(x) == ref)) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " sin(1.5 2^" << j << ")\n";
		}
	}
	const Lns huge = Lns(1.5) * ldexp(Lns(1), 5000);
	if (!sin(huge).isnan()) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cerr << "FAIL " << type_tag(huge) << " sin(1.5 2^5000) is not NaN\n";
	}
	return nrOfFailedTestCases;
}

// asin, acos, acosh and atanh near |x| = 1 amplify the rounding of double(x), by up to 1 / (1 - |x|):
// lns<48,40> acos(2^(-2^-40)) was off in its last 15 bits, and 195 of 624 cases here misrounded (#2204)
template<typename TestType>
int VerifyInverseNearOne(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;
	for (int j = 0; j <= 38; ++j) {
		for (int s : { -1, 1 }) {
			for (long long d : { 0LL, 1LL }) {
				const long long k = s * ((1LL << j) + d);
				const TestType x(std::exp2(std::ldexp(double(k), -static_cast<int>(TestType::rbits))));
				auto check = [&](const char* name, const TestType& r, const TestType& ref) {
					if (r != ref && !(r.isnan() && ref.isnan())) {
						++nrOfFailedTests;
						if (reportTestCases) ReportOneInputFunctionError("FAIL", name, x, r, ref);
					}
				};
				check("asin",  asin(x),  lnsMathReference(x, [](const lns_math::E& v) { return asin(v); }));
				check("acos",  acos(x),  lnsMathReference(x, [](const lns_math::E& v) { return acos(v); }));
				check("acosh", acosh(x), lnsMathReference(x, [](const lns_math::E& v) { return acosh(v); }));
				check("atanh", atanh(x), lnsMathReference(x, [](const lns_math::E& v) { return atanh(v); }));
			}
		}
	}
	// the efloat engine's argument carries the working precision: exp2(0) returned an untagged 1, and
	// asin(1) then rounded pi/2 at set_default_precision()'s bits (#2204)
	{
		const TestType one(1.0);
		const TestType want = asin(one);
		set_default_precision(32);
		const TestType got = asin(one);
		set_default_precision(0);
		if (got != want) {
			++nrOfFailedTests;
			if (reportTestCases) ReportOneInputFunctionError("FAIL", "asin at a 32-bit efloat default", one, got, want);
		}
	}
	// and from zero, which valueOf returned before tagging it: lns<50,42> acos(0) = pi/2 (#2204)
	{
		using Wide = lns<50, 42, std::uint32_t>;
		const Wide zero(0.0);
		const Wide want = acos(zero);
		set_default_precision(32);
		const Wide got = acos(zero);
		set_default_precision(0);
		if (got != want) {
			++nrOfFailedTests;
			if (reportTestCases) ReportOneInputFunctionError("FAIL", "acos at a 32-bit efloat default", zero, got, want);
		}
	}
	return nrOfFailedTests;
}

// A layout past the fits_double cap (rbits <= 40): lns<61,50> went through libm with 2 bits to spare,
// and sin rounded 48 of 300 random arguments in [0.1, 3] wrong, by up to 5 units (#2204). It now
// takes the efloat engine; lns<48,40>, inside the cap, keeps libm and its 12 spare bits.
template<typename Lns>
int VerifySineNearTheCap(bool reportTestCases, unsigned samples) {
	using namespace sw::universal;
	int fails = 0;
	std::mt19937_64 rng(2204);
	std::uniform_real_distribution<double> dist(0.1, 3.0);
	for (unsigned i = 0; i < samples; ++i) {
		const Lns x(dist(rng));
		const Lns r = sin(x);
		const Lns ref = lnsMathReference(x, [](const lns_math::E& v) { return sin(v); }, true);
		if (r != ref) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(x) << " sin(" << double(x) << ") = " << to_binary(r) << ", expected " << to_binary(ref) << '\n';
		}
	}
	return fails;
}

#define MANUAL_TESTING 0
// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "lns<> mathlib trigonometry validation";
	std::string test_tag    = "trigonometry";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
//	GenerateTestCase<8, 0, double>(m_pi);
//	GenerateTestCase<16, 1, double>(m_pi);
//	GenerateTestCase<32, 2, double>(m_pi);
//	GenerateTestCase<64, 3, float>(m_pi);
//	GenerateTestCase<128, 4, float>(m_pi);
//	GenerateTestCase<256, 5, float>(m_pi);

	std::cout << "Standard sin(pi/2) : " << std::sin(m_pi*0.5) << " vs sinpi(0.5): " << sinpi(0.5) << '\n';
	std::cout << "Standard sin(pi)   : " << std::sin(m_pi)     << " vs sinpi(1.0): " << sinpi(1.0) << '\n';
	std::cout << "Standard sin(3pi/2): " << std::sin(m_pi*1.5) << " vs sinpi(1.5): " << sinpi(1.5) << '\n';
	std::cout << "Standard sin(2pi)  : " << std::sin(m_pi*2)   << " vs sinpi(2.0): " << sinpi(2.0) << '\n';

	std::cout << "haversine(0.0, 0.0, 90.0, 0.0, 1.0)  = " << haversine(0.0, 0.0, 90.0, 0.0, 1.0) << '\n';
	std::cout << "haversine(0.0, 0.0, 180.0, 0.0, 1.0)  = " << haversine(0.0, 0.0, 180, 0.0, 1.0) << '\n';

	GenerateTestCase<16, 1, uint16_t, true, true, false, double>(m_pi_2);

	nrOfFailedTestCases += ReportTestResult(VerifySine   < lns<8, 2> >(reportTestCases), "lns<8,2>", "sin");
	nrOfFailedTestCases += ReportTestResult(VerifyCosine < lns<8, 2> >(reportTestCases), "lns<8,2>", "cos");
	nrOfFailedTestCases += ReportTestResult(VerifyTangent< lns<8, 2> >(reportTestCases), "lns<8,2>", "tan");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;  // ignore failures in manual testing mode
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyTrigPastDouble< lns<32, 8, uint32_t> >(reportTestCases), "lns<32,8>", "trig past double");
	nrOfFailedTestCases += ReportTestResult(VerifySineNearTheCap< lns<61, 50, uint32_t> >(reportTestCases, 300), "lns<61,50>", "sin past the cap");
	nrOfFailedTestCases += ReportTestResult(VerifyInverseNearOne< lns<48, 40, uint32_t> >(reportTestCases), "lns<48,40>", "asin/acos/acosh/atanh near 1");
	nrOfFailedTestCases += ReportTestResult(VerifySine   < lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "sin");
	nrOfFailedTestCases += ReportTestResult(VerifyCosine < lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "cos");
	nrOfFailedTestCases += ReportTestResult(VerifyTangent< lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "tan");
	nrOfFailedTestCases += ReportTestResult(VerifyAtan   < lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "atan");
	nrOfFailedTestCases += ReportTestResult(VerifyAsin   < lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "asin");
	nrOfFailedTestCases += ReportTestResult(VerifyAcos   < lns<8, 2, uint8_t> >(reportTestCases), "lns< 8,2>", "acos");

	// nbits=64 requires long double compiler support
	// nrOfFailedTestCases += ReportTestResult(VerifyThroughRandoms<64, 2>(reportTestCases, OPCODE_SQRT, 1000), "lns<64,2>", "sin");

	nrOfFailedTestCases += ReportTestResult(VerifySine   < lns<16, 5> >(reportTestCases), "lns<16,5>", "sin");
	nrOfFailedTestCases += ReportTestResult(VerifyCosine < lns<16, 5> >(reportTestCases), "lns<16,5>", "cos");
	nrOfFailedTestCases += ReportTestResult(VerifyTangent< lns<16, 5> >(reportTestCases), "lns<16,5>", "tan");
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
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
