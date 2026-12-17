#pragma once
// multidouble_float_conversion.hpp: a multi-double (dd, qd, dd_cascade, td_cascade, qd_cascade)
// converts to float rounded once
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// float(x) was static_cast<float>(double(x)): when the double lands exactly on the midpoint of two
// floats, the tie went to even although the lower limbs put x above or below it, so
// float(1 + 2^-24 + 2^-80) was 1 instead of 1 + 2^-23 (#2259). The checks place a float midpoint in
// the leading limbs and a tail on either side of it, in the normal and subnormal range and at the
// overflow midpoint 2^128 - 2^103.
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>

namespace sw { namespace universal { namespace multidouble_verification {

	template<typename Real>
	int VerifyFloatConversion(const std::string& tag, bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto expect = [&](float got, float want, const std::string& what) {
			const bool same = (got == want && std::signbit(got) == std::signbit(want)) || (got != got && want != want);
			if (!same) {
				++nrOfFailedTests;
				if (reportTestCases) {
					std::ostringstream os;
					os << std::hexfloat << got << " != " << want;
					std::cerr << "FAIL: " << tag << ' ' << what << ": " << os.str() << '\n';
				}
			}
		};
		auto sum = [](double a, double b) { return Real(a) + Real(b); };
		const float one = 1.0f, above = std::nextafter(1.0f, 2.0f);
		const double mid = 1.0 + std::ldexp(1.0, -24);   // the midpoint of 1 and 1 + 2^-23

		// a tail above or below a midpoint decides it; with no tail the tie goes to even
		expect(float(sum(mid, std::ldexp(1.0, -80))), above, "1 + 2^-24 + 2^-80");
		expect(float(sum(mid, -std::ldexp(1.0, -80))), one, "1 + 2^-24 - 2^-80");
		expect(float(Real(mid)), one, "1 + 2^-24 ties to even");
		expect(float(sum(-mid, -std::ldexp(1.0, -80))), -above, "-(1 + 2^-24 + 2^-80)");
		expect(float(sum(-mid, std::ldexp(1.0, -80))), -one, "-(1 + 2^-24 - 2^-80)");
		// the tail in the third limb, past a second limb that is not a tie breaker on its own
		expect(float(Real(1.0) + Real(std::ldexp(1.0, -24)) + Real(std::ldexp(1.0, -90))), above, "1 + 2^-24 + 2^-90 as three terms");

		// subnormal floats: 2^-150 is the midpoint of 0 and the smallest subnormal
		const float tiny = std::numeric_limits<float>::denorm_min();
		expect(float(sum(std::ldexp(1.0, -150), std::ldexp(1.0, -1000))), tiny, "2^-150 + 2^-1000");
		expect(float(sum(std::ldexp(1.0, -150), -std::ldexp(1.0, -1000))), 0.0f, "2^-150 - 2^-1000");
		expect(float(Real(std::ldexp(1.0, -150))), 0.0f, "2^-150 ties to even, 0");
		expect(float(sum(-std::ldexp(1.0, -150), -std::ldexp(1.0, -1000))), -tiny, "-(2^-150 + 2^-1000)");

		// the overflow midpoint 2^128 - 2^103 ties to inf; a tail below it keeps the largest float
		const double overflowMid = 0x1.ffffffp+127;
		const float largest = std::numeric_limits<float>::max(), inf = std::numeric_limits<float>::infinity();
		expect(float(sum(overflowMid, -std::ldexp(1.0, 50))), largest, "2^128 - 2^103 - 2^50");
		expect(float(sum(overflowMid, std::ldexp(1.0, 50))), inf, "2^128 - 2^103 + 2^50");
		expect(float(Real(overflowMid)), inf, "2^128 - 2^103 ties to inf");
		expect(float(sum(-overflowMid, std::ldexp(1.0, 50))), -largest, "-(2^128 - 2^103 - 2^50)");

		// zeros, infinities and NaN pass through
		expect(float(Real(0.0)), 0.0f, "+0");
		expect(float(Real(-0.0)), -0.0f, "-0");
		expect(float(Real(std::numeric_limits<double>::infinity())), inf, "inf");
		expect(float(Real(std::numeric_limits<double>::quiet_NaN())), std::numeric_limits<float>::quiet_NaN(), "NaN");

		// the conversion is a constant expression for an infinity too: classifying it by inf - inf
		// made a NaN, which constant evaluation rejects
		{
			constexpr float cinf = float(Real(std::numeric_limits<double>::infinity()));
			constexpr float cneg = float(Real(-std::numeric_limits<double>::infinity()));
			constexpr float cone = float(Real(1.0) + Real(0x1p-24));
			expect(cinf, inf, "constexpr inf");
			expect(cneg, -inf, "constexpr -inf");
			expect(cone, one, "constexpr 1 + 2^-24");
		}

		// random midpoints across the float range, with a tail on a random side
		std::mt19937_64 rng(2259);
		std::uniform_int_distribution<std::uint32_t> significand(0, (1u << 23) - 1);
		std::uniform_int_distribution<int> exponent(-120, 120);
		for (int k = 0; k < 4000; ++k) {
			const int e = exponent(rng);
			const float f = std::ldexp(1.0f + static_cast<float>(significand(rng)) * 0x1p-23f, e);
			const float next = std::nextafter(f, inf);
			const double m = (static_cast<double>(f) + static_cast<double>(next)) / 2.0;   // exact
			const bool up = (rng() & 1) != 0;
			const double t = std::ldexp(up ? 1.0 : -1.0, e - 80);
			expect(float(sum(m, t)), up ? next : f, "a random midpoint with a tail " + std::string(up ? "above" : "below"));
		}
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
