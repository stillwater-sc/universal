// mixed_exact.cpp: microfloat with double and integer operands, ties to even without fraction bits,
// and the dense conversion from float, against the reference (#2371)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// - Mixed operands: there were only float overloads, so a double or a wide integer was rounded to float
//   before an exact comparison or operation: e4m3fn(1) == 1.0000000001 was true, and
//   e4m3fn(1) + (0.0625 + 2^-40) was 1.0, not 1.125. The reference computes the exact result in
//   integer<> arithmetic (a microfloat, a double and an integer are all m 2^e), rounds it to odd into a
//   double, and gives that to the reference encoder: it shares no code with the operators.
// - Without fraction bits (fbits == 0) every tie went down; ties now go to the even encoding, the even
//   exponent field, as the reference does (user decision on #2371). The tie cases come from the
//   exhaustive binary operators and the dense conversion below.
// - The dense conversion from float runs for every format, the all-subnormal one included, whose
//   overflow threshold the reference had wrong (1.984375 instead of 2.0), and it compares a NaN's sign.
#include <universal/utility/directives.hpp>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <universal/number/microfloat/microfloat.hpp>
#include <universal/number/integer/integer.hpp>
#include <universal/verification/microfloat_reference.hpp>
#include <universal/verification/test_suite.hpp>

namespace {
	using namespace sw::universal;
	using namespace sw::universal::microfloat_reference;
	using I = integer<1024, std::uint32_t, IntegerNumberType::IntegerNumber>;

	// an exact value: n 2^e, n a signed integer
	struct exact { I n; int e; };

	exact exact_of(double x) {
		int e = 0;
		const double f = std::frexp(x, &e);                          // x = f 2^e, |f| in [1/2, 1)
		return { I(static_cast<long long>(std::ldexp(f, 53))), e - 53 };
	}
	exact exact_of(long long x) {
		if (x == LLONG_MIN) return { -(I(1) << 63), 0 };
		return { I(x), 0 };
	}
	exact exact_of(unsigned long long x) {
		I n(static_cast<long long>(x >> 1));
		n <<= 1;
		n += I(static_cast<long long>(x & 1u));
		return { n, 0 };
	}

	unsigned bitlength(const I& v) { return static_cast<unsigned>(findMsb(v) + 1); }

	// |n| 2^e with the sign of n, rounded to odd into a double
	double odd_double(I n, int e, bool sticky) {
		const bool negative = n < I(0);
		if (negative) n = -n;
		if (n.iszero()) return negative ? -0.0 : 0.0;
		const unsigned b = bitlength(n);
		if (b > 53u) {
			const unsigned shift = b - 53u;
			I low = n;
			I q = n;
			q >>= static_cast<int>(shift);
			low -= (q << static_cast<int>(shift));
			if (!low.iszero()) sticky = true;
			n = q;
			e += static_cast<int>(shift);
		}
		long long m = static_cast<long long>(n);
		if (sticky) m |= 1;                                           // the bits below: odd
		const double v = std::ldexp(static_cast<double>(m), e);      // exact at these magnitudes
		return negative ? -v : v;
	}

	// a op b, exactly, rounded to odd into a double, for finite nonzero operands
	double reference_op(char op, exact a, exact b) {
		switch (op) {
		case '+': case '-': {
			if (op == '-') b.n = -b.n;
			const int e = std::min(a.e, b.e);
			I na = a.n, nb = b.n;
			na <<= (a.e - e);
			nb <<= (b.e - e);
			const I s = na + nb;
			if (s.iszero()) return 0.0;
			return odd_double(s, e, false);
		}
		case '*':
			return odd_double(a.n * b.n, a.e + b.e, false);
		default: {
			// floor(|a| 2^K / |b|) with K giving at least 60 quotient bits, the remainder as sticky
			const bool negative = (a.n < I(0)) != (b.n < I(0));
			I na = a.n, nb = b.n;
			if (na < I(0)) na = -na;
			if (nb < I(0)) nb = -nb;
			const int K = 64 + static_cast<int>(bitlength(nb)) - static_cast<int>(bitlength(na)) + 2;
			na <<= K;
			const I q = na / nb, r = na % nb;
			const double v = odd_double(q, a.e - b.e - K, !r.iszero());
			return negative ? -v : v;
		}
		}
	}

	template<typename Mf>
	std::string tag_of() {
		return "microfloat<" + std::to_string(Mf::nbits) + ',' + std::to_string(Mf::es) + ',' + (Mf::hasInf ? "inf," : "") +
		       (Mf::hasNaN ? "nan," : "") + (Mf::isSaturating ? "sat>" : ">");
	}

	// the expected microfloat result of a op x, or x op a, for a finite microfloat value va and an
	// operand x given exactly as ex and approximately as vx (for the kinds only)
	template<typename Mf>
	Expected expected_of(char op, double va, const exact& ea, double vx, const exact& ex, bool operandFirst) {
		const bool special = (va == 0.0) || (vx == 0.0) || std::isinf(va) || std::isnan(va);
		if (special) {
			// zeros and non-finite microfloat values: the double operation is exact for them, except a
			// zero plus a wide integer, whose double is rounded: that is the integer, exactly
			if ((op == '+' || op == '-') && va == 0.0 && vx != 0.0) {
				exact e = ex;
				if (op == '-' && !operandFirst) e.n = -e.n;
				return encode_of<Mf>(odd_double(e.n, e.e, false));
			}
			return encode_of<Mf>(operandFirst ? apply(op, vx, va) : apply(op, va, vx));
		}
		return encode_of<Mf>(operandFirst ? reference_op(op, ex, ea) : reference_op(op, ea, ex));
	}

	template<typename Mf, typename Operand>
	void check_pair(int& fails, bool report, const Mf& a, double va, Operand x, const std::string& xtag) {
		const bool finiteA = !std::isnan(va) && !std::isinf(va);
		const exact ea = finiteA && va != 0.0 ? exact_of(va) : exact{ I(0), 0 };
		double vx;
		exact ex;
		if constexpr (std::is_floating_point_v<Operand>) { vx = static_cast<double>(x); ex = exact_of(static_cast<double>(x)); }
		else { vx = static_cast<double>(x); ex = exact_of(x); }
		for (char op : { '+', '-', '*', '/' }) {
			Mf r1{}, r2{};
			switch (op) {
			case '+': r1 = a + x; r2 = x + a; break;
			case '-': r1 = a - x; r2 = x - a; break;
			case '*': r1 = a * x; r2 = x * a; break;
			default:  r1 = a / x; r2 = x / a; break;
			}
			const Expected e1 = expected_of<Mf>(op, va, ea, vx, ex, false);
			const Expected e2 = expected_of<Mf>(op, va, ea, vx, ex, true);
			if (!matches(r1, e1) || !matches(r2, e2)) {
				if (report && fails < 10) std::cerr << "FAIL: " << tag_of<Mf>() << ' ' << float(a) << ' ' << op << ' ' << xtag << " = " << float(r1)
				                                    << ", " << xtag << ' ' << op << ' ' << float(a) << " = " << float(r2) << '\n';
				++fails;
			}
		}
	}

	// the comparisons of a microfloat value va with an operand, against the exact ordering
	template<typename Mf, typename Operand>
	void check_compare(int& fails, bool report, const Mf& a, double va, Operand x, int order, const std::string& xtag) {
		const bool un = (order == 2);
		const bool eq = !un && order == 0, lt = !un && order < 0, gt = !un && order == 1;
		const bool ok = ((a == x) == eq) && ((a != x) == !eq) && ((a < x) == lt) && ((a > x) == gt) && ((a <= x) == (lt || eq)) && ((a >= x) == (gt || eq))
		             && ((x == a) == eq) && ((x != a) == !eq) && ((x < a) == gt) && ((x > a) == lt) && ((x <= a) == (gt || eq)) && ((x >= a) == (lt || eq));
		if (!ok) {
			if (report && fails < 10) std::cerr << "FAIL: " << tag_of<Mf>() << " comparing " << float(a) << " with " << xtag << '\n';
			++fails;
		}
		(void)va;
	}

	// the exact ordering of a finite double and an integer: -1, 0, 1
	int order_of(double va, const exact& ex) {
		if (va == 0.0) return ex.n.iszero() ? 0 : (ex.n < I(0) ? 1 : -1);
		const exact ea = exact_of(va);
		const int e = std::min(ea.e, ex.e);
		I na = ea.n, nx = ex.n;
		na <<= (ea.e - e);
		nx <<= (ex.e - e);
		return na < nx ? -1 : (na == nx ? 0 : 1);
	}

	// every encoding with double operands near the format's ties and with wide integers
	template<typename Mf>
	int VerifyMixedExact(bool report) {
		int fails = 0;
		const unsigned encodings = 1u << Mf::nbits;
		// the format's ties: midpoints between neighbouring finite values
		std::vector<double> values, ties;
		for (unsigned code = 0; code < encodings / 2u; ++code) {
			const Decoded d = decode_of<Mf>(code);
			if (d.kind == Kind::number) values.push_back(d.value);
		}
		for (std::size_t k = 0; k + 1 < values.size(); ++k) ties.push_back(0.5 * (values[k] + values[k + 1]));
		const std::vector<long long> ints = { 0LL, 1LL, -1LL, 3LL, -7LL, 448LL, 449LL, 1000LL, (1LL << 24) + 1, (1LL << 53) + 1,
			(3LL << 59) - 1, 3LL << 59, (3LL << 59) + 1, -((3LL << 59) + 1), 1LL << 62, LLONG_MAX, LLONG_MIN };
		for (unsigned code = 0; code < encodings; ++code) {
			Mf a{};
			a.setbits(code);
			const Decoded d = decode_of<Mf>(code);
			const double va = (d.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : d.value;
			// doubles that put a + x, a * x and a / x on a tie, and just off it by less than float resolves
			std::vector<double> xs = { 1.0000000001, 0.0625 + std::ldexp(1.0, -40), -std::ldexp(1.0, -60), 1e30, -1e-30 };   // wider would not fit the reference
			if (d.kind == Kind::number) {
				for (std::size_t k = 0; k < ties.size(); k += (ties.size() > 24 ? ties.size() / 24 : 1)) {
					const double t = ties[k];
					for (double base : { t - va, (va != 0.0 ? t / va : t), (t != 0.0 ? va / t : t) }) {
						if (base == 0.0 || std::isinf(base)) continue;
						for (double x : { base, base * (1.0 + std::ldexp(1.0, -40)), base * (1.0 - std::ldexp(1.0, -40)), base + std::ldexp(std::fabs(base), -50) })
							xs.push_back(x);
					}
				}
			}
			for (double x : xs) {
				char buf[64];
				std::snprintf(buf, sizeof(buf), "%a", x);
				check_pair(fails, report, a, va, x, buf);
				const bool un = (d.kind == Kind::nan);
				check_compare(fails, report, a, va, x, un ? 2 : (va < x ? -1 : (va == x ? 0 : 1)), buf);
			}
			for (long long x : ints) {
				check_pair(fails, report, a, va, x, std::to_string(x) + "LL");
				const int order = (d.kind == Kind::nan) ? 2 : (d.kind == Kind::inf ? (va > 0 ? 1 : -1) : order_of(va, exact_of(x)));
				check_compare(fails, report, a, va, x, order, std::to_string(x) + "LL");
			}
			const unsigned long long big = 18446744073709551615ull;
			check_pair(fails, report, a, va, big, "ULLONG_MAX");
			const int order = (d.kind == Kind::nan) ? 2 : (d.kind == Kind::inf ? (va > 0 ? 1 : -1) : order_of(va, exact_of(big)));
			check_compare(fails, report, a, va, big, order, "ULLONG_MAX");
		}
		return fails;
	}

	// Mf(f) against the reference for every encoding's value, the midpoints, their neighbours, a
	// geometric sweep across the format's range and past it, and NaN of both signs
	template<typename Mf>
	int VerifyFromFloatDense(bool report) {
		int fails = 0;
		std::vector<float> probes = float_probes<Mf>();
		for (int e = -80; e <= 80; ++e) {
			for (int k = 0; k < 32; ++k) {
				const float f = std::ldexp(1.0f + static_cast<float>(k) / 32.0f, e);
				probes.push_back(f);
				probes.push_back(-f);
				probes.push_back(std::nextafter(f, 0.0f));
			}
		}
		probes.push_back(-std::numeric_limits<float>::quiet_NaN());
		for (float f : probes) {
			const Mf got(f);
			const Expected want = encode_of<Mf>(static_cast<double>(f));
			if (!matches(got, want)) {
				if (report && fails < 10) std::cerr << "FAIL: " << tag_of<Mf>() << '(' << f << ") = 0x" << std::hex << unsigned(got.bits())
				                                    << ", expected " << (want.isNaN ? (want.nanNegative ? "-NaN" : "+NaN") : "0x") << std::dec;
				if (report && fails < 10) { if (!want.isNaN) std::cerr << std::hex << want.code << std::dec; std::cerr << '\n'; }
				++fails;
			}
		}
		return fails;
	}

	// the issue's examples
	int VerifyIssueCases(bool report) {
		int fails = 0;
		auto check = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cerr << "FAIL: " << what << '\n'; } };
		check(microfloat<4, 3, false, true, false>(0.375f).bits() == 2u, "microfloat<4,3,nan>(0.375) ties to even: encoding 2 (0.5)");
		check(!(e4m3fn(1.0f) == 1.0000000001), "e4m3fn(1) == 1.0000000001 is false");
		check(float(e4m3fn(1.0f) + (0.0625 + std::ldexp(1.0, -40))) == 1.125f, "e4m3fn(1) + (0.0625 + 2^-40) = 1.125");
		check(float(e4m3fn(1.0f) + 0.0625) == 1.0f, "e4m3fn(1) + 0.0625 ties to even: 1");
		check(1.96875 + ulp_of<8, 1>(1.96875) == 2.0, "reference: the step past maxpos of microfloat<8,1,inf,nan> is 2.0");
		check(encode_of<microfloat<8, 1, true, true, false>>(1.9765625).code == 0x3Fu, "reference: 1.9765625 rounds to maxpos, not an overflow");
		// the kernel's sticky bits where no microfloat result can see them: 3 * 0xAAAAAAAAAAAAAAAB is
		// 2^65 + 1, which keeps its last bit only as the sticky bit, so it must not come back as 2^65
		using microfloat_detail::dyadic;
		check(microfloat_detail::mul_odd(dyadic{ false, 3u, 0 }, dyadic{ false, 0xAAAAAAAAAAAAAAABull, 0 }) > std::ldexp(1.0, 65), "mul_odd keeps the sticky bit");
		check(microfloat_detail::add_odd(dyadic{ false, 1u, 70 }, dyadic{ false, 1u, 0 }) > std::ldexp(1.0, 70), "add_odd jams a far smaller operand");
		return fails;
	}

}  // namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
// It is the responsibility of the regression test to organize the tests in a quartile progression.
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

	std::string test_suite  = "microfloat mixed operands, fbits == 0 ties and dense conversion (#2371)";
	std::string test_tag    = "mixed exact";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	using NaNOnly4     = microfloat<4, 3, false, true, false>;   // no fraction bits
	using InfOnly4     = microfloat<4, 3, true, false, false>;
	using Neither4     = microfloat<4, 3, false, false, true>;
	using E4M0         = microfloat<5, 4, false, false, false>;
	using E7M0         = microfloat<8, 7, false, false, true>;
	using AllSubnormal = microfloat<8, 1, true, true, false>;   // the only normal exponent is reserved

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyIssueCases(reportTestCases), "issue cases", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyIssueCases(reportTestCases), "issue cases", test_tag);
	// no fraction bits: every operand pair, and every conversion probe, ties included
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<NaNOnly4>('+', reportTestCases), "microfloat<4,3,nan> +", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<InfOnly4>('+', reportTestCases), "microfloat<4,3,inf> +", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<Neither4>('*', reportTestCases), "microfloat<4,3,sat> *", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<E4M0>('+', reportTestCases), "microfloat<5,4> +", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<E4M0>('/', reportTestCases), "microfloat<5,4> /", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<E7M0>('+', reportTestCases), "microfloat<8,7,sat> +", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<E7M0>('-', reportTestCases), "microfloat<8,7,sat> -", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<AllSubnormal>('+', reportTestCases), "microfloat<8,1,inf,nan> +", test_tag);
	// the dense conversion from float, every format
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<NaNOnly4>(reportTestCases), "from float <4,3,nan>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<InfOnly4>(reportTestCases), "from float <4,3,inf>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<Neither4>(reportTestCases), "from float <4,3,sat>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<E4M0>(reportTestCases), "from float <5,4>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<E7M0>(reportTestCases), "from float <8,7,sat>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<AllSubnormal>(reportTestCases), "from float <8,1,inf,nan>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e2m1>(reportTestCases), "from float e2m1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e2m3>(reportTestCases), "from float e2m3", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e3m2>(reportTestCases), "from float e3m2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e4m3>(reportTestCases), "from float e4m3", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e4m3fn>(reportTestCases), "from float e4m3fn", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e4m3_saturating>(reportTestCases), "from float e4m3_saturating", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e5m2>(reportTestCases), "from float e5m2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFromFloatDense<e5m2_saturating>(reportTestCases), "from float e5m2_saturating", test_tag);
	// double and integer operands against the exact reference
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<e4m3fn>(reportTestCases), "mixed e4m3fn", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<e5m2>(reportTestCases), "mixed e5m2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<e2m1>(reportTestCases), "mixed e2m1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<E7M0>(reportTestCases), "mixed microfloat<8,7,sat>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<NaNOnly4>(reportTestCases), "mixed microfloat<4,3,nan>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<e4m3_saturating>(reportTestCases), "mixed e4m3_saturating", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMixedExact<e3m2>(reportTestCases), "mixed e3m2", test_tag);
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
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
