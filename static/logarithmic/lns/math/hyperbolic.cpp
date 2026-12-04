// hyperbolic.cpp: test suite runner for hyperbolic functions (sinh/cosh/tanh/atanh/acosh/asinh) using logarithmic floats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// use default library configuration
#include <universal/number/lns/lns.hpp>
#include <universal/verification/lns_test_suite_mathlib.hpp>

// generate specific test case that you can trace with the trace conditions in lns.hpp
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseSinh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, asinh;
	a = v;
	ref = std::sinh(v);
	aref = ref;
	asinh = sw::universal::sinh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> sinh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> sinh( " << a << ") = " << sw::universal::to_binary(asinh) << " (reference: " << sw::universal::to_binary(aref) << ")   " ;
	std::cout << (aref == asinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseCosh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, acosh;
	a = v;
	ref = std::cosh(v);
	aref = ref;
	acosh = sw::universal::cosh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> cosh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> cosh( " << a << ") = " << sw::universal::to_binary(acosh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";
	std::cout << (aref == acosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseTanh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, atanh;
	a = v;
	ref = std::tanh(v);
	aref = ref;
	atanh = sw::universal::tanh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> tanh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> tanh( " << a << ") = " << sw::universal::to_binary(atanh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == atanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseAsinh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, aasinh;
	a = v;
	ref = std::asinh(v);
	aref = ref;
	aasinh = sw::universal::asinh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> asinh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> asinh( " << a << ") = " << sw::universal::to_binary(aasinh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aasinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aasinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseAcosh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, aacosh;
	a = v;
	ref = std::acosh(v);
	aref = ref;
	aacosh = sw::universal::acosh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> acosh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> acosh( " << a << ") = " << sw::universal::to_binary(aacosh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aacosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aacosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCaseAtanh(Ty v) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> a, aref, aatanh;
	a = v;
	ref = std::atanh(v);
	aref = ref;
	aatanh = sw::universal::atanh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> atanh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> atanh( " << a << ") = " << sw::universal::to_binary(aatanh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aatanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aatanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}


// the hyperbolic functions past double's range evaluate in efloat (#2150, USER decision: libm when the
// layout fits a double, efloat Ziv past it): within one encoding of libm where libm can be trusted
template<typename Lns>
int VerifyHyperbolicPastDouble(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto near = [](const Lns& got, double ref) {
		const Lns r(ref);
		Lns up(r), dn(r);
		++up;
		--dn;
		return got == r || got == up || got == dn || (got.isnan() && r.isnan());
	};
	for (double v : { -4.0, -0.75, -1.0e-3, 0.1, 0.5, 1.5, 3.0, 9.0 }) {
		const Lns x(v);
		const double d = double(x);
		bool ok = near(sinh(x), std::sinh(d)) && near(cosh(x), std::cosh(d)) && near(tanh(x), std::tanh(d)) && near(asinh(x), std::asinh(d));
		if (d > 1.0) ok = ok && near(acosh(x), std::acosh(d));
		if (d > -1.0 && d < 1.0) ok = ok && near(atanh(x), std::atanh(d));
		if (!ok) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " hyperbolic at " << d << '\n';
		}
	}
	// past double's range: cosh(x) = e^x / 2 for x near 2000 is about 2^2884, inf in double
	const Lns x2000(2000.0);
	const Lns c = cosh(x2000);
	const double expected = double(x2000) * 1.4426950408889634 - 1.0;   // log2(e^x / 2)
	if (c.isnan() || c == Lns(SpecificValue::maxpos) || std::fabs(double(log2(c)) - expected) > 0.005 * expected) {   // log2(c) itself is an lns<32,8>: 0.3% steps
		++nrOfFailedTestCases;
		if (reportTestCases) std::cerr << "FAIL " << type_tag(c) << " cosh(2000)\n";
	}
	return nrOfFailedTestCases;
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

#if MANUAL_TESTING
const double pi = 3.14159265358979323846;   // the hand-traced cases only
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "lns<> mathlib hyperbolic function validation";
	std::string test_tag    = "hyperbolic";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
	GenerateTestCaseSinh<16, 1, uint16_t, double>(pi / 4.0);
	GenerateTestCaseCosh<16, 1, uint16_t, double>(pi / 4.0);
	GenerateTestCaseTanh<16, 1, uint16_t, double>(pi / 4.0);
	GenerateTestCaseAsinh<16, 1, uint16_t, double>(pi / 2.0);
	GenerateTestCaseAcosh<16, 1, uint16_t, double>(pi / 2.0);
	GenerateTestCaseAtanh<16, 1, uint16_t, double>(pi / 4.0);

	std::cout << '\n';

	// manual exhaustive test
	nrOfFailedTestCases += ReportTestResult(VerifySinh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "sinh");
	nrOfFailedTestCases += ReportTestResult(VerifyCosh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "cosh");
	nrOfFailedTestCases += ReportTestResult(VerifyTanh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "tanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAtanh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "atanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAcosh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "acosh");
	nrOfFailedTestCases += ReportTestResult(VerifyAsinh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "asinh");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	// exhaustive against libm: lns<8,2> fits a double
	nrOfFailedTestCases += ReportTestResult(VerifySinh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "sinh");
	nrOfFailedTestCases += ReportTestResult(VerifyCosh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "cosh");
	nrOfFailedTestCases += ReportTestResult(VerifyTanh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "tanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAtanh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "atanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAcosh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "acosh");
	nrOfFailedTestCases += ReportTestResult(VerifyAsinh< lns<8, 2, uint8_t> >(reportTestCases), "lns<8,2>", "asinh");
	// past double's range: efloat
	nrOfFailedTestCases += ReportTestResult(VerifyHyperbolicPastDouble< lns<32, 8, uint32_t> >(reportTestCases), "lns<32,8>", "hyperbolic past double");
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
