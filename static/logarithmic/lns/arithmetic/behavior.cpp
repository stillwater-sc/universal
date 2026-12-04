// behavior.cpp: test suite runner for arithmetic behavior experiment
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/behavior/arithmetic.hpp>
#include <random>

namespace sw { namespace universal {

	// An independent model of lns * and / (#2150): the exponents ka, kb read from the encoding as
	// int64, their sum or difference, and the Behavior's range rule. Saturating: k >= kmax gives
	// maxpos, k <= kmin gives zero. Wrapping: k modulo 2^(nbits-1), and a k that lands on kmin, the
	// zero/NaN pattern, gives zero; Wrapping used to hand back that pattern (lns<8,2> (-2^-8) * 2^-8
	// was NaN).
	template<typename Lns>
	int64_t ModelExponent(const Lns& v) {
		constexpr unsigned ebits = Lns::nbits - 1u;
		uint64_t bits = 0;
		for (unsigned i = 0; i < ebits; ++i) if (v.at(i)) bits |= (uint64_t(1) << i);
		if (v.at(ebits - 1u) && ebits < 64u) bits |= (~uint64_t(0) << ebits);
		return static_cast<int64_t>(bits);
	}

	template<typename Lns>
	Lns ModelProduct(const Lns& a, const Lns& b, bool divide) {
		constexpr unsigned ebits = Lns::nbits - 1u;
		static_assert(ebits <= 62u, "the model sums two exponents in an int64");
		Lns r;
		if (a.isnan() || b.isnan()) { r.setnan(); return r; }
		if (divide && b.iszero()) { r.setnan(); return r; }
		if (a.iszero() || b.iszero()) { r.setzero(); return r; }
		const int64_t kmax = (int64_t(1) << (ebits - 1u)) - 1, kmin = -(int64_t(1) << (ebits - 1u));
		int64_t k = divide ? ModelExponent(a) - ModelExponent(b) : ModelExponent(a) + ModelExponent(b);
		const bool negative = a.sign() != b.sign();
		if constexpr (Lns::behavior == Behavior::Saturating) {
			if (k >= kmax) k = kmax;
			if (k <= kmin) { r.setzero(); return r; }
		}
		else {
			const int64_t m = int64_t(1) << ebits;
			k = ((k - kmin) % m + m) % m + kmin;   // into [kmin, kmax]
			if (k == kmin) { r.setzero(); return r; }
		}
		r.clear();
		for (unsigned i = 0; i < ebits; ++i) r.setbit(i, ((static_cast<uint64_t>(k) >> i) & 1u) != 0);
		r.setsign(negative);
		return r;
	}

	template<typename Lns>
	bool SameEncoding(const Lns& a, const Lns& b) {
		for (unsigned i = 0; i < Lns::nbits; ++i) if (a.at(i) != b.at(i)) return false;
		return true;
	}

	// every pair of an 8-bit layout: * and / against the model, and never the NaN pattern from finite operands
	template<typename Lns>
	int VerifyProductBehaviorExhaustive(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		constexpr uint64_t N = uint64_t(1) << Lns::nbits;
		for (uint64_t i = 0; i < N; ++i) {
			Lns a;
			a.setbits(i);
			for (uint64_t j = 0; j < N; ++j) {
				Lns b;
				b.setbits(j);
				for (bool divide : { false, true }) {
					const Lns c = divide ? a / b : a * b;
					const Lns m = ModelProduct(a, b, divide);
					const bool finite = !a.isnan() && !b.isnan() && !(divide && b.iszero());
					if (!SameEncoding(c, m) || (finite && c.isnan())) {
						++nrOfFailedTestCases;
						if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << to_binary(a) << (divide ? " / " : " * ") << to_binary(b) << " = " << to_binary(c) << " model " << to_binary(m) << '\n';
					}
				}
			}
		}
		return nrOfFailedTestCases;
	}

	// random pairs of wider layouts and limb types: the clamp and wrap logic past uint8 limbs and 10 bits
	template<typename Lns>
	int VerifyProductBehaviorRandom(bool reportTestCases, unsigned samples = 20000) {
		int nrOfFailedTestCases = 0;
		std::mt19937_64 rng(0x2150u + Lns::nbits);
		for (unsigned t = 0; t < samples; ++t) {
			Lns a, b;
			// bias toward the extremes: half the operands near the top or bottom of the exponent range
			a.setbits(rng());
			b.setbits(rng());
			if (t % 2 == 0) { a.setbit(Lns::nbits - 3u, !a.at(Lns::nbits - 2u)); b.setbit(Lns::nbits - 3u, !b.at(Lns::nbits - 2u)); }
			for (bool divide : { false, true }) {
				const Lns c = divide ? a / b : a * b;
				const Lns m = ModelProduct(a, b, divide);
				if (!SameEncoding(c, m)) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << type_tag(a) << ' ' << to_binary(a) << (divide ? " / " : " * ") << to_binary(b) << " = " << to_binary(c) << " model " << to_binary(m) << '\n';
				}
			}
		}
		return nrOfFailedTestCases;
	}

	// conversion under Wrapping never gives the NaN pattern for a finite value (lns<8,2,Wrapping>(-2^-16) was NaN)
	template<typename Lns>
	int VerifyWrappingConversion(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		for (int e = -400; e <= 400; ++e) {
			for (double f : { 1.0, 1.3, 1.7 }) {
				for (double s : { 1.0, -1.0 }) {
					const double v = s * std::ldexp(f, e);
					const Lns c(v);
					if (c.isnan()) {
						++nrOfFailedTestCases;
						if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << type_tag(c) << '(' << v << ") is NaN\n";
					}
				}
			}
		}
		const Lns c(-std::ldexp(1.0, -16));
		if (c.isnan()) ++nrOfFailedTestCases;
		return nrOfFailedTestCases;
	}


	template<size_t _nbits, size_t _rbits, typename bt, auto... xtra>
	class lns2 {
	public:
		static constexpr size_t   nbits = _nbits;
		static constexpr size_t   rbits = _rbits;
		typedef bt BlockType;
		static constexpr double   scaling = double(1ull << rbits);
		static constexpr size_t   bitsInByte = 8ull;
		static constexpr size_t   bitsInBlock = sizeof(bt) * bitsInByte;
		static constexpr size_t   nrBlocks = (1 + ((nbits - 1) / bitsInBlock));

		lns2() = default;

		lns2& operator=(int rhs) {
			_block[0] = static_cast<BlockType>(rhs);
			return *this;
		}

		explicit operator double() const noexcept {
			return double(_block[0]);
		}

		BlockType block(unsigned i) const noexcept {
			return _block[0];
		}
	protected:

	private:
		BlockType _block[nrBlocks];

		friend std::ostream& operator<< (std::ostream& ostr, const lns2& r) {
			return ostr << double(r);
		}

	};

	template<size_t nbits, size_t rbits, typename bt, auto... x>
	std::string to_binary(const lns2<nbits, rbits, bt, x...>& r) {
		std::stringstream s;
		s << to_binary(r.block(0));
		return s.str();
	}

} }  // namespace sw::universal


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

	std::string test_suite  = "lns arithmetic behavior validation";
	std::string test_tag    = "arithmetic behavior";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	{
		using Real = lns<8, 2, std::uint8_t, Behavior::Wrapping>;
		bool isTrivial = bool(std::is_trivial<Real>());
		static_assert(std::is_trivial<Real>(), "lns should be trivial but failed the assertion");
		std::cout << (isTrivial ? "lns is trivial" : "lns failed trivial: FAIL") << '\n';

		bool isTriviallyConstructible = bool(std::is_trivially_constructible<Real>());
		static_assert(std::is_trivially_constructible<Real>(), "lns should be trivially constructible but failed the assertion");
		std::cout << (isTriviallyConstructible ? "lns is trivial constructible" : "lns failed trivial constructible: FAIL") << '\n';

		bool isTriviallyCopyable = bool(std::is_trivially_copyable<Real>());
		static_assert(std::is_trivially_copyable<Real>(), "lns should be trivially copyable but failed the assertion");
		std::cout << (isTriviallyCopyable ? "lns is trivially copyable" : "lns failed trivially copyable: FAIL") << '\n';

		bool isTriviallyCopyAssignable = bool(std::is_trivially_copy_assignable<Real>());
		static_assert(std::is_trivially_copy_assignable<Real>(), "lns should be trivially copy-assignable but failed the assertion");
		std::cout << (isTriviallyCopyAssignable ? "lns is trivially copy-assignable" : "lns failed trivially copy-assignable: FAIL") << '\n';
	}

	std::cout << '\n';

	{
		using Real = lns<8, 2, std::uint8_t>; // Saturating by default (a smaller symbol results from not providing an explicit Saturating argument)
		bool isTrivial = bool(std::is_trivial<Real>());
		static_assert(std::is_trivial<Real>(), "lns should be trivial but failed the assertion");
		std::cout << (isTrivial ? "lns is trivial" : "lns failed trivial: FAIL") << '\n';

		bool isTriviallyConstructible = bool(std::is_trivially_constructible<Real>());
		static_assert(std::is_trivially_constructible<Real>(), "lns should be trivially constructible but failed the assertion");
		std::cout << (isTriviallyConstructible ? "lns is trivial constructible" : "lns failed trivial constructible: FAIL") << '\n';

		bool isTriviallyCopyable = bool(std::is_trivially_copyable<Real>());
		static_assert(std::is_trivially_copyable<Real>(), "lns should be trivially copyable but failed the assertion");
		std::cout << (isTriviallyCopyable ? "lns is trivially copyable" : "lns failed trivially copyable: FAIL") << '\n';

		bool isTriviallyCopyAssignable = bool(std::is_trivially_copy_assignable<Real>());
		static_assert(std::is_trivially_copy_assignable<Real>(), "lns should be trivially copy-assignable but failed the assertion");
		std::cout << (isTriviallyCopyAssignable ? "lns is trivially copy-assignable" : "lns failed trivially copy-assignable: FAIL") << '\n';
	}

	std::cout << '\n';

	{
		using WrappingLns = lns<8, 4, std::uint8_t, Behavior::Wrapping>;
		using SaturatingLns = lns<8, 4, std::uint8_t>;

		{
			WrappingLns a{}, b{}, c{};
			std::cout << dynamic_range(a) << '\n';
			a = 4;
			b = 4;
			c = a * b;
			ReportBinaryOperation(a, "*", b, c);

		}
		std::cout << '\n';
		{
			SaturatingLns a{}, b{}, c{};
			std::cout << dynamic_range(a) << '\n';
			a = 4;
			b = 4;
			c = a * b;
			ReportBinaryOperation(a, "*", b, c);

		}
	}

	std::cout << '\n';

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	{
		using W8 = lns<8, 2, std::uint8_t, Behavior::Wrapping>;
		using S8 = lns<8, 2, std::uint8_t, Behavior::Saturating>;
		using W8_0 = lns<8, 0, std::uint8_t, Behavior::Wrapping>;
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorExhaustive<W8>(reportTestCases), type_tag(W8()), "* / exhaustive");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorExhaustive<S8>(reportTestCases), type_tag(S8()), "* / exhaustive");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorExhaustive<W8_0>(reportTestCases), type_tag(W8_0()), "* / exhaustive");
		nrOfFailedTestCases += ReportTestResult(VerifyWrappingConversion<W8>(reportTestCases), type_tag(W8()), "conversion");
		nrOfFailedTestCases += ReportTestResult(VerifyWrappingConversion< lns<16, 8, std::uint16_t, Behavior::Wrapping> >(reportTestCases), "lns<16,8,Wrapping>", "conversion");
		// past uint8 limbs and 10 bits
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<17, 5, std::uint8_t> >(reportTestCases), "lns<17,5,uint8_t>", "* / random");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<24, 10, std::uint16_t, Behavior::Wrapping> >(reportTestCases), "lns<24,10,uint16_t,Wrapping>", "* / random");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<33, 16, std::uint32_t> >(reportTestCases), "lns<33,16,uint32_t>", "* / random");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<48, 20, std::uint32_t, Behavior::Wrapping> >(reportTestCases), "lns<48,20,uint32_t,Wrapping>", "* / random");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<63, 30, std::uint64_t> >(reportTestCases), "lns<63,30,uint64_t>", "* / random");
		nrOfFailedTestCases += ReportTestResult(VerifyProductBehaviorRandom< lns<63, 30, std::uint16_t, Behavior::Wrapping> >(reportTestCases), "lns<63,30,uint16_t,Wrapping>", "* / random");
	}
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
