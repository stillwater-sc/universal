// arithmetic.cpp: + - * / of the bounded posit, correctly rounded
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The reference is the exact result rounded once into the bposit.  It is formed as
// B(double(a) op double(b)): the conversion is verified separately against an independent
// decoder (conversion.cpp), and the double step does not disturb the rounding.  A sum or
// product of these significands is exact in a double, and where a quotient is not, the
// double rounding is innocuous because 53 >= 2 s + 2 for an s-bit significand (Figueroa)
// -- s = fbits + 1 <= 25 for every configuration checked against this reference.
// bposit<64,6,5> has 57-bit significands, so it is checked by exact identities and, where the
// compiler has __int128, against an exact 128-bit reference.
#include <universal/utility/directives.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

enum class Op { add, sub, mul, div };

template<typename B>
bool check(Op op, const B& a, const B& b, bool report, int& fails) {
	B got, want;
	switch (op) {
	case Op::add: got = a + b; want = (a.isnar() || b.isnar()) ? B(sw::universal::SpecificValue::nar) : B(double(a) + double(b)); break;
	case Op::sub: got = a - b; want = (a.isnar() || b.isnar()) ? B(sw::universal::SpecificValue::nar) : B(double(a) - double(b)); break;
	case Op::mul: got = a * b; want = (a.isnar() || b.isnar()) ? B(sw::universal::SpecificValue::nar) : B(double(a) * double(b)); break;
	case Op::div: got = a / b; want = (a.isnar() || b.isnar() || b.iszero()) ? B(sw::universal::SpecificValue::nar) : B(double(a) / double(b)); break;
	}
	if (got == want) return true;
	++fails;
	if (report && fails < 10) {
		static const char* name[] = { "+", "-", "*", "/" };
		std::cerr << "FAIL " << sw::universal::type_tag(a) << ' ' << double(a) << ' ' << name[int(op)] << ' ' << double(b)
		          << " = " << double(got) << " (" << sw::universal::to_binary(got) << "), want " << double(want) << '\n';
	}
	return false;
}

// every pair of encodings, every operator
template<unsigned nbits, unsigned rs, unsigned es, typename bt = std::uint16_t>
int VerifyExhaustive(bool report) {
	using B = sw::universal::bposit<nbits, rs, es, bt>;
	static_assert(B::fbits + 1 <= 25, "the double reference needs 53 >= 2 s + 2");
	int fails = 0;
	const unsigned N = 1u << nbits;
	for (unsigned i = 0; i < N; ++i) {
		B a; a.setbits(i);
		for (unsigned j = 0; j < N; ++j) {
			B b; b.setbits(j);
			for (Op op : { Op::add, Op::sub, Op::mul, Op::div }) check(op, a, b, report, fails);
		}
	}
	return fails;
}

// random pairs, including operands near the extremes
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
int VerifySampled(unsigned count, bool report) {
	using B = sw::universal::bposit<nbits, rs, es, bt>;
	static_assert(B::fbits + 1 <= 25, "the double reference needs 53 >= 2 s + 2");
	int fails = 0;
	std::uint64_t state = 0x2545F4914F6CDD1Dull;
	auto next = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; B v; v.setbits(state >> (64 - nbits)); return v; };
	for (unsigned k = 0; k < count; ++k) {
		const B a = next(), b = next();
		for (Op op : { Op::add, Op::sub, Op::mul, Op::div }) check(op, a, b, report, fails);
	}
	return fails;
}

// An exact reference for 64-bit b-posits, independent of blocktriple (#2336): the operands' integer
// significands combined in 128 bits, then rounded once by the encoder, which api.cpp checks against
// the reference encodings. A significand has at most 62 bits, so a product or an aligned sum fits;
// an addend more than 64 bits below the other is replaced by a sticky 1, far below the rounding.
// The 128-bit integer is two 64-bit limbs, so every compiler runs it: MSVC has no __int128, and
// checked the 64-bit operators only by identities (#2360).
struct u128 {
	std::uint64_t hi, lo;
};
constexpr bool is_zero(const u128& a) { return a.hi == 0u && a.lo == 0u; }
constexpr bool bit(const u128& a, int i) { return ((i >= 64 ? (a.hi >> (i - 64)) : (a.lo >> i)) & 1u) != 0u; }
constexpr bool less(const u128& a, const u128& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
constexpr u128 add(const u128& a, const u128& b) { const std::uint64_t lo = a.lo + b.lo; return { a.hi + b.hi + (lo < a.lo ? 1u : 0u), lo }; }
constexpr u128 sub(const u128& a, const u128& b) { return { a.hi - b.hi - (a.lo < b.lo ? 1u : 0u), a.lo - b.lo }; }   // a >= b
constexpr u128 shl(const u128& a, int n) {   // 0 <= n < 128
	if (n == 0) return a;
	if (n >= 64) return { a.lo << (n - 64), 0u };
	return { (a.hi << n) | (a.lo >> (64 - n)), a.lo << n };
}
constexpr u128 shr(const u128& a, int n) {   // 0 <= n < 128
	if (n == 0) return a;
	if (n >= 64) return { 0u, a.hi >> (n - 64) };
	return { a.hi >> n, (a.lo >> n) | (a.hi << (64 - n)) };
}
constexpr u128 low_bits(const u128& a, int n) {   // a mod 2^n, 0 < n < 128
	if (n >= 64) return { a.hi & ((n == 64) ? 0u : ((std::uint64_t(1) << (n - 64)) - 1u)), a.lo };
	return { 0u, a.lo & ((std::uint64_t(1) << n) - 1u) };
}
constexpr u128 mul(std::uint64_t a, std::uint64_t b) {   // by 32-bit halves
	const std::uint64_t a0 = a & 0xFFFFFFFFu, a1 = a >> 32, b0 = b & 0xFFFFFFFFu, b1 = b >> 32;
	const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
	const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
	return { p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32), (mid << 32) | (p00 & 0xFFFFFFFFu) };
}
// n / d and whether a remainder is left, by restoring division, one quotient bit at a time
inline u128 divide(const u128& n, std::uint64_t d, bool& remainder) {
	u128 q{ 0u, 0u }, r{ 0u, 0u };
	const u128 dd{ 0u, d };
	for (int i = 127; i >= 0; --i) {
		r = shl(r, 1);
		if (bit(n, i)) r.lo |= 1u;
		q = shl(q, 1);
		if (!less(r, dd)) { r = sub(r, dd); q.lo |= 1u; }
	}
	remainder = !is_zero(r);
	return q;
}

template<typename B>
B round128(bool neg, u128 M, int E, bool sticky) {   // (-1)^neg (M + sticky) 2^E, M > 0
	int msb = 127;
	while (!bit(M, msb)) --msb;
	std::uint64_t frac;
	unsigned q;
	if (msb <= 63) { frac = M.lo & ((msb == 0) ? 0ull : ((std::uint64_t(1) << msb) - 1u)); q = static_cast<unsigned>(msb); }
	else {
		const int drop = msb - 63;
		frac = shr(M, drop).lo & ((std::uint64_t(1) << 63) - 1u);
		q = 63u;
		sticky = sticky || !is_zero(low_bits(M, drop));
	}
	B r;
	r.setbits(B::encode(neg, msb + E, frac, q, sticky));
	return r;
}

template<typename B>
B reference128(Op op, const B& a, const B& b) {
	using sw::universal::SpecificValue;
	if (a.isnar() || b.isnar() || (op == Op::div && b.iszero())) return B(SpecificValue::nar);
	const B bb = (op == Op::sub) ? -b : b;
	if (op == Op::mul && (a.iszero() || bb.iszero())) return B(0);
	if (op == Op::div && a.iszero()) return B(0);
	if (op == Op::add || op == Op::sub) {
		if (a.iszero()) return bb;
		if (bb.iszero()) return a;
	}
	const auto da = a.decode_fields(), db = bb.decode_fields();
	const std::uint64_t sa = (std::uint64_t(1) << da.nf) | da.frac, sb = (std::uint64_t(1) << db.nf) | db.frac;
	const int ea = da.scale - static_cast<int>(da.nf), eb = db.scale - static_cast<int>(db.nf);
	switch (op) {
	case Op::mul: return round128<B>(da.negative != db.negative, mul(sa, sb), ea + eb, false);
	case Op::div: {
		bool r = false;
		const u128 q = divide(u128{ sa, 0u }, sb, r);   // (sa << 64) / sb
		return round128<B>(da.negative != db.negative, q, ea - eb - 64, r);
	}
	default: {
		// align at the lower exponent, or keep the smaller as a sticky 1 64 bits below the larger
		const bool aFirst = (da.scale > db.scale) || (da.scale == db.scale && sa >= sb);
		const auto& hi = aFirst ? da : db; const auto& lo = aFirst ? db : da;
		const std::uint64_t shi = aFirst ? sa : sb, slo = aFirst ? sb : sa;
		const int ehi = aFirst ? ea : eb, elo = aFirst ? eb : ea;
		u128 H, L;
		int E;
		if (ehi - elo <= 64) { E = elo; H = shl(u128{ 0u, shi }, ehi - elo); L = u128{ 0u, slo }; }
		else { E = ehi - 64; H = u128{ shi, 0u }; L = u128{ 0u, 1u }; }
		// the magnitudes in sign-magnitude form: |H| >= |L| as aFirst ordered them
		if (hi.negative == lo.negative) return round128<B>(hi.negative, add(H, L), E, false);
		if (!less(L, H) && !less(H, L)) return B(0);
		return less(H, L) ? round128<B>(lo.negative, sub(L, H), E, false) : round128<B>(hi.negative, sub(H, L), E, false);
	}
	}
}

// random pairs, every operator, against reference128: encodings from the whole range, and operands
// of close magnitude for the cancellations
template<typename B>
int Verify128(unsigned count, bool report) {
	int fails = 0;
	std::uint64_t state = 0x9E3779B97F4A7C15ull;
	auto next = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return state; };
	for (unsigned k = 0; k < count; ++k) {
		B a; a.setbits(next() >> (64 - B::nbits));
		B b;
		if (k % 4 == 0) b.setbits(a.raw() + (next() % 9) - 4);    // within a few encodings of a
		else b.setbits(next() >> (64 - B::nbits));
		for (Op op : { Op::add, Op::sub, Op::mul, Op::div }) {
			B got(0);
			switch (op) {
			case Op::add: got = a + b; break;
			case Op::sub: got = a - b; break;
			case Op::mul: got = a * b; break;
			case Op::div: got = a / b; break;
			}
			const B want = reference128(op, a, b);
			if (got.raw() != want.raw()) {
				++fails;
				if (report && fails < 10) std::cerr << "FAIL " << sw::universal::type_tag(a) << ' ' << a.raw() << " op" << int(op) << ' ' << b.raw()
				                                    << " = " << got.raw() << ", want " << want.raw() << '\n';
			}
		}
	}
	return fails;
}

// bposit<64,6,5>: identities that need no reference
int VerifyIdentities64(bool report) {
	using B = sw::universal::bposit64;
	int fails = 0;
	const B one(1), zero(0), mone(-1);
	std::uint64_t state = 0xD1B54A32D192ED03ull;
	for (int k = 0; k < 100000; ++k) {
		state = state * 6364136223846793005ull + 1442695040888963407ull;
		B a; a.setbits(state);
		state = state * 6364136223846793005ull + 1442695040888963407ull;
		B b; b.setbits(state);
		if (a.isnar() || b.isnar()) continue;
		const bool ok = (a * one == a) && (a + zero == a) && (a / one == a) && ((a - a).iszero()) && (a * mone == -a)
		             && (a + b == b + a) && (a * b == b * a) && (a - b == -(b - a));
		if (!ok) { ++fails; if (report && fails < 10) std::cerr << "FAIL bposit64 identity at " << a.raw() << ", " << b.raw() << '\n'; }
	}
	// exact results stay exact: 2^-100 * 2^50 and a few integer products
	if (B::pow2(-100) * B::pow2(50) != B::pow2(-50)) { ++fails; if (report) std::cerr << "FAIL bposit64 power-of-two product\n"; }
	if (double(B(123456789) * B(1000)) != 123456789000.0) { ++fails; if (report) std::cerr << "FAIL bposit64 integer product\n"; }
	return fails;
}

}  // anonymous namespace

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
	std::string test_suite  = "bposit arithmetic";
	std::string test_tag    = "arithmetic";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<8, 4, 0>(true), "bposit<8,4,0>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<8, 4, 0>(reportTestCases), "bposit<8,4,0>", "exhaustive + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<8, 3, 1>(reportTestCases), "bposit<8,3,1>", "exhaustive + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifyIdentities64(reportTestCases), "bposit<64,6,5>", "identities");
	// the library's default limbs, uint8_t, and a reference-checked case past 8 bits (#2336)
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<8, 4, 0, std::uint8_t>(reportTestCases), "bposit<8,4,0,uint8_t>", "exhaustive + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<16, 6, 5, std::uint8_t>(20000, reportTestCases), "bposit<16,6,5,uint8_t>", "sampled + - * /");
	nrOfFailedTestCases += ReportTestResult(Verify128<sw::universal::bposit<64, 6, 5, std::uint64_t>>(20000, reportTestCases), "bposit<64,6,5>", "against a 128-bit reference");
	nrOfFailedTestCases += ReportTestResult(Verify128<sw::universal::bposit<64, 6, 5, std::uint8_t>>(5000, reportTestCases), "bposit<64,6,5,uint8_t>", "against a 128-bit reference");
	nrOfFailedTestCases += ReportTestResult(Verify128<sw::universal::bposit<64, 2, 0, std::uint32_t>>(5000, reportTestCases), "bposit<64,2,0>", "against a 128-bit reference");
	nrOfFailedTestCases += ReportTestResult(Verify128<sw::universal::bposit<32, 6, 5, std::uint32_t>>(20000, reportTestCases), "bposit<32,6,5>", "against a 128-bit reference");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<8, 2, 2>(reportTestCases), "bposit<8,2,2>", "exhaustive + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<16, 6, 5, std::uint16_t>(100000, reportTestCases), "bposit<16,6,5>", "sampled + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<16, 4, 2, std::uint16_t>(100000, reportTestCases), "bposit<16,4,2>", "sampled + - * /");
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyExhaustive<10, 3, 2>(reportTestCases), "bposit<10,3,2>", "exhaustive + - * /");
	nrOfFailedTestCases += ReportTestResult(VerifySampled<32, 6, 5, std::uint32_t>(100000, reportTestCases), "bposit<32,6,5>", "sampled + - * /");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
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
