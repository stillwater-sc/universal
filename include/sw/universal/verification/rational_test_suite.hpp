#pragma once
// rational_test_suite.hpp: verification suite for the rational number systems
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>  // std::cerr, for the failure reports this file writes itself
#include <limits>
#include <numeric>   // std::gcd, to skip the encodings that are not normalized
#include <random>
#include <type_traits>
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/verification/test_reporters.hpp>

// the rational number class, and its is_rational trait, are configured by the test that includes this

namespace sw { namespace universal {

	// A rational holds its numerator and denominator in a blockbinary (base2) or in a blockdigit
	// (base8, base10, base16). Component is the digit specializations' name for that field, and
	// their nbits is a compatibility alias for ndigits, so the two families enumerate different
	// spaces: 2^nbits bit patterns against radix^ndigits digit encodings (#1526).
	template<typename RationalType, typename = void>
	struct rational_has_digit_component : std::false_type {};
	template<typename RationalType>
	struct rational_has_digit_component<RationalType, std::void_t<typename RationalType::Component>> : std::true_type {};

	// the largest encoding count these sweeps will walk: 4096 per component is about 16.7M pairs
	constexpr unsigned long long exhaustive_encoding_limit = 4096ull;

	// radix^ndigits: how many encodings a digit component holds, sign apart. A configuration past
	// the limit answers one over it rather than the product, which would wrap -- 16^16 is 2^64, and
	// a span of 0 would satisfy the caller's static_assert and then sweep nothing.
	template<unsigned ndigits, unsigned radix>
	constexpr unsigned long long encoding_span() noexcept {
		unsigned long long span = 1ull;
		for (unsigned i = 0; i < ndigits; ++i) {
			if (span > exhaustive_encoding_limit / radix) return exhaustive_encoding_limit + 1ull;
			span *= radix;
		}
		return span;
	}

	// every normalized value of a base2 rational, round tripped through a double: a positive
	// denominator and no common factor, both fields in range. The other encodings do not round-trip
	// by construction -- 6/8 comes back as the 3/4 it equals, and a value needing a field of
	// 2^(nbits-1), like 1/128 in a rational<8>, has no normalized form -- so they are skipped rather
	// than counted as conversion failures (#1523).
	template<typename RationalType>
	int VerifyBinaryRationalAssignment(bool reportTestCases) {
		constexpr unsigned nbits = RationalType::nbits;
		static_assert(nbits <= 20, "rational state space is too large to exhaustively test with ValidateAssignment<rational>");

		constexpr unsigned NR_ENCODINGS = (1ull << nbits);
		constexpr int      half         = (1 << (nbits - 1));
		auto signedValue = [](unsigned bits) { return (bits & (half)) ? static_cast<int>(bits) - 2 * half : static_cast<int>(bits); };
		int nrOfFailedTestCases = 0;

		RationalType a{}, b{};
		for (unsigned numerator = 0; numerator < NR_ENCODINGS; ++numerator) {
			for (unsigned denominator = 0; denominator < NR_ENCODINGS; ++denominator) {
				const int nv = signedValue(numerator), dv = signedValue(denominator);
				if (dv <= 0) continue;                                    // not normalized, or a NaN encoding
				if (std::gcd(nv < 0 ? -nv : nv, dv) != 1) continue;       // not in lowest terms
				a.set(numerator, denominator);
				double da = double(a);
				b = da;
				if (a != b) {
					if (a.isnan() && b.isnan()) continue;
					++nrOfFailedTestCases;
					if (reportTestCases) ReportAssignmentError("FAIL", "=", da, b, a);
				}
				if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
			}
		}

		return nrOfFailedTestCases;
	}

	// every normalized encoding of a base8, base10 or base16 rational, round tripped through a
	// double. The component space is radix^ndigits digit vectors plus a sign, not 2^ndigits values
	// passed through set(), so this walks the raw encodings: it writes the digits with setdigit()
	// and hands the pair to the constructor that does not normalize. Skipped, as above, are the
	// encodings that cannot round-trip by construction: a zero denominator is the NaN encoding, a
	// pair with a common factor comes back in lowest terms, and negative zero comes back positive.
	template<typename RationalType>
	int VerifyDigitRationalAssignment(bool reportTestCases) {
		using Component = typename RationalType::Component;
		using Digit     = typename Component::Digit;
		constexpr unsigned ndigits = Component::ndigits;
		constexpr unsigned radix   = Component::radix;

		constexpr unsigned long long SPAN = encoding_span<ndigits, radix>();
		static_assert(SPAN <= exhaustive_encoding_limit, "rational state space is too large to exhaustively test with ValidateAssignment<rational>");

		auto encode = [](unsigned long long magnitude, bool negative) {
			Component c;
			c.clear();
			for (unsigned i = 0; i < ndigits; ++i) {
				c.setdigit(i, static_cast<Digit>(magnitude % radix));
				magnitude /= radix;
			}
			c.setsign(negative);
			return c;
		};

		int nrOfFailedTestCases = 0;

		RationalType b{};
		for (unsigned long long denominator = 1; denominator < SPAN; ++denominator) {
			const Component d = encode(denominator, false);
			for (unsigned long long magnitude = 0; magnitude < SPAN; ++magnitude) {
				if (std::gcd(magnitude, denominator) != 1ull) continue;   // not in lowest terms
				for (unsigned sign = 0; sign < 2u; ++sign) {
					if (sign == 1u && magnitude == 0ull) continue;        // negative zero
					const RationalType a(encode(magnitude, sign == 1u), d);
					double da = double(a);
					b = da;
					if (a != b) {
						if (a.isnan() && b.isnan()) continue;
						++nrOfFailedTestCases;
						if (reportTestCases) ReportAssignmentError("FAIL", "=", da, b, a);
					}
					if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
				}
			}
		}

		return nrOfFailedTestCases;
	}

	// what the sign selectors, unary minus and abs() say about a value has to match the value. The
	// sign is not the numerator's alone: normalize() keeps a negative denominator when moving its
	// sign would take a field out of range, and negating -2^(nbits-1) overflows, so the numerator
	// keeps its magnitude and the denominator takes the sign instead (#1525).
	template<typename RationalType>
	int VerifyRationalSignAgreement(const RationalType& a, double value, bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		auto report = [&](const char* what, double observed, double expected) {
			++nrOfFailedTestCases;
			if (reportTestCases)
				std::cerr << "FAIL: " << what << " of " << value << " = " << observed
				          << " expected " << expected << '\n';
		};

		const double magnitude = (value < 0.0 ? -value : value);
		if (a.isneg() != (value < 0.0)) report("isneg", a.isneg() ? 1.0 : 0.0, (value < 0.0) ? 1.0 : 0.0);
		if (a.sign() != (value < 0.0))  report("sign",  a.sign()  ? 1.0 : 0.0, (value < 0.0) ? 1.0 : 0.0);
		const RationalType negated = -a;
		if (double(negated) != -value) report("negation", double(negated), -value);
		const RationalType absolute = abs(a);
		if (double(absolute) != magnitude) report("abs", double(absolute), magnitude);

		return nrOfFailedTestCases;
	}

	// set(n, d) must preserve the value it was handed: reducing by the gcd cannot change n / d, and
	// neither can moving the sign to the numerator. Every encoding with a non-zero denominator
	// qualifies, the signed minimum -2^(nbits-1) included.
	//
	// The assignment sweep cannot see this. It compares what set() produced against the round trip
	// of that value's own double, so when the reduction mangles the pair both sides carry the same
	// wrong value and the case passes: set(-8, 7) in a rational<4> answered -1/1, and -1/1 round
	// trips perfectly (#1525).
	template<typename RationalType>
	int VerifyBinaryRationalNormalization(bool reportTestCases) {
		constexpr unsigned nbits = RationalType::nbits;
		static_assert(nbits <= 20, "rational state space is too large to exhaustively test with ValidateNormalization<rational>");

		constexpr unsigned NR_ENCODINGS = (1ull << nbits);
		constexpr int      half         = (1 << (nbits - 1));
		auto signedValue = [](unsigned bits) { return (bits & (half)) ? static_cast<int>(bits) - 2 * half : static_cast<int>(bits); };
		int nrOfFailedTestCases = 0;

		RationalType a{};
		for (unsigned numerator = 0; numerator < NR_ENCODINGS; ++numerator) {
			for (unsigned denominator = 0; denominator < NR_ENCODINGS; ++denominator) {
				const int nv = signedValue(numerator), dv = signedValue(denominator);
				if (dv == 0) continue;                                    // the NaN encoding
				a.set(nv, dv);
				const double expected = static_cast<double>(nv) / static_cast<double>(dv);
				const double observed = double(a);
				if (observed != expected) {
					++nrOfFailedTestCases;
					if (reportTestCases)
						std::cerr << "FAIL: set(" << nv << ", " << dv << ") = " << observed
						          << " expected " << expected << '\n';
					if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
				}
				nrOfFailedTestCases += VerifyRationalSignAgreement(a, observed, reportTestCases);
				if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
			}
		}

		return nrOfFailedTestCases;
	}

	// the signed minimum -2^(nbits-1) is a usable numerator: the arithmetic that lands on it, the
	// reduction that starts from it, and the value that needs it all have to come out exact. Every
	// operator routes through normalize(), which used to take |n| in the field's own width (#1525).
	template<typename RationalType>
	int VerifyBinaryRationalSignedMinimum(bool reportTestCases) {
		constexpr unsigned  nbits        = RationalType::nbits;
		constexpr long long signedMin    = -(1ll << (nbits - 1));
		constexpr long long maxMagnitude = -(signedMin + 1);   // 2^(nbits-1) - 1
		int nrOfFailedTestCases = 0;

		auto check = [&](const RationalType& r, double expected, const char* what) {
			if (double(r) != expected) {
				++nrOfFailedTestCases;
				if (reportTestCases)
					std::cerr << "FAIL: " << what << " = " << double(r) << " expected " << expected << '\n';
			}
		};

		RationalType a{}, b{}, c{};
		a.set(signedMin + 1, 1);                               // -(2^(nbits-1) - 1) + -1
		b.set(-1, 1);
		c = a;
		c += b;
		check(c, double(signedMin), "arithmetic onto the signed minimum");

		a.set(signedMin, 2);                                   // reduce, starting from the minimum
		check(a, double(signedMin) / 2.0, "the signed minimum over 2");

		a.set(signedMin, maxMagnitude);                        // the pair that needs the minimum
		check(a, double(signedMin) / double(maxMagnitude), "the signed minimum over the maximum");

		b = double(signedMin) / double(maxMagnitude);          // and converting that value back
		check(b, double(signedMin) / double(maxMagnitude), "conversion onto the signed minimum");

		return nrOfFailedTestCases;
	}

	// the same value-preservation check for a digit-based rational. Its components are
	// sign-magnitude, so there is no signed minimum to negate and every magnitude the field holds is
	// usable; what is checked is that the reduction leaves the value alone.
	template<typename RationalType>
	int VerifyDigitRationalNormalization(bool reportTestCases) {
		using Component = typename RationalType::Component;
		constexpr unsigned ndigits = Component::ndigits;
		constexpr unsigned radix   = Component::radix;

		constexpr unsigned long long SPAN = encoding_span<ndigits, radix>();
		static_assert(SPAN <= exhaustive_encoding_limit, "rational state space is too large to exhaustively test with ValidateNormalization<rational>");

		int nrOfFailedTestCases = 0;

		RationalType a{};
		const long long limit = static_cast<long long>(SPAN) - 1;
		for (long long nv = -limit; nv <= limit; ++nv) {
			for (long long dv = -limit; dv <= limit; ++dv) {
				if (dv == 0) continue;                                    // the NaN encoding
				a.set(nv, dv);
				const double expected = static_cast<double>(nv) / static_cast<double>(dv);
				const double observed = double(a);
				if (observed != expected) {
					++nrOfFailedTestCases;
					if (reportTestCases)
						std::cerr << "FAIL: set(" << nv << ", " << dv << ") = " << observed
						          << " expected " << expected << '\n';
					if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
				}
				nrOfFailedTestCases += VerifyRationalSignAgreement(a, observed, reportTestCases);
				if (nrOfFailedTestCases > 9) return nrOfFailedTestCases;
			}
		}

		return nrOfFailedTestCases;
	}

	// set(n, d) preserves the value it was handed, in whatever base the type is
	template<typename RationalType, std::enable_if_t<is_rational<RationalType>, bool> = true >
	int ValidateNormalization(bool reportTestCases) {
		if constexpr (rational_has_digit_component<RationalType>::value) {
			return VerifyDigitRationalNormalization<RationalType>(reportTestCases);
		}
		else {
			return VerifyBinaryRationalNormalization<RationalType>(reportTestCases)
			     + VerifyBinaryRationalSignedMinimum<RationalType>(reportTestCases);
		}
	}

	// round trip every normalized encoding of a rational through a double, in whatever base it is
	template<typename RationalType, std::enable_if_t<is_rational<RationalType>, bool> = true >
	int ValidateAssignment(bool reportTestCases) {
		if constexpr (rational_has_digit_component<RationalType>::value) {
			return VerifyDigitRationalAssignment<RationalType>(reportTestCases);
		}
		else {
			return VerifyBinaryRationalAssignment<RationalType>(reportTestCases);
		}
	}

	// Exact oracles for the conversions between rationals and native floating-point (#2207). They
	// work in a wide blockbinary with multiplications, shifts and comparisons only, so they share no
	// code with the division rational_exact::to_native uses, and they need no 128-bit integer.
	namespace rational_oracle {
		using Big = blockbinary<320, std::uint64_t, BinaryNumberType::Signed>;

		inline Big big(std::uint64_t v) { Big b; b.clear(); b.setbits(v); return b; }

		template<typename Wide>
		Big widen(const Wide& v) {   // a signed blockbinary of at most 320 bits, sign-extended
			Big b;
			b.clear();
			for (unsigned i = 0; i < Big::nbits; ++i) {
				const unsigned src = (i < Wide::nbits) ? i : Wide::nbits - 1;
				if (v.test(src)) b.setbit(i);
			}
			return b;
		}

		inline Big abs(Big v) { if (v.sign()) v.twosComplement(); return v; }

		// the significand of a positive finite Real as an integer m < 2^digits, with got = m * 2^e
		template<typename Real>
		Big significand(Real got, int& e) {
			constexpr int P = std::numeric_limits<Real>::digits;
			int exponent = 0;
			Real t = std::ldexp(std::frexp(got, &exponent), P);
			e = exponent - P;
			Big m;
			m.clear();
			for (int i = P - 1; i >= 0; --i) {
				const Real bit = std::ldexp(Real(1), i);
				if (t >= bit) { t -= bit; m.setbit(static_cast<unsigned>(i)); }
			}
			return m;
		}

		// got is n / d (n, d > 0) rounded to nearest, ties to even, as a normal Real
		template<typename Real>
		bool correctly_rounded(const Big& n, const Big& d, Real got) {
			constexpr int P = std::numeric_limits<Real>::digits;
			if (!(got > Real(0)) || !std::isfinite(got) || got < std::numeric_limits<Real>::min()) return false;
			int e = 0;
			const Big m = significand(got, e);
			const int a = (e < 0) ? -e : 0, b = (e > 0) ? e : 0;
			// (n/d - m 2^e) scaled by 4 d 2^-e: 4 n 2^a - 4 m d 2^b, against half an ulp (2 d 2^b)
			// above and below, or a quarter ulp below a power of two, where the gap below halves
			Big A = n;          A <<= (a + 2);
			Big B = m * d;      B <<= (b + 2);
			Big half = d;       half <<= (b + 1);
			Big quarter = d;    quarter <<= b;
			Big top;            top.clear(); top.setbit(static_cast<unsigned>(P - 1));
			const Big low = (m == top) ? quarter : half;
			const bool odd = m.test(0);
			if (A > B) {
				Big diff = A - B;
				return diff < half || (diff == half && !odd);
			}
			Big diff = B - A;
			return diff < low || (diff == low && !odd);
		}
	}

	// rational -> float, double and long double rounds once: random n / d with fields up to the
	// type's own bound (capped at 2^62), and both signs
	template<typename RationalType, typename Real>
	int VerifyRationalToNative(bool reportTestCases, int nrOfRandoms, std::uint64_t seed) {
		using namespace rational_oracle;
		std::mt19937_64 rng(seed);
		const double maxpos = double(RationalType(SpecificValue::maxpos));
		const std::uint64_t bound = (maxpos >= 4.6e18) ? (1ull << 62) : static_cast<std::uint64_t>(maxpos);
		int nrOfFailedTestCases = 0;
		for (int i = 0; i < nrOfRandoms; ++i) {
			const std::uint64_t n = (rng() % bound + 1) >> (rng() % 32);
			const std::uint64_t dd = (rng() % bound + 1) >> (rng() % 48);
			if (n == 0 || dd == 0) continue;
			const bool negative = (rng() & 1u) != 0;
			RationalType r(negative ? -static_cast<long long>(n) : static_cast<long long>(n), static_cast<long long>(dd));
			Real got = Real(r);
			if (negative) got = -got;
			if (!correctly_rounded(big(n), big(dd), got)) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) {
					std::cerr << "FAIL: " << type_tag(r) << ' ' << (negative ? "-" : "") << n << " / " << dd << " -> "
					          << std::setprecision(std::numeric_limits<Real>::max_digits10) << got << " is not rounded once\n";
				}
			}
		}
		return nrOfFailedTestCases;
	}

	// native -> rational is the closest rational the type holds: brute force over every denominator
	// up to the type's bound, against an exact error measure; for types with a bound of a few thousand
	template<typename RationalType>
	int VerifyNativeToRational(bool reportTestCases, int nrOfRandoms, std::uint64_t seed) {
		using namespace rational_oracle;
		std::uint64_t PB = 0, QB = 0;
		rational_exact::fits_uint64(rational_oracle::abs(widen(RationalType::exact_bound(false, true))), PB);
		rational_exact::fits_uint64(rational_oracle::abs(widen(RationalType::exact_bound(false, false))), QB);
		std::mt19937_64 rng(seed);
		std::uniform_real_distribution<double> unit(0.5, 1.0);
		int nrOfFailedTestCases = 0;
		const int maxScale = static_cast<int>(std::log2(double(PB)));
		for (int i = 0; i < nrOfRandoms; ++i) {
			const double x = std::ldexp(unit(rng), static_cast<int>(rng() % static_cast<unsigned>(2 * maxScale + 8)) - maxScale - 8);
			if (x > double(PB)) continue;
			// x = M 2^E, and every error is measured as |p 2^K - X q| / (q 2^K), with K = max(0, -E)
			int E = 0;
			const Big M = significand(x, E);
			const int K = (E < 0) ? -E : 0;
			Big X = M;
			if (E > 0) X <<= E;
			auto errorNumerator = [&](std::uint64_t p, std::uint64_t q) {
				Big lhs = big(p);
				lhs <<= K;
				const Big rhs = X * big(q);
				return (lhs > rhs) ? Big(lhs - rhs) : Big(rhs - lhs);
			};
			// the best p / q: for each q, the two integers around x q, clamped to the bound
			std::uint64_t bestP = 0, bestQ = 1;
			Big bestErr = errorNumerator(0, 1);
			for (std::uint64_t q = 1; q <= QB; ++q) {
				Big xq = X * big(q);
				xq >>= K;                    // floor(x q)
				std::uint64_t p0 = 0;
				rational_exact::fits_uint64(xq, p0);
				for (std::uint64_t p : { p0, p0 + 1 }) {
					if (p > PB) continue;
					const Big err = errorNumerator(p, q);
					if (err * big(bestQ) < bestErr * big(q)) { bestErr = err; bestP = p; bestQ = q; }
				}
			}
			// the conversion's own p / q, through the type's exact interface
			const RationalType r(x);
			const Big rp = rational_oracle::abs(widen(r.exact_numerator()));
			const Big rq = rational_oracle::abs(widen(r.exact_denominator()));
			std::uint64_t p = 0, q = 0;
			const bool fits = rational_exact::fits_uint64(rp, p) && rational_exact::fits_uint64(rq, q) && q != 0;
			if (!fits || r.isneg() || errorNumerator(p, q) * big(bestQ) > bestErr * big(q)) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) {
					std::cerr << "FAIL: " << type_tag(r) << '(' << std::setprecision(17) << x << ") = " << p << " / " << q
					          << ", the closest is " << bestP << " / " << bestQ << '\n';
				}
			}
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal
