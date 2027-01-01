#pragma once
// microfloat_reference.hpp: an independent reference decoder and encoder for microfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The regression tests compare microfloat against this reference (#2358). It shares no code with
// microfloat's to_float() or from_float(): it decodes an encoding from the format's definition and
// rounds a double by searching every encoding for the nearest value, ties to the even encoding.
// The arithmetic tests used to build their expected value with microfloat(fa + fb), which is
// exactly what operator+= does, so a bug in from_float() changed both sides the same way.
//
// The format's definition, as the template flags give it:
//   hasInf && hasNaN  IEEE-like: the all-ones exponent holds inf (zero fraction) and NaN (nonzero)
//   one of the two    OCP E4M3 "fn": the all-ones magnitude is that special value, all else numbers
//   neither           every encoding is a number
// Overflow: isSaturating -> maxpos, else hasInf -> inf, else hasNaN -> NaN, else maxpos.
// An infinite source is inf where the format has inf, and is treated as an overflow otherwise.
// Ties go to the even encoding, which needs at least one fraction bit to mean ties-to-even.
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace sw { namespace universal { namespace microfloat_reference {

enum class Kind { number, inf, nan };

struct Decoded {
	Kind   kind;
	double value;   // the number, or +-inf for Kind::inf (the sign is in the value)
	bool   sign;
};

template<unsigned nbits, unsigned es, bool hasInf, bool hasNaN>
inline Decoded decode(unsigned code) {
	const unsigned fbits = nbits - 1u - es;
	const unsigned magnitudeMask = (1u << (nbits - 1u)) - 1u;
	const bool     sign = ((code >> (nbits - 1u)) & 1u) != 0;
	const unsigned magnitude = code & magnitudeMask;
	const unsigned expCode = magnitude >> fbits;
	const unsigned fraction = magnitude & ((1u << fbits) - 1u);
	const unsigned maxExpCode = (1u << es) - 1u;
	const double   inf = std::numeric_limits<double>::infinity();

	if (hasInf && hasNaN) {
		if (expCode == maxExpCode) {
			if (fraction == 0u) return { Kind::inf, sign ? -inf : inf, sign };
			return { Kind::nan, 0.0, sign };
		}
	}
	else if (hasInf || hasNaN) {
		if (magnitude == magnitudeMask) {
			if (hasInf) return { Kind::inf, sign ? -inf : inf, sign };
			return { Kind::nan, 0.0, sign };
		}
	}
	const int bias = (1 << (es - 1u)) - 1;
	double v;
	if (expCode == 0u) {
		v = std::ldexp(static_cast<double>(fraction), 1 - bias - static_cast<int>(fbits));
	}
	else {
		v = std::ldexp(static_cast<double>((1u << fbits) | fraction), static_cast<int>(expCode) - bias - static_cast<int>(fbits));
	}
	return { Kind::number, sign ? -v : v, sign };
}

// The largest finite magnitude encoding
template<unsigned nbits, unsigned es, bool hasInf, bool hasNaN>
inline unsigned maxpos_code() {
	unsigned best = 0u;
	for (unsigned m = 0u; m < (1u << (nbits - 1u)); ++m) {
		if (decode<nbits, es, hasInf, hasNaN>(m).kind == Kind::number) best = m;
	}
	return best;
}

// The expected result of rounding x (any double, including inf and NaN): an encoding, or, when the
// result is NaN, isNaN = true. An overflow to NaN has the value's sign (the OCP OFP8 rule microfloat
// follows; the sign was not compared, #2371), and nanSignKnown says to compare it. A NaN source's
// sign is not known here: IEEE leaves the sign of a NaN from an operation unspecified, and RISC-V's
// float to double conversion returns the positive canonical NaN, so a caller that knows the source
// (a NaN float converted directly) sets nanNegative and nanSignKnown itself. NaN encodings vary in
// their other bits, so only the class, and the sign where it is known, are compared.
struct Expected {
	unsigned code;
	bool     isNaN;
	bool     nanNegative = false;
	bool     nanSignKnown = false;
};

// the ulp of a value's binade: the subnormal ulp below the smallest normal. maxpos is subnormal in a
// format whose only normal exponent is reserved (microfloat<8,1,true,true,false>), and the normal
// ulp there put the step past maxpos at 1.984375 instead of 2.0 (#2371)
template<unsigned nbits, unsigned es>
double ulp_of(double value) {
	const int fbits = static_cast<int>(nbits) - 1 - static_cast<int>(es);
	const int bias = (1 << (es - 1u)) - 1;
	if (value < std::ldexp(1.0, 1 - bias)) return std::ldexp(1.0, 1 - bias - fbits);
	return std::ldexp(1.0, std::ilogb(value) - fbits);
}

template<unsigned nbits, unsigned es, bool hasInf, bool hasNaN, bool isSaturating>
Expected encode(double x) {
	const unsigned signBit = 1u << (nbits - 1u);
	// a constant of the format: found once, not on every call
	static const unsigned maxCode = maxpos_code<nbits, es, hasInf, hasNaN>();
	auto infinityCode = [&](bool neg) -> unsigned {
		for (unsigned m = 0u; m < signBit; ++m) {
			if (decode<nbits, es, hasInf, hasNaN>(m).kind == Kind::inf) return m | (neg ? signBit : 0u);
		}
		return 0u;   // unreachable when hasInf
	};
	auto overflow = [&](bool neg) -> Expected {
		if (isSaturating) return { maxCode | (neg ? signBit : 0u), false };
		if (hasInf)       return { infinityCode(neg), false };
		if (hasNaN)       return { 0u, true, neg, true };
		return { maxCode | (neg ? signBit : 0u), false };
	};

	if (x != x) {
		if (hasNaN) return { 0u, true };
		return { 0u, false };                                // no NaN: zero, as microfloat defines it
	}
	const bool neg = std::signbit(x);
	const double a = std::fabs(x);
	if (std::isinf(a)) {
		if (hasInf) return { infinityCode(neg), false };
		return overflow(neg);
	}
	// the step past maxpos, as if the exponent range went on: a value nearer to it overflows,
	// and the tie between maxpos and it goes to the even encoding of the two
	const double maxValue = decode<nbits, es, hasInf, hasNaN>(maxCode).value;
	const double stepAbove = maxValue + ulp_of<nbits, es>(maxValue);
	// far above, the two distances round to the same double: decide by the value instead
	if (a >= stepAbove) return overflow(neg);
	unsigned best = 0u;
	double bestDistance = std::numeric_limits<double>::infinity();
	bool bestIsStepAbove = false;
	for (unsigned m = 0u; m <= maxCode; ++m) {
		const Decoded d = decode<nbits, es, hasInf, hasNaN>(m);
		if (d.kind != Kind::number) continue;
		const double distance = std::fabs(d.value - a);
		if (distance < bestDistance || (distance == bestDistance && (m & 1u) == 0u)) {
			bestDistance = distance;
			best = m;
		}
	}
	{
		const unsigned m = maxCode + 1u;                     // the step above's encoding parity
		const double distance = std::fabs(stepAbove - a);
		if (distance < bestDistance || (distance == bestDistance && (m & 1u) == 0u)) bestIsStepAbove = true;
	}
	if (bestIsStepAbove) return overflow(neg);
	return { best | (neg ? signBit : 0u), false };
}


//////////////////////////////////////////////////////////////////////////////////////////////////
// verification routines shared by the microfloat regression tests

template<typename Microfloat>
Decoded decode_of(unsigned code) {
	return decode<Microfloat::nbits, Microfloat::es, Microfloat::hasInf, Microfloat::hasNaN>(code);
}

template<typename Microfloat>
Expected encode_of(double x) {
	return encode<Microfloat::nbits, Microfloat::es, Microfloat::hasInf, Microfloat::hasNaN, Microfloat::isSaturating>(x);
}

template<typename Microfloat>
bool matches(const Microfloat& result, const Expected& expected) {
	if (expected.isNaN) {
		const bool negative = ((result.bits() >> (Microfloat::nbits - 1u)) & 1u) != 0u;
		return result.isnan() && (!expected.nanSignKnown || negative == expected.nanNegative);
	}
	return result.bits() == expected.code;
}

inline double apply(char op, double a, double b) {
	switch (op) {
	case '+': return a + b;
	case '-': return a - b;
	case '*': return a * b;
	default:  return a / b;
	}
}

template<typename Microfloat>
Microfloat apply(char op, Microfloat a, Microfloat b) {
	switch (op) {
	case '+': return a + b;
	case '-': return a - b;
	case '*': return a * b;
	default:  return a / b;
	}
}

// every encoding decodes to the value its definition gives, NaN and inf included
template<typename Microfloat>
int VerifyDecode(bool reportTestCases) {
	int nrOfFailedTests = 0;
	for (unsigned code = 0u; code < (1u << Microfloat::nbits); ++code) {
		Microfloat a{};
		a.setbits(code);
		const Decoded d = decode_of<Microfloat>(code);
		bool ok;
		if (d.kind == Kind::nan) ok = a.isnan() && !a.isinf();
		else if (d.kind == Kind::inf) ok = a.isinf() && !a.isnan() && (float(a) == static_cast<float>(d.value));
		else ok = !a.isnan() && !a.isinf() && (double(float(a)) == d.value) && (std::signbit(float(a)) == d.sign);
		if (!ok) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "  FAIL decode 0x" << std::hex << code << std::dec << " -> " << float(a)
			                               << " (expected " << (d.kind == Kind::nan ? std::numeric_limits<double>::quiet_NaN() : d.value) << ")\n";
		}
	}
	// maxpos and lowest are the largest finite encodings
	const unsigned maxCode = maxpos_code<Microfloat::nbits, Microfloat::es, Microfloat::hasInf, Microfloat::hasNaN>();
	if (std::numeric_limits<Microfloat>::max().bits() != maxCode) {
		++nrOfFailedTests;
		if (reportTestCases) std::cerr << "  FAIL numeric_limits::max() is 0x" << std::hex << unsigned(std::numeric_limits<Microfloat>::max().bits())
		                               << ", expected 0x" << maxCode << std::dec << "\n";
	}
	return nrOfFailedTests;
}

// every encoding pair, through the operator, against the exactly computed and independently
// rounded result
template<typename Microfloat>
int VerifyBinaryOperator(char op, bool reportTestCases) {
	int nrOfFailedTests = 0;
	const unsigned encodings = (1u << Microfloat::nbits);
	for (unsigned i = 0; i < encodings; ++i) {
		Microfloat a{};
		a.setbits(i);
		const Decoded da = decode_of<Microfloat>(i);
		const double va = (da.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : da.value;
		for (unsigned j = 0; j < encodings; ++j) {
			Microfloat b{};
			b.setbits(j);
			const Decoded db = decode_of<Microfloat>(j);
			const double vb = (db.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : db.value;
			const Expected expected = encode_of<Microfloat>(apply(op, va, vb));
			const Microfloat result = apply(op, a, b);
			if (!matches(result, expected)) {
				++nrOfFailedTests;
				if (reportTestCases && nrOfFailedTests < 10) {
					std::cerr << "  FAIL " << float(a) << ' ' << op << ' ' << float(b) << " = " << float(result)
					          << " (0x" << std::hex << unsigned(result.bits()) << "), expected ";
					if (expected.isNaN) std::cerr << "NaN";
					else std::cerr << "0x" << expected.code;
					std::cerr << std::dec << "\n";
				}
			}
		}
	}
	return nrOfFailedTests;
}

// the float operands the mixed-operand tests use: zeros, ties and their neighbours across the
// format's range, values past maxpos, inf and NaN
template<typename Microfloat>
std::vector<float> float_probes() {
	std::vector<float> probes = { 0.0f, -0.0f, 1.0f, -1.0f, 1.01f, 0.3f, 100.0f, -100.0f, 500.0f, 1000.0f, 1e6f, 1e-6f, 1e30f, -1e30f,
		std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity(), std::numeric_limits<float>::quiet_NaN() };
	const unsigned encodings = (1u << Microfloat::nbits);
	for (unsigned code = 0; code < encodings / 2u; ++code) {
		const Decoded d = decode_of<Microfloat>(code);
		if (d.kind != Kind::number) continue;
		const float v = static_cast<float>(d.value);
		const float next = (code + 1u < encodings / 2u && decode_of<Microfloat>(code + 1u).kind == Kind::number)
			? static_cast<float>(decode_of<Microfloat>(code + 1u).value)
			: v + static_cast<float>(ulp_of<Microfloat::nbits, Microfloat::es>(v));   // the step past maxpos
		const float mid = 0.5f * (v + next);
		for (float x : { v, mid, std::nextafter(mid, 0.0f), std::nextafter(mid, 1e30f) }) {
			probes.push_back(x);
			probes.push_back(-x);
		}
	}
	return probes;
}

// microfloat <op> float and float <op> microfloat, exact: the literal is not rounded first
template<typename Microfloat>
int VerifyLiteralComparisons(bool reportTestCases) {
	int nrOfFailedTests = 0;
	const std::vector<float> probes = float_probes<Microfloat>();
	auto check = [&](bool got, bool expected, float a, const char* op, float f, bool literalFirst) {
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases && nrOfFailedTests < 10) {
				if (literalFirst) std::cerr << "  FAIL " << f << ' ' << op << ' ' << a << " is " << got << "\n";
				else              std::cerr << "  FAIL " << a << ' ' << op << ' ' << f << " is " << got << "\n";
			}
		}
	};
	for (unsigned code = 0; code < (1u << Microfloat::nbits); ++code) {
		Microfloat a{};
		a.setbits(code);
		const Decoded d = decode_of<Microfloat>(code);
		const double va = (d.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : d.value;
		const float fa = float(a);
		for (float f : probes) {
			// expected results from the kinds, as in VerifyComparisons: no comparisons of NaN doubles
			const double vf = static_cast<double>(f);
			const bool unordered = (d.kind == Kind::nan) || std::isnan(f);
			const bool eq = !unordered && va == vf, lt = !unordered && va < vf, gt = !unordered && va > vf;
			check(a == f, eq, fa, "==", f, false);         check(f == a, eq, fa, "==", f, true);
			check(a != f, !eq, fa, "!=", f, false);        check(f != a, !eq, fa, "!=", f, true);
			check(a <  f, lt, fa, "<",  f, false);         check(f <  a, gt, fa, "<",  f, true);
			check(a >  f, gt, fa, ">",  f, false);         check(f >  a, lt, fa, ">",  f, true);
			check(a <= f, lt || eq, fa, "<=", f, false);   check(f <= a, gt || eq, fa, "<=", f, true);
			check(a >= f, gt || eq, fa, ">=", f, false);   check(f >= a, lt || eq, fa, ">=", f, true);
		}
	}
	return nrOfFailedTests;
}

// every encoding pair through the microfloat comparisons
template<typename Microfloat>
int VerifyComparisons(bool reportTestCases) {
	int nrOfFailedTests = 0;
	const unsigned encodings = (1u << Microfloat::nbits);
	for (unsigned i = 0; i < encodings; ++i) {
		Microfloat a{};
		a.setbits(i);
		const Decoded da = decode_of<Microfloat>(i);
		const double va = (da.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : da.value;
		for (unsigned j = 0; j < encodings; ++j) {
			Microfloat b{};
			b.setbits(j);
			const Decoded db = decode_of<Microfloat>(j);
			const double vb = (db.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : db.value;
			// the expected results from the decodings' kinds, not from comparisons of NaN doubles:
			// GCC 13 -O2 (MinGW, aarch64) miscompiled that form of this loop, 508 false failures
			const bool unordered = (da.kind == Kind::nan) || (db.kind == Kind::nan);
			const bool eq = !unordered && va == vb, lt = !unordered && va < vb, gt = !unordered && va > vb;
			const bool ok = ((a == b) == eq) && ((a != b) == !eq) && ((a < b) == lt)
			             && ((a > b) == gt) && ((a <= b) == (lt || eq)) && ((a >= b) == (gt || eq));
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases && nrOfFailedTests < 10) std::cerr << "  FAIL comparing " << float(a) << " with " << float(b) << "\n";
			}
		}
	}
	return nrOfFailedTests;
}

// microfloat <op> float and float <op> microfloat compute exactly and round once
template<typename Microfloat>
int VerifyLiteralArithmetic(bool reportTestCases) {
	int nrOfFailedTests = 0;
	const std::vector<float> probes = float_probes<Microfloat>();
	for (unsigned code = 0; code < (1u << Microfloat::nbits); ++code) {
		Microfloat a{};
		a.setbits(code);
		const Decoded d = decode_of<Microfloat>(code);
		const double va = (d.kind == Kind::nan) ? std::numeric_limits<double>::quiet_NaN() : d.value;
		for (float f : probes) {
			for (char op : { '+', '-', '*', '/' }) {
				Microfloat r1, r2;
				switch (op) {
				case '+': r1 = a + f; r2 = f + a; break;
				case '-': r1 = a - f; r2 = f - a; break;
				case '*': r1 = a * f; r2 = f * a; break;
				default:  r1 = a / f; r2 = f / a; break;
				}
				const Expected e1 = encode_of<Microfloat>(apply(op, va, static_cast<double>(f)));
				const Expected e2 = encode_of<Microfloat>(apply(op, static_cast<double>(f), va));
				if (!matches(r1, e1) || !matches(r2, e2)) {
					++nrOfFailedTests;
					if (reportTestCases && nrOfFailedTests < 10) {
						std::cerr << "  FAIL " << float(a) << ' ' << op << ' ' << f << " = " << float(r1) << ", "
						          << f << ' ' << op << ' ' << float(a) << " = " << float(r2) << "\n";
					}
				}
			}
		}
	}
	return nrOfFailedTests;
}

}}} // namespace sw::universal::microfloat_reference
