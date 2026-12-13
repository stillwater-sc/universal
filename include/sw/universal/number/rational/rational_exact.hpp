#pragma once
// rational_exact.hpp: exact arithmetic and comparison for the fixed-width rationals, saturating (#2132)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Each operation computes its exact result P / Q in a wide signed blockbinary, which holds every
// product and sum of two operands, reduces it by the gcd, and fits it back into the type:
//   - a result past the type's range saturates at maxpos or maxneg (USER decision on #2132; it used
//     to wrap silently: rational<8> 100 + 100 was -56);
//   - a result inside the range whose reduced numerator or denominator does not fit is the closest
//     rational the type holds (best_rational.hpp), as a conversion from a native float is;
//   - a zero denominator is NaN, in every base (the digit bases used to keep n/0), or throws
//     rational_divide_by_zero when RATIONAL_THROW_ARITHMETIC_EXCEPTION is set.
// Comparisons cross-multiply in the same wide type, exactly; they used to go through double, which
// cannot tell 2^53 + 1 from 2^53.
//
// A rational type R plugs in with:
//   using Wide;                                     the wide signed blockbinary
//   Wide exact_numerator() const, exact_denominator() const
//   static Wide exact_bound(bool negative, bool numerator)   the largest magnitude best_rational may use
//   static Wide exact_limit(bool negative)          the largest integer magnitude in range: maxpos or -maxneg
//   bool exact_store(const Wide& p, const Wide& q, bool negative)   store |p| / |q| with the sign, if it fits
//   void setzero(), setnan(), maxpos(), maxneg()
#include <cmath>
#include <cstdint>
#include <limits>
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/number/rational/best_rational.hpp>
#include <universal/number/rational/exceptions.hpp>

namespace sw { namespace universal { namespace rational_exact {

// v >= 0 as a uint64, when its bits above 63 are clear
template<typename Wide>
bool fits_uint64(const Wide& v, std::uint64_t& out) {
	out = 0;
	constexpr unsigned bitsInBlock = Wide::bitsInBlock;
	for (unsigned b = 0; b < Wide::nrBlocks; ++b) {
		const std::uint64_t limb = static_cast<std::uint64_t>(v.block(b));
		const unsigned shift = b * bitsInBlock;
		if (shift >= 64u) { if (limb != 0) return false; continue; }
		out |= limb << shift;
	}
	return true;
}

// The gcd by Stein's binary algorithm: shifts and subtractions, which work a limb at a time. It was
// Euclid's with % on the wide blockbinary, a division per step, which made + - * / 3.5-6 times
// slower once the operands passed a limb (#2152). Operands that fit 64 bits take native integers.
template<typename Wide>
Wide gcd(Wide a, Wide b) {   // a, b >= 0, not both zero
	std::uint64_t x = 0, y = 0;
	if (fits_uint64(a, x) && fits_uint64(b, y)) {
		if (x == 0 || y == 0) { Wide g; g.clear(); g.setbits(x | y); return g; }
		unsigned shift = 0;
		while (((x | y) & 1u) == 0) { x >>= 1; y >>= 1; ++shift; }
		while ((x & 1u) == 0) x >>= 1;
		while (y != 0) {
			while ((y & 1u) == 0) y >>= 1;
			if (x > y) { const std::uint64_t t = x; x = y; y = t; }
			y -= x;
		}
		Wide g;
		g.clear();
		g.setbits(x);
		g <<= static_cast<int>(shift);
		return g;
	}
	if (a.iszero()) return b;
	if (b.iszero()) return a;
	int shift = 0;
	while (!a.test(0) && !b.test(0)) { a >>= 1; b >>= 1; ++shift; }
	while (!a.test(0)) a >>= 1;
	while (!b.iszero()) {
		while (!b.test(0)) b >>= 1;
		if (b < a) { const Wide t = a; a = b; b = t; }
		b -= a;
	}
	a <<= shift;
	return a;
}

template<typename Wide>
Wide magnitude(const Wide& v) {
	Wide m = v;
	if (m.sign()) m.twosComplement();
	return m;
}

// the number of significant bits of v >= 0
template<typename Bits>
int bit_length(const Bits& v) {
	for (int i = static_cast<int>(Bits::nbits) - 1; i >= 0; --i) if (v.test(static_cast<unsigned>(i))) return i + 1;
	return 0;
}

// n / d correctly rounded to a native floating-point type: a single rounding, to nearest, ties to
// even, at Real's precision -- fewer bits for a subnormal result. Real(n) / Real(d) rounds n and d
// first when they are wider than Real's significand, and then the quotient: rational<64> of
// 24249718805775055 / 495414775939 came out one ulp off, as did about one in ten random rb64 (#2207).
// A zero denominator gives NaN for 0 / 0 and a signed infinity otherwise, as the division did.
template<typename Real, typename Wide>
Real to_native(const Wide& n, const Wide& d) {
	constexpr int P = std::numeric_limits<Real>::digits;
	const bool negative = (n.sign() != d.sign()) && !n.iszero();
	if (d.iszero()) {
		if (n.iszero()) return std::numeric_limits<Real>::quiet_NaN();
		return negative ? -std::numeric_limits<Real>::infinity() : std::numeric_limits<Real>::infinity();
	}
	if (n.iszero()) return Real(0);
	// a wide unsigned workspace: the dividend shifted up by at most P + 2 + bit_length(d) bits
	using Work = blockbinary<2 * Wide::nbits + static_cast<unsigned>(P) + 8u, typename Wide::BlockType, BinaryNumberType::Signed>;
	Work a, b;
	a.clear();
	b.clear();
	const Wide na = magnitude(n), nb = magnitude(d);
	for (unsigned i = 0; i < Wide::nbits; ++i) {
		if (na.test(i)) a.setbit(i);
		if (nb.test(i)) b.setbit(i);
	}
	const int la = bit_length(a), lb = bit_length(b);
	std::uint64_t x = 0, y = 0;
	if (la <= P && lb <= P && fits_uint64(a, x) && fits_uint64(b, y)) {
		// both exact in Real: one IEEE division, rounded once
		const Real q = Real(x) / Real(y);
		return negative ? -q : q;
	}
	// a quotient of at least P + 2 bits, and a sticky bit for the remainder
	int shift = P + 2 - (la - lb);
	if (shift < 0) shift = 0;
	a <<= shift;
	Work q = a / b;
	const bool remainder = !(a % b).iszero();
	const int lq = bit_length(q);
	// the value is q * 2^-shift, in [2^(lq-1-shift), 2^(lq-shift)); keep fewer bits below the normal range
	const int exponent = lq - 1 - shift;
	int p = P;
	constexpr int emin = std::numeric_limits<Real>::min_exponent - 1;
	if (exponent < emin) p -= (emin - exponent);
	if (p < 0) p = 0;
	const int drop = lq - p;   // >= 2 here, since lq >= P + 2 or the subnormal cut is below that
	Real kept = 0;
	for (int i = lq - 1; i >= drop; --i) kept = kept * Real(2) + (q.test(static_cast<unsigned>(i)) ? Real(1) : Real(0));
	const bool guard = (drop >= 1) && (drop - 1 < lq) && q.test(static_cast<unsigned>(drop - 1));
	bool sticky = remainder;
	for (int i = 0; i < drop - 1 && i < lq && !sticky; ++i) if (q.test(static_cast<unsigned>(i))) sticky = true;
	const bool odd = (p > 0) && q.test(static_cast<unsigned>(drop));
	if (guard && (sticky || odd)) kept += Real(1);
	const Real result = std::ldexp(kept, drop - shift);
	return negative ? -result : result;
}


// a digit component (blockdigit, sign and magnitude) as a signed Wide
template<typename Wide, typename Component>
Wide digits_to_wide(const Component& c) {
	Wide v, radix, digit;
	v.clear();
	radix.clear();
	radix.setbits(Component::radix);
	for (unsigned i = Component::ndigits; i-- > 0;) {
		digit.clear();
		digit.setbits(static_cast<unsigned long long>(c.digit(i)));
		v = v * radix + digit;
	}
	if (c.isneg()) v.twosComplement();
	return v;
}

// radix^ndigits - 1, the largest digit component
template<typename Wide, typename Component>
Wide digit_bound() {
	Wide bound, radix, one;
	bound.clear();
	radix.clear();
	one.clear();
	bound.setbit(0);
	one.setbit(0);
	radix.setbits(Component::radix);
	for (unsigned i = 0; i < Component::ndigits; ++i) bound = bound * radix;
	return bound - one;
}

// n / d = -+p / q with a positive denominator, if both fit
template<typename Wide, typename Component>
bool store_digits(const Wide& p, const Wide& q, bool negative, Component& n, Component& d) {
	const Wide bound = digit_bound<Wide, Component>();
	if (p > bound || q > bound) return false;
	n = to_digit_component<Component>(p);
	if (negative) n = -n;
	d = to_digit_component<Component>(q);
	return true;
}

// r = P / Q, exactly where it fits, saturating past the range, the closest rational otherwise
template<typename R>
void assign(R& r, const typename R::Wide& P, const typename R::Wide& Q, bool divisionByZeroThrows) {
	using Wide = typename R::Wide;
	if (Q.iszero()) {
#if RATIONAL_THROW_ARITHMETIC_EXCEPTION
		if (divisionByZeroThrows) throw rational_divide_by_zero();
#else
		(void)divisionByZeroThrows;
#endif
		r.setnan();
		return;
	}
	if (P.iszero()) { r.setzero(); return; }
	const bool negative = (P.sign() != Q.sign());
	Wide p = magnitude(P), q = magnitude(Q);
	const Wide g = rational_exact::gcd(p, q);   // qualified: ADL also finds the integer gcd
	p /= g;
	q /= g;
	// past the range: |P / Q| > limit, decided by the quotient, as limit * q can pass Wide when
	// q is large (1/16384 squared in a rational<16> reduces to 1/2^28)
	const Wide limit = R::exact_limit(negative);
	const Wide whole = p / q;
	if (whole > limit || (whole == limit && !(p % q).iszero())) {
		if (negative) r.maxneg(); else r.maxpos();
		return;
	}
	if (r.exact_store(p, q, negative)) return;
	// inside the range but too wide: the closest rational the type holds
	Wide bp, bq;
	best_rational(p, q, R::exact_bound(negative, true), R::exact_bound(negative, false), bp, bq);
	if (bp.iszero()) { r.setzero(); return; }
	r.exact_store(bp, bq, negative);
}

// lhs = lhs op rhs, for op one of '+', '-', '*', '/'
template<typename R>
void operate(R& lhs, const R& rhs, char op) {
	using Wide = typename R::Wide;
	if (lhs.isnan() || rhs.isnan()) { lhs.setnan(); return; }
	const Wide a = lhs.exact_numerator(), b = lhs.exact_denominator();
	const Wide c = rhs.exact_numerator(), d = rhs.exact_denominator();
	switch (op) {
	case '+': assign(lhs, Wide(a * d + c * b), Wide(b * d), false); return;
	case '-': assign(lhs, Wide(a * d - c * b), Wide(b * d), false); return;
	case '*': assign(lhs, Wide(a * c), Wide(b * d), false); return;
	default:  assign(lhs, Wide(a * d), Wide(b * c), true); return;   // a zero divisor is a division by zero
	}
}

// -1, 0, 1 for lhs <, ==, > rhs; neither may be NaN
template<typename R>
int compare(const R& lhs, const R& rhs) {
	using Wide = typename R::Wide;
	const Wide a = lhs.exact_numerator(), b = lhs.exact_denominator();
	const Wide c = rhs.exact_numerator(), d = rhs.exact_denominator();
	// a/b against c/d is a*d against c*b when b*d > 0, reversed when b*d < 0
	const Wide left = a * d, right = c * b;
	int cmp = (left < right) ? -1 : ((right < left) ? 1 : 0);
	if (b.sign() != d.sign()) cmp = -cmp;
	return cmp;
}

}}}  // namespace sw::universal::rational_exact
