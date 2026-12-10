#pragma once
// pow.hpp: pow functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// pow is correctly rounded and decimal-native (#2172).  It used to be
// dfloat(std::pow(double(x), double(y))): 16 digits and double's range.
//
//   - The special values follow C99 F.9.4.4 (pow(x, +-0) = 1, pow(1, y) = 1, the signed zeros
//     and infinities, NaN with EDOM for a negative x and a non-integer y, and a pole, ERANGE, for
//     a zero x and a negative y).
//   - An integer y whose power has at most 2 ndigits + 4 digits is computed exactly in integers
//     and rounded once: x^n = N^n 10^(q n), with the quantum q n of repeated multiplication, and
//     x^-n = 10^m / N^n, divided with a sticky remainder.  Every power that is representable or a
//     rounding midpoint has at most ndigits + 1 digits, so it is among these, and is exact.
//   - y = 1/2 is sqrt.  Any other fractional y = N/D (lowest terms) whose power is exact, a
//     midpoint included, needs x = R^D 10^(t D); it is then the integer power R^N 10^(t N).
//   - Otherwise pow(x, y) = exp(y log|x|), in the fixed-point engine of exp and log
//     (math/decimal_kernel.hpp) with P + 10 digits: y magnifies log's absolute error, and the
//     exponent check keeps |y log|x|| below 10^5, so 10 more digits cover it.  log|x| near 1 is
//     the factor form D F of log1p, so y D is exact.  The Ziv test rounds once.
//   - As in the kernel, a dfloat of 195 digits or more is evaluated once at max_precision: about
//     200 correct digits, fewer when a large |y| magnifies log's error, and not correct rounding.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>
#include <universal/number/dfloat/math/functions/exponent.hpp>
#include <universal/number/dfloat/math/functions/logarithm.hpp>
#include <universal/number/dfloat/math/functions/sqrt.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// is y an integer, and an odd one?  y = N 10^q with the trailing zeros of N stripped
template<typename Dfloat>
inline void integer_kind(const Dfloat& y, bool& integer, bool& odd) {
	using Int = decimal_int<Dfloat::ndigits + 4>;
	bool s{ false };
	int q{ 0 };
	typename Dfloat::significand_t sig;
	y.unpack(s, q, sig);
	Int N(0);
	for (unsigned i = 0; i < Dfloat::significand_t::nbits; ++i) if (sig.at(i)) N.setbit(i, true);
	strip(N, q);
	integer = (q >= 0);
	odd = (q == 0) && N.at(0);
}

// x^n for an integer n = (-1)^nneg n, exactly, rounded once; false when the power has more
// than 2 ndigits + 4 digits, which is then neither representable nor a midpoint
template<typename Dfloat>
inline bool pow_integer(const Dfloat& x, bool nneg, unsigned long long n, bool rneg, Dfloat& r) {
	constexpr unsigned nd = Dfloat::ndigits;
	constexpr unsigned cap = 2 * nd + 4;                                // digits of a power we form
	using Int = decimal_int<4 * nd + 24>;                               // 10^m / N^n: 3 nd + 8 digits
	bool s{ false };
	int q{ 0 };
	typename Dfloat::significand_t sig;
	x.unpack(s, q, sig);
	Int N(0);
	for (unsigned i = 0; i < Dfloat::significand_t::nbits; ++i) if (sig.at(i)) N.setbit(i, true);
	// the exponent, saturated well past the range: the rounding then gives inf or 0
	constexpr long long hi = static_cast<long long>(Dfloat::emax) + 4 * nd + 50;
	constexpr long long lo = static_cast<long long>(Dfloat::emin) - 4 * nd - 50;
	auto clamp = [](long long e) { return static_cast<int>(e > hi ? hi : (e < lo ? lo : e)); };
	// square and multiply, with a length bound: n products, each with a digits_of division loop,
	// took 765 us for decimal128 pow(2, 229) (#2204). Every partial power divides base^n, so one
	// longer than cap digits means base^n is too; two of at most cap digits fit Int
	auto power = [&](const Int& base, Int& V) {
		V = Int(1);
		if (base == Int(1)) return true;
		if (n > 4ull * cap) return false;                              // base >= 2: past cap digits
		Int B(base);
		for (unsigned long long e = n; e > 0; e >>= 1) {
			if (e & 1) {
				V *= B;
				if (digits_of(V) > cap) return false;
			}
			if (e > 1) {
				B *= B;
				if (digits_of(B) > cap) return false;
			}
		}
		return true;
	};
	if (!nneg) {
		// x^n = N^n 10^(q n): the quantum of repeated multiplication; a power with trailing zeros
		// past ndigits drops them exactly in the rounding.  Stripped first when N^n is too long.
		Int V;
		long long e = static_cast<long long>(q) * static_cast<long long>(n);
		if (!power(N, V)) {
			int qs = q;
			strip(N, qs);
			if (!power(N, V)) return false;
			e = static_cast<long long>(qs) * static_cast<long long>(n);
		}
		r = round_to<Dfloat>(rneg, clamp(e), V);
		return true;
	}
	// x^-n = 10^m / N^n 10^(-q n), N stripped: the quotient has ndigits + 2 digits or more, and
	// a nonzero remainder is a sticky digit
	int qs = q;
	strip(N, qs);
	Int W;
	if (!power(N, W)) return false;
	const unsigned m = digits_of(W) + nd + 2;
	const Int num = pow10_of<Int>(m);
	Int Qt = num / W;
	const bool sticky = !(num % W).iszero();
	long long e = -static_cast<long long>(qs) * static_cast<long long>(n) - static_cast<long long>(m);
	if (sticky) {
		r = round_to<Dfloat>(rneg, clamp(e - 1), Qt * Int(10) + Int(1));
		return true;
	}
	// exact: the trailing zeros come off down to the quantum -q n of 1 / x^n
	const long long preferred = -static_cast<long long>(q) * static_cast<long long>(n);
	const Int ten(10);
	while (e < preferred && (Qt % ten).iszero()) { Qt /= ten; ++e; }
	r = round_to<Dfloat>(rneg, clamp(e), Qt);
	return true;
}

// A fractional y = N / D in lowest terms (D = 2^a 5^b, from y's decimal digits) gives an exact,
// representable or midpoint, x^y only when x is a perfect D-th power: x = R^D 10^(t D) with R free
// of trailing zeros, so x^y = R^N 10^(t N).  An approximation cannot decide such a midpoint
// (pow(25, 5.5) = 5^11 = 48828125 is a tie at 7 digits), so this rounds it exactly, through the
// integer power of the root.  Returns false when x^y is not of that form.
template<typename Dfloat>
inline bool pow_rational(const Dfloat& x, const Dfloat& y, Dfloat& r) {
	constexpr unsigned nd = Dfloat::ndigits;
	using Int = decimal_int<4 * nd + 24>;
	auto unpack_int = [](const Dfloat& v, int& q) {
		bool s{ false };
		typename Dfloat::significand_t sig;
		v.unpack(s, q, sig);
		Int N(0);
		for (unsigned i = 0; i < Dfloat::significand_t::nbits; ++i) if (sig.at(i)) N.setbit(i, true);
		strip(N, q);
		return N;
	};
	int qy{ 0 };
	Int Ny = unpack_int(y, qy);
	if (qy >= 0) return false;                                          // an integer y
	// a root of degree D > 3.33 ndigits is 1, which leaves only x = 10^k: 10^(k N / D)
	if (static_cast<unsigned>(-qy) > 2 * nd + 4) return false;
	Int D = pow10_of<Int>(static_cast<unsigned>(-qy));
	{
		Int a = Ny, b = D;                                               // gcd(N, 10^-q)
		while (!b.iszero()) { const Int t = a % b; a = b; b = t; }
		Ny /= a;
		D /= a;
	}
	if (!(D < Int(static_cast<long long>(4 * nd + 8)))) return false;
	const long long d = static_cast<long long>(D);
	int qx{ 0 };
	const Int Nx = unpack_int(x, qx);
	if (qx % d != 0) return false;
	// R = Nx^(1/d), exactly or not at all: a bisection on R^d, which has at most ndigits digits
	Int R(1);
	if (!(Nx == Int(1))) {
		auto power_cmp = [&](const Int& base) {                         // sign of base^d - Nx
			Int v(1);
			for (long long i = 0; i < d; ++i) {
				v *= base;
				if (Nx < v) return 1;
			}
			return (v == Nx) ? 0 : -1;
		};
		Int lo(1), hi(2);                                               // lo^d <= Nx < hi^d
		while (power_cmp(hi) <= 0) hi *= Int(2);
		while (lo + Int(1) < hi) {
			const Int mid = (lo + hi) / Int(2);
			if (power_cmp(mid) <= 0) lo = mid; else hi = mid;
		}
		if (power_cmp(lo) != 0) return false;
		R = lo;
	}
	// |N| is bounded by the exact-power path: a longer power is neither representable nor a midpoint
	if (!(Ny < Int(10000000))) return false;
	const Dfloat root = round_to<Dfloat>(false, static_cast<int>(qx / d), R);   // exact: R <= Nx
	return pow_integer(root, y.isneg(), static_cast<unsigned long long>(static_cast<long long>(Ny)), false, r);
}

} // namespace dfloat_kernel

// power function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> pow(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	const Dfloat one(1);
	if (y.iszero()) return one;                                         // even for a NaN x
	if (x == one) return one;                                           // even for a NaN y
	if (x.isnan() || y.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	bool yint{ false }, yodd{ false };
	if (!y.isinf()) dfloat_kernel::integer_kind(y, yint, yodd);
	const bool xneg = x.isneg();
	const bool yneg = y.isneg();
	const Dfloat inf(SpecificValue::infpos), ninf(SpecificValue::infneg);
	const Dfloat zero(0), nzero(-zero);

	if (x.iszero()) {
		if (yneg) {                                                     // a pole
			errno = ERANGE;
			return (yodd && xneg) ? ninf : inf;
		}
		return (yodd && xneg) ? nzero : zero;
	}
	if (y.isinf()) {
		const Dfloat ax = abs(x);
		if (ax == one) return one;                                      // pow(-1, +-inf) = 1
		const bool big = one < ax;
		return (big != yneg) ? inf : zero;
	}
	if (x.isinf()) {
		if (xneg) {
			if (yneg) return yodd ? nzero : zero;
			return yodd ? ninf : inf;
		}
		return yneg ? zero : inf;
	}
	if (xneg && !yint) {                                                // a negative base needs an integer y
		errno = EDOM;
		return dfloat_kernel::quiet_nan<Dfloat>();
	}
	const bool rneg = xneg && yodd;
	// |x| = 1 (x = -1 here): +-1 for every integer y, also past the exact-power path (|y| >= 10^7)
	if (abs(x) == one) return rneg ? -one : one;

	// an integer y: the exact power, when it is short enough to be representable or a midpoint
	if (yint) {
		using Int = dfloat_kernel::decimal_int<ndigits + 4>;
		bool s{ false };
		int q{ 0 };
		typename Dfloat::significand_t sig;
		y.unpack(s, q, sig);
		Int N(0);
		for (unsigned i = 0; i < Dfloat::significand_t::nbits; ++i) if (sig.at(i)) N.setbit(i, true);
		dfloat_kernel::strip(N, q);
		// |y| < 10^7: a longer power is never formed, since N^n with n >= 7 ndigits + 15 has
		// more than 2 ndigits + 4 digits for any N >= 2 (and N = 1 is a power of ten)
		if (static_cast<int>(dfloat_kernel::digits_of(N)) + q <= 7) {
			const unsigned long long n = static_cast<unsigned long long>(static_cast<long long>(N * dfloat_kernel::pow10_of<Int>(static_cast<unsigned>(q))));
			Dfloat r;
			if (dfloat_kernel::pow_integer(x, yneg, n, rneg, r)) {
				if (r.isinf() || r.iszero()) errno = ERANGE;
				return r;
			}
		}
	}
	if (!xneg && y == Dfloat(0.5)) return sqrt(x);
	// an exact fractional power, a midpoint included: x a perfect power of y's denominator
	if (!xneg && !yint) {
		Dfloat r;
		if (dfloat_kernel::pow_rational(x, y, r)) {
			if (r.isinf() || r.iszero()) errno = ERANGE;
			return r;
		}
	}

	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		constexpr unsigned PL = (P + 10 <= dfloat_kernel::max_precision) ? P + 10 : dfloat_kernel::max_precision;
		using Eng = dfloat_kernel::engine<PL, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(PL);
		bool s{ false };
		int qx{ 0 }, qy{ 0 };
		Int Nx = dfloat_kernel::significand_of<Eng>(x, s, qx);
		dfloat_kernel::strip(Nx, qx);
		const Int Ny = dfloat_kernel::significand_of<Eng>(y, s, qy);
		// log|x| = (-1)^lneg M 10^me with error ME 10^me, so y log|x| = (-1)^tneg Ny M 10^(qy + me)
		Int M, ME;
		int me{ 0 };
		bool lneg{ false };
		Int D;
		if (dfloat_kernel::near_one<Eng>(Nx, qx, D, lneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, qx, lneg, ef);
			M = D * F;
			ME = D * Int(static_cast<long long>(ef));
			me = qx - ip;
		}
		else {
			unsigned long long err{ 0 };
			M = Eng::log(Nx, qx, lneg, err);
			ME = Int(static_cast<long long>(err));
			me = -ip;
		}
		// M keeps PL + 8 significant digits: D F has up to ndigits + PL + 2, and Ny M must fit the
		// engine's integer for a dfloat wider than PL (#2172); the dropped digits are below 10^-(PL + 7)
		// of M, and move ME by a unit
		{
			const unsigned md = Eng::count_digits(M);
			if (md > PL + 8) {
				const int drop = static_cast<int>(md - (PL + 8));
				bool dropped{ false };
				M = Eng::scale(M, -drop, dropped);
				ME = Eng::scale(ME, -drop, dropped) + Int(2);
				me += drop;
			}
		}
		const bool tneg = (lneg != yneg);
		// |y log|x|| >= 10^top: past the exponent range when top >= 18 (limit < 10^18)
		const int e10 = qy + me + static_cast<int>(Eng::Q);           // A = Ny M 10^e10 = |t| 10^Q
		const int top = static_cast<int>(Eng::count_digits(Ny)) + static_cast<int>(Eng::count_digits(M)) - 2 + e10 - static_cast<int>(Eng::Q);
		if (top >= 18) {
			overflow = true;
			res = dfloat_kernel::exp_out_of_range<Dfloat>(tneg);
			if (rneg) res = -res;
			return true;
		}
		bool inexact{ false };
		const Int A = Eng::scale(Ny * M, e10, inexact);
		const Int& pQ = Eng::p10(Eng::Q);
		if (!(A < Int(limit) * pQ)) {
			overflow = true;
			res = dfloat_kernel::exp_out_of_range<Dfloat>(tneg);
			if (rneg) res = -res;
			return true;
		}
		// the error of A, in units of 10^-Q, rounded up
		Int EA = Eng::scale(Ny * ME, e10, inexact);
		EA += Int(2);
		if (!(EA < Eng::p10(17))) {
			if (!last) return false;
			EA = Eng::p10(17);
		}
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, tneg, static_cast<unsigned long long>(static_cast<long long>(EA)), k, err);
		return dfloat_kernel::decide(res, rneg, static_cast<int>(k) - ip, E, Int(static_cast<long long>(err)), last);
	});
	if (!overflow && (r.isinf() || r.iszero())) errno = ERANGE;
	if (overflow) errno = ERANGE;
	return r;
}

}} // namespace sw::universal
