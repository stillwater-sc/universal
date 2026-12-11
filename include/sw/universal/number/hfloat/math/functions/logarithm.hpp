#pragma once
// logarithm.hpp: logarithm functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// log, log2, log10 and log1p are hex-native (#2167): the exact result truncated to ndigits hex
// digits, as every HFP result is. They used to be hfloat(std::f(double(x))), 53 bits at most, so
// hfp64's log near 1 lost every bit. The kernels are in math/hex_kernel.hpp.
//
// HFP has no NaN or infinity. The pole log(0) saturates to maxneg with errno = ERANGE, and a
// negative argument returns zero with errno = EDOM: the values a conversion of the double results
// -inf and NaN gave before.
#include <cerrno>
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// the special values of log, log2 and log10; returns true when x is one of them
template<typename Hfloat>
inline bool log_special(const Hfloat& x, Hfloat& r) {
	if (x.iszero()) { errno = ERANGE; r = Hfloat(SpecificValue::maxneg); return true; }
	if (x.isneg()) { errno = EDOM; r = Hfloat(0); return true; }
	if (x.isone()) { r = Hfloat(0); return true; }
	return false;
}

// For x = N 2^q within 1/16 of 1, the exact difference x - 1 = (-1)^neg D 2^q, which the log1p
// kernel takes with its full relative accuracy.  Returns false when x is farther from 1.
template<typename Eng>
inline bool near_one(const typename Eng::Int& N, int q, typename Eng::Int& D, bool& neg) {
	using Int = typename Eng::Int;
	const int top = Eng::msb(N) + q;
	if (top != 0 && top != -1) return false;
	if (q >= 0) return false;                                       // x is the integer 1, handled before
	const Int one = Eng::pow2(static_cast<unsigned>(-q));
	if (N < one) { D = one - N; neg = true; } else { D = N - one; neg = false; }
	return Int(16) * D < one;
}

} // namespace hfloat_kernel

// Natural logarithm of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> log(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	Hfloat special;
	if (hfloat_kernel::log_special(x, special)) return special;
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (hfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			return hfloat_kernel::decide(res, dneg, q - ip, D * F, D * Int(static_cast<long long>(ef)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		const Int V = Eng::log(N, q, neg, err);
		return hfloat_kernel::decide(res, neg, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

// Binary logarithm of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> log2(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	Hfloat special;
	if (hfloat_kernel::log_special(x, special)) return special;
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		hfloat_kernel::strip(N, q);
		if (N == Int(1)) { res = hfloat_kernel::integer_or_range_error<Hfloat>(q); return true; }   // log2(2^q) = q, exactly
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (hfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			const Int F2 = Eng::div(F, Eng::ln2_P());                       // error <= 1.45 ef + 3
			return hfloat_kernel::decide(res, dneg, q - ip, D * F2, D * Int(static_cast<long long>(2 * ef + 3)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		const Int V = Eng::log(N, q, neg, err);
		Int Vs(V);
		Vs <<= static_cast<int>(Eng::Q);
		const Int V2 = Vs / Eng::ln2_Q();                                   // error <= 1.45 err + 2
		return hfloat_kernel::decide(res, neg, -ip, V2, Int(static_cast<long long>(2 * err + 3)), last);
	});
}

// Decimal logarithm of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> log10(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	Hfloat special;
	if (hfloat_kernel::log_special(x, special)) return special;
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		hfloat_kernel::strip(N, q);
		if (q > 0) {                                                        // log10(10^q) = q when N = 5^q
			Int p5(1);
			for (int i = 0; i < q && !(N < p5); ++i) p5 *= Int(5);
			if (p5 == N) { res = Hfloat(q); return true; }
		}
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (hfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			const Int F10 = Eng::div(F, Eng::ln10_P());                     // error <= ef + 2
			return hfloat_kernel::decide(res, dneg, q - ip, D * F10, D * Int(static_cast<long long>(ef + 2)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		const Int V = Eng::log(N, q, neg, err);
		Int Vs(V);
		Vs <<= static_cast<int>(Eng::Q);
		const Int V10 = Vs / Eng::ln10_Q();                                 // error <= err + 2
		return hfloat_kernel::decide(res, neg, -ip, V10, Int(static_cast<long long>(err + 2)), last);
	});
}

// Natural logarithm of 1+x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> log1p(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return Hfloat(0);
	const Hfloat minus_one(-1);
	if (x == minus_one) { errno = ERANGE; return Hfloat(SpecificValue::maxneg); }
	if (x < minus_one) { errno = EDOM; return Hfloat(0); }
	// |x| < 2^-(fbits + 8): 0 < x - log1p(x) < x^2, within a unit of x, so the result is the hfloat
	// next to x toward zero for x > 0 (zero, with ERANGE, from the smallest normal), and x for x < 0
	if (hfloat_kernel::top_bit(x) < -static_cast<int>(Hfloat::fbits) - 8) {
		if (x.isneg()) return hfloat_kernel::tiny_result(x);
		const Hfloat r = hfloat_kernel::step(x, false);
		if (r.iszero()) errno = ERANGE;
		return r;
	}
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		const int ip = static_cast<int>(P);
		const int top = Eng::msb(N) + q;
		if (top <= -5) {                                                    // |x| < 1/16: x F(x), x exact
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(N, q, s, ef);
			return hfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		if (!s && top >= ip) {                                              // x >= 2^P: log(1 + 1/x) < 1 unit
			const Int V = Eng::log(N, q, neg, err);
			return hfloat_kernel::decide(res, false, -ip, V, Int(static_cast<long long>(err + 1)), last);
		}
		// 1 + x, exact: x < 2^P here, and -q <= fbits + 4 since |x| >= 1/16
		Int Y;
		int qy = 0;
		if (q >= 0) {
			bool inexact{ false };
			Y = Eng::shift(N, q, inexact) + Int(1);
		}
		else {
			const Int one = Eng::pow2(static_cast<unsigned>(-q));
			Y = s ? one - N : N + one;                                      // x in (-1, -1/16] or x > 0
			qy = q;
		}
		const Int V = Eng::log(Y, qy, neg, err);
		return hfloat_kernel::decide(res, neg, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

}} // namespace sw::universal
