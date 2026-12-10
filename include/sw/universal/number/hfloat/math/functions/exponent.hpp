#pragma once
// exponent.hpp: exponent functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// exp, exp2, exp10 and expm1 are hex-native (#2167): the exact result truncated to ndigits hex
// digits, as every HFP result is. They used to be hfloat(std::f(double(x))), 53 bits at most. The
// kernels are in math/hex_kernel.hpp. HFP has no infinity: a result past maxpos saturates to it,
// and one below the smallest normal is zero, both with errno = ERANGE.
#include <cerrno>
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// |x| past which the result is out of range: 16^emax overflows and 16^(emin - 1) underflows,
// times 4 ln(2) < 2.78 for exp (4 for exp2, 4 log10(2) < 1.21 for exp10), with a margin of 2
template<typename Hfloat>
constexpr long long exp_limit(long long num, long long den) {
	const long long hi = static_cast<long long>(Hfloat::emax);
	const long long lo = 1 - static_cast<long long>(Hfloat::emin);
	return ((hi > lo ? hi : lo) + 2) * num / den + 1;
}

// the out-of-range result: maxpos for a large positive argument, zero for a large negative one
template<typename Hfloat>
inline Hfloat exp_out_of_range(bool negative) {
	errno = ERANGE;
	return negative ? Hfloat(0) : Hfloat(SpecificValue::maxpos);
}

// is x = N 2^q with |x| >= limit?
template<typename Eng>
inline bool past_limit(const typename Eng::Int& N, int q, long long limit) {
	using Int = typename Eng::Int;
	const int top = Eng::msb(N) + q;
	if (top >= 62) return true;
	if (top < 0) return false;
	bool inexact{ false };
	const Int X = Eng::shift(N, q, inexact);                        // the integer part of |x|
	return !(X < Int(limit));
}

// |x| < 2^-(fbits + 8): exp(x), exp2(x) and exp10(x) lie within 2.31 |x| of 1, closer than a unit
// on either side, so the result is 1 for x > 0 and the hfloat just below 1 for x < 0
template<typename Hfloat>
inline bool exp_near_zero(const Hfloat& x, Hfloat& r) {
	if (top_bit(x) >= -static_cast<int>(Hfloat::fbits) - 8) return false;
	r = one_or_range_error<Hfloat>(x.isneg());   // just below 1 for a negative x (#2204)
	return true;
}

} // namespace hfloat_kernel

// Base-e exponential function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> exp(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	Hfloat tiny;
	if (hfloat_kernel::exp_near_zero(x, tiny)) return tiny;
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(278, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (hfloat_kernel::past_limit<Eng>(N, q, limit)) { res = hfloat_kernel::exp_out_of_range<Hfloat>(s); return true; }
		bool inexact{ false };
		const Int A = Eng::shift(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, inexact ? 1 : 0, k, err);
		return hfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
}

// Base-2 exponential function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> exp2(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	Hfloat tiny;
	if (hfloat_kernel::exp_near_zero(x, tiny)) return tiny;
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(4, 1);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (hfloat_kernel::past_limit<Eng>(N, q, limit)) { res = hfloat_kernel::exp_out_of_range<Hfloat>(s); return true; }
		hfloat_kernel::strip(N, q);
		if (q >= 0) {                                                       // an integer j: 2^j is exact
			bool inexact{ false };
			const int j = static_cast<int>(static_cast<long long>(Eng::shift(N, q, inexact)));
			res = hfloat_kernel::chop<Hfloat>(false, s ? -j : j, Int(1));
			return true;
		}
		bool inexact{ false };
		const Int X = Eng::shift(N, q + static_cast<int>(Eng::Q), inexact);  // |x|: error <= 1
		Int A = X * Eng::ln2_Q();
		A >>= static_cast<int>(Eng::Q);                                     // |x| ln(2)
		Int xi(X);
		xi >>= static_cast<int>(Eng::Q);
		const unsigned long long eA = 2 * static_cast<unsigned long long>(static_cast<long long>(xi)) + 4;
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, eA, k, err);
		return hfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
}

// Base-10 exponential function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> exp10(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	Hfloat tiny;
	if (hfloat_kernel::exp_near_zero(x, tiny)) return tiny;
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(121, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (hfloat_kernel::past_limit<Eng>(N, q, limit)) { res = hfloat_kernel::exp_out_of_range<Hfloat>(s); return true; }
		hfloat_kernel::strip(N, q);
		if (q >= 0 && !s) {
			// a positive integer j: 10^j = 5^j 2^j is exact. 5^j has 2.33 j bits, and j is below the
			// range limit, so it fits the engine's integer whenever the result can be in range.
			bool inexact{ false };
			const long long j = static_cast<long long>(Eng::shift(N, q, inexact));
			if (7 * j / 3 + 4 < static_cast<long long>(Eng::nbits)) {
				Int V(1);
				for (long long i = 0; i < j; ++i) V *= Int(5);
				res = hfloat_kernel::chop<Hfloat>(false, static_cast<int>(j), V);
				return true;
			}
		}
		// 10^-j is not a dyadic rational, nor 10^x for a non-integer x, so neither lies on a boundary
		bool inexact{ false };
		const Int X = Eng::shift(N, q + static_cast<int>(Eng::Q), inexact);  // |x|: error <= 1
		Int A = X * Eng::ln10_Q();
		A >>= static_cast<int>(Eng::Q);                                     // |x| ln(10)
		Int xi(X);
		xi >>= static_cast<int>(Eng::Q);
		const unsigned long long eA = 2 * static_cast<unsigned long long>(static_cast<long long>(xi)) + 6;
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, eA, k, err);
		return hfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
}

// Base-e exponential function exp(x)-1
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> expm1(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return Hfloat(0);
	// |x| < 2^-(fbits + 8): 0 < expm1(x) - x < x^2, within a unit of x, so the result is x for x > 0
	// and the hfloat next to x toward zero for x < 0 (zero, with ERANGE, from the smallest normal)
	if (hfloat_kernel::top_bit(x) < -static_cast<int>(Hfloat::fbits) - 8) {
		if (!x.isneg()) return hfloat_kernel::tiny_result(x);
		const Hfloat r = hfloat_kernel::step(x, false);
		if (r.iszero()) errno = ERANGE;
		return r;
	}
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(278, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = Eng::msb(N) + q;
		if (top <= -5) {                                                    // |x| < 1/16: x G(x), x exact
			unsigned long long eg{ 0 };
			const Int G = Eng::expm1_factor(N, q, s, eg);
			return hfloat_kernel::decide(res, s, q - static_cast<int>(P), N * G, N * Int(static_cast<long long>(eg)), last);
		}
		const int ip = static_cast<int>(P);
		if (!s && hfloat_kernel::past_limit<Eng>(N, q, limit)) { res = hfloat_kernel::exp_out_of_range<Hfloat>(false); return true; }
		// The range limit says nothing about a unit of 1: hfloat<80,7> has 320 fraction bits, and
		// exp(-200) ~= 2^-288.5 still shows in them. A negative x goes to the kernel, whose
		// k < -fbits branch answers when exp(x) is below a unit; only |x| >= 2^62, past the engine's
		// argument range and past any fbits ln(2), is answered here.
		if (s && top >= 62) { res = hfloat_kernel::chop<Hfloat>(true, -ip, Eng::S() - Int(1)); return true; }
		bool inexact{ false };
		const Int A = Eng::shift(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, inexact ? 1 : 0, k, err);     // exp(x) = E 2^(k - P)
		if (!s) {                                                           // k >= 0
			if (k <= ip) return hfloat_kernel::decide(res, false, static_cast<int>(k) - ip, E - Eng::pow2(static_cast<unsigned>(ip - k)), Int(static_cast<long long>(err)), last);
			return hfloat_kernel::decide(res, false, static_cast<int>(k) - ip, E, Int(static_cast<long long>(err + 1)), last);
		}
		// exp(x) < 1.42 2^k <= 2^-fbits: the result lies within a unit below 1 in magnitude, and
		// truncates to the hfloat just above -1 (a value of 1 - exp(x) at P bits could not be
		// told from 1)
		if (k < -static_cast<long long>(Hfloat::fbits)) { res = hfloat_kernel::chop<Hfloat>(true, -ip, Eng::S() - Int(1)); return true; }
		// x <= -1/16, -fbits <= k <= 0: expm1(x) = exp(x) - 1 in (-1, -0.06], in units of 2^-P
		Int Ep(E);
		Ep >>= static_cast<int>(-k);
		// err / 2^-k, rounded up, plus the unit the shift of E drops: floor + 2 covers both, also when
		// -k reaches 64 or more (fbits is 112 for hfp128) and the shifted error reads 0
		const unsigned long long eE = ((-k < 64) ? (err >> -k) : 0) + 2;
		return hfloat_kernel::decide(res, true, -ip, Eng::S() - Ep, Int(static_cast<long long>(eE)), last);
	});
}

}} // namespace sw::universal
