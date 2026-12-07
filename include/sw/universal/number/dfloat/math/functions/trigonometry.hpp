#pragma once
// trigonometry.hpp: trigonometric functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The trigonometric and inverse trigonometric functions are correctly rounded and decimal-native
// (#2173).  They used to be dfloat(std::f(double(x))): 16 digits and double's range, so decimal128
// 1e30 and 1e30 + 1 had the same sine.  They run in the fixed-point engine of exp and log and round
// once after its Ziv test; the reduction and the series are in math/decimal_trig_kernel.hpp:
//
//   sin, cos, tan   |x| < 0.78 as it is; otherwise |x| = k pi/2 + r on the digits of 2/pi, with r
//                   to P + 12 significant digits however close x lies to a multiple of pi/2
//   atan            |x| < 0.1: x A(x^2), x exact; |x| <= 1: atan(b) + atan(t) with b = i/10;
//                   |x| > 1: pi/2 - atan(1/|x|)
//   asin, acos      with s = sqrt(1 - x^2) from the exact 1 - x^2: atan(|x|/s) below 1/sqrt(2),
//                   pi/2 - atan(s/|x|) above, so acos near 1 is atan(s/|x|) with s tiny and exact
//   atan2           atan of the smaller over the larger magnitude, placed in its quadrant
//
// sin, cos and tan of arguments past the stored digits of 2/pi (es > 12, or a significand wider
// than 1605 digits) return a quiet NaN and set errno to EDOM.  As in the kernel (see ziv), a
// result is correctly rounded unless it lies within about 10^-(2 ndigits + 30) of a rounding
// midpoint, up to 85 digits; from 86 to 194 the second evaluation is capped at max_precision, and
// from 195 a single evaluation is: about 200 correct digits, so a result within
// 10^-(210 - ndigits) of a midpoint can round the wrong way.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>
#include <universal/number/dfloat/math/decimal_trig_kernel.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

enum class trig_function { sine, cosine, tangent };

// sin, cos or tan of a finite, nonzero x
template<typename Dfloat>
inline Dfloat trig(const Dfloat& x, trig_function fn) {
	constexpr unsigned ndigits = Dfloat::ndigits;
	bool outside = false;
	Dfloat r = ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = significand_of<Eng>(x, s, q);
		const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
		bool inexact{ false };
		const bool small = (top <= -2) || (top == -1 && Eng::scale(N, q + 2, inexact) < Int(78));
		Int R(N);
		int qR = q;
		unsigned long long eR = 0;
		unsigned quadrant = 0;
		bool rneg = false;
		if (!small && !reduce_pi_half<P, ndigits>(N, q, quadrant, rneg, R, qR, eR)) {
			outside = true;
			res = quiet_nan<Dfloat>();
			return true;
		}
		Int Sf, C;
		unsigned long long eS{ 0 }, eC{ 0 };
		sin_cos_series<Eng>(R, qR, Sf, eS, C, eC);
		const Int eRi(static_cast<long long>(eR));
		// sin r = R Sf 10^(qR - P); cos r = C 10^-P
		auto sin_r = [&](bool neg) {
			return decide(res, neg, qR - ip, R * Sf, R * Int(static_cast<long long>(eS)) + eRi * Eng::S(), last);
		};
		auto cos_r = [&](bool neg) {
			return decide(res, neg, -ip, C, Int(static_cast<long long>(eC)), last);
		};
		switch (fn) {
		case trig_function::sine:
			switch (quadrant) {
			case 0:  return sin_r(rneg != s);
			case 1:  return cos_r(s);
			case 2:  return sin_r(!rneg != s);
			default: return cos_r(!s);
			}
		case trig_function::cosine:
			switch (quadrant) {
			case 0:  return cos_r(false);
			case 1:  return sin_r(!rneg);
			case 2:  return cos_r(true);
			default: return sin_r(rneg);
			}
		default:
			break;
		}
		// tangent: tan r after an even quadrant, -cot r after an odd one
		const unsigned long long eT = 2 * (eS + eC) + 1;
		if ((quadrant & 1u) == 0) {
			const Int Tf = Eng::div(Sf, C);                         // tan r / r, <= 1.28
			return decide(res, rneg != s, qR - ip, R * Tf, R * Int(static_cast<long long>(eT)) + Int(2) * eRi * Eng::S(), last);
		}
		const Int W = Eng::div(C, Sf);                              // r cot r, in [0.78, 1.12]
		const unsigned m = Eng::count_digits(R) + 2;
		const Int V = (W * Eng::p10(m)) / R;                        // cot r = V 10^(-P - qR - m)
		const Int err = (V * Int(static_cast<long long>(eT))) / W + (V * eRi) / R + Int(3);
		return decide(res, !rneg != s, -ip - qR - static_cast<int>(m), V, err, last);
	});
	if (outside) errno = EDOM;
	return r;
}

// k pi/4 for k = 1..4, correctly rounded
template<typename Dfloat>
inline Dfloat quarter_pi_multiple(bool neg, unsigned k) {
	return ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = engine<P, Dfloat::ndigits>;
		using Int = typename Eng::Int;
		return decide(res, neg, -static_cast<int>(P), (pi_half_P<Eng>() * Int(static_cast<long long>(k))) / Int(2), Int(static_cast<long long>(k + 1)), last);
	});
}

// z = (Nn 10^qn) / (Nd 10^qd) as Z 10^qz, Z of P + 12 digits with an error of 3 units; exact when
// no digit was dropped
template<typename Eng>
inline typename Eng::Int ratio(const typename Eng::Int& Nn, int qn, const typename Eng::Int& Nd, int qd, int& qz, bool& exact) {
	using Int = typename Eng::Int;
	const int G = static_cast<int>(Eng::Q) + 5 + static_cast<int>(Eng::count_digits(Nd)) - static_cast<int>(Eng::count_digits(Nn));
	bool inexact{ false };
	const Int M = Eng::scale(Nn, G, inexact);
	const Int Z = M / Nd;
	exact = !inexact && (M % Nd).iszero();
	qz = qn - qd - G;
	return Z;
}

// For x = N 10^q, 0.1 <= x < 1, s = sqrt(1 - x^2): atan(x/s) when x <= 1/sqrt(2) (big = false),
// atan(s/x) when x > 1/sqrt(2) (big = true), as V 10^e with an error of err units.  1 - x^2 is
// exact, (10^2m - N^2) 10^-2m, and its root keeps P + 12 digits as x nears 1.
template<typename Eng>
inline typename Eng::Int asin_atan(const typename Eng::Int& N, int q, bool& big, int& e, typename Eng::Int& err) {
	using Int = typename Eng::Int;
	const unsigned m = static_cast<unsigned>(-q);
	const Int one = Eng::p10(2 * m);
	const Int N2 = N * N;
	const Int Dn = one - N2;
	big = (one < Int(2) * N2);
	int u = 2 * (static_cast<int>(Eng::Q) + 5) - static_cast<int>(Eng::count_digits(Dn));
	if (u & 1) ++u;
	bool inexact{ false };
	const Int radicand = Eng::scale(Dn, u, inexact);
	const Int root = isqrt(radicand);                               // s = root 10^qs, error <= 2
	const bool rootExact = !inexact && root * root == radicand;
	const int qs = -(u / 2) - static_cast<int>(m);
	int qz{ 0 };
	bool exact{ false };
	const Int Z = big ? ratio<Eng>(root, qs, N, q, qz, exact) : ratio<Eng>(N, q, root, qs, qz, exact);
	const unsigned long long eZ = static_cast<unsigned long long>(static_cast<long long>((Int(2) * Z) / root)) + 3;
	return atan_ratio<Eng>(Z, qz, eZ, exact && rootExact, e, err);
}

// the factor F with asin(x) = x F, for |x| < 0.1: the sum of u_n / (2n + 1),
// u_n = u_{n-1} x^2 (2n - 1) / (2n)
template<typename Eng>
inline typename Eng::Int asin_factor(const typename Eng::Int& N, int q, unsigned long long& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q) - 7, inexact);
	const Int X2 = Eng::mul(X, X);
	Int F(Eng::S()), u(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		u = (u * X2 * Int(2 * n - 1)) / (Eng::S() * Int(2 * n));
		const Int term = u / Int(2 * n + 1);
		if (term.iszero()) break;
		F += term;
		++nterms;
	}
	err = 3 * nterms + 4;
	return F;
}

// is |x| = N 10^q exactly 1?
template<typename Eng>
inline bool is_unit(const typename Eng::Int& N, int q) {
	return q <= 0 && static_cast<unsigned>(-q) <= Eng::digits && N == Eng::p10(static_cast<unsigned>(-q));
}

// |x| > 1?
template<typename Eng>
inline bool above_unit(const typename Eng::Int& N, int q) {
	const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
	return top >= 1 || (top == 0 && !is_unit<Eng>(N, q));
}

} // namespace dfloat_kernel

// sine of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> sin(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }
	if (x.iszero()) return x;
	return dfloat_kernel::trig(x, dfloat_kernel::trig_function::sine);
}

// cosine of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> cos(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }
	if (x.iszero()) return Dfloat(1);
	return dfloat_kernel::trig(x, dfloat_kernel::trig_function::cosine);
}

// tangent of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tan(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }
	if (x.iszero()) return x;
	return dfloat_kernel::trig(x, dfloat_kernel::trig_function::tangent);
}

// arc sine
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> asin(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return x;
	bool domain = x.isinf();
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		if (domain) { res = dfloat_kernel::quiet_nan<Dfloat>(); return true; }
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::above_unit<Eng>(N, q)) { domain = true; res = dfloat_kernel::quiet_nan<Dfloat>(); return true; }
		if (dfloat_kernel::is_unit<Eng>(N, q)) return dfloat_kernel::decide(res, s, -ip, dfloat_kernel::pi_half_P<Eng>(), Int(1), last);
		if (q + static_cast<int>(Eng::count_digits(N)) - 1 <= -2) {      // |x| < 0.1: x F(x)
			unsigned long long ef{ 0 };
			const Int F = dfloat_kernel::asin_factor<Eng>(N, q, ef);
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		bool big{ false };
		int e{ 0 };
		Int err;
		Int V = dfloat_kernel::asin_atan<Eng>(N, q, big, e, err);
		if (big) {                                                          // pi/2 - atan(s/|x|)
			V = dfloat_kernel::pi_half_P<Eng>() - dfloat_kernel::to_fixed<Eng>(V, e, err);
			e = -ip;
			err += Int(1);
		}
		return dfloat_kernel::decide(res, s, e, V, err, last);
	});
	if (domain) errno = EDOM;
	return r;
}

// arc cosine
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> acos(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return dfloat_kernel::quarter_pi_multiple<Dfloat>(false, 2);
	if (x == Dfloat(1)) return Dfloat(0);
	bool domain = x.isinf();
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		if (domain) { res = dfloat_kernel::quiet_nan<Dfloat>(); return true; }
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::above_unit<Eng>(N, q)) { domain = true; res = dfloat_kernel::quiet_nan<Dfloat>(); return true; }
		const Int& pih = dfloat_kernel::pi_half_P<Eng>();
		if (dfloat_kernel::is_unit<Eng>(N, q)) return dfloat_kernel::decide(res, false, -ip, Int(2) * pih, Int(3), last);   // acos(-1) = pi
		if (q + static_cast<int>(Eng::count_digits(N)) - 1 <= -2) {      // |x| < 0.1: pi/2 -+ asin|x|
			unsigned long long ef{ 0 };
			const Int F = dfloat_kernel::asin_factor<Eng>(N, q, ef);
			Int err = N * Int(static_cast<long long>(ef));
			const Int A = dfloat_kernel::to_fixed<Eng>(N * F, q - ip, err);
			return dfloat_kernel::decide(res, false, -ip, s ? pih + A : pih - A, err + Int(1), last);
		}
		bool big{ false };
		int e{ 0 };
		Int err;
		Int V = dfloat_kernel::asin_atan<Eng>(N, q, big, e, err);
		if (!big) {                                                         // acos|x| = pi/2 - atan(|x|/s)
			V = pih - dfloat_kernel::to_fixed<Eng>(V, e, err);
			e = -ip;
			err += Int(1);
		}
		if (s) {                                                            // acos(x) = pi - acos|x|
			if (big) { V = dfloat_kernel::to_fixed<Eng>(V, e, err); e = -ip; }
			V = Int(2) * pih - V;
			err += Int(2);
		}
		return dfloat_kernel::decide(res, false, e, V, err, last);
	});
	if (domain) errno = EDOM;
	return r;
}

// arc tangent
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atan(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return x;
	if (x.isinf()) return dfloat_kernel::quarter_pi_multiple<Dfloat>(x.isneg(), 2);
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
		if (top <= -2) {                                                    // |x| < 0.1: x A(x^2)
			unsigned long long ea{ 0 };
			const Int A = dfloat_kernel::atan_factor<Eng>(N, q, ea);
			return dfloat_kernel::decide(res, s, q - ip, N * A, N * Int(static_cast<long long>(ea)), last);
		}
		unsigned long long ea{ 0 };
		if (!dfloat_kernel::above_unit<Eng>(N, q)) {                        // 0.1 <= |x| <= 1
			bool inexact{ false };
			const Int Y = Eng::scale(N, q + ip, inexact);
			const Int V = dfloat_kernel::atan_fixed<Eng>(Y, inexact ? 1 : 0, ea);
			return dfloat_kernel::decide(res, s, -ip, V, Int(static_cast<long long>(ea)), last);
		}
		// |x| > 1: pi/2 - atan(1/|x|); 1/|x| is below a unit once |x| >= 10^(P + 1)
		const Int Y = (top >= ip + 1) ? Int(0) : Eng::p10(static_cast<unsigned>(ip - q)) / N;
		const Int A = dfloat_kernel::atan_fixed<Eng>(Y, 1, ea);
		return dfloat_kernel::decide(res, s, -ip, dfloat_kernel::pi_half_P<Eng>() - A, Int(static_cast<long long>(ea + 1)), last);
	});
}

// arc tangent with two parameters: the angle of the point (x, y)
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atan2(dfloat<ndigits, es, Encoding, bt> y, dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan() || y.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	const bool sy = y.isneg();
	const bool xneg = x.isneg();
	if (y.iszero()) return xneg ? dfloat_kernel::quarter_pi_multiple<Dfloat>(sy, 4) : y;
	if (y.isinf()) {
		if (x.isinf()) return dfloat_kernel::quarter_pi_multiple<Dfloat>(sy, xneg ? 3 : 1);
		return dfloat_kernel::quarter_pi_multiple<Dfloat>(sy, 2);
	}
	if (x.isinf()) {
		if (xneg) return dfloat_kernel::quarter_pi_multiple<Dfloat>(sy, 4);
		return sy ? -Dfloat(0) : Dfloat(0);
	}
	if (x.iszero()) return dfloat_kernel::quarter_pi_multiple<Dfloat>(sy, 2);
	const bool steep = abs(x) < abs(y);                                     // |y| > |x|
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int qx{ 0 }, qy{ 0 };
		const Int Nx = dfloat_kernel::significand_of<Eng>(x, s, qx);
		const Int Ny = dfloat_kernel::significand_of<Eng>(y, s, qy);
		int qz{ 0 };
		bool exact{ false };
		const Int Z = steep ? dfloat_kernel::ratio<Eng>(Nx, qx, Ny, qy, qz, exact) : dfloat_kernel::ratio<Eng>(Ny, qy, Nx, qx, qz, exact);
		int e{ 0 };
		Int err;
		Int V = dfloat_kernel::atan_ratio<Eng>(Z, qz, 3, exact, e, err);           // atan of the smaller over the larger
		if (!steep && !xneg) return dfloat_kernel::decide(res, sy, e, V, err, last);
		const Int& pih = dfloat_kernel::pi_half_P<Eng>();
		const Int A = dfloat_kernel::to_fixed<Eng>(V, e, err);
		if (!steep) V = Int(2) * pih - A;                                   // pi - atan(|y|/|x|)
		else V = xneg ? pih + A : pih - A;                                  // pi/2 +- atan(|x|/|y|)
		return dfloat_kernel::decide(res, sy, -ip, V, err + Int(2), last);
	});
	if (r.iszero()) errno = ERANGE;
	return r;
}

}} // namespace sw::universal
