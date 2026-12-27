// exponent.hpp: exponent functions for takums
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cstdint>       // std::int64_t
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/saturate.hpp>
#include <universal/number/takum/math/takum_log_domain.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> exp(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::exp(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::exp(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return exp(takum_math::argument(x, W)); }, takum_math::Saturation::both);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> exp2(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::exp2(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::exp2(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return exp2(takum_math::argument(x, W)); }, takum_math::Saturation::both);
}

// Base-10 exponential: 10^x
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> exp10(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::exp10(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(10.0, takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return exp10(takum_math::argument(x, W)); }, takum_math::Saturation::both);
}

// exp(x) - 1, more accurate near zero
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> expm1(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::expm1(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::expm1(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return expm1(takum_math::argument(x, W)); }, takum_math::Saturation::overflow);
}

// ---------------------------------------------------------------------------
// takum_log
// ---------------------------------------------------------------------------

// exp is the mirror of log: |e^x| == sqrt(e)^(2x), so once x is known as a real
// the result's logarithmic value is just 2x and the encoding is direct.  That
// removes the logarithm the generic conversion would otherwise perform, but the
// argument still has to be evaluated, so this saves one transcendental rather
// than both.  See the note in logarithm.hpp.
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> exp(const takum_log<nbits, rbits, bt>& x) {
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (x.iszero()) return TL(1.0);                 // e^0 == 1
	// the result's log value is 2x: the argument's value, e^(l/2), is the one transcendental (#2286)
	const double s = x.sign() ? -2.0 : 2.0;
	return lm::evaluate<TL>(false,
		[&] { return s * std::exp(0.5 * lm::l_double(x)); },
		[&](unsigned W) { takum_log_math::E m = lm::magnitude(x, W); return x.sign() ? -ldexp(m, 1) : ldexp(m, 1); });
}

// 2^x == sqrt(e)^(2 x ln2)
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> exp2(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::exp2(x)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (x.iszero()) return TL(1.0);
	// 2^x == sqrt(e)^(2 x ln2): the result's log value is 2 ln2 times the argument's value (#2286)
	const double s = x.sign() ? -2.0 : 2.0;
	return lm::evaluate<TL>(false,
		[&] { return s * 0.6931471805599453 * std::exp(0.5 * lm::l_double(x)); },
		[&](unsigned W) { takum_log_math::E m = lm::magnitude(x, W); takum_log_math::E L = ldexp(m * lm::ln_of(2, m), 1); return x.sign() ? -L : L; });
}

// 10^x
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> exp10(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::exp10(x)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (x.iszero()) return TL(1.0);
	// 10^x == sqrt(e)^(2 x ln10): the result's log value is 2 ln10 times the argument's value (#2286)
	const double s = x.sign() ? -2.0 : 2.0;
	return lm::evaluate<TL>(false,
		[&] { return s * 2.302585092994046 * std::exp(0.5 * lm::l_double(x)); },
		[&](unsigned W) { takum_log_math::E m = lm::magnitude(x, W); takum_log_math::E L = ldexp(m * lm::ln_of(10, m), 1); return x.sign() ? -L : L; });
}

// exp(x) - 1: the subtraction is a linear-domain operation, so no shortcut.
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> expm1(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::expm1(x)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (x.iszero()) return x;                       // e^0 - 1 == 0
	// the result has the argument's sign, and its log value is 2 ln|e^v - 1| (#2286)
	const bool negative = x.sign();
	return lm::evaluate<TL>(negative,
		[&] { const double v = std::exp(0.5 * lm::l_double(x)); return 2.0 * std::log(std::fabs(std::expm1(negative ? -v : v))); },
		[&](unsigned W) { takum_log_math::E v = lm::magnitude(x, W); if (negative) v = -v; return ldexp(log(abs(expm1(v))), 1); });
}

}} // namespace sw::universal
