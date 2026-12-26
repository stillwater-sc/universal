// logarithm.hpp: logarithm functions for takums
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/takum_log_domain.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> log(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::log(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::log(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return log(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> log2(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::log2(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::log2(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return log2(takum_math::argument(x, W)); });
}

// Decimal (base-10) logarithm
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> log10(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::log10(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::log10(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return log10(takum_math::argument(x, W)); });
}

// log(1 + x), more accurate near zero
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> log1p(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::log1p(x)) return *far;
	}
    return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::log1p(takum_wide_range::libm_argument(x)); },
        [&](unsigned W) { return log1p(takum_math::argument(x, W)); });
}

// ---------------------------------------------------------------------------
// takum_log
// ---------------------------------------------------------------------------

// |x| == sqrt(e)^l == e^(l/2), so the natural logarithm of the magnitude is
// exactly l/2 and no libm call is needed to OBTAIN it.
//
// It is worth being precise about what that saves, because a logarithmic format
// invites overclaiming: extracting the logarithm is free, but expressing the
// answer back as a takum_log needs l' == 2*ln(l/2), which is another logarithm.
// So this replaces two transcendental evaluations with one, and drops a rounding
// -- a real but bounded gain, not the free lunch the representation suggests.
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> log(const takum_log<nbits, rbits, bt>& x) {
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar() || x.sign() || x.iszero()) { result.setnar(); return result; }   // a negative, or log(0) = -inf
	const takum_log_value l = to_log_value(x);
	if (l.c == 0 && l.N == 0) return TL(0.0);       // x == 1
	// the value is (l/2), exact up to the constant; its log value is 2 ln of that (#2286)
	const bool negative = l.c < 0;
	return lm::evaluate<TL>(negative,
		[&] { return 2.0 * std::log(std::fabs(0.5 * to_double(l))); },
		[&](unsigned W) { lm::E h = ldexp(lm::exact_l(l, W), -1); return ldexp(log(abs(h)), 1); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> log2(const takum_log<nbits, rbits, bt>& x) {
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar() || x.sign() || x.iszero()) { result.setnar(); return result; }   // a negative, or log(0) = -inf
	const takum_log_value l = to_log_value(x);
	if (l.c == 0 && l.N == 0) return TL(0.0);       // x == 1
	// the value is (l/2) / ln2, exact up to the constant; its log value is 2 ln of that (#2286)
	const bool negative = l.c < 0;
	return lm::evaluate<TL>(negative,
		[&] { return 2.0 * std::log(std::fabs(0.5 * to_double(l) / 0.6931471805599453)); },
		[&](unsigned W) { lm::E h = ldexp(lm::exact_l(l, W), -1); return ldexp(log(abs(h / lm::ln_of(2, h))), 1); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> log10(const takum_log<nbits, rbits, bt>& x) {
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar() || x.sign() || x.iszero()) { result.setnar(); return result; }   // a negative, or log(0) = -inf
	const takum_log_value l = to_log_value(x);
	if (l.c == 0 && l.N == 0) return TL(0.0);       // x == 1
	// the value is (l/2) / ln10, exact up to the constant; its log value is 2 ln of that (#2286)
	const bool negative = l.c < 0;
	return lm::evaluate<TL>(negative,
		[&] { return 2.0 * std::log(std::fabs(0.5 * to_double(l) / 2.302585092994046)); },
		[&](unsigned W) { lm::E h = ldexp(lm::exact_l(l, W), -1); return ldexp(log(abs(h / lm::ln_of(10, h))), 1); });
}

// log(1 + x) has no logarithmic-domain shortcut: the addition happens in the
// linear domain, which is the operation this representation is worst at.
template<unsigned nbits, unsigned rbits, typename bt>
takum_log<nbits, rbits, bt> log1p(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::log1p(x)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (x.iszero()) return x;                       // log1p(0) == 0
	const takum_log_value l = to_log_value(x);
	const bool negative = x.sign();
	if (negative && (l.c >= 0)) { result.setnar(); return result; }   // x <= -1: -inf or no real value
	// the result has the argument's sign, and its log value is 2 ln|log1p(v)| (#2286). Close to -1,
	// 1 + v cancels: there 1 + v = 1 - e^(l/2) = -expm1(l/2), which keeps its relative accuracy.
	const bool near_minus_one = negative && l.c >= -2;
	return lm::evaluate<TL>(negative,
		[&] {
			const double h = 0.5 * to_double(l);
			const double r = near_minus_one ? std::log(-std::expm1(h)) : std::log1p(negative ? -std::exp(h) : std::exp(h));
			return 2.0 * std::log(std::fabs(r)); },
		[&](unsigned W) {
			lm::E h = ldexp(lm::exact_l(l, W), -1);
			lm::E r = near_minus_one ? log(-expm1(h)) : log1p(negative ? -exp(h) : exp(h));
			return ldexp(log(abs(r)), 1); });
}

}} // namespace sw::universal
