#pragma once
// hyperbolic.hpp: hyperbolic functions for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Correctly rounded for every input (correctly_rounded.hpp), in every configuration whose
// range fits the quad-double engine, |scale| <= 600, and in efloat past it
// (efloat_engine.hpp, #2336).
//
// sinh and cosh saturate beyond the range.  acosh is NaR below 1, and atanh is NaR outside
// (-1, 1), with poles at +/-1.  Near 0 and 1, where the textbook formulas cancel, the
// kernels use expm1 and log1p forms (qd_kernels.hpp).  Each has a dd stage before qd (#2316).
#include <cmath>
#include <universal/number/bposit/math/qd_kernels.hpp>

namespace sw { namespace universal {

namespace bposit_math {

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> sinh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::sinh(wide::argument(x, W)); }, wide::Saturation::overflow); }
	else {
		if (x.isnar() || x.iszero()) return x;
		if (above_range<BP>(std::fabs(double(x)) * 1.4426950408889634)) return BP(x.isneg() ? SpecificValue::maxneg : SpecificValue::maxpos);
		return evaluate_dd<E>(x, [](double v) { return std::sinh(v); }, [](const dd& xd) { return sinh_dd(xd); }, [](const qd& xq) { return sinh_qd(xq); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> cosh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::cosh(wide::argument(x, W)); }, wide::Saturation::overflow); }
	else {
		if (x.isnar()) return x;
		if (above_range<BP>(std::fabs(double(x)) * 1.4426950408889634)) return BP(SpecificValue::maxpos);
		return evaluate_dd<E>(x, [](double v) { return std::cosh(v); }, [](const dd& xd) { return cosh_dd(xd); }, [](const qd& xq) { return cosh_qd(xq); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> tanh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::tanh(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		return evaluate_dd<E>(x, [](double v) { return std::tanh(v); }, [](const dd& xd) { return tanh_dd(xd); }, [](const qd& xq) { return tanh_qd(xq); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> asinh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::asinh(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		return evaluate_dd<E>(x, [](double v) { return std::asinh(v); }, [](const dd& xd) { return asinh_dd(xd); }, [](const qd& xq) { return asinh_qd(xq); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> acosh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::acosh(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x < BP(1)) return BP(SpecificValue::nar);
		if (x == BP(1)) return BP(0);
		return evaluate_dd<E>(x, [](double v) { return std::acosh(v); }, [&](const dd&) { return acosh_dd(x); }, [&](const qd&) { return acosh_kernel(x); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atanh(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::atanh(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || !(abs(x) < BP(1))) return BP(SpecificValue::nar);
		if (x.iszero()) return x;
		return evaluate_dd<E>(x, [](double v) { return std::atanh(v); }, [&](const dd&) { return atanh_dd(x); }, [&](const qd&) { return atanh_kernel(x); });
	}
}

} // namespace bposit_math

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> sinh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::sinh<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> cosh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::cosh<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> tanh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::tanh<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> asinh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::asinh<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> acosh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::acosh<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atanh(const bposit<nbits, rs, es, bt>& x) { return bposit_math::atanh<bposit_math::engine::libm_then_qd>(x); }

}} // namespace sw::universal
