#pragma once
// conversion.hpp: a valid as an ordered interval<Real>
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <limits>
#include <universal/number/interval/core.hpp>
#include <universal/number/valid/core.hpp>

namespace sw {
namespace universal {

// The ordered interval<Real> that encloses a valid, its ends rounded outward. A valid that wraps
// through +-inf has no ordered equivalent: it gives the whole line (-inf, inf), which still
// encloses it (the user's decision on #2001). NaR and the empty set give the NaN interval, which
// is interval's empty set, so Real must have a quiet NaN: an integral Real would turn them into
// the point [0, 0], and is rejected at compile time.
template<typename Real, unsigned nbits, unsigned es, typename bt>
interval<Real> to_interval(const valid<nbits, es, bt>& v) noexcept {
	static_assert(std::numeric_limits<Real>::has_quiet_NaN,
	              "to_interval<Real>: Real must represent NaN, the interval of the empty set and of NaR");
	interval<Real> r;
	r.setlo(v.template lower<Real>());
	r.sethi(v.template upper<Real>());
	return r;
}

}
}  // namespace sw
