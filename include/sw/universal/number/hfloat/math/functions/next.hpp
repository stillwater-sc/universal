#pragma once
// next.hpp: nextafter for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal {

/*
Parameters
	x  Base value.
	t  Value toward which the return value is approximated.
If both parameters compare equal, the function returns t.

Return Value
	The next representable value after x in the direction of t.

	hfloat has no infinity or NaN encodings, so a step past maxpos stays at
	maxpos, and a step below the smallest normal is zero (no subnormals).

	This was ++x / --x, which add and subtract 1.0, not one unit in the last
	hex digit (#2167).
*/
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> nextafter(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> target) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x == target) return target;
	if (x.iszero()) return (x < target) ? Hfloat(SpecificValue::minpos) : Hfloat(SpecificValue::minneg);
	const bool away = (x < target) != x.isneg();                    // a step up in magnitude
	return hfloat_kernel::step(x, away);
}

}} // namespace sw::universal
