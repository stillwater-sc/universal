#pragma once
// next.hpp: nextafter function for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// In decimal (#2166): this used to step a double, which is not a step of the decimal format.
// The neighbour is now the dfloat's own next representable value.

#include <cerrno>

namespace sw { namespace universal {

// nextafter: returns the next representable value of x in the direction of target
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> nextafter(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> target) {
	if (x.isnan()) return x;
	if (target.isnan()) return target;
	if (x == target) return target;
	// from an infinity toward any other value: the finite extreme of the same sign
	if (x.isinf()) return x.isneg() ? dfloat<ndigits, es, Encoding, bt>(SpecificValue::maxneg) : dfloat<ndigits, es, Encoding, bt>(SpecificValue::maxpos);
	// stepping to zero keeps the sign of x: nextafter(-minpos, 0) is -0 (operator++ gives -0 there)
	const dfloat<ndigits, es, Encoding, bt> r = (x < target) ? ++x : --x;
	if (r.isinf()) errno = ERANGE;   // a finite x stepped past maxpos overflows (C99 7.12.11.3, #2204)
	return r;
}

}} // namespace sw::universal
