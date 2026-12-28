#pragma once
// iostream.hpp: stream insertion and extraction for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

namespace sw { namespace universal {

// prints the value, through long double; NaR prints as "nar"
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::ostream& operator<<(std::ostream& ostr, const bposit<nbits, rs, es, bt>& v) {
	if (v.isnar()) return ostr << "nar";
	return ostr << static_cast<long double>(v);
}

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::istream& operator>>(std::istream& istr, bposit<nbits, rs, es, bt>& v) {
	std::string txt;
	istr >> txt;
	if (txt == "nar" || txt == "NaR") { v.setnar(); return istr; }
	// strtold rather than std::stold, which reports a bad token by throwing: this extractor
	// must also build with exceptions disabled (#1925)
	const char* first = txt.c_str();
	char* last = nullptr;
	errno = 0;
	long double value = std::strtold(first, &last);
	if (last == first) { istr.setstate(std::ios::failbit); return istr; }
	// Past long double's range strtold reports ERANGE. A b-posit saturates, as its conversions do
	// (#2336): an overflow (+-HUGE_VALL, which would convert to NaR) is +-maxpos, and a nonzero
	// literal that underflowed to 0 is +-minpos. A configuration whose range exceeds long double's
	// (bposit<64,4,20>) saturates at long double's limits, not its own.
	if (errno == ERANGE && std::isinf(value)) v = std::signbit(value) ? SpecificValue::maxneg : SpecificValue::maxpos;
	else if (errno == ERANGE && value == 0.0l) v = std::signbit(value) ? SpecificValue::minneg : SpecificValue::minpos;
	else v = value;
	return istr;
}

}} // namespace sw::universal
