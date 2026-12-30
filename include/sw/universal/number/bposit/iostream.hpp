#pragma once
// iostream.hpp: stream insertion and extraction for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <universal/number/bposit/math/efloat_engine.hpp>   // efloat: exact reading, printing past long double

namespace sw { namespace universal {

namespace bposit_io {

// a value long double cannot hold: past its largest binade, or below its smallest normal one
template<typename BP>
bool past_long_double(const BP& v) noexcept {
	using ld = std::numeric_limits<long double>;
	const int s = v.scale();
	return s > ld::max_exponent - 1 || s < ld::min_exponent - 1;
}

// the literal names an infinity: "inf", "-Infinity", ...
inline bool names_infinity(const std::string& txt) {
	return txt.find_first_of("iI") != std::string::npos;
}

// the significand of a decimal literal has a nonzero digit
inline bool has_nonzero_digit(const std::string& txt) {
	for (char c : txt) {
		if (c == 'e' || c == 'E') break;
		if (c >= '1' && c <= '9') return true;
	}
	return false;
}

}  // namespace bposit_io

// prints the value, through long double; NaR prints as "nar". A value past long double's range
// (bposit<32,6,8> holds 2^1535, bposit<64,4,20> 2^4194303) prints through efloat, which holds it
// exactly: through long double it printed inf or 0, which read back as NaR or 0 (#2360).
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::ostream& operator<<(std::ostream& ostr, const bposit<nbits, rs, es, bt>& v) {
	if (v.isnar()) return ostr << "nar";
	if (!v.iszero() && bposit_io::past_long_double(v)) {
		using BP = bposit<nbits, rs, es, bt>;
		return ostr << bposit_math::wide::argument(v, BP::fbits + 1u);
	}
	return ostr << static_cast<long double>(v);
}

// Reads a decimal literal, correctly rounded to the b-posit (#2360). The literal is parsed by efloat,
// correctly rounded at W bits, and rounded once more to the b-posit when y - 1 ulp and y + 1 ulp
// round to the same b-posit, so that the exact value does too; otherwise W doubles (posit's Ziv loop,
// bposit_math::wide::evaluate), up to 8 times the first W. A literal still undecided there lies
// within 2^-(8 W0) of a midpoint, and from_efloat rounds the last y, ties to even: correct unless the
// literal is that close to a midpoint without being on it. strtold, the reader before, rounded twice, and past long double's
// range it gave inf or 0, which became maxpos or minpos: bposit<64,4,20> read "1e5000" as maxpos.
// A literal past the b-posit's range saturates at maxpos or minpos, as its conversions do (#2336);
// "nar" and an infinity are NaR, and text that is not a number sets failbit.
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::istream& operator>>(std::istream& istr, bposit<nbits, rs, es, bt>& v) {
	using BP = bposit<nbits, rs, es, bt>;
	using efloat_t = bposit_math::wide::efloat_t;
	std::string txt;
	istr >> txt;
	if (txt == "nar" || txt == "NaR") { v.setnar(); return istr; }
	const bposit_math::wide::efloat_environment_guard environment;
	unsigned W = BP::fbits + 1u + 30u;
	BP p;
	for (int attempt = 0; ; ++attempt) {
		efloat_t y(0);
		y.set_precision(W);
		if (!parse(txt, y)) { istr.setstate(std::ios::failbit); return istr; }
		if (y.isnan()) { v.setnar(); return istr; }
		if (y.isinf()) {                           // an infinity, or a literal past efloat's range
			if (bposit_io::names_infinity(txt)) v.setnar();
			else v = (y.sign() < 0) ? BP(SpecificValue::maxneg) : BP(SpecificValue::maxpos);
			return istr;
		}
		if (y.iszero()) {                          // zero, or a literal below efloat's range
			if (bposit_io::has_nonzero_digit(txt)) v = (y.sign() < 0) ? BP(SpecificValue::minneg) : BP(SpecificValue::minpos);
			else v.setzero();
			return istr;
		}
		bposit_math::wide::from_efloat(p, y);
		if (attempt == 3) break;
		if (y.scale() > BP::maxscale + 2 || y.scale() < BP::minscale - 2) break;   // saturates, and so do y +- 1 ulp
		efloat_t ulp(0);
		const efloat_t::limb_t one[1] = { std::uint64_t(1) << 63 };
		ulp.assign_rounded_limbs(false, one, 1, y.scale() - static_cast<std::int64_t>(y.get_precision()) + 1, false, 2u);
		BP below, above;
		bposit_math::wide::from_efloat(below, y - ulp);
		bposit_math::wide::from_efloat(above, y + ulp);
		if (below == p && above == p) break;
		W *= 2u;
	}
	v = p;
	return istr;
}

}} // namespace sw::universal
