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

// the efloat value printed as the stream's flags ask. defaultfloat is %g, as a long double prints
// (#2231): precision significant digits (0 means 1), scientific when the exponent X is below -4 or
// at least the precision, and trailing zeros dropped unless showpoint, which also keeps the point. efloat's own printer has no
// %g: it printed defaultfloat as %e, 1.190e+4932 where long double's %g gives 1.19e+4932 (#2371).
template<typename Efloat>
std::string format_wide(const Efloat& y, const std::ostream& ostr) {
	const std::ios_base::fmtflags fmt = ostr.flags();
	const bool fixed      = (fmt & std::ios_base::fixed) != 0;
	const bool scientific = (fmt & std::ios_base::scientific) != 0;
	const bool showpos    = (fmt & std::ios_base::showpos) != 0;
	const bool uppercase  = (fmt & std::ios_base::uppercase) != 0;
	std::streamsize precision = ostr.precision();
	if (precision < 0) precision = 6;         // the default, as the long double path takes it
	if (fixed || scientific) return to_string(y, precision, 0, fixed, scientific, false, false, showpos, uppercase, ' ');
	if (precision == 0) precision = 1;        // %g's zero means one digit
	std::string txt = to_string(y, precision - 1, 0, false, true, false, false, showpos, uppercase, ' ');
	const std::size_t epos = txt.find_first_of("eE");
	if (epos == std::string::npos) return txt;
	const long long X = std::stoll(txt.substr(epos + 1));
	std::string mantissa = txt.substr(0, epos), exponent = txt.substr(epos);
	if (X >= -4 && X < precision) {
		mantissa = to_string(y, static_cast<std::streamsize>(precision - 1 - X), 0, true, false, false, false, showpos, uppercase, ' ');
		exponent.clear();
	}
	if ((fmt & std::ios_base::showpoint) == 0) {
		if (mantissa.find('.') != std::string::npos) {
			const std::size_t last = mantissa.find_last_not_of('0');
			mantissa.erase(mantissa[last] == '.' ? last : last + 1);
		}
	}
	else if (mantissa.find('.') == std::string::npos) {
		mantissa += '.';                          // %#g keeps the point: 1.e+4932 at precision 1
	}
	return mantissa + exponent;
}

// the stream's width and fill, applied to the formatted text: left, right, or internal, between the
// sign and the digits, as a number's insertion pads. The width is reset, as an insertion does.
inline std::ostream& insert_padded(std::ostream& ostr, std::string txt) {
	const std::streamsize width = ostr.width();
	ostr.width(0);
	if (width > 0 && static_cast<std::streamsize>(txt.size()) < width) {
		const std::size_t pad = static_cast<std::size_t>(width) - txt.size();
		const std::ios_base::fmtflags adjust = ostr.flags() & std::ios_base::adjustfield;
		const std::string fill(pad, ostr.fill());
		if (adjust == std::ios_base::left) txt += fill;
		else if (adjust == std::ios_base::internal && !txt.empty() && (txt[0] == '-' || txt[0] == '+')) txt.insert(1, fill);
		else txt.insert(0, fill);
	}
	return ostr << txt;
}

}  // namespace bposit_io

// prints the value, through long double; NaR prints as "nar". A value past long double's range
// (bposit<32,6,8> holds 2^1535, bposit<64,4,20> 2^4194303) prints through efloat, which holds it
// exactly: through long double it printed inf or 0, which read back as NaR or 0 (#2360). Both paths
// honour the stream's format, defaultfloat's %g included (#2371).
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::ostream& operator<<(std::ostream& ostr, const bposit<nbits, rs, es, bt>& v) {
	if (v.isnar()) return ostr << "nar";
	if (!v.iszero() && bposit_io::past_long_double(v)) {
		using BP = bposit<nbits, rs, es, bt>;
		return bposit_io::insert_padded(ostr, bposit_io::format_wide(bposit_math::wide::argument(v, BP::fbits + 1u), ostr));
	}
	return ostr << static_cast<long double>(v);
}

// Reads a decimal literal, correctly rounded to the b-posit (#2360). The literal is parsed by efloat,
// correctly rounded at W bits, and rounded once more to the b-posit when y - 1 ulp and y + 1 ulp
// round to the same b-posit, so that the exact value does too; otherwise W doubles (posit's Ziv loop,
// bposit_math::wide::evaluate), up to 8 times the first W. A literal still undecided there lies
// within 2^-(8 W0) of a midpoint, and from_efloat rounds the last y, ties to even: correct unless the
// literal is that close to a midpoint without being on it. A literal efloat holds exactly at W, a midpoint
// among them, stops there: it ran all four passes (#2371). strtold, the reader before, rounded twice, and past long double's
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
		efloat_exception_flags.clear(ExceptionFlag::Inexact);
		if (!parse(txt, y)) { istr.setstate(std::ios::failbit); return istr; }
		const bool exact = !has_efloat_exception(ExceptionFlag::Inexact);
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
		if (exact || attempt == 3) break;         // y is the literal: p is its rounding, ties included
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
