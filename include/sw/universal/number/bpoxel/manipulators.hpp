#pragma once
// manipulators.hpp: type tag, binary rendering and interval text for the bpoxel
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <universal/native/integer_type_tag.hpp>   // type_tag of the block type
#include <universal/traits/bpoxel_traits.hpp>

namespace sw { namespace universal {

// bpoxel< 17, 6, 5, uint32_t>
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::string type_tag(const bpoxel<nbits, rs, es, bt>& = {}) {
	std::stringstream str;
	str << "bpoxel<" << std::setw(3) << nbits << ", " << rs << ", " << es << ", " << type_tag(bt{}) << '>';
	return str.str();
}

// sign.regime.exponent.fraction of the lattice point's magnitude, then the ubit:
// 0b0.10.00000.0000000|0 is exactly 1.0, with |1 the open tile above it
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::string to_binary(const bpoxel<nbits, rs, es, bt>& v, bool = false) {
	using X = bpoxel<nbits, rs, es, bt>;
	std::stringstream s;
	const auto P = v.lattice();
	s << "0b" << (P < 0 ? '1' : '0') << '.';
	if (P == 0 || P == X::lattice_nar) {
		for (unsigned i = X::lbits - 1; i-- > 0;) s << '0';
	}
	else {
		const auto d = X::decode_lattice(P);
		const std::uint64_t a = static_cast<std::uint64_t>(P < 0 ? -P : P);
		unsigned bit = X::lbits - 1;
		auto emit = [&](unsigned count) { for (unsigned i = 0; i < count; ++i) { --bit; s << (((a >> bit) & 1ull) ? '1' : '0'); } };
		emit(d.rlen); s << '.';
		emit(es); s << '.';
		emit(d.nf);
	}
	s << '|' << (v.ubit() ? '1' : '0');
	return s.str();
}

// One lattice point as text.  When long double holds every lattice value of the configuration
// exactly, print it in decimal; otherwise print the exact hexfloat assembled from the b-posit
// fields, so neighbouring lattice points never print alike.
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::string lattice_text(const typename bpoxel<nbits, rs, es, bt>::index_type& P, int precision) {
	using X = bpoxel<nbits, rs, es, bt>;
	using L = std::numeric_limits<long double>;
	constexpr bool decimal_is_exact = (X::fbits + 1 <= static_cast<unsigned>(L::digits)) && (X::maxscale < L::max_exponent - 1) && (X::minscale - static_cast<int>(X::fbits) > L::min_exponent - L::digits);
	if (P == X::lattice_nar) return "-inf";              // lower end of (-inf, -maxpos)
	std::stringstream s;
	if (P == 0) { s << 0; return s.str(); }
	if constexpr (decimal_is_exact) {
		s << std::setprecision(precision) << X::template lattice_point<long double>(P);
	}
	else {
		const auto d = X::decode_lattice(P);
		const unsigned pad = (4u - d.nf % 4u) % 4u;                 // align the fraction to whole hex digits
		s << (d.negative ? "-" : "") << "0x1";
		if (d.nf > 0) {                                             // hex digits of frac << pad, MSB first
			const unsigned width = d.nf + pad;
			s << '.';
			for (unsigned i = width; i > 0; i -= 4u) {
				unsigned nibble = 0;
				for (unsigned b = 0; b < 4u; ++b) {
					const unsigned pos = i - 1u - b;                    // bit of frac << pad
					if (pos >= pad && ((d.frac >> (pos - pad)) & 1ull)) nibble |= (8u >> b);
				}
				s << "0123456789abcdef"[nibble];
			}
		}
		s << 'p' << std::showpos << d.scale;
	}
	return s.str();
}

// "1.5" for an exact tile, "(1.5, 1.5078125)" for an open one, "nar".  precision is in
// significant decimal digits; 0 picks enough to keep neighbouring lattice points apart
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
std::string to_interval(const bpoxel<nbits, rs, es, bt>& v, int precision = 0) {
	using X = bpoxel<nbits, rs, es, bt>;
	if (precision <= 0) precision = std::max(17, 2 + static_cast<int>(((X::fbits + 1u) * 30103u) / 100000u));
	if (v.isnar()) return "nar";
	const auto P = v.lattice();
	const std::string lo = lattice_text<nbits, rs, es, bt>(P, precision);
	if (v.isexact()) return lo;
	const std::string hi = (P == X::lattice_maxpos) ? std::string("inf") : lattice_text<nbits, rs, es, bt>(P + typename X::index_type(1), precision);
	return "(" + lo + ", " + hi + ")";
}

}} // namespace sw::universal
