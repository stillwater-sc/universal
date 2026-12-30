#pragma once
// fdp.hpp: fused dot product for the linear takum, through the generalized quire
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Every linear takum is a dyadic rational, so a fixed-point accumulator holds any sum of
// products exactly.  quire_traits<takum> sizes it from the codec; quire_mul forms the
// unrounded product, and quire_resolve rounds the sum once, through the codec, as the type
// itself rounds: to nearest on the encoding, ties to even, saturating to +/-minpos and
// +/-maxpos and never to zero.
//
// This is the LINEAR takum only.  A takum_log product is a power of sqrt(e), irrational, and
// no fixed-point accumulator holds it: quire<takum_log<...>> does not compile.
//
// fma(a, b, c) needs no quire; it is in math/fma.hpp.
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <universal/number/takum/core.hpp>
#include <universal/number/quire/quire.hpp>   // generalized quire

namespace sw { namespace universal {

// A takum as a blocktriple, exactly: its significand with the hidden bit at fbits.  quire's
// =, += and -= find this by argument-dependent lookup.
template<BlockTripleOperator op = BlockTripleOperator::REP, unsigned nbits, unsigned rbits, typename bt>
blocktriple<quire_traits<takum<nbits, rbits, bt>>::fbits, op, std::uint32_t>
quire_exact_operand(const takum<nbits, rbits, bt>& v) {
	constexpr unsigned fbits = quire_traits<takum<nbits, rbits, bt>>::fbits;
	blocktriple<fbits, op, std::uint32_t> t;
	if (v.isnar())  { t.setnan();  return t; }
	if (v.iszero()) { t.setzero(); return t; }
	const auto d = takum_codec<nbits, rbits>::decode(v.magnitude_bits());
	t.setnormal();
	t.setsign(v.sign());
	t.setscale(static_cast<int>(d.c));
	t.setbits(((1ull << d.p) | d.M_bits) << (fbits - d.p));
	return t;
}

// the exact, unrounded product of two takums
template<unsigned nbits, unsigned rbits, typename bt>
blocktriple<quire_traits<takum<nbits, rbits, bt>>::fbits, BlockTripleOperator::MUL, std::uint32_t>
quire_mul(const takum<nbits, rbits, bt>& lhs, const takum<nbits, rbits, bt>& rhs) {
	blocktriple<quire_traits<takum<nbits, rbits, bt>>::fbits, BlockTripleOperator::MUL, std::uint32_t> product;
	if (lhs.isnar() || rhs.isnar())   { product.setnan();  return product; }
	if (lhs.iszero() || rhs.iszero()) { product.setzero(); return product; }
	auto a = quire_exact_operand<BlockTripleOperator::MUL>(lhs);
	auto b = quire_exact_operand<BlockTripleOperator::MUL>(rhs);
	product.mul(a, b);
	return product;
}

// round the quire's exact sum into a takum, once
template<unsigned nbits, unsigned rbits, typename bt, unsigned capacity, typename LimbType>
takum<nbits, rbits, bt> quire_resolve(const quire<takum<nbits, rbits, bt>, capacity, LimbType>& q) {
	using T = takum<nbits, rbits, bt>;
	using Codec = takum_codec<nbits, rbits>;
	T result;
	if (q.isnar())  { result.setnar(); return result; }          // any non-finite state: a takum has no infinities (#2019)
	if (q.isoverflow()) return T(q.sign() ? SpecificValue::maxneg : SpecificValue::maxpos);   // a sum past the accumulator saturates (#2094)
	if (q.iszero()) { result.setzero(); return result; }
	// The 63 bits below the leading one, rounded to odd: at least 2 more than the 61 fraction
	// bits a 64-bit takum can hold, so the codec's rounding is the only one.
	constexpr unsigned qf = 63u;
	static_assert(Codec::maxCharBits + 2u <= qf, "quire_resolve: too few bits to round to odd");
	const int s   = q.scale();                                   // the sum's binary scale
	const int msb = s + static_cast<int>(quire_traits<T>::radix_point);   // its leading bit in the accumulator
	std::uint64_t frac = 0;
	for (int i = 1; i <= static_cast<int>(qf); ++i) {
		const int bit = msb - i;
		frac = (frac << 1) | ((bit >= 0 && q[static_cast<unsigned>(bit)]) ? 1ull : 0ull);
	}
	const int below = msb - 1 - static_cast<int>(qf);
	if (below >= 0 && q.anyAfter(static_cast<unsigned>(below))) frac |= 1ull;
	// past the range the codec returns the magnitude of minpos or maxpos
	const std::uint64_t magnitude = Codec::encode_fraction(s, frac, qf).magnitude;
	result.setbits(q.sign() ? ((~magnitude + 1ull) & Codec::nbits_mask()) : magnitude);
	return result;
}

// the accumulator width, sign excluded
template<unsigned nbits, unsigned rbits = 3, unsigned capacity = quire_traits<takum<nbits, rbits, std::uint8_t>>::capacity>
constexpr unsigned takum_quire_size() {
	return quire_traits<takum<nbits, rbits, std::uint8_t>>::range + capacity;
}

// The stride forms take n as the INDEX bound, not the product count: they accumulate
// x[k*incx] * y[k*incy] for every k with k*incx < n and k*incy < n.  A zero stride, or an
// index past either vector, gives NaR in every build.  Every fdp header shares both rules (#2080).

// fused dot product into a caller-supplied quire, with strides
template<typename Qy, typename Vector>
void fdp_qc(Qy& sum_of_products, std::size_t n, const Vector& x, std::size_t incx, const Vector& y, std::size_t incy,
            std::enable_if_t<is_takum<typename Vector::value_type>, int> = 0) {
	using Scalar = typename Vector::value_type;
	static_assert(is_quire_of<Qy, Scalar>, "fdp_qc: the quire must be a quire of the vector's scalar type");
	if (n == 0) return;
	Scalar nar;
	nar.setnar();
	if (incx == 0 || incy == 0) { sum_of_products += quire_mul(nar, nar); return; }
	for (std::size_t ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size()) { sum_of_products += quire_mul(nar, nar); return; }
		sum_of_products += quire_mul(x[ix], y[iy]);
	}
}

// fused dot product with strides, rounded once
template<typename Vector>
enable_if_takum<typename Vector::value_type>
fdp_stride(std::size_t n, const Vector& x, std::size_t incx, const Vector& y, std::size_t incy) {
	quire<typename Vector::value_type> q;
	fdp_qc(q, n, x, incx, y, incy);
	return quire_resolve(q);
}

// fused dot product, rounded once
template<typename Vector>
enable_if_takum<typename Vector::value_type>
fdp(const Vector& x, const Vector& y) {
	using Scalar = typename Vector::value_type;
	const std::size_t n = x.size();
	if (n > y.size()) { Scalar nar; nar.setnar(); return nar; }  // a y shorter than x gives NaR, in every build (#2080)
	quire<Scalar> q;
	for (std::size_t i = 0; i < n; ++i) q += quire_mul(x[i], y[i]);
	return quire_resolve(q);
}

}} // namespace sw::universal
