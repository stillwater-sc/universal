#pragma once
// fdp.hpp: fused dot product and quire support for posit using the generalized quire
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// This header provides a blocktriple-based quire_mul and quire_resolve for posit types,
// enabling accumulation in the generalized quire (quire_impl.hpp).
// It does NOT use the old bitblock-based posit/quire.hpp or internal::value.
//
#include <vector>
#include <cassert>
#include <universal/number/quire/quire.hpp>  // generalized quire

namespace sw { namespace universal {

// ============================================================================
// quire_mul: unrounded full-precision product for quire accumulation
//
// Returns a blocktriple<fbits, MUL> containing the exact product of two
// posit values. The MUL blocktriple significand has 2 + 2*fbits bits,
// which captures all 2*(fbits+1) product bits without any rounding.
// ============================================================================
template<unsigned nbits, unsigned es, typename bt>
blocktriple<posit<nbits, es, bt>::fbits, BlockTripleOperator::MUL, bt>
quire_mul(const posit<nbits, es, bt>& lhs, const posit<nbits, es, bt>& rhs) {
	constexpr unsigned fbits = posit<nbits, es, bt>::fbits;
	blocktriple<fbits, BlockTripleOperator::MUL, bt> a, b, product;

	if (lhs.iszero() || rhs.iszero()) return product;  // product is zero
	if (lhs.isnar() || rhs.isnar()) {
		product.setnan();
		return product;
	}

	lhs.normalizeMultiplication(a);
	rhs.normalizeMultiplication(b);
	product.mul(a, b);
	return product;
}

// ============================================================================
// quire_resolve: extract a posit from a quire via blocktriple conversion
//
// Extracts the top significant bits from the quire accumulator into a
// blocktriple, then uses the existing posit conversion path for correct
// rounding. This avoids the double-precision intermediate in convert_to<T>().
// ============================================================================
template<unsigned nbits, unsigned es, typename bt,
         unsigned capacity, typename LimbType>
posit<nbits, es, bt>
quire_resolve(const quire<posit<nbits, es, bt>, capacity, LimbType>& q) {
	using Scalar = posit<nbits, es, bt>;
	constexpr unsigned fbits = Scalar::fbits;
	// Two fraction bits wider than the posit: a MUL blocktriple keeps 2 * fbits bits below its
	// radix, so with fbits <= 1 (posit<8,4>, <9,5>, <12,9>) the lowest copied bit, where the
	// sticky goes, was the posit's guard bit, and every inexact sum read as a tie or above and
	// rounded up: about 1 in 5 in-range sums came out one posit too large (#2113). With
	// fbits + 2 there are at least fbits + 4 bits below the posit's lsb.
	using BT = blocktriple<fbits + 2, BlockTripleOperator::MUL, bt>;
	constexpr unsigned bfbits = BT::bfbits;
	constexpr int bt_radix = BT::radix;  // = 2 * (fbits + 2)

	Scalar result;
	if (q.isnar()) { result.setnar(); return result; }  // NaR propagated through the accumulator (#1226); an infinity too, posit has none (#2019)
	if (q.isoverflow()) return Scalar(q.sign() ? SpecificValue::maxneg : SpecificValue::maxpos);   // a sum past the accumulator saturates (#2094)
	if (q.iszero()) {
		result.setzero();
		return result;
	}

	int s = q.scale();
	constexpr unsigned qrange = quire_traits<Scalar>::range;
	constexpr unsigned rp = quire_traits<Scalar>::radix_point;

	// Find the MSB position in the accumulator
	int msb_pos = s + static_cast<int>(rp);
	if (msb_pos < 0 || msb_pos >= static_cast<int>(qrange + capacity)) {
		result.setzero();
		return result;
	}

	// Extract the top significant bits from the quire into a MUL blocktriple.
	BT bt_val;
	bt_val.setnormal();
	bt_val.setsign(q.sign());
	bt_val.setscale(s);

	// Copy bits: blocktriple bit (bt_radix - k) <- accumulator bit (msb_pos - k)
	for (unsigned k = 0; k < bfbits; ++k) {
		int bt_bit = bt_radix - static_cast<int>(k);
		int accu_bit = msb_pos - static_cast<int>(k);
		if (bt_bit >= 0 && bt_bit < static_cast<int>(bfbits)) {
			bool val = (accu_bit >= 0)
				? q[static_cast<unsigned>(accu_bit)]
				: false;
			bt_val.setbit(static_cast<unsigned>(bt_bit), val);
		}
	}

	// Sticky bit: if any accumulator bits below what we extracted are set,
	// set the blocktriple LSB so rounding correctly rounds up when needed.
	int lowest_copied = msb_pos - static_cast<int>(bt_radix);
	if (lowest_copied > 0 && q.anyAfter(static_cast<unsigned>(lowest_copied - 1))) {
		bt_val.setbit(0, true);
	}

	convert(bt_val, result);
	return result;
}

// ============================================================================
// Posit-specific quire convenience functions
// ============================================================================

/// quire_size: return the total quire size in bits for a posit configuration, including the sign bit.
/// This is the same value as total_bits() of quire<posit<nbits, es>, capacity>.
/// capacity is a carry guard that sits outside the dynamic range: it guarantees no overflow for
/// fewer than 2^capacity accumulations of worst-case (maxpos^2) products. The default is the
/// standard's 31, which makes a posit<nbits,2> quire 16n bits.
template<unsigned nbits, unsigned es, unsigned capacity = quire_traits<posit<nbits, es>>::capacity>
inline int quire_size() {
	return static_cast<int>(quire_traits<posit<nbits, es>>::range + capacity + 1u);
}

// ============================================================================
// Fused dot product operators
//
// The stride forms take n as the INDEX bound, not the product count: they accumulate
// x[k*incx] * y[k*incy] for every k with k*incx < n and k*incy < n, so about n / max(incx, incy)
// products.  BLAS dot takes n as the count; pass n = count * inc for that.  Every fdp header
// (posit, bposit, cfloat, fixpnt, lns, dbns) uses this one meaning (#2080).
// ============================================================================

/// Fused dot product with quire continuation.
template<typename Qy, typename Vector>
void fdp_qc(Qy& sum_of_products, size_t n,
            const Vector& x, size_t incx,
            const Vector& y, size_t incy,
            std::enable_if_t<is_posit<typename Vector::value_type>, int> = 0) {
	using Scalar = typename Vector::value_type;
	static_assert(is_quire_of<Qy, Scalar>, "fdp_qc: the quire must be a quire of the vector's scalar type");
	if (n == 0) return;
	// a zero stride or an index past either vector is the caller's error: it makes the quire NaR, in
	// every build (#2071). The asserts these replace vanished under NDEBUG, leaving an endless loop
	// or an out-of-bounds read.
	Scalar nar;
	nar.setnar();
	if (incx == 0 || incy == 0) { sum_of_products += quire_mul(nar, nar); return; }
	size_t ix, iy;
	for (ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size()) { sum_of_products += quire_mul(nar, nar); return; }
		sum_of_products += quire_mul(x[ix], y[iy]);
	}
}

/// Resolved fused dot product with stride.
template<typename Vector>
enable_if_posit<typename Vector::value_type, typename Vector::value_type>
fdp_stride(size_t n, const Vector& x, size_t incx, const Vector& y, size_t incy) {
	using Scalar = typename Vector::value_type;
	quire<Scalar> q;

	if (n == 0) return Scalar(0);
	// a zero stride or an index past either vector gives NaR, in every build (#2071)
	Scalar nar;
	nar.setnar();
	if (incx == 0 || incy == 0) return nar;
	size_t ix, iy;
	for (ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size()) return nar;
		q += quire_mul(x[ix], y[iy]);
	}

	return quire_resolve(q);
}

/// Resolved fused dot product with unit stride.
template<typename Vector>
enable_if_posit<typename Vector::value_type, typename Vector::value_type>
fdp(const Vector& x, const Vector& y) {
	using Scalar = typename Vector::value_type;
	quire<Scalar> q;

	size_t n = size(x);
	// a y shorter than x gives NaR, in every build (#2071): the assert vanished under NDEBUG and the
	// loop read past y
	if (n > size(y)) { Scalar nar; nar.setnar(); return nar; }
	for (size_t i = 0; i < n; ++i) {
		q += quire_mul(x[i], y[i]);
	}

	return quire_resolve(q);
}

}} // namespace sw::universal
