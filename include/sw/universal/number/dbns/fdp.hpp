#pragma once
// fdp.hpp: fused dot product and quire accumulation support for dbns
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// DBNS stores values as (-1)^sign * 2^a * 3^b using two exponent fields.
// Multiplication is addition of both exponent pairs, but quire accumulation
// requires linear-domain values.
//
// quire_mul forms the product exactly (#2151): (-1)^(s1^s2) 0.5^(a1+a2) 3^(b1+b2), with 3^(b1+b2) an
// integer built limb by limb, packed into a blocktriple wide enough for every product of the layout.
// It went through double and packed 2 fbbits bits, which truncated: dbns<8,3> 2187 * 2187 came out
// 1.3% low while this comment claimed the product was exact.
//
// Relates to #345, #549

#include <vector>
#include <universal/utility/exceptions.hpp>  // throw_or_abort (#1925)
#include <cmath>
#include <stdexcept>
#include <universal/number/dbns/dbns_traits.hpp>
#include <universal/number/quire/quire.hpp>

namespace sw { namespace universal {

// ============================================================================
// quire_mul: unrounded full-precision product for quire accumulation
//
// Converts both dbns operands to double, multiplies, then decomposes the
// product into a blocktriple<product_fbits, REP, bt> for quire accumulation.
// ============================================================================
// the significand width of the largest product of a dbns layout: 3^(2 MAX_B) has floor(2 MAX_B log2(3)) + 1 bits
template<unsigned nbits, unsigned fbbits>
constexpr unsigned dbns_product_fbits() {
	constexpr unsigned sbbits = nbits - fbbits - 1u;
	constexpr double maxB = static_cast<double>((1ull << sbbits) - 1ull);
	constexpr unsigned bits = static_cast<unsigned>(2.0 * maxB * 1.5849625007211562) + 1u;
	return bits < 2u ? 1u : bits - 1u;   // fraction bits: all but the leading one
}

// the exact value (-1)^sign 3^B 2^-A into a blocktriple whose fbits + 1 bits hold 3^B: N = 3^B is built
// in 32-bit limbs and its bits are copied below the leading one (#2151)
template<unsigned fbits, typename bt>
void dbns_exact_value(blocktriple<fbits, BlockTripleOperator::REP, bt>& v, bool sign, uint64_t A, uint64_t B) {
	constexpr unsigned bt_radix = blocktriple<fbits, BlockTripleOperator::REP, bt>::radix;  // = fbits: the leading bit's position
	constexpr unsigned limbs = (fbits + 1u + 31u) / 32u + 1u;
	// 3^20 < 2^32 at a time, over the limbs in use: B passes of a multiply by 3 over every limb took
	// 4.5 us at B = 505 in dbns<12,3> (#2204)
	uint32_t N[limbs] = {};
	N[0] = 1u;
	unsigned used = 1;
	for (uint64_t left = B; left > 0; ) {
		const unsigned step = (left >= 20u) ? 20u : static_cast<unsigned>(left);
		uint64_t m = 1;
		for (unsigned i = 0; i < step; ++i) m *= 3u;
		left -= step;
		uint64_t carry = 0;
		for (unsigned j = 0; j < used; ++j) {
			const uint64_t t = static_cast<uint64_t>(N[j]) * m + carry;   // < 2^64: N[j], m < 2^32
			N[j] = static_cast<uint32_t>(t);
			carry = t >> 32;
		}
		if (carry != 0 && used < limbs) N[used++] = static_cast<uint32_t>(carry);
	}
	int top = static_cast<int>(limbs) * 32 - 1;   // N's leading bit
	auto bit = [&](int i) { return ((N[i / 32] >> (i % 32)) & 1u) != 0; };
	while (top > 0 && !bit(top)) --top;

	v.setnormal();
	v.setsign(sign);
	v.setscale(top - static_cast<int>(A));   // N 2^-A, N in [2^top, 2^(top+1))
	for (int k = 0; k <= top && k <= static_cast<int>(bt_radix); ++k) {
		v.setbit(bt_radix - static_cast<unsigned>(k), bit(top - k));
	}
}

template<unsigned nbits, unsigned fbbits, typename bt, auto... xtra>
blocktriple<dbns_product_fbits<nbits, fbbits>(), BlockTripleOperator::REP, bt>
quire_mul(const dbns<nbits, fbbits, bt, xtra...>& lhs,
          const dbns<nbits, fbbits, bt, xtra...>& rhs) {
	constexpr unsigned product_fbits = dbns_product_fbits<nbits, fbbits>();
	using ResultBT = blocktriple<product_fbits, BlockTripleOperator::REP, bt>;

	// the product's binary range must fit the quire and a blocktriple's scale: 3^(2 MAX_B) within 2^1023
	constexpr unsigned sbbits = nbits - fbbits - 1u;
	constexpr unsigned max_b = (1u << sbbits) - 1u;
	static_assert(static_cast<unsigned>(2.0 * max_b * 1.585) <= 1023u,
		"quire_mul<dbns>: second-base exponent range exceeds binary64. "
		"Reduce sbbits (= nbits - fbbits - 1) so 2 * (2^sbbits - 1) * log2(3) <= 1023.");
	// and the first base: the quire holds every exact product, down to 2^-(2 MAX_A), only up to fbbits = 11
	// (quire_traits<dbns>); past that a product would be dropped by the accumulator
	static_assert(fbbits <= 11u, "quire_mul<dbns>: the first-base exponent range exceeds what a quire<dbns> holds exactly (fbbits <= 11)");

	ResultBT product;

	// NaN first: NaN * 0 is NaN
	if (lhs.isnan() || rhs.isnan()) {
		product.setnan();
		return product;
	}
	if (lhs.iszero() || rhs.iszero()) return product;

	const uint64_t A = static_cast<uint64_t>(lhs.extractExponent(0)) + rhs.extractExponent(0);
	const uint64_t B = static_cast<uint64_t>(lhs.extractExponent(1)) + rhs.extractExponent(1);
	dbns_exact_value(product, lhs.sign() != rhs.sign(), A, B);
	return product;
}

// ============================================================================
// quire_resolve: extract a dbns value from a quire
// ============================================================================
template<unsigned nbits, unsigned fbbits, typename bt, auto... xtra,
         unsigned capacity, typename LimbType>
dbns<nbits, fbbits, bt, xtra...>
quire_resolve(const quire<dbns<nbits, fbbits, bt, xtra...>, capacity, LimbType>& q) {
	using Scalar = dbns<nbits, fbbits, bt, xtra...>;

	if (q.isoverflow()) return Scalar(q.sign() ? SpecificValue::maxneg : SpecificValue::maxpos);   // no infinity encoding: a sum past the accumulator saturates (#2094)
	if (q.isnar()) {  // NaN propagated through the accumulator (#1226); no infinity encoding, so an infinity too (#2019)
		Scalar result;
		result.setnan();
		return result;
	}
	if (q.iszero()) {
		Scalar result;
		result.setzero();
		return result;
	}

	// from the accumulator's bits, not through double (#2151): the quire holds exact products down to
	// 2^-(2 MAX_A), and a sum such as dbns<16,11>'s 2^-1500 underflowed double to zero. log2 of the sum is
	// the leading bit's scale plus log2 of the next 52 bits as a significand in [1, 2), rounded once.
	using Q = quire<Scalar, capacity, LimbType>;
	const auto& acc = q.accumulator();
	int msb = static_cast<int>(Q::qbits) - 1;
	while (msb > 0 && !acc.test(static_cast<unsigned>(msb))) --msb;
	double significand = 1.0, weight = 0.5;
	for (int i = msb - 1; i >= 0 && i >= msb - 52; --i, weight *= 0.5) {
		if (acc.test(static_cast<unsigned>(i))) significand += weight;
	}
	const double L = static_cast<double>(msb - static_cast<int>(Q::radix_point)) + std::log2(significand);
	Scalar result;
	result.setLog2(L, q.sign());
	return result;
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
template<typename Scalar, unsigned capacity, typename LimbType, typename Vector>
void fdp_qc(quire<Scalar, capacity, LimbType>& sum_of_products, size_t n,
            const Vector& x, size_t incx,
            const Vector& y, size_t incy,
            std::enable_if_t<is_dbns<Scalar> &&
                             std::is_same_v<typename Vector::value_type, Scalar>, int> = 0) {
	if (n == 0) return;
	if (incx == 0 || incy == 0)
		throw_or_abort(std::invalid_argument("fdp_qc: incx and incy must be positive"));
	// n bounds the index (see above); this loop took n as the product count until #2080
	for (size_t ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size())
			throw_or_abort(std::out_of_range("fdp_qc: index out of bounds"));
		sum_of_products += quire_mul(x[ix], y[iy]);
	}
}

/// Resolved fused dot product with stride.
template<typename Vector>
enable_if_dbns<typename Vector::value_type>
fdp_stride(size_t n, const Vector& x, size_t incx, const Vector& y, size_t incy) {
	using Scalar = typename Vector::value_type;
	quire<Scalar> q;

	if (n == 0) return Scalar(0);
	if (incx == 0 || incy == 0)
		throw_or_abort(std::invalid_argument("fdp_stride: incx and incy must be positive"));
	// n bounds the index (see above); this loop took n as the product count until #2080
	for (size_t ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size())
			throw_or_abort(std::out_of_range("fdp_stride: index out of bounds"));
		q += quire_mul(x[ix], y[iy]);
	}

	return quire_resolve(q);
}

/// Resolved fused dot product with unit stride.
template<typename Vector>
enable_if_dbns<typename Vector::value_type>
fdp(const Vector& x, const Vector& y) {
	using Scalar = typename Vector::value_type;
	quire<Scalar> q;

	size_t n = size(x);
	if (n > size(y))
		throw_or_abort(std::invalid_argument("fdp: y vector must be at least as long as x"));
	for (size_t i = 0; i < n; ++i) {
		q += quire_mul(x[i], y[i]);
	}

	return quire_resolve(q);
}

// A dbns value as an exact quire operand: (-1)^s 0.5^a 3^b is dyadic, and 3^b has up to
// 1.585 MAX_B bits, more than normalize()'s fbbits + 1, which truncated it (3^5 = 243
// kept 6 of its 8 bits in dbns<12,5>). quire += x and -= x take it (#2204).
// One operand needs 3^MAX_B within 2^1023 and inside the quire, not the product bound 3^(2 MAX_B)
// that quire_mul needs: dbns<16,6> fell back to normalize(), and 64896 of its 65534 encodings
// were added wrong (#2260).
template<unsigned nbits, unsigned fbbits>
constexpr unsigned dbns_operand_fbits() {
	constexpr unsigned sbbits = nbits - fbbits - 1u;
	constexpr double maxB = static_cast<double>((1ull << sbbits) - 1ull);
	constexpr unsigned bits = static_cast<unsigned>(maxB * 1.5849625007211562) + 1u;
	return bits < 2u ? 1u : bits - 1u;   // fraction bits: all but the leading one
}

template<unsigned nbits, unsigned fbbits, typename bt, auto... xtra>
	requires (fbbits <= 11u && nbits - fbbits - 1u <= 10u
		&& static_cast<unsigned>(static_cast<double>((1ull << (nbits - fbbits - 1u)) - 1ull) * 1.585) <= 1023u
		&& (1u << fbbits) - 1u <= quire_traits<dbns<nbits, fbbits, bt, xtra...>>::radix_point
		&& dbns_operand_fbits<nbits, fbbits>() + 1u < quire_traits<dbns<nbits, fbbits, bt, xtra...>>::upper_range)
auto quire_exact_operand(const dbns<nbits, fbbits, bt, xtra...>& x) {
	blocktriple<dbns_operand_fbits<nbits, fbbits>(), BlockTripleOperator::REP, bt> v;
	if (x.isnan()) { v.setnan(); return v; }
	if (x.iszero()) { v.setzero(); return v; }
	dbns_exact_value(v, x.sign(), static_cast<uint64_t>(x.extractExponent(0)), static_cast<uint64_t>(x.extractExponent(1)));
	return v;
}

}} // namespace sw::universal
