#pragma once
// fdp.hpp: fused dot product and quire accumulation support for lns
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// LNS stores values as (-1)^sign * 2^exponent where the exponent is a fixed-point
// number with rbits fractional bits. Multiplication in LNS is addition of exponents
// (exact in the log domain), but a quire is a LINEAR fixed-point register, so the
// product must be deposited as a linear value.
//
// IMPORTANT -- quire<lns> is NOT an exact accumulator (unlike quire<posit> and
// quire<cfloat>). An lns product is 2^(e_a + e_b) = 2^(k + m/2^rbits). For m != 0
// that value is IRRATIONAL (if 2^(p/q) were rational, unique factorization forces
// q | p), so it is not a dyadic rational -- and no linear fixed-point super-
// accumulator, at ANY width, can represent a general lns product exactly. This is a
// structural property lns lacks: posit and cfloat values are dyadic, so their products
// land exactly on a wide-enough fixed-point grid; lns values do not. Earlier revisions
// of this header claimed lns values are "always exactly representable as powers of 2";
// that holds only when the exponent is an integer, and is the source of the confusion.
//
// quire_mul therefore ROUNDS each product once before depositing it. The current
// implementation forms the product on the double/frexp path and packs 2*rbits
// significand bits -- i.e. it rounds at ~the lns representation precision, well below
// the quire's own precision. So the quire-dot error is bounded by the PRODUCT-
// representation error, not by the accumulation; for narrow lns (e.g. lns<16,8>) this
// can be WORSE than accumulating the same terms in a promoted double. For an accurate
// lns dot product, promote to a double accumulator.
//
// A future enhancement could round each product at the quire's full precision instead
// of double's, recovering a single-rounding-per-term guarantee (still not exact). See
// #1203 and stillwater-sc/mp-blas#11.
//
// Relates to #345, #549, #1203

#include <cstddef>       // std::size_t
#include <universal/utility/exceptions.hpp>  // throw_or_abort (#1925)
#include <type_traits>   // std::enable_if_t
#include <vector>
#include <cmath>
#include <stdexcept>
#include <universal/number/lns/lns_traits.hpp>
#include <universal/number/quire/quire.hpp>

namespace sw { namespace universal {

// ============================================================================
// quire_mul: ROUNDED lns product for quire accumulation (NOT exact -- see the file
// header: a general lns product is irrational and cannot be exact in a linear quire).
//
// Converts both lns operands to double, multiplies, then decomposes the product into a
// blocktriple<product_fbits, REP, bt> with product_fbits = 2*rbits.
//
// The REP blocktriple gives:
//   bfbits = product_fbits + 2
//   radix  = product_fbits
// so it carries 2*rbits significand bits -- the product is rounded to ~the lns
// representation precision before it enters the quire, NOT to the quire's precision.
// ============================================================================
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
blocktriple<2*rbits, BlockTripleOperator::REP, bt>
quire_mul(const lns<nbits, rbits, bt, xtra...>& lhs,
          const lns<nbits, rbits, bt, xtra...>& rhs) {
	constexpr unsigned product_fbits = 2 * rbits;
	using ResultBT = blocktriple<product_fbits, BlockTripleOperator::REP, bt>;
	constexpr unsigned bt_radix = ResultBT::radix;  // = product_fbits
	constexpr unsigned bfbits = ResultBT::bfbits;    // = product_fbits + 2

	// Check whether the lns exponent range fits within binary64.
	// The lns max exponent is 2^(integer_bits) - 1 where
	// integer_bits = nbits - 1 - rbits. Product exponents can be up to
	// 2x the single-operand maximum.
	constexpr unsigned integer_bits = nbits - 1u - rbits;
	// 2 (2^integer_bits - 1) <= 1023 means integer_bits <= 9; testing that directly avoids the shift
	// 1u << integer_bits, which did not compile for integer_bits >= 32 (lns<64,8,uint64_t>, #2150)
	constexpr bool fits_in_double = (integer_bits <= 9u);

	ResultBT product;

	// NaN first: NaN * 0 is NaN, and the zero test returned zero for it (#2150)
	if (lhs.isnan() || rhs.isnan()) {
		product.setnan();
		return product;
	}
	if (lhs.iszero() || rhs.iszero()) return product;

	bool product_sign = lhs.sign() ^ rhs.sign();
	int scale{0};
	double significand{0.0};

	if constexpr (fits_in_double) {
		// Fast path: convert to double, multiply, decompose
		double lhs_d = double(lhs);
		double rhs_d = double(rhs);
		double product_d = lhs_d * rhs_d;

		if (product_d == 0.0) return product;

		double abs_val = std::abs(product_d);
		int exponent;
		double mantissa = std::frexp(abs_val, &exponent);
		scale = exponent - 1;
		significand = mantissa * 2.0;  // [1.0, 2.0)
	}
	else {
		// Wide path: the product exponent exceeds binary64 range.
		// lns product = 2^(exp_a + exp_b). Compute the exponent sum
		// directly and extract scale + fractional significand.
		//
		// Extract signed fixed-point exponents from each operand.
		// The exponent field is (nbits-1) bits stored in 2's complement
		// with rbits fractional bits.
		// The sum is formed exactly from the full fixed-point exponents (#2150): it read them through
		// scale(), an int that truncates an integer part of 2^31 or more, and summed them in double,
		// which dropped the fraction bits of large exponents before they could cancel.
		using lns_rounding::E;
		const E one_r = ldexp(E(1.0), static_cast<int>(rbits));
		const E sum = lns_rounding::exponentOf(lhs) + lns_rounding::exponentOf(rhs);
		const E whole = floor(sum / one_r);                  // floor of the product's log2
		const double frac = double((sum - whole * one_r) / one_r);   // in [0, 1)
		const double wd = double(whole);
		// a product past blocktriple's int scale: past the quire, as an overflow or an underflow
		if (wd > double(std::numeric_limits<int>::max() - 2)) { product.setinf(product_sign); return product; }
		if (wd < double(std::numeric_limits<int>::min() + 2)) return product;   // zero
		scale = static_cast<int>(wd);

		// significand = 2^frac, always in [1.0, 2.0) -- never overflows
		significand = std::pow(2.0, frac);
	}

	product.setnormal();
	product.setsign(product_sign);
	product.setscale(scale);

	// Pack significand bits into blocktriple
	// The hidden bit (1.xxx) goes at position radix
	for (unsigned k = 0; k < bfbits && k <= bt_radix; ++k) {
		if (significand >= 1.0) {
			product.setbit(bt_radix - k, true);
			significand -= 1.0;
		}
		significand *= 2.0;
	}

	return product;
}

// ============================================================================
// quire_resolve: extract an lns value from a quire
//
// For lns the quire is a linear-domain accumulator, so we convert back
// to lns via the double path.
// ============================================================================
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra,
         unsigned capacity, typename LimbType>
lns<nbits, rbits, bt, xtra...>
quire_resolve(const quire<lns<nbits, rbits, bt, xtra...>, capacity, LimbType>& q) {
	using Scalar = lns<nbits, rbits, bt, xtra...>;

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

	// Convert quire accumulator to double, then assign to lns
	// The lns assignment operator handles log2 conversion
	double value = q.template convert_to<double>();
	return Scalar(value);
}

// ============================================================================
// Fused dot product operators
//
// fdp_qc       fused dot product with quire continuation
// fdp_stride   fused dot product with non-negative stride
// fdp          fused dot product of two vectors (unit stride)
//
// The stride forms take n as the INDEX bound, not the product count: they accumulate
// x[k*incx] * y[k*incy] for every k with k*incx < n and k*incy < n, so about n / max(incx, incy)
// products.  BLAS dot takes n as the count; pass n = count * inc for that.  Every fdp header
// (posit, bposit, cfloat, fixpnt, lns, dbns) uses this one meaning (#2080).
// ============================================================================

/// Fused dot product with quire continuation.
/// Accepts any quire parameterization (capacity, limb type) over the same scalar.
template<typename Scalar, unsigned capacity, typename LimbType, typename Vector>
void fdp_qc(quire<Scalar, capacity, LimbType>& sum_of_products, size_t n,
            const Vector& x, size_t incx,
            const Vector& y, size_t incy,
            std::enable_if_t<is_lns<Scalar> &&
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
enable_if_lns<typename Vector::value_type>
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
enable_if_lns<typename Vector::value_type>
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

}} // namespace sw::universal
