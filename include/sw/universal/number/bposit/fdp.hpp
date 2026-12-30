#pragma once
// fdp.hpp: fused dot product and fused multiply-add for the bounded posit, through the generalized quire
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Exact accumulation is the quire's job for bposit: bounding the taper does not make
// TwoSum or TwoProduct exact (docs/number-systems/bposit.md).  quire_traits sizes the
// accumulator from (nbits, rs, es) so that every product of two bposits lands in it
// exactly; quire_mul forms the unrounded product, and quire_resolve rounds the sum once,
// through bposit's own encoder -- so a tiny or huge result saturates to +/-minpos or
// +/-maxpos as the type does, rather than to zero.  fma(a, b, c) is the shortest such
// sum, a*b + c, though it needs no quire: a 256-bit window holds it exactly (#2336).
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <bit>
#include <memory>
#include <vector>
#include <universal/number/quire/quire.hpp>   // generalized quire

namespace sw { namespace universal {

// the exact, unrounded product of two bposits
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
blocktriple<bposit<nbits, rs, es, bt>::fbits, BlockTripleOperator::MUL, bt>
quire_mul(const bposit<nbits, rs, es, bt>& lhs, const bposit<nbits, rs, es, bt>& rhs) {
	using B = bposit<nbits, rs, es, bt>;
	blocktriple<B::fbits, BlockTripleOperator::MUL, bt> a, b, product;
	if (lhs.isnar() || rhs.isnar()) { product.setnan(); return product; }
	if (lhs.iszero() || rhs.iszero()) { product.setzero(); return product; }
	lhs.normalize(a);
	rhs.normalize(b);
	product.mul(a, b);
	return product;
}

// round the quire's exact sum into a bposit, once
template<unsigned nbits, unsigned rs, unsigned es, typename bt, unsigned capacity, typename LimbType>
bposit<nbits, rs, es, bt> quire_resolve(const quire<bposit<nbits, rs, es, bt>, capacity, LimbType>& q) {
	using B = bposit<nbits, rs, es, bt>;
	B result;
	if (q.isnar())  { result.setnar(); return result; }  // any non-finite state: a posit has no infinities (#2019)
	if (q.isoverflow()) return B(q.sign() ? SpecificValue::maxneg : SpecificValue::maxpos);   // a sum past the accumulator saturates (#2094)
	if (q.iszero()) { result.setzero(); return result; }
	constexpr unsigned rp = quire_traits<B>::radix_point;
	const int s = q.scale();                                    // the sum's binary scale
	const int msb = s + static_cast<int>(rp);                    // its leading bit in the accumulator
	constexpr unsigned qf = B::fbits + 2u;                       // every fraction bit, a guard and one more
	std::uint64_t frac = 0;
	for (unsigned i = 0; i < qf; ++i) {
		const int bit = msb - 1 - static_cast<int>(i);
		frac = (frac << 1) | ((bit >= 0 && q[static_cast<unsigned>(bit)]) ? 1ull : 0ull);
	}
	const int below = msb - 1 - static_cast<int>(qf);
	const bool sticky = (below >= 0) && q.anyAfter(static_cast<unsigned>(below));
	result.setbits(B::encode(q.sign(), s, frac, qf, sticky));
	return result;
}

namespace bposit_fma {

// a 256-bit unsigned integer, least significant word first: the window of the exact a*b + c
struct u256 {
	std::uint64_t w[4]{};
	bool iszero() const noexcept { return (w[0] | w[1] | w[2] | w[3]) == 0u; }
	bool bit(int i) const noexcept { return i >= 0 && i < 256 && ((w[i / 64] >> (i % 64)) & 1u) != 0u; }
	int msb() const noexcept {                       // -1 for 0
		for (int i = 3; i >= 0; --i) if (w[i] != 0u) return 64 * i + 63 - std::countl_zero(w[i]);
		return -1;
	}
	// any bit below position i set
	bool any_below(int i) const noexcept {
		for (int k = 0; k < 4 && 64 * k < i; ++k) {
			const int top = i - 64 * k;
			const std::uint64_t mask = (top >= 64) ? ~0ull : ((std::uint64_t(1) << top) - 1u);
			if ((w[k] & mask) != 0u) return true;
		}
		return false;
	}
};

inline int compare(const u256& a, const u256& b) noexcept {
	for (int i = 3; i >= 0; --i) if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
	return 0;
}
inline u256 add(const u256& a, const u256& b) noexcept {
	u256 r;
	std::uint64_t carry = 0;
	for (int i = 0; i < 4; ++i) {
		const std::uint64_t s = a.w[i] + carry;
		const std::uint64_t c1 = (s < carry) ? 1u : 0u;
		r.w[i] = s + b.w[i];
		carry = c1 + ((r.w[i] < s) ? 1u : 0u);
	}
	return r;
}
inline u256 subtract(const u256& a, const u256& b) noexcept {   // a >= b
	u256 r;
	std::uint64_t borrow = 0;
	for (int i = 0; i < 4; ++i) {
		const std::uint64_t d = a.w[i] - b.w[i];
		const std::uint64_t b1 = (a.w[i] < b.w[i]) ? 1u : 0u;
		r.w[i] = d - borrow;
		borrow = b1 + ((d < borrow) ? 1u : 0u);
	}
	return r;
}

// the 128-bit integer {hi, lo} placed with its bit 0 at position `at` of the window. Bits that
// would fall below position 0 are jammed into bit 0: the window's 254 bits sit far above the 64
// that the rounding reads, so a jammed sticky bit rounds exactly as the lost bits would.
inline u256 place(std::uint64_t hi, std::uint64_t lo, int at) noexcept {
	u256 r;
	if (at >= 0) {
		const int wsh = at / 64, bsh = at % 64;
		const std::uint64_t src[2] = { lo, hi };
		for (int i = 0; i < 2; ++i) {
			if (src[i] == 0u) continue;
			const int k = i + wsh;
			if (k < 4) r.w[k] |= src[i] << bsh;
			if (bsh != 0 && k + 1 < 4) r.w[k + 1] |= src[i] >> (64 - bsh);
		}
		return r;
	}
	const int drop = -at;
	if (drop >= 128) { r.w[0] = ((hi | lo) != 0u) ? 1u : 0u; return r; }
	std::uint64_t nlo, nhi;
	bool lost;
	if (drop >= 64) {
		const int d = drop - 64;
		nlo = (d == 0) ? hi : (hi >> d);
		nhi = 0;
		lost = (lo != 0u) || (d != 0 && (hi & ((std::uint64_t(1) << d) - 1u)) != 0u);
	}
	else {
		nlo = (drop == 0) ? lo : ((lo >> drop) | (hi << (64 - drop)));
		nhi = (drop == 0) ? hi : (hi >> drop);
		lost = (drop != 0) && (lo & ((std::uint64_t(1) << drop) - 1u)) != 0u;
	}
	r.w[0] = nlo | (lost ? 1u : 0u);
	r.w[1] = nhi;
	return r;
}

// a * b, exactly, from 32-bit halves
inline void mul64(std::uint64_t a, std::uint64_t b, std::uint64_t& hi, std::uint64_t& lo) noexcept {
	const std::uint64_t a0 = a & 0xFFFF'FFFFull, a1 = a >> 32, b0 = b & 0xFFFF'FFFFull, b1 = b >> 32;
	const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
	const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFF'FFFFull) + (p10 & 0xFFFF'FFFFull);
	hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
	lo = (mid << 32) | (p00 & 0xFFFF'FFFFull);
}

inline int bit_width128(std::uint64_t hi, std::uint64_t lo) noexcept {
	return (hi != 0u) ? 128 - std::countl_zero(hi) : 64 - std::countl_zero(lo);
}

} // namespace bposit_fma

// fused multiply-add: a*b + c, rounded once
// The exact sum is formed in a 256-bit window and rounded once through bposit's encoder, which
// saturates as the type does. The product of two significands has at most 124 bits and c's at most
// 62. Until #2336 this went through a quire: 2 MB on the stack at bposit<64,4,20>, a crash, and a
// whole quire built and resolved per call, 3x to 40x the cost of a multiply and an add.  This is
// the std::fma contract; the ADL two-step `using std::fma; fma(a, b, c)` finds it.
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> fma(const bposit<nbits, rs, es, bt>& a, const bposit<nbits, rs, es, bt>& b,
                              const bposit<nbits, rs, es, bt>& c) {
	using B = bposit<nbits, rs, es, bt>;
	using namespace bposit_fma;
	if (a.isnar() || b.isnar() || c.isnar()) { B nar; nar.setnar(); return nar; }
	if (a.iszero() || b.iszero()) return c;
	if (c.iszero()) return a * b;                                // one rounding of the exact product
	const auto da = a.decode_fields(), db = b.decode_fields(), dc = c.decode_fields();
	const bool pneg = da.negative != db.negative;
	std::uint64_t phi, plo;
	mul64((std::uint64_t(1) << da.nf) | da.frac, (std::uint64_t(1) << db.nf) | db.frac, phi, plo);
	const int pe = (da.scale - static_cast<int>(da.nf)) + (db.scale - static_cast<int>(db.nf));   // a*b = P 2^pe
	const std::uint64_t C = (std::uint64_t(1) << dc.nf) | dc.frac;
	const int ce = dc.scale - static_cast<int>(dc.nf);                                           // c = C 2^ce
	const int ptop = pe + bit_width128(phi, plo) - 1, ctop = dc.scale;
	const int T = (ptop > ctop) ? ptop : ctop;                   // the leading bit of the larger term
	constexpr int lead = 253;                                    // ... sits here, a carry above it
	const u256 P = place(phi, plo, pe - (T - lead));
	const u256 Q = place(0u, C, ce - (T - lead));
	bool negative = pneg;
	u256 R;
	if (pneg == dc.negative) R = add(P, Q);
	else {
		const int cmp = compare(P, Q);
		if (cmp == 0) return B(0);                                  // exact cancellation
		R = (cmp > 0) ? subtract(P, Q) : subtract(Q, P);
		negative = (cmp > 0) ? pneg : dc.negative;
	}
	const int m = R.msb();
	std::uint64_t frac = 0;                                      // the 63 bits below the leading one
	for (int i = 1; i <= 63; ++i) frac = (frac << 1) | (R.bit(m - i) ? 1u : 0u);
	const bool sticky = R.any_below(m - 63);
	B result;
	result.setbits(B::encode(negative, m + (T - lead), frac, 63u, sticky));
	return result;
}

// the accumulator width, sign excluded
template<unsigned nbits, unsigned rs, unsigned es, unsigned capacity = 30>
constexpr unsigned bposit_quire_size() {
	return quire_traits<bposit<nbits, rs, es, std::uint8_t>>::range + capacity;
}

// The stride forms take n as the INDEX bound, not the product count: they accumulate
// x[k*incx] * y[k*incy] for every k with k*incx < n and k*incy < n, so about n / max(incx, incy)
// products.  BLAS dot takes n as the count; pass n = count * inc for that.  Every fdp header
// (posit, bposit, cfloat, fixpnt, lns, dbns) uses this one meaning (#2080).
//
// A zero stride, or an index past either vector, is the caller's error and gives NaR in every
// build, as posit's fdp does since #2071 (#2080).  The asserts these replace vanished under
// NDEBUG, leaving an endless loop or an out-of-bounds read.

// fused dot product into a caller-supplied quire, with strides
template<typename Qy, typename Vector>
void fdp_qc(Qy& sum_of_products, std::size_t n, const Vector& x, std::size_t incx, const Vector& y, std::size_t incy,
            std::enable_if_t<is_bposit<typename Vector::value_type>, int> = 0) {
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

// The quire of a wide configuration is large: 2 MB at bposit<64,4,20>, which overflows a thread's
// stack. fdp and fdp_stride hold one larger than 64 KB on the heap (#2336).
template<typename Scalar, bool on_heap = (sizeof(quire<Scalar>) > 65536u)>
class fdp_accumulator {
public:
	quire<Scalar>& get() noexcept { return q; }
private:
	quire<Scalar> q;
};
template<typename Scalar>
class fdp_accumulator<Scalar, true> {
public:
	fdp_accumulator() : q(std::make_unique<quire<Scalar>>()) {}
	quire<Scalar>& get() noexcept { return *q; }
private:
	std::unique_ptr<quire<Scalar>> q;
};

// fused dot product with strides, rounded once
template<typename Vector>
enable_if_bposit<typename Vector::value_type, typename Vector::value_type>
fdp_stride(std::size_t n, const Vector& x, std::size_t incx, const Vector& y, std::size_t incy) {
	using Scalar = typename Vector::value_type;
	Scalar nar;
	nar.setnar();
	if (n == 0) return Scalar(0);
	if (incx == 0 || incy == 0) return nar;
	fdp_accumulator<Scalar> accumulator;
	auto& q = accumulator.get();
	for (std::size_t ix = 0, iy = 0; ix < n && iy < n; ix += incx, iy += incy) {
		if (ix >= x.size() || iy >= y.size()) return nar;
		q += quire_mul(x[ix], y[iy]);
	}
	return quire_resolve(q);
}

// fused dot product, rounded once
template<typename Vector>
enable_if_bposit<typename Vector::value_type, typename Vector::value_type>
fdp(const Vector& x, const Vector& y) {
	using Scalar = typename Vector::value_type;
	const std::size_t n = x.size();
	// a y shorter than x gives NaR, in every build (#2080): the assert vanished under NDEBUG and
	// the loop read past y
	if (n > y.size()) { Scalar nar; nar.setnar(); return nar; }
	fdp_accumulator<Scalar> accumulator;
	auto& q = accumulator.get();
	for (std::size_t i = 0; i < n; ++i) q += quire_mul(x[i], y[i]);
	return quire_resolve(q);
}

}} // namespace sw::universal
