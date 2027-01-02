#pragma once
// bpoxel_impl.hpp: implementation of the bpoxel, a bounded posit with an uncertainty bit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A bpoxel<nbits, rs, es> is the lattice of a bposit<nbits - 1, rs, es> with one trailing
// uncertainty bit: the bounded tile of bvalid (Epic #1632), as poxel<nbits, es> is the tile of
// valid (#1631).
//
//   [ sign | regime: 2..rs bits | exponent: es bits | fraction | ubit ]
//     \____________ bposit<nbits-1, rs, es> _____________/
//
//   ubit 0   exactly the b-posit value p
//   ubit 1   the open interval (p, next(p)) to the next b-posit on the projective circle
//
// Read as a two's-complement integer, the nbits pattern T = 2 P + u orders the tiles around the
// ring, alternating exact value and open interval, because b-posit encodings are monotonic;
// negation is the two's-complement negation of T.  Every real maps to exactly one tile, so
// conversion never rounds: the exact tile if the value is a lattice point, otherwise the one
// open tile that contains it.  At the ends that gives (maxpos, inf) above maxpos,
// (0, minpos) below minpos, and (-inf, -maxpos) below -maxpos.  b-posit's minpos is not a
// power of two (0...01 is 2^minscale (1 + 2^-F_min)), so a value in [2^minscale, minpos) is in
// (0, minpos) as well.
//
// What the bound buys: every b-posit keeps at least F_min = nbits - 1 - 1 - rs - es fraction
// bits, so an open tile's relative width is at most 2^-F_min at every magnitude.  A poxel's
// tiles near maxpos and minpos span whole powers of 2^(2^es).
//
// Arithmetic has poxel's sticky-flag semantics: it computes on the operands' stored lower
// endpoints, places the exact result in its tile, and sets the ubit if that result is inexact
// OR either operand was an open tile.  Enclosure is the job of a pair of tiles (bvalid, #2377).
// The lower end of (-inf, -maxpos) is -inf, and arithmetic computes on it as IEEE does
// (#2380): -inf + x and -inf * (x > 0) stay in (-inf, -maxpos), -inf * (x < 0) and
// x - (-inf) go to (maxpos, inf), x / -inf to the zero side, and -inf - (-inf), -inf * 0
// and -inf / -inf are NaR.  Every other tile's lower end is finite, (maxpos, inf)'s is maxpos.
//
// Width: tiles up to 64 bits, b-posit lattices up to 63; the bposit codec is 64-bit (#1632).
#if !defined(BPOXEL_THROW_ARITHMETIC_EXCEPTION)
#define BPOXEL_THROW_ARITHMETIC_EXCEPTION 0
#endif
#if !defined(BPOSIT_THROW_ARITHMETIC_EXCEPTION)
#define BPOSIT_THROW_ARITHMETIC_EXCEPTION BPOXEL_THROW_ARITHMETIC_EXCEPTION
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <universal/utility/bit_cast.hpp>
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/internal/blocktriple/blocktriple.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/bposit/core.hpp>
#include <universal/number/bpoxel/exceptions.hpp>

namespace sw { namespace universal {

template<unsigned _nbits, unsigned _rs, unsigned _es, typename bt = std::uint8_t>
class bpoxel {
public:
	static_assert(_nbits <= 64, "bpoxel: tiles up to 64 bits: the bposit codec is 64-bit (#1632)");

	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned rs    = _rs;
	static constexpr unsigned es    = _es;
	static constexpr unsigned lbits = nbits - 1;                     // the lattice: bposit<lbits, rs, es>

	using BlockType    = bt;
	using BlockBinary  = blockbinary<nbits, bt, BinaryNumberType::Signed>;
	using lattice_type = bposit<lbits, rs, es, bt>;                  // its static_asserts bound rs and es

	static constexpr unsigned fbits    = lattice_type::fbits;        // most fraction bits (2-bit regime)
	static constexpr unsigned fbitsmin = lattice_type::fbitsmin;     // fraction bits at every magnitude
	static constexpr int      maxscale = lattice_type::maxscale;
	static constexpr int      minscale = lattice_type::minscale;

	// the codec's integers: a pattern is a uint64_t masked to nbits, a lattice index an int64_t
	using word_type    = std::uint64_t;
	using index_type   = std::int64_t;
	using pattern_type = std::uint64_t;

	// trivially constructible: no member initializers
	bpoxel() = default;
	constexpr bpoxel(const bpoxel&) = default;
	constexpr bpoxel(bpoxel&&) = default;
	constexpr bpoxel& operator=(const bpoxel&) = default;
	constexpr bpoxel& operator=(bpoxel&&) = default;

	constexpr bpoxel(const SpecificValue code) noexcept : _block{} {
		switch (code) {
		case SpecificValue::maxpos: maxpos(); break;
		case SpecificValue::minpos: minpos(); break;
		case SpecificValue::minneg: minneg(); break;
		case SpecificValue::maxneg: maxneg(); break;
		case SpecificValue::infpos: setpattern(tile_pattern(lattice_maxpos, true)); break;          // (maxpos, inf)
		case SpecificValue::infneg: setpattern(tile_pattern(lattice_nar, true)); break;            // (-inf, -maxpos)
		case SpecificValue::qnan:
		case SpecificValue::snan:
		case SpecificValue::nar:    setnar(); break;
		case SpecificValue::zero:
		default:                    setzero(); break;
		}
	}

	constexpr bpoxel(signed char v)        noexcept : _block{} { *this = v; }
	constexpr bpoxel(short v)              noexcept : _block{} { *this = v; }
	constexpr bpoxel(int v)                noexcept : _block{} { *this = v; }
	constexpr bpoxel(long v)               noexcept : _block{} { *this = v; }
	constexpr bpoxel(long long v)          noexcept : _block{} { *this = v; }
	constexpr bpoxel(char v)               noexcept : _block{} { *this = v; }
	constexpr bpoxel(unsigned char v)      noexcept : _block{} { *this = v; }
	constexpr bpoxel(unsigned short v)     noexcept : _block{} { *this = v; }
	constexpr bpoxel(unsigned int v)       noexcept : _block{} { *this = v; }
	constexpr bpoxel(unsigned long v)      noexcept : _block{} { *this = v; }
	constexpr bpoxel(unsigned long long v) noexcept : _block{} { *this = v; }
	CONSTEXPRESSION bpoxel(float v)        noexcept : _block{} { *this = v; }
	CONSTEXPRESSION bpoxel(double v)       noexcept : _block{} { *this = v; }
	bpoxel(long double v)                  noexcept : _block{} { *this = v; }

	constexpr bpoxel& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
	constexpr bpoxel& operator=(short rhs)              noexcept { return convert_signed(rhs); }
	constexpr bpoxel& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	constexpr bpoxel& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	constexpr bpoxel& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	constexpr bpoxel& operator=(char rhs)               noexcept {
		if constexpr (std::is_signed_v<char>) return convert_signed(rhs);
		else return convert_unsigned(static_cast<unsigned char>(rhs));
	}
	constexpr bpoxel& operator=(unsigned char rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr bpoxel& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
	constexpr bpoxel& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	constexpr bpoxel& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr bpoxel& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	CONSTEXPRESSION bpoxel& operator=(float rhs)        noexcept { return convert_double(static_cast<double>(rhs)); }
	CONSTEXPRESSION bpoxel& operator=(double rhs)       noexcept { return convert_double(rhs); }
	bpoxel& operator=(long double rhs)                  noexcept { return convert_long_double(rhs); }

	// Conversion out yields the tile's lower endpoint, as poxel does; (-inf, -maxpos) gives
	// -infinity.  lower() and upper() name both ends explicitly, each rounded once into Real.
	explicit operator float()       const noexcept { return lower<float>(); }
	explicit operator double()      const noexcept { return lower<double>(); }
	explicit operator long double() const noexcept { return lower<long double>(); }
	explicit operator int()         const noexcept { return static_cast<int>(lower<double>()); }
	explicit operator long long()   const noexcept { return static_cast<long long>(lower<long double>()); }

	template<typename Real = double>
	Real lower() const noexcept {
		if (isnar()) return std::numeric_limits<Real>::quiet_NaN();
		const index_type P = lattice();
		if (P == lattice_nar) return -std::numeric_limits<Real>::infinity();   // the (-inf, -maxpos) tile
		return lattice_value<Real>(P);
	}
	template<typename Real = double>
	Real upper() const noexcept {
		if (isnar()) return std::numeric_limits<Real>::quiet_NaN();
		const index_type P = lattice();
		if (!ubit()) return lattice_value<Real>(P);
		if (P == lattice_maxpos) return std::numeric_limits<Real>::infinity();  // the (maxpos, inf) tile
		return lattice_value<Real>(next_lattice(P));
	}

	// bposit<nbits - 1, rs, es> is the lattice itself, so its patterns are the bits above the
	// ubit.  From a b-posit: the exact tile at its value (NaR to NaR).  To a b-posit: the tile's
	// lower endpoint, which sends (-inf, -maxpos) to NaR.
	template<typename pbt>
	constexpr bpoxel(const bposit<lbits, rs, es, pbt>& p) noexcept : _block{} { *this = p; }
	template<typename pbt>
	constexpr bpoxel& operator=(const bposit<lbits, rs, es, pbt>& p) noexcept { return setbits(p.raw() << 1); }
	template<typename pbt>
	explicit constexpr operator bposit<lbits, rs, es, pbt>() const noexcept {
		bposit<lbits, rs, es, pbt> p;
		p.setbits(raw() >> 1);
		return p;
	}

	// arithmetic: sticky-flag semantics (see the file comment)
	constexpr bpoxel operator-() const noexcept {
		bpoxel r;
		r.setpattern(negate_pattern(pattern()));             // NaR and exact zero map to themselves
		return r;
	}
	constexpr bpoxel& operator+=(const bpoxel& rhs) {
		if (isnar() || rhs.isnar()) return nar_operand();
		if (lower_is_neginf() || rhs.lower_is_neginf()) return setinf(true);  // -inf + x = -inf
		const bool uncertain = ubit() || rhs.ubit();
		if (lower_is_zero() && rhs.lower_is_zero()) { setpattern(tile_pattern(index_type(0), uncertain)); return *this; }
		if (lower_is_zero()) { *this = rhs; return mark(uncertain); }
		if (rhs.lower_is_zero()) return mark(uncertain);
		blocktriple<fbits, BlockTripleOperator::ADD, bt> a, b, sum;
		normalize(a);
		rhs.normalize(b);
		sum.add(a, b);
		return assign(sum, uncertain);
	}
	// a - b on the stored lower ends: not a + (-b), because negating the open tile (p, next)
	// gives (-next, -p), whose stored end is -next
	constexpr bpoxel& operator-=(const bpoxel& rhs) {
		if (isnar() || rhs.isnar()) return nar_operand();
		if (rhs.lower_is_neginf()) { if (lower_is_neginf()) { setnar(); return *this; } return setinf(false); }   // x - (-inf) = +inf
		if (lower_is_neginf()) return setinf(true);                  // -inf - x = -inf
		const bool uncertain = ubit() || rhs.ubit();
		if (rhs.lower_is_zero()) { if (lower_is_zero()) setpattern(tile_pattern(index_type(0), uncertain)); return mark(uncertain); }
		if (lower_is_zero()) {                                       // 0 - b: the exact tile at -lower(b)
			setpattern(tile_pattern(negate_lattice(rhs.lattice()), false));
			return mark(uncertain);
		}
		blocktriple<fbits, BlockTripleOperator::ADD, bt> a, b, difference;
		normalize(a);
		rhs.normalize(b);
		b.setsign(!b.sign());
		difference.add(a, b);
		return assign(difference, uncertain);
	}
	constexpr bpoxel& operator*=(const bpoxel& rhs) {
		if (isnar() || rhs.isnar()) return nar_operand();
		if (lower_is_neginf() || rhs.lower_is_neginf()) {             // -inf * x: infinite, of the product's sign
			if (lower_is_zero() || rhs.lower_is_zero()) { setnar(); return *this; }   // -inf * 0
			return setinf(sign() != rhs.sign());
		}
		const bool uncertain = ubit() || rhs.ubit();
		if (lower_is_zero() || rhs.lower_is_zero()) { setpattern(tile_pattern(index_type(0), uncertain)); return *this; }
		blocktriple<fbits, BlockTripleOperator::MUL, bt> a, b, product;
		normalize(a);
		rhs.normalize(b);
		product.mul(a, b);
		return assign(product, uncertain);
	}
	constexpr bpoxel& operator/=(const bpoxel& rhs) {
#if BPOXEL_THROW_ARITHMETIC_EXCEPTION
		if (rhs.lower_is_zero()) throw bpoxel_divide_by_zero{};     // exact zero and the (0, minpos) tile alike
		if (rhs.isnar())  throw bpoxel_divide_by_nar{};
		if (isnar())      throw bpoxel_numerator_is_nar{};
#else
		if (rhs.iszero() || rhs.isnar() || isnar()) { setnar(); return *this; }
#endif
		if (rhs.lower_is_zero()) { setnar(); return *this; }        // (0, minpos) as divisor: its representative is 0
		if (lower_is_neginf()) {                                     // -inf / x: infinite, of the quotient's sign
			if (rhs.lower_is_neginf()) { setnar(); return *this; }  // -inf / -inf
			return setinf(!rhs.sign());
		}
		if (rhs.lower_is_neginf()) { setpattern(tile_pattern(index_type(0), true)); return *this; }   // x / -inf = 0
		const bool uncertain = ubit() || rhs.ubit();
		if (lower_is_zero()) { setpattern(tile_pattern(index_type(0), uncertain)); return *this; }
		blocktriple<fbits, BlockTripleOperator::DIV, bt> a, b, ratio;
		normalize(a);
		rhs.normalize(b);
		ratio.div(a, b);
		return assign(ratio, uncertain);
	}

	// ++ and -- step to the adjacent tile on the ring
	constexpr bpoxel& operator++() noexcept { setpattern(pattern() + pattern_type(1)); return *this; }
	constexpr bpoxel  operator++(int) noexcept { bpoxel t(*this); ++(*this); return t; }
	constexpr bpoxel& operator--() noexcept { setpattern(pattern() - pattern_type(1)); return *this; }
	constexpr bpoxel  operator--(int) noexcept { bpoxel t(*this); --(*this); return t; }

	// queries
	constexpr bool ubit()    const noexcept { return _block.test(0); }
	constexpr bool isexact() const noexcept { return !ubit(); }
	constexpr bool isnar()   const noexcept { return raw() == nar_pattern; }     // the sign bit alone
	constexpr bool iszero()  const noexcept { return _block.iszero(); }          // exactly zero
	constexpr bool sign()    const noexcept { return _block.test(nbits - 1); }   // the lower end is negative
	constexpr bool isneg()   const noexcept { return sign(); }
	constexpr bool ispos()   const noexcept { return !sign(); }
	// the lattice index P of T = 2 P + u, as a signed lbits-bit integer
	constexpr index_type lattice() const noexcept { return key() >> 1; }
	// the tile's key: the pattern read as a signed nbits-bit integer, its place on the ring
	constexpr index_type key() const noexcept { return signed_value(raw()); }
	constexpr bpoxel& setkey(const index_type& k) noexcept { return setbits(static_cast<std::uint64_t>(k)); }

	// setters and bit access
	constexpr void clear()   noexcept { _block.clear(); }
	constexpr void setzero() noexcept { _block.clear(); }
	constexpr void setnar()  noexcept { setpattern(tile_pattern(lattice_nar, false)); }
	constexpr bpoxel& maxpos() noexcept { setpattern(tile_pattern(lattice_maxpos, false)); return *this; }
	constexpr bpoxel& minpos() noexcept { setpattern(tile_pattern(index_type(1), false)); return *this; }
	constexpr bpoxel& minneg() noexcept { setpattern(tile_pattern(index_type(-1), false)); return *this; }
	constexpr bpoxel& maxneg() noexcept { setpattern(tile_pattern(-lattice_maxpos, false)); return *this; }
	constexpr bpoxel& setbits(std::uint64_t value) noexcept { _block.setbits(value & pattern_mask); return *this; }
	constexpr bpoxel& setpattern(const pattern_type& p) noexcept { return setbits(p); }
	constexpr pattern_type pattern() const noexcept { return raw(); }
	constexpr bpoxel& setbit(unsigned index, bool v = true) noexcept { _block.setbit(index, v); return *this; }
	constexpr bpoxel& setubit(bool v = true) noexcept { _block.setbit(0, v); return *this; }
	constexpr BlockBinary bits() const noexcept { return _block; }
	constexpr std::uint64_t raw() const noexcept { return _block.to_ull() & pattern_mask; }

	// the b-posit fields of a lattice point P (non-zero, non-NaR)
	using fields = typename lattice_type::fields;
	static constexpr fields decode_lattice(const index_type& P) noexcept {
		return lattice_type::decode(static_cast<std::uint64_t>(P) & lattice_mask);
	}
	// the real value of lattice point P, rounded once into Real (NaN for the NaR index)
	template<typename Real>
	static Real lattice_point(const index_type& P) noexcept { return lattice_value<Real>(P); }

	// The tile of (-1)^neg (1 + frac / 2^q) 2^scale, frac < 2^q, with `sticky` standing in for
	// nonzero bits below frac: truncate the b-posit encoding of the magnitude and note whether
	// any bit was dropped.  Exact gives T = 2 P; inexact gives the open tile 2 P + 1 whose
	// interval contains the value -- above the truncated magnitude when positive, below it
	// when negative.  Pre: q <= 63.  Returns the pattern.
	static constexpr pattern_type encode(bool neg, int scale, std::uint64_t frac, unsigned q, bool sticky) noexcept {
		std::uint64_t m = 0;                                       // truncated magnitude pattern
		bool dropped = sticky;
		if (scale > maxscale) {                                    // above maxpos
			m = static_cast<std::uint64_t>(lattice_maxpos);
			dropped = true;
		}
		else if (scale < minscale) {                              // below minpos
			dropped = true;
		}
		else {
			// floor division by 2^es as a shift and a mask (#2342: MSVC miscompiles / and % here)
			constexpr int useed = 1 << es;
			const int r = scale >> es;
			const int e = scale & (useed - 1);
			unsigned rlen = 0;
			std::uint64_t regime = 0;
			if (r >= 0) {
				const unsigned run = static_cast<unsigned>(r) + 1u;
				if (run < rs) { rlen = run + 1u; regime = ((1ull << run) - 1ull) << 1; }   // 1..10
				else          { rlen = rs;       regime = (1ull << rs) - 1ull; }          // capped: no terminator
			}
			else {
				const unsigned run = static_cast<unsigned>(-r);
				if (run < rs) { rlen = run + 1u; regime = 1ull; }                         // 0..01
				else          { rlen = rs;       regime = 0ull; }                         // capped: no terminator
			}
			const unsigned nf = lbits - 1u - rlen - es;             // >= fbitsmin >= 1
			const std::uint64_t head = (regime << es) | static_cast<std::uint64_t>(e);
			std::uint64_t keep = 0;
			if (q <= nf) {
				keep = frac << (nf - q);
			}
			else {
				const unsigned drop = q - nf;
				keep    = frac >> drop;
				dropped = dropped || (frac & ((1ull << drop) - 1ull)) != 0ull;
			}
			m = (head << nf) | keep;
			// 2^minscale (1 + f) truncated to the zero pattern lies in [2^minscale, minpos): the
			// zero pattern is 0, not 2^minscale, so the value is in the open tile (0, minpos)
			if (m == 0ull) dropped = true;
		}
		const index_type P = static_cast<index_type>(m);
		if (!neg) return tile_pattern(P, dropped);
		// negative: the exact tile is -P; an inexact value lies below -(magnitude), in the open
		// tile that starts at -(m + 1) -- NaR, the (-inf, -maxpos) tile, when m is maxpos
		return dropped ? tile_pattern(negate_lattice(P + index_type(1)), true) : tile_pattern(negate_lattice(P), false);
	}

	// decompose the lower endpoint for blocktriple arithmetic, as the b-posit lattice point does
	template<BlockTripleOperator op>
	constexpr void normalize(blocktriple<fbits, op, bt>& tgt) const noexcept {
		index_type P = lattice();
		if (P == lattice_nar) P = -lattice_maxpos;               // not reached: the operators handle the -inf end first
		lattice_type p;
		p.setbits(static_cast<std::uint64_t>(P) & lattice_mask);
		p.normalize(tgt);
	}

	// place an exact blocktriple result in its tile; `uncertain` forces the ubit
	template<BlockTripleOperator op>
	constexpr bpoxel& assign(const blocktriple<fbits, op, bt>& v, bool uncertain) noexcept {
		if (v.isnan() || v.isinf()) { setnar(); return *this; }
		if (v.iszero()) { setpattern(tile_pattern(index_type(0), uncertain)); return *this; }
		using BT = blocktriple<fbits, op, bt>;
		const int sigScale = v.significandscale();
		const int msbPos = static_cast<int>(BT::radix) + sigScale;   // the hidden bit
		constexpr unsigned q = fbits + 2u;                           // every fraction bit, and two more
		const std::uint64_t frac = lattice_type::bit_window(v, msbPos - static_cast<int>(q), q);
		const int below = msbPos - 1 - static_cast<int>(q);          // highest bit not extracted
		const bool sticky = (below >= 0) && v.any(static_cast<unsigned>(below));
		setpattern(encode(v.sign(), v.scale() + sigScale, frac, q, sticky));
		return mark(uncertain);
	}

	static constexpr std::uint64_t pattern_mask   = (nbits >= 64) ? ~0ull : ((1ull << nbits) - 1ull);
	static constexpr std::uint64_t lattice_mask   = (1ull << lbits) - 1ull;
	static constexpr std::uint64_t nar_pattern    = 1ull << (nbits - 1);             // the exact NaR tile
	static constexpr index_type    lattice_nar    = -(index_type(1) << (lbits - 1)); // P of NaR
	static constexpr index_type    lattice_maxpos = (index_type(1) << (lbits - 1)) - index_type(1);

	static constexpr pattern_type negate_pattern(const pattern_type& p) noexcept { return (~p + 1ull) & pattern_mask; }
	static constexpr pattern_type tile_pattern(const index_type& P, bool u) noexcept {
		return ((static_cast<std::uint64_t>(P) << 1) | (u ? 1ull : 0ull)) & pattern_mask;
	}
	// signed value of an nbits pattern
	static constexpr index_type signed_value(const pattern_type& p) noexcept {
		if constexpr (nbits == 64) return static_cast<std::int64_t>(p);
		else return ((p >> (nbits - 1)) & 1ull) ? static_cast<std::int64_t>(p | ~pattern_mask) : static_cast<std::int64_t>(p);
	}

private:
	BlockBinary _block;

	constexpr bpoxel& mark(bool uncertain) noexcept { if (uncertain) setubit(true); return *this; }
	// the stored lower endpoint is zero: exact 0, or the (0, minpos) tile
	constexpr bool lower_is_zero() const noexcept { return lattice() == 0; }
	// the stored lower endpoint is -inf: the (-inf, -maxpos) tile
	constexpr bool lower_is_neginf() const noexcept { return lattice() == lattice_nar && ubit(); }
	// an infinite result: the end tile whose lower end it is, (-inf, -maxpos) or (maxpos, inf)
	constexpr bpoxel& setinf(bool negative) noexcept { setpattern(tile_pattern(negative ? lattice_nar : lattice_maxpos, true)); return *this; }

	constexpr bpoxel& nar_operand() {
#if BPOXEL_THROW_ARITHMETIC_EXCEPTION
		throw bpoxel_operand_is_nar{};
#else
		setnar();
		return *this;
#endif
	}

	// lattice arithmetic on lbits-bit two's complement
	static constexpr index_type negate_lattice(const index_type& P) noexcept {
		if (P == lattice_nar) return lattice_nar;
		if (P == lattice_maxpos + index_type(1)) return lattice_nar;   // -(maxpos + 1): NaR
		return -P;
	}
	static constexpr index_type next_lattice(const index_type& P) noexcept {
		return (P == lattice_maxpos) ? lattice_nar : P + index_type(1);
	}
	// the b-posit's own conversion, which rounds once
	template<typename Real>
	static Real lattice_value(const index_type& P) noexcept {
		if (P == 0) return Real(0);
		if (P == lattice_nar) return std::numeric_limits<Real>::quiet_NaN();
		lattice_type p;
		p.setbits(static_cast<std::uint64_t>(P) & lattice_mask);
		return static_cast<Real>(p);
	}

	template<typename UnsignedInt>
	constexpr bpoxel& convert_magnitude(bool neg, UnsignedInt v) noexcept {
		const std::uint64_t mag = static_cast<std::uint64_t>(v);
		if (mag == 0ull) { setzero(); return *this; }
		const unsigned msb = static_cast<unsigned>(std::bit_width(mag)) - 1u;
		const std::uint64_t frac = (msb == 0u) ? 0ull : (mag & ((1ull << msb) - 1ull));
		setpattern(encode(neg, static_cast<int>(msb), frac, msb, false));
		return *this;
	}
	template<typename SignedInt>
	constexpr bpoxel& convert_signed(SignedInt v) noexcept {
		const bool neg = v < 0;
		const std::uint64_t mag = neg ? (0ull - static_cast<std::uint64_t>(static_cast<long long>(v))) : static_cast<std::uint64_t>(v);
		return convert_magnitude(neg, mag);
	}
	template<typename UnsignedInt>
	constexpr bpoxel& convert_unsigned(UnsignedInt v) noexcept { return convert_magnitude(false, v); }

	CONSTEXPRESSION bpoxel& convert_double(double v) noexcept {
		const std::uint64_t u = sw::bit_cast<std::uint64_t>(v);
		const bool neg = (u >> 63) != 0ull;
		const unsigned biased = static_cast<unsigned>((u >> 52) & 0x7FFull);
		std::uint64_t frac = u & 0x000F'FFFF'FFFF'FFFFull;
		if (biased == 0x7FFu) {
			if (frac != 0ull) { setnar(); return *this; }                 // NaN
			setpattern(neg ? tile_pattern(lattice_nar, true) : tile_pattern(lattice_maxpos, true));   // +/-inf: the end tiles
			return *this;
		}
		if (biased == 0u) {
			if (frac == 0ull) { setzero(); return *this; }
			const unsigned msb = static_cast<unsigned>(std::bit_width(frac)) - 1u;
			frac &= (msb == 0u) ? 0ull : ((1ull << msb) - 1ull);
			setpattern(encode(neg, static_cast<int>(msb) - 1074, frac, msb, false));
			return *this;
		}
		setpattern(encode(neg, static_cast<int>(biased) - 1023, frac, 52u, false));
		return *this;
	}
	bpoxel& convert_long_double(long double v) noexcept {
		if constexpr (std::numeric_limits<long double>::digits <= 53) {
			return convert_double(static_cast<double>(v));
		}
		else {
			if (v != v) { setnar(); return *this; }
			if (v == std::numeric_limits<long double>::infinity())  { setpattern(tile_pattern(lattice_maxpos, true)); return *this; }
			if (v == -std::numeric_limits<long double>::infinity()) { setpattern(tile_pattern(lattice_nar, true)); return *this; }
			if (v == 0.0l) { setzero(); return *this; }
			const bool neg = v < 0.0l;
			int exp = 0;
			const long double m = std::frexp(neg ? -v : v, &exp);        // [0.5, 1)
			// the top 64 significand bits, exactly; the rest (binary128, double-double) is sticky
			const long double scaled = std::ldexp(m, 64);
			const long double whole  = std::floor(scaled);
			const std::uint64_t sig  = static_cast<std::uint64_t>(whole);
			setpattern(encode(neg, exp - 1, sig & ~(1ull << 63), 63u, scaled != whole));
			return *this;
		}
	}
};

////////////////////////////////////////////////////////////////////////////////
// free operators

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bpoxel<nbits, rs, es, bt> operator+(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) { bpoxel<nbits, rs, es, bt> r(a); return r += b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bpoxel<nbits, rs, es, bt> operator-(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) { bpoxel<nbits, rs, es, bt> r(a); return r -= b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bpoxel<nbits, rs, es, bt> operator*(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) { bpoxel<nbits, rs, es, bt> r(a); return r *= b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bpoxel<nbits, rs, es, bt> operator/(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) { bpoxel<nbits, rs, es, bt> r(a); return r /= b; }

template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator+(const bpoxel<nbits, rs, es, bt>& a, Native b) { return a + bpoxel<nbits, rs, es, bt>(b); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator+(Native a, const bpoxel<nbits, rs, es, bt>& b) { return bpoxel<nbits, rs, es, bt>(a) + b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator-(const bpoxel<nbits, rs, es, bt>& a, Native b) { return a - bpoxel<nbits, rs, es, bt>(b); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator-(Native a, const bpoxel<nbits, rs, es, bt>& b) { return bpoxel<nbits, rs, es, bt>(a) - b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator*(const bpoxel<nbits, rs, es, bt>& a, Native b) { return a * bpoxel<nbits, rs, es, bt>(b); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator*(Native a, const bpoxel<nbits, rs, es, bt>& b) { return bpoxel<nbits, rs, es, bt>(a) * b; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator/(const bpoxel<nbits, rs, es, bt>& a, Native b) { return a / bpoxel<nbits, rs, es, bt>(b); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt, typename Native, typename = std::enable_if_t<std::is_arithmetic_v<Native>>>
constexpr bpoxel<nbits, rs, es, bt> operator/(Native a, const bpoxel<nbits, rs, es, bt>& b) { return bpoxel<nbits, rs, es, bt>(a) / b; }

// Order is tile order around the ring: integer order of the patterns.  An exact value and
// the open tile above it are distinct; NaR is the most negative pattern.
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator==(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return a.raw() == b.raw(); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator!=(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return !(a == b); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator< (const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return a.key() < b.key(); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator> (const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return b < a; }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator<=(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return !(b < a); }
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool operator>=(const bpoxel<nbits, rs, es, bt>& a, const bpoxel<nbits, rs, es, bt>& b) noexcept { return !(a < b); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bpoxel<nbits, rs, es, bt> abs(const bpoxel<nbits, rs, es, bt>& v) noexcept { return (v.isneg() && !v.isnar()) ? -v : v; }

}} // namespace sw::universal
