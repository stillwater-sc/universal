#pragma once
// valid_impl.hpp: Gustafson's valid, a contiguous run of tiles on the projective circle
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A valid<nbits, es> is a pair of poxel<nbits + 1, es> tiles: two posit<nbits, es> values, each
// with an uncertainty bit (Posits4, Sec. 3.6; the size convention is the user's decision on
// #2001). Read as two's-complement integers, the tile keys go around the projective circle:
//
//   ..., (-inf, -maxpos) = -kmax, ..., -1 = (-minpos, 0), 0, 1 = (0, minpos), ...,
//   kmax = (maxpos, inf), kinf = the exact point at +-inf, then -kmax again.
//
// The valid is the run of tiles from the lower tile counterclockwise (in increasing key order,
// wrapping from kinf to -kmax) to the upper tile. So [2, -2] is |x| >= 2 together with +-inf, and
// a valid whose upper tile is the one just before its lower tile covers the whole circle. Those
// whole-circle patterns are redundant, and four of them are reserved (#2001):
//
//   whole circle       lower = +-inf          upper = (maxpos, inf)
//   empty set          lower = 0              upper = (-minpos, 0)
//   NaR                lower = (-inf, -maxpos) upper = +-inf
//   (whole real line   lower = (-inf, -maxpos) upper = (maxpos, inf), an ordinary valid)
//
// every other whole-circle pattern is normalized to the first. Arithmetic returns the tightest
// valid around the exact set image of its operands: a result that would be disconnected is
// enclosed by the shorter arc, and every exceptional case is a set (1/0 is {+-inf}, 0/0 and
// inf - inf the whole circle, sqrt of a negative the empty set). NaR is not produced by
// arithmetic on sets: it comes only from a NaR or NaN input, and propagates.
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

#include <universal/number/poxel/core.hpp>
#include <universal/number/valid/exceptions.hpp>
#include <universal/number/valid/valid_fwd.hpp>

#if !defined(VALID_THROW_ARITHMETIC_EXCEPTION)
#	define VALID_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

namespace sw {
namespace universal {

enum class valid_sign {
	negative,
	zero,
	positive,
	undecidable
};

template<unsigned _nbits, unsigned _es, typename bt>
class valid {
  public:
	static constexpr unsigned nbits = _nbits;   // bits of each posit end, without its ubit
	static constexpr unsigned es    = _es;

	using block_type = bt;
	using poxel_type = poxel<nbits + 1, es, bt>;
	using posit_type = posit<nbits, es, bt>;
	using key_type   = typename poxel_type::index_type;
	// a place on the circle counted from the +-inf tile, 0 to 2^(nbits+1) - 1, and a count of tiles
	using pos_type = std::conditional_t<(nbits + 1 < 64), std::uint64_t,
	                                    integer<nbits + 3, std::uint32_t, IntegerNumberType::IntegerNumber>>;

	// the key of (maxpos, inf), and of the exact tile at +-inf (the posit NaR pattern)
	static constexpr key_type kmax = []() {
		if constexpr (nbits + 1 <= 64)
			return static_cast<key_type>((std::uint64_t(1) << nbits) - 1u);
		else
			return (key_type(1) << nbits) - key_type(1);
	}();
	static constexpr key_type kinf = []() {
		if constexpr (nbits + 1 == 64)
			return static_cast<key_type>(std::numeric_limits<std::int64_t>::min());
		else if constexpr (nbits + 1 < 64)
			return static_cast<key_type>(-(std::int64_t(1) << nbits));
		else
			return key_type(0) - (key_type(1) << nbits);
	}();

	valid() noexcept                        = default;
	valid(const valid&) noexcept            = default;
	valid(valid&&) noexcept                 = default;
	valid& operator=(const valid&) noexcept = default;
	valid& operator=(valid&&) noexcept      = default;

	// Enclose one poxel, preserving whether its bounds are open; a NaR poxel gives NaR.
	// Example: valid<7, 1> v(poxel<8, 1>(0.1));
	valid(const poxel_type& pxl) noexcept : _loPxl{}, _hiPxl{} {
		if (pxl.isnar())
			setnar();
		else
			set_keys(pxl.key(), pxl.key());
	}
	valid(const posit_type& point) noexcept : valid(poxel_type(point)) {}

	// The tiles from lower counterclockwise to upper: an upper tile below the lower one wraps
	// through +-inf. A NaR end gives NaR.
	// Example: valid<7, 1> v(poxel<8, 1>(2), poxel<8, 1>(-2));   // |x| >= 2, and +-inf
	// the constructors that may reach setnar() value-initialize the ends first: the members are
	// trivial, and setnar() sets single bits of them
	valid(const poxel_type& lower, const poxel_type& upper) noexcept : _loPxl{}, _hiPxl{} { assign(lower, upper); }
	valid(const posit_type& lower, const posit_type& upper, bool lowerOpen = false, bool upperOpen = false) noexcept
	    : _loPxl{}, _hiPxl{} {
		setinterval(lower, upper, lowerOpen, upperOpen);
	}

	// a NaN is NaR, an infinity the tile at +-inf
	template<typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
	valid(Real value) noexcept : _loPxl{}, _hiPxl{} {
		if (is_nan(value))
			setnar();
		else {
			const key_type k = key_of(value);
			set_keys(k, k);
		}
	}

	// the tiles from the one holding lower counterclockwise to the one holding upper: lower > upper
	// wraps through +-inf (it was NaR before #2001), and an infinite end is the tile at +-inf. Two
	// reversed ends in one tile go all the way around, and so does [-inf, inf]: the whole circle.
	template<typename Lower, typename Upper,
	         std::enable_if_t<std::is_arithmetic_v<Lower> && std::is_arithmetic_v<Upper>, int> = 0>
	valid(Lower lower, Upper upper) noexcept : _loPxl{}, _hiPxl{} {
		if (is_nan(lower) || is_nan(upper)) {
			setnar();
			return;
		}
		bool reversed;
		if constexpr (std::is_integral_v<Lower> && std::is_integral_v<Upper>)
			// unary + promotes bool and the character types, which std::cmp_greater rejects (#2080)
			reversed = std::cmp_greater(+lower, +upper);
		else if constexpr (std::is_integral_v<Lower>)
			reversed = int_above(lower, upper);
		else if constexpr (std::is_integral_v<Upper>)
			reversed = float_above(lower, upper);
		else
			reversed = static_cast<long double>(lower) > static_cast<long double>(upper);
		const key_type lo = key_of(lower), hi = key_of(upper);
		if (lo == hi && (reversed || (lo == kinf && is_neg_inf(lower) && !is_neg_inf(upper))))
			setfull();
		else
			assign_arc(lo, hi);
	}

	template<typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
	valid& operator=(Real value) noexcept {
		return *this = valid(value);
	}

	const poxel_type& lb() const noexcept { return _loPxl; }
	const poxel_type& ub() const noexcept { return _hiPxl; }
	// the tile keys of the two ends: even keys are lattice points, odd keys the open gaps between
	// them, as tile_interval<poxel> numbers them; kinf is the point at +-inf
	key_type lo_key() const noexcept { return _loPxl.key(); }
	key_type hi_key() const noexcept { return _hiPxl.key(); }

	bool lubit() const noexcept { return _loPxl.ubit(); }
	bool uubit() const noexcept { return _hiPxl.ubit(); }
	bool lower_open() const noexcept { return _loPxl.ubit(); }
	bool upper_open() const noexcept { return _hiPxl.ubit(); }
	bool lower_closed() const noexcept { return !lower_open(); }
	bool upper_closed() const noexcept { return !upper_open(); }

	bool isnar() const noexcept { return lo_key() == -kmax && hi_key() == kinf; }
	// the name the enclosure utilities use for NaR (universal/utility/ubox_trace.hpp, #1690)
	bool isnan() const noexcept { return isnar(); }
	bool isempty() const noexcept { return lo_key() == key_type(0) && hi_key() == key_type(-1); }
	bool isfull() const noexcept { return lo_key() == kinf && hi_key() == kmax; }   // the whole circle
	bool isentire() const noexcept { return lo_key() == -kmax && hi_key() == kmax; }   // the whole real line
	bool isinf() const noexcept { return lo_key() == kinf && hi_key() == kinf; }   // the point at +-inf
	bool isexact() const noexcept { return !special() && lo_key() == hi_key() && !odd(lo_key()); }
	bool isinterval() const noexcept { return !special() && !isexact(); }
	bool iszero() const noexcept { return isexact() && lo_key() == key_type(0); }
	// the set reaches past the real line: it holds the point at +-inf
	bool contains_infinity() const noexcept { return !special() && holds(kinf); }
	bool contains_zero() const noexcept { return !special() && holds(key_type(0)); }
	// the number of tiles in the set: 0 for the empty set and NaR, 2^(nbits+1) for the whole circle
	pos_type tiles() const noexcept { return special() ? pos_type(0) : offset(lo_key(), hi_key()) + pos_type(1); }

	// Report a sign only when the whole set establishes it.
	// Example: v.sign() == valid_sign::positive;
	valid_sign sign() const noexcept {
		if (special() || holds(kinf))
			return valid_sign::undecidable;
		if (lo_key() > key_type(0))
			return valid_sign::positive;
		if (hi_key() < key_type(0))
			return valid_sign::negative;
		if (iszero())
			return valid_sign::zero;
		return valid_sign::undecidable;
	}

	// The infimum and supremum in Real, rounded outward: lower() rounds down and upper() up, so
	// [lower(), upper()] encloses the valid in any Real (#2336). An unbounded end gives -+infinity,
	// or Real's lowest() and max() for an integral Real, which has no infinity. The point at +-inf
	// is -inf at the lower end of a set and +inf at the upper end ([1, inf] is 1 to +inf); a set
	// that passes through it has both ends unbounded (#2001). NaR and the empty set are a quiet NaN,
	// or 0 for an integral Real.
	template<typename Real = double>
	Real lower() const noexcept {
		if (special()) return std::numeric_limits<Real>::quiet_NaN();
		if (lo_key() == kinf || (hi_key() != kinf && holds(kinf))) return unbounded<Real>(false);
		const end e = lo_end();
		if (e.infinity != 0) return unbounded<Real>(false);
		return directed<Real>(e.key, false);
	}

	template<typename Real = double>
	Real upper() const noexcept {
		if (special()) return std::numeric_limits<Real>::quiet_NaN();
		if (hi_key() == kinf || (lo_key() != kinf && holds(kinf))) return unbounded<Real>(true);
		const end e = hi_end();
		if (e.infinity != 0) return unbounded<Real>(true);
		return directed<Real>(e.key, true);
	}

	// Test membership exactly, respecting open ends: poxel_type(value) is the tile that holds the
	// value, so no rounding is involved (#2336). An infinity is a member of a set that holds the
	// point at +-inf (#2001); a NaN is never a member.
	template<typename Real>
	bool contains(Real value) const noexcept {
		if (special() || is_nan(value))
			return false;
		return holds(key_of(value));
	}

	// the ends are cleared first: they are trivial, and poxel::setnar sets single bits, which read a
	// default-constructed valid's indeterminate limbs (CodeRabbit on #2336)
	valid& setnar() noexcept {
		set_keys(-kmax, kinf);
		return *this;
	}
	valid& setempty() noexcept {
		set_keys(key_type(0), key_type(-1));
		return *this;
	}
	valid& setfull() noexcept {
		set_keys(kinf, kmax);
		return *this;
	}

	valid& setinterval(const poxel_type& lower, const poxel_type& upper) noexcept {
		assign(lower, upper);
		return *this;
	}

	// Set posit ends and choose which are excluded; an upper end below the lower one wraps through
	// +-inf, and excluding the only point of the set leaves the empty set.
	// Example: v.setinterval(posit<7, 1>(1), posit<7, 1>(2), true);
	valid& setinterval(const posit_type& lower, const posit_type& upper, bool lowerOpen = false,
	                   bool upperOpen = false) noexcept {
		if (lower.isnar() || upper.isnar())
			return setnar();

		key_type       lo  = poxel_type(lower).key(), hi = poxel_type(upper).key();
		const unsigned cut = (lowerOpen ? 1u : 0u) + (upperOpen ? 1u : 0u);
		if (pos_type(cut) > offset(lo, hi))
			return setempty();
		if (lowerOpen) lo = succ(lo);
		if (upperOpen) hi = pred(hi);
		assign_arc(lo, hi);
		return *this;
	}

	// the tiles from key lo counterclockwise to key hi; a run around the whole circle is the whole
	// circle
	static valid from_keys(const key_type& lo, const key_type& hi) noexcept {
		valid result{};
		result.assign_arc(lo, hi);
		return result;
	}

	static valid entire() noexcept { return from_keys(-kmax, kmax); }   // the whole real line
	static valid full() noexcept { return valid{}.setfull(); }          // the whole circle
	static valid empty() noexcept { return valid{}.setempty(); }
	static valid infinity() noexcept { return from_keys(kinf, kinf); }  // the point at +-inf
	static valid nar() noexcept {
		valid result{};   // value-initialized: the members are trivial, and setnar sets single bits
		return result.setnar();
	}

	valid operator-() const noexcept {
		if (special() || isfull())
			return *this;
		return from_keys(neg(hi_key()), neg(lo_key()));
	}

	valid& operator+=(const valid& rhs) noexcept {
		if (isnar() || rhs.isnar())
			return setnar();
		if (isempty() || rhs.isempty())
			return setempty();
		const parts a = split(), b = rhs.split();
		collector   c;
		if (a.inf && b.inf) c.all = true;   // inf + inf
		if (a.inf && b.n > 0) c.inf();     // inf + x
		if (b.inf && a.n > 0) c.inf();
		for (unsigned i = 0; i < a.n; ++i)
			for (unsigned j = 0; j < b.n; ++j)
				c.arc(add_lo(a.s[i].lo, b.s[j].lo), add_hi(a.s[i].hi, b.s[j].hi));
		return *this = hull_of(c);
	}

	valid& operator-=(const valid& rhs) noexcept { return *this += -rhs; }

	valid& operator*=(const valid& rhs) noexcept {
		if (isnar() || rhs.isnar())
			return setnar();
		if (isempty() || rhs.isempty())
			return setempty();
		const parts a = split(), b = rhs.split();
		collector   c;
		if (a.inf && b.inf) c.inf();   // inf * inf
		// inf * x: inf, and the whole circle where x holds 0
		for (unsigned j = 0; a.inf && j < b.n; ++j) has_zero(b.s[j]) ? void(c.all = true) : c.inf();
		for (unsigned i = 0; b.inf && i < a.n; ++i) has_zero(a.s[i]) ? void(c.all = true) : c.inf();
		for (unsigned i = 0; i < a.n; ++i)
			for (unsigned j = 0; j < b.n; ++j) mul_spans(c, a.s[i], b.s[j]);
		return *this = hull_of(c);
	}

	valid& operator/=(const valid& rhs) {
#if VALID_THROW_ARITHMETIC_EXCEPTION
		if (rhs.iszero())
			throw valid_divide_by_zero{};
#endif
		if (isnar() || rhs.isnar())
			return setnar();
		if (isempty() || rhs.isempty())
			return setempty();
		const parts a = split(), b = rhs.split();
		collector   c;
		if (a.inf && b.inf) c.all = true;           // inf / inf
		if (a.inf && b.n > 0) c.inf();              // inf / x, also inf / 0
		if (b.inf && a.n > 0) c.arc(key_type(0), key_type(0));   // x / inf
		for (unsigned i = 0; i < a.n; ++i)
			for (unsigned j = 0; j < b.n; ++j) div_spans(c, a.s[i], b.s[j]);
		return *this = hull_of(c);
	}

	friend bool operator==(const valid& lhs, const valid& rhs) noexcept {
		return lhs._loPxl == rhs._loPxl && lhs._hiPxl == rhs._hiPxl;
	}

	friend bool operator!=(const valid& lhs, const valid& rhs) noexcept { return !(lhs == rhs); }

	// certainly less: every member of lhs is below every member of rhs. NaR, the empty set, a set
	// holding +-inf and an unbounded end that matters are unordered.
	friend bool operator<(const valid& lhs, const valid& rhs) noexcept {
		if (!lhs.ordered() || !rhs.ordered())
			return false;
		if (lhs._hiPxl.key() == kmax || rhs._loPxl.key() == -kmax)
			return false;

		const key_type upper = lhs._hiPxl.key() + key_type(lhs._hiPxl.ubit());
		const key_type lower = rhs._loPxl.key() - key_type(rhs._loPxl.ubit());
		return upper < lower || (upper == lower && (lhs.upper_open() || rhs.lower_open()));
	}

	friend bool operator>(const valid& lhs, const valid& rhs) noexcept { return rhs < lhs; }
	// certainly less or equal, as < is certainly less: sup(lhs) <= inf(rhs) (the user's decision on
	// #2336). x <= y is not x < y || x == y: [1,2] <= [1,2] is false.
	friend bool operator<=(const valid& lhs, const valid& rhs) noexcept {
		if (!lhs.ordered() || !rhs.ordered())
			return false;
		if (lhs._hiPxl.key() == kmax || rhs._loPxl.key() == -kmax)
			return false;

		const key_type upper = lhs._hiPxl.key() + key_type(lhs._hiPxl.ubit());
		const key_type lower = rhs._loPxl.key() - key_type(rhs._loPxl.ubit());
		return upper <= lower;
	}
	friend bool operator>=(const valid& lhs, const valid& rhs) noexcept { return rhs <= lhs; }

	// x * x for one x: the tightest valid around { x^2 : x in value }, never negative
	friend valid square(const valid& value) noexcept {
		if (value.special())
			return value;
		const parts p = value.split();
		collector   c;
		if (p.inf) c.inf();
		for (unsigned i = 0; i < p.n; ++i) {
			const span& x = p.s[i];
			span        m;
			if (has_zero(x)) c.arc(key_type(0), key_type(0));
			if (positive_part(x, m)) { const span r = mul_pos(m, m); c.arc(r.lo, r.hi); }
			if (negative_part(x, m)) { const span r = mul_pos(m, m); c.arc(r.lo, r.hi); }
		}
		return hull_of(c);
	}

	// The tightest valid around both inputs. A NaR input gives NaR, as in the arithmetic operators
	// (#2360: NaR is an input marker, not a set, since #2001); the empty set is ignored.
	// Example: auto merged = hull(valid<7, 1>(1, 2), valid<7, 1>(4, 5));
	friend valid hull(const valid& a, const valid& b) noexcept {
		if (a.isnar() || b.isnar())
			return nar();
		if (a.isempty())
			return b;
		if (b.isempty())
			return a;
		collector c;
		c.arc(a.lo_key(), a.hi_key());
		c.arc(b.lo_key(), b.hi_key());
		return hull_of(c);
	}

	// The tightest valid around the common tiles: two arcs can share two runs of tiles. Disjoint
	// sets give the empty set (NaR before #2001). A NaR input gives NaR, in either order (#2360).
	// Example: auto shared = intersect(valid<7, 1>(1, 3), valid<7, 1>(2, 4));
	friend valid intersect(const valid& a, const valid& b) noexcept {
		if (a.isnar() || b.isnar())
			return nar();
		if (a.isempty() || b.isempty())
			return empty();
		segment     sa[2], sb[2];
		const unsigned na = a.segments(sa), nb = b.segments(sb);
		collector   c;
		for (unsigned i = 0; i < na; ++i)
			for (unsigned j = 0; j < nb; ++j) {
				const pos_type lo = std::max(sa[i].a, sb[j].a), hi = std::min(sa[i].b, sb[j].b);
				if (lo <= hi) c.arc(key_at(lo), key_at(hi));
			}
		return hull_of(c);
	}

	friend valid sqrt(const valid& value) noexcept {
		if (value.special())
			return value;
		const parts p = value.split();
		collector   c;
		if (p.inf) c.inf();   // sqrt(+-inf) is +-inf
		for (unsigned i = 0; i < p.n; ++i) {
			const span& x = p.s[i];
			if (x.hi < key_type(0))
				continue;   // the negative reals have no root: they add nothing
			const key_type vlo = std::max(x.lo, key_type(0)), vhi = x.hi;
			key_type       lo  = key_type(0);
			if (vlo > key_type(0)) {
				const bool     open = odd(vlo);
				const key_type key  = sqrt_key(open ? vlo - key_type(1) : vlo);
				lo                  = open && !odd(key) ? key + key_type(1) : key;
			}
			key_type hi = kmax;
			if (vhi < kmax) {
				const bool     open = odd(vhi);
				const key_type key  = sqrt_key(open ? vhi + key_type(1) : vhi);
				hi                  = open && !odd(key) ? key - key_type(1) : key;
			}
			c.arc(lo, std::max(lo, hi));
		}
		return hull_of(c);
	}

	friend valid cos(const valid& value) {
		if (value.special())
			return value;
		const valid unit(poxel_type(-1), poxel_type(1));
		if (value.contains_infinity())
			return unit;   // cos has no limit at +-inf: every value in [-1, 1] is approached

		// The alternating Taylor series of cos in s = x^2: the partial sum to s^14 lies above cos and
		// the one to s^15 below. The coefficients 1/(2j)! are built once per type, and the sum to s^15
		// is the sum to s^14 plus its last term, so one Horner chain serves both (#2336).
		constexpr int upperTerms = 14;
		static const auto coefficients = [] {
			std::array<valid, upperTerms + 2> c{};
			c[0] = valid(1);
			for (int j = 1; j <= upperTerms + 1; ++j)
				c[j] = c[j - 1] / valid((2 * j - 1) * (2 * j));
			return c;
		}();
		auto term = [&](int j) { return (j % 2) ? -coefficients[j] : coefficients[j]; };
		const valid s = square(value);

		valid hi = term(upperTerms);
		for (int j = upperTerms - 1; j >= 0; --j)
			hi = hi * s + term(j);
		const valid s2 = s * s, s4 = s2 * s2, s8 = s4 * s4;   // s >= 0: its powers are tight
		const valid s15 = s8 * s4 * s2 * s;
		const valid lo = hi + term(upperTerms + 1) * s15;
		if (!lo.ordered() || !hi.ordered() || lo.lo_key() > hi.hi_key())
			return unit;
		return intersect(from_keys(lo.lo_key(), hi.hi_key()), unit);
	}

  private:
	// trivially default constructible, as poxel and posit are: no member initializers (#2336)
	poxel_type _loPxl;
	poxel_type _hiPxl;

	// an end of an ordered run, for the comparisons and the conversions
	struct end {
		key_type key;
		int      infinity;
		bool     open;
	};
	// tiles lo to hi of the real line, -kmax <= lo <= hi <= kmax
	struct span {
		key_type lo;
		key_type hi;
	};
	// a valid that is neither NaR nor empty, cut at +-inf: up to two runs of the real line, and
	// whether it holds the point at +-inf
	struct parts {
		bool     inf;
		unsigned n;
		span     s[2];
	};
	// a run of places on the circle, a <= b
	struct segment {
		pos_type a;
		pos_type b;
	};
	// the runs of tiles an operation reaches: their tightest enclosing valid is the result
	struct collector {
		bool                  all = false;
		unsigned              n   = 0;
		std::array<span, 64>  r{};   // arcs lo..hi on the circle, wrapping allowed
		void arc(const key_type& lo, const key_type& hi) noexcept { r[n++] = {lo, hi}; }
		void inf() noexcept { arc(kinf, kinf); }
	};

	bool special() const noexcept { return isnar() || isempty(); }

	// i > f and f > i without rounding the integer: where long double is double (MSVC), a 64-bit
	// integer can round to the float it is compared with. i > f exactly when i > floor(f), and
	// f > i exactly when ceil(f) > i; each rounded value is an integer, exact in long double.
	template<typename I, typename F>
	static bool int_above(I i, F f) noexcept {
		const long double t = std::floor(static_cast<long double>(f));
		if (t >= 18446744073709551616.0L) return false;   // 2^64 and up, and +inf
		if (t < -9223372036854775808.0L) return true;      // below -2^63, and -inf
		return t < 0 ? std::cmp_greater(+i, static_cast<long long>(t)) : std::cmp_greater(+i, static_cast<unsigned long long>(t));
	}
	template<typename F, typename I>
	static bool float_above(F f, I i) noexcept {
		const long double t = std::ceil(static_cast<long double>(f));
		if (t >= 18446744073709551616.0L) return true;
		if (t < -9223372036854775808.0L) return false;
		return t < 0 ? std::cmp_less(+i, static_cast<long long>(t)) : std::cmp_less(+i, static_cast<unsigned long long>(t));
	}
	// an ordinary run of the real line, which the comparisons can order
	bool ordered() const noexcept { return !special() && !holds(kinf); }

	template<typename Real>
	static bool is_nan(const Real& v) noexcept {
		if constexpr (std::is_floating_point_v<Real>) return v != v;
		// a posit or poxel NaR: its tile key is that of the point at +-inf, so contains() would
		// otherwise take it for an infinity
		else if constexpr (requires { { v.isnar() } -> std::convertible_to<bool>; }) return v.isnar();
		else return false;
	}
	template<typename Real>
	static bool is_neg_inf(const Real& v) noexcept {
		if constexpr (std::is_floating_point_v<Real>) return v == -std::numeric_limits<Real>::infinity();
		else return false;
	}
	template<typename Real>
	static key_type key_of(const Real& v) noexcept {
		if constexpr (std::is_floating_point_v<Real>) {
			if (v == std::numeric_limits<Real>::infinity() || v == -std::numeric_limits<Real>::infinity())
				return kinf;
		}
		return poxel_type(v).key();
	}

	// the ring: the successor and predecessor of a tile, negation, and places counted from +-inf
	static key_type succ(const key_type& k) noexcept { return k == kmax ? kinf : k + key_type(1); }
	static key_type pred(const key_type& k) noexcept { return k == kinf ? kmax : k - key_type(1); }
	static key_type neg(const key_type& k) noexcept { return k == kinf ? kinf : key_type(0) - k; }
	static pos_type pos(const key_type& k) noexcept {
		if constexpr (std::is_same_v<pos_type, std::uint64_t>) return static_cast<std::uint64_t>(k - kinf);
		else return pos_type(k) - pos_type(kinf);
	}
	static key_type key_at(const pos_type& p) noexcept {
		if constexpr (std::is_same_v<pos_type, std::uint64_t>) return static_cast<key_type>(p) + kinf;
		else if constexpr (nbits + 1 == 64) return static_cast<key_type>(static_cast<long long>(p + pos_type(kinf)));
		else return p + pos_type(kinf);
	}
	static pos_type last_pos() noexcept { return pos(kmax); }
	// the tiles from 'from' counterclockwise to 'to', not counting 'from': 0 to 2^(nbits+1) - 1
	static pos_type offset(const key_type& from, const key_type& to) noexcept {
		const pos_type a = pos(from), b = pos(to);
		return b >= a ? b - a : (last_pos() - a) + b + pos_type(1);
	}
	// the valid holds tile k (for a valid that is neither NaR nor empty)
	bool holds(const key_type& k) const noexcept { return offset(lo_key(), k) <= offset(lo_key(), hi_key()); }

	// up to two runs of places, for a valid that is neither NaR nor empty
	unsigned segments(segment* s) const noexcept {
		const pos_type a = pos(lo_key()), b = pos(hi_key());
		if (isfull()) { s[0] = {pos_type(0), last_pos()}; return 1; }
		if (a <= b) { s[0] = {a, b}; return 1; }
		s[0] = {a, last_pos()};
		s[1] = {pos_type(0), b};
		return 2;
	}

	parts split() const noexcept {
		parts p{false, 0u, {}};
		const key_type l = lo_key(), h = hi_key();
		if (!holds(kinf)) {
			p.s[p.n++] = {l, h};
			return p;
		}
		p.inf = true;
		if (isfull()) {
			p.s[p.n++] = {-kmax, kmax};
			return p;
		}
		if (l != kinf) p.s[p.n++] = {l, kmax};
		if (h != kinf) p.s[p.n++] = {-kmax, h};
		return p;
	}

	// The tightest valid around the runs collected: the complement of the widest gap between them.
	// Of two gaps of one width, the one across +-inf is left out, so the result stays on the line.
	static valid hull_of(const collector& c) noexcept {
		if (c.all)
			return full();
		if (c.n == 0)
			return empty();
		std::array<segment, 128> s{};
		unsigned                 m    = 0;
		const pos_type           last = last_pos();
		for (unsigned i = 0; i < c.n; ++i) {
			const pos_type a = pos(c.r[i].lo), b = pos(c.r[i].hi);
			if (a <= b) s[m++] = {a, b};
			else {
				s[m++] = {a, last};
				s[m++] = {pos_type(0), b};
			}
		}
		for (unsigned i = 1; i < m; ++i)   // insertion sort by start
			for (unsigned j = i; j > 0 && s[j].a < s[j - 1].a; --j) std::swap(s[j], s[j - 1]);
		unsigned k = 0;
		for (unsigned i = 0; i < m; ++i) {
			if (k > 0 && (s[i].a <= s[k - 1].b || s[i].a - pos_type(1) == s[k - 1].b)) {
				if (s[i].b > s[k - 1].b) s[k - 1].b = s[i].b;
			}
			else
				s[k++] = s[i];
		}
		if (k == 1 && s[0].a == pos_type(0) && s[0].b == last)
			return full();
		pos_type gap = (last - s[k - 1].b) + s[0].a;   // across +-inf
		pos_type lo = s[0].a, hi = s[k - 1].b;
		for (unsigned i = 0; i + 1 < k; ++i) {
			const pos_type g = s[i + 1].a - s[i].b - pos_type(1);
			if (g > gap) {
				gap = g;
				lo  = s[i + 1].a;
				hi  = s[i].b;
			}
		}
		return from_keys(key_at(lo), key_at(hi));
	}

	// the lattice point of an even key in Real, rounded down or up: the nearest Real, stepped once
	// when it lies on the wrong side, which the tile that holds it tells exactly
	template<typename Real>
	static Real directed(const key_type& key, bool up) noexcept {
		if constexpr (std::is_integral_v<Real>) {
			// through long double, rounded the same way: floor and ceil of it are those of the point
			// wherever the integer fits long double's significand
			const long double v = directed<long double>(key, up);
			const long double r = up ? std::ceil(v) : std::floor(v);
			if (!(r < static_cast<long double>(std::numeric_limits<Real>::max()))) return std::numeric_limits<Real>::max();
			if (!(r > static_cast<long double>(std::numeric_limits<Real>::lowest()))) return std::numeric_limits<Real>::lowest();
			return static_cast<Real>(r);
		}
		else {
			Real r = point_pxl(key).template lower<Real>();   // to nearest
			const key_type at = poxel_type(r).key();
			if (up && at < key) r = std::nextafter(r, std::numeric_limits<Real>::infinity());
			if (!up && at > key) r = std::nextafter(r, -std::numeric_limits<Real>::infinity());
			return r;
		}
	}
	template<typename Real>
	static Real unbounded(bool up) noexcept {
		if constexpr (std::numeric_limits<Real>::has_infinity) return up ? std::numeric_limits<Real>::infinity() : -std::numeric_limits<Real>::infinity();
		else return up ? std::numeric_limits<Real>::max() : std::numeric_limits<Real>::lowest();
	}

	static bool odd(const key_type& key) noexcept { return (key & key_type(1)) != key_type(0); }

	static poxel_type point_pxl(const key_type& key) noexcept {
		poxel_type pxl{};
		pxl.setkey(key);
		return pxl;
	}

	void set_keys(const key_type& lo, const key_type& hi) noexcept {
		_loPxl.clear();
		_loPxl.setkey(lo);
		_hiPxl.clear();
		_hiPxl.setkey(hi);
	}
	// the run lo..hi; a run around the whole circle is the canonical whole circle
	void assign_arc(const key_type& lo, const key_type& hi) noexcept {
		if (succ(hi) == lo)
			setfull();
		else
			set_keys(lo, hi);
	}
	void assign(const poxel_type& lower, const poxel_type& upper) noexcept {
		if (lower.isnar() || upper.isnar())
			setnar();
		else
			assign_arc(lower.key(), upper.key());
	}

	// the ends of an ordered run, for the comparisons and conversions
	end lo_end() const noexcept {
		const key_type key = _loPxl.key();
		if (key == -kmax)
			return {key_type(0), -1, true};
		return {odd(key) ? key - key_type(1) : key, 0, odd(key)};
	}
	end hi_end() const noexcept {
		const key_type key = _hiPxl.key();
		if (key == kmax)
			return {key_type(0), 1, true};
		return {odd(key) ? key + key_type(1) : key, 0, odd(key)};
	}

	static key_type clamp_key(const key_type& key) noexcept { return std::clamp(key, -kmax, kmax); }
	// the lattice point below the tile and above it
	static key_type lo_point(const key_type& k) noexcept { return odd(k) ? k - key_type(1) : k; }
	static key_type hi_point(const key_type& k) noexcept { return odd(k) ? k + key_type(1) : k; }
	// the tile of an exact result r, moved off the point when the bound is not attained
	static key_type strict_lo(const key_type& r, bool open) noexcept { return open && !odd(r) ? r + key_type(1) : r; }
	static key_type strict_hi(const key_type& r, bool open) noexcept { return open && !odd(r) ? r - key_type(1) : r; }

	// the lower and upper tiles of the sum of two runs of the real line: ends are added exactly by
	// the poxel, which places the sum in its tile
	static key_type add_lo(const key_type& a, const key_type& b) noexcept {
		if (a == -kmax || b == -kmax) return -kmax;
		const key_type r = clamp_key((point_pxl(lo_point(a)) + point_pxl(lo_point(b))).key());
		return strict_lo(r, odd(a) || odd(b));
	}
	static key_type add_hi(const key_type& a, const key_type& b) noexcept {
		if (a == kmax || b == kmax) return kmax;
		const key_type r = clamp_key((point_pxl(hi_point(a)) + point_pxl(hi_point(b))).key());
		return strict_hi(r, odd(a) || odd(b));
	}

	static bool has_zero(const span& x) noexcept { return x.lo <= key_type(0) && key_type(0) <= x.hi; }
	// the part of a run above zero, and the part below it mirrored above zero
	static bool positive_part(const span& x, span& p) noexcept {
		if (x.hi < key_type(1)) return false;
		p = {std::max(x.lo, key_type(1)), x.hi};
		return true;
	}
	static bool negative_part(const span& x, span& p) noexcept {
		if (x.lo > key_type(-1)) return false;
		p = {key_type(0) - std::min(x.hi, key_type(-1)), key_type(0) - x.lo};
		return true;
	}

	// products and quotients of two runs above zero are monotone in each operand: the lower tile
	// is the product of the lower ends, the upper tile that of the upper ends (for a quotient, the
	// lower end over the upper end, and the reverse)
	static span mul_pos(const span& x, const span& y) noexcept {
		const key_type lo = strict_lo(clamp_key((point_pxl(lo_point(x.lo)) * point_pxl(lo_point(y.lo))).key()), odd(x.lo) || odd(y.lo));
		key_type       hi = kmax;
		if (x.hi != kmax && y.hi != kmax)
			hi = strict_hi(clamp_key((point_pxl(hi_point(x.hi)) * point_pxl(hi_point(y.hi))).key()), odd(x.hi) || odd(y.hi));
		return {lo, std::max(lo, hi)};
	}
	static span div_pos(const span& x, const span& y) noexcept {
		key_type lo = key_type(1);   // over a divisor that grows without bound, toward 0 from above
		if (y.hi != kmax)
			lo = strict_lo(clamp_key((point_pxl(lo_point(x.lo)) / point_pxl(hi_point(y.hi))).key()), odd(x.lo) || odd(y.hi));
		key_type hi = kmax;          // an unbounded dividend, or a divisor down to 0
		if (x.hi != kmax && y.lo != key_type(1))
			hi = strict_hi(clamp_key((point_pxl(hi_point(x.hi)) / point_pxl(lo_point(y.lo))).key()), odd(x.hi) || odd(y.lo));
		return {std::max(lo, key_type(1)), std::max(lo, hi)};
	}
	// the signed parts of a run: above zero (+1) and below it, mirrored (-1)
	static unsigned signed_parts(const span& x, span* p, int* sign) noexcept {
		unsigned n = 0;
		if (positive_part(x, p[n])) sign[n++] = 1;
		if (negative_part(x, p[n])) sign[n++] = -1;
		return n;
	}
	static void add_signed(collector& c, const span& r, int sign) noexcept {
		if (sign > 0) c.arc(r.lo, r.hi);
		else c.arc(key_type(0) - r.hi, key_type(0) - r.lo);
	}
	static void mul_spans(collector& c, const span& x, const span& y) noexcept {
		if (has_zero(x) || has_zero(y)) c.arc(key_type(0), key_type(0));
		span     px[2], py[2];
		int      sx[2], sy[2];
		const unsigned nx = signed_parts(x, px, sx), ny = signed_parts(y, py, sy);
		for (unsigned i = 0; i < nx; ++i)
			for (unsigned j = 0; j < ny; ++j) add_signed(c, mul_pos(px[i], py[j]), sx[i] * sy[j]);
	}
	static void div_spans(collector& c, const span& x, const span& y) noexcept {
		span     px[2], py[2];
		int      sx[2], sy[2];
		const unsigned nx = signed_parts(x, px, sx), ny = signed_parts(y, py, sy);
		if (has_zero(y)) {
			if (has_zero(x)) {   // 0 / 0
				c.all = true;
				return;
			}
			c.inf();   // x / 0 for x != 0
		}
		if (has_zero(x) && ny > 0) c.arc(key_type(0), key_type(0));   // 0 / y for y != 0
		for (unsigned i = 0; i < nx; ++i)
			for (unsigned j = 0; j < ny; ++j) add_signed(c, div_pos(px[i], py[j]), sx[i] * sy[j]);
	}

	// Locate the poxel containing the root of an exact lattice point.
	// Example: sqrt_key(key_type(8)).
	static key_type sqrt_key(const key_type& valueKey) noexcept {
		if (valueKey <= key_type(0))
			return key_type(0);

		auto square_key = [](const key_type& key) {
			const poxel_type pxl = point_pxl(key);
			return clamp_key((pxl * pxl).key());
		};

		key_type lo = key_type(0);
		key_type hi = (kmax - key_type(1)) / key_type(2);

		while (lo < hi) {
			const key_type mid = lo + (hi - lo + key_type(1)) / key_type(2);
			if (square_key(key_type(2) * mid) <= valueKey)
				lo = mid;
			else
				hi = mid - key_type(1);
		}

		const key_type key = key_type(2) * lo;
		return square_key(key) == valueKey ? key : key + key_type(1);
	}
};

// Promote one poxel to a Valid before doing enclosing arithmetic.
// Example: auto v = to_valid(poxel<8, 1>(0.1));   // a valid<7, 1>
template<unsigned pbits, unsigned es, typename bt>
valid<pbits - 1, es, bt> to_valid(const poxel<pbits, es, bt>& pxl) noexcept {
	return valid<pbits - 1, es, bt>(pxl);
}

template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator+(valid<nbits, es, bt> lhs, const valid<nbits, es, bt>& rhs) noexcept {
	return lhs += rhs;
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator-(valid<nbits, es, bt> lhs, const valid<nbits, es, bt>& rhs) noexcept {
	return lhs -= rhs;
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator*(valid<nbits, es, bt> lhs, const valid<nbits, es, bt>& rhs) noexcept {
	return lhs *= rhs;
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator/(valid<nbits, es, bt> lhs, const valid<nbits, es, bt>& rhs) {
	return lhs /= rhs;
}

// Enclose arithmetic on poxels rather than using their sticky-ubit operators.
// Example: auto v = div_valid(poxel<8, 1>(1), poxel<8, 1>(3));
template<unsigned pbits, unsigned es, typename bt>
valid<pbits - 1, es, bt> add_valid(const poxel<pbits, es, bt>& a, const poxel<pbits, es, bt>& b) noexcept {
	return to_valid(a) + to_valid(b);
}
template<unsigned pbits, unsigned es, typename bt>
valid<pbits - 1, es, bt> sub_valid(const poxel<pbits, es, bt>& a, const poxel<pbits, es, bt>& b) noexcept {
	return to_valid(a) - to_valid(b);
}
template<unsigned pbits, unsigned es, typename bt>
valid<pbits - 1, es, bt> mul_valid(const poxel<pbits, es, bt>& a, const poxel<pbits, es, bt>& b) noexcept {
	return to_valid(a) * to_valid(b);
}
template<unsigned pbits, unsigned es, typename bt>
valid<pbits - 1, es, bt> div_valid(const poxel<pbits, es, bt>& a, const poxel<pbits, es, bt>& b) {
	return to_valid(a) / to_valid(b);
}

// a poxel operand of a valid<nbits> is a poxel<nbits + 1>
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator+(valid<nbits, es, bt> lhs, const poxel<nbits + 1, es, bt>& rhs) noexcept {
	return lhs += valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator+(const poxel<nbits + 1, es, bt>& lhs, valid<nbits, es, bt> rhs) noexcept {
	return rhs += valid<nbits, es, bt>(lhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator-(valid<nbits, es, bt> lhs, const poxel<nbits + 1, es, bt>& rhs) noexcept {
	return lhs -= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator-(const poxel<nbits + 1, es, bt>& lhs, const valid<nbits, es, bt>& rhs) noexcept {
	return valid<nbits, es, bt>(lhs) - rhs;
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator*(valid<nbits, es, bt> lhs, const poxel<nbits + 1, es, bt>& rhs) noexcept {
	return lhs *= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator*(const poxel<nbits + 1, es, bt>& lhs, valid<nbits, es, bt> rhs) noexcept {
	return rhs *= valid<nbits, es, bt>(lhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator/(valid<nbits, es, bt> lhs, const poxel<nbits + 1, es, bt>& rhs) {
	return lhs /= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt>
valid<nbits, es, bt> operator/(const poxel<nbits + 1, es, bt>& lhs, const valid<nbits, es, bt>& rhs) {
	return valid<nbits, es, bt>(lhs) / rhs;
}

template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator+(valid<nbits, es, bt> lhs, Real rhs) noexcept {
	return lhs += valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator+(Real lhs, valid<nbits, es, bt> rhs) noexcept {
	return rhs += valid<nbits, es, bt>(lhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator-(valid<nbits, es, bt> lhs, Real rhs) noexcept {
	return lhs -= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator-(Real lhs, const valid<nbits, es, bt>& rhs) noexcept {
	return valid<nbits, es, bt>(lhs) - rhs;
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator*(valid<nbits, es, bt> lhs, Real rhs) noexcept {
	return lhs *= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator*(Real lhs, valid<nbits, es, bt> rhs) noexcept {
	return rhs *= valid<nbits, es, bt>(lhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator/(valid<nbits, es, bt> lhs, Real rhs) {
	return lhs /= valid<nbits, es, bt>(rhs);
}
template<unsigned nbits, unsigned es, typename bt, typename Real, std::enable_if_t<std::is_arithmetic_v<Real>, int> = 0>
valid<nbits, es, bt> operator/(Real lhs, const valid<nbits, es, bt>& rhs) {
	return valid<nbits, es, bt>(lhs) / rhs;
}

}  // namespace universal
}  // namespace sw
