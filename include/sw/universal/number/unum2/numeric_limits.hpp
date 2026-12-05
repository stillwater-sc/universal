#pragma once
// numeric_limits.hpp: definition of numeric_limits for unum2 (#2075)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A unum2 is a SORN, a set of points and open intervals of a lattice of exact values, so the members
// below are the lattice's analogues of the IEEE quantities, as sorn's are (#1986). The lattice
// lattice<e_1, ..., e_k> holds 1 = e_1 < e_2 < ... < e_k (the lattice requires e_1 = 1, so 1 is always
// exact), their reciprocals, their negations, 0 and the projective infinity:
//   min(), max()       the smallest positive exact, 1/e_k, and the largest finite exact, e_k
//   lowest()           -e_k
//   epsilon()          the SORN holding w = e_2 - 1, the gap from 1 to the next exact; a lattice with
//                      only 1 (lattice<1>) has no finite exact above 1, and epsilon() is infinity()
//   round_error()      the SORN holding w/2, the furthest a point of the interval (1, e_2) lies from
//                      one of its ends
//   denorm_min()       min(), as for any type without denormals
//   infinity()         the projective infinity, the lattice point that is both +inf and -inf
//   quiet_NaN()        the empty SORN: no value at all, as for sorn
//   digits             the largest d with w <= 2^(1-d), so a d-digit binary format is no finer at 1; the
//                      exacts are integers, so w >= 1 and digits is 1, or 0 for lattice<1>
//   max_digits10       floor(log10(e_k)) + 2: enough significant digits to tell every two exacts apart,
//                      since adjacent exacts differ by at least 1/e_k relative
//   min_exponent ...   from 1/e_k and e_k: 2^(min_exponent-1) <= 1/e_k < 2^min_exponent and
//                      2^(max_exponent-1) <= e_k < 2^max_exponent
//   round_style        round_indeterminate: a conversion encloses a value, it does not round it
// The lattice is a function-local static, so the functions are not constexpr. The constants are, and
// are computed from the template parameters.
#include <limits>
#include <universal/number/unum2/unum2_fwd.hpp>

namespace sw { namespace universal { namespace unum2_limits {

	// floor(log2(v)) and floor(log10(v)) for finite v > 0
	constexpr int floor_log2(double v) {
		int e = 0;
		while (v >= 2.0) { v /= 2.0; ++e; }
		while (v < 1.0) { v *= 2.0; --e; }
		return e;
	}
	constexpr int floor_log10(double v) {
		int e = 0;
		while (v >= 10.0) { v /= 10.0; ++e; }
		while (v < 1.0) { v *= 10.0; --e; }
		return e;
	}
	// ceil(log10(v)) for finite v > 0
	constexpr int ceil_log10(double v) {
		const int e = floor_log10(v);
		double p = 1.0;
		for (int i = 0; i < (e < 0 ? -e : e); ++i) p *= 10.0;
		const double pe = (e < 0) ? 1.0 / p : p;
		return (pe == v) ? e : e + 1;
	}

	template<int... exacts>
	struct lattice_constants {
		static constexpr int count = static_cast<int>(sizeof...(exacts));
		static constexpr int values[] = { exacts... };
		static constexpr int largest = values[count - 1];               // e_k, ascending
		static constexpr double smallest = 1.0 / static_cast<double>(largest);
		// the gap from 1 to the next exact, 0 when there is none
		static constexpr int gap_above_one = (count > 1) ? values[count > 1 ? 1 : 0] - 1 : 0;
		// the largest d with w <= 2^(1 - d): w >= 1 for integer exacts, so d = 1 - ceil(log2(w)) <= 1
		static constexpr int digits() {
			if constexpr (count < 2) return 0;
			else {
				int d = 1;
				double limit = 1.0;   // 2^(1 - d)
				while (static_cast<double>(gap_above_one) > limit) { --d; limit *= 2.0; }
				return d < 0 ? 0 : d;
			}
		}
	};

}}}  // namespace sw::universal::unum2_limits

namespace std {

template <int... exacts>
class numeric_limits< sw::universal::unum2<sw::universal::lattice<exacts...>> > {
	using Lattice = sw::universal::lattice<exacts...>;
	using C = sw::universal::unum2_limits::lattice_constants<exacts...>;
public:
	using UNUM2 = sw::universal::unum2<Lattice>;
	static constexpr bool is_specialized = true;
	static UNUM2 min()           { return UNUM2::from(C::smallest); }                         // 1/e_k, exact
	static UNUM2 max()           { return UNUM2::from(static_cast<double>(C::largest)); }     // e_k, exact
	static UNUM2 lowest()        { return UNUM2::from(-static_cast<double>(C::largest)); }    // -e_k, exact
	static UNUM2 epsilon() {
		if constexpr (C::count < 2) return infinity();   // lattice<1>: no finite exact above 1
		else return UNUM2::from(static_cast<double>(C::gap_above_one));
	}
	static UNUM2 round_error() {
		if constexpr (C::count < 2) return infinity();
		else return UNUM2::from(static_cast<double>(C::gap_above_one) / 2.0);
	}
	static UNUM2 denorm_min()    { return min(); }
	static UNUM2 infinity()      { return UNUM2::from(std::numeric_limits<double>::infinity()); }   // the projective point
	static UNUM2 quiet_NaN()     { return UNUM2::empty(); }      // the empty SORN
	static UNUM2 signaling_NaN() { return UNUM2::empty(); }      // the same empty SORN

	static constexpr int digits       = C::digits();
	static constexpr int digits10     = (digits > 1 ? (digits - 1) * 301 / 1000 : 0);   // floor((digits-1) * log10(2))
	// enough significant decimal digits to tell every two exacts apart, from the whole lattice: adjacent
	// exacts are at least 1 apart and at most e_k, so their relative gap is at least 1/e_k, and
	// floor(log10(e_k)) + 2 digits separate them, reciprocals included (lattice<1,2,100,101>: 100 and
	// 101 need 3; the gap above 1 alone gave 2)
	static constexpr int max_digits10 = sw::universal::unum2_limits::floor_log10(static_cast<double>(C::largest)) + 2;
	static constexpr bool is_signed   = true;
	static constexpr bool is_integer  = false;
	static constexpr bool is_exact    = false;   // results are sets: an operation on exacts can give an interval
	static constexpr int radix        = 2;

	static constexpr int min_exponent   = sw::universal::unum2_limits::floor_log2(C::smallest) + 1;
	static constexpr int min_exponent10 = sw::universal::unum2_limits::ceil_log10(C::smallest);
	static constexpr int max_exponent   = sw::universal::unum2_limits::floor_log2(static_cast<double>(C::largest)) + 1;
	static constexpr int max_exponent10 = sw::universal::unum2_limits::floor_log10(static_cast<double>(C::largest));
	static constexpr bool has_infinity      = true;    // the projective infinity is a lattice point
	static constexpr bool has_quiet_NaN     = true;    // the empty SORN
	static constexpr bool has_signaling_NaN = false;
	static constexpr float_denorm_style has_denorm = denorm_absent;
	static constexpr bool has_denorm_loss = false;

	static constexpr bool is_iec559 = false;
	static constexpr bool is_bounded = true;
	static constexpr bool is_modulo = false;
	static constexpr bool traps = false;
	static constexpr bool tinyness_before = false;
	static constexpr float_round_style round_style = round_indeterminate;   // conversion encloses, it does not round
};

}  // namespace std
