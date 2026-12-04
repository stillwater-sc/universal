#pragma once
// next.hpp: nextafter/nexttoward functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

namespace sw { namespace universal {

/*
Parameters
	x  Base value.
	t  Value toward which the return value is approximated.
If both parameters compare equal, the function returns t.

Return Value
	The next representable value after x in the direction of t.

	If x is the largest finite value representable in the type,
	and the result is infinite or not representable, an overflow range error occurs.

	If an overflow range error occurs:
	- And math_errhandling has MATH_ERRNO set: the global variable errno is set to ERANGE.
	- And math_errhandling has MATH_ERREXCEPT set: FE_OVERFLOW is raised.
	*/
// The next value after x toward target, in value order: ++ and -- step the magnitude (#2150). This
// stepped the raw encoding, which runs away from zero for a negative x (nextafter(-1, 0) was
// -1.00271 on lns<16,8>) and crossed onto the NaN pattern from zero. A NaN operand gives NaN.
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> nextafter(lns<nbits, rbits, bt, xtra...> x, lns<nbits, rbits, bt, xtra...> target) {
	if (x.isnan()) return x;
	if (target.isnan()) return target;
	if (x == target) return target;
	if (x < target) ++x; else --x;
	return x;
}

namespace lns_math {
	// -1, 0 or +1 as a < b, a == b, a > b, exactly, for finite (non-NaN) lns of any two layouts:
	// 2^(ka 2^-ra) against 2^(kb 2^-rb) is ka 2^rb against kb 2^ra
	template<typename A, typename B>
	int compareValues(const A& a, const B& b) {
		const int sa = a.iszero() ? 0 : (a.sign() ? -1 : 1);
		const int sb = b.iszero() ? 0 : (b.sign() ? -1 : 1);
		if (sa != sb) return (sa < sb) ? -1 : 1;
		if (sa == 0) return 0;
		const lns_rounding::E ka = ldexp(lns_rounding::exponentOf(a), static_cast<int>(B::rbits));
		const lns_rounding::E kb = ldexp(lns_rounding::exponentOf(b), static_cast<int>(A::rbits));
		const int magnitude = (ka < kb) ? -1 : ((kb < ka) ? 1 : 0);
		return (sa > 0) ? magnitude : -magnitude;
	}
}

// nexttoward: the target is an lns of any layout, compared exactly. Its target type used to be
// lns<128, 15>, which fails the class's own static_assert, so nexttoward could not be instantiated.
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra, unsigned tnbits, unsigned trbits, typename tbt, auto... txtra>
lns<nbits, rbits, bt, xtra...> nexttoward(lns<nbits, rbits, bt, xtra...> x, const lns<tnbits, trbits, tbt, txtra...>& target) {
	if (x.isnan()) return x;
	if (target.isnan()) { x.setnan(); return x; }
	const int c = lns_math::compareValues(x, target);
	if (c < 0) ++x;
	else if (c > 0) --x;
	return x;
}

}} // namespace sw::universal
