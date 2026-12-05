// ereal.cpp: ereal at full precision for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/ereal/ereal.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_ereal() {
		add<ereal< 2, double>, Kind::Binary, Step::None>("ereal", "ereal<2, double>");
		add<ereal< 4, double>, Kind::Binary, Step::None>("ereal", "ereal<4, double>");
		add<ereal< 8, double>, Kind::Binary, Step::None>("ereal", "ereal<8, double>");
		add<ereal<16, double>, Kind::Binary, Step::None>("ereal", "ereal<16, double>");
		// ereal<maxlimbs, double> takes at most 19 limbs (max_safe_limbs, a static_assert in ereal_impl.hpp):
		// more push the last limb below the smallest normal double, which breaks the expansion arithmetic
		skip("ereal", "ereal<32, double>", "not a valid configuration: maxlimbs <= 19 for double limbs");
	}

}}}  // namespace sw::universal::mathlib_benchmark
