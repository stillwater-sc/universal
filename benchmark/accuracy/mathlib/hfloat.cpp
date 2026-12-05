// hfloat.cpp: the IBM hexadecimal formats for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/hfloat/hfloat.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_hfloat() {
		// hfloat truncates, as System/360 does, and its ++ adds 1: no correctly rounded count
		add<hfp32,  Kind::Binary, Step::None>("hexadecimal", "hfp32");
		add<hfp64,  Kind::Binary, Step::None>("hexadecimal", "hfp64");
		add<hfp128, Kind::Binary, Step::None>("hexadecimal", "hfp128");
	}

}}}  // namespace sw::universal::mathlib_benchmark
