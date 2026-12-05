// lns.cpp: the logarithmic number systems for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "aliases.hpp"
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_lns() {
		add<lns8,  Kind::Logarithmic>("lns", "lns8");
		add<lns12, Kind::Logarithmic>("lns", "lns12");
		add<lns16, Kind::Logarithmic>("lns", "lns16");
		add<lns24, Kind::Logarithmic>("lns", "lns24");
		add<lns32, Kind::Logarithmic>("lns", "lns32");
	}

}}}  // namespace sw::universal::mathlib_benchmark
