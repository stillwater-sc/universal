// takum.cpp: linear and logarithmic takums for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "aliases.hpp"
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_takum() {
		add<takum8, Kind::Binary, Step::Tapered>("takum", "takum8");
		add<takum16, Kind::Binary, Step::Tapered>("takum", "takum16");
		add<takum32, Kind::Binary, Step::Tapered>("takum", "takum32");
		add<takum_log8, Kind::Logarithmic, Step::Tapered>("takum", "takum_log8");
		add<takum_log16, Kind::Logarithmic, Step::Tapered>("takum", "takum_log16");
		add<takum_log32, Kind::Logarithmic, Step::Tapered>("takum", "takum_log32");
	}

}}}  // namespace sw::universal::mathlib_benchmark
