// posit.cpp: the standard posits for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "aliases.hpp"
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_posit() {
		add<posit8, Kind::Binary, Step::Tapered>("posit", "posit8");
		add<posit16, Kind::Binary, Step::Tapered>("posit", "posit16");
		add<posit32, Kind::Binary, Step::Tapered>("posit", "posit32");
		add<posit64, Kind::Binary, Step::Tapered>("posit", "posit64");
		add<posit128, Kind::Binary, Step::Tapered>("posit", "posit128");
		add<posit256, Kind::Binary, Step::Tapered>("posit", "posit256");
	}

}}}  // namespace sw::universal::mathlib_benchmark
