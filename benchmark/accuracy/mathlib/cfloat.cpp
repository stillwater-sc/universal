// cfloat.cpp: the IEEE-754 cfloat configurations for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_cfloat() {
		add<fp8>("cfloat", "fp8");
		add<fp16>("cfloat", "fp16");
		add<fp32>("cfloat", "fp32");
		add<fp64>("cfloat", "fp64");
		add<fp80>("cfloat", "fp80");
		add<fp128>("cfloat", "fp128");
		add<fp256>("cfloat", "fp256");
	}

}}}  // namespace sw::universal::mathlib_benchmark
