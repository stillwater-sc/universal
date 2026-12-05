// native_fixpnt.cpp: the native types and fixpnt for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_native_fixpnt() {
		add<float, Kind::Binary, Step::Native>("native", "float");
		add<double, Kind::Binary, Step::Native>("native", "double");
		add<long double, Kind::Binary, Step::Native>("native", "long double");

		add<fixpnt< 8,  4, Saturate>>("fixpnt", "fixpnt<8,4>");
		add<fixpnt<12,  6, Saturate>>("fixpnt", "fixpnt<12,6>");
		add<fixpnt<16,  8, Saturate>>("fixpnt", "fixpnt<16,8>");
		add<fixpnt<24, 12, Saturate>>("fixpnt", "fixpnt<24,12>");
		add<fixpnt<32, 16, Saturate>>("fixpnt", "fixpnt<32,16>");
	}

}}}  // namespace sw::universal::mathlib_benchmark
