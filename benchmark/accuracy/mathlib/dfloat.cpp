// dfloat.cpp: the IEEE-754 decimal formats for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/dfloat/dfloat.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_dfloat() {
		add<decimal32,      Kind::Decimal>("decimal", "decimal32");
		add<decimal32_dpd,  Kind::Decimal>("decimal", "decimal32_dpd");
		add<decimal64,      Kind::Decimal>("decimal", "decimal64");
		add<decimal64_dpd,  Kind::Decimal>("decimal", "decimal64_dpd");
		add<decimal128,     Kind::Decimal>("decimal", "decimal128");
		add<decimal128_dpd, Kind::Decimal>("decimal", "decimal128_dpd");
	}

}}}  // namespace sw::universal::mathlib_benchmark
