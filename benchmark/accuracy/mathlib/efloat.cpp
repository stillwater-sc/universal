// efloat.cpp: efloat at full precision for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/efloat/efloat.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_efloat() {
		add<efloat< 2>, Kind::Binary, Step::None>("efloat", "efloat<2>");
		add<efloat< 4>, Kind::Binary, Step::None>("efloat", "efloat<4>");
		add<efloat< 8>, Kind::Binary, Step::None>("efloat", "efloat<8>");
		add<efloat<16>, Kind::Binary, Step::None>("efloat", "efloat<16>");
		add<efloat<32>, Kind::Binary, Step::None>("efloat", "efloat<32>");
		add<efloat<64>, Kind::Binary, Step::None>("efloat", "efloat<64>");
	}

}}}  // namespace sw::universal::mathlib_benchmark
