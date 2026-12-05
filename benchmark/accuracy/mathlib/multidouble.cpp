// multidouble.cpp: the multi-component types for the mathlib benchmark (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/dd_cascade/dd_cascade.hpp>
#include <universal/number/td_cascade/td_cascade.hpp>
#include <universal/number/qd_cascade/qd_cascade.hpp>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {

	void register_multidouble() {
		add<dd, Kind::Binary, Step::None>("multi-component", "dd");
		add<qd, Kind::Binary, Step::None>("multi-component", "qd");
		add<dd_cascade, Kind::Binary, Step::None>("multi-component", "dd_cascade");
		add<td_cascade, Kind::Binary, Step::None>("multi-component", "td_cascade");
		add<qd_cascade, Kind::Binary, Step::None>("multi-component", "qd_cascade");
	}

}}}  // namespace sw::universal::mathlib_benchmark
