// class_128.cpp: the 128-bit class of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/dd_cascade/dd_cascade.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	void register_128() {
		register_class<128>();   // cfloat<128,15> is IEEE quad
		add_width<dd, Kind::Binary, Step::None>(128, "multi-component", "dd");
		add_width<dd_cascade, Kind::Binary, Step::None>(128, "multi-component", "dd_cascade");
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
