// class_256.cpp: the 256-bit class of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/qd_cascade/qd_cascade.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	void register_256() {
		register_class<256>();   // cfloat<256,19> is IEEE octuple
		add_width<qd, Kind::Binary, Step::None>(256, "multi-component", "qd");
		add_width<qd_cascade, Kind::Binary, Step::None>(256, "multi-component", "qd_cascade");
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
