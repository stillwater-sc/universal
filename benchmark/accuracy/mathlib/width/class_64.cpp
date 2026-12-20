// class_64.cpp: the 64-bit class of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	void register_64() {
		register_class<64>();
		add_width<double, Kind::Binary, Step::Native>(64, "native", "double");
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
