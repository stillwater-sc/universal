// class_32_48.cpp: the 32, 40 and 48-bit classes of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	void register_32_48() {
		register_class<32>();
		add_width<float, Kind::Binary, Step::Native>(32, "native", "float");
		register_class<40>();
		register_class<48>();
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
