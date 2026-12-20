// class_16_28.cpp: the 16, 20, 24 and 28-bit classes of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/bfloat16/bfloat16.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	void register_16_28() {
		register_class<16>();   // cfloat<16,5> is IEEE half
		add_width<bfloat16>(16, "bfloat16", "bfloat16");
		register_class<20>();
		register_class<24>();
		register_class<28>();
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
