// class_narrow.cpp: the 4, 8, 10, 12 and 14-bit classes of the width-class benchmark (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include "register_class.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	// 16 encodings: every one is tabulated rather than sampled
	void register_class4() {
		add_exhaustive<cfloat4>(4, "cfloat", "fp4");
		add_exhaustive<posit_w<4>, Kind::Binary, Step::Tapered>(4, "posit", tname("posit", 4, 2));
		add_exhaustive<lns_w<4>, Kind::Logarithmic>(4, "lns", tname("lns", 4, 3), false);
		add_exhaustive<fixpnt_w<4>>(4, "fixpnt", tname("fixpnt", 4, 2), false);
		skip_width(4, "microfloat", "e2m1", "microfloat has no sqrt, exp or log; fp4 has its value set");
		skip_width(4, "bposit", tname("bposit", 4, 6, 5), "bposit<n,6,5> needs n > 1 + rs + es = 12");
		skip_width(4, "takum", tname("takum", 4), "takum needs more than 5 bits");
		skip_width(4, "takum_log", tname("takum_log", 4), "takum needs more than 5 bits");
		skip_unmeasured(4);
	}

	void register_narrow() {
		register_class4();
		register_class<8>();
		skip_width(8, "microfloat", "e4m3, e5m2", "microfloat has no sqrt, exp or log");
		register_class<10>();
		register_class<12>();
		register_class<14>();
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
