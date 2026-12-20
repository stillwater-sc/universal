#pragma once
// register_class.hpp: registers the types of one width class (#2277)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <string>
#include "../width_classes.hpp"
#include "../mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	inline std::string tname(const char* family, unsigned n) { return std::string(family) + "<" + std::to_string(n) + ">"; }
	inline std::string tname(const char* family, unsigned n, unsigned a) { return std::string(family) + "<" + std::to_string(n) + "," + std::to_string(a) + ">"; }
	inline std::string tname(const char* family, unsigned n, unsigned a, unsigned b) {
		return std::string(family) + "<" + std::to_string(n) + "," + std::to_string(a) + "," + std::to_string(b) + ">";
	}

	// the families no class can measure, listed in every class
	inline void skip_unmeasured(unsigned n) {
		skip_width(n, "areal", tname("areal", n), "areal has no sqrt, exp or log");
		skip_width(n, "dbns", tname("dbns", n), "dbns has no sqrt, exp or log");
	}

	// the parameterized families at width n
	template<unsigned n>
	void register_class() {
		static_assert(n > 4, "the 4-bit class is tabulated: register_class4()");
		add_width<cfloat_w<n>>(n, "cfloat", tname("cfloat", n, cfloat_es(n)));
		add_width<posit_w<n>, Kind::Binary, Step::Tapered>(n, "posit", tname("posit", n, 2));
		if constexpr (has_bposit(n)) add_width<bposit_w<n>, Kind::Binary, Step::Tapered>(n, "bposit", tname("bposit", n, 6, 5));
		else skip_width(n, "bposit", tname("bposit", n, 6, 5), n > 64 ? "bposit stops at 64 bits" : "bposit<n,6,5> needs n > 1 + rs + es = 12");
		if constexpr (has_takum(n)) add_width<takum_w<n>, Kind::Binary, Step::Tapered>(n, "takum", tname("takum", n));
		else skip_width(n, "takum", tname("takum", n), "takum stops at 64 bits");
		if constexpr (has_takum_log(n)) add_width<takum_log_w<n>, Kind::Logarithmic, Step::Tapered>(n, "takum_log", tname("takum_log", n));
		else skip_width(n, "takum_log", tname("takum_log", n), "its values reach the reference through double, whose rounding of an input near 1 reaches the last bits of its log past 32 bits");
		// lns and fixpnt hold a fixed band of magnitudes: they are sampled on the part of the class
		// domain they hold, and do not narrow it (#2277, 2026-12-19)
		if constexpr (has_lns(n)) add_width<lns_w<n>, Kind::Logarithmic>(n, "lns", tname("lns", n, 3 * n / 4), false);
		else skip_width(n, "lns", tname("lns", n, 3 * n / 4), "its values reach the reference through double, whose rounding of an input near 1 reaches the last bits of its log past 32 bits");
		add_width<fixpnt_w<n>>(n, "fixpnt", tname("fixpnt", n, n / 2), false);
		skip_unmeasured(n);
	}

}}}}  // namespace sw::universal::mathlib_benchmark::width
