#pragma once
// numeric_limits.hpp: definition of numeric_limits for the bpoxel
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <limits>
#include <universal/utility/decimal_digits.hpp>   // digits10, max_digits10, exponent10

namespace std {

template <unsigned nbits, unsigned rs, unsigned es, typename bt>
class numeric_limits< sw::universal::bpoxel<nbits, rs, es, bt> > {
public:
	using Bpoxel  = sw::universal::bpoxel<nbits, rs, es, bt>;
	using Lattice = typename Bpoxel::lattice_type;
	static constexpr bool is_specialized = true;
	static constexpr Bpoxel min()           { return Bpoxel(sw::universal::SpecificValue::minpos); }
	static constexpr Bpoxel max()           { return Bpoxel(sw::universal::SpecificValue::maxpos); }
	static constexpr Bpoxel lowest()        { return Bpoxel(sw::universal::SpecificValue::maxneg); }
	// the exact tiles at the lattice's epsilon and round error (bposit's rule, #2336: where
	// 2^-fbits lies below the range, epsilon is minpos)
	static constexpr Bpoxel epsilon()       { return Bpoxel(std::numeric_limits<Lattice>::epsilon()); }
	static constexpr Bpoxel round_error()   { return Bpoxel(std::numeric_limits<Lattice>::round_error()); }
	static constexpr Bpoxel denorm_min()    { return Bpoxel(sw::universal::SpecificValue::minpos); }
	// the open tile (maxpos, inf) stands in for infinity
	static constexpr Bpoxel infinity()      { return Bpoxel(sw::universal::SpecificValue::infpos); }
	static constexpr Bpoxel quiet_NaN()     { return Bpoxel(sw::universal::SpecificValue::nar); }
	static constexpr Bpoxel signaling_NaN() { return Bpoxel(sw::universal::SpecificValue::nar); }

	static constexpr int  digits         = static_cast<int>(Bpoxel::fbits) + 1;
	static constexpr int  digits10       = sw::universal::decimal_digits10(digits);
	static constexpr int  max_digits10   = sw::universal::decimal_max_digits10(digits);
	static constexpr bool is_signed      = true;
	static constexpr bool is_integer     = false;
	static constexpr bool is_exact       = false;
	static constexpr int  radix          = 2;
	static constexpr int  min_exponent   = Bpoxel::minscale + 1;
	static constexpr int  min_exponent10 = sw::universal::decimal_min_exponent10(min_exponent);
	static constexpr int  max_exponent   = Bpoxel::maxscale + 1;
	static constexpr int  max_exponent10 = sw::universal::decimal_max_exponent10(max_exponent);
	static constexpr bool has_infinity      = false;   // the end tiles are open intervals, not infinities
	static constexpr bool has_quiet_NaN     = true;
	static constexpr bool has_signaling_NaN = false;
	static constexpr float_denorm_style has_denorm = denorm_absent;
	static constexpr bool has_denorm_loss   = false;
	static constexpr bool is_iec559         = false;
	static constexpr bool is_bounded        = true;
	static constexpr bool is_modulo         = false;
	static constexpr bool traps             = false;
	static constexpr bool tinyness_before   = false;
	static constexpr float_round_style round_style = round_toward_neg_infinity;   // a value is stored as its tile's lower end
};

} // namespace std
