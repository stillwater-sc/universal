#pragma once

#include <limits>
#include <universal/number/valid/core.hpp>
#include <universal/utility/decimal_digits.hpp>

namespace std {

template<unsigned nbits, unsigned es, typename bt>
class numeric_limits<sw::universal::valid<nbits, es, bt>> {
	using Valid = sw::universal::valid<nbits, es, bt>;
	using Posit = typename Valid::posit_type;

  public:
	static constexpr bool               is_specialized = true;
	static Valid                        min() noexcept { return Valid(Posit(sw::universal::SpecificValue::minpos)); }
	static Valid                        max() noexcept { return Valid(Posit(sw::universal::SpecificValue::maxpos)); }
	static Valid                        lowest() noexcept { return Valid(Posit(sw::universal::SpecificValue::maxneg)); }
	static Valid                        epsilon() noexcept { return Valid(std::numeric_limits<Posit>::epsilon()); }
	static Valid                        round_error() noexcept { return Valid(Posit(0.5)); }
	static Valid                        denorm_min() noexcept { return min(); }
	// has_infinity is false: infinity() is the closed maxpos, though valid's end tiles (maxpos, inf)
	// and (-inf, -maxpos) reach past it
	static Valid                        infinity() noexcept { return max(); }
	static Valid                        quiet_NaN() noexcept { return Valid(Posit(sw::universal::SpecificValue::nar)); }
	static Valid                        signaling_NaN() noexcept { return quiet_NaN(); }
	static constexpr int                digits            = std::numeric_limits<Posit>::digits;
	static constexpr int                digits10          = sw::universal::decimal_digits10(digits);
	static constexpr int                max_digits10      = sw::universal::decimal_max_digits10(digits);
	static constexpr bool               is_signed         = true;
	static constexpr bool               is_integer        = false;
	static constexpr bool               is_exact          = false;
	static constexpr int                radix             = 2;
	static constexpr int                min_exponent      = std::numeric_limits<Posit>::min_exponent;
	static constexpr int                max_exponent      = std::numeric_limits<Posit>::max_exponent;
	static constexpr bool               has_infinity      = false;
	static constexpr bool               has_quiet_NaN     = true;
	static constexpr bool               has_signaling_NaN = true;
	static constexpr float_denorm_style has_denorm        = denorm_absent;
	static constexpr bool               has_denorm_loss   = false;
	static constexpr bool               is_iec559         = false;
	static constexpr bool               is_bounded        = true;
	static constexpr bool               is_modulo         = false;
	static constexpr bool               traps             = false;
	static constexpr bool               tinyness_before   = false;
	// a valid does not round to nearest: every operation encloses its exact result outward, to the
	// tiles that hold it, which no float_round_style names (#2336)
	static constexpr float_round_style  round_style       = round_indeterminate;
};

}  // namespace std
