#pragma once

#include <iostream>
#include <universal/number/poxel/poxel.hpp>
#include <universal/number/valid/core.hpp>

namespace sw {
namespace universal {

template<unsigned nbits, unsigned es, typename bt>
std::ostream& operator<<(std::ostream& stream, const valid<nbits, es, bt>& value) {
	if (value.isnar())
		return stream << "[nar]";

	// one tile, exact or open, prints once: V(1e300) printed ((1024, inf), (1024, inf)) (#2336)
	if (value.lb() == value.ub())
		return stream << value.lb();

	return stream << (value.lower_open() ? '(' : '[') << value.lb() << ", " << value.ub()
	              << (value.upper_open() ? ')' : ']');
}

}
}  // namespace sw
