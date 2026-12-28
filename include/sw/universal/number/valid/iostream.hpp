#pragma once

#include <iostream>
#include <universal/number/poxel/poxel.hpp>
#include <universal/number/interval/iostream.hpp>   // to_interval results print too (conversion.hpp)
#include <universal/number/valid/core.hpp>

namespace sw {
namespace universal {

template<unsigned nbits, unsigned es, typename bt>
std::ostream& operator<<(std::ostream& stream, const valid<nbits, es, bt>& value) {
	using Valid = valid<nbits, es, bt>;
	if (value.isnar())
		return stream << "[nar]";
	if (value.isempty())
		return stream << "[empty]";
	if (value.isfull())
		return stream << "[full]";   // the whole circle, +-inf included

	// the tile at +-inf prints as inf; the others as their poxel
	auto tile = [&](const typename Valid::poxel_type& p) -> std::ostream& {
		if (p.key() == Valid::kinf) return stream << "inf";
		return stream << p;
	};
	// one tile, exact or open, prints once: V(1e300) printed ((1024, inf), (1024, inf)) (#2336)
	if (value.lb() == value.ub())
		return tile(value.lb());

	// an upper end below the lower one wraps through +-inf: [2, -2] is |x| >= 2 (#2001)
	stream << (value.lower_open() ? '(' : '[');
	tile(value.lb()) << ", ";
	return tile(value.ub()) << (value.upper_open() ? ')' : ']');
}

}
}  // namespace sw
