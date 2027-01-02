#pragma once
// bpoxel_fwd.hpp: forward declarations of the bpoxel, a bounded posit with an uncertainty bit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>

namespace sw { namespace universal {

// bpoxel<nbits, rs, es, bt>: the lattice of a bposit<nbits - 1, rs, es> plus a trailing ubit
template<unsigned nbits, unsigned rs, unsigned es, typename bt> class bpoxel;

// bpoxels of the standard b-posit lattices <16, 6, 5> and <32, 6, 5>; bposit64's needs a
// 65-bit tile, which waits on a wide bposit codec (#1632)
using bpoxel17 = bpoxel<17, 6, 5, std::uint32_t>;
using bpoxel33 = bpoxel<33, 6, 5, std::uint64_t>;

}} // namespace sw::universal
