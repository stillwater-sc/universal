#pragma once
// attributes.hpp: free functions reporting properties of a bpoxel
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

namespace sw { namespace universal {

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool ubit(const bpoxel<nbits, rs, es, bt>& v) noexcept { return v.ubit(); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
constexpr bool isexact(const bpoxel<nbits, rs, es, bt>& v) noexcept { return v.isexact(); }

}} // namespace sw::universal
