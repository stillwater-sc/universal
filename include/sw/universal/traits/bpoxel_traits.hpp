#pragma once
// bpoxel_traits.hpp : traits for the bpoxel
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <type_traits>
#include <universal/traits/integral_constant.hpp>
// This traits header relies on being included after the bpoxel class is defined.

namespace sw { namespace universal {

template<typename _Ty>
struct is_bpoxel_trait
	: false_type
{
};
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
struct is_bpoxel_trait< sw::universal::bpoxel<nbits, rs, es, bt> >
	: true_type
{
};

template<typename _Ty>
constexpr bool is_bpoxel = is_bpoxel_trait<_Ty>::value;

template<typename _Ty, typename Type = void>
using enable_if_bpoxel = std::enable_if_t<is_bpoxel<_Ty>, Type>;

}} // namespace sw::universal
