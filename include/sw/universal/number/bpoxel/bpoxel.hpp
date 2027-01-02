#pragma once
// bpoxel.hpp: umbrella header for the bpoxel, a bounded posit with an uncertainty bit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
// The bounded tile of bvalid: Epic #1632, #2376.

////////////////////////////////////////////////////////////////////////////////////////
///  COMPILATION DIRECTIVES TO DIFFERENT COMPILERS
#include <universal/utility/architecture.hpp>
#include <universal/utility/bit_cast.hpp>
#include <universal/utility/directives.hpp>

#include <iostream>
#include <iomanip>

////////////////////////////////////////////////////////////////////////////////////////
///  BEHAVIORAL COMPILATION SWITCHES
// BPOXEL_THROW_ARITHMETIC_EXCEPTION: throw on NaR operands and division by zero, left to
// the application to define before this include; its default and its forwarding to the
// building blocks live in bpoxel_impl.hpp.

////////////////////////////////////////////////////////////////////////////////////////
/// generic number system traits
#include <universal/traits/number_traits.hpp>
#include <universal/traits/arithmetic_traits.hpp>
#include <universal/common/number_traits_reports.hpp>

////////////////////////////////////////////////////////////////////////////////////////
/// the library: the arithmetic core, then the text layers (#1334)
#include <universal/number/bpoxel/core.hpp>
#include <universal/number/bpoxel/manipulators.hpp>
#include <universal/number/bpoxel/iostream.hpp>
#include <universal/number/bpoxel/attributes.hpp>
