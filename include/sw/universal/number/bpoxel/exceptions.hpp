#pragma once
// exceptions.hpp: exception hierarchy for exceptions during bpoxel arithmetic calculations
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <string>
#include <universal/common/exceptions.hpp>

namespace sw { namespace universal {

struct bpoxel_arithmetic_exception : public universal_arithmetic_exception {
	bpoxel_arithmetic_exception(const std::string& error)
		: universal_arithmetic_exception(std::string("bpoxel arithmetic exception: ") + error) {};
};
struct bpoxel_operand_is_nar : public bpoxel_arithmetic_exception {
	bpoxel_operand_is_nar() : bpoxel_arithmetic_exception("operand is nar") {}
};
struct bpoxel_divide_by_zero : public bpoxel_arithmetic_exception {
	bpoxel_divide_by_zero() : bpoxel_arithmetic_exception("divide by zero") {}
};
struct bpoxel_divide_by_nar : public bpoxel_arithmetic_exception {
	bpoxel_divide_by_nar() : bpoxel_arithmetic_exception("divide by nar") {}
};
struct bpoxel_numerator_is_nar : public bpoxel_arithmetic_exception {
	bpoxel_numerator_is_nar() : bpoxel_arithmetic_exception("numerator is nar") {}
};

struct bpoxel_internal_exception : public universal_internal_exception {
	bpoxel_internal_exception(const std::string& error)
		: universal_internal_exception(std::string("bpoxel internal exception: ") + error) {};
};

}} // namespace sw::universal
