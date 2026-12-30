#pragma once
// nvblock_impl.hpp: definition of the nvblock type for NVIDIA NVFP4 block formats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// NVIDIA NVFP4 differs from OCP MX in three key ways:
//   1. Smaller blocks (16 vs 32)
//   2. Non-power-of-two block scale (e4m3 vs e8m0)
//   3. External per-tensor FP32 scale
//
// Dequantize: dst[i] = tensor_scale * block_scale * element[i]
// Quantize:   raw_scale = amax / elem_max, block_scale = round_to_e4m3(raw_scale)

#include <string>
#include <iosfwd>       // std::ostream in the stream-operator declaration (#1334)
#include <string>       // std::string, returned by the text layer's builders
#include <cmath>
#include <cstring>
#include <limits>
#include <algorithm>

#include <universal/number/microfloat/core.hpp>   // the element type; its text layer is separate (#1334)
#include <universal/number/nvblock/nvblock_fwd.hpp>
#include <universal/number/nvblock/exceptions.hpp>

namespace sw { namespace universal {

// nvblock: NVIDIA two-level block scaling format
// Template parameters:
//   ElementType - microfloat element type (e.g. e2m1 for NVFP4)
//   BlockSize   - number of elements per block (16 for NVFP4)
//   ScaleType   - block-level scale type (e4m3_saturating for NVFP4, fractional precision)
template<typename ElementType, size_t BlockSize, typename ScaleType>
class nvblock {
public:
	static constexpr size_t blockSize = BlockSize;

	nvblock() = default;

	constexpr nvblock(const nvblock&) = default;
	constexpr nvblock(nvblock&&) = default;

	constexpr nvblock& operator=(const nvblock&) = default;
	constexpr nvblock& operator=(nvblock&&) = default;

	// quantize a float array into this NV block
	// NVIDIA NVFP4 algorithm:
	//   1. Pre-divide inputs by tensor_scale
	//   2. amax = max(|pre_scaled[i]|)
	//   3. raw_scale = amax / elem_max
	//   4. block_scale = round_to_ScaleType(raw_scale)
	//   5. element[i] = round_to_ElementType(pre_scaled[i] / block_scale)
	//
	// Constexpr-safe: no log2 / ldexp / floor / round needed (the e4m3
	// fractional scale stores the actual value, not a power-of-2 exponent).
	// std::fabs is replaced inline with `(x < 0) ? -x : x`.
	constexpr void quantize(const float* src, float tensor_scale = 1.0f, size_t n = BlockSize) noexcept {
		if (n > BlockSize) n = BlockSize;

		// Compute elem_max: the largest representable value in ElementType
		float elem_max = compute_elem_max();

		// Step 1: pre-divide by tensor_scale, once per element, and find amax. A NaN input makes the
		// block NaN, as it does an MX block (#2086): the scale is e4m3's NaN, which dequantizes every
		// element to NaN, and the elements are zeroed so the contents are deterministic. It was
		// dropped: NaN is not greater than amax, and e2m1 turned it into 0 (#2096). A tensor_scale of
		// 0 gives the zero block, NaN inputs included.
		float pre_scaled[BlockSize]{};
		float amax = 0.0f;
		for (size_t i = 0; i < n; ++i) {
			const float v = (tensor_scale != 0.0f) ? src[i] / tensor_scale : 0.0f;
			if (v != v) {
				_block_scale.setnan(NAN_TYPE_QUIET);
				for (size_t j = 0; j < BlockSize; ++j) set_element_zero(j);
				return;
			}
			pre_scaled[i] = v;
			float a = v < 0.0f ? -v : v;  // constexpr fabs
			if (a > amax) amax = a;
		}

		// Step 2: compute block scale
		if (amax == 0.0f) {
			_block_scale.clear(); // zero scale
			for (size_t i = 0; i < BlockSize; ++i) {
				set_element_zero(i);
			}
			return;
		}

		// raw_scale = amax / elem_max, rounded to nearest ScaleType. A scale past the scale type's
		// maxpos clamps to it (#2358): a non-saturating scale type (e4m3fn, e5m2) turned a finite
		// block into a NaN or infinite scale, and an infinite scale times a zero element is NaN.
		float raw_scale = amax / elem_max;
		_block_scale.from_float(raw_scale);
		if (_block_scale.isnan() || _block_scale.isinf()) _block_scale.maxpos();

		// Ensure block_scale is not zero (would cause division by zero)
		float bs = _block_scale.to_float();
		if (bs == 0.0f) {
			// Scale underflowed to zero; use minimum positive representable
			_block_scale.minpos();
			bs = _block_scale.to_float();
		}

		// Step 3: quantize each element. The element clamps to the element type's maxpos (#2358):
		// the scale is amax / elem_max rounded to nearest, so when it rounds down the largest
		// element lands above elem_max, and a non-saturating element type (e4m3fn, e5m2) made it a
		// NaN or inf. The largest element clips, as #1302 decided for the block scale.
		float inv_bs = 1.0f / bs;
		for (size_t i = 0; i < n; ++i) {
			float v = pre_scaled[i] * inv_bs;
			if (v > elem_max) v = elem_max;
			else if (v < -elem_max) v = -elem_max;
			set_element_from_float(i, v);
		}
		// zero-fill remaining elements
		for (size_t i = n; i < BlockSize; ++i) {
			set_element_zero(i);
		}
	}

	// dequantize this NV block into a float array
	// dst[i] = tensor_scale * block_scale * element[i]
	// If block_scale is NaN, all outputs are NaN
	constexpr void dequantize(float* dst, float tensor_scale = 1.0f, size_t n = BlockSize) const noexcept {
		if (n > BlockSize) n = BlockSize;

		if (_block_scale.isnan()) {
			for (size_t i = 0; i < n; ++i) {
				dst[i] = std::numeric_limits<float>::quiet_NaN();
			}
			return;
		}

		float s = tensor_scale * _block_scale.to_float();
		for (size_t i = 0; i < n; ++i) {
			dst[i] = s * get_element_float(i);
		}
	}

	// return dequantized element i (without tensor_scale; just block_scale * elem)
	constexpr float operator[](size_t i) const noexcept {
		if (i >= BlockSize) return 0.0f;
		if (_block_scale.isnan()) return std::numeric_limits<float>::quiet_NaN();
		return _block_scale.to_float() * get_element_float(i);
	}

	// block dot product with dual tensor scales
	// result = scale_a * scale_b * block_scale_a * block_scale_b * sum(elem_a[i] * elem_b[i])
	constexpr float dot(const nvblock& rhs, float scale_a = 1.0f, float scale_b = 1.0f) const noexcept {
		if (_block_scale.isnan() || rhs._block_scale.isnan()) {
			return std::numeric_limits<float>::quiet_NaN();
		}
		float sum = 0.0f;
		for (size_t i = 0; i < BlockSize; ++i) {
			sum += get_element_float(i) * rhs.get_element_float(i);
		}
		return scale_a * scale_b * _block_scale.to_float() * rhs._block_scale.to_float() * sum;
	}

	// accessors
	constexpr const ScaleType& block_scale() const noexcept { return _block_scale; }
	constexpr ScaleType& block_scale() noexcept { return _block_scale; }

	constexpr const ElementType& element(size_t i) const noexcept { return _elements[i]; }
	constexpr ElementType& element(size_t i) noexcept { return _elements[i]; }

	static constexpr size_t size() noexcept { return BlockSize; }

	// modifiers
	constexpr void clear() noexcept {
		_block_scale.clear();
		for (size_t i = 0; i < BlockSize; ++i) {
			set_element_zero(i);
		}
	}

	constexpr void setscalebits(unsigned bits) noexcept {
		_block_scale.setbits(bits);
	}

private:
	// compute the maximum representable value in the element type.
	// Constructs via the constexpr SpecificValue ctor (microfloat #811);
	// to_float is constexpr after PR #811.
	static constexpr float compute_elem_max() noexcept {
		return ElementType(SpecificValue::maxpos).to_float();
	}

	// helper: set element i to zero
	constexpr void set_element_zero(size_t i) noexcept {
		_elements[i].clear();
	}

	// helper: convert element i to float
	constexpr float get_element_float(size_t i) const noexcept {
		return _elements[i].to_float();
	}

	// helper: set element from float (in quantized space, no further scaling)
	constexpr void set_element_from_float(size_t i, float v) noexcept {
		_elements[i].from_float(v);
	}

	ScaleType   _block_scale;
	ElementType _elements[BlockSize];
};

////////////////////////    functions   /////////////////////////////////

/// stream operators


}} // namespace sw::universal
