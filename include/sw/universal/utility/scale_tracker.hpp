#pragma once
// scale_tracker.hpp: utility object to histogram the scales (binary exponents) seen during a computation
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <algorithm>   // std::fill
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <ostream>
#include <vector>

namespace sw { namespace universal {

struct scaleTracker {
public:
	// smallest and biggest scale must be strictly ordered with operator < (== less then) 
	scaleTracker(int smallestScale, int biggestScale) : scales(1ull + biggestScale - smallestScale), minScale(smallestScale), maxScale(biggestScale), underflows(0), overflows(0)
	{
	}

	// clear the occurrence counts, but keep the configuration of the scale tracker. The bins are
	// zeroed, not removed: scales.clear() emptied the vector, so the next incr() wrote out of
	// bounds, and the underflow and overflow counts survived (#2203).
	void clear() {
		std::fill(scales.begin(), scales.end(), size_t(0));
		underflows = 0;
		overflows = 0;
	}

	// the count for one scale; 0 outside [minScale, maxScale]
	size_t count(int scale) const noexcept {
		if (scale < minScale || scale > maxScale) return 0;
		return scales[static_cast<size_t>(static_cast<int64_t>(scale) - static_cast<int64_t>(minScale))];
	}
	size_t underflowCount() const noexcept { return underflows; }
	size_t overflowCount() const noexcept { return overflows; }
	size_t bins() const noexcept { return scales.size(); }

	void incr(int scale) {
		if (scale < minScale) {
			++underflows;
		}
		else {
			if (scale > maxScale) {
				++overflows;
			}
			else {
				size_t index = static_cast<size_t>(static_cast<int64_t>(scale) - static_cast<int64_t>(minScale));
				scales[index] += 1;
			}
		}
	}

	void report(std::ostream& ostr) {
		int i = minScale;
		for (auto f : scales) {
			ostr << std::setw(4) << i++ << " : " << f << '\n';
		}
		ostr << "underflows : " << underflows << '\n';
		ostr << "overflows  : " << overflows << '\n';
	}

private:
	std::vector<size_t> scales;
	int minScale;
	int maxScale;
	size_t underflows;
	size_t overflows;
};

}} // namespace sw::universal
