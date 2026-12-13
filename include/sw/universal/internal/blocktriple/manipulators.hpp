#pragma once
// manipulators.hpp: text produced from a blocktriple
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The <iomanip> half of blocktriple's text layer (#1334): type_tag, to_binary,
// to_triple, and the out-of-line definition of blocktriple::to_string, declared
// in blocktriple.hpp but defined here so the core needs no <sstream>.
//
// to_binary and to_triple read _sign, _scale and _significand directly, so they
// remain friends of the class; blocktriple.hpp declares that friendship and this
// header supplies the definitions.
//
// to_string(BlockTripleOperator) lives here rather than in iostream.hpp because
// type_tag needs the operator's NAME, not a stream insertion. Keeping the string
// form in the <iomanip> layer is what stops this header depending on that one.
#include <algorithm>   // std::min
#include <universal/internal/blocksignificand/manipulators.hpp>   // to_binary(blocksignificand), used by to_triple below (#1389)
#include <cmath>       // std::pow, std::log10, std::floor
#include <cstddef>     // size_t
#include <cstdint>
#include <ios>
#include <iomanip>
#include <sstream>
#include <string>
#include <typeinfo>
#include <vector>      // std::vector
#include <universal/native/integers.hpp>          // to_binary(uint64_t)
#include <universal/number/support/decimal.hpp>   // support::decimal, for power_of_five
#include <universal/internal/blocktriple/blocktriple.hpp>

namespace sw { namespace universal {

// the operator tag as a string
inline std::string to_string(BlockTripleOperator op) {
	switch (op) {
	case BlockTripleOperator::REP:  return "REP";
	case BlockTripleOperator::ADD:  return "ADD";
	case BlockTripleOperator::MUL:  return "MUL";
	case BlockTripleOperator::DIV:  return "DIV";
	case BlockTripleOperator::SQRT: return "SQRT";
	default: return "NOP";
	}
}

// Generate a type tag for this type: blocktriple<fbits, operator, unsigned int>
template<unsigned fbits, BlockTripleOperator op, typename bt>
std::string type_tag(const blocktriple<fbits, op, bt>& = {}) {
	std::stringstream s;
	s << "blocktriple<"
	  << std::setw(3) << fbits << ", "
      << to_string(op) << ", "
	  << type_tag(bt{}) << '>';
	return s.str();
}

// convert blocktriple to a formatted decimal string
// Follows the same interface as ereal::to_string() for consistency.
// Uses support::decimal for exact binary-to-decimal conversion.
// power_of_five: a decimal helper used only by to_string, which is why it lives
// in the text layer. It was a private static member of blocktriple, and keeping
// it there meant the core carried support/decimal.hpp (#1334).
// Compute 5^n using repeated squaring with support::decimal
inline support::decimal power_of_five(size_t n) {
	support::decimal result;
	result.setdigit(1);
	support::decimal base;
	base.setdigit(5);
	while (n > 0) {
		if (n & 1) support::mul(result, base);
		if (n > 1) support::mul(base, base);
		n >>= 1;
	}
	return result;
}

// The decimal text of the exact value, as printf and std::ostream print a double (#2231):
//   - fixed:        %f, precision fraction digits
//   - scientific:   %e, precision fraction digits
//   - neither:      %g, max(precision, 1) significant digits, in fixed notation when the decimal
//                   exponent X satisfies -4 <= X < P and in scientific otherwise, with trailing
//                   zeros (and a bare '.') removed unless showpoint is set
//   - the last printed digit rounds to nearest, ties to even, on the exact value
//   - a '.' with no digits after it only with showpoint
// It printed scientific for defaultfloat, rounded ties up, and truncated in fixed notation where the
// value is below the last printed place: posit<16,1>(4.5) at %.0e printed 5e+00, and -0.0072 at
// %.2f printed -0.00.
template<unsigned fbits, BlockTripleOperator op, typename bt>
std::string blocktriple<fbits, op, bt>::to_string(std::streamsize precision, std::streamsize width,
		bool fixed, bool scientific, bool internal,
		bool left, bool showpos, bool uppercase,
		char fill, bool showpoint) const
{
	std::string s;
	if (fixed && scientific) fixed = false; // hexfloat is not supported: scientific takes precedence
	const bool general = !fixed && !scientific;   // defaultfloat: %g
	// std::ostream::precision() accepts a negative value and operator<< forwards it unchanged. A
	// negative precision has no meaning as a digit count: treat it as 0 (#1404), and %g reads 0 as 1.
	if (precision < 0) precision = 0;
	const long long P = (precision == 0) ? 1 : static_cast<long long>(precision);   // %g significant digits

	if (_nan) {
		s = _sign ? (uppercase ? "SNAN" : "snan") : (uppercase ? "QNAN" : "qnan");
		goto apply_width;
	}

	{
		// sign prefix for non-NaN values
		if (_sign) { s += '-'; } else { if (showpos) s += '+'; }

		if (_inf) {
			s += uppercase ? "INF" : "inf";
		}
		else if (_zero) {
			// as printf prints 0.0: 0.000000, 0.000000e+00, and 0 for %g (0.00000 with showpoint)
			const long long fractionDigits = general ? (showpoint ? P - 1 : 0) : static_cast<long long>(precision);
			s += '0';
			if (fractionDigits > 0 || showpoint) s += '.';
			s.append(static_cast<size_t>(fractionDigits), '0');
			if (scientific) {
				s += uppercase ? "E+00" : "e+00";
			}
		}
		else {
			// Normal value: exact binary-to-decimal via support::decimal
			// Value = significand * 2^(scale - radix)
			// where significand is stored as an integer with radix point at position 'radix'

			// Step 1: accumulate significand bits into a decimal integer
			support::decimal sig;
			sig.setzero();
			support::decimal bitWeight;
			bitWeight.setdigit(1);
			for (unsigned i = 0; i < bfbits; ++i) {
				if (_significand.at(i)) {
					support::add(sig, bitWeight);
				}
				support::add(bitWeight, bitWeight); // bitWeight *= 2
			}

			// Step 2: compute effective exponent
			long long effExp = static_cast<long long>(_scale) - static_cast<long long>(radix);

			// Step 3: scale the significand to get exact decimal digits
			// sig * 2^effExp = exact value
			// If effExp >= 0: multiply sig by 2^effExp
			// If effExp < 0:  sig * 2^(-|e|) = sig * 5^|e| / 10^|e|
			//   so multiply sig by 5^|e| and remember |e| implied fractional digits
			if (effExp > 100000 || effExp < -100000) {
				// Extreme case: an approximate scientific notation from the significand and the
				// binary exponent, as the exact expansion would have over 30000 digits
				// the significand's double is already scaled by 2^-radix, so the binary exponent
				// that goes with it is the scale, not effExp: with effExp the magnitude was off by
				// 2^radix (2^100084 printed 9.66e+30127, not 1.93e+30128)
				double sigVal = static_cast<double>(_significand);
				double log10Val = static_cast<double>(_scale) * 0.30102999566398119521 + std::log10(sigVal);
				long long decExp = static_cast<long long>(std::floor(log10Val));
				double mantissa = std::pow(10.0, log10Val - static_cast<double>(decExp));
				if (mantissa >= 10.0) { mantissa /= 10.0; ++decExp; }
				if (mantissa < 1.0) { mantissa *= 10.0; --decExp; }
				// the mantissa in scientific notation: when rounding carries it to 10, its own
				// exponent is 1, and it folds into decExp so one exponent is emitted
				std::ostringstream oss;
				if (showpoint) oss << std::showpoint;
				oss << std::scientific;
				oss.precision(general ? static_cast<std::streamsize>(P - 1) : precision);
				oss << mantissa;
				std::string m = oss.str();
				const size_t mExp = m.find('e');
				if (mExp != std::string::npos) {
					decExp += std::stoll(m.substr(mExp + 1));
					m.erase(mExp);
				}
				if (general && !showpoint && m.find('.') != std::string::npos) {
					while (!m.empty() && m.back() == '0') m.pop_back();
					if (!m.empty() && m.back() == '.') m.pop_back();
				}
				s += m;
				s += uppercase ? 'E' : 'e';
				append_exponent(s, decExp);
				goto apply_width;
			}

			long long impliedFracDigits = 0;
			if (effExp > 0) {
				support::decimal pow2;
				pow2.powerOf2(static_cast<size_t>(effExp));
				support::mul(sig, pow2);
			}
			else if (effExp < 0) {
				long long absExp = -effExp;
				support::decimal pow5 = power_of_five(static_cast<size_t>(absExp));
				support::mul(sig, pow5);
				impliedFracDigits = absExp;
			}

			sig.unpad();

			// Step 4: the exact digits, most significant first: value = 0.d0 d1 d2 ... * 10^(sciExponent + 1)
			long long totalDigits = static_cast<long long>(sig.size());
			long long sciExponent = (totalDigits - 1) - impliedFracDigits;
			std::vector<int> digits(static_cast<size_t>(totalDigits));
			for (long long i = 0; i < totalDigits; ++i) {
				digits[static_cast<size_t>(i)] = sig[static_cast<size_t>(totalDigits - 1 - i)];
			}

			// Step 5: keep K significant digits, rounding to nearest, ties to even. K can be 0 or
			// negative in fixed notation: the value is then below the last printed place, and rounds
			// to 0 or, past half of that place, up to one unit of it.
			auto roundToDigits = [&](long long K) {
				if (K >= totalDigits) return;
				bool up = false;
				if (K >= 0) {
					const int roundDigit = digits[static_cast<size_t>(K)];
					bool sticky = false;
					for (long long i = K + 1; i < totalDigits && !sticky; ++i) sticky = (digits[static_cast<size_t>(i)] != 0);
					const bool odd = (K > 0) && (digits[static_cast<size_t>(K - 1)] & 1);
					up = (roundDigit > 5) || (roundDigit == 5 && (sticky || odd));
				}
				const long long keep = (K > 0) ? K : 0;
				digits.resize(static_cast<size_t>(keep));
				if (up) {
					long long k = keep - 1;
					while (k >= 0) {
						if (++digits[static_cast<size_t>(k)] < 10) break;
						digits[static_cast<size_t>(k)] = 0;
						--k;
					}
					if (k < 0) {
						// carry out of the most significant digit, or K == 0: one unit at the next place up
						digits.insert(digits.begin(), 1);
						if (K > 0) digits.pop_back();   // keep K digits: the last one is a carried 0
						sciExponent += (K > 0) ? 1 : (1 - K);
					}
				}
				else if (keep == 0) {
					sciExponent = 0;   // rounded to zero
				}
				totalDigits = static_cast<long long>(digits.size());
			};

			// the digit at decimal place 10^e, 0 outside the kept digits
			auto digitAt = [&](long long e) -> int {
				const long long i = sciExponent - e;
				return (i >= 0 && i < totalDigits) ? digits[static_cast<size_t>(i)] : 0;
			};

			auto formatFixed = [&](long long fractionDigits) {
				roundToDigits(sciExponent + 1 + fractionDigits);
				if (totalDigits == 0 || sciExponent < 0) {
					s += '0';
				}
				else {
					for (long long e = sciExponent; e >= 0; --e) s += static_cast<char>('0' + digitAt(e));
				}
				if (fractionDigits > 0 || showpoint) s += '.';
				for (long long e = -1; e >= -fractionDigits; --e) s += static_cast<char>('0' + digitAt(e));
			};

			auto formatScientific = [&](long long fractionDigits) {
				roundToDigits(1 + fractionDigits);
				s += static_cast<char>('0' + digitAt(sciExponent));
				if (fractionDigits > 0 || showpoint) s += '.';
				for (long long e = sciExponent - 1; e >= sciExponent - fractionDigits; --e) s += static_cast<char>('0' + digitAt(e));
				s += uppercase ? 'E' : 'e';
				append_exponent(s, sciExponent);
			};

			if (fixed) {
				formatFixed(static_cast<long long>(precision));
			}
			else if (scientific) {
				formatScientific(static_cast<long long>(precision));
			}
			else {
				// %g: the exponent X is that of the value rounded to P significant digits
				roundToDigits(P);
				const long long X = sciExponent;
				const size_t mark = s.size();
				if (X >= -4 && X < P) formatFixed(P - 1 - X); else formatScientific(P - 1);
				if (!showpoint) {
					// remove trailing zeros of the fraction, then a bare '.'
					const size_t ePos = s.find_first_of("eE", mark);
					std::string tail = (ePos == std::string::npos) ? std::string() : s.substr(ePos);
					std::string body = (ePos == std::string::npos) ? s : s.substr(0, ePos);
					if (body.find('.', mark) != std::string::npos) {
						while (!body.empty() && body.back() == '0') body.pop_back();
						if (!body.empty() && body.back() == '.') body.pop_back();
					}
					s = body + tail;
				}
			}
		}
	}

apply_width:
	// process width/fill/alignment
	if (width > 0 && s.length() < static_cast<size_t>(width)) {
		size_t nrCharsToFill = static_cast<size_t>(width) - s.length();
		if (internal) {
			const bool hasSign = !s.empty() && (s[0] == '-' || s[0] == '+');
			s.insert(hasSign ? static_cast<std::string::size_type>(1)
			                 : static_cast<std::string::size_type>(0),
			         nrCharsToFill, fill);
		}
		else if (left) {
			s.append(nrCharsToFill, fill);
		}
		else {
			s.insert(static_cast<std::string::size_type>(0), nrCharsToFill, fill);
		}
	}

	return s;
}

template<unsigned fbits, BlockTripleOperator op, typename bt>
std::string to_binary(const sw::universal::blocktriple<fbits, op, bt>& a, bool nibbleMarker) {
	return to_triple(a, nibbleMarker);
}

template<unsigned fbits, BlockTripleOperator op, typename bt>
std::string to_triple(const blocktriple<fbits, op, bt>& a, bool nibbleMarker) {
	std::stringstream s;
	s << (a._sign ? "(-, " : "(+, ");
	s << std::setw(3) << a._scale << ", ";
	s << to_binary(a._significand, nibbleMarker) << ')';
	return s.str();
}

}} // namespace sw::universal
