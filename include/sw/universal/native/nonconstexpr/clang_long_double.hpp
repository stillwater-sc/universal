#pragma once
#include <string>
#include <sstream>
// clang_long_double.hpp: nonconstexpr implementation of IEEE-754 long double manipulators
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#if defined(__clang__)
/* Clang/LLVM. ---------------------------------------------- */

namespace sw { namespace universal {

/////////////////////////////////////////////////////////////////////////////////////////////////////////
// compiler specific long double IEEE floating point

// __arm__ which is defined for 32bit arm, and 32bit arm only.
// __aarch64__ which is defined for 64bit arm, and 64bit arm only.

#if defined(UNIVERSAL_ARCH_X86_64)
	//////////////////////////////////////////////////////////////////////////////////////////
	///        X86 architecture

	// generate a color coded binary string for a native long double precision IEEE floating point
	// generate a hex string for a native long double precision IEEE floating point
	inline std::string to_hex(long double number, bool nibbleMarker = false, bool hexPrefix = true) {
		char hexChar[16] = {
			'0', '1', '2', '3', '4', '5', '6', '7',
			'8', '9', 'A', 'B', 'C', 'D', 'E', 'F',
		};
		long_double_decoder decoder;
		decoder.ld = number;
		// lower segment
		uint64_t bits = decoder.bits[1];
		//	std::cout << "\nconvert  : " << to_binary(bits, 32) << " : " << bits << '\n';
		std::stringstream s;
		if (hexPrefix) s << "0x";
		int nrNibbles = 16;
		int nibbleIndex = (nrNibbles - 1);
		uint64_t mask = (0xFull << (nibbleIndex * 4));
		//	std::cout << "mask       : " << to_binary(mask, nbits) << '\n';
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		// lower segment
		bits = decoder.bits[0];
		nibbleIndex = (nrNibbles - 1);
		mask = (0xFull << (nibbleIndex * 4));
		//	std::cout << "mask       : " << to_binary(mask, nbits) << '\n';
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		return s.str();
	}

	// generate a binary string for a native long double precision IEEE floating point
	inline std::string to_binary(long double number, bool bNibbleMarker = false) {
		std::stringstream s;
		long_double_decoder decoder;
		decoder.ld = number;

		s << "0b";
		// print sign bit
		s << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x4000;
			for (int i = 14; i >= 0; --i) {
				s << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print the explicit integer bit, then the 63 fraction bits, as gcc's to_binary does (#2203)
		s << (decoder.parts.bit63 ? '1' : '0');
		uint64_t mask = (uint64_t(1) << 62);
		for (int i = 62; i >= 0; --i) {
			s << ((decoder.parts.fraction & mask) ? '1' : '0');
			if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
			mask >>= 1;
		}

		return s.str();
	}



	inline std::string color_print(long double number) {
		std::stringstream s;
		long_double_decoder decoder;
		decoder.ld = number;

		Color red(ColorCode::FG_RED);
		Color yellow(ColorCode::FG_YELLOW);
		Color blue(ColorCode::FG_BLUE);
		Color magenta(ColorCode::FG_MAGENTA);
		Color cyan(ColorCode::FG_CYAN);
		Color white(ColorCode::FG_WHITE);
		Color def(ColorCode::FG_DEFAULT);

		// print prefix
		s << yellow << "0b";

		// print sign bit
		s << red << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x4000;   // the exponent field is 15 bits
			for (int i = 14; i >= 0; --i) {
				s << cyan << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (i > 0 && i % 4 == 0) s << cyan << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print the explicit integer bit, then the 63 fraction bits 62..0 (both bit 63 and bit 62
		// were dropped, #2203)
		s << magenta << (decoder.parts.bit63 ? '1' : '0');
		uint64_t mask = (uint64_t(1) << 62);
		for (int i = 62; i >= 0; --i) {
			s << magenta << ((decoder.parts.fraction & mask) ? '1' : '0');
			if (i > 0 && i % 4 == 0) s << magenta << '\'';
			mask >>= 1;
		}

		s << def;
		return s.str();
	}

#else
	//////////////////////////////////////////////////////////////////////////////////////////
	///        not POWER, and not X86
	///        could be ARM or RISC-V

// POWER takes the 128-bit raw-bit branch, as gcc does: its long_double_decoder has the same
// fraction/upper/exponent/sign fields. The POWER section used to be empty, so clang on POWER had
// no to_hex, to_binary or color_print for long double (#2203).
#if (__LDBL_MANT_DIG__ == 113) || defined(UNIVERSAL_ARCH_POWER)
	//////////////////////////////////////////////////////////////////////////////////////////
	///        128-bit IEEE binary128 long double (e.g. Clang targeting Android aarch64)

	// generate a hex string for a native long double precision IEEE floating point
	inline std::string to_hex(long double number, bool nibbleMarker = false, bool hexPrefix = true) {
		char hexChar[16] = {
			'0', '1', '2', '3', '4', '5', '6', '7',
			'8', '9', 'A', 'B', 'C', 'D', 'E', 'F',
		};
		long_double_decoder decoder;
		decoder.ld = number;
		// upper segment
		uint64_t bits = decoder.bits[1];
		std::stringstream s;
		if (hexPrefix) s << "0x";
		int nrNibbles = 16;
		int nibbleIndex = (nrNibbles - 1);
		uint64_t mask = (0xFull << (nibbleIndex * 4));
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		// lower segment
		bits = decoder.bits[0];
		nibbleIndex = (nrNibbles - 1);
		mask = (0xFull << (nibbleIndex * 4));
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		return s.str();
	}

	// generate a binary string for a native long double precision IEEE floating point
	inline std::string to_binary(long double number, bool bNibbleMarker = false) {
		std::stringstream s;
		long_double_decoder decoder;
		decoder.ld = number;

		s << "0b";
		// print sign bit
		s << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x4000;
			for (int i = 14; i >= 0; --i) {
				s << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print fraction bits: 112 bits = 48 upper + 64 lower
		{
			uint64_t mask = (uint64_t(1) << 47);
			for (int i = 47; i >= 0; --i) {
				s << ((decoder.parts.upper & mask) ? '1' : '0');
				if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
				mask >>= 1;
			}
		}
		{
			uint64_t mask = (uint64_t(1) << 63);
			for (int i = 63; i >= 0; --i) {
				s << ((decoder.parts.fraction & mask) ? '1' : '0');
				if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
				mask >>= 1;
			}
		}

		return s.str();
	}



	// generate a color coded binary string for a native long double precision IEEE floating point
	inline std::string color_print(long double number) {
		std::stringstream s;
		long_double_decoder decoder;
		decoder.ld = number;

		Color red(ColorCode::FG_RED);
		Color yellow(ColorCode::FG_YELLOW);
		Color blue(ColorCode::FG_BLUE);
		Color magenta(ColorCode::FG_MAGENTA);
		Color cyan(ColorCode::FG_CYAN);
		Color white(ColorCode::FG_WHITE);
		Color def(ColorCode::FG_DEFAULT);

		// print prefix
		s << yellow << "0b";

		// print sign bit
		s << red << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x4000;
			for (int i = 14; i >= 0; --i) {
				s << cyan << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (i > 0 && i % 4 == 0) s << cyan << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print fraction bits: 112 bits = 48 upper + 64 lower
		{
			uint64_t mask = (uint64_t(1) << 47);
			for (int i = 47; i >= 0; --i) {
				s << magenta << ((decoder.parts.upper & mask) ? '1' : '0');
				if (i > 0 && i % 4 == 0) s << magenta << '\'';
				mask >>= 1;
			}
		}
		{
			uint64_t mask = (uint64_t(1) << 63);
			for (int i = 63; i >= 0; --i) {
				s << magenta << ((decoder.parts.fraction & mask) ? '1' : '0');
				if (i > 0 && i % 4 == 0) s << magenta << '\'';
				mask >>= 1;
			}
		}

		s << def;
		return s.str();
	}

#else
	//////////////////////////////////////////////////////////////////////////////////////////
	///        long double == double (e.g. Apple Clang on macOS aarch64)

	// generate a hex string for a native long double precision IEEE floating point
	inline std::string to_hex(long double number, bool nibbleMarker = false, bool hexPrefix = true) {
		char hexChar[16] = {
			'0', '1', '2', '3', '4', '5', '6', '7',
			'8', '9', 'A', 'B', 'C', 'D', 'E', 'F',
		};
		long_double_decoder decoder;
		decoder.ld = number;
		// upper segment
		uint64_t bits = decoder.bits[1];
		std::stringstream s;
		if (hexPrefix) s << "0x";
		int nrNibbles = 16;
		int nibbleIndex = (nrNibbles - 1);
		uint64_t mask = (0xFull << (nibbleIndex * 4));
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		// lower segment
		bits = decoder.bits[0];
		nibbleIndex = (nrNibbles - 1);
		mask = (0xFull << (nibbleIndex * 4));
		for (int n = nrNibbles - 1; n >= 0; --n) {
			uint64_t raw = (bits & mask);
			uint8_t nibble = static_cast<uint8_t>(raw >> (nibbleIndex * 4));
			s << hexChar[nibble];
			if (nibbleMarker && n > 0 && (n % 4) == 0) s << '\'';
			mask >>= 4;
			--nibbleIndex;
		}
		return s.str();
	}

	// generate a binary string for a native long double precision IEEE floating point
	inline std::string to_binary(long double number, bool bNibbleMarker = false) {
		std::stringstream s;
		double_decoder decoder;
		decoder.d = number;

		s << "0b";
		// print sign bit
		s << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x400;
			for (int i = 10; i >= 0; --i) {
				s << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print fraction bits
		uint64_t mask = (uint64_t(1) << 51);
		for (int i = 51; i >= 0; --i) {
			s << ((decoder.parts.fraction & mask) ? '1' : '0');
			if (bNibbleMarker && i != 0 && (i % 4) == 0) s << '\'';
			mask >>= 1;
		}

		return s.str();
	}



	// generate a color coded binary string for a native long double precision IEEE floating point
	inline std::string color_print(long double number) {
		std::stringstream s;
		double_decoder decoder;
		decoder.d = number;

		Color red(ColorCode::FG_RED);
		Color yellow(ColorCode::FG_YELLOW);
		Color blue(ColorCode::FG_BLUE);
		Color magenta(ColorCode::FG_MAGENTA);
		Color cyan(ColorCode::FG_CYAN);
		Color white(ColorCode::FG_WHITE);
		Color def(ColorCode::FG_DEFAULT);

		// print prefix
		s << yellow << "0b";

		// print sign bit
		s << red << (decoder.parts.sign ? '1' : '0') << '.';

		// print exponent bits
		{
			uint64_t mask = 0x400;
			for (int i = 10; i >= 0; --i) {
				s << cyan << ((decoder.parts.exponent & mask) ? '1' : '0');
				if (i > 0 && i % 4 == 0) s << cyan << '\'';
				mask >>= 1;
			}
		}

		s << '.';

		// print fraction bits
		uint64_t mask = (uint64_t(1) << 51);
		for (int i = 51; i >= 0; --i) {
			s << magenta << ((decoder.parts.fraction & mask) ? '1' : '0');
			if (i > 0 && i % 4 == 0) s << magenta << '\'';
			mask >>= 1;
		}

		s << def;
		return s.str();
	}
#endif // __LDBL_MANT_DIG__
#endif

}} // namespace sw::universal

#endif // __clang__
