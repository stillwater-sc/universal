#pragma once
// quire_impl.hpp: generalized quire (super-accumulator) using limb-based storage
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>      // the fixed-width integer types
#include <universal/utility/exceptions.hpp>  // throw_or_abort (#1925)
#include <cmath>        // std::ldexp
#include <string>       // std::string
#include <vector>       // std::vector
#include <stdexcept>    // std::out_of_range
#include <iosfwd>       // std::ostream in the operator<< friend DECLARATION -- not <ostream>,
                        // which would put a stream header back into the core (#1334)
//
// This implementation uses a single blockbinary<qbits, LimbType, Unsigned> for the
// magnitude of the accumulator, with the sign managed externally. The blockbinary
// provides fast limb-based carry propagation using uint32_t or uint64_t limbs.
//
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/integer_cast.hpp>   // the integer-cast rule (#2104)
#include <limits>
#include <type_traits>

namespace sw { namespace universal {


/*
 generalized quire: a super-accumulator parameterized on the number type

 The quire is a fixed-point accumulator sized to hold the full dynamic range
 of products for the given number system. It uses quire_traits<NumberType> to
 determine the accumulator width, and stores the magnitude in a single
 blockbinary using fast limb-based carry propagation.

 Template parameters:
   NumberType - the scalar type being accumulated (posit, cfloat, fixpnt, lns, dbns)
   capacity   - overflow guard bits (default from quire_traits, typically 30)
   LimbType   - the unsigned integer type for limbs (uint32_t or uint64_t)

 All values in and out of the quire are (sign, scale, significand) triplets,
 represented as blocktriple values from arithmetic operations.
*/
/// Whether quire::convert_to<T>() can reach a non-native number type T through double, rounded to
/// odd (#2107). The target's own rounding of the odd double is correct when double keeps at least
/// 2 more bits than T at every scale T holds: T has at most 51 significand bits, its largest binade
/// is inside double's (above it double saturates to max()), and its lowest bit, scale
/// min_exponent - digits, is at least 2 above double's smallest subnormal, 2^-1074. posit<32,6>
/// and cfloat<32,12> pass the width test and fail the range test; cfloat<64,11> fails the width.
/// A wrapping (is_modulo) target is rejected too: its conversion from double wraps a value past its
/// range, and a quire sum past the range must saturate instead (#2107; fixpnt<52,0,Modulo> of
/// 2^60 + 1 gave 256). Its quire_resolve() rounds and saturates from the accumulator.
template<typename T>
inline constexpr bool quire_converts_through_double_v =
	!std::numeric_limits<T>::is_specialized ||
	(!std::numeric_limits<T>::is_modulo &&
	 std::numeric_limits<T>::digits <= 51 &&
	 std::numeric_limits<T>::max_exponent <= std::numeric_limits<double>::max_exponent &&
	 std::numeric_limits<T>::min_exponent - std::numeric_limits<T>::digits >= -1072);

template<typename NumberType,
         unsigned capacity = quire_traits<NumberType>::capacity,
         typename LimbType = uint32_t>
class quire {
public:
	using Traits = quire_traits<NumberType>;

	static constexpr unsigned range       = Traits::range;
	static constexpr unsigned half_range  = Traits::half_range;
	static constexpr unsigned radix_point = Traits::radix_point;
	static constexpr unsigned upper_range = Traits::upper_range;
	static constexpr unsigned qbits       = range + capacity;
	static constexpr unsigned msb_index   = qbits - 1;
	// the scales the accumulator holds: bit 0 is 2^-radix_point, bit qbits - 1 is 2^(qbits - 1 - radix_point).
	// The radix point need not sit in the middle (cfloat, fixpnt and bposit quires are asymmetric), so
	// an operand is checked against these, not against +-half_range (#2058).
	static constexpr int lowest_scale  = -static_cast<int>(radix_point);
	static constexpr int highest_scale = static_cast<int>(qbits) - 1 - static_cast<int>(radix_point);

	// the accumulator: unsigned magnitude with sign managed externally
	using accumulator_type = blockbinary<qbits, LimbType, BinaryNumberType::Unsigned>;

	// Constructors
	quire() : _sign(false), _is_pinf(false), _is_ninf(false), _is_nan(false), _is_overflow(false), _accu{} {}
	quire(int8_t   iv) { *this = static_cast<int64_t>(iv); }
	quire(int16_t  iv) { *this = static_cast<int64_t>(iv); }
	quire(int32_t  iv) { *this = static_cast<int64_t>(iv); }
	quire(int64_t  iv) { *this = iv; }
	quire(uint8_t  iv) { *this = static_cast<uint64_t>(iv); }
	quire(uint16_t iv) { *this = static_cast<uint64_t>(iv); }
	quire(uint32_t iv) { *this = static_cast<uint64_t>(iv); }
	quire(uint64_t iv) { *this = iv; }
	quire(float    iv) { *this = iv; }
	quire(double   iv) { *this = iv; }

	// construct from a blocktriple (any operator tag)
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	quire(const blocktriple<fbits, op, bt>& rhs) { *this = rhs; }

	// specific value constructor
	constexpr quire(const SpecificValue code) noexcept : _sign{false}, _is_pinf{false}, _is_ninf{false}, _is_nan{false}, _is_overflow{false}, _accu{}
	{
		switch (code) {
		case SpecificValue::maxpos:
			maxpos();
			break;
		case SpecificValue::minpos:
			minpos();
			break;
		case SpecificValue::zero:
		default:
			zero();
			break;
		case SpecificValue::minneg:
			minneg();
			break;
		case SpecificValue::maxneg:
			maxneg();
			break;
		case SpecificValue::infpos:
			_is_pinf = true;   // the accumulator has no encoding for an infinity: record the state (#2019)
			break;
		case SpecificValue::infneg:
			_is_ninf = true;
			break;
		case SpecificValue::nar:
		case SpecificValue::qnan:
		case SpecificValue::snan:
			// The quire has no numeric encoding for a NaN; record the non-finite
			// state instead. (This constructor is noexcept, so the old
			// unconditional throw here actually called std::terminate.)
			_is_nan = true;
			break;
		}
	}

	// ////////////////////////////////////////////////////////////////
	// Assignment from blocktriple (the primary input path)

	template<unsigned fbits, BlockTripleOperator op, typename bt>
	quire& operator=(const blocktriple<fbits, op, bt>& rhs) {
		reset();  // clears the non-finite state as well: a fresh assignment starts finite
		if (rhs.iszero()) return *this;
		// NaN or infinite operand: record the non-finite state (propagates on resolve).
		if (rhs.isinf() || rhs.isnan()) { record_nonfinite(rhs); return *this; }
		_sign = rhs.sign();

		const int top = leading_scale(rhs);
#if QUIRE_THROW_ARITHMETIC_EXCEPTION
		if (top > highest_scale) throw operand_too_large_for_quire{};
		if (top < lowest_scale)  throw operand_too_small_for_quire{};
#else
		// Default build: an operand outside the accumulator cannot be represented; the
		// quire is left zero (no diagnostic is printed: the core has no I/O, #1334).
		if (top > highest_scale || top < lowest_scale) {
			reset();
			return *this;
		}
#endif
		place_blocktriple(rhs);
		return *this;
	}
	// ////////////////////////////////////////////////////////////////
	// Assignment from the native Scalar type
	// Disabled for arithmetic types (float/double/int) which have dedicated overloads above.
	template<typename T = NumberType,
	         std::enable_if_t<!std::is_arithmetic_v<T>, int> = 0>
	quire& operator=(const T& rhs) {
		// a NaN operand the blocktriple cannot carry, a NaturalNumber's NaNN (#2137), makes the quire NaN
		if constexpr (requires { rhs.isnan(); }) {
			if (rhs.isnan()) { setnan(); return *this; }
		}
		// the same operand += and -= take, so q = x; q -= x leaves zero (#2204)
		if constexpr (requires { quire_exact_operand(rhs); }) return operator=(quire_exact_operand(rhs));
		else {
			blocktriple<Traits::fbits, BlockTripleOperator::REP, LimbType> v;
			rhs.normalize(v);
			return operator=(v);
		}
	}

	// Assignment from native integers
	quire& operator=(int8_t rhs) { return operator=(static_cast<int64_t>(rhs)); }
	quire& operator=(int16_t rhs) { return operator=(static_cast<int64_t>(rhs)); }
	quire& operator=(int32_t rhs) { return operator=(static_cast<int64_t>(rhs)); }
	quire& operator=(int64_t rhs) {
		clear();
		_sign = (rhs < 0);
		// Avoid UB when rhs == INT64_MIN: -(INT64_MIN) overflows signed int64_t.
		// Instead, compute magnitude in the unsigned domain.
		uint64_t magnitude = _sign
			? (static_cast<uint64_t>(-(rhs + 1)) + 1ull)
			: static_cast<uint64_t>(rhs);
		if (magnitude == 0) return *this;
		unsigned msb = find_msb(magnitude);   // the bit count: the leading bit is 2^(msb - 1)
#if QUIRE_THROW_ARITHMETIC_EXCEPTION
		if (static_cast<int>(msb) - 1 > highest_scale) throw operand_too_large_for_quire{};
#else
		if (static_cast<int>(msb) - 1 > highest_scale) { reset(); return *this; }
#endif
		// place integer value at the radix point (integers have scale >= 0)
		for (unsigned i = 0; i < 64 && i < msb; ++i) {
			if (magnitude & (uint64_t(1) << i)) {
				_accu.setbit(radix_point + i);
			}
		}
		return *this;
	}
	quire& operator=(uint8_t rhs) { return operator=(static_cast<uint64_t>(rhs)); }
	quire& operator=(uint16_t rhs) { return operator=(static_cast<uint64_t>(rhs)); }
	quire& operator=(uint32_t rhs) { return operator=(static_cast<uint64_t>(rhs)); }
	quire& operator=(uint64_t rhs) {
		clear();
		_sign = false;
		if (rhs == 0) return *this;
		unsigned msb = find_msb(rhs);         // the bit count: the leading bit is 2^(msb - 1)
#if QUIRE_THROW_ARITHMETIC_EXCEPTION
		if (static_cast<int>(msb) - 1 > highest_scale) throw operand_too_large_for_quire{};
#else
		if (static_cast<int>(msb) - 1 > highest_scale) { reset(); return *this; }
#endif
		for (unsigned i = 0; i < 64 && i < msb; ++i) {
			if (rhs & (uint64_t(1) << i)) {
				_accu.setbit(radix_point + i);
			}
		}
		return *this;
	}
	quire& operator=(float rhs) {
		reset();
		if (rhs == 0.0f) return *this;
		// all 24 significand bits: the 22 fraction bits used here dodged a blocktriple::round<>
		// defect (fbits == srcbits - 1 dropped a bit, fixed in #2052) by rounding away the
		// last bit of every float, so quire<float> = 1 + FLT_EPSILON resolved to 1 (#2054)
		blocktriple<23, BlockTripleOperator::REP, uint32_t> v(rhs);
		return *this = v;
	}
	quire& operator=(double rhs) {
		reset();
		if (rhs == 0.0) return *this;
		// all 53 significand bits, as for float above
		blocktriple<52, BlockTripleOperator::REP, uint32_t> v(rhs);
		return *this = v;
	}

	// ////////////////////////////////////////////////////////////////=
	// Accumulation operators (the core quire operations)
	// ////////////////////////////////////////////////////////////////=

	/// Add a blocktriple value to the quire
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	quire& operator+=(const blocktriple<fbits, op, bt>& rhs) {
		if (_is_nan) return *this;             // NaN is sticky: once set, accumulation is a no-op
		if (rhs.iszero()) return *this;
		// NaN or infinite operand: the sum becomes that infinity, or NaN, and stays so.
		if (rhs.isinf() || rhs.isnan()) { record_nonfinite(rhs); return *this; }
		// An infinite sum absorbs every finite term; only an opposite infinity or a
		// NaN, recorded above, can still change it.
		if (_is_pinf || _is_ninf) return *this;
		// an overflowed sum is past every finite term: it stays overflowed (#2094)
		if (_is_overflow) return *this;

		const int top = leading_scale(rhs);
#if QUIRE_THROW_ARITHMETIC_EXCEPTION
		if (top > highest_scale) throw operand_too_large_for_quire{};
		if (top < lowest_scale)  throw operand_too_small_for_quire{};
#else
		// Default build: an operand outside the accumulator cannot be represented; it is
		// skipped and the running sum is left intact (no diagnostic: the core has no I/O).
		if (top > highest_scale || top < lowest_scale) {
			return *this;
		}
#endif
		if (_sign == rhs.sign()) {
			add_blocktriple(rhs);
		}
		else {
			// The quire stores sign out-of-band and keeps _accu as an unsigned magnitude.
			// Opposite-sign accumulation therefore becomes a magnitude comparison followed by
			// unsigned subtraction; only the larger operand contributes the result sign.
			int cmp = compare_magnitude(rhs);
			if (cmp < 0) {
				// |rhs| > |*this|: |rhs| - |*this|, in place: a copy of the accumulator on the stack
				// overflowed it at bposit<64,4,20>, whose quire is 2 MB (#2336)
				reverse_subtract_blocktriple(rhs);
				_sign = rhs.sign();
			}
			else if (cmp > 0) {
				subtract_blocktriple(rhs);
			}
			else {
				// equal magnitudes: result is zero
				reset();
			}
		}
		return *this;
	}
	// Disabled for arithmetic types (float/double/int) which use the blocktriple path.
	template<typename T = NumberType,
	         std::enable_if_t<!std::is_arithmetic_v<T>, int> = 0>
	quire& operator+=(const T& rhs) {
		if constexpr (requires { rhs.isnan(); }) {
			if (rhs.isnan()) { setnan(); return *this; }   // NaN is sticky; normalize() would add 0 for NaNN
		}
		// a type whose values have more bits than its own fraction field (a dbns 3^b 2^-a) provides
		// them exactly; normalize() keeps fbits + 1 of them (#2204)
		if constexpr (requires { quire_exact_operand(rhs); }) return operator+=(quire_exact_operand(rhs));
		else {
			blocktriple<Traits::fbits, BlockTripleOperator::REP, LimbType> v;
			rhs.normalize(v);
			return operator+=(v);
		}
	}

	/// Subtract a blocktriple value from the quire
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	quire& operator-=(const blocktriple<fbits, op, bt>& rhs) {
		// negate the rhs and add
		blocktriple<fbits, op, bt> neg(rhs);
		neg.setsign(!rhs.sign());
		return *this += neg;
	}
	// Disabled for arithmetic types (float/double/int) which use the blocktriple path.
	template<typename T = NumberType,
	         std::enable_if_t<!std::is_arithmetic_v<T>, int> = 0>
	quire& operator-=(const T& rhs) {
		if constexpr (requires { rhs.isnan(); }) {
			if (rhs.isnan()) { setnan(); return *this; }
		}
		if constexpr (requires { quire_exact_operand(rhs); }) return operator-=(quire_exact_operand(rhs));
		else {
			blocktriple<Traits::fbits, BlockTripleOperator::REP, LimbType> v;
			rhs.normalize(v);
			v.setsign(!v.sign());
			return operator+=(v);
		}
	}

	/// Add two quires
	quire& operator+=(const quire& rhs) {
		// q += q doubles q: shift in place. The addition below would change rhs as it changes *this,
		// and copying a wide quire to the stack overflows a thread's stack (#2360)
		if (&rhs == this) return double_in_place();
		return accumulate(rhs, false);
	}

	/// Subtract two quires: rhs's sign and infinities are flipped on the fly, without a copy of rhs
	/// (#2360: bposit<64,4,20>'s quire is 2 MB)
	quire& operator-=(const quire& rhs) {
		if (&rhs == this) {                        // q - q: zero, or NaN for inf - inf and an overflow
			if (_is_pinf || _is_ninf || _is_overflow) setnan();
			else if (!_is_nan) reset();
			return *this;
		}
		return accumulate(rhs, true);
	}

	// ////////////////////////////////////////////////////////////////=
	// Selectors
	// ////////////////////////////////////////////////////////////////=
	// The non-finite states (#2019): NaN, +inf and -inf. isnar() is "any of them",
	// which is what a posit, with no infinities, resolves to NaR.
	bool iszero() const noexcept { return !isnar() && !_is_overflow && _accu.none(); }
	bool isoverflow() const noexcept { return !_is_nan && !_is_pinf && !_is_ninf && _is_overflow; }   // #2094
	bool isnan()  const noexcept { return _is_nan; }
	bool isinf()  const noexcept { return !_is_nan && (_is_pinf || _is_ninf); }
	bool isnar()  const noexcept { return _is_nan || _is_pinf || _is_ninf; }
	bool sign()   const noexcept { return isinf() ? _is_ninf : _sign; }
	bool isneg()  const noexcept { return sign(); }
	bool ispos()  const noexcept { return !sign(); }
	int  dynamic_range() const noexcept { return static_cast<int>(range); }
	int  max_scale() const noexcept { return highest_scale; }   // the scale of the accumulator's top bit
	int  min_scale() const noexcept { return lowest_scale; }    // the scale of its bit 0
	int  capacity_range() const noexcept { return static_cast<int>(capacity); }
	unsigned total_bits() const noexcept { return qbits + 1; }  // +1 for the sign bit

	/// Find the scale (position of MSB relative to radix point)
	int scale() const noexcept {
		const int msb = msb_index_of_accumulator();
		return (msb < 0) ? 0 : msb - static_cast<int>(radix_point);   // 0 for zero
	}

	/// Bit addressing: index 0 is at the bottom of the lower range
	bool operator[](unsigned index) const {
		if (index >= qbits) throw_or_abort(std::out_of_range("quire bit index out of range"));
		return _accu.test(index);
	}
	bool testbit(unsigned index) const {
		if (index >= qbits) throw_or_abort(std::out_of_range("quire bit index out of range"));
		return _accu.test(index);
	}

	/// Check if any bit is set at or below the given index
	bool anyAfter(unsigned index) const noexcept {
		// limb by limb (#2107): the whole limbs below index's limb, then its low bits
		if (index >= qbits) index = qbits - 1;
		const unsigned top = index / bitsInLimb;
		for (unsigned b = 0; b < top; ++b) {
			if (_accu.block(b) != 0) return true;
		}
		const unsigned low = index % bitsInLimb;   // bits 0 .. low of limb top
		const std::uint64_t limb = static_cast<std::uint64_t>(_accu.block(top));
		const std::uint64_t mask = (low == 63) ? ~std::uint64_t(0) : ((std::uint64_t(1) << (low + 1)) - 1u);
		return (limb & mask) != 0;
	}

	// ////////////////////////////////////////////////////////////////=
	// Modifiers
	// ////////////////////////////////////////////////////////////////=
	void reset() noexcept {
		_sign = false;
		_is_pinf = false;
		_is_ninf = false;
		_is_nan  = false;
		_is_overflow = false;
		_accu.clear();
	}
	void clear() noexcept { reset(); }
	void set_sign(bool v) noexcept { _sign = v; }
	void setnan() noexcept { reset(); _is_nan = true; }  // force the NaN (posit: NaR) state
	void setinf(bool negative) noexcept {            // force the +inf or -inf state
		reset();
		if (negative) _is_ninf = true; else _is_pinf = true;
	}
	void setbit(unsigned index) {
		if (index >= qbits) throw_or_abort(std::out_of_range("quire bit index out of range"));
		_accu.setbit(index);
	}
	void zero() noexcept {
		reset();
	}
	void maxpos() noexcept {
		reset();
		_accu.flip();  // largest value all bits set
	}
	void minpos() noexcept {
		reset();
		_accu.setbit(0);  // smallest value has MSB at 0
	}
	void minneg() noexcept {
		reset();
		_sign = true;
		_accu.setbit(0);  // smallest negative value has MSB at 0
	}
	void maxneg() noexcept {
		reset();
		_sign = true;
		_accu.flip();  // largest negative value has all bits set
	}

	// ////////////////////////////////////////////////////////////////=
	// Conversion: extract the accumulated value as a blocktriple
	// ////////////////////////////////////////////////////////////////=

	/// Convert quire value to a blocktriple<qbits, REP>
	blocktriple<qbits, BlockTripleOperator::REP, LimbType> to_blocktriple() const {
		blocktriple<qbits, BlockTripleOperator::REP, LimbType> result;
		if (_is_nan) { result.setnan(); return result; }
		if (isinf()) { result.setinf(_is_ninf); return result; }
		// an overflowed sum is past every value the accumulator holds, and _accu is cleared: it is
		// an infinity of its sign, as it resolves in a type with infinities (#2094), not a zero (#2107)
		if (_is_overflow) { result.setinf(_sign); return result; }
		if (iszero()) { result.setzero(_sign); return result; }

		const int msb = msb_index_of_accumulator();
		if (msb < 0) { result.setzero(_sign); return result; }

		// REP layout: the hidden bit is at index fbits == qbits, at the radix, and the qbits bits
		// below it hold the rest of the accumulator. The leading bit used to land at qbits - 1, so
		// every value read 8x too small (1.5 -> 0.1875, #2202). Limb by limb: the accumulator
		// shifted up so its leading bit leaves the top, then the hidden bit set on its own.
		result.setnormal();
		result.setsign(_sign);
		result.setscale(msb - static_cast<int>(radix_point));
		result.setradix();
		accumulator_type below = _accu;
		const unsigned shift = qbits - static_cast<unsigned>(msb);   // 1 .. qbits
		if (shift < qbits) below <<= static_cast<int>(shift); else below.clear();
		for (unsigned b = 0; b < accumulator_type::nrBlocks; ++b) result.setblock(b, below.block(b));
		result.setbit(qbits);
		return result;
	}

	/// Convert quire to a target number type.
	/// float and double are rounded to nearest, ties to even, once, from every bit of the
	/// accumulator: the leading 64 bits and a sticky bit for the rest; a value beyond the
	/// target's range overflows to +-inf, and one below it rounds through the subnormals (#2058).
	/// An integral target follows the integer-cast rule (#2104, shared/integer_cast.hpp): the
	/// value truncated toward zero; past the range, an infinity or an overflowed sum saturates to
	/// +-max() (unsigned: max() - 1, a negative value 0); NaN is the integer NaR (min(), unsigned
	/// max()). Another target of at most 8 bytes goes through double, rounded to odd, so the
	/// target's own rounding of it is correct; that needs at most 51 significand bits and a range
	/// inside double's (quire_converts_through_double_v), and any other target (cfloat<64,11>,
	/// posit<64,es>, posit<32,6>, cfloat<32,12>) does not compile: resolve it with its
	/// quire_resolve() or from to_blocktriple() (#2107).
	template<typename TargetType>
	TargetType convert_to() const {
		static_assert(sizeof(TargetType) <= 8,
			"convert_to<T>() goes through at most 64 bits of the accumulator. "
			"Use to_blocktriple() for wider target types.");
		if constexpr (!std::is_integral_v<TargetType> && !std::is_floating_point_v<TargetType>) {
			static_assert(quire_converts_through_double_v<TargetType>,
				"convert_to<T>() rounds through double, which is correct only for targets of at most 51 "
				"significand bits whose range lies inside double's. Use quire_resolve() or to_blocktriple() "
				"for wider target types.");
		}
		if constexpr (std::is_integral_v<TargetType>) {
			if (_is_nan) return integer_nar<TargetType>();
			if (isinf()) return integer_saturate<TargetType>(_is_ninf);
			if (_is_overflow) return integer_saturate<TargetType>(_sign);   // past the accumulator (#2094)
			if (iszero()) return TargetType(0);
			// |value| < 2^(s+1): the integer part, truncated toward zero, saturated
			const int s = scale();
			if (s < 0) return TargetType(0);
			if (s >= 64) return integer_saturate<TargetType>(_sign);
			std::uint64_t m = window64(static_cast<int>(radix_point));
			if (s < 63) m &= (std::uint64_t(1) << (s + 1)) - 1u;
			return integer_from_magnitude<TargetType>(_sign, false, m);
		}
		if (_is_nan) return TargetType(std::numeric_limits<double>::quiet_NaN());
		if (isinf()) {
			return TargetType(_is_ninf ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity());
		}
		if (_is_overflow) {
			// past the accumulator: an infinity for a target with infinities (#2094), and +-maxpos for
			// one without, as quire_resolve gives; a posit used to get NaR from the infinity (#2202)
			if constexpr (std::numeric_limits<TargetType>::is_specialized && !std::numeric_limits<TargetType>::has_infinity &&
			              std::is_constructible_v<TargetType, SpecificValue>) {
				return TargetType(_sign ? SpecificValue::maxneg : SpecificValue::maxpos);
			}
			else {
				return TargetType(_sign ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity());
			}
		}
		if (iszero()) {
			// zero keeps the quire's sign, as quire_round_to gives it, and is built from a floating-point
			// zero, so a narrow Result needs only its constructor from double (CodeRabbit on #2208)
			if constexpr (std::is_integral_v<TargetType>) return TargetType(0);
			else return TargetType(_sign ? -0.0 : 0.0);
		}
		const int s = scale();
		if constexpr (std::is_floating_point_v<TargetType>) {
			return round_to_native<TargetType>(s, false);
		}
		else {
			return TargetType(round_to_native<double>(s, true));
		}
	}

	// ////////////////////////////////////////////////////////////////=
	// Direct access to the accumulator (for testing and diagnostics)
	// ////////////////////////////////////////////////////////////////=
	const accumulator_type& accumulator() const noexcept { return _accu; }

	// ////////////////////////////////////////////////////////////////=
	// String representation
	// ////////////////////////////////////////////////////////////////=

	/// Load from a bit string in format "+:cccc_uuuu.llll"
	/// Returns false (without modifying the quire) on malformed or oversized input.
	bool load_bits(const std::string& string_of_bits) {
		bool parsed_sign = false;
		auto it = string_of_bits.begin();
		if (it == string_of_bits.end()) return false;
		if (*it == '-') parsed_sign = true;
		else if (*it == '+') parsed_sign = false;
		else return false;
		++it;
		if (it == string_of_bits.end() || *it != ':') return false;
		++it;
		// parse bits from MSB to LSB
		// format: capacity_upper.lower
		// we parse all bits into a linear array, then place them
		std::vector<bool> bits;
		bool seen_radix = false;
		unsigned radix_pos = 0;
		for (; it != string_of_bits.end(); ++it) {
			if (*it == '_' || *it == '\'') continue;  // skip separators
			if (*it == '.') {
				if (seen_radix) return false;  // reject duplicate radix point
				seen_radix = true;
				radix_pos = static_cast<unsigned>(bits.size());
				continue;
			}
			if (*it != '0' && *it != '1') return false;  // reject invalid characters
			bits.push_back(*it == '1');
		}
		if (!seen_radix) return false;
		// reject oversized bit strings that would be silently clipped
		unsigned total = static_cast<unsigned>(bits.size());
		unsigned lower_bits = total - radix_pos;
		unsigned upper_capacity = qbits - radix_point;  // bits above radix in accumulator
		if (radix_pos > upper_capacity || lower_bits > radix_point) return false;
		// parse into temporary accumulator, only commit on success
		accumulator_type parsed_accu{};
		for (unsigned i = 0; i < radix_pos; ++i) {
			unsigned accu_bit = radix_point + radix_pos - 1 - i;
			if (bits[i]) {
				parsed_accu.setbit(accu_bit);
			}
		}
		for (unsigned i = 0; i < lower_bits; ++i) {
			unsigned accu_bit = radix_point - 1 - i;
			if (bits[radix_pos + i]) {
				parsed_accu.setbit(accu_bit);
			}
		}
		reset();        // successfully loaded finite bits: leave the non-finite state behind
		_sign = parsed_sign;
		_accu = parsed_accu;
		return true;
	}

private:
	bool             _sign;
	// Non-finite state. The accumulator has no numeric encoding for infinities
	// or NaNs, so a non-finite operand sets one of these sticky flags; the state
	// propagates through accumulation and surfaces on resolve (#1226, #2019).
	//   _is_nan          a NaN operand, or both infinities met (+inf + -inf)
	//   _is_pinf, _is_ninf  the sum is +inf or -inf; at most one is set without _is_nan
	// While any flag is set, _sign and _accu are cleared and carry no meaning.
	bool             _is_pinf;
	bool             _is_ninf;
	bool             _is_nan;
	// A finite sum that outgrew the accumulator: a same-sign addition carried out of its top bit
	// (#2094). Sticky, with the sign of the sum in _sign; _accu is cleared. It resolves to +-maxpos
	// in a type without infinities and to +-inf in one with them, and throws quire_overflow when
	// QUIRE_THROW_ARITHMETIC_EXCEPTION is set. The carry used to be dropped, so the sum wrapped.
	bool             _is_overflow;
	accumulator_type _accu;

	// the carry out of the top bit: record the overflow, and throw when the build asks for it.  The
	// state is recorded first, so a caught quire_overflow leaves the quire overflowed, not holding
	// the wrapped sum (#2107).
	void record_overflow() {
		_accu.clear();
		_is_overflow = true;
#if QUIRE_THROW_ARITHMETIC_EXCEPTION
		throw quire_overflow{};
#endif
	}
	// an overflowed sum orders like the infinity of its sign: its magnitude is past every finite
	// sum the accumulator holds
	bool above_all() const noexcept { return _is_pinf || (_is_overflow && !_sign); }
	bool below_all() const noexcept { return _is_ninf || (_is_overflow && _sign); }

	/// Record a NaN or infinite operand. Opposite infinities make NaN.
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	void record_nonfinite(const blocktriple<fbits, op, bt>& v) noexcept {
		if (v.isnan() || _is_nan) { setnan(); return; }
		bool negative = v.sign();
		if ((negative && _is_pinf) || (!negative && _is_ninf)) { setnan(); return; }
		setinf(negative);
	}

	/// The leading 64 bits of the nonzero accumulator, its leading bit at bit 63, and whether
	/// any bit below them is set. s is the scale of the leading bit.
	void leading_bits(int s, std::uint64_t& m, bool& sticky) const {
		const int top = s + static_cast<int>(radix_point);
		m = window64(top - 63);
		sticky = (top - 64 >= 0) && anyAfter(static_cast<unsigned>(top - 64));
	}

	static constexpr unsigned bitsInLimb = static_cast<unsigned>(sizeof(LimbType) * 8u);

	/// Accumulator bits pos .. pos + 63 as bits 0 .. 63, read limb by limb (#2107); a bit
	/// outside the accumulator reads as 0.
	std::uint64_t window64(int pos) const noexcept {
		constexpr int B = static_cast<int>(bitsInLimb);
		constexpr int nrLimbs = static_cast<int>(accumulator_type::nrBlocks);
		std::uint64_t r = 0;
		int b = (pos >= 0) ? pos / B : -((-pos + B - 1) / B);   // the limb holding bit pos (floor)
		for (; b < nrLimbs && b * B < pos + 64; ++b) {
			if (b < 0) continue;
			const std::uint64_t limb = static_cast<std::uint64_t>(_accu.block(static_cast<unsigned>(b)));
			const int off = b * B - pos;                         // where the limb's bit 0 lands
			if (off >= 0) r |= limb << off;                       // off < 64 by the loop bound
			else r |= limb >> (-off);                             // -off < B <= 64
		}
		return r;
	}

	/// The index of the accumulator's leading set bit, or -1 for zero, read limb by limb
	int msb_index_of_accumulator() const noexcept {
		for (unsigned b = accumulator_type::nrBlocks; b-- > 0;) {
			std::uint64_t limb = static_cast<std::uint64_t>(_accu.block(b));
			if (limb == 0) continue;
			int i = -1;
			while (limb != 0) { limb >>= 1; ++i; }
			return static_cast<int>(b * bitsInLimb) + i;
		}
		return -1;
	}

	/// The nonzero, finite value rounded to the native binary floating-point type Real: to
	/// nearest, ties to even, or, with toOdd, to odd (the last kept bit ORed with the dropped
	/// ones), which a later rounding to at least 2 fewer bits leaves correct. Overflow is +-inf
	/// (toOdd: +-max(), which a later rounding saturates or overflows as the target does).
	template<typename Real>
	Real round_to_native(int s, bool toOdd) const {
		using Lim = std::numeric_limits<Real>;
		constexpr int p    = Lim::digits;            // significand bits, the hidden one included
		constexpr int emin = Lim::min_exponent - 1;  // the scale of the smallest normal
		constexpr int emax = Lim::max_exponent - 1;  // the scale of the largest binade
		std::uint64_t m;
		bool sticky;
		leading_bits(s, m, sticky);
		// the value is m 2^(s - 63) plus the sticky tail; quantum q = 2^(max(s, emin) - (p - 1))
		const int q = ((s > emin) ? s : emin) - (p - 1);
		const int shift = q - (s - 63);              // the low bits of m below the quantum
		std::uint64_t kept;
		bool roundBit, rest;
		if (shift >= 65) { kept = 0; roundBit = false; rest = true; }
		else if (shift == 64) { kept = 0; roundBit = (m >> 63) != 0; rest = ((m << 1) != 0) || sticky; }
		else {
			kept = m >> shift;
			roundBit = (shift > 0) && (((m >> (shift - 1)) & 1u) != 0);
			rest = sticky || ((shift > 1) && ((m & ((std::uint64_t(1) << (shift - 1)) - 1u)) != 0));
		}
		if (toOdd) {
			if (roundBit || rest) kept |= 1u;
		}
		else if (roundBit && (rest || (kept & 1u))) {
			++kept;                                      // a carry to 2^p stays exact in Real
		}
		Real v;
		if (s > emax) {
			v = toOdd ? Lim::max() : Lim::infinity();
		}
		else {
			v = std::ldexp(static_cast<Real>(kept), q); // exact, or the overflow of a carry: inf
			if (toOdd && std::isinf(v)) v = Lim::max();
		}
		return _sign ? -v : v;
	}

	/// The scale of a blocktriple's leading significand bit: its scale, plus the bits a MUL or
	/// ADD result carries above its radix (accu_base_offset places by the static radix)
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	static int leading_scale(const blocktriple<fbits, op, bt>& v) {
		constexpr unsigned bfbits = blocktriple<fbits, op, bt>::bfbits;
		constexpr int bt_radix = blocktriple<fbits, op, bt>::radix;
		for (unsigned i = bfbits; i-- > 0;) {
			if (v.test(i)) return v.scale() + static_cast<int>(i) - bt_radix;
		}
		return v.scale();
	}

	// ////////////////////////////////////////////////////////////////=
	// Internal helpers for blocktriple accumulation
	// ////////////////////////////////////////////////////////////////=

	/// Compute the accumulator base offset for a blocktriple value.
	/// The blocktriple's radix defines the binary point position in the
	/// significand. Bit i in the significand represents 2^(i - bt_radix)
	/// in the significand, so the absolute value contribution of bit i is:
	///   2^(scale + i - bt_radix)
	/// which maps to accumulator position: radix_point + scale + i - bt_radix.
	/// We return (radix_point + scale - bt_radix) so callers just add i.
	///
	/// NOTE: We use the static radix (not MSB position) because MUL products
	/// can have overflow form (MSB above radix), and using MSB would misplace
	/// all bits by the overflow amount.
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	static int accu_base_offset(const blocktriple<fbits, op, bt>& v) {
		constexpr int bt_radix = blocktriple<fbits, op, bt>::radix;
		return static_cast<int>(radix_point) + v.scale() - bt_radix;
	}

	/// Scatter a blocktriple's significand bits into a temporary accumulator
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	static void scatter_to_accumulator(const blocktriple<fbits, op, bt>& v, int base, accumulator_type& dest) {
		constexpr unsigned bfbits = blocktriple<fbits, op, bt>::bfbits;
		for (unsigned i = 0; i < bfbits; ++i) {
			if (v.test(i)) {
				int accu_pos = base + static_cast<int>(i);
				if (accu_pos >= 0 && accu_pos < static_cast<int>(qbits)) {
					dest.setbit(static_cast<unsigned>(accu_pos));
				}
			}
		}
	}

	/// Place a blocktriple's significand bits into the accumulator at the correct position
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	void place_blocktriple(const blocktriple<fbits, op, bt>& v) {
		int base = accu_base_offset(v);
		scatter_to_accumulator(v, base, _accu);
	}

	// The accumulator is changed in place, a limb at a time, and only over the limbs an operand
	// covers: an accumulator-sized temporary per operation cost O(qbits) for every term and, at
	// bposit<64,4,20>, put several 2 MB copies on the stack (#2336).
	static constexpr unsigned nrLimbs = accumulator_type::nrBlocks;
	static constexpr std::uint64_t limbMask = (bitsInLimb == 64) ? ~std::uint64_t(0) : ((std::uint64_t(1) << bitsInLimb) - 1u);
	static constexpr std::uint64_t topMask  = (qbits % bitsInLimb == 0) ? limbMask : ((std::uint64_t(1) << (qbits % bitsInLimb)) - 1u);

	std::uint64_t limb(unsigned k) const noexcept { return static_cast<std::uint64_t>(_accu.block(k)); }
	void setlimb(unsigned k, std::uint64_t x) noexcept { _accu.setblock(k, static_cast<LimbType>(x)); }

	// a + b + carry in one limb; carry is 0 or 1
	static std::uint64_t add_limb(std::uint64_t a, std::uint64_t b, std::uint64_t& carry) noexcept {
		if constexpr (bitsInLimb < 64) {
			const std::uint64_t t = a + b + carry;
			carry = t >> bitsInLimb;
			return t & limbMask;
		}
		else {
			const std::uint64_t t = a + b;
			const std::uint64_t c1 = (t < a) ? 1u : 0u;
			const std::uint64_t r = t + carry;
			carry = c1 + ((r < t) ? 1u : 0u);
			return r;
		}
	}
	// a - b - borrow in one limb; borrow is 0 or 1
	static std::uint64_t sub_limb(std::uint64_t a, std::uint64_t b, std::uint64_t& borrow) noexcept {
		if constexpr (bitsInLimb < 64) {
			const std::uint64_t t = a - b - borrow;   // wraps modulo 2^64: the top bit is the borrow
			borrow = t >> 63;
			return t & limbMask;
		}
		else {
			const std::uint64_t d = a - b;
			const std::uint64_t b1 = (a < b) ? 1u : 0u;
			const std::uint64_t r = d - borrow;
			borrow = b1 + ((d < borrow) ? 1u : 0u);
			return r;
		}
	}

	// the limbs [lo, hi] of the accumulator that a blocktriple's significand covers; false if none
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	static bool window(const blocktriple<fbits, op, bt>& v, int base, unsigned& lo, unsigned& hi) noexcept {
		constexpr int bfbits = static_cast<int>(blocktriple<fbits, op, bt>::bfbits);
		const int first = (base > 0) ? base : 0;
		const int last = (base + bfbits - 1 < static_cast<int>(qbits) - 1) ? base + bfbits - 1 : static_cast<int>(qbits) - 1;
		if (first > last) return false;
		(void)v;
		lo = static_cast<unsigned>(first) / bitsInLimb;
		hi = static_cast<unsigned>(last) / bitsInLimb;
		return true;
	}

	// limb k of the significand of v placed at base: what scatter_to_accumulator would put there
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	static std::uint64_t operand_limb(const blocktriple<fbits, op, bt>& v, int base, unsigned k) noexcept {
		constexpr int bfbits = static_cast<int>(blocktriple<fbits, op, bt>::bfbits);
		const int B = static_cast<int>(bitsInLimb);
		const int at = static_cast<int>(k) * B;
		int from = at - base, to = at + B - base;              // significand bits [from, to)
		if (from < 0) from = 0;
		if (to > bfbits) to = bfbits;
		std::uint64_t r = 0;
		for (int i = from; i < to; ++i) {
			if (v.test(static_cast<unsigned>(i))) r |= std::uint64_t(1) << (base + i - at);
		}
		return (k == nrLimbs - 1u) ? (r & topMask) : r;
	}

	/// Add a blocktriple's magnitude to the accumulator (same sign case)
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	void add_blocktriple(const blocktriple<fbits, op, bt>& v) {
		const int base = accu_base_offset(v);
		unsigned lo = 0, hi = 0;
		if (!window(v, base, lo, hi)) return;
		std::uint64_t carry = 0;
		bool past_top = false;
		// the carry out of bit qbits - 1: out of the top limb, or into its unused bits, which the
		// limb store masks off, so the top limb is tested before it is stored
		auto store = [&](unsigned k, std::uint64_t x) {
			if (k == nrLimbs - 1u && (x & ~topMask) != 0u) past_top = true;
			setlimb(k, x);
		};
		unsigned k = lo;
		for (; k <= hi; ++k) store(k, add_limb(limb(k), operand_limb(v, base, k), carry));
		for (; carry != 0u && k < nrLimbs; ++k) store(k, add_limb(limb(k), 0u, carry));
		if (carry != 0u || past_top) record_overflow();
	}

	/// Subtract a blocktriple's magnitude from the accumulator (|*this| >= |v| assumed)
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	void subtract_blocktriple(const blocktriple<fbits, op, bt>& v) {
		const int base = accu_base_offset(v);
		unsigned lo = 0, hi = 0;
		if (!window(v, base, lo, hi)) return;
		std::uint64_t borrow = 0;
		unsigned k = lo;
		for (; k <= hi; ++k) setlimb(k, sub_limb(limb(k), operand_limb(v, base, k), borrow));
		for (; borrow != 0u && k < nrLimbs; ++k) setlimb(k, sub_limb(limb(k), 0u, borrow));
	}

	/// The accumulator becomes |v| - |*this| (|v| > |*this| assumed): |*this| lies below v's top limb
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	void reverse_subtract_blocktriple(const blocktriple<fbits, op, bt>& v) {
		const int base = accu_base_offset(v);
		unsigned lo = 0, hi = 0;
		if (!window(v, base, lo, hi)) return;
		std::uint64_t borrow = 0;
		for (unsigned k = 0; k <= hi; ++k) {
			const std::uint64_t w = (k >= lo) ? operand_limb(v, base, k) : 0u;
			setlimb(k, sub_limb(w, limb(k), borrow));
		}
	}

	/// The accumulator becomes |*this| - |other| or, reversed, |other| - |*this|; the minuend is
	/// the larger
	// *this += rhs, or *this -= rhs when negate: rhs != this
	quire& accumulate(const quire& rhs, bool negate) {
		const bool rsign = rhs._sign != negate;
		const bool rpinf = negate ? rhs._is_ninf : rhs._is_pinf;   // -(+inf) is -inf
		const bool rninf = negate ? rhs._is_pinf : rhs._is_ninf;
		if (_is_nan) return *this;                 // NaN is sticky
		if (rhs._is_nan) { setnan(); return *this; }
		if (rpinf || rninf || _is_pinf || _is_ninf) {
			// at least one side is infinite: the sum is that infinity, or NaN for +inf + -inf
			const bool pinf = _is_pinf || rpinf;
			const bool ninf = _is_ninf || rninf;
			if (pinf && ninf) setnan(); else setinf(ninf);
			return *this;
		}
		// an overflowed side dominates the finite other; two opposite overflows cannot be ordered
		if (_is_overflow || rhs._is_overflow) {
			if (_is_overflow && rhs._is_overflow) { if (_sign != rsign) setnan(); return *this; }
			if (rhs._is_overflow) { _accu.clear(); _is_overflow = true; _sign = rsign; }
			return *this;
		}
		if (rhs.iszero()) return *this;
		if (_sign == rsign) {
			add_limbs(rhs._accu);                      // in place: blockbinary's += builds a sum on the stack
		}
		else {
			// compare magnitudes by treating accumulators as unsigned
			if (_accu == rhs._accu) {
				reset();
			}
			else {
				// determine which is larger: blockbinary's Unsigned < compares limb by limb (#2202)
				const bool rhs_larger = _accu < rhs._accu;
				// in place, limb by limb: blockbinary's -= forms a two's complement copy (#2336)
				if (rhs_larger) {
					subtract_limbs(rhs._accu, true);   // |rhs| - |this|
					_sign = rsign;
				}
				else {
					subtract_limbs(rhs._accu, false);  // |this| - |rhs|
				}
			}
		}
		return *this;
	}

	// q += q: NaN, an infinity, an overflow and zero stay as they are; a finite q shifts left by one,
	// and the bit shifted out of the top is the overflow
	quire& double_in_place() {
		if (isnar() || _is_overflow || _accu.none()) return *this;
		const bool carry = _accu.test(msb_index);
		_accu <<= 1;
		if (carry) record_overflow();
		return *this;
	}

	// |*this| += |other| in place, limb by limb; the carry out of bit qbits - 1 is the overflow (#2094)
	void add_limbs(const accumulator_type& other) {
		std::uint64_t carry = 0;
		bool past_top = false;
		for (unsigned k = 0; k < nrLimbs; ++k) {
			const std::uint64_t x = add_limb(limb(k), static_cast<std::uint64_t>(other.block(k)), carry);
			if (k == nrLimbs - 1u && (x & ~topMask) != 0u) past_top = true;
			setlimb(k, x);
		}
		if (carry != 0u || past_top) record_overflow();
	}

	void subtract_limbs(const accumulator_type& other, bool reversed) noexcept {
		std::uint64_t borrow = 0;
		for (unsigned k = 0; k < nrLimbs; ++k) {
			const std::uint64_t a = limb(k), b = static_cast<std::uint64_t>(other.block(k));
			setlimb(k, reversed ? sub_limb(b, a, borrow) : sub_limb(a, b, borrow));
		}
	}

	/// Compare magnitude of *this against a blocktriple
	/// Returns -1 if |*this| < |v|, 0 if equal, +1 if |*this| > |v|
	template<unsigned fbits, BlockTripleOperator op, typename bt>
	int compare_magnitude(const blocktriple<fbits, op, bt>& v) const {
		const int base = accu_base_offset(v);
		unsigned lo = 0, hi = 0;
		if (!window(v, base, lo, hi)) return _accu.none() ? 0 : 1;
		for (unsigned k = nrLimbs - 1u; k > hi; --k) if (limb(k) != 0u) return 1;
		for (unsigned k = hi + 1u; k-- > lo; ) {
			const std::uint64_t a = limb(k), w = operand_limb(v, base, k);
			if (a != w) return (a < w) ? -1 : 1;
		}
		for (unsigned k = lo; k-- > 0u; ) if (limb(k) != 0u) return 1;
		return 0;
	}

	// friends for stream operators and comparisons
	template<typename NT, unsigned c, typename LT>
	friend std::ostream& operator<<(std::ostream& ostr, const quire<NT, c, LT>& q);
	template<typename NT, unsigned c, typename LT>
	friend bool operator==(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend bool operator!=(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend bool operator<(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend bool operator>(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend bool operator<=(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend bool operator>=(const quire<NT, c, LT>& lhs, const quire<NT, c, LT>& rhs);
	template<typename NT, unsigned c, typename LT>
	friend quire<NT, c, LT> abs(const quire<NT, c, LT>& q);
};

// ////////////////////////////////////////////////////////////////=
// Free functions
// ////////////////////////////////////////////////////////////////=

template<typename NumberType, unsigned capacity, typename LimbType>
quire<NumberType, capacity, LimbType> abs(const quire<NumberType, capacity, LimbType>& q) {
	quire<NumberType, capacity, LimbType> result(q);
	result._sign = false;
	if (result._is_ninf) { result._is_ninf = false; result._is_pinf = true; }  // |-inf| is +inf
	return result;
}

// Binary addition of two quires
template<typename NumberType, unsigned capacity, typename LimbType>
quire<NumberType, capacity, LimbType> operator+(
	const quire<NumberType, capacity, LimbType>& lhs,
	const quire<NumberType, capacity, LimbType>& rhs) {
	quire<NumberType, capacity, LimbType> sum(lhs);
	sum += rhs;
	return sum;
}



// ////////////////////////////////////////////////////////////////=
// Comparison operators
// ////////////////////////////////////////////////////////////////=

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator==(const quire<NumberType, capacity, LimbType>& lhs,
                const quire<NumberType, capacity, LimbType>& rhs) {
	if (lhs._is_nan || rhs._is_nan) return false;         // NaN compares unordered (IEEE-style)
	if (lhs.isinf() || rhs.isinf()) return lhs.isinf() && rhs.isinf() && lhs._is_ninf == rhs._is_ninf;
	// an overflowed sum has no value to compare: only the same overflow equals it (#2094)
	if (lhs._is_overflow || rhs._is_overflow) return lhs._is_overflow && rhs._is_overflow && lhs._sign == rhs._sign;
	if (lhs.iszero() && rhs.iszero()) return true;  // +0 == -0
	return lhs._sign == rhs._sign && lhs._accu == rhs._accu;
}

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator!=(const quire<NumberType, capacity, LimbType>& lhs,
                const quire<NumberType, capacity, LimbType>& rhs) {
	return !(lhs == rhs);
}

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator<(const quire<NumberType, capacity, LimbType>& lhs,
               const quire<NumberType, capacity, LimbType>& rhs) {
	if (lhs._is_nan || rhs._is_nan) return false;          // NaN is unordered
	// an infinite quire compares as that infinity
	if (lhs._is_ninf) return !rhs._is_ninf;                // -inf is below everything but -inf
	if (rhs._is_pinf) return !lhs._is_pinf;                // +inf is above everything but +inf
	if (lhs._is_pinf || rhs._is_ninf) return false;
	// an overflowed sum orders past every finite one, inside the infinities (#2094)
	if (lhs.below_all()) return !rhs.below_all();
	if (rhs.above_all()) return !lhs.above_all();
	if (lhs.above_all() || rhs.below_all()) return false;
	if (lhs.iszero() && rhs.iszero()) return false;  // +0 == -0
	if (lhs._sign != rhs._sign) return lhs._sign;  // negative < positive
	// Both same sign: compare magnitudes with blockbinary's Unsigned <, limb by limb (#2202; the
	// sign-aware ordering this used to avoid applies only to Signed blocks).
	if (lhs._accu == rhs._accu) return false;
	const bool mag_less = lhs._accu < rhs._accu;
	// both negative: larger magnitude means smaller value
	return lhs._sign ? !mag_less : mag_less;
}

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator>(const quire<NumberType, capacity, LimbType>& lhs,
               const quire<NumberType, capacity, LimbType>& rhs) {
	return rhs < lhs;
}

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator<=(const quire<NumberType, capacity, LimbType>& lhs,
                const quire<NumberType, capacity, LimbType>& rhs) {
	if (lhs._is_nan || rhs._is_nan) return false;  // NaN is unordered (can't reuse !(rhs<lhs))
	return !(rhs < lhs);
}

template<typename NumberType, unsigned capacity, typename LimbType>
bool operator>=(const quire<NumberType, capacity, LimbType>& lhs,
                const quire<NumberType, capacity, LimbType>& rhs) {
	if (lhs._is_nan || rhs._is_nan) return false;  // NaN is unordered (can't reuse !(lhs<rhs))
	return !(lhs < rhs);
}

// is_quire_of<Q, Scalar>: Q is a quire of Scalar, of any capacity and limb type. A fused dot
// product into a quire of another configuration would scatter products at the wrong radix point
// or drop their low bits (#2360).
template<typename Q, typename Scalar>
inline constexpr bool is_quire_of = false;
template<typename NumberType, unsigned capacity, typename LimbType>
inline constexpr bool is_quire_of<quire<NumberType, capacity, LimbType>, NumberType> = true;

}} // namespace sw::universal
