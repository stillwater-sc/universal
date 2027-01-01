# Microfloat: Ultra-Low-Precision Element Types for AI Quantization

## Why

Modern AI inference processes billions of multiply-accumulate operations per second. At 32 bits per weight, a large language model consumes hundreds of gigabytes -- far more than fits in accelerator memory. Quantizing weights to 4 or 8 bits compresses models by 4-8x, enabling deployment on edge devices and reducing memory bandwidth bottlenecks on GPUs.

But not all 4-bit and 8-bit formats are the same. The OCP (Open Compute Project) Microscaling specification defines a family of micro-precision floating-point element types -- e2m1, e2m3, e3m2, e4m3, and e5m2 -- each tuned for different precision/range trade-offs. The Universal `microfloat` type implements all of these as a single parameterized template, letting you explore, validate, and benchmark any micro-precision format in software.

## What

`microfloat<nbits, es, hasInf, hasNaN, isSaturating>` is an ultra-low-precision floating-point:

| Parameter | Type | Description |
|-----------|------|-------------|
| `nbits` | `unsigned` | Total bits (4-8) |
| `es` | `unsigned` | Exponent bits (>= 1) |
| `hasInf` | `bool` | Enable infinity encoding |
| `hasNaN` | `bool` | Enable NaN encoding |
| `isSaturating` | `bool` | Overflow saturates instead of wrapping |

### OCP MX Standard Element Types

| Alias | Config | Range | Precision | Use Case |
|-------|--------|-------|-----------|----------|
| `e2m1` | `microfloat<4,2,false,false,true>` | [0.5, 6.0] | 1 fraction bit | Minimal storage, maximum compression |
| `e2m3` | `microfloat<6,2,false,false,true>` | [0.0625, 7.5] | 3 fraction bits | More fraction bits |
| `e3m2` | `microfloat<6,3,false,false,true>` | [0.03125, 28] | 2 fraction bits | More exponent range |
| `e4m3` (= `e4m3fn`) | `microfloat<8,4,false,true,false>` | [~0.002, 448] | 3 fraction bits | Balanced; the OCP OFP8 FP8 format |
| `e4m3_saturating` | `microfloat<8,4,false,true,true>` | [~0.002, 448] | 3 fraction bits | Same encoding, clamps on overflow; used by MX and NVFP4 blocks |
| `e5m2` | `microfloat<8,5,true,true,false>` | [~0.0000153 (2^-16), 57344] | 2 fraction bits | Wide range; IEEE-like, has infinity |
| `e5m2_saturating` | `microfloat<8,5,true,true,true>` | [~0.0000153 (2^-16), 57344] | 2 fraction bits | Same encoding, clamps on overflow (an inf input stays inf); used by `mxfp8e5m2` |

### The two e4m3 conversion policies

`e4m3` and `e4m3_saturating` are the same encoding -- no infinity, NaN at
`S.1111.111`, maxpos 448 at `0x7E` -- and all 256 patterns decode identically.
They differ only in what a conversion from a wider type does with a value past
maxpos:

| source | `e4m3` (OCP) | `e4m3_saturating` |
|--------|--------------|-------------------|
| 464.0 (the round-to-even tie) | `0x7E` (448) | `0x7E` (448) |
| 500.0 | `0x7F` (NaN) | `0x7E` (448) |
| `-inf` | `0xFF` (-NaN) | `0xFE` (-448) |
| `-NaN` | `0xFF` | `0xFF` |

`e4m3` follows the [OCP 8-bit Floating Point
Specification](https://www.opencompute.org/documents/ocp-8-bit-floating-point-specification-ofp8-revision-1-0-2023-12-01-pdf-1),
which is what `ml_dtypes.float8_e4m3fn`, JAX and PyTorch implement: the format
has no infinity, so overflow has to signal as NaN, and the sign is preserved.

`e4m3_saturating` is what block quantization needs. MX and NVFP4 both scale the
block maximum into a range whose top sits above 448, so the largest element of a
block routinely lands past maxpos; clipping it is right, and poisoning the block
with a NaN is not. `mxfp8` and the NVFP4 block scale use this policy.

### Key Properties

- **4 to 8 bits per element**: extreme compression for model weights and activations
- **Configurable special values**: infinity, NaN, saturation are independently controllable
- **Designed for block quantization**: typically paired with a shared scale factor (e8m0 or e4m3)
- **Trivially copyable**: fixed-size, suitable for hardware memory layouts
- **Dense encoding**: no wasted bit patterns (unlike IEEE-754 which reserves many for NaN)

## How It Works

A microfloat follows the standard sign-exponent-fraction layout:

```
[sign : 1] [exponent : es] [fraction : nbits - 1 - es]
```

The key differences from standard IEEE-754 are:
1. **Overflow policy**: a value that rounds past maxpos becomes maxpos when `isSaturating=true`, infinity when the format has one, and NaN when it has a NaN but no infinity (the OCP rule). A format with none of the three has only maxpos to offer.
2. **No infinity/NaN**: when `hasInf=false` and `hasNaN=false`, all bit patterns encode valid numbers
3. **Where the special values live** (#2358): with both `hasInf` and `hasNaN` the format is IEEE-like, and the all-ones exponent holds inf (zero fraction) and NaN (nonzero fraction). With only one of them it follows the OCP E4M3 "fn" layout: that one special value is the all-ones magnitude (`S.1111.111` in e4m3), every other pattern is a number, and maxpos sits just below it. A format with both needs at least one fraction bit.
4. **Comparisons and mixed arithmetic with a float, a double or an integer are exact** (#2358, the rule posit took in #2323): `e4m3(448) < 1000.0f` is true and `e4m3(1) == 1.01f` is false, because the operand is compared as it is, not rounded into the format first. `e4m3(-448) + 500.0f` is 52: the operation is computed exactly and rounds once. A double or an integer goes through the same rule (#2371): before, only float had overloads, so a double was rounded to float first, and `e4m3fn(1) == 1.0000000001` was true and `e4m3fn(1) + (0.0625 + 2^-40)` was 1 instead of 1.125. The operation is computed exactly, rounded to odd into a double, and rounded once into the format, so no second rounding can move it.
5. **Ties to even without fraction bits** (#2371): a format with `fbits == 0` (`microfloat<4,3>`, e7m0) rounds a tie to the even exponent field. Every tie went down before: `microfloat<4,3,false,true,false>(0.375f)` was 0.25, and is now 0.5.
6. **Block scaling**: microfloats are typically not used alone -- they are elements in an `mxblock` or `nvblock`, where a shared scale factor extends their dynamic range

For example, with e2m1 (4-bit):
- Bit pattern `0 00 0` = 0.0
- Bit pattern `0 00 1` = 0.5
- Bit pattern `0 01 0` = 1.0
- Bit pattern `0 01 1` = 1.5
- Bit pattern `0 10 0` = 2.0
- Bit pattern `0 11 1` = 6.0 (maxpos, saturates here)

## Design decisions

### Integer casts (#2104)

A microfloat cast to a native integer follows [the library's integer-cast rule](posit.md#integer-casts):

| e5m2 / e4m3 value | `int` | `short` | `signed char` | `unsigned` |
|---|---|---|---|---|
| `-2.75` | -2 | -2 | -2 | 0 |
| `57344` (e5m2 maxpos) | 57344 | 32767 | 127 | 57344 |
| `-inf` (e5m2) | -2147483647 | -32767 | -127 | 0 |
| NaN | -2147483648 | -32768 | -128 | 4294967295 |

The casts used to be `static_cast<Integer>(float(x))`. That matched a native `float`, where the C++ standard also leaves the result undefined, but it had three costs:
- **Ordinary values were affected.** The 8-bit formats are so narrow that the undefined cases are everyday values, not edge cases: `short(e5m2(57344))`, `(signed char)e4m3(448)` and `unsigned(e4m3(-1))` are all out of range.
- **The results depended on the platform.** On x86 the conversion gives `INT_MIN` for NaN, inf and anything out of range. On ARM it saturates and gives 0 for NaN.
- **The library disagreed with itself.** posit, bposit, takum and cfloat already defined these casts.

The new casts are still `constexpr noexcept`. They cost one NaN test and one range test, applied to the microfloat's float, which holds every microfloat value exactly.

## How to Use It

### Include

```cpp
#include <universal/number/microfloat/microfloat.hpp>
using namespace sw::universal;
```

### Exploring Element Type Properties

```cpp
// Inspect the e4m3 format used by NVIDIA FP8
e4m3 val(1.0f);
std::cout << "e4m3 properties:\n";
std::cout << "  maxpos: " << e4m3::maxpos() << std::endl;
std::cout << "  minpos: " << e4m3::minpos() << std::endl;
std::cout << "  encoding: " << to_binary(val) << std::endl;

// Enumerate all representable values in e2m1 (only 16 values!)
e2m1 a;
for (unsigned i = 0; i < 16; ++i) {
    a.setbits(i);
    std::cout << "bits=" << to_binary(a) << " value=" << a << std::endl;
}
```

### Quantization Simulation

```cpp
// Simulate quantizing float32 weights to e4m3
std::vector<float> fp32_weights = { 0.5f, -1.25f, 3.14f, 0.001f, 200.0f };

for (float w : fp32_weights) {
    e4m3 quantized(w);
    float dequantized = float(quantized);
    float error = std::abs(w - dequantized);
    std::cout << "fp32=" << w << " -> e4m3=" << quantized
              << " -> fp32=" << dequantized
              << " error=" << error << std::endl;
}
```

### Use with Block Formats

```cpp
// Microfloats are element types for block-scaled formats
#include <universal/number/mxfloat/mxfloat.hpp>

// MX block: 32 e4m3 elements sharing one e8m0 scale
mxblock<e4m3_saturating, 32> block;   // == mxfp8

// NVIDIA block: 16 e2m1 elements sharing one e4m3 scale
#include <universal/number/nvblock/nvblock.hpp>
nvblock<e2m1, 16, e4m3_saturating> nv_block;   // == nvfp4
```

## Problems It Solves

| Problem | How microfloat Solves It |
|---------|-----------------------|
| Large models don't fit in accelerator memory | 4-8 bit elements = 4-8x compression vs float32 |
| Memory bandwidth limits inference throughput | Smaller elements = more operations per byte transferred |
| Need to validate quantization error before hardware deployment | Software emulation of exact hardware behavior |
| Different accelerators use different FP8 conventions | Configurable hasInf/hasNaN/isSaturating matches any spec |
| OCP MX compliance testing | Direct implementation of OCP element type definitions |
| Comparing precision trade-offs across micro-formats | Single template, swap parameters to compare e4m3 vs e5m2 |
