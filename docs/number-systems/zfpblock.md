# ZFP Block: Compressed Floating-Point for Scientific Data

## Why

Scientific simulations produce enormous datasets: a 3D fluid dynamics simulation on a 1024^3 grid stores 4 billion floating-point values per time step. At double precision, one snapshot is 32 GB. A 1000-step run generates 32 TB. Storing, transmitting, and analyzing this data is the bottleneck in modern computational science.

ZFP (developed at Lawrence Livermore National Laboratory) is a block-based floating-point compression codec designed specifically for scientific data. Unlike general-purpose compressors (gzip, lz4), ZFP exploits the structure of floating-point arrays: spatial coherence, smooth variation between neighboring values, and the specific bit layout of IEEE-754. The result is 2-10x compression with controllable accuracy, including a lossless mode.

The Universal `zfpblock` type brings ZFP's compression pipeline into the type system, enabling compressed storage that integrates seamlessly with numerical computation.

## What

`zfpblock<Real, Dim>` is a compressed floating-point block:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `Real` | typename | `float` | Base floating-point type (float or double) |
| `Dim` | `unsigned` | 1 | Dimensionality (1D, 2D, or 3D) |

### Block Sizes

| Dimension | Block Shape | Values per Block |
|-----------|------------|-----------------|
| 1D | 4 | 4 |
| 2D | 4 × 4 | 16 |
| 3D | 4 × 4 × 4 | 64 |

### Standard Type Aliases

```cpp
using zfp1f = zfpblock<float, 1>;    // 1D float blocks
using zfp1d = zfpblock<double, 1>;   // 1D double blocks
using zfp2f = zfpblock<float, 2>;    // 2D float blocks
using zfp2d = zfpblock<double, 2>;   // 2D double blocks
using zfp3f = zfpblock<float, 3>;    // 3D float blocks
using zfp3d = zfpblock<double, 3>;   // 3D double blocks
```

### Compression Modes

| Mode | Control | Description |
|------|---------|-------------|
| `fixed_rate` | Bits per value | Constant bitstream size; predictable memory. A rate below the header + 4 bits (13 bits per block for float, 16 for double), a negative rate and a NaN are clamped up to it; a rate past the raw block size is capped there. At very low rates a block can still decode to zero, as in the ZFP reference |
| `fixed_precision` | Max bit planes | The top bit planes of each block's coefficients. The parameter is clamped to [0, precision_bits]: a negative value and a NaN give 0, which codes the header only and decodes to zero, and a value past precision_bits codes every plane (#2359) |
| `fixed_accuracy` | Error tolerance | Absolute error bound per value: each block codes `emax - floor(log2(tol)) + 2 (Dim + 1)` planes, ZFP's rule |
| `reversible` | Lossless | Exact round-trip, bit for bit, through ZFP's reversible pipeline: every block, inf and NaN payloads included (#2363) |

Reversible mode follows LLNL ZFP's reversible algorithm (#2363). Each step is a bijection on the
integers, so every block round-trips bit for bit:

1. **To integers:** the block-float step is used when it reproduces every bit pattern, as for
   low-precision or narrow-range data. Otherwise the float bit patterns are taken as integers, with a
   negative pattern's magnitude bits flipped so that they order like the values.
2. **Lifting:** a Lorenzo (finite-difference) transform in wrapping integer arithmetic, instead of
   the lossy lifting, which shifts bits out.
3. **Planes:** the negabinary coefficients are coded from the top plane down to the lowest set bit,
   and the plane count is stored in 5 bits (float) or 6 (double).
4. **Raw fallback:** a block whose coded form is not smaller than its bit patterns is stored raw.

The block format is Universal's own, with a 2-bit block code (zero, block-float, bit patterns, raw),
so LLNL zfp cannot read it. The user decided this on #2363: the lossy stream is not ZFP's either.

Smooth fields compress losslessly. For a 16^3 sample, as the ratio of uncompressed to compressed bits:

| field | float | double |
|---|---|---|
| `sin(0.1x) cos(0.1y) cos(0.1z)` | 1.73 | 1.43 |
| `1 + 0.1 sin cos cos` | 2.45 | 1.69 |
| `300 + 5 sin(0.05x + 0.03y) + 0.01z` | 2.77 | 5.09 |
| `exp(-0.01 r^2)` | 1.70 | 1.35 |

Before #2363, every one of these blocks was stored raw. Data that is not smooth across the block
still does not compress:
- Uniform random floats come out within a few bits of their raw size.
- `sin(0.1 i + t)` over a 3D block's linear index is a 1D signal folded into 3D. It steps 1.6 rad
  along z and changes sign inside nearly every block, and stays at the raw size.

Low-precision data codes small: `{0.1f, 0.2f, 0.3f, 0.4f}` takes 102 bits, against 128 uncompressed.

### Special values

ZFP's lossy transform cannot represent inf or NaN. In the lossy modes a block containing either is stored raw, as its IEEE bit patterns, and round-trips exactly, and it is encoded once (#2113). In reversible mode such a block goes through the reversible pipeline like any other, since its bit patterns are integers: a smooth block with one NaN still compresses, and the NaN's payload comes back (#2363). When a fixed rate is too small to hold the raw block, the block decodes as all NaN. A block of subnormal magnitudes uses the smallest block exponent, as in the ZFP reference.

### Key Properties

- **Block-based**: compresses 4^Dim values at a time
- **Progressive**: can decompress partial bit planes for preview
- **Lossy + lossless**: configurable accuracy/size trade-off
- **Spatial decorrelation**: lifting transform exploits local smoothness
- **Negabinary encoding**: efficient sign handling without separate bit
- **Random access**: decompress any block independently

## How It Works

The ZFP codec applies a multi-stage pipeline to each block:

### Compression Pipeline

1. **Block-float exponent**: extract shared exponent for the block (like block-float quantization)
2. **Lifting transform**: decorrelate values using a forward wavelet-like transform that predicts each value from its neighbors
3. **Reorder by sequency**: permute coefficients to group by frequency (low-frequency first)
4. **Negabinary encoding**: convert to sign-preserving two's complement where the sign is embedded in the least significant bits
5. **Bit-plane encoding**: emit bits from most significant plane to least, achieving progressive precision

### Decompression Pipeline

The pipeline runs in reverse: decode bit planes → negabinary decode → inverse reorder → inverse lifting transform → restore exponent.

### Compression Ratio

Depends on data smoothness and mode:
- **Smooth data** (temperature fields, pressure): 4-10x lossy, 1.5-2x lossless
- **Noisy data** (turbulence, particle positions): 2-4x lossy, 1.1-1.5x lossless
- **fixed_rate mode**: exact control over bits per value (e.g., 8 bits/value = 4x for float)

## How to Use It

### Include

```cpp
#include <universal/number/zfpblock/zfpblock.hpp>
using namespace sw::universal;
```

### Basic Block Compression

```cpp
// Compress a 4×4 block of float data
zfpblock<float, 2> block;

float data[4][4] = {
    { 1.0f, 1.1f, 1.2f, 1.3f },
    { 1.1f, 1.2f, 1.3f, 1.4f },
    { 1.2f, 1.3f, 1.4f, 1.5f },
    { 1.3f, 1.4f, 1.5f, 1.6f }
};

block.encode(&data[0][0], fixed_rate, 8);  // 8 bits per value = 4x compression

float reconstructed[4][4];
block.decode(&reconstructed[0][0]);

// Measure reconstruction error
for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
        std::cout << "error[" << i << "][" << j << "] = "
                  << std::abs(data[i][j] - reconstructed[i][j]) << std::endl;
```

### Compressed Array Container

```cpp
// zfparray provides a compressed array interface: extents nx, ny, then the rate in bits per value
zfparray<float, 2> compressed_field(1024, 1024, 8.0);

// Write values (transparently compressed in blocks)
for (size_t j = 0; j < 1024; ++j)
    for (size_t i = 0; i < 1024; ++i)
        compressed_field.set(i, j, std::sin(i * 0.01) * std::cos(j * 0.01));

// Read values (transparently decompressed)
float val = compressed_field(512, 512);

// Storage: 1 MB, a quarter of the 4 MB the floats take
```

`zfparray<Real, 1>`, `<Real, 2>` and `<Real, 3>` take extents `(n, rate)`, `(nx, ny, rate)` and
`(nx, ny, nz, rate)`, each with an optional source array, and index elements as `(i)`, `(i, j)` and
`(i, j, k)`, with `i` along x. They store the field as ZFP does (#2359):

- **Tiles:** the field is tiled by 4^Dim blocks, so a 2D block is a 4x4 tile and a 3D block a
  4x4x4 one. A block decodes bit for bit as the same tile compressed through `zfpblock` at the same
  rate.
- **Flat index:** `compress()`, `decompress()` and the one-argument accessor use the flat index
  `i + nx (j + ny k)`, so x varies fastest.
- **Edges:** a tile that crosses the far edge of an extent is padded as LLNL ZFP's `pad_block` pads
  it, from the tile's own values along x, then y, then z. A zero pad cost a step that the transform
  spent its bits on: `{100, 101, 102}` at rate 8 decoded as `102 106 94`, and now decodes as `100 102 102`.

`set()` writes an element, through a one-block write-back cache. Each access to another block
encodes the cached block if it changed, and decodes the new one.

### Simulation Data Checkpointing

```cpp
// Save simulation state with ZFP compression
template<typename Real, unsigned Dim>
void checkpoint(const std::string& filename,
                const Real* data, size_t n,
                int bits_per_value) {
    // Compress blocks and write to file
    zfpblock<Real, Dim> block;
    // ... iterate over blocks, compress, write ...
}

// 3D fluid dynamics: 64 values per block, 8 bits/value = 4x compression
// 32 TB simulation → 8 TB compressed checkpoints
```

## Problems It Solves

| Problem | How zfpblock Solves It |
|---------|-----------------------|
| Scientific simulation data is too large to store | 2-10x compression with controllable accuracy |
| General compressors don't understand floating-point | ZFP exploits IEEE-754 structure and spatial coherence |
| Need random access to compressed data | Each block is independently decompressible |
| Need both lossless and lossy modes | Reversible mode for exact round-trip, lossy modes for higher compression |
| Memory bandwidth limits simulation performance | Compressed in-memory storage reduces bandwidth needs |
| Checkpoint I/O dominates simulation runtime | 4-10x smaller checkpoints = proportionally faster I/O |
| Progressive visualization of large datasets | Bit-plane encoding enables multi-resolution preview |
