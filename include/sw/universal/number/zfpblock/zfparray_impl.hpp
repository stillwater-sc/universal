#pragma once
// zfparray_impl.hpp: implementation of zfparray compressed array container
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// zfparray wraps the single-block ZFP codec into a multi-block compressed
// array with random access. All blocks use fixed-rate mode so block N
// starts at a computable byte offset. A single-block write-back cache
// provides efficient sequential access patterns.
//
// A zfparray<Real, Dim> has extents nx[, ny[, nz]] and is stored as ZFP stores it (#2359): the field
// is tiled by 4^Dim blocks, block (bi, bj, bk) of a grid ceil(nx/4) x ceil(ny/4) x ceil(nz/4), and
// element (i, j, k) sits at offset (i%4) + 4 (j%4) + 16 (k%4) of block (i/4, j/4, k/4). A flat index,
// for compress(), decompress() and the one-argument accessors, is i + nx (j + ny k): x varies fastest.
// A block that crosses an edge is padded as LLNL ZFP's pad_block pads it, along x, then y, then z,
// so the transform sees a smooth block instead of a step to zero.
//
// All public entry points are usable in constant-evaluated contexts in C++20
// after PR #816, building on the codec promotion from PR #815.  The supported
// pattern is a constexpr lambda that constructs a zfparray, exercises the
// API, and returns -- the vector storage is freed at lambda exit, satisfying
// C++20's rule that constexpr allocations not persist beyond the constant
// expression.  Static-storage `constexpr zfparray` instances are not
// supported (because their vector would persist).

#include <cstdint>
#include <cstddef>
#include <cstring>
#include <vector>
#include <stdexcept>
#include <universal/utility/exceptions.hpp>   // throw_or_abort
#include <algorithm>
#include <type_traits>

#include <universal/number/zfpblock/zfparray_fwd.hpp>
#include <universal/number/zfpblock/zfp_codec_traits.hpp>
#include <universal/number/zfpblock/zfp_codec.hpp>

namespace sw { namespace universal {

template<typename Real, unsigned Dim>
class zfparray {
	static_assert(std::is_same_v<Real, float> || std::is_same_v<Real, double>,
		"zfparray requires float or double");
	static_assert(Dim >= 1 && Dim <= 3, "zfparray requires Dim in {1, 2, 3}");

public:
	static constexpr size_t BLOCK_SIZE = zfp_block_size<Dim>::value;
	static constexpr size_t MAX_BYTES  = zfp_max_bytes<Real, Dim>::value;

	// default constructor -- empty array.  In-class member initializers
	// give us a clean constexpr default state with no memset.
	constexpr zfparray() = default;

	// 1D: n elements at the given rate (bits per value), zero or compressed from src
	constexpr zfparray(size_t n, double rate) requires (Dim == 1)
		: _nx(n), _rate(rate) { allocate(); }
	constexpr zfparray(size_t n, double rate, const Real* src) requires (Dim == 1)
		: _nx(n), _rate(rate) { allocate(); compress(src); }

	// 2D: an nx x ny field (#2359)
	constexpr zfparray(size_t nx, size_t ny, double rate) requires (Dim == 2)
		: _nx(nx), _ny(ny), _rate(rate) { allocate(); }
	constexpr zfparray(size_t nx, size_t ny, double rate, const Real* src) requires (Dim == 2)
		: _nx(nx), _ny(ny), _rate(rate) { allocate(); compress(src); }

	// 3D: an nx x ny x nz field (#2359)
	constexpr zfparray(size_t nx, size_t ny, size_t nz, double rate) requires (Dim == 3)
		: _nx(nx), _ny(ny), _nz(nz), _rate(rate) { allocate(); }
	constexpr zfparray(size_t nx, size_t ny, size_t nz, double rate, const Real* src) requires (Dim == 3)
		: _nx(nx), _ny(ny), _nz(nz), _rate(rate) { allocate(); compress(src); }

	// copy constructor -- flush source cache first so its compressed
	// store is up-to-date, then copy.
	constexpr zfparray(const zfparray& other)
		: _nx(other._nx), _ny(other._ny), _nz(other._nz), _rate(other._rate) {
		if (other._dirty) other.flush();
		_store = other._store;
		// _cache, _cached_block, _dirty are intentionally fresh
		// (left at their in-class defaults) so the copy starts cold.
	}

	// move constructor
	constexpr zfparray(zfparray&& other) noexcept
		: _store(std::move(other._store)), _nx(other._nx), _ny(other._ny), _nz(other._nz), _rate(other._rate),
		  _cached_block(other._cached_block), _dirty(other._dirty) {
		for (size_t i = 0; i < BLOCK_SIZE; ++i) _cache[i] = other._cache[i];
		other.release();
	}

	// copy assignment
	constexpr zfparray& operator=(const zfparray& other) {
		if (this != &other) {
			// our cache and store are replaced: no flush of ours (#2097)
			if (other._dirty) other.flush();
			_store = other._store;
			_nx = other._nx;
			_ny = other._ny;
			_nz = other._nz;
			_rate = other._rate;
			_cached_block = SIZE_MAX;
			_dirty = false;
			for (size_t i = 0; i < BLOCK_SIZE; ++i) _cache[i] = Real(0);
		}
		return *this;
	}

	// move assignment
	constexpr zfparray& operator=(zfparray&& other) noexcept {
		if (this != &other) {
			_store = std::move(other._store);   // ours is replaced: no flush (#2097)
			_nx = other._nx;
			_ny = other._ny;
			_nz = other._nz;
			_rate = other._rate;
			_cached_block = other._cached_block;
			_dirty = other._dirty;
			for (size_t i = 0; i < BLOCK_SIZE; ++i) _cache[i] = other._cache[i];
			other.release();
		}
		return *this;
	}

	// the cache is discarded with the store: flushing it first compressed a block only to free it (#2097)
	constexpr ~zfparray() = default;

	// read the element at flat index i = x + nx (y + ny z) (logically const, may load cache)
	constexpr Real operator()(size_t i) const {
		check_index(i);
		return read(i % _nx, (i / _nx) % _ny, i / (_nx * _ny));
	}
	// read element (i, j) or (i, j, k)
	constexpr Real operator()(size_t i, size_t j) const requires (Dim == 2) {
		check_index(i, j, 0);
		return read(i, j, 0);
	}
	constexpr Real operator()(size_t i, size_t j, size_t k) const requires (Dim == 3) {
		check_index(i, j, k);
		return read(i, j, k);
	}

	// write the element at flat index i
	constexpr void set(size_t i, Real val) {
		check_index(i);
		write(i % _nx, (i / _nx) % _ny, i / (_nx * _ny), val);
	}
	// write element (i, j) or (i, j, k)
	constexpr void set(size_t i, size_t j, Real val) requires (Dim == 2) {
		check_index(i, j, 0);
		write(i, j, 0, val);
	}
	constexpr void set(size_t i, size_t j, size_t k, Real val) requires (Dim == 3) {
		check_index(i, j, k);
		write(i, j, k, val);
	}

	// compress the entire array from raw data, nx * ny * nz values with x fastest
	constexpr void compress(const Real* src) {
		_cached_block = SIZE_MAX;
		_dirty = false;

		const size_t nblk = num_blocks();
		for (size_t b = 0; b < nblk; ++b) {
			Real block_data[BLOCK_SIZE]{};
			size_t bx = 0, by = 0, bz = 0;
			block_coordinates(b, bx, by, bz);
			gather(src, bx, by, bz, block_data);
			encode_into_store(b, block_data);
		}
	}

	// decompress the entire array to raw data, nx * ny * nz values with x fastest
	constexpr void decompress(Real* dst) const {
		if (_dirty) flush();  // ensure _store is up-to-date

		const size_t nblk = num_blocks();
		for (size_t b = 0; b < nblk; ++b) {
			Real block_data[BLOCK_SIZE]{};
			decode_from_store(b, block_data);
			size_t bx = 0, by = 0, bz = 0;
			block_coordinates(b, bx, by, bz);
			scatter(block_data, bx, by, bz, dst);
		}
	}

	// number of elements
	constexpr size_t size() const { return _nx * _ny * _nz; }
	// extents: 1 past the array's dimensionality
	constexpr size_t size_x() const { return _nx; }
	constexpr size_t size_y() const { return _ny; }
	constexpr size_t size_z() const { return _nz; }

	// number of compressed blocks
	constexpr size_t num_blocks() const {
		return blocks_x() * blocks_y() * blocks_z();
	}

	// bits per value
	constexpr double rate() const { return _rate; }

	// compressed bytes per block
	constexpr size_t bytes_per_block() const {
		size_t bits = zfp_fixed_rate_bits<Real, Dim>(_rate);
		return (bits + 7) / 8;
	}

	// total compressed storage in bytes
	constexpr size_t compressed_bytes() const { return _store.size(); }

	// compression ratio: uncompressed / compressed
	constexpr double compression_ratio() const {
		if (_store.empty()) return 0.0;
		return static_cast<double>(size() * sizeof(Real)) / static_cast<double>(_store.size());
	}

	// write-back dirty cache without evicting.  const-callable because
	// it only mutates mutable members (_store, _dirty, the cache).
	constexpr void flush() const {
		if (_dirty && _cached_block != SIZE_MAX) {
			write_back_cache();
			_dirty = false;
		}
	}

	// invalidate cache (flushes first if dirty)
	constexpr void clear_cache() const {
		if (_dirty) flush();
		_cached_block = SIZE_MAX;
		_dirty = false;
	}

	// resize, preserving rate (data is lost)
	constexpr void resize(size_t n) requires (Dim == 1) { reshape(n, 1, 1); }
	constexpr void resize(size_t nx, size_t ny) requires (Dim == 2) { reshape(nx, ny, 1); }
	constexpr void resize(size_t nx, size_t ny, size_t nz) requires (Dim == 3) { reshape(nx, ny, nz); }

	// change rate, recompress (requires full decompression/recompression)
	constexpr void set_rate(double rate) {
		if (size() == 0) {
			_rate = rate;
			return;
		}
		// decompress all data at old rate
		std::vector<Real> raw(size());
		decompress(raw.data());

		// update rate and storage
		_rate = rate;
		_store.assign(num_blocks() * bytes_per_block(), 0);
		_cached_block = SIZE_MAX;
		_dirty = false;

		// recompress at new rate
		compress(raw.data());
	}

	// raw compressed data pointer
	constexpr const uint8_t* data() const { return _store.data(); }

	// raw compressed data size
	constexpr size_t data_size() const { return _store.size(); }

private:
	// an index past the array: set(100, x) on an 8-element array wrote past the store (#2097)
	constexpr void check_index(size_t i) const {
		if (i >= size()) throw_or_abort(std::out_of_range("zfparray index out of range"));
	}
	constexpr void check_index(size_t i, size_t j, size_t k) const {
		if (i >= _nx || j >= _ny || k >= _nz) throw_or_abort(std::out_of_range("zfparray index out of range"));
	}

	// _store is mutable because the const lazy-cache-load methods
	// (operator(), decompress, flush, load_block, write_back_cache)
	// need to update the compressed buffer when evicting a dirty cache
	// line.  Conceptually the visible array contents are unchanged --
	// the dirty cache is an internal implementation detail -- so const
	// methods are entitled to flush.
	mutable std::vector<uint8_t> _store{};      // compressed blocks
	size_t                       _nx    = 0;    // extents; 1 past Dim
	size_t                       _ny    = (Dim >= 2 ? 0 : 1);
	size_t                       _nz    = (Dim >= 3 ? 0 : 1);
	double                       _rate  = 0.0;  // bits per value

	mutable Real         _cache[BLOCK_SIZE] = {};      // decompressed block
	mutable size_t       _cached_block      = SIZE_MAX;// cached block index
	mutable bool         _dirty             = false;   // cache modified flag

	constexpr void allocate() { _store.assign(storage_bytes(_nx, _ny, _nz, _rate), 0); }

	// a * b, or a length_error when the product does not fit a size_t
	static constexpr size_t checked_product(size_t a, size_t b) {
		if (a != 0 && b > SIZE_MAX / a) throw_or_abort(std::length_error("zfparray extents too large"));
		return a * b;
	}
	// the store's size for these extents; the element, block and byte counts each checked for
	// overflow: 2^32 x 2^32 floats wrapped to an empty store that the accessors then read (#2359)
	static constexpr size_t storage_bytes(size_t nx, size_t ny, size_t nz, double rate) {
		(void)checked_product(checked_product(nx, ny), nz);
		const size_t blocks = checked_product(checked_product(blocks_of(nx), Dim >= 2 ? blocks_of(ny) : 1), Dim >= 3 ? blocks_of(nz) : 1);
		return checked_product(blocks, (zfp_fixed_rate_bits<Real, Dim>(rate) + 7) / 8);
	}

	// a moved-from array is empty, with its extents' shape
	constexpr void release() noexcept {
		_nx = 0;
		_ny = (Dim >= 2 ? 0 : 1);
		_nz = (Dim >= 3 ? 0 : 1);
		_cached_block = SIZE_MAX;
		_dirty = false;
	}

	constexpr void reshape(size_t nx, size_t ny, size_t nz) {
		(void)storage_bytes(nx, ny, nz, _rate);   // validate before the extents change
		_nx = nx;
		_ny = ny;
		_nz = nz;
		allocate();
		_cached_block = SIZE_MAX;
		_dirty = false;
		for (size_t i = 0; i < BLOCK_SIZE; ++i) _cache[i] = Real(0);
	}

	static constexpr size_t blocks_of(size_t n) { return n / 4 + (n % 4 != 0 ? 1 : 0); }   // no overflow near SIZE_MAX
	constexpr size_t blocks_x() const { return blocks_of(_nx); }
	constexpr size_t blocks_y() const { return Dim >= 2 ? blocks_of(_ny) : 1; }
	constexpr size_t blocks_z() const { return Dim >= 3 ? blocks_of(_nz) : 1; }

	constexpr void block_coordinates(size_t b, size_t& bx, size_t& by, size_t& bz) const {
		bx = b % blocks_x();
		by = (b / blocks_x()) % blocks_y();
		bz = b / (blocks_x() * blocks_y());
	}
	constexpr size_t block_of(size_t i, size_t j, size_t k) const {
		return i / 4 + blocks_x() * (j / 4 + blocks_y() * (k / 4));
	}
	static constexpr size_t offset_of(size_t i, size_t j, size_t k) {
		return (i % 4) + 4 * (j % 4) + 16 * (k % 4);
	}
	// the valid extent of a block along one axis: 4, or less at the far edge
	static constexpr size_t valid(size_t n, size_t blk) { return std::min<size_t>(4, n - 4 * blk); }
	constexpr size_t valid_x(size_t bx) const { return valid(_nx, bx); }
	constexpr size_t valid_y(size_t by) const { return Dim >= 2 ? valid(_ny, by) : 1; }
	constexpr size_t valid_z(size_t bz) const { return Dim >= 3 ? valid(_nz, bz) : 1; }

	// LLNL ZFP's pad_block: n valid values of a row of 4 at stride s; the rest copy them so that
	// the row stays smooth. A zero pad made {100, 101, 102} at rate 8 decode as 102 106 94 (#2359).
	static constexpr void pad_row(Real* p, size_t n, size_t s) {
		switch (n) {
		case 0: p[0 * s] = Real(0); [[fallthrough]];
		case 1: p[1 * s] = p[0 * s]; [[fallthrough]];
		case 2: p[2 * s] = p[1 * s]; [[fallthrough]];
		case 3: p[3 * s] = p[0 * s]; [[fallthrough]];
		default: break;
		}
	}
	// pad a block whose valid region is vx x vy x vz, along x, then y, then z, as ZFP does
	static constexpr void pad_block(Real* blk, size_t vx, size_t vy, size_t vz) {
		if (vx < 4) for (size_t z = 0; z < vz; ++z) for (size_t y = 0; y < vy; ++y) pad_row(blk + 4 * y + 16 * z, vx, 1);
		if constexpr (Dim >= 2) {
			if (vy < 4) for (size_t z = 0; z < vz; ++z) for (size_t x = 0; x < 4; ++x) pad_row(blk + x + 16 * z, vy, 4);
		}
		if constexpr (Dim >= 3) {
			if (vz < 4) for (size_t y = 0; y < 4; ++y) for (size_t x = 0; x < 4; ++x) pad_row(blk + x + 4 * y, vz, 16);
		}
	}

	constexpr void gather(const Real* src, size_t bx, size_t by, size_t bz, Real* blk) const {
		const size_t vx = valid_x(bx), vy = valid_y(by), vz = valid_z(bz);
		for (size_t z = 0; z < vz; ++z)
			for (size_t y = 0; y < vy; ++y)
				for (size_t x = 0; x < vx; ++x)
					blk[x + 4 * y + 16 * z] = src[(4 * bx + x) + _nx * ((4 * by + y) + _ny * (4 * bz + z))];
		pad_block(blk, vx, vy, vz);
	}

	constexpr void scatter(const Real* blk, size_t bx, size_t by, size_t bz, Real* dst) const {
		const size_t vx = valid_x(bx), vy = valid_y(by), vz = valid_z(bz);
		for (size_t z = 0; z < vz; ++z)
			for (size_t y = 0; y < vy; ++y)
				for (size_t x = 0; x < vx; ++x)
					dst[(4 * bx + x) + _nx * ((4 * by + y) + _ny * (4 * bz + z))] = blk[x + 4 * y + 16 * z];
	}

	constexpr void encode_into_store(size_t b, const Real* blk) const {
		const size_t bpb = bytes_per_block();
		const size_t maxbits = zfp_fixed_rate_bits<Real, Dim>(_rate);   // clamped as zfpblock clamps it (#2097)
		const unsigned maxprec = zfp_type_traits<Real>::precision_bits;
		uint8_t temp[MAX_BYTES]{};
		encode_block<Real, Dim>(blk, temp, MAX_BYTES, maxprec, maxbits);
		for (size_t i = 0; i < bpb; ++i) _store[b * bpb + i] = temp[i];
	}

	constexpr void decode_from_store(size_t b, Real* blk) const {
		const size_t bpb = bytes_per_block();
		const size_t maxbits = zfp_fixed_rate_bits<Real, Dim>(_rate);   // clamped as zfpblock clamps it (#2097)
		const unsigned maxprec = zfp_type_traits<Real>::precision_bits;
		// only the bytes past the block's own need zeroing: the decoder reads up to maxbits (#2097)
		uint8_t temp[MAX_BYTES];
		for (size_t i = 0; i < bpb; ++i) temp[i] = _store[b * bpb + i];
		for (size_t i = bpb; i < MAX_BYTES; ++i) temp[i] = 0;
		decode_block<Real, Dim>(temp, MAX_BYTES, blk, maxprec, maxbits);
	}

	constexpr Real read(size_t i, size_t j, size_t k) const {
		load_block(block_of(i, j, k));
		return _cache[offset_of(i, j, k)];
	}

	constexpr void write(size_t i, size_t j, size_t k, Real val) {
		load_block(block_of(i, j, k));
		_cache[offset_of(i, j, k)] = val;
		_dirty = true;
	}

	// load block into cache, evicting current block if necessary.
	// const because cache fields and _store are mutable.
	constexpr void load_block(size_t block_idx) const {
		if (_cached_block == block_idx) return;  // already cached

		// evict current block (write-back if dirty)
		if (_dirty && _cached_block != SIZE_MAX) {
			write_back_cache();
		}

		decode_from_store(block_idx, _cache);
		_cached_block = block_idx;
		_dirty = false;
	}

	// write dirty cache back to compressed store, padded from its valid region as compress() pads
	constexpr void write_back_cache() const {
		Real padded[BLOCK_SIZE]{};
		for (size_t i = 0; i < BLOCK_SIZE; ++i) padded[i] = _cache[i];
		size_t bx = 0, by = 0, bz = 0;
		block_coordinates(_cached_block, bx, by, bz);
		pad_block(padded, valid_x(bx), valid_y(by), valid_z(bz));
		encode_into_store(_cached_block, padded);
	}
};

}} // namespace sw::universal
