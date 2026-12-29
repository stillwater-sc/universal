// probe.cpp: temporary MSVC probe for #2342 (removed before merge)
//
// Built against the bposit headers before the workaround (a2d996957, in PR #2339) and main's.
// For each configuration, every scale in range is encoded at runtime and decoded again:
// the scale must come back. Part 1 encodes 2^s; part 2 repeats the call the way
// VerifyAtan2TinyRatio made it (a sampled significand, q = 62, sticky); part 3 is a
// standalone copy of the old floor division, in several forms, to narrow the cause.
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <universal/number/bposit/bposit.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/poxel/poxel.hpp>

namespace {

volatile int vsink = 0;
int opaque(int x) { vsink = x; return vsink; }   // a value the optimizer cannot see

template<typename B>
int sweep(const char* tag) {
	int bad = 0, n = 0;
	std::uint64_t state = 0xBF58476D1CE4E5B9ull;
	constexpr int useed = 1 << B::es;
	for (int s0 = B::minscale; s0 <= B::maxscale; ++s0) {
		// a wide range is probed at the multiples of 2^es and their neighbors only
		const int off = ((s0 % useed) + useed) % useed;
		if (useed > 64 && off > 2 && off < useed - 2) continue;
		const int s = opaque(s0);
		for (int neg = 0; neg < 2; ++neg) {
			B a; a.setbits(B::encode(neg != 0, s, 0ull, 0u, false));
			state = state * 6364136223846793005ull + 1442695040888963407ull;
			const std::uint64_t sig = (state >> 2) | 1ull;           // 62 bits, nonzero
			B b; b.setbits(B::encode(neg != 0, s, sig - 1u, 62u, true));
			const auto fb = b.decode_fields();
			const int sa = a.decode_fields().scale, sb = fb.scale;
			++n;
			// rounding the sampled significand can carry into 2^(s+1)
			const bool carry = (sb == s + 1) && fb.frac == 0ull;
			if (sa != s || (sb != s && !carry)) {
				if (++bad <= 6) std::printf("  %s scale %d neg %d: 2^s decodes to %d, sampled to %d\n", tag, s, neg, sa, sb);
			}
		}
	}
	std::printf("%-34s %s: %d of %d scales wrong\n", tag, bad ? "FAIL" : "ok", bad, n);
	return bad;
}

// the expected value of VerifyAtan2TinyRatio, computed as that test computed it
template<typename B>
int replica(const char* tag) {
	int bad = 0, n = 0;
	std::uint64_t state = 0xBF58476D1CE4E5B9ull;
	auto lcg = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return state; };
	for (unsigned i = 0; i < 2000; ++i) {
		B y(1.0 + static_cast<double>(lcg() >> 44) / 1048576.0);
		if (lcg() & 1u) y = -y;
		const int k = 40 + static_cast<int>(lcg() % 1490u);
		const auto d = y.decode_fields();
		if (d.frac == 0u) continue;
		const std::uint64_t sig = d.frac << (62u - d.nf);
		B want;
		want.setbits(B::encode(d.negative, d.scale - k, sig - 1u, 62u, true));
		const auto w = want.decode_fields();
		++n;
		const bool carry = (w.scale == d.scale - k + 1) && w.frac == 0ull;
		if (w.scale != d.scale - k && !carry) {
			if (++bad <= 6) std::printf("  %s y 0x%08llx k %d: want 0x%08llx has scale %d, not %d\n", tag,
				static_cast<unsigned long long>(y.raw()), k, static_cast<unsigned long long>(want.raw()), w.scale, d.scale - k);
		}
	}
	std::printf("%-34s %s: %d of %d wrong\n", tag, bad ? "FAIL" : "ok", bad, n);
	return bad;
}

// poxel's encode floors the scale with / and % too (poxel_impl.hpp:368): poxel(2^s) must be the
// exact tile of posit(2^s), whose conversion is separate code, where the posit holds 2^s
template<unsigned nbits, unsigned es>
int poxel_sweep(const char* tag) {
	using X = sw::universal::poxel<nbits, es>;
	using P = sw::universal::posit<nbits - 1, es>;
	int bad = 0, n = 0;
	const int lo = (X::minscale > -1000) ? X::minscale : -1000, hi = (X::maxscale < 1000) ? X::maxscale : 1000;
	for (int s0 = lo; s0 <= hi; ++s0) {
		const int s = opaque(s0);
		for (const double sign : { 1.0, -1.0 }) {
			const double v = sign * std::ldexp(1.0, s);
			const P p(v);
			if (double(p) != v) continue;                        // 2^s is not a posit: the tile is open
			const X a{v};
			const X b{p};
			++n;
			if (a.raw() != b.raw()) {
				if (++bad <= 6) std::printf("  %s 2^%d sign %+g: tile 0x%llx, posit's 0x%llx\n", tag, s, sign,
					static_cast<unsigned long long>(a.raw()), static_cast<unsigned long long>(b.raw()));
			}
		}
	}
	std::printf("%-34s %s: %d of %d wrong\n", tag, bad ? "FAIL" : "ok", bad, n);
	return bad;
}

// the old floor division, standalone
template<int es>
void old_form(int scale, int& r, int& e) {
	constexpr int useed = 1 << es;
	r = scale / useed;
	e = scale % useed;
	if (e < 0) { e += useed; --r; }
}
template<int es>
__declspec(noinline) void old_form_noinline(int scale, int& r, int& e) { old_form<es>(scale, r, e); }
template<int es>
void div_only(int scale, int& r, int& e) {
	constexpr int useed = 1 << es;
	r = scale / useed;
	e = scale - r * useed;
	if (e < 0) { e += useed; --r; }
}
template<int es>
void runtime_useed(int scale, int& r, int& e) {
	const int useed = opaque(1 << es);
	r = scale / useed;
	e = scale % useed;
	if (e < 0) { e += useed; --r; }
}

template<int es, typename F>
int narrow(const char* tag, F f) {
	int bad = 0;
	for (int s0 = -4096; s0 <= 4096; ++s0) {
		const int s = opaque(s0);
		int r = 0, e = 0;
		f(s, r, e);
		if (r != (s >> es) || e != (s & ((1 << es) - 1))) {
			if (++bad <= 4) std::printf("  %s es %d scale %d: r %d e %d\n", tag, es, s, r, e);
		}
	}
	return bad;
}

template<int es>
int narrow_all() {
	int bad = 0;
	char t[64];
	std::snprintf(t, sizeof t, "old form, es %d", es);          bad += narrow<es>(t, old_form<es>);
	std::snprintf(t, sizeof t, "old form noinline, es %d", es); bad += narrow<es>(t, old_form_noinline<es>);
	std::snprintf(t, sizeof t, "div only, es %d", es);          bad += narrow<es>(t, div_only<es>);
	std::snprintf(t, sizeof t, "runtime useed, es %d", es);     bad += narrow<es>(t, runtime_useed<es>);
	std::printf("%-34s %s: %d wrong\n", "standalone floor division, es", bad ? "FAIL" : "ok", bad);
	return bad;
}

}  // namespace

int main() {
	using namespace sw::universal;
#if defined(_MSC_FULL_VER)
	std::printf("_MSC_FULL_VER %d, _MSC_BUILD %d\n", _MSC_FULL_VER, _MSC_BUILD);
#endif
	int bad = 0;
	bad += replica<bposit<32, 6, 8, std::uint32_t>>("atan2 tiny ratio replica <32,6,8>");
	bad += sweep<bposit<32, 6, 8, std::uint32_t>>("bposit<32,6,8>");
	bad += sweep<bposit<32, 6, 6, std::uint32_t>>("bposit<32,6,6>");
	bad += sweep<bposit<32, 6, 2, std::uint32_t>>("bposit<32,6,2>");
	bad += sweep<bposit<16, 4, 2, std::uint16_t>>("bposit<16,4,2>");
	bad += sweep<bposit<64, 6, 5, std::uint64_t>>("bposit<64,6,5>");
	bad += sweep<bposit<64, 4, 20, std::uint64_t>>("bposit<64,4,20>");
	bad += poxel_sweep<17, 2>("poxel<17,2>");
	bad += poxel_sweep<33, 3>("poxel<33,3>");
	bad += poxel_sweep<33, 5>("poxel<33,5>");
	bad += narrow_all<1>() + narrow_all<2>() + narrow_all<5>() + narrow_all<6>() + narrow_all<8>();
	std::printf("total: %d\n", bad);
	return 0;   // a probe: it reports, the workflow does not fail on it
}
