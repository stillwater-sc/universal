// repro.cpp: minimal candidate repro of the MSVC floor-division miscompile (#2342; temporary)
//
// q = x / 4, r = x % 4, then the floor fixup if r < 0. For x = -8 the quotient is -2 and the
// remainder 0, so the fixup must not run. Build with cl /O2 and compare with /Od.
//   VARIANT 1: a function template, inlined into a loop over x
//   VARIANT 2: the same with the literal 4, no template
//   VARIANT 3: one x from the command line, no loop
#include <cstdio>
#include <cstdlib>

#ifndef VARIANT
#define VARIANT 1
#endif

volatile int vsink = 0;

template<int es>
void floordiv_t(int x, int& q, int& r) {
	constexpr int d = 1 << es;
	q = x / d;
	r = x % d;
	if (r < 0) { r += d; --q; }
}

void floordiv_4(int x, int& q, int& r) {
	q = x / 4;
	r = x % 4;
	if (r < 0) { r += 4; --q; }
}

int main(int argc, char** argv) {
	int bad = 0;
#if VARIANT == 3
	const int x = (argc > 1) ? std::atoi(argv[1]) : -8;
	int q = 0, r = 0;
	floordiv_4(x, q, r);
	std::printf("x = %d: q = %d, r = %d (want %d, %d)\n", x, q, r, x >> 2, x & 3);
	bad = (q != (x >> 2) || r != (x & 3));
#else
	(void)argc; (void)argv;
	for (int i = -64; i <= 64; ++i) {
		vsink = i;
		const int x = vsink;
		int q = 0, r = 0;
#if VARIANT == 1
		floordiv_t<2>(x, q, r);
#else
		floordiv_4(x, q, r);
#endif
		if (q != (x >> 2) || r != (x & 3)) {
			if (bad++ < 4) std::printf("x = %d: q = %d, r = %d (want %d, %d)\n", x, q, r, x >> 2, x & 3);
		}
	}
#endif
	std::printf("variant %d: %d wrong\n", VARIANT, bad);
	return 0;
}
