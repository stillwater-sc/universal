// projective.cpp: valid on the projective circle against an exact set-image reference (#2001)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source
// license.
//
// A valid is a run of tiles around the projective circle, wrapping through the point at +-inf,
// and every operation returns the tightest valid around the exact set image of its operands
// (the user's decisions on #2001). This test checks that rule for every pair of runs of small
// configurations.
//
// The reference shares nothing with valid's arithmetic. It reads each tile from the poxel
// lattice as an exact rational: a point, an open interval between two points, an end tile
// reaching to -inf or +inf, or the point at +-inf. The image of an operation on two tiles is
// worked out with exact rational arithmetic and the set rules of the projective reals:
//   x / 0 = inf for x != 0, 0 / 0 = everything, inf + x = inf, inf + inf = everything,
//   inf * x = inf for x != 0, inf * 0 = everything, inf / x = inf, x / inf = 0, inf / inf =
//   everything.
// The image of two runs is the union over their tile pairs, as a set of tiles. The result must
// cover that set with as few tiles as possible: the circle minus the widest gap in the set.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

// an exact rational n / d, d > 0, kept reduced; the values of these small lattices stay small
struct Q {
	long long n, d;
};
Q reduce(long long n, long long d) {
	if (d < 0) { n = -n; d = -d; }
	const long long g = std::gcd(n < 0 ? -n : n, d);
	return g > 1 ? Q{n / g, d / g} : Q{n, d};
}
Q from_double(double v) {   // exact for the dyadic lattice values here
	return reduce(std::llround(std::ldexp(v, 40)), 1ll << 40);
}
int cmp(const Q& a, const Q& b) {
	const long long l = a.n * b.d, r = b.n * a.d;
	return (l > r) - (l < r);
}

// an extended real: -inf, a rational, or +inf
struct X {
	int inf;   // -1, 0, +1
	Q   q;
};
X finite(const Q& q) { return {0, q}; }
X infinite(int s) { return {s, {0, 1}}; }
int cmp(const X& a, const X& b) {
	if (a.inf != 0 || b.inf != 0) return (a.inf > b.inf) - (a.inf < b.inf);
	return cmp(a.q, b.q);
}
bool iszero(const X& a) { return a.inf == 0 && a.q.n == 0; }
// sums of a lower end with a lower end, or an upper end with an upper end: never inf - inf
X add(const X& a, const X& b) {
	if (a.inf != 0) return a;
	if (b.inf != 0) return b;
	return finite(reduce(a.q.n * b.q.d + b.q.n * a.q.d, a.q.d * b.q.d));
}
// products and quotients of magnitudes, a, b >= 0
X mul(const X& a, const X& b) {
	if (a.inf != 0 || b.inf != 0) return (iszero(a) || iszero(b)) ? finite({0, 1}) : infinite(1);
	return finite(reduce(a.q.n * b.q.n, a.q.d * b.q.d));
}
X div(const X& a, const X& b) {   // b == 0 only as a limit from above: a / 0+ = inf
	if (b.inf != 0) return a.inf != 0 ? infinite(1) : finite({0, 1});
	if (a.inf != 0) return infinite(1);
	if (b.q.n == 0) return iszero(a) ? finite({0, 1}) : infinite(1);
	return finite(reduce(a.q.n * b.q.d, a.q.d * b.q.n));
}
X neg(const X& a) { return a.inf != 0 ? infinite(-a.inf) : finite({-a.q.n, a.q.d}); }

// a real set lo..hi, each end open or closed
struct R {
	X    lo, hi;
	bool loOpen, hiOpen;
};

enum class Op { add, sub, mul, div };
const char* name(Op op) { return op == Op::add ? "+" : op == Op::sub ? "-" : op == Op::mul ? "*" : "/"; }

template<typename Valid>
struct Reference {
	using key_type = typename Valid::key_type;
	static constexpr std::int64_t kmax = static_cast<std::int64_t>(Valid::kmax);
	static constexpr std::int64_t kinf = -kmax - 1;
	static constexpr unsigned     ring = static_cast<unsigned>(2 * kmax + 2);   // tiles on the circle
	static_assert(ring <= 64, "the reference keeps a set of tiles in one 64-bit word");
	using Set = std::uint64_t;
	static constexpr Set all = (ring == 64) ? ~Set(0) : ((Set(1) << ring) - 1);

	static unsigned place(std::int64_t key) { return static_cast<unsigned>(key - kinf); }
	static std::int64_t key_at(unsigned p) { return static_cast<std::int64_t>(p) + kinf; }
	static Set bit(std::int64_t key) { return Set(1) << place(key); }

	static Q value(std::int64_t key) {   // the lattice point at an even key
		typename Valid::poxel_type p{};
		p.setkey(static_cast<key_type>(key));
		return from_double(p.template lower<double>());
	}
	// a real tile as a set: a point, or the open gap between its neighbours
	static R tile(std::int64_t key) {
		if ((key & 1) == 0) { const X v = finite(value(key)); return {v, v, false, false}; }
		const X lo = key == -kmax ? infinite(-1) : finite(value(key - 1));
		const X hi = key == kmax ? infinite(1) : finite(value(key + 1));
		return {lo, hi, true, true};
	}
	// the tiles a real set meets
	static Set tiles_of(const R& r) {
		Set s = 0;
		for (std::int64_t k = -kmax; k <= kmax; ++k) {
			if ((k & 1) == 0) {
				const X q = finite(value(k));
				const int a = cmp(r.lo, q), b = cmp(q, r.hi);
				if ((a < 0 || (a == 0 && !r.loOpen)) && (b < 0 || (b == 0 && !r.hiOpen))) s |= bit(k);
			}
			else {
				const R t = tile(k);
				if (cmp(r.lo, t.hi) < 0 && cmp(t.lo, r.hi) < 0) s |= bit(k);
			}
		}
		return s;
	}

	// a real tile that does not hold 0, as its sign and its magnitudes
	static R magnitude(const R& t, int& sign) {
		sign = (t.lo.inf < 0 || t.lo.q.n < 0) ? -1 : 1;
		if (sign > 0) return t;
		return {neg(t.hi), neg(t.lo), t.hiOpen, t.loOpen};
	}
	static R signed_back(const R& m, int sign) {
		if (sign > 0) return m;
		return {neg(m.hi), neg(m.lo), m.hiOpen, m.loOpen};
	}

	// the tiles of a op b, for two tiles
	static Set image(Op op, std::int64_t a, std::int64_t b) {
		const Set inf = bit(kinf), zero = bit(0);
		if (op == Op::sub) return image(Op::add, a, b == kinf ? kinf : -b);
		const bool ia = a == kinf, ib = b == kinf;
		switch (op) {
		case Op::add:
			if (ia && ib) return all;
			if (ia || ib) return inf;
			break;
		case Op::mul:
			if (ia && ib) return inf;
			if (ia) return b == 0 ? all : inf;
			if (ib) return a == 0 ? all : inf;
			break;
		default:
			if (ia && ib) return all;
			if (ia) return inf;
			if (ib) return zero;
			if (b == 0) return a == 0 ? all : inf;
			break;
		}
		const R x = tile(a), y = tile(b);
		if (op == Op::add)
			return tiles_of({add(x.lo, y.lo), add(x.hi, y.hi), x.loOpen || y.loOpen, x.hiOpen || y.hiOpen});
		if (a == 0) return zero;   // 0 * y, 0 / y for y != 0
		if (op == Op::mul && b == 0) return zero;
		int sx, sy;
		const R mx = magnitude(x, sx), my = magnitude(y, sy);
		R m;
		if (op == Op::mul) m = {mul(mx.lo, my.lo), mul(mx.hi, my.hi), mx.loOpen || my.loOpen, mx.hiOpen || my.hiOpen};
		else m = {div(mx.lo, my.hi), div(mx.hi, my.lo), mx.loOpen || my.hiOpen, mx.hiOpen || my.loOpen};
		return tiles_of(signed_back(m, sx * sy));
	}

	// the tiles of a valid that is not NaR
	static Set set_of(const Valid& v) {
		if (v.isempty()) return 0;
		if (v.isfull()) return all;
		Set s = 0;
		for (unsigned p = place(static_cast<std::int64_t>(v.lo_key()));; p = (p + 1) % ring) {
			s |= Set(1) << p;
			if (key_at(p) == static_cast<std::int64_t>(v.hi_key())) break;
		}
		return s;
	}
	// the fewest tiles of a run around the set: the circle minus the widest gap of the set
	static unsigned tightest(Set s) {
		if (s == 0) return 0;
		if (s == all) return ring;
		unsigned widest = 0, run = 0, start = 0;
		while (((s >> start) & 1) == 0) ++start;   // begin inside the set, so gaps never split
		for (unsigned i = 1; i <= ring; ++i) {
			const unsigned p = (start + i) % ring;
			if (((s >> p) & 1) == 0) widest = std::max(widest, ++run);
			else run = 0;
		}
		return ring - widest;
	}
};

template<typename Valid>
std::string text(const Valid& v) {
	std::ostringstream s;
	s << v << " keys [" << static_cast<long long>(v.lo_key()) << ", " << static_cast<long long>(v.hi_key()) << "]";
	return s.str();
}

// r must be the tightest valid around the set want: canonical when it is empty or everything,
// otherwise a run that covers want with the fewest tiles
template<typename Valid>
bool tight(const Valid& r, std::uint64_t want) {
	using Ref = Reference<Valid>;
	if (r.isnar()) return false;
	if (want == 0) return r.isempty();
	if (want == Ref::all) return r.isfull();
	if (r.isempty() || r.isfull()) return false;
	const std::uint64_t got = Ref::set_of(r);
	return (got & want) == want && static_cast<unsigned>(r.tiles()) == Ref::tightest(want);
}

// every run of tiles of a small configuration, the empty set included
template<typename Valid>
std::vector<Valid> all_runs() {
	using Ref = Reference<Valid>;
	std::vector<Valid> v{Valid::empty(), Valid::full()};
	for (std::int64_t lo = Ref::kinf; lo <= Ref::kmax; ++lo)
		for (std::int64_t hi = Ref::kinf; hi <= Ref::kmax; ++hi) {
			const Valid r = Valid::from_keys(static_cast<typename Valid::key_type>(lo), static_cast<typename Valid::key_type>(hi));
			if (!r.isfull()) v.push_back(r);   // the whole-circle patterns are all one valid
		}
	return v;
}

// + - * / of every pair of runs (all, or a seeded sample of count pairs), plus intersect, hull
// and negation, each the tightest valid around the exact image
template<typename Valid>
int VerifyPairs(unsigned count, bool report) {
	using Ref = Reference<Valid>;
	using Set = typename Ref::Set;
	const std::vector<Valid> runs = all_runs<Valid>();
	std::vector<Set> sets;
	for (const Valid& v : runs) sets.push_back(Ref::set_of(v));
	// the image of every pair of tiles, for each operation
	std::vector<Set> img[4];
	for (int o = 0; o < 4; ++o) {
		img[o].resize(Ref::ring * Ref::ring);
		for (std::int64_t a = Ref::kinf; a <= Ref::kmax; ++a)
			for (std::int64_t b = Ref::kinf; b <= Ref::kmax; ++b) img[o][Ref::place(a) * Ref::ring + Ref::place(b)] = Ref::image(static_cast<Op>(o), a, b);
	}
	int f = 0, shown = 0;
	auto fail = [&](const std::string& what) {
		++f;
		if (report && ++shown <= 12) std::cerr << "FAIL " << sw::universal::type_tag(Valid()) << ' ' << what << '\n';
	};
	// the image of run i with each single tile q, then the union over the tiles of run j
	std::vector<Set> row[4];
	for (int o = 0; o < 4; ++o) {
		row[o].assign(runs.size() * Ref::ring, 0);
		for (std::size_t i = 0; i < runs.size(); ++i)
			for (unsigned p = 0; p < Ref::ring; ++p)
				if ((sets[i] >> p) & 1)
					for (unsigned q = 0; q < Ref::ring; ++q) row[o][i * Ref::ring + q] |= img[o][p * Ref::ring + q];
	}
	auto image = [&](int o, std::size_t i, Set b) {
		Set s = 0;
		for (unsigned q = 0; q < Ref::ring; ++q)
			if ((b >> q) & 1) s |= row[o][i * Ref::ring + q];
		return s;
	};
	auto check = [&](std::size_t i, std::size_t j) {
		const Valid& a = runs[i];
		const Valid& b = runs[j];
		for (int o = 0; o < 4; ++o) {
			const Op op = static_cast<Op>(o);
			const Valid r = op == Op::add ? a + b : op == Op::sub ? a - b : op == Op::mul ? a * b : a / b;
			const Set want = (sets[i] == 0 || sets[j] == 0) ? Set(0) : image(o, i, sets[j]);
			if (!tight(r, want)) fail(text(a) + ' ' + name(op) + ' ' + text(b) + " = " + text(r));
		}
		if (!tight(intersect(a, b), sets[i] & sets[j])) fail("intersect(" + text(a) + ", " + text(b) + ") = " + text(intersect(a, b)));
		const Set u = sets[i] | sets[j];
		if (!tight(hull(a, b), u)) fail("hull(" + text(a) + ", " + text(b) + ") = " + text(hull(a, b)));
	};
	for (std::size_t i = 0; i < runs.size(); ++i) {
		Set negated = 0;
		for (unsigned p = 0; p < Ref::ring; ++p)
			if ((sets[i] >> p) & 1) { const std::int64_t k = Ref::key_at(p); negated |= Ref::bit(k == Ref::kinf ? k : -k); }
		if (Ref::set_of(-runs[i]) != negated || (-runs[i]).isnar()) fail("-" + text(runs[i]) + " = " + text(-runs[i]));
	}
	if (count == 0) {
		for (std::size_t i = 0; i < runs.size(); ++i)
			for (std::size_t j = 0; j < runs.size(); ++j) check(i, j);
	}
	else {
		std::uint64_t state = 0x2001u;
		auto next = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return static_cast<std::size_t>((state >> 33) % runs.size()); };
		for (unsigned n = 0; n < count; ++n) { const std::size_t i = next(); check(i, next()); }
	}
	return f;
}

// square, sqrt, < and <= of every run, wrapped runs and runs through inf included (#2360: sqrt.cpp
// covers ordered runs only, and deleting square's `if (p.inf) c.inf();` passed every test)
template<typename Valid>
int VerifyUnaryAndOrder(bool report) {
	using Ref = Reference<Valid>;
	using Set = typename Ref::Set;
	const std::vector<Valid> runs = all_runs<Valid>();
	const Set inf = Ref::bit(Ref::kinf);
	// sq[p]: the tiles of tile(p)^2
	std::vector<Set> sq(Ref::ring, 0);
	for (std::int64_t k = -Ref::kmax; k <= Ref::kmax; ++k) {
		if (k == 0) { sq[Ref::place(k)] = Ref::bit(0); continue; }
		int sign;
		const R m = Ref::magnitude(Ref::tile(k), sign);
		sq[Ref::place(k)] = Ref::tiles_of({mul(m.lo, m.lo), mul(m.hi, m.hi), m.loOpen, m.hiOpen});
	}
	sq[Ref::place(Ref::kinf)] = inf;
	int f = 0, shown = 0;
	auto fail = [&](const std::string& what) {
		++f;
		if (report && ++shown <= 12) std::cerr << "FAIL " << sw::universal::type_tag(Valid()) << ' ' << what << '\n';
	};
	std::vector<Set> sets;
	for (const Valid& v : runs) sets.push_back(Ref::set_of(v));
	for (std::size_t i = 0; i < runs.size(); ++i) {
		const Set a = sets[i];
		Set squared = 0, root = (a & inf);
		for (unsigned p = 0; p < Ref::ring; ++p)
			if ((a >> p) & 1) squared |= sq[p];
		// sqrt: the nonnegative tiles whose square meets the set
		for (std::int64_t k = 0; k <= Ref::kmax; ++k)
			if ((sq[Ref::place(k)] & a & ~inf) != 0) root |= Ref::bit(k);
		if (!tight(square(runs[i]), squared)) fail("square(" + text(runs[i]) + ") = " + text(square(runs[i])));
		if (!tight(sqrt(runs[i]), root)) fail("sqrt(" + text(runs[i]) + ") = " + text(sqrt(runs[i])));
	}
	// certainly less, certainly less or equal: a nonempty set without inf is a run of keys in
	// [-kmax, kmax], whose tiles are ordered by key
	auto low = [](Set s) { unsigned p = 0; while (((s >> p) & 1) == 0) ++p; return Ref::key_at(p); };
	auto high = [](Set s) { unsigned p = Ref::ring - 1; while (((s >> p) & 1) == 0) --p; return Ref::key_at(p); };
	for (std::size_t i = 0; i < runs.size(); ++i)
		for (std::size_t j = 0; j < runs.size(); ++j) {
			const Set a = sets[i], b = sets[j];
			bool lt = false, le = false;
			if (a != 0 && b != 0 && (a & inf) == 0 && (b & inf) == 0) {
				const std::int64_t ha = high(a), lb = low(b);
				lt = ha < lb;
				le = lt || (ha == lb && (ha & 1) == 0);
			}
			if ((runs[i] < runs[j]) != lt) fail(text(runs[i]) + " < " + text(runs[j]));
			if ((runs[i] <= runs[j]) != le) fail(text(runs[i]) + " <= " + text(runs[j]));
		}
	return f;
}

// membership of every tile and of +-inf in every run, against the run's tile set
template<typename Valid>
int VerifyMembership(bool report) {
	using Ref = Reference<Valid>;
	int f = 0;
	for (const Valid& v : all_runs<Valid>()) {
		const auto s = Ref::set_of(v);
		bool ok = v.contains(std::numeric_limits<double>::infinity()) == (((s >> Ref::place(Ref::kinf)) & 1) != 0);
		ok = ok && v.contains_infinity() == (((s >> Ref::place(Ref::kinf)) & 1) != 0);
		ok = ok && v.contains_zero() == (((s >> Ref::place(0)) & 1) != 0) && !v.contains(std::nan(""));
		for (std::int64_t k = -Ref::kmax + 1; ok && k < Ref::kmax; k += 2) {
			const Q q = Ref::value(k);
			ok = v.contains(static_cast<double>(q.n) / static_cast<double>(q.d)) == (((s >> Ref::place(k)) & 1) != 0);
		}
		if (!ok) {
			++f;
			if (report && f <= 5) std::cerr << "FAIL membership of " << text(v) << '\n';
		}
	}
	return f;
}

int expect(bool ok, const std::string& what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

// the reserved encodings, the cases the issue names, and the conversions
int VerifyEncodings(bool report) {
	using sw::universal::to_interval;
	using V = sw::universal::valid<7, 1>;
	using P = V::posit_type;
	int f = 0;
	// valid<n, es> is two posit<n, es> ends, each with its ubit: two poxel<n + 1, es>
	f += expect(std::is_same_v<V::poxel_type, sw::universal::poxel<8, 1>> && std::is_same_v<P, sw::universal::posit<7, 1>>, "valid<7,1> holds two poxel<8,1>", report);
	f += expect(V::full().lo_key() == V::kinf && V::full().hi_key() == V::kmax, "the whole circle is [inf, (maxpos, inf)]", report);
	f += expect(V::empty().lo_key() == 0 && V::empty().hi_key() == -1, "the empty set is [0, (-minpos, 0)]", report);
	f += expect(V::nar().lo_key() == -V::kmax && V::nar().hi_key() == V::kinf, "NaR is [(-inf, -maxpos), inf]", report);
	f += expect(V::entire().lo_key() == -V::kmax && V::entire().hi_key() == V::kmax && !V::entire().contains_infinity(), "the whole real line holds no inf", report);
	f += expect(V::from_keys(5, 4).isfull() && V::from_keys(0, -1).isfull() && V::from_keys(-V::kmax, V::kinf).isfull(), "every other whole-circle pattern is the whole circle", report);
	f += expect(V::nar().isnar() && !V::nar().isempty() && !V::empty().isnar() && !V::full().isnar(), "NaR, empty and full are distinct", report);
	f += expect(V::infinity().isinf() && V::infinity().isexact() && !V::infinity().isnar(), "the point at inf is an ordinary exact set", report);
	f += expect((V(1) / V(0)).isinf() && (V(0) / V(0)).isfull() && (V::infinity() - V::infinity()).isfull() && (V::infinity() * V(0)).isfull(), "the exceptional cases are sets", report);
	f += expect(sqrt(V(-4)).isempty() && sqrt(V::infinity()).isinf(), "sqrt of a negative is empty, of inf inf", report);
	f += expect(V(std::nan("")).isnar() && V(P(sw::universal::SpecificValue::nar)).isnar() && (V::nar() + V::full()).isnar() && (V::empty() + V(1)).isempty(), "NaR only from a NaR input; it and empty propagate", report);
	// |x| >= 2, and 1 / [-1, 1]
	const V outside(P(2), P(-2));
	f += expect(outside.contains(2) && outside.contains(-2) && outside.contains(1000) && outside.contains_infinity() && !outside.contains(0) && !outside.contains(1.5), "[2, -2] is |x| >= 2 with inf", report);
	f += expect((V(1) / V(P(-1), P(1))) == V(P(1), P(-1)), "1 / [-1, 1] is [1, -1]", report);
	f += expect((V(1) / V(P(2), P(-2))) == V(P(-0.5), P(0.5)), "1 / [2, -2] is [-1/2, 1/2]", report);
	f += expect(-outside == outside && -V::full() == V::full() && -V::nar() == V::nar() && -V::empty() == V::empty(), "negation keeps the reserved encodings", report);
	f += expect(intersect(outside, V(P(-3), P(3))) == outside && intersect(outside, V(P(-1), P(1))).isempty(), "intersections of a wrapped set", report);
	f += expect(intersect(V(P(1), P(-1)), V(P(-1), P(1))) == V(P(-1), P(1)) && intersect(V::full(), outside) == outside, "intersection keeps the tightest run around its pieces", report);
	// the lattice is denser near 0 than near inf: the shorter run around 4 and -4 goes through inf,
	// around 1/4 and -1/4 through 0
	f += expect(hull(V(4), V(-4)) == V(P(4), P(-4)) && hull(V(0.25), V(-0.25)) == V(P(-0.25), P(0.25)), "hull is the tightest run", report);
	f += expect(V(1) < V(2) && !(outside < V(1000)) && !(V::empty() < V(1)) && !(V::infinity() <= V::infinity()), "a set with inf, and the empty set, are unordered", report);
	f += expect(outside.sign() == sw::universal::valid_sign::undecidable && V(P(1), P(2)).sign() == sw::universal::valid_sign::positive, "sign", report);
	f += expect(V(P(1), P(1), true, false).isempty() && V(P(1), P(2), true, true).isinterval(), "excluding the only point leaves the empty set", report);
	f += expect(V::full().tiles() == 256u && V::empty().tiles() == 0u && outside.tiles() + V(P(-2), P(2), true, true).tiles() == 256u, "tiles counts the run", report);
	// lower and upper, and the ordered interval: inf at an end is that end's infinity, a set
	// through inf is the whole line, NaR and empty the NaN interval
	const V toInf = V(1) / V(P(0), P(1));   // [1, inf]
	f += expect(toInf.lower() == 1.0 && std::isinf(toInf.upper()) && toInf.upper() > 0, "[1, inf] reads as 1 to +inf", report);
	f += expect(std::isinf(outside.lower()) && std::isinf(outside.upper()) && outside.lower() < 0 && outside.upper() > 0, "a wrapped set reads as the whole line", report);
	const auto i1 = to_interval<double>(outside), i2 = to_interval<double>(V(P(1), P(2))), i3 = to_interval<double>(V::empty());
	f += expect(std::isinf(i1.lo()) && i1.lo() < 0 && std::isinf(i1.hi()) && i1.hi() > 0, "to_interval of a wrapped set is the whole line", report);
	f += expect(i2.lo() == 1.0 && i2.hi() == 2.0 && i3.isnan() && to_interval<double>(V::nar()).isnan(), "to_interval of an ordered set, empty and NaR", report);
	// printing
	auto str = [](const V& v) { std::ostringstream s; s << v; return s.str(); };
	f += expect(str(V::empty()) == "[empty]" && str(V::full()) == "[full]" && str(V::nar()) == "[nar]" && str(V::infinity()) == "inf" && str(outside) == "[2, -2]", "printing", report);
	// numeric_limits: the point at +-inf is the infinity
	f += expect(std::numeric_limits<V>::has_infinity && std::numeric_limits<V>::infinity().isinf(), "numeric_limits infinity", report);
	// cos of a set through inf
	f += expect(cos(outside) == V(P(-1), P(1)), "cos of a set through inf is [-1, 1]", report);
	return f;
}

// the wide and multi-limb ends keep the circle: 1 / [-1, 1] wraps at 63 bits (64-bit poxels),
// at 64 bits (the first wide one) and at 80 bits
template<typename V>
int VerifyWide(const char* tag, bool report) {
	using P = typename V::posit_type;
	int f = 0;
	const V w = V(1) / V(P(-1), P(1));
	f += expect(w == V(P(1), P(-1)) && w.contains_infinity() && !w.contains(0.5), std::string(tag) + " 1 / [-1, 1] is [1, -1]", report);
	f += expect((V(1) / V(0)).isinf() && (V(0) / V(0)).isfull() && sqrt(V(-2)).isempty(), std::string(tag) + " exceptional cases", report);
	typename V::pos_type circle(1);
	circle <<= (V::nbits + 1);   // 2^(nbits + 1): every tile of the circle
	f += expect(V::full().tiles() == circle && V::entire().tiles() == circle - typename V::pos_type(1) && V::empty().tiles() == typename V::pos_type(0) && (V(2) + V(3)).isexact(), std::string(tag) + " tiles and exact addition", report);
	f += expect(intersect(V(P(2), P(-2)), V(P(-3), P(3))) == V(P(2), P(-2)), std::string(tag) + " intersection through inf", report);
	// wrapped products and quotients, two-piece hull and intersect, and the orders, to reach the
	// position code on integer<> keys (#2360)
	const V outside(P(2), P(-2));   // |x| >= 2, and inf
	f += expect(outside * V(P(3), P(-3)) == V(P(6), P(-6)), std::string(tag) + " [2, -2] * [3, -3] is [6, -6]", report);
	f += expect(outside / V(P(-1), P(1)) == outside, std::string(tag) + " [2, -2] / [-1, 1] is [2, -2]", report);
	f += expect(V(1) / outside == V(P(-0.5), P(0.5)), std::string(tag) + " 1 / [2, -2] is [-1/2, 1/2]", report);
	{
		const V sq = square(outside);   // [4, inf]: never negative, and inf stays
		f += expect(sq.contains_infinity() && sq.contains(4) && sq.contains(1.0e6) && !sq.contains(3.9) && !sq.contains(-5), std::string(tag) + " square([2, -2]) is [4, inf]", report);
	}
	f += expect(intersect(V(P(1), P(-1)), V(P(-1), P(1))) == V(P(-1), P(1)), std::string(tag) + " two-piece intersection", report);
	f += expect(hull(V(P(1), P(2)), V(P(-2), P(-1))) == V(P(1), P(-1)), std::string(tag) + " hull of [1, 2] and [-2, -1] runs through inf", report);
	f += expect(hull(V(P(0.25), P(0.5)), V(P(-0.5), P(-0.25))) == V(P(-0.5), P(0.5)), std::string(tag) + " hull of [1/4, 1/2] and [-1/2, -1/4] runs through 0", report);
	f += expect(V(P(1), P(2)) < V(P(3), P(4)) && !(V(P(1), P(2)) < V(P(2), P(3))) && V(P(1), P(2)) <= V(P(2), P(3)), std::string(tag) + " < and <= at a shared end", report);
	f += expect(!(outside < V(P(3), P(4))) && !(V(P(1), P(2)) <= outside), std::string(tag) + " a set through inf is unordered", report);
	return f;
}

}  // anonymous namespace

#define MANUAL_TESTING 0
#ifndef REGRESSION_LEVEL_OVERRIDE
#undef REGRESSION_LEVEL_1
#undef REGRESSION_LEVEL_2
#undef REGRESSION_LEVEL_3
#undef REGRESSION_LEVEL_4
#define REGRESSION_LEVEL_1 1
#define REGRESSION_LEVEL_2 1
#define REGRESSION_LEVEL_3 1
#define REGRESSION_LEVEL_4 1
#endif

int main()
try {
	using namespace sw::universal;
	std::string test_suite  = "valid projective circle";
	std::string test_tag    = "projective";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<4, 0>>(0, true), "valid<4,0>", "every pair of runs");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyEncodings(reportTestCases), "valid<7,1>", "encodings and cases");
	nrOfFailedTestCases += ReportTestResult(VerifyMembership<valid<5, 0>>(reportTestCases), "valid<5,0>", "membership");
	nrOfFailedTestCases += ReportTestResult(VerifyUnaryAndOrder<valid<4, 0>>(reportTestCases), "valid<4,0>", "square sqrt < <= of every run");
	nrOfFailedTestCases += ReportTestResult(VerifyUnaryAndOrder<valid<4, 1>>(reportTestCases), "valid<4,1>", "square sqrt < <= of every run");
	nrOfFailedTestCases += ReportTestResult(VerifyUnaryAndOrder<valid<5, 0>>(reportTestCases), "valid<5,0>", "square sqrt < <= of every run");
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<4, 0>>(0, reportTestCases), "valid<4,0>", "every pair of runs");
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<4, 1>>(200000, reportTestCases), "valid<4,1>", "sampled pairs of runs");
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<5, 0>>(200000, reportTestCases), "valid<5,0>", "sampled pairs of runs");
	nrOfFailedTestCases += ReportTestResult(VerifyWide<valid<63, 2, std::uint64_t>>("valid<63,2>", reportTestCases), "valid<63,2>", "wide");
	nrOfFailedTestCases += ReportTestResult(VerifyWide<valid<64, 2, std::uint32_t>>("valid<64,2>", reportTestCases), "valid<64,2>", "wide");
	nrOfFailedTestCases += ReportTestResult(VerifyWide<valid<80, 2, std::uint32_t>>("valid<80,2>", reportTestCases), "valid<80,2>", "wide");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<4, 1>>(0, reportTestCases), "valid<4,1>", "every pair of runs");
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyPairs<valid<5, 0>>(0, reportTestCases), "valid<5,0>", "every pair of runs");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
