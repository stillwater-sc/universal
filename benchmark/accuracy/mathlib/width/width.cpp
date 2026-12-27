// width.cpp: sqrt, exp, log, exp2, log2, atan, tanh, erf, sin, cos, tan and pow across number systems of
// equal width (#2277, #2282)
//
// Usage: accuracy_mathlib_width [options]
//   --width <n>        only the class of n bits (repeatable); the classes are
//                      4, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 64, 128, 256
//   --type <text>      only the types whose name contains <text> (repeatable)
//   --family <text>    only the families whose name contains <text> (repeatable)
//   --fn <name>        only sqrt, exp, log, exp2, log2, atan, tanh, erf, sin, cos, tan or pow (repeatable)
//   --samples <n>      inputs drawn uniformly in exponent (default 256)
//   --hard <n>         inputs drawn near the hard cases (default 64)
//   --linear <n>       exp and exp2 only: inputs drawn uniformly in x, to fill the far bins
//                      of their curves (default 256)
//   --reps <n>         timing repeats, the median is reported (default 5)
//   --bins <n>         bins of the accuracy curves (default 24)
//   --points <n>       points of the precision curves (default 48)
//   --csv <file>       the summary rows, as CSV
//   --curves <file>    the accuracy against the input, binned, as CSV
//   --precision <file> the precision across each type's range, as CSV
//   --table <file>     the exhaustive tables of the 4-bit class, as Markdown
//   --list             list the classes and their types and exit
//
// A width class is the set of types that encode a value in the same number of bits. Within a
// class every type is sampled on one domain: the magnitudes all of its floating-point types
// represent, the intersection of their ranges, so the results of a class describe the same
// inputs. The fixed-range types, lns and fixpnt, are sampled on the part of it they hold, and
// atan, tanh and erf on the part below the magnitude where their result is its limit to the
// class width's precision (saturation_log2 in mathlib_benchmark.hpp). sin, cos and tan take the
// whole domain, to its largest x, so a type's argument reduction is measured there too. pow
// takes x > 0 and y with x, |y| and x^y all in the domain, and its curve is binned on log2 x^y,
// since its error grows with |y log x|. The
// width/precision/accuracy triad of a class is then
//   width:     the class;
//   precision: the digits of v / (0.5 ulp(v)) across each type's own range (--precision);
//   accuracy:  the digits of each result against an efloat reference, and its error in ULPs of
//              the type, so a type accurate for its precision shows as such;
// and the cost of an evaluation, in evaluations per second. The 4-bit class has 16 encodings
// per type: it is tabulated, every encoding and every result, instead of sampled; pow, a
// function of two arguments, over every pair of encodings.
// See mathlib_benchmark.hpp for how inputs are drawn and how values reach the reference.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include "../mathlib_benchmark.hpp"
#include "../width_classes.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {
	void register_narrow();
	void register_16_28();
	void register_32_48();
	void register_64();
	void register_128();
	void register_256();
}}}}

// the build's flags, which CMake writes into a generated header; a direct compile reports "unknown"
#if __has_include("mathlib_flags.hpp")
#include "mathlib_flags.hpp"
#endif
#ifndef MATHLIB_BENCHMARK_FLAGS
#define MATHLIB_BENCHMARK_FLAGS "unknown"
#endif

namespace {

	using namespace sw::universal::mathlib_benchmark;

	constexpr double kLog10_2 = 0.30102999566398120;
	constexpr double kLn2     = 0.69314718055994530942;

	std::string compiler() {
#if defined(__clang__)
		return std::string("clang ") + __clang_version__;
#elif defined(__GNUC__)
		return std::string("gcc ") + __VERSION__;
#elif defined(_MSC_VER)
		return "msvc " + std::to_string(_MSC_FULL_VER);
#else
		return "unknown";
#endif
	}

	std::string machine() {
		std::string name = "unknown";
		std::ifstream cpu("/proc/cpuinfo");
		std::string line;
		while (std::getline(cpu, line)) {
			if (line.rfind("model name", 0) == 0) {
				const auto colon = line.find(':');
				if (colon != std::string::npos) name = line.substr(colon + 2);
				break;
			}
		}
		return name + ", " + std::to_string(std::thread::hardware_concurrency()) + " threads";
	}

	std::string csv_field(std::string s) {
		std::string out = "\"";
		for (char c : s) { if (c == '"') out += '"'; out += c; }
		return out + "\"";
	}

	bool matches(const std::string& s, const std::vector<std::string>& filters) {
		if (filters.empty()) return true;
		for (const auto& f : filters) if (s.find(f) != std::string::npos) return true;
		return false;
	}

	std::string fmt(const char* f, double v) {
		char buf[48];
		std::snprintf(buf, sizeof(buf), f, v);
		return buf;
	}

	// an ULP count for the report: inf for a result with no finite neighbour to measure against
	std::string fmt_ulps(double u) {
		if (std::isinf(u)) return "inf";
		return u < 1000.0 ? fmt("%.2f", u) : fmt("%.3g", u);
	}

	unsigned count(const std::string& option, const std::string& text) {
		if (text.empty() || text.size() > 9 || text.find_first_not_of("0123456789") != std::string::npos) {
			throw std::runtime_error(option + " takes a count from 0 to 999999999, not '" + text + "'");
		}
		return static_cast<unsigned>(std::stoul(text));
	}

	bool is_class(unsigned w) {
		for (unsigned c : sw::universal::mathlib_benchmark::width::kClasses) if (c == w) return true;
		return false;
	}

	int usage(const char* argv0) {
		std::cerr << "usage: " << argv0 << " [--width n]... [--type t]... [--family f]... [--fn " << fn_list() << "]..."
		          << " [--samples n] [--hard n] [--linear n] [--reps n] [--bins n] [--points n] [--csv file] [--curves file]"
		          << " [--precision file] [--table file] [--list]\n";
		return EXIT_FAILURE;
	}

	std::ofstream open_out(const std::string& path) {
		std::ofstream out(path);
		if (!out) throw std::runtime_error("cannot write " + path);
		return out;
	}

	// the cell of the exhaustive table: the result, starred when another encoding is closer
	std::string table_cell(const ExhaustiveCell& c) {
		if (!c.defined) return "";
		return c.result + (c.correctly_rounded ? "" : " *") + " (" + c.exact + ")";
	}
}

int main(int argc, char** argv)
try {
	namespace wc = sw::universal::mathlib_benchmark::width;
	wc::register_narrow();
#if !defined(MATHLIB_WIDTH_NARROW_ONLY)
	// the baseline check (#2328) links the driver with class_narrow.cpp alone
	wc::register_16_28();
	wc::register_32_48();
	wc::register_64();
	wc::register_128();
	wc::register_256();
#endif

	Config cfg;
	cfg.linear = 256;   // the far bins of exp and exp2
	std::vector<std::string> types, families;
	std::vector<unsigned> widths;
	std::vector<Fn> fns;
	std::string csv, curves, precision, table;
	unsigned bins = 24, points = 48;
	bool list = false;
	for (int i = 1; i < argc; ++i) {
		const std::string a = argv[i];
		auto next = [&]() -> std::string { if (i + 1 >= argc) throw std::runtime_error("missing value for " + a); return argv[++i]; };
		if (a == "--width") {
			const unsigned w = count(a, next());
			if (!is_class(w)) throw std::runtime_error("no " + std::to_string(w) + "-bit class");
			widths.push_back(w);
		}
		else if (a == "--type") types.push_back(next());
		else if (a == "--family") families.push_back(next());
		else if (a == "--fn") {
			Fn f;
			if (!parse_fn(next(), f)) return usage(argv[0]);
			fns.push_back(f);
		}
		else if (a == "--samples") cfg.uniform = count(a, next());
		else if (a == "--hard") cfg.hard = count(a, next());
		else if (a == "--linear") cfg.linear = count(a, next());
		else if (a == "--reps") cfg.reps = count(a, next());
		else if (a == "--bins") bins = std::max(1u, count(a, next()));
		else if (a == "--points") points = std::max(2u, count(a, next()));
		else if (a == "--csv") csv = next();
		else if (a == "--curves") curves = next();
		else if (a == "--precision") precision = next();
		else if (a == "--table") table = next();
		else if (a == "--list") list = true;
		else return usage(argv[0]);
	}
	if (fns.empty()) fns.assign(std::begin(kAllFns), std::end(kAllFns));
	auto wanted_width = [&](unsigned w) { return widths.empty() || std::find(widths.begin(), widths.end(), w) != widths.end(); };

	if (list) {
		for (unsigned w : wc::kClasses) {
			if (!wanted_width(w)) continue;
			std::cout << w << " bits\n";
			for (const auto& e : registry()) {
				if (e.width == w && matches(e.name, types) && matches(e.family, families)) std::cout << "  " << e.family << " : " << e.name << (e.table ? "  (tabulated)" : "") << '\n';
			}
			for (const auto& s : skipped()) {
				if (s.width == w && matches(s.name, types) && matches(s.family, families)) std::cout << "  " << s.family << " : " << s.name << "  (skipped: " << s.reason << ")\n";
			}
		}
		return EXIT_SUCCESS;
	}

	const std::string cc = compiler(), flags = MATHLIB_BENCHMARK_FLAGS, mach = machine();
	std::string fn_names;
	for (Fn f : fns) fn_names += (fn_names.empty() ? "" : ", ") + std::string(fn_name(f));
	std::cout << "mathlib width-class benchmark (#2277, #2282): " << fn_names << " across types of equal width\n"
	          << "compiler : " << cc << '\n'
	          << "flags    : " << flags << '\n'
	          << "machine  : " << mach << '\n'
	          << "inputs   : " << cfg.uniform << " uniform in exponent + " << cfg.hard << " near the hard cases (exp, exp2: + " << cfg.linear << " uniform in x), seed " << cfg.seed
	          << ", on the domain every type of the class represents\n"
	          << "digits   : -log10(relative error) against efloat at precision + 128 bits or more; cap = (precision + 1) * log10(2)\n"
	          << "ULPs     : |y - ref| over the gap from y to its neighbour toward ref (epsilon() relative for the multi-component types)\n"
	          << "CR       : fraction of results no neighbouring encoding beats; '-' where the type defines no correct rounding\n"
	          << "range    : decades from min() to max()\n";

	std::ofstream out_csv, out_curves, out_precision, out_table;
	if (!csv.empty()) {
		out_csv = open_out(csv);
		out_csv << "width,family,type,function,precision_bits,range_lo_log2,range_hi_log2,domain_lo_log2,domain_hi_log2,samples,"
		           "evals_per_s,worst_digits,median_digits,mean_digits,cap_digits,worst_ulps,median_ulps,mean_ulps,"
		           "correctly_rounded,nonfinite,inexact_conversions,compiler,flags,machine\n";
	}
	if (!curves.empty()) {
		out_curves = open_out(curves);
		// a bin spans x for exp and exp2, log2 |x| for the others
		out_curves << "width,type,function,bin_lo,bin_hi,samples,worst_digits,mean_digits,worst_ulps\n";
	}
	if (!precision.empty()) {
		out_precision = open_out(precision);
		out_precision << "width,type,log2_value,digits\n";
	}
	if (!table.empty()) {
		out_table = open_out(table);
		out_table << "<!-- generated by accuracy_mathlib_width --table (#2277) -->\n";
	}
	cfg.keep_points = !curves.empty();

	for (unsigned w : wc::kClasses) {
		if (!wanted_width(w)) continue;
		std::vector<const Entry*> members, selected;
		for (const auto& e : registry()) {
			if (e.width != w) continue;
			members.push_back(&e);
			if (matches(e.name, types) && matches(e.family, families)) selected.push_back(&e);
		}
		if (selected.empty()) continue;

		// the class domain: the magnitudes every floating-point member represents, whatever the
		// filters select; a fixed-range type (lns, fixpnt) is sampled on the part of it it holds
		double lo = -std::numeric_limits<double>::infinity(), hi = std::numeric_limits<double>::infinity();
		for (const auto* e : members) {
			if (!e->sets_domain) continue;
			const auto [elo, ehi] = e->range();
			lo = std::max(lo, elo);
			hi = std::min(hi, ehi);
		}
		cfg.has_domain = true;
		cfg.domain_lo = lo;
		cfg.domain_hi = hi;
		cfg.saturation_bits = static_cast<int>(w);   // the class width bounds every member's precision

		std::cout << "\n==== " << w << "-bit class: domain 2^" << fmt("%.2f", lo) << " .. 2^" << fmt("%.2f", hi)
		          << " (" << fmt("%.1f", (hi - lo) * kLog10_2) << " decades)\n";
		for (const auto& s : skipped()) {
			if (s.width == w && matches(s.name, types) && matches(s.family, families)) std::cout << "skipped  : " << s.name << ": " << s.reason << '\n';
		}

		for (const auto* e : selected) {
			if (out_precision && e->precision) {
				for (const auto& pt : e->precision(points)) {
					out_precision << w << ',' << csv_field(e->name) << ',' << fmt("%.2f", pt.log2v) << ',' << fmt("%.3f", pt.digits) << '\n';
				}
			}
		}

		// the 4-bit class: every encoding, every result
		bool tabulated = false;
		for (const auto* e : selected) {
			if (!e->table) continue;
			tabulated = true;
			const auto rows = e->table();
			unsigned cr[kNrFns] = {}, defined[kNrFns] = {};
			const int fpow = static_cast<int>(Fn::Pow);
			for (const auto& r : rows) {
				for (int f = 0; f < kNrFns; ++f) if (f != fpow && r.cell[f].defined) { ++defined[f]; if (r.cell[f].correctly_rounded) ++cr[f]; }
				for (const auto& c : r.pow) if (c.defined) { ++defined[fpow]; if (c.correctly_rounded) ++cr[fpow]; }
			}
			// only the functions --fn selected, in the order given
			std::string counts, of, header = "| encoding | value |", rule = "|---|---|";
			bool with_pow = false;
			for (Fn fn : fns) {
				const int f = static_cast<int>(fn);
				const std::string sep = counts.empty() ? "" : ", ";
				counts += sep + fn_name(fn) + " " + std::to_string(cr[f]) + "/" + std::to_string(defined[f]);
				of += sep + fn_name(fn) + " " + std::to_string(cr[f]) + " of " + std::to_string(defined[f]);
				if (binary(fn)) { with_pow = true; continue; }   // pow has a table of its own, below
				header += std::string(" ") + fn_name(fn) + " |";
				rule += "---|";
			}
			std::cout << e->name << ": correctly rounded " << counts << '\n';
			if (out_table) {
				out_table << "\n#### `" << e->name << "`\n\n" << "correctly rounded: " << of << "\n\n" << header << '\n' << rule << '\n';
				for (const auto& r : rows) {
					out_table << "| `" << r.bits << "` | " << r.value << " |";
					for (Fn fn : fns) if (!binary(fn)) out_table << ' ' << table_cell(r.cell[static_cast<int>(fn)]) << " |";
					out_table << '\n';
				}
				if (with_pow) {
					// x > 0 a row, each finite y a column: the encodings that hold neither are left out
					std::vector<std::size_t> cols;
					for (std::size_t j = 0; j < rows.size(); ++j) {
						bool any = false;
						for (const auto& r : rows) if (r.pow.size() > j && r.pow[j].defined) any = true;
						if (any) cols.push_back(j);
					}
					out_table << "\n`pow(x, y)`, x the row and y the column:\n\n| x \\ y |";
					for (std::size_t j : cols) out_table << ' ' << rows[j].value << " |";
					out_table << "\n|---|";
					for (std::size_t k = 0; k < cols.size(); ++k) out_table << "---|";
					out_table << '\n';
					for (const auto& r : rows) {
						bool any = false;
						for (const auto& c : r.pow) if (c.defined) any = true;
						if (!any) continue;
						out_table << "| " << r.value << " |";
						for (std::size_t j : cols) out_table << ' ' << table_cell(r.pow[j]) << " |";
						out_table << '\n';
					}
				}
			}
		}
		if (tabulated) continue;

		for (Fn fn : fns) {
			std::cout << "\n" << w << "-bit " << fn_name(fn) << '\n';
			std::printf("%-16s %-18s %5s %11s %6s %6s %6s %6s %9s %9s %6s %7s %s\n",
				"family", "type", "bits", "evals/s", "worst", "median", "mean", "cap", "ulp:max", "ulp:med", "CR", "range", "notes");
			for (const auto* e : selected) {
				const Row r = e->run(fn, cfg);
				std::string notes = r.kind_note;
				auto note = [&](const std::string& n) { if (!notes.empty()) notes += "; "; notes += n; };
				if (r.nonfinite) note(std::to_string(r.nonfinite) + " non-finite results");
				if (r.inexact_inputs) note(std::to_string(r.inexact_inputs) + " inexact conversions");
				if (r.samples == 0) note("no inputs in the domain");
				else if (r.samples < r.requested) note(std::to_string(r.samples) + " of " + std::to_string(r.requested) + " inputs in the domain");
				const double decades = (r.range_hi - r.range_lo) * kLog10_2;
				std::printf("%-16s %-18s %5d %11.4g %6.2f %6.2f %6.2f %6.2f %9s %9s %6s %7.1f %s\n",
					r.family.c_str(), r.type.c_str(), r.precision_bits, r.evals_per_s, r.worst, r.median, r.mean, r.cap,
					fmt_ulps(r.worst_ulps).c_str(), fmt_ulps(r.median_ulps).c_str(),
					r.correctly_rounded < 0 ? "-" : fmt("%.3f", r.correctly_rounded).c_str(), decades, notes.c_str());
				std::fflush(stdout);
				if (out_csv) {
					out_csv << w << ',' << csv_field(r.family) << ',' << csv_field(r.type) << ',' << fn_name(fn) << ','
					        << r.precision_bits << ',' << fmt("%.4f", r.range_lo) << ',' << fmt("%.4f", r.range_hi) << ','
					        << fmt("%.4f", lo) << ',' << fmt("%.4f", hi) << ',' << r.samples << ','
					        << fmt("%.6g", r.evals_per_s) << ',' << fmt("%.3f", r.worst) << ',' << fmt("%.3f", r.median) << ','
					        << fmt("%.3f", r.mean) << ',' << fmt("%.3f", r.cap) << ',' << fmt_ulps(r.worst_ulps) << ','
					        << fmt_ulps(r.median_ulps) << ',' << fmt_ulps(r.mean_ulps) << ','
					        << (r.correctly_rounded < 0 ? std::string() : fmt("%.4f", r.correctly_rounded)) << ','
					        << r.nonfinite << ',' << r.inexact_inputs << ',' << csv_field(cc) << ',' << csv_field(flags) << ','
					        << csv_field(mach) << '\n';
				}
				if (out_curves && !r.points.empty()) {
					// exp and exp2 are binned on x over their domain, pow on log2 x^y, the others on
					// log2 |x|, which for atan, tanh and erf stops where the result saturates at the
					// class width
					const bool linear = exponential(fn);
					const double scale = (fn == Fn::Exp) ? kLn2 : 1.0;
					const double top = saturating(fn) ? std::min(hi, saturation_log2(fn, static_cast<int>(w))) : hi;
					const double a = linear ? lo * scale : lo, b = linear ? hi * scale : top;
					struct Bin { unsigned n{ 0 }; double worst{ std::numeric_limits<double>::infinity() }, sum{ 0 }, worst_ulps{ 0 }; };
					std::vector<Bin> bin(bins);
					for (const auto& p : r.points) {
						const double c = linear ? p.x : (binary(fn) ? p.log2r : p.log2x);
						long k = static_cast<long>(std::floor((c - a) / (b - a) * bins));
						k = std::clamp(k, 0L, static_cast<long>(bins) - 1);
						Bin& bk = bin[static_cast<std::size_t>(k)];
						++bk.n;
						bk.worst = std::min(bk.worst, p.digits);
						bk.sum += p.digits;
						bk.worst_ulps = std::max(bk.worst_ulps, p.ulps);
					}
					for (unsigned k = 0; k < bins; ++k) {
						if (bin[k].n == 0) continue;
						const double l = a + (b - a) * k / bins, h = a + (b - a) * (k + 1) / bins;
						out_curves << w << ',' << csv_field(r.type) << ',' << fn_name(fn) << ','
						           << fmt("%.3f", l) << ',' << fmt("%.3f", h) << ',' << bin[k].n << ',' << fmt("%.3f", bin[k].worst) << ','
						           << fmt("%.3f", bin[k].sum / bin[k].n) << ',' << fmt_ulps(bin[k].worst_ulps) << '\n';
					}
				}
			}
		}
	}

	for (std::ofstream* o : { &out_csv, &out_curves, &out_precision, &out_table }) {
		if (o->is_open()) {
			o->flush();
			if (!*o) { std::cerr << "writing an output file failed\n"; return EXIT_FAILURE; }
		}
	}
	return EXIT_SUCCESS;
}
catch (const std::exception& e) {
	std::cerr << "caught exception: " << e.what() << '\n';
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "caught unknown exception\n";
	return EXIT_FAILURE;
}
