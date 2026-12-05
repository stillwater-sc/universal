// mathlib.cpp: performance and accuracy of sqrt, exp and log across the number systems (#2164)
//
// Usage: accuracy_mathlib [options]
//   --type <text>     only the types whose name contains <text> (repeatable)
//   --family <text>   only the families whose name contains <text> (repeatable)
//   --fn <name>       only sqrt, exp or log (repeatable)
//   --samples <n>     inputs drawn uniformly in exponent (default 256)
//   --hard <n>        inputs drawn near the hard cases (default 64)
//   --reps <n>        timing repeats, the median is reported (default 5)
//   --csv <file>      also write the rows as CSV
//   --specials        also report what the special values produce
//   --list            list the types and exit
//
// A row is (type, function, evaluations/s, digits of accuracy). Digits are -log10 of the
// relative error against a reference in efloat at the type's precision plus at least 128
// bits; a result exact to the reference scores the type's cap, (precision + 1) * log10(2).
// See mathlib_benchmark.hpp for how inputs are drawn and how values reach the reference.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
#include "mathlib_benchmark.hpp"

namespace sw { namespace universal { namespace mathlib_benchmark {
	void register_native_fixpnt();
	void register_cfloat();
	void register_posit();
	void register_takum();
	void register_lns();
	void register_efloat();
	void register_multidouble();
	void register_ereal();
	void register_dfloat();
	void register_hfloat();
}}}

// the build's flags, which CMake writes into a generated header; a direct compile reports "unknown"
#if __has_include("mathlib_flags.hpp")
#include "mathlib_flags.hpp"
#endif
#ifndef MATHLIB_BENCHMARK_FLAGS
#define MATHLIB_BENCHMARK_FLAGS "unknown"
#endif

namespace {

	using namespace sw::universal::mathlib_benchmark;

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
		char buf[32];
		std::snprintf(buf, sizeof(buf), f, v);
		return buf;
	}

	// a count: digits only, and it fits an unsigned
	unsigned count(const std::string& option, const std::string& text) {
		if (text.empty() || text.size() > 9 || text.find_first_not_of("0123456789") != std::string::npos) {
			throw std::runtime_error(option + " takes a count from 0 to 999999999, not '" + text + "'");
		}
		return static_cast<unsigned>(std::stoul(text));
	}

	int usage(const char* argv0) {
		std::cerr << "usage: " << argv0 << " [--type t]... [--family f]... [--fn sqrt|exp|log]... [--samples n] [--hard n]"
		          << " [--reps n] [--csv file] [--specials] [--list]\n";
		return EXIT_FAILURE;
	}
}

int main(int argc, char** argv)
try {
	register_native_fixpnt();
	register_cfloat();
	register_posit();
	register_takum();
	register_lns();
	register_efloat();
	register_multidouble();
	register_ereal();
	register_dfloat();
	register_hfloat();

	Config cfg;
	std::vector<std::string> types, families;
	std::vector<Fn> fns;
	std::string csv;
	bool list = false, show_specials = false;
	for (int i = 1; i < argc; ++i) {
		const std::string a = argv[i];
		auto next = [&]() -> std::string { if (i + 1 >= argc) throw std::runtime_error("missing value for " + a); return argv[++i]; };
		if (a == "--type") types.push_back(next());
		else if (a == "--family") families.push_back(next());
		else if (a == "--fn") {
			const std::string f = next();
			if (f == "sqrt") fns.push_back(Fn::Sqrt);
			else if (f == "exp") fns.push_back(Fn::Exp);
			else if (f == "log") fns.push_back(Fn::Log);
			else return usage(argv[0]);
		}
		else if (a == "--samples") cfg.uniform = count(a, next());
		else if (a == "--hard") cfg.hard = count(a, next());
		else if (a == "--reps") cfg.reps = count(a, next());
		else if (a == "--csv") csv = next();
		else if (a == "--specials") show_specials = true;
		else if (a == "--list") list = true;
		else return usage(argv[0]);
	}
	if (fns.empty()) fns = { Fn::Sqrt, Fn::Exp, Fn::Log };

	std::vector<const Entry*> selected;
	for (const auto& e : registry()) {
		if (matches(e.name, types) && matches(e.family, families)) selected.push_back(&e);
	}
	if (list) {
		for (const auto* e : selected) std::cout << e->family << " : " << e->name << '\n';
		for (const auto& s : skipped()) {
			if (matches(s.name, types) && matches(s.family, families)) std::cout << s.family << " : " << s.name << "  (skipped: " << s.reason << ")\n";
		}
		return EXIT_SUCCESS;
	}

	const std::string cc = compiler(), flags = MATHLIB_BENCHMARK_FLAGS, mach = machine();
	std::cout << "mathlib benchmark (#2164): sqrt, exp, log\n"
	          << "compiler : " << cc << '\n'
	          << "flags    : " << flags << '\n'
	          << "machine  : " << mach << '\n'
	          << "inputs   : " << cfg.uniform << " uniform in exponent + " << cfg.hard << " near the hard cases, seed " << cfg.seed << '\n'
	          << "digits   : -log10(relative error) against efloat at precision + 128 bits or more; cap = (precision + 1) * log10(2)\n"
	          << "CR       : fraction of results no neighbouring encoding beats; '-' where the type defines no correct rounding\n";
	for (const auto& s : skipped()) {
		if (matches(s.name, types) && matches(s.family, families)) std::cout << "skipped  : " << s.name << ": " << s.reason << '\n';
	}

	std::ofstream out;
	if (!csv.empty()) {
		out.open(csv);
		if (!out) { std::cerr << "cannot write " << csv << '\n'; return EXIT_FAILURE; }
		out << "family,type,function,precision_bits,samples,evals_per_s,worst_digits,median_digits,mean_digits,cap_digits,"
		       "correctly_rounded,nonfinite,inexact_conversions,compiler,flags,machine\n";
	}

	for (Fn fn : fns) {
		std::cout << "\n" << fn_name(fn) << '\n';
		std::printf("%-18s %-16s %6s %13s %7s %7s %7s %7s %6s %s\n",
			"family", "type", "bits", "evals/s", "worst", "median", "mean", "cap", "CR", "notes");
		for (const auto* e : selected) {
			const Row r = e->run(fn, cfg);
			std::string notes = r.kind_note;
			auto note = [&](const std::string& n) { if (!notes.empty()) notes += "; "; notes += n; };
			if (r.nonfinite) note(std::to_string(r.nonfinite) + " non-finite results");
			if (r.inexact_inputs) note(std::to_string(r.inexact_inputs) + " inexact conversions");
			if (r.samples == 0) note("no inputs in the domain");
			else if (r.samples < r.requested) note(std::to_string(r.samples) + " of " + std::to_string(r.requested) + " inputs in the domain");
			std::printf("%-18s %-16s %6d %13.4g %7.2f %7.2f %7.2f %7.2f %6s %s\n",
				r.family.c_str(), r.type.c_str(), r.precision_bits, r.evals_per_s, r.worst, r.median, r.mean, r.cap,
				r.correctly_rounded < 0 ? "-" : fmt("%.3f", r.correctly_rounded).c_str(), notes.c_str());
			std::fflush(stdout);
			if (out) {
				out << csv_field(r.family) << ',' << csv_field(r.type) << ',' << fn_name(fn) << ',' << r.precision_bits << ','
				    << r.samples << ',' << fmt("%.6g", r.evals_per_s) << ',' << fmt("%.3f", r.worst) << ','
				    << fmt("%.3f", r.median) << ',' << fmt("%.3f", r.mean) << ',' << fmt("%.3f", r.cap) << ','
				    << (r.correctly_rounded < 0 ? std::string() : fmt("%.4f", r.correctly_rounded)) << ','
				    << r.nonfinite << ',' << r.inexact_inputs << ',' << csv_field(cc) << ',' << csv_field(flags) << ','
				    << csv_field(mach) << '\n';
			}
		}
	}

	if (out) out.flush();
	if (!csv.empty() && !out) {
		std::cerr << "writing " << csv << " failed\n";
		return EXIT_FAILURE;
	}

	if (show_specials) {
		std::cout << "\nspecial values (reported, not timed or scored)\n";
		for (const auto* e : selected) {
			const SpecialRow s = e->specials();
			std::cout << s.type << ":";
			for (const auto& [expr, result] : s.cases) std::cout << "  " << expr << "=" << result;
			std::cout << '\n';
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
