#pragma once
// type_advisor.hpp: recommend optimal number types for mixed-precision algorithms
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project.
//
// The type_advisor recommends appropriate Universal number types based on:
//   - Observed value ranges (from range_analyzer)
//   - Required accuracy (relative error tolerance)
//   - Energy budget constraints
//   - Special value handling requirements
//
// Usage:
//   #include <universal/utility/type_advisor.hpp>
//
//   using namespace sw::universal;
//
//   // Analyze your data first
//   range_analyzer<double> analyzer;
//   for (auto v : data) analyzer.observe(v);
//
//   // Get type recommendations
//   TypeAdvisor advisor;
//   auto recommendations = advisor.recommend(analyzer, 1e-3);  // 0.1% accuracy
//
//   for (const auto& rec : recommendations) {
//       std::cout << rec.type_name << ": " << rec.rationale << "\n";
//   }

#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>

#include <cstdint>
#include "range_analyzer.hpp"
// the types in the advisor's table: their numeric_limits give its ranges and epsilons (#2203)
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/lns/lns.hpp>

namespace sw { namespace universal {

/// Characteristics of a number system type
struct TypeCharacteristics {
    std::string name;           // Type name (e.g., "posit<32,2>")
    std::string family;         // Type family (posit, cfloat, fixpnt, lns)
    int total_bits;             // Total bit width
    int exponent_bits;          // Exponent/regime bits
    int fraction_bits;          // Fraction/mantissa bits
    double max_value;           // Maximum representable value
    double min_positive;        // Minimum positive value
    double epsilon;             // Machine epsilon (relative precision)
    double energy_per_fma;      // Energy per FMA in picojoules (estimate)
    bool has_subnormals;        // Supports gradual underflow
    bool has_inf;               // Has infinity representation
    bool has_nan;               // Has NaN representation
    double min_subnormal;       // Smallest positive value, denorm_min when the type has subnormals, else min_positive
};

/// A single type recommendation with rationale
struct TypeRecommendation {
    TypeCharacteristics type;
    double suitability_score;   // 0-100, higher is better
    std::string rationale;      // Why this type is recommended
    bool meets_accuracy;        // Meets accuracy requirement
    bool meets_range;           // Covers required dynamic range
    double estimated_energy;    // Relative energy (1.0 = FP32 baseline)
};

/// Accuracy requirement specification
struct AccuracyRequirement {
    double relative_error;      // Maximum acceptable relative error
    double absolute_error;      // Maximum acceptable absolute error (0 = ignore)
    bool require_exact_zero;    // Must represent zero exactly
    bool require_inf;           // Must handle infinity
    bool require_nan;           // Must handle NaN

    AccuracyRequirement(double rel_err = 1e-3)
        : relative_error(rel_err), absolute_error(0.0),
          require_exact_zero(true), require_inf(false), require_nan(false) {}
};

/// Type advisor for mixed-precision algorithm design
class TypeAdvisor {
public:
    TypeAdvisor() {
        initializeTypeDatabase();
    }

    /// Get all known type characteristics
    const std::vector<TypeCharacteristics>& knownTypes() const {
        return types_;
    }

    /// Recommend types based on range analysis and accuracy requirements
    template<typename NumberSystem>
    std::vector<TypeRecommendation> recommend(
            const range_analyzer<NumberSystem>& analyzer,
            const AccuracyRequirement& accuracy = AccuracyRequirement()) const {

        std::vector<TypeRecommendation> recommendations;
        const auto& stats = analyzer.statistics();

        // Extract requirements from analyzer
        // the largest magnitude, not |maxValue()|: data in {-1e10, -1} has maxValue() -1, and half
        // met its range (#2260)
        double required_max = std::abs(static_cast<double>(analyzer.maxAbsValue()));
        double required_min_abs = static_cast<double>(analyzer.minAbsValue());
        int scale_span = analyzer.scaleRange();
        bool needs_subnormals = (stats.denormals > 0);
        bool has_special = (stats.infinities > 0 || stats.nans > 0);
        (void)required_max;  // Used in evaluateRange via type loop
        (void)required_min_abs;
        (void)scale_span;

        // Evaluate each type
        for (const auto& type : types_) {
            TypeRecommendation rec;
            rec.type = type;
            rec.meets_range = evaluateRange(type, required_max, required_min_abs, scale_span);
            rec.meets_accuracy = evaluateAccuracy(type, accuracy);
            rec.estimated_energy = type.energy_per_fma / 1.5;  // Normalize to FP32

            // Calculate suitability score
            rec.suitability_score = calculateScore(type, analyzer, accuracy,
                                                    needs_subnormals, has_special);

            // Generate rationale
            rec.rationale = generateRationale(type, rec, accuracy, scale_span,
                                               needs_subnormals, has_special);

            recommendations.push_back(rec);
        }

        // Sort by suitability score (highest first)
        std::sort(recommendations.begin(), recommendations.end(),
                  [](const TypeRecommendation& a, const TypeRecommendation& b) {
                      return a.suitability_score > b.suitability_score;
                  });

        return recommendations;
    }

    /// Recommend types with simple relative error requirement
    template<typename NumberSystem>
    std::vector<TypeRecommendation> recommend(
            const range_analyzer<NumberSystem>& analyzer,
            double relative_error) const {
        AccuracyRequirement acc(relative_error);
        return recommend(analyzer, acc);
    }

    /// Get the top recommendation
    template<typename NumberSystem>
    TypeRecommendation bestType(
            const range_analyzer<NumberSystem>& analyzer,
            const AccuracyRequirement& accuracy = AccuracyRequirement()) const {
        auto recs = recommend(analyzer, accuracy);
        if (recs.empty()) {
            TypeRecommendation empty;
            empty.type.name = "No suitable type found";
            empty.suitability_score = 0;
            empty.rationale = "";
            empty.meets_accuracy = false;
            empty.meets_range = false;
            empty.estimated_energy = 0.0;
            return empty;
        }
        return recs[0];
    }

    /// Recommend a type based on required number of significant bits and value range
    /// This is the bridge from POP analysis to type selection
    TypeRecommendation recommendForNsb(int nsb, double lo, double hi) const {
        double rel_err = std::pow(2.0, -nsb);
        double abs_max = std::max(std::abs(lo), std::abs(hi));
        double abs_min = (lo <= 0.0 && hi >= 0.0) ? 0.0 : std::min(std::abs(lo), std::abs(hi));

        AccuracyRequirement acc(rel_err);

        TypeRecommendation best;
        best.suitability_score = -1.0;

        for (const auto& type : types_) {
            TypeRecommendation rec;
            rec.type = type;
            rec.meets_range = evaluateRange(type, abs_max, abs_min, 0);
            rec.meets_accuracy = (type.fraction_bits >= nsb);
            rec.estimated_energy = type.energy_per_fma / 1.5;

            // Score: prefer smallest type that meets requirements
            double score = 0.0;
            if (rec.meets_range) score += 40.0;
            if (rec.meets_accuracy) score += 40.0;
            // Prefer smaller bit widths
            score += std::max(0.0, 20.0 - type.total_bits * 0.25);
            rec.suitability_score = score;
            rec.rationale = rec.meets_accuracy && rec.meets_range
                ? "Meets " + std::to_string(nsb) + "-bit requirement"
                : "Insufficient precision or range";

            if (rec.meets_accuracy && rec.meets_range && rec.suitability_score > best.suitability_score) {
                best = rec;
            }
        }

        // If nothing meets requirements, return the largest type available
        if (best.suitability_score < 0 && !types_.empty()) {
            auto it = std::max_element(
                types_.begin(), types_.end(),
                [](const TypeCharacteristics& a, const TypeCharacteristics& b) {
                    if (a.total_bits != b.total_bits) return a.total_bits < b.total_bits;
                    return a.max_value < b.max_value;
                });
            best.type = *it;
            best.suitability_score = 0;
            best.meets_accuracy = false;
            best.meets_range = false;
            best.rationale = "No type satisfies both range and " + std::to_string(nsb) + "-bit requirement";
            best.estimated_energy = best.type.energy_per_fma / 1.5;
        }

        return best;
    }

    /// Print recommendations report
    template<typename NumberSystem>
    void report(std::ostream& ostr,
                const range_analyzer<NumberSystem>& analyzer,
                const AccuracyRequirement& accuracy = AccuracyRequirement()) const {

        auto recs = recommend(analyzer, accuracy);

        ostr << "Type Advisor Recommendations\n";
        ostr << std::string(60, '=') << "\n\n";

        ostr << "Requirements:\n";
        ostr << std::scientific << std::setprecision(1);
        ostr << "  Relative error: <" << accuracy.relative_error << "\n";
        ostr << "  Scale span:     " << analyzer.scaleRange() << " decades\n";
        ostr << "  Subnormals:     " << (analyzer.statistics().denormals > 0 ? "needed" : "not needed") << "\n\n";

        ostr << std::fixed << std::setprecision(1);
        ostr << std::left << std::setw(20) << "Type"
             << std::right << std::setw(8) << "Score"
             << std::setw(8) << "Range"
             << std::setw(8) << "Acc"
             << std::setw(10) << "Energy"
             << "  Rationale\n";
        ostr << std::string(80, '-') << "\n";

        int shown = 0;
        for (const auto& rec : recs) {
            if (shown++ >= 10) break;  // Show top 10

            ostr << std::left << std::setw(20) << rec.type.name
                 << std::right << std::setw(7) << rec.suitability_score << "%"
                 << std::setw(8) << (rec.meets_range ? "OK" : "NO")
                 << std::setw(8) << (rec.meets_accuracy ? "OK" : "NO")
                 << std::setw(9) << rec.estimated_energy << "x"
                 << "  " << rec.rationale << "\n";
        }

        ostr << "\nBest recommendation: " << recs[0].type.name << "\n";
    }

private:
    std::vector<TypeCharacteristics> types_;

    // One row of the table: max, min positive and epsilon come from T's numeric_limits, the
    // rest describes the encoding. The values used to be typed in by hand, and five rows
    // disagreed with the types (posit<32,2> max 7.2e34 for 1.33e36, posit<64,3> 1e72 for 2.0e149,
    // posit<8,0> epsilon 0.125 for 0.03125, lns<16,8> 3.4e38 for 1.84e19, #2203). A range past
    // double's (lns<32,16>) is clamped to double's: the advisor compares in double.
    template<typename T>
    static TypeCharacteristics characterize(const std::string& name, const std::string& family, int total_bits,
                                            int exponent_bits, int fraction_bits, double energy_per_fma,
                                            bool has_subnormals, bool has_inf, bool has_nan) {
        using L = std::numeric_limits<T>;
        double maxv = static_cast<double>(L::max());
        double minv = static_cast<double>(L::min());
        if (!(maxv <= std::numeric_limits<double>::max())) maxv = std::numeric_limits<double>::max();
        if (!(minv > 0.0)) minv = std::numeric_limits<double>::min();
        double subv = has_subnormals ? static_cast<double>(L::denorm_min()) : minv;
        if (!(subv > 0.0) || subv > minv) subv = minv;
        return { name, family, total_bits, exponent_bits, fraction_bits, maxv, minv, static_cast<double>(L::epsilon()),
                 energy_per_fma, has_subnormals, has_inf, has_nan, subv };
    }

    void initializeTypeDatabase() {
        // IEEE-754 types (cfloat<n,e,bt,subnormals,supernormals,saturating>)
        types_.push_back(characterize<cfloat<16, 5, std::uint16_t, true, false, false>>("half (cfloat<16,5>)", "cfloat", 16, 5, 10, 0.47, true, true, true));
        types_.push_back(characterize<cfloat<16, 8, std::uint16_t, true, false, false>>("bfloat16 (cfloat<16,8>)", "cfloat", 16, 8, 7, 0.47, true, true, true));
        types_.push_back(characterize<float>("float (cfloat<32,8>)", "cfloat", 32, 8, 23, 1.5, true, true, true));
        types_.push_back(characterize<double>("double (cfloat<64,11>)", "cfloat", 64, 11, 52, 5.3, true, true, true));

        // Posit types (no inf/nan, but excellent dynamic range)
        types_.push_back(characterize<posit<8, 0>>("posit<8,0>", "posit", 8, 2, 5, 0.1, false, false, false));
        types_.push_back(characterize<posit<16, 1>>("posit<16,1>", "posit", 16, 3, 12, 0.22, false, false, false));
        types_.push_back(characterize<posit<32, 2>>("posit<32,2>", "posit", 32, 4, 27, 0.75, false, false, false));
        types_.push_back(characterize<posit<64, 3>>("posit<64,3>", "posit", 64, 5, 58, 2.6, false, false, false));

        // Fixed-point (very narrow range, high precision within range)
        types_.push_back(characterize<fixpnt<16, 8>>("fixpnt<16,8>", "fixpnt", 16, 0, 8, 0.15, false, false, false));
        types_.push_back(characterize<fixpnt<32, 16>>("fixpnt<32,16>", "fixpnt", 32, 0, 16, 0.5, false, false, false));

        // LNS (logarithmic - excellent for multiply-heavy workloads)
        types_.push_back(characterize<lns<16, 8>>("lns<16,8>", "lns", 16, 8, 7, 0.3, false, true, false));
        types_.push_back(characterize<lns<32, 16>>("lns<32,16>", "lns", 32, 16, 15, 1.0, false, true, false));
    }

    bool evaluateRange(const TypeCharacteristics& type,
                       double required_max, double required_min_abs,
                       int scale_span) const {
        if (required_max > type.max_value) return false;
        if (required_min_abs > 0 && required_min_abs < type.min_positive) {
            // Need subnormals or the value will underflow, and subnormals reach only denorm_min:
            // 1e-50 passed for half and bfloat16 because they have subnormals (#2260)
            if (!type.has_subnormals) return false;
            if (required_min_abs < type.min_subnormal) return false;
        }
        return true;
    }

    bool evaluateAccuracy(const TypeCharacteristics& type,
                          const AccuracyRequirement& accuracy) const {
        // Epsilon represents the relative precision
        return type.epsilon <= accuracy.relative_error;
    }

    template<typename NumberSystem>
    double calculateScore(const TypeCharacteristics& type,
                          const range_analyzer<NumberSystem>& analyzer,
                          const AccuracyRequirement& accuracy,
                          bool needs_subnormals, bool has_special) const {

        double score = 50.0;  // Base score

        // Range coverage (0-25 points)
        double max_val = std::abs(static_cast<double>(analyzer.maxAbsValue()));
        double min_abs = static_cast<double>(analyzer.minAbsValue());
        if (max_val <= type.max_value && min_abs >= type.min_positive) {
            score += 25.0;
        } else if (max_val <= type.max_value) {
            score += 15.0;  // Partial credit
        }

        // Accuracy (0-25 points)
        if (type.epsilon <= accuracy.relative_error) {
            score += 25.0;
        } else if (type.epsilon <= accuracy.relative_error * 10) {
            score += 10.0;  // Close enough for some applications
        }

        // Energy efficiency (0-20 points)
        // Lower energy = higher score
        double energy_ratio = type.energy_per_fma / 1.5;  // Relative to FP32
        if (energy_ratio < 0.2) score += 20.0;
        else if (energy_ratio < 0.5) score += 15.0;
        else if (energy_ratio < 1.0) score += 10.0;
        else if (energy_ratio < 2.0) score += 5.0;

        // Bit width efficiency (0-10 points)
        // Smaller = better (assuming requirements are met)
        if (type.total_bits <= 8) score += 10.0;
        else if (type.total_bits <= 16) score += 7.0;
        else if (type.total_bits <= 32) score += 4.0;

        // Penalties
        if (needs_subnormals && !type.has_subnormals) score -= 20.0;
        if (has_special && accuracy.require_inf && !type.has_inf) score -= 15.0;
        if (has_special && accuracy.require_nan && !type.has_nan) score -= 15.0;

        return std::max(0.0, std::min(100.0, score));
    }

    std::string generateRationale(const TypeCharacteristics& type,
                                   const TypeRecommendation& rec,
                                   const AccuracyRequirement& accuracy,
                                   int scale_span,
                                   bool needs_subnormals, bool has_special) const {
        std::stringstream ss;

        if (!rec.meets_range) {
            ss << "Range insufficient";
        } else if (!rec.meets_accuracy) {
            ss << "Accuracy insufficient (eps=" << type.epsilon << ")";
        } else if (type.family == "posit" && !has_special) {
            ss << "Excellent for numerical algorithms";
        } else if (type.family == "cfloat" && type.total_bits == 16) {
            ss << "Good balance of range/precision";
        } else if (type.family == "fixpnt" && scale_span <= 4) {
            ss << "Ideal for narrow-range data";
        } else if (type.family == "lns") {
            ss << "Efficient for multiply-heavy code";
        } else {
            ss << "Meets requirements";
        }

        return ss.str();
    }
};

}} // namespace sw::universal
