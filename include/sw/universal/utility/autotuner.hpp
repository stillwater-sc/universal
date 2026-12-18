#pragma once
// autotuner.hpp: automatic precision selection through runtime profiling
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project.
//
// Autotuning enables automatic precision selection by running a kernel
// at multiple precisions and comparing accuracy, energy, and performance.

#include <iomanip>
#include <string>
#include <vector>
#include <functional>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <type_traits>
#include <random>
#include <limits>

// Universal number types
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/dd/dd.hpp>   // the default reference type

// Energy estimation
#include <universal/utility/occurrence.hpp>
#include <universal/energy/energy.hpp>

namespace sw { namespace universal {

/// Result of tuning a single precision configuration
// Every member starts at zero: execution_time_ns was left uninitialized when timing was off,
// and the reduction path never set it (#2203).
struct TuningPoint {
    std::string precision_name{};
    unsigned bit_width{ 0 };
    double relative_error{ 0.0 };     // Max relative error vs reference
    double mean_ulp_error{ 0.0 };     // Mean error in ulps of the reference's magnitude
    double estimated_energy_factor{ 0.0 };  // Energy relative to FP32
    double estimated_bandwidth_factor{ 0.0 };  // Bandwidth relative to FP32
    double execution_time_ns{ 0.0 };  // Actual execution time (0 when not timed)
    uint64_t operations{ 0 };       // Total operations performed
    bool meets_accuracy{ false };       // Does it meet accuracy requirement?
    bool meets_energy{ false };         // Does it meet energy budget?
};

namespace detail {
    /// The error of a result in Real against a reference held in RefType (dd by default):
    /// relative error, and the error in ulps of Real at the reference's magnitude (eps * |ref|,
    /// floored at Real's smallest normal). The difference is taken in RefType: a reference
    /// rounded to double equals a correctly rounded FP64 result, so FP64 measured 0 (#2203), and
    /// the ulp error divided by epsilon alone, so it scaled with |ref|.
    template<typename Real, typename RefType>
    void measure_error(double computed, const RefType& ref, double& rel_err, bool& has_rel, double& ulp_err) {
        // a NaN result is as wrong as a result can be: its NaN error was folded with std::max,
        // which drops a NaN, so x^5 / x^5 in FP16 (inf / inf) measured 0 and met any accuracy (#2260)
        if (std::isnan(computed)) {
            has_rel = true;
            rel_err = std::numeric_limits<double>::infinity();
            ulp_err = std::numeric_limits<double>::infinity();
            return;
        }
        RefType diff = RefType(computed) - ref;
        if (diff < RefType(0)) diff = -diff;
        if (ref == RefType(0)) {
            // a zero reference has no relative scale, but a nonzero result against it is wrong:
            // {2^54, B, -2^54, -B} sums to 0 in dd and to -2^25 in float, which measured 0 error
            // and met any accuracy requirement. An exact zero stays exact.
            has_rel = true;
            rel_err = (diff == RefType(0)) ? 0.0 : std::numeric_limits<double>::infinity();
        }
        else {
            // in RefType: a long double reference of 1e-400 is 0 in double, and a double
            // magnitude test skipped it, so FP64's result of 0 measured no error
            has_rel = true;
            rel_err = static_cast<double>(diff / (ref < RefType(0) ? -ref : ref));
        }
        // the ulp ratio in RefType too, narrowing only the ratio: a long double difference of
        // 2^-1075 is 0 in double, and FP64's 0 against it measured 0 ulps, not 0.5
        const double eps = static_cast<double>(std::numeric_limits<Real>::epsilon());
        if (!(eps > 0.0)) { ulp_err = 0.0; return; }
        RefType mag = (ref < RefType(0)) ? -ref : ref;
        const RefType floorMag = RefType(static_cast<double>(std::numeric_limits<Real>::min()));
        if (floorMag > RefType(0) && mag < floorMag) mag = floorMag;
        if (!(mag > RefType(0))) mag = RefType(std::numeric_limits<double>::min());
        ulp_err = static_cast<double>(diff / (RefType(eps) * mag));
    }
}

/// Complete result of autotuning a kernel
struct AutotuneResult {
    std::string kernel_name;
    std::vector<TuningPoint> all_points;
    TuningPoint best_accuracy;      // Best accuracy regardless of energy
    TuningPoint best_energy;        // Best energy that meets accuracy
    TuningPoint recommended;        // Overall recommendation
    double accuracy_requirement;
    double energy_budget;           // Max energy factor vs FP32

    void report(std::ostream& ostr) const {
        ostr << "Autotuning Results: " << kernel_name << "\n";
        ostr << std::string(70, '=') << "\n\n";

        ostr << "Accuracy requirement: " << std::scientific << std::setprecision(1)
             << accuracy_requirement << "\n";
        ostr << "Energy budget: " << std::fixed << std::setprecision(2)
             << (energy_budget * 100) << "% of FP32\n\n";

        ostr << std::left << std::setw(18) << "Precision"
             << std::right << std::setw(8) << "Bits"
             << std::setw(12) << "RelError"
             << std::setw(12) << "ULP"
             << std::setw(10) << "Energy"
             << std::setw(10) << "BW"
             << std::setw(8) << "Acc"
             << std::setw(8) << "Eng" << "\n";
        ostr << std::string(70, '-') << "\n";

        for (const auto& pt : all_points) {
            ostr << std::left << std::setw(18) << pt.precision_name
                 << std::right << std::setw(8) << pt.bit_width
                 << std::scientific << std::setprecision(1) << std::setw(12) << pt.relative_error
                 << std::fixed << std::setprecision(2) << std::setw(12) << pt.mean_ulp_error
                 << std::setw(9) << pt.estimated_energy_factor << "x"
                 << std::setw(9) << pt.estimated_bandwidth_factor << "x"
                 << std::setw(8) << (pt.meets_accuracy ? "YES" : "-")
                 << std::setw(8) << (pt.meets_energy ? "YES" : "-") << "\n";
        }

        ostr << std::string(70, '-') << "\n\n";
        ostr << "Recommendations:\n";
        ostr << "  Best accuracy:  " << best_accuracy.precision_name
             << " (error=" << std::scientific << best_accuracy.relative_error << ")\n";
        ostr << "  Best energy:    " << best_energy.precision_name
             << " (energy=" << std::fixed << std::setprecision(2)
             << best_energy.estimated_energy_factor << "x)\n";
        ostr << "  * Recommended:  " << recommended.precision_name
             << " (error=" << std::scientific << recommended.relative_error
             << ", energy=" << std::fixed << recommended.estimated_energy_factor << "x)\n";
    }
};

/// Autotuner for precision selection
class Autotuner {
public:
    /// Default constructor with reasonable defaults
    Autotuner()
        : accuracy_req_(1e-4)
        , energy_budget_(0.5)
        , enable_timing_(true)
        , iterations_(100) {}

    /// Set accuracy requirement (max relative error)
    Autotuner& setAccuracyRequirement(double acc) { accuracy_req_ = acc; return *this; }

    /// Set energy budget (factor vs FP32, e.g., 0.5 = 50% of FP32 energy)
    Autotuner& setEnergyBudget(double budget) { energy_budget_ = budget; return *this; }

    /// Enable/disable timing measurements
    Autotuner& enableTiming(bool enable) { enable_timing_ = enable; return *this; }

    /// Set number of iterations for timing
    Autotuner& setIterations(size_t iters) { iterations_ = iters; return *this; }

    /// Tune a unary function (e.g., sqrt, sin, exp)
    /// Reference is computed in ReferenceType (dd by default)
    template<typename ReferenceType = dd, typename Func>
    AutotuneResult tuneUnaryFunction(const std::string& name, Func&& func,
                                      const std::vector<double>& test_inputs) {
        AutotuneResult result;
        result.kernel_name = name;
        result.accuracy_requirement = accuracy_req_;
        result.energy_budget = energy_budget_;

        // The reference is computed in ReferenceType, dd by default, and kept in it: in double
        // it was the FP64 row's own computation, so FP64 always measured 0 error (#2203).
        // Pass a ReferenceType your kernel supports, e.g. tuneUnaryFunction<long double>(...).
        std::vector<ReferenceType> reference(test_inputs.size());
        for (size_t i = 0; i < test_inputs.size(); ++i) {
            reference[i] = func(static_cast<ReferenceType>(test_inputs[i]));
        }

        // Test each precision
        testPrecision<double>(result, "FP64", 64, func, test_inputs, reference);
        testPrecision<float>(result, "FP32", 32, func, test_inputs, reference);
        testPrecision<half>(result, "FP16", 16, func, test_inputs, reference);
        testPrecision<posit<32,2>>(result, "posit<32,2>", 32, func, test_inputs, reference);
        testPrecision<posit<16,1>>(result, "posit<16,1>", 16, func, test_inputs, reference);
        testPrecision<posit<8,0>>(result, "posit<8,0>", 8, func, test_inputs, reference);

        // Find best configurations
        selectBest(result);
        return result;
    }

    /// Tune a binary function (e.g., add, multiply, pow)
    template<typename ReferenceType = dd, typename Func>
    AutotuneResult tuneBinaryFunction(const std::string& name, Func&& func,
                                       const std::vector<std::pair<double, double>>& test_inputs) {
        AutotuneResult result;
        result.kernel_name = name;
        result.accuracy_requirement = accuracy_req_;
        result.energy_budget = energy_budget_;

        // The reference is computed in ReferenceType, dd by default, and kept in it: in double
        // it was the FP64 row's own computation, so FP64 always measured 0 error (#2203).
        // Pass a ReferenceType your kernel supports, e.g. tuneUnaryFunction<long double>(...).
        std::vector<ReferenceType> reference(test_inputs.size());
        for (size_t i = 0; i < test_inputs.size(); ++i) {
            reference[i] = func(static_cast<ReferenceType>(test_inputs[i].first),
                                static_cast<ReferenceType>(test_inputs[i].second));
        }

        // Test each precision
        testBinaryPrecision<double>(result, "FP64", 64, func, test_inputs, reference);
        testBinaryPrecision<float>(result, "FP32", 32, func, test_inputs, reference);
        testBinaryPrecision<half>(result, "FP16", 16, func, test_inputs, reference);
        testBinaryPrecision<posit<32,2>>(result, "posit<32,2>", 32, func, test_inputs, reference);
        testBinaryPrecision<posit<16,1>>(result, "posit<16,1>", 16, func, test_inputs, reference);
        testBinaryPrecision<posit<8,0>>(result, "posit<8,0>", 8, func, test_inputs, reference);

        // Find best configurations
        selectBest(result);
        return result;
    }

    /// Tune a reduction function (e.g., dot product, sum)
    template<typename ReferenceType = dd, typename Func>
    AutotuneResult tuneReduction(const std::string& name, Func&& func,
                                  const std::vector<std::vector<double>>& test_vectors) {
        AutotuneResult result;
        result.kernel_name = name;
        result.accuracy_requirement = accuracy_req_;
        result.energy_budget = energy_budget_;

        // The reference is computed in ReferenceType, dd by default, and kept in it: in double
        // it was the FP64 row's own computation, so FP64 always measured 0 error (#2203).
        // Pass a ReferenceType your kernel supports, e.g. tuneUnaryFunction<long double>(...).
        std::vector<ReferenceType> reference(test_vectors.size());
        for (size_t i = 0; i < test_vectors.size(); ++i) {
            std::vector<ReferenceType> wide(test_vectors[i].size());
            for (size_t j = 0; j < test_vectors[i].size(); ++j) wide[j] = static_cast<ReferenceType>(test_vectors[i][j]);
            reference[i] = func(wide);
        }

        // Test each precision
        testReductionPrecision<double>(result, "FP64", 64, func, test_vectors, reference);
        testReductionPrecision<float>(result, "FP32", 32, func, test_vectors, reference);
        testReductionPrecision<half>(result, "FP16", 16, func, test_vectors, reference);
        testReductionPrecision<posit<32,2>>(result, "posit<32,2>", 32, func, test_vectors, reference);
        testReductionPrecision<posit<16,1>>(result, "posit<16,1>", 16, func, test_vectors, reference);
        testReductionPrecision<posit<8,0>>(result, "posit<8,0>", 8, func, test_vectors, reference);

        // Find best configurations
        selectBest(result);
        return result;
    }

    /// Generate test inputs for common ranges
    static std::vector<double> generateTestInputs(double min_val, double max_val, size_t count) {
        std::vector<double> inputs(count);
        if (count == 1) { inputs[0] = min_val; return inputs; }   // count - 1 = 0 was a division by zero (#2203)
        double step = (max_val - min_val) / static_cast<double>(count - 1);
        for (size_t i = 0; i < count; ++i) {
            inputs[i] = min_val + static_cast<double>(i) * step;
        }
        return inputs;
    }

    /// Generate logarithmically spaced test inputs
    static std::vector<double> generateLogTestInputs(double min_val, double max_val, size_t count) {
        std::vector<double> inputs(count);
        double log_min = std::log10(min_val);
        double log_max = std::log10(max_val);
        if (count == 1) { inputs[0] = min_val; return inputs; }   // count - 1 = 0 was a division by zero (#2203)
        double step = (log_max - log_min) / static_cast<double>(count - 1);
        for (size_t i = 0; i < count; ++i) {
            inputs[i] = std::pow(10.0, log_min + static_cast<double>(i) * step);
        }
        return inputs;
    }

    /// Generate random test vectors for reduction
    /// Each call with the same seed produces identical output, and
    /// concurrent calls are safe because the RNG is local to the call.
    static std::vector<std::vector<double>> generateTestVectors(size_t num_vectors,
                                                                  size_t vector_size,
                                                                  double min_val = -1.0,
                                                                  double max_val = 1.0,
                                                                  uint64_t seed = 12345) {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> dist(min_val, max_val);
        std::vector<std::vector<double>> vectors(num_vectors);
        for (size_t i = 0; i < num_vectors; ++i) {
            vectors[i].resize(vector_size);
            for (size_t j = 0; j < vector_size; ++j) {
                vectors[i][j] = dist(rng);
            }
        }
        return vectors;
    }

private:
    double accuracy_req_;
    double energy_budget_;
    bool enable_timing_;
    size_t iterations_;

    /// Test a unary function at a specific precision
    template<typename Real, typename Func, typename RefType>
    void testPrecision(AutotuneResult& result, const std::string& name, unsigned bits,
                       Func&& func, const std::vector<double>& inputs,
                       const std::vector<RefType>& reference) {
        TuningPoint pt;
        pt.precision_name = name;
        pt.bit_width = bits;

        double max_rel_error = 0.0;
        double sum_ulp_error = 0.0;

        for (size_t i = 0; i < inputs.size(); ++i) {
            Real x = static_cast<Real>(inputs[i]);
            Real y = func(x);
            double computed = static_cast<double>(y);
            double rel_err = 0.0, ulp_err = 0.0;
            bool has_rel = false;
            detail::measure_error<Real>(computed, reference[i], rel_err, has_rel, ulp_err);
            if (has_rel) max_rel_error = std::max(max_rel_error, rel_err);
            sum_ulp_error += ulp_err;
        }

        pt.relative_error = max_rel_error;
        pt.mean_ulp_error = inputs.empty() ? 0.0 : sum_ulp_error / static_cast<double>(inputs.size());
        pt.operations = inputs.size();

        // Energy and bandwidth estimation
        estimateResources(pt, inputs.size());

        // Check constraints
        pt.meets_accuracy = (pt.relative_error <= accuracy_req_);
        pt.meets_energy = (pt.estimated_energy_factor <= energy_budget_);

        // Optional timing
        if (enable_timing_) {
            auto start = std::chrono::high_resolution_clock::now();
            for (size_t iter = 0; iter < iterations_; ++iter) {
                for (size_t i = 0; i < inputs.size(); ++i) {
                    Real x = static_cast<Real>(inputs[i]);
                    volatile Real y = func(x);
                    (void)y;
                }
            }
            auto end = std::chrono::high_resolution_clock::now();
            pt.execution_time_ns = std::chrono::duration<double, std::nano>(end - start).count() /
                                   static_cast<double>(iterations_ * inputs.size());
        }

        result.all_points.push_back(pt);
    }

    /// Test a binary function at a specific precision
    template<typename Real, typename Func, typename RefType>
    void testBinaryPrecision(AutotuneResult& result, const std::string& name, unsigned bits,
                              Func&& func, const std::vector<std::pair<double, double>>& inputs,
                              const std::vector<RefType>& reference) {
        TuningPoint pt;
        pt.precision_name = name;
        pt.bit_width = bits;

        double max_rel_error = 0.0;
        double sum_ulp_error = 0.0;

        for (size_t i = 0; i < inputs.size(); ++i) {
            Real a = static_cast<Real>(inputs[i].first);
            Real b = static_cast<Real>(inputs[i].second);
            Real y = func(a, b);
            double computed = static_cast<double>(y);
            double rel_err = 0.0, ulp_err = 0.0;
            bool has_rel = false;
            detail::measure_error<Real>(computed, reference[i], rel_err, has_rel, ulp_err);
            if (has_rel) max_rel_error = std::max(max_rel_error, rel_err);
            sum_ulp_error += ulp_err;
        }

        pt.relative_error = max_rel_error;
        pt.mean_ulp_error = inputs.empty() ? 0.0 : sum_ulp_error / static_cast<double>(inputs.size());
        pt.operations = inputs.size();

        estimateResources(pt, inputs.size());

        pt.meets_accuracy = (pt.relative_error <= accuracy_req_);
        pt.meets_energy = (pt.estimated_energy_factor <= energy_budget_);

        result.all_points.push_back(pt);
    }

    /// Test a reduction function at a specific precision
    template<typename Real, typename Func, typename RefType>
    void testReductionPrecision(AutotuneResult& result, const std::string& name, unsigned bits,
                                 Func&& func, const std::vector<std::vector<double>>& inputs,
                                 const std::vector<RefType>& reference) {
        TuningPoint pt;
        pt.precision_name = name;
        pt.bit_width = bits;

        double max_rel_error = 0.0;
        double sum_ulp_error = 0.0;
        uint64_t total_ops = 0;

        for (size_t i = 0; i < inputs.size(); ++i) {
            // Convert input vector to Real type
            std::vector<Real> typed_input(inputs[i].size());
            for (size_t j = 0; j < inputs[i].size(); ++j) {
                typed_input[j] = static_cast<Real>(inputs[i][j]);
            }

            // Compute using the user-supplied reduction function
            double computed = static_cast<double>(func(typed_input));
            double rel_err = 0.0, ulp_err = 0.0;
            bool has_rel = false;
            detail::measure_error<Real>(computed, reference[i], rel_err, has_rel, ulp_err);
            if (has_rel) max_rel_error = std::max(max_rel_error, rel_err);
            sum_ulp_error += ulp_err;
            total_ops += inputs[i].size();
        }

        pt.relative_error = max_rel_error;
        pt.mean_ulp_error = inputs.empty() ? 0.0 : sum_ulp_error / static_cast<double>(inputs.size());
        pt.operations = total_ops;

        estimateResources(pt, total_ops);

        pt.meets_accuracy = (pt.relative_error <= accuracy_req_);
        pt.meets_energy = (pt.estimated_energy_factor <= energy_budget_);

        result.all_points.push_back(pt);
    }

    /// Estimate energy and bandwidth based on bit width
    void estimateResources(TuningPoint& pt, uint64_t ops) {
        // Energy factor relative to FP32 (approximate based on bit width)
        switch (pt.bit_width) {
            case 64: pt.estimated_energy_factor = 3.5; break;
            case 32: pt.estimated_energy_factor = 1.0; break;
            case 16: pt.estimated_energy_factor = 0.3; break;
            case 8:  pt.estimated_energy_factor = 0.13; break;
            default: pt.estimated_energy_factor = static_cast<double>(pt.bit_width) / 32.0;
        }

        // Bandwidth factor relative to FP32
        pt.estimated_bandwidth_factor = static_cast<double>(pt.bit_width) / 32.0;
    }

    /// Select best configurations from results
    void selectBest(AutotuneResult& result) {
        if (result.all_points.empty()) return;

        // Best accuracy (lowest error)
        result.best_accuracy = *std::min_element(result.all_points.begin(), result.all_points.end(),
            [](const TuningPoint& a, const TuningPoint& b) {
                return a.relative_error < b.relative_error;
            });

        // Best energy that meets accuracy requirement
        auto energy_candidates = result.all_points;
        std::sort(energy_candidates.begin(), energy_candidates.end(),
            [](const TuningPoint& a, const TuningPoint& b) {
                return a.estimated_energy_factor < b.estimated_energy_factor;
            });

        result.best_energy = energy_candidates[0]; // Default to lowest energy
        for (const auto& pt : energy_candidates) {
            if (pt.meets_accuracy) {
                result.best_energy = pt;
                break;
            }
        }

        // Recommended: best energy that meets both constraints
        result.recommended = result.all_points[0]; // Default
        double best_score = std::numeric_limits<double>::max();
        for (const auto& pt : result.all_points) {
            if (pt.meets_accuracy && pt.meets_energy) {
                // Score by energy (lower is better)
                double score = pt.estimated_energy_factor;
                if (score < best_score) {
                    best_score = score;
                    result.recommended = pt;
                }
            }
        }

        // If nothing meets both constraints, recommend best accuracy that meets energy
        if (best_score == std::numeric_limits<double>::max()) {
            for (const auto& pt : result.all_points) {
                if (pt.meets_energy) {
                    double score = pt.relative_error;
                    if (score < best_score) {
                        best_score = score;
                        result.recommended = pt;
                    }
                }
            }
        }

        // If still nothing, recommend best accuracy overall
        if (best_score == std::numeric_limits<double>::max()) {
            result.recommended = result.best_accuracy;
        }
    }
};

/// Convenience function to autotune a sqrt-like unary function
inline AutotuneResult autotuneSqrt(double accuracy_req = 1e-4, double energy_budget = 0.5) {
    Autotuner tuner;
    tuner.setAccuracyRequirement(accuracy_req);
    tuner.setEnergyBudget(energy_budget);

    auto inputs = Autotuner::generateLogTestInputs(0.001, 1000.0, 100);
    return tuner.tuneUnaryFunction("sqrt", [](auto x) { using std::sqrt; return sqrt(x); }, inputs);
}

/// Convenience function to autotune an exp-like unary function
inline AutotuneResult autotuneExp(double accuracy_req = 1e-4, double energy_budget = 0.5) {
    Autotuner tuner;
    tuner.setAccuracyRequirement(accuracy_req);
    tuner.setEnergyBudget(energy_budget);

    auto inputs = Autotuner::generateTestInputs(-5.0, 5.0, 100);
    return tuner.tuneUnaryFunction("exp", [](auto x) { using std::exp; return exp(x); }, inputs);
}

/// Convenience function to autotune a log-like unary function
inline AutotuneResult autotuneLog(double accuracy_req = 1e-4, double energy_budget = 0.5) {
    Autotuner tuner;
    tuner.setAccuracyRequirement(accuracy_req);
    tuner.setEnergyBudget(energy_budget);

    auto inputs = Autotuner::generateLogTestInputs(0.001, 1000.0, 100);
    return tuner.tuneUnaryFunction("log", [](auto x) { using std::log; return log(x); }, inputs);
}

/// Convenience function to autotune a sum reduction
inline AutotuneResult autotuneSum(size_t vector_size = 1000,
                                   double accuracy_req = 1e-4,
                                   double energy_budget = 0.5) {
    Autotuner tuner;
    tuner.setAccuracyRequirement(accuracy_req);
    tuner.setEnergyBudget(energy_budget);

    auto vectors = Autotuner::generateTestVectors(10, vector_size, -1.0, 1.0);
    return tuner.tuneReduction("sum", [](const auto& v) {
        using value_type = std::decay_t<decltype(v[0])>;
        value_type sum{0};
        for (const auto& x : v) sum += x;
        return sum;
    }, vectors);
}

}} // namespace sw::universal

