#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"

#include <CLI/CLI.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Point = pts::thermo::PressureTemperaturePoint;
using Result = pts::thermo::PropertyResult;

constexpr std::array acceptance_points{
    Point{.pressure_pa = 1.0e6, .temperature_k = 300.0},
    Point{.pressure_pa = 5.0e6, .temperature_k = 300.0},
    Point{.pressure_pa = 7.0e6, .temperature_k = 303.0},
    Point{.pressure_pa = 7.30e6, .temperature_k = 304.0},
    Point{.pressure_pa = 7.35e6, .temperature_k = 304.10},
    Point{.pressure_pa = 7.39e6, .temperature_k = 304.15},
    Point{.pressure_pa = 7.50e6, .temperature_k = 302.0},
    Point{.pressure_pa = 7.50e6, .temperature_k = 306.0},
    Point{.pressure_pa = 8.0e6, .temperature_k = 305.0},
    Point{.pressure_pa = 8.0e6, .temperature_k = 310.0},
    Point{.pressure_pa = 12.0e6, .temperature_k = 350.0},
    Point{.pressure_pa = 20.0e6, .temperature_k = 500.0},
    Point{.pressure_pa = 25.0e6, .temperature_k = 800.0},
    Point{.pressure_pa = 35.0e6, .temperature_k = 1090.0},
};

constexpr std::array derivative_point_indices{
    0U, 1U, 2U, 7U, 9U, 10U, 11U, 12U,
};

constexpr double round_trip_temperature_limit_k = 1.0e-4;
constexpr double round_trip_density_relative_limit = 1.0e-6;
constexpr double round_trip_enthalpy_relative_limit = 1.0e-7;
constexpr double cp_derivative_relative_limit = 2.0e-3;
constexpr double p99_call_limit_us = 1000.0;
constexpr double batch_average_limit_us = 250.0;

double relative_error(const double actual, const double expected) {
    return std::abs(actual - expected) /
        std::max(std::abs(expected), 1.0);
}

double percentile_from_sorted(
    const std::vector<double>& sorted_values,
    const double quantile) {
    if (sorted_values.empty()) {
        return 0.0;
    }
    const double raw_index =
        std::ceil(quantile * static_cast<double>(sorted_values.size())) - 1.0;
    const std::size_t index = static_cast<std::size_t>(
        std::clamp(raw_index, 0.0, static_cast<double>(sorted_values.size() - 1U)));
    return sorted_values[index];
}

nlohmann::json timing_summary(std::vector<double> samples) {
    std::ranges::sort(samples);
    double sum = 0.0;
    for (const double sample : samples) {
        sum += sample;
    }
    return {
        {"samples", samples.size()},
        {"average_us", samples.empty()
                ? 0.0
                : sum / static_cast<double>(samples.size())},
        {"p50_us", percentile_from_sorted(samples, 0.50)},
        {"p99_us", percentile_from_sorted(samples, 0.99)},
        {"maximum_us", samples.empty() ? 0.0 : samples.back()},
    };
}

template <typename Evaluator>
nlohmann::json benchmark_single_calls(
    const std::size_t iterations,
    Evaluator&& evaluate) {
    std::vector<double> samples;
    samples.reserve(iterations);
    double checksum = 0.0;
    for (std::size_t index = 0; index < iterations; ++index) {
        const auto start = Clock::now();
        const Result state = evaluate(index);
        const auto end = Clock::now();
        checksum += state.specific_enthalpy_j_kg;
        samples.push_back(
            std::chrono::duration<double, std::micro>(end - start).count());
    }
    nlohmann::json summary = timing_summary(std::move(samples));
    summary["checksum_j_kg"] = checksum;
    return summary;
}

nlohmann::json make_check(
    const std::string& id,
    const double value,
    const double maximum) {
    return {
        {"id", id},
        {"passed", value <= maximum},
        {"value", value},
        {"maximum", maximum},
    };
}

nlohmann::json region_statistics_json(
    const pts::thermo::PropertyRegionQueryStatistics& values) {
    nlohmann::json result;
    for (std::size_t index = 0U;
         index < pts::thermo::property_evaluation_region_count;
         ++index) {
        const auto region =
            static_cast<pts::thermo::PropertyEvaluationRegion>(index);
        result[std::string(
            pts::thermo::property_evaluation_region_id(region))] =
            values.count(region);
    }
    result["total"] = values.total();
    return result;
}

nlohmann::json cache_statistics_json(
    const pts::thermo::CoolPropCarbonDioxideCacheStatistics& statistics) {
    return {
        {"pressure_temperature_hits",
         statistics.pressure_temperature_hits},
        {"pressure_temperature_misses",
         statistics.pressure_temperature_misses},
        {"pressure_enthalpy_hits", statistics.pressure_enthalpy_hits},
        {"pressure_enthalpy_misses", statistics.pressure_enthalpy_misses},
        {"pressure_entropy_hits", statistics.pressure_entropy_hits},
        {"pressure_entropy_misses", statistics.pressure_entropy_misses},
        {"pressure_enthalpy_derivative_hits",
         statistics.pressure_enthalpy_derivative_hits},
        {"pressure_enthalpy_derivative_misses",
         statistics.pressure_enthalpy_derivative_misses},
        {"pressure_enthalpy_temperature_derivative_hits",
         statistics.pressure_enthalpy_temperature_derivative_hits},
        {"pressure_enthalpy_temperature_derivative_misses",
         statistics.pressure_enthalpy_temperature_derivative_misses},
        {"native_state_updates", statistics.native_state_updates},
        {"temperature_mapping_native_state_updates",
         statistics.temperature_mapping_native_state_updates},
        {"temperature_mapping_fast_attempts",
         statistics.temperature_mapping_fast_attempts},
        {"temperature_mapping_fast_successes",
         statistics.temperature_mapping_fast_successes},
        {"temperature_mapping_fallbacks",
         statistics.temperature_mapping_fallbacks},
        {"temperature_mapping_validation_checks",
         statistics.temperature_mapping_validation_checks},
        {"temperature_mapping_validation_failures",
         statistics.temperature_mapping_validation_failures},
        {"temperature_mapping_fast_path_disabled",
         statistics.temperature_mapping_fast_path_disabled},
        {"region_queries", {
             {"pressure_temperature",
              region_statistics_json(
                  statistics.pressure_temperature_region_queries)},
             {"pressure_enthalpy",
              region_statistics_json(
                  statistics.pressure_enthalpy_region_queries)},
             {"pressure_entropy",
              region_statistics_json(
                  statistics.pressure_entropy_region_queries)},
             {"pressure_enthalpy_derivatives",
              region_statistics_json(
                  statistics.pressure_enthalpy_derivative_region_queries)},
             {"temperature_mapping",
              region_statistics_json(
                  statistics.temperature_mapping_region_queries)},
         }},
    };
}

Point unique_pt_benchmark_point(const std::size_t index) {
    Point point = acceptance_points[index % acceptance_points.size()];
    point.temperature_k += static_cast<double>(index + 1U) * 1.0e-9;
    return point;
}

pts::thermo::PressureEnthalpyPoint unique_ph_benchmark_point(
    const std::span<const pts::thermo::PressureEnthalpyPoint> points,
    const std::size_t index) {
    auto point = points[index % points.size()];
    point.specific_enthalpy_j_kg +=
        static_cast<double>(index + 1U) * 1.0e-5;
    return point;
}

nlohmann::json characterize_property_regions(
    const pts::thermo::CoolPropCarbonDioxideBackend& backend,
    const std::size_t points_per_axis) {
    const auto& envelope = backend.capabilities().validity_envelope;
    pts::thermo::PropertyRegionQueryStatistics input_regions;
    pts::thermo::PropertyRegionQueryStatistics resolved_regions;
    std::size_t accepted_states = 0U;
    std::size_t rejected_states = 0U;
    const double log_minimum_pressure =
        std::log(envelope.minimum_pressure_pa);
    const double log_maximum_pressure =
        std::log(envelope.maximum_pressure_pa);
    for (std::size_t pressure_index = 0U;
         pressure_index < points_per_axis;
         ++pressure_index) {
        const double pressure_fraction = points_per_axis == 1U
            ? 0.0
            : static_cast<double>(pressure_index) /
                static_cast<double>(points_per_axis - 1U);
        const double pressure_pa = std::exp(
            log_minimum_pressure + pressure_fraction *
                (log_maximum_pressure - log_minimum_pressure));
        for (std::size_t temperature_index = 0U;
             temperature_index < points_per_axis;
             ++temperature_index) {
            const double temperature_fraction = points_per_axis == 1U
                ? 0.0
                : static_cast<double>(temperature_index) /
                    static_cast<double>(points_per_axis - 1U);
            const pts::thermo::PressureTemperaturePoint point{
                .pressure_pa = pressure_pa,
                .temperature_k = envelope.minimum_temperature_k +
                    temperature_fraction *
                        (envelope.maximum_temperature_k -
                         envelope.minimum_temperature_k),
            };
            input_regions.record(backend.classify_region(point).region);
            try {
                const Result state = backend.evaluate(point);
                resolved_regions.record(backend.classify_region(state).region);
                ++accepted_states;
            } catch (const std::exception&) {
                ++rejected_states;
            }
        }
    }
    return {
        {"coordinate_system", "log_pressure_linear_temperature"},
        {"points_per_axis", points_per_axis},
        {"requested_states", points_per_axis * points_per_axis},
        {"accepted_single_phase_states", accepted_states},
        {"rejected_reference_states", rejected_states},
        {"input_classification", region_statistics_json(input_regions)},
        {"resolved_state_classification",
         region_statistics_json(resolved_regions)},
    };
}

void write_json_report(
    const std::filesystem::path& path,
    const nlohmann::json& report) {
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error(
            "cannot open property acceptance report: " + path.string());
    }
    output << std::setw(2) << report << '\n';
    if (!output) {
        throw std::runtime_error(
            "cannot write property acceptance report: " + path.string());
    }
}

}  // namespace

int main(const int argc, char** argv) {
    CLI::App app{
        "Validate the optional CoolProp 8.0.0 HEOS carbon-dioxide backend"};
    std::string library_path;
    std::string report_path =
        "out/development/co2-property-acceptance.json";
    std::size_t iterations = 5000U;
    std::size_t region_scan_points_per_axis = 24U;
    int performance_miss_exit_code = 2;
    app.add_option(
           "--coolprop-dll",
           library_path,
           "CoolProp 8.0.0 Windows x64 shared-library path")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option(
           "--iterations",
           iterations,
           "Measured PT and PH calls per timing series")
        ->check(CLI::Range(100U, 1000000U));
    app.add_option(
           "--region-scan-points-per-axis",
           region_scan_points_per_axis,
           "General log-pressure/linear-temperature region scan resolution")
        ->check(CLI::Range(8U, 128U));
    app.add_option(
           "--performance-miss-exit-code",
           performance_miss_exit_code,
           "Exit code used when physical checks pass but timing limits are missed")
        ->check(CLI::Range(2, 255));
    app.add_option(
        "--report-json",
        report_path,
        "Machine-readable acceptance report path");

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    try {
        const auto initialization_start = Clock::now();
        const pts::thermo::CoolPropCarbonDioxideBackend backend(library_path);
        const auto initialization_end = Clock::now();

        backend.clear_query_cache();
        const nlohmann::json region_domain_scan =
            characterize_property_regions(
                backend, region_scan_points_per_axis);
        backend.clear_query_cache();

        std::array<Result, acceptance_points.size()> states{};
        backend.evaluate_batch(acceptance_points, states);

        nlohmann::json state_grid = nlohmann::json::array();
        std::array<pts::thermo::PressureEnthalpyPoint,
                   acceptance_points.size()>
            enthalpy_points{};
        double maximum_temperature_error_k = 0.0;
        double maximum_density_relative_error = 0.0;
        double maximum_enthalpy_relative_error = 0.0;
        for (std::size_t index = 0; index < acceptance_points.size(); ++index) {
            enthalpy_points[index] = {
                .pressure_pa = acceptance_points[index].pressure_pa,
                .specific_enthalpy_j_kg =
                    states[index].specific_enthalpy_j_kg,
            };
            const Result round_trip = backend.evaluate(enthalpy_points[index]);
            maximum_temperature_error_k = std::max(
                maximum_temperature_error_k,
                std::abs(round_trip.temperature_k - states[index].temperature_k));
            maximum_density_relative_error = std::max(
                maximum_density_relative_error,
                relative_error(
                    round_trip.density_kg_m3,
                    states[index].density_kg_m3));
            maximum_enthalpy_relative_error = std::max(
                maximum_enthalpy_relative_error,
                relative_error(
                    round_trip.specific_enthalpy_j_kg,
                    states[index].specific_enthalpy_j_kg));
            state_grid.push_back({
                {"pressure_pa", states[index].pressure_pa},
                {"temperature_k", states[index].temperature_k},
                {"phase_code", states[index].region},
                {"density_kg_m3", states[index].density_kg_m3},
                {"specific_enthalpy_j_kg",
                 states[index].specific_enthalpy_j_kg},
                {"specific_heat_cp_j_kg_k",
                 states[index].specific_heat_cp_j_kg_k},
                {"speed_of_sound_m_s", states[index].speed_of_sound_m_s},
                {"dynamic_viscosity_pa_s",
                 states[index].dynamic_viscosity_pa_s},
                {"thermal_conductivity_w_m_k",
                 states[index].thermal_conductivity_w_m_k},
                {"prandtl_number", states[index].prandtl_number},
            });
        }

        constexpr double derivative_step_k = 0.01;
        double maximum_cp_relative_error = 0.0;
        for (const std::size_t index : derivative_point_indices) {
            const Point point = acceptance_points[index];
            const Result lower = backend.evaluate(Point{
                .pressure_pa = point.pressure_pa,
                .temperature_k = point.temperature_k - derivative_step_k,
            });
            const Result upper = backend.evaluate(Point{
                .pressure_pa = point.pressure_pa,
                .temperature_k = point.temperature_k + derivative_step_k,
            });
            const double finite_difference_cp =
                (upper.specific_enthalpy_j_kg -
                 lower.specific_enthalpy_j_kg) /
                (2.0 * derivative_step_k);
            maximum_cp_relative_error = std::max(
                maximum_cp_relative_error,
                relative_error(
                    finite_difference_cp,
                    states[index].specific_heat_cp_j_kg_k));
        }

        std::size_t rejected_invalid_inputs = 0U;
        const auto expect_rejection = [&rejected_invalid_inputs](auto&& action) {
            try {
                action();
            } catch (const std::invalid_argument&) {
                ++rejected_invalid_inputs;
            } catch (const std::out_of_range&) {
                ++rejected_invalid_inputs;
            }
        };
        expect_rejection([&backend] {
            static_cast<void>(backend.evaluate(
                Point{.pressure_pa = 0.5e6, .temperature_k = 310.0}));
        });
        expect_rejection([&backend] {
            static_cast<void>(backend.evaluate(
                Point{.pressure_pa = 40.0e6, .temperature_k = 310.0}));
        });
        expect_rejection([&backend] {
            static_cast<void>(backend.evaluate(
                Point{.pressure_pa = 8.0e6, .temperature_k = 250.0}));
        });
        expect_rejection([&backend] {
            static_cast<void>(backend.evaluate(
                Point{.pressure_pa = 8.0e6, .temperature_k = 1200.0}));
        });
        expect_rejection([&backend] {
            static_cast<void>(backend.evaluate(
                pts::thermo::PressureEnthalpyPoint{
                    .pressure_pa = 8.0e6,
                    .specific_enthalpy_j_kg = 4.0e6,
                }));
        });

        backend.clear_query_cache();
        const nlohmann::json pt_timing = benchmark_single_calls(
            iterations,
            [&backend](const std::size_t index) {
                return backend.evaluate(unique_pt_benchmark_point(index));
            });
        const auto pt_uncached_statistics = backend.cache_statistics();

        backend.clear_query_cache();
        const nlohmann::json ph_timing = benchmark_single_calls(
            iterations,
            [&backend, &enthalpy_points](const std::size_t index) {
                return backend.evaluate(
                    unique_ph_benchmark_point(enthalpy_points, index));
            });
        const auto ph_uncached_statistics = backend.cache_statistics();

        backend.clear_query_cache();
        const Point repeated_pt = acceptance_points[9U];
        static_cast<void>(backend.evaluate(repeated_pt));
        const nlohmann::json pt_cached_timing = benchmark_single_calls(
            iterations,
            [&backend, repeated_pt](const std::size_t) {
                return backend.evaluate(repeated_pt);
            });
        const auto pt_cached_statistics = backend.cache_statistics();

        backend.clear_query_cache();
        const auto repeated_ph = enthalpy_points[9U];
        static_cast<void>(backend.evaluate(repeated_ph));
        const nlohmann::json ph_cached_timing = benchmark_single_calls(
            iterations,
            [&backend, repeated_ph](const std::size_t) {
                return backend.evaluate(repeated_ph);
            });
        const auto ph_cached_statistics = backend.cache_statistics();

        constexpr std::size_t batch_size = 1024U;
        std::array<Point, batch_size> batch_points{};
        std::array<Result, batch_size> batch_results{};
        for (std::size_t index = 0; index < batch_size; ++index) {
            batch_points[index] = unique_pt_benchmark_point(index);
        }
        backend.clear_query_cache();
        const auto batch_start = Clock::now();
        backend.evaluate_batch(batch_points, batch_results);
        const auto batch_end = Clock::now();
        const double batch_total_us =
            std::chrono::duration<double, std::micro>(
                batch_end - batch_start).count();
        const double batch_average_us =
            batch_total_us / static_cast<double>(batch_size);
        const auto batch_uncached_statistics = backend.cache_statistics();

        nlohmann::json checks = nlohmann::json::array({
            make_check(
                "pt_ph_round_trip_temperature_k",
                maximum_temperature_error_k,
                round_trip_temperature_limit_k),
            make_check(
                "pt_ph_round_trip_density_relative",
                maximum_density_relative_error,
                round_trip_density_relative_limit),
            make_check(
                "pt_ph_round_trip_enthalpy_relative",
                maximum_enthalpy_relative_error,
                round_trip_enthalpy_relative_limit),
            make_check(
                "cp_matches_constant_pressure_enthalpy_derivative",
                maximum_cp_relative_error,
                cp_derivative_relative_limit),
            make_check(
                "invalid_input_rejections",
                5.0 - static_cast<double>(rejected_invalid_inputs),
                0.0),
            make_check(
                "pt_single_call_p99_us",
                pt_timing.at("p99_us").get<double>(),
                p99_call_limit_us),
            make_check(
                "ph_single_call_p99_us",
                ph_timing.at("p99_us").get<double>(),
                p99_call_limit_us),
            make_check(
                "pt_batch_average_us_per_state",
                batch_average_us,
                batch_average_limit_us),
        });
        bool correctness_passed = true;
        bool performance_passed = true;
        for (std::size_t index = 0; index < checks.size(); ++index) {
            const bool check_passed =
                checks.at(index).at("passed").get<bool>();
            if (index < 5U) {
                correctness_passed = correctness_passed && check_passed;
            } else {
                performance_passed = performance_passed && check_passed;
            }
        }
        const bool passed = correctness_passed && performance_passed;

        const nlohmann::json report{
            {"schema_version", 3},
            {"report_type", "pts_co2_property_backend_acceptance"},
            {"acceptance_profile", "p0_co2_reference_backend_v3"},
            {"status", passed
                    ? "pass"
                    : (correctness_passed ? "performance_miss" : "fail")},
            {"correctness_passed", correctness_passed},
            {"performance_passed", performance_passed},
            {"backend_id", backend.id()},
            {"medium_id", backend.capabilities().medium_id},
            {"library_path", backend.library_path().string()},
            {"library_version", backend.library_version()},
            {"initialization_ms",
             std::chrono::duration<double, std::milli>(
                 initialization_end - initialization_start).count()},
            {"state_grid", state_grid},
            {"region_domain_scan", region_domain_scan},
            {"round_trip", {
                 {"maximum_temperature_error_k",
                  maximum_temperature_error_k},
                 {"maximum_density_relative_error",
                  maximum_density_relative_error},
                 {"maximum_enthalpy_relative_error",
                  maximum_enthalpy_relative_error},
             }},
            {"derivative_consistency", {
                 {"maximum_cp_relative_error", maximum_cp_relative_error},
                 {"temperature_step_k", derivative_step_k},
                 {"evaluated_points", derivative_point_indices.size()},
             }},
            {"invalid_input_rejections", rejected_invalid_inputs},
            {"timing", {
                 {"uncached_unique_pt_single_call", pt_timing},
                 {"uncached_unique_ph_single_call", ph_timing},
                 {"cached_repeated_pt_single_call", pt_cached_timing},
                 {"cached_repeated_ph_single_call", ph_cached_timing},
                 {"uncached_unique_pt_batch", {
                      {"states", batch_size},
                      {"total_us", batch_total_us},
                      {"average_us_per_state", batch_average_us},
                  }},
             }},
            {"query_cache", {
                 {"uncached_unique_pt",
                  cache_statistics_json(pt_uncached_statistics)},
                 {"uncached_unique_ph",
                  cache_statistics_json(ph_uncached_statistics)},
                 {"cached_repeated_pt",
                  cache_statistics_json(pt_cached_statistics)},
                 {"cached_repeated_ph",
                  cache_statistics_json(ph_cached_statistics)},
                 {"uncached_unique_pt_batch",
                  cache_statistics_json(batch_uncached_statistics)},
             }},
            {"checks", checks},
            {"release_effect", "production_runtime_dependency_acceptance"},
        };
        write_json_report(report_path, report);

        std::cout << (passed
                ? "PASS"
                : (correctness_passed ? "PERFORMANCE MISS" : "FAIL"))
                  << " CO2 property backend acceptance\n"
                  << "  CoolProp: " << backend.library_version() << '\n'
                  << "  State points: " << acceptance_points.size() << '\n'
                  << "  General region scan: "
                  << region_domain_scan.at("accepted_single_phase_states")
                  << " accepted, "
                  << region_domain_scan.at("rejected_reference_states")
                  << " rejected\n"
                  << "  PT/PH max temperature error: "
                  << maximum_temperature_error_k << " K\n"
                  << "  Cp derivative max relative error: "
                  << maximum_cp_relative_error << '\n'
                  << "  Uncached unique PT P99: "
                  << pt_timing.at("p99_us") << " us\n"
                  << "  Uncached unique PH P99: "
                  << ph_timing.at("p99_us") << " us\n"
                  << "  Cached repeated PT P99: "
                  << pt_cached_timing.at("p99_us") << " us\n"
                  << "  Cached repeated PH P99: "
                  << ph_cached_timing.at("p99_us") << " us\n"
                  << "  Uncached batch average: " << batch_average_us
                  << " us/state\n"
                  << "  Report: " << report_path << '\n';
        if (!correctness_passed) {
            return 2;
        }
        return performance_passed ? 0 : performance_miss_exit_code;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: CO2 property acceptance: "
                  << error.what() << '\n';
        return 1;
    }
}
