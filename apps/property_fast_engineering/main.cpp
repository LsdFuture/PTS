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
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Backend = pts::thermo::CoolPropCarbonDioxideBackend;
using Clock = std::chrono::steady_clock;
using Derivatives = pts::thermo::PressureEnthalpyPropertyDerivatives;
using TemperatureDerivatives =
    pts::thermo::PressureEnthalpyTemperatureDerivatives;
using PhPoint = pts::thermo::PressureEnthalpyPoint;
using PtPoint = pts::thermo::PressureTemperaturePoint;
using Result = pts::thermo::PropertyResult;

struct NamedPhPoint {
    std::string_view id;
    PhPoint point;
};

// M4-B05 initial control-volume and heat-exchanger segment states. Keeping
// this characterization at the property layer avoids coupling the experiment
// to solver tolerances or a particular transient event.
constexpr std::array cycle_points{
    NamedPhPoint{"compressor_inlet", {8.0e6, 381939.11192549876}},
    NamedPhPoint{"compressor_outlet", {16.0e6, 405226.6606599512}},
    NamedPhPoint{"recuperator_cold_1", {15.99e6, 495882.2263075316}},
    NamedPhPoint{"recuperator_cold_2", {15.99e6, 586537.7919551119}},
    NamedPhPoint{"recuperator_cold_3", {15.99e6, 677193.3576026922}},
    NamedPhPoint{"heater_inlet", {15.98e6, 767848.9232502726}},
    NamedPhPoint{"heater_segment_1", {15.97e6, 828311.9932176165}},
    NamedPhPoint{"heater_segment_2", {15.97e6, 888775.0631849603}},
    NamedPhPoint{"heater_segment_3", {15.97e6, 949238.1331523042}},
    NamedPhPoint{"heater_outlet", {15.96e6, 1009701.203119648}},
    NamedPhPoint{"turbine_outlet", {8.04e6, 924718.4859757472}},
    NamedPhPoint{"recuperator_hot_1", {8.03e6, 834062.9203281668}},
    NamedPhPoint{"recuperator_hot_2", {8.03e6, 743407.3546805865}},
    NamedPhPoint{"recuperator_hot_3", {8.03e6, 652751.7890330062}},
    NamedPhPoint{"recuperator_hot_outlet", {8.02e6, 562096.2233854258}},
    NamedPhPoint{"cooler_segment_1", {8.01e6, 517056.945520444}},
    NamedPhPoint{"cooler_segment_2", {8.01e6, 472017.6676554623}},
    NamedPhPoint{"cooler_segment_3", {8.01e6, 426978.3897904805}},
};

constexpr std::array critical_points{
    PtPoint{7.39e6, 304.15},
    PtPoint{7.50e6, 302.0},
    PtPoint{7.50e6, 306.0},
    PtPoint{8.00e6, 305.0},
    PtPoint{8.00e6, 310.0},
    PtPoint{8.50e6, 315.0},
    PtPoint{8.80e6, 318.0},
};

double relative_error(const double actual, const double reference) {
    return std::abs(actual - reference) /
        std::max(std::abs(reference), 1.0e-12);
}

double percentile_from_sorted(
    const std::vector<double>& samples,
    const double quantile) {
    if (samples.empty()) return 0.0;
    const double raw =
        std::ceil(quantile * static_cast<double>(samples.size())) - 1.0;
    const std::size_t index = static_cast<std::size_t>(std::clamp(
        raw, 0.0, static_cast<double>(samples.size() - 1U)));
    return samples[index];
}

template <typename Evaluator, typename Checksum>
nlohmann::json benchmark(
    const std::size_t iterations,
    Evaluator&& evaluate,
    Checksum&& checksum_value) {
    std::vector<double> samples;
    samples.reserve(iterations);
    double checksum = 0.0;
    for (std::size_t index = 0U; index < iterations; ++index) {
        const auto started = Clock::now();
        const auto value = evaluate(index);
        const auto finished = Clock::now();
        checksum += checksum_value(value);
        samples.push_back(std::chrono::duration<double, std::micro>(
            finished - started).count());
    }
    std::ranges::sort(samples);
    double total = 0.0;
    for (const double sample : samples) total += sample;
    return {
        {"samples", iterations},
        {"average_us", total / static_cast<double>(iterations)},
        {"p50_us", percentile_from_sorted(samples, 0.50)},
        {"p99_us", percentile_from_sorted(samples, 0.99)},
        {"maximum_us", samples.empty() ? 0.0 : samples.back()},
        {"checksum", checksum},
    };
}

struct StateErrorMaximums {
    double temperature_absolute_k{};
    double density_relative{};
    double enthalpy_relative{};
    double entropy_relative{};
    double internal_energy_relative{};
    double cp_relative{};
    double speed_of_sound_relative{};
    double viscosity_relative{};
    double conductivity_relative{};

    void include(const Result& actual, const Result& reference) {
        temperature_absolute_k = std::max(
            temperature_absolute_k,
            std::abs(actual.temperature_k - reference.temperature_k));
        density_relative = std::max(
            density_relative,
            relative_error(actual.density_kg_m3, reference.density_kg_m3));
        enthalpy_relative = std::max(
            enthalpy_relative,
            relative_error(
                actual.specific_enthalpy_j_kg,
                reference.specific_enthalpy_j_kg));
        entropy_relative = std::max(
            entropy_relative,
            relative_error(
                actual.specific_entropy_j_kg_k,
                reference.specific_entropy_j_kg_k));
        internal_energy_relative = std::max(
            internal_energy_relative,
            relative_error(
                actual.specific_internal_energy_j_kg,
                reference.specific_internal_energy_j_kg));
        cp_relative = std::max(
            cp_relative,
            relative_error(
                actual.specific_heat_cp_j_kg_k,
                reference.specific_heat_cp_j_kg_k));
        speed_of_sound_relative = std::max(
            speed_of_sound_relative,
            relative_error(
                actual.speed_of_sound_m_s,
                reference.speed_of_sound_m_s));
        viscosity_relative = std::max(
            viscosity_relative,
            relative_error(
                actual.dynamic_viscosity_pa_s,
                reference.dynamic_viscosity_pa_s));
        conductivity_relative = std::max(
            conductivity_relative,
            relative_error(
                actual.thermal_conductivity_w_m_k,
                reference.thermal_conductivity_w_m_k));
    }

    [[nodiscard]] nlohmann::json json() const {
        return {
            {"temperature_absolute_k", temperature_absolute_k},
            {"density_relative", density_relative},
            {"enthalpy_relative", enthalpy_relative},
            {"entropy_relative", entropy_relative},
            {"internal_energy_relative", internal_energy_relative},
            {"cp_relative", cp_relative},
            {"speed_of_sound_relative", speed_of_sound_relative},
            {"viscosity_relative", viscosity_relative},
            {"conductivity_relative", conductivity_relative},
        };
    }
};

struct DerivativeErrorMaximums {
    double d_temperature_d_pressure_at_enthalpy{};
    double d_temperature_d_enthalpy_at_pressure{};
    double d_density_d_pressure_at_enthalpy{};
    double d_density_d_enthalpy_at_pressure{};
    double d_internal_energy_d_pressure_at_enthalpy{};
    double d_internal_energy_d_enthalpy_at_pressure{};
    double d_entropy_d_pressure_at_enthalpy{};
    double d_entropy_d_enthalpy_at_pressure{};

    void include(const Derivatives& actual, const Derivatives& reference) {
#define PTS_INCLUDE_DERIVATIVE(member)                                      \
        member = std::max(                                                  \
            member, relative_error(actual.member, reference.member))
        PTS_INCLUDE_DERIVATIVE(d_temperature_d_pressure_at_enthalpy);
        PTS_INCLUDE_DERIVATIVE(d_temperature_d_enthalpy_at_pressure);
        PTS_INCLUDE_DERIVATIVE(d_density_d_pressure_at_enthalpy);
        PTS_INCLUDE_DERIVATIVE(d_density_d_enthalpy_at_pressure);
        PTS_INCLUDE_DERIVATIVE(d_internal_energy_d_pressure_at_enthalpy);
        PTS_INCLUDE_DERIVATIVE(d_internal_energy_d_enthalpy_at_pressure);
        PTS_INCLUDE_DERIVATIVE(d_entropy_d_pressure_at_enthalpy);
        PTS_INCLUDE_DERIVATIVE(d_entropy_d_enthalpy_at_pressure);
#undef PTS_INCLUDE_DERIVATIVE
    }

    [[nodiscard]] nlohmann::json json() const {
        return {
            {"d_temperature_d_pressure_at_enthalpy_relative",
             d_temperature_d_pressure_at_enthalpy},
            {"d_temperature_d_enthalpy_at_pressure_relative",
             d_temperature_d_enthalpy_at_pressure},
            {"d_density_d_pressure_at_enthalpy_relative",
             d_density_d_pressure_at_enthalpy},
            {"d_density_d_enthalpy_at_pressure_relative",
             d_density_d_enthalpy_at_pressure},
            {"d_internal_energy_d_pressure_at_enthalpy_relative",
             d_internal_energy_d_pressure_at_enthalpy},
            {"d_internal_energy_d_enthalpy_at_pressure_relative",
             d_internal_energy_d_enthalpy_at_pressure},
            {"d_entropy_d_pressure_at_enthalpy_relative",
             d_entropy_d_pressure_at_enthalpy},
            {"d_entropy_d_enthalpy_at_pressure_relative",
             d_entropy_d_enthalpy_at_pressure},
        };
    }
};

void write_report(
    const std::filesystem::path& path,
    const nlohmann::json& report) {
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error(
            "cannot open fast-engineering property report: " + path.string());
    }
    output << std::setw(2) << report << '\n';
}

nlohmann::json make_check(
    const std::string_view id,
    const double value,
    const double maximum) {
    return {
        {"id", id},
        {"value", value},
        {"maximum", maximum},
        {"passed", value <= maximum},
    };
}

}  // namespace

int main(const int argc, char** argv) {
    CLI::App app{
        "Characterize a fast-engineering CO2 property path against HEOS"};
    std::string library_path;
    std::string table_cache_directory =
        "out/development/coolprop-svdsbtl-cache";
    std::string fast_mode = "svdsbtl";
    std::string report_path =
        "out/development/co2-property-fast-engineering.json";
    std::size_t iterations = 2000U;
    bool require_candidate = false;
    bool mapping_only = false;
    app.add_option("--coolprop-dll", library_path, "CoolProp 8.0.0 x64 DLL")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option(
        "--table-cache-dir",
        table_cache_directory,
        "Managed CoolProp table cache directory");
    app.add_option(
        "--fast-mode",
        fast_mode,
        "CoolProp candidate: svdsbtl, ttse, bicubic or hybrid")
        ->check(CLI::IsMember(
            {"svdsbtl", "ttse", "bicubic", "hybrid"}));
    app.add_option(
        "--report-json", report_path, "Machine-readable comparison report");
    app.add_option("--iterations", iterations, "Calls per timing series")
        ->check(CLI::Range(100U, 100000U));
    app.add_flag(
        "--require-candidate",
        require_candidate,
        "Return exit code 2 when the provisional engineering gate is missed");
    app.add_flag(
        "--mapping-only",
        mapping_only,
        "Only characterize the lightweight PH-to-temperature mapping");
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    try {
        const auto evaluation_mode = [&fast_mode] {
            if (fast_mode == "ttse") {
                return pts::thermo::CoolPropCarbonDioxideEvaluationMode::
                    ttse_heos_fast_engineering;
            }
            if (fast_mode == "bicubic") {
                return pts::thermo::CoolPropCarbonDioxideEvaluationMode::
                    bicubic_heos_fast_engineering;
            }
            if (fast_mode == "hybrid") {
                return pts::thermo::CoolPropCarbonDioxideEvaluationMode::
                    heos_with_bicubic_temperature_mapping;
            }
            return pts::thermo::CoolPropCarbonDioxideEvaluationMode::
                svdsbtl_heos_fast_engineering;
        }();
        const auto reference_started = Clock::now();
        const Backend reference(library_path);
        const auto reference_finished = Clock::now();
        const auto fast_started = Clock::now();
        const Backend fast(pts::thermo::CoolPropCarbonDioxideBackendOptions{
            .library_path = library_path,
            .evaluation_mode = evaluation_mode,
            .table_cache_directory = table_cache_directory,
        });
        const auto fast_finished = Clock::now();

        if (mapping_only) {
            double maximum_temperature_error_k = 0.0;
            double maximum_d_temperature_d_pressure_error = 0.0;
            double maximum_d_temperature_d_enthalpy_error = 0.0;
            nlohmann::json comparison = nlohmann::json::array();
            for (const NamedPhPoint& named : cycle_points) {
                const TemperatureDerivatives reference_mapping =
                    reference.evaluate_temperature_with_derivatives(
                        named.point);
                const TemperatureDerivatives fast_mapping =
                    fast.evaluate_temperature_with_derivatives(named.point);
                const double temperature_error = std::abs(
                    fast_mapping.temperature_k -
                    reference_mapping.temperature_k);
                const double pressure_derivative_error = relative_error(
                    fast_mapping.d_temperature_d_pressure_at_enthalpy,
                    reference_mapping.d_temperature_d_pressure_at_enthalpy);
                const double enthalpy_derivative_error = relative_error(
                    fast_mapping.d_temperature_d_enthalpy_at_pressure,
                    reference_mapping.d_temperature_d_enthalpy_at_pressure);
                maximum_temperature_error_k = std::max(
                    maximum_temperature_error_k, temperature_error);
                maximum_d_temperature_d_pressure_error = std::max(
                    maximum_d_temperature_d_pressure_error,
                    pressure_derivative_error);
                maximum_d_temperature_d_enthalpy_error = std::max(
                    maximum_d_temperature_d_enthalpy_error,
                    enthalpy_derivative_error);
                comparison.push_back({
                    {"id", named.id},
                    {"pressure_pa", named.point.pressure_pa},
                    {"specific_enthalpy_j_kg",
                     named.point.specific_enthalpy_j_kg},
                    {"temperature_error_k", temperature_error},
                    {"d_temperature_d_pressure_at_enthalpy_relative_error",
                     pressure_derivative_error},
                    {"d_temperature_d_enthalpy_at_pressure_relative_error",
                     enthalpy_derivative_error},
                });
            }

            const auto unique_ph = [](const std::size_t index) {
                PhPoint point =
                    cycle_points[index % cycle_points.size()].point;
                point.specific_enthalpy_j_kg +=
                    1.0e-3 * static_cast<double>(index + 1U);
                return point;
            };
            reference.clear_query_cache();
            const auto reference_timing = benchmark(
                iterations,
                [&reference, &unique_ph](const std::size_t index) {
                    return reference.evaluate_temperature_with_derivatives(
                        unique_ph(index));
                },
                [](const TemperatureDerivatives& value) {
                    return value.temperature_k;
                });
            fast.clear_query_cache();
            const auto fast_timing = benchmark(
                iterations,
                [&fast, &unique_ph](const std::size_t index) {
                    return fast.evaluate_temperature_with_derivatives(
                        unique_ph(index));
                },
                [](const TemperatureDerivatives& value) {
                    return value.temperature_k;
                });
            const double average_speedup =
                reference_timing.at("average_us").get<double>() /
                fast_timing.at("average_us").get<double>();
            const nlohmann::json report{
                {"schema_version", 1},
                {"report_type",
                 "pts_co2_temperature_mapping_characterization"},
                {"status", "mapping_only_not_authorized_for_production"},
                {"production_integration", false},
                {"reference_backend", reference.id()},
                {"fast_backend", fast.id()},
                {"fast_mode", fast.evaluation_mode_id()},
                {"initialization_ms", {
                     {"reference", std::chrono::duration<double, std::milli>(
                          reference_finished - reference_started).count()},
                     {"fast", std::chrono::duration<double, std::milli>(
                          fast_finished - fast_started).count()},
                 }},
                {"maximum_errors", {
                     {"temperature_absolute_k",
                      maximum_temperature_error_k},
                     {"d_temperature_d_pressure_at_enthalpy_relative",
                      maximum_d_temperature_d_pressure_error},
                     {"d_temperature_d_enthalpy_at_pressure_relative",
                      maximum_d_temperature_d_enthalpy_error},
                 }},
                {"cycle_comparison", comparison},
                {"timing", {
                     {"reference", reference_timing},
                     {"fast", fast_timing},
                 }},
                {"average_speedup", average_speedup},
            };
            write_report(report_path, report);
            std::cout
                << "MAPPING ONLY fast-engineering CO2 property path\n"
                << "  Fast initialization: "
                << report.at("initialization_ms").at("fast") << " ms\n"
                << "  Max temperature error: "
                << maximum_temperature_error_k << " K\n"
                << "  Max dT/dP relative error: "
                << 100.0 * maximum_d_temperature_d_pressure_error << " %\n"
                << "  Max dT/dH relative error: "
                << 100.0 * maximum_d_temperature_d_enthalpy_error << " %\n"
                << "  Average speedup: " << average_speedup << "x\n"
                << "  Report: " << report_path << '\n';
            return 0;
        }

        StateErrorMaximums cycle_state_errors;
        DerivativeErrorMaximums cycle_derivative_errors;
        double cycle_mapping_temperature_error_k = 0.0;
        double cycle_mapping_d_temperature_d_pressure_error = 0.0;
        double cycle_mapping_d_temperature_d_enthalpy_error = 0.0;
        nlohmann::json cycle_comparison = nlohmann::json::array();
        for (const NamedPhPoint& named : cycle_points) {
            const Result reference_state = reference.evaluate(named.point);
            const Result fast_state = fast.evaluate(named.point);
            const Derivatives reference_derivatives =
                reference.evaluate_with_derivatives(named.point);
            const Derivatives fast_derivatives =
                fast.evaluate_with_derivatives(named.point);
            const TemperatureDerivatives reference_mapping =
                reference.evaluate_temperature_with_derivatives(named.point);
            const TemperatureDerivatives fast_mapping =
                fast.evaluate_temperature_with_derivatives(named.point);
            cycle_state_errors.include(fast_state, reference_state);
            cycle_derivative_errors.include(
                fast_derivatives, reference_derivatives);
            cycle_mapping_temperature_error_k = std::max(
                cycle_mapping_temperature_error_k,
                std::abs(
                    fast_mapping.temperature_k -
                    reference_mapping.temperature_k));
            cycle_mapping_d_temperature_d_pressure_error = std::max(
                cycle_mapping_d_temperature_d_pressure_error,
                relative_error(
                    fast_mapping.d_temperature_d_pressure_at_enthalpy,
                    reference_mapping.d_temperature_d_pressure_at_enthalpy));
            cycle_mapping_d_temperature_d_enthalpy_error = std::max(
                cycle_mapping_d_temperature_d_enthalpy_error,
                relative_error(
                    fast_mapping.d_temperature_d_enthalpy_at_pressure,
                    reference_mapping.d_temperature_d_enthalpy_at_pressure));
            cycle_comparison.push_back({
                {"id", named.id},
                {"pressure_pa", named.point.pressure_pa},
                {"specific_enthalpy_j_kg",
                 named.point.specific_enthalpy_j_kg},
                {"reference_temperature_k", reference_state.temperature_k},
                {"fast_temperature_k", fast_state.temperature_k},
                {"temperature_error_k",
                 fast_state.temperature_k - reference_state.temperature_k},
                {"density_relative_error", relative_error(
                     fast_state.density_kg_m3,
                     reference_state.density_kg_m3)},
                {"cp_relative_error", relative_error(
                     fast_state.specific_heat_cp_j_kg_k,
                     reference_state.specific_heat_cp_j_kg_k)},
                {"mapping_temperature_error_k",
                 fast_mapping.temperature_k -
                     reference_mapping.temperature_k},
            });
        }

        StateErrorMaximums critical_state_errors;
        nlohmann::json critical_comparison = nlohmann::json::array();
        for (const PtPoint point : critical_points) {
            const Result reference_state = reference.evaluate(point);
            const Result fast_state = fast.evaluate(point);
            critical_state_errors.include(fast_state, reference_state);
            critical_comparison.push_back({
                {"pressure_pa", point.pressure_pa},
                {"temperature_k", point.temperature_k},
                {"fast_temperature_k", fast_state.temperature_k},
                {"density_relative_error", relative_error(
                     fast_state.density_kg_m3,
                     reference_state.density_kg_m3)},
                {"enthalpy_relative_error", relative_error(
                     fast_state.specific_enthalpy_j_kg,
                     reference_state.specific_enthalpy_j_kg)},
                {"cp_relative_error", relative_error(
                     fast_state.specific_heat_cp_j_kg_k,
                     reference_state.specific_heat_cp_j_kg_k)},
            });
        }

        const auto unique_ph = [](const std::size_t index) {
            PhPoint point = cycle_points[index % cycle_points.size()].point;
            point.specific_enthalpy_j_kg +=
                1.0e-3 * static_cast<double>(index + 1U);
            return point;
        };
        const auto unique_pt = [&reference](const std::size_t index) {
            const PhPoint ph = cycle_points[index % cycle_points.size()].point;
            PtPoint point{
                ph.pressure_pa,
                reference.evaluate(ph).temperature_k,
            };
            point.temperature_k +=
                1.0e-5 * static_cast<double>(index + 1U);
            return point;
        };

        reference.clear_query_cache();
        const auto reference_ph_timing = benchmark(
            iterations,
            [&reference, &unique_ph](const std::size_t index) {
                return reference.evaluate(unique_ph(index));
            },
            [](const Result& value) { return value.temperature_k; });
        fast.clear_query_cache();
        const auto fast_ph_timing = benchmark(
            iterations,
            [&fast, &unique_ph](const std::size_t index) {
                return fast.evaluate(unique_ph(index));
            },
            [](const Result& value) { return value.temperature_k; });

        reference.clear_query_cache();
        const auto reference_pt_timing = benchmark(
            iterations,
            [&reference, &unique_pt](const std::size_t index) {
                return reference.evaluate(unique_pt(index));
            },
            [](const Result& value) { return value.specific_enthalpy_j_kg; });
        fast.clear_query_cache();
        const auto fast_pt_timing = benchmark(
            iterations,
            [&fast, &unique_pt](const std::size_t index) {
                return fast.evaluate(unique_pt(index));
            },
            [](const Result& value) { return value.specific_enthalpy_j_kg; });

        reference.clear_query_cache();
        const auto reference_derivative_timing = benchmark(
            iterations,
            [&reference, &unique_ph](const std::size_t index) {
                return reference.evaluate_with_derivatives(unique_ph(index));
            },
            [](const Derivatives& value) {
                return value.d_temperature_d_enthalpy_at_pressure;
            });
        fast.clear_query_cache();
        const auto fast_derivative_timing = benchmark(
            iterations,
            [&fast, &unique_ph](const std::size_t index) {
                return fast.evaluate_with_derivatives(unique_ph(index));
            },
            [](const Derivatives& value) {
                return value.d_temperature_d_enthalpy_at_pressure;
            });

        reference.clear_query_cache();
        const auto reference_mapping_timing = benchmark(
            iterations,
            [&reference, &unique_ph](const std::size_t index) {
                return reference.evaluate_temperature_with_derivatives(
                    unique_ph(index));
            },
            [](const TemperatureDerivatives& value) {
                return value.temperature_k +
                    value.d_temperature_d_pressure_at_enthalpy +
                    value.d_temperature_d_enthalpy_at_pressure;
            });
        fast.clear_query_cache();
        const auto fast_mapping_timing = benchmark(
            iterations,
            [&fast, &unique_ph](const std::size_t index) {
                return fast.evaluate_temperature_with_derivatives(
                    unique_ph(index));
            },
            [](const TemperatureDerivatives& value) {
                return value.temperature_k +
                    value.d_temperature_d_pressure_at_enthalpy +
                    value.d_temperature_d_enthalpy_at_pressure;
            });

        const double ph_average_speedup =
            reference_ph_timing.at("average_us").get<double>() /
            fast_ph_timing.at("average_us").get<double>();
        const double ph_p99_speedup =
            reference_ph_timing.at("p99_us").get<double>() /
            fast_ph_timing.at("p99_us").get<double>();
        const double derivative_average_speedup =
            reference_derivative_timing.at("average_us").get<double>() /
            fast_derivative_timing.at("average_us").get<double>();
        const double mapping_average_speedup =
            reference_mapping_timing.at("average_us").get<double>() /
            fast_mapping_timing.at("average_us").get<double>();
        const double mapping_p99_speedup =
            reference_mapping_timing.at("p99_us").get<double>() /
            fast_mapping_timing.at("p99_us").get<double>();

        const std::size_t profile_iterations =
            std::max<std::size_t>(100U, iterations / cycle_points.size());
        nlohmann::json mapping_point_profile = nlohmann::json::array();
        for (const NamedPhPoint& named : cycle_points) {
            const auto profiled_point = [&named](const std::size_t index) {
                PhPoint point = named.point;
                point.specific_enthalpy_j_kg +=
                    1.0e-3 * static_cast<double>(index + 1U);
                return point;
            };
            reference.clear_query_cache();
            const auto reference_point_timing = benchmark(
                profile_iterations,
                [&reference, &profiled_point](const std::size_t index) {
                    return reference.evaluate_temperature_with_derivatives(
                        profiled_point(index));
                },
                [](const TemperatureDerivatives& value) {
                    return value.temperature_k;
                });
            fast.clear_query_cache();
            const auto fast_point_timing = benchmark(
                profile_iterations,
                [&fast, &profiled_point](const std::size_t index) {
                    return fast.evaluate_temperature_with_derivatives(
                        profiled_point(index));
                },
                [](const TemperatureDerivatives& value) {
                    return value.temperature_k;
                });
            mapping_point_profile.push_back({
                {"id", named.id},
                {"pressure_pa", named.point.pressure_pa},
                {"specific_enthalpy_j_kg",
                 named.point.specific_enthalpy_j_kg},
                {"temperature_k", reference.evaluate(named.point).temperature_k},
                {"reference", reference_point_timing},
                {"fast", fast_point_timing},
                {"average_speedup",
                 reference_point_timing.at("average_us").get<double>() /
                     fast_point_timing.at("average_us").get<double>()},
            });
        }

        nlohmann::json checks = nlohmann::json::array({
            make_check(
                "cycle_temperature_absolute_k",
                cycle_state_errors.temperature_absolute_k,
                0.25),
            make_check(
                "cycle_density_relative",
                cycle_state_errors.density_relative,
                2.0e-3),
            make_check(
                "cycle_cp_relative",
                cycle_state_errors.cp_relative,
                3.0e-2),
            make_check(
                "critical_density_relative",
                critical_state_errors.density_relative,
                5.0e-3),
            make_check(
                "cycle_dT_dp_h_relative",
                cycle_derivative_errors
                    .d_temperature_d_pressure_at_enthalpy,
                3.0e-2),
            make_check(
                "cycle_dT_dh_p_relative",
                cycle_derivative_errors
                    .d_temperature_d_enthalpy_at_pressure,
                3.0e-2),
            make_check(
                "cycle_mapping_temperature_absolute_k",
                cycle_mapping_temperature_error_k,
                0.25),
            make_check(
                "cycle_mapping_dT_dp_h_relative",
                cycle_mapping_d_temperature_d_pressure_error,
                3.0e-2),
            make_check(
                "cycle_mapping_dT_dh_p_relative",
                cycle_mapping_d_temperature_d_enthalpy_error,
                3.0e-2),
            make_check(
                "minimum_mapping_average_speedup",
                std::max(0.0, 5.0 - mapping_average_speedup),
                0.0),
        });
        const bool candidate = std::ranges::all_of(
            checks,
            [](const nlohmann::json& check) {
                return check.at("passed").get<bool>();
            });

        const nlohmann::json report{
            {"schema_version", 1},
            {"report_type", "pts_co2_fast_engineering_property_characterization"},
            {"status", candidate ? "provisional_candidate" : "not_yet_eligible"},
            {"production_integration", false},
            {"reference_backend", reference.id()},
            {"fast_backend", fast.id()},
            {"fast_mode", fast.evaluation_mode_id()},
            {"library_path", fast.library_path().string()},
            {"library_version", fast.library_version()},
            {"table_cache_directory", fast.table_cache_directory().string()},
            {"initialization_ms", {
                 {"reference", std::chrono::duration<double, std::milli>(
                      reference_finished - reference_started).count()},
                 {"fast", std::chrono::duration<double, std::milli>(
                      fast_finished - fast_started).count()},
             }},
            {"cycle_state_maximum_errors", cycle_state_errors.json()},
            {"cycle_derivative_maximum_errors",
             cycle_derivative_errors.json()},
            {"cycle_temperature_mapping_maximum_errors", {
                 {"temperature_absolute_k",
                  cycle_mapping_temperature_error_k},
                 {"d_temperature_d_pressure_at_enthalpy_relative",
                  cycle_mapping_d_temperature_d_pressure_error},
                 {"d_temperature_d_enthalpy_at_pressure_relative",
                  cycle_mapping_d_temperature_d_enthalpy_error},
             }},
            {"critical_state_maximum_errors", critical_state_errors.json()},
            {"cycle_state_comparison", cycle_comparison},
            {"critical_state_comparison", critical_comparison},
            {"cycle_temperature_mapping_point_profile",
             mapping_point_profile},
            {"timing", {
                 {"reference_unique_ph", reference_ph_timing},
                 {"fast_unique_ph", fast_ph_timing},
                 {"reference_unique_pt", reference_pt_timing},
                 {"fast_unique_pt", fast_pt_timing},
                 {"reference_unique_ph_derivatives",
                  reference_derivative_timing},
                 {"fast_unique_ph_derivatives", fast_derivative_timing},
                 {"reference_unique_ph_temperature_mapping",
                  reference_mapping_timing},
                 {"fast_unique_ph_temperature_mapping",
                  fast_mapping_timing},
             }},
            {"speedup", {
                 {"ph_average", ph_average_speedup},
                 {"ph_p99", ph_p99_speedup},
                 {"ph_derivatives_average", derivative_average_speedup},
                 {"temperature_mapping_average", mapping_average_speedup},
                 {"temperature_mapping_p99", mapping_p99_speedup},
             }},
            {"checks", checks},
            {"scope",
             "property-only feasibility; not authorized for model compilation"},
        };
        write_report(report_path, report);

        std::cout << (candidate ? "CANDIDATE" : "NOT ELIGIBLE")
                  << " fast-engineering CO2 property path\n"
                  << "  Fast initialization: "
                  << report.at("initialization_ms").at("fast") << " ms\n"
                  << "  Cycle max temperature error: "
                  << cycle_state_errors.temperature_absolute_k << " K\n"
                  << "  Cycle max density error: "
                  << 100.0 * cycle_state_errors.density_relative << " %\n"
                  << "  Cycle max Cp error: "
                  << 100.0 * cycle_state_errors.cp_relative << " %\n"
                  << "  PH average speedup: " << ph_average_speedup << "x\n"
                  << "  PH derivative average speedup: "
                  << derivative_average_speedup << "x\n"
                  << "  Temperature mapping average speedup: "
                  << mapping_average_speedup << "x\n"
                  << "  Temperature mapping P99 speedup: "
                  << mapping_p99_speedup << "x\n"
                  << "  Report: " << report_path << '\n';
        return require_candidate && !candidate ? 2 : 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: fast-engineering property characterization: "
                  << error.what() << '\n';
        return 1;
    }
}
