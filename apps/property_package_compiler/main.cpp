#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"
#include "pts/thermo/property_package_compiler.hpp"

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
#include <iterator>
#include <limits>
#include <optional>
#include <ranges>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Json = nlohmann::json;
using pts::thermo::PropertyQuantity;
using pts::thermo::PropertyQuantityMask;

double halton(std::size_t index, const std::size_t base) {
    double fraction = 1.0;
    double result = 0.0;
    while (index > 0U) {
        fraction /= static_cast<double>(base);
        result += fraction * static_cast<double>(index % base);
        index /= base;
    }
    return result;
}

double property_value(
    const pts::thermo::PropertyResult& state,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::pressure:
        return state.pressure_pa;
    case PropertyQuantity::temperature:
        return state.temperature_k;
    case PropertyQuantity::density:
        return state.density_kg_m3;
    case PropertyQuantity::specific_volume:
        return state.specific_volume_m3_kg;
    case PropertyQuantity::specific_enthalpy:
        return state.specific_enthalpy_j_kg;
    case PropertyQuantity::specific_entropy:
        return state.specific_entropy_j_kg_k;
    case PropertyQuantity::specific_internal_energy:
        return state.specific_internal_energy_j_kg;
    case PropertyQuantity::specific_heat_cp:
        return state.specific_heat_cp_j_kg_k;
    case PropertyQuantity::speed_of_sound:
        return state.speed_of_sound_m_s;
    case PropertyQuantity::dynamic_viscosity:
        return state.dynamic_viscosity_pa_s;
    case PropertyQuantity::thermal_conductivity:
        return state.thermal_conductivity_w_m_k;
    case PropertyQuantity::prandtl_number:
        return state.prandtl_number;
    case PropertyQuantity::region:
        return static_cast<double>(state.region);
    }
    return 0.0;
}

std::array<double, 2U> property_gradient_value(
    const pts::thermo::PressureEnthalpyPropertyDerivatives& derivatives,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {
            derivatives.d_temperature_d_pressure_at_enthalpy,
            derivatives.d_temperature_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::density:
        return {
            derivatives.d_density_d_pressure_at_enthalpy,
            derivatives.d_density_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_entropy:
        return {
            derivatives.d_entropy_d_pressure_at_enthalpy,
            derivatives.d_entropy_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_internal_energy:
        return {
            derivatives.d_internal_energy_d_pressure_at_enthalpy,
            derivatives.d_internal_energy_d_enthalpy_at_pressure,
        };
    default:
        throw std::runtime_error(
            "property compiler requested an unsupported gradient quantity");
    }
}

std::array<double, 2U> property_gradient_value(
    const pts::thermo::PressureEntropyEnthalpyDerivatives& derivatives,
    const PropertyQuantity quantity) {
    if (quantity != PropertyQuantity::specific_enthalpy) {
        throw std::runtime_error(
            "pressure-entropy compilation requested an unsupported "
            "gradient quantity");
    }
    return {
        derivatives.d_enthalpy_d_pressure_at_entropy,
        derivatives.d_enthalpy_d_entropy_at_pressure,
    };
}

std::array<double, 2U> property_gradient_value(
    const pts::thermo::PressureEnthalpyTransportDerivatives& derivatives,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {
            derivatives.d_temperature_d_pressure_at_enthalpy,
            derivatives.d_temperature_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_heat_cp:
        return {
            derivatives.d_specific_heat_cp_d_pressure_at_enthalpy,
            derivatives.d_specific_heat_cp_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::dynamic_viscosity:
        return {
            derivatives.d_viscosity_d_pressure_at_enthalpy,
            derivatives.d_viscosity_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::thermal_conductivity:
        return {
            derivatives.d_conductivity_d_pressure_at_enthalpy,
            derivatives.d_conductivity_d_enthalpy_at_pressure,
        };
    default:
        throw std::runtime_error(
            "property compiler requested an unsupported transport gradient "
            "quantity");
    }
}

bool is_transport_gradient_quantity(const PropertyQuantity quantity) {
    return quantity == PropertyQuantity::specific_heat_cp ||
        quantity == PropertyQuantity::dynamic_viscosity ||
        quantity == PropertyQuantity::thermal_conductivity;
}

std::vector<std::array<double, 2U>> pressure_enthalpy_gradient_values(
    const pts::thermo::PropertyBackend& reference,
    const pts::thermo::PressureEnthalpyPoint point,
    const std::vector<PropertyQuantity>& quantities) {
    const bool needs_transport = std::ranges::any_of(
        quantities, is_transport_gradient_quantity);
    const bool needs_thermodynamic = std::ranges::any_of(
        quantities,
        [needs_transport](const PropertyQuantity quantity) {
            return !is_transport_gradient_quantity(quantity) &&
                (quantity != PropertyQuantity::temperature ||
                 !needs_transport);
        });
    std::optional<pts::thermo::PressureEnthalpyPropertyDerivatives>
        thermodynamic;
    std::optional<pts::thermo::PressureEnthalpyTransportDerivatives>
        transport;
    if (needs_transport) {
        transport = reference.evaluate_transport_with_derivatives(point);
    }
    if (needs_thermodynamic) {
        thermodynamic = reference.evaluate_with_derivatives(point);
    }
    std::vector<std::array<double, 2U>> result;
    result.reserve(quantities.size());
    for (const PropertyQuantity quantity : quantities) {
        if (is_transport_gradient_quantity(quantity) ||
            (quantity == PropertyQuantity::temperature && !thermodynamic)) {
            result.push_back(property_gradient_value(*transport, quantity));
        } else {
            result.push_back(
                property_gradient_value(*thermodynamic, quantity));
        }
    }
    return result;
}

std::vector<PropertyQuantity> quantities_in_mask(
    const PropertyQuantityMask mask) {
    std::vector<PropertyQuantity> result;
    for (unsigned int index = 0U;
         index <= static_cast<unsigned int>(PropertyQuantity::region);
         ++index) {
        const auto quantity = static_cast<PropertyQuantity>(index);
        if (pts::thermo::property_quantity_is_requested(mask, quantity)) {
            result.push_back(quantity);
        }
    }
    return result;
}

Json region_statistics_json(
    const pts::thermo::PropertyRegionQueryStatistics& statistics) {
    Json result;
    for (std::size_t index = 0U;
         index < pts::thermo::property_evaluation_region_count;
         ++index) {
        const auto region =
            static_cast<pts::thermo::PropertyEvaluationRegion>(index);
        result[std::string(
            pts::thermo::property_evaluation_region_id(region))] =
            statistics.count(region);
    }
    result["total"] = statistics.total();
    return result;
}

void write_json(const std::filesystem::path& path, const Json& value) {
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error(
            "cannot open property compiler report: " + path.string());
    }
    output << std::setw(2) << value << '\n';
}

Json timing_summary(std::vector<double> samples, const double checksum) {
    std::ranges::sort(samples);
    double total = 0.0;
    for (const double sample : samples) {
        total += sample;
    }
    const auto percentile = [&samples](const double fraction) {
        if (samples.empty()) return 0.0;
        const std::size_t index = std::min(
            static_cast<std::size_t>(
                std::ceil(fraction * static_cast<double>(samples.size()))) -
                1U,
            samples.size() - 1U);
        return samples[index];
    };
    return {
        {"samples", samples.size()},
        {"average_us",
         samples.empty() ? 0.0 : total / static_cast<double>(samples.size())},
        {"p50_us", percentile(0.50)},
        {"p99_us", percentile(0.99)},
        {"maximum_us", samples.empty() ? 0.0 : samples.back()},
        {"checksum", checksum},
    };
}

std::array<double, 2U> derive_backend_entropy_axis(
    const pts::thermo::CoolPropCarbonDioxideBackend& reference) {
    constexpr std::size_t points_per_axis = 64U;
    const auto& envelope = reference.capabilities().validity_envelope;
    const double log_minimum_pressure =
        std::log(envelope.minimum_pressure_pa);
    const double log_maximum_pressure =
        std::log(envelope.maximum_pressure_pa);
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (std::size_t pressure_index = 0U;
         pressure_index < points_per_axis;
         ++pressure_index) {
        const double pressure_fraction = static_cast<double>(pressure_index) /
            static_cast<double>(points_per_axis - 1U);
        const double pressure_pa = std::exp(
            log_minimum_pressure + pressure_fraction *
                (log_maximum_pressure - log_minimum_pressure));
        for (std::size_t temperature_index = 0U;
             temperature_index < points_per_axis;
             ++temperature_index) {
            const double temperature_fraction =
                static_cast<double>(temperature_index) /
                static_cast<double>(points_per_axis - 1U);
            try {
                const auto state = reference.evaluate(
                    pts::thermo::PressureTemperaturePoint{
                        .pressure_pa = pressure_pa,
                        .temperature_k = envelope.minimum_temperature_k +
                            temperature_fraction *
                                (envelope.maximum_temperature_k -
                                 envelope.minimum_temperature_k),
                    });
                if (std::isfinite(state.specific_entropy_j_kg_k)) {
                    minimum = std::min(
                        minimum, state.specific_entropy_j_kg_k);
                    maximum = std::max(
                        maximum, state.specific_entropy_j_kg_k);
                }
            } catch (const std::exception&) {
            }
        }
    }
    if (!std::isfinite(minimum) || !std::isfinite(maximum) ||
        !(minimum < maximum)) {
        throw std::runtime_error(
            "could not derive a pressure-entropy axis from the backend "
            "pressure-temperature envelope");
    }
    const double padding = std::max(100.0, 0.02 * (maximum - minimum));
    return {minimum - padding, maximum + padding};
}

}  // namespace

int main(const int argc, char** argv) {
    CLI::App app{
        "Compile a case-independent adaptive CO2 property package"};
    std::string library_path;
    std::string output_path =
        "out/development/co2-general-pressure-enthalpy-v1.ptsprop";
    std::string report_path =
        "out/development/co2-general-pressure-enthalpy-v1.json";
    std::string input_pair = "pressure-enthalpy";
    std::string profile = "temperature";
    std::string merge_with_path;
    double minimum_specific_entropy_j_kg_k =
        std::numeric_limits<double>::quiet_NaN();
    double maximum_specific_entropy_j_kg_k =
        std::numeric_limits<double>::quiet_NaN();
    std::uint32_t maximum_refinement_level = 7U;
    std::size_t maximum_terminal_cells = 250000U;
    std::size_t validation_points = 2000U;
    std::size_t benchmark_iterations = 2000U;
    double minimum_regular_coverage = 0.80;
    app.add_option("--coolprop-dll", library_path, "CoolProp 8.0.0 x64 DLL")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--output", output_path, "Output .ptsprop package");
    app.add_option("--report-json", report_path, "Compilation report JSON");
    app.add_option(
           "--input-pair",
           input_pair,
           "Compiled coordinates: pressure-enthalpy or pressure-entropy")
        ->check(CLI::IsMember(
            {"pressure-enthalpy", "pressure-entropy"}));
    app.add_option(
           "--profile",
           profile,
           "Output profile: temperature, thermodynamic, transport, complete or "
           "isentropic-enthalpy")
        ->check(CLI::IsMember(
            {"temperature", "thermodynamic", "transport", "complete",
             "isentropic-enthalpy"}));
    app.add_option(
        "--merge-with",
        merge_with_path,
        "Existing compatible .ptsprop whose regions are retained")
        ->check(CLI::ExistingFile);
    app.add_option(
        "--minimum-specific-entropy-j-kg-k",
        minimum_specific_entropy_j_kg_k,
        "Explicit pressure-entropy axis minimum; both entropy limits must "
        "be supplied together");
    app.add_option(
        "--maximum-specific-entropy-j-kg-k",
        maximum_specific_entropy_j_kg_k,
        "Explicit pressure-entropy axis maximum; both entropy limits must "
        "be supplied together");
    app.add_option(
           "--maximum-refinement-level",
           maximum_refinement_level,
           "Maximum quadtree refinement depth")
        ->check(CLI::Range(1U, 12U));
    app.add_option(
           "--maximum-terminal-cells",
           maximum_terminal_cells,
           "Accepted plus omitted leaf-cell budget")
        ->check(CLI::Range(16U, 1000000U));
    app.add_option(
           "--validation-points",
           validation_points,
           "Independent full-envelope Halton points")
        ->check(CLI::Range(100U, 100000U));
    app.add_option(
           "--benchmark-iterations",
           benchmark_iterations,
           "Covered points used for timing")
        ->check(CLI::Range(100U, 100000U));
    app.add_option(
           "--minimum-regular-coverage",
           minimum_regular_coverage,
           "Minimum fraction of valid regular single-phase validation "
           "points covered by the package")
        ->check(CLI::Range(0.0, 1.0));
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    try {
        const auto compilation_started = Clock::now();
        const pts::thermo::CoolPropCarbonDioxideBackend reference(
            library_path);
        pts::thermo::AdaptivePropertyCompilationOptions options;
        if (input_pair == "pressure-enthalpy") {
            if (profile == "isentropic-enthalpy") {
                throw std::invalid_argument(
                    "the isentropic-enthalpy profile requires "
                    "--input-pair pressure-entropy");
            }
            options = pts::thermo::
                make_default_pressure_enthalpy_compilation_options(
                    reference.capabilities());
        } else {
            if (profile != "isentropic-enthalpy") {
                throw std::invalid_argument(
                    "pressure-entropy compilation requires "
                    "--profile isentropic-enthalpy");
            }
            const bool has_minimum =
                std::isfinite(minimum_specific_entropy_j_kg_k);
            const bool has_maximum =
                std::isfinite(maximum_specific_entropy_j_kg_k);
            if (has_minimum != has_maximum) {
                throw std::invalid_argument(
                    "both pressure-entropy axis limits must be supplied "
                    "together");
            }
            const auto entropy_axis = has_minimum
                ? std::array{
                      minimum_specific_entropy_j_kg_k,
                      maximum_specific_entropy_j_kg_k}
                : derive_backend_entropy_axis(reference);
            options = pts::thermo::
                make_pressure_entropy_enthalpy_compilation_options(
                    reference.capabilities(),
                    entropy_axis[0U], entropy_axis[1U]);
        }
        options.maximum_refinement_level = maximum_refinement_level;
        options.maximum_terminal_cells = maximum_terminal_cells;
        if (profile == "temperature") {
            options.fulfilled_quantities =
                pts::thermo::property_quantity_bit(
                    PropertyQuantity::temperature);
        } else if (profile == "transport") {
            options.region_id = "regular_pressure_enthalpy_transport";
            options.fulfilled_quantities =
                pts::thermo::property_quantity_bit(
                    PropertyQuantity::specific_heat_cp) |
                pts::thermo::property_quantity_bit(
                    PropertyQuantity::dynamic_viscosity) |
                pts::thermo::property_quantity_bit(
                    PropertyQuantity::thermal_conductivity);
        } else if (profile == "thermodynamic") {
            options.fulfilled_quantities &=
                ~(pts::thermo::transport_property_quantities);
        }
        std::vector<pts::thermo::PropertyPackageQuantityErrorLimit>
            filtered_limits;
        for (const auto& limit : options.error_limits) {
            if (pts::thermo::property_quantity_is_requested(
                    options.fulfilled_quantities, limit.quantity)) {
                filtered_limits.push_back(limit);
            }
        }
        options.error_limits = std::move(filtered_limits);
        options.gradient_quantities &= options.fulfilled_quantities;
        std::erase_if(
            options.gradient_error_limits,
            [&options](const auto& limit) {
                return !pts::thermo::property_quantity_is_requested(
                    options.gradient_quantities, limit.quantity);
            });

        auto compilation = pts::thermo::compile_adaptive_property_package(
            reference,
            std::string(reference.library_version()),
            "pts_adaptive_property_compiler_0_3_0",
            options);
        if (!merge_with_path.empty()) {
            auto existing = pts::thermo::read_property_package(
                merge_with_path);
            if (existing.medium_id != compilation.package.medium_id ||
                existing.reference_backend_id !=
                    compilation.package.reference_backend_id ||
                existing.reference_backend_version !=
                    compilation.package.reference_backend_version ||
                existing.validity_envelope.minimum_pressure_pa !=
                    compilation.package.validity_envelope.minimum_pressure_pa ||
                existing.validity_envelope.maximum_pressure_pa !=
                    compilation.package.validity_envelope.maximum_pressure_pa ||
                existing.validity_envelope.minimum_temperature_k !=
                    compilation.package.validity_envelope.minimum_temperature_k ||
                existing.validity_envelope.maximum_temperature_k !=
                    compilation.package.validity_envelope.maximum_temperature_k ||
                existing.validity_envelope.minimum_specific_enthalpy_j_kg !=
                    compilation.package.validity_envelope.
                        minimum_specific_enthalpy_j_kg ||
                existing.validity_envelope.maximum_specific_enthalpy_j_kg !=
                    compilation.package.validity_envelope.
                        maximum_specific_enthalpy_j_kg ||
                existing.validity_envelope.rectangular !=
                    compilation.package.validity_envelope.rectangular) {
                throw std::invalid_argument(
                    "--merge-with package does not match the active medium, "
                    "reference backend or validity envelope");
            }
            for (const auto& new_region : compilation.package.regions) {
                if (std::ranges::any_of(
                        existing.regions,
                        [&new_region](const auto& old_region) {
                            return old_region.id == new_region.id;
                        })) {
                    throw std::invalid_argument(
                        "--merge-with package already contains region " +
                        new_region.id);
                }
            }
            existing.generator_id = compilation.package.generator_id;
            existing.regions.insert(
                existing.regions.end(),
                std::make_move_iterator(compilation.package.regions.begin()),
                std::make_move_iterator(compilation.package.regions.end()));
            compilation.package = std::move(existing);
        }
        pts::thermo::write_property_package(
            output_path, compilation.package);
        pts::thermo::PropertyPackageEvaluator evaluator(
            pts::thermo::read_property_package(output_path));
        const auto compilation_finished = Clock::now();

        const auto quantities =
            quantities_in_mask(options.fulfilled_quantities);
        std::vector<double> maximum_absolute_errors(quantities.size(), 0.0);
        std::vector<double> maximum_relative_errors(quantities.size(), 0.0);
        std::vector<double> maximum_normalized_errors(quantities.size(), 0.0);
        const auto gradient_quantities =
            quantities_in_mask(options.gradient_quantities);
        std::vector<std::array<double, 2U>>
            maximum_absolute_gradient_errors(gradient_quantities.size());
        std::vector<std::array<double, 2U>>
            maximum_relative_gradient_errors(gradient_quantities.size());
        std::vector<std::array<double, 2U>>
            maximum_normalized_gradient_errors(gradient_quantities.size());
        std::size_t accepted_reference_points = 0U;
        std::size_t protected_reference_points = 0U;
        std::size_t rejected_reference_points = 0U;
        std::size_t fast_evaluated_points = 0U;
        std::size_t unsafe_fast_acceptances = 0U;
        std::vector<std::array<double, 2U>> covered_points;
        covered_points.reserve(validation_points);
        const double log_pressure_minimum =
            std::log(options.first_axis.minimum);
        const double log_pressure_maximum =
            std::log(options.first_axis.maximum);
        for (std::size_t index = 1U; index <= validation_points; ++index) {
            const double pressure_pa = std::exp(
                log_pressure_minimum + halton(index, 2U) *
                    (log_pressure_maximum - log_pressure_minimum));
            const double second_value = options.second_axis.minimum +
                halton(index, 3U) *
                    (options.second_axis.maximum -
                     options.second_axis.minimum);
            try {
                pts::thermo::PropertyResult reference_state;
                pts::thermo::PropertyPackageEvaluation fast;
                if (options.input_pair == pts::thermo::PropertyInputPair::
                        pressure_specific_enthalpy) {
                    const pts::thermo::PressureEnthalpyPoint point{
                        .pressure_pa = pressure_pa,
                        .specific_enthalpy_j_kg = second_value,
                    };
                    reference_state = reference.evaluate(point);
                    fast = evaluator.evaluate(
                        point,
                        pts::thermo::PropertyEvaluationRequest{
                            .quantities = options.fulfilled_quantities,
                        });
                } else {
                    const pts::thermo::PressureEntropyPoint point{
                        .pressure_pa = pressure_pa,
                        .specific_entropy_j_kg_k = second_value,
                    };
                    reference_state =
                        reference.evaluate_pressure_entropy(point);
                    fast = evaluator.evaluate(
                        point,
                        pts::thermo::PropertyEvaluationRequest{
                            .quantities = options.fulfilled_quantities,
                        });
                }
                const auto classification =
                    reference.classify_region(reference_state);
                const bool regular = classification.region ==
                        pts::thermo::PropertyEvaluationRegion::
                            regular_single_phase &&
                    !classification.requires_high_fidelity_evaluation;
                if (!regular) {
                    ++protected_reference_points;
                    if (fast.status == pts::thermo::
                            PropertyPackageEvaluationStatus::evaluated) {
                        ++unsafe_fast_acceptances;
                    }
                    continue;
                }
                ++accepted_reference_points;
                if (fast.status != pts::thermo::
                        PropertyPackageEvaluationStatus::evaluated) {
                    continue;
                }
                ++fast_evaluated_points;
                covered_points.push_back({pressure_pa, second_value});
                for (std::size_t quantity = 0U;
                     quantity < quantities.size();
                     ++quantity) {
                    const double expected =
                        property_value(reference_state, quantities[quantity]);
                    const double actual = property_value(
                        fast.result.state, quantities[quantity]);
                    const double absolute = std::abs(actual - expected);
                    const double relative = absolute /
                        std::max(std::abs(expected), 1.0e-30);
                    const auto& limit = options.error_limits[quantity];
                    const double normalized = absolute /
                        (limit.maximum_absolute_error +
                         limit.maximum_relative_error * std::abs(expected));
                    maximum_absolute_errors[quantity] = std::max(
                        maximum_absolute_errors[quantity], absolute);
                    maximum_relative_errors[quantity] = std::max(
                        maximum_relative_errors[quantity], relative);
                    maximum_normalized_errors[quantity] = std::max(
                        maximum_normalized_errors[quantity], normalized);
                }
                if (options.gradient_quantities != 0U) {
                    std::vector<std::array<double, 2U>>
                        expected_gradients;
                    expected_gradients.reserve(gradient_quantities.size());
                    pts::thermo::PropertyPackageGradientEvaluation
                        fast_gradient;
                    const auto gradient_request =
                        pts::thermo::PropertyEvaluationRequest{
                            .quantities = options.gradient_quantities,
                        };
                    if (options.input_pair == pts::thermo::PropertyInputPair::
                            pressure_specific_enthalpy) {
                        const pts::thermo::PressureEnthalpyPoint point{
                            .pressure_pa = pressure_pa,
                            .specific_enthalpy_j_kg = second_value,
                        };
                        const auto reference_gradients =
                            pressure_enthalpy_gradient_values(
                                reference, point, gradient_quantities);
                        fast_gradient = evaluator.evaluate_with_gradients(
                            point, gradient_request);
                        expected_gradients = reference_gradients;
                    } else {
                        const pts::thermo::PressureEntropyPoint point{
                            .pressure_pa = pressure_pa,
                            .specific_entropy_j_kg_k = second_value,
                        };
                        const auto reference_gradient = reference.
                            evaluate_isentropic_enthalpy_with_derivatives(
                                point);
                        fast_gradient = evaluator.evaluate_with_gradients(
                            point, gradient_request);
                        for (const auto quantity : gradient_quantities) {
                            expected_gradients.push_back(
                                property_gradient_value(
                                    reference_gradient, quantity));
                        }
                    }
                    if (fast_gradient.evaluation.status !=
                        pts::thermo::PropertyPackageEvaluationStatus::
                            evaluated) {
                        throw std::runtime_error(
                            "a value-covered cell did not provide its "
                            "declared gradient certificate");
                    }
                    for (std::size_t quantity = 0U;
                         quantity < gradient_quantities.size();
                         ++quantity) {
                        const auto expected = expected_gradients[quantity];
                        const std::array actual{
                            property_value(
                                fast_gradient
                                    .derivative_wrt_first_input,
                                gradient_quantities[quantity]),
                            property_value(
                                fast_gradient
                                    .derivative_wrt_second_input,
                                gradient_quantities[quantity]),
                        };
                        const auto& limit =
                            options.gradient_error_limits[quantity];
                        const std::array absolute_limits{
                            limit.first_maximum_absolute_error,
                            limit.second_maximum_absolute_error,
                        };
                        const std::array relative_limits{
                            limit.first_maximum_relative_error,
                            limit.second_maximum_relative_error,
                        };
                        for (std::size_t direction = 0U;
                             direction < 2U;
                             ++direction) {
                            const double absolute = std::abs(
                                actual[direction] - expected[direction]);
                            const double relative = absolute /
                                std::max(
                                    std::abs(expected[direction]), 1.0e-30);
                            const double normalized = absolute /
                                (absolute_limits[direction] +
                                 relative_limits[direction] *
                                     std::abs(expected[direction]));
                            maximum_absolute_gradient_errors[quantity]
                                                            [direction] =
                                std::max(
                                    maximum_absolute_gradient_errors[quantity]
                                                                    [direction],
                                    absolute);
                            maximum_relative_gradient_errors[quantity]
                                                            [direction] =
                                std::max(
                                    maximum_relative_gradient_errors[quantity]
                                                                    [direction],
                                    relative);
                            maximum_normalized_gradient_errors[quantity]
                                                              [direction] =
                                std::max(
                                    maximum_normalized_gradient_errors[quantity]
                                                                      [direction],
                                    normalized);
                        }
                    }
                }
            } catch (const std::exception&) {
                ++rejected_reference_points;
            }
        }

        Json quantity_errors = Json::array();
        double overall_maximum_normalized_error = 0.0;
        for (std::size_t index = 0U; index < quantities.size(); ++index) {
            overall_maximum_normalized_error = std::max(
                overall_maximum_normalized_error,
                maximum_normalized_errors[index]);
            quantity_errors.push_back({
                {"quantity",
                 pts::thermo::property_quantity_id(quantities[index])},
                {"maximum_absolute_error", maximum_absolute_errors[index]},
                {"maximum_relative_error", maximum_relative_errors[index]},
                {"maximum_normalized_error",
                 maximum_normalized_errors[index]},
                {"accepted_limit", 1.0},
            });
        }
        Json gradient_errors = Json::array();
        double overall_maximum_normalized_gradient_error = 0.0;
        for (std::size_t index = 0U;
             index < gradient_quantities.size();
             ++index) {
            overall_maximum_normalized_gradient_error = std::max({
                overall_maximum_normalized_gradient_error,
                maximum_normalized_gradient_errors[index][0U],
                maximum_normalized_gradient_errors[index][1U],
            });
            gradient_errors.push_back({
                {"quantity",
                 pts::thermo::property_quantity_id(
                     gradient_quantities[index])},
                {"first_input", {
                     {"maximum_absolute_error",
                      maximum_absolute_gradient_errors[index][0U]},
                     {"maximum_relative_error",
                      maximum_relative_gradient_errors[index][0U]},
                     {"maximum_normalized_error",
                      maximum_normalized_gradient_errors[index][0U]},
                 }},
                {"second_input", {
                     {"maximum_absolute_error",
                      maximum_absolute_gradient_errors[index][1U]},
                     {"maximum_relative_error",
                      maximum_relative_gradient_errors[index][1U]},
                     {"maximum_normalized_error",
                      maximum_normalized_gradient_errors[index][1U]},
                 }},
                {"accepted_limit", 1.0},
            });
        }
        const double regular_fast_coverage =
            accepted_reference_points == 0U
            ? 0.0
            : static_cast<double>(fast_evaluated_points) /
                static_cast<double>(accepted_reference_points);
        const bool passed = unsafe_fast_acceptances == 0U &&
            overall_maximum_normalized_error <= 1.0 &&
            overall_maximum_normalized_gradient_error <= 1.0 &&
            regular_fast_coverage >= minimum_regular_coverage;

        Json timing = nullptr;
        if (!covered_points.empty()) {
            std::vector<double> reference_samples;
            std::vector<double> fast_samples;
            reference_samples.reserve(benchmark_iterations);
            fast_samples.reserve(benchmark_iterations);
            double reference_checksum = 0.0;
            double fast_checksum = 0.0;
            for (std::size_t index = 0U;
                 index < benchmark_iterations;
                ++index) {
                const auto coordinates =
                    covered_points[index % covered_points.size()];
                const auto reference_start = Clock::now();
                pts::thermo::PropertyResult reference_state;
                if (options.input_pair == pts::thermo::PropertyInputPair::
                        pressure_specific_enthalpy) {
                    reference_state = reference.evaluate(
                        pts::thermo::PressureEnthalpyPoint{
                            .pressure_pa = coordinates[0U],
                            .specific_enthalpy_j_kg = coordinates[1U],
                        });
                } else {
                    reference_state = reference.evaluate_pressure_entropy(
                        pts::thermo::PressureEntropyPoint{
                            .pressure_pa = coordinates[0U],
                            .specific_entropy_j_kg_k = coordinates[1U],
                        });
                }
                const auto reference_end = Clock::now();
                reference_checksum += property_value(
                    reference_state, quantities.front());
                reference_samples.push_back(
                    std::chrono::duration<double, std::micro>(
                        reference_end - reference_start).count());

                const auto fast_start = Clock::now();
                const auto request = pts::thermo::PropertyEvaluationRequest{
                    .quantities = options.fulfilled_quantities,
                };
                const auto fast = options.input_pair ==
                        pts::thermo::PropertyInputPair::
                            pressure_specific_enthalpy
                    ? evaluator.evaluate(
                          pts::thermo::PressureEnthalpyPoint{
                              .pressure_pa = coordinates[0U],
                              .specific_enthalpy_j_kg = coordinates[1U],
                          },
                          request)
                    : evaluator.evaluate(
                          pts::thermo::PressureEntropyPoint{
                              .pressure_pa = coordinates[0U],
                              .specific_entropy_j_kg_k = coordinates[1U],
                          },
                          request);
                const auto fast_end = Clock::now();
                fast_checksum += property_value(
                    fast.result.state, quantities.front());
                fast_samples.push_back(
                    std::chrono::duration<double, std::micro>(
                        fast_end - fast_start).count());
            }
            timing = {
                {"reference_heos",
                 timing_summary(
                     std::move(reference_samples), reference_checksum)},
                {"property_package",
                 timing_summary(std::move(fast_samples), fast_checksum)},
            };
            if (options.gradient_quantities != 0U) {
                std::vector<double> reference_gradient_samples;
                std::vector<double> fast_gradient_samples;
                reference_gradient_samples.reserve(benchmark_iterations);
                fast_gradient_samples.reserve(benchmark_iterations);
                double reference_gradient_checksum = 0.0;
                double fast_gradient_checksum = 0.0;
                for (std::size_t index = 0U;
                     index < benchmark_iterations;
                     ++index) {
                    const auto coordinates =
                        covered_points[index % covered_points.size()];
                    const auto reference_start = Clock::now();
                    double reference_gradient_value = 0.0;
                    if (options.input_pair == pts::thermo::PropertyInputPair::
                            pressure_specific_enthalpy) {
                        const auto reference_gradients =
                            pressure_enthalpy_gradient_values(
                                reference,
                                pts::thermo::PressureEnthalpyPoint{
                                    .pressure_pa = coordinates[0U],
                                    .specific_enthalpy_j_kg =
                                        coordinates[1U],
                                },
                                gradient_quantities);
                        for (const auto& gradient : reference_gradients) {
                            reference_gradient_value +=
                                gradient[0U] + gradient[1U];
                        }
                    } else {
                        const auto reference_gradient = reference.
                            evaluate_isentropic_enthalpy_with_derivatives(
                                pts::thermo::PressureEntropyPoint{
                                    .pressure_pa = coordinates[0U],
                                    .specific_entropy_j_kg_k =
                                        coordinates[1U],
                                });
                        reference_gradient_value =
                            reference_gradient.specific_enthalpy_j_kg +
                            reference_gradient.
                                d_enthalpy_d_entropy_at_pressure;
                    }
                    const auto reference_end = Clock::now();
                    reference_gradient_checksum += reference_gradient_value;
                    reference_gradient_samples.push_back(
                        std::chrono::duration<double, std::micro>(
                            reference_end - reference_start).count());

                    const auto fast_start = Clock::now();
                    const auto request =
                        pts::thermo::PropertyEvaluationRequest{
                            .quantities = options.gradient_quantities,
                        };
                    const auto fast_gradient = options.input_pair ==
                            pts::thermo::PropertyInputPair::
                                pressure_specific_enthalpy
                        ? evaluator.evaluate_with_gradients(
                              pts::thermo::PressureEnthalpyPoint{
                                  .pressure_pa = coordinates[0U],
                                  .specific_enthalpy_j_kg = coordinates[1U],
                              },
                              request)
                        : evaluator.evaluate_with_gradients(
                              pts::thermo::PressureEntropyPoint{
                                  .pressure_pa = coordinates[0U],
                                  .specific_entropy_j_kg_k = coordinates[1U],
                              },
                              request);
                    const auto fast_end = Clock::now();
                    if (options.input_pair == pts::thermo::PropertyInputPair::
                            pressure_specific_enthalpy) {
                        for (const auto quantity : gradient_quantities) {
                            fast_gradient_checksum += property_value(
                                fast_gradient.derivative_wrt_first_input,
                                quantity);
                            fast_gradient_checksum += property_value(
                                fast_gradient.derivative_wrt_second_input,
                                quantity);
                        }
                    } else {
                        fast_gradient_checksum +=
                            fast_gradient.evaluation.result.state.
                                specific_enthalpy_j_kg +
                            fast_gradient.derivative_wrt_second_input.
                                specific_enthalpy_j_kg;
                    }
                    fast_gradient_samples.push_back(
                        std::chrono::duration<double, std::micro>(
                            fast_end - fast_start).count());
                }
                timing["reference_heos_with_gradients"] = timing_summary(
                    std::move(reference_gradient_samples),
                    reference_gradient_checksum);
                timing["property_package_with_gradients"] = timing_summary(
                    std::move(fast_gradient_samples),
                    fast_gradient_checksum);
            }
        }

        const auto& statistics = compilation.statistics;
        const Json report{
            {"schema_version", 2},
            {"report_type", "pts_adaptive_property_package_compilation"},
            {"status", passed ? "pass" : "validation_miss"},
            {"production_integration", false},
            {"default_model_integration", false},
            {"experimental_model_integration", true},
            {"input_pair",
             pts::thermo::property_input_pair_id(options.input_pair)},
            {"profile", profile},
            {"merged_with", merge_with_path.empty()
                 ? Json(nullptr)
                 : Json(std::filesystem::absolute(merge_with_path).string())},
            {"package_regions", compilation.package.regions.size()},
            {"compiled_axes", {
                 {"first", {
                      {"quantity", pts::thermo::property_quantity_id(
                           options.first_axis.quantity)},
                      {"minimum", options.first_axis.minimum},
                      {"maximum", options.first_axis.maximum},
                  }},
                 {"second", {
                      {"quantity", pts::thermo::property_quantity_id(
                           options.second_axis.quantity)},
                      {"minimum", options.second_axis.minimum},
                      {"maximum", options.second_axis.maximum},
                  }},
             }},
            {"package", std::filesystem::absolute(output_path).string()},
            {"package_bytes", std::filesystem::file_size(output_path)},
            {"reference_backend", {
                 {"id", reference.id()},
                 {"version", reference.library_version()},
             }},
            {"compilation_elapsed_s",
             std::chrono::duration<double>(
                 compilation_finished - compilation_started).count()},
            {"compilation", {
                 {"maximum_refinement_level", maximum_refinement_level},
                 {"attempted_cells", statistics.attempted_cells},
                 {"accepted_cells", statistics.accepted_cells},
                 {"subdivided_cells", statistics.subdivided_cells},
                 {"omitted_cells_at_maximum_depth",
                  statistics.omitted_cells_at_maximum_depth},
                 {"reference_queries", statistics.reference_queries},
                 {"reference_cache_hits",
                  statistics.reference_cache_hits},
                 {"rejected_reference_queries",
                  statistics.rejected_reference_queries},
                 {"reference_regions",
                  region_statistics_json(statistics.reference_regions)},
                 {"deepest_accepted_refinement_level",
                  statistics.deepest_accepted_refinement_level},
                 {"maximum_accepted_normalized_error",
                  statistics.maximum_accepted_normalized_error},
                 {"maximum_accepted_normalized_gradient_error",
                  statistics.maximum_accepted_normalized_gradient_error},
                 {"rectangular_fast_path_fraction",
                  statistics.rectangular_fast_path_fraction},
             }},
            {"independent_validation", {
                 {"requested_points", validation_points},
                 {"regular_reference_points", accepted_reference_points},
                 {"protected_reference_points", protected_reference_points},
                 {"rejected_reference_points", rejected_reference_points},
                 {"fast_evaluated_points", fast_evaluated_points},
                 {"regular_fast_coverage_fraction",
                  regular_fast_coverage},
                 {"minimum_regular_coverage_fraction",
                  minimum_regular_coverage},
                 {"unsafe_fast_acceptances", unsafe_fast_acceptances},
                 {"maximum_normalized_error",
                  overall_maximum_normalized_error},
                 {"maximum_normalized_gradient_error",
                  overall_maximum_normalized_gradient_error},
                 {"quantity_errors", quantity_errors},
                 {"gradient_errors", gradient_errors},
             }},
            {"timing", timing},
        };
        write_json(report_path, report);
        std::cout
            << (passed ? "PASS" : "VALIDATION MISS")
            << " adaptive CO2 property package\n"
            << "  Input pair: "
            << pts::thermo::property_input_pair_id(options.input_pair) << '\n'
            << "  Profile: " << profile << '\n'
            << "  Cells accepted/omitted: "
            << statistics.accepted_cells << "/"
            << statistics.omitted_cells_at_maximum_depth << '\n'
            << "  Regular validation coverage: "
            << fast_evaluated_points << "/"
            << accepted_reference_points << " (minimum "
            << minimum_regular_coverage << ")\n"
            << "  Maximum normalized error: "
            << overall_maximum_normalized_error << '\n'
            << "  Maximum normalized gradient error: "
            << overall_maximum_normalized_gradient_error << '\n'
            << "  Unsafe protected-state accepts: "
            << unsafe_fast_acceptances << '\n'
            << "  Package: " << output_path << '\n'
            << "  Report: " << report_path << '\n';
        return passed ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
