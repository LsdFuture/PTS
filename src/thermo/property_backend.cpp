#include "pts/thermo/property_backend.hpp"

#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"
#include "pts/thermo/coolprop_water_steam_backend.hpp"
#include "pts/thermo/seuif97_backend.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>

namespace pts::thermo {

void PropertyRegionQueryStatistics::record(
    const PropertyEvaluationRegion region) noexcept {
    const std::size_t index = static_cast<std::size_t>(region);
    if (index < queries.size()) {
        ++queries[index];
    }
}

void PropertyRegionQueryStatistics::clear() noexcept {
    queries.fill(0U);
}

std::uint64_t PropertyRegionQueryStatistics::count(
    const PropertyEvaluationRegion region) const noexcept {
    const std::size_t index = static_cast<std::size_t>(region);
    return index < queries.size() ? queries[index] : 0U;
}

std::uint64_t PropertyRegionQueryStatistics::total() const noexcept {
    return std::accumulate(
        queries.begin(), queries.end(), std::uint64_t{0U});
}

bool supports_property_input_pair(
    const PropertyBackendCapabilities& capabilities,
    const PropertyInputPair input_pair) noexcept {
    return std::ranges::find(capabilities.input_pairs, input_pair) !=
        capabilities.input_pairs.end();
}

bool supports_property_quantity(
    const PropertyBackendCapabilities& capabilities,
    const PropertyQuantity quantity) noexcept {
    return std::ranges::find(capabilities.quantities, quantity) !=
        capabilities.quantities.end();
}

std::span<const PropertyBackendCapabilities>
available_property_backend_capabilities() noexcept {
    static const std::array capabilities{
        seuif97_backend_capabilities(),
        coolprop_water_steam_backend_capabilities(),
        coolprop_carbon_dioxide_backend_capabilities(),
    };
    return capabilities;
}

const PropertyBackendCapabilities* find_property_backend_capabilities(
    const std::string_view backend_id) noexcept {
    const auto capabilities = available_property_backend_capabilities();
    const auto found = std::ranges::find(
        capabilities, backend_id, &PropertyBackendCapabilities::backend_id);
    return found == capabilities.end() ? nullptr : &*found;
}

bool PropertyBackend::is_compatible_with(
    const PropertyBackend& other) const noexcept {
    return id() == other.id() &&
        capabilities().medium_id == other.capabilities().medium_id;
}

RequestedPropertyResult PropertyBackend::evaluate_requested(
    const PressureTemperaturePoint point,
    const PropertyEvaluationRequest request) const {
    if ((request.quantities & ~all_property_quantities) != 0U) {
        throw std::invalid_argument(
            "property request contains an unknown quantity bit");
    }
    return {
        .state = evaluate(point),
        .fulfilled_quantities = all_property_quantities,
    };
}

RequestedPropertyResult PropertyBackend::evaluate_requested(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const {
    if ((request.quantities & ~all_property_quantities) != 0U) {
        throw std::invalid_argument(
            "property request contains an unknown quantity bit");
    }
    return {
        .state = evaluate(point),
        .fulfilled_quantities = all_property_quantities,
    };
}

RequestedPropertyResult PropertyBackend::evaluate_requested(
    const PressureEntropyPoint point,
    const PropertyEvaluationRequest request) const {
    if ((request.quantities & ~all_property_quantities) != 0U) {
        throw std::invalid_argument(
            "property request contains an unknown quantity bit");
    }
    return {
        .state = evaluate_pressure_entropy(point),
        .fulfilled_quantities = all_property_quantities,
    };
}

PropertyRegionClassification PropertyBackend::classify_region(
    const PressureTemperaturePoint) const noexcept {
    return {};
}

PropertyRegionClassification PropertyBackend::classify_region(
    const PressureEnthalpyPoint) const noexcept {
    return {};
}

PropertyRegionClassification PropertyBackend::classify_region(
    const PropertyResult& state) const noexcept {
    if (!std::isfinite(state.pressure_pa) ||
        !std::isfinite(state.temperature_k)) {
        return {
            .region = PropertyEvaluationRegion::outside_supported_domain,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = 1.0,
        };
    }
    return {};
}

PropertyResult PropertyBackend::evaluate_pressure_entropy(
    const PressureEntropyPoint point) const {
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.specific_entropy_j_kg_k)) {
        throw std::invalid_argument(
            "property backend requires finite pressure-entropy inputs");
    }
    const auto& envelope = capabilities().validity_envelope;
    double lower = envelope.minimum_specific_enthalpy_j_kg;
    double upper = envelope.maximum_specific_enthalpy_j_kg;
    PropertyResult lower_state = evaluate(
        PressureEnthalpyPoint{point.pressure_pa, lower});
    PropertyResult upper_state = evaluate(
        PressureEnthalpyPoint{point.pressure_pa, upper});
    if (point.specific_entropy_j_kg_k < lower_state.specific_entropy_j_kg_k ||
        point.specific_entropy_j_kg_k > upper_state.specific_entropy_j_kg_k) {
        throw std::out_of_range(
            "pressure-entropy state is outside the property-backend envelope");
    }
    for (std::size_t iteration = 0U; iteration < 80U; ++iteration) {
        const double middle = 0.5 * (lower + upper);
        const PropertyResult state = evaluate(
            PressureEnthalpyPoint{point.pressure_pa, middle});
        const double residual =
            state.specific_entropy_j_kg_k - point.specific_entropy_j_kg_k;
        if (std::abs(residual) <=
            1.0e-10 * std::max(std::abs(point.specific_entropy_j_kg_k), 1.0)) {
            return state;
        }
        if (residual < 0.0) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return evaluate(PressureEnthalpyPoint{
        point.pressure_pa, 0.5 * (lower + upper)});
}

PressureEntropyEnthalpyDerivatives
PropertyBackend::evaluate_isentropic_enthalpy_with_derivatives(
    const PressureEntropyPoint point) const {
    const PropertyResult state = evaluate_pressure_entropy(point);
    const PressureEnthalpyPropertyDerivatives derivatives =
        evaluate_with_derivatives(
        PressureEnthalpyPoint{
            .pressure_pa = state.pressure_pa,
            .specific_enthalpy_j_kg = state.specific_enthalpy_j_kg,
        });
    return {
        .specific_enthalpy_j_kg = state.specific_enthalpy_j_kg,
        .d_enthalpy_d_pressure_at_entropy =
            -derivatives.d_entropy_d_pressure_at_enthalpy /
            derivatives.d_entropy_d_enthalpy_at_pressure,
        .d_enthalpy_d_entropy_at_pressure =
            1.0 / derivatives.d_entropy_d_enthalpy_at_pressure,
    };
}

PressureEnthalpyPropertyDerivatives
PropertyBackend::evaluate_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const PropertyResult base = evaluate(point);
    const auto& envelope = capabilities().validity_envelope;

    const auto finite_difference = [&] (
        const bool pressure_coordinate,
        const double coordinate,
        const double minimum,
        const double maximum,
        const auto value_of) {
        const double step = std::max(std::abs(coordinate) * 1.0e-6, 1.0e-3);
        const double lower = std::max(minimum, coordinate - step);
        const double upper = std::min(maximum, coordinate + step);
        std::optional<PropertyResult> lower_state;
        std::optional<PropertyResult> upper_state;
        if (lower < coordinate) {
            try {
                lower_state = pressure_coordinate
                    ? evaluate(PressureEnthalpyPoint{
                          lower, point.specific_enthalpy_j_kg})
                    : evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, lower});
            } catch (const std::exception&) {
            }
        }
        if (upper > coordinate) {
            try {
                upper_state = pressure_coordinate
                    ? evaluate(PressureEnthalpyPoint{
                          upper, point.specific_enthalpy_j_kg})
                    : evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, upper});
            } catch (const std::exception&) {
            }
        }
        if (lower_state.has_value() && upper_state.has_value()) {
            return (value_of(*upper_state) - value_of(*lower_state)) /
                (upper - lower);
        }
        if (upper_state.has_value()) {
            return (value_of(*upper_state) - value_of(base)) /
                (upper - coordinate);
        }
        if (lower_state.has_value()) {
            return (value_of(base) - value_of(*lower_state)) /
                (coordinate - lower);
        }
        throw std::out_of_range(
            "property backend cannot evaluate a local pressure-enthalpy "
            "derivative inside its valid domain");
    };

    const auto density_of = [] (const PropertyResult& state) {
        return state.density_kg_m3;
    };
    const auto temperature_of = [] (const PropertyResult& state) {
        return state.temperature_k;
    };
    const auto internal_energy_of = [] (const PropertyResult& state) {
        return state.specific_internal_energy_j_kg;
    };
    const auto entropy_of = [] (const PropertyResult& state) {
        return state.specific_entropy_j_kg_k;
    };
    return {
        .state = base,
        .d_temperature_d_pressure_at_enthalpy = finite_difference(
            true,
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa,
            temperature_of),
        .d_temperature_d_enthalpy_at_pressure = finite_difference(
            false,
            point.specific_enthalpy_j_kg,
            envelope.minimum_specific_enthalpy_j_kg,
            envelope.maximum_specific_enthalpy_j_kg,
            temperature_of),
        .d_density_d_pressure_at_enthalpy = finite_difference(
            true,
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa,
            density_of),
        .d_density_d_enthalpy_at_pressure = finite_difference(
            false,
            point.specific_enthalpy_j_kg,
            envelope.minimum_specific_enthalpy_j_kg,
            envelope.maximum_specific_enthalpy_j_kg,
            density_of),
        .d_internal_energy_d_pressure_at_enthalpy = finite_difference(
            true,
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa,
            internal_energy_of),
        .d_internal_energy_d_enthalpy_at_pressure = finite_difference(
            false,
            point.specific_enthalpy_j_kg,
            envelope.minimum_specific_enthalpy_j_kg,
            envelope.maximum_specific_enthalpy_j_kg,
            internal_energy_of),
        .d_entropy_d_pressure_at_enthalpy = finite_difference(
            true,
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa,
            entropy_of),
        .d_entropy_d_enthalpy_at_pressure = finite_difference(
            false,
            point.specific_enthalpy_j_kg,
            envelope.minimum_specific_enthalpy_j_kg,
            envelope.maximum_specific_enthalpy_j_kg,
            entropy_of),
    };
}

RequestedPropertyDerivativeResult
PropertyBackend::evaluate_requested_with_derivatives(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const {
    constexpr PropertyQuantityMask supported_quantities =
        property_quantity_bit(PropertyQuantity::pressure) |
        property_quantity_bit(PropertyQuantity::temperature) |
        property_quantity_bit(PropertyQuantity::density) |
        property_quantity_bit(PropertyQuantity::specific_enthalpy) |
        property_quantity_bit(PropertyQuantity::specific_entropy) |
        property_quantity_bit(PropertyQuantity::specific_internal_energy);
    if ((request.quantities & ~supported_quantities) != 0U) {
        throw std::invalid_argument(
            "requested pressure-enthalpy derivative quantity is unsupported");
    }
    const PressureEnthalpyPropertyDerivatives full =
        evaluate_with_derivatives(point);
    PropertyResult first;
    PropertyResult second;
    first.pressure_pa = 1.0;
    second.specific_enthalpy_j_kg = 1.0;
    first.temperature_k = full.d_temperature_d_pressure_at_enthalpy;
    second.temperature_k = full.d_temperature_d_enthalpy_at_pressure;
    first.density_kg_m3 = full.d_density_d_pressure_at_enthalpy;
    second.density_kg_m3 = full.d_density_d_enthalpy_at_pressure;
    first.specific_entropy_j_kg_k =
        full.d_entropy_d_pressure_at_enthalpy;
    second.specific_entropy_j_kg_k =
        full.d_entropy_d_enthalpy_at_pressure;
    first.specific_internal_energy_j_kg =
        full.d_internal_energy_d_pressure_at_enthalpy;
    second.specific_internal_energy_j_kg =
        full.d_internal_energy_d_enthalpy_at_pressure;
    return {
        .result = {
            .state = full.state,
            .fulfilled_quantities = request.quantities,
        },
        .derivative_wrt_pressure_at_enthalpy = first,
        .derivative_wrt_enthalpy_at_pressure = second,
    };
}

PressureEnthalpyTemperatureDerivatives
PropertyBackend::evaluate_temperature_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const PressureEnthalpyPropertyDerivatives result =
        evaluate_with_derivatives(point);
    return {
        .temperature_k = result.state.temperature_k,
        .d_temperature_d_pressure_at_enthalpy =
            result.d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy_at_pressure =
            result.d_temperature_d_enthalpy_at_pressure,
    };
}

PressureEnthalpyTransportDerivatives
PropertyBackend::evaluate_transport_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const PressureEnthalpyPropertyDerivatives thermodynamic =
        evaluate_with_derivatives(point);
    const auto& envelope = capabilities().validity_envelope;

    const auto neighboring_state = [&] (
        const bool pressure_coordinate,
        const double coordinate,
        const double minimum,
        const double maximum) {
        const double step = std::max(std::abs(coordinate) * 1.0e-6, 1.0e-3);
        const double lower = std::max(minimum, coordinate - step);
        const double upper = std::min(maximum, coordinate + step);
        std::optional<PropertyResult> lower_state;
        std::optional<PropertyResult> upper_state;
        if (lower < coordinate) {
            try {
                lower_state = pressure_coordinate
                    ? evaluate(PressureEnthalpyPoint{
                          lower, point.specific_enthalpy_j_kg})
                    : evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, lower});
            } catch (const std::exception&) {
            }
        }
        if (upper > coordinate) {
            try {
                upper_state = pressure_coordinate
                    ? evaluate(PressureEnthalpyPoint{
                          upper, point.specific_enthalpy_j_kg})
                    : evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, upper});
            } catch (const std::exception&) {
            }
        }
        return std::tuple{
            coordinate, lower, upper, lower_state, upper_state};
    };
    const auto pressure_states = neighboring_state(
        true,
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa);
    const auto enthalpy_states = neighboring_state(
        false,
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg);
    const auto derivative = [&] (const auto& states, const auto value_of) {
        const auto& [coordinate, lower, upper, lower_state, upper_state] =
            states;
        if (lower_state.has_value() && upper_state.has_value()) {
            return (value_of(*upper_state) - value_of(*lower_state)) /
                (upper - lower);
        }
        if (upper_state.has_value()) {
            return (value_of(*upper_state) -
                    value_of(thermodynamic.state)) /
                (upper - coordinate);
        }
        if (lower_state.has_value()) {
            return (value_of(thermodynamic.state) -
                    value_of(*lower_state)) /
                (coordinate - lower);
        }
        throw std::out_of_range(
            "property backend cannot evaluate local transport derivatives");
    };
    const auto viscosity = [] (const PropertyResult& state) {
        return state.dynamic_viscosity_pa_s;
    };
    const auto conductivity = [] (const PropertyResult& state) {
        return state.thermal_conductivity_w_m_k;
    };
    const auto specific_heat = [] (const PropertyResult& state) {
        return state.specific_heat_cp_j_kg_k;
    };
    return {
        .state = thermodynamic.state,
        .d_temperature_d_pressure_at_enthalpy =
            thermodynamic.d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy_at_pressure =
            thermodynamic.d_temperature_d_enthalpy_at_pressure,
        .d_viscosity_d_pressure_at_enthalpy =
            derivative(pressure_states, viscosity),
        .d_viscosity_d_enthalpy_at_pressure =
            derivative(enthalpy_states, viscosity),
        .d_conductivity_d_pressure_at_enthalpy =
            derivative(pressure_states, conductivity),
        .d_conductivity_d_enthalpy_at_pressure =
            derivative(enthalpy_states, conductivity),
        .d_specific_heat_cp_d_pressure_at_enthalpy =
            derivative(pressure_states, specific_heat),
        .d_specific_heat_cp_d_enthalpy_at_pressure =
            derivative(enthalpy_states, specific_heat),
    };
}

void PropertyBackend::evaluate_batch(
    const std::span<const PressureTemperaturePoint> points,
    const std::span<PropertyResult> results) const {
    if (points.size() != results.size()) {
        throw std::invalid_argument(
            "property batch input and output sizes must match");
    }
    for (std::size_t index = 0; index < points.size(); ++index) {
        results[index] = evaluate(points[index]);
    }
}

void PropertyBackend::evaluate_batch(
    const std::span<const PressureEnthalpyPoint> points,
    const std::span<PropertyResult> results) const {
    if (points.size() != results.size()) {
        throw std::invalid_argument(
            "property batch input and output sizes must match");
    }
    for (std::size_t index = 0; index < points.size(); ++index) {
        results[index] = evaluate(points[index]);
    }
}

}  // namespace pts::thermo
