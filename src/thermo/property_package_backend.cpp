#include "pts/thermo/property_package_backend.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace pts::thermo {
namespace {

bool envelopes_are_equal(
    const PropertyValidityEnvelope& first,
    const PropertyValidityEnvelope& second) noexcept {
    return first.minimum_pressure_pa == second.minimum_pressure_pa &&
        first.maximum_pressure_pa == second.maximum_pressure_pa &&
        first.minimum_temperature_k == second.minimum_temperature_k &&
        first.maximum_temperature_k == second.maximum_temperature_k &&
        first.minimum_specific_enthalpy_j_kg ==
            second.minimum_specific_enthalpy_j_kg &&
        first.maximum_specific_enthalpy_j_kg ==
            second.maximum_specific_enthalpy_j_kg &&
        first.rectangular == second.rectangular;
}

constexpr PropertyQuantityMask full_derivative_quantities =
    property_quantity_bit(PropertyQuantity::pressure) |
    property_quantity_bit(PropertyQuantity::temperature) |
    property_quantity_bit(PropertyQuantity::density) |
    property_quantity_bit(PropertyQuantity::specific_enthalpy) |
    property_quantity_bit(PropertyQuantity::specific_entropy) |
    property_quantity_bit(PropertyQuantity::specific_internal_energy);

constexpr PropertyQuantityMask transport_derivative_quantities =
    property_quantity_bit(PropertyQuantity::specific_heat_cp) |
    property_quantity_bit(PropertyQuantity::dynamic_viscosity) |
    property_quantity_bit(PropertyQuantity::thermal_conductivity);

}  // namespace

PropertyPackageBackedBackend::PropertyPackageBackedBackend(
    std::shared_ptr<const PropertyBackend> authoritative_backend,
    CompiledPropertyPackage package,
    std::string backend_id,
    std::string authoritative_reference_backend_id)
    : authoritative_backend_(std::move(authoritative_backend)),
      evaluator_(std::move(package)) {
    if (authoritative_backend_ == nullptr) {
        throw std::invalid_argument(
            "property-package backend requires an authoritative backend");
    }
    const auto& loaded = evaluator_.package();
    const auto& authoritative_capabilities =
        authoritative_backend_->capabilities();
    const std::string_view reference_backend_id =
        authoritative_reference_backend_id.empty()
        ? authoritative_backend_->id()
        : std::string_view(authoritative_reference_backend_id);
    if (loaded.reference_backend_id != reference_backend_id ||
        loaded.medium_id != authoritative_capabilities.medium_id ||
        !envelopes_are_equal(
            loaded.validity_envelope,
            authoritative_capabilities.validity_envelope)) {
        throw PropertyPackageError(
            "property package does not match the authoritative backend id, "
            "medium or validity envelope");
    }
    id_ = backend_id.empty()
        ? "ptsprop_v1_with_" + std::string(authoritative_backend_->id())
        : std::move(backend_id);
    capabilities_ = authoritative_capabilities;
    capabilities_.backend_id = id_;
}

std::string_view PropertyPackageBackedBackend::id() const noexcept {
    return id_;
}

const PropertyBackendCapabilities&
PropertyPackageBackedBackend::capabilities() const noexcept {
    return capabilities_;
}

bool PropertyPackageBackedBackend::is_compatible_with(
    const PropertyBackend& other) const noexcept {
    const auto* typed =
        dynamic_cast<const PropertyPackageBackedBackend*>(&other);
    if (typed == nullptr) {
        return false;
    }
    const auto& first = evaluator_.package();
    const auto& second = typed->evaluator_.package();
    return authoritative_backend_->is_compatible_with(
               *typed->authoritative_backend_) &&
        first.reference_backend_version == second.reference_backend_version &&
        first.generator_id == second.generator_id;
}

PropertyResult PropertyPackageBackedBackend::evaluate(
    const PressureTemperaturePoint point) const {
    return authoritative_backend_->evaluate(point);
}

PropertyResult PropertyPackageBackedBackend::evaluate(
    const PressureEnthalpyPoint point) const {
    // The complete PropertyResult includes a backend-specific region field.
    // Preserve that contract by using the authoritative path; fast consumers
    // use evaluate_requested() or one of the derivative contracts below.
    return authoritative_backend_->evaluate(point);
}

RequestedPropertyResult PropertyPackageBackedBackend::evaluate_requested(
    const PressureTemperaturePoint point,
    const PropertyEvaluationRequest request) const {
    return authoritative_backend_->evaluate_requested(point, request);
}

RequestedPropertyResult PropertyPackageBackedBackend::evaluate_requested(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const {
    ++statistics_.requested_value_attempts;
    const PropertyPackageEvaluation fast = evaluator_.evaluate(point, request);
    if (fast.status == PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.requested_value_successes;
        return fast.result;
    }
    ++statistics_.requested_value_fallbacks;
    record_fallback(fast.status);
    return authoritative_backend_->evaluate_requested(point, request);
}

RequestedPropertyResult PropertyPackageBackedBackend::evaluate_requested(
    const PressureEntropyPoint point,
    const PropertyEvaluationRequest request) const {
    ++statistics_.requested_value_attempts;
    ++statistics_.pressure_entropy_value_attempts;
    const PropertyPackageEvaluation fast = evaluator_.evaluate(point, request);
    if (fast.status == PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.requested_value_successes;
        ++statistics_.pressure_entropy_value_successes;
        return fast.result;
    }
    ++statistics_.requested_value_fallbacks;
    ++statistics_.pressure_entropy_value_fallbacks;
    record_fallback(fast.status);
    return authoritative_backend_->evaluate_requested(point, request);
}

PropertyResult PropertyPackageBackedBackend::evaluate_pressure_entropy(
    const PressureEntropyPoint point) const {
    return authoritative_backend_->evaluate_pressure_entropy(point);
}

PressureEntropyEnthalpyDerivatives
PropertyPackageBackedBackend::
    evaluate_isentropic_enthalpy_with_derivatives(
        const PressureEntropyPoint point) const {
    ++statistics_.requested_value_attempts;
    ++statistics_.pressure_entropy_value_attempts;
    const PropertyPackageGradientEvaluation fast_with_gradients =
        evaluator_.evaluate_with_gradients(
            point,
            PropertyEvaluationRequest{
                .quantities = property_quantity_bit(
                    PropertyQuantity::specific_enthalpy),
            });
    if (fast_with_gradients.evaluation.status ==
        PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.requested_value_successes;
        ++statistics_.pressure_entropy_value_successes;
        return {
            .specific_enthalpy_j_kg = fast_with_gradients.evaluation
                .result.state.specific_enthalpy_j_kg,
            .d_enthalpy_d_pressure_at_entropy = fast_with_gradients
                .derivative_wrt_first_input.specific_enthalpy_j_kg,
            .d_enthalpy_d_entropy_at_pressure = fast_with_gradients
                .derivative_wrt_second_input.specific_enthalpy_j_kg,
        };
    }

    // Version-1 packages without certified p-s gradients remain usable: keep
    // their certified enthalpy value and obtain the derivatives from the
    // pressure-enthalpy path. Newly generated packages use the branch above.
    const PropertyPackageEvaluation fast = evaluator_.evaluate(
        point,
        PropertyEvaluationRequest{
            .quantities = property_quantity_bit(
                PropertyQuantity::specific_enthalpy),
        });
    if (fast.status == PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.requested_value_successes;
        ++statistics_.pressure_entropy_value_successes;
        const PressureEnthalpyPropertyDerivatives derivatives =
            evaluate_with_derivatives(
            PressureEnthalpyPoint{
                .pressure_pa = point.pressure_pa,
                .specific_enthalpy_j_kg =
                    fast.result.state.specific_enthalpy_j_kg,
            });
        return {
            .specific_enthalpy_j_kg =
                fast.result.state.specific_enthalpy_j_kg,
            .d_enthalpy_d_pressure_at_entropy =
                -derivatives.d_entropy_d_pressure_at_enthalpy /
                derivatives.d_entropy_d_enthalpy_at_pressure,
            .d_enthalpy_d_entropy_at_pressure =
                1.0 / derivatives.d_entropy_d_enthalpy_at_pressure,
        };
    }

    ++statistics_.requested_value_fallbacks;
    ++statistics_.pressure_entropy_value_fallbacks;
    record_fallback(fast.status);
    // Once the pressure-entropy point is known to require the authoritative
    // path, keep its state and derivatives in one backend call. Retrying the
    // pressure-enthalpy package would repeat the same high-fidelity decision.
    return authoritative_backend_->
        evaluate_isentropic_enthalpy_with_derivatives(point);
}

PropertyRegionClassification PropertyPackageBackedBackend::classify_region(
    const PressureTemperaturePoint point) const noexcept {
    return authoritative_backend_->classify_region(point);
}

PropertyRegionClassification PropertyPackageBackedBackend::classify_region(
    const PressureEnthalpyPoint point) const noexcept {
    return authoritative_backend_->classify_region(point);
}

PropertyRegionClassification PropertyPackageBackedBackend::classify_region(
    const PropertyResult& state) const noexcept {
    return authoritative_backend_->classify_region(state);
}

PressureEnthalpyPropertyDerivatives
PropertyPackageBackedBackend::evaluate_with_derivatives(
    const PressureEnthalpyPoint point) const {
    ++statistics_.full_derivative_attempts;
    const PropertyPackageGradientEvaluation fast =
        evaluator_.evaluate_with_gradients(
            point,
            PropertyEvaluationRequest{
                .quantities = full_derivative_quantities,
            });
    if (fast.evaluation.status ==
        PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.full_derivative_successes;
        return {
            .state = fast.evaluation.result.state,
            .d_temperature_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.temperature_k,
            .d_temperature_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.temperature_k,
            .d_density_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.density_kg_m3,
            .d_density_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.density_kg_m3,
            .d_internal_energy_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input
                    .specific_internal_energy_j_kg,
            .d_internal_energy_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input
                    .specific_internal_energy_j_kg,
            .d_entropy_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.specific_entropy_j_kg_k,
            .d_entropy_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.specific_entropy_j_kg_k,
        };
    }
    ++statistics_.full_derivative_fallbacks;
    record_fallback(fast.evaluation.status);
    return authoritative_backend_->evaluate_with_derivatives(point);
}

RequestedPropertyDerivativeResult
PropertyPackageBackedBackend::evaluate_requested_with_derivatives(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const {
    ++statistics_.requested_derivative_attempts;
    const PropertyPackageGradientEvaluation fast =
        evaluator_.evaluate_with_gradients(point, request);
    if (fast.evaluation.status ==
        PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.requested_derivative_successes;
        return {
            .result = fast.evaluation.result,
            .derivative_wrt_pressure_at_enthalpy =
                fast.derivative_wrt_first_input,
            .derivative_wrt_enthalpy_at_pressure =
                fast.derivative_wrt_second_input,
        };
    }
    ++statistics_.requested_derivative_fallbacks;
    record_fallback(fast.evaluation.status);
    return authoritative_backend_->evaluate_requested_with_derivatives(
        point, request);
}

PressureEnthalpyTemperatureDerivatives
PropertyPackageBackedBackend::evaluate_temperature_with_derivatives(
    const PressureEnthalpyPoint point) const {
    ++statistics_.temperature_derivative_attempts;
    const PropertyPackageGradientEvaluation fast =
        evaluator_.evaluate_with_gradients(
            point,
            PropertyEvaluationRequest{
                .quantities = property_quantity_bit(
                    PropertyQuantity::temperature),
            });
    if (fast.evaluation.status ==
        PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.temperature_derivative_successes;
        return {
            .temperature_k = fast.evaluation.result.state.temperature_k,
            .d_temperature_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.temperature_k,
            .d_temperature_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.temperature_k,
        };
    }
    ++statistics_.temperature_derivative_fallbacks;
    record_fallback(fast.evaluation.status);
    return authoritative_backend_->evaluate_temperature_with_derivatives(
        point);
}

PressureEnthalpyTransportDerivatives
PropertyPackageBackedBackend::evaluate_transport_with_derivatives(
    const PressureEnthalpyPoint point) const {
    ++statistics_.transport_derivative_attempts;
    const PropertyPackageGradientEvaluation fast =
        evaluator_.evaluate_with_gradients(
            point,
            PropertyEvaluationRequest{
                .quantities = transport_derivative_quantities,
            });
    if (fast.evaluation.status ==
        PropertyPackageEvaluationStatus::evaluated) {
        ++statistics_.transport_derivative_successes;
        const PressureEnthalpyTemperatureDerivatives temperature =
            evaluate_temperature_with_derivatives(point);
        PropertyResult state = fast.evaluation.result.state;
        state.temperature_k = temperature.temperature_k;
        return {
            .state = state,
            .d_temperature_d_pressure_at_enthalpy =
                temperature.d_temperature_d_pressure_at_enthalpy,
            .d_temperature_d_enthalpy_at_pressure =
                temperature.d_temperature_d_enthalpy_at_pressure,
            .d_viscosity_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.dynamic_viscosity_pa_s,
            .d_viscosity_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.dynamic_viscosity_pa_s,
            .d_conductivity_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.
                    thermal_conductivity_w_m_k,
            .d_conductivity_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.
                    thermal_conductivity_w_m_k,
            .d_specific_heat_cp_d_pressure_at_enthalpy =
                fast.derivative_wrt_first_input.specific_heat_cp_j_kg_k,
            .d_specific_heat_cp_d_enthalpy_at_pressure =
                fast.derivative_wrt_second_input.specific_heat_cp_j_kg_k,
        };
    }
    ++statistics_.transport_derivative_fallbacks;
    record_fallback(fast.evaluation.status);

    // Older packages do not certify viscosity, conductivity or cp gradients.
    // Their compatible fallback retains the certified temperature derivatives
    // and forms first-order transport derivatives with one bounded neighboring
    // authoritative flash per solver coordinate. This uses three flashes
    // instead of the generic five-flash central stencil.
    PropertyResult state = authoritative_backend_->evaluate(point);
    const PressureEnthalpyTemperatureDerivatives temperature =
        evaluate_temperature_with_derivatives(point);
    state.temperature_k = temperature.temperature_k;
    const auto& envelope = capabilities().validity_envelope;
    struct NeighborState {
        double coordinate{};
        PropertyResult state;
    };
    const auto neighbor = [&](const bool pressure_coordinate,
                              const double coordinate,
                              const double minimum,
                              const double maximum) {
        const double step = std::max(std::abs(coordinate) * 1.0e-6, 1.0e-3);
        const std::array candidates{
            std::min(maximum, coordinate + step),
            std::max(minimum, coordinate - step),
        };
        for (const double candidate : candidates) {
            if (candidate == coordinate) {
                continue;
            }
            try {
                return NeighborState{
                    .coordinate = candidate,
                    .state = pressure_coordinate
                        ? authoritative_backend_->evaluate(
                              PressureEnthalpyPoint{
                                  candidate,
                                  point.specific_enthalpy_j_kg})
                        : authoritative_backend_->evaluate(
                              PressureEnthalpyPoint{
                                  point.pressure_pa,
                                  candidate}),
                };
            } catch (const std::exception&) {
            }
        }
        throw std::out_of_range(
            "property-package backend cannot evaluate a one-sided "
            "transport derivative");
    };
    const NeighborState pressure_neighbor = neighbor(
        true,
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa);
    const NeighborState enthalpy_neighbor = neighbor(
        false,
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg);
    const auto pressure_derivative = [&](const auto value_of) {
        return (value_of(pressure_neighbor.state) - value_of(state)) /
            (pressure_neighbor.coordinate - point.pressure_pa);
    };
    const auto enthalpy_derivative = [&](const auto value_of) {
        return (value_of(enthalpy_neighbor.state) - value_of(state)) /
            (enthalpy_neighbor.coordinate - point.specific_enthalpy_j_kg);
    };
    const auto viscosity = [](const PropertyResult& value) {
        return value.dynamic_viscosity_pa_s;
    };
    const auto conductivity = [](const PropertyResult& value) {
        return value.thermal_conductivity_w_m_k;
    };
    const auto specific_heat = [](const PropertyResult& value) {
        return value.specific_heat_cp_j_kg_k;
    };
    return {
        .state = state,
        .d_temperature_d_pressure_at_enthalpy =
            temperature.d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy_at_pressure =
            temperature.d_temperature_d_enthalpy_at_pressure,
        .d_viscosity_d_pressure_at_enthalpy =
            pressure_derivative(viscosity),
        .d_viscosity_d_enthalpy_at_pressure =
            enthalpy_derivative(viscosity),
        .d_conductivity_d_pressure_at_enthalpy =
            pressure_derivative(conductivity),
        .d_conductivity_d_enthalpy_at_pressure =
            enthalpy_derivative(conductivity),
        .d_specific_heat_cp_d_pressure_at_enthalpy =
            pressure_derivative(specific_heat),
        .d_specific_heat_cp_d_enthalpy_at_pressure =
            enthalpy_derivative(specific_heat),
    };
}

const PropertyBackend& PropertyPackageBackedBackend::authoritative_backend()
    const noexcept {
    return *authoritative_backend_;
}

const CompiledPropertyPackage& PropertyPackageBackedBackend::package()
    const noexcept {
    return evaluator_.package();
}

PropertyPackageBackendStatistics PropertyPackageBackedBackend::statistics()
    const noexcept {
    return statistics_;
}

void PropertyPackageBackedBackend::clear_statistics() const noexcept {
    statistics_ = {};
}

void PropertyPackageBackedBackend::record_fallback(
    const PropertyPackageEvaluationStatus status) const noexcept {
    switch (status) {
    case PropertyPackageEvaluationStatus::high_fidelity_required:
        ++statistics_.high_fidelity_required_fallbacks;
        break;
    case PropertyPackageEvaluationStatus::unsupported_quantity:
        ++statistics_.unsupported_quantity_fallbacks;
        break;
    case PropertyPackageEvaluationStatus::unsupported_input_pair:
        ++statistics_.unsupported_input_pair_fallbacks;
        break;
    case PropertyPackageEvaluationStatus::evaluated:
        break;
    }
}

}  // namespace pts::thermo
