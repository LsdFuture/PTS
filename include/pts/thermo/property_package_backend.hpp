#pragma once

#include "pts/thermo/property_package.hpp"

#include <cstdint>
#include <memory>
#include <string>

namespace pts::thermo {

struct PropertyPackageBackendStatistics {
    std::uint64_t requested_value_attempts{};
    std::uint64_t requested_value_successes{};
    std::uint64_t requested_value_fallbacks{};
    std::uint64_t pressure_entropy_value_attempts{};
    std::uint64_t pressure_entropy_value_successes{};
    std::uint64_t pressure_entropy_value_fallbacks{};
    std::uint64_t full_derivative_attempts{};
    std::uint64_t full_derivative_successes{};
    std::uint64_t full_derivative_fallbacks{};
    std::uint64_t requested_derivative_attempts{};
    std::uint64_t requested_derivative_successes{};
    std::uint64_t requested_derivative_fallbacks{};
    std::uint64_t temperature_derivative_attempts{};
    std::uint64_t temperature_derivative_successes{};
    std::uint64_t temperature_derivative_fallbacks{};
    std::uint64_t transport_derivative_attempts{};
    std::uint64_t transport_derivative_successes{};
    std::uint64_t transport_derivative_fallbacks{};
    std::uint64_t high_fidelity_required_fallbacks{};
    std::uint64_t unsupported_quantity_fallbacks{};
    std::uint64_t unsupported_input_pair_fallbacks{};
};

// Adds an adaptive property package in front of an authoritative backend.
// Any table miss, protected region or unsupported request is delegated to the
// authoritative backend. One instance is intended for one property worker,
// matching the thread-affinity contract of stateful reference backends.
class PropertyPackageBackedBackend final : public PropertyBackend {
public:
    PropertyPackageBackedBackend(
        std::shared_ptr<const PropertyBackend> authoritative_backend,
        CompiledPropertyPackage package,
        std::string backend_id = {},
        // Decorators may preserve another backend's governing equations while
        // exposing a distinct runtime id. Leave empty for an exact id match.
        std::string authoritative_reference_backend_id = {});

    PropertyPackageBackedBackend(const PropertyPackageBackedBackend&) = delete;
    PropertyPackageBackedBackend& operator=(
        const PropertyPackageBackedBackend&) = delete;
    PropertyPackageBackedBackend(PropertyPackageBackedBackend&&) = delete;
    PropertyPackageBackedBackend& operator=(
        PropertyPackageBackedBackend&&) = delete;

    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] const PropertyBackendCapabilities& capabilities()
        const noexcept override;
    [[nodiscard]] bool is_compatible_with(
        const PropertyBackend& other) const noexcept override;
    [[nodiscard]] PropertyResult evaluate(
        PressureTemperaturePoint point) const override;
    [[nodiscard]] PropertyResult evaluate(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] RequestedPropertyResult evaluate_requested(
        PressureTemperaturePoint point,
        PropertyEvaluationRequest request) const override;
    [[nodiscard]] RequestedPropertyResult evaluate_requested(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const override;
    [[nodiscard]] RequestedPropertyResult evaluate_requested(
        PressureEntropyPoint point,
        PropertyEvaluationRequest request) const override;
    [[nodiscard]] PropertyResult evaluate_pressure_entropy(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEntropyEnthalpyDerivatives
    evaluate_isentropic_enthalpy_with_derivatives(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureTemperaturePoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureEnthalpyPoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        const PropertyResult& state) const noexcept override;
    [[nodiscard]] PressureEnthalpyPropertyDerivatives
    evaluate_with_derivatives(PressureEnthalpyPoint point) const override;
    [[nodiscard]] RequestedPropertyDerivativeResult
    evaluate_requested_with_derivatives(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const override;
    [[nodiscard]] PressureEnthalpyTemperatureDerivatives
    evaluate_temperature_with_derivatives(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] PressureEnthalpyTransportDerivatives
    evaluate_transport_with_derivatives(
        PressureEnthalpyPoint point) const override;

    [[nodiscard]] const PropertyBackend& authoritative_backend()
        const noexcept;
    [[nodiscard]] const CompiledPropertyPackage& package() const noexcept;
    [[nodiscard]] PropertyPackageBackendStatistics statistics()
        const noexcept;
    void clear_statistics() const noexcept;

private:
    void record_fallback(PropertyPackageEvaluationStatus status) const noexcept;

    std::shared_ptr<const PropertyBackend> authoritative_backend_;
    PropertyPackageEvaluator evaluator_;
    std::string id_;
    PropertyBackendCapabilities capabilities_;
    mutable PropertyPackageBackendStatistics statistics_;
};

}  // namespace pts::thermo
