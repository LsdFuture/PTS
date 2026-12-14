#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace pts::thermo {

struct PressureTemperaturePoint {
    double pressure_pa{};
    double temperature_k{};
};

struct PressureEnthalpyPoint {
    double pressure_pa{};
    double specific_enthalpy_j_kg{};
};

struct PressureEntropyPoint {
    double pressure_pa{};
    double specific_entropy_j_kg_k{};
};

enum class PropertyInputPair {
    pressure_temperature,
    pressure_specific_enthalpy,
    pressure_specific_entropy,
};

enum class PropertyQuantity {
    pressure,
    temperature,
    density,
    specific_volume,
    specific_enthalpy,
    specific_entropy,
    specific_internal_energy,
    specific_heat_cp,
    speed_of_sound,
    dynamic_viscosity,
    thermal_conductivity,
    prandtl_number,
    region,
};

using PropertyQuantityMask = std::uint64_t;

[[nodiscard]] constexpr PropertyQuantityMask property_quantity_bit(
    const PropertyQuantity quantity) noexcept {
    return PropertyQuantityMask{1U} << static_cast<unsigned int>(quantity);
}

inline constexpr PropertyQuantityMask all_property_quantities =
    (property_quantity_bit(PropertyQuantity::region) << 1U) - 1U;

inline constexpr PropertyQuantityMask thermodynamic_core_quantities =
    property_quantity_bit(PropertyQuantity::pressure) |
    property_quantity_bit(PropertyQuantity::temperature) |
    property_quantity_bit(PropertyQuantity::density) |
    property_quantity_bit(PropertyQuantity::specific_volume) |
    property_quantity_bit(PropertyQuantity::specific_enthalpy) |
    property_quantity_bit(PropertyQuantity::specific_entropy) |
    property_quantity_bit(PropertyQuantity::specific_internal_energy) |
    property_quantity_bit(PropertyQuantity::specific_heat_cp) |
    property_quantity_bit(PropertyQuantity::region);

inline constexpr PropertyQuantityMask transport_property_quantities =
    property_quantity_bit(PropertyQuantity::dynamic_viscosity) |
    property_quantity_bit(PropertyQuantity::thermal_conductivity) |
    property_quantity_bit(PropertyQuantity::prandtl_number);

[[nodiscard]] constexpr bool property_quantity_is_requested(
    const PropertyQuantityMask mask,
    const PropertyQuantity quantity) noexcept {
    return (mask & property_quantity_bit(quantity)) != 0U;
}

// Backends may use this request as an optimization hint. The default backend
// implementation remains fully compatible and computes the complete state.
// A specialized backend can override evaluate_requested() and leave fields
// outside fulfilled_quantities unspecified.
struct PropertyEvaluationRequest {
    PropertyQuantityMask quantities{all_property_quantities};
};

enum class PropertyEvaluationRegion : std::uint8_t {
    undetermined,
    regular_single_phase,
    critical_protection,
    phase_boundary,
    two_phase,
    outside_supported_domain,
    count,
};

inline constexpr std::size_t property_evaluation_region_count =
    static_cast<std::size_t>(PropertyEvaluationRegion::count);

[[nodiscard]] constexpr std::string_view property_evaluation_region_id(
    const PropertyEvaluationRegion region) noexcept {
    switch (region) {
    case PropertyEvaluationRegion::undetermined:
        return "undetermined";
    case PropertyEvaluationRegion::regular_single_phase:
        return "regular_single_phase";
    case PropertyEvaluationRegion::critical_protection:
        return "critical_protection";
    case PropertyEvaluationRegion::phase_boundary:
        return "phase_boundary";
    case PropertyEvaluationRegion::two_phase:
        return "two_phase";
    case PropertyEvaluationRegion::outside_supported_domain:
        return "outside_supported_domain";
    case PropertyEvaluationRegion::count:
        break;
    }
    return "unknown";
}

struct PropertyRegionClassification {
    PropertyEvaluationRegion region{PropertyEvaluationRegion::undetermined};
    // A fast property package must route this state through its dedicated
    // high-fidelity path instead of a normal-region approximation.
    bool requires_high_fidelity_evaluation{};
    // Dimensionless indicator used for diagnostics. Values at or above one
    // place the state inside the backend's protected region.
    double protection_indicator{};
};

struct PropertyRegionQueryStatistics {
    std::array<std::uint64_t, property_evaluation_region_count> queries{};

    void record(PropertyEvaluationRegion region) noexcept;
    void clear() noexcept;
    [[nodiscard]] std::uint64_t count(
        PropertyEvaluationRegion region) const noexcept;
    [[nodiscard]] std::uint64_t total() const noexcept;
};

[[nodiscard]] constexpr std::string_view property_input_pair_id(
    const PropertyInputPair input_pair) noexcept {
    switch (input_pair) {
    case PropertyInputPair::pressure_temperature:
        return "pressure_temperature";
    case PropertyInputPair::pressure_specific_enthalpy:
        return "pressure_specific_enthalpy";
    case PropertyInputPair::pressure_specific_entropy:
        return "pressure_specific_entropy";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::string_view property_quantity_id(
    const PropertyQuantity quantity) noexcept {
    switch (quantity) {
    case PropertyQuantity::pressure:
        return "pressure";
    case PropertyQuantity::temperature:
        return "temperature";
    case PropertyQuantity::density:
        return "density";
    case PropertyQuantity::specific_volume:
        return "specific_volume";
    case PropertyQuantity::specific_enthalpy:
        return "specific_enthalpy";
    case PropertyQuantity::specific_entropy:
        return "specific_entropy";
    case PropertyQuantity::specific_internal_energy:
        return "specific_internal_energy";
    case PropertyQuantity::specific_heat_cp:
        return "specific_heat_cp";
    case PropertyQuantity::speed_of_sound:
        return "speed_of_sound";
    case PropertyQuantity::dynamic_viscosity:
        return "dynamic_viscosity";
    case PropertyQuantity::thermal_conductivity:
        return "thermal_conductivity";
    case PropertyQuantity::prandtl_number:
        return "prandtl_number";
    case PropertyQuantity::region:
        return "region";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::string_view property_quantity_si_unit(
    const PropertyQuantity quantity) noexcept {
    switch (quantity) {
    case PropertyQuantity::pressure:
        return "Pa";
    case PropertyQuantity::temperature:
        return "K";
    case PropertyQuantity::density:
        return "kg/m3";
    case PropertyQuantity::specific_volume:
        return "m3/kg";
    case PropertyQuantity::specific_enthalpy:
    case PropertyQuantity::specific_internal_energy:
        return "J/kg";
    case PropertyQuantity::specific_entropy:
    case PropertyQuantity::specific_heat_cp:
        return "J/(kg*K)";
    case PropertyQuantity::speed_of_sound:
        return "m/s";
    case PropertyQuantity::dynamic_viscosity:
        return "Pa*s";
    case PropertyQuantity::thermal_conductivity:
        return "W/(m*K)";
    case PropertyQuantity::prandtl_number:
    case PropertyQuantity::region:
        return "1";
    }
    return "1";
}

// The limits are an outer envelope, not a promise that every input combination
// inside their Cartesian product is valid. Backends with non-rectangular
// domains must reject unsupported states when evaluate() is called.
struct PropertyValidityEnvelope {
    double minimum_pressure_pa{};
    double maximum_pressure_pa{};
    double minimum_temperature_k{};
    double maximum_temperature_k{};
    double minimum_specific_enthalpy_j_kg{};
    double maximum_specific_enthalpy_j_kg{};
    bool rectangular{};
};

struct PropertyBackendCapabilities {
    std::string_view backend_id;
    std::string_view medium_id;
    std::span<const PropertyInputPair> input_pairs;
    std::span<const PropertyQuantity> quantities;
    PropertyValidityEnvelope validity_envelope;
};

[[nodiscard]] bool supports_property_input_pair(
    const PropertyBackendCapabilities& capabilities,
    PropertyInputPair input_pair) noexcept;
[[nodiscard]] bool supports_property_quantity(
    const PropertyBackendCapabilities& capabilities,
    PropertyQuantity quantity) noexcept;
[[nodiscard]] std::span<const PropertyBackendCapabilities>
available_property_backend_capabilities() noexcept;
[[nodiscard]] const PropertyBackendCapabilities*
find_property_backend_capabilities(std::string_view backend_id) noexcept;

struct PropertyResult {
    int region{};
    double pressure_pa{};
    double temperature_k{};
    double density_kg_m3{};
    double specific_volume_m3_kg{};
    double specific_enthalpy_j_kg{};
    double specific_entropy_j_kg_k{};
    double specific_internal_energy_j_kg{};
    double specific_heat_cp_j_kg_k{};
    double speed_of_sound_m_s{};
    double dynamic_viscosity_pa_s{};
    double thermal_conductivity_w_m_k{};
    double prandtl_number{};
};

struct RequestedPropertyResult {
    PropertyResult state;
    PropertyQuantityMask fulfilled_quantities{};
};

// A quantity-selective pressure-enthalpy result and its first derivatives.
// Devices should request only the fields that enter their residual or
// Jacobian.  The default backend remains compatible by deriving the requested
// fields from evaluate_with_derivatives(); tabulated backends can satisfy a
// narrower request even when an unrelated property is outside certification.
struct RequestedPropertyDerivativeResult {
    RequestedPropertyResult result;
    PropertyResult derivative_wrt_pressure_at_enthalpy;
    PropertyResult derivative_wrt_enthalpy_at_pressure;
};

// Derivatives required by a fixed-volume single-phase mass/internal-energy
// storage block. They are evaluated on the pressure-specific-enthalpy basis.
struct PressureEnthalpyPropertyDerivatives {
    PropertyResult state;
    double d_temperature_d_pressure_at_enthalpy{};
    double d_temperature_d_enthalpy_at_pressure{};
    double d_density_d_pressure_at_enthalpy{};
    double d_density_d_enthalpy_at_pressure{};
    double d_internal_energy_d_pressure_at_enthalpy{};
    double d_internal_energy_d_enthalpy_at_pressure{};
    double d_entropy_d_pressure_at_enthalpy{};
    double d_entropy_d_enthalpy_at_pressure{};
};

// Minimal pressure-entropy mapping used by compressors and turbines. The
// derivatives express the isentropic outlet enthalpy directly on the p-s
// basis, so rotating machinery does not need a complete thermodynamic state
// or unrelated pressure-enthalpy derivatives.
struct PressureEntropyEnthalpyDerivatives {
    double specific_enthalpy_j_kg{};
    double d_enthalpy_d_pressure_at_entropy{};
    double d_enthalpy_d_entropy_at_pressure{};
};

// Minimal pressure-enthalpy mapping needed by heat-transfer correlations and
// their Newton linearization. Keeping this separate from the full property
// result avoids calculating density, transport properties and unrelated
// storage derivatives at every heat-exchanger segment.
struct PressureEnthalpyTemperatureDerivatives {
    double temperature_k{};
    double d_temperature_d_pressure_at_enthalpy{};
    double d_temperature_d_enthalpy_at_pressure{};
};

// Temperature and transport properties needed by Reynolds-Prandtl heat
// transfer correlations. Derivatives use the solver's pressure-enthalpy
// coordinates so devices can retain a consistent Newton Jacobian. Only the
// pressure, enthalpy, region, temperature, viscosity, conductivity, cp and
// Prandtl fields of state are guaranteed to be populated by this minimal
// contract; callers needing a complete thermodynamic state must use evaluate.
struct PressureEnthalpyTransportDerivatives {
    PropertyResult state;
    double d_temperature_d_pressure_at_enthalpy{};
    double d_temperature_d_enthalpy_at_pressure{};
    double d_viscosity_d_pressure_at_enthalpy{};
    double d_viscosity_d_enthalpy_at_pressure{};
    double d_conductivity_d_pressure_at_enthalpy{};
    double d_conductivity_d_enthalpy_at_pressure{};
    double d_specific_heat_cp_d_pressure_at_enthalpy{};
    double d_specific_heat_cp_d_enthalpy_at_pressure{};
};

class PropertyBackend {
public:
    virtual ~PropertyBackend() = default;
    [[nodiscard]] virtual std::string_view id() const noexcept = 0;
    // True only when concurrent calls through the same backend instance are
    // supported. Stateful native-library adapters must retain the default
    // false value unless they provide independent per-call state internally.
    [[nodiscard]] virtual bool supports_concurrent_evaluation()
        const noexcept {
        return false;
    }
    [[nodiscard]] virtual const PropertyBackendCapabilities& capabilities()
        const noexcept = 0;
    // Connected fluid endpoints must agree on the physical composition and
    // reference-state convention represented by their backend instances.
    [[nodiscard]] virtual bool is_compatible_with(
        const PropertyBackend& other) const noexcept;
    [[nodiscard]] virtual PropertyResult evaluate(PressureTemperaturePoint point) const = 0;
    [[nodiscard]] virtual PropertyResult evaluate(PressureEnthalpyPoint point) const = 0;
    [[nodiscard]] virtual RequestedPropertyResult evaluate_requested(
        PressureTemperaturePoint point,
        PropertyEvaluationRequest request) const;
    [[nodiscard]] virtual RequestedPropertyResult evaluate_requested(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const;
    [[nodiscard]] virtual RequestedPropertyResult evaluate_requested(
        PressureEntropyPoint point,
        PropertyEvaluationRequest request) const;
    [[nodiscard]] virtual PropertyResult evaluate_pressure_entropy(
        PressureEntropyPoint point) const;
    // Returns only the isentropic enthalpy mapping needed by rotating
    // machinery. Stateful backends can override this to reuse one
    // authoritative state update and avoid materializing unrelated outputs.
    [[nodiscard]] virtual PressureEntropyEnthalpyDerivatives
    evaluate_isentropic_enthalpy_with_derivatives(
        PressureEntropyPoint point) const;
    // Region classification is independent of any particular system model.
    // Generic backends return undetermined until they provide a fluid-specific
    // classifier or load a compiled property package.
    [[nodiscard]] virtual PropertyRegionClassification classify_region(
        PressureTemperaturePoint point) const noexcept;
    [[nodiscard]] virtual PropertyRegionClassification classify_region(
        PressureEnthalpyPoint point) const noexcept;
    [[nodiscard]] virtual PropertyRegionClassification classify_region(
        const PropertyResult& state) const noexcept;
    // The default implementation uses bounded local finite differences and
    // performs no allocation. Production backends should override it when
    // analytic or native-library derivatives are available.
    [[nodiscard]] virtual PressureEnthalpyPropertyDerivatives
    evaluate_with_derivatives(PressureEnthalpyPoint point) const;
    [[nodiscard]] virtual RequestedPropertyDerivativeResult
    evaluate_requested_with_derivatives(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const;
    // The default remains correct for every backend. Backends with a native
    // lightweight path should override it to avoid constructing a full state.
    [[nodiscard]] virtual PressureEnthalpyTemperatureDerivatives
    evaluate_temperature_with_derivatives(
        PressureEnthalpyPoint point) const;
    // The default uses bounded local finite differences for transport
    // properties. Backends may override this when native derivatives or a
    // faster tabulated path are available.
    [[nodiscard]] virtual PressureEnthalpyTransportDerivatives
    evaluate_transport_with_derivatives(
        PressureEnthalpyPoint point) const;
    virtual void evaluate_batch(
        std::span<const PressureTemperaturePoint> points,
        std::span<PropertyResult> results) const;
    virtual void evaluate_batch(
        std::span<const PressureEnthalpyPoint> points,
        std::span<PropertyResult> results) const;
};

}  // namespace pts::thermo
