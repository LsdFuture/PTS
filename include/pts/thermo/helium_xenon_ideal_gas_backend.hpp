#pragma once

#include "pts/thermo/property_backend.hpp"

#include <string_view>

namespace pts::thermo {

// The first He-Xe parameter set uses the 2024 CIAAW standard atomic weights,
// the exact 2022 CODATA molar gas constant, and the calorically-perfect
// monatomic ideal-gas model. Transport properties are supplied by the
// separately identified dilute-gas model below, so the thermodynamic
// parameter-set identity and stored model format remain unchanged.
enum class HeliumXenonIdealGasParameterSet {
    ciaaw_2024_codata_2022_monatomic_v1,
};

enum class HeliumXenonCompositionBasis {
    mole_fraction,
};

[[nodiscard]] constexpr std::string_view helium_xenon_composition_basis_id(
    const HeliumXenonCompositionBasis basis) noexcept {
    switch (basis) {
    case HeliumXenonCompositionBasis::mole_fraction:
        return "mole_fraction";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::string_view helium_xenon_parameter_set_id(
    const HeliumXenonIdealGasParameterSet parameter_set) noexcept {
    switch (parameter_set) {
    case HeliumXenonIdealGasParameterSet::
        ciaaw_2024_codata_2022_monatomic_v1:
        return "ciaaw_2024_codata_2022_monatomic_v1";
    }
    return "unknown";
}

// Cantera 3.2.0 dilute-gas species fits with the mixture-averaged Wilke
// viscosity rule and arithmetic/harmonic conductivity rule. This identifier
// is exposed in the component catalog for model traceability; Cantera is not a
// runtime dependency of PTS.
[[nodiscard]] constexpr std::string_view
helium_xenon_transport_model_id() noexcept {
    return "cantera_3_2_0_lj_mix_transport_v1";
}

struct HeliumXenonIdealGasConfiguration {
    // Both components must be present and the two values must sum to one.
    HeliumXenonCompositionBasis composition_basis{
        HeliumXenonCompositionBasis::mole_fraction};
    double helium_mole_fraction{};
    double xenon_mole_fraction{};
    HeliumXenonIdealGasParameterSet parameter_set{
        HeliumXenonIdealGasParameterSet::
            ciaaw_2024_codata_2022_monatomic_v1};

    // Specific enthalpy, internal energy and entropy are zero at this
    // reference state for the configured fixed-composition mixture.
    double reference_temperature_k{300.0};
    double reference_pressure_pa{100000.0};

    // This is a caller-selected numerical use envelope for the ideal-gas
    // model, not a validated real-gas accuracy claim.
    double minimum_pressure_pa{50000.0};
    double maximum_pressure_pa{5.0e6};
    double minimum_temperature_k{250.0};
    double maximum_temperature_k{1500.0};
};

// Constructs an explicit mixture configuration from a target mixture molar
// mass. The target must lie strictly between the He and Xe molar masses.
[[nodiscard]] HeliumXenonIdealGasConfiguration
make_helium_xenon_ideal_gas_configuration_for_molar_mass(
    double target_molar_mass_kg_mol);

class HeliumXenonIdealGasBackend final : public PropertyBackend {
public:
    explicit HeliumXenonIdealGasBackend(
        HeliumXenonIdealGasConfiguration configuration);

    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] bool supports_concurrent_evaluation()
        const noexcept override {
        return true;
    }
    [[nodiscard]] const PropertyBackendCapabilities& capabilities()
        const noexcept override;
    [[nodiscard]] bool is_compatible_with(
        const PropertyBackend& other) const noexcept override;
    [[nodiscard]] PropertyResult evaluate(
        PressureTemperaturePoint point) const override;
    [[nodiscard]] PropertyResult evaluate(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureTemperaturePoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureEnthalpyPoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        const PropertyResult& state) const noexcept override;
    [[nodiscard]] PropertyResult evaluate_pressure_entropy(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEntropyEnthalpyDerivatives
    evaluate_isentropic_enthalpy_with_derivatives(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEnthalpyPropertyDerivatives
    evaluate_with_derivatives(
        PressureEnthalpyPoint point) const override;

    [[nodiscard]] const HeliumXenonIdealGasConfiguration& configuration()
        const noexcept;
    [[nodiscard]] double molar_mass_kg_mol() const noexcept;
    [[nodiscard]] double specific_gas_constant_j_kg_k() const noexcept;
    [[nodiscard]] double specific_heat_cp_j_kg_k() const noexcept;
    [[nodiscard]] double specific_heat_cv_j_kg_k() const noexcept;
    [[nodiscard]] constexpr double heat_capacity_ratio() const noexcept {
        return 5.0 / 3.0;
    }

private:
    [[nodiscard]] PropertyResult evaluate_validated(
        double pressure_pa,
        double temperature_k) const;

    HeliumXenonIdealGasConfiguration configuration_;
    double molar_mass_kg_mol_{};
    double specific_gas_constant_j_kg_k_{};
    double specific_heat_cp_j_kg_k_{};
    double specific_heat_cv_j_kg_k_{};
    PropertyBackendCapabilities capabilities_;
};

[[nodiscard]] constexpr double helium_standard_molar_mass_kg_mol() noexcept {
    return 4.002602e-3;
}

[[nodiscard]] constexpr double xenon_standard_molar_mass_kg_mol() noexcept {
    return 131.293e-3;
}

[[nodiscard]] constexpr double exact_molar_gas_constant_j_mol_k() noexcept {
    return 8.31446261815324;
}

}  // namespace pts::thermo
