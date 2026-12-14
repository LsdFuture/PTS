#pragma once

#include "pts/thermo/phase_state.hpp"

namespace pts::thermo {

inline constexpr double seuif97_metastable_band_j_kg = 50000.0;
inline constexpr double seuif97_saturation_boundary_tolerance_j_kg = 100.0;
inline constexpr double
    seuif97_saturation_boundary_relative_tolerance = 1.0e-4;

class Seuif97PhaseBackend final : public PhasePropertyBackend {
public:
    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] bool supports_concurrent_evaluation()
        const noexcept override {
        return true;
    }
    [[nodiscard]] PhaseState evaluate(PhaseStatePoint point) const override;
    [[nodiscard]] SaturationState evaluate_saturation(double pressure_pa) const override;
    [[nodiscard]] VaporIsentropicExpansion evaluate_vapor_isentropic_expansion(
        double inlet_pressure_pa,
        double inlet_enthalpy_j_kg,
        double outlet_pressure_pa) const;
    // Accepts the homogeneous-equilibrium mixture enthalpy as well as
    // single-phase steam enthalpy.
    [[nodiscard]] VaporIsentropicExpansion evaluate_steam_isentropic_expansion(
        double inlet_pressure_pa,
        double inlet_enthalpy_j_kg,
        double outlet_pressure_pa) const override;
};

}  // namespace pts::thermo
