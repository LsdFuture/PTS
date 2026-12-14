#pragma once

#include <string_view>

namespace pts::thermo {

inline constexpr double first_release_minimum_pressure_pa = 1.0e3;
// Keep the public two-phase domain below the 22.064 MPa water critical point.
// The remaining 64 kPa margin also leaves room for the finite-difference
// pressure perturbations used by the production property Jacobian.
inline constexpr double first_release_maximum_pressure_pa = 22.0e6;
inline constexpr double water_critical_temperature_k = 647.096;

enum class Phase {
    liquid,
    vapor,
};

enum class PhasePropertyStatus {
    ok,
    derivative_one_sided,
    metastable_linearized,
};

struct PhaseStatePoint {
    Phase phase{};
    double pressure_pa{};
    double specific_enthalpy_j_kg{};
};

struct PhaseState {
    PhasePropertyStatus status{PhasePropertyStatus::ok};
    int region{};
    double temperature_k{};
    double density_kg_m3{};
    double specific_internal_energy_j_kg{};
    double dynamic_viscosity_pa_s{};
    double thermal_conductivity_w_m_k{};
    double specific_heat_cp_j_kg_k{};
    double d_density_d_pressure{};
    double d_density_d_enthalpy{};
    double d_internal_energy_d_pressure{};
    double d_internal_energy_d_enthalpy{};
    double d_temperature_d_pressure{};
    double d_temperature_d_enthalpy{};
    double d_viscosity_d_pressure{};
    double d_viscosity_d_enthalpy{};
    double d_conductivity_d_pressure{};
    double d_conductivity_d_enthalpy{};
    double d_specific_heat_cp_d_pressure{};
    double d_specific_heat_cp_d_enthalpy{};
};

struct SaturationState {
    double pressure_pa{};
    double temperature_k{};
    double liquid_enthalpy_j_kg{};
    double vapor_enthalpy_j_kg{};
    double liquid_density_kg_m3{};
    double vapor_density_kg_m3{};
    double surface_tension_n_m{};
    double d_liquid_enthalpy_d_pressure{};
    double d_vapor_enthalpy_d_pressure{};
    double d_surface_tension_d_pressure{};
    // Derivative of this backend's saturation-temperature correlation, not a
    // separately approximated thermodynamic identity near critical pressure.
    double d_temperature_d_pressure{};
};

struct VaporIsentropicExpansion {
    double enthalpy_drop_j_kg{};
    double d_enthalpy_drop_d_inlet_pressure{};
    double d_enthalpy_drop_d_inlet_enthalpy{};
    double d_enthalpy_drop_d_outlet_pressure{};
};

class PhasePropertyBackend {
public:
    virtual ~PhasePropertyBackend() = default;
    [[nodiscard]] virtual std::string_view id() const noexcept = 0;
    [[nodiscard]] virtual bool supports_concurrent_evaluation()
        const noexcept {
        return false;
    }
    [[nodiscard]] virtual PhaseState evaluate(PhaseStatePoint point) const = 0;
    [[nodiscard]] virtual SaturationState evaluate_saturation(double pressure_pa) const = 0;
    [[nodiscard]] virtual VaporIsentropicExpansion
    evaluate_steam_isentropic_expansion(
        double inlet_pressure_pa,
        double inlet_enthalpy_j_kg,
        double outlet_pressure_pa) const = 0;
};

}  // namespace pts::thermo
