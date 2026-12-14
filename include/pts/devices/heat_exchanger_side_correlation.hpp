#pragma once

#include "pts/physics/single_phase_heat_transfer.hpp"

namespace pts::devices {

// Design-point normalized off-design correlation shared by water and
// multi-medium heat exchangers.  The legacy power-law model remains the
// default.  The Reynolds-Prandtl model uses the additional geometry fields
// and obtains transport properties from the selected fluid backend.
struct HeatExchangerSideCorrelation {
    double reference_pressure_pa{};
    double reference_temperature_k{};
    double heat_transfer_mass_flow_exponent{0.8};
    double heat_transfer_temperature_exponent{};
    double heat_transfer_pressure_exponent{};
    double pressure_drop_mass_flow_exponent{2.0};
    double pressure_drop_temperature_exponent{};
    double pressure_drop_pressure_exponent{};
    physics::SinglePhaseHeatTransferModel heat_transfer_model{
        physics::SinglePhaseHeatTransferModel::design_point_power_law};
    double flow_area_m2{};
    double hydraulic_diameter_m{};
    double minimum_heat_transfer_multiplier{0.05};
    double maximum_heat_transfer_multiplier{5.0};
};

// Source compatibility for code and model-package paths that still use the
// original recuperator-specific C++ name.
using RecuperatorSideCorrelation = HeatExchangerSideCorrelation;

}  // namespace pts::devices
