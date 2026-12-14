#pragma once

#include "pts/thermo/phase_state.hpp"

#include <span>

namespace pts::physics {

enum class PhaseChangeHeatTransferModel {
    nusselt_film_condensation,
    rohsenow_nucleate_boiling,
};

// The existing device conductance remains the design-point value.  These
// parameters only define how that conductance changes away from its reference
// pressure and wall temperature.
struct PhaseChangeHeatTransferParameters {
    PhaseChangeHeatTransferModel model{
        PhaseChangeHeatTransferModel::nusselt_film_condensation};
    double reference_pressure_pa{};
    double reference_wall_temperature_k{};
    double boiling_prandtl_exponent{1.0};
    double minimum_temperature_difference_k{0.25};
    double minimum_multiplier{0.05};
    double maximum_multiplier{5.0};
};

struct PhaseChangeHeatTransferEvaluation {
    double saturation_temperature_k{};
    double driving_temperature_difference_k{};
    double latent_heat_j_kg{};
    double liquid_prandtl_number{};
    double conductance_multiplier{1.0};
    double d_multiplier_d_pressure{};
    double d_multiplier_d_wall_temperature{};
    bool temperature_difference_limited{};
    bool multiplier_limited{};
};

// Reference-state normalization is constant for a configured correlation and
// property backend.  Compiled devices retain this small prepared object so it
// is not reconstructed for every segment and every Newton trial.
struct PhaseChangeHeatTransferReference {
    double scale{};
};

[[nodiscard]] PhaseChangeHeatTransferReference
prepare_phase_change_heat_transfer_reference(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties);

void validate_phase_change_heat_transfer_parameters(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties);

// Evaluates a design-point-normalized condensation or boiling correlation.
// Pressure derivatives follow the saturation line and can be inserted directly
// into a pressure-enthalpy Newton system.  The base conductance is not part of
// this calculation.
[[nodiscard]] PhaseChangeHeatTransferEvaluation
evaluate_phase_change_heat_transfer(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties,
    double pressure_pa,
    double wall_temperature_k);

// Uses a reference state prepared for the same parameters and property
// backend.  This is the fixed-cycle path used by compiled devices.
[[nodiscard]] PhaseChangeHeatTransferEvaluation
evaluate_phase_change_heat_transfer(
    const PhaseChangeHeatTransferParameters& parameters,
    const PhaseChangeHeatTransferReference& reference,
    const thermo::PhasePropertyBackend& properties,
    double pressure_pa,
    double wall_temperature_k);

// Evaluates several wall segments at one common fluid pressure. Saturated
// transport properties and the bounded pressure-secant states are prepared
// once and reused by every segment. The returned values are identical to
// calling the scalar overload for each wall temperature.
void evaluate_phase_change_heat_transfer_batch(
    const PhaseChangeHeatTransferParameters& parameters,
    const PhaseChangeHeatTransferReference& reference,
    const thermo::PhasePropertyBackend& properties,
    double pressure_pa,
    std::span<const double> wall_temperatures_k,
    std::span<PhaseChangeHeatTransferEvaluation> evaluations);

}  // namespace pts::physics
