#include "pts/devices/two_phase_control_volume.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t pressure = 0U;
constexpr std::size_t void_fraction = 1U;
constexpr std::size_t vapor_enthalpy = 2U;
constexpr std::size_t liquid_enthalpy = 3U;
constexpr std::size_t width = 4U;
constexpr std::size_t vapor_wall_heat = 0U;
constexpr std::size_t liquid_wall_heat = 1U;
constexpr std::size_t input_count = 2U;
// Phase disappearance is based on phase mass fraction, not volume fraction.
// At condenser pressure a very small liquid volume can still contain a
// material fraction of the control-volume mass, while a high-pressure steam
// header can contain only grams of liquid at a larger volume fraction.  The
// reappearance thresholds provide hysteresis; their volume-fraction seeds are
// calculated from the local phase densities below.
// The reappearance threshold remains higher than the disappearance threshold
// to prevent immediate mode reversal after the conservative phase seed.
constexpr double phase_mass_fraction_off = 2.0e-4;
constexpr double phase_mass_fraction_on = 5.0e-4;
constexpr double phase_trigger_j_kg = 500.0;

double vapor_volume_fraction_from_mass_fraction(
    const double vapor_mass_fraction,
    const double vapor_density_kg_m3,
    const double liquid_density_kg_m3) {
    const double numerator = vapor_mass_fraction * liquid_density_kg_m3;
    const double denominator =
        numerator + (1.0 - vapor_mass_fraction) * vapor_density_kg_m3;
    if (!(denominator > 0.0)) {
        throw std::out_of_range(
            "two-phase control-volume phase seed has invalid density");
    }
    return numerator / denominator;
}

std::array<double, 2> phase_mass_fractions(
    const thermo::PhasePropertyBackend& properties,
    const core::NodeState& state) {
    const thermo::PhaseState vapor = properties.evaluate({
        thermo::Phase::vapor,
        state.pressure_pa,
        state.vapor_enthalpy_j_kg,
    });
    const thermo::PhaseState liquid = properties.evaluate({
        thermo::Phase::liquid,
        state.pressure_pa,
        state.liquid_enthalpy_j_kg,
    });
    const double vapor_mass =
        state.void_fraction * vapor.density_kg_m3;
    const double liquid_mass =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total_mass = vapor_mass + liquid_mass;
    if (!(total_mass > 0.0)) {
        throw std::out_of_range(
            "two-phase control-volume phase fractions have invalid mass");
    }
    return {vapor_mass / total_mass, liquid_mass / total_mass};
}

void validate_parameters(const TwoPhaseControlVolumeParameters& parameters) {
    if (!std::isfinite(parameters.volume_m3) || parameters.volume_m3 <= 0.0 ||
        !std::isfinite(parameters.elevation_m) ||
        parameters.fluid_port_ids.empty() ||
        parameters.fluid_port_ids.size() > 32U ||
        !std::isfinite(parameters.interfacial_heat.coefficient_w_m3_k) ||
        parameters.interfacial_heat.coefficient_w_m3_k < 0.0 ||
        !std::isfinite(parameters.phase_change.evaporation_relaxation_s) ||
        parameters.phase_change.evaporation_relaxation_s <= 0.0 ||
        !std::isfinite(parameters.phase_change.condensation_relaxation_s) ||
        parameters.phase_change.condensation_relaxation_s <= 0.0) {
        throw std::invalid_argument(
            "two-phase control-volume parameters are outside their domain");
    }
    std::unordered_set<std::string> ids;
    for (const std::string& id : parameters.fluid_port_ids) {
        if (id.empty() || id == "wall_thermal" || id == "vapor_thermal" ||
            id == "liquid_thermal" ||
            !ids.insert(id).second) {
            throw std::invalid_argument(
                "two-phase control-volume fluid-port ids are invalid");
        }
    }
    if (parameters.vessel_geometry) {
        const auto& vessel = *parameters.vessel_geometry;
        if (vessel.nozzles.size() != ids.size()) {
            throw std::invalid_argument("open vessel nozzles must cover every fluid port exactly once");
        }
        for (const auto& nozzle : vessel.nozzles) {
            if (ids.erase(nozzle.id) != 1U) {
                throw std::invalid_argument("open vessel nozzle id is unknown or duplicated");
            }
            physics::validate_vessel_port_geometry(
                {vessel.height_m, nozzle.center_height_m, nozzle.diameter_m});
        }
        if (!std::isfinite(parameters.volume_m3 / vessel.height_m) ||
            parameters.volume_m3 / vessel.height_m <= 0.0) {
            throw std::invalid_argument("open vessel cross-section area must be finite and positive");
        }
    }
}

std::vector<solver::EquationBlockPortDefinition> make_ports(
    const TwoPhaseControlVolumeParameters& parameters) {
    std::vector<solver::EquationBlockPortDefinition> ports;
    ports.reserve(parameters.fluid_port_ids.size() + 3U);
    for (const std::string& id : parameters.fluid_port_ids) {
        const auto nozzle = vessel_nozzle_geometry(parameters, id);
        ports.push_back({
            .id = id,
            .kind = solver::PhysicalPortKind::two_phase_fluid,
            .across_variable_indices = {
                pressure, void_fraction, vapor_enthalpy, liquid_enthalpy},
            .through_equation_indices = {0U, 1U, 2U, 3U},
            .elevation_m = parameters.elevation_m + (nozzle ? nozzle->center_height_m : 0.0),
            .fluid_medium = solver::FluidMedium::water_steam,
            .fluid_phase_capability =
                solver::FluidPhaseCapability::liquid_vapor,
        });
    }
    ports.push_back({
        .id = "wall_thermal",
        .kind = solver::PhysicalPortKind::thermal,
        .across_variable_indices = {
            pressure, void_fraction, vapor_enthalpy, liquid_enthalpy},
        .through_equation_indices = {2U, 3U},
        .elevation_m = parameters.elevation_m,
        .thermal_across_model = solver::ThermalAcrossModel::
            two_phase_volume_weighted_temperature_ph,
    });
    // Phase-specific ports remain executable for compatibility and targeted
    // validation. General engineering authoring exposes only wall_thermal.
    ports.push_back({
        .id = "vapor_thermal",
        .kind = solver::PhysicalPortKind::thermal,
        .across_variable_indices = {pressure, vapor_enthalpy},
        .through_equation_indices = {2U},
        .elevation_m = parameters.elevation_m,
        .thermal_across_model =
            solver::ThermalAcrossModel::vapor_temperature_ph,
    });
    ports.push_back({
        .id = "liquid_thermal",
        .kind = solver::PhysicalPortKind::thermal,
        .across_variable_indices = {pressure, liquid_enthalpy},
        .through_equation_indices = {3U},
        .elevation_m = parameters.elevation_m,
        .thermal_across_model =
            solver::ThermalAcrossModel::liquid_temperature_ph,
    });
    return ports;
}

physics::DensityState density_state(const thermo::PhaseState& state) {
    return {
        .density_kg_m3 = state.density_kg_m3,
        .d_density_d_pressure = state.d_density_d_pressure,
        .d_density_d_enthalpy = state.d_density_d_enthalpy,
    };
}

core::NodeState state_at(
    const core::ModelState& state,
    const solver::EquationBlockLocation location) {
    if (state.device_values.size() < location.device_value_begin + width) {
        throw std::invalid_argument(
            "two-phase control-volume state has the wrong shape");
    }
    const std::size_t begin = location.device_value_begin;
    return {
        .pressure_pa = state.device_values[begin + pressure],
        .void_fraction = state.device_values[begin + void_fraction],
        .vapor_enthalpy_j_kg = state.device_values[begin + vapor_enthalpy],
        .liquid_enthalpy_j_kg = state.device_values[begin + liquid_enthalpy],
    };
}

bool project_state_to_phase_mode(
    const TwoPhaseControlVolumeParameters& parameters,
    const thermo::PhasePropertyBackend& properties,
    core::NodeState& state,
    const TwoPhaseControlVolumePhaseMode source_mode,
    const TwoPhaseControlVolumePhaseMode target_mode) noexcept {
    const auto totals = [&](const core::NodeState& value) {
        const thermo::PhaseState vapor = properties.evaluate({
            thermo::Phase::vapor,
            value.pressure_pa,
            value.vapor_enthalpy_j_kg,
        });
        const thermo::PhaseState liquid = properties.evaluate({
            thermo::Phase::liquid,
            value.pressure_pa,
            value.liquid_enthalpy_j_kg,
        });
        const physics::InventoryEvaluation inventory = physics::evaluate_inventory(
            parameters.volume_m3,
            value,
            density_state(vapor),
            density_state(liquid));
        return std::array<double, 2>{
            inventory.values[0] + inventory.values[1],
            inventory.values[2] + inventory.values[3],
        };
    };

    std::array<double, 2> reference{};
    try {
        reference = totals(state);
    } catch (...) {
        return false;
    }
    const bool liquid_is_existing =
        target_mode == TwoPhaseControlVolumePhaseMode::liquid_only ||
        (target_mode == TwoPhaseControlVolumePhaseMode::two_phase &&
         source_mode == TwoPhaseControlVolumePhaseMode::liquid_only);
    core::NodeState projected = state;
    if (target_mode == TwoPhaseControlVolumePhaseMode::liquid_only) {
        projected.void_fraction = 0.0;
    } else if (target_mode == TwoPhaseControlVolumePhaseMode::vapor_only) {
        projected.void_fraction = 1.0;
    }

    const auto apply_seed = [&](core::NodeState& value) {
        const thermo::SaturationState saturation =
            properties.evaluate_saturation(value.pressure_pa);
        if (target_mode == TwoPhaseControlVolumePhaseMode::liquid_only ||
            (target_mode == TwoPhaseControlVolumePhaseMode::two_phase &&
             liquid_is_existing)) {
            value.vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg;
        } else {
            value.liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg;
        }
    };

    try {
        apply_seed(projected);
        if (target_mode == TwoPhaseControlVolumePhaseMode::two_phase) {
            const thermo::PhaseState vapor = properties.evaluate({
                thermo::Phase::vapor,
                projected.pressure_pa,
                projected.vapor_enthalpy_j_kg,
            });
            const thermo::PhaseState liquid = properties.evaluate({
                thermo::Phase::liquid,
                projected.pressure_pa,
                projected.liquid_enthalpy_j_kg,
            });
            const double vapor_mass_fraction =
                source_mode == TwoPhaseControlVolumePhaseMode::liquid_only
                ? phase_mass_fraction_on
                : 1.0 - phase_mass_fraction_on;
            projected.void_fraction =
                vapor_volume_fraction_from_mass_fraction(
                    vapor_mass_fraction,
                    vapor.density_kg_m3,
                    liquid.density_kg_m3);
        }
        for (std::size_t iteration = 0U; iteration < 12U; ++iteration) {
            const std::array<double, 2> value = totals(projected);
            const std::array<double, 2> residual{
                value[0] - reference[0],
                value[1] - reference[1],
            };
            const double mass_scale = std::max(std::abs(reference[0]), 1.0);
            const double energy_scale = std::max(std::abs(reference[1]), 1.0e6);
            const double norm = std::max(
                std::abs(residual[0]) / mass_scale,
                std::abs(residual[1]) / energy_scale);
            if (norm <= 1.0e-11) {
                state = projected;
                return true;
            }

            const double dp = std::max(1.0e-6 * projected.pressure_pa, 10.0);
            const double existing_h = liquid_is_existing
                ? projected.liquid_enthalpy_j_kg
                : projected.vapor_enthalpy_j_kg;
            const double dh = std::max(1.0e-6 * std::abs(existing_h), 1.0);
            core::NodeState p_lower = projected;
            core::NodeState p_upper = projected;
            p_lower.pressure_pa -= dp;
            p_upper.pressure_pa += dp;
            apply_seed(p_lower);
            apply_seed(p_upper);
            core::NodeState h_lower = projected;
            core::NodeState h_upper = projected;
            if (liquid_is_existing) {
                h_lower.liquid_enthalpy_j_kg -= dh;
                h_upper.liquid_enthalpy_j_kg += dh;
            } else {
                h_lower.vapor_enthalpy_j_kg -= dh;
                h_upper.vapor_enthalpy_j_kg += dh;
            }
            const auto p0 = totals(p_lower);
            const auto p1 = totals(p_upper);
            const auto h0 = totals(h_lower);
            const auto h1 = totals(h_upper);
            const double j00 = (p1[0] - p0[0]) / (2.0 * dp);
            const double j10 = (p1[1] - p0[1]) / (2.0 * dp);
            const double j01 = (h1[0] - h0[0]) / (2.0 * dh);
            const double j11 = (h1[1] - h0[1]) / (2.0 * dh);
            const double determinant = j00 * j11 - j01 * j10;
            if (!std::isfinite(determinant) ||
                std::abs(determinant) < 1.0e-20) {
                return false;
            }
            const double pressure_correction =
                (-residual[0] * j11 + j01 * residual[1]) / determinant;
            const double enthalpy_correction =
                (-j00 * residual[1] + residual[0] * j10) / determinant;

            bool accepted = false;
            double damping = 1.0;
            for (std::size_t line_search = 0U; line_search < 12U;
                 ++line_search) {
                core::NodeState trial = projected;
                trial.pressure_pa += damping * pressure_correction;
                if (liquid_is_existing) {
                    trial.liquid_enthalpy_j_kg += damping * enthalpy_correction;
                } else {
                    trial.vapor_enthalpy_j_kg += damping * enthalpy_correction;
                }
                if (trial.pressure_pa >= thermo::first_release_minimum_pressure_pa &&
                    trial.pressure_pa <= thermo::first_release_maximum_pressure_pa &&
                    trial.vapor_enthalpy_j_kg > 0.0 &&
                    trial.vapor_enthalpy_j_kg <= 5.0e6 &&
                    trial.liquid_enthalpy_j_kg > 0.0 &&
                    trial.liquid_enthalpy_j_kg <= 5.0e6) {
                    try {
                        apply_seed(trial);
                        const auto trial_value = totals(trial);
                        const double trial_norm = std::max(
                            std::abs(trial_value[0] - reference[0]) / mass_scale,
                            std::abs(trial_value[1] - reference[1]) / energy_scale);
                        if (trial_norm < norm) {
                            projected = trial;
                            accepted = true;
                            break;
                        }
                    } catch (...) {
                    }
                }
                damping *= 0.5;
            }
            if (!accepted) {
                return false;
            }
        }
    } catch (...) {
        return false;
    }
    return false;
}

class CompiledTwoPhaseControlVolumeBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledTwoPhaseControlVolumeBlock(
        TwoPhaseControlVolumeParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.phase_property_backend != nullptr
                  ? parameters_.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        for (std::size_t row = 0U; row < width; ++row) {
            for (std::size_t column = 0U; column < width; ++column) {
                const auto slot = pattern.find_slot(
                    location_.global_equation_begin + row,
                    location_.global_variable_begin + column);
                if (!slot.has_value()) {
                    throw std::logic_error(
                        "two-phase control-volume sparse block is incomplete");
                }
                jacobian_slots_[row * width + column] = *slot;
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location() const noexcept override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        static_cast<void>(state_at(initial, location_));
        if (inputs.size() != input_count) {
            throw std::invalid_argument(
                "two-phase control-volume input shape is invalid");
        }
        inputs[vapor_wall_heat] = 0.0;
        inputs[liquid_wall_heat] = 0.0;
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return input < input_count && std::isfinite(value) &&
            std::abs(value) <= 1.0e9;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin + width ||
            column_scales.size() < location_.global_variable_begin + width) {
            throw std::invalid_argument(
                "two-phase control-volume scale context is invalid");
        }
        const core::NodeState state = state_at(previous, location_);
        const thermo::PhaseState vapor = properties_->evaluate({
            thermo::Phase::vapor, state.pressure_pa,
            state.vapor_enthalpy_j_kg});
        const thermo::PhaseState liquid = properties_->evaluate({
            thermo::Phase::liquid, state.pressure_pa,
            state.liquid_enthalpy_j_kg});
        const physics::InventoryEvaluation inventory = physics::evaluate_inventory(
            parameters_.volume_m3, state, density_state(vapor), density_state(liquid));
        row_scales[location_.global_equation_begin] =
            std::max(std::abs(inventory.values[0]) / step_s, 1.0);
        row_scales[location_.global_equation_begin + 1U] =
            std::max(std::abs(inventory.values[1]) / step_s, 1.0);
        row_scales[location_.global_equation_begin + 2U] =
            std::max(std::abs(inventory.values[2]) / step_s, 1.0e6);
        row_scales[location_.global_equation_begin + 3U] =
            std::max(std::abs(inventory.values[3]) / step_s, 1.0e6);
        for (std::size_t column = 0U; column < width; ++column) {
            column_scales[location_.global_variable_begin + column] =
                descriptor_.variables[column].nominal_scale;
        }
        const TwoPhaseControlVolumePhaseMode mode =
            two_phase_control_volume_phase_mode(state);
        if (mode == TwoPhaseControlVolumePhaseMode::liquid_only) {
            row_scales[location_.global_equation_begin] =
                std::max(std::abs(inventory.values[1]) / step_s, 1.0);
            row_scales[location_.global_equation_begin + 1U] = 1.0;
            row_scales[location_.global_equation_begin + 2U] = 1.0e6;
        } else if (mode == TwoPhaseControlVolumePhaseMode::vapor_only) {
            row_scales[location_.global_equation_begin + 1U] = 1.0;
            row_scales[location_.global_equation_begin + 3U] = 1.0e6;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != input_count) {
            throw std::invalid_argument(
                "two-phase control volume received an invalid input vector");
        }
        const core::NodeState previous = state_at(context.previous, location_);
        const core::NodeState candidate = state_at(context.candidate, location_);
        const thermo::PhaseState previous_vapor = properties_->evaluate({
            thermo::Phase::vapor, previous.pressure_pa,
            previous.vapor_enthalpy_j_kg});
        const thermo::PhaseState previous_liquid = properties_->evaluate({
            thermo::Phase::liquid, previous.pressure_pa,
            previous.liquid_enthalpy_j_kg});
        const thermo::PhaseState candidate_vapor = properties_->evaluate({
            thermo::Phase::vapor, candidate.pressure_pa,
            candidate.vapor_enthalpy_j_kg});
        const thermo::PhaseState candidate_liquid = properties_->evaluate({
            thermo::Phase::liquid, candidate.pressure_pa,
            candidate.liquid_enthalpy_j_kg});
        const TwoPhaseControlVolumeEvaluation evaluation =
            evaluate_two_phase_control_volume(
                parameters_, previous, candidate,
                previous_vapor, previous_liquid,
                candidate_vapor, candidate_liquid, context.step_s);
        std::array<double, width> residuals = evaluation.residuals;
        std::array<double, width * width> jacobian = evaluation.jacobian;
        if (parameters_.phase_change.enabled &&
            two_phase_control_volume_phase_mode(previous) ==
                TwoPhaseControlVolumePhaseMode::two_phase) {
            const thermo::SaturationState saturation =
                properties_->evaluate_saturation(candidate.pressure_pa);
            const physics::PhaseChangeEvaluation phase_change =
                physics::evaluate_interfacial_phase_exchange({
                    .state = candidate,
                    .vapor = candidate_vapor,
                    .liquid = candidate_liquid,
                    .saturation = saturation,
                    .parameters = parameters_.phase_change,
                    .step_s = context.step_s,
                    .vapor_wall_heat_w_m3 =
                        context.inputs[vapor_wall_heat] /
                        parameters_.volume_m3,
                    .liquid_wall_heat_w_m3 =
                        context.inputs[liquid_wall_heat] /
                        parameters_.volume_m3,
                }, parameters_.interfacial_heat);
            const std::array<double, width> sources{
                phase_change.mass_transfer_kg_m3_s * parameters_.volume_m3,
                -phase_change.mass_transfer_kg_m3_s * parameters_.volume_m3,
                phase_change.vapor_energy_source_w_m3 * parameters_.volume_m3,
                phase_change.liquid_energy_source_w_m3 * parameters_.volume_m3,
            };
            for (std::size_t row = 0U; row < width; ++row) {
                residuals[row] -= sources[row];
                for (std::size_t column = 0U; column < width; ++column) {
                    const double derivative = row == 0U
                        ? phase_change.d_mass_transfer[column]
                        : (row == 1U
                               ? -phase_change.d_mass_transfer[column]
                               : (row == 2U
                                      ? phase_change.d_vapor_energy_source[column]
                                      : phase_change.d_liquid_energy_source[column]));
                    jacobian[row * width + column] -=
                        parameters_.volume_m3 * derivative;
                }
            }
        }
        residuals[2U] -= context.inputs[vapor_wall_heat];
        residuals[3U] -= context.inputs[liquid_wall_heat];
        for (std::size_t row = 0U; row < width; ++row) {
            system.add_residual(
                location_.global_equation_begin + row,
                residuals[row]);
            for (std::size_t column = 0U; column < width; ++column) {
                system.add_jacobian(
                    jacobian_slots_[row * width + column],
                    jacobian[row * width + column]);
            }
        }
    }

    void apply_active_equations(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        const core::NodeState previous = state_at(context.previous, location_);
        const TwoPhaseControlVolumePhaseMode mode =
            two_phase_control_volume_phase_mode(previous);
        if (mode == TwoPhaseControlVolumePhaseMode::two_phase) {
            return;
        }
        const core::NodeState candidate = state_at(context.candidate, location_);
        const thermo::SaturationState saturation =
            properties_->evaluate_saturation(candidate.pressure_pa);
        if (mode == TwoPhaseControlVolumePhaseMode::liquid_only) {
            // In liquid-only mode use total mass conservation in the first
            // row. This retains all external mass contributions and keeps the
            // pressure pivot available when KLU reuses its numerical ordering
            // across a phase-mode transition.
            const std::size_t total_mass_row =
                location_.global_equation_begin;
            const std::size_t liquid_mass_row =
                location_.global_equation_begin + 1U;
            system.add_row(total_mass_row, liquid_mass_row);
            const std::size_t vapor_energy_row =
                location_.global_equation_begin + 2U;
            const std::size_t liquid_energy_row =
                location_.global_equation_begin + 3U;
            system.add_row(liquid_energy_row, vapor_energy_row);

            const std::size_t alpha_row = liquid_mass_row;
            system.clear_row(alpha_row);
            system.add_residual(alpha_row, candidate.void_fraction);
            system.add_jacobian(
                jacobian_slots_[1U * width + void_fraction], 1.0);

            const std::size_t seed_row = vapor_energy_row;
            system.clear_row(seed_row);
            system.add_residual(
                seed_row,
                candidate.vapor_enthalpy_j_kg -
                    saturation.vapor_enthalpy_j_kg);
            system.add_jacobian(
                jacobian_slots_[2U * width + pressure],
                -saturation.d_vapor_enthalpy_d_pressure);
            system.add_jacobian(
                jacobian_slots_[2U * width + vapor_enthalpy], 1.0);
        } else {
            const std::size_t vapor_mass_row =
                location_.global_equation_begin;
            const std::size_t liquid_mass_row =
                location_.global_equation_begin + 1U;
            system.add_row(vapor_mass_row, liquid_mass_row);
            const std::size_t vapor_energy_row =
                location_.global_equation_begin + 2U;
            const std::size_t liquid_energy_row =
                location_.global_equation_begin + 3U;
            system.add_row(vapor_energy_row, liquid_energy_row);

            const std::size_t alpha_row =
                liquid_mass_row;
            system.clear_row(alpha_row);
            system.add_residual(alpha_row, candidate.void_fraction - 1.0);
            system.add_jacobian(
                jacobian_slots_[1U * width + void_fraction], 1.0);

            const std::size_t seed_row = liquid_energy_row;
            system.clear_row(seed_row);
            system.add_residual(
                seed_row,
                candidate.liquid_enthalpy_j_kg -
                    saturation.liquid_enthalpy_j_kg);
            system.add_jacobian(
                jacobian_slots_[3U * width + pressure],
                -saturation.d_liquid_enthalpy_d_pressure);
            system.add_jacobian(
                jacobian_slots_[3U * width + liquid_enthalpy], 1.0);
        }
    }

    [[nodiscard]] bool apply_post_convergence_transition(
        core::ModelState& candidate) const noexcept override {
        if (!state_is_valid(candidate)) {
            return false;
        }
        core::NodeState state = state_at(candidate, location_);
        const TwoPhaseControlVolumePhaseMode current =
            two_phase_control_volume_phase_mode(state);
        TwoPhaseControlVolumePhaseMode target = current;
        try {
            if (current == TwoPhaseControlVolumePhaseMode::two_phase) {
                const std::array<double, 2> mass_fractions =
                    phase_mass_fractions(*properties_, state);
                if (mass_fractions[0] <= phase_mass_fraction_off) {
                    target = TwoPhaseControlVolumePhaseMode::liquid_only;
                } else if (
                    mass_fractions[1] <= phase_mass_fraction_off) {
                    target = TwoPhaseControlVolumePhaseMode::vapor_only;
                }
            } else {
                const thermo::SaturationState saturation =
                    properties_->evaluate_saturation(state.pressure_pa);
                if (current == TwoPhaseControlVolumePhaseMode::liquid_only &&
                    state.liquid_enthalpy_j_kg -
                            saturation.liquid_enthalpy_j_kg >
                        phase_trigger_j_kg) {
                    target = TwoPhaseControlVolumePhaseMode::two_phase;
                } else if (
                    current == TwoPhaseControlVolumePhaseMode::vapor_only &&
                    saturation.vapor_enthalpy_j_kg -
                            state.vapor_enthalpy_j_kg >
                        phase_trigger_j_kg) {
                    target = TwoPhaseControlVolumePhaseMode::two_phase;
                }
            }
        } catch (...) {
            return false;
        }
        if (target == current) {
            return true;
        }
        if (!project_state_to_phase_mode(
                parameters_, *properties_, state, current, target)) {
            // A small *mass* fraction does not imply that the corresponding
            // occupied volume can be removed. In particular, dilute steam in a
            // nearly full rigid vessel may still need a material vapor space:
            // no admissible pure-liquid (p,h) can preserve both total M and U.
            // Disappearance is an optional representation change. Keep the
            // already converged two-phase state if that conservative mapping
            // is infeasible; do not reject the physical network solution.
            // Appearance from an existing pure phase is different: it is a
            // required thermodynamic transition and failure still rejects.
            if (current == TwoPhaseControlVolumePhaseMode::two_phase) {
                return true;
            }
            return false;
        }
        const std::size_t begin = location_.device_value_begin;
        candidate.device_values[begin + pressure] = state.pressure_pa;
        candidate.device_values[begin + void_fraction] = state.void_fraction;
        candidate.device_values[begin + vapor_enthalpy] =
            state.vapor_enthalpy_j_kg;
        candidate.device_values[begin + liquid_enthalpy] =
            state.liquid_enthalpy_j_kg;
        return true;
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() < location_.device_value_begin + width) {
            return false;
        }
        const std::size_t begin = location_.device_value_begin;
        const double p = candidate.device_values[begin + pressure];
        const double alpha = candidate.device_values[begin + void_fraction];
        const double h_g = candidate.device_values[begin + vapor_enthalpy];
        const double h_l = candidate.device_values[begin + liquid_enthalpy];
        return std::isfinite(p) && std::isfinite(alpha) &&
            std::isfinite(h_g) && std::isfinite(h_l) &&
            p >= thermo::first_release_minimum_pressure_pa &&
            p <= thermo::first_release_maximum_pressure_pa &&
            alpha >= 0.0 && alpha <= 1.0 &&
            h_g > 0.0 && h_g <= 5.0e6 && h_l > 0.0 && h_l <= 5.0e6;
    }

private:
    TwoPhaseControlVolumeParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, width * width> jacobian_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

std::optional<physics::VesselPortGeometry> vessel_nozzle_geometry(
    const TwoPhaseControlVolumeParameters& parameters, const std::string_view port_id) {
    if (!parameters.vessel_geometry) return std::nullopt;
    for (const auto& nozzle : parameters.vessel_geometry->nozzles) {
        if (nozzle.id == port_id) {
            return physics::VesselPortGeometry{
                parameters.vessel_geometry->height_m, nozzle.center_height_m, nozzle.diameter_m};
        }
    }
    throw std::invalid_argument("unknown open vessel nozzle: " + std::string(port_id));
}

TwoPhaseControlVolumePhaseMode two_phase_control_volume_phase_mode(
    const core::NodeState& state) noexcept {
    if (state.void_fraction == 0.0) {
        return TwoPhaseControlVolumePhaseMode::liquid_only;
    }
    if (state.void_fraction == 1.0) {
        return TwoPhaseControlVolumePhaseMode::vapor_only;
    }
    return TwoPhaseControlVolumePhaseMode::two_phase;
}

TwoPhaseControlVolumeEvaluation evaluate_two_phase_control_volume(
    const TwoPhaseControlVolumeParameters& parameters,
    const core::NodeState& previous,
    const core::NodeState& candidate,
    const thermo::PhaseState& previous_vapor,
    const thermo::PhaseState& previous_liquid,
    const thermo::PhaseState& candidate_vapor,
    const thermo::PhaseState& candidate_liquid,
    const double step_s) {
    validate_parameters(parameters);
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument(
            "two-phase control-volume step must be finite and positive");
    }
    const physics::InventoryEvaluation previous_inventory =
        physics::evaluate_inventory(
            parameters.volume_m3, previous,
            density_state(previous_vapor), density_state(previous_liquid));
    const physics::InventoryEvaluation candidate_inventory =
        physics::evaluate_inventory(
            parameters.volume_m3, candidate,
            density_state(candidate_vapor), density_state(candidate_liquid));
    const double inverse_step = 1.0 / step_s;
    TwoPhaseControlVolumeEvaluation result{.inventory = candidate_inventory};
    for (std::size_t row = 0U; row < width; ++row) {
        result.residuals[row] =
            (candidate_inventory.values[row] - previous_inventory.values[row]) *
            inverse_step;
        for (std::size_t column = 0U; column < width; ++column) {
            result.jacobian[row * width + column] =
                candidate_inventory.derivative(row, column) * inverse_step;
        }
    }
    const double volume_rate = parameters.volume_m3 *
        (candidate.void_fraction - previous.void_fraction) * inverse_step;
    const double pressure_work = candidate.pressure_pa * volume_rate;
    result.residuals[2] += pressure_work;
    result.residuals[3] -= pressure_work;
    result.jacobian[2U * width + pressure] += volume_rate;
    result.jacobian[2U * width + void_fraction] +=
        candidate.pressure_pa * parameters.volume_m3 * inverse_step;
    result.jacobian[3U * width + pressure] -= volume_rate;
    result.jacobian[3U * width + void_fraction] -=
        candidate.pressure_pa * parameters.volume_m3 * inverse_step;
    // A missing phase has no physical interface. Use the same active mode as
    // the mass-transfer and active-equation assembly for this accepted step.
    // With phase change enabled, the compiled block assembles coupled film
    // heat and latent transfer together after obtaining saturation properties.
    if (!parameters.phase_change.enabled && parameters.interfacial_heat.coefficient_w_m3_k > 0.0 &&
        two_phase_control_volume_phase_mode(previous) ==
            TwoPhaseControlVolumePhaseMode::two_phase) {
        const auto exchange = physics::evaluate_interfacial_heat(
            candidate_vapor, candidate_liquid, parameters.interfacial_heat);
        result.residuals[2] -= parameters.volume_m3 *
            exchange.vapor_energy_source_w_m3;
        result.residuals[3] -= parameters.volume_m3 *
            exchange.liquid_energy_source_w_m3;
        for (std::size_t column = 0U; column < width; ++column) {
            result.jacobian[2U * width + column] -= parameters.volume_m3 *
                exchange.d_vapor_energy_source[column];
            result.jacobian[3U * width + column] -= parameters.volume_m3 *
                exchange.d_liquid_energy_source[column];
        }
    }
    return result;
}

TwoPhaseControlVolumeEquationBlockDefinition::
    TwoPhaseControlVolumeEquationBlockDefinition(
        TwoPhaseControlVolumeParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "two_phase_control_volume_v1",
          .variables = {
              {.id = "pressure_pa",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = 1.0e6,
               .minimum = thermo::first_release_minimum_pressure_pa,
               .maximum = thermo::first_release_maximum_pressure_pa,
               .snapshot_required = true,
               .unit = "Pa"},
              {.id = "void_fraction",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = 1.0,
               .minimum = 0.0,
               .maximum = 1.0,
               .snapshot_required = true,
               .unit = "1"},
              {.id = "vapor_enthalpy_j_kg",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = 1.0e6,
               .minimum = 1.0,
               .maximum = 5.0e6,
               .snapshot_required = true,
               .unit = "J/kg"},
              {.id = "liquid_enthalpy_j_kg",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = 1.0e6,
               .minimum = 1.0,
               .maximum = 5.0e6,
               .snapshot_required = true,
               .unit = "J/kg"},
          },
          .equation_count = width,
          .inputs = {
              {.id = "vapor_wall_heat_w",
               .nominal_scale = 1.0e5,
               .minimum = -1.0e9,
               .maximum = 1.0e9,
               .unit = "W"},
              {.id = "liquid_wall_heat_w",
               .nominal_scale = 1.0e5,
               .minimum = -1.0e9,
               .maximum = 1.0e9,
               .unit = "W"},
          },
          .ports = make_ports(parameters_),
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
TwoPhaseControlVolumeEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void TwoPhaseControlVolumeEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (location.device_value_begin + width > layout.device_value_count()) {
        throw std::out_of_range(
            "two-phase control-volume location is outside the layout");
    }
    for (std::size_t row = 0U; row < width; ++row) {
        for (std::size_t column = 0U; column < width; ++column) {
            entries.push_back({
                .row = location.global_equation_begin + row,
                .column = location.global_variable_begin + column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
TwoPhaseControlVolumeEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledTwoPhaseControlVolumeBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_two_phase_control_volume_equation_block(
    TwoPhaseControlVolumeParameters parameters) {
    return std::make_shared<TwoPhaseControlVolumeEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
