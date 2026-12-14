#include "pts/devices/deaerator.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t pressure = 0U;
constexpr std::size_t liquid_level = 1U;
constexpr std::size_t liquid_enthalpy = 2U;
constexpr std::size_t vapor_enthalpy = 3U;
constexpr std::size_t liquid_void_fraction = 4U;
constexpr std::size_t vapor_void_fraction = 5U;
constexpr std::size_t liquid_outlet_pressure = 6U;
constexpr double gravity_m_s2 = 9.80665;
constexpr double liquid_void_fraction_floor = 1.0e-8;
constexpr double vapor_void_fraction_ceiling =
    1.0 - liquid_void_fraction_floor;

double value_at(
    const DeaeratorParameters& parameters,
    const core::ModelState& state,
    const std::size_t coordinate) {
    if (parameters.first_device_value + coordinate >=
        state.device_values.size()) {
        throw std::invalid_argument("deaerator state has the wrong shape");
    }
    return state.device_values[parameters.first_device_value + coordinate];
}

void validate_parameters(const DeaeratorParameters& p) {
    if (!std::isfinite(p.total_volume_m3) || p.total_volume_m3 <= 0.0 ||
        !std::isfinite(p.cross_section_area_m2) ||
        p.cross_section_area_m2 <= 0.0 ||
        !std::isfinite(p.minimum_liquid_level_m) ||
        !std::isfinite(p.maximum_liquid_level_m) ||
        !std::isfinite(p.nominal_liquid_level_m) ||
        p.minimum_liquid_level_m < 0.0 ||
        !(p.minimum_liquid_level_m < p.nominal_liquid_level_m) ||
        !(p.nominal_liquid_level_m < p.maximum_liquid_level_m) ||
        p.cross_section_area_m2 * p.maximum_liquid_level_m >=
            p.total_volume_m3 ||
        !std::isfinite(p.minimum_pressure_pa) ||
        !std::isfinite(p.maximum_pressure_pa) ||
        !std::isfinite(p.nominal_pressure_pa) ||
        p.minimum_pressure_pa < thermo::first_release_minimum_pressure_pa ||
        p.maximum_pressure_pa > thermo::first_release_maximum_pressure_pa ||
        !(p.minimum_pressure_pa < p.nominal_pressure_pa) ||
        !(p.nominal_pressure_pa < p.maximum_pressure_pa) ||
        !std::isfinite(p.liquid_subcooling_k) ||
        p.liquid_subcooling_k < 0.0 || p.liquid_subcooling_k > 30.0 ||
        !std::isfinite(p.phase_equilibration_time_s) ||
        p.phase_equilibration_time_s <= 0.0 ||
        !std::isfinite(p.direct_contact_conductance_w_k) ||
        p.direct_contact_conductance_w_k < 0.0 ||
        !std::isfinite(p.maximum_total_mass_flow_kg_s) ||
        p.maximum_total_mass_flow_kg_s <= 0.0) {
        throw std::invalid_argument(
            "deaerator parameters are outside their physical domain");
    }
    if (p.liquid_outlet_elevation_m.has_value() &&
        (!std::isfinite(*p.liquid_outlet_elevation_m) ||
         *p.liquid_outlet_elevation_m < 0.0 ||
         *p.liquid_outlet_elevation_m >= p.minimum_liquid_level_m)) {
        throw std::invalid_argument(
            "deaerator liquid outlet elevation must be nonnegative and "
            "below the minimum liquid level");
    }
}

std::vector<solver::EquationBlockPortDefinition> make_ports(
    const DeaeratorParameters& parameters) {
    const auto port = [](
        std::string id,
        const solver::FluidPhaseCapability phase,
        const std::size_t alpha_index,
        const std::size_t pressure_index = pressure) {
        return solver::EquationBlockPortDefinition{
            .id = std::move(id),
            .kind = solver::PhysicalPortKind::two_phase_fluid,
            .across_variable_indices = {
                pressure_index, alpha_index, vapor_enthalpy, liquid_enthalpy},
            .through_equation_indices = {
                pressure, liquid_level, liquid_enthalpy, vapor_enthalpy},
            .fluid_medium = solver::FluidMedium::water_steam,
            .fluid_phase_capability = phase,
        };
    };
    const std::size_t outlet_pressure =
        parameters.liquid_outlet_elevation_m.has_value()
        ? liquid_outlet_pressure : pressure;
    if (parameters.application ==
        TwoPhaseVesselApplication::drain_flash_separation) {
        return {
            port("drain_in", solver::FluidPhaseCapability::liquid,
                 liquid_void_fraction),
            port("flash_steam_out", solver::FluidPhaseCapability::vapor,
                 vapor_void_fraction),
            port("liquid_out", solver::FluidPhaseCapability::liquid,
                 liquid_void_fraction, outlet_pressure),
        };
    }
    return {
        port("heating_steam_in", solver::FluidPhaseCapability::vapor,
             vapor_void_fraction),
        port("condensate_in", solver::FluidPhaseCapability::liquid,
             liquid_void_fraction),
        port("drain_in", solver::FluidPhaseCapability::liquid,
             liquid_void_fraction),
        port("feedwater_out", solver::FluidPhaseCapability::liquid,
             liquid_void_fraction, outlet_pressure),
        port("vent_out", solver::FluidPhaseCapability::vapor,
             vapor_void_fraction),
    };
}

struct StoredState {
    double pressure_pa{};
    double level_m{};
    double liquid_enthalpy_j_kg{};
    double vapor_enthalpy_j_kg{};
    double liquid_volume_m3{};
    double vapor_volume_m3{};
    thermo::PhaseState liquid;
    thermo::PhaseState vapor;
    double liquid_mass_kg{};
    double vapor_mass_kg{};
    double total_mass_kg{};
    double total_internal_energy_j{};
};

StoredState stored_state(
    const DeaeratorParameters& p,
    const core::ModelState& state,
    const thermo::PhasePropertyBackend& properties) {
    StoredState result;
    result.pressure_pa = value_at(p, state, pressure);
    result.level_m = value_at(p, state, liquid_level);
    result.liquid_enthalpy_j_kg = value_at(p, state, liquid_enthalpy);
    result.vapor_enthalpy_j_kg = value_at(p, state, vapor_enthalpy);
    if (!std::isfinite(result.pressure_pa) ||
        !std::isfinite(result.level_m) ||
        !std::isfinite(result.liquid_enthalpy_j_kg) ||
        !std::isfinite(result.vapor_enthalpy_j_kg)) {
        throw std::invalid_argument("deaerator state is not finite");
    }
    result.liquid_volume_m3 = p.cross_section_area_m2 * result.level_m;
    result.vapor_volume_m3 = p.total_volume_m3 - result.liquid_volume_m3;
    if (!(result.liquid_volume_m3 > 0.0) ||
        !(result.vapor_volume_m3 > 0.0)) {
        throw std::out_of_range("deaerator phase volumes are invalid");
    }
    result.liquid = properties.evaluate({
        thermo::Phase::liquid,
        result.pressure_pa,
        result.liquid_enthalpy_j_kg,
    });
    result.vapor = properties.evaluate({
        thermo::Phase::vapor,
        result.pressure_pa,
        result.vapor_enthalpy_j_kg,
    });
    result.liquid_mass_kg =
        result.liquid.density_kg_m3 * result.liquid_volume_m3;
    result.vapor_mass_kg =
        result.vapor.density_kg_m3 * result.vapor_volume_m3;
    result.total_mass_kg = result.liquid_mass_kg + result.vapor_mass_kg;
    result.total_internal_energy_j =
        result.liquid_mass_kg *
            result.liquid.specific_internal_energy_j_kg +
        result.vapor_mass_kg * result.vapor.specific_internal_energy_j_kg;
    return result;
}

DeaeratorEvaluation evaluate_with_stored_states(
    const DeaeratorParameters& p,
    const StoredState& old,
    const StoredState& now,
    const core::ModelState& candidate,
    const double step_s,
    const thermo::PhasePropertyBackend& properties) {
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument("deaerator step must be positive");
    }
    const double liquid_alpha = value_at(p, candidate, liquid_void_fraction);
    const double vapor_alpha = value_at(p, candidate, vapor_void_fraction);
    if (!std::isfinite(liquid_alpha) || !std::isfinite(vapor_alpha)) {
        throw std::invalid_argument("deaerator port phase state is invalid");
    }

    const auto saturation = properties.evaluate_saturation(now.pressure_pa);
    const auto saturated_liquid = properties.evaluate({
        thermo::Phase::liquid,
        now.pressure_pa,
        saturation.liquid_enthalpy_j_kg,
    });
    const double target_liquid_enthalpy =
        saturation.liquid_enthalpy_j_kg -
        saturated_liquid.specific_heat_cp_j_kg_k * p.liquid_subcooling_k;
    const double target_vapor_enthalpy = saturation.vapor_enthalpy_j_kg;
    const double inverse_step = 1.0 / step_s;
    const double liquid_mass_storage_rate =
        (now.liquid_mass_kg - old.liquid_mass_kg) * inverse_step;
    const double steam_mass_storage_rate =
        (now.vapor_mass_kg - old.vapor_mass_kg) * inverse_step;
    const double liquid_energy_now = now.liquid_mass_kg *
        now.liquid.specific_internal_energy_j_kg;
    const double liquid_energy_old = old.liquid_mass_kg *
        old.liquid.specific_internal_energy_j_kg;
    const double steam_energy_now = now.vapor_mass_kg *
        now.vapor.specific_internal_energy_j_kg;
    const double steam_energy_old = old.vapor_mass_kg *
        old.vapor.specific_internal_energy_j_kg;
    const double liquid_energy_storage_rate =
        (liquid_energy_now - liquid_energy_old) * inverse_step;
    const double steam_energy_storage_rate =
        (steam_energy_now - steam_energy_old) * inverse_step;
    const double latent_heat_j_kg = std::max(
        1.0e5, target_vapor_enthalpy - target_liquid_enthalpy);
    const double raw_phase_change_mass_flow =
        now.liquid_mass_kg *
        (now.liquid_enthalpy_j_kg - target_liquid_enthalpy) /
        (latent_heat_j_kg * p.phase_equilibration_time_s);
    const double phase_change_mass_flow = std::clamp(
        raw_phase_change_mass_flow,
        -p.maximum_total_mass_flow_kg_s,
        p.maximum_total_mass_flow_kg_s);
    const double direct_contact_heat_transfer =
        p.direct_contact_conductance_w_k *
        (now.vapor.temperature_k - now.liquid.temperature_k);
    // Condensation driven by subcooled liquid removes the actual donor steam,
    // including its superheat. Removing only saturated-vapor enthalpy would
    // leave excess energy behind as vapor inventory shrinks.
    const double phase_transfer_enthalpy = phase_change_mass_flow < 0.0
        ? now.vapor_enthalpy_j_kg : target_vapor_enthalpy;

    DeaeratorEvaluation result{
        .pressure_pa = now.pressure_pa,
        .liquid_outlet_pressure_pa = now.pressure_pa,
        .hydrostatic_pressure_pa = 0.0,
        .saturation_temperature_k = saturation.temperature_k,
        .liquid_temperature_k = now.liquid.temperature_k,
        .liquid_level_m = now.level_m,
        .liquid_level_fraction =
            (now.level_m - p.minimum_liquid_level_m) /
            (p.maximum_liquid_level_m - p.minimum_liquid_level_m),
        .liquid_volume_m3 = now.liquid_volume_m3,
        .steam_volume_m3 = now.vapor_volume_m3,
        .liquid_mass_kg = now.liquid_mass_kg,
        .steam_mass_kg = now.vapor_mass_kg,
        .total_fluid_mass_kg = now.total_mass_kg,
        .total_internal_energy_j = now.total_internal_energy_j,
        .total_mass_storage_rate_kg_s =
            (now.total_mass_kg - old.total_mass_kg) * inverse_step,
        .total_energy_storage_rate_w =
            (now.total_internal_energy_j - old.total_internal_energy_j) *
            inverse_step,
        .liquid_mass_storage_rate_kg_s = liquid_mass_storage_rate,
        .steam_mass_storage_rate_kg_s = steam_mass_storage_rate,
        .liquid_energy_storage_rate_w = liquid_energy_storage_rate,
        .steam_energy_storage_rate_w = steam_energy_storage_rate,
        .phase_change_mass_flow_kg_s = phase_change_mass_flow,
        .direct_contact_heat_transfer_w = direct_contact_heat_transfer,
        .liquid_enthalpy_j_kg = now.liquid_enthalpy_j_kg,
        .vapor_enthalpy_j_kg = now.vapor_enthalpy_j_kg,
        .liquid_port_void_fraction = liquid_alpha,
        .vapor_port_void_fraction = vapor_alpha,
        .equilibrium_liquid_enthalpy_residual_j_kg =
            now.liquid_enthalpy_j_kg - target_liquid_enthalpy,
        .equilibrium_vapor_enthalpy_residual_j_kg =
            now.vapor_enthalpy_j_kg - target_vapor_enthalpy,
    };
    result.residuals[pressure] =
        result.steam_mass_storage_rate_kg_s - phase_change_mass_flow;
    result.residuals[liquid_level] =
        result.liquid_mass_storage_rate_kg_s + phase_change_mass_flow;
    result.residuals[liquid_enthalpy] =
        result.steam_energy_storage_rate_w -
        phase_change_mass_flow * phase_transfer_enthalpy +
        direct_contact_heat_transfer;
    result.residuals[vapor_enthalpy] =
        result.liquid_energy_storage_rate_w +
        phase_change_mass_flow * phase_transfer_enthalpy -
        direct_contact_heat_transfer;
    result.residuals[liquid_void_fraction] =
        liquid_alpha - liquid_void_fraction_floor;
    result.residuals[vapor_void_fraction] =
        vapor_alpha - vapor_void_fraction_ceiling;
    if (p.liquid_outlet_elevation_m.has_value()) {
        const double outlet_pressure =
            value_at(p, candidate, liquid_outlet_pressure);
        if (!std::isfinite(outlet_pressure)) {
            throw std::invalid_argument(
                "deaerator liquid outlet pressure is not finite");
        }
        const double submergence =
            now.level_m - *p.liquid_outlet_elevation_m;
        result.liquid_outlet_pressure_pa = outlet_pressure;
        result.hydrostatic_pressure_pa =
            now.liquid.density_kg_m3 * gravity_m_s2 * submergence;
        result.residuals[liquid_outlet_pressure] =
            outlet_pressure - now.pressure_pa -
            result.hydrostatic_pressure_pa;
        const std::size_t row = liquid_outlet_pressure *
            maximum_deaerator_coordinate_count;
        result.jacobian[row + liquid_outlet_pressure] = 1.0;
        result.jacobian[row + pressure] = -1.0 -
            now.liquid.d_density_d_pressure * gravity_m_s2 * submergence;
        result.jacobian[row + liquid_level] =
            -now.liquid.density_kg_m3 * gravity_m_s2;
        result.jacobian[row + liquid_enthalpy] =
            -now.liquid.d_density_d_enthalpy * gravity_m_s2 * submergence;
    }
    return result;
}

DeaeratorEvaluation evaluate_prevalidated(
    const DeaeratorParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const thermo::PhasePropertyBackend& properties) {
    const StoredState old = stored_state(p, previous, properties);
    const StoredState now = stored_state(p, candidate, properties);
    return evaluate_with_stored_states(
        p, old, now, candidate, step_s, properties);
}

double perturbation_step(
    const DeaeratorParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    const double value = value_at(p, state, coordinate);
    if (coordinate == pressure) {
        return std::max(1.0, std::abs(value) * 1.0e-7);
    }
    if (coordinate == liquid_level) {
        return std::max(1.0e-7, std::abs(value) * 1.0e-7);
    }
    if (coordinate == liquid_enthalpy || coordinate == vapor_enthalpy) {
        return std::max(0.01, std::abs(value) * 1.0e-8);
    }
    return 1.0e-7;
}

std::optional<DeaeratorEvaluation> try_evaluate(
    const DeaeratorParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_prevalidated(
            p, previous, candidate, step_s, properties);
    } catch (...) {
        return std::nullopt;
    }
}

std::optional<DeaeratorEvaluation> try_evaluate_with_old_state(
    const DeaeratorParameters& p,
    const StoredState& old,
    const core::ModelState& candidate,
    const double step_s,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        const StoredState now = stored_state(p, candidate, properties);
        return evaluate_with_stored_states(
            p, old, now, candidate, step_s, properties);
    } catch (...) {
        return std::nullopt;
    }
}

class CompiledDeaeratorBlock final : public solver::CompiledEquationBlock {
public:
    CompiledDeaeratorBlock(
        DeaeratorParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.phase_property_backend != nullptr
                  ? parameters_.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error("deaerator coordinates are misaligned");
        }
        const std::size_t count = deaerator_value_count(parameters_);
        for (std::size_t row = 0U; row < count; ++row) {
            for (std::size_t column = 0U; column < count;
                 ++column) {
                slots_[row * maximum_deaerator_coordinate_count + column] =
                    required_slot(
                        pattern,
                        location_.global_equation_begin + row,
                        location_.global_variable_begin + column);
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (!inputs.empty() ||
            parameters_.first_device_value + deaerator_value_count(parameters_) >
                initial.device_values.size()) {
            throw std::invalid_argument("deaerator initial shape is invalid");
        }
        if (!state_is_valid_for_step(initial, initial, 0.02)) {
            throw std::out_of_range("deaerator initial state is invalid");
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t,
        const double) const noexcept override { return false; }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        const std::size_t count = deaerator_value_count(parameters_);
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <
                location_.global_equation_begin + count ||
            column_scales.size() <
                location_.global_variable_begin + count) {
            throw std::invalid_argument("deaerator scale context is invalid");
        }
        const double power_scale =
            p_max_flow() * 4.0e6;
        const std::array<double, maximum_deaerator_coordinate_count> rows{
            p_max_flow(), p_max_flow(), power_scale, power_scale, 1.0, 1.0,
            parameters_.nominal_pressure_pa};
        const std::array<double, maximum_deaerator_coordinate_count> columns{
            parameters_.nominal_pressure_pa,
            parameters_.nominal_liquid_level_m,
            1.0e6,
            3.0e6,
            1.0,
            1.0,
            parameters_.nominal_pressure_pa,
        };
        for (std::size_t index = 0U; index < count;
             ++index) {
            row_scales[location_.global_equation_begin + index] = rows[index];
            column_scales[location_.global_variable_begin + index] =
                columns[index];
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument("deaerator received unexpected inputs");
        }
        const StoredState old = stored_state(
            parameters_, context.previous, *properties_);
        const StoredState now = stored_state(
            parameters_, context.candidate, *properties_);
        const DeaeratorEvaluation baseline = evaluate_with_stored_states(
            parameters_, old, now, context.candidate,
            context.step_s, *properties_);
        const std::size_t count = deaerator_value_count(parameters_);
        for (std::size_t row = 0U; row < count; ++row) {
            system.add_residual(
                location_.global_equation_begin + row,
                baseline.residuals[row]);
        }
        for (std::size_t column = 0U; column < deaerator_coordinate_count;
             ++column) {
            if (column == liquid_void_fraction ||
                column == vapor_void_fraction) {
                for (std::size_t row = 0U;
                     row < deaerator_coordinate_count; ++row) {
                    system.add_jacobian(
                        slots_[row * maximum_deaerator_coordinate_count + column],
                        row == column ? 1.0 : 0.0);
                }
                continue;
            }
            const double step = perturbation_step(
                parameters_, context.candidate, column);
            core::ModelState plus = context.candidate;
            core::ModelState minus = context.candidate;
            plus.device_values[parameters_.first_device_value + column] += step;
            minus.device_values[parameters_.first_device_value + column] -= step;
            const auto plus_value = try_evaluate_with_old_state(
                parameters_, old, plus, context.step_s, *properties_);
            const auto minus_value = try_evaluate_with_old_state(
                parameters_, old, minus, context.step_s, *properties_);
            if (!plus_value.has_value() && !minus_value.has_value()) {
                throw std::out_of_range(
                    "deaerator Jacobian perturbation left its domain");
            }
            for (std::size_t row = 0U; row < deaerator_coordinate_count;
                 ++row) {
                const double derivative = plus_value.has_value() &&
                        minus_value.has_value()
                    ? (plus_value->residuals[row] -
                       minus_value->residuals[row]) / (2.0 * step)
                    : plus_value.has_value()
                        ? (plus_value->residuals[row] -
                           baseline.residuals[row]) / step
                        : (baseline.residuals[row] -
                           minus_value->residuals[row]) / step;
                system.add_jacobian(
                    slots_[row * maximum_deaerator_coordinate_count + column],
                    derivative);
            }
        }
        if (parameters_.liquid_outlet_elevation_m.has_value()) {
            // The additional algebraic pressure does not enter storage or
            // phase-change equations. Its row uses the density derivatives
            // already obtained for the bulk liquid; no new property probes.
            for (std::size_t column = 0U; column < count; ++column) {
                const std::size_t slot = liquid_outlet_pressure *
                    maximum_deaerator_coordinate_count + column;
                system.add_jacobian(slots_[slot], baseline.jacobian[slot]);
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        return state_is_valid_for_step(candidate, candidate, 0.02);
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        const auto value = try_evaluate(
            parameters_, previous, candidate, step_s, *properties_);
        if (!value.has_value()) return false;
        return value->pressure_pa >= parameters_.minimum_pressure_pa &&
            value->pressure_pa <= parameters_.maximum_pressure_pa &&
            (!parameters_.liquid_outlet_elevation_m.has_value() ||
             (value->liquid_outlet_pressure_pa >=
                  thermo::first_release_minimum_pressure_pa &&
              value->liquid_outlet_pressure_pa <=
                  thermo::first_release_maximum_pressure_pa &&
              value->pressure_pa + value->hydrostatic_pressure_pa <=
                  thermo::first_release_maximum_pressure_pa)) &&
            value->liquid_level_m >= parameters_.minimum_liquid_level_m &&
            value->liquid_level_m <= parameters_.maximum_liquid_level_m &&
            value->liquid_port_void_fraction >= 0.0 &&
            value->liquid_port_void_fraction <= 1.0e-4 &&
            value->vapor_port_void_fraction >= 0.9999 &&
            value->vapor_port_void_fraction <= 1.0;
    }

private:
    [[nodiscard]] double p_max_flow() const noexcept {
        return parameters_.maximum_total_mass_flow_kg_s;
    }

    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const auto slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error("deaerator sparse entry was not declared");
        }
        return *slot;
    }

    DeaeratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t,
        maximum_deaerator_coordinate_count *
        maximum_deaerator_coordinate_count> slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

DeaeratorEvaluation evaluate_deaerator(
    const DeaeratorParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    validate_parameters(parameters);
    const auto properties = parameters.phase_property_backend != nullptr
        ? parameters.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    return evaluate_prevalidated(
        parameters, previous, candidate, step_s, *properties);
}

DeaeratorEquationBlockDefinition::DeaeratorEquationBlockDefinition(
    DeaeratorParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    descriptor_.type_id = parameters_.application ==
            TwoPhaseVesselApplication::drain_flash_separation
        ? "flash_tank_v1"
        : "deaerator_v1";
    descriptor_.variables = {
        {.id = "pressure_pa",
         .kind = solver::EquationVariableKind::differential,
         .nominal_scale = parameters_.nominal_pressure_pa,
         .minimum = parameters_.minimum_pressure_pa,
         .maximum = parameters_.maximum_pressure_pa,
         .snapshot_required = true,
         .unit = "Pa",
         .steady_state_storage_equation = pressure},
        {.id = "liquid_level_m",
         .kind = solver::EquationVariableKind::differential,
         .nominal_scale = parameters_.nominal_liquid_level_m,
         .minimum = parameters_.minimum_liquid_level_m,
         .maximum = parameters_.maximum_liquid_level_m,
         .snapshot_required = true,
         .unit = "m",
         .steady_state_storage_equation = liquid_level},
        {.id = "liquid_enthalpy_j_kg",
         .kind = solver::EquationVariableKind::differential,
         .nominal_scale = 1.0e6,
         .minimum = 1.0,
         .maximum = 4.0e6,
         .snapshot_required = true,
         .unit = "J/kg",
         .steady_state_storage_equation = vapor_enthalpy},
        {.id = "vapor_enthalpy_j_kg",
         .kind = solver::EquationVariableKind::differential,
         .nominal_scale = 3.0e6,
         .minimum = 1.0,
         .maximum = 5.0e6,
         .snapshot_required = true,
         .unit = "J/kg",
         .steady_state_storage_equation = liquid_enthalpy},
        {.id = "liquid_port_void_fraction",
         .kind = solver::EquationVariableKind::algebraic,
         .nominal_scale = 1.0,
         .minimum = 0.0,
         .maximum = 1.0e-4,
         .snapshot_required = true,
         .unit = "1"},
        {.id = "vapor_port_void_fraction",
         .kind = solver::EquationVariableKind::algebraic,
         .nominal_scale = 1.0,
         .minimum = 0.9999,
         .maximum = 1.0,
         .snapshot_required = true,
         .unit = "1"},
    };
    descriptor_.equation_count = deaerator_value_count(parameters_);
    descriptor_.ports = make_ports(parameters_);
    descriptor_.equation_ids = {
        "steam_mass_balance",
        "liquid_mass_balance",
        "steam_energy_balance",
        "liquid_energy_balance",
        "liquid_port_phase_state",
        "vapor_port_phase_state",
    };
    if (parameters_.liquid_outlet_elevation_m.has_value()) {
        descriptor_.variables.push_back({
            .id = "liquid_outlet_pressure_pa",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = parameters_.nominal_pressure_pa,
            .minimum = thermo::first_release_minimum_pressure_pa,
            .maximum = thermo::first_release_maximum_pressure_pa,
            .snapshot_required = true,
            .unit = "Pa",
        });
        descriptor_.equation_ids.push_back("liquid_outlet_hydrostatic_pressure");
    }
    descriptor_.control_measurements = {
        {.id = "liquid_level_fraction",
         .minimum = 0.0,
         .maximum = 1.0,
         .unit = "1"},
        {.id = "liquid_temperature_k",
         .minimum = 273.16,
         .maximum = 650.0,
         .unit = "K"},
    };
    if (parameters_.liquid_outlet_elevation_m.has_value()) {
        descriptor_.control_measurements.push_back({
            .id = "hydrostatic_pressure_pa",
            .minimum = 0.0,
            .maximum = thermo::first_release_maximum_pressure_pa,
            .unit = "Pa",
        });
    }
}

const solver::EquationBlockDescriptor&
DeaeratorEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

double DeaeratorEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    const auto value = evaluate_deaerator(
        parameters_, committed, committed, 0.02);
    if (measurement_index == 0U) return value.liquid_level_fraction;
    if (measurement_index == 1U) return value.liquid_temperature_k;
    if (measurement_index == 2U &&
        parameters_.liquid_outlet_elevation_m.has_value()) {
        return value.hydrostatic_pressure_pa;
    }
    throw std::out_of_range("deaerator measurement index is invalid");
}

void DeaeratorEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t count = deaerator_value_count(parameters_);
    if (location.device_value_begin + count >
        layout.device_value_count()) {
        throw std::out_of_range("deaerator location is outside the layout");
    }
    for (std::size_t row = 0U; row < count; ++row) {
        for (std::size_t column = 0U; column < count;
             ++column) {
            entries.push_back({
                .row = location.global_equation_begin + row,
                .column = location.global_variable_begin + column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
DeaeratorEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledDeaeratorBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_deaerator_equation_block(DeaeratorParameters parameters) {
    parameters.application = TwoPhaseVesselApplication::deaeration;
    return std::make_shared<DeaeratorEquationBlockDefinition>(
        std::move(parameters));
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_flash_tank_equation_block(DeaeratorParameters parameters) {
    parameters.application =
        TwoPhaseVesselApplication::drain_flash_separation;
    return std::make_shared<DeaeratorEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
