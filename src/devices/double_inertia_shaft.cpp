#include "pts/devices/double_inertia_shaft.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t driver_speed = 0U;
constexpr std::size_t load_speed = 1U;
constexpr std::size_t relative_angle = 2U;
constexpr std::size_t driver_brake_reaction = 3U;
constexpr std::size_t load_brake_reaction = 4U;
constexpr std::size_t brake_command_state = 5U;
constexpr std::size_t brake_locked_state = 6U;
constexpr std::size_t shaft_width = 7U;
constexpr double brake_pivot_regularization = 1.0e-12;

bool is_discrete_state(const double value) noexcept {
    return value == 0.0 || value == 1.0;
}

void validate_parameters(const DoubleInertiaShaftParameters& parameters) {
    if (parameters.resistive_generator) {
        const auto& g = *parameters.resistive_generator;
        if (!std::isfinite(g.emf_constant_v_s_rad) || g.emf_constant_v_s_rad <= 0 ||
            !std::isfinite(g.internal_resistance_ohm) || g.internal_resistance_ohm < 0 ||
            !std::isfinite(g.minimum_load_resistance_ohm) || g.minimum_load_resistance_ohm <= 0 ||
            !std::isfinite(g.maximum_load_resistance_ohm) || g.maximum_load_resistance_ohm < g.minimum_load_resistance_ohm ||
            !std::isfinite(g.load_resistance_ohm) || g.load_resistance_ohm < g.minimum_load_resistance_ohm ||
            g.load_resistance_ohm > g.maximum_load_resistance_ohm) {
            throw std::invalid_argument("resistive generator parameters are outside their domain");
        }
    }
    const auto valid_port_ids = [](const std::vector<std::string>& ids) {
        if (ids.empty()) {
            return false;
        }
        std::set<std::string> unique;
        for (const std::string& id : ids) {
            if (id.empty() || !unique.insert(id).second) {
                return false;
            }
        }
        return true;
    };
    if (!std::isfinite(parameters.driver_inertia_kg_m2) ||
        parameters.driver_inertia_kg_m2 <= 0.0 ||
        !std::isfinite(parameters.load_inertia_kg_m2) ||
        parameters.load_inertia_kg_m2 <= 0.0 ||
        !std::isfinite(parameters.torsional_stiffness_nm_rad) ||
        parameters.torsional_stiffness_nm_rad <= 0.0 ||
        !std::isfinite(parameters.torsional_damping_nm_s_rad) ||
        parameters.torsional_damping_nm_s_rad < 0.0 ||
        !std::isfinite(parameters.minimum_speed_rad_s) ||
        !std::isfinite(parameters.maximum_speed_rad_s) ||
        parameters.minimum_speed_rad_s >= parameters.maximum_speed_rad_s ||
        !std::isfinite(parameters.maximum_relative_angle_rad) ||
        parameters.maximum_relative_angle_rad <= 0.0 ||
        !std::isfinite(parameters.maximum_torque_nm) ||
        parameters.maximum_torque_nm <= 0.0 ||
        !std::isfinite(parameters.nominal_speed_rad_s) ||
        parameters.nominal_speed_rad_s <= 0.0 ||
        !std::isfinite(parameters.maximum_brake_torque_nm) ||
        parameters.maximum_brake_torque_nm < 0.0 ||
        !std::isfinite(parameters.brake_engagement_speed_rad_s) ||
        parameters.brake_engagement_speed_rad_s < 0.0 ||
        parameters.brake_engagement_speed_rad_s >
            std::max(
                std::abs(parameters.minimum_speed_rad_s),
                std::abs(parameters.maximum_speed_rad_s)) ||
        (parameters.maximum_brake_torque_nm == 0.0 &&
         parameters.brake_engagement_speed_rad_s != 0.0) ||
        !valid_port_ids(parameters.driver_shaft_port_ids) ||
        !valid_port_ids(parameters.load_shaft_port_ids)) {
        throw std::invalid_argument(
            "double-inertia shaft parameters are outside their domain");
    }
    std::set<std::string> all_ports(
        parameters.driver_shaft_port_ids.begin(),
        parameters.driver_shaft_port_ids.end());
    for (const std::string& id : parameters.load_shaft_port_ids) {
        if (!all_ports.insert(id).second) {
            throw std::invalid_argument(
                "double-inertia shaft physical port ids must be unique");
        }
    }
}

class CompiledDoubleInertiaShaftBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledDoubleInertiaShaftBlock(
        DoubleInertiaShaftParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location) {
        for (std::size_t row = 0U; row < shaft_width; ++row) {
            for (std::size_t column = 0U; column < shaft_width; ++column) {
                const std::optional<std::size_t> slot = pattern.find_slot(
                    location_.global_equation_begin + row,
                    location_.global_variable_begin + column);
                if (!slot.has_value()) {
                    throw std::logic_error(
                        "double-inertia shaft sparse entry was not declared");
                }
                jacobian_slots_[row][column] = *slot;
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
        require_shapes(initial, inputs);
        std::ranges::fill(inputs, 0.0);
        if (parameters_.resistive_generator) inputs[3] = parameters_.resistive_generator->load_resistance_ohm;
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return input < descriptor_.inputs.size() && std::isfinite(value) &&
            value >= descriptor_.inputs[input].minimum &&
            value <= descriptor_.inputs[input].maximum;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        require_shapes(previous, std::span<const double>{});
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin + shaft_width ||
            column_scales.size() < location_.global_variable_begin + shaft_width) {
            throw std::invalid_argument("double-inertia shaft scale context is invalid");
        }
        for (std::size_t index = 0U; index < shaft_width; ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
        const double angle = descriptor_.variables[relative_angle].nominal_scale;
        // The first two equations are torque balances.  Scaling them with
        // inertia * nominal speed / step or damping * nominal speed makes a
        // small real torque disturbance invisible at a practical nonlinear
        // tolerance: those expressions represent changing the shaft by an
        // entire nominal speed in one cycle, not the operating torque range.
        // Use the declared torque domain and elastic torque range instead.
        const double torque_scale = std::max({
            parameters_.maximum_torque_nm,
            parameters_.torsional_stiffness_nm_rad * angle,
            1.0,
        });
        row_scales[location_.global_equation_begin + driver_speed] =
            torque_scale;
        row_scales[location_.global_equation_begin + load_speed] =
            torque_scale;
        row_scales[location_.global_equation_begin + relative_angle] =
            std::max({angle / step_s, parameters_.nominal_speed_rad_s, 1.0});
        row_scales[location_.global_equation_begin + driver_brake_reaction] = 1.0;
        row_scales[location_.global_equation_begin + load_brake_reaction] = 1.0;
        row_scales[location_.global_equation_begin + brake_command_state] = 1.0;
        row_scales[location_.global_equation_begin + brake_locked_state] = 1.0;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        require_shapes(context.previous, context.inputs);
        if (context.candidate.device_values.size() <
            location_.device_value_begin + shaft_width) {
            throw std::invalid_argument(
                "double-inertia shaft candidate state has the wrong shape");
        }
        const std::size_t begin = location_.device_value_begin;
        const auto generator = parameters_.resistive_generator
            ? evaluate_resistive_generator(*parameters_.resistive_generator,
                context.candidate.device_values[begin + load_speed], context.inputs[3])
            : ResistiveGeneratorEvaluation{};
        const DoubleInertiaShaftEvaluation evaluation = evaluate_double_inertia_shaft(
            parameters_,
            context.previous.device_values[begin + driver_speed],
            context.previous.device_values[begin + load_speed],
            context.previous.device_values[begin + relative_angle],
            context.candidate.device_values[begin + driver_speed],
            context.candidate.device_values[begin + load_speed],
            context.candidate.device_values[begin + relative_angle],
            context.inputs[0], context.inputs[1], context.step_s,
            context.candidate.device_values[begin + driver_brake_reaction],
            context.candidate.device_values[begin + load_brake_reaction],
            context.candidate.device_values[begin + brake_command_state],
            context.previous.device_values[begin + brake_locked_state] == 1.0);
        system.add_residual(
            location_.global_equation_begin + driver_speed,
            evaluation.driver_residual_nm);
        system.add_residual(
            location_.global_equation_begin + load_speed,
            evaluation.load_residual_nm + generator.torque_nm);
        if (parameters_.resistive_generator) {
            const auto& g = *parameters_.resistive_generator;
            system.add_jacobian(jacobian_slots_[load_speed][load_speed],
                g.emf_constant_v_s_rad * g.emf_constant_v_s_rad / (g.internal_resistance_ohm + context.inputs[3]));
            generator_measurements_.latest = {generator.emf_v, generator.voltage_v, generator.current_a,
                generator.electrical_power_w, generator.copper_loss_w, generator.mechanical_power_w,
                generator.torque_nm, generator.load_resistance_ohm, generator.power_balance_w};
        }
        system.add_residual(
            location_.global_equation_begin + relative_angle,
            evaluation.angle_residual_rad_s);
        system.add_residual(
            location_.global_equation_begin + driver_brake_reaction,
            evaluation.driver_brake_constraint_residual);
        system.add_residual(
            location_.global_equation_begin + load_brake_reaction,
            evaluation.load_brake_constraint_residual);
        system.add_residual(
            location_.global_equation_begin + brake_command_state,
            context.candidate.device_values[begin + brake_command_state] -
                context.inputs[2]);
        system.add_residual(
            location_.global_equation_begin + brake_locked_state,
            context.candidate.device_values[begin + brake_locked_state] -
                context.previous.device_values[begin + brake_locked_state]);

        const double inverse_step = 1.0 / context.step_s;
        const double damping = parameters_.torsional_damping_nm_s_rad;
        const double stiffness = parameters_.torsional_stiffness_nm_rad;
        const double brake_torque_scale =
            std::max(parameters_.maximum_brake_torque_nm, 1.0);
        const double brake_speed_scale = parameters_.nominal_speed_rad_s;
        const std::array<std::array<double, shaft_width>, shaft_width> jacobian{{
            {{parameters_.driver_inertia_kg_m2 * inverse_step + damping,
              -damping, stiffness, -1.0, 0.0}},
            {{-damping,
              parameters_.load_inertia_kg_m2 * inverse_step + damping,
              -stiffness, 0.0, -1.0}},
            {{-1.0, 1.0, inverse_step, 0.0, 0.0}},
            evaluation.brake_locked
                ? std::array<double, shaft_width>{
                      1.0 / brake_speed_scale, 0.0, 0.0,
                      brake_pivot_regularization / brake_torque_scale,
                      0.0, 0.0, 0.0}
                : std::array<double, shaft_width>{
                      0.0, 0.0, 0.0, 1.0 / brake_torque_scale,
                      0.0, 0.0, 0.0},
            evaluation.brake_locked
                ? std::array<double, shaft_width>{
                      0.0, 1.0 / brake_speed_scale, 0.0, 0.0,
                      brake_pivot_regularization / brake_torque_scale,
                      0.0, 0.0}
                : std::array<double, shaft_width>{
                      0.0, 0.0, 0.0, 0.0, 1.0 / brake_torque_scale,
                      0.0, 0.0},
            {{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0}},
            {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0}},
        }};
        for (std::size_t row = 0U; row < shaft_width; ++row) {
            for (std::size_t column = 0U; column < shaft_width; ++column) {
                system.add_jacobian(
                    jacobian_slots_[row][column], jacobian[row][column]);
            }
        }
    }

    [[nodiscard]] bool apply_post_convergence_transition(
        core::ModelState& candidate) const noexcept override {
        if (!state_is_valid(candidate)) {
            return false;
        }
        const std::size_t begin = location_.device_value_begin;
        double& locked = candidate.device_values[begin + brake_locked_state];
        const double command =
            candidate.device_values[begin + brake_command_state];
        const double driver = candidate.device_values[begin + driver_speed];
        const double load = candidate.device_values[begin + load_speed];
        if (locked == 1.0) {
            if (command < 0.5) {
                locked = 0.0;
            } else {
                candidate.device_values[begin + driver_speed] = 0.0;
                candidate.device_values[begin + load_speed] = 0.0;
            }
        } else if (double_inertia_shaft_brake_is_locked(
                       parameters_, driver, load, command)) {
            // The next cycle solves the two brake reaction torques while the
            // retained numeric pivots remain in the reaction columns.
            locked = 1.0;
        }
        return true;
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <
            location_.device_value_begin + shaft_width) {
            return false;
        }
        const std::size_t begin = location_.device_value_begin;
        const double driver = candidate.device_values[begin + driver_speed];
        const double load = candidate.device_values[begin + load_speed];
        const double angle = candidate.device_values[begin + relative_angle];
        const double driver_brake =
            candidate.device_values[begin + driver_brake_reaction];
        const double load_brake =
            candidate.device_values[begin + load_brake_reaction];
        const double brake_command =
            candidate.device_values[begin + brake_command_state];
        const double brake_locked =
            candidate.device_values[begin + brake_locked_state];
        return std::isfinite(driver) && std::isfinite(load) &&
            std::isfinite(angle) && std::isfinite(driver_brake) &&
            std::isfinite(load_brake) && std::isfinite(brake_command) &&
            is_discrete_state(brake_locked) &&
            driver >= parameters_.minimum_speed_rad_s &&
            driver <= parameters_.maximum_speed_rad_s &&
            load >= parameters_.minimum_speed_rad_s &&
            load <= parameters_.maximum_speed_rad_s &&
            std::abs(angle) <= parameters_.maximum_relative_angle_rad &&
            std::abs(driver_brake) <= parameters_.maximum_brake_torque_nm &&
            std::abs(load_brake) <= parameters_.maximum_brake_torque_nm &&
            brake_command >= 0.0 && brake_command <= 1.0;
    }

    void commit_engineering_measurements() const noexcept override { generator_measurements_.commit(); }
    [[nodiscard]] std::span<const double> committed_engineering_measurements() const noexcept override {
        return parameters_.resistive_generator ? std::span<const double>(generator_measurements_.committed) : std::span<const double>{};
    }
private:
    mutable solver::CommittedEngineeringMeasurements<9> generator_measurements_;
    void require_shapes(
        const core::ModelState& state,
        const std::span<const double> inputs) const {
        if (state.device_values.size() <
                location_.device_value_begin + shaft_width ||
            (!inputs.empty() && inputs.size() != descriptor_.inputs.size())) {
            throw std::invalid_argument(
                "double-inertia shaft state or input shape is invalid");
        }
    }

    DoubleInertiaShaftParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::array<std::size_t, shaft_width>, shaft_width>
        jacobian_slots_{};
};

}  // namespace

ResistiveGeneratorEvaluation evaluate_resistive_generator(
    const ResistiveGeneratorParameters& g, const double speed, const double resistance) {
    if (!std::isfinite(speed) || !std::isfinite(resistance) ||
        resistance < g.minimum_load_resistance_ohm || resistance > g.maximum_load_resistance_ohm ||
        resistance <= 0 || g.internal_resistance_ohm < 0 || g.emf_constant_v_s_rad <= 0 ||
        !std::isfinite(g.internal_resistance_ohm) || !std::isfinite(g.emf_constant_v_s_rad))
        throw std::invalid_argument("invalid resistive generator operating point");
    const double emf=g.emf_constant_v_s_rad*speed, current=emf/(g.internal_resistance_ohm+resistance);
    const double torque=g.emf_constant_v_s_rad*current;
    const double load_power=current*current*resistance, copper=current*current*g.internal_resistance_ohm;
    return {emf,current*resistance,current,load_power,copper,torque*speed,torque,resistance,torque*speed-load_power-copper};
}

DoubleInertiaShaftEvaluation evaluate_double_inertia_shaft(
    const DoubleInertiaShaftParameters& parameters,
    const double previous_driver_speed_rad_s,
    const double previous_load_speed_rad_s,
    const double previous_relative_angle_rad,
    const double candidate_driver_speed_rad_s,
    const double candidate_load_speed_rad_s,
    const double candidate_relative_angle_rad,
    const double driving_torque_nm,
    const double load_torque_nm,
    const double step_s,
    const double driver_brake_reaction_torque_nm,
    const double load_brake_reaction_torque_nm,
    const double brake_command,
    const bool brake_locked) {
    validate_parameters(parameters);
    const std::array<double, 12> values{
        previous_driver_speed_rad_s, previous_load_speed_rad_s,
        previous_relative_angle_rad, candidate_driver_speed_rad_s,
        candidate_load_speed_rad_s, candidate_relative_angle_rad,
        driving_torque_nm, load_torque_nm, step_s,
        driver_brake_reaction_torque_nm,
        load_brake_reaction_torque_nm, brake_command};
    if (!std::ranges::all_of(values, [](const double value) {
            return std::isfinite(value);
        }) || step_s <= 0.0 ||
        std::abs(driving_torque_nm) > parameters.maximum_torque_nm ||
        std::abs(load_torque_nm) > parameters.maximum_torque_nm ||
        std::abs(driver_brake_reaction_torque_nm) >
            parameters.maximum_brake_torque_nm ||
        std::abs(load_brake_reaction_torque_nm) >
            parameters.maximum_brake_torque_nm ||
        brake_command < 0.0 || brake_command > 1.0) {
        throw std::invalid_argument(
            "double-inertia shaft state, torque, or step is outside its domain");
    }
    const double speed_difference =
        candidate_driver_speed_rad_s - candidate_load_speed_rad_s;
    const double transmitted_torque =
        parameters.torsional_stiffness_nm_rad * candidate_relative_angle_rad +
        parameters.torsional_damping_nm_s_rad * speed_difference;
    const double brake_torque_scale =
        std::max(parameters.maximum_brake_torque_nm, 1.0);
    return {
        .transmitted_torque_nm = transmitted_torque,
        .driver_residual_nm =
            parameters.driver_inertia_kg_m2 *
                (candidate_driver_speed_rad_s - previous_driver_speed_rad_s) /
                step_s -
            (driving_torque_nm - transmitted_torque +
             driver_brake_reaction_torque_nm),
        .load_residual_nm =
            parameters.load_inertia_kg_m2 *
                (candidate_load_speed_rad_s - previous_load_speed_rad_s) /
                step_s -
            (transmitted_torque - load_torque_nm +
             load_brake_reaction_torque_nm),
        .angle_residual_rad_s =
            (candidate_relative_angle_rad - previous_relative_angle_rad) / step_s -
            speed_difference,
        .driver_brake_constraint_residual = brake_locked
            ? candidate_driver_speed_rad_s / parameters.nominal_speed_rad_s +
                brake_pivot_regularization *
                    driver_brake_reaction_torque_nm / brake_torque_scale
            : driver_brake_reaction_torque_nm / brake_torque_scale,
        .load_brake_constraint_residual = brake_locked
            ? candidate_load_speed_rad_s / parameters.nominal_speed_rad_s +
                brake_pivot_regularization *
                    load_brake_reaction_torque_nm / brake_torque_scale
            : load_brake_reaction_torque_nm / brake_torque_scale,
        .brake_command_residual = 0.0,
        .brake_locked_state_residual = 0.0,
        .brake_locked = brake_locked,
    };
}

bool double_inertia_shaft_brake_is_locked(
    const DoubleInertiaShaftParameters& parameters,
    const double previous_driver_speed_rad_s,
    const double previous_load_speed_rad_s,
    const double brake_command) noexcept {
    return parameters.maximum_brake_torque_nm > 0.0 &&
        std::isfinite(previous_driver_speed_rad_s) &&
        std::isfinite(previous_load_speed_rad_s) &&
        std::isfinite(brake_command) && brake_command >= 0.5 &&
        std::abs(previous_driver_speed_rad_s) <=
            parameters.brake_engagement_speed_rad_s &&
        std::abs(previous_load_speed_rad_s) <=
            parameters.brake_engagement_speed_rad_s;
}

DoubleInertiaShaftEquationBlockDefinition::
    DoubleInertiaShaftEquationBlockDefinition(DoubleInertiaShaftParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "double_inertia_torsional_shaft_v1",
          .variables = {
              {.id = "driver_speed_rad_s",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = parameters_.nominal_speed_rad_s,
               .minimum = parameters_.minimum_speed_rad_s,
               .maximum = parameters_.maximum_speed_rad_s,
               .snapshot_required = true,
               .unit = "rad/s"},
              {.id = "load_speed_rad_s",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = parameters_.nominal_speed_rad_s,
               .minimum = parameters_.minimum_speed_rad_s,
               .maximum = parameters_.maximum_speed_rad_s,
               .snapshot_required = true,
               .unit = "rad/s"},
              {.id = "relative_angle_rad",
               .kind = solver::EquationVariableKind::differential,
               .nominal_scale = std::min(parameters_.maximum_relative_angle_rad, 1.0),
               .minimum = -parameters_.maximum_relative_angle_rad,
               .maximum = parameters_.maximum_relative_angle_rad,
               .snapshot_required = true,
               .unit = "rad"},
              {.id = "driver_brake_reaction_torque_nm",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = std::max(parameters_.maximum_brake_torque_nm, 1.0),
               .minimum = -parameters_.maximum_brake_torque_nm,
               .maximum = parameters_.maximum_brake_torque_nm,
               .snapshot_required = true,
               .unit = "N*m"},
              {.id = "load_brake_reaction_torque_nm",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = std::max(parameters_.maximum_brake_torque_nm, 1.0),
               .minimum = -parameters_.maximum_brake_torque_nm,
               .maximum = parameters_.maximum_brake_torque_nm,
               .snapshot_required = true,
               .unit = "N*m"},
              {.id = "brake_command_state",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = 1.0,
               .minimum = 0.0,
               .maximum = 1.0,
               .snapshot_required = true,
               .unit = "1"},
              {.id = "brake_locked_state",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = 1.0,
               .minimum = 0.0,
               .maximum = 1.0,
               .snapshot_required = true,
               .unit = "1"},
          },
          .equation_count = shaft_width,
          .inputs = {
              {.id = "driving_torque_nm",
               .nominal_scale = parameters_.maximum_torque_nm,
               .minimum = -parameters_.maximum_torque_nm,
               .maximum = parameters_.maximum_torque_nm,
               .unit = "N*m"},
              {.id = "load_torque_nm",
               .nominal_scale = parameters_.maximum_torque_nm,
               .minimum = -parameters_.maximum_torque_nm,
               .maximum = parameters_.maximum_torque_nm,
               .unit = "N*m"},
              {.id = "brake_command",
               .nominal_scale = 1.0,
               .minimum = 0.0,
               .maximum = parameters_.maximum_brake_torque_nm > 0.0 ? 1.0 : 0.0,
               .unit = "1"},
          },
      } {
    validate_parameters(parameters_);
    if (parameters_.resistive_generator) {
        const auto& g=*parameters_.resistive_generator;
        descriptor_.inputs.push_back({.id="load_resistance_ohm",.nominal_scale=g.load_resistance_ohm,
            .minimum=g.minimum_load_resistance_ohm,.maximum=g.maximum_load_resistance_ohm,.default_value=g.load_resistance_ohm,.unit="Ohm"});
        descriptor_.engineering_measurements = {{"generator_emf_v","V"},{"generator_voltage_v","V"},
            {"generator_current_a","A"},{"generator_electrical_power_w","W"},{"generator_copper_loss_w","W"},
            {"generator_mechanical_power_w","W"},{"generator_torque_nm","N*m"},{"load_resistance_ohm","Ohm"},
            {"generator_power_balance_w","W"}};
    }
    descriptor_.ports.reserve(
        parameters_.driver_shaft_port_ids.size() +
        parameters_.load_shaft_port_ids.size());
    for (const std::string& id : parameters_.driver_shaft_port_ids) {
        descriptor_.ports.push_back({
            .id = id,
            .kind = solver::PhysicalPortKind::shaft,
            .across_variable_indices = {driver_speed},
            .through_equation_indices = {driver_speed},
        });
    }
    for (const std::string& id : parameters_.load_shaft_port_ids) {
        descriptor_.ports.push_back({
            .id = id,
            .kind = solver::PhysicalPortKind::shaft,
            .across_variable_indices = {load_speed},
            .through_equation_indices = {load_speed},
        });
    }
}

const solver::EquationBlockDescriptor&
DoubleInertiaShaftEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void DoubleInertiaShaftEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (location.global_variable_begin + shaft_width > layout.size() ||
        location.global_equation_begin + shaft_width > layout.size()) {
        throw std::out_of_range(
            "double-inertia shaft binding is outside the solver layout");
    }
    for (std::size_t row = 0U; row < shaft_width; ++row) {
        for (std::size_t column = 0U; column < shaft_width; ++column) {
            entries.push_back({
                .row = location.global_equation_begin + row,
                .column = location.global_variable_begin + column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
DoubleInertiaShaftEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledDoubleInertiaShaftBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_double_inertia_shaft_equation_block(DoubleInertiaShaftParameters parameters) {
    return std::make_shared<DoubleInertiaShaftEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
