#include "pts/model/boundary_program.hpp"

#include "pts/model/engineering_input.hpp"
#include "pts/physics/flow_domain.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace pts::model {
namespace {

using Json = nlohmann::json;

[[noreturn]] void fail(const std::string& message) {
    throw ModelCompileError("boundary program: " + message);
}

void require_object(const Json& value, const std::string_view context) {
    if (!value.is_object()) {
        fail(std::string(context) + " must be an object");
    }
}

void require_array(const Json& value, const std::string_view context) {
    if (!value.is_array()) {
        fail(std::string(context) + " must be an array");
    }
}

void require_only_fields(
    const Json& object,
    const std::initializer_list<std::string_view> allowed,
    const std::string_view context) {
    require_object(object, context);
    for (const auto& [name, value] : object.items()) {
        static_cast<void>(value);
        if (std::ranges::find(allowed, name) == allowed.end()) {
            fail("unexpected property '" + name + "' in " + std::string(context));
        }
    }
}

const Json& require_field(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    require_object(object, context);
    if (!object.contains(name)) {
        fail("missing property '" + std::string(name) + "' in " +
             std::string(context));
    }
    return object.at(name);
}

double require_number(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_number()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be numeric");
    }
    const double result = value.get<double>();
    if (!std::isfinite(result)) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be finite");
    }
    return result;
}

std::string require_string(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_string() || value.get_ref<const std::string&>().empty()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be a non-empty string");
    }
    return value.get<std::string>();
}

bool close(const double left, const double right) {
    return std::abs(left - right) <=
        1.0e-12 * std::max({1.0, std::abs(left), std::abs(right)});
}

bool same_physical_node_state(
    const core::NodeState& left,
    const core::NodeState& right) {
    const auto initial_close = [](const double lhs, const double rhs) {
        return std::abs(lhs - rhs) <=
            1.0e-9 * std::max({1.0, std::abs(lhs), std::abs(rhs)});
    };
    if (!initial_close(left.pressure_pa, right.pressure_pa) ||
        !initial_close(left.void_fraction, right.void_fraction)) {
        return false;
    }
    // A pure-phase state has no thermodynamic dependence on the inactive
    // phase enthalpy. Engineering p-T input therefore need not reproduce the
    // legacy placeholder enthalpy stored for the absent phase.
    constexpr double phase_presence_tolerance = 1.0e-10;
    if (left.void_fraction <= phase_presence_tolerance &&
        right.void_fraction <= phase_presence_tolerance) {
        return initial_close(
            left.liquid_enthalpy_j_kg,
            right.liquid_enthalpy_j_kg);
    }
    if (left.void_fraction >= 1.0 - phase_presence_tolerance &&
        right.void_fraction >= 1.0 - phase_presence_tolerance) {
        return initial_close(
            left.vapor_enthalpy_j_kg,
            right.vapor_enthalpy_j_kg);
    }
    return initial_close(left.vapor_enthalpy_j_kg, right.vapor_enthalpy_j_kg) &&
        initial_close(left.liquid_enthalpy_j_kg, right.liquid_enthalpy_j_kg);
}

core::NodeState interpolate(
    const core::NodeState& left,
    const core::NodeState& right,
    const double fraction) {
    const auto blend = [fraction](const double a, const double b) {
        return a + fraction * (b - a);
    };
    return core::NodeState{
        .pressure_pa = blend(left.pressure_pa, right.pressure_pa),
        .void_fraction = blend(left.void_fraction, right.void_fraction),
        .vapor_enthalpy_j_kg = blend(
            left.vapor_enthalpy_j_kg, right.vapor_enthalpy_j_kg),
        .liquid_enthalpy_j_kg = blend(
            left.liquid_enthalpy_j_kg, right.liquid_enthalpy_j_kg),
    };
}

}  // namespace

BoundarySetpoint CompiledBoundaryProgram::setpoint(
    const CompiledNetwork& network,
    const std::size_t track_index,
    const double time_s) const {
    if (track_index >= tracks_.size()) {
        throw std::out_of_range("boundary program track index is outside program");
    }
    if (!std::isfinite(time_s) || time_s < -1.0e-12 ||
        time_s > duration_s_ + 1.0e-12) {
        throw std::out_of_range("boundary program time is outside its duration");
    }
    const BoundaryProgramTrack& track = tracks_[track_index];
    const BoundaryPort& port = network.boundary_ports.at(track.boundary_index);
    const double bounded_time = std::clamp(time_s, 0.0, duration_s_);
    const auto upper = std::upper_bound(
        track.knots.begin(),
        track.knots.end(),
        bounded_time,
        [](const double time, const BoundaryProgramKnot& knot) {
            return time < knot.time_s;
        });
    if (upper == track.knots.begin()) {
        const BoundaryProgramKnot& knot = track.knots.front();
        return BoundarySetpoint{
            .boundary_index = track.boundary_index,
            .node_index = port.node_index,
            .flow_index = port.flow_index,
            .node_state = knot.node_state,
            .mass_flow_kg_s = knot.mass_flow_kg_s,
        };
    }
    if (upper == track.knots.end()) {
        const BoundaryProgramKnot& knot = track.knots.back();
        return BoundarySetpoint{
            .boundary_index = track.boundary_index,
            .node_index = port.node_index,
            .flow_index = port.flow_index,
            .node_state = knot.node_state,
            .mass_flow_kg_s = knot.mass_flow_kg_s,
        };
    }
    const BoundaryProgramKnot& right = *upper;
    const BoundaryProgramKnot& left = *(upper - 1);
    const double fraction =
        (bounded_time - left.time_s) / (right.time_s - left.time_s);
    return BoundarySetpoint{
        .boundary_index = track.boundary_index,
        .node_index = port.node_index,
        .flow_index = port.flow_index,
        .node_state = interpolate(left.node_state, right.node_state, fraction),
        .mass_flow_kg_s = left.mass_flow_kg_s +
            fraction * (right.mass_flow_kg_s - left.mass_flow_kg_s),
    };
}

void CompiledBoundaryProgram::apply(
    const CompiledNetwork& network,
    const double time_s,
    solver::FiveEquationNetworkStepper& stepper) const {
    stepper.clear_boundary_conditions();
    for (std::size_t track = 0; track < tracks_.size(); ++track) {
        const BoundarySetpoint target = setpoint(network, track, time_s);
        stepper.set_node_state_boundary(target.node_index, target.node_state);
        if (target.flow_index.has_value()) {
            stepper.set_flow_mass_boundary(*target.flow_index, target.mass_flow_kg_s);
        }
    }
}

CompiledBoundaryProgram compile_boundary_program(
    const CompiledNetwork& network,
    const Json& scenario_document) {
    require_only_fields(
        scenario_document,
        {"schema_version", "duration_s", "sample_period_s", "boundary_programs"},
        "scenario");
    const Json& schema_version =
        require_field(scenario_document, "schema_version", "scenario");
    if ((!schema_version.is_number_integer() &&
         !schema_version.is_number_unsigned()) ||
        schema_version.get<std::int64_t>() != 1) {
        fail("scenario schema_version must be integer 1");
    }
    CompiledBoundaryProgram result;
    result.duration_s_ = require_number(scenario_document, "duration_s", "scenario");
    result.sample_period_s_ =
        require_number(scenario_document, "sample_period_s", "scenario");
    if (result.duration_s_ <= 0.0 || result.sample_period_s_ != 0.02) {
        fail("duration must be positive and sample_period_s must equal 0.02");
    }
    const double cycles = result.duration_s_ / result.sample_period_s_;
    if (!close(cycles, std::round(cycles))) {
        fail("duration_s must be an integer multiple of sample_period_s");
    }

    const Json& programs =
        require_field(scenario_document, "boundary_programs", "scenario");
    require_array(programs, "scenario.boundary_programs");
    if (programs.size() != network.boundary_ports.size()) {
        fail("scenario must define exactly one program for every boundary port");
    }
    std::unordered_map<std::string, std::size_t> boundary_indices;
    for (std::size_t index = 0; index < network.boundary_ports.size(); ++index) {
        boundary_indices.emplace(network.boundary_ports[index].id, index);
    }
    std::vector<bool> seen(network.boundary_ports.size(), false);
    result.tracks_.reserve(programs.size());
    for (std::size_t program_index = 0; program_index < programs.size(); ++program_index) {
        const Json& program = programs[program_index];
        const std::string context =
            "scenario.boundary_programs[" + std::to_string(program_index) + "]";
        require_only_fields(
            program, {"boundary_id", "interpolation", "points"}, context);
        const std::string id = require_string(program, "boundary_id", context);
        if (!boundary_indices.contains(id)) {
            fail(context + " references an unknown boundary port: " + id);
        }
        const std::size_t boundary_index = boundary_indices.at(id);
        if (seen[boundary_index]) {
            fail(context + " duplicates boundary port: " + id);
        }
        seen[boundary_index] = true;
        if (require_string(program, "interpolation", context) != "linear") {
            fail(context + " only supports linear interpolation");
        }
        const Json& points = require_field(program, "points", context);
        require_array(points, context + ".points");
        if (points.size() < 2U) {
            fail(context + " requires at least two program points");
        }
        const BoundaryPort& port = network.boundary_ports[boundary_index];
        BoundaryProgramTrack track{.boundary_index = boundary_index};
        track.knots.reserve(points.size());
        double previous_time = -std::numeric_limits<double>::infinity();
        for (std::size_t point_index = 0; point_index < points.size(); ++point_index) {
            const Json& point = points[point_index];
            const std::string point_context =
                context + ".points[" + std::to_string(point_index) + "]";
            if (port.kind == BoundaryPortKind::prescribed_flow_state) {
                require_only_fields(
                    point,
                    {"time_s", "state_basis", "pressure_pa", "void_fraction",
                      "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg",
                      "temperature_k", "vapor_temperature_k",
                      "liquid_temperature_k", "equilibrium_vapor_mass_fraction",
                     "mass_flow_kg_s", "mixture_velocity_m_s"},
                    point_context);
            } else {
                require_only_fields(
                    point,
                    {"time_s", "state_basis", "pressure_pa", "void_fraction",
                      "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg",
                      "temperature_k", "vapor_temperature_k",
                      "liquid_temperature_k", "equilibrium_vapor_mass_fraction"},
                    point_context);
            }
            BoundaryProgramKnot knot;
            knot.time_s = require_number(point, "time_s", point_context);
            try {
                knot.node_state = resolve_node_state_input(
                    point, point_context,
                    property_backend_for_node(network, port.node_index),
                    phase_property_backend_for_node(
                        network, port.node_index));
                if (port.flow_index.has_value()) {
                    knot.mass_flow_kg_s = resolve_mass_flow_input(
                        point,
                        network.network.flows[*port.flow_index].geometry.area_m2,
                        knot.node_state,
                        point_context,
                        phase_property_backend_for_node(
                            network, port.node_index));
                }
            } catch (const std::exception& error) {
                fail(error.what());
            }
            if (knot.time_s <= previous_time || knot.time_s < 0.0 ||
                knot.time_s > result.duration_s_ ||
                !close(
                    knot.time_s / result.sample_period_s_,
                    std::round(knot.time_s / result.sample_period_s_))) {
                fail(point_context +
                     " time must be strictly increasing and aligned to 20 ms");
            }
            if (port.flow_index.has_value()) {
                const double area = network.network.flows[*port.flow_index].geometry.area_m2;
                if (std::abs(knot.mass_flow_kg_s / area) >
                    physics::maximum_allowed_mass_flux_kg_m2_s) {
                    fail(point_context + " prescribed mass flux exceeds 1e6 kg/m2/s");
                }
            }
            previous_time = knot.time_s;
            track.knots.push_back(knot);
        }
        if (track.knots.front().time_s != 0.0 ||
            track.knots.back().time_s != result.duration_s_) {
            fail(context + " points must span exactly [0,duration_s]");
        }
        const BoundaryProgramKnot& initial = track.knots.front();
        const core::NodeState& model_initial =
            network.initial_state.nodes[port.node_index];
        if (!same_physical_node_state(initial.node_state, model_initial) ||
            (port.flow_index.has_value() &&
             !close(
                 initial.mass_flow_kg_s,
                 network.initial_state.flows[*port.flow_index].mass_flow_kg_s))) {
            fail(context + " initial point must match the compiled initial condition");
        }
        result.tracks_.push_back(std::move(track));
    }
    std::ranges::sort(result.tracks_, {}, &BoundaryProgramTrack::boundary_index);
    return result;
}

}  // namespace pts::model
