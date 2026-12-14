#include "pts/devices/multi_medium_recuperator.hpp"

// Keep the compiled equation-block adapter aligned with the shared
// off-design heat-transfer evaluation contract declared in the header.

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t hot_inlet_pressure = 0U;
constexpr std::size_t hot_inlet_enthalpy = 1U;
constexpr std::size_t hot_outlet_pressure = 2U;
constexpr std::size_t cold_inlet_pressure = 3U;
constexpr std::size_t cold_inlet_enthalpy = 4U;
constexpr std::size_t cold_outlet_pressure = 5U;

constexpr std::size_t hot_flow_coordinate() { return 6U; }
constexpr std::size_t cold_flow_coordinate() { return 7U; }
constexpr std::size_t hot_enthalpy_coordinate(const std::size_t segment) {
    return 8U + segment;
}
constexpr std::size_t cold_enthalpy_coordinate(
    const std::size_t segments,
    const std::size_t segment) {
    return 8U + segments + segment;
}

std::size_t hot_flow_value(
    const MultiMediumRecuperatorEquationBlockParameters& p) {
    return p.first_device_value;
}

std::size_t cold_flow_value(
    const MultiMediumRecuperatorEquationBlockParameters& p) {
    return p.first_device_value + 1U;
}

std::size_t hot_enthalpy_value(
    const MultiMediumRecuperatorEquationBlockParameters& p,
    const std::size_t segment) {
    return p.first_device_value + 2U + segment;
}

std::size_t cold_enthalpy_value(
    const MultiMediumRecuperatorEquationBlockParameters& p,
    const std::size_t segment) {
    return p.first_device_value + 2U + p.model.segment_count + segment;
}

std::size_t wall_temperature_value(
    const MultiMediumRecuperatorEquationBlockParameters& p,
    const std::size_t segment) {
    return p.first_device_value + 2U + 2U * p.model.segment_count + segment;
}

bool same_endpoint(
    const SinglePhaseCompressibleFluidEndpoint& left,
    const SinglePhaseCompressibleFluidEndpoint& right) {
    return left.component_id == right.component_id &&
        left.port_id == right.port_id;
}

void validate_endpoint(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const std::string& fluid_system_id,
    const std::shared_ptr<const thermo::PropertyBackend>& property_backend) {
    if (endpoint.component_id.empty() || endpoint.port_id.empty() ||
        endpoint.fluid_system_id != fluid_system_id ||
        endpoint.fluid_medium == solver::FluidMedium::unspecified ||
        endpoint.fluid_phase_capability == solver::FluidPhaseCapability::none ||
        endpoint.property_backend == nullptr || property_backend == nullptr ||
        endpoint.device_value_indices[0] == endpoint.device_value_indices[1] ||
        endpoint.device_equation_indices[0] ==
            endpoint.device_equation_indices[1] ||
        !endpoint.property_backend->is_compatible_with(*property_backend) ||
        !property_backend->is_compatible_with(*endpoint.property_backend)) {
        throw std::invalid_argument(
            "multi-medium recuperator endpoint mapping is invalid");
    }
}

void validate_parameters(
    const MultiMediumRecuperatorEquationBlockParameters& p) {
    validate_endpoint(
        p.hot_inlet,
        p.model.hot_fluid_system_id,
        p.model.hot_property_backend);
    validate_endpoint(
        p.hot_outlet,
        p.model.hot_fluid_system_id,
        p.model.hot_property_backend);
    validate_endpoint(
        p.cold_inlet,
        p.model.cold_fluid_system_id,
        p.model.cold_property_backend);
    validate_endpoint(
        p.cold_outlet,
        p.model.cold_fluid_system_id,
        p.model.cold_property_backend);
    if (!solver::fluid_ports_are_compatible(
            p.hot_inlet.fluid_medium,
            p.hot_inlet.fluid_phase_capability,
            p.hot_outlet.fluid_medium,
            p.hot_outlet.fluid_phase_capability) ||
        !solver::fluid_ports_are_compatible(
            p.cold_inlet.fluid_medium,
            p.cold_inlet.fluid_phase_capability,
            p.cold_outlet.fluid_medium,
            p.cold_outlet.fluid_phase_capability)) {
        throw std::invalid_argument(
            "multi-medium recuperator endpoints on one side are incompatible");
    }
    const std::array<const SinglePhaseCompressibleFluidEndpoint*, 4U> endpoints{
        &p.hot_inlet, &p.hot_outlet, &p.cold_inlet, &p.cold_outlet};
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U;
             right < endpoints.size();
             ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "multi-medium recuperator endpoints must be distinct");
            }
        }
    }
    MultiMediumRecuperatorState state;
    state.hot_mass_flow_kg_s = p.model.hot_design_mass_flow_kg_s;
    state.cold_mass_flow_kg_s = p.model.cold_design_mass_flow_kg_s;
    const auto hot_envelope =
        p.model.hot_property_backend->capabilities().validity_envelope;
    const auto cold_envelope =
        p.model.cold_property_backend->capabilities().validity_envelope;
    const double hot_nominal_enthalpy = 0.5 *
        (hot_envelope.minimum_specific_enthalpy_j_kg +
         hot_envelope.maximum_specific_enthalpy_j_kg);
    const double cold_nominal_enthalpy = 0.5 *
        (cold_envelope.minimum_specific_enthalpy_j_kg +
         cold_envelope.maximum_specific_enthalpy_j_kg);
    for (std::size_t segment = 0U;
         segment < p.model.segment_count &&
             segment < maximum_recuperator_segments;
         ++segment) {
        state.hot_segment_outlet_enthalpy_j_kg[segment] =
            hot_nominal_enthalpy;
        state.cold_segment_outlet_enthalpy_j_kg[segment] =
            cold_nominal_enthalpy;
        state.wall_temperature_k[segment] =
            p.model.nominal_wall_temperature_k;
    }
    const RecuperatorStreamBoundaryState hot_boundary{
        .inlet_pressure_pa = hot_envelope.minimum_pressure_pa,
        .inlet_specific_enthalpy_j_kg = hot_nominal_enthalpy,
        .outlet_pressure_pa = hot_envelope.minimum_pressure_pa,
    };
    const RecuperatorStreamBoundaryState cold_boundary{
        .inlet_pressure_pa = cold_envelope.minimum_pressure_pa,
        .inlet_specific_enthalpy_j_kg = cold_nominal_enthalpy,
        .outlet_pressure_pa = cold_envelope.minimum_pressure_pa,
    };
    static_cast<void>(evaluate_multi_medium_recuperator(
        p.model, hot_boundary, cold_boundary, state, state, 0.02));
}

std::array<std::size_t, 2U> endpoint_columns(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_dof(endpoint.device_value_indices[0]),
        layout.device_dof(endpoint.device_value_indices[1]),
    };
}

std::array<std::size_t, 2U> endpoint_rows(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_row(endpoint.device_equation_indices[0]),
        layout.device_row(endpoint.device_equation_indices[1]),
    };
}

RecuperatorStreamBoundaryState boundary_state(
    const SinglePhaseCompressibleFluidEndpoint& inlet,
    const SinglePhaseCompressibleFluidEndpoint& outlet,
    const core::ModelState& state) {
    const auto inlet_state =
        single_phase_compressible_endpoint_state(inlet, state);
    const auto outlet_state =
        single_phase_compressible_endpoint_state(outlet, state);
    return {
        .inlet_pressure_pa = inlet_state.pressure_pa,
        .inlet_specific_enthalpy_j_kg = inlet_state.specific_enthalpy_j_kg,
        .outlet_pressure_pa = outlet_state.pressure_pa,
    };
}

MultiMediumRecuperatorState recuperator_state(
    const MultiMediumRecuperatorEquationBlockParameters& p,
    const core::ModelState& state) {
    MultiMediumRecuperatorState result;
    result.hot_mass_flow_kg_s = state.device_values[hot_flow_value(p)];
    result.cold_mass_flow_kg_s = state.device_values[cold_flow_value(p)];
    for (std::size_t segment = 0U;
         segment < p.model.segment_count;
         ++segment) {
        result.hot_segment_outlet_enthalpy_j_kg[segment] =
            state.device_values[hot_enthalpy_value(p, segment)];
        result.cold_segment_outlet_enthalpy_j_kg[segment] =
            state.device_values[cold_enthalpy_value(p, segment)];
        result.wall_temperature_k[segment] =
            state.device_values[wall_temperature_value(p, segment)];
    }
    return result;
}

MultiMediumRecuperatorEvaluation evaluate_block(
    const MultiMediumRecuperatorEquationBlockParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    return evaluate_multi_medium_recuperator(
        p.model,
        boundary_state(p.hot_inlet, p.hot_outlet, candidate),
        boundary_state(p.cold_inlet, p.cold_outlet, candidate),
        recuperator_state(p, previous),
        recuperator_state(p, candidate),
        step_s);
}

bool same_boundary_state(
    const RecuperatorStreamBoundaryState& left,
    const RecuperatorStreamBoundaryState& right) noexcept {
    return left.inlet_pressure_pa == right.inlet_pressure_pa &&
        left.inlet_specific_enthalpy_j_kg ==
            right.inlet_specific_enthalpy_j_kg &&
        left.outlet_pressure_pa == right.outlet_pressure_pa;
}

bool same_transport_state(
    const MultiMediumRecuperatorState& left,
    const MultiMediumRecuperatorState& right,
    const std::size_t segment_count) noexcept {
    for (std::size_t segment = 0U; segment < segment_count; ++segment) {
        if (left.hot_segment_outlet_enthalpy_j_kg[segment] !=
                right.hot_segment_outlet_enthalpy_j_kg[segment] ||
            left.cold_segment_outlet_enthalpy_j_kg[segment] !=
                right.cold_segment_outlet_enthalpy_j_kg[segment]) {
            return false;
        }
    }
    return true;
}

class CompiledMultiMediumRecuperatorBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledMultiMediumRecuperatorBlock(
        MultiMediumRecuperatorEquationBlockParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          hot_inlet_rows_(endpoint_rows(parameters_.hot_inlet, pattern.layout())),
          hot_outlet_rows_(endpoint_rows(parameters_.hot_outlet, pattern.layout())),
          cold_inlet_rows_(endpoint_rows(parameters_.cold_inlet, pattern.layout())),
          cold_outlet_rows_(endpoint_rows(parameters_.cold_outlet, pattern.layout())) {
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "multi-medium recuperator coordinates are misaligned");
        }
        coordinate_count_ = recuperator_external_coordinate_count +
            descriptor_.variables.size();
        equation_count_ = descriptor_.equation_count;
        const auto hot_inlet_columns = endpoint_columns(
            parameters_.hot_inlet, pattern.layout());
        const auto hot_outlet_columns = endpoint_columns(
            parameters_.hot_outlet, pattern.layout());
        const auto cold_inlet_columns = endpoint_columns(
            parameters_.cold_inlet, pattern.layout());
        const auto cold_outlet_columns = endpoint_columns(
            parameters_.cold_outlet, pattern.layout());
        columns_[hot_inlet_pressure] = hot_inlet_columns[0];
        columns_[hot_inlet_enthalpy] = hot_inlet_columns[1];
        columns_[hot_outlet_pressure] = hot_outlet_columns[0];
        columns_[cold_inlet_pressure] = cold_inlet_columns[0];
        columns_[cold_inlet_enthalpy] = cold_inlet_columns[1];
        columns_[cold_outlet_pressure] = cold_outlet_columns[0];
        for (std::size_t index = recuperator_external_coordinate_count;
             index < coordinate_count_;
             ++index) {
            columns_[index] = location_.global_variable_begin +
                index - recuperator_external_coordinate_count;
        }
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            for (std::size_t column = 0U;
                 column < coordinate_count_;
                 ++column) {
                local_slots_[row * maximum_recuperator_coordinates + column] =
                    required_slot(
                        pattern,
                        location_.global_equation_begin + row,
                        columns_[column]);
            }
        }
        hot_inlet_mass_slot_ = required_slot(
            pattern, hot_inlet_rows_[0], columns_[hot_flow_coordinate()]);
        hot_outlet_mass_slot_ = required_slot(
            pattern, hot_outlet_rows_[0], columns_[hot_flow_coordinate()]);
        cold_inlet_mass_slot_ = required_slot(
            pattern, cold_inlet_rows_[0], columns_[cold_flow_coordinate()]);
        cold_outlet_mass_slot_ = required_slot(
            pattern, cold_outlet_rows_[0], columns_[cold_flow_coordinate()]);
        hot_inlet_energy_slots_ = {
            required_slot(
                pattern,
                hot_inlet_rows_[1],
                columns_[hot_inlet_enthalpy]),
            required_slot(
                pattern,
                hot_inlet_rows_[1],
                columns_[hot_flow_coordinate()]),
        };
        hot_outlet_energy_slots_ = {
            required_slot(
                pattern,
                hot_outlet_rows_[1],
                columns_[hot_flow_coordinate()]),
            required_slot(
                pattern,
                hot_outlet_rows_[1],
                columns_[hot_enthalpy_coordinate(
                    parameters_.model.segment_count - 1U)]),
        };
        cold_inlet_energy_slots_ = {
            required_slot(
                pattern,
                cold_inlet_rows_[1],
                columns_[cold_inlet_enthalpy]),
            required_slot(
                pattern,
                cold_inlet_rows_[1],
                columns_[cold_flow_coordinate()]),
        };
        cold_outlet_energy_slots_ = {
            required_slot(
                pattern,
                cold_outlet_rows_[1],
                columns_[cold_flow_coordinate()]),
            required_slot(
                pattern,
                cold_outlet_rows_[1],
                columns_[cold_enthalpy_coordinate(
                    parameters_.model.segment_count,
                    parameters_.model.segment_count - 1U)]),
        };
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (!inputs.empty()) {
            throw std::invalid_argument(
                "multi-medium recuperator does not accept scalar inputs");
        }
        static_cast<void>(evaluate_block(parameters_, initial, initial, 0.02));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t,
        const double) const noexcept override {
        return false;
    }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <
                location_.global_equation_begin + equation_count_ ||
            column_scales.size() <
                location_.global_variable_begin + descriptor_.variables.size()) {
            throw std::invalid_argument(
                "multi-medium recuperator scale context is invalid");
        }
        const double hot_enthalpy_scale = enthalpy_scale(
            *parameters_.model.hot_property_backend);
        const double cold_enthalpy_scale = enthalpy_scale(
            *parameters_.model.cold_property_backend);
        const double thermal_power_scale = std::max({
            1.0,
            parameters_.model.maximum_hot_mass_flow_kg_s * hot_enthalpy_scale,
            parameters_.model.maximum_cold_mass_flow_kg_s * cold_enthalpy_scale,
            parameters_.model.wall_heat_capacity_j_k *
                parameters_.model.nominal_wall_temperature_k / step_s,
        });
        row_scales[location_.global_equation_begin] =
            parameters_.model.hot_design_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.model.cold_design_pressure_drop_pa;
        for (std::size_t row = 2U; row < equation_count_; ++row) {
            row_scales[location_.global_equation_begin + row] =
                thermal_power_scale;
        }
        for (std::size_t index = 0U;
             index < descriptor_.variables.size();
             ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "multi-medium recuperator received unexpected inputs");
        }
        const auto value = evaluate_with_lagged_transport(
            context.previous, context.candidate, context.step_s);
        engineering_measurements_.latest = {
            value.hot_side_heat_transfer_w, value.cold_side_heat_transfer_w,
            value.hot_inlet_temperature_k, value.hot_outlet_temperature_k,
            value.cold_inlet_temperature_k, value.cold_outlet_temperature_k};
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row, value.residuals[row]);
            for (std::size_t column = 0U;
                 column < coordinate_count_;
                 ++column) {
                system.add_jacobian(
                    local_slots_[
                        row * maximum_recuperator_coordinates + column],
                    value.jacobian[
                        row * maximum_recuperator_coordinates + column]);
            }
        }

        system.add_residual(hot_inlet_rows_[0], value.hot_mass_flow_kg_s);
        system.add_residual(hot_outlet_rows_[0], -value.hot_mass_flow_kg_s);
        system.add_residual(cold_inlet_rows_[0], value.cold_mass_flow_kg_s);
        system.add_residual(cold_outlet_rows_[0], -value.cold_mass_flow_kg_s);
        system.add_jacobian(hot_inlet_mass_slot_, 1.0);
        system.add_jacobian(hot_outlet_mass_slot_, -1.0);
        system.add_jacobian(cold_inlet_mass_slot_, 1.0);
        system.add_jacobian(cold_outlet_mass_slot_, -1.0);

        system.add_residual(
            hot_inlet_rows_[1],
            value.hot_mass_flow_kg_s * value.hot_inlet_enthalpy_j_kg);
        system.add_residual(
            hot_outlet_rows_[1],
            -value.hot_mass_flow_kg_s * value.hot_outlet_enthalpy_j_kg);
        system.add_residual(
            cold_inlet_rows_[1],
            value.cold_mass_flow_kg_s * value.cold_inlet_enthalpy_j_kg);
        system.add_residual(
            cold_outlet_rows_[1],
            -value.cold_mass_flow_kg_s * value.cold_outlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_inlet_energy_slots_[0], value.hot_mass_flow_kg_s);
        system.add_jacobian(
            hot_inlet_energy_slots_[1], value.hot_inlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_outlet_energy_slots_[0], -value.hot_outlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_outlet_energy_slots_[1], -value.hot_mass_flow_kg_s);
        system.add_jacobian(
            cold_inlet_energy_slots_[0], value.cold_mass_flow_kg_s);
        system.add_jacobian(
            cold_inlet_energy_slots_[1], value.cold_inlet_enthalpy_j_kg);
        system.add_jacobian(
            cold_outlet_energy_slots_[0], -value.cold_outlet_enthalpy_j_kg);
        system.add_jacobian(
            cold_outlet_energy_slots_[1], -value.cold_mass_flow_kg_s);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        try {
            const std::size_t last = wall_temperature_value(
                parameters_, parameters_.model.segment_count - 1U);
            if (candidate.device_values.size() <= last) {
                return false;
            }
            const auto hot_boundary = boundary_state(
                parameters_.hot_inlet, parameters_.hot_outlet, candidate);
            const auto cold_boundary = boundary_state(
                parameters_.cold_inlet, parameters_.cold_outlet, candidate);
            if (!std::isfinite(hot_boundary.inlet_pressure_pa) ||
                !std::isfinite(hot_boundary.outlet_pressure_pa) ||
                !std::isfinite(hot_boundary.inlet_specific_enthalpy_j_kg) ||
                !std::isfinite(cold_boundary.inlet_pressure_pa) ||
                !std::isfinite(cold_boundary.outlet_pressure_pa) ||
                !std::isfinite(cold_boundary.inlet_specific_enthalpy_j_kg) ||
                hot_boundary.inlet_pressure_pa <=
                    hot_boundary.outlet_pressure_pa ||
                cold_boundary.inlet_pressure_pa <=
                    cold_boundary.outlet_pressure_pa) {
                return false;
            }
            for (std::size_t local = 0U;
                 local < descriptor_.variables.size();
                 ++local) {
                const double value = candidate.device_values[
                    location_.device_value_begin + local];
                const auto& variable = descriptor_.variables[local];
                if (!std::isfinite(value) || value < variable.minimum ||
                    value > variable.maximum) {
                    return false;
                }
            }
            // The immediately following assemble() performs the complete
            // two-stream property and correlation evaluation. Keeping that
            // calculation authoritative avoids evaluating every segment twice
            // for each line-search candidate while preserving rejection of any
            // thermodynamically invalid candidate before it can be committed.
            return true;
        } catch (...) {
            return false;
        }
    }

    void commit_engineering_measurements() const noexcept override {
        engineering_measurements_.commit();
    }
    [[nodiscard]] std::span<const double>
    committed_engineering_measurements() const noexcept override {
        return engineering_measurements_.committed;
    }

private:
    mutable solver::CommittedEngineeringMeasurements<6> engineering_measurements_;
    MultiMediumRecuperatorEvaluation evaluate_with_lagged_transport(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const {
        const RecuperatorStreamBoundaryState hot_previous = boundary_state(
            parameters_.hot_inlet, parameters_.hot_outlet, previous);
        const RecuperatorStreamBoundaryState cold_previous = boundary_state(
            parameters_.cold_inlet, parameters_.cold_outlet, previous);
        const MultiMediumRecuperatorState previous_state =
            recuperator_state(parameters_, previous);
        if (!lagged_transport_.has_value() ||
            !lagged_hot_boundary_.has_value() ||
            !lagged_cold_boundary_.has_value() ||
            !lagged_state_.has_value() ||
            !same_boundary_state(*lagged_hot_boundary_, hot_previous) ||
            !same_boundary_state(*lagged_cold_boundary_, cold_previous) ||
            !same_transport_state(
                *lagged_state_,
                previous_state,
                parameters_.model.segment_count)) {
            lagged_transport_ = make_multi_medium_recuperator_lagged_transport(
                parameters_.model,
                hot_previous,
                cold_previous,
                previous_state);
            lagged_hot_boundary_ = hot_previous;
            lagged_cold_boundary_ = cold_previous;
            lagged_state_ = previous_state;
        }
        return evaluate_multi_medium_recuperator(
            parameters_.model,
            boundary_state(parameters_.hot_inlet, parameters_.hot_outlet, candidate),
            boundary_state(parameters_.cold_inlet, parameters_.cold_outlet, candidate),
            previous_state,
            recuperator_state(parameters_, candidate),
            step_s,
            *lagged_transport_);
    }

    static double enthalpy_scale(const thermo::PropertyBackend& backend) {
        const auto envelope = backend.capabilities().validity_envelope;
        return std::max({
            1.0,
            std::abs(envelope.minimum_specific_enthalpy_j_kg),
            std::abs(envelope.maximum_specific_enthalpy_j_kg),
        });
    }

    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "multi-medium recuperator sparse entry was not declared");
        }
        return *slot;
    }

    MultiMediumRecuperatorEquationBlockParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t equation_count_{};
    std::size_t coordinate_count_{};
    std::array<std::size_t, 2U> hot_inlet_rows_{};
    std::array<std::size_t, 2U> hot_outlet_rows_{};
    std::array<std::size_t, 2U> cold_inlet_rows_{};
    std::array<std::size_t, 2U> cold_outlet_rows_{};
    std::array<std::size_t, maximum_recuperator_coordinates> columns_{};
    std::array<std::size_t,
        maximum_recuperator_equations * maximum_recuperator_coordinates>
        local_slots_{};
    std::size_t hot_inlet_mass_slot_{};
    std::size_t hot_outlet_mass_slot_{};
    std::size_t cold_inlet_mass_slot_{};
    std::size_t cold_outlet_mass_slot_{};
    std::array<std::size_t, 2U> hot_inlet_energy_slots_{};
    std::array<std::size_t, 2U> hot_outlet_energy_slots_{};
    std::array<std::size_t, 2U> cold_inlet_energy_slots_{};
    std::array<std::size_t, 2U> cold_outlet_energy_slots_{};
    mutable std::optional<MultiMediumRecuperatorLaggedTransport>
        lagged_transport_;
    mutable std::optional<RecuperatorStreamBoundaryState>
        lagged_hot_boundary_;
    mutable std::optional<RecuperatorStreamBoundaryState>
        lagged_cold_boundary_;
    mutable std::optional<MultiMediumRecuperatorState> lagged_state_;
};

}  // namespace

MultiMediumRecuperatorEvaluation evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorEquationBlockParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    return evaluate_block(parameters, previous, candidate, step_s);
}

MultiMediumRecuperatorEquationBlockDefinition::
    MultiMediumRecuperatorEquationBlockDefinition(
        MultiMediumRecuperatorEquationBlockParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    descriptor_.type_id = "multi_medium_heat_exchanger_v1";
    descriptor_.engineering_measurements = {
        {"hot_side_heat_transfer_w", "W"}, {"cold_side_heat_transfer_w", "W"},
        {"hot_inlet_temperature_k", "K"}, {"hot_outlet_temperature_k", "K"},
        {"cold_inlet_temperature_k", "K"}, {"cold_outlet_temperature_k", "K"}};
    descriptor_.equation_count = 2U + 3U * parameters_.model.segment_count;
    descriptor_.variables.reserve(descriptor_.equation_count);
    descriptor_.variables.push_back({
        .id = "hot_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.model.hot_design_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.model.maximum_hot_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s",
    });
    descriptor_.variables.push_back({
        .id = "cold_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.model.cold_design_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.model.maximum_cold_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s",
    });
    const auto append_enthalpies = [&] (
        const std::string& prefix,
        const thermo::PropertyBackend& backend) {
        const auto envelope = backend.capabilities().validity_envelope;
        const double scale = std::max({
            1.0,
            std::abs(envelope.minimum_specific_enthalpy_j_kg),
            std::abs(envelope.maximum_specific_enthalpy_j_kg),
        });
        for (std::size_t segment = 0U;
             segment < parameters_.model.segment_count;
             ++segment) {
            descriptor_.variables.push_back({
                .id = prefix + "_segment_" +
                    std::to_string(segment + 1U) +
                    "_outlet_enthalpy_j_kg",
                .kind = solver::EquationVariableKind::algebraic,
                .nominal_scale = scale,
                .minimum = envelope.minimum_specific_enthalpy_j_kg,
                .maximum = envelope.maximum_specific_enthalpy_j_kg,
                .snapshot_required = true,
                .unit = "J/kg",
            });
        }
    };
    append_enthalpies("hot", *parameters_.model.hot_property_backend);
    append_enthalpies("cold", *parameters_.model.cold_property_backend);
    for (std::size_t segment = 0U;
         segment < parameters_.model.segment_count;
         ++segment) {
        descriptor_.variables.push_back({
            .id = "wall_segment_" + std::to_string(segment + 1U) +
                "_temperature_k",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.model.nominal_wall_temperature_k,
            .minimum = parameters_.model.minimum_wall_temperature_k,
            .maximum = parameters_.model.maximum_wall_temperature_k,
            .snapshot_required = true,
            .unit = "K",
        });
    }
    descriptor_.equation_ids.reserve(descriptor_.equation_count);
    descriptor_.equation_ids.push_back("hot_side_pressure_drop");
    descriptor_.equation_ids.push_back("cold_side_pressure_drop");
    for (std::size_t segment = 0U;
         segment < parameters_.model.segment_count;
         ++segment) {
        descriptor_.equation_ids.push_back(
            "hot_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    for (std::size_t segment = 0U;
         segment < parameters_.model.segment_count;
         ++segment) {
        descriptor_.equation_ids.push_back(
            "cold_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    for (std::size_t segment = 0U;
         segment < parameters_.model.segment_count;
         ++segment) {
        descriptor_.equation_ids.push_back(
            "wall_segment_" + std::to_string(segment + 1U) +
            "_energy_storage");
    }
}

const solver::EquationBlockDescriptor&
MultiMediumRecuperatorEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void MultiMediumRecuperatorEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t coordinate_count =
        recuperator_external_coordinate_count + descriptor_.variables.size();
    std::array<std::size_t, maximum_recuperator_coordinates> columns{};
    const auto hot_inlet_columns = endpoint_columns(parameters_.hot_inlet, layout);
    const auto hot_outlet_columns = endpoint_columns(parameters_.hot_outlet, layout);
    const auto cold_inlet_columns = endpoint_columns(parameters_.cold_inlet, layout);
    const auto cold_outlet_columns = endpoint_columns(parameters_.cold_outlet, layout);
    columns[hot_inlet_pressure] = hot_inlet_columns[0];
    columns[hot_inlet_enthalpy] = hot_inlet_columns[1];
    columns[hot_outlet_pressure] = hot_outlet_columns[0];
    columns[cold_inlet_pressure] = cold_inlet_columns[0];
    columns[cold_inlet_enthalpy] = cold_inlet_columns[1];
    columns[cold_outlet_pressure] = cold_outlet_columns[0];
    for (std::size_t index = recuperator_external_coordinate_count;
         index < coordinate_count;
         ++index) {
        columns[index] = location.global_variable_begin +
            index - recuperator_external_coordinate_count;
    }
    for (std::size_t row = 0U; row < descriptor_.equation_count; ++row) {
        for (std::size_t column = 0U; column < coordinate_count; ++column) {
            entries.push_back({
                location.global_equation_begin + row, columns[column]});
        }
    }
    const auto hot_inlet_rows = endpoint_rows(parameters_.hot_inlet, layout);
    const auto hot_outlet_rows = endpoint_rows(parameters_.hot_outlet, layout);
    const auto cold_inlet_rows = endpoint_rows(parameters_.cold_inlet, layout);
    const auto cold_outlet_rows = endpoint_rows(parameters_.cold_outlet, layout);
    entries.push_back({hot_inlet_rows[0], columns[hot_flow_coordinate()]});
    entries.push_back({hot_outlet_rows[0], columns[hot_flow_coordinate()]});
    entries.push_back({cold_inlet_rows[0], columns[cold_flow_coordinate()]});
    entries.push_back({cold_outlet_rows[0], columns[cold_flow_coordinate()]});
    entries.push_back({hot_inlet_rows[1], columns[hot_inlet_enthalpy]});
    entries.push_back({hot_inlet_rows[1], columns[hot_flow_coordinate()]});
    entries.push_back({hot_outlet_rows[1], columns[hot_flow_coordinate()]});
    entries.push_back({
        hot_outlet_rows[1],
        columns[hot_enthalpy_coordinate(parameters_.model.segment_count - 1U)]});
    entries.push_back({cold_inlet_rows[1], columns[cold_inlet_enthalpy]});
    entries.push_back({cold_inlet_rows[1], columns[cold_flow_coordinate()]});
    entries.push_back({cold_outlet_rows[1], columns[cold_flow_coordinate()]});
    entries.push_back({
        cold_outlet_rows[1],
        columns[cold_enthalpy_coordinate(
            parameters_.model.segment_count,
            parameters_.model.segment_count - 1U)]});

    const auto append_liquid_adapter_companion_sparsity = [&] (
        const SinglePhaseCompressibleFluidEndpoint& endpoint,
        const std::size_t mass_flow_column,
        const std::size_t enthalpy_column) {
        if (!endpoint.liquid_two_phase_adapter) {
            return;
        }
        const std::size_t companion_mass_row = layout.device_row(
            endpoint.companion_device_equation_indices[0U]);
        const std::size_t companion_energy_row = layout.device_row(
            endpoint.companion_device_equation_indices[1U]);
        entries.push_back({companion_mass_row, mass_flow_column});
        entries.push_back({companion_energy_row, mass_flow_column});
        entries.push_back({companion_energy_row, enthalpy_column});
    };
    append_liquid_adapter_companion_sparsity(
        parameters_.hot_inlet,
        columns[hot_flow_coordinate()],
        columns[hot_inlet_enthalpy]);
    append_liquid_adapter_companion_sparsity(
        parameters_.hot_outlet,
        columns[hot_flow_coordinate()],
        columns[hot_enthalpy_coordinate(
            parameters_.model.segment_count - 1U)]);
    append_liquid_adapter_companion_sparsity(
        parameters_.cold_inlet,
        columns[cold_flow_coordinate()],
        columns[cold_inlet_enthalpy]);
    append_liquid_adapter_companion_sparsity(
        parameters_.cold_outlet,
        columns[cold_flow_coordinate()],
        columns[cold_enthalpy_coordinate(
            parameters_.model.segment_count,
            parameters_.model.segment_count - 1U)]);
}

std::unique_ptr<solver::CompiledEquationBlock>
MultiMediumRecuperatorEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledMultiMediumRecuperatorBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_multi_medium_recuperator_equation_block(
    MultiMediumRecuperatorEquationBlockParameters parameters) {
    return std::make_shared<MultiMediumRecuperatorEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
