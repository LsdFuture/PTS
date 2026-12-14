#include "pts/solver/equation_block.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>

namespace pts::solver {
namespace {

constexpr std::array two_phase_across_quantities{
    FluidPortAcrossQuantity::pressure,
    FluidPortAcrossQuantity::void_fraction,
    FluidPortAcrossQuantity::vapor_specific_enthalpy,
    FluidPortAcrossQuantity::liquid_specific_enthalpy,
};
constexpr std::array two_phase_through_quantities{
    FluidPortThroughQuantity::vapor_mass_flow,
    FluidPortThroughQuantity::liquid_mass_flow,
    FluidPortThroughQuantity::vapor_enthalpy_flow,
    FluidPortThroughQuantity::liquid_enthalpy_flow,
};
constexpr std::array single_phase_compressible_across_quantities{
    FluidPortAcrossQuantity::pressure,
    FluidPortAcrossQuantity::specific_enthalpy,
};
constexpr std::array single_phase_compressible_through_quantities{
    FluidPortThroughQuantity::total_mass_flow,
    FluidPortThroughQuantity::total_enthalpy_flow,
};

constexpr FluidPortContract two_phase_fluid_port_contract{
    .kind = PhysicalPortKind::two_phase_fluid,
    .state_basis = "pressure_void_fraction_phase_enthalpies",
    .across_quantities = two_phase_across_quantities,
    .through_quantities = two_phase_through_quantities,
    .allowed_phase_capability = FluidPhaseCapability::liquid_vapor,
};
constexpr FluidPortContract single_phase_compressible_fluid_port_contract{
    .kind = PhysicalPortKind::single_phase_compressible_fluid,
    .state_basis = "pressure_specific_enthalpy",
    .across_quantities = single_phase_compressible_across_quantities,
    .through_quantities = single_phase_compressible_through_quantities,
    .allowed_phase_capability = FluidPhaseCapability::gas_supercritical,
};

}  // namespace

const FluidPortContract* fluid_port_contract(
    const PhysicalPortKind kind) noexcept {
    switch (kind) {
    case PhysicalPortKind::two_phase_fluid:
        return &two_phase_fluid_port_contract;
    case PhysicalPortKind::single_phase_compressible_fluid:
        return &single_phase_compressible_fluid_port_contract;
    case PhysicalPortKind::thermal:
    case PhysicalPortKind::shaft:
        return nullptr;
    }
    return nullptr;
}

bool physical_port_dimensions_are_valid(
    const EquationBlockPortDefinition& port) noexcept {
    if (const FluidPortContract* contract = fluid_port_contract(port.kind)) {
        return port.across_variable_indices.size() ==
                contract->across_quantities.size() &&
            port.through_equation_indices.size() ==
                contract->through_quantities.size();
    }
    return (port.kind == PhysicalPortKind::shaft &&
            port.across_variable_indices.size() == 1U &&
            port.through_equation_indices.size() == 1U) ||
        (port.kind == PhysicalPortKind::thermal &&
         ((port.thermal_across_model ==
                ThermalAcrossModel::explicit_temperature &&
            port.across_variable_indices.size() == 1U &&
            port.through_equation_indices.size() == 1U) ||
          ((port.thermal_across_model ==
                ThermalAcrossModel::vapor_temperature_ph ||
            port.thermal_across_model ==
                ThermalAcrossModel::liquid_temperature_ph) &&
           port.across_variable_indices.size() == 2U &&
           port.through_equation_indices.size() == 1U) ||
          (port.thermal_across_model ==
                ThermalAcrossModel::two_phase_volume_weighted_temperature_ph &&
           port.across_variable_indices.size() == 4U &&
           port.through_equation_indices.size() == 2U)));
}

bool physical_port_fluid_metadata_are_valid(
    const EquationBlockPortDefinition& port) noexcept {
    if (const FluidPortContract* contract = fluid_port_contract(port.kind)) {
        return port.fluid_medium != FluidMedium::unspecified &&
            port.fluid_phase_capability != FluidPhaseCapability::none &&
            fluid_phase_is_supported(
                contract->allowed_phase_capability,
                port.fluid_phase_capability);
    }
    return port.fluid_medium == FluidMedium::unspecified &&
        port.fluid_phase_capability == FluidPhaseCapability::none;
}

bool fluid_port_definitions_are_compatible(
    const EquationBlockPortDefinition& left,
    const EquationBlockPortDefinition& right) noexcept {
    return left.kind == right.kind && fluid_port_contract(left.kind) != nullptr &&
        physical_port_dimensions_are_valid(left) &&
        physical_port_dimensions_are_valid(right) &&
        physical_port_fluid_metadata_are_valid(left) &&
        physical_port_fluid_metadata_are_valid(right) &&
        fluid_ports_are_compatible(
            left.fluid_medium, left.fluid_phase_capability,
            right.fluid_medium, right.fluid_phase_capability);
}

double EquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    static_cast<void>(measurement_index);
    static_cast<void>(committed);
    throw std::out_of_range(
        "equation block does not expose the requested control measurement");
}

std::size_t equation_block_value_count(
    const std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions) {
    std::size_t total = 0U;
    for (const std::shared_ptr<const EquationBlockDefinition>& definition : definitions) {
        if (!definition) {
            throw std::invalid_argument("equation-block definition is null");
        }
        const EquationBlockDescriptor& descriptor = definition->descriptor();
        if (descriptor.type_id.empty() || descriptor.variables.empty() ||
            descriptor.equation_count != descriptor.variables.size()) {
            throw std::invalid_argument(
                "equation block must have a type and an equal nonzero number of variables and equations");
        }
        std::unordered_set<std::string> variable_ids;
        for (const EquationBlockVariableDefinition& variable : descriptor.variables) {
            if (variable.id.empty() || variable.unit.empty() ||
                !variable_ids.insert(variable.id).second ||
                !(variable.nominal_scale > 0.0) ||
                variable.minimum > variable.maximum) {
                throw std::invalid_argument(
                    "equation-block variable descriptors are invalid");
            }
        }
        std::unordered_set<std::string> measurement_ids;
        for (const EquationBlockControlMeasurementDefinition& measurement :
             descriptor.control_measurements) {
            if (measurement.id.empty() || measurement.unit.empty() ||
                !measurement_ids.insert(measurement.id).second ||
                variable_ids.contains(measurement.id) ||
                !std::isfinite(measurement.minimum) ||
                !std::isfinite(measurement.maximum) ||
                measurement.minimum > measurement.maximum) {
                throw std::invalid_argument(
                    "equation-block control measurement descriptors are invalid");
            }
        }
        if (!descriptor.equation_ids.empty()) {
            if (descriptor.equation_ids.size() != descriptor.equation_count) {
                throw std::invalid_argument(
                    "equation block " + descriptor.type_id +
                    " equation-name count " +
                    std::to_string(descriptor.equation_ids.size()) +
                    " does not match equation count " +
                    std::to_string(descriptor.equation_count));
            }
            std::unordered_set<std::string> equation_ids;
            for (const std::string& equation_id : descriptor.equation_ids) {
                if (equation_id.empty() ||
                    !equation_ids.insert(equation_id).second) {
                    throw std::invalid_argument(
                        "equation-block equation names are invalid");
                }
            }
        }
        if (descriptor.internal_solve_partition.has_value()) {
            const EquationBlockInternalSolvePartition& partition =
                *descriptor.internal_solve_partition;
            if (partition.variable_indices.empty() ||
                partition.variable_indices.size() !=
                    partition.equation_indices.size()) {
                throw std::invalid_argument(
                    "equation-block internal-solve partition must be a nonempty square set");
            }
            std::unordered_set<std::size_t> variables;
            for (const std::size_t variable : partition.variable_indices) {
                if (variable >= descriptor.variables.size() ||
                    !variables.insert(variable).second) {
                    throw std::invalid_argument(
                        "equation-block internal-solve variables are invalid");
                }
            }
            std::unordered_set<std::size_t> equations;
            for (const std::size_t equation : partition.equation_indices) {
                if (equation >= descriptor.equation_count ||
                    !equations.insert(equation).second) {
                    throw std::invalid_argument(
                        "equation-block internal-solve equations are invalid");
                }
            }
        }
        std::unordered_set<std::string> input_ids;
        for (const EquationBlockInputDefinition& input : descriptor.inputs) {
            if (input.id.empty() || input.unit.empty() ||
                !input_ids.insert(input.id).second ||
                !(input.nominal_scale > 0.0) || input.minimum > input.maximum ||
                !std::isfinite(input.default_value) ||
                input.default_value < input.minimum ||
                input.default_value > input.maximum) {
                throw std::invalid_argument(
                    "equation-block input descriptors are invalid");
            }
        }
        std::unordered_set<std::string> port_ids;
        for (const EquationBlockPortDefinition& port : descriptor.ports) {
            if (port.id.empty() || !port_ids.insert(port.id).second ||
                port.across_variable_indices.empty() ||
                port.through_equation_indices.empty() ||
                !std::isfinite(port.elevation_m)) {
                throw std::invalid_argument(
                    "equation-block physical-port descriptors are invalid");
            }
            if (!physical_port_dimensions_are_valid(port)) {
                throw std::invalid_argument(
                    "equation-block physical-port dimensions are invalid");
            }
            if (!physical_port_fluid_metadata_are_valid(port)) {
                throw std::invalid_argument(
                    "equation-block physical-port fluid metadata are invalid");
            }
            for (const std::size_t variable : port.across_variable_indices) {
                if (variable >= descriptor.variables.size()) {
                    throw std::invalid_argument(
                        "equation-block physical port references an invalid variable");
                }
            }
            for (const std::size_t equation : port.through_equation_indices) {
                if (equation >= descriptor.equation_count) {
                    throw std::invalid_argument(
                        "equation-block physical port references an invalid equation");
                }
            }
        }
        if (descriptor.variables.size() >
            std::numeric_limits<std::size_t>::max() - total) {
            throw std::overflow_error("equation-block value count overflow");
        }
        total += descriptor.variables.size();
    }
    return total;
}

std::vector<EquationBlockLocation> make_equation_block_locations(
    const std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions,
    const DofLayout& layout) {
    if (equation_block_value_count(definitions) != layout.device_value_count()) {
        throw std::invalid_argument(
            "equation-block value count does not match solver layout");
    }
    std::vector<EquationBlockLocation> locations;
    locations.reserve(definitions.size());
    std::size_t value_begin = 0U;
    for (std::size_t block = 0; block < definitions.size(); ++block) {
        locations.push_back({
            .block_index = block,
            .device_value_begin = value_begin,
            .global_variable_begin = layout.device_dof(value_begin),
            .global_equation_begin = layout.device_row(value_begin),
        });
        value_begin += definitions[block]->descriptor().variables.size();
    }
    return locations;
}

std::vector<SparseEntry> make_equation_block_sparsity(
    const std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions,
    const DofLayout& layout) {
    const std::vector<EquationBlockLocation> locations =
        make_equation_block_locations(definitions, layout);
    std::vector<SparseEntry> entries;
    for (std::size_t block = 0; block < definitions.size(); ++block) {
        definitions[block]->append_sparsity(locations[block], layout, entries);
    }
    return entries;
}

}  // namespace pts::solver
