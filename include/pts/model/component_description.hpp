#pragma once

#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace pts::model {

// Stable authoring vocabulary shared by the model compiler, PTS Studio and
// runtime-operation tooling. Numerical equations and instance-specific limits
// remain owned by the compiled equation block.
enum class ComponentSourceSection {
    pipe_segments,
    flow_paths,
    heat_walls,
    boundary_ports,
    devices,
    connections,
};

enum class ComponentTopologyRole {
    pipe_segment,
    edge,
    attachment,
    boundary,
    flow_path_attachment,
    device,
    device_with_external_ports,
};

enum class ComponentPortDomain {
    fluid,
    shaft,
    thermal,
};

enum class ComponentPortDirection {
    in,
    out,
    bidirectional,
    attachment,
};

enum class ComponentPortCardinality {
    one,
    zero_or_one,
    one_to_many,
};

enum class ComponentRuntimeSignalSource {
    equation_block_input,
    equation_variable,
    engineering_control_measurement,
    engineering_alias,
};

struct ComponentPortDescription {
    std::string_view id;
    std::string_view display_name_zh;
    ComponentPortDomain physical_domain{ComponentPortDomain::fluid};
    ComponentPortDirection direction{ComponentPortDirection::bidirectional};
    ComponentPortCardinality cardinality{ComponentPortCardinality::one};
};

struct ComponentRuntimeLimitBinding {
    std::string_view parameter_path;
    double multiplier{1.0};
    double offset{};
};

struct ComponentRuntimeAvailabilityBinding {
    std::string_view parameter_path;
    std::string_view equals;
};

struct ComponentRuntimeSignalDescription {
    std::string_view id;
    std::string_view display_name_zh;
    std::string_view unit;
    ComponentRuntimeSignalSource source{
        ComponentRuntimeSignalSource::equation_variable};
    std::optional<double> minimum;
    std::optional<double> maximum;
    std::optional<double> exclusive_minimum;
    std::optional<double> exclusive_maximum;
    std::optional<ComponentRuntimeLimitBinding> minimum_from;
    std::optional<ComponentRuntimeLimitBinding> maximum_from;
    std::optional<ComponentRuntimeAvailabilityBinding> available_when;
};

struct ModelComponentDescription {
    std::string_view type_id;
    ComponentSourceSection source_section{ComponentSourceSection::devices};
    std::string_view category;
    std::string_view display_name_zh;
    std::string_view description_zh;
    ComponentTopologyRole topology_role{ComponentTopologyRole::device};
    std::vector<ComponentPortDescription> ports;
    std::vector<ComponentRuntimeSignalDescription> runtime_inputs;
    std::vector<ComponentRuntimeSignalDescription> runtime_measurements;
};

[[nodiscard]] constexpr std::string_view component_source_section_id(
    ComponentSourceSection value) noexcept;
[[nodiscard]] constexpr std::string_view component_topology_role_id(
    ComponentTopologyRole value) noexcept;
[[nodiscard]] constexpr std::string_view component_port_domain_id(
    ComponentPortDomain value) noexcept;
[[nodiscard]] constexpr std::string_view component_port_direction_id(
    ComponentPortDirection value) noexcept;
[[nodiscard]] constexpr std::string_view component_port_cardinality_id(
    ComponentPortCardinality value) noexcept;
[[nodiscard]] constexpr std::string_view component_runtime_signal_source_id(
    ComponentRuntimeSignalSource value) noexcept;

[[nodiscard]] std::span<const ModelComponentDescription>
model_component_descriptions() noexcept;
[[nodiscard]] const ModelComponentDescription* find_model_component_description(
    std::string_view type_id) noexcept;

constexpr std::string_view component_source_section_id(
    const ComponentSourceSection value) noexcept {
    switch (value) {
    case ComponentSourceSection::pipe_segments: return "pipe_segments";
    case ComponentSourceSection::flow_paths: return "flow_paths";
    case ComponentSourceSection::heat_walls: return "heat_walls";
    case ComponentSourceSection::boundary_ports: return "boundary_ports";
    case ComponentSourceSection::devices: return "devices";
    case ComponentSourceSection::connections: return "connections";
    }
    return "devices";
}

constexpr std::string_view component_topology_role_id(
    const ComponentTopologyRole value) noexcept {
    switch (value) {
    case ComponentTopologyRole::pipe_segment: return "pipe_segment";
    case ComponentTopologyRole::edge: return "edge";
    case ComponentTopologyRole::attachment: return "attachment";
    case ComponentTopologyRole::boundary: return "boundary";
    case ComponentTopologyRole::flow_path_attachment:
        return "flow_path_attachment";
    case ComponentTopologyRole::device: return "device";
    case ComponentTopologyRole::device_with_external_ports:
        return "device_with_external_ports";
    }
    return "device";
}

constexpr std::string_view component_port_domain_id(
    const ComponentPortDomain value) noexcept {
    switch (value) {
    case ComponentPortDomain::fluid: return "fluid";
    case ComponentPortDomain::shaft: return "shaft";
    case ComponentPortDomain::thermal: return "thermal";
    }
    return "fluid";
}

constexpr std::string_view component_port_direction_id(
    const ComponentPortDirection value) noexcept {
    switch (value) {
    case ComponentPortDirection::in: return "in";
    case ComponentPortDirection::out: return "out";
    case ComponentPortDirection::bidirectional: return "bidirectional";
    case ComponentPortDirection::attachment: return "attachment";
    }
    return "bidirectional";
}

constexpr std::string_view component_port_cardinality_id(
    const ComponentPortCardinality value) noexcept {
    switch (value) {
    case ComponentPortCardinality::one: return "one";
    case ComponentPortCardinality::zero_or_one: return "zero_or_one";
    case ComponentPortCardinality::one_to_many: return "one_to_many";
    }
    return "one";
}

constexpr std::string_view component_runtime_signal_source_id(
    const ComponentRuntimeSignalSource value) noexcept {
    switch (value) {
    case ComponentRuntimeSignalSource::equation_block_input:
        return "equation_block_input";
    case ComponentRuntimeSignalSource::equation_variable:
        return "equation_variable";
    case ComponentRuntimeSignalSource::engineering_control_measurement:
        return "engineering_control_measurement";
    case ComponentRuntimeSignalSource::engineering_alias:
        return "engineering_alias";
    }
    return "equation_variable";
}

}  // namespace pts::model
