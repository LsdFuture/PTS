#pragma once

#include "pts/core/state.hpp"
#include "pts/model/model_pack_description.hpp"
#include "pts/solver/five_equation_network.hpp"
#include "pts/thermo/property_backend.hpp"

#include <memory>
#include <stdexcept>
#include <span>
#include <string>
#include <cstdint>
#include <optional>
#include <vector>

#include <nlohmann/json.hpp>

namespace pts::model {

class ModelCompileError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

enum class BoundaryPortKind {
    prescribed_state,
    prescribed_flow_state,
};

struct BoundaryPort {
    std::string id;
    BoundaryPortKind kind{BoundaryPortKind::prescribed_state};
    std::size_t node_index{};
    std::optional<std::size_t> flow_index;
};

struct FluidSystemDefinition {
    std::string id;
    solver::FluidMedium medium{solver::FluidMedium::unspecified};
    std::string property_backend_id;
    nlohmann::json property_configuration;
};

struct CompiledNetwork {
    std::string model_id;
    std::vector<FluidSystemDefinition> fluid_systems;
    // Runtime-only backend instances aligned with fluid_systems. Model-package
    // serialization remains defined by FluidSystemDefinition; loading a
    // package reconstructs these instances from normalized model sources.
    std::vector<std::shared_ptr<const thermo::PropertyBackend>>
        property_backends;
    // Water/steam phase-property instances aligned with fluid_systems. Entries
    // for single-phase gas or supercritical-fluid systems are null.
    std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>
        phase_property_backends;
    solver::BasicNetworkModel network;
    core::ModelState initial_state;
    std::vector<std::string> pipe_segment_ids;
    std::vector<std::string> node_fluid_system_ids;
    std::vector<std::string> flow_ids;
    std::vector<std::string> flow_fluid_system_ids;
    std::vector<std::string> wall_ids;
    // Stable IDs are aligned with network.equation_blocks. Each block may
    // contribute multiple compiler-ordered scalar coordinates. Physical
    // connection blocks are appended after source devices and also occupy this
    // aligned table.
    std::vector<std::string> device_ids;
    // Aligned with device_ids/network.equation_blocks. Empty entries identify
    // non-fluid or genuinely multi-fluid equipment whose side assignments are
    // carried by their endpoint contracts.
    std::vector<std::string> device_fluid_system_ids;
    std::vector<std::string> connection_ids;
    std::vector<std::string> connection_fluid_system_ids;
    std::vector<BoundaryPort> boundary_ports;
    nlohmann::json normalized_model;
    nlohmann::json normalized_initial_condition;
};

[[nodiscard]] const thermo::PropertyBackend& property_backend_for_node(
    const CompiledNetwork& network,
    std::size_t node_index);
[[nodiscard]] const thermo::PhasePropertyBackend& phase_property_backend_for_node(
    const CompiledNetwork& network,
    std::size_t node_index);

[[nodiscard]] CompiledNetwork compile_minimal_network(
    const nlohmann::json& model_document,
    const nlohmann::json& initial_condition_document);

[[nodiscard]] ModelPackResolution resolve_compiled_model_packs(
    const CompiledNetwork& compiled);

[[nodiscard]] nlohmann::json make_model_pack_resolution_document(
    const ModelPackResolution& resolution);

[[nodiscard]] nlohmann::json make_compiled_artifact(const CompiledNetwork& compiled);

[[nodiscard]] CompiledNetwork load_compiled_artifact(const nlohmann::json& artifact);

[[nodiscard]] std::vector<std::uint8_t> make_model_ir(
    const CompiledNetwork& compiled);

[[nodiscard]] CompiledNetwork load_model_ir(std::span<const std::uint8_t> bytes);

[[nodiscard]] std::vector<std::uint8_t> make_model_package(
    const CompiledNetwork& compiled);

[[nodiscard]] CompiledNetwork load_model_package(
    std::span<const std::uint8_t> bytes);

// Loads a package for initialization or dynamic execution. The package ZIP,
// checksums, required entries, FlatBuffers IR, executable structure and the
// normalized source/initial-state mirrors are still verified. Unlike the
// validation entry point above, this path does not regenerate the complete
// deterministic package solely to prove byte-for-byte canonical encoding.
[[nodiscard]] CompiledNetwork load_model_package_for_runtime(
    std::span<const std::uint8_t> bytes);

[[nodiscard]] solver::NetworkStepSettings compile_rt_solver_settings(
    const nlohmann::json& solver_document);

// Offline reference runs use the same production residual/Jacobian path with a
// smaller fixed outer step and tighter nonlinear tolerances. They are never
// accepted as real-time runtime settings.
[[nodiscard]] solver::NetworkStepSettings compile_reference_solver_settings(
    const nlohmann::json& solver_document);

}  // namespace pts::model
