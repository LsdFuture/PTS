#pragma once

#include "pts/core/state.hpp"
#include "pts/model/minimal_compiler.hpp"
#include "pts/runtime/runtime_program.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <optional>
#include <vector>

#include <nlohmann/json.hpp>

namespace pts::runtime {

class SnapshotError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

using SnapshotDigest = std::array<std::uint8_t, 32>;

struct SnapshotBinding {
    SnapshotDigest model_sha256{};
    SnapshotDigest solver_sha256{};
    SnapshotDigest input_program_sha256{};
    double outer_step_s{};
};

struct RestoredRuntimeSnapshot {
    core::ModelState state;
    solver::NetworkStepperRuntimeState stepper_state;
    std::optional<RuntimeProgramState> runtime_program_state;
    std::uint32_t format_version{};
};

struct RuntimeProgramSnapshotShape {
    std::size_t input_count{};
    std::size_t controller_count{};
};

// The optional input document is the complete deterministic boundary/input
// program. A null pointer is distinct from an empty JSON document.
[[nodiscard]] SnapshotBinding make_snapshot_binding(
    const model::CompiledNetwork& compiled,
    const nlohmann::json& solver_document,
    const nlohmann::json* input_document,
    double outer_step_s);

[[nodiscard]] std::vector<std::uint8_t> make_runtime_snapshot(
    const SnapshotBinding& binding,
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state);

// Format v2 adds the event cursor, input values/sequences/pending latch and PI
// controller integral/output/scheduling state. Formats v3/v4 add dynamic wall
// temperatures to the corresponding v1/v2 payloads. Formats v5/v6 add compiler-
// ordered device equation-block values without/with runtime-program state.
// Format v7 adds the committed engineering-measurement filter state and uses
// one runtime header for models with or without walls/devices. Formats v1-v7
// remain readable; v8 also preserves committed controller observations.
// Physical-only snapshots still use their frozen v1/v3/v5
// layouts.
[[nodiscard]] std::vector<std::uint8_t> make_runtime_snapshot(
    const SnapshotBinding& binding,
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state,
    const RuntimeProgramState& runtime_program_state);

[[nodiscard]] RestoredRuntimeSnapshot load_runtime_snapshot(
    std::span<const std::uint8_t> bytes,
    const SnapshotBinding& expected_binding,
    std::size_t expected_node_count,
    std::size_t expected_flow_count,
    std::optional<RuntimeProgramSnapshotShape> expected_runtime_shape = std::nullopt,
    std::size_t expected_wall_count = 0U,
    std::size_t expected_device_value_count = 0U);

}  // namespace pts::runtime
