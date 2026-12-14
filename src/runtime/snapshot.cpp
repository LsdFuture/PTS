#include "pts/runtime/snapshot.hpp"

#include <Windows.h>
#include <bcrypt.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <string_view>

namespace pts::runtime {
namespace {

using Bytes = std::vector<std::uint8_t>;

constexpr std::array<std::uint8_t, 8> snapshot_v1_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '1'};
constexpr std::array<std::uint8_t, 8> snapshot_v2_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '2'};
constexpr std::array<std::uint8_t, 8> snapshot_v3_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '3'};
constexpr std::array<std::uint8_t, 8> snapshot_v4_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '4'};
constexpr std::array<std::uint8_t, 8> snapshot_v5_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '5'};
constexpr std::array<std::uint8_t, 8> snapshot_v6_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '6'};
constexpr std::array<std::uint8_t, 8> snapshot_v7_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '7'};
constexpr std::array<std::uint8_t, 8> snapshot_v8_magic{
    'P', 'T', 'S', 'S', 'N', 'A', 'P', '8'};
constexpr std::uint32_t snapshot_v1_format_version = 1U;
constexpr std::uint32_t snapshot_v2_format_version = 2U;
constexpr std::uint32_t snapshot_v3_format_version = 3U;
constexpr std::uint32_t snapshot_v4_format_version = 4U;
constexpr std::uint32_t snapshot_v5_format_version = 5U;
constexpr std::uint32_t snapshot_v6_format_version = 6U;
constexpr std::uint32_t snapshot_v7_format_version = 7U;
constexpr std::uint32_t snapshot_v8_format_version = 8U;
constexpr std::uint32_t snapshot_v1_header_bytes = 152U;
constexpr std::uint32_t snapshot_v2_header_bytes = 160U;
constexpr std::uint32_t snapshot_v3_header_bytes = 156U;
constexpr std::uint32_t snapshot_v4_header_bytes = 164U;
constexpr std::uint32_t snapshot_v5_header_bytes = 160U;
constexpr std::uint32_t snapshot_v6_header_bytes = 168U;
constexpr std::uint32_t snapshot_v7_header_bytes = 168U;
constexpr std::uint32_t snapshot_v8_header_bytes = 168U;
constexpr std::size_t controller_observation_bytes = sizeof(double) * static_cast<std::size_t>(ControlSignal::count);
constexpr std::size_t snapshot_digest_bytes = 32U;
constexpr std::size_t maximum_snapshot_bytes = 4U * 1024U * 1024U;
constexpr std::size_t maximum_snapshot_nodes = 200U;
constexpr std::size_t maximum_snapshot_flows = 300U;
constexpr std::size_t maximum_snapshot_walls = 200U;
// Device scalar count is not equipment count: segmented equipment owns many
// state values. Bound it by the existing transport budget, not a device limit.
constexpr std::size_t maximum_snapshot_device_values = maximum_snapshot_bytes / 8U;
constexpr std::size_t maximum_snapshot_inputs = 256U;
constexpr std::size_t maximum_snapshot_controllers = 256U;

[[noreturn]] void fail(const std::string& message) {
    throw SnapshotError("runtime snapshot: " + message);
}

class AlgorithmHandle {
public:
    ~AlgorithmHandle() {
        if (value != nullptr) {
            BCryptCloseAlgorithmProvider(value, 0);
        }
    }
    BCRYPT_ALG_HANDLE value{};
};

class HashHandle {
public:
    ~HashHandle() {
        if (value != nullptr) {
            BCryptDestroyHash(value);
        }
    }
    BCRYPT_HASH_HANDLE value{};
};

SnapshotDigest sha256(const std::span<const std::uint8_t> input) {
    if (input.size() > std::numeric_limits<ULONG>::max()) {
        fail("SHA-256 input is too large");
    }
    AlgorithmHandle algorithm;
    if (!BCRYPT_SUCCESS(BCryptOpenAlgorithmProvider(
            &algorithm.value, BCRYPT_SHA256_ALGORITHM, nullptr, 0))) {
        fail("cannot open Windows SHA-256 provider");
    }
    DWORD object_size = 0;
    DWORD result_size = 0;
    if (!BCRYPT_SUCCESS(BCryptGetProperty(
            algorithm.value,
            BCRYPT_OBJECT_LENGTH,
            reinterpret_cast<PUCHAR>(&object_size),
            sizeof(object_size),
            &result_size,
            0))) {
        fail("cannot query Windows SHA-256 object size");
    }
    Bytes object(object_size);
    HashHandle hash;
    if (!BCRYPT_SUCCESS(BCryptCreateHash(
            algorithm.value,
            &hash.value,
            object.data(),
            static_cast<ULONG>(object.size()),
            nullptr,
            0,
            0))) {
        fail("cannot create Windows SHA-256 hash");
    }
    if (!input.empty() && !BCRYPT_SUCCESS(BCryptHashData(
            hash.value,
            const_cast<PUCHAR>(input.data()),
            static_cast<ULONG>(input.size()),
            0))) {
        fail("cannot update Windows SHA-256 hash");
    }
    SnapshotDigest result{};
    if (!BCRYPT_SUCCESS(BCryptFinishHash(
            hash.value, result.data(), static_cast<ULONG>(result.size()), 0))) {
        fail("cannot finish Windows SHA-256 hash");
    }
    return result;
}

SnapshotDigest sha256_string(const std::string& value) {
    return sha256(std::span<const std::uint8_t>{
        reinterpret_cast<const std::uint8_t*>(value.data()), value.size()});
}

void append_u32(Bytes& output, const std::uint32_t value) {
    for (std::uint32_t shift = 0U; shift < 32U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_u64(Bytes& output, const std::uint64_t value) {
    for (std::uint32_t shift = 0U; shift < 64U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_double(Bytes& output, const double value) {
    append_u64(output, std::bit_cast<std::uint64_t>(value));
}

void append_digest(Bytes& output, const SnapshotDigest& digest) {
    output.insert(output.end(), digest.begin(), digest.end());
}

std::uint32_t read_u32(
    const std::span<const std::uint8_t> bytes,
    std::size_t& offset) {
    if (offset > bytes.size() || bytes.size() - offset < 4U) {
        fail("truncated uint32 field");
    }
    std::uint32_t value = 0U;
    for (std::size_t index = 0U; index < 4U; ++index) {
        value |= static_cast<std::uint32_t>(bytes[offset + index]) << (8U * index);
    }
    offset += 4U;
    return value;
}

std::uint64_t read_u64(
    const std::span<const std::uint8_t> bytes,
    std::size_t& offset) {
    if (offset > bytes.size() || bytes.size() - offset < 8U) {
        fail("truncated uint64 field");
    }
    std::uint64_t value = 0U;
    for (std::size_t index = 0U; index < 8U; ++index) {
        value |= static_cast<std::uint64_t>(bytes[offset + index]) << (8U * index);
    }
    offset += 8U;
    return value;
}

double read_double(
    const std::span<const std::uint8_t> bytes,
    std::size_t& offset) {
    return std::bit_cast<double>(read_u64(bytes, offset));
}

SnapshotDigest read_digest(
    const std::span<const std::uint8_t> bytes,
    std::size_t& offset) {
    if (offset > bytes.size() || bytes.size() - offset < snapshot_digest_bytes) {
        fail("truncated SHA-256 field");
    }
    SnapshotDigest result{};
    std::copy_n(bytes.begin() + static_cast<std::ptrdiff_t>(offset), result.size(), result.begin());
    offset += result.size();
    return result;
}

std::uint32_t checked_u32(const std::size_t value, const std::string_view context) {
    if (value > std::numeric_limits<std::uint32_t>::max()) {
        fail(std::string(context) + " exceeds uint32 range");
    }
    return static_cast<std::uint32_t>(value);
}

void validate_state_value(const core::NodeState& node) {
    if (!std::isfinite(node.pressure_pa) || node.pressure_pa <= 0.0 ||
        !std::isfinite(node.void_fraction) || node.void_fraction < 0.0 ||
        node.void_fraction > 1.0 || !std::isfinite(node.vapor_enthalpy_j_kg) ||
        !std::isfinite(node.liquid_enthalpy_j_kg)) {
        fail("node state is outside the finite physical domain");
    }
}

solver::PhaseMode decode_phase_mode(const std::uint8_t value) {
    switch (value) {
        case 0U:
            return solver::PhaseMode::two_phase;
        case 1U:
            return solver::PhaseMode::liquid_only;
        case 2U:
            return solver::PhaseMode::vapor_only;
        default:
            fail("phase-mode value is invalid");
    }
}

std::size_t physical_payload_size(
    const std::size_t node_count,
    const std::size_t flow_count,
    const std::size_t wall_count = 0U,
    const std::size_t device_value_count = 0U) {
    return node_count * 32U + flow_count * 8U + wall_count * 8U +
        device_value_count * 8U + node_count * 3U;
}

void validate_snapshot_shape(
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state) {
    const std::size_t node_count = state.nodes.size();
    const std::size_t flow_count = state.flows.size();
    const std::size_t wall_count = state.walls.size();
    const std::size_t device_value_count = state.device_values.size();
    if ((node_count == 0U && flow_count == 0U && wall_count == 0U &&
         device_value_count == 0U) ||
        node_count > maximum_snapshot_nodes ||
        flow_count > maximum_snapshot_flows || wall_count > maximum_snapshot_walls ||
        device_value_count > maximum_snapshot_device_values ||
        stepper_state.phase_modes.size() != node_count ||
        stepper_state.transition_targets.size() != node_count ||
        stepper_state.transition_counts.size() != node_count) {
        fail("state shape is outside the supported snapshot limits");
    }
}

void append_physical_payload(
    Bytes& output,
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state) {
    for (const core::NodeState& node : state.nodes) {
        validate_state_value(node);
        append_double(output, node.pressure_pa);
        append_double(output, node.void_fraction);
        append_double(output, node.vapor_enthalpy_j_kg);
        append_double(output, node.liquid_enthalpy_j_kg);
    }
    for (const core::FlowState& flow : state.flows) {
        if (!std::isfinite(flow.mass_flow_kg_s)) {
            fail("flow state is not finite");
        }
        append_double(output, flow.mass_flow_kg_s);
    }
    for (const core::WallState& wall : state.walls) {
        if (!std::isfinite(wall.temperature_k) || wall.temperature_k < 250.0 ||
            wall.temperature_k > 2000.0) {
            fail("wall temperature is outside the finite physical domain");
        }
        append_double(output, wall.temperature_k);
    }
    for (const double value : state.device_values) {
        if (!std::isfinite(value)) {
            fail("device state is not finite");
        }
        append_double(output, value);
    }
    for (const solver::PhaseMode mode : stepper_state.phase_modes) {
        const auto value = static_cast<std::uint8_t>(mode);
        if (value > 2U) {
            fail("phase mode is invalid");
        }
        output.push_back(value);
    }
    for (const solver::PhaseMode target : stepper_state.transition_targets) {
        const auto value = static_cast<std::uint8_t>(target);
        if (value > 2U) {
            fail("transition target is invalid");
        }
        output.push_back(value);
    }
    for (const std::uint8_t count : stepper_state.transition_counts) {
        if (count > 2U) {
            fail("transition count is invalid");
        }
        output.push_back(count);
    }
}

void read_physical_payload(
    const std::span<const std::uint8_t> bytes,
    std::size_t& offset,
    RestoredRuntimeSnapshot& restored,
    const std::size_t node_count,
    const std::size_t flow_count,
    const std::size_t wall_count,
    const std::size_t device_value_count) {
    restored.state.nodes.resize(node_count);
    restored.state.flows.resize(flow_count);
    restored.state.walls.resize(wall_count);
    restored.state.device_values.resize(device_value_count);
    restored.stepper_state.phase_modes.resize(node_count);
    restored.stepper_state.transition_targets.resize(node_count);
    restored.stepper_state.transition_counts.resize(node_count);
    for (core::NodeState& node : restored.state.nodes) {
        node.pressure_pa = read_double(bytes, offset);
        node.void_fraction = read_double(bytes, offset);
        node.vapor_enthalpy_j_kg = read_double(bytes, offset);
        node.liquid_enthalpy_j_kg = read_double(bytes, offset);
        validate_state_value(node);
    }
    for (core::FlowState& flow : restored.state.flows) {
        flow.mass_flow_kg_s = read_double(bytes, offset);
        if (!std::isfinite(flow.mass_flow_kg_s)) {
            fail("flow state is not finite");
        }
    }
    for (core::WallState& wall : restored.state.walls) {
        wall.temperature_k = read_double(bytes, offset);
        if (!std::isfinite(wall.temperature_k) || wall.temperature_k < 250.0 ||
            wall.temperature_k > 2000.0) {
            fail("wall temperature payload is outside the physical domain");
        }
    }
    for (double& value : restored.state.device_values) {
        value = read_double(bytes, offset);
        if (!std::isfinite(value)) {
            fail("device state payload is not finite");
        }
    }
    for (solver::PhaseMode& mode : restored.stepper_state.phase_modes) {
        mode = decode_phase_mode(bytes[offset++]);
    }
    for (solver::PhaseMode& target : restored.stepper_state.transition_targets) {
        target = decode_phase_mode(bytes[offset++]);
    }
    for (std::uint8_t& count : restored.stepper_state.transition_counts) {
        count = bytes[offset++];
        if (count > 2U) {
            fail("transition count is invalid");
        }
    }
}

}  // namespace

SnapshotBinding make_snapshot_binding(
    const model::CompiledNetwork& compiled,
    const nlohmann::json& solver_document,
    const nlohmann::json* const input_document,
    const double outer_step_s) {
    if (!std::isfinite(outer_step_s) || outer_step_s <= 0.0) {
        fail("outer step must be finite and positive");
    }
    const Bytes model_ir = model::make_model_ir(compiled);
    const SnapshotDigest input_digest = input_document == nullptr
        ? sha256({})
        : sha256_string(input_document->dump());
    return SnapshotBinding{
        .model_sha256 = sha256(model_ir),
        .solver_sha256 = sha256_string(solver_document.dump()),
        .input_program_sha256 = input_digest,
        .outer_step_s = outer_step_s,
    };
}

Bytes make_runtime_snapshot(
    const SnapshotBinding& binding,
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state) {
    validate_snapshot_shape(state, stepper_state);
    const std::size_t node_count = state.nodes.size();
    const std::size_t flow_count = state.flows.size();
    const std::size_t wall_count = state.walls.size();
    const std::size_t device_value_count = state.device_values.size();
    if (!std::isfinite(binding.outer_step_s) || binding.outer_step_s <= 0.0) {
        fail("binding outer step is invalid");
    }
    const bool has_walls = wall_count != 0U;
    const bool has_devices = device_value_count != 0U;
    const std::uint32_t header_bytes = has_devices
        ? snapshot_v5_header_bytes
        : (has_walls ? snapshot_v3_header_bytes : snapshot_v1_header_bytes);
    const std::size_t payload_bytes =
        physical_payload_size(
            node_count, flow_count, wall_count, device_value_count);
    if (header_bytes + payload_bytes + snapshot_digest_bytes > maximum_snapshot_bytes) {
        fail("serialized state exceeds the snapshot byte budget");
    }
    Bytes output;
    output.reserve(header_bytes + payload_bytes + snapshot_digest_bytes);
    if (has_devices) {
        output.insert(output.end(), snapshot_v5_magic.begin(), snapshot_v5_magic.end());
    } else if (has_walls) {
        output.insert(output.end(), snapshot_v3_magic.begin(), snapshot_v3_magic.end());
    } else {
        output.insert(output.end(), snapshot_v1_magic.begin(), snapshot_v1_magic.end());
    }
    append_u32(
        output,
        has_devices
            ? snapshot_v5_format_version
            : (has_walls ? snapshot_v3_format_version : snapshot_v1_format_version));
    append_u32(output, header_bytes);
    append_digest(output, binding.model_sha256);
    append_digest(output, binding.solver_sha256);
    append_digest(output, binding.input_program_sha256);
    append_double(output, binding.outer_step_s);
    append_u64(output, state.committed_cycle);
    append_u64(output, stepper_state.phase_mode_switch_count);
    append_u32(output, checked_u32(node_count, "node count"));
    append_u32(output, checked_u32(flow_count, "flow count"));
    if (has_walls || has_devices) {
        append_u32(output, checked_u32(wall_count, "wall count"));
    }
    if (has_devices) {
        append_u32(
            output, checked_u32(device_value_count, "device value count"));
    }
    append_u32(output, checked_u32(payload_bytes, "payload size"));
    append_u32(output, 0U);
    if (output.size() != header_bytes) {
        fail("internal header-size mismatch");
    }
    append_physical_payload(output, state, stepper_state);
    if (output.size() != header_bytes + payload_bytes) {
        fail("internal payload-size mismatch");
    }
    append_digest(output, sha256(output));
    return output;
}

Bytes make_runtime_snapshot(
    const SnapshotBinding& binding,
    const core::ModelState& state,
    const solver::NetworkStepperRuntimeState& stepper_state,
    const RuntimeProgramState& runtime_program_state) {
    validate_snapshot_shape(state, stepper_state);
    const std::size_t node_count = state.nodes.size();
    const std::size_t flow_count = state.flows.size();
    const std::size_t wall_count = state.walls.size();
    const std::size_t device_value_count = state.device_values.size();
    const std::size_t input_count = runtime_program_state.input_latches.size();
    const std::size_t controller_count = runtime_program_state.controllers.size();
    if (input_count > maximum_snapshot_inputs ||
        controller_count > maximum_snapshot_controllers ||
        !std::isfinite(binding.outer_step_s) || binding.outer_step_s <= 0.0) {
        fail("runtime-program shape or binding is outside the supported range");
    }
    const std::uint32_t header_bytes = snapshot_v8_header_bytes;
    const std::size_t physical_bytes =
        physical_payload_size(
            node_count, flow_count, wall_count, device_value_count);
    const std::size_t runtime_bytes =
        8U + input_count * 33U + controller_count * (41U + controller_observation_bytes);
    const std::size_t payload_bytes = physical_bytes + runtime_bytes;
    if (header_bytes + payload_bytes + snapshot_digest_bytes > maximum_snapshot_bytes) {
        fail("serialized state exceeds the snapshot byte budget");
    }
    Bytes output;
    output.reserve(header_bytes + payload_bytes + snapshot_digest_bytes);
    output.insert(
        output.end(), snapshot_v8_magic.begin(), snapshot_v8_magic.end());
    append_u32(output, snapshot_v8_format_version);
    append_u32(output, header_bytes);
    append_digest(output, binding.model_sha256);
    append_digest(output, binding.solver_sha256);
    append_digest(output, binding.input_program_sha256);
    append_double(output, binding.outer_step_s);
    append_u64(output, state.committed_cycle);
    append_u64(output, stepper_state.phase_mode_switch_count);
    append_u32(output, checked_u32(node_count, "node count"));
    append_u32(output, checked_u32(flow_count, "flow count"));
    append_u32(output, checked_u32(wall_count, "wall count"));
    append_u32(
        output, checked_u32(device_value_count, "device value count"));
    append_u32(output, checked_u32(input_count, "input count"));
    append_u32(output, checked_u32(controller_count, "controller count"));
    append_u32(output, checked_u32(payload_bytes, "payload size"));
    append_u32(output, 0U);
    if (output.size() != header_bytes) {
        fail("internal runtime header-size mismatch");
    }
    append_physical_payload(output, state, stepper_state);
    append_u64(output, runtime_program_state.next_event_index);
    for (const InputLatchRuntimeState& latch : runtime_program_state.input_latches) {
        if (!std::isfinite(latch.value) ||
            (latch.pending && !std::isfinite(latch.pending_value)) ||
            (!latch.pending &&
             (latch.pending_value != 0.0 || latch.pending_sequence != 0U)) ||
            (latch.pending && latch.pending_sequence <= latch.sequence)) {
            fail("input latch state is invalid or non-canonical");
        }
        append_double(output, latch.value);
        append_u64(output, latch.sequence);
        output.push_back(latch.pending ? 1U : 0U);
        append_double(output, latch.pending_value);
        append_u64(output, latch.pending_sequence);
    }
    for (const ControllerRuntimeState& controller :
         runtime_program_state.controllers) {
        if (!std::isfinite(controller.integral) ||
            !std::isfinite(controller.held_output) ||
            (controller.measurement_filter_initialized &&
             !std::isfinite(controller.filtered_measurement)) ||
            (!controller.measurement_filter_initialized &&
             controller.filtered_measurement != 0.0)) {
            fail("controller state is not finite");
        }
        append_double(output, controller.integral);
        append_double(output, controller.held_output);
        append_u64(output, controller.next_execution_cycle);
        append_u64(output, controller.execution_count);
        append_double(output, controller.filtered_measurement);
        output.push_back(
            controller.measurement_filter_initialized ? 1U : 0U);
        for (double value : controller.observation) {
            if (!std::isfinite(value)) fail("controller observation is not finite");
            append_double(output, value);
        }
    }
    if (output.size() != header_bytes + payload_bytes) {
        fail("internal runtime payload-size mismatch");
    }
    append_digest(output, sha256(output));
    return output;
}

RestoredRuntimeSnapshot load_runtime_snapshot(
    const std::span<const std::uint8_t> bytes,
    const SnapshotBinding& expected_binding,
    const std::size_t expected_node_count,
    const std::size_t expected_flow_count,
    const std::optional<RuntimeProgramSnapshotShape> expected_runtime_shape,
    const std::size_t expected_wall_count,
    const std::size_t expected_device_value_count) {
    if (bytes.size() < snapshot_v1_header_bytes + snapshot_digest_bytes ||
        bytes.size() > maximum_snapshot_bytes) {
        fail("file size is outside the supported range");
    }
    const std::span<const std::uint8_t> content =
        bytes.first(bytes.size() - snapshot_digest_bytes);
    const std::span<const std::uint8_t> stored_digest =
        bytes.last(snapshot_digest_bytes);
    const SnapshotDigest computed_digest = sha256(content);
    if (!std::equal(
            computed_digest.begin(), computed_digest.end(), stored_digest.begin())) {
        fail("SHA-256 integrity check failed");
    }
    const bool is_v1 =
        std::equal(snapshot_v1_magic.begin(), snapshot_v1_magic.end(), bytes.begin());
    const bool is_v2 =
        std::equal(snapshot_v2_magic.begin(), snapshot_v2_magic.end(), bytes.begin());
    const bool is_v3 =
        std::equal(snapshot_v3_magic.begin(), snapshot_v3_magic.end(), bytes.begin());
    const bool is_v4 =
        std::equal(snapshot_v4_magic.begin(), snapshot_v4_magic.end(), bytes.begin());
    const bool is_v5 =
        std::equal(snapshot_v5_magic.begin(), snapshot_v5_magic.end(), bytes.begin());
    const bool is_v6 =
        std::equal(snapshot_v6_magic.begin(), snapshot_v6_magic.end(), bytes.begin());
    const bool is_v7 =
        std::equal(snapshot_v7_magic.begin(), snapshot_v7_magic.end(), bytes.begin());
    const bool is_v8 =
        std::equal(snapshot_v8_magic.begin(), snapshot_v8_magic.end(), bytes.begin());
    if (!is_v1 && !is_v2 && !is_v3 && !is_v4 && !is_v5 && !is_v6 &&
        !is_v7 && !is_v8) {
        fail("magic identifier is invalid");
    }
    const bool has_runtime_state = is_v2 || is_v4 || is_v6 || is_v7 || is_v8;
    const bool has_wall_count = is_v3 || is_v4 || is_v5 || is_v6 || is_v7 || is_v8;
    const bool has_device_state = is_v5 || is_v6 || is_v7 || is_v8;
    const bool has_controller_filter_state = is_v7 || is_v8;
    std::size_t offset = snapshot_v1_magic.size();
    const std::uint32_t format_version = read_u32(bytes, offset);
    const std::uint32_t header_bytes = read_u32(bytes, offset);
    if ((is_v1 && (format_version != snapshot_v1_format_version ||
                   header_bytes != snapshot_v1_header_bytes)) ||
        (is_v2 && (format_version != snapshot_v2_format_version ||
                   header_bytes != snapshot_v2_header_bytes)) ||
        (is_v3 && (format_version != snapshot_v3_format_version ||
                   header_bytes != snapshot_v3_header_bytes)) ||
        (is_v4 && (format_version != snapshot_v4_format_version ||
                   header_bytes != snapshot_v4_header_bytes)) ||
        (is_v5 && (format_version != snapshot_v5_format_version ||
                   header_bytes != snapshot_v5_header_bytes)) ||
        (is_v6 && (format_version != snapshot_v6_format_version ||
                   header_bytes != snapshot_v6_header_bytes)) ||
        (is_v7 && (format_version != snapshot_v7_format_version ||
                   header_bytes != snapshot_v7_header_bytes)) ||
        (is_v8 && (format_version != snapshot_v8_format_version ||
                   header_bytes != snapshot_v8_header_bytes))) {
        fail("format version or header size is unsupported");
    }
    const SnapshotDigest model_digest = read_digest(bytes, offset);
    const SnapshotDigest solver_digest = read_digest(bytes, offset);
    const SnapshotDigest input_digest = read_digest(bytes, offset);
    const double outer_step_s = read_double(bytes, offset);
    const std::uint64_t committed_cycle = read_u64(bytes, offset);
    const std::uint64_t phase_mode_switch_count = read_u64(bytes, offset);
    const std::size_t node_count = read_u32(bytes, offset);
    const std::size_t flow_count = read_u32(bytes, offset);
    const std::size_t wall_count = has_wall_count ? read_u32(bytes, offset) : 0U;
    const std::size_t device_value_count =
        has_device_state ? read_u32(bytes, offset) : 0U;
    const std::size_t input_count = has_runtime_state ? read_u32(bytes, offset) : 0U;
    const std::size_t controller_count =
        has_runtime_state ? read_u32(bytes, offset) : 0U;
    const std::size_t payload_bytes = read_u32(bytes, offset);
    const std::uint32_t reserved = read_u32(bytes, offset);
    if (offset != header_bytes || reserved != 0U) {
        fail("header is not canonical");
    }
    if (model_digest != expected_binding.model_sha256 ||
        solver_digest != expected_binding.solver_sha256 ||
        input_digest != expected_binding.input_program_sha256 ||
        std::bit_cast<std::uint64_t>(outer_step_s) !=
            std::bit_cast<std::uint64_t>(expected_binding.outer_step_s)) {
        fail("model, solver, input program, or step binding does not match");
    }
    if (node_count != expected_node_count || flow_count != expected_flow_count ||
        wall_count != expected_wall_count ||
        device_value_count != expected_device_value_count ||
        (node_count == 0U && flow_count == 0U && wall_count == 0U &&
         device_value_count == 0U) ||
        node_count > maximum_snapshot_nodes ||
        flow_count > maximum_snapshot_flows || wall_count > maximum_snapshot_walls ||
        device_value_count > maximum_snapshot_device_values) {
        fail("state shape does not match the compiled model");
    }
    if (expected_runtime_shape.has_value()) {
        if (!has_runtime_state || input_count != expected_runtime_shape->input_count ||
            controller_count != expected_runtime_shape->controller_count) {
            fail("runtime-program state shape does not match the compiled program");
        }
    } else if (has_runtime_state && !has_device_state &&
               input_count == 0U && controller_count == 0U) {
        fail("v2 runtime-program state shape is invalid");
    }
    if (input_count > maximum_snapshot_inputs ||
        controller_count > maximum_snapshot_controllers) {
        fail("runtime-program state exceeds the supported limits");
    }
    const std::size_t expected_runtime_payload =
        has_runtime_state
            ? 8U + input_count * 33U +
                controller_count *
                    (is_v8 ? 41U + controller_observation_bytes : has_controller_filter_state ? 41U : 32U)
            : 0U;
    const std::size_t expected_payload =
        physical_payload_size(
            node_count, flow_count, wall_count, device_value_count) +
        expected_runtime_payload;
    if (payload_bytes != expected_payload ||
        bytes.size() != header_bytes + payload_bytes + snapshot_digest_bytes) {
        fail("payload size is inconsistent with the state shape");
    }

    RestoredRuntimeSnapshot restored;
    restored.format_version = format_version;
    restored.state.committed_cycle = committed_cycle;
    restored.stepper_state.phase_mode_switch_count = phase_mode_switch_count;
    read_physical_payload(
        bytes,
        offset,
        restored,
        node_count,
        flow_count,
        wall_count,
        device_value_count);
    if (has_runtime_state) {
        RuntimeProgramState runtime_state;
        runtime_state.next_event_index = read_u64(bytes, offset);
        runtime_state.input_latches.resize(input_count);
        runtime_state.controllers.resize(controller_count);
        for (InputLatchRuntimeState& latch : runtime_state.input_latches) {
            latch.value = read_double(bytes, offset);
            latch.sequence = read_u64(bytes, offset);
            const std::uint8_t pending = bytes[offset++];
            if (pending > 1U) {
                fail("input pending flag is invalid");
            }
            latch.pending = pending != 0U;
            latch.pending_value = read_double(bytes, offset);
            latch.pending_sequence = read_u64(bytes, offset);
            if (!std::isfinite(latch.value) ||
                (latch.pending &&
                 (!std::isfinite(latch.pending_value) ||
                  latch.pending_sequence <= latch.sequence)) ||
                (!latch.pending &&
                 (latch.pending_value != 0.0 || latch.pending_sequence != 0U))) {
                fail("input latch payload is invalid or non-canonical");
            }
        }
        for (ControllerRuntimeState& controller : runtime_state.controllers) {
            controller.integral = read_double(bytes, offset);
            controller.held_output = read_double(bytes, offset);
            controller.next_execution_cycle = read_u64(bytes, offset);
            controller.execution_count = read_u64(bytes, offset);
            if (has_controller_filter_state) {
                controller.filtered_measurement =
                    read_double(bytes, offset);
                const std::uint8_t initialized = bytes[offset++];
                if (initialized > 1U) {
                    fail(
                        "controller measurement-filter flag is invalid");
                }
                controller.measurement_filter_initialized =
                    initialized != 0U;
            }
            if (is_v8) {
                for (double& value : controller.observation) {
                    value = read_double(bytes, offset);
                    if (!std::isfinite(value)) fail("controller observation is not finite");
                }
            }
            if (!std::isfinite(controller.integral) ||
                !std::isfinite(controller.held_output) ||
                (controller.measurement_filter_initialized &&
                 !std::isfinite(controller.filtered_measurement)) ||
                (!controller.measurement_filter_initialized &&
                 controller.filtered_measurement != 0.0)) {
                fail("controller payload is not finite");
            }
        }
        restored.runtime_program_state = std::move(runtime_state);
    }
    if (offset != content.size()) {
        fail("payload contains trailing data");
    }
    return restored;
}

}  // namespace pts::runtime
