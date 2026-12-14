#include "pts/model/minimal_compiler.hpp"

#include "model_materialization.hpp"

#include "pts/devices/actuated_valve.hpp"
#include "pts/devices/check_valve.hpp"
#include "pts/devices/centrifugal_pump.hpp"
#include "pts/devices/closed_feedwater_heater.hpp"
#include "pts/devices/condenser_air_removal_device.hpp"
#include "pts/devices/deaerator.hpp"
#include "pts/devices/compressible_gas_compressor.hpp"
#include "pts/devices/compressible_gas_turbine.hpp"
#include "pts/devices/once_through_steam_generator.hpp"
#include "pts/devices/pwr_u_tube_steam_generator.hpp"
#include "pts/devices/shell_and_tube_surface_condenser.hpp"
#include "pts/devices/single_phase_compressible_control_volume.hpp"
#include "pts/devices/single_phase_compressible_flow_connection.hpp"
#include "pts/devices/surge_tank.hpp"
#include "pts/devices/double_inertia_shaft.hpp"
#include "pts/devices/finite_thermal_connection.hpp"
#include "pts/devices/ideal_shaft_connection.hpp"
#include "pts/devices/multi_medium_recuperator.hpp"
#include "pts/devices/moisture_separator_reheater.hpp"
#include "pts/devices/steam_turbine_stage_group.hpp"
#include "pts/devices/thermal_capacitance.hpp"
#include "pts/devices/two_phase_control_volume.hpp"
#include "pts/model/immersed_reboiler_source.hpp"
#include "pts/model/reactor_heat_pipe_source.hpp"
#include "pts/model/electrical_machine_source.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/devices/two_stream_heat_exchanger.hpp"
#include "pts/solver/assembly.hpp"
#include "pts/solver/dof_layout.hpp"
#include "pts/thermo/coolprop_water_steam_backend.hpp"
#include "pts/thermo/helium_xenon_ideal_gas_backend.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"

#include "model_ir_generated.h"

#include <Windows.h>
#include <bcrypt.h>
#include <flatbuffers/flatbuffers.h>
#include <flatbuffers/verifier.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pts::model {
namespace {

using Bytes = std::vector<std::uint8_t>;
using Json = nlohmann::json;

constexpr std::string_view compiler_version = "pts_minimal_model_compiler_0_53_0";
constexpr std::string_view component_library_version = "pts_components_0_53_0";
constexpr std::uint32_t model_ir_version = 55U;
constexpr std::uint32_t open_vessel_model_ir_version = 56U;
constexpr std::uint32_t vessel_heat_contact_model_ir_version = 57U;
constexpr std::uint32_t immersed_reboiler_model_ir_version = 58U;
constexpr std::uint32_t vessel_outlet_pressure_model_ir_version = 59U;
constexpr std::uint32_t pump_curve_model_ir_version = 60U;
constexpr std::uint32_t steam_efficiency_model_ir_version = 61U;
constexpr std::uint32_t reactor_heat_pipe_model_ir_version = 62U;
constexpr std::uint32_t compressible_valve_model_ir_version = 63U;
constexpr std::uint32_t electrical_machine_model_ir_version = 64U;
constexpr std::uint32_t wet_pickup_model_ir_version = 65U;
constexpr std::size_t maximum_package_bytes = 64U * 1024U * 1024U;

std::uint32_t required_model_ir_version(const CompiledNetwork& compiled) {
    auto version = model_ir_version;
    for (const auto& block : compiled.network.equation_blocks) {
        const auto* wet_line = dynamic_cast<const devices::TwoPhaseFlowConnectionEquationBlockDefinition*>(block.get());
        if (wet_line && wet_line->parameters().inlet_vapor_pickup_fraction != 1.0)
            version = std::max(version, wet_pickup_model_ir_version);
        if (dynamic_cast<const devices::ElectricalMachineEquationBlockDefinition*>(block.get()))
            version=std::max(version,electrical_machine_model_ir_version);
        const auto* gas_flow=dynamic_cast<const devices::SinglePhaseCompressibleFlowConnectionEquationBlockDefinition*>(block.get());
        if(gas_flow && gas_flow->parameters().regulating_valve)
            version=std::max(version,compressible_valve_model_ir_version);
        if (dynamic_cast<const devices::ReactorPointKineticsEquationBlockDefinition*>(block.get()) ||
            dynamic_cast<const devices::HeatPipeEquationBlockDefinition*>(block.get()))
            version = std::max(version,reactor_heat_pipe_model_ir_version);
        const auto* steam = dynamic_cast<const devices::SteamTurbineStageGroupEquationBlockDefinition*>(block.get());
        if (steam && (steam->parameters().efficiency_map || steam->parameters().efficiency_includes_wetness))
            version = std::max(version,steam_efficiency_model_ir_version);
        const auto* pump = dynamic_cast<const devices::CentrifugalPumpEquationBlockDefinition*>(block.get());
        if (pump && (pump->parameters().characteristic.mode != devices::PumpCharacteristicMode::design_point ||
            pump->parameters().npsh_reference_speed_rad_s > 0.0))
            version = std::max(version, pump_curve_model_ir_version);
        const auto* thermal = dynamic_cast<const devices::FiniteThermalConnectionEquationBlockDefinition*>(block.get());
        if (thermal && (thermal->parameters().from.port_id=="structure_thermal" || thermal->parameters().to.port_id=="structure_thermal"))
            version=std::max(version,reactor_heat_pipe_model_ir_version);
        if (thermal && thermal->parameters().vessel_contact) version = std::max(version,vessel_heat_contact_model_ir_version);
        if (dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(block.get()))
            version = std::max(version, immersed_reboiler_model_ir_version);
        const auto* vessel = dynamic_cast<const devices::DeaeratorEquationBlockDefinition*>(block.get());
        if (vessel && vessel->parameters().liquid_outlet_elevation_m)
            version = std::max(version, vessel_outlet_pressure_model_ir_version);
        const auto* volume = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(block.get());
        if (block->descriptor().type_id=="single_phase_heat_receiver_v1") version=std::max(version,reactor_heat_pipe_model_ir_version);
        if (volume && volume->parameters().vessel_geometry) version = std::max(version,open_vessel_model_ir_version);
    }
    return version;
}

[[noreturn]] void package_fail(const std::string& message) {
    throw ModelCompileError("model package: " + message);
}

flatbuffers::Offset<ir::TwoPhaseConnectionRegulatingValve> pack_connection_valve(
    flatbuffers::FlatBufferBuilder& builder,
    const devices::ConnectionRegulatingValveParameters& v) {
    std::vector<flatbuffers::Offset<ir::RegulatingValvePoint>> points;
    for(const auto p:v.table) points.push_back(ir::CreateRegulatingValvePoint(builder,p.opening,p.relative_flow_coefficient));
    return ir::CreateTwoPhaseConnectionRegulatingValve(builder,
        static_cast<ir::RegulatingValveCharacteristic>(v.characteristic),
        v.full_open_loss_coefficient,v.leakage_relative_flow_coefficient,v.rangeability,
        builder.CreateVector(points),v.minimum_opening,v.maximum_opening,v.default_opening);
}

Json unpack_connection_valve(const ir::TwoPhaseConnectionRegulatingValve& v) {
    if(!v.characteristic_table()) package_fail("regulating valve has no characteristic table");
    Json result{{"full_open_loss_coefficient",v.full_open_loss_coefficient()},
        {"leakage_relative_flow_coefficient",v.leakage_relative_flow_coefficient()},
        {"minimum_opening",v.minimum_opening()},{"maximum_opening",v.maximum_opening()},
        {"default_opening",v.default_opening()}};
    switch(v.characteristic()) {
        case ir::RegulatingValveCharacteristic::linear: result["characteristic"]="linear"; break;
        case ir::RegulatingValveCharacteristic::equal_percentage:
            result["characteristic"]="equal_percentage";result["rangeability"]=v.rangeability();break;
        case ir::RegulatingValveCharacteristic::tabulated:
            result["characteristic"]="tabulated";result["table"]=Json::array();
            for(const auto* p:*v.characteristic_table()) result["table"].push_back({{"opening",p->opening()},{"relative_flow_coefficient",p->relative_flow_coefficient()}});
            break;
        default: package_fail("unsupported regulating-valve characteristic");
    }
    if(v.characteristic()!=ir::RegulatingValveCharacteristic::tabulated && !v.characteristic_table()->empty())
        package_fail("unexpected regulating-valve characteristic table");
    return result;
}

bool is_supported_carbon_dioxide_backend(
    const std::string_view backend_id) noexcept {
    return backend_id == "coolprop_8_0_0_heos_co2" ||
        backend_id ==
            "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental" ||
        backend_id ==
            "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental";
}

std::uint32_t checked_uint32(const std::size_t value, const std::string_view context) {
    if (value > std::numeric_limits<std::uint32_t>::max()) {
        package_fail(std::string(context) + " exceeds uint32 range");
    }
    return static_cast<std::uint32_t>(value);
}

Bytes bytes_from_string(const std::string& value) {
    return Bytes(value.begin(), value.end());
}

std::string string_from_bytes(const Bytes& value) {
    return std::string(value.begin(), value.end());
}

void append_u16(Bytes& output, const std::uint16_t value) {
    output.push_back(static_cast<std::uint8_t>(value));
    output.push_back(static_cast<std::uint8_t>(value >> 8U));
}

void append_u32(Bytes& output, const std::uint32_t value) {
    for (std::uint32_t shift = 0; shift < 32U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_u64(Bytes& output, const std::uint64_t value) {
    for (std::uint32_t shift = 0; shift < 64U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_bytes(Bytes& output, const std::span<const std::uint8_t> input) {
    output.insert(output.end(), input.begin(), input.end());
}

void append_string(Bytes& output, const std::string& input) {
    output.insert(output.end(), input.begin(), input.end());
}

std::uint16_t read_u16(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 2U) {
        package_fail("truncated uint16 field");
    }
    return static_cast<std::uint16_t>(input[offset]) |
           static_cast<std::uint16_t>(input[offset + 1U] << 8U);
}

std::uint32_t read_u32(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 4U) {
        package_fail("truncated uint32 field");
    }
    std::uint32_t value = 0;
    for (std::size_t index = 0; index < 4U; ++index) {
        value |= static_cast<std::uint32_t>(input[offset + index]) << (8U * index);
    }
    return value;
}

std::uint64_t read_u64(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 8U) {
        package_fail("truncated uint64 field");
    }
    std::uint64_t value = 0;
    for (std::size_t index = 0; index < 8U; ++index) {
        value |= static_cast<std::uint64_t>(input[offset + index]) << (8U * index);
    }
    return value;
}

std::size_t checked_size(const std::uint64_t value, const std::string_view context) {
    if (value > std::numeric_limits<std::size_t>::max()) {
        package_fail(std::string(context) + " exceeds host size range");
    }
    return static_cast<std::size_t>(value);
}

std::uint32_t crc32(const std::span<const std::uint8_t> input) noexcept {
    std::uint32_t crc = 0xffffffffU;
    for (const std::uint8_t byte : input) {
        crc ^= byte;
        for (std::uint32_t bit = 0; bit < 8U; ++bit) {
            const std::uint32_t mask = 0U - (crc & 1U);
            crc = (crc >> 1U) ^ (0xedb88320U & mask);
        }
    }
    return ~crc;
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

std::array<std::uint8_t, 32> sha256(const std::span<const std::uint8_t> input) {
    if (input.size() > std::numeric_limits<ULONG>::max()) {
        package_fail("SHA-256 input is too large");
    }
    AlgorithmHandle algorithm;
    if (!BCRYPT_SUCCESS(BCryptOpenAlgorithmProvider(
            &algorithm.value, BCRYPT_SHA256_ALGORITHM, nullptr, 0))) {
        package_fail("cannot open Windows SHA-256 provider");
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
        package_fail("cannot query Windows SHA-256 object size");
    }
    std::vector<std::uint8_t> object(object_size);
    HashHandle hash;
    if (!BCRYPT_SUCCESS(BCryptCreateHash(
            algorithm.value,
            &hash.value,
            object.data(),
            checked_uint32(object.size(), "SHA-256 object"),
            nullptr,
            0,
            0))) {
        package_fail("cannot create Windows SHA-256 hash");
    }
    if (!BCRYPT_SUCCESS(BCryptHashData(
            hash.value,
            const_cast<PUCHAR>(input.data()),
            static_cast<ULONG>(input.size()),
            0))) {
        package_fail("cannot update Windows SHA-256 hash");
    }
    std::array<std::uint8_t, 32> result{};
    if (!BCRYPT_SUCCESS(BCryptFinishHash(
            hash.value, result.data(), static_cast<ULONG>(result.size()), 0))) {
        package_fail("cannot finish Windows SHA-256 hash");
    }
    return result;
}

std::string hex_sha256(const std::span<const std::uint8_t> input) {
    const auto digest = sha256(input);
    std::ostringstream stream;
    stream << std::hex << std::setfill('0');
    for (const std::uint8_t byte : digest) {
        stream << std::setw(2) << static_cast<unsigned int>(byte);
    }
    return stream.str();
}

std::vector<solver::FlowConnection> connections_of(const CompiledNetwork& compiled) {
    std::vector<solver::FlowConnection> connections;
    connections.reserve(compiled.network.flows.size());
    for (const solver::FlowPathModel& flow : compiled.network.flows) {
        connections.push_back(flow.connection);
    }
    return connections;
}

std::vector<solver::WallConnection> wall_connections_of(
    const CompiledNetwork& compiled) {
    std::vector<solver::WallConnection> connections;
    connections.reserve(compiled.network.heat_walls.size());
    for (const solver::BasicHeatWallModel& wall : compiled.network.heat_walls) {
        connections.push_back(solver::WallConnection{.node = wall.node_index});
    }
    return connections;
}

solver::CscPattern sparse_pattern_of(const CompiledNetwork& compiled) {
    const auto connections = connections_of(compiled);
    const auto wall_connections = wall_connections_of(compiled);
    const solver::DofLayout layout(
        compiled.network.nodes.size(),
        compiled.network.flows.size(),
        compiled.network.heat_walls.size(),
        solver::equation_block_value_count(compiled.network.equation_blocks));
    const std::vector<solver::SparseEntry> additional_entries =
        solver::make_equation_block_sparsity(
            compiled.network.equation_blocks, layout);
    return solver::CscPattern(
        layout, connections, wall_connections, additional_entries);
}

Json vector_json(const std::span<const std::size_t> values) {
    Json result = Json::array();
    for (const std::size_t value : values) {
        result.push_back(value);
    }
    return result;
}

Json make_manifest(const CompiledNetwork& compiled) {
    const solver::CscPattern pattern = sparse_pattern_of(compiled);
    const std::string model_text = compiled.normalized_model.dump();
    const std::string initial_text = compiled.normalized_initial_condition.dump();
    const Bytes model_bytes = bytes_from_string(model_text);
    const Bytes source_bytes = bytes_from_string(model_text + "\n" + initial_text);
    const Json structure = {
        {"pipe_segment_ids", compiled.pipe_segment_ids},
        {"flow_ids", compiled.flow_ids},
        {"wall_ids", compiled.wall_ids},
        {"device_ids", compiled.device_ids},
        {"connection_ids", compiled.connection_ids},
        {"column_offsets", vector_json(pattern.column_offsets())},
        {"row_indices", vector_json(pattern.row_indices())},
    };
    const Bytes structure_bytes = bytes_from_string(structure.dump());
    Json required_features = Json::array({
        "five_equation", "seuif97", "rt_20ms", "fluid_system_identity_v1"});
    if (compiled.network.drift_flux.mode == physics::DriftFluxMode::ishii_harmathy) {
        required_features.push_back("ishii_harmathy_drift_flux");
    }
    if (!compiled.boundary_ports.empty()) {
        required_features.push_back("scheduled_boundary_ports");
    }
    if (!compiled.network.heat_walls.empty()) {
        required_features.push_back("basic_heat_wall");
    }
    if (std::ranges::any_of(
            compiled.network.nodes,
            [](const solver::VolumeNodeModel& node) {
                return node.phase_change_override.has_value();
            })) {
        required_features.push_back("node_phase_change_override");
    }
    if (std::ranges::any_of(
            compiled.network.nodes,
            [](const solver::VolumeNodeModel& node) {
                return node.phase_constraint !=
                    solver::NodePhaseConstraint::automatic;
            })) {
        required_features.push_back("node_phase_constraint");
    }
    std::set<std::string> device_features;
    for (const auto& block : compiled.network.equation_blocks) {
        device_features.insert(block->descriptor().type_id);
    }
    for (const std::string& feature : device_features) {
        required_features.push_back(feature);
    }
    const ModelPackResolution model_packs =
        resolve_compiled_model_packs(compiled);
    return Json{
        {"package_format", 1},
        {"project_id", compiled.model_id},
        {"project_version", "0.1.0"},
        {"platform_api", 1},
        {"compiler_version", compiler_version},
        {"compiled_at_utc", "1970-01-01T00:00:00Z"},
        {"source_schema_version", 1},
        {"model_ir_version", required_model_ir_version(compiled)},
        {"component_library_version", component_library_version},
        {"structure_hash", "sha256:" + hex_sha256(structure_bytes)},
        {"parameter_hash", "sha256:" + hex_sha256(model_bytes)},
        {"source_hash", "sha256:" + hex_sha256(source_bytes)},
        {"pipe_segment_count", compiled.network.nodes.size()},
        {"flow_path_count", compiled.network.flows.size()},
        {"heat_wall_count", compiled.network.heat_walls.size()},
        {"device_block_count", compiled.network.equation_blocks.size()},
        {"state_count", 4U * compiled.network.nodes.size() +
                            compiled.network.flows.size() +
                            compiled.network.heat_walls.size() +
                            pattern.layout().device_value_count()},
        {"equation_count", 4U * compiled.network.nodes.size() +
                               compiled.network.flows.size() +
                               compiled.network.heat_walls.size() +
                               pattern.layout().device_value_count()},
        {"jacobian_nonzeros", pattern.nonzero_count()},
        {"model_packs", make_model_pack_resolution_document(model_packs)},
        {"required_features", std::move(required_features)},
    };
}

Json make_variable_dictionary(const CompiledNetwork& compiled) {
    Json variables = Json::array();
    std::size_t index = 0;
    constexpr std::array<std::pair<std::string_view, std::string_view>, 4> node_fields{{
        {"pressure_pa", "Pa"},
        {"void_fraction", "1"},
        {"vapor_enthalpy_j_kg", "J/kg"},
        {"liquid_enthalpy_j_kg", "J/kg"},
    }};
    for (const std::string& id : compiled.pipe_segment_ids) {
        for (const auto& [quantity, unit] : node_fields) {
            variables.push_back({
                {"index", index++},
                {"stable_id", id + "." + std::string(quantity)},
                {"unit", unit},
            });
        }
    }
    for (const std::string& id : compiled.flow_ids) {
        variables.push_back({
            {"index", index++},
            {"stable_id", id + ".mass_flow_kg_s"},
            {"unit", "kg/s"},
        });
    }
    for (const std::string& id : compiled.wall_ids) {
        variables.push_back({
            {"index", index++},
            {"stable_id", id + ".temperature_k"},
            {"unit", "K"},
        });
    }
    for (std::size_t block = 0U; block < compiled.device_ids.size(); ++block) {
        for (const solver::EquationBlockVariableDefinition& variable :
             compiled.network.equation_blocks[block]->descriptor().variables) {
            variables.push_back({
                {"index", index++},
                {"stable_id", compiled.device_ids[block] + "." + variable.id},
                {"unit", variable.unit},
            });
        }
    }
    return Json{{"schema_version", 1}, {"variables", std::move(variables)}};
}

Json make_component_source_map(const CompiledNetwork& compiled) {
    Json components = Json::array();
    for (std::size_t index = 0; index < compiled.pipe_segment_ids.size(); ++index) {
        components.push_back({
            {"stable_id", compiled.pipe_segment_ids[index]},
            {"source", "model.pipe_segments[" + std::to_string(index) + "]"},
        });
    }
    for (std::size_t index = 0; index < compiled.flow_ids.size(); ++index) {
        components.push_back({
            {"stable_id", compiled.flow_ids[index]},
            {"source", "model.flow_paths[" + std::to_string(index) + "]"},
        });
    }
    for (std::size_t index = 0; index < compiled.wall_ids.size(); ++index) {
        components.push_back({
            {"stable_id", compiled.wall_ids[index]},
            {"source", "model.heat_walls[" + std::to_string(index) + "]"},
        });
    }
    const std::size_t physical_device_count =
        compiled.device_ids.size() - compiled.connection_ids.size();
    for (std::size_t index = 0; index < physical_device_count; ++index) {
        components.push_back({
            {"stable_id", compiled.device_ids[index]},
            {"source", "model.devices[" + std::to_string(index) + "]"},
        });
    }
    for (std::size_t index = 0; index < compiled.connection_ids.size(); ++index) {
        components.push_back({
            {"stable_id", compiled.connection_ids[index]},
            {"source", "model.connections[" + std::to_string(index) + "]"},
        });
    }
    for (std::size_t index = 0; index < compiled.boundary_ports.size(); ++index) {
        components.push_back({
            {"stable_id", compiled.boundary_ports[index].id},
            {"source", "model.boundary_ports[" + std::to_string(index) + "]"},
        });
    }
    return Json{{"schema_version", 1}, {"components", std::move(components)}};
}

std::string checksum_text(const std::map<std::string, Bytes>& entries) {
    std::string result;
    for (const auto& [name, data] : entries) {
        if (name == "checksums.sha256") {
            continue;
        }
        result += hex_sha256(data) + "  " + name + "\n";
    }
    return result;
}

struct ZipRecord {
    std::string name;
    std::span<const std::uint8_t> data;
    std::uint32_t crc{};
    std::uint64_t local_offset{};
};

Bytes write_deterministic_zip64(const std::map<std::string, Bytes>& entries) {
    Bytes output;
    std::vector<ZipRecord> records;
    records.reserve(entries.size());
    for (const auto& [name, data] : entries) {
        if (name.size() > std::numeric_limits<std::uint16_t>::max()) {
            package_fail("ZIP entry name is too long");
        }
        ZipRecord record{
            .name = name,
            .data = data,
            .crc = crc32(data),
            .local_offset = output.size(),
        };
        append_u32(output, 0x04034b50U);
        append_u16(output, 45U);
        append_u16(output, 0x0800U);
        append_u16(output, 0U);
        append_u16(output, 0U);
        append_u16(output, 0x0021U);
        append_u32(output, record.crc);
        append_u32(output, 0xffffffffU);
        append_u32(output, 0xffffffffU);
        append_u16(output, static_cast<std::uint16_t>(name.size()));
        append_u16(output, 20U);
        append_string(output, name);
        append_u16(output, 0x0001U);
        append_u16(output, 16U);
        append_u64(output, data.size());
        append_u64(output, data.size());
        append_bytes(output, data);
        records.push_back(record);
    }

    const std::uint64_t central_offset = output.size();
    for (const ZipRecord& record : records) {
        append_u32(output, 0x02014b50U);
        append_u16(output, 45U);
        append_u16(output, 45U);
        append_u16(output, 0x0800U);
        append_u16(output, 0U);
        append_u16(output, 0U);
        append_u16(output, 0x0021U);
        append_u32(output, record.crc);
        append_u32(output, 0xffffffffU);
        append_u32(output, 0xffffffffU);
        append_u16(output, static_cast<std::uint16_t>(record.name.size()));
        append_u16(output, 28U);
        append_u16(output, 0U);
        append_u16(output, 0U);
        append_u16(output, 0U);
        append_u32(output, 0U);
        append_u32(output, 0xffffffffU);
        append_string(output, record.name);
        append_u16(output, 0x0001U);
        append_u16(output, 24U);
        append_u64(output, record.data.size());
        append_u64(output, record.data.size());
        append_u64(output, record.local_offset);
    }
    const std::uint64_t central_size = output.size() - central_offset;
    const std::uint64_t zip64_eocd_offset = output.size();
    append_u32(output, 0x06064b50U);
    append_u64(output, 44U);
    append_u16(output, 45U);
    append_u16(output, 45U);
    append_u32(output, 0U);
    append_u32(output, 0U);
    append_u64(output, records.size());
    append_u64(output, records.size());
    append_u64(output, central_size);
    append_u64(output, central_offset);
    append_u32(output, 0x07064b50U);
    append_u32(output, 0U);
    append_u64(output, zip64_eocd_offset);
    append_u32(output, 1U);
    append_u32(output, 0x06054b50U);
    append_u16(output, 0U);
    append_u16(output, 0U);
    append_u16(output, 0xffffU);
    append_u16(output, 0xffffU);
    append_u32(output, 0xffffffffU);
    append_u32(output, 0xffffffffU);
    append_u16(output, 0U);
    return output;
}

void validate_entry_name(const std::string& name) {
    if (name.empty() || name.front() == '/' || name.find('\\') != std::string::npos ||
        name.find(':') != std::string::npos) {
        package_fail("unsafe ZIP entry path: " + name);
    }
    std::size_t begin = 0;
    while (begin < name.size()) {
        const std::size_t end = name.find('/', begin);
        const std::string_view part(
            name.data() + begin,
            (end == std::string::npos ? name.size() : end) - begin);
        if (part.empty() || part == "." || part == "..") {
            package_fail("unsafe ZIP entry path: " + name);
        }
        if (end == std::string::npos) {
            break;
        }
        begin = end + 1U;
    }
}

struct Zip64Values {
    std::uint64_t uncompressed_size{};
    std::uint64_t compressed_size{};
    std::uint64_t local_offset{};
};

Zip64Values read_central_zip64_extra(
    const std::span<const std::uint8_t> bytes,
    const std::size_t begin,
    const std::size_t size) {
    if (begin > bytes.size() || size > bytes.size() - begin) {
        package_fail("truncated central-directory extra field");
    }
    std::size_t cursor = begin;
    const std::size_t end = begin + size;
    while (cursor < end) {
        if (end - cursor < 4U) {
            package_fail("truncated ZIP extra header");
        }
        const std::uint16_t id = read_u16(bytes, cursor);
        const std::size_t field_size = read_u16(bytes, cursor + 2U);
        cursor += 4U;
        if (field_size > end - cursor) {
            package_fail("truncated ZIP extra payload");
        }
        if (id == 0x0001U) {
            if (field_size != 24U) {
                package_fail("unexpected ZIP64 central extra size");
            }
            return Zip64Values{
                .uncompressed_size = read_u64(bytes, cursor),
                .compressed_size = read_u64(bytes, cursor + 8U),
                .local_offset = read_u64(bytes, cursor + 16U),
            };
        }
        cursor += field_size;
    }
    package_fail("missing ZIP64 central extra field");
}

std::map<std::string, Bytes> read_deterministic_zip64(
    const std::span<const std::uint8_t> bytes) {
    if (bytes.size() < 98U || bytes.size() > maximum_package_bytes) {
        package_fail("ZIP64 size is outside the supported range");
    }
    const std::size_t eocd_offset = bytes.size() - 22U;
    const std::size_t locator_offset = eocd_offset - 20U;
    if (read_u32(bytes, eocd_offset) != 0x06054b50U ||
        read_u16(bytes, eocd_offset + 20U) != 0U ||
        read_u32(bytes, locator_offset) != 0x07064b50U) {
        package_fail("missing canonical ZIP64 end records");
    }
    const std::size_t zip64_offset =
        checked_size(read_u64(bytes, locator_offset + 8U), "ZIP64 EOCD offset");
    if (zip64_offset > locator_offset || locator_offset - zip64_offset != 56U ||
        read_u32(bytes, zip64_offset) != 0x06064b50U ||
        read_u64(bytes, zip64_offset + 4U) != 44U) {
        package_fail("invalid ZIP64 end record");
    }
    const std::uint64_t count = read_u64(bytes, zip64_offset + 32U);
    if (count != read_u64(bytes, zip64_offset + 24U) || count > 1024U) {
        package_fail("invalid ZIP64 entry count");
    }
    const std::size_t central_size =
        checked_size(read_u64(bytes, zip64_offset + 40U), "central-directory size");
    const std::size_t central_offset =
        checked_size(read_u64(bytes, zip64_offset + 48U), "central-directory offset");
    if (central_offset > zip64_offset || central_size != zip64_offset - central_offset) {
        package_fail("invalid ZIP64 central-directory bounds");
    }

    std::map<std::string, Bytes> entries;
    std::size_t cursor = central_offset;
    for (std::uint64_t entry_index = 0; entry_index < count; ++entry_index) {
        if (cursor > zip64_offset || zip64_offset - cursor < 46U ||
            read_u32(bytes, cursor) != 0x02014b50U) {
            package_fail("invalid central-directory entry");
        }
        if (read_u16(bytes, cursor + 8U) != 0x0800U ||
            read_u16(bytes, cursor + 10U) != 0U ||
            read_u32(bytes, cursor + 20U) != 0xffffffffU ||
            read_u32(bytes, cursor + 24U) != 0xffffffffU ||
            read_u32(bytes, cursor + 42U) != 0xffffffffU) {
            package_fail("ZIP entry is not canonical stored ZIP64");
        }
        const std::size_t name_size = read_u16(bytes, cursor + 28U);
        const std::size_t extra_size = read_u16(bytes, cursor + 30U);
        const std::size_t comment_size = read_u16(bytes, cursor + 32U);
        const std::size_t variable_size = name_size + extra_size + comment_size;
        if (variable_size > zip64_offset - cursor - 46U) {
            package_fail("truncated central-directory variable fields");
        }
        const std::string name(
            reinterpret_cast<const char*>(bytes.data() + cursor + 46U), name_size);
        validate_entry_name(name);
        const Zip64Values zip64 = read_central_zip64_extra(
            bytes, cursor + 46U + name_size, extra_size);
        if (zip64.compressed_size != zip64.uncompressed_size ||
            zip64.uncompressed_size > maximum_package_bytes) {
            package_fail("compressed or oversized ZIP entry is unsupported");
        }
        const std::size_t local_offset =
            checked_size(zip64.local_offset, "local-header offset");
        if (local_offset > central_offset || central_offset - local_offset < 30U ||
            read_u32(bytes, local_offset) != 0x04034b50U ||
            read_u16(bytes, local_offset + 6U) != 0x0800U ||
            read_u16(bytes, local_offset + 8U) != 0U) {
            package_fail("invalid local ZIP64 entry header");
        }
        const std::size_t local_name_size = read_u16(bytes, local_offset + 26U);
        const std::size_t local_extra_size = read_u16(bytes, local_offset + 28U);
        if (local_name_size != name_size ||
            local_name_size + local_extra_size > central_offset - local_offset - 30U) {
            package_fail("local and central ZIP entry headers disagree");
        }
        const std::string local_name(
            reinterpret_cast<const char*>(bytes.data() + local_offset + 30U),
            local_name_size);
        if (local_name != name) {
            package_fail("local and central ZIP entry names disagree");
        }
        const std::size_t data_offset =
            local_offset + 30U + local_name_size + local_extra_size;
        const std::size_t data_size =
            checked_size(zip64.uncompressed_size, "ZIP entry size");
        if (data_offset > central_offset || data_size > central_offset - data_offset) {
            package_fail("truncated ZIP entry payload");
        }
        const std::span<const std::uint8_t> payload = bytes.subspan(data_offset, data_size);
        const std::uint32_t expected_crc = read_u32(bytes, cursor + 16U);
        if (read_u32(bytes, local_offset + 14U) != expected_crc ||
            crc32(payload) != expected_crc) {
            package_fail("ZIP entry CRC mismatch: " + name);
        }
        if (!entries.emplace(name, Bytes(payload.begin(), payload.end())).second) {
            package_fail("duplicate ZIP entry: " + name);
        }
        cursor += 46U + variable_size;
    }
    if (cursor != zip64_offset) {
        package_fail("central-directory size does not match its entries");
    }
    return entries;
}

Json parse_json_entry(const std::map<std::string, Bytes>& entries, const std::string& name) {
    const auto found = entries.find(name);
    if (found == entries.end()) {
        package_fail("missing required entry: " + name);
    }
    try {
        return Json::parse(found->second.begin(), found->second.end());
    } catch (const Json::exception& error) {
        package_fail(name + " is invalid JSON/YAML-subset text: " + error.what());
    }
}

flatbuffers::Offset<ir::TwoSideHeatTransferGeometry>
make_heat_transfer_geometry(
    flatbuffers::FlatBufferBuilder& builder,
    const std::optional<devices::TwoSideHeatTransferGeometry>& geometry) {
    if (!geometry.has_value()) {
        return {};
    }
    return ir::CreateTwoSideHeatTransferGeometry(
        builder,
        geometry->first_side_area_m2,
        geometry->second_side_area_m2,
        geometry->first_side_fouling_resistance_m2_k_w,
        geometry->second_side_fouling_resistance_m2_k_w,
        geometry->wall_thermal_resistance_k_w);
}

Json heat_transfer_geometry_json(
    const ir::TwoSideHeatTransferGeometry* geometry,
    const std::string_view first_side_name,
    const std::string_view second_side_name) {
    if (geometry == nullptr) {
        return nullptr;
    }
    return {
        {"model", "explicit_surface_resistance"},
        {std::string(first_side_name) + "_side_area_m2",
         geometry->first_side_area_m2()},
        {std::string(second_side_name) + "_side_area_m2",
         geometry->second_side_area_m2()},
        {std::string(first_side_name) +
             "_side_fouling_resistance_m2_k_w",
         geometry->first_side_fouling_resistance_m2_k_w()},
        {std::string(second_side_name) +
             "_side_fouling_resistance_m2_k_w",
         geometry->second_side_fouling_resistance_m2_k_w()},
        {"wall_thermal_resistance_k_w",
         geometry->wall_thermal_resistance_k_w()},
    };
}

}  // namespace

std::vector<std::uint8_t> make_model_ir(const CompiledNetwork& compiled) {
    flatbuffers::FlatBufferBuilder builder;
    std::vector<flatbuffers::Offset<ir::FluidSystem>> fluid_system_offsets;
    fluid_system_offsets.reserve(compiled.fluid_systems.size());
    for (const FluidSystemDefinition& system : compiled.fluid_systems) {
        ir::FluidMedium medium = ir::FluidMedium::unspecified;
        flatbuffers::Offset<ir::HeliumXenonIdealGasConfiguration>
            property_configuration{};
        if (system.medium == solver::FluidMedium::water_steam) {
            medium = ir::FluidMedium::water_steam;
            if (!system.property_configuration.empty() ||
                (system.property_backend_id != "seuif97_c_1_2_2" &&
                 system.property_backend_id !=
                     "coolprop_8_0_0_heos_water")) {
                package_fail(
                    "water/steam fluid system has an invalid property binding");
            }
        } else if (system.medium ==
                   solver::FluidMedium::helium_xenon_mixture) {
            medium = ir::FluidMedium::helium_xenon_mixture;
            const Json& configuration = system.property_configuration;
            try {
                property_configuration =
                    ir::CreateHeliumXenonIdealGasConfiguration(
                        builder,
                        configuration.at("helium_mole_fraction").get<double>(),
                        configuration.at("xenon_mole_fraction").get<double>(),
                        configuration.at("reference_temperature_k").get<double>(),
                        configuration.at("reference_pressure_pa").get<double>(),
                        configuration.at("minimum_pressure_pa").get<double>(),
                        configuration.at("maximum_pressure_pa").get<double>(),
                        configuration.at("minimum_temperature_k").get<double>(),
                        configuration.at("maximum_temperature_k").get<double>());
            } catch (const Json::exception& error) {
                package_fail(
                    "helium-xenon fluid-system configuration is incomplete: " +
                    std::string(error.what()));
            }
        } else if (system.medium == solver::FluidMedium::carbon_dioxide) {
            medium = ir::FluidMedium::carbon_dioxide;
            const bool supported_backend =
                is_supported_carbon_dioxide_backend(
                    system.property_backend_id);
            if (!system.property_configuration.empty() ||
                !supported_backend) {
                package_fail(
                    "carbon-dioxide fluid system has an invalid property binding");
            }
        } else {
            package_fail("model IR cannot serialize an unsupported fluid medium");
        }
        fluid_system_offsets.push_back(ir::CreateFluidSystem(
            builder,
            builder.CreateString(system.id),
            medium,
            builder.CreateString(system.property_backend_id),
            property_configuration));
    }
    std::vector<flatbuffers::Offset<ir::Node>> node_offsets;
    node_offsets.reserve(compiled.network.nodes.size());
    std::string_view node_stage = "initial state";
    std::size_t node_index = 0U;
    std::size_t node_id_size = 0U;
    try {
        for (std::size_t index = 0;
             index < compiled.network.nodes.size();
             ++index) {
            node_index = index;
            node_id_size = compiled.pipe_segment_ids.at(index).size();
            const core::NodeState& state = compiled.initial_state.nodes[index];
            node_stage = "initial state";
            const auto initial = ir::CreateNodeState(
                builder,
                state.pressure_pa,
                state.void_fraction,
                state.vapor_enthalpy_j_kg,
                state.liquid_enthalpy_j_kg);
            flatbuffers::Offset<ir::PhaseChangeClosure> node_phase_change{};
            if (compiled.network.nodes[index].phase_change_override.has_value()) {
                node_stage = "phase-change closure";
                const auto& parameters =
                    *compiled.network.nodes[index].phase_change_override;
                node_phase_change = ir::CreatePhaseChangeClosure(
                    builder,
                    parameters.enabled,
                    parameters.evaporation_relaxation_s,
                    parameters.condensation_relaxation_s);
            }
            node_stage = "identifier";
            const auto id = builder.CreateString(compiled.pipe_segment_ids[index]);
            node_stage = "node record";
            node_offsets.push_back(ir::CreateNode(
                builder,
                id,
                compiled.network.nodes[index].volume_m3,
                compiled.network.nodes[index].elevation_m,
                initial,
                node_phase_change,
                builder.CreateString(compiled.node_fluid_system_ids.at(index)),
                compiled.network.nodes[index].phase_constraint ==
                        solver::NodePhaseConstraint::liquid_only
                    ? ir::NodePhaseConstraint::liquid_only
                    : compiled.network.nodes[index].phase_constraint ==
                            solver::NodePhaseConstraint::vapor_only
                        ? ir::NodePhaseConstraint::vapor_only
                        : ir::NodePhaseConstraint::automatic));
        }
    } catch (const std::bad_alloc&) {
        package_fail(
            "allocation failed while serializing model IR node " +
            std::string(node_stage) + " at index " +
            std::to_string(node_index) + " with id length " +
            std::to_string(node_id_size));
    }

    std::vector<flatbuffers::Offset<ir::Flow>> flow_offsets;
    flow_offsets.reserve(compiled.network.flows.size());
    for (std::size_t index = 0; index < compiled.network.flows.size(); ++index) {
        const solver::FlowPathModel& flow = compiled.network.flows[index];
        const auto initial = ir::CreateFlowState(
            builder, compiled.initial_state.flows[index].mass_flow_kg_s);
        const std::string source = compiled.normalized_model.at("flow_paths")
                                       .at(index)
                                       .at("local_loss_source")
                                       .get<std::string>();
        flow_offsets.push_back(ir::CreateFlow(
            builder,
            builder.CreateString(compiled.flow_ids[index]),
            checked_uint32(flow.connection.from_node, "flow from-node index"),
            checked_uint32(flow.connection.to_node, "flow to-node index"),
            flow.geometry.length_m,
            flow.geometry.hydraulic_diameter_m,
            flow.geometry.area_m2,
            flow.geometry.roughness_m,
            flow.geometry.local_loss_coefficient,
            flow.geometry.design_mass_flux_kg_m2_s,
            builder.CreateString(source),
            initial,
            builder.CreateString(compiled.flow_fluid_system_ids.at(index))));
    }

    std::vector<flatbuffers::Offset<ir::BoundaryPort>> boundary_offsets;
    boundary_offsets.reserve(compiled.boundary_ports.size());
    for (const BoundaryPort& port : compiled.boundary_ports) {
        boundary_offsets.push_back(ir::CreateBoundaryPort(
            builder,
            builder.CreateString(port.id),
            port.kind == BoundaryPortKind::prescribed_flow_state
                ? ir::BoundaryPortKind::prescribed_flow_state
                : ir::BoundaryPortKind::prescribed_state,
            checked_uint32(port.node_index, "boundary node index"),
            port.flow_index.has_value()
                ? static_cast<std::int32_t>(*port.flow_index)
                : -1));
    }

    std::vector<flatbuffers::Offset<ir::HeatWall>> wall_offsets;
    wall_offsets.reserve(compiled.network.heat_walls.size());
    for (std::size_t index = 0; index < compiled.network.heat_walls.size(); ++index) {
        const solver::BasicHeatWallModel& wall = compiled.network.heat_walls[index];
        const auto initial = ir::CreateWallState(
            builder, compiled.initial_state.walls[index].temperature_k);
        wall_offsets.push_back(ir::CreateHeatWall(
            builder,
            builder.CreateString(compiled.wall_ids[index]),
            checked_uint32(wall.node_index, "heat-wall node index"),
            wall.parameters.heat_capacity_j_k,
            wall.parameters.vapor_conductance_w_k,
            wall.parameters.liquid_conductance_w_k,
            initial));
    }

    if (compiled.device_ids.size() != compiled.network.equation_blocks.size() ||
        compiled.device_fluid_system_ids.size() != compiled.device_ids.size() ||
        compiled.node_fluid_system_ids.size() != compiled.network.nodes.size() ||
        compiled.flow_fluid_system_ids.size() != compiled.network.flows.size() ||
        compiled.connection_fluid_system_ids.size() !=
            compiled.connection_ids.size() ||
        compiled.connection_ids.size() > compiled.device_ids.size() ||
        compiled.initial_state.device_values.size() !=
            solver::equation_block_value_count(
                compiled.network.equation_blocks)) {
        package_fail("device IDs, definitions, and initial values are not aligned");
    }
    const std::size_t physical_device_count =
        compiled.device_ids.size() - compiled.connection_ids.size();
    std::vector<flatbuffers::Offset<ir::ActuatedRegulatingValve>>
        actuated_valve_offsets;
    actuated_valve_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::CheckValve>> check_valve_offsets;
    check_valve_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::DoubleInertiaTorsionalShaft>>
        shaft_offsets;
    shaft_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::IdealShaftConnection>>
        shaft_connection_offsets;
    shaft_connection_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::PointKineticsReactor>> reactor_offsets;
    std::vector<flatbuffers::Offset<ir::HeatPipe>> heat_pipe_offsets;
    std::vector<flatbuffers::Offset<ir::ElectricalMachine>> electrical_machine_offsets;
    std::vector<flatbuffers::Offset<ir::ImmersedReboiler>> reboiler_offsets;
    std::vector<flatbuffers::Offset<ir::TwoPhaseControlVolume>>
        control_volume_offsets;
    control_volume_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<
        ir::SinglePhaseCompressibleControlVolume>>
        compressible_control_volume_offsets;
    compressible_control_volume_offsets.reserve(
        compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::SurgeTank>>
        surge_tank_offsets;
    surge_tank_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::Deaerator>> deaerator_offsets;
    deaerator_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::TwoPhaseFlowConnection>>
        fluid_connection_offsets;
    fluid_connection_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<
        ir::SinglePhaseCompressibleFlowConnection>>
        compressible_flow_connection_offsets;
    compressible_flow_connection_offsets.reserve(
        compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::ThermalCapacitance>>
        thermal_capacitance_offsets;
    thermal_capacitance_offsets.reserve(compiled.network.equation_blocks.size());
    std::vector<flatbuffers::Offset<ir::FiniteThermalConnection>>
        thermal_connection_offsets;
    thermal_connection_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::SteamTurbineStageGroup>>
        steam_turbine_offsets;
    steam_turbine_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::MoistureSeparatorReheater>>
        moisture_separator_reheater_offsets;
    moisture_separator_reheater_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::ClosedFeedwaterHeater>>
        closed_feedwater_heater_offsets;
    closed_feedwater_heater_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::CentrifugalPump>>
        centrifugal_pump_offsets;
    centrifugal_pump_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::CompressibleGasCompressor>>
        compressible_gas_compressor_offsets;
    compressible_gas_compressor_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::CompressibleGasTurbine>>
        compressible_gas_turbine_offsets;
    compressible_gas_turbine_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::TwoStreamHeatExchanger>>
        heat_exchanger_offsets;
    heat_exchanger_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::MultiMediumRecuperator>>
        multi_medium_recuperator_offsets;
    multi_medium_recuperator_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::OnceThroughSteamGenerator>>
        once_through_steam_generator_offsets;
    once_through_steam_generator_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::ShellAndTubeSurfaceCondenser>>
        condenser_offsets;
    condenser_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::CondenserAirRemovalDevice>>
        condenser_air_removal_offsets;
    condenser_air_removal_offsets.reserve(compiled.connection_ids.size());
    std::vector<flatbuffers::Offset<ir::PwrUTubeSteamGenerator>>
        steam_generator_offsets;
    steam_generator_offsets.reserve(compiled.connection_ids.size());
    const auto make_phase_change_correlation = [&builder] (
        const std::optional<physics::PhaseChangeHeatTransferParameters>&
            correlation) {
        if (!correlation.has_value()) {
            return flatbuffers::Offset<
                ir::PhaseChangeHeatTransferCorrelation>{};
        }
        const auto& value = *correlation;
        return ir::CreatePhaseChangeHeatTransferCorrelation(
            builder,
            value.model == physics::PhaseChangeHeatTransferModel::
                    rohsenow_nucleate_boiling
                ? ir::PhaseChangeHeatTransferModel::
                    rohsenow_nucleate_boiling
                : ir::PhaseChangeHeatTransferModel::
                    nusselt_film_condensation,
            value.reference_pressure_pa,
            value.reference_wall_temperature_k,
            value.boiling_prandtl_exponent,
            value.minimum_temperature_difference_k,
            value.minimum_multiplier,
            value.maximum_multiplier);
    };
    const auto make_single_phase_correlation = [&builder] (
        const std::optional<devices::HeatExchangerSideCorrelation>&
            correlation) {
        if (!correlation.has_value()) {
            return flatbuffers::Offset<ir::RecuperatorSideCorrelation>{};
        }
        const auto& value = *correlation;
        return ir::CreateRecuperatorSideCorrelation(
            builder,
            value.reference_pressure_pa,
            value.reference_temperature_k,
            value.heat_transfer_mass_flow_exponent,
            value.heat_transfer_temperature_exponent,
            value.heat_transfer_pressure_exponent,
            value.pressure_drop_mass_flow_exponent,
            value.pressure_drop_temperature_exponent,
            value.pressure_drop_pressure_exponent,
            value.heat_transfer_model == physics::
                    SinglePhaseHeatTransferModel::reynolds_prandtl
                ? ir::SinglePhaseHeatTransferModel::reynolds_prandtl
                : ir::SinglePhaseHeatTransferModel::design_point_power_law,
            value.flow_area_m2,
            value.hydraulic_diameter_m,
            value.minimum_heat_transfer_multiplier,
            value.maximum_heat_transfer_multiplier);
    };
    std::size_t device_value_begin = 0U;
    for (std::size_t index = 0;
         index < compiled.network.equation_blocks.size(); ++index) {
        const auto* valve_definition = dynamic_cast<
            const devices::ActuatedValveEquationBlockDefinition*>(
                compiled.network.equation_blocks[index].get());
        if (valve_definition != nullptr) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::ActuatedValveParameters& parameters =
                valve_definition->parameters();
            std::vector<flatbuffers::Offset<ir::RegulatingValvePoint>> point_offsets;
            point_offsets.reserve(parameters.table.size());
            for (const physics::RegulatingValvePoint point : parameters.table) {
                point_offsets.push_back(ir::CreateRegulatingValvePoint(
                    builder, point.opening, point.relative_flow_coefficient));
            }
            ir::RegulatingValveCharacteristic characteristic =
                ir::RegulatingValveCharacteristic::linear;
            if (parameters.characteristic ==
                physics::RegulatingValveCharacteristic::equal_percentage) {
                characteristic =
                    ir::RegulatingValveCharacteristic::equal_percentage;
            } else if (parameters.characteristic ==
                       physics::RegulatingValveCharacteristic::tabulated) {
                characteristic = ir::RegulatingValveCharacteristic::tabulated;
            }
            actuated_valve_offsets.push_back(ir::CreateActuatedRegulatingValve(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                checked_uint32(parameters.flow_index, "device flow index"),
                parameters.actuator_time_constant_s,
                parameters.maximum_opening_rate_per_s,
                parameters.minimum_opening,
                parameters.maximum_opening,
                characteristic,
                parameters.full_open_loss_coefficient,
                parameters.leakage_relative_flow_coefficient,
                parameters.rangeability,
                builder.CreateVector(point_offsets),
                compiled.initial_state.device_values[device_value_begin]));
        } else if (const auto* check_valve_definition = dynamic_cast<
                       const devices::CheckValveEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::CheckValveParameters& parameters =
                check_valve_definition->parameters();
            check_valve_offsets.push_back(ir::CreateCheckValve(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                checked_uint32(parameters.flow_index, "device flow index"),
                parameters.open_loss_coefficient,
                parameters.closed_leakage_relative_flow_coefficient,
                parameters.opening_differential_pressure_pa,
                parameters.closing_differential_pressure_pa,
                compiled.initial_state.device_values[device_value_begin] == 1.0,
                compiled.initial_state.device_values[device_value_begin + 1U],
                parameters.flow_area_m2,
                parameters.closure_reverse_velocity_m_s,
                parameters.water_hammer_wave_speed_m_s,
                parameters.water_hammer_decay_time_s,
                parameters.maximum_water_hammer_pressure_pa,
                compiled.initial_state.device_values[device_value_begin + 2U]));
        } else if (const auto* shaft_definition = dynamic_cast<
                       const devices::DoubleInertiaShaftEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::DoubleInertiaShaftParameters& parameters =
                shaft_definition->parameters();
            std::vector<flatbuffers::Offset<flatbuffers::String>>
                driver_shaft_port_ids;
            driver_shaft_port_ids.reserve(
                parameters.driver_shaft_port_ids.size());
            for (const std::string& port_id :
                 parameters.driver_shaft_port_ids) {
                driver_shaft_port_ids.push_back(
                    builder.CreateString(port_id));
            }
            std::vector<flatbuffers::Offset<flatbuffers::String>>
                load_shaft_port_ids;
            load_shaft_port_ids.reserve(parameters.load_shaft_port_ids.size());
            for (const std::string& port_id : parameters.load_shaft_port_ids) {
                load_shaft_port_ids.push_back(builder.CreateString(port_id));
            }
            shaft_offsets.push_back(ir::CreateDoubleInertiaTorsionalShaft(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                parameters.driver_inertia_kg_m2,
                parameters.load_inertia_kg_m2,
                parameters.torsional_stiffness_nm_rad,
                parameters.torsional_damping_nm_s_rad,
                parameters.minimum_speed_rad_s,
                parameters.maximum_speed_rad_s,
                parameters.maximum_relative_angle_rad,
                parameters.maximum_torque_nm,
                 parameters.nominal_speed_rad_s,
                 compiled.initial_state.device_values[device_value_begin],
                 compiled.initial_state.device_values[device_value_begin + 1U],
                 compiled.initial_state.device_values[device_value_begin + 2U],
                 parameters.maximum_brake_torque_nm,
                 parameters.brake_engagement_speed_rad_s,
                 compiled.initial_state.device_values[device_value_begin + 3U],
                 compiled.initial_state.device_values[device_value_begin + 4U],
                 compiled.initial_state.device_values[device_value_begin + 5U],
                 compiled.initial_state.device_values[device_value_begin + 6U],
                 builder.CreateVector(driver_shaft_port_ids),
                 builder.CreateVector(load_shaft_port_ids),
                 parameters.resistive_generator ? ir::CreateResistiveGenerator(builder,
                    parameters.resistive_generator->emf_constant_v_s_rad,parameters.resistive_generator->internal_resistance_ohm,
                    parameters.resistive_generator->load_resistance_ohm,parameters.resistive_generator->minimum_load_resistance_ohm,
                    parameters.resistive_generator->maximum_load_resistance_ohm) : flatbuffers::Offset<ir::ResistiveGenerator>{}));
        } else if (const auto* machine = dynamic_cast<const devices::ElectricalMachineEquationBlockDefinition*>(compiled.network.equation_blocks[index].get())) {
            if(index>=physical_device_count) package_fail("electrical machine must precede connections");
            const auto& p=machine->parameters();
            electrical_machine_offsets.push_back(ir::CreateElectricalMachine(builder,builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index,"electrical machine block"),p.kind==devices::ElectricalMachineKind::generator,
                p.emf_constant_v_s_rad,p.internal_resistance_ohm,p.maximum_speed_rad_s,p.nominal_speed_rad_s,p.maximum_torque_nm,
                p.default_torque_nm,p.load_resistance_ohm,p.minimum_load_resistance_ohm,p.maximum_load_resistance_ohm,
                compiled.initial_state.device_values[device_value_begin]*60./(2.*3.14159265358979323846)));
        } else if (const auto* reactor = dynamic_cast<const devices::ReactorPointKineticsEquationBlockDefinition*>(compiled.network.equation_blocks[index].get())) {
            if(index>=physical_device_count) package_fail("physical reactor must precede connections");
            const auto& p=reactor->parameters();const auto& q=p.physics;
            reactor_offsets.push_back(ir::CreatePointKineticsReactor(builder,builder.CreateString(compiled.device_ids[index]),checked_uint32(index,"reactor block"),
                builder.CreateVector(q.delayed_neutron_fractions.data(),6),builder.CreateVector(q.delayed_neutron_decay_constants_per_s.data(),6),
                q.prompt_generation_time_s,q.fuel_heat_capacity_j_k,q.structure_heat_capacity_j_k,q.fuel_to_structure_conductance_w_k,
                q.fuel_feedback_pcm_per_k,q.structure_feedback_pcm_per_k,q.reference_fuel_temperature_k,q.reference_structure_temperature_k,
                q.decay_heat_fraction,q.decay_heat_time_constant_s,p.nominal_power_w,p.maximum_power_w,p.minimum_temperature_k,p.maximum_temperature_k,
                p.minimum_external_reactivity_pcm,p.maximum_external_reactivity_pcm,builder.CreateVector(compiled.initial_state.device_values.data()+device_value_begin,12)));
        } else if (const auto* pipe = dynamic_cast<const devices::HeatPipeEquationBlockDefinition*>(compiled.network.equation_blocks[index].get())) {
            if(index>=physical_device_count) package_fail("physical heat pipe must precede connections");
            const auto& p=pipe->parameters();const auto& q=p.physics;
            heat_pipe_offsets.push_back(ir::CreateHeatPipe(builder,builder.CreateString(compiled.device_ids[index]),checked_uint32(index,"heat-pipe block"),
                checked_uint32(q.pipe_count,"heat-pipe count"),q.evaporator_heat_capacity_per_pipe_j_k,q.condenser_heat_capacity_per_pipe_j_k,
                q.axial_conductance_per_pipe_w_k,q.transport_capacity_per_pipe_w,p.minimum_temperature_k,p.maximum_temperature_k,p.nominal_temperature_k,
                builder.CreateVector(compiled.initial_state.device_values.data()+device_value_begin,3)));
        } else if (const auto* reboiler = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(
                       compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) package_fail("physical device blocks must precede connections");
            const auto& p=reboiler->parameters();
            const auto side=[&](const devices::ImmersedReboilerSideParameters& s) {
                const auto& closure=compiled.network.phase_change;
                if(s.phase_change.enabled!=closure.enabled ||
                   s.phase_change.evaporation_relaxation_s!=closure.evaporation_relaxation_s ||
                   s.phase_change.condensation_relaxation_s!=closure.condensation_relaxation_s ||
                   s.interfacial_heat.coefficient_w_m3_k!=compiled.network.interfacial_heat.coefficient_w_m3_k)
                    package_fail("immersed reboiler side closures must match model closures for serialization");
                return ir::CreateReboilerSide(builder,builder.CreateString(s.fluid_system_id),s.volume_m3,s.elevation_m,s.height_m,
                    s.inlet.center_height_m,s.inlet.diameter_m,s.outlet.center_height_m,s.outlet.diameter_m,
                    s.lower_heat_transfer_height_m,s.upper_heat_transfer_height_m,s.vapor_conductance_w_k,s.liquid_conductance_w_k);
            };
            const auto hot=side(p.hot),cold=side(p.cold);
            reboiler_offsets.push_back(ir::CreateImmersedReboiler(builder,builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index,"device block index"),hot,cold,p.wall_heat_capacity_j_k,p.minimum_wall_temperature_k,
                p.maximum_wall_temperature_k,p.nominal_wall_temperature_k,p.maximum_heat_flow_w,
                builder.CreateVector(compiled.initial_state.device_values.data()+device_value_begin,13)));
        } else if (const auto* volume_definition = dynamic_cast<
                       const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::TwoPhaseControlVolumeParameters& parameters =
                volume_definition->parameters();
            // This closure is serialized once at model level and inherited
            // on load. Reject programmatic per-device values that would be lost.
            if (parameters.interfacial_heat.coefficient_w_m3_k !=
                compiled.network.interfacial_heat.coefficient_w_m3_k) {
                package_fail("two-phase control-volume interfacial heat must "
                             "match model closures for serialization");
            }
            std::vector<flatbuffers::Offset<flatbuffers::String>> port_ids;
            port_ids.reserve(parameters.fluid_port_ids.size());
            for (const std::string& port_id : parameters.fluid_port_ids) {
                port_ids.push_back(builder.CreateString(port_id));
            }
            flatbuffers::Offset<ir::TwoPhaseVesselGeometry> vessel_geometry;
            if (parameters.vessel_geometry) {
                std::vector<flatbuffers::Offset<ir::OpenVesselNozzle>> nozzles;
                for (const auto& nozzle : parameters.vessel_geometry->nozzles) {
                    nozzles.push_back(ir::CreateOpenVesselNozzle(builder,
                        builder.CreateString(nozzle.id), nozzle.center_height_m, nozzle.diameter_m));
                }
                vessel_geometry = ir::CreateTwoPhaseVesselGeometry(builder,
                    parameters.vessel_geometry->height_m, builder.CreateVector(nozzles));
            }
            control_volume_offsets.push_back(ir::CreateTwoPhaseControlVolume(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                parameters.volume_m3,
                parameters.elevation_m,
                builder.CreateVector(port_ids),
                compiled.initial_state.device_values[device_value_begin],
                compiled.initial_state.device_values[device_value_begin + 1U],
                compiled.initial_state.device_values[device_value_begin + 2U],
                compiled.initial_state.device_values[device_value_begin + 3U],
                builder.CreateString(
                    compiled.device_fluid_system_ids.at(index)), vessel_geometry));
        } else if (const auto* compressible_volume_definition = dynamic_cast<
                       const devices::
                           SinglePhaseCompressibleControlVolumeEquationBlockDefinition*>(
                               compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::SinglePhaseCompressibleControlVolumeParameters&
                parameters = compressible_volume_definition->parameters();
            if (parameters.property_backend == nullptr) {
                package_fail(
                    "single-phase compressible control volume has an "
                    "invalid property backend");
            }
            std::vector<flatbuffers::Offset<flatbuffers::String>> port_ids;
            port_ids.reserve(parameters.fluid_port_ids.size());
            for (const std::string& port_id : parameters.fluid_port_ids) {
                port_ids.push_back(builder.CreateString(port_id));
            }
            ir::FluidMedium medium = ir::FluidMedium::unspecified;
            ir::FluidPhaseCapability phase =
                ir::FluidPhaseCapability::none;
            flatbuffers::Offset<ir::HeliumXenonIdealGasConfiguration>
                property_configuration{};
            if (const auto* backend = dynamic_cast<const thermo::
                    HeliumXenonIdealGasBackend*>(
                        parameters.property_backend.get());
                backend != nullptr &&
                parameters.fluid_medium ==
                    solver::FluidMedium::helium_xenon_mixture &&
                parameters.fluid_phase_capability ==
                    solver::FluidPhaseCapability::gas) {
                medium = ir::FluidMedium::helium_xenon_mixture;
                phase = ir::FluidPhaseCapability::gas;
                const auto& configuration = backend->configuration();
                property_configuration =
                    ir::CreateHeliumXenonIdealGasConfiguration(
                        builder,
                        configuration.helium_mole_fraction,
                        configuration.xenon_mole_fraction,
                        configuration.reference_temperature_k,
                        configuration.reference_pressure_pa,
                        configuration.minimum_pressure_pa,
                        configuration.maximum_pressure_pa,
                        configuration.minimum_temperature_k,
                        configuration.maximum_temperature_k);
            } else if (is_supported_carbon_dioxide_backend(
                           parameters.property_backend->id()) &&
                       parameters.fluid_medium ==
                           solver::FluidMedium::carbon_dioxide &&
                       (parameters.fluid_phase_capability ==
                            solver::FluidPhaseCapability::gas ||
                        parameters.fluid_phase_capability ==
                            solver::FluidPhaseCapability::supercritical ||
                        parameters.fluid_phase_capability ==
                            solver::FluidPhaseCapability::gas_supercritical)) {
                medium = ir::FluidMedium::carbon_dioxide;
                phase = static_cast<ir::FluidPhaseCapability>(
                    static_cast<unsigned char>(
                        parameters.fluid_phase_capability));
            } else {
                package_fail(
                    "single-phase compressible control volume has an "
                    "unsupported medium, phase, or property backend");
            }
            compressible_control_volume_offsets.push_back(
                ir::CreateSinglePhaseCompressibleControlVolume(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "device block index"),
                    parameters.volume_m3,
                    parameters.elevation_m,
                    builder.CreateVector(port_ids),
                    medium,
                    phase,
                    builder.CreateString(parameters.property_backend->id()),
                    property_configuration,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[
                        device_value_begin + 1U],
                    builder.CreateString(
                        compiled.device_fluid_system_ids.at(index)),
                    builder.CreateString(parameters.component_type_id),
                    parameters.input_heat_efficiency,
                    parameters.maximum_input_power_w,
                    parameters.structure_heat_capacity_j_k,
                    parameters.structure_to_fluid_conductance_w_k,
                    parameters.minimum_structure_temperature_k,
                    parameters.maximum_structure_temperature_k,
                    parameters.nominal_structure_temperature_k,
                    devices::electric_heater_has_independent_structure(
                        parameters)
                        ? compiled.initial_state.device_values[
                              device_value_begin + 2U]
                        : 0.0,
                    parameters.design_mass_flow_kg_s,
                    make_single_phase_correlation(
                        parameters.structure_to_fluid_correlation)));
        } else if (const auto* tank_definition = dynamic_cast<
                       const devices::SurgeTankEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::SurgeTankParameters& parameters =
                tank_definition->parameters();
            std::vector<flatbuffers::Offset<ir::SurgeTankFluidPort>>
                port_offsets;
            port_offsets.reserve(parameters.fluid_ports.size());
            for (const devices::SurgeTankFluidPortParameters& port :
                 parameters.fluid_ports) {
                port_offsets.push_back(ir::CreateSurgeTankFluidPort(
                    builder,
                    builder.CreateString(port.id),
                    port.elevation_m));
            }
            if (parameters.phase_property_backend == nullptr) {
                package_fail(
                    "surge tank is missing its water property backend");
            }
            const double initial_liquid_temperature_k =
                parameters.phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[
                        device_value_begin + 2U]}).temperature_k;
            surge_tank_offsets.push_back(ir::CreateSurgeTank(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                parameters.total_volume_m3,
                parameters.cross_section_area_m2,
                parameters.bottom_elevation_m,
                parameters.minimum_liquid_level_m,
                parameters.maximum_liquid_level_m,
                parameters.nominal_liquid_level_m,
                parameters.reference_cover_gas_pressure_pa,
                parameters.cover_gas_polytropic_exponent,
                parameters.minimum_cover_gas_pressure_pa,
                parameters.maximum_cover_gas_pressure_pa,
                parameters.minimum_liquid_temperature_k,
                parameters.maximum_liquid_temperature_k,
                parameters.nominal_liquid_temperature_k,
                parameters.maximum_liquid_mass_flow_kg_s,
                builder.CreateVector(port_offsets),
                compiled.initial_state.device_values[device_value_begin],
                compiled.initial_state.device_values[device_value_begin + 1U],
                initial_liquid_temperature_k,
                builder.CreateString(
                    compiled.device_fluid_system_ids.at(index))));
        } else if (const auto* deaerator_definition = dynamic_cast<
                       const devices::DeaeratorEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::DeaeratorParameters& parameters =
                deaerator_definition->parameters();
            const double initial_level =
                compiled.initial_state.device_values[device_value_begin + 1U];
            const double initial_level_fraction =
                (initial_level - parameters.minimum_liquid_level_m) /
                (parameters.maximum_liquid_level_m -
                 parameters.minimum_liquid_level_m);
            deaerator_offsets.push_back(ir::CreateDeaerator(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "device block index"),
                builder.CreateString(
                    compiled.device_fluid_system_ids.at(index)),
                parameters.total_volume_m3,
                parameters.cross_section_area_m2,
                parameters.minimum_liquid_level_m,
                parameters.maximum_liquid_level_m,
                parameters.nominal_liquid_level_m,
                parameters.minimum_pressure_pa,
                parameters.maximum_pressure_pa,
                parameters.nominal_pressure_pa,
                parameters.liquid_subcooling_k,
                parameters.phase_equilibration_time_s,
                parameters.direct_contact_conductance_w_k,
                parameters.maximum_total_mass_flow_kg_s,
                compiled.initial_state.device_values[device_value_begin],
                initial_level_fraction,
                parameters.application == devices::
                    TwoPhaseVesselApplication::drain_flash_separation,
                parameters.liquid_outlet_elevation_m.has_value(),
                parameters.liquid_outlet_elevation_m.value_or(0.0)));
        } else if (const auto* thermal_definition = dynamic_cast<
                       const devices::ThermalCapacitanceEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index >= physical_device_count) {
                package_fail("physical device blocks must precede connections");
            }
            const devices::ThermalCapacitanceParameters& parameters =
                thermal_definition->parameters();
            std::vector<flatbuffers::Offset<flatbuffers::String>> port_ids;
            port_ids.reserve(parameters.thermal_port_ids.size());
            for (const std::string& port_id : parameters.thermal_port_ids) {
                port_ids.push_back(builder.CreateString(port_id));
            }
            thermal_capacitance_offsets.push_back(
                ir::CreateThermalCapacitance(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "device block index"),
                    parameters.heat_capacity_j_k,
                    parameters.minimum_temperature_k,
                    parameters.maximum_temperature_k,
                    parameters.nominal_temperature_k,
                    builder.CreateVector(port_ids),
                    compiled.initial_state.device_values[device_value_begin]));
        } else if (const auto* connection_definition = dynamic_cast<
                       const devices::IdealShaftConnectionEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::IdealShaftConnectionParameters& parameters =
                connection_definition->parameters();
            shaft_connection_offsets.push_back(ir::CreateIdealShaftConnection(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "connection block index"),
                builder.CreateString(parameters.from_device_id),
                builder.CreateString(parameters.from_port_id),
                builder.CreateString(parameters.to_device_id),
                builder.CreateString(parameters.to_port_id),
                parameters.maximum_torque_nm,
                parameters.nominal_speed_rad_s,
                compiled.initial_state.device_values[device_value_begin]));
        } else if (const auto* fluid_definition = dynamic_cast<
                       const devices::TwoPhaseFlowConnectionEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::TwoPhaseFlowConnectionParameters& parameters =
                fluid_definition->parameters();
            const auto expected_nozzle = [&](const devices::TwoPhaseFluidEndpoint& endpoint)
                -> std::optional<physics::VesselPortGeometry> {
                if (endpoint.kind != devices::TwoPhaseFluidEndpointKind::equation_block) return std::nullopt;
                const auto found = std::ranges::find(compiled.device_ids, endpoint.component_id);
                if (found == compiled.device_ids.end()) package_fail("connection nozzle references an unknown device");
                const auto block = static_cast<std::size_t>(found - compiled.device_ids.begin());
                const auto* reboiler = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
                if (reboiler) return reboiler->nozzle_geometry(endpoint.port_id);
                const auto* volume = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
                return volume ? devices::vessel_nozzle_geometry(volume->parameters(), endpoint.port_id) : std::nullopt;
            };
            if (parameters.from_vessel_port != expected_nozzle(parameters.from) ||
                parameters.to_vessel_port != expected_nozzle(parameters.to)) {
                package_fail("connection nozzle geometry must match its vessel definition for serialization");
            }
            const auto make_endpoint = [&](
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            const std::string source =
                compiled.normalized_model.at("connections")
                    .at(index - physical_device_count)
                    .at("local_loss_source")
                    .get<std::string>();
            flatbuffers::Offset<ir::TwoPhaseConnectionRegulatingValve>
                regulating_valve_offset{};
            if (parameters.regulating_valve.has_value()) {
                const auto& valve = *parameters.regulating_valve;
                std::vector<flatbuffers::Offset<ir::RegulatingValvePoint>>
                    point_offsets;
                point_offsets.reserve(valve.table.size());
                for (const physics::RegulatingValvePoint point : valve.table) {
                    point_offsets.push_back(ir::CreateRegulatingValvePoint(
                        builder, point.opening,
                        point.relative_flow_coefficient));
                }
                ir::RegulatingValveCharacteristic characteristic =
                    ir::RegulatingValveCharacteristic::linear;
                if (valve.characteristic == physics::
                        RegulatingValveCharacteristic::equal_percentage) {
                    characteristic = ir::RegulatingValveCharacteristic::
                        equal_percentage;
                } else if (valve.characteristic == physics::
                               RegulatingValveCharacteristic::tabulated) {
                    characteristic =
                        ir::RegulatingValveCharacteristic::tabulated;
                }
                regulating_valve_offset =
                    ir::CreateTwoPhaseConnectionRegulatingValve(
                        builder,
                        characteristic,
                        valve.full_open_loss_coefficient,
                        valve.leakage_relative_flow_coefficient,
                        valve.rangeability,
                        builder.CreateVector(point_offsets),
                        valve.minimum_opening,
                        valve.maximum_opening,
                        valve.default_opening);
            }
            fluid_connection_offsets.push_back(ir::CreateTwoPhaseFlowConnection(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "connection block index"),
                make_endpoint(parameters.from),
                make_endpoint(parameters.to),
                parameters.geometry.length_m,
                parameters.geometry.hydraulic_diameter_m,
                parameters.geometry.area_m2,
                parameters.geometry.roughness_m,
                parameters.geometry.local_loss_coefficient,
                parameters.geometry.design_mass_flux_kg_m2_s,
                builder.CreateString(source),
                compiled.initial_state.device_values[device_value_begin],
                builder.CreateString(compiled.connection_fluid_system_ids.at(
                    index - physical_device_count)),
                regulating_valve_offset, parameters.inlet_vapor_pickup_fraction));
        } else if (const auto* compressible_flow_definition = dynamic_cast<
                       const devices::
                           SinglePhaseCompressibleFlowConnectionEquationBlockDefinition*>(
                               compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::SinglePhaseCompressibleFlowConnectionParameters&
                parameters = compressible_flow_definition->parameters();
            const auto make_endpoint = [&] (
                const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
                ir::FluidMedium medium = ir::FluidMedium::unspecified;
                ir::FluidPhaseCapability phase = ir::FluidPhaseCapability::none;
                if (endpoint.fluid_medium ==
                        solver::FluidMedium::helium_xenon_mixture &&
                    endpoint.fluid_phase_capability ==
                        solver::FluidPhaseCapability::gas) {
                    medium = ir::FluidMedium::helium_xenon_mixture;
                    phase = ir::FluidPhaseCapability::gas;
                } else if (endpoint.fluid_medium ==
                               solver::FluidMedium::carbon_dioxide &&
                           (endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::supercritical ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas_supercritical)) {
                    medium = ir::FluidMedium::carbon_dioxide;
                    phase = static_cast<ir::FluidPhaseCapability>(
                        static_cast<unsigned char>(
                            endpoint.fluid_phase_capability));
                } else {
                    package_fail(
                        "single-phase compressible endpoint has an "
                        "unsupported medium or phase");
                }
                return ir::CreateSinglePhaseCompressibleFluidEndpoint(
                    builder,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    medium,
                    phase);
            };
            compressible_flow_connection_offsets.push_back(
                ir::CreateSinglePhaseCompressibleFlowConnection(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_endpoint(parameters.from),
                    make_endpoint(parameters.to),
                    parameters.flow_inertia_pa_s2_kg,
                    parameters.linear_resistance_pa_s_kg,
                    parameters.upwind_smoothing_mass_flow_kg_s,
                    parameters.maximum_mass_flow_kg_s,
                    compiled.initial_state.device_values[device_value_begin],
                    builder.CreateString(compiled.connection_fluid_system_ids.at(
                        index - physical_device_count)),
                    parameters.valve_flow_area_m2,
                    parameters.regulating_valve ? pack_connection_valve(builder,*parameters.regulating_valve)
                        : flatbuffers::Offset<ir::TwoPhaseConnectionRegulatingValve>{}));
        } else if (const auto* thermal_connection = dynamic_cast<
                       const devices::FiniteThermalConnectionEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::FiniteThermalConnectionParameters& parameters =
                thermal_connection->parameters();
            flatbuffers::Offset<ir::VesselHeatContact> contact_offset;
            if (parameters.vessel_contact) {
                const auto& contact = *parameters.vessel_contact;
                const auto& endpoint = parameters.from.temperature_model == solver::ThermalAcrossModel::explicit_temperature
                    ? parameters.to : parameters.from;
                const auto found = std::ranges::find(compiled.device_ids, endpoint.component_id);
                if (found == compiled.device_ids.end()) package_fail("heat contact references an unknown vessel");
                const auto block = static_cast<std::size_t>(found - compiled.device_ids.begin());
                const auto* vessel = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
                if (!vessel || !vessel->parameters().vessel_geometry ||
                    vessel->parameters().vessel_geometry->height_m != contact.geometry.vessel_height_m ||
                    contact.void_fraction_device_value != endpoint.device_value_indices[0] + 1U ||
                    contact.vapor_contact != (endpoint.temperature_model == solver::ThermalAcrossModel::vapor_temperature_ph))
                    package_fail("heat contact must derive its state and height from the referenced vessel");
                contact_offset = ir::CreateVesselHeatContact(builder,
                    contact.geometry.lower_height_m, contact.geometry.upper_height_m);
            }
            const auto make_endpoint = [&] (
                const devices::ThermalEndpoint& endpoint) {
                ir::ThermalTemperatureModel model =
                    ir::ThermalTemperatureModel::explicit_temperature;
                if (endpoint.temperature_model ==
                    solver::ThermalAcrossModel::vapor_temperature_ph) {
                    model = ir::ThermalTemperatureModel::vapor_temperature_ph;
                } else if (endpoint.temperature_model ==
                           solver::ThermalAcrossModel::liquid_temperature_ph) {
                    model = ir::ThermalTemperatureModel::liquid_temperature_ph;
                } else if (endpoint.temperature_model ==
                           solver::ThermalAcrossModel::
                               two_phase_volume_weighted_temperature_ph) {
                    model = ir::ThermalTemperatureModel::
                        two_phase_volume_weighted_temperature_ph;
                }
                return ir::CreateThermalEndpoint(
                    builder,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    model);
            };
            thermal_connection_offsets.push_back(
                ir::CreateFiniteThermalConnection(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_endpoint(parameters.from),
                    make_endpoint(parameters.to),
                    parameters.conductance_w_k,
                    parameters.maximum_heat_flow_w,
                    compiled.initial_state.device_values[device_value_begin], contact_offset));
        } else if (const auto* turbine_definition = dynamic_cast<
                       const devices::SteamTurbineStageGroupEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::SteamTurbineStageGroupParameters& parameters =
                turbine_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            flatbuffers::Offset<ir::SteamTurbineEfficiencyMap> efficiency_offset;
            if (parameters.efficiency_map) {
                const auto& map = *parameters.efficiency_map;
                efficiency_offset = ir::CreateSteamTurbineEfficiencyMap(builder,
                    builder.CreateVector(map.speed_ratios().data(),map.speed_ratios().size()),
                    builder.CreateVector(map.mass_flow_ratios().data(),map.mass_flow_ratios().size()),
                    builder.CreateVector(map.efficiencies().data(),map.efficiencies().size()));
            }
            steam_turbine_offsets.push_back(
                ir::CreateSteamTurbineStageGroup(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.inlet),
                    make_fluid_endpoint(parameters.outlet),
                    ir::CreateShaftPowerEndpoint(
                        builder,
                        builder.CreateString(parameters.shaft.component_id),
                        builder.CreateString(parameters.shaft.port_id)),
                    parameters.design_inlet_pressure_pa,
                    parameters.design_outlet_pressure_pa,
                    parameters.design_inlet_temperature_k,
                    parameters.design_mass_flow_kg_s,
                    parameters.isentropic_efficiency,
                    parameters.mechanical_efficiency,
                    parameters.inlet_wet_steam_trip_quality,
                    parameters.maximum_mass_flow_kg_s,
                    parameters.maximum_torque_nm,
                    parameters.nominal_speed_rad_s,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    parameters.inlet_wet_steam_alarm_quality,
                    parameters.minimum_exhaust_quality,
                    parameters.wetness_efficiency_loss_coefficient, efficiency_offset, parameters.efficiency_includes_wetness));
        } else if (const auto* msr_definition = dynamic_cast<const devices::
                       MoistureSeparatorReheaterEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::MoistureSeparatorReheaterParameters& parameters =
                msr_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            moisture_separator_reheater_offsets.push_back(
                ir::CreateMoistureSeparatorReheater(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.wet_steam_in),
                    make_fluid_endpoint(parameters.reheated_steam_out),
                    make_fluid_endpoint(parameters.separator_drain_out),
                    make_fluid_endpoint(parameters.heating_steam_in),
                    make_fluid_endpoint(parameters.heating_drain_out),
                    parameters.design_main_steam_mass_flow_kg_s,
                    parameters.design_main_steam_pressure_drop_pa,
                    parameters.design_wet_steam_temperature_k,
                    parameters.separation_efficiency,
                    parameters.design_heating_steam_mass_flow_kg_s,
                    parameters.design_heating_steam_pressure_drop_pa,
                    parameters.design_heating_steam_temperature_k,
                    parameters.reheat_effectiveness,
                    parameters.minimum_wet_steam_inlet_quality,
                    parameters.minimum_reheated_steam_quality,
                    parameters.maximum_main_steam_mass_flow_kg_s,
                    parameters.maximum_heating_steam_mass_flow_kg_s,
                    parameters.maximum_reheated_steam_temperature_k,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    compiled.initial_state.device_values[device_value_begin + 2U],
                    compiled.initial_state.device_values[device_value_begin + 3U],
                    compiled.initial_state.device_values[device_value_begin + 4U]));
        } else if (const auto* heater_definition = dynamic_cast<const devices::
                       ClosedFeedwaterHeaterEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::ClosedFeedwaterHeaterParameters& parameters =
                heater_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            closed_feedwater_heater_offsets.push_back(
                ir::CreateClosedFeedwaterHeater(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.extraction_steam_in),
                    make_fluid_endpoint(parameters.drain_out),
                    make_fluid_endpoint(parameters.feedwater_in),
                    make_fluid_endpoint(parameters.feedwater_out),
                    parameters.design_extraction_steam_mass_flow_kg_s,
                    parameters.design_feedwater_mass_flow_kg_s,
                    parameters.design_steam_side_pressure_drop_pa,
                    parameters.design_feedwater_pressure_drop_pa,
                    parameters.design_extraction_steam_temperature_k,
                    parameters.condensation_effectiveness,
                    parameters.drain_subcooling_k,
                    parameters.minimum_extraction_steam_quality,
                    parameters.maximum_drain_vapor_mass_fraction,
                    parameters.minimum_feedwater_liquid_mass_fraction,
                    parameters.minimum_terminal_temperature_difference_k,
                    parameters.maximum_feedwater_outlet_temperature_k,
                    parameters.maximum_extraction_steam_mass_flow_kg_s,
                    parameters.maximum_feedwater_mass_flow_kg_s,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    compiled.initial_state.device_values[device_value_begin + 2U],
                    compiled.initial_state.device_values[device_value_begin + 3U],
                    builder.CreateString(
                        parameters.model ==
                                devices::ClosedFeedwaterHeaterModel::dynamic_shell
                            ? "dynamic_shell"
                            : "quasi_steady"),
                    parameters.shell_total_volume_m3,
                    parameters.shell_cross_section_area_m2,
                    parameters.minimum_drain_level_m,
                    parameters.maximum_drain_level_m,
                    parameters.nominal_drain_level_m,
                    parameters.minimum_shell_pressure_pa,
                    parameters.maximum_shell_pressure_pa,
                    parameters.nominal_shell_pressure_pa,
                    parameters.design_drain_mass_flow_kg_s,
                    parameters.design_drain_pressure_drop_pa,
                    parameters.maximum_drain_mass_flow_kg_s,
                    parameters.default_drain_valve_opening,
                    parameters.model ==
                            devices::ClosedFeedwaterHeaterModel::dynamic_shell
                        ? compiled.initial_state.device_values[
                              device_value_begin + 4U]
                        : 0.0,
                    parameters.model ==
                            devices::ClosedFeedwaterHeaterModel::dynamic_shell
                        ? compiled.initial_state.device_values[
                              device_value_begin + 5U]
                        : 0.0,
                    parameters.model ==
                            devices::ClosedFeedwaterHeaterModel::dynamic_shell
                        ? compiled.initial_state.device_values[
                              device_value_begin + 6U]
                        : 0.0,
                    parameters.model ==
                            devices::ClosedFeedwaterHeaterModel::dynamic_shell
                        ? compiled.initial_state.device_values[
                              device_value_begin + 7U]
                        : 0.0));
        } else if (const auto* pump_definition = dynamic_cast<
                       const devices::CentrifugalPumpEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::CentrifugalPumpParameters& parameters =
                pump_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            std::vector<flatbuffers::Offset<ir::PumpSpeedCurve>> curve_offsets;
            for (const auto& curve : parameters.characteristic.curves) {
                curve_offsets.push_back(ir::CreatePumpSpeedCurve(builder, curve.speed_rad_s,
                    builder.CreateVector(curve.volume_flow_m3_s), builder.CreateVector(curve.head_m),
                    builder.CreateVector(curve.hydraulic_efficiency)));
            }
            centrifugal_pump_offsets.push_back(ir::CreateCentrifugalPump(
                builder,
                builder.CreateString(compiled.device_ids[index]),
                checked_uint32(index, "connection block index"),
                make_fluid_endpoint(parameters.inlet),
                make_fluid_endpoint(parameters.outlet),
                ir::CreateShaftPowerEndpoint(
                    builder,
                    builder.CreateString(parameters.shaft.component_id),
                    builder.CreateString(parameters.shaft.port_id)),
                parameters.characteristic.design_volume_flow_m3_s,
                parameters.characteristic.design_head_m,
                parameters.characteristic.design_speed_rad_s,
                parameters.characteristic.shutoff_head_ratio,
                parameters.hydraulic_efficiency,
                parameters.minimum_liquid_mass_fraction,
                parameters.maximum_mass_flow_kg_s,
                parameters.maximum_torque_nm,
                parameters.nominal_speed_rad_s,
                compiled.initial_state.device_values[device_value_begin],
                compiled.initial_state.device_values[device_value_begin + 1U],
                parameters.design_required_npsh_m,
                parameters.minimum_cavitation_head_factor,
                static_cast<ir::PumpCharacteristicMode>(parameters.characteristic.mode),
                parameters.characteristic.affinity_scaling,
                builder.CreateVector(curve_offsets),
                parameters.npsh_reference_volume_flow_m3_s,
                parameters.npsh_reference_speed_rad_s));
        } else if (const auto* compressor_definition = dynamic_cast<
                       const devices::
                           CompressibleGasCompressorEquationBlockDefinition*>(
                               compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::CompressibleGasCompressorParameters& parameters =
                compressor_definition->parameters();
            const auto make_endpoint = [&] (
                const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
                ir::FluidMedium medium = ir::FluidMedium::unspecified;
                ir::FluidPhaseCapability phase = ir::FluidPhaseCapability::none;
                if (endpoint.fluid_medium ==
                        solver::FluidMedium::helium_xenon_mixture &&
                    endpoint.fluid_phase_capability ==
                        solver::FluidPhaseCapability::gas) {
                    medium = ir::FluidMedium::helium_xenon_mixture;
                    phase = ir::FluidPhaseCapability::gas;
                } else if (endpoint.fluid_medium ==
                               solver::FluidMedium::carbon_dioxide &&
                           (endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::supercritical ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas_supercritical)) {
                    medium = ir::FluidMedium::carbon_dioxide;
                    phase = static_cast<ir::FluidPhaseCapability>(
                        static_cast<unsigned char>(
                            endpoint.fluid_phase_capability));
                } else {
                    package_fail(
                        "compressor endpoint has an unsupported medium or phase");
                }
                return ir::CreateSinglePhaseCompressibleFluidEndpoint(
                    builder,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    medium,
                    phase);
            };
            const auto doubles = [&](const std::span<const double> values) {
                return builder.CreateVector(values.data(), values.size());
            };
            compressible_gas_compressor_offsets.push_back(
                ir::CreateCompressibleGasCompressor(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_endpoint(parameters.inlet),
                    make_endpoint(parameters.outlet),
                    ir::CreateShaftPowerEndpoint(
                        builder,
                        builder.CreateString(parameters.shaft.component_id),
                        builder.CreateString(parameters.shaft.port_id)),
                    ir::CreateCompressibleRotatingMachinePerformanceMap(
                        builder,
                        doubles(parameters.performance_map.corrected_speed_ratios()),
                        doubles(parameters.performance_map.corrected_mass_flow_ratios()),
                        doubles(parameters.performance_map.pressure_ratios()),
                        doubles(parameters.performance_map.isentropic_efficiencies())),
                    ir::CreateCompressibleRotatingMachineReferenceState(
                        builder,
                        parameters.reference_state.inlet_pressure_pa,
                        parameters.reference_state.inlet_temperature_k,
                        parameters.reference_state.mass_flow_kg_s,
                        parameters.reference_state.speed_rad_s),
                    parameters.mechanical_efficiency,
                    parameters.maximum_mass_flow_kg_s,
                    parameters.maximum_torque_nm,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    builder.CreateString(compiled.connection_fluid_system_ids.at(
                        index - physical_device_count))));
        } else if (const auto* gas_turbine_definition = dynamic_cast<
                       const devices::
                           CompressibleGasTurbineEquationBlockDefinition*>(
                               compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::CompressibleGasTurbineParameters& parameters =
                gas_turbine_definition->parameters();
            const auto make_endpoint = [&] (
                const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
                ir::FluidMedium medium = ir::FluidMedium::unspecified;
                ir::FluidPhaseCapability phase = ir::FluidPhaseCapability::none;
                if (endpoint.fluid_medium ==
                        solver::FluidMedium::helium_xenon_mixture &&
                    endpoint.fluid_phase_capability ==
                        solver::FluidPhaseCapability::gas) {
                    medium = ir::FluidMedium::helium_xenon_mixture;
                    phase = ir::FluidPhaseCapability::gas;
                } else if (endpoint.fluid_medium ==
                               solver::FluidMedium::carbon_dioxide &&
                           (endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::supercritical ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas_supercritical)) {
                    medium = ir::FluidMedium::carbon_dioxide;
                    phase = static_cast<ir::FluidPhaseCapability>(
                        static_cast<unsigned char>(
                            endpoint.fluid_phase_capability));
                } else {
                    package_fail(
                        "gas-turbine endpoint has an unsupported medium or phase");
                }
                return ir::CreateSinglePhaseCompressibleFluidEndpoint(
                    builder,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    medium,
                    phase);
            };
            const auto doubles = [&](const std::span<const double> values) {
                return builder.CreateVector(values.data(), values.size());
            };
            compressible_gas_turbine_offsets.push_back(
                ir::CreateCompressibleGasTurbine(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_endpoint(parameters.inlet),
                    make_endpoint(parameters.outlet),
                    ir::CreateShaftPowerEndpoint(
                        builder,
                        builder.CreateString(parameters.shaft.component_id),
                        builder.CreateString(parameters.shaft.port_id)),
                    ir::CreateCompressibleRotatingMachinePerformanceMap(
                        builder,
                        doubles(parameters.performance_map.corrected_speed_ratios()),
                        doubles(parameters.performance_map.corrected_mass_flow_ratios()),
                        doubles(parameters.performance_map.pressure_ratios()),
                        doubles(parameters.performance_map.isentropic_efficiencies())),
                    ir::CreateCompressibleRotatingMachineReferenceState(
                        builder,
                        parameters.reference_state.inlet_pressure_pa,
                        parameters.reference_state.inlet_temperature_k,
                        parameters.reference_state.mass_flow_kg_s,
                        parameters.reference_state.speed_rad_s),
                    parameters.mechanical_efficiency,
                    parameters.maximum_mass_flow_kg_s,
                    parameters.maximum_torque_nm,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    builder.CreateString(compiled.connection_fluid_system_ids.at(
                        index - physical_device_count))));
        } else if (const auto* once_through_definition = dynamic_cast<
                       const devices::
                           OnceThroughSteamGeneratorEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::OnceThroughSteamGeneratorParameters& parameters =
                once_through_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            const std::size_t segments = parameters.segment_count;
            std::vector<double> secondary_face_flows(segments + 1U);
            std::vector<double> secondary_pressures(segments);
            std::vector<double> secondary_enthalpies(segments);
            std::vector<double> primary_enthalpies(segments);
            std::vector<double> wall_temperatures(segments);
            for (std::size_t face = 0U; face <= segments; ++face) {
                secondary_face_flows[face] =
                    compiled.initial_state.device_values[
                        device_value_begin + 1U + face];
            }
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                secondary_pressures[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + segments + 2U + segment];
                secondary_enthalpies[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 2U * segments + 2U + segment];
                primary_enthalpies[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 3U * segments + 2U + segment];
                wall_temperatures[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 4U * segments + 2U + segment];
            }
            once_through_steam_generator_offsets.push_back(
                ir::CreateOnceThroughSteamGenerator(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.primary_in),
                    make_fluid_endpoint(parameters.primary_out),
                    make_fluid_endpoint(parameters.feedwater_in),
                    make_fluid_endpoint(parameters.steam_out),
                    checked_uint32(segments, "segment count"),
                    parameters.flow_arrangement == devices::
                            OnceThroughSteamGeneratorFlowArrangement::co_current
                        ? ir::HeatExchangerFlowArrangement::co_current
                        : ir::HeatExchangerFlowArrangement::counter_current,
                    parameters.primary_side_conductance_w_k,
                    parameters.secondary_side_conductance_w_k,
                    parameters.tube_wall_heat_capacity_j_k,
                    parameters.secondary_heated_volume_m3,
                    parameters.secondary_flow_length_m,
                    parameters.secondary_hydraulic_diameter_m,
                    parameters.secondary_flow_area_m2,
                    parameters.secondary_absolute_roughness_m,
                    parameters.secondary_local_loss_coefficient,
                    parameters.secondary_flow_inertia_pa_s2_kg,
                    parameters.design_primary_mass_flow_kg_s,
                    parameters.design_secondary_mass_flow_kg_s,
                    parameters.design_primary_pressure_drop_pa,
                    parameters.maximum_primary_mass_flow_kg_s,
                    parameters.maximum_secondary_mass_flow_kg_s,
                    parameters.minimum_external_liquid_mass_fraction,
                    parameters.minimum_secondary_pressure_pa,
                    parameters.maximum_secondary_pressure_pa,
                    parameters.minimum_secondary_enthalpy_j_kg,
                    parameters.maximum_secondary_enthalpy_j_kg,
                    parameters.minimum_wall_temperature_k,
                    parameters.maximum_wall_temperature_k,
                    parameters.nominal_wall_temperature_k,
                    make_phase_change_correlation(
                        parameters.secondary_boiling_correlation),
                    compiled.initial_state.device_values[device_value_begin],
                    builder.CreateVector(secondary_face_flows),
                    builder.CreateVector(secondary_pressures),
                    builder.CreateVector(secondary_enthalpies),
                    builder.CreateVector(primary_enthalpies),
                    builder.CreateVector(wall_temperatures),
                    make_heat_transfer_geometry(
                        builder, parameters.heat_transfer_geometry)));
        } else if (const auto* recuperator_definition = dynamic_cast<
                       const devices::
                           MultiMediumRecuperatorEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::MultiMediumRecuperatorEquationBlockParameters&
                parameters = recuperator_definition->parameters();
            const auto make_endpoint = [&] (
                const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
                ir::FluidMedium medium = ir::FluidMedium::unspecified;
                ir::FluidPhaseCapability phase =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_medium ==
                        solver::FluidMedium::helium_xenon_mixture &&
                    endpoint.fluid_phase_capability ==
                        solver::FluidPhaseCapability::gas) {
                    medium = ir::FluidMedium::helium_xenon_mixture;
                    phase = ir::FluidPhaseCapability::gas;
                } else if (endpoint.fluid_medium ==
                               solver::FluidMedium::water_steam &&
                           endpoint.fluid_phase_capability ==
                               solver::FluidPhaseCapability::liquid) {
                    medium = ir::FluidMedium::water_steam;
                    phase = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_medium ==
                               solver::FluidMedium::carbon_dioxide &&
                           (endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::supercritical ||
                            endpoint.fluid_phase_capability ==
                                solver::FluidPhaseCapability::gas_supercritical)) {
                    medium = ir::FluidMedium::carbon_dioxide;
                    phase = static_cast<ir::FluidPhaseCapability>(
                        static_cast<unsigned char>(
                            endpoint.fluid_phase_capability));
                } else {
                    package_fail(
                        "multi-medium heat-exchanger endpoint has an unsupported "
                        "medium or phase");
                }
                return ir::CreateSinglePhaseCompressibleFluidEndpoint(
                    builder,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    medium,
                    phase);
            };
            const std::size_t segments = parameters.model.segment_count;
            std::vector<double> hot_enthalpies(segments);
            std::vector<double> cold_enthalpies(segments);
            std::vector<double> wall_temperatures(segments);
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                hot_enthalpies[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + segment];
                cold_enthalpies[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + segments + segment];
                wall_temperatures[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + 2U * segments + segment];
            }
            const auto make_correlation = [&builder] (
                const std::optional<devices::RecuperatorSideCorrelation>&
                    correlation) {
                if (!correlation.has_value()) {
                    return flatbuffers::Offset<ir::RecuperatorSideCorrelation>{};
                }
                const auto& value = *correlation;
                return ir::CreateRecuperatorSideCorrelation(
                    builder,
                    value.reference_pressure_pa,
                    value.reference_temperature_k,
                    value.heat_transfer_mass_flow_exponent,
                    value.heat_transfer_temperature_exponent,
                    value.heat_transfer_pressure_exponent,
                    value.pressure_drop_mass_flow_exponent,
                    value.pressure_drop_temperature_exponent,
                    value.pressure_drop_pressure_exponent,
                    value.heat_transfer_model == physics::
                            SinglePhaseHeatTransferModel::reynolds_prandtl
                        ? ir::SinglePhaseHeatTransferModel::reynolds_prandtl
                        : ir::SinglePhaseHeatTransferModel::
                            design_point_power_law,
                    value.flow_area_m2,
                    value.hydraulic_diameter_m,
                    value.minimum_heat_transfer_multiplier,
                    value.maximum_heat_transfer_multiplier);
            };
            multi_medium_recuperator_offsets.push_back(
                ir::CreateMultiMediumRecuperator(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    builder.CreateString(parameters.model.hot_fluid_system_id),
                    builder.CreateString(parameters.model.cold_fluid_system_id),
                    make_endpoint(parameters.hot_inlet),
                    make_endpoint(parameters.hot_outlet),
                    make_endpoint(parameters.cold_inlet),
                    make_endpoint(parameters.cold_outlet),
                    checked_uint32(segments, "segment count"),
                    parameters.model.flow_arrangement ==
                            devices::RecuperatorFlowArrangement::co_current
                        ? ir::HeatExchangerFlowArrangement::co_current
                        : ir::HeatExchangerFlowArrangement::counter_current,
                    parameters.model.hot_side_conductance_w_k,
                    parameters.model.cold_side_conductance_w_k,
                    parameters.model.wall_heat_capacity_j_k,
                    parameters.model.hot_design_mass_flow_kg_s,
                    parameters.model.cold_design_mass_flow_kg_s,
                    parameters.model.hot_design_pressure_drop_pa,
                    parameters.model.cold_design_pressure_drop_pa,
                    parameters.model.maximum_hot_mass_flow_kg_s,
                    parameters.model.maximum_cold_mass_flow_kg_s,
                    parameters.model.minimum_wall_temperature_k,
                    parameters.model.maximum_wall_temperature_k,
                    parameters.model.nominal_wall_temperature_k,
                    make_correlation(parameters.model.hot_side_correlation),
                    make_correlation(parameters.model.cold_side_correlation),
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    builder.CreateVector(hot_enthalpies),
                    builder.CreateVector(cold_enthalpies),
                    builder.CreateVector(wall_temperatures),
                    make_heat_transfer_geometry(
                        builder, parameters.model.heat_transfer_geometry)));
        } else if (const auto* heat_exchanger_definition = dynamic_cast<
                       const devices::TwoStreamHeatExchangerEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::TwoStreamHeatExchangerParameters& parameters =
                heat_exchanger_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            std::vector<double> hot_enthalpies(parameters.segment_count);
            std::vector<double> cold_enthalpies(parameters.segment_count);
            std::vector<double> wall_temperatures(parameters.segment_count);
            for (std::size_t segment = 0U;
                 segment < parameters.segment_count; ++segment) {
                hot_enthalpies[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + segment];
                cold_enthalpies[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + parameters.segment_count + segment];
                wall_temperatures[segment] = compiled.initial_state.device_values[
                    device_value_begin + 2U + 2U * parameters.segment_count +
                    segment];
            }
            heat_exchanger_offsets.push_back(
                ir::CreateTwoStreamHeatExchanger(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.hot_inlet),
                    make_fluid_endpoint(parameters.hot_outlet),
                    make_fluid_endpoint(parameters.cold_inlet),
                    make_fluid_endpoint(parameters.cold_outlet),
                    checked_uint32(parameters.segment_count, "segment count"),
                    parameters.flow_arrangement ==
                            devices::HeatExchangerFlowArrangement::co_current
                        ? ir::HeatExchangerFlowArrangement::co_current
                        : ir::HeatExchangerFlowArrangement::counter_current,
                    parameters.hot_side_conductance_w_k,
                    parameters.cold_side_conductance_w_k,
                    parameters.wall_heat_capacity_j_k,
                    parameters.hot_design_mass_flow_kg_s,
                    parameters.cold_design_mass_flow_kg_s,
                    parameters.hot_design_pressure_drop_pa,
                    parameters.cold_design_pressure_drop_pa,
                    parameters.maximum_hot_mass_flow_kg_s,
                    parameters.maximum_cold_mass_flow_kg_s,
                    parameters.minimum_liquid_mass_fraction,
                    parameters.minimum_wall_temperature_k,
                    parameters.maximum_wall_temperature_k,
                    parameters.nominal_wall_temperature_k,
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    builder.CreateVector(hot_enthalpies),
                    builder.CreateVector(cold_enthalpies),
                    builder.CreateVector(wall_temperatures),
                    [&] {
                        if (!parameters.hot_side_correlation.has_value()) {
                            return flatbuffers::Offset<
                                ir::RecuperatorSideCorrelation>{};
                        }
                        const auto& value = *parameters.hot_side_correlation;
                        return ir::CreateRecuperatorSideCorrelation(
                            builder,
                            value.reference_pressure_pa,
                            value.reference_temperature_k,
                            value.heat_transfer_mass_flow_exponent,
                            value.heat_transfer_temperature_exponent,
                            value.heat_transfer_pressure_exponent,
                            value.pressure_drop_mass_flow_exponent,
                            value.pressure_drop_temperature_exponent,
                            value.pressure_drop_pressure_exponent,
                            value.heat_transfer_model == physics::
                                    SinglePhaseHeatTransferModel::
                                        reynolds_prandtl
                                ? ir::SinglePhaseHeatTransferModel::
                                    reynolds_prandtl
                                : ir::SinglePhaseHeatTransferModel::
                                    design_point_power_law,
                            value.flow_area_m2,
                            value.hydraulic_diameter_m,
                            value.minimum_heat_transfer_multiplier,
                            value.maximum_heat_transfer_multiplier);
                    }(),
                    [&] {
                        if (!parameters.cold_side_correlation.has_value()) {
                            return flatbuffers::Offset<
                                ir::RecuperatorSideCorrelation>{};
                        }
                        const auto& value = *parameters.cold_side_correlation;
                        return ir::CreateRecuperatorSideCorrelation(
                            builder,
                            value.reference_pressure_pa,
                            value.reference_temperature_k,
                            value.heat_transfer_mass_flow_exponent,
                            value.heat_transfer_temperature_exponent,
                            value.heat_transfer_pressure_exponent,
                            value.pressure_drop_mass_flow_exponent,
                            value.pressure_drop_temperature_exponent,
                            value.pressure_drop_pressure_exponent,
                            value.heat_transfer_model == physics::
                                    SinglePhaseHeatTransferModel::
                                        reynolds_prandtl
                                ? ir::SinglePhaseHeatTransferModel::
                                    reynolds_prandtl
                                : ir::SinglePhaseHeatTransferModel::
                                    design_point_power_law,
                            value.flow_area_m2,
                            value.hydraulic_diameter_m,
                            value.minimum_heat_transfer_multiplier,
                            value.maximum_heat_transfer_multiplier);
                    }(),
                    make_heat_transfer_geometry(
                        builder, parameters.heat_transfer_geometry),
                    parameters.application == devices::
                        TwoStreamHeatExchangerApplication::drain_cooling));
        } else if (const auto* condenser_definition = dynamic_cast<
                       const devices::
                           ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::ShellAndTubeSurfaceCondenserParameters& parameters =
                condenser_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            const std::size_t segments =
                parameters.tube_pass_count * parameters.segments_per_pass;
            const std::size_t base_variable_count =
                parameters.noncondensable_gas.has_value() ? 6U : 5U;
            std::vector<double> cooling_enthalpies(segments);
            std::vector<double> wall_temperatures(segments);
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                cooling_enthalpies[segment] = compiled.initial_state.device_values[
                    device_value_begin + base_variable_count + segment];
                wall_temperatures[segment] = compiled.initial_state.device_values[
                    device_value_begin + base_variable_count + segments +
                        segment];
            }
            const auto noncondensable_offset = [&]() {
                if (!parameters.noncondensable_gas.has_value()) {
                    return flatbuffers::Offset<
                        ir::CondenserNoncondensableGas>{};
                }
                const auto& gas = *parameters.noncondensable_gas;
                return ir::CreateCondenserNoncondensableGas(
                    builder,
                    gas.ingress_temperature_k,
                    gas.default_ingress_mass_flow_kg_s,
                    gas.default_extraction_mass_flow_kg_s,
                    gas.maximum_ingress_mass_flow_kg_s,
                    gas.maximum_extraction_mass_flow_kg_s,
                    gas.maximum_partial_pressure_pa,
                    gas.heat_transfer_degradation_coefficient,
                    gas.heat_transfer_degradation_exponent,
                    gas.minimum_heat_transfer_multiplier,
                    gas.air_removal_device.model == devices::
                            CondenserAirRemovalModel::pressure_capacity_curve
                        ? ir::CondenserAirRemovalModel::pressure_capacity_curve
                        : gas.air_removal_device.model ==
                                  devices::CondenserAirRemovalModel::none
                            ? ir::CondenserAirRemovalModel::none
                            : ir::CondenserAirRemovalModel::
                                  prescribed_mass_flow,
                    gas.air_removal_device.default_command,
                    gas.air_removal_device
                        .rated_extraction_mass_flow_kg_s,
                    gas.air_removal_device
                        .reference_noncondensable_partial_pressure_pa,
                    gas.air_removal_device.capacity_pressure_exponent);
            }();
            const auto initial_evaluation =
                devices::evaluate_shell_and_tube_surface_condenser(
                    parameters,
                    compiled.initial_state,
                    compiled.initial_state,
                    0.02,
                    nullptr,
                    nullptr,
                    parameters.noncondensable_gas.has_value()
                        ? parameters.noncondensable_gas
                              ->default_ingress_mass_flow_kg_s
                        : 0.0,
                    parameters.noncondensable_gas.has_value() &&
                            !parameters.external_air_removal_connected &&
                            parameters.noncondensable_gas->air_removal_device
                                    .model != devices::
                                CondenserAirRemovalModel::none
                        ? (parameters.noncondensable_gas->air_removal_device
                                       .model == devices::
                                   CondenserAirRemovalModel::
                                       pressure_capacity_curve
                               ? parameters.noncondensable_gas
                                     ->air_removal_device.default_command
                               : parameters.noncondensable_gas
                                     ->default_extraction_mass_flow_kg_s)
                        : 0.0);
            condenser_offsets.push_back(
                ir::CreateShellAndTubeSurfaceCondenser(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.exhaust_steam_in),
                    make_fluid_endpoint(parameters.condensate_out),
                    make_fluid_endpoint(parameters.cooling_water_in),
                    make_fluid_endpoint(parameters.cooling_water_out),
                    checked_uint32(parameters.tube_pass_count, "tube pass count"),
                    checked_uint32(
                        parameters.segments_per_pass, "segments per pass"),
                    parameters.steam_side_conductance_w_k,
                    parameters.cooling_water_side_conductance_w_k,
                    parameters.tube_wall_heat_capacity_j_k,
                    parameters.shell_volume_m3,
                    parameters.hotwell_cross_section_area_m2,
                    parameters.minimum_hotwell_level_m,
                    parameters.maximum_hotwell_level_m,
                    parameters.nominal_hotwell_level_m,
                    parameters.design_steam_mass_flow_kg_s,
                    parameters.design_condensate_mass_flow_kg_s,
                    parameters.design_cooling_water_mass_flow_kg_s,
                    parameters.design_steam_pressure_drop_pa,
                    parameters.design_condensate_pressure_drop_pa,
                    parameters.design_cooling_water_pressure_drop_pa,
                    parameters.maximum_steam_mass_flow_kg_s,
                    parameters.maximum_condensate_mass_flow_kg_s,
                    parameters.maximum_cooling_water_mass_flow_kg_s,
                    parameters.minimum_inlet_vapor_mass_fraction,
                    parameters.minimum_liquid_mass_fraction,
                    parameters.minimum_shell_pressure_pa,
                    parameters.maximum_shell_pressure_pa,
                    parameters.minimum_wall_temperature_k,
                    parameters.maximum_wall_temperature_k,
                    parameters.nominal_wall_temperature_k,
                    make_phase_change_correlation(
                        parameters.steam_side_correlation),
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    compiled.initial_state.device_values[device_value_begin + 2U],
                    compiled.initial_state.device_values[device_value_begin + 3U],
                    compiled.initial_state.device_values[device_value_begin + 4U],
                    builder.CreateVector(cooling_enthalpies),
                    builder.CreateVector(wall_temperatures),
                    make_heat_transfer_geometry(
                        builder, parameters.heat_transfer_geometry),
                    make_single_phase_correlation(
                        parameters.cooling_water_side_correlation),
                    noncondensable_offset,
                    initial_evaluation.steam_partial_pressure_pa,
                    initial_evaluation.noncondensable_partial_pressure_pa,
                    parameters.noncondensable_gas.has_value()
                        ? compiled.initial_state.device_values[
                              device_value_begin + 5U]
                        : 0.0,
                    parameters.external_air_removal_connected));
        } else if (const auto* air_removal_definition = dynamic_cast<
                       const devices::
                           CondenserAirRemovalDeviceEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const auto& parameters = air_removal_definition->parameters();
            const auto condenser_id = std::ranges::find(
                compiled.device_ids, parameters.condenser_id);
            if (condenser_id == compiled.device_ids.end()) {
                package_fail("air-removal device references an unknown condenser");
            }
            const std::size_t condenser_block = static_cast<std::size_t>(
                std::distance(compiled.device_ids.begin(), condenser_id));
            flatbuffers::Offset<ir::TwoPhaseFluidEndpoint>
                motive_steam_endpoint{};
            if (parameters.motive_steam_in.has_value()) {
                const auto& endpoint = *parameters.motive_steam_in;
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability =
                        ir::FluidPhaseCapability::liquid_vapor;
                }
                motive_steam_endpoint = ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    ir::FluidMedium::water_steam,
                    phase_capability);
            }
            condenser_air_removal_offsets.push_back(
                ir::CreateCondenserAirRemovalDevice(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    builder.CreateString(parameters.condenser_id),
                    checked_uint32(
                        condenser_block, "referenced condenser block index"),
                    parameters.technology == devices::
                            CondenserAirRemovalTechnology::
                                liquid_ring_vacuum_pump
                        ? ir::CondenserAirRemovalTechnology::
                              liquid_ring_vacuum_pump
                        : ir::CondenserAirRemovalTechnology::
                              steam_jet_air_ejector,
                    parameters.default_command,
                    parameters.rated_extraction_mass_flow_kg_s,
                    parameters.maximum_extraction_mass_flow_kg_s,
                    parameters.reference_noncondensable_partial_pressure_pa,
                    parameters.capacity_pressure_exponent,
                    parameters.rated_motive_steam_mass_flow_kg_s,
                    parameters.reference_motive_steam_pressure_pa,
                    parameters.motive_steam_pressure_exponent,
                    parameters.minimum_motive_steam_capacity_multiplier,
                    parameters.maximum_motive_steam_capacity_multiplier,
                    parameters.rated_electrical_power_w,
                    parameters.minimum_running_power_fraction,
                    parameters.rated_seal_water_mass_flow_kg_s,
                    compiled.initial_state.device_values[
                        device_value_begin],
                    motive_steam_endpoint));
        } else if (const auto* steam_generator_definition = dynamic_cast<
                       const devices::
                           PwrUTubeSteamGeneratorEquationBlockDefinition*>(
                           compiled.network.equation_blocks[index].get())) {
            if (index < physical_device_count ||
                compiled.connection_ids[index - physical_device_count] !=
                    compiled.device_ids[index]) {
                package_fail("connection IDs and block ordering are not aligned");
            }
            const devices::PwrUTubeSteamGeneratorParameters& parameters =
                steam_generator_definition->parameters();
            const auto make_fluid_endpoint = [&] (
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                ir::FluidPhaseCapability phase_capability =
                    ir::FluidPhaseCapability::none;
                if (endpoint.fluid_phase_capability ==
                    solver::FluidPhaseCapability::liquid) {
                    phase_capability = ir::FluidPhaseCapability::liquid;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::vapor) {
                    phase_capability = ir::FluidPhaseCapability::vapor;
                } else if (endpoint.fluid_phase_capability ==
                           solver::FluidPhaseCapability::liquid_vapor) {
                    phase_capability = ir::FluidPhaseCapability::liquid_vapor;
                }
                return ir::CreateTwoPhaseFluidEndpoint(
                    builder,
                    endpoint.kind ==
                            devices::TwoPhaseFluidEndpointKind::equation_block
                        ? ir::FluidEndpointKind::equation_block
                        : ir::FluidEndpointKind::network_node,
                    builder.CreateString(endpoint.component_id),
                    builder.CreateString(endpoint.port_id),
                    endpoint.fluid_medium == solver::FluidMedium::water_steam
                        ? ir::FluidMedium::water_steam
                        : ir::FluidMedium::unspecified,
                    phase_capability);
            };
            std::vector<double> primary_enthalpies(
                parameters.primary_segment_count);
            std::vector<double> wall_temperatures(
                parameters.primary_segment_count);
            std::vector<double> riser_void_fractions(
                parameters.secondary_riser_segment_count);
            for (std::size_t segment = 0U;
                 segment < parameters.secondary_riser_segment_count;
                 ++segment) {
                riser_void_fractions[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 16U + segment];
            }
            for (std::size_t segment = 0U;
                 segment < parameters.primary_segment_count; ++segment) {
                primary_enthalpies[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 16U +
                        parameters.secondary_riser_segment_count + segment];
                wall_temperatures[segment] =
                    compiled.initial_state.device_values[
                        device_value_begin + 16U +
                        parameters.secondary_riser_segment_count +
                        parameters.primary_segment_count + segment];
            }
            steam_generator_offsets.push_back(
                ir::CreatePwrUTubeSteamGenerator(
                    builder,
                    builder.CreateString(compiled.device_ids[index]),
                    checked_uint32(index, "connection block index"),
                    make_fluid_endpoint(parameters.primary_in),
                    make_fluid_endpoint(parameters.primary_out),
                    make_fluid_endpoint(parameters.feedwater_in),
                    make_fluid_endpoint(parameters.steam_out),
                    make_fluid_endpoint(parameters.blowdown_out),
                    checked_uint32(
                        parameters.primary_segment_count,
                        "primary segment count"),
                    checked_uint32(
                        parameters.secondary_riser_segment_count,
                        "secondary riser segment count"),
                    parameters.primary_side_conductance_w_k,
                    parameters.secondary_side_conductance_w_k,
                    parameters.tube_wall_heat_capacity_j_k,
                    parameters.steam_space_volume_m3,
                    parameters.riser_volume_m3,
                    parameters.level_reference_area_m2,
                    parameters.minimum_true_level_m,
                    parameters.maximum_true_level_m,
                    parameters.nominal_true_level_m,
                    parameters.indicated_level_swell_coefficient,
                    parameters.circulation_height_m,
                    parameters.circulation_absolute_roughness_m,
                    parameters.downcomer_flow_length_m,
                    parameters.downcomer_hydraulic_diameter_m,
                    parameters.downcomer_flow_area_m2,
                    parameters.downcomer_local_loss_coefficient,
                    parameters.lower_plenum_flow_area_m2,
                    parameters.lower_plenum_local_loss_coefficient,
                    parameters.riser_flow_length_m,
                    parameters.riser_hydraulic_diameter_m,
                    parameters.riser_flow_area_m2,
                    parameters.riser_local_loss_coefficient,
                    parameters.circulation_inertia_pa_s2_kg,
                    parameters.void_fraction_relaxation_s,
                    parameters.riser_slip_ratio,
                    parameters.secondary_preheater_conductance_fraction,
                    parameters.preheater_residence_time_s,
                    parameters.separator_liquid_removal_efficiency,
                    parameters.separator_liquid_residence_time_s,
                    parameters.separator_carryover_response_time_s,
                    parameters.separator_pressure_equalization_time_s,
                    parameters.design_primary_mass_flow_kg_s,
                    parameters.design_feedwater_mass_flow_kg_s,
                    parameters.design_steam_mass_flow_kg_s,
                    parameters.design_blowdown_mass_flow_kg_s,
                    parameters.design_circulation_mass_flow_kg_s,
                    parameters.design_primary_pressure_drop_pa,
                    parameters.design_feedwater_pressure_drop_pa,
                    parameters.design_steam_pressure_drop_pa,
                    parameters.design_circulation_pressure_drop_pa,
                    parameters.maximum_primary_mass_flow_kg_s,
                    parameters.maximum_feedwater_mass_flow_kg_s,
                    parameters.maximum_steam_mass_flow_kg_s,
                    parameters.maximum_blowdown_mass_flow_kg_s,
                    parameters.maximum_circulation_mass_flow_kg_s,
                    parameters.minimum_external_liquid_mass_fraction,
                    parameters.minimum_steam_vapor_mass_fraction,
                    parameters.minimum_secondary_pressure_pa,
                    parameters.maximum_secondary_pressure_pa,
                    parameters.minimum_riser_void_fraction,
                    parameters.maximum_riser_void_fraction,
                    parameters.minimum_wall_temperature_k,
                    parameters.maximum_wall_temperature_k,
                    parameters.nominal_wall_temperature_k,
                    make_phase_change_correlation(
                        parameters.boiling_side_correlation),
                    compiled.initial_state.device_values[device_value_begin],
                    compiled.initial_state.device_values[device_value_begin + 1U],
                    compiled.initial_state.device_values[device_value_begin + 2U],
                    compiled.initial_state.device_values[device_value_begin + 3U],
                    compiled.initial_state.device_values[device_value_begin + 4U],
                    compiled.initial_state.device_values[device_value_begin + 5U],
                    compiled.initial_state.device_values[device_value_begin + 6U],
                    compiled.initial_state.device_values[device_value_begin + 7U],
                    compiled.initial_state.device_values[device_value_begin + 8U],
                    compiled.initial_state.device_values[device_value_begin + 9U],
                    compiled.initial_state.device_values[device_value_begin + 10U],
                    compiled.initial_state.device_values[device_value_begin + 11U],
                    compiled.initial_state.device_values[device_value_begin + 12U],
                    compiled.initial_state.device_values[device_value_begin + 13U],
                    compiled.initial_state.device_values[device_value_begin + 14U],
                    compiled.initial_state.device_values[device_value_begin + 15U],
                    builder.CreateVector(riser_void_fractions),
                    builder.CreateVector(primary_enthalpies),
                    builder.CreateVector(wall_temperatures),
                    make_heat_transfer_geometry(
                        builder, parameters.heat_transfer_geometry),
                    parameters.downcomer_volume_m3));
        } else {
            package_fail("model contains an unsupported equation-block type");
        }
        device_value_begin +=
            compiled.network.equation_blocks[index]->descriptor().variables.size();
    }

    const solver::CscPattern pattern = sparse_pattern_of(compiled);
    std::vector<std::uint32_t> column_offsets;
    column_offsets.reserve(pattern.column_offsets().size());
    for (const std::size_t value : pattern.column_offsets()) {
        column_offsets.push_back(checked_uint32(value, "CSC column offset"));
    }
    std::vector<std::uint32_t> row_indices;
    row_indices.reserve(pattern.row_indices().size());
    for (const std::size_t value : pattern.row_indices()) {
        row_indices.push_back(checked_uint32(value, "CSC row index"));
    }
    const auto csc = ir::CreateCscPattern(
        builder,
        builder.CreateVector(column_offsets),
        builder.CreateVector(row_indices));
    const auto phase_change = ir::CreatePhaseChangeClosure(
        builder,
        compiled.network.phase_change.enabled,
        compiled.network.phase_change.evaporation_relaxation_s,
        compiled.network.phase_change.condensation_relaxation_s);
    const auto drift_flux = ir::CreateDriftFluxClosure(
        builder,
        compiled.network.drift_flux.mode == physics::DriftFluxMode::ishii_harmathy
            ? ir::DriftFluxMode::ishii_harmathy
            : ir::DriftFluxMode::homogeneous);
    const auto root = ir::CreateModelIr(
        builder,
        1U,
        required_model_ir_version(compiled),
        1U,
        builder.CreateString(component_library_version),
        builder.CreateString(compiled.model_id),
        builder.CreateString("fluid_system_bound"),
        builder.CreateVector(node_offsets),
        builder.CreateVector(flow_offsets),
        csc,
        phase_change,
        drift_flux,
        compiled.network.interfacial_heat.coefficient_w_m3_k,
        builder.CreateVector(boundary_offsets),
        builder.CreateVector(wall_offsets),
        builder.CreateVector(actuated_valve_offsets),
        builder.CreateVector(check_valve_offsets),
        builder.CreateVector(shaft_offsets),
        builder.CreateVector(shaft_connection_offsets),
        builder.CreateVector(control_volume_offsets),
        builder.CreateVector(surge_tank_offsets),
        builder.CreateVector(deaerator_offsets),
        builder.CreateVector(fluid_connection_offsets),
        builder.CreateVector(thermal_capacitance_offsets),
        builder.CreateVector(thermal_connection_offsets),
        builder.CreateVector(steam_turbine_offsets),
        builder.CreateVector(moisture_separator_reheater_offsets),
        builder.CreateVector(closed_feedwater_heater_offsets),
        builder.CreateVector(centrifugal_pump_offsets),
        builder.CreateVector(compressible_gas_compressor_offsets),
        builder.CreateVector(compressible_gas_turbine_offsets),
        builder.CreateVector(heat_exchanger_offsets),
        builder.CreateVector(multi_medium_recuperator_offsets),
        builder.CreateVector(once_through_steam_generator_offsets),
        builder.CreateVector(condenser_offsets),
        builder.CreateVector(condenser_air_removal_offsets),
        builder.CreateVector(steam_generator_offsets),
        builder.CreateVector(compressible_control_volume_offsets),
        builder.CreateVector(compressible_flow_connection_offsets),
        builder.CreateVector(fluid_system_offsets),
        reboiler_offsets.empty() ? 0 : builder.CreateVector(reboiler_offsets),
        reactor_offsets.empty() ? 0 : builder.CreateVector(reactor_offsets),
        heat_pipe_offsets.empty() ? 0 : builder.CreateVector(heat_pipe_offsets),
        electrical_machine_offsets.empty() ? 0 : builder.CreateVector(electrical_machine_offsets));
    builder.Finish(root, ir::ModelIrIdentifier());
    return Bytes(builder.GetBufferPointer(), builder.GetBufferPointer() + builder.GetSize());
}

CompiledNetwork load_model_ir(const std::span<const std::uint8_t> bytes) {
    if (bytes.empty() || bytes.size() > maximum_package_bytes) {
        package_fail("model.simir size is outside the supported range");
    }
    flatbuffers::Verifier verifier(bytes.data(), bytes.size());
    if (!ir::VerifyModelIrBuffer(verifier)) {
        package_fail("model.simir failed FlatBuffers verification");
    }
    const ir::ModelIr* root = ir::GetModelIr(bytes.data());
    if (root->source_schema_version() != 1U ||
        (root->model_ir_version() != model_ir_version &&
         root->model_ir_version() != open_vessel_model_ir_version &&
         root->model_ir_version() != vessel_heat_contact_model_ir_version &&
         root->model_ir_version() != reactor_heat_pipe_model_ir_version &&
         root->model_ir_version() != compressible_valve_model_ir_version &&
         root->model_ir_version() != electrical_machine_model_ir_version &&
         root->model_ir_version() != wet_pickup_model_ir_version &&
         root->model_ir_version() != immersed_reboiler_model_ir_version &&
         root->model_ir_version() != vessel_outlet_pressure_model_ir_version &&
         root->model_ir_version() != pump_curve_model_ir_version &&
         root->model_ir_version() != steam_efficiency_model_ir_version) ||
        root->platform_api_version() != 1U ||
        root->component_library_version()->string_view() != component_library_version ||
        root->property_backend()->string_view() != "fluid_system_bound") {
        package_fail("model.simir version or required feature is unsupported");
    }

    Json fluid_systems = Json::array();
    for (const ir::FluidSystem* system : *root->fluid_systems()) {
        if (system->id() == nullptr || system->id()->string_view().empty() ||
            system->property_backend() == nullptr ||
            system->property_backend()->string_view().empty()) {
            package_fail("model.simir fluid-system definition is incomplete");
        }
        Json document{
            {"id", system->id()->str()},
            {"property_backend", system->property_backend()->str()},
        };
        if (system->medium() == ir::FluidMedium::water_steam) {
            const std::string_view backend =
                system->property_backend()->string_view();
            if ((backend != "seuif97_c_1_2_2" &&
                 backend != "coolprop_8_0_0_heos_water") ||
                system->property_configuration() != nullptr) {
                package_fail(
                    "model.simir water/steam fluid system is invalid");
            }
            document["medium"] = "water_steam";
        } else if (system->medium() ==
                   ir::FluidMedium::helium_xenon_mixture) {
            const ir::HeliumXenonIdealGasConfiguration* configuration =
                system->property_configuration();
            if (system->property_backend()->string_view() !=
                    "pts_hexe_ideal_monatomic_v1" ||
                configuration == nullptr) {
                package_fail(
                    "model.simir helium-xenon fluid system is invalid");
            }
            document["medium"] = "helium_xenon_mixture";
            document["property_configuration"] = {
                {"composition_basis", "mole_fraction"},
                {"helium_mole_fraction",
                 configuration->helium_mole_fraction()},
                {"xenon_mole_fraction",
                 configuration->xenon_mole_fraction()},
                {"parameter_set",
                 "ciaaw_2024_codata_2022_monatomic_v1"},
                {"reference_temperature_k",
                 configuration->reference_temperature_k()},
                {"reference_pressure_pa",
                 configuration->reference_pressure_pa()},
                {"minimum_pressure_pa",
                 configuration->minimum_pressure_pa()},
                {"maximum_pressure_pa",
                 configuration->maximum_pressure_pa()},
                {"minimum_temperature_k",
                 configuration->minimum_temperature_k()},
                {"maximum_temperature_k",
                 configuration->maximum_temperature_k()},
            };
        } else if (system->medium() == ir::FluidMedium::carbon_dioxide) {
            const std::string_view backend =
                system->property_backend()->string_view();
            const bool supported_backend =
                is_supported_carbon_dioxide_backend(backend);
            if (!supported_backend ||
                system->property_configuration() != nullptr) {
                package_fail(
                    "model.simir carbon-dioxide fluid system is invalid");
            }
            document["medium"] = "carbon_dioxide";
        } else {
            package_fail("model.simir fluid-system medium is unsupported");
        }
        fluid_systems.push_back(std::move(document));
    }
    if (fluid_systems.empty()) {
        package_fail("model.simir has no fluid-system definitions");
    }

    Json nodes = Json::array();
    Json node_states = Json::array();
    for (const ir::Node* node : *root->nodes()) {
        Json node_document = {
            {"id", node->id()->str()},
            {"volume_m3", node->volume_m3()},
            {"elevation_m", node->elevation_m()},
            {"fluid_system", node->fluid_system_id()->str()},
        };
        if (node->phase_constraint() ==
            ir::NodePhaseConstraint::liquid_only) {
            node_document["phase_constraint"] = "liquid_only";
        } else if (node->phase_constraint() ==
                   ir::NodePhaseConstraint::vapor_only) {
            node_document["phase_constraint"] = "vapor_only";
        } else if (node->phase_constraint() !=
                   ir::NodePhaseConstraint::automatic) {
            package_fail("model.simir node phase constraint is unsupported");
        }
        if (const ir::PhaseChangeClosure* phase_change =
                node->phase_change();
            phase_change != nullptr) {
            if (phase_change->enabled() &&
                (!(phase_change->evaporation_relaxation_s() > 0.0) ||
                 !(phase_change->condensation_relaxation_s() > 0.0))) {
                package_fail(
                    "model.simir node phase-change closure is invalid");
            }
            Json phase_change_document = {
                {"enabled", phase_change->enabled()},
            };
            if (phase_change->enabled()) {
                phase_change_document["evaporation_relaxation_s"] =
                    phase_change->evaporation_relaxation_s();
                phase_change_document["condensation_relaxation_s"] =
                    phase_change->condensation_relaxation_s();
            }
            node_document["phase_change"] =
                std::move(phase_change_document);
        }
        nodes.push_back(std::move(node_document));
        node_states.push_back({
            {"id", node->id()->str()},
            {"pressure_pa", node->initial()->pressure_pa()},
            {"void_fraction", node->initial()->void_fraction()},
            {"vapor_enthalpy_j_kg", node->initial()->vapor_enthalpy_j_kg()},
            {"liquid_enthalpy_j_kg", node->initial()->liquid_enthalpy_j_kg()},
        });
    }
    Json flows = Json::array();
    Json flow_states = Json::array();
    for (const ir::Flow* flow : *root->flows()) {
        if (flow->from_node() >= root->nodes()->size() ||
            flow->to_node() >= root->nodes()->size()) {
            package_fail("model.simir flow endpoint is outside the node table");
        }
        flows.push_back({
            {"id", flow->id()->str()},
            {"from", root->nodes()->Get(flow->from_node())->id()->str()},
            {"to", root->nodes()->Get(flow->to_node())->id()->str()},
            {"length_m", flow->length_m()},
            {"hydraulic_diameter_m", flow->hydraulic_diameter_m()},
            {"area_m2", flow->area_m2()},
            {"roughness_m", flow->roughness_m()},
            {"local_loss_coefficient", flow->local_loss_coefficient()},
            {"local_loss_direction", "bidirectional_symmetric"},
            {"local_loss_source", flow->local_loss_source()->str()},
            {"design_mass_flux_kg_m2_s", flow->design_mass_flux_kg_m2_s()},
            {"fluid_system", flow->fluid_system_id()->str()},
        });
        flow_states.push_back({
            {"id", flow->id()->str()},
            {"mass_flow_kg_s", flow->initial()->mass_flow_kg_s()},
        });
    }
    Json heat_walls = Json::array();
    Json wall_states = Json::array();
    for (const ir::HeatWall* wall : *root->heat_walls()) {
        if (wall->node_index() >= root->nodes()->size()) {
            package_fail("model.simir heat-wall node is outside the node table");
        }
        heat_walls.push_back({
            {"id", wall->id()->str()},
            {"pipe_segment", root->nodes()->Get(wall->node_index())->id()->str()},
            {"heat_capacity_j_k", wall->heat_capacity_j_k()},
            {"vapor_conductance_w_k", wall->vapor_conductance_w_k()},
            {"liquid_conductance_w_k", wall->liquid_conductance_w_k()},
        });
        wall_states.push_back({
            {"id", wall->id()->str()},
            {"temperature_k", wall->initial()->temperature_k()},
        });
    }
    Json device_documents = Json::array();
    Json device_states = Json::array();
    const std::size_t physical_device_count =
        root->actuated_regulating_valves()->size() +
        root->check_valves()->size() +
        root->double_inertia_torsional_shafts()->size() +
        root->two_phase_control_volumes()->size() +
        root->single_phase_compressible_control_volumes()->size() +
        root->surge_tanks()->size() +
        root->deaerators()->size() +
        root->thermal_capacitances()->size() +
        (root->immersed_reboilers() ? root->immersed_reboilers()->size() : 0U) +
        (root->point_kinetics_reactors() ? root->point_kinetics_reactors()->size() : 0U) +
        (root->heat_pipes() ? root->heat_pipes()->size() : 0U) +
        (root->electrical_machines() ? root->electrical_machines()->size() : 0U);
    const std::size_t connection_count =
        root->ideal_shaft_connections()->size() +
        root->two_phase_flow_connections()->size() +
        root->single_phase_compressible_flow_connections()->size() +
        root->finite_thermal_connections()->size() +
        root->steam_turbine_stage_groups()->size() +
        root->moisture_separator_reheaters()->size() +
        root->closed_feedwater_heaters()->size() +
        root->centrifugal_pumps()->size() +
        root->compressible_gas_compressors()->size() +
        root->compressible_gas_turbines()->size() +
        root->two_stream_heat_exchangers()->size() +
        root->multi_medium_recuperators()->size() +
        root->once_through_steam_generators()->size() +
        root->shell_and_tube_surface_condensers()->size() +
        root->condenser_air_removal_devices()->size() +
        root->pwr_u_tube_steam_generators()->size();
    const std::size_t device_block_count =
        physical_device_count + connection_count;
    for (std::size_t index = 0U; index < physical_device_count; ++index) {
        device_documents.push_back(nullptr);
        device_states.push_back(nullptr);
    }
    for (const ir::ActuatedRegulatingValve* device :
         *root->actuated_regulating_valves()) {
        if (device->flow_index() >= root->flows()->size()) {
            package_fail("model.simir device flow is outside the flow table");
        }
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        Json valve{
            {"full_open_loss_coefficient",
             device->full_open_loss_coefficient()},
            {"leakage_relative_flow_coefficient",
             device->leakage_relative_flow_coefficient()},
        };
        if (device->characteristic() ==
            ir::RegulatingValveCharacteristic::linear) {
            valve["characteristic"] = "linear";
            if (!device->characteristic_table()->empty()) {
                package_fail("model.simir linear valve unexpectedly has a table");
            }
        } else if (device->characteristic() ==
                   ir::RegulatingValveCharacteristic::equal_percentage) {
            valve["characteristic"] = "equal_percentage";
            valve["rangeability"] = device->rangeability();
            if (!device->characteristic_table()->empty()) {
                package_fail(
                    "model.simir equal-percentage valve unexpectedly has a table");
            }
        } else if (device->characteristic() ==
                   ir::RegulatingValveCharacteristic::tabulated) {
            valve["characteristic"] = "tabulated";
            Json table = Json::array();
            for (const ir::RegulatingValvePoint* point :
                 *device->characteristic_table()) {
                table.push_back({
                    {"opening", point->opening()},
                    {"relative_flow_coefficient",
                     point->relative_flow_coefficient()},
                });
            }
            valve["table"] = std::move(table);
        } else {
            package_fail("model.simir valve characteristic is unsupported");
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "actuated_regulating_valve_v1"},
            {"flow_path",
             root->flows()->Get(device->flow_index())->id()->str()},
            {"actuator",
             {{"time_constant_s", device->actuator_time_constant_s()},
              {"maximum_opening_rate_per_s",
               device->maximum_opening_rate_per_s()},
              {"minimum_opening", device->minimum_opening()},
              {"maximum_opening", device->maximum_opening()}}},
            {"valve", std::move(valve)},
        };
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"opening", device->initial_opening()},
        };
    }
    for (const ir::CheckValve* device : *root->check_valves()) {
        if (device->flow_index() >= root->flows()->size()) {
            package_fail("model.simir check-valve flow is outside the flow table");
        }
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null() ||
            device->initial_switch_count() != 0.0) {
            package_fail("model.simir check-valve block or initial state is invalid");
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "check_valve_v1"},
            {"flow_path",
             root->flows()->Get(device->flow_index())->id()->str()},
            {"valve",
             {{"open_loss_coefficient", device->open_loss_coefficient()},
              {"closed_leakage_relative_flow_coefficient",
               device->closed_leakage_relative_flow_coefficient()},
              {"opening_differential_pressure_pa",
               device->opening_differential_pressure_pa()},
              {"closing_differential_pressure_pa",
               device->closing_differential_pressure_pa()},
              {"closure_reverse_velocity_m_s",
               device->closure_reverse_velocity_m_s()},
              {"water_hammer_wave_speed_m_s",
               device->water_hammer_wave_speed_m_s()},
              {"water_hammer_decay_time_s",
               device->water_hammer_decay_time_s()},
              {"maximum_water_hammer_pressure_pa",
               device->maximum_water_hammer_pressure_pa()}}},
        };
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"open", device->initial_open()},
        };
    }
    for (const ir::DoubleInertiaTorsionalShaft* device :
         *root->double_inertia_torsional_shafts()) {
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        Json shaft_document{
            {"driver_inertia_kg_m2", device->driver_inertia_kg_m2()},
            {"load_inertia_kg_m2", device->load_inertia_kg_m2()},
            {"torsional_stiffness_nm_rad",
             device->torsional_stiffness_nm_rad()},
            {"torsional_damping_nm_s_rad",
             device->torsional_damping_nm_s_rad()},
            {"minimum_speed_rad_s", device->minimum_speed_rad_s()},
            {"maximum_speed_rad_s", device->maximum_speed_rad_s()},
            {"maximum_relative_angle_rad",
             device->maximum_relative_angle_rad()},
            {"maximum_torque_nm", device->maximum_torque_nm()},
            {"nominal_speed_rad_s", device->nominal_speed_rad_s()},
            {"maximum_brake_torque_nm", device->maximum_brake_torque_nm()},
            {"brake_engagement_speed_rad_s",
             device->brake_engagement_speed_rad_s()},
        };
        if (const auto* g=device->resistive_generator()) {
            shaft_document["resistive_generator"]={{"emf_constant_v_s_rad",g->emf_constant_v_s_rad()},
                {"internal_resistance_ohm",g->internal_resistance_ohm()},{"load_resistance_ohm",g->load_resistance_ohm()},
                {"minimum_load_resistance_ohm",g->minimum_load_resistance_ohm()},
                {"maximum_load_resistance_ohm",g->maximum_load_resistance_ohm()}};
        }
        if (device->driver_shaft_port_ids() != nullptr) {
            Json ports = Json::array();
            for (const flatbuffers::String* port_id :
                 *device->driver_shaft_port_ids()) {
                ports.push_back(port_id->str());
            }
            if (!ports.empty()) {
                shaft_document["driver_shaft_ports"] = std::move(ports);
            }
        }
        if (device->load_shaft_port_ids() != nullptr) {
            Json ports = Json::array();
            for (const flatbuffers::String* port_id :
                 *device->load_shaft_port_ids()) {
                ports.push_back(port_id->str());
            }
            if (!ports.empty()) {
                shaft_document["load_shaft_ports"] = std::move(ports);
            }
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "double_inertia_torsional_shaft_v1"},
            {"shaft", std::move(shaft_document)},
        };
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
             {"driver_speed_rad_s", device->initial_driver_speed_rad_s()},
             {"load_speed_rad_s", device->initial_load_speed_rad_s()},
             {"relative_angle_rad", device->initial_relative_angle_rad()},
             {"driver_brake_reaction_torque_nm",
              device->initial_driver_brake_reaction_torque_nm()},
             {"load_brake_reaction_torque_nm",
              device->initial_load_brake_reaction_torque_nm()},
             {"brake_command_state",
              device->initial_brake_command_state()},
             {"brake_locked_state",
              device->initial_brake_locked_state()},
         };
    }
    if(root->electrical_machines()) for(const auto* d:*root->electrical_machines()) {
        const auto block=d->block_index();
        if(root->model_ir_version()<electrical_machine_model_ir_version || block>=physical_device_count || !device_documents[block].is_null())
            package_fail("electrical machine version or block index invalid");
        devices::ElectricalMachineParameters p;
        p.kind=d->generator()?devices::ElectricalMachineKind::generator:devices::ElectricalMachineKind::motor;
        p.emf_constant_v_s_rad=d->emf_constant_v_s_rad();p.internal_resistance_ohm=d->internal_resistance_ohm();
        p.maximum_speed_rad_s=d->maximum_speed_rad_s();p.nominal_speed_rad_s=d->nominal_speed_rad_s();
        p.maximum_torque_nm=d->maximum_torque_nm();p.default_torque_nm=d->default_torque_nm();
        p.load_resistance_ohm=d->load_resistance_ohm();p.minimum_load_resistance_ohm=d->minimum_load_resistance_ohm();
        p.maximum_load_resistance_ohm=d->maximum_load_resistance_ohm();
        devices::validate_electrical_machine_parameters(p);
        device_documents[block]={{"id",d->id()->str()},{"type",d->generator()?"resistive_generator_v1":"electric_motor_v1"},
            {d->generator()?"generator":"motor",electrical_machine_source(p)}};
        device_states[block]={{"id",d->id()->str()},{"speed_rpm",d->initial_speed_rpm()}};
    }
    const auto initial_lumped = [&](std::size_t block,const std::string& id,const solver::EquationBlockDefinition& definition,const auto* values) {
        if(block>=physical_device_count || !device_documents[block].is_null() || !values || values->size()!=definition.descriptor().variables.size())
            package_fail("reactor/heat-pipe block index or initial vector invalid");
        Json state={{"id",id}};
        for(std::size_t i=0;i<definition.descriptor().variables.size();++i) state[definition.descriptor().variables[i].id]=values->Get(checked_uint32(i,"lumped initial coordinate"));
        device_states[block]=std::move(state);
    };
    if(root->point_kinetics_reactors()) for(const auto* d:*root->point_kinetics_reactors()) {
        if(root->model_ir_version()<reactor_heat_pipe_model_ir_version || d->delayed_neutron_fractions()->size()!=6 || d->delayed_neutron_decay_constants_per_s()->size()!=6)
            package_fail("reactor IR version or delayed group dimensions invalid");
        devices::ReactorPointKineticsBlockParameters p;
        auto& q=p.physics;
        std::copy(d->delayed_neutron_fractions()->begin(),d->delayed_neutron_fractions()->end(),q.delayed_neutron_fractions.begin());
        std::copy(d->delayed_neutron_decay_constants_per_s()->begin(),d->delayed_neutron_decay_constants_per_s()->end(),q.delayed_neutron_decay_constants_per_s.begin());
        q.prompt_generation_time_s=d->prompt_generation_time_s();q.fuel_heat_capacity_j_k=d->fuel_heat_capacity_j_k();
        q.structure_heat_capacity_j_k=d->structure_heat_capacity_j_k();q.fuel_to_structure_conductance_w_k=d->fuel_to_structure_conductance_w_k();
        q.fuel_feedback_pcm_per_k=d->fuel_feedback_pcm_per_k();q.structure_feedback_pcm_per_k=d->structure_feedback_pcm_per_k();
        q.reference_fuel_temperature_k=d->reference_fuel_temperature_k();q.reference_structure_temperature_k=d->reference_structure_temperature_k();
        q.decay_heat_fraction=d->decay_heat_fraction();q.decay_heat_time_constant_s=d->decay_heat_time_constant_s();
        p.nominal_power_w=d->nominal_power_w();p.maximum_power_w=d->maximum_power_w();p.minimum_temperature_k=d->minimum_temperature_k();p.maximum_temperature_k=d->maximum_temperature_k();
        p.minimum_external_reactivity_pcm=d->minimum_external_reactivity_pcm();p.maximum_external_reactivity_pcm=d->maximum_external_reactivity_pcm();
        const auto block=d->block_index();const auto definition=devices::make_reactor_point_kinetics_equation_block(p);
        initial_lumped(block,d->id()->str(),*definition,d->initial());
        device_documents[block]={{"id",d->id()->str()},{"type","reactor_point_kinetics_v1"},{"reactor",reactor_point_kinetics_source(p)}};
    }
    if(root->heat_pipes()) for(const auto* d:*root->heat_pipes()) {
        if(root->model_ir_version()<reactor_heat_pipe_model_ir_version) package_fail("heat-pipe IR version invalid");
        devices::HeatPipeBlockParameters p{{d->pipe_count(),d->evaporator_heat_capacity_per_pipe_j_k(),d->condenser_heat_capacity_per_pipe_j_k(),
            d->axial_conductance_per_pipe_w_k(),d->transport_capacity_per_pipe_w()},d->minimum_temperature_k(),d->maximum_temperature_k(),d->nominal_temperature_k()};
        const auto block=d->block_index();const auto definition=devices::make_heat_pipe_equation_block(p);
        initial_lumped(block,d->id()->str(),*definition,d->initial());
        device_documents[block]={{"id",d->id()->str()},{"type","heat_pipe_v1"},{"heat_pipe",heat_pipe_source(p)}};
    }
    if (root->immersed_reboilers()) {
        if(root->model_ir_version()<immersed_reboiler_model_ir_version)
            package_fail("immersed reboilers require model IR 58");
        for(const auto* device:*root->immersed_reboilers()) {
            const auto block=device->block_index();
            if(block>=physical_device_count || !device_documents[block].is_null() || device->initial()->size()!=13)
                package_fail("model.simir immersed reboiler ordering or initial state is invalid");
            const auto side=[](const ir::ReboilerSide* s) {
                return devices::ImmersedReboilerSideParameters{
                    .volume_m3=s->volume_m3(),.elevation_m=s->elevation_m(),.height_m=s->height_m(),
                    .inlet={s->inlet_height_m(),s->inlet_diameter_m()},.outlet={s->outlet_height_m(),s->outlet_diameter_m()},
                    .lower_heat_transfer_height_m=s->lower_heat_transfer_height_m(),
                    .upper_heat_transfer_height_m=s->upper_heat_transfer_height_m(),
                    .vapor_conductance_w_k=s->vapor_conductance_w_k(),.liquid_conductance_w_k=s->liquid_conductance_w_k(),
                    .fluid_system_id=s->fluid_system_id()->str()};
            };
            const devices::ImmersedReboilerParameters p{.hot=side(device->hot()),.cold=side(device->cold()),
                .wall_heat_capacity_j_k=device->wall_heat_capacity_j_k(),.minimum_wall_temperature_k=device->minimum_wall_temperature_k(),
                .maximum_wall_temperature_k=device->maximum_wall_temperature_k(),.nominal_wall_temperature_k=device->nominal_wall_temperature_k(),
                .maximum_heat_flow_w=device->maximum_heat_flow_w()};
            device_documents[block]={{"id",device->id()->str()},{"type","immersed_reboiler_v1"},{"reboiler",immersed_reboiler_source(p)}};
            const auto state=[&](flatbuffers::uoffset_t offset){return Json{{"pressure_pa",device->initial()->Get(offset)},
                {"void_fraction",device->initial()->Get(offset+1)},{"vapor_enthalpy_j_kg",device->initial()->Get(offset+2)},
                {"liquid_enthalpy_j_kg",device->initial()->Get(offset+3)}};};
            Json heat=Json::array(); for(flatbuffers::uoffset_t i=9;i<13;++i) heat.push_back(device->initial()->Get(i));
            device_states[block]={{"id",device->id()->str()},{"hot",state(0)},{"cold",state(4)},
                {"wall_temperature_k",device->initial()->Get(8)},{"heat_flow_w",heat}};
        }
    }
    for (const ir::TwoPhaseControlVolume* device :
         *root->two_phase_control_volumes()) {
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        Json fluid_ports = Json::array();
        for (const flatbuffers::String* port_id : *device->fluid_port_ids()) {
            fluid_ports.push_back(port_id->str());
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "two_phase_control_volume_v1"},
            {"fluid_system", device->fluid_system_id()->str()},
            {"control_volume",
             {{"volume_m3", device->volume_m3()},
              {"elevation_m", device->elevation_m()},
              {"fluid_ports", std::move(fluid_ports)}}},
        };
        if (const auto* geometry = device->vessel_geometry()) {
            if (root->model_ir_version() < open_vessel_model_ir_version) {
                package_fail("open vessel geometry requires model IR version 56 or newer");
            }
            Json nozzles = Json::array();
            std::vector<std::string> nozzle_ids;
            for (const auto* nozzle : *geometry->nozzles()) {
                nozzles.push_back({{"id", nozzle->id()->str()},
                    {"center_height_m", nozzle->center_height_m()}, {"diameter_m", nozzle->diameter_m()}});
                nozzle_ids.push_back(nozzle->id()->str());
            }
            std::vector<std::string> declared_ids;
            for (const auto* id : *device->fluid_port_ids()) declared_ids.push_back(id->str());
            if (nozzle_ids != declared_ids) package_fail("open vessel nozzle and fluid port IDs are inconsistent");
            auto& volume = device_documents[device->block_index()]["control_volume"];
            volume.erase("fluid_ports");
            volume["port_model"] = "open_nozzle";
            volume["height_m"] = geometry->height_m();
            volume["nozzles"] = std::move(nozzles);
        }
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"pressure_pa", device->initial_pressure_pa()},
            {"void_fraction", device->initial_void_fraction()},
            {"vapor_enthalpy_j_kg",
             device->initial_vapor_enthalpy_j_kg()},
            {"liquid_enthalpy_j_kg",
             device->initial_liquid_enthalpy_j_kg()},
        };
    }
    for (const ir::SinglePhaseCompressibleControlVolume* device :
         *root->single_phase_compressible_control_volumes()) {
        const bool helium_xenon =
            device->medium() == ir::FluidMedium::helium_xenon_mixture &&
            device->phase_capability() == ir::FluidPhaseCapability::gas &&
            device->property_backend() != nullptr &&
            device->property_backend()->string_view() ==
                "pts_hexe_ideal_monatomic_v1" &&
            device->property_configuration() != nullptr;
        const bool carbon_dioxide =
            device->medium() == ir::FluidMedium::carbon_dioxide &&
            (device->phase_capability() ==
                 ir::FluidPhaseCapability::gas ||
             device->phase_capability() ==
                 ir::FluidPhaseCapability::supercritical ||
             device->phase_capability() ==
                 ir::FluidPhaseCapability::gas_supercritical) &&
            device->property_backend() != nullptr &&
            is_supported_carbon_dioxide_backend(
                device->property_backend()->string_view()) &&
            device->property_configuration() == nullptr;
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null() ||
            (!helium_xenon && !carbon_dioxide)) {
            package_fail(
                "model.simir single-phase compressible device is invalid");
        }
        Json fluid_ports = Json::array();
        for (const flatbuffers::String* port_id : *device->fluid_port_ids()) {
            fluid_ports.push_back(port_id->str());
        }
        const std::string component_type_id =
            device->component_type_id()->str();
        if (component_type_id !=
                "single_phase_compressible_control_volume_v1" &&
            component_type_id != "electric_heater_v1" && component_type_id != "single_phase_heat_receiver_v1") {
            package_fail(
                "model.simir single-phase compressible component type is invalid");
        }
        Json control_volume_document{
            {"volume_m3", device->volume_m3()},
            {"elevation_m", device->elevation_m()},
            {"phase_capability",
             device->phase_capability() ==
                     ir::FluidPhaseCapability::supercritical
                 ? "supercritical"
                 : device->phase_capability() ==
                           ir::FluidPhaseCapability::gas_supercritical
                     ? "gas_supercritical"
                     : "gas"},
        };
        if (component_type_id ==
            "single_phase_compressible_control_volume_v1") {
            control_volume_document["fluid_ports"] = std::move(fluid_ports);
        } else if (fluid_ports != Json::array({"inlet", "outlet"})) {
            package_fail(
                "model.simir electric heater fluid ports are not inlet/outlet");
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", component_type_id},
            {"fluid_system", device->fluid_system_id()->str()},
            {"control_volume", std::move(control_volume_document)},
        };
        if (component_type_id == "electric_heater_v1" || component_type_id == "single_phase_heat_receiver_v1") {
            const auto key=component_type_id=="single_phase_heat_receiver_v1" ? "heat_receiver" : "electric_heater";
            device_documents[device->block_index()][key] = {
                {"rated_electrical_power_w",
                 device->maximum_input_power_w()},
                {"electrical_to_fluid_efficiency",
                 device->input_heat_efficiency()},
            };
            if (device->structure_heat_capacity_j_k() > 0.0) {
                auto& heater = device_documents[device->block_index()][key];
                if(component_type_id=="single_phase_heat_receiver_v1") {
                    heater.erase("rated_electrical_power_w");heater.erase("electrical_to_fluid_efficiency");
                }
                heater["structure_heat_capacity_j_k"] =
                    device->structure_heat_capacity_j_k();
                heater["structure_to_fluid_conductance_w_k"] =
                    device->structure_to_fluid_conductance_w_k();
                heater["minimum_structure_temperature_k"] =
                    device->minimum_structure_temperature_k();
                heater["maximum_structure_temperature_k"] =
                    device->maximum_structure_temperature_k();
                heater["nominal_structure_temperature_k"] =
                    device->nominal_structure_temperature_k();
                if (device->structure_to_fluid_correlation() != nullptr) {
                    const auto* correlation =
                        device->structure_to_fluid_correlation();
                    heater["design_mass_flow_kg_s"] =
                        device->design_mass_flow_kg_s();
                    heater["structure_to_fluid_correlation"] = {
                        {"reference_pressure_pa",
                         correlation->reference_pressure_pa()},
                        {"reference_temperature_k",
                         correlation->reference_temperature_k()},
                        {"heat_transfer_mass_flow_exponent",
                         correlation->heat_transfer_mass_flow_exponent()},
                        {"heat_transfer_temperature_exponent",
                         correlation->heat_transfer_temperature_exponent()},
                        {"heat_transfer_pressure_exponent",
                         correlation->heat_transfer_pressure_exponent()},
                        {"pressure_drop_mass_flow_exponent",
                         correlation->pressure_drop_mass_flow_exponent()},
                        {"pressure_drop_temperature_exponent",
                         correlation->pressure_drop_temperature_exponent()},
                        {"pressure_drop_pressure_exponent",
                         correlation->pressure_drop_pressure_exponent()},
                        {"heat_transfer_model",
                         correlation->heat_transfer_model() ==
                                 ir::SinglePhaseHeatTransferModel::
                                     reynolds_prandtl
                             ? "reynolds_prandtl"
                             : "design_point_power_law"},
                        {"flow_area_m2", correlation->flow_area_m2()},
                        {"hydraulic_diameter_m",
                         correlation->hydraulic_diameter_m()},
                        {"minimum_heat_transfer_multiplier",
                         correlation->minimum_heat_transfer_multiplier()},
                        {"maximum_heat_transfer_multiplier",
                         correlation->maximum_heat_transfer_multiplier()},
                    };
                }
            }
        }
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"pressure_pa", device->initial_pressure_pa()},
            {"specific_enthalpy_j_kg",
             device->initial_specific_enthalpy_j_kg()},
        };
        if (device->structure_heat_capacity_j_k() > 0.0) {
            device_states[device->block_index()][
                "structure_temperature_k"] =
                device->initial_structure_temperature_k();
        }
    }
    for (const ir::SurgeTank* device : *root->surge_tanks()) {
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        Json fluid_ports = Json::array();
        for (const ir::SurgeTankFluidPort* port : *device->fluid_ports()) {
            fluid_ports.push_back({
                {"id", port->id()->str()},
                {"elevation_m", port->elevation_m()},
            });
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "surge_tank_v1"},
            {"fluid_system", device->fluid_system_id()->str()},
            {"surge_tank",
             {{"total_volume_m3", device->total_volume_m3()},
              {"cross_section_area_m2",
               device->cross_section_area_m2()},
              {"bottom_elevation_m", device->bottom_elevation_m()},
              {"minimum_liquid_level_m",
               device->minimum_liquid_level_m()},
              {"maximum_liquid_level_m",
               device->maximum_liquid_level_m()},
              {"nominal_liquid_level_m",
               device->nominal_liquid_level_m()},
              {"reference_cover_gas_pressure_pa",
               device->reference_cover_gas_pressure_pa()},
              {"cover_gas_polytropic_exponent",
               device->cover_gas_polytropic_exponent()},
              {"minimum_cover_gas_pressure_pa",
               device->minimum_cover_gas_pressure_pa()},
              {"maximum_cover_gas_pressure_pa",
               device->maximum_cover_gas_pressure_pa()},
               {"minimum_liquid_temperature_k",
                device->minimum_liquid_temperature_k()},
               {"maximum_liquid_temperature_k",
                device->maximum_liquid_temperature_k()},
               {"nominal_liquid_temperature_k",
                device->nominal_liquid_temperature_k()},
              {"maximum_liquid_mass_flow_kg_s",
               device->maximum_liquid_mass_flow_kg_s()},
              {"fluid_ports", std::move(fluid_ports)}}},
        };
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"cover_gas_pressure_pa",
             device->initial_cover_gas_pressure_pa()},
            {"liquid_level_m", device->initial_liquid_level_m()},
            {"liquid_temperature_k",
             device->initial_liquid_temperature_k()},
        };
    }
    for (const ir::Deaerator* device : *root->deaerators()) {
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        if (device->liquid_outlet_hydrostatic_enabled() &&
            root->model_ir_version() < vessel_outlet_pressure_model_ir_version) {
            package_fail("liquid outlet hydrostatic pressure requires model IR 59");
        }
        const bool flash_tank = device->drain_flash_separation();
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", flash_tank ? "flash_tank_v1" : "deaerator_v1"},
            {"fluid_system", device->fluid_system_id()->str()},
            {flash_tank ? "flash_tank" : "deaerator",
             {{"total_volume_m3", device->total_volume_m3()},
              {"cross_section_area_m2",
               device->cross_section_area_m2()},
              {"minimum_liquid_level_m",
               device->minimum_liquid_level_m()},
              {"maximum_liquid_level_m",
               device->maximum_liquid_level_m()},
              {"nominal_liquid_level_m",
               device->nominal_liquid_level_m()},
              {"minimum_pressure_pa", device->minimum_pressure_pa()},
              {"maximum_pressure_pa", device->maximum_pressure_pa()},
              {"nominal_pressure_pa", device->nominal_pressure_pa()},
              {"liquid_subcooling_k", device->liquid_subcooling_k()},
              {"phase_equilibration_time_s",
               device->phase_equilibration_time_s()},
              {"direct_contact_conductance_w_k",
               device->direct_contact_conductance_w_k()},
              {"maximum_total_mass_flow_kg_s",
               device->maximum_total_mass_flow_kg_s()}}},
        };
        if (device->liquid_outlet_hydrostatic_enabled()) {
            device_documents[device->block_index()]
                [flash_tank ? "flash_tank" : "deaerator"]
                ["liquid_outlet_elevation_m"] = device->liquid_outlet_elevation_m();
        }
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"pressure_pa", device->initial_pressure_pa()},
            {"liquid_level_fraction",
             device->initial_liquid_level_fraction()},
        };
    }
    for (const ir::ThermalCapacitance* device :
         *root->thermal_capacitances()) {
        if (device->block_index() >= physical_device_count ||
            !device_documents[device->block_index()].is_null()) {
            package_fail("model.simir device block ordering is invalid");
        }
        Json thermal_ports = Json::array();
        for (const flatbuffers::String* port_id : *device->thermal_port_ids()) {
            thermal_ports.push_back(port_id->str());
        }
        device_documents[device->block_index()] = {
            {"id", device->id()->str()},
            {"type", "thermal_capacitance_v1"},
            {"thermal_capacitance",
             {{"heat_capacity_j_k", device->heat_capacity_j_k()},
              {"minimum_temperature_k", device->minimum_temperature_k()},
              {"maximum_temperature_k", device->maximum_temperature_k()},
              {"nominal_temperature_k", device->nominal_temperature_k()},
              {"thermal_ports", std::move(thermal_ports)}}},
        };
        device_states[device->block_index()] = {
            {"id", device->id()->str()},
            {"temperature_k", device->initial_temperature_k()},
        };
    }
    for (std::size_t index = 0U; index < physical_device_count; ++index) {
        if (device_documents[index].is_null() || device_states[index].is_null()) {
            package_fail("model.simir device block ordering is incomplete");
        }
    }
    Json connection_documents = Json::array();
    Json connection_states = Json::array();
    for (std::size_t index = 0U; index < connection_count; ++index) {
        connection_documents.push_back(nullptr);
        connection_states.push_back(nullptr);
    }
    const auto fluid_endpoint_json = [](
        const ir::TwoPhaseFluidEndpoint* endpoint) {
        if (endpoint == nullptr || endpoint->component_id() == nullptr ||
            endpoint->medium() != ir::FluidMedium::water_steam ||
            (endpoint->phase_capability() !=
                 ir::FluidPhaseCapability::liquid &&
             endpoint->phase_capability() !=
                 ir::FluidPhaseCapability::vapor &&
             endpoint->phase_capability() !=
                 ir::FluidPhaseCapability::liquid_vapor)) {
            package_fail(
                "model.simir fluid endpoint medium or phase set is unsupported");
        }
        if (endpoint->kind() == ir::FluidEndpointKind::network_node) {
            if (endpoint->port_id() != nullptr &&
                !endpoint->port_id()->string_view().empty()) {
                package_fail(
                    "model.simir node fluid endpoint has a device port");
            }
            return Json{{"pipe_segment", endpoint->component_id()->str()}};
        }
        if (endpoint->kind() == ir::FluidEndpointKind::equation_block &&
            endpoint->port_id() != nullptr &&
            !endpoint->port_id()->string_view().empty()) {
            return Json{
                {"device", endpoint->component_id()->str()},
                {"port", endpoint->port_id()->str()},
            };
        }
        package_fail("model.simir fluid endpoint kind is unsupported");
    };
    const auto phase_change_correlation_json = [] (
        const ir::PhaseChangeHeatTransferCorrelation* correlation) {
        if (correlation == nullptr) {
            return Json{};
        }
        std::string model;
        if (correlation->model() == ir::PhaseChangeHeatTransferModel::
                nusselt_film_condensation) {
            model = "nusselt_film_condensation";
        } else if (correlation->model() == ir::PhaseChangeHeatTransferModel::
                       rohsenow_nucleate_boiling) {
            model = "rohsenow_nucleate_boiling";
        } else {
            package_fail(
                "model.simir phase-change heat-transfer model is unsupported");
        }
        Json document{
            {"model", model},
            {"reference_pressure_pa", correlation->reference_pressure_pa()},
            {"reference_wall_temperature_k",
             correlation->reference_wall_temperature_k()},
            {"minimum_temperature_difference_k",
             correlation->minimum_temperature_difference_k()},
            {"minimum_heat_transfer_multiplier",
             correlation->minimum_heat_transfer_multiplier()},
            {"maximum_heat_transfer_multiplier",
             correlation->maximum_heat_transfer_multiplier()},
        };
        // Do not export a boiling-only setting for condensation.
        if (model == "rohsenow_nucleate_boiling") {
            document["boiling_prandtl_exponent"] = correlation->boiling_prandtl_exponent();
        }
        return document;
    };
    const auto compressible_endpoint_json = [](
        const ir::SinglePhaseCompressibleFluidEndpoint* endpoint) {
        const bool helium_xenon_gas = endpoint != nullptr &&
            endpoint->medium() == ir::FluidMedium::helium_xenon_mixture &&
            endpoint->phase_capability() == ir::FluidPhaseCapability::gas;
        const bool water_liquid = endpoint != nullptr &&
            endpoint->medium() == ir::FluidMedium::water_steam &&
            endpoint->phase_capability() == ir::FluidPhaseCapability::liquid;
        const bool carbon_dioxide = endpoint != nullptr &&
            endpoint->medium() == ir::FluidMedium::carbon_dioxide &&
            (endpoint->phase_capability() ==
                 ir::FluidPhaseCapability::gas ||
             endpoint->phase_capability() ==
                 ir::FluidPhaseCapability::supercritical ||
             endpoint->phase_capability() ==
                 ir::FluidPhaseCapability::gas_supercritical);
        if (endpoint == nullptr || endpoint->component_id() == nullptr ||
            endpoint->port_id() == nullptr ||
            endpoint->component_id()->string_view().empty() ||
            endpoint->port_id()->string_view().empty() ||
            (!helium_xenon_gas && !water_liquid && !carbon_dioxide)) {
            package_fail(
                "model.simir single-phase compressible endpoint is invalid");
        }
        return Json{
            {"device", endpoint->component_id()->str()},
            {"port", endpoint->port_id()->str()},
        };
    };
    for (const ir::IdealShaftConnection* connection :
         *root->ideal_shaft_connections()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "ideal_shaft_connection_v1"},
            {"from",
             {{"device", connection->from_device_id()->str()},
              {"port", connection->from_port_id()->str()}}},
            {"to",
             {{"device", connection->to_device_id()->str()},
              {"port", connection->to_port_id()->str()}}},
            {"maximum_torque_nm", connection->maximum_torque_nm()},
            {"nominal_speed_rad_s", connection->nominal_speed_rad_s()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"transmitted_torque_nm",
             connection->initial_transmitted_torque_nm()},
        };
    }
    for (const ir::TwoPhaseFlowConnection* connection :
         *root->two_phase_flow_connections()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const Json from = fluid_endpoint_json(connection->from_endpoint());
        const Json to = fluid_endpoint_json(connection->to_endpoint());
        const auto from_phases = static_cast<unsigned char>(
            connection->from_endpoint()->phase_capability());
        const auto to_phases = static_cast<unsigned char>(
            connection->to_endpoint()->phase_capability());
        if ((from_phases & to_phases) == 0U) {
            package_fail(
                "model.simir fluid connection endpoints have disjoint phase sets");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "two_phase_flow_connection_v1"},
            {"fluid_system", connection->fluid_system_id()->str()},
            {"from", from},
            {"to", to},
            {"length_m", connection->length_m()},
            {"hydraulic_diameter_m", connection->hydraulic_diameter_m()},
            {"area_m2", connection->area_m2()},
            {"roughness_m", connection->roughness_m()},
            {"local_loss_coefficient",
             connection->local_loss_coefficient()},
            {"local_loss_direction", "bidirectional_symmetric"},
            {"local_loss_source", connection->local_loss_source()->str()},
            {"design_mass_flux_kg_m2_s",
             connection->design_mass_flux_kg_m2_s()},
        };
        if (connection->inlet_vapor_pickup_fraction() != 1.0) {
            if (root->model_ir_version() < wet_pickup_model_ir_version) package_fail("wet pickup requires model IR 65");
            connection_documents[index]["inlet_vapor_pickup_fraction"] = connection->inlet_vapor_pickup_fraction();
        }
        if (const ir::TwoPhaseConnectionRegulatingValve* valve =
                connection->regulating_valve();
            valve != nullptr) {
            if (valve->characteristic_table() == nullptr) {
                package_fail(
                    "model.simir connection regulating valve has no characteristic table");
            }
            Json valve_json{
                {"full_open_loss_coefficient",
                 valve->full_open_loss_coefficient()},
                {"leakage_relative_flow_coefficient",
                 valve->leakage_relative_flow_coefficient()},
                {"minimum_opening", valve->minimum_opening()},
                {"maximum_opening", valve->maximum_opening()},
                {"default_opening", valve->default_opening()},
            };
            if (valve->characteristic() ==
                ir::RegulatingValveCharacteristic::linear) {
                valve_json["characteristic"] = "linear";
                if (!valve->characteristic_table()->empty()) {
                    package_fail(
                        "model.simir linear connection valve unexpectedly has a table");
                }
            } else if (valve->characteristic() ==
                       ir::RegulatingValveCharacteristic::equal_percentage) {
                valve_json["characteristic"] = "equal_percentage";
                valve_json["rangeability"] = valve->rangeability();
                if (!valve->characteristic_table()->empty()) {
                    package_fail(
                        "model.simir equal-percentage connection valve unexpectedly has a table");
                }
            } else if (valve->characteristic() ==
                       ir::RegulatingValveCharacteristic::tabulated) {
                valve_json["characteristic"] = "tabulated";
                Json table = Json::array();
                for (const ir::RegulatingValvePoint* point :
                     *valve->characteristic_table()) {
                    table.push_back({
                        {"opening", point->opening()},
                        {"relative_flow_coefficient",
                         point->relative_flow_coefficient()},
                    });
                }
                valve_json["table"] = std::move(table);
            } else {
                package_fail(
                    "model.simir connection valve characteristic is unsupported");
            }
            connection_documents[index]["regulating_valve"] =
                std::move(valve_json);
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
        };
    }
    for (const ir::SinglePhaseCompressibleFlowConnection* connection :
         *root->single_phase_compressible_flow_connections()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "single_phase_compressible_flow_connection_v1"},
            {"fluid_system", connection->fluid_system_id()->str()},
            {"from", compressible_endpoint_json(connection->from_endpoint())},
            {"to", compressible_endpoint_json(connection->to_endpoint())},
            {"flow_inertia_pa_s2_kg",
             connection->flow_inertia_pa_s2_kg()},
            {"linear_resistance_pa_s_kg",
             connection->linear_resistance_pa_s_kg()},
            {"upwind_smoothing_mass_flow_kg_s",
             connection->upwind_smoothing_mass_flow_kg_s()},
            {"maximum_mass_flow_kg_s",
             connection->maximum_mass_flow_kg_s()},
        };
        if(connection->regulating_valve()) {
            if(root->model_ir_version()<compressible_valve_model_ir_version) package_fail("compressible valve IR version invalid");
            connection_documents[index]["valve_flow_area_m2"]=connection->valve_flow_area_m2();
            connection_documents[index]["regulating_valve"]=unpack_connection_valve(*connection->regulating_valve());
        } else if(connection->valve_flow_area_m2()!=0.0) package_fail("compressible valve area without valve");
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
        };
    }
    for (const ir::CompressibleGasCompressor* connection :
         *root->compressible_gas_compressors()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const ir::ShaftPowerEndpoint* shaft = connection->shaft_endpoint();
        const ir::CompressibleRotatingMachinePerformanceMap* map =
            connection->performance_map();
        const ir::CompressibleRotatingMachineReferenceState* reference =
            connection->reference_state();
        if (shaft == nullptr || shaft->component_id() == nullptr ||
            shaft->port_id() == nullptr ||
            shaft->component_id()->string_view().empty() ||
            shaft->port_id()->string_view().empty() || map == nullptr ||
            reference == nullptr || map->corrected_speed_ratios() == nullptr ||
            map->corrected_mass_flow_ratios() == nullptr ||
            map->pressure_ratios() == nullptr ||
            map->isentropic_efficiencies() == nullptr) {
            package_fail("model.simir compressor definition is incomplete");
        }
        const auto vector_json = [](const auto* values) {
            Json result = Json::array();
            for (const double value : *values) {
                result.push_back(value);
            }
            return result;
        };
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "compressible_gas_compressor_v1"},
            {"fluid_system", connection->fluid_system_id()->str()},
            {"inlet",
             compressible_endpoint_json(connection->inlet_endpoint())},
            {"outlet",
             compressible_endpoint_json(connection->outlet_endpoint())},
            {"shaft",
             {{"device", shaft->component_id()->str()},
              {"port", shaft->port_id()->str()}}},
            {"performance_map",
             {{"corrected_speed_ratios",
               vector_json(map->corrected_speed_ratios())},
              {"corrected_mass_flow_ratios",
               vector_json(map->corrected_mass_flow_ratios())},
              {"pressure_ratios", vector_json(map->pressure_ratios())},
              {"isentropic_efficiencies",
               vector_json(map->isentropic_efficiencies())}}},
            {"reference_state",
             {{"inlet_pressure_pa", reference->inlet_pressure_pa()},
              {"inlet_temperature_k", reference->inlet_temperature_k()},
              {"mass_flow_kg_s", reference->mass_flow_kg_s()},
              {"speed_rad_s", reference->speed_rad_s()}}},
            {"mechanical_efficiency", connection->mechanical_efficiency()},
            {"maximum_mass_flow_kg_s",
             connection->maximum_mass_flow_kg_s()},
            {"maximum_torque_nm", connection->maximum_torque_nm()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
            {"transmitted_torque_nm",
             connection->initial_transmitted_torque_nm()},
        };
    }
    for (const ir::CompressibleGasTurbine* connection :
         *root->compressible_gas_turbines()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const ir::ShaftPowerEndpoint* shaft = connection->shaft_endpoint();
        const ir::CompressibleRotatingMachinePerformanceMap* map =
            connection->performance_map();
        const ir::CompressibleRotatingMachineReferenceState* reference =
            connection->reference_state();
        if (shaft == nullptr || shaft->component_id() == nullptr ||
            shaft->port_id() == nullptr ||
            shaft->component_id()->string_view().empty() ||
            shaft->port_id()->string_view().empty() || map == nullptr ||
            reference == nullptr || map->corrected_speed_ratios() == nullptr ||
            map->corrected_mass_flow_ratios() == nullptr ||
            map->pressure_ratios() == nullptr ||
            map->isentropic_efficiencies() == nullptr) {
            package_fail("model.simir gas-turbine definition is incomplete");
        }
        const auto vector_json = [](const auto* values) {
            Json result = Json::array();
            for (const double value : *values) {
                result.push_back(value);
            }
            return result;
        };
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "compressible_gas_turbine_v1"},
            {"fluid_system", connection->fluid_system_id()->str()},
            {"inlet",
             compressible_endpoint_json(connection->inlet_endpoint())},
            {"outlet",
             compressible_endpoint_json(connection->outlet_endpoint())},
            {"shaft",
             {{"device", shaft->component_id()->str()},
              {"port", shaft->port_id()->str()}}},
            {"performance_map",
             {{"corrected_speed_ratios",
               vector_json(map->corrected_speed_ratios())},
              {"corrected_mass_flow_ratios",
               vector_json(map->corrected_mass_flow_ratios())},
              {"pressure_ratios", vector_json(map->pressure_ratios())},
              {"isentropic_efficiencies",
               vector_json(map->isentropic_efficiencies())}}},
            {"reference_state",
             {{"inlet_pressure_pa", reference->inlet_pressure_pa()},
              {"inlet_temperature_k", reference->inlet_temperature_k()},
              {"mass_flow_kg_s", reference->mass_flow_kg_s()},
              {"speed_rad_s", reference->speed_rad_s()}}},
            {"mechanical_efficiency", connection->mechanical_efficiency()},
            {"maximum_mass_flow_kg_s",
             connection->maximum_mass_flow_kg_s()},
            {"maximum_torque_nm", connection->maximum_torque_nm()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
            {"transmitted_torque_nm",
             connection->initial_transmitted_torque_nm()},
        };
    }
    for (const ir::FiniteThermalConnection* connection :
         *root->finite_thermal_connections()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const auto endpoint_json = [](const ir::ThermalEndpoint* endpoint) {
            if (endpoint == nullptr || endpoint->component_id() == nullptr ||
                endpoint->port_id() == nullptr ||
                endpoint->component_id()->string_view().empty() ||
                endpoint->port_id()->string_view().empty()) {
                package_fail("model.simir thermal endpoint is incomplete");
            }
            if (endpoint->temperature_model() !=
                    ir::ThermalTemperatureModel::explicit_temperature &&
                endpoint->temperature_model() !=
                    ir::ThermalTemperatureModel::vapor_temperature_ph &&
                endpoint->temperature_model() !=
                    ir::ThermalTemperatureModel::liquid_temperature_ph &&
                endpoint->temperature_model() != ir::ThermalTemperatureModel::
                    two_phase_volume_weighted_temperature_ph) {
                package_fail(
                    "model.simir thermal endpoint model is unsupported");
            }
            return Json{
                {"device", endpoint->component_id()->str()},
                {"port", endpoint->port_id()->str()},
            };
        };
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "finite_thermal_connection_v1"},
            {"from", endpoint_json(connection->from_endpoint())},
            {"to", endpoint_json(connection->to_endpoint())},
            {"conductance_w_k", connection->conductance_w_k()},
            {"maximum_heat_flow_w", connection->maximum_heat_flow_w()},
        };
        if (const auto* contact = connection->vessel_contact()) {
            if (root->model_ir_version() < vessel_heat_contact_model_ir_version)
                package_fail("vessel heat contact requires model IR version 57");
            connection_documents[index]["vessel_contact"] = {
                {"area_distribution", "uniform_height"},
                {"lower_height_m", contact->lower_height_m()},
                {"upper_height_m", contact->upper_height_m()},
            };
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"heat_flow_w", connection->initial_heat_flow_w()},
        };
    }
    for (const ir::SteamTurbineStageGroup* connection :
         *root->steam_turbine_stage_groups()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const Json inlet = fluid_endpoint_json(connection->inlet_endpoint());
        const Json outlet = fluid_endpoint_json(connection->outlet_endpoint());
        if ((static_cast<unsigned char>(
                 connection->inlet_endpoint()->phase_capability()) &
             static_cast<unsigned char>(ir::FluidPhaseCapability::vapor)) == 0U ||
            (static_cast<unsigned char>(
                 connection->outlet_endpoint()->phase_capability()) &
             static_cast<unsigned char>(ir::FluidPhaseCapability::vapor)) == 0U) {
            package_fail(
                "model.simir steam-turbine endpoint is not vapor-capable");
        }
        const ir::ShaftPowerEndpoint* shaft = connection->shaft_endpoint();
        if (shaft == nullptr || shaft->component_id() == nullptr ||
            shaft->port_id() == nullptr ||
            shaft->component_id()->string_view().empty() ||
            shaft->port_id()->string_view().empty()) {
            package_fail("model.simir steam-turbine shaft endpoint is incomplete");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "steam_turbine_stage_group_v1"},
            {"inlet", inlet},
            {"outlet", outlet},
            {"shaft",
             {{"device", shaft->component_id()->str()},
              {"port", shaft->port_id()->str()}}},
            {"design_inlet_pressure_pa",
             connection->design_inlet_pressure_pa()},
            {"design_outlet_pressure_pa",
             connection->design_outlet_pressure_pa()},
            {"design_inlet_temperature_k",
             connection->design_inlet_temperature_k()},
            {"design_mass_flow_kg_s", connection->design_mass_flow_kg_s()},
            {"isentropic_efficiency", connection->isentropic_efficiency()},
            {"mechanical_efficiency", connection->mechanical_efficiency()},
            {"inlet_wet_steam_alarm_quality",
             connection->inlet_wet_steam_alarm_quality()},
            {"inlet_wet_steam_trip_quality",
             connection->inlet_wet_steam_trip_quality()},
            {"minimum_exhaust_quality",
             connection->minimum_exhaust_quality()},
            {"wetness_efficiency_loss_coefficient",
             connection->wetness_efficiency_loss_coefficient()},
            {"maximum_mass_flow_kg_s",
             connection->maximum_mass_flow_kg_s()},
            {"maximum_torque_nm", connection->maximum_torque_nm()},
            {"nominal_speed_rad_s", connection->nominal_speed_rad_s()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
            {"transmitted_torque_nm",
             connection->initial_transmitted_torque_nm()},
        };
    }
    for (const ir::SteamTurbineStageGroup* connection : *root->steam_turbine_stage_groups()) {
        if (!connection->efficiency_map() && !connection->efficiency_includes_wetness()) continue;
        if (root->model_ir_version() < steam_efficiency_model_ir_version)
            package_fail("model.simir steam-turbine efficiency settings require IR61");
        auto& source = connection_documents[connection->block_index()-physical_device_count];
        if (const auto* map = connection->efficiency_map()) {
            if (!map->speed_ratios() || !map->mass_flow_ratios() || !map->isentropic_efficiencies())
                package_fail("model.simir steam-turbine efficiency table is incomplete");
            const auto values = [](const flatbuffers::Vector<double>* v) {
                return Json(std::vector<double>(v->begin(),v->end()));
            };
            source["efficiency_model"]="flow_speed_table";
            source.erase("isentropic_efficiency");
            source["efficiency_map"]={{"speed_ratios",values(map->speed_ratios())},
                {"mass_flow_ratios",values(map->mass_flow_ratios())},
                {"isentropic_efficiencies",values(map->isentropic_efficiencies())}};
        }
        if (connection->efficiency_includes_wetness()) {
            source["wetness_correction"]="included_in_efficiency";
            source.erase("wetness_efficiency_loss_coefficient");
        }
    }
    for (const ir::MoistureSeparatorReheater* connection :
         *root->moisture_separator_reheaters()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "moisture_separator_reheater_v1"},
            {"wet_steam_in",
             fluid_endpoint_json(connection->wet_steam_in_endpoint())},
            {"reheated_steam_out",
             fluid_endpoint_json(connection->reheated_steam_out_endpoint())},
            {"separator_drain_out",
             fluid_endpoint_json(connection->separator_drain_out_endpoint())},
            {"heating_steam_in",
             fluid_endpoint_json(connection->heating_steam_in_endpoint())},
            {"heating_drain_out",
             fluid_endpoint_json(connection->heating_drain_out_endpoint())},
            {"design_main_steam_mass_flow_kg_s",
             connection->design_main_steam_mass_flow_kg_s()},
            {"design_main_steam_pressure_drop_pa",
             connection->design_main_steam_pressure_drop_pa()},
            {"design_wet_steam_temperature_k",
             connection->design_wet_steam_temperature_k()},
            {"separation_efficiency", connection->separation_efficiency()},
            {"design_heating_steam_mass_flow_kg_s",
             connection->design_heating_steam_mass_flow_kg_s()},
            {"design_heating_steam_pressure_drop_pa",
             connection->design_heating_steam_pressure_drop_pa()},
            {"design_heating_steam_temperature_k",
             connection->design_heating_steam_temperature_k()},
            {"reheat_effectiveness", connection->reheat_effectiveness()},
            {"minimum_wet_steam_inlet_quality",
             connection->minimum_wet_steam_inlet_quality()},
            {"minimum_reheated_steam_quality",
             connection->minimum_reheated_steam_quality()},
            {"maximum_main_steam_mass_flow_kg_s",
             connection->maximum_main_steam_mass_flow_kg_s()},
            {"maximum_heating_steam_mass_flow_kg_s",
             connection->maximum_heating_steam_mass_flow_kg_s()},
            {"maximum_reheated_steam_temperature_k",
             connection->maximum_reheated_steam_temperature_k()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"wet_steam_inlet_mass_flow_kg_s",
             connection->initial_wet_steam_inlet_mass_flow_kg_s()},
            {"separated_drain_mass_flow_kg_s",
             connection->initial_separated_drain_mass_flow_kg_s()},
            {"reheated_steam_mass_flow_kg_s",
             connection->initial_reheated_steam_mass_flow_kg_s()},
            {"heating_steam_mass_flow_kg_s",
             connection->initial_heating_steam_mass_flow_kg_s()},
            {"heating_drain_mass_flow_kg_s",
             connection->initial_heating_drain_mass_flow_kg_s()},
        };
    }
    for (const ir::ClosedFeedwaterHeater* connection :
         *root->closed_feedwater_heaters()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "closed_feedwater_heater_v1"},
            {"extraction_steam_in",
             fluid_endpoint_json(connection->extraction_steam_in_endpoint())},
            {"drain_out",
             fluid_endpoint_json(connection->drain_out_endpoint())},
            {"feedwater_in",
             fluid_endpoint_json(connection->feedwater_in_endpoint())},
            {"feedwater_out",
             fluid_endpoint_json(connection->feedwater_out_endpoint())},
            {"design_extraction_steam_mass_flow_kg_s",
             connection->design_extraction_steam_mass_flow_kg_s()},
            {"design_feedwater_mass_flow_kg_s",
             connection->design_feedwater_mass_flow_kg_s()},
            {"design_steam_side_pressure_drop_pa",
             connection->design_steam_side_pressure_drop_pa()},
            {"design_feedwater_pressure_drop_pa",
             connection->design_feedwater_pressure_drop_pa()},
            {"design_extraction_steam_temperature_k",
             connection->design_extraction_steam_temperature_k()},
            {"condensation_effectiveness",
             connection->condensation_effectiveness()},
            {"drain_subcooling_k", connection->drain_subcooling_k()},
            {"minimum_extraction_steam_quality",
             connection->minimum_extraction_steam_quality()},
            {"maximum_drain_vapor_mass_fraction",
             connection->maximum_drain_vapor_mass_fraction()},
            {"minimum_feedwater_liquid_mass_fraction",
             connection->minimum_feedwater_liquid_mass_fraction()},
            {"minimum_terminal_temperature_difference_k",
             connection->minimum_terminal_temperature_difference_k()},
            {"maximum_feedwater_outlet_temperature_k",
             connection->maximum_feedwater_outlet_temperature_k()},
            {"maximum_extraction_steam_mass_flow_kg_s",
             connection->maximum_extraction_steam_mass_flow_kg_s()},
            {"maximum_feedwater_mass_flow_kg_s",
             connection->maximum_feedwater_mass_flow_kg_s()},
        };
        const bool dynamic_shell = connection->model_variant() != nullptr &&
            connection->model_variant()->string_view() == "dynamic_shell";
        if (dynamic_shell) {
            connection_documents[index]["model_variant"] = "dynamic_shell";
            connection_documents[index]["shell_total_volume_m3"] =
                connection->shell_total_volume_m3();
            connection_documents[index]["shell_cross_section_area_m2"] =
                connection->shell_cross_section_area_m2();
            connection_documents[index]["minimum_drain_level_m"] =
                connection->minimum_drain_level_m();
            connection_documents[index]["maximum_drain_level_m"] =
                connection->maximum_drain_level_m();
            connection_documents[index]["nominal_drain_level_m"] =
                connection->nominal_drain_level_m();
            connection_documents[index]["minimum_shell_pressure_pa"] =
                connection->minimum_shell_pressure_pa();
            connection_documents[index]["maximum_shell_pressure_pa"] =
                connection->maximum_shell_pressure_pa();
            connection_documents[index]["nominal_shell_pressure_pa"] =
                connection->nominal_shell_pressure_pa();
            connection_documents[index]["design_drain_mass_flow_kg_s"] =
                connection->design_drain_mass_flow_kg_s();
            connection_documents[index]["design_drain_pressure_drop_pa"] =
                connection->design_drain_pressure_drop_pa();
            connection_documents[index]["maximum_drain_mass_flow_kg_s"] =
                connection->maximum_drain_mass_flow_kg_s();
            connection_documents[index]["default_drain_valve_opening"] =
                connection->default_drain_valve_opening();
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"extraction_steam_mass_flow_kg_s",
             connection->initial_extraction_steam_mass_flow_kg_s()},
            {"drain_mass_flow_kg_s",
             connection->initial_drain_mass_flow_kg_s()},
            {"feedwater_inlet_mass_flow_kg_s",
             connection->initial_feedwater_inlet_mass_flow_kg_s()},
            {"feedwater_outlet_mass_flow_kg_s",
             connection->initial_feedwater_outlet_mass_flow_kg_s()},
        };
        if (dynamic_shell) {
            const double level_span =
                connection->maximum_drain_level_m() -
                connection->minimum_drain_level_m();
            if (!(level_span > 0.0)) {
                package_fail(
                    "model.simir dynamic closed-feedwater-heater liquid-level "
                    "range is invalid");
            }
            connection_states[index]["shell_pressure_pa"] =
                connection->initial_shell_pressure_pa();
            connection_states[index]["drain_liquid_level_fraction"] =
                (connection->initial_drain_liquid_level_m() -
                 connection->minimum_drain_level_m()) / level_span;
        }
    }
    for (const ir::CentrifugalPump* connection :
         *root->centrifugal_pumps()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const Json inlet = fluid_endpoint_json(connection->inlet_endpoint());
        const Json outlet = fluid_endpoint_json(connection->outlet_endpoint());
        if ((static_cast<unsigned char>(
                 connection->inlet_endpoint()->phase_capability()) &
             static_cast<unsigned char>(ir::FluidPhaseCapability::liquid)) == 0U ||
            (static_cast<unsigned char>(
                 connection->outlet_endpoint()->phase_capability()) &
             static_cast<unsigned char>(ir::FluidPhaseCapability::liquid)) == 0U) {
            package_fail(
                "model.simir centrifugal-pump endpoint is not liquid-capable");
        }
        const ir::ShaftPowerEndpoint* shaft = connection->shaft_endpoint();
        if (shaft == nullptr || shaft->component_id() == nullptr ||
            shaft->port_id() == nullptr ||
            shaft->component_id()->string_view().empty() ||
            shaft->port_id()->string_view().empty()) {
            package_fail(
                "model.simir centrifugal-pump shaft endpoint is incomplete");
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "centrifugal_pump_v1"},
            {"inlet", inlet},
            {"outlet", outlet},
            {"shaft",
             {{"device", shaft->component_id()->str()},
              {"port", shaft->port_id()->str()}}},
            {"characteristic",
             {{"design_volume_flow_m3_s",
               connection->design_volume_flow_m3_s()},
              {"design_head_m", connection->design_head_m()},
              {"design_speed_rad_s", connection->design_speed_rad_s()},
              {"shutoff_head_ratio", connection->shutoff_head_ratio()}}},
            {"hydraulic_efficiency", connection->hydraulic_efficiency()},
            {"minimum_liquid_mass_fraction",
             connection->minimum_liquid_mass_fraction()},
            {"maximum_mass_flow_kg_s",
             connection->maximum_mass_flow_kg_s()},
            {"maximum_torque_nm", connection->maximum_torque_nm()},
            {"nominal_speed_rad_s", connection->nominal_speed_rad_s()},
            {"design_required_npsh_m",
             connection->design_required_npsh_m()},
            {"minimum_cavitation_head_factor",
             connection->minimum_cavitation_head_factor()},
        };
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"mass_flow_kg_s", connection->initial_mass_flow_kg_s()},
            {"transmitted_torque_nm",
             connection->initial_transmitted_torque_nm()},
        };
    }
    // Curve data augments only centrifugal pumps, never compressor maps.
    for (const ir::CentrifugalPump* connection : *root->centrifugal_pumps()) {
        const auto index = connection->block_index() - physical_device_count;
        if (connection->npsh_reference_volume_flow_m3_s() != 0.0 || connection->npsh_reference_speed_rad_s() != 0.0) {
            if (root->model_ir_version() < pump_curve_model_ir_version) package_fail("model.simir pump NPSH reference needs IR60");
            connection_documents[index]["npsh_reference_volume_flow_m3_s"] = connection->npsh_reference_volume_flow_m3_s();
            connection_documents[index]["npsh_reference_speed_rpm"] = connection->npsh_reference_speed_rad_s() * 60.0 / (2.0*std::acos(-1.0));
        }
        if (connection->characteristic_mode() != ir::PumpCharacteristicMode::design_point) {
            if (root->model_ir_version() < pump_curve_model_ir_version || connection->curves() == nullptr ||
                (connection->characteristic_mode() != ir::PumpCharacteristicMode::single_speed_curve &&
                 connection->characteristic_mode() != ir::PumpCharacteristicMode::multi_speed_curves))
                package_fail("model.simir pump curve mode/version is invalid");
            Json characteristic{{"mode", connection->characteristic_mode() == ir::PumpCharacteristicMode::single_speed_curve
                ? "single_speed_curve" : "multi_speed_curves"}, {"curves", Json::array()}};
            if (connection->characteristic_mode() == ir::PumpCharacteristicMode::single_speed_curve)
                characteristic["affinity_scaling"] = connection->affinity_scaling();
            for (const auto* curve : *connection->curves()) {
                if (!curve || !curve->volume_flow_m3_s() || !curve->head_m()) package_fail("model.simir pump curve is incomplete");
                Json record{{"speed_rpm", curve->speed_rad_s() * 60.0 / (2.0 * std::acos(-1.0))},
                    {"volume_flow_m3_s", Json::array()}, {"head_m", Json::array()}};
                for (double v : *curve->volume_flow_m3_s()) record["volume_flow_m3_s"].push_back(v);
                for (double v : *curve->head_m()) record["head_m"].push_back(v);
                if (curve->hydraulic_efficiency() && curve->hydraulic_efficiency()->size() > 0U) {
                    record["hydraulic_efficiency"] = Json::array();
                    for (double v : *curve->hydraulic_efficiency()) record["hydraulic_efficiency"].push_back(v);
                }
                characteristic["curves"].push_back(std::move(record));
            }
            connection_documents[index]["characteristic"] = std::move(characteristic);
        } else if (connection->curves() && connection->curves()->size() > 0U) {
            package_fail("model.simir design-point pump contains unexpected curves");
        }
    }
    for (const ir::MultiMediumRecuperator* connection :
         *root->multi_medium_recuperators()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        if (connection->hot_fluid_system_id() == nullptr ||
            connection->cold_fluid_system_id() == nullptr ||
            connection->hot_fluid_system_id()->string_view().empty() ||
            connection->cold_fluid_system_id()->string_view().empty()) {
            package_fail(
                "model.simir multi-medium recuperator fluid systems are "
                "incomplete");
        }
        const std::size_t segments = connection->segment_count();
        if (segments == 0U ||
            connection->initial_hot_segment_outlet_enthalpy_j_kg()->size() !=
                segments ||
            connection->initial_cold_segment_outlet_enthalpy_j_kg()->size() !=
                segments ||
            connection->initial_wall_temperature_k()->size() != segments) {
            package_fail(
                "model.simir multi-medium recuperator segment state is "
                "inconsistent");
        }
        std::string arrangement;
        if (connection->flow_arrangement() ==
            ir::HeatExchangerFlowArrangement::co_current) {
            arrangement = "co_current";
        } else if (connection->flow_arrangement() ==
                   ir::HeatExchangerFlowArrangement::counter_current) {
            arrangement = "counter_current";
        } else {
            package_fail(
                "model.simir multi-medium recuperator flow arrangement is "
                "unsupported");
        }
        Json hot_enthalpies = Json::array();
        Json cold_enthalpies = Json::array();
        Json wall_temperatures = Json::array();
        for (const double item :
             *connection->initial_hot_segment_outlet_enthalpy_j_kg()) {
            hot_enthalpies.push_back(item);
        }
        for (const double item :
             *connection->initial_cold_segment_outlet_enthalpy_j_kg()) {
            cold_enthalpies.push_back(item);
        }
        for (const double item : *connection->initial_wall_temperature_k()) {
            wall_temperatures.push_back(item);
        }
        Json connection_document = {
            {"id", connection->id()->str()},
            {"type", "multi_medium_heat_exchanger_v1"},
            {"hot_fluid_system", connection->hot_fluid_system_id()->str()},
            {"cold_fluid_system", connection->cold_fluid_system_id()->str()},
            {"hot_inlet",
             compressible_endpoint_json(connection->hot_inlet_endpoint())},
            {"hot_outlet",
             compressible_endpoint_json(connection->hot_outlet_endpoint())},
            {"cold_inlet",
             compressible_endpoint_json(connection->cold_inlet_endpoint())},
            {"cold_outlet",
             compressible_endpoint_json(connection->cold_outlet_endpoint())},
            {"segment_count", connection->segment_count()},
            {"flow_arrangement", arrangement},
            {"hot_side_conductance_w_k",
             connection->hot_side_conductance_w_k()},
            {"cold_side_conductance_w_k",
             connection->cold_side_conductance_w_k()},
            {"wall_heat_capacity_j_k", connection->wall_heat_capacity_j_k()},
            {"hot_design_mass_flow_kg_s",
             connection->hot_design_mass_flow_kg_s()},
            {"cold_design_mass_flow_kg_s",
             connection->cold_design_mass_flow_kg_s()},
            {"hot_design_pressure_drop_pa",
             connection->hot_design_pressure_drop_pa()},
            {"cold_design_pressure_drop_pa",
             connection->cold_design_pressure_drop_pa()},
            {"maximum_hot_mass_flow_kg_s",
             connection->maximum_hot_mass_flow_kg_s()},
            {"maximum_cold_mass_flow_kg_s",
             connection->maximum_cold_mass_flow_kg_s()},
            {"minimum_wall_temperature_k",
             connection->minimum_wall_temperature_k()},
            {"maximum_wall_temperature_k",
             connection->maximum_wall_temperature_k()},
            {"nominal_wall_temperature_k",
             connection->nominal_wall_temperature_k()},
        };
        const auto correlation_json = [] (
            const ir::RecuperatorSideCorrelation* correlation) {
            Json result{
                {"reference_pressure_pa",
                 correlation->reference_pressure_pa()},
                {"reference_temperature_k",
                 correlation->reference_temperature_k()},
                {"pressure_drop_mass_flow_exponent",
                 correlation->pressure_drop_mass_flow_exponent()},
                {"pressure_drop_temperature_exponent",
                 correlation->pressure_drop_temperature_exponent()},
                {"pressure_drop_pressure_exponent",
                 correlation->pressure_drop_pressure_exponent()},
            };
            if (correlation->heat_transfer_model() ==
                ir::SinglePhaseHeatTransferModel::reynolds_prandtl) {
                result["heat_transfer_model"] = "reynolds_prandtl";
                result["flow_area_m2"] = correlation->flow_area_m2();
                result["hydraulic_diameter_m"] =
                    correlation->hydraulic_diameter_m();
                result["minimum_heat_transfer_multiplier"] =
                    correlation->minimum_heat_transfer_multiplier();
                result["maximum_heat_transfer_multiplier"] =
                    correlation->maximum_heat_transfer_multiplier();
            } else {
                result["heat_transfer_mass_flow_exponent"] =
                    correlation->heat_transfer_mass_flow_exponent();
                result["heat_transfer_temperature_exponent"] =
                    correlation->heat_transfer_temperature_exponent();
                result["heat_transfer_pressure_exponent"] =
                    correlation->heat_transfer_pressure_exponent();
            }
            return result;
        };
        if (connection->hot_side_correlation() != nullptr) {
            connection_document["hot_side_correlation"] =
                correlation_json(connection->hot_side_correlation());
        }
        if (connection->cold_side_correlation() != nullptr) {
            connection_document["cold_side_correlation"] =
                correlation_json(connection->cold_side_correlation());
        }
        if (connection->heat_transfer_geometry() != nullptr) {
            connection_document["heat_transfer_geometry"] =
                heat_transfer_geometry_json(
                    connection->heat_transfer_geometry(), "hot", "cold");
        }
        connection_documents[index] = std::move(connection_document);
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"hot_mass_flow_kg_s",
             connection->initial_hot_mass_flow_kg_s()},
            {"cold_mass_flow_kg_s",
             connection->initial_cold_mass_flow_kg_s()},
            {"hot_segment_outlet_enthalpy_j_kg", std::move(hot_enthalpies)},
            {"cold_segment_outlet_enthalpy_j_kg", std::move(cold_enthalpies)},
            {"wall_temperature_k", std::move(wall_temperatures)},
        };
    }
    for (const ir::TwoStreamHeatExchanger* connection :
         *root->two_stream_heat_exchangers()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const std::array<const ir::TwoPhaseFluidEndpoint*, 4U> endpoints{
            connection->hot_inlet_endpoint(),
            connection->hot_outlet_endpoint(),
            connection->cold_inlet_endpoint(),
            connection->cold_outlet_endpoint()};
        for (const auto* endpoint : endpoints) {
            if ((static_cast<unsigned char>(endpoint->phase_capability()) &
                 static_cast<unsigned char>(
                     ir::FluidPhaseCapability::liquid)) == 0U) {
                package_fail(
                    "model.simir heat-exchanger endpoint is not liquid-capable");
            }
        }
        if (connection->segment_count() == 0U ||
            connection->initial_hot_segment_outlet_enthalpy_j_kg()->size() !=
                connection->segment_count() ||
            connection->initial_cold_segment_outlet_enthalpy_j_kg()->size() !=
                connection->segment_count() ||
            connection->initial_wall_temperature_k()->size() !=
                connection->segment_count()) {
            package_fail(
                "model.simir heat-exchanger segment state is inconsistent");
        }
        std::string arrangement;
        if (connection->flow_arrangement() ==
            ir::HeatExchangerFlowArrangement::co_current) {
            arrangement = "co_current";
        } else if (connection->flow_arrangement() ==
                   ir::HeatExchangerFlowArrangement::counter_current) {
            arrangement = "counter_current";
        } else {
            package_fail(
                "model.simir heat-exchanger flow arrangement is unsupported");
        }
        Json hot_enthalpies = Json::array();
        Json cold_enthalpies = Json::array();
        Json wall_temperatures = Json::array();
        for (const double item :
             *connection->initial_hot_segment_outlet_enthalpy_j_kg()) {
            hot_enthalpies.push_back(item);
        }
        for (const double item :
             *connection->initial_cold_segment_outlet_enthalpy_j_kg()) {
            cold_enthalpies.push_back(item);
        }
        for (const double item : *connection->initial_wall_temperature_k()) {
            wall_temperatures.push_back(item);
        }
        Json connection_document = {
            {"id", connection->id()->str()},
            {"type", connection->drain_cooling()
                 ? "drain_cooler_v1"
                 : "two_stream_heat_exchanger_v1"},
            {"hot_inlet", fluid_endpoint_json(connection->hot_inlet_endpoint())},
            {"hot_outlet", fluid_endpoint_json(connection->hot_outlet_endpoint())},
            {"cold_inlet", fluid_endpoint_json(connection->cold_inlet_endpoint())},
            {"cold_outlet", fluid_endpoint_json(connection->cold_outlet_endpoint())},
            {"segment_count", connection->segment_count()},
            {"flow_arrangement", arrangement},
            {"hot_side_conductance_w_k",
             connection->hot_side_conductance_w_k()},
            {"cold_side_conductance_w_k",
             connection->cold_side_conductance_w_k()},
            {"wall_heat_capacity_j_k", connection->wall_heat_capacity_j_k()},
            {"hot_design_mass_flow_kg_s",
             connection->hot_design_mass_flow_kg_s()},
            {"cold_design_mass_flow_kg_s",
             connection->cold_design_mass_flow_kg_s()},
            {"hot_design_pressure_drop_pa",
             connection->hot_design_pressure_drop_pa()},
            {"cold_design_pressure_drop_pa",
             connection->cold_design_pressure_drop_pa()},
            {"maximum_hot_mass_flow_kg_s",
             connection->maximum_hot_mass_flow_kg_s()},
            {"maximum_cold_mass_flow_kg_s",
             connection->maximum_cold_mass_flow_kg_s()},
            {"minimum_liquid_mass_fraction",
             connection->minimum_liquid_mass_fraction()},
            {"minimum_wall_temperature_k",
             connection->minimum_wall_temperature_k()},
            {"maximum_wall_temperature_k",
             connection->maximum_wall_temperature_k()},
            {"nominal_wall_temperature_k",
             connection->nominal_wall_temperature_k()},
        };
        const auto correlation_json = [] (
            const ir::RecuperatorSideCorrelation* correlation) {
            Json result{
                {"reference_pressure_pa",
                 correlation->reference_pressure_pa()},
                {"reference_temperature_k",
                 correlation->reference_temperature_k()},
                {"pressure_drop_mass_flow_exponent",
                 correlation->pressure_drop_mass_flow_exponent()},
                {"pressure_drop_temperature_exponent",
                 correlation->pressure_drop_temperature_exponent()},
                {"pressure_drop_pressure_exponent",
                 correlation->pressure_drop_pressure_exponent()},
            };
            if (correlation->heat_transfer_model() ==
                ir::SinglePhaseHeatTransferModel::reynolds_prandtl) {
                result["heat_transfer_model"] = "reynolds_prandtl";
                result["flow_area_m2"] = correlation->flow_area_m2();
                result["hydraulic_diameter_m"] =
                    correlation->hydraulic_diameter_m();
                result["minimum_heat_transfer_multiplier"] =
                    correlation->minimum_heat_transfer_multiplier();
                result["maximum_heat_transfer_multiplier"] =
                    correlation->maximum_heat_transfer_multiplier();
            } else {
                result["heat_transfer_mass_flow_exponent"] =
                    correlation->heat_transfer_mass_flow_exponent();
                result["heat_transfer_temperature_exponent"] =
                    correlation->heat_transfer_temperature_exponent();
                result["heat_transfer_pressure_exponent"] =
                    correlation->heat_transfer_pressure_exponent();
            }
            return result;
        };
        if (connection->hot_side_correlation() != nullptr) {
            connection_document["hot_side_correlation"] =
                correlation_json(connection->hot_side_correlation());
        }
        if (connection->cold_side_correlation() != nullptr) {
            connection_document["cold_side_correlation"] =
                correlation_json(connection->cold_side_correlation());
        }
        if (connection->heat_transfer_geometry() != nullptr) {
            connection_document["heat_transfer_geometry"] =
                heat_transfer_geometry_json(
                    connection->heat_transfer_geometry(), "hot", "cold");
        }
        connection_documents[index] = std::move(connection_document);
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"hot_mass_flow_kg_s",
             connection->initial_hot_mass_flow_kg_s()},
            {"cold_mass_flow_kg_s",
             connection->initial_cold_mass_flow_kg_s()},
            {"hot_segment_outlet_enthalpy_j_kg", std::move(hot_enthalpies)},
            {"cold_segment_outlet_enthalpy_j_kg", std::move(cold_enthalpies)},
            {"wall_temperature_k", std::move(wall_temperatures)},
        };
    }
    for (const ir::OnceThroughSteamGenerator* connection :
         *root->once_through_steam_generators()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const auto phase_available = [](
            const ir::TwoPhaseFluidEndpoint* endpoint,
            const ir::FluidPhaseCapability required) {
            return endpoint != nullptr &&
                (static_cast<unsigned char>(endpoint->phase_capability()) &
                 static_cast<unsigned char>(required)) != 0U;
        };
        if (!phase_available(
                connection->primary_in_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->primary_out_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->feedwater_in_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->steam_out_endpoint(),
                ir::FluidPhaseCapability::liquid_vapor)) {
            package_fail(
                "model.simir once-through steam-generator endpoint is not "
                "phase-compatible");
        }
        const std::size_t segments = connection->segment_count();
        if (segments == 0U ||
            connection->initial_secondary_face_mass_flow_kg_s()->size() !=
                segments + 1U ||
            connection->initial_secondary_segment_pressure_pa()->size() !=
                segments ||
            connection->initial_secondary_segment_enthalpy_j_kg()->size() !=
                segments ||
            connection->initial_primary_segment_outlet_enthalpy_j_kg()
                    ->size() != segments ||
            connection->initial_wall_temperature_k()->size() != segments) {
            package_fail(
                "model.simir once-through steam-generator segment state is "
                "inconsistent");
        }
        std::string arrangement;
        if (connection->flow_arrangement() ==
            ir::HeatExchangerFlowArrangement::co_current) {
            arrangement = "co_current";
        } else if (connection->flow_arrangement() ==
                   ir::HeatExchangerFlowArrangement::counter_current) {
            arrangement = "counter_current";
        } else {
            package_fail(
                "model.simir once-through steam-generator flow arrangement is "
                "unsupported");
        }
        Json secondary_face_flows = Json::array();
        Json secondary_segment_states = Json::array();
        Json primary_enthalpies = Json::array();
        Json wall_temperatures = Json::array();
        for (const double value :
             *connection->initial_secondary_face_mass_flow_kg_s()) {
            secondary_face_flows.push_back(value);
        }
        const auto endpoint_fluid_system_id = [&] (
            const ir::TwoPhaseFluidEndpoint* endpoint) -> std::string {
            if (endpoint->kind() == ir::FluidEndpointKind::network_node) {
                const auto node = std::ranges::find_if(
                    *root->nodes(),
                    [&](const ir::Node* candidate) {
                        return candidate->id()->string_view() ==
                            endpoint->component_id()->string_view();
                    });
                if (node == root->nodes()->end()) {
                    package_fail(
                        "model.simir once-through steam-generator node "
                        "endpoint is unresolved");
                }
                return (*node)->fluid_system_id()->str();
            }
            for (const Json& device : device_documents) {
                if (device.is_object() && device.contains("id") &&
                    device.at("id").get<std::string>() ==
                        endpoint->component_id()->str() &&
                    device.contains("fluid_system")) {
                    return device.at("fluid_system").get<std::string>();
                }
            }
            package_fail(
                "model.simir once-through steam-generator equipment "
                "endpoint is unresolved");
        };
        const std::string water_fluid_system_id = endpoint_fluid_system_id(
            connection->feedwater_in_endpoint());
        const auto fluid_system = std::ranges::find_if(
            *root->fluid_systems(),
            [&](const ir::FluidSystem* system) {
                return system->id()->string_view() == water_fluid_system_id;
            });
        if (fluid_system == root->fluid_systems()->end()) {
            package_fail(
                "model.simir once-through steam-generator fluid system is "
                "unresolved");
        }
        std::shared_ptr<const thermo::PhasePropertyBackend> property_backend;
        if ((*fluid_system)->property_backend()->string_view() ==
            "coolprop_8_0_0_heos_water") {
            property_backend =
                std::make_shared<thermo::CoolPropWaterSteamBackend>();
        } else {
            property_backend =
                std::make_shared<thermo::Seuif97PhaseBackend>();
        }
        for (std::size_t segment = 0U; segment < segments; ++segment) {
            const double pressure =
                connection->initial_secondary_segment_pressure_pa()->Get(
                    checked_uint32(segment, "secondary segment index"));
            const double enthalpy =
                connection->initial_secondary_segment_enthalpy_j_kg()->Get(
                    checked_uint32(segment, "secondary segment index"));
            const thermo::SaturationState saturation =
                property_backend->evaluate_saturation(pressure);
            if (enthalpy <= saturation.liquid_enthalpy_j_kg) {
                secondary_segment_states.push_back({
                    {"state_basis", "phase_ph"},
                    {"pressure_pa", pressure},
                    {"void_fraction", 0.0},
                    {"vapor_enthalpy_j_kg", saturation.vapor_enthalpy_j_kg},
                    {"liquid_enthalpy_j_kg", enthalpy},
                });
            } else if (enthalpy >= saturation.vapor_enthalpy_j_kg) {
                secondary_segment_states.push_back({
                    {"state_basis", "phase_ph"},
                    {"pressure_pa", pressure},
                    {"void_fraction", 1.0},
                    {"vapor_enthalpy_j_kg", enthalpy},
                    {"liquid_enthalpy_j_kg", saturation.liquid_enthalpy_j_kg},
                });
            } else {
                secondary_segment_states.push_back({
                    {"state_basis", "pressure_equilibrium_quality"},
                    {"pressure_pa", pressure},
                    {"equilibrium_vapor_mass_fraction",
                     (enthalpy - saturation.liquid_enthalpy_j_kg) /
                         (saturation.vapor_enthalpy_j_kg -
                          saturation.liquid_enthalpy_j_kg)},
                });
            }
        }
        for (const double value :
             *connection->initial_primary_segment_outlet_enthalpy_j_kg()) {
            primary_enthalpies.push_back(value);
        }
        for (const double value : *connection->initial_wall_temperature_k()) {
            wall_temperatures.push_back(value);
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "once_through_steam_generator_v1"},
            {"primary_in",
             fluid_endpoint_json(connection->primary_in_endpoint())},
            {"primary_out",
             fluid_endpoint_json(connection->primary_out_endpoint())},
            {"feedwater_in",
             fluid_endpoint_json(connection->feedwater_in_endpoint())},
            {"steam_out",
             fluid_endpoint_json(connection->steam_out_endpoint())},
            {"segment_count", connection->segment_count()},
            {"flow_arrangement", arrangement},
            {"primary_side_conductance_w_k",
             connection->primary_side_conductance_w_k()},
            {"secondary_side_conductance_w_k",
             connection->secondary_side_conductance_w_k()},
            {"tube_wall_heat_capacity_j_k",
             connection->tube_wall_heat_capacity_j_k()},
            {"secondary_heated_volume_m3",
             connection->secondary_heated_volume_m3()},
            {"secondary_flow_length_m", connection->secondary_flow_length_m()},
            {"secondary_hydraulic_diameter_m",
             connection->secondary_hydraulic_diameter_m()},
            {"secondary_flow_area_m2", connection->secondary_flow_area_m2()},
            {"secondary_absolute_roughness_m",
             connection->secondary_absolute_roughness_m()},
            {"secondary_local_loss_coefficient",
             connection->secondary_local_loss_coefficient()},
            {"secondary_flow_inertia_pa_s2_kg",
             connection->secondary_flow_inertia_pa_s2_kg()},
            {"design_primary_mass_flow_kg_s",
             connection->design_primary_mass_flow_kg_s()},
            {"design_secondary_mass_flow_kg_s",
             connection->design_secondary_mass_flow_kg_s()},
            {"design_primary_pressure_drop_pa",
             connection->design_primary_pressure_drop_pa()},
            {"maximum_primary_mass_flow_kg_s",
             connection->maximum_primary_mass_flow_kg_s()},
            {"maximum_secondary_mass_flow_kg_s",
             connection->maximum_secondary_mass_flow_kg_s()},
            {"minimum_external_liquid_mass_fraction",
             connection->minimum_external_liquid_mass_fraction()},
            {"minimum_secondary_pressure_pa",
             connection->minimum_secondary_pressure_pa()},
            {"maximum_secondary_pressure_pa",
             connection->maximum_secondary_pressure_pa()},
            {"minimum_secondary_enthalpy_j_kg",
             connection->minimum_secondary_enthalpy_j_kg()},
            {"maximum_secondary_enthalpy_j_kg",
             connection->maximum_secondary_enthalpy_j_kg()},
            {"minimum_wall_temperature_k",
             connection->minimum_wall_temperature_k()},
            {"maximum_wall_temperature_k",
             connection->maximum_wall_temperature_k()},
            {"nominal_wall_temperature_k",
             connection->nominal_wall_temperature_k()},
        };
        if (connection->secondary_boiling_correlation() != nullptr) {
            connection_documents[index]["secondary_boiling_correlation"] =
                phase_change_correlation_json(
                    connection->secondary_boiling_correlation());
        }
        if (connection->heat_transfer_geometry() != nullptr) {
            connection_documents[index]["heat_transfer_geometry"] =
                heat_transfer_geometry_json(
                    connection->heat_transfer_geometry(),
                    "primary", "secondary");
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"primary_mass_flow_kg_s",
             connection->initial_primary_mass_flow_kg_s()},
            {"secondary_face_mass_flow_kg_s",
             std::move(secondary_face_flows)},
            {"secondary_segment_states", std::move(secondary_segment_states)},
            {"primary_segment_outlet_enthalpy_j_kg",
             std::move(primary_enthalpies)},
            {"wall_temperature_k", std::move(wall_temperatures)},
        };
    }
    for (const ir::ShellAndTubeSurfaceCondenser* connection :
         *root->shell_and_tube_surface_condensers()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const auto phase_available = [](
            const ir::TwoPhaseFluidEndpoint* endpoint,
            const ir::FluidPhaseCapability required) {
            return endpoint != nullptr &&
                (static_cast<unsigned char>(endpoint->phase_capability()) &
                 static_cast<unsigned char>(required)) != 0U;
        };
        if (!phase_available(
                connection->exhaust_steam_in_endpoint(),
                ir::FluidPhaseCapability::vapor) ||
            !phase_available(
                connection->condensate_out_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->cooling_water_in_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->cooling_water_out_endpoint(),
                ir::FluidPhaseCapability::liquid)) {
            package_fail(
                "model.simir surface-condenser endpoint is not phase-compatible");
        }
        if ((connection->tube_pass_count() != 1U &&
             connection->tube_pass_count() != 2U) ||
            connection->segments_per_pass() == 0U) {
            package_fail(
                "model.simir surface-condenser tube topology is invalid");
        }
        const std::size_t segments =
            static_cast<std::size_t>(connection->tube_pass_count()) *
            connection->segments_per_pass();
        if (connection->initial_cooling_water_segment_outlet_enthalpy_j_kg()
                    ->size() != segments ||
            connection->initial_wall_temperature_k()->size() != segments) {
            package_fail(
                "model.simir surface-condenser segment state is inconsistent");
        }
        Json cooling_enthalpies = Json::array();
        Json wall_temperatures = Json::array();
        for (const double item :
             *connection->
                 initial_cooling_water_segment_outlet_enthalpy_j_kg()) {
            cooling_enthalpies.push_back(item);
        }
        for (const double item : *connection->initial_wall_temperature_k()) {
            wall_temperatures.push_back(item);
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "shell_and_tube_surface_condenser_v1"},
            {"exhaust_steam_in",
             fluid_endpoint_json(connection->exhaust_steam_in_endpoint())},
            {"condensate_out",
             fluid_endpoint_json(connection->condensate_out_endpoint())},
            {"cooling_water_in",
             fluid_endpoint_json(connection->cooling_water_in_endpoint())},
            {"cooling_water_out",
             fluid_endpoint_json(connection->cooling_water_out_endpoint())},
            {"tube_pass_count", connection->tube_pass_count()},
            {"segments_per_pass", connection->segments_per_pass()},
            {"steam_side_conductance_w_k",
             connection->steam_side_conductance_w_k()},
            {"cooling_water_side_conductance_w_k",
             connection->cooling_water_side_conductance_w_k()},
            {"tube_wall_heat_capacity_j_k",
             connection->tube_wall_heat_capacity_j_k()},
            {"shell_volume_m3", connection->shell_volume_m3()},
            {"hotwell_cross_section_area_m2",
             connection->hotwell_cross_section_area_m2()},
            {"minimum_hotwell_level_m",
             connection->minimum_hotwell_level_m()},
            {"maximum_hotwell_level_m",
             connection->maximum_hotwell_level_m()},
            {"nominal_hotwell_level_m",
             connection->nominal_hotwell_level_m()},
            {"design_steam_mass_flow_kg_s",
             connection->design_steam_mass_flow_kg_s()},
            {"design_condensate_mass_flow_kg_s",
             connection->design_condensate_mass_flow_kg_s()},
            {"design_cooling_water_mass_flow_kg_s",
             connection->design_cooling_water_mass_flow_kg_s()},
            {"design_steam_pressure_drop_pa",
             connection->design_steam_pressure_drop_pa()},
            {"design_condensate_pressure_drop_pa",
             connection->design_condensate_pressure_drop_pa()},
            {"design_cooling_water_pressure_drop_pa",
             connection->design_cooling_water_pressure_drop_pa()},
            {"maximum_steam_mass_flow_kg_s",
             connection->maximum_steam_mass_flow_kg_s()},
            {"maximum_condensate_mass_flow_kg_s",
             connection->maximum_condensate_mass_flow_kg_s()},
            {"maximum_cooling_water_mass_flow_kg_s",
             connection->maximum_cooling_water_mass_flow_kg_s()},
            {"minimum_inlet_vapor_mass_fraction",
             connection->minimum_inlet_vapor_mass_fraction()},
            {"minimum_liquid_mass_fraction",
             connection->minimum_liquid_mass_fraction()},
            {"minimum_shell_pressure_pa",
             connection->minimum_shell_pressure_pa()},
            {"maximum_shell_pressure_pa",
             connection->maximum_shell_pressure_pa()},
            {"minimum_wall_temperature_k",
             connection->minimum_wall_temperature_k()},
            {"maximum_wall_temperature_k",
             connection->maximum_wall_temperature_k()},
            {"nominal_wall_temperature_k",
             connection->nominal_wall_temperature_k()},
        };
        if (connection->steam_side_correlation() != nullptr) {
            connection_documents[index]["steam_side_correlation"] =
                phase_change_correlation_json(
                    connection->steam_side_correlation());
        }
        if (connection->cooling_water_side_correlation() != nullptr) {
            const auto* correlation =
                connection->cooling_water_side_correlation();
            Json correlation_document{
                {"reference_pressure_pa",
                 correlation->reference_pressure_pa()},
                {"reference_temperature_k",
                 correlation->reference_temperature_k()},
            };
            if (correlation->heat_transfer_model() ==
                ir::SinglePhaseHeatTransferModel::reynolds_prandtl) {
                correlation_document["heat_transfer_model"] =
                    "reynolds_prandtl";
                correlation_document["flow_area_m2"] =
                    correlation->flow_area_m2();
                correlation_document["hydraulic_diameter_m"] =
                    correlation->hydraulic_diameter_m();
                correlation_document["minimum_heat_transfer_multiplier"] =
                    correlation->minimum_heat_transfer_multiplier();
                correlation_document["maximum_heat_transfer_multiplier"] =
                    correlation->maximum_heat_transfer_multiplier();
            } else {
                correlation_document["heat_transfer_model"] =
                    "design_point_power_law";
                correlation_document["heat_transfer_mass_flow_exponent"] =
                    correlation->heat_transfer_mass_flow_exponent();
                correlation_document["heat_transfer_temperature_exponent"] =
                    correlation->heat_transfer_temperature_exponent();
                correlation_document["heat_transfer_pressure_exponent"] =
                    correlation->heat_transfer_pressure_exponent();
            }
            connection_documents[index]["cooling_water_side_correlation"] =
                std::move(correlation_document);
        }
        if (connection->heat_transfer_geometry() != nullptr) {
            connection_documents[index]["heat_transfer_geometry"] =
                heat_transfer_geometry_json(
                    connection->heat_transfer_geometry(),
                    "steam", "cooling_water");
        }
        if (connection->noncondensable_gas() != nullptr) {
            const auto* gas = connection->noncondensable_gas();
            connection_documents[index]["noncondensable_gas"] = {
                {"model", "lumped_dry_air"},
                {"air_removal_mode",
                 connection->external_air_removal_connected()
                     ? "external_device"
                     : gas->air_removal_model() ==
                               ir::CondenserAirRemovalModel::none
                         ? "none"
                         : "fixed_mass_flow"},
                {"ingress_temperature_k", gas->ingress_temperature_k()},
                {"default_ingress_mass_flow_kg_s",
                 gas->default_ingress_mass_flow_kg_s()},
                {"maximum_ingress_mass_flow_kg_s",
                 gas->maximum_ingress_mass_flow_kg_s()},
                {"maximum_extraction_mass_flow_kg_s",
                 gas->maximum_extraction_mass_flow_kg_s()},
                {"maximum_partial_pressure_pa",
                 gas->maximum_partial_pressure_pa()},
                {"heat_transfer_degradation_coefficient",
                 gas->heat_transfer_degradation_coefficient()},
                {"heat_transfer_degradation_exponent",
                 gas->heat_transfer_degradation_exponent()},
                {"minimum_heat_transfer_multiplier",
                 gas->minimum_heat_transfer_multiplier()},
            };
            if (!connection->external_air_removal_connected() &&
                gas->air_removal_model() !=
                    ir::CondenserAirRemovalModel::none) {
                connection_documents[index]["noncondensable_gas"]
                    ["fixed_extraction_mass_flow_kg_s"] =
                        gas->default_extraction_mass_flow_kg_s();
            }
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"hotwell_liquid_mass_kg",
             connection->initial_hotwell_liquid_mass_kg()},
            {"steam_mass_flow_kg_s",
             connection->initial_steam_mass_flow_kg_s()},
            {"condensate_mass_flow_kg_s",
             connection->initial_condensate_mass_flow_kg_s()},
            {"cooling_water_mass_flow_kg_s",
             connection->initial_cooling_water_mass_flow_kg_s()},
            {"cooling_water_segment_outlet_enthalpy_j_kg",
             std::move(cooling_enthalpies)},
            {"wall_temperature_k", std::move(wall_temperatures)},
        };
        if (connection->noncondensable_gas() != nullptr) {
            connection_states[index]["steam_partial_pressure_pa"] =
                connection->initial_steam_partial_pressure_pa();
            connection_states[index]["noncondensable_partial_pressure_pa"] =
                connection->initial_noncondensable_partial_pressure_pa();
            connection_states[index]["noncondensable_gas_mass_kg"] =
                connection->initial_noncondensable_gas_mass_kg();
        } else {
            connection_states[index]["shell_pressure_pa"] =
                connection->initial_shell_pressure_pa();
        }
    }
    for (const ir::CondenserAirRemovalDevice* connection :
         *root->condenser_air_removal_devices()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count ||
            connection->condenser_block_index() < physical_device_count ||
            connection->condenser_block_index() >= connection->block_index()) {
            package_fail(
                "model.simir air-removal-device block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        const std::size_t condenser_index =
            connection->condenser_block_index() - physical_device_count;
        if (!connection_documents[index].is_null() ||
            connection_documents[condenser_index].is_null() ||
            connection_documents[condenser_index].value(
                "id", std::string{}) != connection->condenser_id()->str() ||
            connection_documents[condenser_index].value(
                "type", std::string{}) !=
                "shell_and_tube_surface_condenser_v1") {
            package_fail(
                "model.simir air-removal-device condenser reference is invalid");
        }
        const bool liquid_ring = connection->technology() ==
            ir::CondenserAirRemovalTechnology::liquid_ring_vacuum_pump;
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", liquid_ring
                ? "liquid_ring_vacuum_pump_v1"
                : "steam_jet_air_ejector_v1"},
            {"suction", {
                {"device", connection->condenser_id()->str()},
                {"port", "noncondensable_gas_out"},
            }},
            {"performance", {
                {"default_command", connection->default_command()},
                {"rated_extraction_mass_flow_kg_s",
                 connection->rated_extraction_mass_flow_kg_s()},
                {"maximum_extraction_mass_flow_kg_s",
                 connection->maximum_extraction_mass_flow_kg_s()},
                {"reference_noncondensable_partial_pressure_pa",
                 connection->reference_noncondensable_partial_pressure_pa()},
                {"capacity_pressure_exponent",
                 connection->capacity_pressure_exponent()},
            }},
        };
        if (liquid_ring) {
            connection_documents[index]["rated_electrical_power_w"] =
                connection->rated_electrical_power_w();
            connection_documents[index]["minimum_running_power_fraction"] =
                connection->minimum_running_power_fraction();
            connection_documents[index]["rated_seal_water_mass_flow_kg_s"] =
                connection->rated_seal_water_mass_flow_kg_s();
        } else {
            const ir::TwoPhaseFluidEndpoint* motive_steam =
                connection->motive_steam_in_endpoint();
            if (motive_steam == nullptr ||
                motive_steam->component_id() == nullptr ||
                (motive_steam->phase_capability() !=
                     ir::FluidPhaseCapability::vapor &&
                 motive_steam->phase_capability() !=
                     ir::FluidPhaseCapability::liquid_vapor)) {
                package_fail(
                    "model.simir steam-jet ejector motive-steam endpoint "
                    "is invalid");
            }
            Json motive_steam_document;
            if (motive_steam->kind() ==
                ir::FluidEndpointKind::network_node) {
                motive_steam_document = {
                    {"pipe_segment", motive_steam->component_id()->str()}};
            } else if (motive_steam->kind() ==
                       ir::FluidEndpointKind::equation_block &&
                       motive_steam->port_id() != nullptr) {
                motive_steam_document = {
                    {"device", motive_steam->component_id()->str()},
                    {"port", motive_steam->port_id()->str()},
                };
            } else {
                package_fail(
                    "model.simir steam-jet ejector motive-steam endpoint "
                    "kind is invalid");
            }
            connection_documents[index]["motive_steam_in"] =
                std::move(motive_steam_document);
            connection_documents[index]["condensate_return"] = {
                {"device", connection->condenser_id()->str()},
                {"port", "air_ejector_condensate_in"},
            };
            connection_documents[index]
                ["rated_motive_steam_mass_flow_kg_s"] =
                connection->rated_motive_steam_mass_flow_kg_s();
            connection_documents[index]
                ["reference_motive_steam_pressure_pa"] =
                connection->reference_motive_steam_pressure_pa();
            connection_documents[index]
                ["motive_steam_pressure_exponent"] =
                connection->motive_steam_pressure_exponent();
            connection_documents[index]
                ["minimum_motive_steam_capacity_multiplier"] =
                connection->minimum_motive_steam_capacity_multiplier();
            connection_documents[index]
                ["maximum_motive_steam_capacity_multiplier"] =
                connection->maximum_motive_steam_capacity_multiplier();
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"noncondensable_extraction_mass_flow_kg_s",
             connection->initial_extraction_mass_flow_kg_s()},
        };
    }
    for (const ir::PwrUTubeSteamGenerator* connection :
         *root->pwr_u_tube_steam_generators()) {
        if (connection->block_index() < physical_device_count ||
            connection->block_index() >= device_block_count) {
            package_fail("model.simir connection block ordering is invalid");
        }
        const std::size_t index =
            connection->block_index() - physical_device_count;
        if (!connection_documents[index].is_null()) {
            package_fail("model.simir connection block ordering is duplicated");
        }
        const auto phase_available = [](
            const ir::TwoPhaseFluidEndpoint* endpoint,
            const ir::FluidPhaseCapability required) {
            return endpoint != nullptr &&
                (static_cast<unsigned char>(endpoint->phase_capability()) &
                 static_cast<unsigned char>(required)) != 0U;
        };
        if (!phase_available(
                connection->primary_in_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->primary_out_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->feedwater_in_endpoint(),
                ir::FluidPhaseCapability::liquid) ||
            !phase_available(
                connection->steam_out_endpoint(),
                ir::FluidPhaseCapability::liquid_vapor) ||
            !phase_available(
                connection->blowdown_out_endpoint(),
                ir::FluidPhaseCapability::liquid)) {
            package_fail(
                "model.simir steam-generator endpoint is not phase-compatible");
        }
        const std::size_t segments = connection->primary_segment_count();
        const std::size_t secondary_segments =
            connection->secondary_riser_segment_count();
        if (segments == 0U ||
            secondary_segments == 0U ||
            connection->initial_riser_segment_void_fraction() == nullptr ||
            connection->initial_riser_segment_void_fraction()->size() !=
                secondary_segments ||
            connection->initial_primary_segment_outlet_enthalpy_j_kg()
                    ->size() != segments ||
            connection->initial_wall_temperature_k()->size() != segments) {
            package_fail(
                "model.simir steam-generator segment state is inconsistent");
        }
        Json primary_enthalpies = Json::array();
        Json wall_temperatures = Json::array();
        Json riser_void_fractions = Json::array();
        for (const double item :
             *connection->initial_riser_segment_void_fraction()) {
            riser_void_fractions.push_back(item);
        }
        for (const double item :
             *connection->initial_primary_segment_outlet_enthalpy_j_kg()) {
            primary_enthalpies.push_back(item);
        }
        for (const double item : *connection->initial_wall_temperature_k()) {
            wall_temperatures.push_back(item);
        }
        connection_documents[index] = {
            {"id", connection->id()->str()},
            {"type", "pwr_u_tube_natural_circulation_steam_generator_v1"},
            {"primary_in",
             fluid_endpoint_json(connection->primary_in_endpoint())},
            {"primary_out",
             fluid_endpoint_json(connection->primary_out_endpoint())},
            {"feedwater_in",
             fluid_endpoint_json(connection->feedwater_in_endpoint())},
            {"steam_out",
             fluid_endpoint_json(connection->steam_out_endpoint())},
            {"blowdown_out",
             fluid_endpoint_json(connection->blowdown_out_endpoint())},
            {"primary_segment_count", connection->primary_segment_count()},
            {"secondary_riser_segment_count",
             connection->secondary_riser_segment_count()},
            {"primary_side_conductance_w_k",
             connection->primary_side_conductance_w_k()},
            {"secondary_side_conductance_w_k",
             connection->secondary_side_conductance_w_k()},
            {"tube_wall_heat_capacity_j_k",
             connection->tube_wall_heat_capacity_j_k()},
            {"steam_space_volume_m3", connection->steam_space_volume_m3()},
            {"riser_volume_m3", connection->riser_volume_m3()},
            {"level_reference_area_m2",
             connection->level_reference_area_m2()},
            {"minimum_true_level_m", connection->minimum_true_level_m()},
            {"maximum_true_level_m", connection->maximum_true_level_m()},
            {"nominal_true_level_m", connection->nominal_true_level_m()},
            {"indicated_level_swell_coefficient",
             connection->indicated_level_swell_coefficient()},
            {"circulation_height_m", connection->circulation_height_m()},
            {"circulation_absolute_roughness_m",
             connection->circulation_absolute_roughness_m()},
            {"downcomer_flow_length_m",
             connection->downcomer_flow_length_m()},
            {"downcomer_hydraulic_diameter_m",
             connection->downcomer_hydraulic_diameter_m()},
            {"downcomer_flow_area_m2",
             connection->downcomer_flow_area_m2()},
            {"downcomer_volume_m3", connection->downcomer_volume_m3()},
            {"downcomer_local_loss_coefficient",
             connection->downcomer_local_loss_coefficient()},
            {"lower_plenum_flow_area_m2",
             connection->lower_plenum_flow_area_m2()},
            {"lower_plenum_local_loss_coefficient",
             connection->lower_plenum_local_loss_coefficient()},
            {"riser_flow_length_m", connection->riser_flow_length_m()},
            {"riser_hydraulic_diameter_m",
             connection->riser_hydraulic_diameter_m()},
            {"riser_flow_area_m2", connection->riser_flow_area_m2()},
            {"riser_local_loss_coefficient",
             connection->riser_local_loss_coefficient()},
            {"circulation_inertia_pa_s2_kg",
             connection->circulation_inertia_pa_s2_kg()},
            {"void_fraction_relaxation_s",
             connection->void_fraction_relaxation_s()},
            {"riser_slip_ratio", connection->riser_slip_ratio()},
            {"secondary_preheater_conductance_fraction",
             connection->secondary_preheater_conductance_fraction()},
            {"preheater_residence_time_s",
             connection->preheater_residence_time_s()},
            {"separator_liquid_removal_efficiency",
             connection->separator_liquid_removal_efficiency()},
            {"separator_liquid_residence_time_s",
             connection->separator_liquid_residence_time_s()},
            {"separator_carryover_response_time_s",
             connection->separator_carryover_response_time_s()},
            {"separator_pressure_equalization_time_s",
             connection->separator_pressure_equalization_time_s()},
            {"design_primary_mass_flow_kg_s",
             connection->design_primary_mass_flow_kg_s()},
            {"design_feedwater_mass_flow_kg_s",
             connection->design_feedwater_mass_flow_kg_s()},
            {"design_steam_mass_flow_kg_s",
             connection->design_steam_mass_flow_kg_s()},
            {"design_blowdown_mass_flow_kg_s",
             connection->design_blowdown_mass_flow_kg_s()},
            {"design_circulation_mass_flow_kg_s",
             connection->design_circulation_mass_flow_kg_s()},
            {"design_primary_pressure_drop_pa",
             connection->design_primary_pressure_drop_pa()},
            {"design_feedwater_pressure_drop_pa",
             connection->design_feedwater_pressure_drop_pa()},
            {"design_steam_pressure_drop_pa",
             connection->design_steam_pressure_drop_pa()},
            {"design_circulation_pressure_drop_pa",
             connection->design_circulation_pressure_drop_pa()},
            {"maximum_primary_mass_flow_kg_s",
             connection->maximum_primary_mass_flow_kg_s()},
            {"maximum_feedwater_mass_flow_kg_s",
             connection->maximum_feedwater_mass_flow_kg_s()},
            {"maximum_steam_mass_flow_kg_s",
             connection->maximum_steam_mass_flow_kg_s()},
            {"maximum_blowdown_mass_flow_kg_s",
             connection->maximum_blowdown_mass_flow_kg_s()},
            {"maximum_circulation_mass_flow_kg_s",
             connection->maximum_circulation_mass_flow_kg_s()},
            {"minimum_external_liquid_mass_fraction",
             connection->minimum_external_liquid_mass_fraction()},
            {"minimum_steam_vapor_mass_fraction",
             connection->minimum_steam_vapor_mass_fraction()},
            {"minimum_secondary_pressure_pa",
             connection->minimum_secondary_pressure_pa()},
            {"maximum_secondary_pressure_pa",
             connection->maximum_secondary_pressure_pa()},
            {"minimum_riser_void_fraction",
             connection->minimum_riser_void_fraction()},
            {"maximum_riser_void_fraction",
             connection->maximum_riser_void_fraction()},
            {"minimum_wall_temperature_k",
             connection->minimum_wall_temperature_k()},
            {"maximum_wall_temperature_k",
             connection->maximum_wall_temperature_k()},
            {"nominal_wall_temperature_k",
             connection->nominal_wall_temperature_k()},
        };
        if (connection->boiling_side_correlation() != nullptr) {
            connection_documents[index]["boiling_side_correlation"] =
                phase_change_correlation_json(
                    connection->boiling_side_correlation());
        }
        if (connection->heat_transfer_geometry() != nullptr) {
            connection_documents[index]["heat_transfer_geometry"] =
                heat_transfer_geometry_json(
                    connection->heat_transfer_geometry(),
                    "primary", "secondary");
        }
        connection_states[index] = {
            {"id", connection->id()->str()},
            {"secondary_pressure_pa",
             connection->initial_secondary_pressure_pa()},
            {"secondary_liquid_mass_kg",
             connection->initial_secondary_liquid_mass_kg()},
            {"preheater_liquid_mass_kg",
             connection->initial_preheater_liquid_mass_kg()},
            {"preheater_liquid_enthalpy_j_kg",
             connection->initial_preheater_liquid_enthalpy_j_kg()},
            {"separator_liquid_mass_kg",
             connection->initial_separator_liquid_mass_kg()},
            {"separator_liquid_enthalpy_j_kg",
             connection->initial_separator_liquid_enthalpy_j_kg()},
            {"downcomer_liquid_mass_kg",
             connection->initial_downcomer_liquid_mass_kg()},
            {"downcomer_liquid_enthalpy_j_kg",
             connection->initial_downcomer_liquid_enthalpy_j_kg()},
            {"separator_vapor_pressure_pa",
             connection->initial_separator_vapor_pressure_pa()},
            {"separator_vapor_enthalpy_j_kg",
             connection->initial_separator_vapor_enthalpy_j_kg()},
            {"separator_outlet_vapor_mass_fraction",
             connection->initial_separator_outlet_vapor_mass_fraction()},
            {"primary_mass_flow_kg_s",
             connection->initial_primary_mass_flow_kg_s()},
            {"feedwater_mass_flow_kg_s",
             connection->initial_feedwater_mass_flow_kg_s()},
            {"steam_mass_flow_kg_s",
             connection->initial_steam_mass_flow_kg_s()},
            {"blowdown_mass_flow_kg_s",
             connection->initial_blowdown_mass_flow_kg_s()},
            {"circulation_mass_flow_kg_s",
             connection->initial_circulation_mass_flow_kg_s()},
            {"riser_segment_void_fraction",
             std::move(riser_void_fractions)},
            {"primary_segment_outlet_enthalpy_j_kg",
             std::move(primary_enthalpies)},
            {"wall_temperature_k", std::move(wall_temperatures)},
        };
    }
    for (std::size_t index = 0U; index < connection_count; ++index) {
        if (connection_documents[index].is_null() ||
            connection_states[index].is_null()) {
            package_fail("model.simir connection block ordering is incomplete");
        }
    }
    Json boundary_ports = Json::array();
    for (const ir::BoundaryPort* boundary : *root->boundary_ports()) {
        if (boundary->node_index() >= root->nodes()->size()) {
            package_fail("model.simir boundary node is outside the node table");
        }
        Json item{
            {"id", boundary->id()->str()},
            {"pipe_segment", root->nodes()->Get(boundary->node_index())->id()->str()},
        };
        if (boundary->kind() == ir::BoundaryPortKind::prescribed_state) {
            if (boundary->flow_index() != -1) {
                package_fail("model.simir state boundary unexpectedly references a flow");
            }
            item["kind"] = "prescribed_state";
        } else if (boundary->kind() ==
                   ir::BoundaryPortKind::prescribed_flow_state) {
            if (boundary->flow_index() < 0 ||
                static_cast<std::size_t>(boundary->flow_index()) >=
                    root->flows()->size()) {
                package_fail("model.simir prescribed-flow boundary has an invalid flow");
            }
            item["kind"] = "prescribed_flow_state";
            item["flow_path"] =
                root->flows()->Get(boundary->flow_index())->id()->str();
        } else {
            package_fail("model.simir boundary kind is unsupported");
        }
        boundary_ports.push_back(std::move(item));
    }
    const ir::PhaseChangeClosure* stored_phase_change = root->phase_change();
    if (stored_phase_change == nullptr ||
        (stored_phase_change->enabled() &&
         (!(stored_phase_change->evaporation_relaxation_s() > 0.0) ||
          !(stored_phase_change->condensation_relaxation_s() > 0.0)))) {
        package_fail("model.simir phase-change closure is invalid");
    }
    Json phase_change = {{"enabled", stored_phase_change->enabled()}};
    if (stored_phase_change->enabled()) {
        phase_change["evaporation_relaxation_s"] =
            stored_phase_change->evaporation_relaxation_s();
        phase_change["condensation_relaxation_s"] =
            stored_phase_change->condensation_relaxation_s();
    }
    const ir::DriftFluxClosure* stored_drift_flux = root->drift_flux();
    if (stored_drift_flux == nullptr) {
        package_fail("model.simir drift-flux closure is missing");
    }
    Json drift_flux;
    if (stored_drift_flux->mode() == ir::DriftFluxMode::homogeneous) {
        drift_flux = {
            {"mode", "homogeneous"},
            {"c0", 1.0},
            {"drift_velocity_m_s", 0.0},
        };
    } else if (stored_drift_flux->mode() == ir::DriftFluxMode::ishii_harmathy) {
        drift_flux = {{"mode", "ishii_harmathy"}};
    } else {
        package_fail("model.simir drift-flux mode is unsupported");
    }
    const double interfacial_heat = root->interfacial_heat_w_m3_k();
    if (!std::isfinite(interfacial_heat) || interfacial_heat < 0.0) {
        package_fail("model.simir interfacial heat coefficient is invalid");
    }
    Json model = {
        {"schema_version", 1},
        {"model_id", root->model_id()->str()},
        {"model_type", "five_equation_network"},
        {"fluid_systems", std::move(fluid_systems)},
        {"pipe_segments", std::move(nodes)},
        {"flow_paths", std::move(flows)},
        {"heat_walls", std::move(heat_walls)},
        {"devices", std::move(device_documents)},
        {"closures",
         {
             {"drift_flux", std::move(drift_flux)},
             {"friction", {{"model", "churchill_homogeneous"}}},
             {"phase_change", std::move(phase_change)},
             {"interfacial_heat_w_m3_k", interfacial_heat},
             {"wall_heat", {{"enabled", !wall_states.empty()}}},
         }},
    };
    if (!boundary_ports.empty()) {
        model["boundary_ports"] = std::move(boundary_ports);
    }
    if (!connection_documents.empty()) {
        model["connections"] = std::move(connection_documents);
    }
    Json initial = {
        {"schema_version", 1},
        {"units", "SI"},
        {"pipe_segment_states", std::move(node_states)},
        {"flow_states", std::move(flow_states)},
        {"wall_states", std::move(wall_states)},
        {"device_states", std::move(device_states)},
    };
    if (!connection_states.empty()) {
        initial["connection_states"] = std::move(connection_states);
    }
    // Recompiling the normalized IR source also reconstructs runtime-only
    // property-backend instances; those handles are deliberately absent from
    // the deterministic FlatBuffers payload.
    CompiledNetwork compiled = detail::materialize_normalized_network(
        std::move(model), initial);
    const solver::CscPattern expected = sparse_pattern_of(compiled);
    const ir::CscPattern* stored = root->csc_pattern();
    if (stored->column_offsets()->size() != expected.column_offsets().size() ||
        stored->row_indices()->size() != expected.row_indices().size()) {
        package_fail("model.simir CSC shape does not match its topology");
    }
    for (std::size_t index = 0; index < expected.column_offsets().size(); ++index) {
        if (stored->column_offsets()->Get(checked_uint32(index, "CSC column index")) !=
            expected.column_offsets()[index]) {
            package_fail("model.simir CSC column offsets do not match its topology");
        }
    }
    for (std::size_t index = 0; index < expected.row_indices().size(); ++index) {
        if (stored->row_indices()->Get(checked_uint32(index, "CSC row index")) !=
            expected.row_indices()[index]) {
            package_fail("model.simir CSC row indices do not match its topology");
        }
    }
    return compiled;
}

std::vector<std::uint8_t> make_model_package(const CompiledNetwork& compiled) {
    std::map<std::string, Bytes> entries;
    std::string_view stage = "diagnostics";
    try {
        entries.emplace(
            "diagnostics.json",
            bytes_from_string(
                Json{{"schema_version", 1}, {"diagnostics", Json::array()}}
                    .dump(2) +
                "\n"));
        stage = "initial conditions";
        entries.emplace(
            "initial_conditions/nominal.sinic",
            bytes_from_string(
                compiled.normalized_initial_condition.dump(2) + "\n"));
        stage = "manifest";
        entries.emplace(
            "manifest.yaml",
            bytes_from_string(make_manifest(compiled).dump(2) + "\n"));
        stage = "FlatBuffers model IR";
        entries.emplace("model.simir", make_model_ir(compiled));
        stage = "component source map";
        entries.emplace(
            "source-map/components.json",
            bytes_from_string(
                make_component_source_map(compiled).dump(2) + "\n"));
        stage = "normalized model source";
        entries.emplace(
            "sources/model.json",
            bytes_from_string(compiled.normalized_model.dump(2) + "\n"));
        stage = "variable dictionary";
        entries.emplace(
            "variable_dictionary.json",
            bytes_from_string(
                make_variable_dictionary(compiled).dump(2) + "\n"));
        stage = "checksums";
        entries.emplace(
            "checksums.sha256", bytes_from_string(checksum_text(entries)));
        stage = "deterministic ZIP64 container";
        return write_deterministic_zip64(entries);
    } catch (const std::bad_alloc&) {
        package_fail(
            "allocation failed while creating model package " +
            std::string(stage));
    }
}

namespace {

CompiledNetwork load_model_package_impl(
    const std::span<const std::uint8_t> bytes,
    const bool require_byte_canonical_package) {
    const std::map<std::string, Bytes> entries = read_deterministic_zip64(bytes);
    const std::set<std::string> expected_names{
        "checksums.sha256",
        "diagnostics.json",
        "initial_conditions/nominal.sinic",
        "manifest.yaml",
        "model.simir",
        "source-map/components.json",
        "sources/model.json",
        "variable_dictionary.json",
    };
    std::set<std::string> actual_names;
    for (const auto& [name, data] : entries) {
        static_cast<void>(data);
        actual_names.insert(name);
    }
    if (actual_names != expected_names) {
        package_fail("entry set differs from the supported B0 package layout");
    }
    if (string_from_bytes(entries.at("checksums.sha256")) != checksum_text(entries)) {
        package_fail("checksums.sha256 does not match package payloads");
    }

    // The FlatBuffers IR is the executable source of truth. Loading it once
    // verifies the IR schema and sparse structure and creates the runtime-only
    // equation blocks/property backends. The JSON entries remain diagnostics
    // and authoring mirrors; their hashes and syntax are checked below, but the
    // runtime path does not compile them a second time.
    const Bytes& stored_ir = entries.at("model.simir");
    CompiledNetwork ir_compiled = load_model_ir(stored_ir);
    const Json model = parse_json_entry(entries, "sources/model.json");
    const Json initial = parse_json_entry(entries, "initial_conditions/nominal.sinic");
    const Json expected_diagnostics = {
        {"schema_version", 1}, {"diagnostics", Json::array()}};
    if (parse_json_entry(entries, "diagnostics.json") !=
        expected_diagnostics) {
        package_fail("diagnostics.json does not match model.simir");
    }
    const Json manifest = parse_json_entry(entries, "manifest.yaml");
    static_cast<void>(
        parse_json_entry(entries, "source-map/components.json"));
    static_cast<void>(
        parse_json_entry(entries, "variable_dictionary.json"));
    try {
        if (!manifest.is_object() ||
            manifest.value("package_format", 0) != 1 ||
            manifest.value("platform_api", 0) != 1 ||
            manifest.value("model_ir_version", 0U) != required_model_ir_version(ir_compiled) ||
            manifest.value("component_library_version", std::string{}) !=
                component_library_version ||
            manifest.value("project_id", std::string{}) != ir_compiled.model_id ||
            manifest.value("pipe_segment_count", std::size_t(-1)) !=
                ir_compiled.network.nodes.size() ||
            manifest.value("flow_path_count", std::size_t(-1)) !=
                ir_compiled.network.flows.size() ||
            manifest.value("heat_wall_count", std::size_t(-1)) !=
                ir_compiled.network.heat_walls.size() ||
            manifest.value("device_block_count", std::size_t(-1)) !=
                ir_compiled.network.equation_blocks.size() ||
            (manifest.contains("model_packs") &&
             manifest.at("model_packs") !=
                 make_model_pack_resolution_document(
                     resolve_compiled_model_packs(ir_compiled))) ||
            !model.is_object() ||
            model.value("model_id", std::string{}) != ir_compiled.model_id ||
            !initial.is_object()) {
            package_fail(
                "package manifest or source mirror does not match model.simir");
        }
    } catch (const Json::exception& error) {
        package_fail(
            "package manifest or source mirror is invalid: " +
            std::string(error.what()));
    }

    // Validation and inspection can still demand the exact deterministic ZIP
    // representation and source-to-IR semantic equivalence. Initialization
    // and dynamic execution use the checks above and avoid both the duplicate
    // source compilation and this allocation-heavy regeneration.
    if (require_byte_canonical_package) {
        const CompiledNetwork source_compiled =
            compile_minimal_network(model, initial);
        if (make_model_ir(source_compiled) != stored_ir ||
            ir_compiled.model_id != source_compiled.model_id) {
            package_fail(
                "model.simir does not match the normalized package sources");
        }
        if (manifest.contains("model_packs") &&
            make_model_package(source_compiled) !=
                Bytes(bytes.begin(), bytes.end())) {
            package_fail(
                "package is not canonical or its metadata is inconsistent");
        }
    }
    return ir_compiled;
}

}  // namespace

CompiledNetwork load_model_package(const std::span<const std::uint8_t> bytes) {
    return load_model_package_impl(bytes, true);
}

CompiledNetwork load_model_package_for_runtime(
    const std::span<const std::uint8_t> bytes) {
    return load_model_package_impl(bytes, false);
}

}  // namespace pts::model
