#include "pts/model/component_catalog.hpp"

#include "pts/model/component_description.hpp"
#include "pts/model/model_pack_description.hpp"
#include "pts/model/reactor_heat_pipe_source.hpp"
#include "pts/model/electrical_machine_source.hpp"

#include "pts/physics/flow_domain.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/thermo/helium_xenon_ideal_gas_backend.hpp"
#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"
#include "pts/thermo/coolprop_water_steam_backend.hpp"
#include "pts/thermo/property_backend.hpp"

#include <initializer_list>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pts::model {
namespace {

using Json = nlohmann::json;

devices::ReactorPointKineticsBlockParameters demonstration_reactor() {
    // Explicit engineering example only: no specific core/fuel is claimed.
    return {{{.000215,.001424,.001274,.002568,.000748,.000273},{.0124,.0305,.111,.301,1.14,3.01},
        1.e-5,400000.,800000.,4000.,-3.,-1.,1000.,900.,.06,20.},400000.,800000.,300.,1600.,-3000.,100.};
}
devices::HeatPipeBlockParameters demonstration_heat_pipe() { return {{100,200.,200.,400.,8000.},300.,1600.,880.}; }

Json string_array(const std::vector<std::string_view>& values) {
    Json result = Json::array();
    for (const std::string_view value : values) {
        result.push_back(value);
    }
    return result;
}

Json model_pack(const ModelPackDescription& description) {
    return {
        {"id", description.id},
        {"version", description.version},
        {"display_name_zh", description.display_name_zh},
        {"description_zh", description.description_zh},
        {"visibility", model_pack_visibility_id(description.visibility)},
        {"requires", string_array(description.required_pack_ids)},
        {"recommends", string_array(description.recommended_pack_ids)},
        {"component_type_ids", string_array(description.component_type_ids)},
        {"working_fluid_ids", string_array(description.working_fluid_ids)},
        {"property_backend_ids",
         string_array(description.property_backend_ids)},
        {"example_case_ids", string_array(description.example_case_ids)},
    };
}

const ModelPackDescription& require_component_model_pack(
    const std::string_view type_id) {
    const ModelPackDescription* owner =
        find_model_pack_owning_component(type_id);
    if (owner == nullptr) {
        throw std::logic_error(
            "component model-pack owner is missing for type " +
            std::string(type_id));
    }
    return *owner;
}

const ModelPackDescription& require_working_fluid_model_pack(
    const std::string_view id) {
    const ModelPackDescription* owner =
        find_model_pack_owning_working_fluid(id);
    if (owner == nullptr) {
        throw std::logic_error(
            "working-fluid model-pack owner is missing for " +
            std::string(id));
    }
    return *owner;
}

const ModelPackDescription& require_property_backend_model_pack(
    const std::string_view id) {
    const ModelPackDescription* owner =
        find_model_pack_owning_property_backend(id);
    if (owner == nullptr) {
        throw std::logic_error(
            "property-backend model-pack owner is missing for " +
            std::string(id));
    }
    return *owner;
}

Json runtime_limit_binding(const ComponentRuntimeLimitBinding& binding) {
    return {
        {"path", binding.parameter_path},
        {"multiplier", binding.multiplier},
        {"offset", binding.offset},
    };
}

Json runtime_signal(const ComponentRuntimeSignalDescription& signal) {
    Json result{
        {"id", signal.id},
        {"display_name_zh", signal.display_name_zh},
        {"unit", signal.unit},
        {"source", component_runtime_signal_source_id(signal.source)},
    };
    if (signal.minimum.has_value()) {
        result["minimum"] = *signal.minimum;
    }
    if (signal.maximum.has_value()) {
        result["maximum"] = *signal.maximum;
    }
    if (signal.exclusive_minimum.has_value()) {
        result["exclusive_minimum"] = *signal.exclusive_minimum;
    }
    if (signal.exclusive_maximum.has_value()) {
        result["exclusive_maximum"] = *signal.exclusive_maximum;
    }
    if (signal.minimum_from.has_value()) {
        result["minimum_from"] =
            runtime_limit_binding(*signal.minimum_from);
    }
    if (signal.maximum_from.has_value()) {
        result["maximum_from"] =
            runtime_limit_binding(*signal.maximum_from);
    }
    if (signal.available_when.has_value()) {
        result["available_when"] = Json{
            {signal.available_when->parameter_path,
             signal.available_when->equals}};
    }
    return result;
}

Json common_component_ports(const ModelComponentDescription& description) {
    Json result = Json::array();
    for (const ComponentPortDescription& item : description.ports) {
        result.push_back({
            {"id", item.id},
            {"display_name_zh", item.display_name_zh},
            {"physical_domain", component_port_domain_id(item.physical_domain)},
            {"direction", component_port_direction_id(item.direction)},
            {"cardinality", component_port_cardinality_id(item.cardinality)},
        });
    }
    return result;
}

Json runtime_control_contract(const std::string_view type_id) {
    const ModelComponentDescription* description =
        find_model_component_description(type_id);
    if (description == nullptr) {
        throw std::logic_error(
            "common component description is missing for type " +
            std::string(type_id));
    }
    Json inputs = Json::array();
    for (const ComponentRuntimeSignalDescription& signal :
         description->runtime_inputs) {
        inputs.push_back(runtime_signal(signal));
    }
    Json measurements = Json::array();
    for (const ComponentRuntimeSignalDescription& signal :
         description->runtime_measurements) {
        measurements.push_back(runtime_signal(signal));
    }
    return {
        {"input_coverage", "complete"},
        {"measurement_coverage", "recommended_for_control_authoring"},
        {"instance_limit_source", "compiled_equation_block_descriptor"},
        {"inputs", std::move(inputs)},
        {"measurements", std::move(measurements)},
    };
}

Json field(
    const std::string_view path,
    const std::string_view display_name_zh,
    const std::string_view value_type,
    const bool required,
    const std::string_view unit = {},
    Json constraints = Json::object()) {
    Json result{
        {"path", path},
        {"display_name_zh", display_name_zh},
        {"value_type", value_type},
        {"required", required},
    };
    if (!unit.empty()) {
        result["unit"] = unit;
    }
    for (auto& [key, value] : constraints.items()) {
        result[key] = std::move(value);
    }
    return result;
}

Json initial_state_contract(
    const std::string_view type_id,
    const std::string_view source_section) {
    const auto contract = [](
        const std::string_view section,
        std::vector<Json> fields,
        Json defaults = Json::object(),
        std::initializer_list<std::string_view> length_dependencies = {}) {
        Json dependencies = Json::array();
        for (const std::string_view dependency : length_dependencies) {
            dependencies.push_back(dependency);
        }
        return Json{
            {"section", section},
            {"required", true},
            {"field_coverage", "complete"},
            {"fields", std::move(fields)},
            {"defaults", std::move(defaults)},
            {"length_dependencies", std::move(dependencies)},
        };
    };
    const auto identity_field = []() {
        return field(
            "id", "对象标识", "string", true, {},
            {{"pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}});
    };
    const auto two_phase_state_fields = [&identity_field]() {
        return std::vector<Json>{
            identity_field(),
            field(
                "state_basis", "热力状态输入方式", "enum", false, {},
                {{"choices", Json::array(
                    {"pressure_temperature", "pressure_void_fraction",
                     "pressure_void_phase_temperatures",
                     "pressure_equilibrium_quality", "phase_ph"})},
                 {"default", "pressure_temperature"}}),
            field(
                "pressure_pa", "压力", "number", true, "Pa",
                {{"minimum", 1000.0}, {"maximum", 22000000.0}}),
            field(
                "temperature_k", "温度", "number", false, "K",
                {{"minimum", 273.15}, {"maximum", 2273.15},
                 {"required_when", Json{{"state_basis", "pressure_temperature"}}}}),
            field(
                "equilibrium_vapor_mass_fraction", "热平衡含汽率", "number",
                false, "1", {{"minimum", 0.0}, {"maximum", 1.0},
                {"required_when", Json{{"state_basis", "pressure_equilibrium_quality"}}}}),
            field(
                "void_fraction", "空泡份额", "number", false, "1",
                {{"minimum", 0.0}, {"maximum", 1.0},
                 {"required_when", Json{{"state_basis", Json::array(
                     {"pressure_void_fraction",
                      "pressure_void_phase_temperatures", "phase_ph"})}}}}),
            field(
                "vapor_temperature_k", "汽相温度", "number", false, "K",
                {{"minimum", 273.15}, {"maximum", 2273.15},
                 {"required_when", Json{{"state_basis", "pressure_void_phase_temperatures"}}}}),
            field(
                "liquid_temperature_k", "液相温度", "number", false, "K",
                {{"minimum", 273.15}, {"maximum", 2273.15},
                 {"required_when", Json{{"state_basis", "pressure_void_phase_temperatures"}}}}),
            field(
                "vapor_enthalpy_j_kg", "汽相比焓", "number", false, "J/kg",
                {{"exclusive_minimum", 0.0},
                 {"required_when", Json{{"state_basis", "phase_ph"}}}}),
            field(
                "liquid_enthalpy_j_kg", "液相比焓", "number", false, "J/kg",
                {{"exclusive_minimum", 0.0},
                 {"required_when", Json{{"state_basis", "phase_ph"}}}}),
        };
    };

    if (type_id == "pipe_segment_v1") {
        return contract(
            "pipe_segment_states", two_phase_state_fields(),
            {{"state_basis", "pressure_temperature"},
             {"pressure_pa", 1000000.0},
             {"temperature_k", 300.0}});
    }
    if (type_id == "network_flow_path_v1") {
        return contract(
            "flow_states",
            {identity_field(),
             field("mass_flow_kg_s", "质量流量", "number", true, "kg/s")},
            {{"mass_flow_kg_s", 0.0}});
    }
    if (type_id == "network_heat_wall_v1") {
        return contract(
            "wall_states",
            {identity_field(),
             field(
                 "temperature_k", "壁面温度", "number", true, "K",
                 {{"minimum", 250.0}, {"maximum", 2000.0}})},
            {{"temperature_k", 550.0}});
    }
    if (source_section == "boundary_ports") {
        return nullptr;
    }
    if (type_id == "actuated_regulating_valve_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field(
                 "opening", "阀门开度", "number", true, "1",
                 {{"minimum", 0.0}, {"maximum", 1.0}})},
            {{"opening", 1.0}});
    }
    if (type_id == "check_valve_v1") {
        return contract(
            "device_states",
            {identity_field(), field("open", "阀门开启状态", "boolean", true)},
            {{"open", true}});
    }
    if (type_id == "electric_motor_v1" || type_id == "resistive_generator_v1") {
        return contract("device_states",{identity_field(),field("speed_rpm","初始转速","number",true,"rpm")},
            {{"speed_rpm",1500.0}},{"转速初值应与连接的轴系一致；本模块不重复设置转动惯量。"});
    }
    if (type_id == "double_inertia_torsional_shaft_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field("driver_speed_rpm", "原动机侧转速", "number", false, "rpm",
                   {{"preferred_input", true}, {"one_of_required", "driver_speed"}}),
             field("load_speed_rpm", "负载侧转速", "number", false, "rpm",
                   {{"preferred_input", true}, {"one_of_required", "load_speed"}}),
             field("driver_speed_rad_s", "原动机侧转速（兼容字段）", "number", false, "rad/s",
                   {{"compatibility_alias_for", "driver_speed_rpm"},
                    {"one_of_required", "driver_speed"}}),
             field("load_speed_rad_s", "负载侧转速（兼容字段）", "number", false, "rad/s",
                   {{"compatibility_alias_for", "load_speed_rpm"},
                    {"one_of_required", "load_speed"}}),
             field("relative_angle_rad", "两端相对扭角", "number", true, "rad"),
             field("driver_brake_reaction_torque_nm", "原动机侧制动反力矩", "number", false, "N*m", {{"default", 0.0}}),
             field("load_brake_reaction_torque_nm", "负载侧制动反力矩", "number", false, "N*m", {{"default", 0.0}}),
             field("brake_command_state", "机械抱闸指令状态", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"default", 0.0}}),
             field("brake_locked_state", "严格零转速锁定状态", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"default", 0.0}})},
            {{"driver_speed_rpm", 3000.0},
             {"load_speed_rpm", 3000.0},
             {"relative_angle_rad", 0.0}},
            {"界面使用原动机侧和负载侧转速（rpm）；旧文件的rad/s字段仅用于兼容读取，两组不能同时出现。"});
    }
    if (type_id == "immersed_reboiler_v1") {
        std::vector<Json> fields{identity_field()};
        for (const auto& [name,label] : {std::pair{"hot","热侧初始状态"},std::pair{"cold","冷侧初始状态"}}) {
            fields.push_back(field(name,label,"object",true));
            for (auto entry : two_phase_state_fields()) {
                if (entry["path"] == "id") continue;
                entry["path"] = std::string(name)+"."+entry["path"].get<std::string>();
                entry["authoring_group"] = name;
                if (entry.contains("required_when")) {
                    const auto basis=entry["required_when"]["state_basis"];
                    entry["required_when"]={{std::string(name)+".state_basis",basis}};
                }
                fields.push_back(std::move(entry));
            }
        }
        fields.push_back(field("wall_temperature_k","初始壁温","number",true,"K",{{"authoring_group","wall"}}));
        fields.push_back(field("heat_flow_w","内部热流迭代初猜","array",false,"W",
            {{"array_item_type","number"},{"minimum_items",4},{"maximum_items",4},
             {"default",Json::array({0,0,0,0})},{"authoring_hidden",true}}));
        return contract("device_states",std::move(fields));
    }
    if (type_id == "two_phase_control_volume_v1") {
        return contract(
            "device_states", two_phase_state_fields(),
            {{"state_basis", "pressure_temperature"},
             {"pressure_pa", 1000000.0},
             {"temperature_k", 300.0}});
    }
    if (type_id == "single_phase_compressible_control_volume_v1" ||
        type_id == "electric_heater_v1" || type_id == "single_phase_heat_receiver_v1") {
        std::vector<Json> fields{
            identity_field(),
            field(
                "state_basis", "热力状态输入方式", "enum", false, {},
                {{"choices", Json::array(
                    {"pressure_temperature", "pressure_specific_enthalpy"})},
                 {"default", "pressure_temperature"}}),
            field("pressure_pa", "压力", "number", true, "Pa",
                  {{"exclusive_minimum", 0.0}}),
            field("temperature_k", "工质温度", "number", false, "K",
                  {{"exclusive_minimum", 0.0},
                   {"required_when",
                    Json{{"state_basis", "pressure_temperature"}}}}),
            field("specific_enthalpy_j_kg", "比焓（兼容输入）", "number",
                  false, "J/kg",
                  {{"required_when",
                    Json{{"state_basis", "pressure_specific_enthalpy"}}}}),
        };
        Json defaults{{"state_basis", "pressure_temperature"},
                      {"pressure_pa", 1000000.0},
                      {"temperature_k", 300.0}};
        if (type_id == "electric_heater_v1" || type_id == "single_phase_heat_receiver_v1") {
            fields.push_back(field(
                "structure_temperature_k", "结构温度", "number", true, "K",
                {{"exclusive_minimum", 0.0}, {"default", 310.0},
                 {"authoring_note_zh",
                  type_id=="single_phase_heat_receiver_v1" ? "受热壁、壳体及内部金属结构的初始集总温度" : "加热元件、壳体及内部金属结构的初始集总温度"}}));
            defaults["structure_temperature_k"] = 310.0;
        }
        return contract(
            "device_states", std::move(fields), std::move(defaults));
    }
    if (type_id == "surge_tank_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field("cover_gas_pressure_pa", "不凝气体空间压力", "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("liquid_level_m", "液位", "number", true, "m", {{"minimum", 0.0}}),
             field("liquid_temperature_k", "液体温度", "number", true, "K",
                   {{"minimum", 273.15}, {"maximum", 647.0}})},
            {{"cover_gas_pressure_pa", 500000.0},
             {"liquid_level_m", 2.0},
             {"liquid_temperature_k", 333.15}});
    }
    if (type_id == "deaerator_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field("pressure_pa", "除氧器压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("liquid_level_fraction", "初始液位比例", "number", true,
                   "1", {{"minimum", 0.0}, {"maximum", 1.0},
                         {"authoring_note_zh",
                          "0对应允许最低液位，1对应允许最高液位"}})},
            {{"pressure_pa", 500000.0},
             {"liquid_level_fraction", 0.5}});
    }
    if (type_id == "flash_tank_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field("pressure_pa", "闪蒸箱压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("liquid_level_fraction", "初始液位比例", "number", true,
                   "1", {{"minimum", 0.0}, {"maximum", 1.0},
                         {"authoring_note_zh",
                          "0对应允许最低液位，1对应允许最高液位"}})},
            {{"pressure_pa", 500000.0},
             {"liquid_level_fraction", 0.5}});
    }
    if (type_id == "reactor_point_kinetics_v1") {
        std::vector<Json> f{identity_field(),field("fission_power_w","初始裂变功率","number",true,"W",{{"minimum",0.}}),
            field("fuel_temperature_k","燃料平均温度","number",true,"K"),field("structure_temperature_k","堆芯结构平均温度","number",true,"K")};
        for(int i=1;i<=6;++i) f.push_back(field("precursor_"+std::to_string(i)+"_power_w","第"+std::to_string(i)+"组缓发先驱核等效库存","number",false,"W",{{"minimum",0.},{"authoring_note_zh","省略时按初始裂变功率取平衡库存，不是额外热源。"}}));
        f.push_back(field("decay_heat_inventory_w","衰变热等效库存","number",false,"W",{{"minimum",0.}}));
        f.push_back(field("reactivity_pcm","初始总反应性","number",false,"pcm"));
        f.push_back(field("thermal_power_w","初始总释热功率","number",false,"W",{{"minimum",0.}}));
        return contract("device_states",std::move(f),{{"fission_power_w",400000.},{"fuel_temperature_k",1000.},{"structure_temperature_k",900.}});
    }
    if (type_id == "heat_pipe_v1") return contract("device_states",{identity_field(),
        field("evaporator_temperature_k","蒸发段平均温度","number",true,"K"),field("condenser_temperature_k","冷凝段平均温度","number",true,"K"),
        field("axial_heat_flow_w","初始轴向输热功率","number",false,"W")},{{"evaporator_temperature_k",880.},{"condenser_temperature_k",870.}});
    if (type_id == "thermal_capacitance_v1") {
        return contract(
            "device_states",
            {identity_field(),
             field("temperature_k", "温度", "number", true, "K", {{"exclusive_minimum", 0.0}})},
            {{"temperature_k", 550.0}});
    }
    if (type_id == "ideal_shaft_connection_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("transmitted_torque_nm", "传递转矩", "number", true, "N*m")},
            {{"transmitted_torque_nm", 0.0}});
    }
    if (type_id == "two_phase_flow_connection_v1" ||
        type_id == "single_phase_compressible_flow_connection_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("mass_flow_kg_s", "质量流量", "number", true, "kg/s")},
            {{"mass_flow_kg_s", 0.0}});
    }
    if (type_id == "finite_thermal_connection_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("heat_flow_w", "热流率", "number", true, "W")},
            {{"heat_flow_w", 0.0}});
    }
    if (type_id == "steam_turbine_stage_group_v1" ||
        type_id == "centrifugal_pump_v1" ||
        type_id == "compressible_gas_compressor_v1" ||
        type_id == "compressible_gas_turbine_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("mass_flow_kg_s", "质量流量", "number", true, "kg/s"),
             field("transmitted_torque_nm", "传递转矩", "number", true, "N*m")});
    }
    if (type_id == "moisture_separator_reheater_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("wet_steam_inlet_mass_flow_kg_s", "湿蒸汽入口流量",
                   "number", true, "kg/s"),
             field("separated_drain_mass_flow_kg_s", "分离水流量",
                   "number", true, "kg/s"),
             field("reheated_steam_mass_flow_kg_s", "再热蒸汽流量",
                   "number", true, "kg/s"),
             field("heating_steam_mass_flow_kg_s", "加热蒸汽流量",
                   "number", true, "kg/s"),
             field("heating_drain_mass_flow_kg_s", "加热蒸汽疏水流量",
                   "number", true, "kg/s")});
    }
    if (type_id == "closed_feedwater_heater_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("extraction_steam_mass_flow_kg_s", "抽汽流量",
                   "number", true, "kg/s"),
             field("drain_mass_flow_kg_s", "疏水流量",
                   "number", true, "kg/s"),
             field("feedwater_inlet_mass_flow_kg_s", "给水入口流量",
                   "number", true, "kg/s"),
             field("feedwater_outlet_mass_flow_kg_s", "给水出口流量",
                   "number", true, "kg/s"),
             field("shell_pressure_pa", "壳侧初始压力", "number", false,
                   "Pa", {{"model_required_when",
                            Json{{"model_variant", "dynamic_shell"}}}}),
             field("drain_liquid_level_fraction", "疏水初始液位比例",
                   "number", false, "1",
                   {{"minimum", 0.0}, {"maximum", 1.0},
                    {"model_required_when",
                     Json{{"model_variant", "dynamic_shell"}}}})});
    }
    if (type_id == "two_stream_heat_exchanger_v1" ||
        type_id == "drain_cooler_v1" ||
        type_id == "multi_medium_recuperator_v1" ||
        type_id == "multi_medium_heat_exchanger_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("hot_mass_flow_kg_s", "热侧质量流量", "number", true, "kg/s"),
             field("cold_mass_flow_kg_s", "冷侧质量流量", "number", true, "kg/s"),
             field("hot_state_basis", "热侧状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("hot_segment_outlet_temperature_k", "热侧各段出口温度", "array", false, "K", {{"array_item_type", "number"}, {"required_when", Json{{"hot_state_basis", "pressure_temperature"}}}}),
             field("hot_segment_outlet_enthalpy_j_kg", "热侧各段出口比焓", "array", false, "J/kg", {{"array_item_type", "number"}, {"required_when", Json{{"hot_state_basis", "pressure_specific_enthalpy"}}}}),
             field("cold_state_basis", "冷侧状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("cold_segment_outlet_temperature_k", "冷侧各段出口温度", "array", false, "K", {{"array_item_type", "number"}, {"required_when", Json{{"cold_state_basis", "pressure_temperature"}}}}),
             field("cold_segment_outlet_enthalpy_j_kg", "冷侧各段出口比焓", "array", false, "J/kg", {{"array_item_type", "number"}, {"required_when", Json{{"cold_state_basis", "pressure_specific_enthalpy"}}}}),
             field("wall_temperature_k", "各段壁温", "array", true, "K", {{"array_item_type", "number"}})},
            Json::object(),
            {"热侧状态数组、冷侧状态数组和各段壁温的数量均等于模型参数‘每侧离散段数’"});
    }
    if (type_id == "shell_and_tube_surface_condenser_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("shell_pressure_pa", "纯蒸汽壳侧压力", "number", false, "Pa"),
             field("steam_partial_pressure_pa", "蒸汽分压力", "number", false, "Pa"),
             field("noncondensable_partial_pressure_pa", "不凝气体分压力", "number", false, "Pa"),
             field("noncondensable_gas_mass_kg", "不凝气体精确初始质量", "number", false, "kg",
                   {{"minimum", 0.0}, {"authoring_hidden", true}}),
             field(
                 "hotwell_level_fraction", "热井初始液位比例", "number", true,
                 "1", { /* 0 maps to the permitted minimum level and 1 to
                           the permitted maximum level. */
                     {"minimum", 0.0}, {"maximum", 1.0}, {"default", 0.5},
                     {"authoring_note_zh",
                      "0对应最低允许液位，1对应最高允许液位；修改壳侧容积或热井面积后，程序按新几何重新换算液体质量"}}),
             field(
                 "hotwell_liquid_mass_kg", "热井液体质量（兼容字段）",
                 "number", false, "kg", {{"authoring_hidden", true}}),
             field("steam_mass_flow_kg_s", "蒸汽质量流量", "number", true, "kg/s"),
             field("condensate_mass_flow_kg_s", "凝结水质量流量", "number", true, "kg/s"),
             field("cooling_water_mass_flow_kg_s", "冷却水质量流量", "number", true, "kg/s"),
             field("cooling_water_state_basis", "冷却水状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("cooling_water_segment_outlet_temperature_k", "冷却水各段出口温度", "array", false, "K", {{"array_item_type", "number"}, {"required_when", Json{{"cooling_water_state_basis", "pressure_temperature"}}}}),
             field("cooling_water_segment_outlet_enthalpy_j_kg", "冷却水各段出口比焓", "array", false, "J/kg", {{"array_item_type", "number"}, {"required_when", Json{{"cooling_water_state_basis", "pressure_specific_enthalpy"}}}}),
             field("wall_temperature_k", "各段管壁温度", "array", true, "K", {{"array_item_type", "number"}})},
            Json::object(),
            {"冷却水状态数组和各段管壁温度的数量均等于‘管侧流程数 × 每流程离散段数’"});
    }
    if (type_id == "steam_jet_air_ejector_v1" ||
        type_id == "liquid_ring_vacuum_pump_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field(
                 "noncondensable_extraction_mass_flow_kg_s",
                 "不凝气体抽出质量流量", "number", true, "kg/s",
                 {{"minimum", 0.0}})});
    }
    if (type_id == "pwr_u_tube_natural_circulation_steam_generator_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("secondary_pressure_pa", "二次侧压力", "number", true, "Pa"),
             field(
                 "secondary_liquid_level_fraction", "二次侧初始水位比例",
                 "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0},
                 {"default", 0.5}, {"authoring_note_zh",
                 "0对应最低真实水位，1对应最高真实水位"}}),
             field(
                 "secondary_liquid_mass_kg", "二次侧液体质量（兼容字段）",
                 "number", false, "kg", {{"authoring_hidden", true}}),
             field(
                 "preheater_liquid_inventory_factor", "预热段初始液体量系数",
                 "number", true, "1", {{"minimum", 0.0}, {"maximum", 5.0},
                 {"default", 1.0}, {"authoring_note_zh",
                 "相对于设计给水流量与预热段停留时间确定的液体量"}}),
             field(
                 "preheater_liquid_mass_kg", "预热段液体质量（兼容字段）",
                 "number", false, "kg", {{"authoring_hidden", true}}),
             field("secondary_internal_state_basis", "二次侧内部状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("preheater_liquid_temperature_k", "预热段液体温度", "number", false, "K", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_temperature"}}}}),
             field("preheater_liquid_enthalpy_j_kg", "预热段液体比焓", "number", false, "J/kg", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_specific_enthalpy"}}}}),
             field(
                 "separator_liquid_inventory_factor", "分离器初始液体量系数",
                 "number", true, "1", {{"minimum", 0.0}, {"maximum", 5.0},
                 {"default", 1.0}, {"authoring_note_zh",
                 "相对于设计循环液流量与分离器液相停留时间确定的液体量"}}),
             field(
                 "separator_liquid_mass_kg", "分离器液体质量（兼容字段）",
                 "number", false, "kg", {{"authoring_hidden", true}}),
             field("separator_liquid_temperature_k", "分离器液体温度", "number", false, "K", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_temperature"}}}}),
             field("separator_liquid_enthalpy_j_kg", "分离器液体比焓", "number", false, "J/kg", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_specific_enthalpy"}}}}),
             field(
                 "downcomer_liquid_fill_fraction", "下降腔初始充液比例",
                 "number", true, "1", {{"minimum", 1.0}, {"maximum", 1.0},
                 {"default", 1.0}, {"authoring_note_zh",
                 "满水下降腔固定为1；质量由有效储水容积和液体密度计算，容积在模型参数中设置"}}),
             field(
                 "downcomer_liquid_mass_kg", "下降腔液体质量（兼容字段）",
                 "number", false, "kg", {{"authoring_hidden", true}}),
             field("downcomer_liquid_temperature_k", "下降腔液体温度", "number", false, "K", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_temperature"}}}}),
             field("downcomer_liquid_enthalpy_j_kg", "下降腔液体比焓", "number", false, "J/kg", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_specific_enthalpy"}}}}),
             field("separator_vapor_pressure_pa", "分离器汽相压力", "number", true, "Pa"),
             field("separator_vapor_temperature_k", "分离器汽相温度", "number", false, "K", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_temperature"}}}}),
             field("separator_vapor_enthalpy_j_kg", "分离器汽相比焓", "number", false, "J/kg", {{"required_when", Json{{"secondary_internal_state_basis", "pressure_specific_enthalpy"}}}}),
             field("separator_outlet_vapor_mass_fraction", "分离器出口汽相质量份额", "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("primary_mass_flow_kg_s", "一次侧质量流量", "number", true, "kg/s"),
             field("feedwater_mass_flow_kg_s", "给水质量流量", "number", true, "kg/s"),
             field("steam_mass_flow_kg_s", "蒸汽质量流量", "number", true, "kg/s"),
             field("blowdown_mass_flow_kg_s", "排污质量流量", "number", true, "kg/s"),
             field("circulation_mass_flow_kg_s", "自然循环质量流量", "number", true, "kg/s"),
             field("riser_segment_void_fraction", "上升段各段空泡份额", "array", true, "1", {{"array_item_type", "number"}, {"minimum", 0.0}, {"maximum", 1.0}}),
             field("primary_state_basis", "一次侧状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("primary_segment_outlet_temperature_k", "一次侧各段出口温度", "array", false, "K", {{"array_item_type", "number"}, {"required_when", Json{{"primary_state_basis", "pressure_temperature"}}}}),
             field("primary_segment_outlet_enthalpy_j_kg", "一次侧各段出口比焓", "array", false, "J/kg", {{"array_item_type", "number"}, {"required_when", Json{{"primary_state_basis", "pressure_specific_enthalpy"}}}}),
             field("wall_temperature_k", "各段传热管壁温度", "array", true, "K", {{"array_item_type", "number"}})},
            Json::object(),
            {"上升段空泡份额数量等于‘二次侧上升段分段数’",
             "一次侧状态数组和传热管壁温度数量均等于‘一次侧分段数’"});
    }
    if (type_id == "once_through_steam_generator_v1") {
        return contract(
            "connection_states",
            {identity_field(),
             field("primary_mass_flow_kg_s", "一次侧质量流量", "number", true, "kg/s"),
             field("secondary_face_mass_flow_kg_s", "二次侧各分段界面质量流量", "array", true, "kg/s", {{"array_item_type", "number"}}),
             field("secondary_segment_states", "二次侧各段热力状态", "array", true, {}, {{"array_item_type", "object"}}),
             field("secondary_segment_states[].state_basis", "热力状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_void_fraction", "pressure_void_phase_temperatures", "pressure_equilibrium_quality", "phase_ph"})}, {"default", "pressure_temperature"}}),
             field("secondary_segment_states[].pressure_pa", "压力", "number", true, "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}}),
             field("secondary_segment_states[].temperature_k", "温度", "number", false, "K", {{"minimum", 273.15}, {"maximum", 2273.15}, {"required_when", Json{{"state_basis", "pressure_temperature"}}}}),
             field("secondary_segment_states[].equilibrium_vapor_mass_fraction", "热平衡含汽率", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_when", Json{{"state_basis", "pressure_equilibrium_quality"}}}}),
             field("secondary_segment_states[].void_fraction", "空泡份额", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_when", Json{{"state_basis", Json::array({"pressure_void_fraction", "pressure_void_phase_temperatures", "phase_ph"})}}}}),
             field("secondary_segment_states[].vapor_temperature_k", "汽相温度", "number", false, "K", {{"minimum", 273.15}, {"maximum", 2273.15}, {"required_when", Json{{"state_basis", "pressure_void_phase_temperatures"}}}}),
             field("secondary_segment_states[].liquid_temperature_k", "液相温度", "number", false, "K", {{"minimum", 273.15}, {"maximum", 2273.15}, {"required_when", Json{{"state_basis", "pressure_void_phase_temperatures"}}}}),
             field("secondary_segment_states[].vapor_enthalpy_j_kg", "汽相比焓", "number", false, "J/kg", {{"exclusive_minimum", 0.0}, {"required_when", Json{{"state_basis", "phase_ph"}}}}),
             field("secondary_segment_states[].liquid_enthalpy_j_kg", "液相比焓", "number", false, "J/kg", {{"exclusive_minimum", 0.0}, {"required_when", Json{{"state_basis", "phase_ph"}}}}),
             field("primary_state_basis", "一次侧状态输入方式", "enum", true, {}, {{"choices", Json::array({"pressure_temperature", "pressure_specific_enthalpy"})}, {"default", "pressure_temperature"}}),
             field("primary_segment_outlet_temperature_k", "一次侧各段出口温度", "array", false, "K", {{"array_item_type", "number"}, {"required_when", Json{{"primary_state_basis", "pressure_temperature"}}}}),
             field("primary_segment_outlet_enthalpy_j_kg", "一次侧各段出口比焓", "array", false, "J/kg", {{"array_item_type", "number"}, {"required_when", Json{{"primary_state_basis", "pressure_specific_enthalpy"}}}}),
             field("wall_temperature_k", "各段传热管壁温度", "array", true, "K", {{"array_item_type", "number"}})},
            Json::object(),
            {"二次侧分段界面质量流量数量等于‘二次侧离散段数 + 1’",
             "二次侧热力状态、一次侧状态和传热管壁温度数量均等于‘二次侧离散段数’"});
    }
    return nullptr;
}

Json creation_contract(
    const std::string_view type_id,
    const std::string_view source_section,
    const std::string_view topology_role) {
    std::string_view status = "requires_configuration";
    std::string_view port_binding_mode = "after_creation";
    std::string_view note =
        "先填写设备参数和初始状态；创建后从画布具名接点拖线完成物理端口连接。";
    Json source_defaults = Json::object();
    std::string id_prefix = "component";

    if (type_id == "network_heat_wall_v1") {
        status = "requires_configuration";
        port_binding_mode = "after_creation";
        note =
            "在管段的‘管壁传热’设置中启用，填写管壁热容量、汽液侧导热能力和初始壁温；所属管段由当前选择自动确定。";
        id_prefix = "heat_wall";
    } else if (type_id == "pipe_segment_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "创建管段后，可通过边框接点连接相邻管段、设备和边界条件。";
        id_prefix = "pipe_segment";
        source_defaults = {{"volume_m3", 1.0}, {"elevation_m", 0.0}};
    } else if (type_id == "electric_motor_v1" || type_id == "resistive_generator_v1") {
        status="ready";port_binding_mode="after_creation";
        note="通过机械轴接点连接轴系；电气参数为平均值等效参数，不代表交流电网或电磁暂态。";
        const bool motor=type_id=="electric_motor_v1";
        id_prefix=motor?"motor":"generator";
        devices::ElectricalMachineParameters p;
        p.kind=motor?devices::ElectricalMachineKind::motor:devices::ElectricalMachineKind::generator;
        if(!motor) p.emf_constant_v_s_rad=.2;
        source_defaults={{motor?"motor":"generator",electrical_machine_source(p)}};
    } else if (type_id == "double_inertia_torsional_shaft_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "可先创建独立轴系，再连接原动机和负载。";
        id_prefix = "shaft";
        source_defaults = {{"shaft", {
            {"driver_inertia_kg_m2", 20.0},
            {"load_inertia_kg_m2", 30.0},
            {"torsional_stiffness_nm_rad", 20000.0},
            {"torsional_damping_nm_s_rad", 100.0},
            {"minimum_speed_rpm", 0.0},
            {"maximum_speed_rpm", 6000.0},
            {"maximum_relative_angle_rad", 0.5},
            {"maximum_torque_nm", 5000.0},
            {"nominal_speed_rpm", 3000.0},
        }}};
    } else if (type_id == "two_phase_control_volume_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "可先创建独立汽水控制容积，再通过具名端口连接。";
        id_prefix = "two_phase_volume";
        source_defaults = {{"control_volume", {
            {"volume_m3", 0.5},
            {"elevation_m", 0.0},
            {"fluid_ports", Json::array({"fluid"})},
        }}};
    } else if (type_id == "surge_tank_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "可先创建带两个液体端口的波动水箱，再复核设计参数。";
        id_prefix = "surge_tank";
        source_defaults = {{"surge_tank", {
            {"total_volume_m3", 40.0},
            {"cross_section_area_m2", 10.0},
            {"bottom_elevation_m", 0.0},
            {"minimum_liquid_level_m", 1.6},
            {"maximum_liquid_level_m", 2.4},
            {"nominal_liquid_level_m", 2.0},
            {"reference_cover_gas_pressure_pa", 500000.0},
            {"cover_gas_polytropic_exponent", 1.2},
            {"minimum_cover_gas_pressure_pa", 200000.0},
            {"maximum_cover_gas_pressure_pa", 1000000.0},
            {"minimum_liquid_temperature_k", 308.15},
            {"maximum_liquid_temperature_k", 393.15},
            {"nominal_liquid_temperature_k", 333.15},
            {"maximum_liquid_mass_flow_kg_s", 60.0},
            {"fluid_ports", Json::array({
                Json{{"id", "outlet"}, {"elevation_m", 0.2}},
                Json{{"id", "inlet"}, {"elevation_m", 0.2}},
            })},
        }}};
    } else if (type_id == "deaerator_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "创建后连接加热蒸汽、凝结水、疏水、给水和排气端口。";
        id_prefix = "deaerator";
        source_defaults = {{"deaerator", {
            {"total_volume_m3", 30.0},
            {"cross_section_area_m2", 8.0},
            {"minimum_liquid_level_m", 1.0},
            {"maximum_liquid_level_m", 2.5},
            {"nominal_liquid_level_m", 1.75},
            {"minimum_pressure_pa", 100000.0},
            {"maximum_pressure_pa", 1500000.0},
            {"nominal_pressure_pa", 500000.0},
            {"liquid_subcooling_k", 0.0},
            {"phase_equilibration_time_s", 2.0},
            {"direct_contact_conductance_w_k", 500000.0},
            {"maximum_total_mass_flow_kg_s", 100.0},
        }}};
    } else if (type_id == "flash_tank_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "创建后连接高压疏水入口、闪蒸汽出口和低压疏水出口。";
        id_prefix = "flash_tank";
        source_defaults = {{"flash_tank", {
            {"total_volume_m3", 10.0},
            {"cross_section_area_m2", 3.0},
            {"minimum_liquid_level_m", 0.5},
            {"maximum_liquid_level_m", 2.5},
            {"nominal_liquid_level_m", 1.5},
            {"minimum_pressure_pa", 100000.0},
            {"maximum_pressure_pa", 1500000.0},
            {"nominal_pressure_pa", 500000.0},
            {"liquid_subcooling_k", 0.0},
            {"phase_equilibration_time_s", 1.0},
            {"direct_contact_conductance_w_k", 0.0},
            {"maximum_total_mass_flow_kg_s", 100.0},
        }}};
    } else if (type_id == "reactor_point_kinetics_v1" || type_id == "heat_pipe_v1") {
        status="ready";port_binding_mode="after_creation";
        note="演示默认参数不是具体反应堆设计数据；创建后连接热端口并配置运行控制。";
        id_prefix=type_id=="reactor_point_kinetics_v1" ? "reactor" : "heat_pipe";
        source_defaults=type_id=="reactor_point_kinetics_v1" ? Json{{"reactor",reactor_point_kinetics_source(demonstration_reactor())}}
            : Json{{"heat_pipe",heat_pipe_source(demonstration_heat_pipe())}};
    } else if (type_id == "thermal_capacitance_v1") {
        status = "ready";
        port_binding_mode = "after_creation";
        note = "可先创建独立有限热容体，再建立有限导热连接。";
        id_prefix = "thermal_body";
        source_defaults = {{"thermal_capacitance", {
            {"heat_capacity_j_k", 1000000.0},
            {"minimum_temperature_k", 300.0},
            {"maximum_temperature_k", 800.0},
            {"nominal_temperature_k", 550.0},
            {"thermal_ports", Json::array({"thermal"})},
        }}};
    } else if (topology_role == "edge") {
        status = "connection_tool_only";
        port_binding_mode = "connection_tool";
        note = "该连接由两个兼容接点之间的拖线事务创建。";
        id_prefix = "connection";
    } else if (topology_role == "attachment" ||
               topology_role == "boundary" ||
               topology_role == "flow_path_attachment") {
        status = "requires_target";
        port_binding_mode = "attachment_target_required";
        note = "直接拖放到兼容的管段或流动连接，由图面落点确定依附关系，再填写静态参数。";
        id_prefix = topology_role == "boundary" ? "boundary" : "attachment";
    } else if (type_id == "single_phase_compressible_control_volume_v1" ||
               type_id == "electric_heater_v1" || type_id == "single_phase_heat_receiver_v1") {
        status = "requires_configuration";
        port_binding_mode = "after_creation";
        note = type_id == "single_phase_heat_receiver_v1" ? "先选择工质回路和结构传热参数；通过结构换热端连接热源，不接受电功率输入。" : type_id == "electric_heater_v1"
            ? "先选择单相可压缩工质回路并填写额定功率；创建后从画布接点拖线。"
            : "先选择单相可压缩工质回路并填写参数；创建后从画布接点拖线。";
        id_prefix = type_id == "single_phase_heat_receiver_v1" ? "heat_receiver" : type_id == "electric_heater_v1"
            ? "electric_heater"
            : "compressible_volume";
    } else {
        id_prefix = "equipment";
    }

    const auto step = [](
        const std::string_view id,
        const std::string_view display_name_zh,
        const std::string_view kind,
        const std::string_view purpose_zh) {
        return Json{
            {"id", id},
            {"display_name_zh", display_name_zh},
            {"kind", kind},
            {"purpose_zh", purpose_zh},
        };
    };
    Json steps = Json::array();
    steps.push_back(step(
        "identity", "对象标识", "identity",
        "确认模型中的稳定对象标识和组件类型。"));
    steps.push_back(step(
        "static_parameters", "静态设计参数", "static_parameters",
        "按照组件字段分组填写几何、额定工况和有效范围。"));
    if (status == "requires_target") {
        steps.push_back(step(
            "attachment_target", "依附目标", "attachment_target",
            "复核由系统拓扑落点确定的管段、流动连接或其他物理对象。"));
    }
    Json initial_state = initial_state_contract(type_id, source_section);
    if (!initial_state.is_null()) {
        steps.push_back(step(
            "initial_state", "初始状态", "initial_state",
            "填写与设备状态自由度一致的计算初值。"));
    }
    steps.push_back(step(
        "review", "复核并创建", "review",
        "复核模型、初始状态和画布事务，再明确提交到待保存工程。"));

    Json result{
        {"status", status},
        {"id_prefix", id_prefix},
        {"port_binding_mode", port_binding_mode},
        {"source_defaults", std::move(source_defaults)},
        {"configuration_steps", std::move(steps)},
        {"note_zh", note},
    };
    if (!initial_state.is_null()) {
        result["initial_state"] = std::move(initial_state);
    }
    return result;
}

Json engineering_authoring_metadata(const std::string_view type_id) {
    if (type_id == "immersed_reboiler_v1") {
        return {{"engineering_type","immersed_reboiler"},{"engineering_display_name_zh","浸没式再沸器"},
            {"equation_model","two_phase_vessels_and_thermal_wall"},
            {"equation_model_display_name_zh","双侧汽水守恒与壁面储能"},
            {"supported_phase_models",Json::array({"auto","two_phase"})},
            {"internal_type_visibility","user_facing"}};
    }
    if (type_id == "two_phase_control_volume_v1") {
        return {
            {"engineering_type", "control_volume"},
            {"engineering_display_name_zh", "控制容积"},
            {"equation_model", "two_phase_five_equation"},
            {"equation_model_display_name_zh", "汽水两相五方程"},
            {"supported_phase_models", Json::array({"auto", "two_phase"})},
            {"internal_type_visibility", "advanced_only"},
        };
    }
    if (type_id == "single_phase_compressible_control_volume_v1") {
        return {
            {"engineering_type", "control_volume"},
            {"engineering_display_name_zh", "控制容积"},
            {"equation_model", "single_phase_compressible"},
            {"equation_model_display_name_zh", "单相可压缩"},
            {"supported_phase_models",
             Json::array({"auto", "single_phase_gas",
                          "single_phase_supercritical"})},
            {"internal_type_visibility", "advanced_only"},
        };
    }
    if (type_id == "two_phase_flow_connection_v1") {
        return {
            {"engineering_type", "flow_connection"},
            {"engineering_display_name_zh", "流动连接"},
            {"equation_model", "two_phase_five_equation"},
            {"equation_model_display_name_zh", "汽水两相五方程"},
            {"supported_phase_models", Json::array({"auto", "two_phase"})},
            {"internal_type_visibility", "advanced_only"},
        };
    }
    if (type_id == "single_phase_compressible_flow_connection_v1") {
        return {
            {"engineering_type", "flow_connection"},
            {"engineering_display_name_zh", "流动连接"},
            {"equation_model", "single_phase_compressible"},
            {"equation_model_display_name_zh", "单相可压缩"},
            {"supported_phase_models",
             Json::array({"auto", "single_phase_gas",
                          "single_phase_supercritical"})},
            {"internal_type_visibility", "advanced_only"},
        };
    }
    return nullptr;
}

std::vector<Json> reboiler_fields() {
    std::vector<Json> result{field("reboiler","再沸器参数","object",true)};
    for(const auto& [name,label]:{std::pair{"hot","热侧"},std::pair{"cold","冷侧"}}) {
        const std::string p=std::string("reboiler.")+name;
        const auto add=[&](const std::string& suffix,const std::string& title,const char* unit) {
            auto f=field(p+"."+suffix,title,"number",true,unit,{{"authoring_group",name}});
            if(suffix!="elevation_m") f["minimum"]=0.0;
            if(suffix=="volume_m3" || suffix=="height_m" || suffix.ends_with("diameter_m")) {
                f.erase("minimum"); f["exclusive_minimum"]=0.0;
            }
            result.push_back(std::move(f));
        };
        result.push_back(field(p,label,"object",true));
        result.push_back(field(p+".fluid_system","工质回路","reference",true,{},
            {{"reference_section","fluid_systems"},{"default_medium","water_steam"},{"authoring_group",name}}));
        add("volume_m3","容积","m3"); add("height_m","有效高度","m"); add("elevation_m","底部标高","m");
        for(const auto& [port,title]:{std::pair{"inlet","入口"},std::pair{"outlet","出口"}}) {
            result.push_back(field(p+"."+port,std::string(label)+title+"接管","object",true));
            add(std::string(port)+".center_height_m",std::string(title)+"接管中心距底高度","m");
            add(std::string(port)+".diameter_m",std::string(title)+"接管开口直径","m");
        }
        add("lower_heat_transfer_height_m","换热带下缘","m"); add("upper_heat_transfer_height_m","换热带上缘","m");
        add("vapor_conductance_w_k","汽相完整接触传热能力","W/K"); add("liquid_conductance_w_k","液相完整接触传热能力","W/K");
    }
    for(const auto& [name,label,unit]:{std::tuple{"wall_heat_capacity_j_k","壁面热容量","J/K"},
        std::tuple{"minimum_wall_temperature_k","壁温下限","K"},std::tuple{"maximum_wall_temperature_k","壁温上限","K"},
        std::tuple{"nominal_wall_temperature_k","标称壁温","K"},std::tuple{"maximum_heat_flow_w","内部热流绝对上限","W"}})
    {
        auto f=field(std::string("reboiler.")+name,label,"number",true,unit,
            {{"authoring_group",std::string_view(name)=="wall_heat_capacity_j_k"?"wall":"operating_limits"}});
        f["exclusive_minimum"]=0.0;
        if(std::string_view(name)=="minimum_wall_temperature_k") f["default"]=250.0;
        if(std::string_view(name)=="maximum_wall_temperature_k") f["default"]=2000.0;
        if(std::string_view(name)=="nominal_wall_temperature_k") f["default"]=500.0;
        if(std::string_view(name)=="maximum_heat_flow_w") f["default"]=1e9;
        result.push_back(std::move(f));
    }
    return result;
}

Json component(
    const std::string_view type_id,
    std::initializer_list<std::string_view> parameter_groups = {},
    std::vector<Json> fields = {},
    std::initializer_list<std::string_view> cross_field_constraints = {},
    const std::string_view field_coverage =
        "identity_and_parameter_groups") {
    const ModelComponentDescription* description =
        find_model_component_description(type_id);
    if (description == nullptr) {
        throw std::logic_error(
            "common component description is missing for type " +
            std::string(type_id));
    }
    const std::string_view common_source_section =
        component_source_section_id(description->source_section);
    const std::string_view common_topology_role =
        component_topology_role_id(description->topology_role);
    const Json common_ports = common_component_ports(*description);
    Json groups = Json::array();
    for (const std::string_view group : parameter_groups) {
        groups.push_back(group);
    }
    Json source_fields = Json::array({
        field(
            "id",
            "对象标识",
            "string",
            true,
            {},
            {{"pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}}),
    });
    if (common_source_section == "devices" ||
        common_source_section == "connections") {
        source_fields.push_back(field(
            "type",
            "组件类型",
            "string",
            true,
            {},
            {{"const", type_id}}));
    }
    for (const Json& item : fields) {
        source_fields.push_back(item);
    }
    const bool fluid_system_reference =
        type_id == "two_phase_control_volume_v1" ||
        type_id == "single_phase_compressible_control_volume_v1" ||
        type_id == "electric_heater_v1" ||
        type_id == "single_phase_heat_receiver_v1" ||
        type_id == "surge_tank_v1" ||
        type_id == "steam_drum_v1" ||
        type_id == "flash_tank_v1" ||
        type_id == "deaerator_v1" ||
        type_id == "two_phase_flow_connection_v1" ||
        type_id == "single_phase_compressible_flow_connection_v1" ||
        type_id == "compressible_gas_compressor_v1" ||
        type_id == "compressible_gas_turbine_v1";
    if (fluid_system_reference) {
        Json constraints{{"reference_section", "fluid_systems"}};
        if (type_id == "single_phase_compressible_control_volume_v1" ||
            type_id == "electric_heater_v1" ||
            type_id == "single_phase_heat_receiver_v1" ||
            type_id == "single_phase_compressible_flow_connection_v1" ||
            type_id == "compressible_gas_compressor_v1" ||
            type_id == "compressible_gas_turbine_v1") {
            constraints["required_for_non_water_medium"] = true;
        } else {
            constraints["default_medium"] = "water_steam";
        }
        source_fields.push_back(field(
            "fluid_system", "工质回路", "reference", false, {},
            std::move(constraints)));
    }
    if (type_id == "single_phase_compressible_control_volume_v1" ||
        type_id == "electric_heater_v1" || type_id == "single_phase_heat_receiver_v1") {
        for (Json& source_field : source_fields) {
            const std::string path = source_field.at("path");
            if (path == "control_volume.medium" ||
                path == "control_volume.property_backend" ||
                path.starts_with("control_volume.property_configuration")) {
                source_field["required"] = false;
                source_field["legacy_inline_working_fluid_field"] = true;
            }
        }
    }
    Json cross_constraints = Json::array();
    for (const std::string_view constraint : cross_field_constraints) {
        cross_constraints.push_back(constraint);
    }
    Json result{
        {"type_id", description->type_id},
        {"owner_model_pack_id",
         require_component_model_pack(type_id).id},
        {"source_section", common_source_section},
        {"category", description->category},
        {"display_name_zh", description->display_name_zh},
        {"description_zh", description->description_zh},
        {"topology_role", common_topology_role},
        {"common_description_version", 1},
        {"availability", "available"},
        {"parameter_contract", "compiler_validated"},
        {"parameter_groups", std::move(groups)},
        {"field_coverage", field_coverage},
        {"fields", std::move(source_fields)},
        {"cross_field_constraints", std::move(cross_constraints)},
        {"ports", common_ports},
        {"runtime_control", runtime_control_contract(type_id)},
        {"creation", creation_contract(
             type_id, common_source_section, common_topology_role)},
    };
    Json authoring = engineering_authoring_metadata(type_id);
    if (!authoring.is_null()) {
        result["authoring"] = std::move(authoring);
    }
    return result;
}

Json reactor_heat_pipe_component(std::string_view type) {
    const bool reactor=type=="reactor_point_kinetics_v1";
    const std::string prefix=reactor ? "reactor" : "heat_pipe";
    const Json example=reactor ? reactor_point_kinetics_source(demonstration_reactor()) : heat_pipe_source(demonstration_heat_pipe());
    std::vector<Json> f{field(prefix,reactor ? "点堆与堆芯热参数" : "热管束等效参数","object",true)};
    const std::vector<std::tuple<std::string,std::string,std::string,std::string>> labels=reactor
        ? std::vector<std::tuple<std::string,std::string,std::string,std::string>>{
            {"delayed_neutron_fractions","六组缓发中子份额","1","kinetics"},
            {"delayed_neutron_decay_constants_per_s","六组先驱核衰变常数","1/s","kinetics"},
            {"prompt_generation_time_s","瞬发中子代时间","s","kinetics"},
            {"fuel_heat_capacity_j_k","燃料总热容量","J/K","thermal_storage"},
            {"structure_heat_capacity_j_k","堆芯结构总热容量","J/K","thermal_storage"},
            {"fuel_to_structure_conductance_w_k","燃料至结构传热能力","W/K","thermal_storage"},
            {"fuel_feedback_pcm_per_k","燃料温度反应性系数","pcm/K","temperature_feedback"},
            {"structure_feedback_pcm_per_k","结构温度反应性系数","pcm/K","temperature_feedback"},
            {"reference_fuel_temperature_k","反馈参考燃料温度","K","temperature_feedback"},
            {"reference_structure_temperature_k","反馈参考结构温度","K","temperature_feedback"},
            {"decay_heat_fraction","单组等效衰变热份额","1","decay_heat"},
            {"decay_heat_time_constant_s","单组等效衰变热时间常数","s","decay_heat"},
            {"nominal_power_w","额定热功率","W","operating_limits"},
            {"maximum_power_w","最大模型热功率","W","operating_limits"},
            {"minimum_temperature_k","最低模型温度","K","operating_limits"},
            {"maximum_temperature_k","最高模型温度","K","operating_limits"},
            {"minimum_external_reactivity_pcm","最小外加反应性","pcm","operating_limits"},
            {"maximum_external_reactivity_pcm","最大外加反应性","pcm","operating_limits"}}
        : std::vector<std::tuple<std::string,std::string,std::string,std::string>>{
            {"pipe_count","热管数量","1","bundle"},
            {"evaporator_heat_capacity_per_pipe_j_k","单根蒸发段热容量","J/K","thermal_storage"},
            {"condenser_heat_capacity_per_pipe_j_k","单根冷凝段热容量","J/K","thermal_storage"},
            {"axial_conductance_per_pipe_w_k","单根轴向等效传热能力","W/K","transport"},
            {"transport_capacity_per_pipe_w","单根输热上限","W","transport"},
            {"minimum_temperature_k","最低模型温度","K","operating_limits"},
            {"maximum_temperature_k","最高模型温度","K","operating_limits"},
            {"nominal_temperature_k","额定温度","K","operating_limits"}};
    for(const auto& [key,title,unit,group]:labels) {
        const bool array=example.at(key).is_array();
        Json c{{"default",example.at(key)},{"authoring_group",group}};
        if(array) { c["array_item_type"]="number";c["minimum_items"]=6;c["maximum_items"]=6; }
        if(key=="pipe_count") { c["minimum"]=1;c["maximum"]=100000;c["integer_only"]=true; }
        f.push_back(field(prefix+"."+key,title,array ? "array" : "number",true,unit,std::move(c)));
    }
    return component(type,{"kinetics_or_transport","thermal_storage","operating_limits"},std::move(f),
        {"engineering demonstration defaults are not a specific reactor design","normal hot-operation model; no frozen-startup or safety-analysis qualification"},"complete");
}

void append_fluid_endpoint_fields(
    std::vector<Json>& fields,
    const std::string_view prefix,
    const std::string_view display_name_zh,
    const std::string_view required_phase_capability,
    const std::string_view medium = "water_steam") {
    const std::string path(prefix);
    fields.push_back(field(
        path, display_name_zh, "fluid_endpoint_reference", true, {},
        {{"medium", medium},
         {"required_phase_capability", required_phase_capability}}));
    fields.push_back(field(
        path + ".pipe_segment", std::string(display_name_zh) + "管段", "reference",
        false, {},
        {{"reference_section", "pipe_segments"},
         {"one_of_required", path + "_endpoint"}}));
    fields.push_back(field(
        path + ".device", std::string(display_name_zh) + "设备", "reference",
        false, {},
        {{"reference_section", "devices"},
         {"one_of_required", path + "_endpoint"}}));
    fields.push_back(field(
        path + ".port", std::string(display_name_zh) + "设备流体端口",
        "port_reference", false, {},
        {{"physical_domain", "fluid"}, {"required_with", path + ".device"}}));
}

void append_shaft_endpoint_fields(
    std::vector<Json>& fields,
    const std::string_view prefix,
    const std::string_view display_name_zh) {
    const std::string path(prefix);
    fields.push_back(field(path, display_name_zh, "endpoint_reference", true));
    fields.push_back(field(
        path + ".device", std::string(display_name_zh) + "设备", "reference",
        true, {}, {{"reference_section", "devices"}}));
    fields.push_back(field(
        path + ".port", std::string(display_name_zh) + "端口", "port_reference",
        true, {}, {{"physical_domain", "shaft"}}));
}

void append_wall_temperature_fields(std::vector<Json>& fields) {
    fields.push_back(field(
        "minimum_wall_temperature_k", "最低壁温", "number", true, "K"));
    fields.push_back(field(
        "maximum_wall_temperature_k", "最高壁温", "number", true, "K"));
    fields.push_back(field(
        "nominal_wall_temperature_k", "额定壁温", "number", true, "K"));
}

Json steam_turbine_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "inlet", "蒸汽入口", "liquid_vapor");
    append_fluid_endpoint_fields(
        fields, "outlet", "排汽出口", "liquid_vapor");
    append_shaft_endpoint_fields(fields, "shaft", "输出轴端");
    fields.push_back(field(
        "design_inlet_pressure_pa", "设计入口压力", "number", true, "Pa"));
    fields.push_back(field(
        "design_outlet_pressure_pa", "设计出口压力", "number", true, "Pa"));
    fields.push_back(field(
        "design_inlet_temperature_k", "设计入口温度", "number", true, "K",
        {{"exclusive_minimum", 273.15}}));
    fields.push_back(field(
        "design_mass_flow_kg_s", "设计蒸汽质量流量", "number", true, "kg/s",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "efficiency_model", "等熵效率输入方式", "enum", false, "",
        {{"choices", Json::array({"constant","flow_speed_table"})}, {"default","constant"}}));
    fields.push_back(field(
        "isentropic_efficiency", "固定基础等熵效率", "number", false, "1",
        {{"exclusive_minimum", 0.0}, {"maximum", 1.0}, {"required_when", {{"efficiency_model","constant"}}}}));
    fields.push_back(field("efficiency_map", "汽轮机效率表", "object", false, "",
        {{"required_when", {{"efficiency_model","flow_speed_table"}}}}));
    fields.push_back(field("efficiency_map.speed_ratios", "实际转速比坐标", "array", false, "1",
        {{"array_item_type","number"},{"minimum_items",2},{"maximum_items",100},{"required_when",{{"efficiency_model","flow_speed_table"}}}}));
    fields.push_back(field("efficiency_map.mass_flow_ratios", "实际质量流量比坐标", "array", false, "1",
        {{"array_item_type","number"},{"minimum_items",2},{"maximum_items",10000},{"required_when",{{"efficiency_model","flow_speed_table"}}}}));
    fields.push_back(field("efficiency_map.isentropic_efficiencies", "等熵效率表（转速优先）", "array", false, "1",
        {{"array_item_type","number"},{"required_when",{{"efficiency_model","flow_speed_table"}}}}));
    fields.push_back(field("wetness_correction", "湿度处理方式", "enum", false, "",
        {{"choices",Json::array({"inlet_quality","included_in_efficiency"})},{"default","inlet_quality"}}));
    fields.push_back(field(
        "mechanical_efficiency", "机械效率", "number", true, "1",
        {{"exclusive_minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "inlet_wet_steam_alarm_quality", "入口湿蒸汽报警干度", "number", true,
        "1", {{"minimum", 0.5}, {"maximum", 1.0}}));
    fields.push_back(field(
        "inlet_wet_steam_trip_quality", "入口湿蒸汽停机干度", "number", true,
        "1", {{"minimum", 0.5}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_exhaust_quality", "最低允许排汽干度", "number", true, "1",
        {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "wetness_efficiency_loss_coefficient", "湿度效率损失系数", "number",
        false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_when",{{"wetness_correction","inlet_quality"}}}}));
    fields.push_back(field(
        "maximum_mass_flow_kg_s", "最大蒸汽质量流量", "number", true, "kg/s",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_torque_nm", "最大输出转矩", "number", true, "N*m",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "nominal_speed_rpm", "额定转速", "number", false, "rpm",
        {{"exclusive_minimum", 0.0}, {"preferred_input", true},
         {"one_of_required", "nominal_speed"}}));
    fields.push_back(field(
        "nominal_speed_rad_s", "额定转速（兼容字段）", "number", false,
        "rad/s", {{"exclusive_minimum", 0.0},
                   {"compatibility_alias_for", "nominal_speed_rpm"},
                   {"one_of_required", "nominal_speed"}}));
    return component(
        "steam_turbine_stage_group_v1",
        {"design_point", "efficiency", "wet_steam_limits"},
        std::move(fields),
        {"inlet and outlet endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "design_inlet_pressure_pa > design_outlet_pressure_pa",
         "inlet_wet_steam_alarm_quality >= inlet_wet_steam_trip_quality",
         "maximum_mass_flow_kg_s >= design_mass_flow_kg_s",
         "efficiency_model selects constant isentropic_efficiency or a rectangular speed-major efficiency_map; inactive fields must be absent",
         "steam efficiency table coordinates are actual speed / nominal speed and total mass flow / design mass flow, not gas corrected coordinates; no extrapolation",
         "wetness_correction=included_in_efficiency disables additional inlet-quality loss and requires absence of wetness_efficiency_loss_coefficient; quality safety limits remain active",
         "exactly one of nominal_speed_rpm and nominal_speed_rad_s is required"},
        "complete");
}

Json moisture_separator_reheater_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "wet_steam_in", "湿蒸汽入口", "liquid_vapor");
    append_fluid_endpoint_fields(
        fields, "reheated_steam_out", "再热蒸汽出口", "liquid_vapor");
    append_fluid_endpoint_fields(
        fields, "separator_drain_out", "分离水出口", "liquid");
    append_fluid_endpoint_fields(
        fields, "heating_steam_in", "加热蒸汽入口", "vapor");
    append_fluid_endpoint_fields(
        fields, "heating_drain_out", "加热蒸汽疏水出口", "liquid");
    fields.push_back(field(
        "design_main_steam_mass_flow_kg_s", "主蒸汽设计流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_main_steam_pressure_drop_pa", "主蒸汽设计压降", "number",
        true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_wet_steam_temperature_k", "湿蒸汽设计温度", "number",
        true, "K", {{"exclusive_minimum", 273.15}}));
    fields.push_back(field(
        "separation_efficiency", "汽水分离效率", "number", true, "1",
        {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "design_heating_steam_mass_flow_kg_s", "加热蒸汽设计流量",
        "number", true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_heating_steam_pressure_drop_pa", "加热蒸汽设计压降",
        "number", true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_heating_steam_temperature_k", "加热蒸汽设计温度",
        "number", true, "K", {{"exclusive_minimum", 273.15}}));
    fields.push_back(field(
        "reheat_effectiveness", "再热器换热有效度", "number", true, "1",
        {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_wet_steam_inlet_quality", "最低入口蒸汽干度", "number",
        true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_reheated_steam_quality", "最低再热蒸汽干度", "number",
        true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "maximum_main_steam_mass_flow_kg_s", "主蒸汽最大流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_heating_steam_mass_flow_kg_s", "加热蒸汽最大流量",
        "number", true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_reheated_steam_temperature_k", "最高再热蒸汽温度",
        "number", true, "K", {{"exclusive_minimum", 273.15}}));
    return component(
        "moisture_separator_reheater_v1",
        {"main_steam", "moisture_separation", "heating_steam",
         "operating_limits"},
        std::move(fields),
        {"all five endpoints must be distinct",
         "all endpoints must use one water/steam fluid system",
         "maximum flow limits must not be below their design flows"},
        "complete");
}

Json closed_feedwater_heater_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "extraction_steam_in", "抽汽入口", "vapor");
    append_fluid_endpoint_fields(
        fields, "drain_out", "疏水出口", "liquid");
    append_fluid_endpoint_fields(
        fields, "feedwater_in", "给水入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "feedwater_out", "给水出口", "liquid");
    fields.push_back(field(
        "model_variant", "计算方式", "enum", false, {},
        {{"choices", Json::array({"quasi_steady", "dynamic_shell"})},
         {"choice_labels", Json{{"quasi_steady", "准稳态"},
                                {"dynamic_shell", "动态壳侧"}}},
         {"default", "quasi_steady"}}));
    fields.push_back(field(
        "design_extraction_steam_mass_flow_kg_s", "设计抽汽流量",
        "number", true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_feedwater_mass_flow_kg_s", "设计给水流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_steam_side_pressure_drop_pa", "抽汽侧设计压降",
        "number", true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_feedwater_pressure_drop_pa", "给水侧设计压降",
        "number", true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_extraction_steam_temperature_k", "抽汽设计温度",
        "number", true, "K", {{"exclusive_minimum", 273.15}}));
    fields.push_back(field(
        "condensation_effectiveness", "凝结换热有效度", "number",
        true, "1", {{"exclusive_minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "drain_subcooling_k", "疏水过冷度", "number", true, "K",
        {{"minimum", 0.0}}));
    fields.push_back(field(
        "minimum_extraction_steam_quality", "最低抽汽干度", "number",
        true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "maximum_drain_vapor_mass_fraction", "最高疏水含汽率", "number",
        true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_feedwater_liquid_mass_fraction", "最低给水液相质量份额",
        "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_terminal_temperature_difference_k", "最小端差",
        "number", true, "K", {{"minimum", 0.0}}));
    fields.push_back(field(
        "maximum_feedwater_outlet_temperature_k", "最高给水出口温度",
        "number", true, "K", {{"exclusive_minimum", 273.15}}));
    fields.push_back(field(
        "maximum_extraction_steam_mass_flow_kg_s", "最大抽汽流量",
        "number", true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_feedwater_mass_flow_kg_s", "最大给水流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    const Json dynamic_shell_when{{"model_variant", "dynamic_shell"}};
    const auto dynamic_field = [&](
        const std::string_view path,
        const std::string_view name,
        const std::string_view unit,
        Json constraints) {
        constraints["required_when"] = dynamic_shell_when;
        fields.push_back(field(path, name, "number", false, unit,
                               std::move(constraints)));
    };
    dynamic_field(
        "shell_total_volume_m3", "壳侧总容积", "m3",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "shell_cross_section_area_m2", "壳侧液位等效截面积", "m2",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "minimum_drain_level_m", "疏水最低液位", "m",
        {{"minimum", 0.0}});
    dynamic_field(
        "nominal_drain_level_m", "疏水额定液位", "m",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "maximum_drain_level_m", "疏水最高液位", "m",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "minimum_shell_pressure_pa", "壳侧最低压力", "Pa",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "nominal_shell_pressure_pa", "壳侧额定压力", "Pa",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "maximum_shell_pressure_pa", "壳侧最高压力", "Pa",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "design_drain_mass_flow_kg_s", "设计疏水流量", "kg/s",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "design_drain_pressure_drop_pa", "疏水阀设计压降", "Pa",
        {{"exclusive_minimum", 0.0}});
    dynamic_field(
        "maximum_drain_mass_flow_kg_s", "最大疏水流量", "kg/s",
        {{"exclusive_minimum", 0.0}});
    fields.push_back(field(
        "default_drain_valve_opening", "疏水阀默认开度", "number", false,
        "1", {{"minimum", 0.0}, {"maximum", 1.0},
               {"required_when", dynamic_shell_when}, {"default", 1.0}}));
    return component(
        "closed_feedwater_heater_v1",
        {"calculation", "design_point", "heat_transfer", "shell_capacity",
         "drain_control", "operating_limits"},
        std::move(fields),
        {"all four endpoints must be distinct",
         "all endpoints must use one water/steam fluid system",
         "maximum flow limits must not be below their design flows"},
        "complete");
}

Json centrifugal_pump_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(fields, "inlet", "泵入口", "liquid");
    append_fluid_endpoint_fields(fields, "outlet", "泵出口", "liquid");
    append_shaft_endpoint_fields(fields, "shaft", "驱动轴端");
    fields.push_back(field("characteristic", "泵设计特性", "object", true));
    fields.push_back(field("characteristic.mode", "泵特性输入方式", "string", false, "",
        {{"choices", {"design_point", "single_speed_curve", "multi_speed_curves"}}, {"default", "design_point"}}));
    fields.push_back(field(
        "characteristic.design_volume_flow_m3_s", "设计体积流量", "number",
        false, "m3/s", {{"exclusive_minimum", 0.0}, {"required_when", {{"characteristic.mode", "design_point"}}}}));
    fields.push_back(field(
        "characteristic.design_head_m", "设计扬程", "number", false, "m",
        {{"exclusive_minimum", 0.0}, {"required_when", {{"characteristic.mode", "design_point"}}}}));
    fields.push_back(field(
        "characteristic.design_speed_rpm", "设计转速", "number", false, "rpm",
        {{"exclusive_minimum", 0.0}, {"preferred_input", true},
         {"one_of_required", "design_speed"},
         {"required_when", {{"characteristic.mode", "design_point"}}}}));
    fields.push_back(field(
        "characteristic.design_speed_rad_s", "设计转速（兼容字段）", "number",
        false, "rad/s", {{"exclusive_minimum", 0.0},
                          {"compatibility_alias_for", "characteristic.design_speed_rpm"},
                          {"one_of_required", "design_speed"},
                          {"required_when", {{"characteristic.mode", "design_point"}}}}));
    fields.push_back(field(
        "characteristic.shutoff_head_ratio", "关死点扬程系数", "number", false,
        "1", {{"exclusive_minimum", 1.0}, {"required_when", {{"characteristic.mode", "design_point"}}}}));
    fields.push_back(field("characteristic.affinity_scaling", "按相似定律换算转速", "boolean", false, "",
        {{"default", true}, {"required_when", {{"characteristic.mode", "single_speed_curve"}}}}));
    fields.push_back(field("characteristic.curves", "转速—流量—扬程数据", "array", false, "",
        {{"array_item_type", "object"}, {"minimum_items", 1}, {"maximum_items", 100},
         {"required_when", {{"characteristic.mode", {"single_speed_curve", "multi_speed_curves"}}}}}));
    fields.push_back(field("characteristic.curves[].speed_rpm", "曲线转速", "number", true, "rpm", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field("characteristic.curves[].volume_flow_m3_s", "体积流量数据", "array", true, "m3/s",
        {{"array_item_type", "number"}, {"minimum_items", 2}, {"maximum_items", 10000}}));
    fields.push_back(field("characteristic.curves[].head_m", "扬程数据", "array", true, "m",
        {{"array_item_type", "number"}, {"minimum_items", 2}, {"maximum_items", 10000}}));
    fields.push_back(field("characteristic.curves[].hydraulic_efficiency", "效率数据", "array", false, "1",
        {{"array_item_type", "number"}, {"minimum_items", 2}, {"maximum_items", 10000}}));
    fields.push_back(field(
        "hydraulic_efficiency", "水力效率", "number", true, "1",
        {{"exclusive_minimum", 0.0}, {"maximum", 1.0}, {"default", 0.8}}));
    fields.push_back(field(
        "minimum_liquid_mass_fraction", "最低液相质量份额", "number", true,
        "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    fields.push_back(field(
        "maximum_mass_flow_kg_s", "最大质量流量绝对值", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_torque_nm", "最大轴转矩绝对值", "number", true, "N*m",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "nominal_speed_rpm", "额定转速", "number", false, "rpm",
        {{"exclusive_minimum", 0.0}, {"preferred_input", true},
         {"one_of_required", "nominal_speed"}}));
    fields.push_back(field(
        "nominal_speed_rad_s", "额定转速（兼容字段）", "number", false,
        "rad/s", {{"exclusive_minimum", 0.0},
                   {"compatibility_alias_for", "nominal_speed_rpm"},
                   {"one_of_required", "nominal_speed"}}));
    fields.push_back(field(
        "design_required_npsh_m", "设计必需汽蚀余量", "number", false, "m",
        {{"minimum", 0.0}, {"default", 0.0}}));
    fields.push_back(field("npsh_reference_volume_flow_m3_s", "汽蚀余量参考体积流量", "number", false, "m3/s",
        {{"exclusive_minimum", 0.0}, {"required_with", "npsh_reference_speed_rpm"}, {"authoring_group", "operating_limits"},
         {"authoring_note_zh", "离散曲线启用汽蚀修正时，须明确必需汽蚀余量对应的参考流量与转速；不从Q–H数据点推断。"}}));
    fields.push_back(field("npsh_reference_speed_rpm", "汽蚀余量参考转速", "number", false, "rpm",
        {{"exclusive_minimum", 0.0}, {"required_with", "npsh_reference_volume_flow_m3_s"}, {"authoring_group", "operating_limits"}}));
    fields.push_back(field(
        "minimum_cavitation_head_factor", "最低汽蚀扬程系数", "number", false,
        "1", {{"exclusive_minimum", 0.0}, {"exclusive_maximum", 0.97},
               {"default", 0.1}}));
    return component(
        "centrifugal_pump_v1",
        {"characteristic", "efficiency", "operating_limits"},
        std::move(fields),
        {"inlet and outlet endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "exactly one of design_speed_rpm and design_speed_rad_s is required",
         "exactly one of nominal_speed_rpm and nominal_speed_rad_s is required"},
        "complete");
}

Json compressible_gas_compressor_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "inlet", "压气机入口", "gas", "helium_xenon_mixture");
    append_fluid_endpoint_fields(
        fields, "outlet", "压气机出口", "gas", "helium_xenon_mixture");
    append_shaft_endpoint_fields(fields, "shaft", "驱动轴端");
    fields.push_back(field("performance_map", "性能图", "object", true));
    fields.push_back(field(
        "performance_map.corrected_speed_ratios", "折合转速比坐标", "array",
        true, "1", {{"array_item_type", "number"}, {"minimum_items", 2}}));
    fields.push_back(field(
        "performance_map.corrected_mass_flow_ratios", "折合质量流量比坐标",
        "array", true, "1",
        {{"array_item_type", "number"}, {"minimum_items", 2}}));
    fields.push_back(field(
        "performance_map.pressure_ratios", "压比表（转速优先行序）", "array",
        true, "1", {{"array_item_type", "number"}}));
    fields.push_back(field(
        "performance_map.isentropic_efficiencies",
        "等熵效率表（转速优先行序）", "array", true, "1",
        {{"array_item_type", "number"}}));
    fields.push_back(field(
        "reference_state", "性能图参考工况", "object", true));
    fields.push_back(field(
        "reference_state.inlet_pressure_pa", "参考入口压力", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "reference_state.inlet_temperature_k", "参考入口温度", "number", true,
        "K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "reference_state.mass_flow_kg_s", "参考质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "reference_state.speed_rpm", "参考转速", "number", false, "rpm",
        {{"exclusive_minimum", 0.0}, {"preferred_input", true},
         {"one_of_required", "reference_speed"}}));
    fields.push_back(field(
        "reference_state.speed_rad_s", "参考转速（兼容字段）", "number", false,
        "rad/s", {{"exclusive_minimum", 0.0},
                   {"compatibility_alias_for", "reference_state.speed_rpm"},
                   {"one_of_required", "reference_speed"}}));
    fields.push_back(field(
        "mechanical_efficiency", "机械效率", "number", true, "1",
        {{"exclusive_minimum", 0.0}, {"maximum", 1.0}}));
    fields.push_back(field(
        "maximum_mass_flow_kg_s", "最大质量流量", "number", true, "kg/s",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_torque_nm", "最大轴转矩", "number", true, "N*m",
        {{"exclusive_minimum", 0.0}}));
    return component(
        "compressible_gas_compressor_v1",
        {"performance_map", "reference_state", "efficiency",
         "operating_limits"},
        std::move(fields),
        {"inlet and outlet endpoints must be distinct",
         "inlet, outlet and compressor must use one executable single-phase compressible fluid system",
         "corrected-speed and corrected-flow axes are strictly increasing",
         "pressure-ratio and efficiency tables use speed-major row order and each contain speed_count * flow_count entries",
         "all pressure ratios are greater than 1 and efficiencies are in (0,1]",
         "exactly one of reference_state.speed_rpm and reference_state.speed_rad_s is required",
         "startup, zero speed, reverse flow, surge, choke and extrapolation are outside the current model scope"},
        "complete");
}

Json compressible_gas_turbine_component() {
    Json result = compressible_gas_compressor_component();
    const ModelComponentDescription* description =
        find_model_component_description("compressible_gas_turbine_v1");
    if (description == nullptr) {
        throw std::logic_error(
            "common component description is missing for gas turbine");
    }
    result["type_id"] = description->type_id;
    result["source_section"] =
        component_source_section_id(description->source_section);
    result["category"] = description->category;
    result["display_name_zh"] = description->display_name_zh;
    result["description_zh"] = description->description_zh;
    result["topology_role"] =
        component_topology_role_id(description->topology_role);
    result["runtime_control"] =
        runtime_control_contract("compressible_gas_turbine_v1");
    result["creation"] = creation_contract(
        "compressible_gas_turbine_v1", "connections",
        "device_with_external_ports");
    result["ports"] = common_component_ports(*description);
    result["cross_field_constraints"] = Json::array({
        "inlet and outlet endpoints must be distinct",
        "inlet, outlet and turbine must use one executable single-phase compressible fluid system",
        "corrected-speed and corrected-flow axes are strictly increasing",
        "pressure-ratio and efficiency tables use speed-major row order and each contain speed_count * flow_count entries",
        "all pressure ratios are in (0,1) and efficiencies are in (0,1]",
        "exactly one of reference_state.speed_rpm and reference_state.speed_rad_s is required",
        "startup, zero speed, reverse flow and extrapolation are outside the current model scope",
    });
    const std::unordered_map<std::string, std::string> display_names{
        {"inlet", "透平入口"},
        {"inlet.pipe_segment", "透平入口管段"},
        {"inlet.device", "透平入口设备"},
        {"inlet.port", "透平入口设备流体端口"},
        {"outlet", "透平出口"},
        {"outlet.pipe_segment", "透平出口管段"},
        {"outlet.device", "透平出口设备"},
        {"outlet.port", "透平出口设备流体端口"},
        {"shaft", "透平输出轴端"},
        {"shaft.device", "透平轴系设备"},
        {"shaft.port", "透平轴系端口"},
        {"performance_map", "透平特性图"},
        {"performance_map.corrected_speed_ratios", "折合转速比坐标"},
        {"performance_map.corrected_mass_flow_ratios", "折合质量流量比坐标"},
        {"performance_map.pressure_ratios", "出口入口压力比表（转速优先）"},
        {"performance_map.isentropic_efficiencies", "等熵效率表（转速优先）"},
        {"reference_state", "特性图参考工况"},
        {"reference_state.inlet_pressure_pa", "参考入口压力"},
        {"reference_state.inlet_temperature_k", "参考入口温度"},
        {"reference_state.mass_flow_kg_s", "参考质量流量"},
        {"reference_state.speed_rpm", "参考转速"},
        {"reference_state.speed_rad_s", "参考转速（兼容字段）"},
        {"mechanical_efficiency", "机械效率"},
        {"maximum_mass_flow_kg_s", "最大质量流量"},
        {"maximum_torque_nm", "最大输出扭矩"},
    };
    for (Json& source_field : result["fields"]) {
        const std::string path = source_field.at("path");
        if (path == "type") {
            source_field["const"] = "compressible_gas_turbine_v1";
        }
        if (const auto found = display_names.find(path);
            found != display_names.end()) {
            source_field["display_name_zh"] = found->second;
        }
    }
    return result;
}

void append_heat_exchanger_side_correlation_fields(
    std::vector<Json>& fields,
    const std::string_view prefix,
    const std::string_view side_name,
    const bool include_pressure_drop = true) {
    const std::string path(prefix);
    const std::string label(side_name);
    const Json enabled_when{{
        path + ".heat_transfer_model",
        Json::array({"design_point_power_law", "reynolds_prandtl"})}};
    const Json power_law_when{{
        path + ".heat_transfer_model", "design_point_power_law"}};
    const Json reynolds_prandtl_when{{
        path + ".heat_transfer_model", "reynolds_prandtl"}};
    fields.push_back(field(
        path + ".heat_transfer_model", label + "变工况换热修正",
        "enum", false, {},
        {{"choices", Json::array({
            "design_point_power_law", "reynolds_prandtl"})},
         {"default", "design_point_power_law"}}));
    fields.push_back(field(
        path + ".reference_pressure_pa", label + "关联式参考压力",
        "number", false, "Pa",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when}}));
    fields.push_back(field(
        path + ".reference_temperature_k", label + "关联式参考温度",
        "number", false, "K",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when}}));
    fields.push_back(field(
        path + ".heat_transfer_mass_flow_exponent",
        label + "经验换热流量指数", "number", false, "1",
        {{"minimum", 0.0}, {"maximum", 2.0}, {"default", 0.8},
         {"required_when", power_law_when}}));
    fields.push_back(field(
        path + ".heat_transfer_temperature_exponent",
        label + "经验换热温度指数", "number", false, "1",
        {{"minimum", -2.0}, {"maximum", 2.0}, {"default", 0.0},
         {"required_when", power_law_when}}));
    fields.push_back(field(
        path + ".heat_transfer_pressure_exponent",
        label + "经验换热压力指数", "number", false, "1",
        {{"minimum", -2.0}, {"maximum", 2.0}, {"default", 0.0},
         {"required_when", power_law_when}}));
    if (include_pressure_drop) {
        fields.push_back(field(
            path + ".pressure_drop_mass_flow_exponent",
            label + "压降流量指数", "number", false, "1",
            {{"minimum", 1.0}, {"maximum", 3.0}, {"default", 2.0},
             {"required_when", enabled_when}}));
        fields.push_back(field(
            path + ".pressure_drop_temperature_exponent",
            label + "压降温度指数", "number", false, "1",
            {{"minimum", -3.0}, {"maximum", 3.0}, {"default", 0.0},
             {"required_when", enabled_when}}));
        fields.push_back(field(
            path + ".pressure_drop_pressure_exponent",
            label + "压降压力指数", "number", false, "1",
            {{"minimum", -3.0}, {"maximum", 3.0}, {"default", 0.0},
             {"required_when", enabled_when}}));
    }
    fields.push_back(field(
        path + ".flow_area_m2", label + "净流通截面积", "number", false,
        "m2", {{"exclusive_minimum", 0.0},
               {"required_when", reynolds_prandtl_when},
               {"authoring_note_zh",
                "全部并联流道净流通截面积之和，用于计算流速和雷诺数；不是传热面积"}}));
    fields.push_back(field(
        path + ".hydraulic_diameter_m", label + "水力直径", "number",
        false, "m", {{"exclusive_minimum", 0.0},
                     {"required_when", reynolds_prandtl_when}}));
    fields.push_back(field(
        path + ".minimum_heat_transfer_multiplier",
        label + "流膜换热倍率下限", "number", false, "1",
        {{"exclusive_minimum", 0.0}, {"default", 0.05},
         {"required_when", reynolds_prandtl_when}}));
    fields.push_back(field(
        path + ".maximum_heat_transfer_multiplier",
        label + "流膜换热倍率上限", "number", false, "1",
        {{"exclusive_minimum", 0.0}, {"default", 5.0},
         {"required_when", reynolds_prandtl_when}}));
}

void append_heat_transfer_geometry_fields(
    std::vector<Json>& fields,
    const std::string_view first_side_prefix,
    const std::string_view first_side_name,
    const std::string_view second_side_prefix,
    const std::string_view second_side_name) {
    constexpr std::string_view path = "heat_transfer_geometry";
    const Json enabled_when{{
        "heat_transfer_geometry.model", "explicit_surface_resistance"}};
    fields.push_back(field(
        "heat_transfer_geometry.model", "换热面积与热阻", "enum", false,
        {}, {{"choices", Json::array({"explicit_surface_resistance"})},
             {"default", "explicit_surface_resistance"}}));
    fields.push_back(field(
        std::string(path) + "." + std::string(first_side_prefix) +
            "_side_area_m2",
        std::string(first_side_name) + "换热面积", "number", false, "m2",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when},
         {"authoring_note_zh",
          "流体与换热壁接触的有效传热表面积；不是流通截面积"}}));
    fields.push_back(field(
        std::string(path) + "." + std::string(second_side_prefix) +
            "_side_area_m2",
        std::string(second_side_name) + "换热面积", "number", false, "m2",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when},
         {"authoring_note_zh",
          "流体与换热壁接触的有效传热表面积；不是流通截面积"}}));
    fields.push_back(field(
        std::string(path) + "." + std::string(first_side_prefix) +
            "_side_fouling_resistance_m2_k_w",
        std::string(first_side_name) + "污垢热阻", "number", false,
        "m2*K/W", {{"minimum", 0.0}, {"default", 0.0},
                    {"required_when", enabled_when}}));
    fields.push_back(field(
        std::string(path) + "." + std::string(second_side_prefix) +
            "_side_fouling_resistance_m2_k_w",
        std::string(second_side_name) + "污垢热阻", "number", false,
        "m2*K/W", {{"minimum", 0.0}, {"default", 0.0},
                    {"required_when", enabled_when}}));
    fields.push_back(field(
        "heat_transfer_geometry.wall_thermal_resistance_k_w",
        "换热壁总热阻", "number", false, "K/W",
        {{"minimum", 0.0}, {"default", 0.0},
         {"required_when", enabled_when}}));
}

void append_phase_change_heat_transfer_fields(
    std::vector<Json>& fields,
    const std::string_view prefix,
    const std::string_view label,
    const std::string_view model) {
    const std::string path(prefix);
    const std::string name(label);
    const Json enabled_when{{path + ".model", model}};
    fields.push_back(field(
        path + ".model", name + "变工况换热修正", "enum", false, {},
        {{"choices", Json::array({model})}, {"default", model}}));
    fields.push_back(field(
        path + ".reference_pressure_pa", name + "设计参考压力",
        "number", false, "Pa",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when}}));
    fields.push_back(field(
        path + ".reference_wall_temperature_k", name + "设计参考壁温",
        "number", false, "K",
        {{"exclusive_minimum", 0.0}, {"required_when", enabled_when}}));
    if (model == "rohsenow_nucleate_boiling") {
        fields.push_back(field(
            path + ".boiling_prandtl_exponent", name + "普朗特数指数",
            "number", false, "1",
            {{"minimum", 0.0}, {"maximum", 2.0}, {"default", 1.0},
             {"required_when", enabled_when}}));
    }
    fields.push_back(field(
        path + ".minimum_temperature_difference_k",
        name + "关联式最小驱动温差", "number", false, "K",
        {{"exclusive_minimum", 0.0}, {"default", 0.25},
         {"required_when", enabled_when}}));
    fields.push_back(field(
        path + ".minimum_heat_transfer_multiplier",
        name + "最小换热能力倍率", "number", false, "1",
        {{"exclusive_minimum", 0.0}, {"default", 0.05},
         {"required_when", enabled_when}}));
    fields.push_back(field(
        path + ".maximum_heat_transfer_multiplier",
        name + "最大换热能力倍率", "number", false, "1",
        {{"exclusive_minimum", 0.0}, {"default", 5.0},
         {"required_when", enabled_when}}));
}

Json two_stream_heat_exchanger_component(const bool drain_cooler = false) {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "hot_inlet", drain_cooler ? "疏水入口" : "热侧入口",
        "liquid");
    append_fluid_endpoint_fields(
        fields, "hot_outlet", drain_cooler ? "疏水出口" : "热侧出口",
        "liquid");
    append_fluid_endpoint_fields(
        fields, "cold_inlet", drain_cooler ? "凝结水入口" : "冷侧入口",
        "liquid");
    append_fluid_endpoint_fields(
        fields, "cold_outlet", drain_cooler ? "凝结水出口" : "冷侧出口",
        "liquid");
    fields.push_back(field(
        "segment_count", "每侧离散段数", "integer", true, "1",
        {{"minimum", 1}, {"maximum", 8}}));
    fields.push_back(field(
        "flow_arrangement", "流动布置", "enum", true, {},
        {{"choices", Json::array({"co_current", "counter_current"})}}));
    fields.push_back(field(
        "hot_side_conductance_w_k",
        drain_cooler ? "疏水侧设计点总换热能力" : "热侧设计点总换热能力",
        "number", true, "W/K",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_side_conductance_w_k",
        drain_cooler ? "凝结水侧设计点总换热能力" : "冷侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "wall_heat_capacity_j_k", "换热壁总热容量", "number", true, "J/K",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "hot_design_mass_flow_kg_s",
        drain_cooler ? "疏水侧设计质量流量" : "热侧设计质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_design_mass_flow_kg_s",
        drain_cooler ? "凝结水侧设计质量流量" : "冷侧设计质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "hot_design_pressure_drop_pa",
        drain_cooler ? "疏水侧设计压降" : "热侧设计压降", "number", true, "Pa",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_design_pressure_drop_pa",
        drain_cooler ? "凝结水侧设计压降" : "冷侧设计压降", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_hot_mass_flow_kg_s",
        drain_cooler ? "疏水侧最大质量流量" : "热侧最大质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_cold_mass_flow_kg_s",
        drain_cooler ? "凝结水侧最大质量流量" : "冷侧最大质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "minimum_liquid_mass_fraction", "两侧最低液相质量份额", "number", true,
        "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    append_heat_exchanger_side_correlation_fields(
        fields, "hot_side_correlation", drain_cooler ? "疏水侧" : "热侧");
    append_heat_exchanger_side_correlation_fields(
        fields, "cold_side_correlation", drain_cooler ? "凝结水侧" : "冷侧");
    append_heat_transfer_geometry_fields(
        fields, "hot", drain_cooler ? "疏水侧" : "热侧",
        "cold", drain_cooler ? "凝结水侧" : "冷侧");
    append_wall_temperature_fields(fields);
    return component(
        drain_cooler ? "drain_cooler_v1" :
            "two_stream_heat_exchanger_v1",
        {"segmentation", "flow_arrangement", "heat_transfer", "pressure_drop"},
        std::move(fields),
        {"all four fluid endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "maximum_hot_mass_flow_kg_s >= hot_design_mass_flow_kg_s",
         "maximum_cold_mass_flow_kg_s >= cold_design_mass_flow_kg_s",
         "minimum_wall_temperature_k < maximum_wall_temperature_k",
         "minimum_wall_temperature_k <= nominal_wall_temperature_k <= maximum_wall_temperature_k"},
        "complete");
}

Json multi_medium_heat_exchanger_component() {
    std::vector<Json> fields;
    fields.push_back(field(
        "hot_fluid_system", "热侧工质回路", "reference", true, {},
        {{"reference_section", "fluid_systems"}}));
    fields.push_back(field(
        "cold_fluid_system", "冷侧工质回路", "reference", true, {},
        {{"reference_section", "fluid_systems"}}));
    const auto append_endpoint = [&fields](
        const std::string_view prefix,
        const std::string_view display_name_zh,
        const std::string_view fluid_system_path) {
        const std::string path(prefix);
        fields.push_back(field(
            path, display_name_zh, "fluid_endpoint_reference", true, {},
            {{"fluid_system_path", fluid_system_path},
             {"required_phase_capability", "gas_or_liquid"}}));
        fields.push_back(field(
            path + ".device", std::string(display_name_zh) + "设备",
            "reference", true, {}, {{"reference_section", "devices"}}));
        fields.push_back(field(
            path + ".port", std::string(display_name_zh) + "流体端口",
            "port_reference", true, {}, {{"physical_domain", "fluid"}}));
    };
    append_endpoint("hot_inlet", "热侧入口", "hot_fluid_system");
    append_endpoint("hot_outlet", "热侧出口", "hot_fluid_system");
    append_endpoint("cold_inlet", "冷侧入口", "cold_fluid_system");
    append_endpoint("cold_outlet", "冷侧出口", "cold_fluid_system");
    fields.push_back(field(
        "segment_count", "每侧离散段数", "integer", true, "1",
        {{"minimum", 1}, {"maximum", 8}}));
    fields.push_back(field(
        "flow_arrangement", "流动布置", "enum", true, {},
        {{"choices", Json::array({"co_current", "counter_current"})}}));
    fields.push_back(field(
        "hot_side_conductance_w_k", "热侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_side_conductance_w_k", "冷侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "wall_heat_capacity_j_k", "换热壁总热容量", "number", true,
        "J/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "hot_design_mass_flow_kg_s", "热侧设计质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_design_mass_flow_kg_s", "冷侧设计质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "hot_design_pressure_drop_pa", "热侧设计压降", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cold_design_pressure_drop_pa", "冷侧设计压降", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_hot_mass_flow_kg_s", "热侧最大质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_cold_mass_flow_kg_s", "冷侧最大质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    append_heat_exchanger_side_correlation_fields(
        fields, "hot_side_correlation", "热侧");
    append_heat_exchanger_side_correlation_fields(
        fields, "cold_side_correlation", "冷侧");
    append_heat_transfer_geometry_fields(
        fields, "hot", "热侧", "cold", "冷侧");
    append_wall_temperature_fields(fields);
    return component(
        "multi_medium_heat_exchanger_v1",
        {"working_fluids", "segmentation", "flow_arrangement",
         "heat_transfer", "pressure_drop"},
        std::move(fields),
        {"hot inlet and outlet must use hot_fluid_system",
         "cold inlet and outlet must use cold_fluid_system",
         "all four fluid endpoints must be distinct",
         "each side must use compatible single-phase gas or liquid ports",
         "maximum_hot_mass_flow_kg_s >= hot_design_mass_flow_kg_s",
         "maximum_cold_mass_flow_kg_s >= cold_design_mass_flow_kg_s",
         "each optional side correlation must provide reference pressure and temperature",
         "reynolds_prandtl also requires positive flow_area_m2 and hydraulic_diameter_m",
         "minimum_wall_temperature_k < maximum_wall_temperature_k",
         "minimum_wall_temperature_k <= nominal_wall_temperature_k <= maximum_wall_temperature_k"},
        "complete");
}

Json surface_condenser_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "exhaust_steam_in", "排汽入口", "vapor");
    append_fluid_endpoint_fields(
        fields, "condensate_out", "凝结水出口", "liquid");
    append_fluid_endpoint_fields(
        fields, "cooling_water_in", "冷却水入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "cooling_water_out", "冷却水出口", "liquid");
    fields.push_back(field(
        "tube_pass_count", "管侧流程数", "integer", true, "1",
        {{"choices", Json::array({1, 2})}}));
    fields.push_back(field(
        "segments_per_pass", "每流程离散段数", "integer", true, "1",
        {{"minimum", 1}, {"maximum", 8}}));
    fields.push_back(field(
        "steam_side_conductance_w_k", "蒸汽侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "cooling_water_side_conductance_w_k", "冷却水侧设计点总换热能力", "number",
        true, "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "tube_wall_heat_capacity_j_k", "管壁总热容量", "number", true, "J/K",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "shell_volume_m3", "壳侧总容积", "number", true, "m3",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "hotwell_cross_section_area_m2", "热井横截面积", "number", true,
        "m2", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "minimum_hotwell_level_m", "热井最低液位", "number", true, "m",
        {{"minimum", 0.0}}));
    fields.push_back(field(
        "maximum_hotwell_level_m", "热井最高液位", "number", true, "m",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "nominal_hotwell_level_m", "热井额定液位", "number", true, "m"));
    fields.push_back(field(
        "design_steam_mass_flow_kg_s", "设计蒸汽流量", "number", true, "kg/s",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_condensate_mass_flow_kg_s", "设计凝结水流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_cooling_water_mass_flow_kg_s", "设计冷却水流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_steam_pressure_drop_pa", "设计蒸汽侧压降", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_condensate_pressure_drop_pa", "设计凝结水出口压降", "number",
        true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_cooling_water_pressure_drop_pa", "设计冷却水侧压降", "number",
        true, "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_steam_mass_flow_kg_s", "最大蒸汽流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_condensate_mass_flow_kg_s", "最大凝结水流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_cooling_water_mass_flow_kg_s", "最大冷却水流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "minimum_inlet_vapor_mass_fraction", "入口最低汽相质量份额", "number",
        true, "1", {{"minimum", 0.5}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_liquid_mass_fraction", "液体端口最低液相质量份额", "number",
        true, "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_shell_pressure_pa", "壳侧最低压力", "number", true, "Pa",
        {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    fields.push_back(field(
        "maximum_shell_pressure_pa", "壳侧最高压力", "number", true, "Pa",
        {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    append_phase_change_heat_transfer_fields(
        fields, "steam_side_correlation", "蒸汽侧膜状凝结",
        "nusselt_film_condensation");
    append_heat_exchanger_side_correlation_fields(
        fields,
        "cooling_water_side_correlation",
        "冷却水侧",
        false);
    append_heat_transfer_geometry_fields(
        fields, "steam", "蒸汽侧", "cooling_water", "冷却水侧");
    const Json gas_enabled_when{{"noncondensable_gas.model",
                                  "lumped_dry_air"}};
    fields.push_back(field(
        "noncondensable_gas.model", "不凝气体模型", "enum", false, {},
        {{"choices", Json::array({"lumped_dry_air"})},
         {"default", "lumped_dry_air"}}));
    fields.push_back(field(
        "noncondensable_gas.air_removal_mode", "抽气方式", "enum", false,
        {},
        {{"choices", Json::array(
             {"none", "fixed_mass_flow", "external_device"})},
         {"default", "none"},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.ingress_temperature_k", "漏入气体温度",
        "number", false, "K",
        {{"exclusive_minimum", 0.0}, {"default", 293.15},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.default_ingress_mass_flow_kg_s",
        "默认漏入质量流量", "number", false, "kg/s",
        {{"minimum", 0.0}, {"default", 0.0},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.maximum_ingress_mass_flow_kg_s",
        "最大漏入质量流量", "number", false, "kg/s",
        {{"exclusive_minimum", 0.0},
         {"required_when", gas_enabled_when}}));
    const Json fixed_air_removal_when{{
        "noncondensable_gas.air_removal_mode", "fixed_mass_flow"}};
    fields.push_back(field(
        "noncondensable_gas.fixed_extraction_mass_flow_kg_s",
        "规定抽气质量流量", "number", false, "kg/s",
        {{"minimum", 0.0}, {"default", 0.0},
         {"required_when", fixed_air_removal_when}}));
    fields.push_back(field(
        "noncondensable_gas.maximum_extraction_mass_flow_kg_s",
        "最大可规定抽气质量流量", "number", false, "kg/s",
        {{"exclusive_minimum", 0.0},
         {"required_when", fixed_air_removal_when}}));
    fields.push_back(field(
        "noncondensable_gas.maximum_partial_pressure_pa",
        "不凝气体最高分压力", "number", false, "Pa",
        {{"exclusive_minimum", 0.0},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.heat_transfer_degradation_coefficient",
        "凝结换热衰减系数", "number", false, "1",
        {{"minimum", 0.0}, {"default", 0.0},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.heat_transfer_degradation_exponent",
        "凝结换热衰减指数", "number", false, "1",
        {{"minimum", 1.0}, {"maximum", 4.0}, {"default", 1.0},
         {"required_when", gas_enabled_when}}));
    fields.push_back(field(
        "noncondensable_gas.minimum_heat_transfer_multiplier",
        "凝结换热最低倍率", "number", false, "1",
        {{"minimum", 0.01}, {"maximum", 1.0}, {"default", 0.1},
         {"required_when", gas_enabled_when}}));
    append_wall_temperature_fields(fields);
    return component(
        "shell_and_tube_surface_condenser_v1",
        {"geometry", "tube_passes", "heat_transfer", "level"},
        std::move(fields),
        {"all four fluid endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "minimum_hotwell_level_m <= nominal_hotwell_level_m <= maximum_hotwell_level_m",
         "minimum_hotwell_level_m < maximum_hotwell_level_m",
         "maximum_hotwell_level_m * hotwell_cross_section_area_m2 < shell_volume_m3",
         "each maximum mass flow must be no smaller than its corresponding design mass flow",
         "the optional cooling-water correlation changes heat transfer only and requires a positive reference state",
         "cooling-water reynolds_prandtl requires positive flow_area_m2 and hydraulic_diameter_m",
         "optional lumped_dry_air adds one shell gas-mass balance and uses Dalton partial pressures",
         "default noncondensable ingress must not exceed its maximum",
         "air removal mode is none, prescribed mass flow, or one separately connected steam-jet ejector or liquid-ring vacuum-pump component",
         "minimum_shell_pressure_pa < maximum_shell_pressure_pa",
         "minimum_wall_temperature_k < maximum_wall_temperature_k",
         "minimum_wall_temperature_k <= nominal_wall_temperature_k <= maximum_wall_temperature_k"},
        "complete");
}

Json condenser_air_removal_component(const bool liquid_ring) {
    const std::string_view type_id = liquid_ring
        ? "liquid_ring_vacuum_pump_v1"
        : "steam_jet_air_ejector_v1";
    std::vector<Json> fields{
        field("suction", "冷凝器抽气连接", "endpoint_reference", true),
        field(
            "suction.device", "冷凝器", "reference", true, {},
            {{"reference_section", "connections"}}),
        field(
            "suction.port", "不凝气体抽出口", "port_reference", true, {},
            {{"physical_domain", "fluid"},
             {"const", "noncondensable_gas_out"}}),
        field(
            "performance.default_command", "默认投运状态", "number", true,
            "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"default", 1.0}}),
        field(
            "performance.rated_extraction_mass_flow_kg_s", "额定抽气能力",
            "number", true, "kg/s", {{"exclusive_minimum", 0.0}}),
        field(
            "performance.maximum_extraction_mass_flow_kg_s", "最大抽气能力",
            "number", true, "kg/s", {{"exclusive_minimum", 0.0}}),
        field(
            "performance.reference_noncondensable_partial_pressure_pa",
            "额定能力参考分压力", "number", true, "Pa",
            {{"exclusive_minimum", 0.0}}),
        field(
            "performance.capacity_pressure_exponent", "抽气能力压力指数",
            "number", true, "1",
            {{"minimum", 0.25}, {"maximum", 4.0}, {"default", 1.0}}),
    };
    if (liquid_ring) {
        fields.push_back(field(
            "rated_electrical_power_w", "额定电功率", "number", true, "W",
            {{"exclusive_minimum", 0.0}}));
        fields.push_back(field(
            "minimum_running_power_fraction", "最低运行功率比例", "number",
            true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}));
        fields.push_back(field(
            "rated_seal_water_mass_flow_kg_s", "额定密封水质量流量",
            "number", true, "kg/s", {{"minimum", 0.0}}));
    } else {
        fields.push_back(field(
            "motive_steam_in", "工作蒸汽入口连接",
            "endpoint_reference", true));
        fields.push_back(field(
            "motive_steam_in.pipe_segment", "工作蒸汽管段", "reference", true,
            {}, {{"reference_section", "pipe_segments"}}));
        fields.push_back(field(
            "condensate_return", "凝水返回连接",
            "endpoint_reference", true));
        fields.push_back(field(
            "condensate_return.device", "凝水返回冷凝器", "reference",
            true, {}, {{"reference_section", "connections"}}));
        fields.push_back(field(
            "condensate_return.port", "抽气器凝水入口", "port_reference",
            true, {}, {{"physical_domain", "fluid"},
                       {"const", "air_ejector_condensate_in"}}));
        fields.push_back(field(
            "rated_motive_steam_mass_flow_kg_s", "额定工作蒸汽质量流量",
            "number", true, "kg/s", {{"exclusive_minimum", 0.0}}));
        fields.push_back(field(
            "reference_motive_steam_pressure_pa", "额定工作蒸汽压力",
            "number", false, "Pa",
            {{"exclusive_minimum", 0.0}, {"default", 600000.0}}));
        fields.push_back(field(
            "motive_steam_pressure_exponent", "工作蒸汽压力影响指数",
            "number", false, "1",
            {{"minimum", 0.25}, {"maximum", 4.0}, {"default", 1.0}}));
        fields.push_back(field(
            "minimum_motive_steam_capacity_multiplier",
            "工作蒸汽低压能力下限", "number", false, "1",
            {{"exclusive_minimum", 0.0}, {"default", 0.25}}));
        fields.push_back(field(
            "maximum_motive_steam_capacity_multiplier",
            "工作蒸汽高压能力上限", "number", false, "1",
            {{"exclusive_minimum", 0.0}, {"default", 2.0}}));
    }
    return component(
        type_id,
        {"suction", "performance", "resource_demand"},
        std::move(fields),
        {"suction must reference a condenser noncondensable_gas_out port",
         "a steam-jet ejector motive-steam inlet must reference a vapor-capable water/steam node",
         "a steam-jet ejector condensate return must reference the same condenser air_ejector_condensate_in port",
         "only one air-removal device may connect to a condenser",
         "maximum extraction capacity must not be below rated capacity",
         "the referenced condenser must enable its lumped noncondensable-gas model"},
        "complete");
}

Json once_through_steam_generator_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "primary_in", "一次侧入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "primary_out", "一次侧出口", "liquid");
    append_fluid_endpoint_fields(
        fields, "feedwater_in", "二次侧给水入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "steam_out", "二次侧蒸汽出口", "liquid_vapor");
    fields.push_back(field(
        "segment_count", "二次侧离散段数", "integer", true, "1",
        {{"minimum", 1}, {"maximum", 8}}));
    fields.push_back(field(
        "flow_arrangement", "一、二次侧流动布置", "enum", true, {},
        {{"choices", Json::array({"co_current", "counter_current"})}}));
    fields.push_back(field(
        "primary_side_conductance_w_k", "一次侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_side_conductance_w_k", "二次侧设计点总换热能力", "number", true,
        "W/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "tube_wall_heat_capacity_j_k", "传热管壁总热容量", "number", true,
        "J/K", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_heated_volume_m3", "二次侧受热流体容积", "number", true,
        "m3", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_flow_length_m", "二次侧流动长度", "number", true, "m",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_hydraulic_diameter_m", "二次侧水力直径", "number", true,
        "m", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_flow_area_m2", "二次侧流通面积", "number", true, "m2",
        {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "secondary_absolute_roughness_m", "二次侧绝对粗糙度", "number", true,
        "m", {{"minimum", 0.0}}));
    fields.push_back(field(
        "secondary_local_loss_coefficient", "二次侧局部阻力系数", "number",
        true, "1", {{"minimum", 0.0}}));
    fields.push_back(field(
        "secondary_flow_inertia_pa_s2_kg", "二次侧流动惯性系数", "number",
        true, "Pa*s2/kg", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_primary_mass_flow_kg_s", "一次侧设计质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_secondary_mass_flow_kg_s", "二次侧设计质量流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "design_primary_pressure_drop_pa", "一次侧设计压降", "number", true,
        "Pa", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_primary_mass_flow_kg_s", "一次侧最大质量流量", "number", true,
        "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_secondary_mass_flow_kg_s", "二次侧最大质量流量", "number",
        true, "kg/s", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "minimum_external_liquid_mass_fraction", "外部液体端口最低液相质量份额",
        "number", true, "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_secondary_pressure_pa", "二次侧最低压力", "number", true,
        "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    fields.push_back(field(
        "maximum_secondary_pressure_pa", "二次侧最高压力", "number", true,
        "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    fields.push_back(field(
        "minimum_secondary_enthalpy_j_kg", "二次侧最低比焓", "number", true,
        "J/kg", {{"exclusive_minimum", 0.0}}));
    fields.push_back(field(
        "maximum_secondary_enthalpy_j_kg", "二次侧最高比焓", "number", true,
        "J/kg", {{"exclusive_minimum", 0.0}}));
    append_phase_change_heat_transfer_fields(
        fields, "secondary_boiling_correlation", "二次侧核态沸腾",
        "rohsenow_nucleate_boiling");
    append_heat_transfer_geometry_fields(
        fields, "primary", "一次侧", "secondary", "二次侧");
    append_wall_temperature_fields(fields);
    return component(
        "once_through_steam_generator_v1",
        {"segmentation", "primary_side", "secondary_side", "heat_transfer"},
        std::move(fields),
        {"all four fluid endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "maximum_primary_mass_flow_kg_s >= design_primary_mass_flow_kg_s",
         "maximum_secondary_mass_flow_kg_s >= design_secondary_mass_flow_kg_s",
         "minimum_secondary_pressure_pa < maximum_secondary_pressure_pa",
         "minimum_secondary_enthalpy_j_kg < maximum_secondary_enthalpy_j_kg",
         "minimum_wall_temperature_k < maximum_wall_temperature_k",
         "minimum_wall_temperature_k <= nominal_wall_temperature_k <= maximum_wall_temperature_k"},
        "complete");
}

Json pwr_u_tube_steam_generator_component() {
    std::vector<Json> fields;
    append_fluid_endpoint_fields(
        fields, "primary_in", "一次侧入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "primary_out", "一次侧出口", "liquid");
    append_fluid_endpoint_fields(
        fields, "feedwater_in", "给水入口", "liquid");
    append_fluid_endpoint_fields(
        fields, "steam_out", "蒸汽出口", "liquid_vapor");
    append_fluid_endpoint_fields(
        fields, "blowdown_out", "排污出口", "liquid");
    const auto positive = [&fields](
                              const std::string_view path,
                              const std::string_view name,
                              const std::string_view unit) {
        fields.push_back(field(
            path, name, "number", true, unit, {{"exclusive_minimum", 0.0}}));
    };
    const auto nonnegative = [&fields](
                                 const std::string_view path,
                                 const std::string_view name,
                                 const std::string_view unit) {
        fields.push_back(field(
            path, name, "number", true, unit, {{"minimum", 0.0}}));
    };
    fields.push_back(field(
        "primary_segment_count", "一次侧离散段数", "integer", true, "1",
        {{"minimum", 1}, {"maximum", 8}}));
    fields.push_back(field(
        "secondary_riser_segment_count", "二次侧上升段离散段数", "integer",
        true, "1", {{"minimum", 1}, {"maximum", 8}}));
    positive(
        "primary_side_conductance_w_k", "一次侧设计点总换热能力", "W/K");
    positive(
        "secondary_side_conductance_w_k", "二次侧设计点总换热能力", "W/K");
    positive("tube_wall_heat_capacity_j_k", "传热管壁总热容量", "J/K");
    positive("steam_space_volume_m3", "蒸汽空间容积", "m3");
    positive("riser_volume_m3", "上升段总容积", "m3");
    positive("level_reference_area_m2", "水位换算参考面积", "m2");
    nonnegative("minimum_true_level_m", "最低真实水位", "m");
    positive("maximum_true_level_m", "最高真实水位", "m");
    fields.push_back(field(
        "nominal_true_level_m", "额定真实水位", "number", true, "m"));
    nonnegative(
        "indicated_level_swell_coefficient", "指示水位膨胀系数", "m");
    positive("circulation_height_m", "自然循环高度", "m");
    nonnegative(
        "circulation_absolute_roughness_m", "循环流道绝对粗糙度", "m");
    positive("downcomer_flow_length_m", "下降腔流动长度", "m");
    positive("downcomer_hydraulic_diameter_m", "下降腔水力直径", "m");
    positive("downcomer_flow_area_m2", "下降腔流通面积", "m2");
    positive("downcomer_volume_m3", "下降腔有效储水容积", "m3");
    nonnegative(
        "downcomer_local_loss_coefficient", "下降腔局部阻力系数", "1");
    positive("lower_plenum_flow_area_m2", "下腔室流通面积", "m2");
    nonnegative(
        "lower_plenum_local_loss_coefficient", "下腔室局部阻力系数", "1");
    positive("riser_flow_length_m", "上升段流动长度", "m");
    positive("riser_hydraulic_diameter_m", "上升段水力直径", "m");
    positive("riser_flow_area_m2", "上升段流通面积", "m2");
    nonnegative("riser_local_loss_coefficient", "上升段局部阻力系数", "1");
    positive("circulation_inertia_pa_s2_kg", "自然循环惯性系数", "Pa*s2/kg");
    positive("void_fraction_relaxation_s", "空泡份额松弛时间", "s");
    fields.push_back(field(
        "riser_slip_ratio", "上升段汽液滑移比", "number", true, "1",
        {{"minimum", 1.0}, {"maximum", 10.0}}));
    fields.push_back(field(
        "secondary_preheater_conductance_fraction", "二次侧预热段换热份额",
        "number", true, "1",
        {{"minimum", 0.0}, {"exclusive_maximum", 1.0}}));
    positive("preheater_residence_time_s", "预热段液体停留时间", "s");
    fields.push_back(field(
        "separator_liquid_removal_efficiency", "汽水分离器液滴去除效率",
        "number", true, "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    positive(
        "separator_liquid_residence_time_s", "分离器液相停留时间", "s");
    positive(
        "separator_carryover_response_time_s", "分离器携带水响应时间", "s");
    positive(
        "separator_pressure_equalization_time_s", "分离器压力均衡时间", "s");
    positive("design_primary_mass_flow_kg_s", "一次侧设计质量流量", "kg/s");
    positive("design_feedwater_mass_flow_kg_s", "设计给水质量流量", "kg/s");
    positive("design_steam_mass_flow_kg_s", "设计蒸汽质量流量", "kg/s");
    positive("design_blowdown_mass_flow_kg_s", "设计排污质量流量", "kg/s");
    positive(
        "design_circulation_mass_flow_kg_s", "设计自然循环质量流量", "kg/s");
    positive("design_primary_pressure_drop_pa", "一次侧设计压降", "Pa");
    positive("design_feedwater_pressure_drop_pa", "给水入口设计压降", "Pa");
    positive("design_steam_pressure_drop_pa", "蒸汽出口设计压降", "Pa");
    positive(
        "design_circulation_pressure_drop_pa", "自然循环设计压降", "Pa");
    positive("maximum_primary_mass_flow_kg_s", "一次侧最大质量流量", "kg/s");
    positive("maximum_feedwater_mass_flow_kg_s", "最大给水质量流量", "kg/s");
    positive("maximum_steam_mass_flow_kg_s", "最大蒸汽质量流量", "kg/s");
    positive("maximum_blowdown_mass_flow_kg_s", "最大排污质量流量", "kg/s");
    positive(
        "maximum_circulation_mass_flow_kg_s", "最大自然循环质量流量", "kg/s");
    fields.push_back(field(
        "minimum_external_liquid_mass_fraction", "外部液体端口最低液相质量份额",
        "number", true, "1", {{"minimum", 0.9}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_steam_vapor_mass_fraction", "蒸汽出口最低汽相质量份额",
        "number", true, "1", {{"minimum", 0.7}, {"maximum", 1.0}}));
    fields.push_back(field(
        "minimum_secondary_pressure_pa", "二次侧最低压力", "number", true,
        "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    fields.push_back(field(
        "maximum_secondary_pressure_pa", "二次侧最高压力", "number", true,
        "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}}));
    fields.push_back(field(
        "minimum_riser_void_fraction", "上升段最低空泡份额", "number", true,
        "1", {{"minimum", 0.0}, {"exclusive_maximum", 1.0}}));
    fields.push_back(field(
        "maximum_riser_void_fraction", "上升段最高空泡份额", "number", true,
        "1", {{"exclusive_minimum", 0.0}, {"exclusive_maximum", 1.0}}));
    append_phase_change_heat_transfer_fields(
        fields, "boiling_side_correlation", "沸腾区核态沸腾",
        "rohsenow_nucleate_boiling");
    append_heat_transfer_geometry_fields(
        fields, "primary", "一次侧", "secondary", "二次侧");
    append_wall_temperature_fields(fields);
    return component(
        "pwr_u_tube_natural_circulation_steam_generator_v1",
        {"primary_side", "secondary_side", "heat_transfer", "separator", "blowdown"},
        std::move(fields),
        {"all five fluid endpoints must be distinct",
         "all physical device ports may be connected at most once",
         "minimum_true_level_m <= nominal_true_level_m <= maximum_true_level_m",
         "minimum_true_level_m < maximum_true_level_m",
         "circulation_absolute_roughness_m / each hydraulic diameter <= 0.05",
         "maximum_circulation_mass_flow_kg_s / each circulation flow area <= 1e6 kg/(m2*s)",
         "each maximum mass flow must be no smaller than its corresponding design mass flow",
         "minimum_secondary_pressure_pa < maximum_secondary_pressure_pa",
         "minimum_riser_void_fraction < maximum_riser_void_fraction",
         "minimum_wall_temperature_k < maximum_wall_temperature_k",
         "minimum_wall_temperature_k <= nominal_wall_temperature_k <= maximum_wall_temperature_k"},
        "complete");
}

Json working_fluid(
    const solver::FluidMedium medium,
    const std::string_view display_name_zh,
    const std::string_view availability,
    std::initializer_list<solver::FluidPhaseCapability> phases,
    std::initializer_list<std::string_view> property_backends) {
    Json phase_ids = Json::array();
    for (const solver::FluidPhaseCapability phase : phases) {
        phase_ids.push_back(solver::fluid_phase_capability_id(phase));
    }
    Json backends = Json::array();
    for (const std::string_view backend : property_backends) {
        backends.push_back(backend);
    }
    return {
        {"id", solver::fluid_medium_id(medium)},
        {"display_name_zh", display_name_zh},
        {"availability", availability},
        {"phase_capabilities", std::move(phase_ids)},
        {"property_backends", std::move(backends)},
    };
}

Json property_backend(
    const thermo::PropertyBackendCapabilities& capabilities) {
    Json input_pairs = Json::array();
    for (const thermo::PropertyInputPair input_pair :
         capabilities.input_pairs) {
        input_pairs.push_back(thermo::property_input_pair_id(input_pair));
    }
    Json quantities = Json::array();
    for (const thermo::PropertyQuantity quantity : capabilities.quantities) {
        quantities.push_back({
            {"id", thermo::property_quantity_id(quantity)},
            {"unit", thermo::property_quantity_si_unit(quantity)},
        });
    }
    const auto& envelope = capabilities.validity_envelope;
    return {
        {"id", capabilities.backend_id},
        {"medium_id", capabilities.medium_id},
        {"availability", "available"},
        {"input_pairs", std::move(input_pairs)},
        {"quantities", std::move(quantities)},
        {"validity_envelope",
         Json{
             {"minimum_pressure_pa", envelope.minimum_pressure_pa},
             {"maximum_pressure_pa", envelope.maximum_pressure_pa},
             {"minimum_temperature_k", envelope.minimum_temperature_k},
             {"maximum_temperature_k", envelope.maximum_temperature_k},
             {"minimum_specific_enthalpy_j_kg",
              envelope.minimum_specific_enthalpy_j_kg},
             {"maximum_specific_enthalpy_j_kg",
              envelope.maximum_specific_enthalpy_j_kg},
             {"rectangular", envelope.rectangular},
         }},
    };
}

Json fluid_port_contract_json(
    const solver::FluidPortContract& contract,
    const std::string_view availability) {
    Json across_quantities = Json::array();
    for (const solver::FluidPortAcrossQuantity quantity :
         contract.across_quantities) {
        across_quantities.push_back({
            {"id", solver::fluid_port_across_quantity_id(quantity)},
            {"unit", solver::fluid_port_across_quantity_si_unit(quantity)},
        });
    }
    Json through_quantities = Json::array();
    for (const solver::FluidPortThroughQuantity quantity :
         contract.through_quantities) {
        through_quantities.push_back({
            {"id", solver::fluid_port_through_quantity_id(quantity)},
            {"unit", solver::fluid_port_through_quantity_si_unit(quantity)},
        });
    }
    return {
        {"id", solver::physical_port_kind_id(contract.kind)},
        {"physical_domain", "fluid"},
        {"availability", availability},
        {"state_basis", contract.state_basis},
        {"coordinate_order_is_stable", true},
        {"allowed_phase_capability",
         solver::fluid_phase_capability_id(
             contract.allowed_phase_capability)},
        {"across_quantities", std::move(across_quantities)},
        {"through_quantities", std::move(through_quantities)},
    };
}

}  // namespace

nlohmann::json make_model_component_catalog() {
    validate_model_pack_descriptions();
    Json model_packs = Json::array();
    for (const ModelPackDescription& description :
         model_pack_descriptions()) {
        model_packs.push_back(model_pack(description));
    }
    Json components = Json::array({
        component(
            "pipe_segment_v1", {"geometry", "phase_change"},
            {field(
                 "fluid_system", "工质回路", "reference", false, {},
                 {{"reference_section", "fluid_systems"},
                  {"default_medium", "water_steam"}}),
             field(
                 "volume_m3", "管内容积", "number", true, "m3",
                 {{"exclusive_minimum", 0.0}}),
             field("elevation_m", "管段中心标高", "number", true, "m"),
             field(
                 "phase_constraint", "管内相态处理", "enum", false, {},
                 {{"choices", Json::array(
                      {"automatic", "liquid_only", "vapor_only"})},
                  {"choice_labels", Json{{"automatic", "自动判断"},
                                          {"liquid_only", "固定液相"},
                                          {"vapor_only", "固定汽相"}}},
                  {"default", "automatic"},
                  {"authoring_group", "phase_change"}}),
             field("phase_change", "管内汽液相变设置", "object", false),
             field(
                 "phase_change.enabled", "管内汽液相变", "boolean", false,
                 {}, {{"required_when", Json{{"phase_change", "present"}}}}),
             field(
                 "phase_change.evaporation_relaxation_s", "蒸发松弛时间", "number",
                 false, "s",
                 {{"exclusive_minimum", 0.0},
                  {"required_when", Json{{"phase_change.enabled", true}}}}),
             field(
                 "phase_change.condensation_relaxation_s", "凝结松弛时间", "number",
                 false, "s",
                 {{"exclusive_minimum", 0.0},
                  {"required_when", Json{{"phase_change.enabled", true}}}})},
            {"phase_change relaxation fields are forbidden when phase_change.enabled is false"},
            "complete"),
        component(
            "network_flow_path_v1",
            {"geometry", "resistance"},
            {field(
                 "fluid_system", "工质回路", "reference", false, {},
                 {{"reference_section", "fluid_systems"},
                  {"default_medium", "water_steam"}}),
             field(
                 "from", "上游管段", "reference", true, {},
                 {{"reference_section", "pipe_segments"}}),
             field(
                 "to", "下游管段", "reference", true, {},
                 {{"reference_section", "pipe_segments"}}),
             field(
                 "length_m", "流道长度", "number", true, "m",
                 {{"exclusive_minimum", 0.0}}),
             field(
                 "hydraulic_diameter_m", "水力直径", "number", true, "m",
                 {{"minimum", 0.005}, {"maximum", 2.0}}),
             field(
                 "area_m2", "流通面积", "number", true, "m2",
                 {{"exclusive_minimum", 0.0}}),
             field(
                 "roughness_m", "绝对粗糙度", "number", true, "m",
                 {{"minimum", 0.0}}),
             field(
                 "local_loss_coefficient", "局部阻力系数", "number", true, "1",
                 {{"minimum", 0.0}}),
             field(
                 "local_loss_direction", "局部阻力方向", "enum", true, {},
                 {{"choices", Json::array({"bidirectional_symmetric"})}}),
             field(
                 "local_loss_source", "局部阻力依据", "string", true, {},
                 {{"minimum_length", 1}}),
             field(
                 "design_mass_flux_kg_m2_s", "设计质量流速", "number", false,
                 "kg/(m2*s)",
                 {{"exclusive_minimum", 0.0},
                  {"maximum", physics::maximum_allowed_mass_flux_kg_m2_s},
                  {"default", 5000.0}})},
            {"from and to must reference different pipe segments",
             "roughness_m / hydraulic_diameter_m <= 0.05",
             "abs(to.elevation_m - from.elevation_m) <= length_m"},
            "complete"),
        component(
            "network_heat_wall_v1",
            {"thermal_storage", "conductance"},
            {field(
                 "pipe_segment", "所属管段", "reference", true, {},
                 {{"reference_section", "pipe_segments"}}),
             field(
                 "heat_capacity_j_k", "管壁热容量", "number", true, "J/K",
                 {{"exclusive_minimum", 0.0}}),
             field(
                 "vapor_conductance_w_k", "汽相侧导热能力", "number", true, "W/K",
                 {{"minimum", 0.0}}),
             field(
                 "liquid_conductance_w_k", "液相侧导热能力", "number", true, "W/K",
                 {{"minimum", 0.0}})},
            {"vapor_conductance_w_k + liquid_conductance_w_k > 0",
             "heat_walls must be non-empty exactly when closures.wall_heat.enabled is true"},
            "complete"),
        component(
            "boundary_port_v1",
            {"boundary_kind", "topology_reference"},
            {field(
                 "kind", "边界类型", "enum", true, {},
                 {{"choices", Json::array(
                     {"prescribed_state", "prescribed_flow_state"})}}),
             field(
                 "pipe_segment", "所接管段", "reference", true, {},
                 {{"reference_section", "pipe_segments"}}),
             field(
                 "flow_path", "规定流量接管", "reference", false, {},
                 {{"reference_section", "flow_paths"},
                  {"required_when", Json{{"kind", "prescribed_flow_state"}}}})},
            {"flow_path is forbidden when kind is prescribed_state",
             "each pipe segment may be used by at most one boundary port",
             "each prescribed flow path may be used by at most one boundary port",
             "flow_path must be incident on the selected pipe segment"},
            "complete"),
        component(
            "actuated_regulating_valve_v1",
            {"actuator", "valve_characteristic"},
            {field(
                 "flow_path", "关联接管", "reference", true, {},
                 {{"reference_section", "flow_paths"}}),
             field("actuator", "执行机构参数", "object", true),
             field(
                 "actuator.time_constant_s", "执行机构时间常数", "number", true,
                 "s", {{"exclusive_minimum", 0.0}}),
             field(
                 "actuator.maximum_opening_rate_per_s", "最大开度变化率", "number",
                 true, "1/s", {{"exclusive_minimum", 0.0}}),
             field(
                 "actuator.minimum_opening", "最小开度", "number", true, "1",
                 {{"minimum", 0.0}, {"maximum", 1.0}}),
             field(
                 "actuator.maximum_opening", "最大开度", "number", true, "1",
                 {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("valve", "阀门流量特性", "object", true),
             field(
                 "valve.characteristic", "固有流量特性", "enum", true, {},
                 {{"choices", Json::array(
                     {"linear", "equal_percentage", "tabulated"})}}),
             field(
                 "valve.full_open_loss_coefficient", "全开局部阻力系数", "number",
                 true, "1", {{"exclusive_minimum", 0.0}}),
             field(
                 "valve.leakage_relative_flow_coefficient", "关闭泄漏相对流量系数",
                 "number", true, "1",
                 {{"minimum", 1.0e-8}, {"maximum", 1.0}}),
             field(
                 "valve.rangeability", "等百分比可调比", "number", false, "1",
                 {{"exclusive_minimum", 1.0}, {"maximum", 1.0e6},
                  {"required_when", Json{{"valve.characteristic", "equal_percentage"}}}}),
             field(
                 "valve.table", "表格流量特性点", "array", false, {},
                 {{"array_item_type", "object"}, {"minimum_items", 2},
                  {"required_when", Json{{"valve.characteristic", "tabulated"}}}}),
             field(
                 "valve.table[].opening", "表格开度", "number", true, "1",
                 {{"minimum", 0.0}, {"maximum", 1.0}}),
             field(
                 "valve.table[].relative_flow_coefficient", "表格相对流量系数",
                 "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0}})},
            {"actuator.minimum_opening < actuator.maximum_opening",
             "linear forbids valve.rangeability and valve.table",
             "equal_percentage requires valve.rangeability and forbids valve.table",
             "tabulated requires valve.table and forbids valve.rangeability",
             "tabulated points must increase in opening and not decrease in relative flow coefficient",
             "tabulated characteristic starts at opening 0, ends at opening 1, and ends with relative flow coefficient 1"},
            "complete"),
        component(
            "check_valve_v1",
            {"valve_characteristic"},
            {field(
                 "flow_path", "关联接管", "reference", true, {},
                 {{"reference_section", "flow_paths"}}),
             field("valve", "止回阀参数", "object", true),
             field(
                 "valve.open_loss_coefficient", "开启状态局部阻力系数", "number",
                 true, "1", {{"exclusive_minimum", 0.0}}),
             field(
                 "valve.closed_leakage_relative_flow_coefficient",
                 "关闭状态泄漏相对流量系数", "number", true, "1",
                 {{"exclusive_minimum", 0.0}, {"exclusive_maximum", 1.0}}),
             field(
                 "valve.opening_differential_pressure_pa", "开启压差", "number",
                 true, "Pa"),
             field(
                 "valve.closing_differential_pressure_pa", "关闭压差", "number",
                 true, "Pa"),
             field(
                 "valve.closure_reverse_velocity_m_s", "关阀反向流速阈值", "number",
                 false, "m/s", {{"minimum", 0.0}, {"default", 0.0}}),
             field(
                 "valve.water_hammer_wave_speed_m_s", "水锤波速", "number", false,
                 "m/s", {{"minimum", 0.0}, {"default", 0.0}}),
             field(
                 "valve.water_hammer_decay_time_s", "水锤衰减时间", "number", false,
                 "s", {{"minimum", 0.0}, {"default", 0.0}}),
             field(
                 "valve.maximum_water_hammer_pressure_pa", "最大水锤压力", "number",
                 false, "Pa", {{"minimum", 0.0}, {"default", 0.0}})},
            {"valve.opening_differential_pressure_pa > valve.closing_differential_pressure_pa",
             "when valve.water_hammer_wave_speed_m_s > 0, water_hammer_decay_time_s and maximum_water_hammer_pressure_pa must both be positive"},
            "complete"),
        component("electric_motor_v1",{"electrical","operating_limits"},
            {field("motor","电动机参数","object",true),
             field("motor.emf_constant_v_s_rad","电势与转矩常数","number",true,"V*s/rad",{{"exclusive_minimum",0.0}}),
             field("motor.internal_resistance_ohm","绕组等效电阻","number",true,"Ohm",{{"minimum",0.0}}),
             field("motor.nominal_speed_rpm","额定转速","number",true,"rpm",{{"exclusive_minimum",0.0}}),
             field("motor.maximum_speed_rpm","正反转速绝对上限","number",true,"rpm",{{"exclusive_minimum",0.0}}),
             field("motor.maximum_torque_nm","转矩绝对上限","number",true,"N*m",{{"exclusive_minimum",0.0}}),
             field("motor.default_torque_nm","未绑定控制时的转矩","number",true,"N*m")},
            {"Rotor inertia is supplied by the connected shaft", "Ideal current regulation; no voltage saturation or inverter dynamics"},"complete"),
        component("resistive_generator_v1",{"electrical","operating_limits"},
            {field("generator","发电机参数","object",true),
             field("generator.emf_constant_v_s_rad","电势与转矩常数","number",true,"V*s/rad",{{"exclusive_minimum",0.0}}),
             field("generator.internal_resistance_ohm","绕组等效电阻","number",true,"Ohm",{{"minimum",0.0}}),
             field("generator.nominal_speed_rpm","额定转速","number",true,"rpm",{{"exclusive_minimum",0.0}}),
             field("generator.maximum_speed_rpm","正反转速绝对上限","number",true,"rpm",{{"exclusive_minimum",0.0}}),
             field("generator.maximum_torque_nm","转矩绝对上限","number",true,"N*m",{{"exclusive_minimum",0.0}}),
             field("generator.load_resistance_ohm","默认负载电阻","number",true,"Ohm",{{"exclusive_minimum",0.0}}),
             field("generator.minimum_load_resistance_ohm","负载电阻下限","number",true,"Ohm",{{"exclusive_minimum",0.0}}),
             field("generator.maximum_load_resistance_ohm","负载电阻上限","number",true,"Ohm",{{"exclusive_minimum",0.0}})},
            {"Rotor inertia is supplied by the connected shaft", "Passive resistive load; no grid or excitation dynamics"},"complete"),
        component(
            "double_inertia_torsional_shaft_v1",
            {"inertia", "torsion", "speed_limits", "brake"},
            {field("shaft", "轴系参数", "object", true),
             field(
                 "shaft.driver_inertia_kg_m2", "驱动端转动惯量", "number", true,
                 "kg*m2", {{"exclusive_minimum", 0.0}}),
             field(
                 "shaft.load_inertia_kg_m2", "负载端转动惯量", "number", true,
                 "kg*m2", {{"exclusive_minimum", 0.0}}),
             field(
                 "shaft.torsional_stiffness_nm_rad", "扭转刚度", "number", true,
                 "N*m/rad", {{"exclusive_minimum", 0.0}}),
             field(
                 "shaft.torsional_damping_nm_s_rad", "扭转阻尼", "number", true,
                 "N*m*s/rad", {{"minimum", 0.0}}),
             field(
                 "shaft.minimum_speed_rpm", "最低转速", "number", false, "rpm",
                 {{"preferred_input", true}, {"one_of_required", "minimum_speed"}}),
             field(
                 "shaft.maximum_speed_rpm", "最高转速", "number", false, "rpm",
                 {{"preferred_input", true}, {"one_of_required", "maximum_speed"}}),
             field(
                 "shaft.nominal_speed_rpm", "额定转速", "number", false, "rpm",
                 {{"exclusive_minimum", 0.0}, {"preferred_input", true},
                  {"one_of_required", "nominal_speed"}}),
             field(
                 "shaft.minimum_speed_rad_s", "最低转速（兼容字段）", "number", false,
                 "rad/s", {{"compatibility_alias_for", "shaft.minimum_speed_rpm"},
                            {"one_of_required", "minimum_speed"}}),
             field(
                 "shaft.maximum_speed_rad_s", "最高转速（兼容字段）", "number", false,
                 "rad/s", {{"compatibility_alias_for", "shaft.maximum_speed_rpm"},
                            {"one_of_required", "maximum_speed"}}),
             field(
                 "shaft.maximum_relative_angle_rad", "最大相对扭转角", "number",
                 true, "rad", {{"exclusive_minimum", 0.0}}),
             field(
                 "shaft.maximum_torque_nm", "最大转矩", "number", true, "N*m",
                 {{"exclusive_minimum", 0.0}}),
             field(
                 "shaft.nominal_speed_rad_s", "额定转速（兼容字段）", "number", false,
                 "rad/s", {{"exclusive_minimum", 0.0},
                            {"compatibility_alias_for", "shaft.nominal_speed_rpm"},
                            {"one_of_required", "nominal_speed"}}),
             field(
                 "shaft.maximum_brake_torque_nm", "最大制动转矩", "number", false,
                 "N*m", {{"minimum", 0.0}, {"default", 0.0}}),
             field(
                 "shaft.brake_engagement_speed_rpm", "抱闸允许投入转速", "number",
                 false, "rpm", {{"minimum", 0.0}, {"preferred_input", true},
                                {"default", 0.0}}),
             field(
                 "shaft.brake_engagement_speed_rad_s", "抱闸允许投入转速（兼容字段）",
                 "number", false, "rad/s",
                 {{"minimum", 0.0},
                  {"compatibility_alias_for", "shaft.brake_engagement_speed_rpm"},
                  {"default", 0.0}}),
             field(
                 "shaft.driver_shaft_ports", "驱动端轴接口", "array", false,
                 {}, {{"array_item_type", "string"},
                      {"default", Json::array({"driver_shaft"})}}),
             field(
                 "shaft.load_shaft_ports", "负载端轴接口", "array", false,
                 {}, {{"array_item_type", "string"},
                      {"default", Json::array({"load_shaft"})}}),
             field("shaft.resistive_generator","负载端等效发电机与电阻","object",false),
             field("shaft.resistive_generator.emf_constant_v_s_rad","电势常数","number",false,"V*s/rad",{{"exclusive_minimum",0.0}}),
             field("shaft.resistive_generator.internal_resistance_ohm","发电机内阻","number",false,"Ohm",{{"minimum",0.0}}),
             field("shaft.resistive_generator.load_resistance_ohm","负载电阻","number",false,"Ohm",{{"exclusive_minimum",0.0}}),
             field("shaft.resistive_generator.minimum_load_resistance_ohm","负载电阻下限","number",false,"Ohm",{{"exclusive_minimum",0.0}}),
             field("shaft.resistive_generator.maximum_load_resistance_ohm","负载电阻上限","number",false,"Ohm",{{"exclusive_minimum",0.0}})},
            {"exactly one of rpm and rad/s is required for each minimum, maximum, and nominal speed",
             "shaft.minimum_speed < shaft.maximum_speed",
             "brake engagement speed may not exceed the larger absolute speed limit",
             "brake engagement speed must be zero when maximum brake torque is zero",
             "driver and load shaft port ids must be non-empty and unique"},
            "complete"),
        component("immersed_reboiler_v1",{"hot","cold","wall","operating_limits"},reboiler_fields(),
            {"Both sides require water/steam fluid systems", "Nozzle openings and heat bands must be inside their vessel", "Only two_phase_flow_connection_v1 evaluates these nozzles"},"complete"),
        component(
            "two_phase_control_volume_v1",
            {"geometry", "fluid_ports"},
            {field("control_volume", "控制容积参数", "object", true),
             field(
                 "control_volume.volume_m3", "控制容积", "number", true, "m3",
                 {{"exclusive_minimum", 0.0}}),
             field("control_volume.elevation_m", "容器基准标高", "number", true, "m",
                   {{"authoring_note_zh", "开放接管模式指容器底部标高；接管中心高度相对此处。"}}),
             field("control_volume.port_model", "接管状态计算", "enum", false, {},
                   {{"choices", Json::array({"bulk_state", "open_nozzle"})}, {"default", "bulk_state"},
                    {"authoring_group", "fluid_ports"}}),
             field(
                 "control_volume.fluid_ports", "流体端口标识", "array", false, {},
                 {{"array_item_type", "string"}, {"minimum_items", 1}, {"maximum_items", 32},
                  {"unique_items", true}, {"default", Json::array({"fluid"})},
                  {"required_when", {{"control_volume.port_model", "bulk_state"}}},
                  {"item_pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}}),
             field("control_volume.height_m", "容器有效高度", "number", false, "m",
                   {{"exclusive_minimum", 0.0}, {"authoring_group", "fluid_ports"},
                    {"required_when", {{"control_volume.port_model", "open_nozzle"}}},
                    {"authoring_note_zh", "等截面积容器，截面积＝容积÷高度；内部压力以汽液界面为基准。"}}),
             field("control_volume.nozzles", "开放接管", "array", false, {},
                   {{"array_item_type", "object"}, {"minimum_items", 1}, {"maximum_items", 32},
                    {"unique_by", "id"}, {"authoring_group", "fluid_ports"},
                    {"required_when", {{"control_volume.port_model", "open_nozzle"}}}}),
             field("control_volume.nozzles[].id", "接管标识", "string", true, {},
                   {{"pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}}),
             field("control_volume.nozzles[].center_height_m", "中心距底部高度", "number", true, "m",
                   {{"minimum", 0.0}}),
             field("control_volume.nozzles[].diameter_m", "开口直径", "number", true, "m",
                   {{"exclusive_minimum", 0.0}})},
            {"fluid port ids may not use the reserved ids wall_thermal, liquid_thermal, or vapor_thermal",
             "open_nozzle uses height_m and nozzles instead of fluid_ports; each complete circular opening must lie inside the vessel",
             "wall_thermal distributes total wall heat between vapor and liquid balances; phase-specific thermal ports are retained only for legacy and validation models"},
            "complete"),
        component(
            "single_phase_compressible_control_volume_v1",
            {"geometry", "fluid_ports", "working_fluid", "property_backend"},
            {field("control_volume", "控制容积参数", "object", true),
             field("control_volume.volume_m3", "控制容积", "number", true,
                   "m3", {{"exclusive_minimum", 0.0}}),
             field("control_volume.elevation_m", "控制容积标高", "number",
                   true, "m"),
             field("control_volume.fluid_ports", "可压缩工质端口标识",
                   "array", false, {},
                   {{"array_item_type", "string"}, {"minimum_items", 1}, {"maximum_items", 32},
                    {"unique_items", true},
                    {"default", Json::array({"fluid"})},
                    {"item_pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}}),
             field("control_volume.medium", "工质", "enum", true, {},
                   {{"choices", Json::array(
                       {"helium_xenon_mixture", "carbon_dioxide"})}}),
             field("control_volume.phase_capability", "适用相态范围", "enum",
                   true, {}, {{"choices", Json::array(
                       {"gas", "supercritical", "gas_supercritical"})},
                       {"authoring_read_only", true},
                       {"authoring_note_zh", "由所选工质回路的介质及既有设备范围自动确定"}}),
             field("control_volume.property_backend", "物性后端", "enum",
                   true, {},
                   {{"choices", Json::array(
                       {"pts_hexe_ideal_monatomic_v1",
                        "coolprop_8_0_0_heos_co2"})}}),
             field("control_volume.property_configuration", "物性配置",
                   "object", true),
             field("control_volume.property_configuration.composition_basis",
                   "组成基准", "enum", true, {},
                   {{"choices", Json::array({"mole_fraction"})}}),
             field("control_volume.property_configuration.helium_mole_fraction",
                   "氦摩尔分数", "number", true, "1",
                   {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("control_volume.property_configuration.xenon_mole_fraction",
                   "氙摩尔分数", "number", true, "1",
                   {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("control_volume.property_configuration.parameter_set",
                   "物性参数集", "enum", true, {},
                   {{"choices", Json::array({
                       "ciaaw_2024_codata_2022_monatomic_v1"})}}),
             field("control_volume.property_configuration.reference_temperature_k",
                   "参考温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.reference_pressure_pa",
                   "参考压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.minimum_pressure_pa",
                   "最低适用压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.maximum_pressure_pa",
                   "最高适用压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.minimum_temperature_k",
                   "最低适用温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.maximum_temperature_k",
                   "最高适用温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}})},
            {"helium_mole_fraction + xenon_mole_fraction = 1",
             "minimum_pressure_pa < reference_pressure_pa < maximum_pressure_pa",
             "minimum_temperature_k < reference_temperature_k < maximum_temperature_k"},
            "complete"),
        component(
            "electric_heater_v1",
            {"electrical_power", "efficiency", "thermal_storage", "geometry",
             "heat_transfer", "working_fluid", "property_backend"},
            {field("electric_heater", "电加热参数", "object", true),
             field(
                 "electric_heater.rated_electrical_power_w", "额定电功率",
                 "number", true, "W", {{"exclusive_minimum", 0.0}}),
             field(
                 "electric_heater.electrical_to_fluid_efficiency",
                 "电热效率", "number", true, "1",
                 {{"exclusive_minimum", 0.0}, {"maximum", 1.0},
                  {"default", 1.0}}),
             field(
                 "electric_heater.structure_heat_capacity_j_k",
                 "结构热容量", "number", true, "J/K",
                 {{"exclusive_minimum", 0.0}, {"default", 40000.0},
                  {"authoring_note_zh",
                   "加热元件、壳体及内部金属结构的等效热容量"}}),
             field(
                 "electric_heater.structure_to_fluid_conductance_w_k",
                 "结构至工质设计传热能力", "number", true, "W/K",
                 {{"exclusive_minimum", 0.0}, {"default", 40000.0},
                  {"authoring_note_zh",
                   "设计工况下结构与工质温差每增加1 K时传给工质的热功率"}}),
             field(
                 "electric_heater.design_mass_flow_kg_s",
                 "设计质量流量", "number", false, "kg/s",
                 {{"exclusive_minimum", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         Json::array({"design_point_power_law", "reynolds_prandtl"})}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                 "变工况换热方式", "enum", false, {},
                 {{"choices", Json::array(
                     {"design_point_power_law", "reynolds_prandtl"})},
                  {"default", "design_point_power_law"}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.reference_pressure_pa",
                 "设计参考压力", "number", false, "Pa",
                 {{"exclusive_minimum", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         Json::array({"design_point_power_law", "reynolds_prandtl"})}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.reference_temperature_k",
                 "设计参考温度", "number", false, "K",
                 {{"exclusive_minimum", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         Json::array({"design_point_power_law", "reynolds_prandtl"})}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.heat_transfer_mass_flow_exponent",
                 "经验换热流量指数", "number", false, "1",
                 {{"minimum", 0.0}, {"maximum", 2.0}, {"default", 0.8},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "design_point_power_law"}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.heat_transfer_temperature_exponent",
                 "经验换热温度指数", "number", false, "1",
                 {{"minimum", -2.0}, {"maximum", 2.0}, {"default", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "design_point_power_law"}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.heat_transfer_pressure_exponent",
                 "经验换热压力指数", "number", false, "1",
                 {{"minimum", -2.0}, {"maximum", 2.0}, {"default", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "design_point_power_law"}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.flow_area_m2",
                 "净流通截面积", "number", false, "m2",
                 {{"exclusive_minimum", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "reynolds_prandtl"}}},
                  {"authoring_note_zh",
                   "全部并联流道的净流通面积，用于计算流速和雷诺数；不是传热面积"}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.hydraulic_diameter_m",
                 "水力直径", "number", false, "m",
                 {{"exclusive_minimum", 0.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "reynolds_prandtl"}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.minimum_heat_transfer_multiplier",
                 "流膜换热倍率下限", "number", false, "1",
                 {{"exclusive_minimum", 0.0}, {"default", 0.05},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "reynolds_prandtl"}}}}),
             field(
                 "electric_heater.structure_to_fluid_correlation.maximum_heat_transfer_multiplier",
                 "流膜换热倍率上限", "number", false, "1",
                 {{"exclusive_minimum", 0.0}, {"default", 5.0},
                  {"required_when",
                   Json{{"electric_heater.structure_to_fluid_correlation.heat_transfer_model",
                         "reynolds_prandtl"}}}}),
             field(
                 "electric_heater.minimum_structure_temperature_k",
                 "结构最低温度", "number", true, "K",
                 {{"exclusive_minimum", 0.0}, {"default", 250.0}}),
             field(
                 "electric_heater.maximum_structure_temperature_k",
                 "结构最高温度", "number", true, "K",
                 {{"exclusive_minimum", 0.0}, {"default", 1400.0}}),
             field(
                 "electric_heater.nominal_structure_temperature_k",
                 "结构额定温度", "number", true, "K",
                 {{"exclusive_minimum", 0.0}, {"default", 810.0}}),
             field("control_volume", "加热器工质容积参数", "object", true),
             field("control_volume.volume_m3", "工质容积", "number", true,
                   "m3", {{"exclusive_minimum", 0.0}}),
             field("control_volume.elevation_m", "设备标高", "number", true,
                   "m"),
             field("control_volume.medium", "工质", "enum", true, {},
                   {{"choices", Json::array(
                       {"helium_xenon_mixture", "carbon_dioxide"})}}),
             field("control_volume.phase_capability", "适用相态范围", "enum",
                   true, {}, {{"choices", Json::array(
                       {"gas", "supercritical", "gas_supercritical"})},
                       {"authoring_read_only", true},
                       {"authoring_note_zh", "由所选工质回路的介质及既有设备范围自动确定"}}),
             field("control_volume.property_backend", "物性后端", "enum",
                   true, {}, {{"choices", Json::array(
                       {"pts_hexe_ideal_monatomic_v1",
                        "coolprop_8_0_0_heos_co2"})}}),
             field("control_volume.property_configuration", "物性配置",
                   "object", true),
             field("control_volume.property_configuration.composition_basis",
                   "组成基准", "enum", true, {},
                   {{"choices", Json::array({"mole_fraction"})}}),
             field("control_volume.property_configuration.helium_mole_fraction",
                   "氦摩尔分数", "number", true, "1",
                   {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("control_volume.property_configuration.xenon_mole_fraction",
                   "氙摩尔分数", "number", true, "1",
                   {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("control_volume.property_configuration.parameter_set",
                   "物性参数集", "enum", true, {},
                   {{"choices", Json::array(
                       {"ciaaw_2024_codata_2022_monatomic_v1"})}}),
             field("control_volume.property_configuration.reference_temperature_k",
                   "参考温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.reference_pressure_pa",
                   "参考压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.minimum_pressure_pa",
                   "最低适用压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.maximum_pressure_pa",
                   "最高适用压力", "number", true, "Pa",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.minimum_temperature_k",
                   "最低适用温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}}),
             field("control_volume.property_configuration.maximum_temperature_k",
                   "最高适用温度", "number", true, "K",
                   {{"exclusive_minimum", 0.0}})},
            {"rated_electrical_power_w > 0",
             "0 < electrical_to_fluid_efficiency <= 1",
             "structure_heat_capacity_j_k > 0",
             "structure_to_fluid_conductance_w_k > 0",
             "design_mass_flow_kg_s > 0 when structure_to_fluid_correlation is configured",
             "reynolds_prandtl requires positive flow_area_m2 and hydraulic_diameter_m",
             "minimum_structure_temperature_k <= nominal_structure_temperature_k <= maximum_structure_temperature_k",
             "helium_mole_fraction + xenon_mole_fraction = 1",
             "minimum_pressure_pa < reference_pressure_pa < maximum_pressure_pa",
             "minimum_temperature_k < reference_temperature_k < maximum_temperature_k"},
            "complete"),
        component(
            "surge_tank_v1",
            {"geometry", "level", "vacuum", "design_point",
             "operating_limits", "fluid_ports"},
            {field("surge_tank", "波动水箱参数", "object", true),
             field("surge_tank.total_volume_m3", "水箱总容积", "number", true, "m3", {{"exclusive_minimum", 0.0}, {"authoring_group", "geometry"}}),
             field("surge_tank.cross_section_area_m2", "水箱横截面积", "number", true, "m2", {{"exclusive_minimum", 0.0}, {"authoring_group", "geometry"}}),
             field("surge_tank.bottom_elevation_m", "水箱底部标高", "number", true, "m", {{"authoring_group", "geometry"}}),
             field("surge_tank.minimum_liquid_level_m", "最低液位", "number", true, "m", {{"minimum", 0.0}, {"authoring_group", "level"}}),
             field("surge_tank.maximum_liquid_level_m", "最高液位", "number", true, "m", {{"exclusive_minimum", 0.0}, {"authoring_group", "level"}}),
             field("surge_tank.nominal_liquid_level_m", "额定液位", "number", true, "m", {{"authoring_group", "level"}}),
             field("surge_tank.reference_cover_gas_pressure_pa", "不凝气体空间参考压力", "number", true, "Pa", {{"exclusive_minimum", 0.0}, {"authoring_group", "vacuum"}}),
             field("surge_tank.cover_gas_polytropic_exponent", "不凝气体多变指数", "number", true, "1", {{"minimum", 1.0}, {"maximum", 1.67}, {"authoring_group", "vacuum"}}),
             field("surge_tank.minimum_cover_gas_pressure_pa", "不凝气体空间最低压力", "number", true, "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}, {"authoring_group", "vacuum"}}),
             field("surge_tank.maximum_cover_gas_pressure_pa", "不凝气体空间最高压力", "number", true, "Pa", {{"minimum", 1000.0}, {"maximum", 22000000.0}, {"authoring_group", "vacuum"}}),
             field("surge_tank.minimum_liquid_temperature_k", "液体最低运行温度", "number", true, "K", {{"exclusive_minimum", 0.0}, {"authoring_group", "operating_limits"}}),
             field("surge_tank.maximum_liquid_temperature_k", "液体最高运行温度", "number", true, "K", {{"exclusive_minimum", 0.0}, {"authoring_group", "operating_limits"}}),
             field("surge_tank.nominal_liquid_temperature_k", "液体额定温度", "number", true, "K", {{"exclusive_minimum", 0.0}, {"authoring_group", "design_point"}}),
             field("surge_tank.maximum_liquid_mass_flow_kg_s", "最大液体质量流量", "number", true, "kg/s", {{"exclusive_minimum", 0.0}, {"authoring_group", "operating_limits"}}),
             field("surge_tank.fluid_ports", "液体端口", "array", true, {}, {{"array_item_type", "object"}, {"minimum_items", 1}, {"maximum_items", 8}, {"unique_by", "id"}}),
             field("surge_tank.fluid_ports[].id", "端口标识", "string", true, {}, {{"pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}}),
             field("surge_tank.fluid_ports[].elevation_m", "端口标高", "number", true, "m")},
            {"minimum_liquid_level_m < nominal_liquid_level_m <= maximum_liquid_level_m",
             "cross_section_area_m2 * maximum_liquid_level_m < total_volume_m3",
             "minimum_cover_gas_pressure_pa < maximum_cover_gas_pressure_pa",
             "minimum_liquid_temperature_k < nominal_liquid_temperature_k < maximum_liquid_temperature_k",
             "polytropic pressure over the complete liquid-level range must remain within the declared gas-pressure limits",
             "each fluid-port elevation must remain submerged at minimum liquid level"},
            "complete"),
        component(
            "deaerator_v1",
            {"geometry", "pressure_limits", "operating_limits"},
            {field("deaerator", "除氧器参数", "object", true),
             field("deaerator.total_volume_m3", "总容积", "number", true,
                   "m3", {{"exclusive_minimum", 0.0}}),
             field("deaerator.cross_section_area_m2", "液位参考面积",
                   "number", true, "m2", {{"exclusive_minimum", 0.0}}),
             field("deaerator.liquid_outlet_elevation_m", "液相出口距底高度",
                   "number", false, "m", {{"minimum", 0.0},
                   {"authoring_group", "geometry"},
                   {"authoring_note_zh", "设置后计入出口液柱静压；须低于最低液位。不设置则出口使用容器压力。"}}),
             field("deaerator.minimum_liquid_level_m", "最低液位",
                   "number", true, "m", {{"minimum", 0.0}}),
             field("deaerator.maximum_liquid_level_m", "最高液位",
                   "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("deaerator.nominal_liquid_level_m", "额定液位",
                   "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("deaerator.minimum_pressure_pa", "最低运行压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("deaerator.maximum_pressure_pa", "最高运行压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("deaerator.nominal_pressure_pa", "额定压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("deaerator.liquid_subcooling_k", "出口水过冷度",
                   "number", true, "K", {{"minimum", 0.0},
                                            {"maximum", 30.0}}),
             field("deaerator.phase_equilibration_time_s", "汽液相变响应时间",
                   "number", true, "s", {{"exclusive_minimum", 0.0}}),
             field("deaerator.direct_contact_conductance_w_k",
                   "直接接触传热系数", "number", true, "W/K",
                   {{"minimum", 0.0}}),
             field("deaerator.maximum_total_mass_flow_kg_s",
                   "最大端口总质量流量", "number", true, "kg/s",
                   {{"exclusive_minimum", 0.0}})},
            {"minimum_liquid_level_m < nominal_liquid_level_m < maximum_liquid_level_m",
             "cross_section_area_m2 * maximum_liquid_level_m < total_volume_m3",
             "minimum_pressure_pa < nominal_pressure_pa < maximum_pressure_pa",
             "when present: 0 <= liquid_outlet_elevation_m < minimum_liquid_level_m"},
            "complete"),
        component(
            "flash_tank_v1",
            {"geometry", "pressure_limits", "operating_limits"},
            {field("flash_tank", "疏水闪蒸箱参数", "object", true),
             field("flash_tank.total_volume_m3", "总容积", "number", true,
                   "m3", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.cross_section_area_m2", "液位参考面积",
                   "number", true, "m2", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.liquid_outlet_elevation_m", "液相出口距底高度",
                   "number", false, "m", {{"minimum", 0.0},
                   {"authoring_group", "geometry"},
                   {"authoring_note_zh", "设置后计入出口液柱静压；须低于最低液位。不设置则出口使用容器压力。"}}),
             field("flash_tank.minimum_liquid_level_m", "最低液位",
                   "number", true, "m", {{"minimum", 0.0}}),
             field("flash_tank.maximum_liquid_level_m", "最高液位",
                   "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.nominal_liquid_level_m", "额定液位",
                   "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.minimum_pressure_pa", "最低运行压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.maximum_pressure_pa", "最高运行压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.nominal_pressure_pa", "额定压力",
                   "number", true, "Pa", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.liquid_subcooling_k", "液体过冷度",
                   "number", true, "K", {{"minimum", 0.0},
                                            {"maximum", 30.0}}),
             field("flash_tank.phase_equilibration_time_s", "闪蒸响应时间",
                   "number", true, "s", {{"exclusive_minimum", 0.0}}),
             field("flash_tank.direct_contact_conductance_w_k",
                   "汽液直接传热系数", "number", true, "W/K",
                   {{"minimum", 0.0}, {"default", 0.0},
                    {"authoring_note_zh", "纯闪蒸分离通常设为0"}}),
             field("flash_tank.maximum_total_mass_flow_kg_s",
                   "最大端口总质量流量", "number", true, "kg/s",
                   {{"exclusive_minimum", 0.0}})},
            {"minimum_liquid_level_m < nominal_liquid_level_m < maximum_liquid_level_m",
             "cross_section_area_m2 * maximum_liquid_level_m < total_volume_m3",
             "minimum_pressure_pa < nominal_pressure_pa < maximum_pressure_pa",
             "when present: 0 <= liquid_outlet_elevation_m < minimum_liquid_level_m"},
            "complete"),
        reactor_heat_pipe_component("reactor_point_kinetics_v1"),
        reactor_heat_pipe_component("heat_pipe_v1"),
        component(
            "thermal_capacitance_v1",
            {"thermal_storage", "temperature_limits"},
            {field("thermal_capacitance", "有限热容体参数", "object", true),
             field("thermal_capacitance.heat_capacity_j_k", "热容量", "number", true, "J/K", {{"exclusive_minimum", 0.0}}),
             field("thermal_capacitance.minimum_temperature_k", "最低温度", "number", true, "K", {{"exclusive_minimum", 0.0}}),
             field("thermal_capacitance.maximum_temperature_k", "最高温度", "number", true, "K", {{"exclusive_minimum", 0.0}}),
             field("thermal_capacitance.nominal_temperature_k", "额定温度", "number", true, "K", {{"exclusive_minimum", 0.0}}),
             field("thermal_capacitance.thermal_ports", "热端口标识", "array", false, {}, {{"array_item_type", "string"}, {"minimum_items", 1}, {"maximum_items", 32}, {"unique_items", true}, {"default", Json::array({"thermal"})}, {"item_pattern", "^[A-Za-z][A-Za-z0-9_.-]{0,63}$"}})},
            {"minimum_temperature_k <= nominal_temperature_k <= maximum_temperature_k",
             "minimum_temperature_k < maximum_temperature_k"},
            "complete"),
        component(
            "ideal_shaft_connection_v1",
            {"torque_limit", "nominal_speed"},
            {field("from", "主动端引用", "endpoint_reference", true),
             field("from.device", "主动端设备", "reference", true, {}, {{"reference_section", "devices"}}),
             field("from.port", "主动端轴端口", "port_reference", true, {}, {{"physical_domain", "shaft"}}),
             field("to", "从动端引用", "endpoint_reference", true),
             field("to.device", "从动端设备", "reference", true, {}, {{"reference_section", "devices"}}),
             field("to.port", "从动端轴端口", "port_reference", true, {}, {{"physical_domain", "shaft"}}),
             field("maximum_torque_nm", "最大传递转矩", "number", true, "N*m", {{"exclusive_minimum", 0.0}}),
             field("nominal_speed_rpm", "额定转速", "number", false, "rpm", {{"exclusive_minimum", 0.0}, {"preferred_input", true}, {"one_of_required", "nominal_speed"}}),
             field("nominal_speed_rad_s", "额定转速（兼容字段）", "number", false, "rad/s", {{"exclusive_minimum", 0.0}, {"compatibility_alias_for", "nominal_speed_rpm"}, {"one_of_required", "nominal_speed"}})},
            {"from and to must reference distinct shaft devices",
             "exactly one of nominal_speed_rpm and nominal_speed_rad_s is required"},
            "complete"),
        component(
            "two_phase_flow_connection_v1",
            {"geometry", "resistance", "optional_regulating_valve"},
            {field("from", "入口端引用", "fluid_endpoint_reference", true),
             field("from.pipe_segment", "入口管段", "reference", false, {}, {{"reference_section", "pipe_segments"}, {"one_of_required", "from_endpoint"}}),
             field("from.device", "入口设备", "reference", false, {}, {{"reference_section", "devices"}, {"one_of_required", "from_endpoint"}}),
             field("from.port", "入口设备流体端口", "port_reference", false, {}, {{"physical_domain", "fluid"}, {"required_with", "from.device"}}),
             field("to", "出口端引用", "fluid_endpoint_reference", true),
             field("to.pipe_segment", "出口管段", "reference", false, {}, {{"reference_section", "pipe_segments"}, {"one_of_required", "to_endpoint"}}),
             field("to.device", "出口设备", "reference", false, {}, {{"reference_section", "devices"}, {"one_of_required", "to_endpoint"}}),
             field("to.port", "出口设备流体端口", "port_reference", false, {}, {{"physical_domain", "fluid"}, {"required_with", "to.device"}}),
             field("length_m", "连接流道长度", "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("hydraulic_diameter_m", "水力直径", "number", true, "m", {{"exclusive_minimum", 0.0}}),
             field("area_m2", "流通面积", "number", true, "m2", {{"exclusive_minimum", 0.0}}),
             field("roughness_m", "绝对粗糙度", "number", true, "m", {{"minimum", 0.0}}),
             field("local_loss_coefficient", "局部阻力系数", "number", true, "1", {{"minimum", 0.0}}),
             field("local_loss_direction", "局部阻力方向", "enum", true, {}, {{"choices", Json::array({"bidirectional_symmetric"})}}),
             field("local_loss_source", "局部阻力依据", "string", true),
             field("design_mass_flux_kg_m2_s", "设计质量流速", "number", true, "kg/(m2*s)", {{"exclusive_minimum", 0.0}, {"maximum", physics::maximum_allowed_mass_flux_kg_m2_s}}),
             field("inlet_vapor_pickup_fraction", "入口相对取汽系数（取液系数为1）", "number", false, "1",
                   {{"exclusive_minimum", 0.0}, {"maximum", 1.0}, {"default", 1.0}}),
             field("regulating_valve", "附属调节阀", "object", false),
             field("regulating_valve.characteristic", "阀门流量特性", "enum", false, {}, {{"choices", Json::array({"linear", "equal_percentage", "tabulated"})}, {"required_with", "regulating_valve"}}),
             field("regulating_valve.full_open_loss_coefficient", "全开局部阻力系数", "number", false, "1", {{"exclusive_minimum", 0.0}, {"required_with", "regulating_valve"}}),
             field("regulating_valve.leakage_relative_flow_coefficient", "关闭泄漏相对流通能力", "number", false, "1", {{"exclusive_minimum", 0.0}, {"maximum", 1.0}, {"required_with", "regulating_valve"}}),
             field("regulating_valve.rangeability", "等百分比可调比", "number", false, "1", {{"exclusive_minimum", 1.0}, {"required_when", Json{{"regulating_valve.characteristic", "equal_percentage"}}}}),
             field("regulating_valve.table", "自定义流量特性点", "array", false, {}, {{"array_item_type", "object"}, {"minimum_items", 2}, {"required_when", Json{{"regulating_valve.characteristic", "tabulated"}}}}),
             field("regulating_valve.table[].opening", "阀门开度", "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("regulating_valve.table[].relative_flow_coefficient", "相对流通能力", "number", true, "1", {{"minimum", 0.0}, {"maximum", 1.0}}),
             field("regulating_valve.minimum_opening", "最小允许开度", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_with", "regulating_valve"}}),
             field("regulating_valve.maximum_opening", "最大允许开度", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_with", "regulating_valve"}}),
             field("regulating_valve.default_opening", "默认开度", "number", false, "1", {{"minimum", 0.0}, {"maximum", 1.0}, {"required_with", "regulating_valve"}})},
            {"each endpoint uses either node or device plus port",
             "connected fluid ports must use compatible medium and phase capability",
             "each physical device port may be connected at most once",
             "roughness_m / hydraulic_diameter_m <= 0.05",
             "length_m must cover the endpoint elevation difference",
             "minimum_opening <= default_opening <= maximum_opening"},
            "complete"),
        component(
            "single_phase_compressible_flow_connection_v1",
            {"endpoints", "inertia", "resistance", "flow_limit"},
            {field("from", "上游端口引用", "endpoint_reference", true),
             field("from.device", "上游设备", "reference", true, {},
                   {{"reference_section", "devices"}}),
             field("from.port", "上游可压缩工质端口", "port_reference",
                   true, {}, {{"physical_domain", "fluid"}}),
             field("to", "下游端口引用", "endpoint_reference", true),
             field("to.device", "下游设备", "reference", true, {},
                   {{"reference_section", "devices"}}),
             field("to.port", "下游可压缩工质端口", "port_reference", true,
                   {}, {{"physical_domain", "fluid"}}),
             field("flow_inertia_pa_s2_kg", "流动惯性系数", "number", true,
                   "Pa*s2/kg", {{"exclusive_minimum", 0.0}}),
             field("linear_resistance_pa_s_kg", "线性流阻系数", "number",
                   true, "Pa*s/kg", {{"minimum", 0.0}}),
             field("upwind_smoothing_mass_flow_kg_s", "迎风焓平滑流量",
                   "number", true, "kg/s", {{"exclusive_minimum", 0.0}}),
             field("maximum_mass_flow_kg_s", "最大质量流量绝对值", "number",
                   true, "kg/s", {{"exclusive_minimum", 0.0}})},
            {"from and to must reference distinct devices",
             "both endpoints must use identical helium-xenon composition, reference state, property backend, and numerical envelope",
             "each physical device port may be connected at most once"},
            "complete"),
        component(
            "finite_thermal_connection_v1",
            {"conductance", "heat_flow_limit", "vessel_contact"},
            {field("from", "热端一引用", "endpoint_reference", true),
             field("from.device", "热端一设备", "reference", true, {}, {{"reference_section", "devices"}}),
             field("from.port", "热端一端口", "port_reference", true, {}, {{"physical_domain", "thermal"}}),
             field("to", "热端二引用", "endpoint_reference", true),
             field("to.device", "热端二设备", "reference", true, {}, {{"reference_section", "devices"}}),
             field("to.port", "热端二端口", "port_reference", true, {}, {{"physical_domain", "thermal"}}),
             field("conductance_w_k", "完整接触时传热能力", "number", true, "W/K", {{"exclusive_minimum", 0.0}}),
             field("vessel_contact", "按液位计算接触面积", "object", false, {},
                   {{"authoring_note_zh", "仅用于带几何容器的分相热端口与固体壁面；未启用时传热能力固定。"}}),
             field("vessel_contact.lower_height_m", "换热区下缘距底高度", "number", true, "m", {{"minimum", 0.0}, {"authoring_group", "vessel_contact"}}),
             field("vessel_contact.upper_height_m", "换热区上缘距底高度", "number", true, "m", {{"exclusive_minimum", 0.0}, {"authoring_group", "vessel_contact"}}),
             field("vessel_contact.area_distribution", "换热面积分布", "enum", true, {},
                   {{"choices", Json::array({"uniform_height"})}, {"default", "uniform_height"}, {"authoring_group", "vessel_contact"}}),
             field("maximum_heat_flow_w", "最大热流率", "number", true, "W", {{"exclusive_minimum", 0.0}})},
            {"from and to may not reference the same physical port",
             "each physical device port may be connected at most once"},
            "complete"),
        steam_turbine_component(),
        moisture_separator_reheater_component(),
        closed_feedwater_heater_component(),
        centrifugal_pump_component(),
        compressible_gas_compressor_component(),
        compressible_gas_turbine_component(),
        two_stream_heat_exchanger_component(),
        two_stream_heat_exchanger_component(true),
        multi_medium_heat_exchanger_component(),
        surface_condenser_component(),
        condenser_air_removal_component(false),
        condenser_air_removal_component(true),
        pwr_u_tube_steam_generator_component(),
        once_through_steam_generator_component(),
    });

    {
        const auto original=std::ranges::find_if(components,[](const Json& c){return c.at("type_id")=="electric_heater_v1";});
        if(original==components.end()) throw std::logic_error("heat receiver requires common single-phase heat-transfer field contract");
        std::vector<Json> receiver_fields;
        for(auto f:original->at("fields")) {
            auto path=f.at("path").get<std::string>();
            if(path=="id" || path=="type" || path=="fluid_system" || path=="electric_heater.rated_electrical_power_w" || path=="electric_heater.electrical_to_fluid_efficiency") continue;
            if(path=="electric_heater") f["display_name_zh"]="受热换热器参数";
            if(path.starts_with("electric_heater")) { path.replace(0,15,"heat_receiver");f["path"]=path; }
            for(const auto* key:{"required_when","visible_when"}) if(f.contains(key)) {
                Json conditions=Json::object();for(auto it=f[key].begin();it!=f[key].end();++it) {
                    auto k=it.key();if(k.starts_with("electric_heater")) k.replace(0,15,"heat_receiver");conditions[k]=it.value();
                }f[key]=std::move(conditions);
            }
            receiver_fields.push_back(std::move(f));
        }
        components.push_back(component("single_phase_heat_receiver_v1",{"thermal_storage","heat_transfer"},std::move(receiver_fields),
            {"heat input is exclusively supplied through the structure_thermal physical port"},"complete"));
    }
    {
        const auto water=std::ranges::find_if(components,[](const Json& c){return c.at("type_id")=="two_phase_flow_connection_v1";});
        const auto gas=std::ranges::find_if(components,[](const Json& c){return c.at("type_id")=="single_phase_compressible_flow_connection_v1";});
        gas->at("parameter_groups").push_back("optional_regulating_valve");
        for(auto f:water->at("fields")) if(f.at("path").get<std::string>().starts_with("regulating_valve")) {
            f["authoring_group"]="optional_regulating_valve";gas->at("fields").push_back(std::move(f));
        }
        gas->at("fields").push_back(field("valve_flow_area_m2","阀门参考流通面积","number",false,"m2",
            {{"exclusive_minimum",0.0},{"required_with","regulating_valve"},{"authoring_group","optional_regulating_valve"},
             {"authoring_note_zh","单相非临界流局部阻力模型；须按实际通径设置，不包含阻塞流或汽蚀。"}}));
    }
    Json working_fluids = Json::array({
        working_fluid(
            solver::FluidMedium::water_steam,
            "水—蒸汽",
            "available",
            {solver::FluidPhaseCapability::liquid,
             solver::FluidPhaseCapability::vapor,
             solver::FluidPhaseCapability::liquid_vapor},
            {"seuif97_c_1_2_2", "coolprop_8_0_0_heos_water"}),
        working_fluid(
            solver::FluidMedium::carbon_dioxide,
            "二氧化碳",
            "available",
            {solver::FluidPhaseCapability::gas,
             solver::FluidPhaseCapability::supercritical,
             solver::FluidPhaseCapability::gas_supercritical},
            {"coolprop_8_0_0_heos_co2",
             "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental"}),
        working_fluid(
            solver::FluidMedium::helium_xenon_mixture,
            "氦氙混合气",
            "available",
            {solver::FluidPhaseCapability::gas},
            {"pts_hexe_ideal_monatomic_v1"}),
    });
    for (Json& fluid : working_fluids) {
        const std::string id = fluid.at("id");
        fluid["owner_model_pack_id"] =
            require_working_fluid_model_pack(id).id;
    }

    Json property_backends = Json::array();
    for (const thermo::PropertyBackendCapabilities& capabilities :
         thermo::available_property_backend_capabilities()) {
        Json backend = property_backend(capabilities);
        if (capabilities.backend_id == "seuif97_c_1_2_2") {
            backend["display_name_zh"] = "SEUIF97工程物性";
        } else if (capabilities.backend_id ==
                   thermo::coolprop_water_steam_backend_id) {
            backend["display_name_zh"] =
                "CoolProp HEOS水和水蒸气参考物性";
            backend["runtime_dependency"] = "CoolProp.dll";
            backend["required_runtime_version"] = "8.0.0";
            backend["runtime_requirements"] = Json::array({
                Json{{"id", "coolprop_8_0_0_dll"},
                     {"kind", "dynamic_library"},
                     {"display_name_zh", "CoolProp 8.0.0运行库"},
                     {"required_version", "8.0.0"}},
            });
            backend["runtime_discovery"] = Json::array({
                "explicit_library_path",
                "PTS_COOLPROP_DLL",
                "CoolProp.dll_beside_executable",
            });
            backend["configuration_required"] = false;
        } else if (capabilities.backend_id == "coolprop_8_0_0_heos_co2") {
            backend["display_name_zh"] = "CoolProp HEOS参考物性";
            backend["runtime_dependency"] = "CoolProp.dll";
            backend["required_runtime_version"] = "8.0.0";
            backend["runtime_requirements"] = Json::array({
                Json{{"id", "coolprop_8_0_0_dll"},
                     {"kind", "dynamic_library"},
                     {"display_name_zh", "CoolProp 8.0.0运行库"},
                     {"required_version", "8.0.0"}},
            });
            backend["runtime_discovery"] = Json::array({
                "explicit_library_path",
                "PTS_COOLPROP_DLL",
                "CoolProp.dll_beside_executable",
            });
            backend["configuration_required"] = false;
        }
        backend["owner_model_pack_id"] =
            require_property_backend_model_pack(capabilities.backend_id).id;
        property_backends.push_back(std::move(backend));
    }
    Json certified_co2_backend = property_backend(
        thermo::coolprop_carbon_dioxide_backend_capabilities());
    certified_co2_backend["id"] =
        "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental";
    certified_co2_backend["display_name_zh"] = "认证快速物性";
    certified_co2_backend["runtime_dependency"] =
        "CoolProp.dll + certified .ptsprop package";
    certified_co2_backend["required_runtime_version"] = "8.0.0";
    certified_co2_backend["runtime_requirements"] = Json::array({
        Json{{"id", "coolprop_8_0_0_dll"},
             {"kind", "dynamic_library"},
             {"display_name_zh", "CoolProp 8.0.0运行库"},
             {"required_version", "8.0.0"}},
        Json{{"id", "co2_certified_ptsprop_v1"},
             {"kind", "property_package"},
             {"display_name_zh", "二氧化碳认证快速物性包"},
             {"required_version", "1"}},
    });
    certified_co2_backend["runtime_discovery"] = Json::array({
        "PTS_CO2_PROPERTY_PACKAGE",
        "bundled_certified_property_package",
    });
    certified_co2_backend["configuration_required"] = false;
    certified_co2_backend["reference_backend"] =
        "coolprop_8_0_0_heos_co2";
    certified_co2_backend["fallback_behavior"] =
        "uncovered or protected states fall back to CoolProp HEOS";
    certified_co2_backend["owner_model_pack_id"] =
        require_property_backend_model_pack(
            "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental").id;
    property_backends.push_back(std::move(certified_co2_backend));
    Json bicubic_co2_backend = property_backend(
        thermo::coolprop_carbon_dioxide_backend_capabilities());
    bicubic_co2_backend["id"] =
        "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental";
    bicubic_co2_backend["display_name_zh"] =
        "CoolProp温度映射内部加速后端";
    bicubic_co2_backend["authoring_visibility"] = "internal";
    bicubic_co2_backend["runtime_dependency"] = "CoolProp.dll";
    bicubic_co2_backend["required_runtime_version"] = "8.0.0";
    bicubic_co2_backend["runtime_requirements"] = Json::array({
        Json{{"id", "coolprop_8_0_0_dll"},
             {"kind", "dynamic_library"},
             {"display_name_zh", "CoolProp 8.0.0运行库"},
             {"required_version", "8.0.0"}},
    });
    bicubic_co2_backend["runtime_discovery"] = Json::array({
        "explicit_library_path",
        "PTS_COOLPROP_DLL",
        "CoolProp.dll_beside_executable",
    });
    bicubic_co2_backend["configuration_required"] = false;
    bicubic_co2_backend["owner_model_pack_id"] =
        require_property_backend_model_pack(
            "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental").id;
    property_backends.push_back(std::move(bicubic_co2_backend));
    const thermo::HeliumXenonIdealGasBackend helium_xenon_backend(
        thermo::make_helium_xenon_ideal_gas_configuration_for_molar_mass(
            0.04));
    Json helium_xenon_backend_catalog =
        property_backend(helium_xenon_backend.capabilities());
    helium_xenon_backend_catalog["display_name_zh"] =
        "氦氙定组成理想气体物性";
    helium_xenon_backend_catalog["configuration_required"] = true;
    helium_xenon_backend_catalog["composition_basis"] = "mole_fraction";
    helium_xenon_backend_catalog["parameter_set"] =
        "ciaaw_2024_codata_2022_monatomic_v1";
    helium_xenon_backend_catalog["transport_model"] =
        thermo::helium_xenon_transport_model_id();
    helium_xenon_backend_catalog["transport_reference_implementation"] =
        "Cantera 3.2.0 mixture-averaged gas transport";
    helium_xenon_backend_catalog["transport_pressure_behavior"] =
        "dilute_ideal_gas_pressure_independent";
    helium_xenon_backend_catalog["owner_model_pack_id"] =
        require_property_backend_model_pack(
            "pts_hexe_ideal_monatomic_v1").id;
    property_backends.push_back(std::move(helium_xenon_backend_catalog));

    Json physical_port_contracts = Json::array();
    physical_port_contracts.push_back(fluid_port_contract_json(
        *solver::fluid_port_contract(
            solver::PhysicalPortKind::two_phase_fluid),
        "available"));
    physical_port_contracts.push_back(fluid_port_contract_json(
        *solver::fluid_port_contract(
            solver::PhysicalPortKind::single_phase_compressible_fluid),
        "available"));

    const Json fluid_system_contract = {
        {"source_section", "fluid_systems"},
        {"identity_scope", "connected_working_fluid_circuit"},
        {"default_when_omitted",
         Json{{"id", "default_water_steam"},
              {"medium", "water_steam"},
              {"property_backend", "seuif97_c_1_2_2"},
              {"compatibility_only", true}}},
        {"authoring_rule",
         "new models must declare at least one explicit fluid system"},
        {"fields",
         Json::array({
             field("id", "工质回路标识", "string", true),
             field(
                 "medium", "工质", "enum", true, {},
                 {{"choices", Json::array(
                     {"water_steam", "helium_xenon_mixture",
                      "carbon_dioxide"})}}),
             field("property_backend", "物性后端", "string", true),
             field(
                 "property_configuration", "物性配置", "object", false),
         })},
        {"compatibility_rules",
         Json::array({
             "legacy models without fluid_systems default to water_steam and SEUIF97",
             "non-water components must reference an explicit fluid system",
             "a through-flow side must use one identical fluid-system id",
             "valves and check valves inherit the fluid system of their flow path",
         })},
    };

    const Json authoring_semantics = {
        {"schema_version", 1},
        {"preferred_source_form", "engineering"},
        {"explicit_equation_source_form_supported", true},
        {"resolution_stage", "compile_time"},
        {"runtime_equation_switching", false},
        {"internal_type_visibility", "advanced_only"},
        {"source_fields",
         Json::array({
             field(
                 "engineering_type", "工程对象", "enum", true, {},
                 {{"choices", Json::array(
                     {"control_volume", "flow_connection"})}}),
             field(
                 "equation_model", "计算模型", "enum", false, {},
                 {{"default", "auto"},
                  {"choices", Json::array(
                      {"auto", "two_phase_five_equation",
                       "single_phase_compressible"})}}),
             field(
                 "phase_model", "相态模型", "enum", false, {},
                 {{"default", "auto"},
                  {"choices", Json::array(
                      {"auto", "single_phase_liquid", "single_phase_gas",
                       "single_phase_supercritical", "two_phase"})}}),
         })},
        {"engineering_types",
         Json::array({
             Json{
                 {"id", "control_volume"},
                 {"display_name_zh", "控制容积"},
                 {"source_section", "devices"},
                 {"equation_models",
                  Json::array({
                      Json{{"id", "two_phase_five_equation"},
                           {"internal_type", "two_phase_control_volume_v1"}},
                      Json{{"id", "single_phase_compressible"},
                           {"internal_type",
                            "single_phase_compressible_control_volume_v1"}},
                  })},
             },
             Json{
                 {"id", "flow_connection"},
                 {"display_name_zh", "流动连接"},
                 {"source_section", "connections"},
                 {"equation_models",
                  Json::array({
                      Json{{"id", "two_phase_five_equation"},
                           {"internal_type", "two_phase_flow_connection_v1"}},
                      Json{{"id", "single_phase_compressible"},
                           {"internal_type",
                            "single_phase_compressible_flow_connection_v1"}},
                  })},
             },
         })},
        {"compatibility_rules",
         Json::array({
             "water_steam resolves to two_phase_five_equation",
             "helium_xenon_mixture resolves to single_phase_compressible",
             "carbon_dioxide resolves to single_phase_compressible when the locked CoolProp 8.0.0 runtime is available",
             "auto resolution is static and never changes the equation set during a transient",
             "type and engineering authoring fields are mutually exclusive",
         })},
    };

    return {
        {"schema_version", 33},
        {"catalog_type", "pts_model_component_catalog"},
        {"model_source_schema_versions", Json::array({1})},
        {"common_description_contract",
         Json{{"version", 1},
              {"identity_ports_and_runtime_signals",
                "model_component_description_registry"},
               {"model_pack_ownership",
                "model_pack_description_registry"},
              {"static_parameters_and_initial_state",
               "component_catalog"},
              {"equations_and_instance_limits",
               "compiled_equation_block_descriptor"}}},
        {"catalog_scope",
          "model_packs_topology_ports_parameter_groups_core_fields_property_backends_port_contracts_authoring_semantics_creation_transactions_and_runtime_control"},
        {"physical_domains",
         Json::array({
             Json{{"id", "fluid"}, {"across_quantity", "thermodynamic_state"},
                  {"through_quantity", "mass_and_energy_flow"}},
             Json{{"id", "thermal"}, {"across_quantity", "temperature"},
                  {"through_quantity", "heat_flow"}},
             Json{{"id", "shaft"}, {"across_quantity", "rotational_speed"},
                  {"through_quantity", "torque"}},
        })},
        {"working_fluids", std::move(working_fluids)},
        {"property_backends", std::move(property_backends)},
        {"model_packs", std::move(model_packs)},
        {"fluid_system_contract", fluid_system_contract},
        {"authoring_semantics", authoring_semantics},
        {"physical_port_contracts", std::move(physical_port_contracts)},
        {"components", std::move(components)},
        {"planned_component_families", Json::array()},
    };
}

}  // namespace pts::model
