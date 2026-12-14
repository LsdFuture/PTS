#include "pts/model/component_description.hpp"
#include "pts/devices/immersed_reboiler.hpp"

#include <algorithm>

namespace pts::model {
namespace {

using Section = ComponentSourceSection;
using Role = ComponentTopologyRole;
using Domain = ComponentPortDomain;
using Direction = ComponentPortDirection;
using Cardinality = ComponentPortCardinality;
using SignalSource = ComponentRuntimeSignalSource;

ComponentPortDescription port(
    const std::string_view id,
    const std::string_view name,
    const Domain domain,
    const Direction direction,
    const Cardinality cardinality = Cardinality::one) {
    return {id, name, domain, direction, cardinality};
}

ComponentRuntimeSignalDescription signal(
    const std::string_view id,
    const std::string_view name,
    const std::string_view unit,
    const SignalSource source,
    const std::optional<double> minimum = std::nullopt,
    const std::optional<double> maximum = std::nullopt) {
    return {
        .id = id,
        .display_name_zh = name,
        .unit = unit,
        .source = source,
        .minimum = minimum,
        .maximum = maximum,
    };
}

ComponentRuntimeSignalDescription bounded_signal(
    const std::string_view id,
    const std::string_view name,
    const std::string_view unit,
    const SignalSource source,
    const std::optional<double> exclusive_minimum,
    const std::optional<double> exclusive_maximum) {
    ComponentRuntimeSignalDescription result = signal(id, name, unit, source);
    result.exclusive_minimum = exclusive_minimum;
    result.exclusive_maximum = exclusive_maximum;
    return result;
}

ComponentRuntimeSignalDescription parameter_limited_signal(
    const std::string_view id,
    const std::string_view name,
    const std::string_view unit,
    const std::optional<double> minimum,
    const std::string_view maximum_path,
    const double maximum_multiplier = 1.0) {
    ComponentRuntimeSignalDescription result = signal(
        id, name, unit, SignalSource::equation_block_input, minimum);
    result.maximum_from = ComponentRuntimeLimitBinding{
        maximum_path, maximum_multiplier, 0.0};
    return result;
}

ComponentRuntimeSignalDescription symmetric_parameter_limited_signal(
    const std::string_view id,
    const std::string_view name,
    const std::string_view unit,
    const std::string_view path) {
    ComponentRuntimeSignalDescription result = signal(
        id, name, unit, SignalSource::equation_block_input);
    result.minimum_from = ComponentRuntimeLimitBinding{path, -1.0, 0.0};
    result.maximum_from = ComponentRuntimeLimitBinding{path, 1.0, 0.0};
    return result;
}

ComponentRuntimeSignalDescription conditionally_available_signal(
    ComponentRuntimeSignalDescription result,
    const std::string_view parameter_path,
    const std::string_view equals) {
    result.available_when = ComponentRuntimeAvailabilityBinding{
        parameter_path, equals};
    return result;
}

ComponentRuntimeSignalDescription generator_resistance_signal() {
    auto result=signal("load_resistance_ohm","负载电阻","Ohm",SignalSource::equation_block_input);
    result.minimum_from=ComponentRuntimeLimitBinding{"generator.minimum_load_resistance_ohm",1.0,0.0};
    result.maximum_from=ComponentRuntimeLimitBinding{"generator.maximum_load_resistance_ohm",1.0,0.0};
    return result;
}

ComponentRuntimeSignalDescription connection_regulating_valve_opening_signal() {
    ComponentRuntimeSignalDescription result = signal(
        "opening_command", "连接内调节阀开度指令", "1",
        SignalSource::equation_block_input);
    result.minimum_from = ComponentRuntimeLimitBinding{
        "regulating_valve.minimum_opening", 1.0, 0.0};
    result.maximum_from = ComponentRuntimeLimitBinding{
        "regulating_valve.maximum_opening", 1.0, 0.0};
    return conditionally_available_signal(
        std::move(result), "regulating_valve", "present");
}

ModelComponentDescription component(
    const std::string_view type_id,
    const Section section,
    const std::string_view category,
    const std::string_view name,
    const std::string_view description,
    const Role role,
    std::vector<ComponentPortDescription> ports = {},
    std::vector<ComponentRuntimeSignalDescription> inputs = {},
    std::vector<ComponentRuntimeSignalDescription> measurements = {}) {
    return {
        type_id,
        section,
        category,
        name,
        description,
        role,
        std::move(ports),
        std::move(inputs),
        std::move(measurements),
    };
}

std::vector<ComponentRuntimeSignalDescription> reboiler_measurements() {
    std::vector<ComponentRuntimeSignalDescription> result;
    for(std::size_t i=0;i<devices::immersed_reboiler_output_ids.size();++i) {
        const bool variable=i==0 || i==1 || i==11 || i==12 || i==14 || i==15 || i==25 || i==26 || i==28;
        result.push_back(signal(devices::immersed_reboiler_output_ids[i],devices::immersed_reboiler_output_names[i],
            devices::immersed_reboiler_output_units[i],variable?SignalSource::equation_variable:SignalSource::engineering_control_measurement));
    }
    return result;
}

const std::vector<ModelComponentDescription>& descriptions() {
    static const std::vector<ModelComponentDescription> values{
        component(
            "pipe_segment_v1", Section::pipe_segments, "pipe_network",
            "管段", "表示具有管内容积、标高和工质热力状态的集中参数管段；编译后转换为求解器内部控制容积。",
            Role::pipe_segment),
        component(
            "network_flow_path_v1", Section::flow_paths, "pipe_network",
            "管段流动连接", "连接相邻管段或设备，并计算质量流量、压降和流动惯性。",
            Role::edge,
            {port("from", "入口", Domain::fluid, Direction::bidirectional),
             port("to", "出口", Domain::fluid, Direction::bidirectional)}),
        component(
            "network_heat_wall_v1", Section::heat_walls, "heat_transfer",
            "管壁传热", "表示所属管段的结构热容量及管内流体与管壁之间的传热。",
            Role::device_with_external_ports,
            {port("pipe_segment", "所属管段", Domain::thermal,
                  Direction::bidirectional)}),
        component(
            "boundary_port_v1", Section::boundary_ports, "boundary",
            "边界条件", "规定系统外部的流体状态或流量状态。",
            Role::boundary,
            {port("pipe_segment", "所接管段", Domain::fluid, Direction::attachment),
             port("flow_path", "规定流量接管", Domain::fluid,
                  Direction::attachment, Cardinality::zero_or_one)}),
        component(
            "actuated_regulating_valve_v1", Section::devices, "valve",
            "调节阀", "通过执行机构开度改变接管的局部流动阻力。",
            Role::flow_path_attachment,
            {port("flow_path", "所属接管", Domain::fluid,
                  Direction::attachment)},
            {signal("opening_command", "阀门开度指令", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("opening", "阀门实际开度", "1",
                    SignalSource::equation_variable, 0.0, 1.0)}),
        component(
            "check_valve_v1", Section::devices, "valve", "止回阀",
            "根据压差和反向流动状态自动开启或关闭。",
            Role::flow_path_attachment,
            {port("flow_path", "所属接管", Domain::fluid,
                  Direction::attachment)}),
        component("electric_motor_v1",Section::devices,"shaft","电动机",
            "理想电流调节驱动的直流等效电动机；转矩驱动外接轴系，计算耗电与铜耗，不重复计入轴系惯量。",Role::device,
            {port("shaft","机械轴",Domain::shaft,Direction::bidirectional)},
            {symmetric_parameter_limited_signal("torque_command_nm","电动机转矩指令","N*m","motor.maximum_torque_nm")}),
        component("resistive_generator_v1",Section::devices,"shaft","发电机",
            "直流等效发电机接纯电阻负载，计算电压、电流、发电功率与反作用转矩；惯量由外接轴系承担。",Role::device,
            {port("shaft","机械轴",Domain::shaft,Direction::bidirectional)},
            {generator_resistance_signal()}),
        component(
            "double_inertia_torsional_shaft_v1", Section::devices, "shaft",
            "双惯量轴系", "计算原动机端与负载端的转速和扭转动态。",
            Role::device,
            {port("driver_shaft", "驱动端轴", Domain::shaft,
                  Direction::bidirectional),
             port("load_shaft", "负载端轴", Domain::shaft,
                  Direction::bidirectional)},
            {symmetric_parameter_limited_signal(
                 "driving_torque_nm", "原动机侧驱动转矩", "N*m",
                 "shaft.maximum_torque_nm"),
             symmetric_parameter_limited_signal(
                 "load_torque_nm", "负载侧阻力矩", "N*m",
                 "shaft.maximum_torque_nm"),
             signal("brake_command", "机械抱闸指令", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("driver_speed_rpm", "原动机侧转速", "rpm",
                    SignalSource::engineering_alias),
             signal("load_speed_rpm", "负载侧转速", "rpm",
                    SignalSource::engineering_alias),
             signal("relative_angle_rad", "两端相对扭角", "rad",
                    SignalSource::equation_variable),
             signal("brake_locked_state", "严格零转速锁定状态", "1",
                    SignalSource::equation_variable, 0.0, 1.0)}),
        component(
            "immersed_reboiler_v1", Section::devices, "heat_transfer", "浸没式再沸器",
            "两个独立汽水回路通过具有热容的壁面换热，接触面积随液位变化。", Role::device,
            {port("hot_inlet","热侧蒸汽接管",Domain::fluid,Direction::bidirectional),
             port("hot_outlet","热侧凝水接管",Domain::fluid,Direction::bidirectional),
             port("cold_inlet","冷侧给水接管",Domain::fluid,Direction::bidirectional),
             port("cold_outlet","冷侧蒸汽接管",Domain::fluid,Direction::bidirectional)}, {},
            reboiler_measurements()),
        component(
            "two_phase_control_volume_v1", Section::devices, "fluid_volume",
            "两相控制容积", "水和水蒸气五方程网络使用的内部两相控制容积。",
            Role::device,
            {port("fluid_ports[]", "流体端口", Domain::fluid,
                  Direction::bidirectional, Cardinality::one_to_many),
             port("wall_thermal", "壁面传热", Domain::thermal,
                  Direction::bidirectional)},
            {signal("vapor_wall_heat_w", "汽相壁面换热量", "W",
                    SignalSource::equation_block_input, -1.0e9, 1.0e9),
             signal("liquid_wall_heat_w", "液相壁面换热量", "W",
                    SignalSource::equation_block_input, -1.0e9, 1.0e9)}),
        component(
            "single_phase_compressible_control_volume_v1", Section::devices,
            "compressible_fluid_volume", "可压缩工质管段",
            "单相气体或超临界工质管路使用的管段；编译后由内部集中参数控制容积求解。",
            Role::device,
            {port("fluid_ports[]", "可压缩工质端口", Domain::fluid,
                  Direction::bidirectional, Cardinality::one_to_many)},
            {signal("external_heat_w", "外部换热量", "W",
                    SignalSource::equation_block_input, -1.0e9, 1.0e9)},
            {signal("temperature_k", "工质温度", "K",
                    SignalSource::engineering_control_measurement, 0.0),
             signal("specific_enthalpy_j_kg", "工质比焓", "J/kg",
                    SignalSource::equation_variable)}),
        component(
            "electric_heater_v1", Section::devices, "heat_transfer",
            "电加热器", "将可调电功率经结构热容和传热过程传递给工质。",
            Role::device,
            {port("inlet", "工质入口", Domain::fluid, Direction::in),
             port("outlet", "工质出口", Domain::fluid, Direction::out),
             port("structure_thermal", "结构换热端", Domain::thermal, Direction::bidirectional)},
            {parameter_limited_signal(
                "electrical_power_w", "电加热功率", "W", 0.0,
                "electric_heater.rated_electrical_power_w")},
            {signal("temperature_k", "加热器出口工质温度", "K",
                    SignalSource::engineering_control_measurement, 0.0),
             signal("structure_temperature_k", "电加热器结构温度", "K",
                    SignalSource::equation_variable, 0.0)}),
        component(
            "single_phase_heat_receiver_v1",Section::devices,"heat_transfer","单相受热换热器",
            "由外部热端口经结构热容向单相工质传热，不包含电加热或独立热源。",Role::device,
            {port("inlet","工质入口",Domain::fluid,Direction::in),port("outlet","工质出口",Domain::fluid,Direction::out),
             port("structure_thermal","结构换热端",Domain::thermal,Direction::bidirectional)}, {},
            {signal("temperature_k","受热器出口工质温度","K",SignalSource::engineering_control_measurement),
             signal("structure_temperature_k","受热器结构温度","K",SignalSource::equation_variable)}),
        component(
            "surge_tank_v1", Section::devices, "vessel", "波动水箱",
            "利用液体容积和不凝气体空间缓冲流量与压力变化。",
            Role::device,
            {port("fluid_ports[]", "液体端口", Domain::fluid,
                  Direction::bidirectional, Cardinality::one_to_many)}, {},
            {signal("liquid_level_m", "液位", "m",
                    SignalSource::engineering_control_measurement),
             signal("cover_gas_pressure_pa", "不凝气体空间压力", "Pa",
                    SignalSource::engineering_control_measurement, 0.0),
             signal("liquid_enthalpy_j_kg", "液体比焓", "J/kg",
                    SignalSource::engineering_control_measurement),
             signal("liquid_temperature_k", "液体温度", "K",
                    SignalSource::engineering_control_measurement,
                    273.16, 650.0)}),
        component(
            "deaerator_v1", Section::devices, "vessel", "除氧器",
            "利用加热蒸汽与凝结水、疏水直接接触，实现混合加热并提供给水储存空间。",
            Role::device,
            {port("heating_steam_in", "加热蒸汽入口", Domain::fluid,
                  Direction::in),
             port("condensate_in", "凝结水入口", Domain::fluid,
                  Direction::in),
             port("drain_in", "疏水汇集入口", Domain::fluid,
                  Direction::in, Cardinality::one_to_many),
             port("feedwater_out", "给水出口", Domain::fluid,
                  Direction::out),
             port("vent_out", "排气出口", Domain::fluid,
                  Direction::out)},
            {},
            {signal("pressure_pa", "除氧器压力", "Pa",
                    SignalSource::equation_variable, 0.0),
             signal("liquid_level_m", "除氧器液位", "m",
                    SignalSource::equation_variable, 0.0),
             signal("liquid_level_fraction", "除氧器液位比例", "1",
                    SignalSource::engineering_control_measurement, 0.0, 1.0),
             signal("liquid_temperature_k", "除氧器水温", "K",
                    SignalSource::engineering_control_measurement,
                    273.16, 650.0),
             conditionally_available_signal(
                 signal("liquid_outlet_pressure_pa", "液相出口压力", "Pa",
                        SignalSource::equation_variable, 0.0),
                 "deaerator.liquid_outlet_elevation_m", "present"),
             conditionally_available_signal(
                 signal("hydrostatic_pressure_pa", "液柱静压增量", "Pa",
                        SignalSource::engineering_control_measurement, 0.0),
                 "deaerator.liquid_outlet_elevation_m", "present")}),
        component(
            "flash_tank_v1", Section::devices, "vessel", "疏水闪蒸箱",
            "接收高压疏水，在较低压力下形成闪蒸汽并分离饱和液体。",
            Role::device,
            {port("drain_in", "疏水汇集入口", Domain::fluid,
                  Direction::in, Cardinality::one_to_many),
             port("flash_steam_out", "闪蒸汽出口", Domain::fluid,
                  Direction::out),
             port("liquid_out", "低压疏水出口", Domain::fluid,
                  Direction::out)},
            {},
            {signal("pressure_pa", "闪蒸箱压力", "Pa",
                    SignalSource::equation_variable, 0.0),
             signal("liquid_level_m", "闪蒸箱液位", "m",
                    SignalSource::equation_variable, 0.0),
             signal("liquid_level_fraction", "闪蒸箱液位比例", "1",
                    SignalSource::engineering_control_measurement, 0.0, 1.0),
             signal("liquid_temperature_k", "闪蒸箱液体温度", "K",
                    SignalSource::engineering_control_measurement,
                    273.16, 650.0),
             conditionally_available_signal(
                 signal("liquid_outlet_pressure_pa", "液相出口压力", "Pa",
                        SignalSource::equation_variable, 0.0),
                 "flash_tank.liquid_outlet_elevation_m", "present"),
             conditionally_available_signal(
                 signal("hydrostatic_pressure_pa", "液柱静压增量", "Pa",
                        SignalSource::engineering_control_measurement, 0.0),
                 "flash_tank.liquid_outlet_elevation_m", "present")}),
        component(
            "thermal_capacitance_v1", Section::devices, "heat_transfer",
            "有限热容体", "表示只储存显热并通过热端口交换热量的固体热容。",
            Role::device,
            {port("thermal_ports[]", "热端口", Domain::thermal,
                  Direction::bidirectional, Cardinality::one_to_many)}),
        component(
            "reactor_point_kinetics_v1", Section::devices, "reactor",
            "点堆反应堆", "六组缓发中子、温度反馈和两节点热惯性；仅用于集总正常工况演示。",
            Role::device,
            {port("heat_output","堆芯结构换热端",Domain::thermal,Direction::bidirectional)},
            {signal("external_reactivity_pcm","外加反应性","pcm",SignalSource::equation_block_input)},
            {signal("fission_power_w","裂变功率","W",SignalSource::equation_variable),
             signal("thermal_power_w","总释热功率","W",SignalSource::equation_variable),
             signal("fuel_temperature_k","燃料平均温度","K",SignalSource::equation_variable),
             signal("structure_temperature_k","堆芯结构平均温度","K",SignalSource::equation_variable),
             signal("reactivity_pcm","总反应性","pcm",SignalSource::equation_variable)}),
        component(
            "heat_pipe_v1",Section::devices,"heat_transfer","热管束",
            "带蒸发段和冷凝段热容、等效轴向导热及给定输热上限的热态模型。",Role::device,
            {port("evaporator","蒸发段",Domain::thermal,Direction::bidirectional),port("condenser","冷凝段",Domain::thermal,Direction::bidirectional)},
            {signal("available_fraction","可用热管比例","1",SignalSource::equation_block_input,0.,1.)},
            {signal("evaporator_temperature_k","蒸发段平均温度","K",SignalSource::equation_variable),
             signal("condenser_temperature_k","冷凝段平均温度","K",SignalSource::equation_variable),
             signal("axial_heat_flow_w","热管束输热功率","W",SignalSource::equation_variable)}),
        component(
            "ideal_shaft_connection_v1", Section::connections, "shaft",
            "理想轴连接", "在两个旋转设备轴端之间传递转速和转矩。",
            Role::edge,
            {port("from", "主动端", Domain::shaft, Direction::bidirectional),
             port("to", "从动端", Domain::shaft, Direction::bidirectional)}),
        component(
            "two_phase_flow_connection_v1", Section::connections,
            "pipe_network", "两相流体连接",
            "连接水和水蒸气设备端口并计算两相流动。", Role::edge,
            {port("from", "入口", Domain::fluid, Direction::bidirectional),
             port("to", "出口", Domain::fluid, Direction::bidirectional)},
            {connection_regulating_valve_opening_signal()}),
        component(
            "single_phase_compressible_flow_connection_v1",
            Section::connections, "compressible_pipe_network",
            "可压缩流动连接", "连接气体或超临界工质设备端口并计算流动。",
            Role::edge,
            {port("from", "上游端口", Domain::fluid,
                  Direction::bidirectional),
             port("to", "下游端口", Domain::fluid,
                  Direction::bidirectional)},
            {connection_regulating_valve_opening_signal()}),
        component(
            "finite_thermal_connection_v1", Section::connections,
            "heat_transfer", "有限导热连接",
            "按有限热导在两个热端口之间传递热量。", Role::edge,
            {port("from", "热端一", Domain::thermal,
                  Direction::bidirectional),
             port("to", "热端二", Domain::thermal,
                  Direction::bidirectional)}),
        component(
            "steam_turbine_stage_group_v1", Section::connections,
            "turbomachinery", "汽轮机",
            "将蒸汽焓降转换为轴功，支持湿蒸汽入口和排汽。",
            Role::device_with_external_ports,
            {port("inlet", "蒸汽入口", Domain::fluid, Direction::in),
             port("outlet", "排汽出口", Domain::fluid, Direction::out),
             port("shaft", "输出轴", Domain::shaft, Direction::out)},
            {signal("admission_fraction", "进汽调节比例", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("mass_flow_kg_s", "蒸汽质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("transmitted_torque_nm", "输出转矩", "N*m",
                     SignalSource::equation_variable, 0.0)}),
        component(
            "moisture_separator_reheater_v1", Section::connections,
            "heat_transfer", "汽水分离再热器",
            "分离湿蒸汽中的液滴，并利用加热蒸汽提高主蒸汽温度。",
            Role::device_with_external_ports,
            {port("wet_steam_in", "湿蒸汽入口", Domain::fluid, Direction::in),
             port("reheated_steam_out", "再热蒸汽出口", Domain::fluid,
                  Direction::out),
             port("separator_drain_out", "分离水出口", Domain::fluid,
                  Direction::out),
             port("heating_steam_in", "加热蒸汽入口", Domain::fluid,
                  Direction::in),
             port("heating_drain_out", "加热蒸汽疏水出口", Domain::fluid,
                  Direction::out)},
            {},
            {signal("reheated_steam_temperature_k", "再热蒸汽温度", "K",
                    SignalSource::engineering_alias, 0.0),
             signal("reheated_steam_vapor_mass_fraction", "再热蒸汽干度",
                    "1", SignalSource::engineering_alias, 0.0, 1.0),
             signal("separated_drain_mass_flow_kg_s", "分离水流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("reheat_heat_transfer_w", "再热器换热量", "W",
                    SignalSource::engineering_alias, 0.0)}),
        component(
            "closed_feedwater_heater_v1", Section::connections,
            "heat_transfer", "闭式给水加热器",
            "利用汽轮机抽汽凝结放热，在互不混合的条件下加热给水。",
            Role::device_with_external_ports,
            {port("extraction_steam_in", "抽汽入口", Domain::fluid,
                  Direction::in),
             port("drain_out", "疏水出口", Domain::fluid,
                  Direction::out),
             port("feedwater_in", "给水入口", Domain::fluid,
                  Direction::in),
             port("feedwater_out", "给水出口", Domain::fluid,
                  Direction::out)},
            {conditionally_available_signal(
                signal("drain_valve_opening_command", "疏水阀开度指令",
                       "1", SignalSource::equation_block_input, 0.0, 1.0),
                "model_variant", "dynamic_shell")},
            {signal("feedwater_outlet_temperature_k", "给水出口温度", "K",
                    SignalSource::engineering_alias, 0.0),
             signal("heat_transfer_w", "换热量", "W",
                    SignalSource::engineering_alias, 0.0),
             signal("extraction_steam_mass_flow_kg_s", "抽汽流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("drain_mass_flow_kg_s", "疏水流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             conditionally_available_signal(
                 signal("drain_liquid_level_fraction", "疏水液位比例", "1",
                        SignalSource::engineering_control_measurement,
                        0.0, 1.0),
                 "model_variant", "dynamic_shell"),
             conditionally_available_signal(
                 signal("shell_pressure_pa", "壳侧压力", "Pa",
                        SignalSource::equation_variable, 0.0),
                 "model_variant", "dynamic_shell")}),
        component(
            "centrifugal_pump_v1", Section::connections, "turbomachinery",
            "离心泵", "根据泵特性和轴转速提高液体压力。",
            Role::device_with_external_ports,
            {port("inlet", "泵入口", Domain::fluid, Direction::in),
             port("outlet", "泵出口", Domain::fluid, Direction::out),
             port("shaft", "驱动轴", Domain::shaft, Direction::in)}, {},
            {signal("mass_flow_kg_s", "泵质量流量", "kg/s",
                    SignalSource::equation_variable),
             signal("transmitted_torque_nm", "泵轴转矩", "N*m",
                    SignalSource::equation_variable)}),
        component(
            "compressible_gas_compressor_v1", Section::connections,
            "turbomachinery", "压气机",
            "根据压气机特性图提高单相可压缩工质压力。",
            Role::device_with_external_ports,
            {port("inlet", "气体入口", Domain::fluid, Direction::in),
             port("outlet", "气体出口", Domain::fluid, Direction::out),
             port("shaft", "驱动轴", Domain::shaft, Direction::in)}, {},
            {signal("mass_flow_kg_s", "压气机质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("transmitted_torque_nm", "压气机轴转矩", "N*m",
                    SignalSource::equation_variable, 0.0),
             signal("compressor_pressure_ratio", "压气机压比", "1",
                    SignalSource::engineering_control_measurement, 1.0),
             signal("shaft_power_w", "压气机轴耗功", "W",
                    SignalSource::engineering_control_measurement, 0.0)}),
        component(
            "compressible_gas_turbine_v1", Section::connections,
            "turbomachinery", "透平",
            "根据透平特性图将单相可压缩工质膨胀功传递给轴系。",
            Role::device_with_external_ports,
            {port("inlet", "气体入口", Domain::fluid, Direction::in),
             port("outlet", "气体出口", Domain::fluid, Direction::out),
             port("shaft", "输出轴", Domain::shaft, Direction::out)}, {},
            {signal("mass_flow_kg_s", "透平质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("transmitted_torque_nm", "透平输出扭矩", "N*m",
                    SignalSource::equation_variable, 0.0),
             bounded_signal("turbine_pressure_ratio", "透平出口入口压力比",
                            "1", SignalSource::engineering_control_measurement,
                            0.0, 1.0),
             signal("shaft_power_w", "透平轴功率", "W",
                    SignalSource::engineering_control_measurement, 0.0)}),
        component(
            "two_stream_heat_exchanger_v1", Section::connections,
            "heat_exchanger", "两流体换热器",
            "在两个水和水蒸气流路之间计算分段传热、壁面蓄热和压降。",
            Role::device_with_external_ports,
            {port("hot_inlet", "热侧入口", Domain::fluid, Direction::in),
             port("hot_outlet", "热侧出口", Domain::fluid, Direction::out),
             port("cold_inlet", "冷侧入口", Domain::fluid, Direction::in),
             port("cold_outlet", "冷侧出口", Domain::fluid, Direction::out)}),
        component(
            "drain_cooler_v1", Section::connections,
            "heat_exchanger", "疏水冷却器",
            "利用上一级热疏水加热凝结水，并计算分段传热、壁面蓄热和两侧压降。",
            Role::device_with_external_ports,
            {port("hot_inlet", "疏水入口", Domain::fluid, Direction::in),
             port("hot_outlet", "疏水出口", Domain::fluid, Direction::out),
             port("cold_inlet", "凝结水入口", Domain::fluid, Direction::in),
             port("cold_outlet", "凝结水出口", Domain::fluid,
                  Direction::out)}),
        component(
            "multi_medium_heat_exchanger_v1", Section::connections,
            "heat_exchanger", "多工质换热器",
            "在不同单相工质流路之间计算分段传热、壁面蓄热和压降。",
            Role::device_with_external_ports,
            {port("hot_inlet", "热侧入口", Domain::fluid, Direction::in),
             port("hot_outlet", "热侧出口", Domain::fluid, Direction::out),
             port("cold_inlet", "冷侧入口", Domain::fluid, Direction::in),
             port("cold_outlet", "冷侧出口", Domain::fluid, Direction::out)}),
        component(
            "shell_and_tube_surface_condenser_v1", Section::connections,
            "heat_exchanger", "管壳式冷凝器",
            "计算壳侧蒸汽凝结、热井液位、管壁蓄热和冷却水流动。",
            Role::device_with_external_ports,
            {port("exhaust_steam_in", "蒸汽入口", Domain::fluid, Direction::in),
             port("condensate_out", "凝结水出口", Domain::fluid,
                  Direction::out),
             port("cooling_water_in", "冷却水入口", Domain::fluid,
                  Direction::in),
             port("cooling_water_out", "冷却水出口", Domain::fluid,
                  Direction::out),
             port("noncondensable_gas_out", "不凝气体抽出口",
                  Domain::fluid, Direction::out),
             port("air_ejector_condensate_in", "抽气器凝水入口",
                  Domain::fluid, Direction::in)},
            {conditionally_available_signal(
                 parameter_limited_signal(
                     "noncondensable_ingress_mass_flow_kg_s",
                     "不凝气体漏入质量流量", "kg/s", 0.0,
                     "noncondensable_gas.maximum_ingress_mass_flow_kg_s"),
                 "noncondensable_gas.model", "lumped_dry_air"),
             conditionally_available_signal(
                 parameter_limited_signal(
                     "noncondensable_extraction_mass_flow_kg_s",
                     "规定抽气质量流量", "kg/s", 0.0,
                     "noncondensable_gas.maximum_extraction_mass_flow_kg_s"),
                 "noncondensable_gas.air_removal_mode",
                 "fixed_mass_flow")},
            {signal("hotwell_level_m", "热井液位", "m",
                    SignalSource::engineering_control_measurement),
             signal("shell_pressure_pa", "壳侧总压力", "Pa",
                    SignalSource::engineering_control_measurement, 0.0),
             conditionally_available_signal(
                 signal("steam_partial_pressure_pa", "蒸汽分压力", "Pa",
                        SignalSource::equation_variable, 0.0),
                 "noncondensable_gas.model", "lumped_dry_air"),
             conditionally_available_signal(
                 signal("noncondensable_partial_pressure_pa",
                        "不凝气体分压力", "Pa",
                        SignalSource::engineering_control_measurement, 0.0),
                 "noncondensable_gas.model", "lumped_dry_air")}),
        component(
            "steam_jet_air_ejector_v1", Section::connections,
            "vacuum_equipment", "蒸汽喷射式抽气器",
            "利用工作蒸汽从冷凝器不凝气体空间抽出空气并维持真空。",
            Role::device_with_external_ports,
            {port("suction", "抽气入口", Domain::fluid, Direction::in),
             port("motive_steam_in", "工作蒸汽入口", Domain::fluid,
                  Direction::in),
             port("condensate_return", "凝水出口", Domain::fluid,
                  Direction::out)},
            {signal("running_command", "投运状态", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("noncondensable_extraction_mass_flow_kg_s",
                    "不凝气体抽出质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0)}),
        component(
            "liquid_ring_vacuum_pump_v1", Section::connections,
            "vacuum_equipment", "液环真空泵",
            "利用液环真空泵从冷凝器不凝气体空间抽气，并计算耗电和密封水需求。",
            Role::device_with_external_ports,
            {port("suction", "抽气入口", Domain::fluid, Direction::in)},
            {signal("running_command", "运行指令", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("noncondensable_extraction_mass_flow_kg_s",
                    "不凝气体抽出质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0)}),
        component(
            "pwr_u_tube_natural_circulation_steam_generator_v1",
            Section::connections, "steam_generator",
            "U形管自然循环蒸汽发生器",
            "计算一次侧换热、二次侧自然循环、汽水分离、水位和排污。",
            Role::device_with_external_ports,
            {port("primary_in", "一次侧入口", Domain::fluid, Direction::in),
             port("primary_out", "一次侧出口", Domain::fluid, Direction::out),
             port("feedwater_in", "给水入口", Domain::fluid, Direction::in),
             port("steam_out", "蒸汽出口", Domain::fluid, Direction::out),
             port("blowdown_out", "排污出口", Domain::fluid,
                  Direction::out)},
            {parameter_limited_signal(
                "blowdown_mass_flow_setpoint_kg_s", "排污质量流量设定值",
                "kg/s", 0.0, "maximum_blowdown_mass_flow_kg_s"),
             signal("feedwater_isolated", "给水隔离（0 通、1 断）", "1",
                    SignalSource::equation_block_input, 0.0, 1.0)},
            {signal("true_level_m", "实际水位", "m",
                    SignalSource::engineering_control_measurement),
             signal("indicated_level_m", "指示水位", "m",
                    SignalSource::engineering_control_measurement),
             signal("feedwater_mass_flow_kg_s", "给水质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0),
             signal("steam_mass_flow_kg_s", "蒸汽质量流量", "kg/s",
                    SignalSource::equation_variable, 0.0)}),
        component(
            "once_through_steam_generator_v1", Section::connections,
            "steam_generator", "直流蒸汽发生器",
            "计算一次侧换热及二次侧从给水到蒸汽的分段流动和相变。",
            Role::device_with_external_ports,
            {port("primary_in", "一次侧入口", Domain::fluid, Direction::in),
             port("primary_out", "一次侧出口", Domain::fluid, Direction::out),
             port("feedwater_in", "二次侧给水入口", Domain::fluid,
                  Direction::in),
             port("steam_out", "二次侧蒸汽出口", Domain::fluid,
                  Direction::out)}, {},
            {signal("steam_outlet_temperature_k", "蒸汽出口温度", "K",
                    SignalSource::engineering_control_measurement,
                    273.15, 1073.15),
             signal("steam_outlet_vapor_mass_fraction",
                    "蒸汽出口汽相质量份额", "1",
                    SignalSource::engineering_control_measurement, 0.0, 1.0),
             signal("feedwater_mass_flow_kg_s", "给水质量流量", "kg/s",
                    SignalSource::engineering_control_measurement, 0.0),
             signal("steam_mass_flow_kg_s", "蒸汽质量流量", "kg/s",
                    SignalSource::engineering_control_measurement, 0.0)}),
    };
    return values;
}

}  // namespace

std::span<const ModelComponentDescription>
model_component_descriptions() noexcept {
    return descriptions();
}

const ModelComponentDescription* find_model_component_description(
    const std::string_view type_id) noexcept {
    const auto& values = descriptions();
    const auto found = std::find_if(
        values.begin(), values.end(),
        [type_id](const ModelComponentDescription& value) {
            return value.type_id == type_id;
        });
    return found == values.end() ? nullptr : &*found;
}

}  // namespace pts::model
