#include "pts/model/immersed_reboiler_source.hpp"
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace pts::model {
namespace {
using Json=nlohmann::json;
void fields(const Json& value, std::initializer_list<std::string_view> allowed, const std::string& path) {
    if(!value.is_object()) throw std::invalid_argument(path+" must be an object");
    const std::unordered_set<std::string_view> names(allowed);
    for(const auto& [key,item]:value.items()) {
        static_cast<void>(item);
        if(!names.contains(key)) throw std::invalid_argument(path+" has unsupported field: "+key);
    }
}
double number(const Json& value, const char* name, const std::string& path) {
    if(!value.contains(name)||!value.at(name).is_number()||!std::isfinite(value.at(name).get<double>()))
        throw std::invalid_argument(path+"."+name+" must be a finite number");
    return value.at(name).get<double>();
}
devices::ReboilerNozzle nozzle(const Json& value, const std::string& path) {
    fields(value,{"center_height_m","diameter_m"},path);
    return {number(value,"center_height_m",path),number(value,"diameter_m",path)};
}
Json nozzle_source(const devices::ReboilerNozzle& value) {
    return {{"center_height_m",value.center_height_m},{"diameter_m",value.diameter_m}};
}
Json side_source(const devices::ImmersedReboilerSideParameters& side) {
    return {{"fluid_system",side.fluid_system_id},{"volume_m3",side.volume_m3},
        {"elevation_m",side.elevation_m},{"height_m",side.height_m},
        {"inlet",nozzle_source(side.inlet)},{"outlet",nozzle_source(side.outlet)},
        {"lower_heat_transfer_height_m",side.lower_heat_transfer_height_m},
        {"upper_heat_transfer_height_m",side.upper_heat_transfer_height_m},
        {"vapor_conductance_w_k",side.vapor_conductance_w_k},
        {"liquid_conductance_w_k",side.liquid_conductance_w_k}};
}
}
devices::ImmersedReboilerParameters parse_immersed_reboiler_source(const Json& config,
    const physics::PhaseChangeParameters& phase_change, const physics::InterfacialHeatParameters& interfacial_heat) {
    fields(config,{"hot","cold","wall_heat_capacity_j_k","minimum_wall_temperature_k",
        "maximum_wall_temperature_k","nominal_wall_temperature_k","maximum_heat_flow_w"},"reboiler");
    const auto side=[&](const char* name) {
        const std::string path=std::string("reboiler.")+name;
        const auto& value=config.at(name);
        fields(value,{"fluid_system","volume_m3","elevation_m","height_m","inlet","outlet",
            "lower_heat_transfer_height_m","upper_heat_transfer_height_m","vapor_conductance_w_k","liquid_conductance_w_k"},path);
        if(!value.contains("fluid_system")||!value.at("fluid_system").is_string()||value.at("fluid_system").get<std::string>().empty())
            throw std::invalid_argument(path+".fluid_system must name a water/steam fluid system");
        return devices::ImmersedReboilerSideParameters{
            .volume_m3=number(value,"volume_m3",path),.elevation_m=number(value,"elevation_m",path),
            .height_m=number(value,"height_m",path),.inlet=nozzle(value.at("inlet"),path+".inlet"),
            .outlet=nozzle(value.at("outlet"),path+".outlet"),
            .lower_heat_transfer_height_m=number(value,"lower_heat_transfer_height_m",path),
            .upper_heat_transfer_height_m=number(value,"upper_heat_transfer_height_m",path),
            .vapor_conductance_w_k=number(value,"vapor_conductance_w_k",path),
            .liquid_conductance_w_k=number(value,"liquid_conductance_w_k",path),
            .phase_change=phase_change,.interfacial_heat=interfacial_heat,
            .fluid_system_id=value.at("fluid_system").get<std::string>()};
    };
    return {.hot=side("hot"),.cold=side("cold"),
        .wall_heat_capacity_j_k=number(config,"wall_heat_capacity_j_k","reboiler"),
        .minimum_wall_temperature_k=number(config,"minimum_wall_temperature_k","reboiler"),
        .maximum_wall_temperature_k=number(config,"maximum_wall_temperature_k","reboiler"),
        .nominal_wall_temperature_k=number(config,"nominal_wall_temperature_k","reboiler"),
        .maximum_heat_flow_w=number(config,"maximum_heat_flow_w","reboiler")};
}
Json immersed_reboiler_source(const devices::ImmersedReboilerParameters& p) {
    return {{"hot",side_source(p.hot)},{"cold",side_source(p.cold)},
        {"wall_heat_capacity_j_k",p.wall_heat_capacity_j_k},{"minimum_wall_temperature_k",p.minimum_wall_temperature_k},
        {"maximum_wall_temperature_k",p.maximum_wall_temperature_k},{"nominal_wall_temperature_k",p.nominal_wall_temperature_k},
        {"maximum_heat_flow_w",p.maximum_heat_flow_w}};
}
}
