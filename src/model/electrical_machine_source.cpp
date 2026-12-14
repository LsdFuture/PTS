#include "pts/model/electrical_machine_source.hpp"
#include <cmath>
#include <stdexcept>
namespace pts::model {
namespace { constexpr double rpm_per_rad_s=60./(2.*3.14159265358979323846); }
nlohmann::json electrical_machine_source(const devices::ElectricalMachineParameters& p) {
    nlohmann::json j={{"emf_constant_v_s_rad",p.emf_constant_v_s_rad},{"internal_resistance_ohm",p.internal_resistance_ohm},
        {"maximum_speed_rpm",p.maximum_speed_rad_s*rpm_per_rad_s},{"nominal_speed_rpm",p.nominal_speed_rad_s*rpm_per_rad_s},
        {"maximum_torque_nm",p.maximum_torque_nm}};
    if(p.kind==devices::ElectricalMachineKind::motor) j["default_torque_nm"]=p.default_torque_nm;
    else { j["load_resistance_ohm"]=p.load_resistance_ohm; j["minimum_load_resistance_ohm"]=p.minimum_load_resistance_ohm;
        j["maximum_load_resistance_ohm"]=p.maximum_load_resistance_ohm; }
    return j;
}
devices::ElectricalMachineParameters parse_electrical_machine_source(const nlohmann::json& j,devices::ElectricalMachineKind kind) {
    devices::ElectricalMachineParameters p; p.kind=kind;
    const auto shape=electrical_machine_source(p);
    if(!j.is_object()) throw std::invalid_argument("electrical machine parameters must be an object");
    for(auto it=j.begin();it!=j.end();++it) if(!shape.contains(it.key())) throw std::invalid_argument("unknown electrical machine field: "+it.key());
    for(auto it=shape.begin();it!=shape.end();++it)
        if(!j.contains(it.key()) || !j.at(it.key()).is_number() || !std::isfinite(j.at(it.key()).get<double>()))
            throw std::invalid_argument("missing or invalid electrical machine field: "+it.key());
    p.emf_constant_v_s_rad=j.at("emf_constant_v_s_rad");p.internal_resistance_ohm=j.at("internal_resistance_ohm");
    p.maximum_speed_rad_s=j.at("maximum_speed_rpm").get<double>()/rpm_per_rad_s;
    p.nominal_speed_rad_s=j.at("nominal_speed_rpm").get<double>()/rpm_per_rad_s;
    p.maximum_torque_nm=j.at("maximum_torque_nm");
    if(kind==devices::ElectricalMachineKind::motor) p.default_torque_nm=j.at("default_torque_nm");
    else {p.load_resistance_ohm=j.at("load_resistance_ohm");p.minimum_load_resistance_ohm=j.at("minimum_load_resistance_ohm");
        p.maximum_load_resistance_ohm=j.at("maximum_load_resistance_ohm");}
    devices::validate_electrical_machine_parameters(p);return p;
}
}
