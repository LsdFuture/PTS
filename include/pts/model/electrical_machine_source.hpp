#pragma once
#include "pts/devices/electrical_machine.hpp"
#include <nlohmann/json.hpp>
namespace pts::model {
[[nodiscard]] nlohmann::json electrical_machine_source(const devices::ElectricalMachineParameters& parameters);
[[nodiscard]] devices::ElectricalMachineParameters parse_electrical_machine_source(
    const nlohmann::json& source,devices::ElectricalMachineKind kind);
}
