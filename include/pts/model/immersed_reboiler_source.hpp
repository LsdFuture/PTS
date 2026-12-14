#pragma once
#include "pts/devices/immersed_reboiler.hpp"
#include <nlohmann/json.hpp>

namespace pts::model {
// The geometry codec is shared by source compilation and typed IR loading.
// Property instances are resolved by the compiler, never supplied as JSON.
[[nodiscard]] devices::ImmersedReboilerParameters parse_immersed_reboiler_source(
    const nlohmann::json& configuration, const physics::PhaseChangeParameters& phase_change,
    const physics::InterfacialHeatParameters& interfacial_heat);
[[nodiscard]] nlohmann::json immersed_reboiler_source(const devices::ImmersedReboilerParameters& parameters);
}
