#pragma once
#include "pts/devices/reactor_point_kinetics.hpp"
#include "pts/devices/heat_pipe.hpp"
#include <nlohmann/json.hpp>

namespace pts::model {
[[nodiscard]] devices::ReactorPointKineticsBlockParameters parse_reactor_point_kinetics_source(const nlohmann::json& source);
[[nodiscard]] devices::HeatPipeBlockParameters parse_heat_pipe_source(const nlohmann::json& source);
[[nodiscard]] nlohmann::json reactor_point_kinetics_source(const devices::ReactorPointKineticsBlockParameters& parameters);
[[nodiscard]] nlohmann::json heat_pipe_source(const devices::HeatPipeBlockParameters& parameters);
// Unspecified inventories default to equilibrium at the explicitly supplied
// fission power. Algebraic states are derived unless explicitly serialized.
[[nodiscard]] std::vector<double> reactor_heat_pipe_initial_values(
    const solver::EquationBlockDefinition& definition,const nlohmann::json& state);
} // namespace pts::model
