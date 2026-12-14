#pragma once

#include "pts/model/minimal_compiler.hpp"

#include <nlohmann/json.hpp>

namespace pts::runtime {

struct PreparedOperatorControls {
    nlohmann::json scenario_document;
    nlohmann::json catalog;
};

// Adds operator-facing input latches without changing model topology. Existing
// PI controllers become automatic/manual templates; existing device commands
// remain manual templates; engineering boundary programs gain optional manual
// overrides. The returned scenario is compiled by the normal runtime program.
[[nodiscard]] PreparedOperatorControls prepare_operator_controls(
    const model::CompiledNetwork& network,
    const nlohmann::json& scenario_document);

}  // namespace pts::runtime
