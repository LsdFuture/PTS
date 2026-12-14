#pragma once

#include <nlohmann/json.hpp>

namespace pts::model {

// Returns the machine-readable modeling contract shared by the command-line,
// PTS Studio and web workflows. Common identity, port and runtime-signal data
// comes from component_description.hpp; this catalog adds static parameters,
// initial-state fields and creation rules. Availability is explicit:
// entries marked `available` can be compiled now, while `contract_only`
// reserves cross-module vocabulary without pretending that a solver model is
// already implemented.
[[nodiscard]] nlohmann::json make_model_component_catalog();

}  // namespace pts::model
