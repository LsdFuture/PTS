#pragma once

#include <nlohmann/json.hpp>

namespace pts::model {

// Runs a stateless multi-error structure/reference preflight followed by the
// production compiler validation path, without producing a model package. The
// returned report is stable, machine-readable input for a graphical editor and
// for command-line preflight checks.
[[nodiscard]] nlohmann::json make_model_source_validation_report(
    const nlohmann::json& model_document,
    const nlohmann::json& initial_condition_document);

}  // namespace pts::model
