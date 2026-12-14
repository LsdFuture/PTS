#pragma once

#include "pts/model/minimal_compiler.hpp"

#include <nlohmann/json.hpp>

namespace pts::model::detail {

// Builds executable equation blocks and property-backend instances from a
// normalized, schema-versioned model document. Source-authoring normalization
// belongs to compile_minimal_network(); FlatBuffers IR loading calls this
// factory directly so runtime package loading does not re-enter that source
// compiler entry point.
[[nodiscard]] CompiledNetwork materialize_normalized_network(
    nlohmann::json normalized_model_document,
    const nlohmann::json& normalized_initial_condition_document);

}  // namespace pts::model::detail
