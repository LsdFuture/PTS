#pragma once

#include "pts/runtime/runtime_program.hpp"

namespace pts::runtime {

// Compiles a schema-v2 scenario into the fixed-index runtime representation.
// This entry point belongs to the preprocessing path: it may parse JSON,
// resolve references, allocate storage, and evaluate initial engineering
// states. The returned program is then used by the allocation-free periodic
// execution path declared in runtime_program.hpp.
[[nodiscard]] CompiledRuntimeProgram compile_runtime_program(
    const model::CompiledNetwork& network,
    const nlohmann::json& scenario_document);

}  // namespace pts::runtime
