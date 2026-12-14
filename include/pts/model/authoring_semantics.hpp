#pragma once

#include <nlohmann/json.hpp>

#include <stdexcept>
#include <string>

namespace pts::model {

class ModelAuthoringError final : public std::runtime_error {
public:
    explicit ModelAuthoringError(std::string message);
};

// Resolves the preferred engineering authoring form into the explicit
// equation-component form consumed by the compiler. Existing documents that
// already contain `type` remain unchanged. Resolution is performed once at
// compile time; it never changes the equation set during a transient.
[[nodiscard]] nlohmann::json normalize_model_authoring_document(
    const nlohmann::json& model_document);

}  // namespace pts::model
