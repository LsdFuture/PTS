#pragma once

#include <filesystem>
#include <stdexcept>

#include <nlohmann/json.hpp>

namespace pts::model {

class DocumentError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Reads one strict-JSON engineering document.  YAML-named source files in PTS
// deliberately use the strict JSON subset, so production workflows share this
// small input primitive without depending on the frozen-case verifier.
[[nodiscard]] nlohmann::json read_json_document(
    const std::filesystem::path& path);

}  // namespace pts::model
