#include "pts/model/document_io.hpp"

#include <fstream>

namespace pts::model {

nlohmann::json read_json_document(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw DocumentError("cannot open JSON document: " + path.string());
    }
    try {
        nlohmann::json document;
        input >> document;
        return document;
    } catch (const nlohmann::json::exception& error) {
        throw DocumentError(
            "invalid strict-JSON document '" + path.string() +
            "': " + error.what());
    }
}

}  // namespace pts::model
