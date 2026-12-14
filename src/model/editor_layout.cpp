#include "pts/model/editor_layout.hpp"

#include "pts/model/authoring_semantics.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#ifdef _WIN32
#include <Windows.h>
#endif

namespace pts::model {
namespace {

using Json = nlohmann::json;

struct ModelReferenceIndex {
    std::unordered_set<std::string> object_refs;
    std::unordered_set<std::string> route_refs;
};

std::uint32_t require_schema_version(const Json& document) {
    if (!document.is_object()) {
        throw std::invalid_argument(
            "editor layout document must be a JSON object");
    }
    if (!document.contains("schema_version") ||
        !document.at("schema_version").is_number_integer()) {
        throw std::invalid_argument(
            "editor layout schema_version must be an integer");
    }
    const auto version = document.at("schema_version").get<std::int64_t>();
    if (version < 0 ||
        version > static_cast<std::int64_t>(
                      current_editor_layout_schema_version)) {
        throw std::invalid_argument(
            "unsupported editor layout schema_version: " +
            std::to_string(version));
    }
    return static_cast<std::uint32_t>(version);
}

std::filesystem::path temporary_layout_path(
    const std::filesystem::path& target) {
    static std::atomic<std::uint64_t> sequence{0U};
    const auto tick = std::chrono::steady_clock::now()
                          .time_since_epoch()
                          .count();
    std::filesystem::path result = target;
    result += ".tmp-" + std::to_string(tick) + "-" +
        std::to_string(sequence.fetch_add(1U, std::memory_order_relaxed));
    return result;
}

void replace_file_from_temporary(
    const std::filesystem::path& temporary,
    const std::filesystem::path& target) {
#ifdef _WIN32
    if (!MoveFileExW(
            temporary.c_str(),
            target.c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        throw std::system_error(
            static_cast<int>(GetLastError()),
            std::system_category(),
            "failed to replace editor layout file");
    }
#else
    std::error_code error;
    std::filesystem::rename(temporary, target, error);
    if (error) {
        std::filesystem::remove(target, error);
        error.clear();
        std::filesystem::rename(temporary, target, error);
    }
    if (error) {
        throw std::filesystem::filesystem_error(
            "failed to replace editor layout file", temporary, target, error);
    }
#endif
}

void add_diagnostic(
    Json& diagnostics,
    const std::string_view code,
    const std::string& path,
    const std::string& message) {
    diagnostics.push_back({
        {"severity", "error"},
        {"code", code},
        {"path", path},
        {"message", message},
    });
}

bool require_object(
    const Json& value,
    const std::string& path,
    Json& diagnostics) {
    if (value.is_object()) {
        return true;
    }
    add_diagnostic(
        diagnostics, "TYPE_MISMATCH", path, path + " must be an object");
    return false;
}

void validate_only_fields(
    const Json& value,
    const std::initializer_list<std::string_view> allowed,
    const std::string& path,
    Json& diagnostics) {
    if (!value.is_object()) {
        return;
    }
    std::unordered_set<std::string_view> allowed_set(allowed);
    for (const auto& [key, ignored] : value.items()) {
        static_cast<void>(ignored);
        if (!allowed_set.contains(key)) {
            add_diagnostic(
                diagnostics,
                "UNEXPECTED_PROPERTY",
                path + "." + key,
                path + " has an unexpected property: " + key);
        }
    }
}

const Json* required_field(
    const Json& object,
    const std::string_view key,
    const std::string& path,
    Json& diagnostics) {
    if (!object.is_object() || !object.contains(key)) {
        add_diagnostic(
            diagnostics,
            "MISSING_REQUIRED_PROPERTY",
            path + "." + std::string(key),
            path + " is missing required property: " + std::string(key));
        return nullptr;
    }
    return &object.at(key);
}

const std::string* required_string(
    const Json& object,
    const std::string_view key,
    const std::string& path,
    Json& diagnostics) {
    const Json* value = required_field(object, key, path, diagnostics);
    if (value == nullptr) {
        return nullptr;
    }
    if (!value->is_string() || value->get_ref<const std::string&>().empty()) {
        add_diagnostic(
            diagnostics,
            "TYPE_MISMATCH",
            path + "." + std::string(key),
            path + "." + std::string(key) + " must be a non-empty string");
        return nullptr;
    }
    return &value->get_ref<const std::string&>();
}

bool required_finite_number(
    const Json& object,
    const std::string_view key,
    const std::string& path,
    Json& diagnostics,
    double& result) {
    const Json* value = required_field(object, key, path, diagnostics);
    if (value == nullptr) {
        return false;
    }
    if (!value->is_number()) {
        add_diagnostic(
            diagnostics,
            "TYPE_MISMATCH",
            path + "." + std::string(key),
            path + "." + std::string(key) + " must be a number");
        return false;
    }
    result = value->get<double>();
    if (!std::isfinite(result)) {
        add_diagnostic(
            diagnostics,
            "VALUE_OUT_OF_RANGE",
            path + "." + std::string(key),
            path + "." + std::string(key) + " must be finite");
        return false;
    }
    return true;
}

bool is_route_connection_type(const std::string_view type) {
    return type == "ideal_shaft_connection_v1" ||
        type == "two_phase_flow_connection_v1" ||
        type == "single_phase_compressible_flow_connection_v1" ||
        type == "finite_thermal_connection_v1";
}

std::string endpoint_object_reference(
    const std::string_view field,
    const Json& value) {
    if (field == "pipe_segment" && value.is_string() &&
        !value.get_ref<const std::string&>().empty()) {
        return "pipe_segments/" + value.get_ref<const std::string&>();
    }
    if (!value.is_object()) {
        return {};
    }
    for (const std::string_view key : {"pipe_segment", "device"}) {
        if (value.contains(key) && value.at(key).is_string() &&
            !value.at(key).get_ref<const std::string&>().empty()) {
            return std::string(key == "pipe_segment" ? "pipe_segments/" : "devices/") +
                value.at(key).get_ref<const std::string&>();
        }
    }
    return {};
}

void index_inferred_endpoint_routes(
    const Json& model,
    const std::string_view section,
    ModelReferenceIndex& index) {
    if (!model.contains(section) || !model.at(section).is_array()) {
        return;
    }
    for (const Json& item : model.at(section)) {
        if (!item.is_object() || !item.contains("id") ||
            !item.at("id").is_string() ||
            item.at("id").get_ref<const std::string&>().empty()) {
            continue;
        }
        const std::string owner_reference = std::string(section) + "/" +
            item.at("id").get_ref<const std::string&>();
        if (!index.object_refs.contains(owner_reference)) {
            continue;
        }
        for (const auto& [field, value] : item.items()) {
            if (field == "id" || field == "type") {
                continue;
            }
            const std::string target = endpoint_object_reference(field, value);
            if (!target.empty() && index.object_refs.contains(target)) {
                index.route_refs.insert(owner_reference + "#" + field);
            }
        }
    }
}

void index_section(
    const Json& model,
    const std::string_view section,
    const bool route,
    ModelReferenceIndex& index,
    Json& diagnostics) {
    if (!model.contains(section)) {
        return;
    }
    const Json& values = model.at(section);
    if (!values.is_array()) {
        add_diagnostic(
            diagnostics,
            "MODEL_DOCUMENT_ERROR",
            "model." + std::string(section),
            "model." + std::string(section) + " must be an array");
        return;
    }
    for (std::size_t item = 0; item < values.size(); ++item) {
        const Json& value = values[item];
        if (!value.is_object() || !value.contains("id") ||
            !value.at("id").is_string() ||
            value.at("id").get_ref<const std::string&>().empty()) {
            add_diagnostic(
                diagnostics,
                "MODEL_DOCUMENT_ERROR",
                "model." + std::string(section) + "[" +
                    std::to_string(item) + "]",
                "model object has no valid id");
            continue;
        }
        const std::string reference = std::string(section) + "/" +
            value.at("id").get_ref<const std::string&>();
        (route ? index.route_refs : index.object_refs).insert(reference);
    }
}

ModelReferenceIndex make_reference_index(
    const Json& model,
    Json& diagnostics) {
    Json normalized_model;
    try {
        normalized_model = normalize_model_authoring_document(model);
    } catch (const ModelAuthoringError& error) {
        add_diagnostic(
            diagnostics, "MODEL_DOCUMENT_ERROR", "model", error.what());
        return {};
    }
    ModelReferenceIndex result;
    index_section(normalized_model, "pipe_segments", false, result, diagnostics);
    index_section(normalized_model, "heat_walls", false, result, diagnostics);
    index_section(normalized_model, "boundary_ports", false, result, diagnostics);
    index_section(normalized_model, "devices", false, result, diagnostics);
    index_section(normalized_model, "flow_paths", true, result, diagnostics);

    if (normalized_model.contains("connections")) {
        const Json& connections = normalized_model.at("connections");
        if (!connections.is_array()) {
            add_diagnostic(
                diagnostics,
                "MODEL_DOCUMENT_ERROR",
                "model.connections",
                "model.connections must be an array");
        } else {
            for (std::size_t item = 0; item < connections.size(); ++item) {
                const Json& connection = connections[item];
                if (!connection.is_object() || !connection.contains("id") ||
                    !connection.at("id").is_string() ||
                    connection.at("id").get_ref<const std::string&>().empty() ||
                    !connection.contains("type") ||
                    !connection.at("type").is_string()) {
                    add_diagnostic(
                        diagnostics,
                        "MODEL_DOCUMENT_ERROR",
                        "model.connections[" + std::to_string(item) + "]",
                        "model connection has no valid id or type");
                    continue;
                }
                const std::string reference = "connections/" +
                    connection.at("id").get_ref<const std::string&>();
                if (is_route_connection_type(
                        connection.at("type").get_ref<const std::string&>())) {
                    result.route_refs.insert(reference);
                } else {
                    result.object_refs.insert(reference);
                }
            }
        }
    }
    index_inferred_endpoint_routes(normalized_model, "heat_walls", result);
    index_inferred_endpoint_routes(normalized_model, "boundary_ports", result);
    index_inferred_endpoint_routes(normalized_model, "devices", result);
    index_inferred_endpoint_routes(normalized_model, "connections", result);
    return result;
}

void validate_box(
    const Json& value,
    const std::string& path,
    Json& diagnostics) {
    double ignored = 0.0;
    required_finite_number(value, "x_px", path, diagnostics, ignored);
    required_finite_number(value, "y_px", path, diagnostics, ignored);
    double width = 0.0;
    if (required_finite_number(value, "width_px", path, diagnostics, width) &&
        width <= 0.0) {
        add_diagnostic(
            diagnostics, "VALUE_OUT_OF_RANGE", path + ".width_px",
            path + ".width_px must be positive");
    }
    double height = 0.0;
    if (required_finite_number(value, "height_px", path, diagnostics, height) &&
        height <= 0.0) {
        add_diagnostic(
            diagnostics, "VALUE_OUT_OF_RANGE", path + ".height_px",
            path + ".height_px must be positive");
    }
}

void validate_port_positions(
    const Json& positions,
    const std::string& path,
    Json& diagnostics) {
    if (!positions.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", path,
            path + " must be an object keyed by port id");
        return;
    }
    for (const auto& [port_id, raw_position] : positions.items()) {
        const std::string position_path = path + "." + port_id;
        if (port_id.empty()) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", position_path,
                path + " contains an empty port id");
        }
        if (!require_object(raw_position, position_path, diagnostics)) {
            continue;
        }
        validate_only_fields(
            raw_position, {"side", "offset"}, position_path, diagnostics);
        const std::string* side = required_string(
            raw_position, "side", position_path, diagnostics);
        if (side != nullptr && *side != "left" && *side != "right" &&
            *side != "top" && *side != "bottom") {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", position_path + ".side",
                position_path + ".side must be left, right, top, or bottom");
        }
        double offset = 0.0;
        if (required_finite_number(
                raw_position, "offset", position_path, diagnostics, offset) &&
            (offset < 0.0 || offset > 1.0)) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", position_path + ".offset",
                position_path + ".offset must be within [0, 1]");
        }
    }
}

std::unordered_set<std::string> validate_subsystem_views(
    const Json& layout,
    Json& diagnostics) {
    // Layouts without an explicit view list describe one implicit main view.
    if (!layout.contains("subsystem_views")) {
        return {"main"};
    }
    const Json& views = layout.at("subsystem_views");
    std::unordered_set<std::string> ids;
    if (!views.is_array() || views.empty()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "layout.subsystem_views",
            "layout.subsystem_views must be a non-empty array");
        return ids;
    }
    constexpr std::string_view letters =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    constexpr std::string_view characters =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-";
    for (std::size_t item = 0; item < views.size(); ++item) {
        const Json& view = views[item];
        const std::string path =
            "layout.subsystem_views[" + std::to_string(item) + "]";
        if (!require_object(view, path, diagnostics)) continue;
        validate_only_fields(view, {"id", "name"}, path, diagnostics);
        const std::string* id = required_string(view, "id", path, diagnostics);
        const std::string* name = required_string(view, "name", path, diagnostics);
        if (name != nullptr && name->find_first_not_of(" \t\r\n") == std::string::npos) {
            add_diagnostic(diagnostics, "EMPTY_VALUE", path + ".name",
                           "subsystem view name must not be blank");
        }
        if (id == nullptr) continue;
        if (id->size() > 64U || letters.find(id->front()) == std::string_view::npos ||
            id->find_first_not_of(characters) != std::string::npos) {
            add_diagnostic(diagnostics, "VALUE_OUT_OF_RANGE", path + ".id",
                           "subsystem view id must match [A-Za-z][A-Za-z0-9_-]{0,63}");
        }
        if (!ids.insert(*id).second) {
            add_diagnostic(diagnostics, "DUPLICATE_LAYOUT_ENTRY", path + ".id",
                           "subsystem view id is duplicated: " + *id);
        }
    }
    return ids;
}

void validate_view_reference(
    const Json& object,
    const std::string& path,
    const std::unordered_set<std::string>& view_ids,
    Json& diagnostics) {
    if (!object.contains("view_id")) return;
    const std::string* id = required_string(object, "view_id", path, diagnostics);
    if (id != nullptr && !view_ids.contains(*id)) {
        add_diagnostic(diagnostics, "UNKNOWN_SUBSYSTEM_VIEW", path + ".view_id",
                       "layout entry references an unknown subsystem view: " + *id);
    }
}

void validate_object_positions(
    const Json& objects,
    const ModelReferenceIndex& index,
    const std::unordered_set<std::string>& view_ids,
    std::unordered_set<std::string>& placed_refs,
    Json& diagnostics) {
    if (!objects.is_array()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "layout.objects",
            "layout.objects must be an array");
        return;
    }
    for (std::size_t item = 0; item < objects.size(); ++item) {
        const Json& object = objects[item];
        const std::string path = "layout.objects[" + std::to_string(item) + "]";
        if (!require_object(object, path, diagnostics)) {
            continue;
        }
        validate_only_fields(
            object,
            {"source_ref", "display_name", "x_px", "y_px", "width_px", "height_px",
             "rotation_deg", "mirror_x", "port_positions", "collapsed", "view_id"},
            path,
            diagnostics);
        validate_view_reference(object, path, view_ids, diagnostics);
        const std::string* source_ref =
            required_string(object, "source_ref", path, diagnostics);
        if (source_ref != nullptr) {
            if (!placed_refs.insert(*source_ref).second) {
                add_diagnostic(
                    diagnostics, "DUPLICATE_LAYOUT_ENTRY", path + ".source_ref",
                    "layout object reference is duplicated: " + *source_ref);
            }
            if (!index.object_refs.contains(*source_ref)) {
                const std::string code = index.route_refs.contains(*source_ref)
                    ? "INVALID_LAYOUT_ROLE"
                    : "UNKNOWN_MODEL_REFERENCE";
                add_diagnostic(
                    diagnostics, code, path + ".source_ref",
                    "layout object does not reference a visual model object: " +
                        *source_ref);
            }
        }
        validate_box(object, path, diagnostics);
        if (object.contains("display_name")) {
            if (!object.at("display_name").is_string()) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH", path + ".display_name",
                    path + ".display_name must be a string");
            } else if (object.at("display_name").get_ref<const std::string&>().empty()) {
                add_diagnostic(
                    diagnostics, "EMPTY_VALUE", path + ".display_name",
                    path + ".display_name must not be empty");
            }
        }
        if (object.contains("rotation_deg")) {
            double rotation = 0.0;
            if (required_finite_number(
                    object, "rotation_deg", path, diagnostics, rotation) &&
                rotation != 0.0 && rotation != 90.0 &&
                rotation != 180.0 && rotation != 270.0) {
                add_diagnostic(
                    diagnostics, "VALUE_OUT_OF_RANGE", path + ".rotation_deg",
                    path + ".rotation_deg must be one of 0, 90, 180, 270");
            }
        }
        if (object.contains("mirror_x") && !object.at("mirror_x").is_boolean()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", path + ".mirror_x",
                path + ".mirror_x must be boolean");
        }
        if (object.contains("port_positions")) {
            validate_port_positions(
                object.at("port_positions"), path + ".port_positions",
                diagnostics);
        }
        if (object.contains("collapsed") && !object.at("collapsed").is_boolean()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", path + ".collapsed",
                path + ".collapsed must be boolean");
        }
    }
}

void validate_routes(
    const Json& routes,
    const ModelReferenceIndex& index,
    std::unordered_set<std::string>& routed_refs,
    Json& diagnostics) {
    if (!routes.is_array()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "layout.routes",
            "layout.routes must be an array");
        return;
    }
    for (std::size_t item = 0; item < routes.size(); ++item) {
        const Json& route = routes[item];
        const std::string path = "layout.routes[" + std::to_string(item) + "]";
        if (!require_object(route, path, diagnostics)) {
            continue;
        }
        validate_only_fields(route, {"source_ref", "points", "connector"}, path, diagnostics);
        if (route.contains("connector")) {
            const Json& connector = route.at("connector");
            const std::string connector_path = path + ".connector";
            if (require_object(connector, connector_path, diagnostics)) {
                validate_only_fields(connector, {"name", "from", "to"}, connector_path, diagnostics);
                const auto* name = required_string(connector, "name", connector_path, diagnostics);
                if (name != nullptr && name->find_first_not_of(" \t\r\n") == std::string::npos) {
                    add_diagnostic(diagnostics, "VALUE_OUT_OF_RANGE", connector_path + ".name",
                                   "connector name must not be blank");
                }
                for (const auto end : {"from", "to"}) {
                    if (!connector.contains(end)) continue;
                    const Json& point = connector.at(end);
                    const std::string point_path = connector_path + "." + end;
                    if (!require_object(point, point_path, diagnostics)) continue;
                    validate_only_fields(point, {"x", "y"}, point_path, diagnostics);
                    double ignored = 0.0;
                    required_finite_number(point, "x", point_path, diagnostics, ignored);
                    required_finite_number(point, "y", point_path, diagnostics, ignored);
                }
            }
        }
        const std::string* source_ref =
            required_string(route, "source_ref", path, diagnostics);
        if (source_ref != nullptr) {
            if (!routed_refs.insert(*source_ref).second) {
                add_diagnostic(
                    diagnostics, "DUPLICATE_LAYOUT_ENTRY", path + ".source_ref",
                    "layout route reference is duplicated: " + *source_ref);
            }
            if (!index.route_refs.contains(*source_ref)) {
                const std::string code = index.object_refs.contains(*source_ref)
                    ? "INVALID_LAYOUT_ROLE"
                    : "UNKNOWN_MODEL_REFERENCE";
                add_diagnostic(
                    diagnostics, code, path + ".source_ref",
                    "layout route does not reference a routable model edge: " +
                        *source_ref);
            }
        }
        const Json* points = required_field(route, "points", path, diagnostics);
        if (points == nullptr) {
            continue;
        }
        if (!points->is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", path + ".points",
                path + ".points must be an array");
            continue;
        }
        if (points->size() < 2U) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", path + ".points",
                path + ".points must contain at least two points");
        }
        for (std::size_t point = 0; point < points->size(); ++point) {
            const Json& value = points->at(point);
            const std::string point_path = path + ".points[" +
                std::to_string(point) + "]";
            if (!require_object(value, point_path, diagnostics)) {
                continue;
            }
            validate_only_fields(value, {"x_px", "y_px"}, point_path, diagnostics);
            double ignored = 0.0;
            required_finite_number(value, "x_px", point_path, diagnostics, ignored);
            required_finite_number(value, "y_px", point_path, diagnostics, ignored);
        }
    }
}

void validate_groups(
    const Json& groups,
    const ModelReferenceIndex& index,
    const std::unordered_set<std::string>& view_ids,
    Json& diagnostics) {
    if (!groups.is_array()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "layout.groups",
            "layout.groups must be an array");
        return;
    }
    std::unordered_set<std::string> group_ids;
    for (std::size_t item = 0; item < groups.size(); ++item) {
        const Json& group = groups[item];
        const std::string path = "layout.groups[" + std::to_string(item) + "]";
        if (!require_object(group, path, diagnostics)) {
            continue;
        }
        validate_only_fields(
            group,
            {"id", "label", "x_px", "y_px", "width_px", "height_px",
             "member_refs", "view_id"},
            path,
            diagnostics);
        validate_view_reference(group, path, view_ids, diagnostics);
        const std::string* id = required_string(group, "id", path, diagnostics);
        if (id != nullptr && !group_ids.insert(*id).second) {
            add_diagnostic(
                diagnostics, "DUPLICATE_LAYOUT_ENTRY", path + ".id",
                "layout group id is duplicated: " + *id);
        }
        required_string(group, "label", path, diagnostics);
        validate_box(group, path, diagnostics);
        const Json* members = required_field(group, "member_refs", path, diagnostics);
        if (members == nullptr) {
            continue;
        }
        if (!members->is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", path + ".member_refs",
                path + ".member_refs must be an array");
            continue;
        }
        std::unordered_set<std::string> member_refs;
        for (std::size_t member = 0; member < members->size(); ++member) {
            const std::string member_path = path + ".member_refs[" +
                std::to_string(member) + "]";
            const Json& value = members->at(member);
            if (!value.is_string() || value.get_ref<const std::string&>().empty()) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH", member_path,
                    member_path + " must be a non-empty string");
                continue;
            }
            const std::string& reference = value.get_ref<const std::string&>();
            if (!member_refs.insert(reference).second) {
                add_diagnostic(
                    diagnostics, "DUPLICATE_LAYOUT_ENTRY", member_path,
                    "group member reference is duplicated: " + reference);
            }
            if (!index.object_refs.contains(reference)) {
                add_diagnostic(
                    diagnostics, "UNKNOWN_MODEL_REFERENCE", member_path,
                    "group member does not reference a visual model object: " +
                        reference);
            }
        }
    }
}

}  // namespace

nlohmann::json make_empty_editor_layout_document(
    const nlohmann::json& model_document,
    const EditorLayoutCreationOptions& options) {
    if (!model_document.is_object() || !model_document.contains("model_id") ||
        !model_document.at("model_id").is_string() ||
        model_document.at("model_id").get_ref<const std::string&>().empty()) {
        throw std::invalid_argument(
            "source model must contain a non-empty model_id");
    }
    if (!std::isfinite(options.grid_size_px) || options.grid_size_px < 1.0 ||
        options.grid_size_px > 200.0) {
        throw std::invalid_argument(
            "editor layout grid_size_px must be within [1, 200]");
    }
    return {
        {"schema_version", current_editor_layout_schema_version},
        {"layout_type", "pts_model_editor_layout"},
        {"model_id", model_document.at("model_id")},
        {"canvas",
         {{"grid_size_px", options.grid_size_px},
          {"snap_to_grid", options.snap_to_grid}}},
        {"objects", Json::array()},
        {"routes", Json::array()},
        {"groups", Json::array()},
    };
}

nlohmann::json migrate_editor_layout_document(
    const nlohmann::json& layout_document) {
    const std::uint32_t version = require_schema_version(layout_document);
    if (version == current_editor_layout_schema_version) {
        return layout_document;
    }

    Json migrated = layout_document;
    migrated["schema_version"] = current_editor_layout_schema_version;
    migrated["layout_type"] = "pts_model_editor_layout";
    if (!migrated.contains("canvas")) {
        migrated["canvas"] = {
            {"grid_size_px", migrated.value("grid_size_px", 20.0)},
            {"snap_to_grid", migrated.value("snap_to_grid", true)},
        };
    }
    migrated.erase("grid_size_px");
    migrated.erase("snap_to_grid");
    if (!migrated.contains("objects")) {
        migrated["objects"] = Json::array();
    }
    if (!migrated.contains("routes")) {
        migrated["routes"] = Json::array();
    }
    if (!migrated.contains("groups")) {
        migrated["groups"] = Json::array();
    }
    return migrated;
}

nlohmann::json load_editor_layout_document(
    const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) {
        throw std::runtime_error(
            "cannot open editor layout file: " + path.string());
    }
    try {
        Json document;
        stream >> document;
        return migrate_editor_layout_document(document);
    } catch (const std::exception& error) {
        throw std::runtime_error(
            "cannot read editor layout file " + path.string() + ": " +
            error.what());
    }
}

void save_editor_layout_document(
    const std::filesystem::path& path,
    const nlohmann::json& layout_document,
    const nlohmann::json& model_document) {
    if (path.empty()) {
        throw std::invalid_argument("editor layout output path is empty");
    }
    const Json migrated = migrate_editor_layout_document(layout_document);
    const Json report =
        make_editor_layout_validation_report(migrated, model_document);
    if (!report.at("valid").get<bool>()) {
        const Json& diagnostics = report.at("diagnostics");
        const std::string reason = diagnostics.empty()
            ? "unknown validation error"
            : diagnostics.at(0).at("message").get<std::string>();
        throw std::invalid_argument(
            "refusing to save invalid editor layout: " + reason);
    }

    if (!path.parent_path().empty()) {
        std::filesystem::create_directories(path.parent_path());
    }
    const std::filesystem::path temporary = temporary_layout_path(path);
    try {
        {
            std::ofstream stream(
                temporary, std::ios::binary | std::ios::trunc);
            if (!stream) {
                throw std::runtime_error(
                    "cannot create temporary editor layout file: " +
                    temporary.string());
            }
            stream << migrated.dump(2) << '\n';
            stream.flush();
            if (!stream) {
                throw std::runtime_error(
                    "cannot finish writing temporary editor layout file: " +
                    temporary.string());
            }
        }
        replace_file_from_temporary(temporary, path);
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        throw;
    }
}

nlohmann::json make_editor_layout_validation_report(
    const nlohmann::json& layout_document,
    const nlohmann::json& model_document) {
    Json report{
        {"schema_version", 1},
        {"report_type", "pts_model_editor_layout_validation"},
        {"valid", false},
        {"diagnostics", Json::array()},
    };
    Json& diagnostics = report["diagnostics"];
    if (!require_object(layout_document, "layout", diagnostics)) {
        return report;
    }
    if (!require_object(model_document, "model", diagnostics)) {
        return report;
    }
    validate_only_fields(
        layout_document,
        {"schema_version", "layout_type", "model_id", "canvas", "objects",
         "routes", "groups", "authoring_model_pack_ids", "subsystem_views"},
        "layout",
        diagnostics);

    const Json* schema_version = required_field(
        layout_document, "schema_version", "layout", diagnostics);
    if (schema_version != nullptr &&
        (!schema_version->is_number_unsigned() ||
         schema_version->get<unsigned int>() != 1U)) {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_SCHEMA_VERSION", "layout.schema_version",
            "layout.schema_version must be 1");
    }
    const std::string* layout_type = required_string(
        layout_document, "layout_type", "layout", diagnostics);
    if (layout_type != nullptr && *layout_type != "pts_model_editor_layout") {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", "layout.layout_type",
            "layout.layout_type must be pts_model_editor_layout");
    }
    const std::string* layout_model_id = required_string(
        layout_document, "model_id", "layout", diagnostics);
    const std::string* model_id = required_string(
        model_document, "model_id", "model", diagnostics);
    if (layout_model_id != nullptr && model_id != nullptr) {
        report["model_id"] = *model_id;
        if (*layout_model_id != *model_id) {
            add_diagnostic(
                diagnostics, "MODEL_ID_MISMATCH", "layout.model_id",
                "layout.model_id does not match model.model_id");
        }
    }

    if (layout_document.contains("authoring_model_pack_ids")) {
        const Json& values = layout_document.at("authoring_model_pack_ids");
        if (!values.is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "layout.authoring_model_pack_ids",
                "layout.authoring_model_pack_ids must be an array");
        } else {
            std::unordered_set<std::string> unique_ids;
            for (std::size_t index = 0U; index < values.size(); ++index) {
                const std::string item_path =
                    "layout.authoring_model_pack_ids[" +
                    std::to_string(index) + "]";
                const Json& value = values.at(index);
                if (!value.is_string() ||
                    value.get_ref<const std::string&>().empty()) {
                    add_diagnostic(
                        diagnostics, "TYPE_MISMATCH", item_path,
                        "authoring model-pack id must be a non-empty string");
                    continue;
                }
                if (!unique_ids.insert(value.get<std::string>()).second) {
                    add_diagnostic(
                        diagnostics, "DUPLICATE_LAYOUT_ENTRY", item_path,
                        "authoring model-pack id is duplicated");
                }
            }
            report["authoring_model_pack_count"] = unique_ids.size();
        }
    }

    const Json* canvas = required_field(
        layout_document, "canvas", "layout", diagnostics);
    if (canvas != nullptr && require_object(*canvas, "layout.canvas", diagnostics)) {
        validate_only_fields(
            *canvas, {"grid_size_px", "snap_to_grid"}, "layout.canvas", diagnostics);
        double grid_size = 0.0;
        if (required_finite_number(
                *canvas, "grid_size_px", "layout.canvas", diagnostics, grid_size) &&
            (grid_size < 1.0 || grid_size > 200.0)) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", "layout.canvas.grid_size_px",
                "layout.canvas.grid_size_px must be within [1, 200]");
        }
        const Json* snap = required_field(
            *canvas, "snap_to_grid", "layout.canvas", diagnostics);
        if (snap != nullptr && !snap->is_boolean()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", "layout.canvas.snap_to_grid",
                "layout.canvas.snap_to_grid must be boolean");
        }
    }

    const ModelReferenceIndex reference_index =
        make_reference_index(model_document, diagnostics);
    const auto view_ids = validate_subsystem_views(layout_document, diagnostics);
    std::unordered_set<std::string> placed_refs;
    std::unordered_set<std::string> routed_refs;
    const Json* objects = required_field(
        layout_document, "objects", "layout", diagnostics);
    if (objects != nullptr) {
        validate_object_positions(
            *objects, reference_index, view_ids, placed_refs, diagnostics);
    }
    const Json* routes = required_field(
        layout_document, "routes", "layout", diagnostics);
    if (routes != nullptr) {
        validate_routes(*routes, reference_index, routed_refs, diagnostics);
    }
    const Json* groups = required_field(
        layout_document, "groups", "layout", diagnostics);
    if (groups != nullptr) {
        validate_groups(*groups, reference_index, view_ids, diagnostics);
    }

    report["summary"] = {
        {"subsystem_view_count", view_ids.size()},
        {"placed_object_count", placed_refs.size()},
        {"routed_connection_count", routed_refs.size()},
        {"group_count",
         groups != nullptr && groups->is_array() ? groups->size() : 0U},
    };
    report["valid"] = diagnostics.empty();
    return report;
}

EditorLayoutHistory::EditorLayoutHistory(
    nlohmann::json document,
    const std::size_t maximum_undo_steps)
    : current_{migrate_editor_layout_document(document), 0U},
      maximum_undo_steps_(maximum_undo_steps) {}

const nlohmann::json& EditorLayoutHistory::document() const noexcept {
    return current_.document;
}

bool EditorLayoutHistory::replace(nlohmann::json document) {
    document = migrate_editor_layout_document(document);
    if (document == current_.document) {
        return false;
    }
    push_undo(std::move(current_));
    redo_.clear();
    current_ = {std::move(document), next_revision_id_++};
    return true;
}

bool EditorLayoutHistory::can_undo() const noexcept {
    return !undo_.empty();
}

bool EditorLayoutHistory::can_redo() const noexcept {
    return !redo_.empty();
}

bool EditorLayoutHistory::undo() {
    if (!can_undo()) {
        return false;
    }
    redo_.push_back(std::move(current_));
    current_ = std::move(undo_.back());
    undo_.pop_back();
    return true;
}

bool EditorLayoutHistory::redo() {
    if (!can_redo()) {
        return false;
    }
    push_undo(std::move(current_));
    current_ = std::move(redo_.back());
    redo_.pop_back();
    return true;
}

void EditorLayoutHistory::mark_saved() noexcept {
    saved_revision_id_ = current_.id;
}

bool EditorLayoutHistory::has_unsaved_changes() const noexcept {
    return current_.id != saved_revision_id_;
}

std::size_t EditorLayoutHistory::undo_size() const noexcept {
    return undo_.size();
}

std::size_t EditorLayoutHistory::redo_size() const noexcept {
    return redo_.size();
}

void EditorLayoutHistory::push_undo(Revision revision) {
    if (maximum_undo_steps_ == 0U) {
        return;
    }
    undo_.push_back(std::move(revision));
    while (undo_.size() > maximum_undo_steps_) {
        undo_.pop_front();
    }
}

}  // namespace pts::model
