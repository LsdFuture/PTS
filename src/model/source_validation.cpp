#include "pts/model/source_validation.hpp"

#include "pts/model/authoring_semantics.hpp"
#include "pts/model/component_catalog.hpp"
#include "pts/model/minimal_compiler.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <regex>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace pts::model {
namespace {

using Json = nlohmann::json;

struct PathToken {
    std::string key;
    bool array_items{};
};

struct LocatedValue {
    const Json* value{};
    std::string path;
};

enum class StateValueKind {
    string,
    number,
    boolean,
    array,
    object,
};

struct StateContract {
    std::unordered_map<std::string, StateValueKind> fields;
    std::vector<std::string> required;
    std::vector<std::vector<std::string>> exactly_one;
    std::unordered_set<std::string> numeric_arrays;
    std::unordered_set<std::string> node_state_arrays;
    std::unordered_set<std::string> node_state_objects;
};

struct ModelIndex {
    std::unordered_map<std::string, std::unordered_set<std::string>> ids;
    std::unordered_map<std::string, std::string> device_types;
    std::unordered_map<std::string, std::string> connection_types;
    std::unordered_set<std::string> condensers_with_noncondensable_gas;
};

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

std::string compiler_diagnostic_code(const std::string_view message) {
    if (message.find("missing required property") != std::string_view::npos) {
        return "MISSING_REQUIRED_PROPERTY";
    }
    if (message.find("unexpected property") != std::string_view::npos) {
        return "UNEXPECTED_PROPERTY";
    }
    if (message.find("unknown") != std::string_view::npos ||
        message.find("references") != std::string_view::npos) {
        return "UNKNOWN_REFERENCE";
    }
    if (message.find("duplicate") != std::string_view::npos) {
        return "DUPLICATE_ID";
    }
    if (message.find("unsupported") != std::string_view::npos) {
        return "UNSUPPORTED_VALUE";
    }
    if (message.find("outside") != std::string_view::npos ||
        message.find("must be positive") != std::string_view::npos ||
        message.find("must be non-negative") != std::string_view::npos) {
        return "VALUE_OUT_OF_RANGE";
    }
    return "MODEL_COMPILE_ERROR";
}

std::string compiler_diagnostic_path(const std::string& message) {
    static const std::regex path_pattern(
        R"(((?:model|initial_condition)(?:\.[A-Za-z_][A-Za-z0-9_]*|\[[0-9]+\])*))");
    std::smatch match;
    if (std::regex_search(message, match, path_pattern)) {
        return match.str(1);
    }
    return {};
}

Json compiler_diagnostic(const std::string& message) {
    Json result{
        {"severity", "error"},
        {"code", compiler_diagnostic_code(message)},
        {"message", message},
    };
    const std::string path = compiler_diagnostic_path(message);
    if (!path.empty()) {
        result["path"] = path;
    }
    return result;
}

bool is_integer_one(const Json& value) {
    return (value.is_number_unsigned() && value.get<std::uint64_t>() == 1U) ||
        (value.is_number_integer() && value.get<std::int64_t>() == 1);
}

std::vector<PathToken> parse_path(const std::string_view path) {
    std::vector<PathToken> result;
    std::size_t begin = 0U;
    while (begin <= path.size()) {
        const std::size_t end = path.find('.', begin);
        std::string token(path.substr(
            begin,
            end == std::string_view::npos ? path.size() - begin
                                          : end - begin));
        bool array_items = false;
        if (token.ends_with("[]")) {
            token.resize(token.size() - 2U);
            array_items = true;
        }
        result.push_back({std::move(token), array_items});
        if (end == std::string_view::npos) {
            break;
        }
        begin = end + 1U;
    }
    return result;
}

void locate_values_recursive(
    const Json& current,
    const std::vector<PathToken>& tokens,
    const std::size_t token_index,
    const std::string& current_path,
    std::vector<LocatedValue>& result) {
    if (token_index >= tokens.size() || !current.is_object()) {
        return;
    }
    const PathToken& token = tokens[token_index];
    if (!current.contains(token.key)) {
        return;
    }
    const Json& value = current.at(token.key);
    const std::string path = current_path.empty()
        ? token.key
        : current_path + "." + token.key;
    if (token.array_items) {
        if (!value.is_array()) {
            return;
        }
        for (std::size_t item = 0U; item < value.size(); ++item) {
            const std::string item_path =
                path + "[" + std::to_string(item) + "]";
            if (token_index + 1U == tokens.size()) {
                result.push_back({&value[item], item_path});
            } else {
                locate_values_recursive(
                    value[item], tokens, token_index + 1U, item_path, result);
            }
        }
    } else if (token_index + 1U == tokens.size()) {
        result.push_back({&value, path});
    } else {
        locate_values_recursive(
            value, tokens, token_index + 1U, path, result);
    }
}

std::vector<LocatedValue> locate_values(
    const Json& document,
    const std::string_view path) {
    std::vector<LocatedValue> result;
    const std::vector<PathToken> tokens = parse_path(path);
    locate_values_recursive(document, tokens, 0U, {}, result);
    return result;
}

bool path_is_present(const Json& document, const std::string_view path) {
    return !locate_values(document, path).empty();
}

void validate_only_fields(
    const Json& object,
    const std::initializer_list<std::string_view> allowed,
    const std::string& path,
    Json& diagnostics) {
    if (!object.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", path,
            path + " must be an object");
        return;
    }
    const std::unordered_set<std::string_view> allowed_set(allowed);
    for (const auto& [key, ignored] : object.items()) {
        static_cast<void>(ignored);
        if (!allowed_set.contains(key)) {
            add_diagnostic(
                diagnostics, "UNEXPECTED_PROPERTY", path + "." + key,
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
            diagnostics, "MISSING_REQUIRED_PROPERTY",
            path + "." + std::string(key),
            path + " is missing required property: " + std::string(key));
        return nullptr;
    }
    return &object.at(key);
}

bool value_matches_catalog_type(
    const Json& value,
    const std::string_view value_type) {
    if (value_type == "number") {
        return value.is_number() && std::isfinite(value.get<double>());
    }
    if (value_type == "integer") {
        return value.is_number_integer() || value.is_number_unsigned();
    }
    if (value_type == "boolean") {
        return value.is_boolean();
    }
    if (value_type == "array") {
        return value.is_array();
    }
    if (value_type == "object" || value_type == "endpoint_reference" ||
        value_type == "fluid_endpoint_reference") {
        return value.is_object();
    }
    return value.is_string() &&
        !value.get_ref<const std::string&>().empty();
}

void validate_catalog_constraints(
    const Json& value,
    const Json& definition,
    const std::string& path,
    Json& diagnostics) {
    const std::string value_type = definition.at("value_type");
    if (!value_matches_catalog_type(value, value_type)) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", path,
            path + " does not match catalog type " + value_type);
        return;
    }
    if (definition.contains("const") && value != definition.at("const")) {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", path,
            path + " must equal the component catalog constant");
    }
    if (definition.contains("choices")) {
        const bool supported = std::ranges::any_of(
            definition.at("choices"),
            [&value](const Json& choice) { return choice == value; });
        if (!supported) {
            add_diagnostic(
                diagnostics, "UNSUPPORTED_VALUE", path,
                path + " is not one of the supported catalog choices");
        }
    }
    if (value.is_number()) {
        const double number = value.get<double>();
        const auto check = [&definition, number](
                               const std::string_view name,
                               const auto predicate) {
            return !definition.contains(name) ||
                predicate(number, definition.at(name).get<double>());
        };
        if (!check("minimum", std::greater_equal<>{}) ||
            !check("maximum", std::less_equal<>{}) ||
            !check("exclusive_minimum", std::greater<>{}) ||
            !check("exclusive_maximum", std::less<>{})) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", path,
                path + " is outside the component catalog range");
        }
    }
    if (value.is_string()) {
        if (definition.contains("minimum_length") &&
            value.get_ref<const std::string&>().size() <
                definition.at("minimum_length").get<std::size_t>()) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", path,
                path + " is shorter than the catalog minimum length");
        }
        if (definition.contains("pattern")) {
            const std::regex pattern(definition.at("pattern").get<std::string>());
            if (!std::regex_match(
                    value.get_ref<const std::string&>(), pattern)) {
                add_diagnostic(
                    diagnostics, "INVALID_VALUE", path,
                    path + " does not match the catalog pattern");
            }
        }
    }
    if (value.is_array()) {
        if ((definition.contains("minimum_items") &&
             value.size() <
                 definition.at("minimum_items").get<std::size_t>()) ||
            (definition.contains("maximum_items") &&
             value.size() >
                 definition.at("maximum_items").get<std::size_t>())) {
            add_diagnostic(
                diagnostics, "VALUE_OUT_OF_RANGE", path,
                path + " has an unsupported number of entries");
        }
        if (definition.value("unique_items", false)) {
            for (std::size_t left = 0U; left < value.size(); ++left) {
                for (std::size_t right = left + 1U; right < value.size();
                     ++right) {
                    if (value[left] == value[right]) {
                        add_diagnostic(
                            diagnostics, "DUPLICATE_VALUE", path,
                            path + " contains duplicate entries");
                        return;
                    }
                }
            }
        }
        if (definition.contains("unique_by")) {
            const std::string key = definition.at("unique_by");
            std::unordered_set<std::string> seen;
            for (std::size_t item = 0U; item < value.size(); ++item) {
                if (value[item].is_object() && value[item].contains(key) &&
                    value[item].at(key).is_string()) {
                    const std::string entry = value[item].at(key);
                    if (!seen.insert(entry).second) {
                        add_diagnostic(
                            diagnostics, "DUPLICATE_ID",
                            path + "[" + std::to_string(item) + "]." + key,
                            path + " contains a duplicate " + key + ": " +
                                entry);
                    }
                }
            }
        }
    }
}

void validate_catalog_field_recursive(
    const Json& current,
    const std::vector<PathToken>& tokens,
    const std::size_t token_index,
    const Json& definition,
    const std::string& current_path,
    Json& diagnostics) {
    if (token_index >= tokens.size() || !current.is_object()) {
        return;
    }
    const PathToken& token = tokens[token_index];
    const std::string path = current_path.empty()
        ? token.key
        : current_path + "." + token.key;
    if (!current.contains(token.key)) {
        if (token_index + 1U == tokens.size() &&
            definition.at("required").get<bool>()) {
            add_diagnostic(
                diagnostics, "MISSING_REQUIRED_PROPERTY", path,
                current_path + " is missing required property: " + token.key);
        }
        return;
    }
    const Json& value = current.at(token.key);
    if (token.array_items) {
        if (!value.is_array()) {
            return;
        }
        for (std::size_t item = 0U; item < value.size(); ++item) {
            const std::string item_path =
                path + "[" + std::to_string(item) + "]";
            if (token_index + 1U == tokens.size()) {
                validate_catalog_constraints(
                    value[item], definition, item_path, diagnostics);
            } else {
                validate_catalog_field_recursive(
                    value[item], tokens, token_index + 1U, definition,
                    item_path, diagnostics);
            }
        }
    } else if (token_index + 1U == tokens.size()) {
        validate_catalog_constraints(value, definition, path, diagnostics);
    } else {
        validate_catalog_field_recursive(
            value, tokens, token_index + 1U, definition, path, diagnostics);
    }
}

bool schema_represents_path(
    const std::vector<std::string>& schema_paths,
    const std::string& path) {
    return std::ranges::any_of(
        schema_paths,
        [&path](const std::string& schema_path) {
            return schema_path == path ||
                schema_path.starts_with(path + ".") ||
                schema_path.starts_with(path + "[]");
        });
}

void validate_unknown_catalog_fields(
    const Json& value,
    const std::string& normalized_path,
    const std::string& diagnostic_path,
    const std::vector<std::string>& schema_paths,
    Json& diagnostics) {
    if (value.is_object()) {
        for (const auto& [key, child] : value.items()) {
            const std::string normalized = normalized_path.empty()
                ? key
                : normalized_path + "." + key;
            const std::string path = diagnostic_path.empty()
                ? key
                : diagnostic_path + "." + key;
            if (!schema_represents_path(schema_paths, normalized)) {
                add_diagnostic(
                    diagnostics, "UNEXPECTED_PROPERTY", path,
                    path + " is not defined by the component catalog");
                continue;
            }
            validate_unknown_catalog_fields(
                child, normalized, path, schema_paths, diagnostics);
        }
    } else if (value.is_array()) {
        for (std::size_t item = 0U; item < value.size(); ++item) {
            validate_unknown_catalog_fields(
                value[item], normalized_path + "[]",
                diagnostic_path + "[" + std::to_string(item) + "]",
                schema_paths, diagnostics);
        }
    }
}

void validate_catalog_component(
    const Json& object,
    const Json& definition,
    const std::string& path,
    const ModelIndex& index,
    Json& diagnostics) {
    if (!object.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", path,
            path + " must be an object");
        return;
    }
    std::vector<std::string> schema_paths;
    std::unordered_map<std::string, std::vector<std::string>> one_of_groups;
    for (const Json& field : definition.at("fields")) {
        const std::string source_path = field.at("path");
        schema_paths.push_back(source_path);
        validate_catalog_field_recursive(
            object, parse_path(source_path), 0U, field, path, diagnostics);
        if (field.contains("one_of_required") && !field.contains("required_when")) {
            one_of_groups[field.at("one_of_required")].push_back(source_path);
        }
        if (field.contains("required_with") &&
            path_is_present(object, field.at("required_with")) &&
            !path_is_present(object, source_path)) {
            add_diagnostic(
                diagnostics, "CONDITIONAL_REQUIREMENT",
                path + "." + source_path,
                path + "." + source_path + " is required with " +
                    field.at("required_with").get<std::string>());
        }
        if (field.contains("required_when") &&
            field.at("required_when").is_object()) {
            bool condition = true;
            for (const auto& [condition_path, expected] :
                 field.at("required_when").items()) {
                const auto values = locate_values(object, condition_path);
                Json effective_value;
                if (!values.empty()) {
                    effective_value = *values.front().value;
                } else {
                    // A nested controller's default applies only when its
                    // optional parent object exists. An absent correlation or
                    // geometry object does not activate that feature.
                    const std::size_t separator =
                        condition_path.rfind('.');
                    const bool parent_present =
                        separator == std::string::npos ||
                        path_is_present(object, condition_path.substr(0, separator));
                    if (parent_present) {
                        for (const auto& candidate : definition.at("fields")) {
                            if (candidate.at("path") == condition_path &&
                                candidate.contains("default")) {
                                effective_value = candidate.at("default");
                                break;
                            }
                        }
                    }
                }
                if (expected == "present") {
                    condition = condition && !values.empty();
                } else if (expected == "absent") {
                    condition = condition && values.empty();
                } else if (expected.is_array()) {
                    condition = condition && !effective_value.is_null() &&
                        std::ranges::any_of(
                            expected,
                            [&effective_value](const Json& candidate) {
                                return effective_value == candidate;
                            });
                } else {
                    condition = condition && !effective_value.is_null() && effective_value == expected;
                }
            }
            if (condition && field.contains("one_of_required")) {
                one_of_groups[field.at("one_of_required")].push_back(source_path);
            } else if (condition && !path_is_present(object, source_path)) {
                add_diagnostic(
                    diagnostics, "CONDITIONAL_REQUIREMENT",
                    path + "." + source_path,
                    path + "." + source_path +
                        " is required by another field value");
            }
        }
        if (field.contains("reference_section")) {
            const std::string section = field.at("reference_section");
            const auto found = index.ids.find(section);
            if (found != index.ids.end()) {
                for (const LocatedValue& reference :
                     locate_values(object, source_path)) {
                    if (reference.value->is_string() &&
                        !found->second.contains(
                            reference.value->get_ref<const std::string&>())) {
                        add_diagnostic(
                            diagnostics, "UNKNOWN_REFERENCE",
                            path + "." + reference.path,
                            path + "." + reference.path +
                                " references an unknown " + section +
                                " object");
                    }
                }
            }
        }
    }
    validate_unknown_catalog_fields(
        object, {}, path, schema_paths, diagnostics);
    for (const auto& [group, fields] : one_of_groups) {
        const std::size_t present = std::ranges::count_if(
            fields,
            [&object](const std::string& field_path) {
                return path_is_present(object, field_path);
            });
        if (present != 1U) {
            add_diagnostic(
                diagnostics, "CONDITIONAL_REQUIREMENT", path,
                path + " requires exactly one field in group " + group);
        }
    }
}

void index_model_section(
    const Json& model,
    const std::string_view section,
    const std::string_view shared_namespace,
    ModelIndex& index,
    Json& diagnostics) {
    if (!model.contains(section) || !model.at(section).is_array()) {
        return;
    }
    std::unordered_set<std::string>& ids = index.ids[std::string(section)];
    std::unordered_set<std::string>& uniqueness =
        index.ids[std::string(shared_namespace)];
    const Json& values = model.at(section);
    for (std::size_t item = 0U; item < values.size(); ++item) {
        const Json& value = values[item];
        const std::string path =
            "model." + std::string(section) + "[" +
            std::to_string(item) + "]";
        if (!value.is_object() || !value.contains("id") ||
            !value.at("id").is_string() ||
            value.at("id").get_ref<const std::string&>().empty()) {
            continue;
        }
        const std::string id = value.at("id");
        const bool unique = section == shared_namespace
            ? ids.insert(id).second
            : uniqueness.insert(id).second;
        if (section != shared_namespace) {
            ids.insert(id);
        }
        if (!unique) {
            add_diagnostic(
                diagnostics, "DUPLICATE_ID", path + ".id",
                path + " duplicates id " + id);
        }
        if (value.contains("type") && value.at("type").is_string()) {
            if (section == "devices") {
                index.device_types[id] = value.at("type");
            } else if (section == "connections") {
                index.connection_types[id] = value.at("type");
                if (value.at("type") ==
                        "shell_and_tube_surface_condenser_v1" &&
                    value.contains("noncondensable_gas")) {
                    index.condensers_with_noncondensable_gas.insert(id);
                }
            }
        }
    }
}

std::optional<std::string> component_type_for(
    const std::string_view section,
    const Json& object) {
    if (section == "pipe_segments") {
        return "pipe_segment_v1";
    }
    if (section == "flow_paths") {
        return "network_flow_path_v1";
    }
    if (section == "heat_walls") {
        return "network_heat_wall_v1";
    }
    if (section == "boundary_ports") {
        return "boundary_port_v1";
    }
    if (object.is_object() && object.contains("type") &&
        object.at("type").is_string()) {
        const std::string type = object.at("type");
        return type == "multi_medium_recuperator_v1"
            ? std::optional<std::string>{"multi_medium_heat_exchanger_v1"}
            : std::optional<std::string>{type};
    }
    return std::nullopt;
}

void validate_closures(const Json& model, Json& diagnostics) {
    const Json* closures = required_field(
        model, "closures", "model", diagnostics);
    if (closures == nullptr || !closures->is_object()) {
        if (closures != nullptr) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", "model.closures",
                "model.closures must be an object");
        }
        return;
    }
    validate_only_fields(
        *closures,
        {"drift_flux", "friction", "phase_change",
         "interfacial_heat_w_m3_k", "wall_heat"},
        "model.closures", diagnostics);
    for (const std::string_view name :
         {"drift_flux", "friction", "phase_change", "wall_heat"}) {
        const Json* value = required_field(
            *closures, name, "model.closures", diagnostics);
        if (value != nullptr && !value->is_object()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "model.closures." + std::string(name),
                "model.closures." + std::string(name) +
                    " must be an object");
        }
    }
    const Json* heat = required_field(
        *closures, "interfacial_heat_w_m3_k", "model.closures", diagnostics);
    if (heat != nullptr &&
        (!heat->is_number() || !std::isfinite(heat->get<double>()) ||
         heat->get<double>() < 0.0)) {
        add_diagnostic(
            diagnostics, "VALUE_OUT_OF_RANGE",
            "model.closures.interfacial_heat_w_m3_k",
            "interfacial heat coefficient must be finite and non-negative");
    }
}

ModelIndex validate_model_structure(
    const Json& model,
    Json& diagnostics) {
    ModelIndex index;
    if (!model.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "model",
            "model must be an object");
        return index;
    }
    validate_only_fields(
        model,
        {"schema_version", "model_id", "model_type", "property_backend",
         "pipe_segments", "flow_paths", "heat_walls", "devices", "connections",
         "boundary_ports", "closures", "fluid_systems"},
        "model", diagnostics);
    const Json* schema = required_field(
        model, "schema_version", "model", diagnostics);
    if (schema != nullptr && !is_integer_one(*schema)) {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", "model.schema_version",
            "model.schema_version must be integer 1");
    }
    for (const std::string_view name : {"model_id", "model_type"}) {
        const Json* value = required_field(model, name, "model", diagnostics);
        if (value != nullptr &&
            (!value->is_string() ||
             value->get_ref<const std::string&>().empty())) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "model." + std::string(name),
                "model." + std::string(name) +
                    " must be a non-empty string");
        }
    }
    if (model.contains("model_type") && model.at("model_type").is_string() &&
        model.at("model_type") != "five_equation_network") {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", "model.model_type",
            "model.model_type is not supported");
    }
    if (model.contains("property_backend") &&
        (!model.at("property_backend").is_string() ||
         model.at("property_backend").get_ref<const std::string&>().empty())) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "model.property_backend",
            "legacy model.property_backend must be a non-empty string");
    } else if (model.contains("property_backend") &&
               model.at("property_backend") != "seuif97_c_1_2_2") {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", "model.property_backend",
            "legacy model.property_backend only accepts seuif97_c_1_2_2; "
            "working-fluid properties must be configured in fluid_systems");
    }
    for (const std::string_view section :
         {"pipe_segments", "flow_paths"}) {
        const Json* value = required_field(model, section, "model", diagnostics);
        if (value != nullptr && !value->is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "model." + std::string(section),
                "model." + std::string(section) + " must be an array");
        }
    }
    for (const std::string_view section :
         {"heat_walls", "devices", "connections", "boundary_ports",
          "fluid_systems"}) {
        if (model.contains(section) && !model.at(section).is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "model." + std::string(section),
                "model." + std::string(section) + " must be an array");
        }
    }
    validate_closures(model, diagnostics);

    if (model.contains("fluid_systems") &&
        model.at("fluid_systems").is_array()) {
        const Json& systems = model.at("fluid_systems");
        for (std::size_t item = 0U; item < systems.size(); ++item) {
            const std::string path =
                "model.fluid_systems[" + std::to_string(item) + "]";
            if (!systems[item].is_object()) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH", path,
                    path + " must be an object");
                continue;
            }
            validate_only_fields(
                systems[item],
                {"id", "medium", "property_backend",
                 "property_configuration"},
                path, diagnostics);
            for (const std::string_view field_name :
                 {"id", "medium", "property_backend"}) {
                const Json* value = required_field(
                    systems[item], field_name, path, diagnostics);
                if (value != nullptr &&
                    (!value->is_string() ||
                     value->get_ref<const std::string&>().empty())) {
                    add_diagnostic(
                        diagnostics, "TYPE_MISMATCH",
                        path + "." + std::string(field_name),
                        path + "." + std::string(field_name) +
                            " must be a non-empty string");
                }
            }
            if (systems[item].contains("property_configuration") &&
                !systems[item].at("property_configuration").is_object()) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH",
                    path + ".property_configuration",
                    path + ".property_configuration must be an object");
            }
        }
    }

    index_model_section(
        model, "fluid_systems", "fluid_systems", index, diagnostics);
    index_model_section(model, "pipe_segments", "pipe_segments", index, diagnostics);
    index_model_section(
        model, "flow_paths", "flow_paths", index, diagnostics);
    index_model_section(
        model, "heat_walls", "heat_walls", index, diagnostics);
    index_model_section(
        model, "boundary_ports", "boundary_ports", index, diagnostics);
    index_model_section(
        model, "devices", "device_and_connection", index, diagnostics);
    index_model_section(
        model, "connections", "device_and_connection", index, diagnostics);

    const Json catalog = make_model_component_catalog();
    std::unordered_map<std::string, const Json*> definitions;
    for (const Json& component : catalog.at("components")) {
        definitions.emplace(component.at("type_id"), &component);
    }
    for (const std::string_view section :
         {"pipe_segments", "flow_paths", "heat_walls", "boundary_ports", "devices",
          "connections"}) {
        if (!model.contains(section) || !model.at(section).is_array()) {
            continue;
        }
        const Json& objects = model.at(section);
        for (std::size_t item = 0U; item < objects.size(); ++item) {
            const std::string path =
                "model." + std::string(section) + "[" +
                std::to_string(item) + "]";
            if (!objects[item].is_object()) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH", path,
                    path + " must be an object");
                continue;
            }
            const auto type = component_type_for(section, objects[item]);
            if (!type.has_value()) {
                add_diagnostic(
                    diagnostics, "MISSING_REQUIRED_PROPERTY", path + ".type",
                    path + " is missing required property: type");
                continue;
            }
            const auto definition = definitions.find(*type);
            if (definition == definitions.end()) {
                add_diagnostic(
                    diagnostics, "UNSUPPORTED_VALUE", path + ".type",
                    path + " uses unsupported component type " + *type);
                continue;
            }
            Json normalized_object = objects[item];
            if (normalized_object.contains("type") &&
                normalized_object.at("type").is_string() &&
                normalized_object.at("type") != *type) {
                normalized_object["type"] = *type;
            }
            validate_catalog_component(
                normalized_object, *definition->second, path, index,
                diagnostics);
        }
    }
    return index;
}

StateContract make_state_contract(
    const std::initializer_list<
        std::pair<std::string_view, StateValueKind>> fields,
    const std::initializer_list<std::string_view> required,
    const std::initializer_list<std::string_view> numeric_arrays = {},
    const std::initializer_list<std::string_view> node_state_arrays = {}) {
    StateContract result;
    for (const auto& [name, kind] : fields) {
        result.fields.emplace(name, kind);
    }
    for (const std::string_view name : required) {
        result.required.emplace_back(name);
    }
    for (const std::string_view name : numeric_arrays) {
        result.numeric_arrays.emplace(name);
    }
    for (const std::string_view name : node_state_arrays) {
        result.node_state_arrays.emplace(name);
    }
    return result;
}

StateContract node_state_contract(const bool include_id) {
    StateContract result = make_state_contract(
        {{"state_basis", StateValueKind::string},
         {"pressure_pa", StateValueKind::number},
         {"void_fraction", StateValueKind::number},
         {"vapor_enthalpy_j_kg", StateValueKind::number},
         {"liquid_enthalpy_j_kg", StateValueKind::number},
         {"temperature_k", StateValueKind::number},
         {"vapor_temperature_k", StateValueKind::number},
         {"liquid_temperature_k", StateValueKind::number},
         {"equilibrium_vapor_mass_fraction", StateValueKind::number}},
        {"pressure_pa"});
    if (include_id) {
        result.fields.emplace("id", StateValueKind::string);
        result.required.emplace_back("id");
    }
    return result;
}

std::optional<StateContract> device_state_contract(
    const std::string_view type) {
    if (type=="reactor_point_kinetics_v1") {
        return make_state_contract({{"id",StateValueKind::string},{"fission_power_w",StateValueKind::number},
            {"precursor_1_power_w",StateValueKind::number},{"precursor_2_power_w",StateValueKind::number},
            {"precursor_3_power_w",StateValueKind::number},{"precursor_4_power_w",StateValueKind::number},
            {"precursor_5_power_w",StateValueKind::number},{"precursor_6_power_w",StateValueKind::number},
            {"decay_heat_inventory_w",StateValueKind::number},{"fuel_temperature_k",StateValueKind::number},
            {"structure_temperature_k",StateValueKind::number},{"reactivity_pcm",StateValueKind::number},
            {"thermal_power_w",StateValueKind::number}},
            {"id","fission_power_w","fuel_temperature_k","structure_temperature_k"});
    }
    if (type=="heat_pipe_v1") {
        return make_state_contract({{"id",StateValueKind::string},{"evaporator_temperature_k",StateValueKind::number},
            {"condenser_temperature_k",StateValueKind::number},{"axial_heat_flow_w",StateValueKind::number}},
            {"id","evaporator_temperature_k","condenser_temperature_k"});
    }
    if (type == "actuated_regulating_valve_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"opening", StateValueKind::number}},
            {"id", "opening"});
    }
    if (type == "check_valve_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"open", StateValueKind::boolean}},
            {"id", "open"});
    }
    if (type == "double_inertia_torsional_shaft_v1") {
        StateContract result = make_state_contract(
            {{"id", StateValueKind::string},
             {"driver_speed_rpm", StateValueKind::number},
             {"load_speed_rpm", StateValueKind::number},
             {"driver_speed_rad_s", StateValueKind::number},
             {"load_speed_rad_s", StateValueKind::number},
             {"relative_angle_rad", StateValueKind::number},
             {"driver_brake_reaction_torque_nm", StateValueKind::number},
             {"load_brake_reaction_torque_nm", StateValueKind::number},
             {"brake_command_state", StateValueKind::number},
             {"brake_locked_state", StateValueKind::number}},
            {"id", "relative_angle_rad"});
        result.exactly_one.push_back(
            {"driver_speed_rpm", "driver_speed_rad_s"});
        result.exactly_one.push_back(
            {"load_speed_rpm", "load_speed_rad_s"});
        return result;
    }
    if (type == "two_phase_control_volume_v1") {
        return node_state_contract(true);
    }
    if (type == "immersed_reboiler_v1") {
        auto result=make_state_contract({{"id",StateValueKind::string},{"hot",StateValueKind::object},
            {"cold",StateValueKind::object},{"wall_temperature_k",StateValueKind::number},{"heat_flow_w",StateValueKind::array}},
            {"id","hot","cold","wall_temperature_k"},{"heat_flow_w"});
        result.node_state_objects={"hot","cold"};
        return result;
    }
    if (type == "single_phase_compressible_control_volume_v1") {
        StateContract result = make_state_contract(
            {{"id", StateValueKind::string},
             {"state_basis", StateValueKind::string},
             {"pressure_pa", StateValueKind::number},
             {"temperature_k", StateValueKind::number},
             {"specific_enthalpy_j_kg", StateValueKind::number}},
            {"id", "pressure_pa"});
        result.exactly_one.push_back(
            {"temperature_k", "specific_enthalpy_j_kg"});
        return result;
    }
    if (type == "electric_heater_v1" || type == "single_phase_heat_receiver_v1") {
        StateContract result = make_state_contract(
            {{"id", StateValueKind::string},
             {"state_basis", StateValueKind::string},
             {"pressure_pa", StateValueKind::number},
             {"temperature_k", StateValueKind::number},
             {"specific_enthalpy_j_kg", StateValueKind::number},
             {"structure_temperature_k", StateValueKind::number}},
            {"id", "pressure_pa"});
        result.exactly_one.push_back(
            {"temperature_k", "specific_enthalpy_j_kg"});
        return result;
    }
    if (type == "surge_tank_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"cover_gas_pressure_pa", StateValueKind::number},
             {"liquid_level_m", StateValueKind::number},
             {"liquid_temperature_k", StateValueKind::number}},
            {"id", "cover_gas_pressure_pa", "liquid_level_m",
             "liquid_temperature_k"});
    }
    if (type == "deaerator_v1" || type == "flash_tank_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"pressure_pa", StateValueKind::number},
             {"liquid_level_fraction", StateValueKind::number}},
            {"id", "pressure_pa", "liquid_level_fraction"});
    }
    if (type == "thermal_capacitance_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"temperature_k", StateValueKind::number}},
            {"id", "temperature_k"});
    }
    return std::nullopt;
}

std::optional<StateContract> connection_state_contract(
    const std::string_view type,
    const bool condenser_noncondensable_gas_enabled = false) {
    if (type == "ideal_shaft_connection_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"transmitted_torque_nm", StateValueKind::number}},
            {"id", "transmitted_torque_nm"});
    }
    if (type == "two_phase_flow_connection_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"mass_flow_kg_s", StateValueKind::number}},
            {"id", "mass_flow_kg_s"});
    }
    if (type == "single_phase_compressible_flow_connection_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"mass_flow_kg_s", StateValueKind::number}},
            {"id", "mass_flow_kg_s"});
    }
    if (type == "finite_thermal_connection_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"heat_flow_w", StateValueKind::number}},
            {"id", "heat_flow_w"});
    }
    if (type == "steam_turbine_stage_group_v1" ||
        type == "centrifugal_pump_v1" ||
        type == "compressible_gas_compressor_v1" ||
        type == "compressible_gas_turbine_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"mass_flow_kg_s", StateValueKind::number},
             {"transmitted_torque_nm", StateValueKind::number}},
            {"id", "mass_flow_kg_s", "transmitted_torque_nm"});
    }
    if (type == "moisture_separator_reheater_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"wet_steam_inlet_mass_flow_kg_s", StateValueKind::number},
             {"separated_drain_mass_flow_kg_s", StateValueKind::number},
             {"reheated_steam_mass_flow_kg_s", StateValueKind::number},
             {"heating_steam_mass_flow_kg_s", StateValueKind::number},
             {"heating_drain_mass_flow_kg_s", StateValueKind::number}},
            {"id", "wet_steam_inlet_mass_flow_kg_s",
             "separated_drain_mass_flow_kg_s",
             "reheated_steam_mass_flow_kg_s",
             "heating_steam_mass_flow_kg_s",
             "heating_drain_mass_flow_kg_s"});
    }
    if (type == "closed_feedwater_heater_v1") {
        return make_state_contract(
            {{"id", StateValueKind::string},
             {"extraction_steam_mass_flow_kg_s", StateValueKind::number},
             {"drain_mass_flow_kg_s", StateValueKind::number},
             {"feedwater_inlet_mass_flow_kg_s", StateValueKind::number},
             {"feedwater_outlet_mass_flow_kg_s", StateValueKind::number},
             {"shell_pressure_pa", StateValueKind::number},
             {"drain_liquid_level_fraction", StateValueKind::number}},
            {"id", "extraction_steam_mass_flow_kg_s",
             "drain_mass_flow_kg_s",
             "feedwater_inlet_mass_flow_kg_s",
             "feedwater_outlet_mass_flow_kg_s"});
    }
    if (type == "once_through_steam_generator_v1") {
        StateContract result = make_state_contract(
            {{"id", StateValueKind::string},
             {"primary_mass_flow_kg_s", StateValueKind::number},
             {"secondary_face_mass_flow_kg_s", StateValueKind::array},
             {"secondary_segment_states", StateValueKind::array},
             {"primary_state_basis", StateValueKind::string},
             {"primary_segment_outlet_temperature_k", StateValueKind::array},
             {"primary_segment_outlet_enthalpy_j_kg", StateValueKind::array},
             {"wall_temperature_k", StateValueKind::array}},
            {"id", "primary_mass_flow_kg_s", "secondary_face_mass_flow_kg_s",
             "secondary_segment_states",
             "wall_temperature_k"},
            {"secondary_face_mass_flow_kg_s",
             "primary_segment_outlet_temperature_k",
             "primary_segment_outlet_enthalpy_j_kg", "wall_temperature_k"},
            {"secondary_segment_states"});
        result.exactly_one.push_back({
            "primary_segment_outlet_temperature_k",
            "primary_segment_outlet_enthalpy_j_kg"});
        return result;
    }
    if (type == "two_stream_heat_exchanger_v1" ||
        type == "drain_cooler_v1" ||
        type == "multi_medium_recuperator_v1" ||
        type == "multi_medium_heat_exchanger_v1") {
        StateContract result = make_state_contract(
            {{"id", StateValueKind::string},
             {"hot_mass_flow_kg_s", StateValueKind::number},
             {"cold_mass_flow_kg_s", StateValueKind::number},
             {"hot_state_basis", StateValueKind::string},
             {"cold_state_basis", StateValueKind::string},
             {"hot_segment_outlet_temperature_k", StateValueKind::array},
             {"cold_segment_outlet_temperature_k", StateValueKind::array},
             {"hot_segment_outlet_enthalpy_j_kg", StateValueKind::array},
             {"cold_segment_outlet_enthalpy_j_kg", StateValueKind::array},
             {"wall_temperature_k", StateValueKind::array}},
            {"id", "hot_mass_flow_kg_s", "cold_mass_flow_kg_s",
             "wall_temperature_k"},
            {"hot_segment_outlet_temperature_k",
             "cold_segment_outlet_temperature_k",
             "hot_segment_outlet_enthalpy_j_kg",
             "cold_segment_outlet_enthalpy_j_kg", "wall_temperature_k"});
        result.exactly_one.push_back({
            "hot_segment_outlet_temperature_k",
            "hot_segment_outlet_enthalpy_j_kg"});
        result.exactly_one.push_back({
            "cold_segment_outlet_temperature_k",
            "cold_segment_outlet_enthalpy_j_kg"});
        return result;
    }
    if (type == "shell_and_tube_surface_condenser_v1") {
        const auto pressure_fields = condenser_noncondensable_gas_enabled
            ? std::initializer_list<std::pair<const char*, StateValueKind>>{
                  {"steam_partial_pressure_pa", StateValueKind::number},
                  {"noncondensable_partial_pressure_pa",
                   StateValueKind::number}}
            : std::initializer_list<std::pair<const char*, StateValueKind>>{
                  {"shell_pressure_pa", StateValueKind::number}};
        std::unordered_map<std::string, StateValueKind> fields{
            {"id", StateValueKind::string},
            {"hotwell_level_fraction", StateValueKind::number},
            {"hotwell_liquid_mass_kg", StateValueKind::number},
            {"steam_mass_flow_kg_s", StateValueKind::number},
            {"condensate_mass_flow_kg_s", StateValueKind::number},
            {"cooling_water_mass_flow_kg_s", StateValueKind::number},
            {"cooling_water_state_basis", StateValueKind::string},
            {"cooling_water_segment_outlet_temperature_k",
             StateValueKind::array},
            {"cooling_water_segment_outlet_enthalpy_j_kg",
             StateValueKind::array},
            {"wall_temperature_k", StateValueKind::array}};
        fields.insert(pressure_fields.begin(), pressure_fields.end());
        StateContract result;
        result.fields = std::move(fields);
        result.required = {
            "id", "steam_mass_flow_kg_s",
            "condensate_mass_flow_kg_s", "cooling_water_mass_flow_kg_s",
            "wall_temperature_k"};
        result.exactly_one.push_back(
            {"hotwell_level_fraction", "hotwell_liquid_mass_kg"});
        if (condenser_noncondensable_gas_enabled) {
            // Package export retains the exact solved mass; the visible input
            // remains partial pressure rather than an absolute inventory.
            result.fields.emplace("noncondensable_gas_mass_kg", StateValueKind::number);
            result.required.push_back("steam_partial_pressure_pa");
            result.required.push_back("noncondensable_partial_pressure_pa");
        } else {
            result.required.push_back("shell_pressure_pa");
        }
        result.numeric_arrays = {
            "cooling_water_segment_outlet_temperature_k",
            "cooling_water_segment_outlet_enthalpy_j_kg",
            "wall_temperature_k"};
        result.exactly_one.push_back({
            "cooling_water_segment_outlet_temperature_k",
            "cooling_water_segment_outlet_enthalpy_j_kg"});
        return result;
    }
    if (type == "pwr_u_tube_natural_circulation_steam_generator_v1") {
        StateContract result;
        for (const std::string_view field :
             {"id", "secondary_pressure_pa",
              "secondary_liquid_level_fraction", "secondary_liquid_mass_kg",
              "preheater_liquid_inventory_factor", "preheater_liquid_mass_kg",
              "secondary_internal_state_basis",
              "preheater_liquid_enthalpy_j_kg",
              "separator_liquid_inventory_factor", "separator_liquid_mass_kg",
              "separator_liquid_enthalpy_j_kg", "downcomer_liquid_mass_kg",
              "downcomer_liquid_fill_fraction",
              "downcomer_liquid_enthalpy_j_kg",
              "separator_vapor_pressure_pa",
              "separator_vapor_enthalpy_j_kg",
              "separator_outlet_vapor_mass_fraction",
              "primary_mass_flow_kg_s", "feedwater_mass_flow_kg_s",
              "steam_mass_flow_kg_s", "blowdown_mass_flow_kg_s",
              "circulation_mass_flow_kg_s"}) {
            result.fields.emplace(
                field,
                (field == "id" || field == "secondary_internal_state_basis")
                    ? StateValueKind::string
                               : StateValueKind::number);
            if (field != "secondary_internal_state_basis" &&
                field != "secondary_liquid_level_fraction" &&
                field != "secondary_liquid_mass_kg" &&
                field != "preheater_liquid_inventory_factor" &&
                field != "preheater_liquid_mass_kg" &&
                field != "separator_liquid_inventory_factor" &&
                field != "separator_liquid_mass_kg" &&
                field != "downcomer_liquid_fill_fraction" &&
                field != "downcomer_liquid_mass_kg" &&
                field != "preheater_liquid_enthalpy_j_kg" &&
                field != "separator_liquid_enthalpy_j_kg" &&
                field != "downcomer_liquid_enthalpy_j_kg" &&
                field != "separator_vapor_enthalpy_j_kg") {
                result.required.emplace_back(field);
            }
        }
        result.exactly_one.push_back(
            {"secondary_liquid_level_fraction", "secondary_liquid_mass_kg"});
        result.exactly_one.push_back(
            {"preheater_liquid_inventory_factor", "preheater_liquid_mass_kg"});
        result.exactly_one.push_back(
            {"separator_liquid_inventory_factor", "separator_liquid_mass_kg"});
        result.exactly_one.push_back(
            {"downcomer_liquid_fill_fraction", "downcomer_liquid_mass_kg"});
        for (const std::string_view field :
             {"preheater_liquid_temperature_k",
              "separator_liquid_temperature_k",
              "downcomer_liquid_temperature_k",
              "separator_vapor_temperature_k"}) {
            result.fields.emplace(field, StateValueKind::number);
        }
        result.fields.emplace("primary_state_basis", StateValueKind::string);
        for (const std::string_view field :
             {"riser_segment_void_fraction",
              "primary_segment_outlet_temperature_k",
              "primary_segment_outlet_enthalpy_j_kg", "wall_temperature_k"}) {
            result.fields.emplace(field, StateValueKind::array);
            if (field != "primary_segment_outlet_temperature_k" &&
                field != "primary_segment_outlet_enthalpy_j_kg") {
                result.required.emplace_back(field);
            }
            result.numeric_arrays.emplace(field);
        }
        for (const auto& pair : std::array{
                 std::array<std::string, 2>{
                     "preheater_liquid_temperature_k",
                     "preheater_liquid_enthalpy_j_kg"},
                 std::array<std::string, 2>{
                     "separator_liquid_temperature_k",
                     "separator_liquid_enthalpy_j_kg"},
                 std::array<std::string, 2>{
                     "downcomer_liquid_temperature_k",
                     "downcomer_liquid_enthalpy_j_kg"},
                 std::array<std::string, 2>{
                     "separator_vapor_temperature_k",
                     "separator_vapor_enthalpy_j_kg"},
                 std::array<std::string, 2>{
                     "primary_segment_outlet_temperature_k",
                     "primary_segment_outlet_enthalpy_j_kg"}}) {
            result.exactly_one.emplace_back(pair.begin(), pair.end());
        }
        return result;
    }
    return std::nullopt;
}

bool matches_state_kind(const Json& value, const StateValueKind kind) {
    switch (kind) {
    case StateValueKind::string:
        return value.is_string() &&
            !value.get_ref<const std::string&>().empty();
    case StateValueKind::number:
        return value.is_number() && std::isfinite(value.get<double>());
    case StateValueKind::boolean:
        return value.is_boolean();
    case StateValueKind::array:
        return value.is_array();
    case StateValueKind::object:
        return value.is_object();
    }
    return false;
}

void validate_state_object(
    const Json& state,
    const StateContract& contract,
    const std::string& path,
    Json& diagnostics) {
    if (!state.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", path,
            path + " must be an object");
        return;
    }
    for (const auto& [key, value] : state.items()) {
        const auto field = contract.fields.find(key);
        if (field == contract.fields.end()) {
            add_diagnostic(
                diagnostics, "UNEXPECTED_PROPERTY", path + "." + key,
                path + " has an unexpected property: " + key);
        } else if (!matches_state_kind(value, field->second)) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH", path + "." + key,
                path + "." + key + " has an invalid value type");
        }
    }
    for (const std::string& required : contract.required) {
        if (!state.contains(required)) {
            add_diagnostic(
                diagnostics, "MISSING_REQUIRED_PROPERTY",
                path + "." + required,
                path + " is missing required property: " + required);
        }
    }
    for (const auto& group : contract.exactly_one) {
        const std::size_t count = std::ranges::count_if(
            group,
            [&state](const std::string& field) {
                return state.contains(field);
            });
        if (count != 1U) {
            add_diagnostic(
                diagnostics, "CONDITIONAL_REQUIREMENT", path,
                path + " requires exactly one engineering input in a field group");
        }
    }
    for (const std::string& field : contract.numeric_arrays) {
        if (!state.contains(field) || !state.at(field).is_array()) {
            continue;
        }
        for (std::size_t item = 0U; item < state.at(field).size(); ++item) {
            const Json& value = state.at(field)[item];
            if (!value.is_number() || !std::isfinite(value.get<double>())) {
                add_diagnostic(
                    diagnostics, "TYPE_MISMATCH",
                    path + "." + field + "[" + std::to_string(item) + "]",
                    path + "." + field + " entries must be finite numbers");
            }
        }
    }
    for (const std::string& field : contract.node_state_objects) {
        if (state.contains(field)) validate_state_object(state.at(field),node_state_contract(false),path+"."+field,diagnostics);
    }
    for (const std::string& field : contract.node_state_arrays) {
        if (!state.contains(field) || !state.at(field).is_array()) {
            continue;
        }
        const StateContract segment_contract = node_state_contract(false);
        for (std::size_t item = 0U; item < state.at(field).size(); ++item) {
            validate_state_object(
                state.at(field)[item], segment_contract,
                path + "." + field + "[" + std::to_string(item) + "]",
                diagnostics);
        }
    }
}

void validate_state_references(
    const Json& states,
    const std::unordered_set<std::string>& expected_ids,
    const std::string& path,
    Json& diagnostics) {
    if (!states.is_array()) {
        return;
    }
    std::unordered_set<std::string> seen;
    for (std::size_t item = 0U; item < states.size(); ++item) {
        if (!states[item].is_object() || !states[item].contains("id") ||
            !states[item].at("id").is_string()) {
            continue;
        }
        const std::string id = states[item].at("id");
        const std::string id_path =
            path + "[" + std::to_string(item) + "].id";
        if (!expected_ids.contains(id)) {
            add_diagnostic(
                diagnostics, "UNKNOWN_REFERENCE", id_path,
                id_path + " references an unknown model object: " + id);
        }
        if (!seen.insert(id).second) {
            add_diagnostic(
                diagnostics, "DUPLICATE_ID", id_path,
                id_path + " duplicates initial state id: " + id);
        }
    }
}

void validate_initial_structure(
    const Json& initial,
    const ModelIndex& model_index,
    Json& diagnostics) {
    if (!initial.is_object()) {
        add_diagnostic(
            diagnostics, "TYPE_MISMATCH", "initial_condition",
            "initial_condition must be an object");
        return;
    }
    validate_only_fields(
        initial,
        {"schema_version", "units", "pipe_segment_states", "flow_states",
         "wall_states", "device_states", "connection_states"},
        "initial_condition", diagnostics);
    const Json* schema = required_field(
        initial, "schema_version", "initial_condition", diagnostics);
    if (schema != nullptr && !is_integer_one(*schema)) {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE",
            "initial_condition.schema_version",
            "initial_condition.schema_version must be integer 1");
    }
    const Json* units = required_field(
        initial, "units", "initial_condition", diagnostics);
    if (units != nullptr && (!units->is_string() || *units != "SI")) {
        add_diagnostic(
            diagnostics, "UNSUPPORTED_VALUE", "initial_condition.units",
            "initial_condition.units must be SI");
    }
    for (const std::string_view section : {"pipe_segment_states", "flow_states"}) {
        const Json* value = required_field(
            initial, section, "initial_condition", diagnostics);
        if (value != nullptr && !value->is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "initial_condition." + std::string(section),
                "initial_condition." + std::string(section) +
                    " must be an array");
        }
    }
    for (const std::string_view section :
         {"wall_states", "device_states", "connection_states"}) {
        if (initial.contains(section) && !initial.at(section).is_array()) {
            add_diagnostic(
                diagnostics, "TYPE_MISMATCH",
                "initial_condition." + std::string(section),
                "initial_condition." + std::string(section) +
                    " must be an array");
        }
    }

    const auto validate_count = [&initial, &model_index, &diagnostics](
                                    const std::string_view state_section,
                                    const std::string_view model_section) {
        if (!initial.contains(state_section) ||
            !initial.at(state_section).is_array()) {
            return;
        }
        const auto expected = model_index.ids.find(std::string(model_section));
        const std::size_t expected_count = expected == model_index.ids.end()
            ? 0U
            : expected->second.size();
        if (initial.at(state_section).size() != expected_count) {
            add_diagnostic(
                diagnostics, "STATE_COUNT_MISMATCH",
                "initial_condition." + std::string(state_section),
                "initial_condition." + std::string(state_section) +
                    " count does not match model." +
                    std::string(model_section));
        }
    };
    validate_count("pipe_segment_states", "pipe_segments");
    validate_count("flow_states", "flow_paths");
    validate_count("wall_states", "heat_walls");
    validate_count("device_states", "devices");
    validate_count("connection_states", "connections");

    const auto ids_for = [&model_index](const std::string_view section)
        -> const std::unordered_set<std::string>& {
        static const std::unordered_set<std::string> empty;
        const auto found = model_index.ids.find(std::string(section));
        return found == model_index.ids.end() ? empty : found->second;
    };
    if (initial.contains("pipe_segment_states") &&
        initial.at("pipe_segment_states").is_array()) {
        const StateContract contract = node_state_contract(true);
        const Json& states = initial.at("pipe_segment_states");
        for (std::size_t item = 0U; item < states.size(); ++item) {
            validate_state_object(
                states[item], contract,
                "initial_condition.pipe_segment_states[" + std::to_string(item) + "]",
                diagnostics);
        }
        validate_state_references(
            states, ids_for("pipe_segments"), "initial_condition.pipe_segment_states",
            diagnostics);
    }
    if (initial.contains("flow_states") &&
        initial.at("flow_states").is_array()) {
        StateContract contract = make_state_contract(
            {{"id", StateValueKind::string},
             {"mass_flow_kg_s", StateValueKind::number},
             {"mixture_velocity_m_s", StateValueKind::number},
             {"velocity_reference_pipe_segment", StateValueKind::string}},
            {"id"});
        contract.exactly_one.push_back(
            {"mass_flow_kg_s", "mixture_velocity_m_s"});
        const Json& states = initial.at("flow_states");
        for (std::size_t item = 0U; item < states.size(); ++item) {
            validate_state_object(
                states[item], contract,
                "initial_condition.flow_states[" + std::to_string(item) + "]",
                diagnostics);
            if (states[item].is_object() &&
                states[item].contains("mixture_velocity_m_s") &&
                !states[item].contains("velocity_reference_pipe_segment")) {
                add_diagnostic(
                    diagnostics, "CONDITIONAL_REQUIREMENT",
                    "initial_condition.flow_states[" +
                        std::to_string(item) + "].velocity_reference_pipe_segment",
                    "velocity_reference_pipe_segment is required with mixture velocity");
            }
        }
        validate_state_references(
            states, ids_for("flow_paths"), "initial_condition.flow_states",
            diagnostics);
    }
    if (initial.contains("wall_states") &&
        initial.at("wall_states").is_array()) {
        const StateContract contract = make_state_contract(
            {{"id", StateValueKind::string},
             {"temperature_k", StateValueKind::number}},
            {"id", "temperature_k"});
        const Json& states = initial.at("wall_states");
        for (std::size_t item = 0U; item < states.size(); ++item) {
            validate_state_object(
                states[item], contract,
                "initial_condition.wall_states[" + std::to_string(item) + "]",
                diagnostics);
        }
        validate_state_references(
            states, ids_for("heat_walls"), "initial_condition.wall_states",
            diagnostics);
    }
    const auto validate_typed_states = [&diagnostics](
                                           const Json& states,
                                           const auto& type_by_id,
                                           const auto contract_for,
                                           const std::string& path) {
        for (std::size_t item = 0U; item < states.size(); ++item) {
            if (!states[item].is_object() || !states[item].contains("id") ||
                !states[item].at("id").is_string()) {
                StateContract id_only = make_state_contract(
                    {{"id", StateValueKind::string}}, {"id"});
                validate_state_object(
                    states[item], id_only,
                    path + "[" + std::to_string(item) + "]", diagnostics);
                continue;
            }
            const std::string id = states[item].at("id");
            const auto type = type_by_id.find(id);
            if (type == type_by_id.end()) {
                continue;
            }
            const auto contract = contract_for(type->second, id);
            if (contract.has_value()) {
                validate_state_object(
                    states[item], *contract,
                    path + "[" + std::to_string(item) + "]", diagnostics);
            }
        }
    };
    if (initial.contains("device_states") &&
        initial.at("device_states").is_array()) {
        const Json& states = initial.at("device_states");
        validate_typed_states(
            states, model_index.device_types,
            [](const std::string_view type, const std::string_view) {
                return device_state_contract(type);
            },
            "initial_condition.device_states");
        validate_state_references(
            states, ids_for("devices"), "initial_condition.device_states",
            diagnostics);
    }
    if (initial.contains("connection_states") &&
        initial.at("connection_states").is_array()) {
        const Json& states = initial.at("connection_states");
        validate_typed_states(
            states, model_index.connection_types,
            [&model_index](
                const std::string_view type,
                const std::string_view id) {
                return connection_state_contract(
                    type,
                    model_index.condensers_with_noncondensable_gas.contains(
                        std::string(id)));
            },
            "initial_condition.connection_states");
        validate_state_references(
            states, ids_for("connections"),
            "initial_condition.connection_states", diagnostics);
    }
}

}  // namespace

nlohmann::json make_model_source_validation_report(
    const nlohmann::json& model_document,
    const nlohmann::json& initial_condition_document) {
    Json report{
        {"schema_version", 1},
        {"report_type", "pts_model_source_validation"},
        {"validation_mode", "multi_error_preflight_then_production_compiler"},
        {"valid", false},
        {"diagnostics", Json::array()},
    };
    if (model_document.is_object() && model_document.contains("model_id") &&
        model_document.at("model_id").is_string()) {
        report["model_id"] = model_document.at("model_id");
    }

    Json& diagnostics = report["diagnostics"];
    Json normalized_model;
    try {
        normalized_model =
            normalize_model_authoring_document(model_document);
    } catch (const ModelAuthoringError& error) {
        diagnostics.push_back({
            {"code", "AUTHORING_SEMANTICS"},
            {"path", "model"},
            {"message", error.what()},
        });
        report["diagnostic_count"] = diagnostics.size();
        return report;
    }
    const ModelIndex index =
        validate_model_structure(normalized_model, diagnostics);
    validate_initial_structure(
        initial_condition_document, index, diagnostics);
    if (!diagnostics.empty()) {
        report["diagnostic_count"] = diagnostics.size();
        return report;
    }

    try {
        const CompiledNetwork compiled = compile_minimal_network(
            normalized_model, initial_condition_document);
        const std::size_t connection_count = compiled.connection_ids.size();
        const std::size_t block_count = compiled.network.equation_blocks.size();
        report["valid"] = true;
        report["model_id"] = compiled.model_id;
        report["summary"] = {
            {"pipe_segment_count", compiled.network.nodes.size()},
            {"fluid_system_count", compiled.fluid_systems.size()},
            {"flow_path_count", compiled.network.flows.size()},
            {"heat_wall_count", compiled.network.heat_walls.size()},
            {"physical_device_count", block_count - connection_count},
            {"physical_connection_count", connection_count},
            {"device_scalar_count", compiled.initial_state.device_values.size()},
        };
    } catch (const ModelCompileError& error) {
        diagnostics.push_back(compiler_diagnostic(error.what()));
    }
    report["diagnostic_count"] = diagnostics.size();
    return report;
}

}  // namespace pts::model
