#include "pts/model/authoring_semantics.hpp"

#include <string_view>
#include <unordered_map>
#include <utility>

namespace pts::model {
namespace {

using Json = nlohmann::json;

[[noreturn]] void authoring_fail(const std::string& message) {
    throw ModelAuthoringError(message);
}

std::string require_non_empty_string(
    const Json& object,
    const std::string_view field,
    const std::string& context) {
    if (!object.contains(field) || !object.at(field).is_string() ||
        object.at(field).get_ref<const std::string&>().empty()) {
        authoring_fail(
            context + "." + std::string(field) +
            " must be a non-empty string");
    }
    return object.at(field).get<std::string>();
}

struct FluidSystems {
    bool explicitly_declared{};
    std::unordered_map<std::string, std::string> media;
};

FluidSystems index_fluid_systems(const Json& model) {
    FluidSystems result;
    if (!model.contains("fluid_systems")) {
        result.media.emplace("default_water_steam", "water_steam");
        return result;
    }
    result.explicitly_declared = true;
    const Json& systems = model.at("fluid_systems");
    if (!systems.is_array()) {
        authoring_fail("model.fluid_systems must be an array");
    }
    for (std::size_t index = 0U; index < systems.size(); ++index) {
        const std::string context =
            "model.fluid_systems[" + std::to_string(index) + "]";
        if (!systems[index].is_object()) {
            authoring_fail(context + " must be an object");
        }
        const std::string id =
            require_non_empty_string(systems[index], "id", context);
        const std::string medium =
            require_non_empty_string(systems[index], "medium", context);
        if (!result.media.emplace(id, medium).second) {
            authoring_fail(context + " duplicates fluid-system id " + id);
        }
    }
    return result;
}

std::string resolve_medium(
    const Json& object,
    const std::string& context,
    const FluidSystems& systems) {
    if (object.contains("fluid_system")) {
        const std::string id =
            require_non_empty_string(object, "fluid_system", context);
        const auto found = systems.media.find(id);
        if (found == systems.media.end()) {
            authoring_fail(
                context + ".fluid_system references unknown system " + id);
        }
        return found->second;
    }
    if (!systems.explicitly_declared) {
        return "water_steam";
    }
    const std::string* unique_water_medium = nullptr;
    for (const auto& [id, medium] : systems.media) {
        static_cast<void>(id);
        if (medium != "water_steam") {
            continue;
        }
        if (unique_water_medium != nullptr) {
            authoring_fail(
                context +
                " omits fluid_system while multiple water/steam systems are declared");
        }
        unique_water_medium = &medium;
    }
    if (unique_water_medium == nullptr) {
        authoring_fail(
            context +
            " must specify fluid_system because no default water/steam system exists");
    }
    return *unique_water_medium;
}

std::string optional_choice(
    const Json& object,
    const std::string_view field,
    const std::string_view fallback,
    const std::string& context) {
    if (!object.contains(field)) {
        return std::string(fallback);
    }
    return require_non_empty_string(object, field, context);
}

void validate_phase_model(
    const std::string& medium,
    const std::string& equation_model,
    const std::string& phase_model,
    const std::string& context) {
    if (equation_model == "two_phase_five_equation") {
        if (medium != "water_steam") {
            authoring_fail(
                context +
                " cannot use two_phase_five_equation with medium " + medium);
        }
        if (phase_model != "auto" && phase_model != "two_phase") {
            authoring_fail(
                context +
                " water/steam five-equation model currently accepts phase_model auto or two_phase");
        }
        return;
    }
    if (equation_model != "single_phase_compressible") {
        authoring_fail(
            context + ".equation_model has unsupported value " +
            equation_model);
    }
    if (medium == "helium_xenon_mixture") {
        if (phase_model != "auto" && phase_model != "single_phase_gas") {
            authoring_fail(
                context +
                " helium-xenon model accepts phase_model auto or single_phase_gas");
        }
        return;
    }
    if (medium == "carbon_dioxide") {
        if (phase_model != "auto" && phase_model != "single_phase_gas" &&
            phase_model != "single_phase_supercritical") {
            authoring_fail(
                context +
                " carbon-dioxide model accepts auto, single_phase_gas, or single_phase_supercritical");
        }
        return;
    }
    authoring_fail(
        context +
        " single_phase_compressible is not available for medium " + medium);
}

std::string resolve_equation_model(
    const std::string& requested,
    const std::string& medium,
    const std::string& context) {
    if (requested == "auto") {
        if (medium == "water_steam") {
            return "two_phase_five_equation";
        }
        if (medium == "helium_xenon_mixture" ||
            medium == "carbon_dioxide") {
            return "single_phase_compressible";
        }
        authoring_fail(
            context + " cannot resolve equation_model for medium " + medium);
    }
    if (requested != "two_phase_five_equation" &&
        requested != "single_phase_compressible") {
        authoring_fail(
            context + ".equation_model has unsupported value " + requested);
    }
    return requested;
}

void normalize_section(
    Json& model,
    const std::string_view section,
    const FluidSystems& systems) {
    if (!model.contains(section)) {
        return;
    }
    Json& objects = model.at(section);
    if (!objects.is_array()) {
        return;
    }
    for (std::size_t index = 0U; index < objects.size(); ++index) {
        Json& object = objects[index];
        if (!object.is_object()) {
            continue;
        }
        const std::string context =
            "model." + std::string(section) + "[" +
            std::to_string(index) + "]";
        const bool has_internal_type = object.contains("type");
        const bool has_engineering_type = object.contains("engineering_type");
        const bool has_authoring_option = object.contains("equation_model") ||
            object.contains("phase_model");
        if (has_internal_type) {
            if (has_engineering_type || has_authoring_option) {
                authoring_fail(
                    context +
                    " must use either explicit type or engineering authoring fields, not both");
            }
            continue;
        }
        if (!has_engineering_type) {
            if (has_authoring_option) {
                authoring_fail(
                    context +
                    " equation_model/phase_model requires engineering_type");
            }
            continue;
        }

        const std::string engineering_type =
            require_non_empty_string(object, "engineering_type", context);
        const bool is_device = section == "devices";
        if ((is_device && engineering_type != "control_volume") ||
            (!is_device && engineering_type != "flow_connection")) {
            authoring_fail(
                context + ".engineering_type has unsupported value " +
                engineering_type);
        }
        const std::string medium = resolve_medium(object, context, systems);
        const std::string requested_equation = optional_choice(
            object, "equation_model", "auto", context);
        const std::string equation_model = resolve_equation_model(
            requested_equation, medium, context);
        const std::string phase_model = optional_choice(
            object, "phase_model", "auto", context);
        validate_phase_model(
            medium, equation_model, phase_model, context);

        if (is_device) {
            object["type"] = equation_model == "two_phase_five_equation"
                ? "two_phase_control_volume_v1"
                : "single_phase_compressible_control_volume_v1";
        } else {
            object["type"] = equation_model == "two_phase_five_equation"
                ? "two_phase_flow_connection_v1"
                : "single_phase_compressible_flow_connection_v1";
        }
        object.erase("engineering_type");
        object.erase("equation_model");
        object.erase("phase_model");
    }
}

}  // namespace

ModelAuthoringError::ModelAuthoringError(std::string message)
    : std::runtime_error(std::move(message)) {}

nlohmann::json normalize_model_authoring_document(
    const nlohmann::json& model_document) {
    if (!model_document.is_object()) {
        return model_document;
    }
    Json normalized = model_document;
    const FluidSystems systems = index_fluid_systems(normalized);
    normalize_section(normalized, "devices", systems);
    normalize_section(normalized, "connections", systems);
    return normalized;
}

}  // namespace pts::model
