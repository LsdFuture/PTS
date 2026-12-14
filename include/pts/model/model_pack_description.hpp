#pragma once

#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace pts::model {

enum class ModelPackVisibility {
    internal,
    user_selectable,
};

// Logical authoring package metadata. The first implementation deliberately
// keeps all numerical models in the statically linked solver core: a model
// pack owns catalog entries, presets and examples, but is not a C++ plug-in.
struct ModelPackDescription {
    std::string_view id;
    std::string_view version;
    std::string_view display_name_zh;
    std::string_view description_zh;
    ModelPackVisibility visibility{ModelPackVisibility::internal};
    std::vector<std::string_view> required_pack_ids;
    std::vector<std::string_view> recommended_pack_ids;
    std::vector<std::string_view> component_type_ids;
    std::vector<std::string_view> working_fluid_ids;
    std::vector<std::string_view> property_backend_ids;
    std::vector<std::string_view> example_case_ids;
};

struct ModelPackResolution {
    // User-facing packs inferred directly from the model, after removing a
    // pack already supplied as a required dependency of another inferred
    // user-facing pack.
    std::vector<std::string> inferred_user_pack_ids;
    // Direct owners plus their complete required-dependency closure. Internal
    // common packs are included here.
    std::vector<std::string> resolved_pack_ids;
    // Optional combinations recommended by resolved packs but not already
    // present in the required closure.
    std::vector<std::string> recommended_pack_ids;

    bool operator==(const ModelPackResolution&) const = default;
};

[[nodiscard]] constexpr std::string_view model_pack_visibility_id(
    ModelPackVisibility value) noexcept;
[[nodiscard]] std::span<const ModelPackDescription>
model_pack_descriptions() noexcept;
[[nodiscard]] const ModelPackDescription* find_model_pack_description(
    std::string_view id) noexcept;
[[nodiscard]] const ModelPackDescription* find_model_pack_owning_component(
    std::string_view type_id) noexcept;
[[nodiscard]] const ModelPackDescription* find_model_pack_owning_working_fluid(
    std::string_view working_fluid_id) noexcept;
[[nodiscard]] const ModelPackDescription*
find_model_pack_owning_property_backend(
    std::string_view property_backend_id) noexcept;

[[nodiscard]] ModelPackResolution resolve_model_packs(
    std::span<const std::string_view> component_type_ids,
    std::span<const std::string_view> working_fluid_ids,
    std::span<const std::string_view> property_backend_ids);

// Throws std::logic_error when the built-in registry has duplicate ownership,
// unresolved dependencies or missing component coverage.
void validate_model_pack_descriptions();

constexpr std::string_view model_pack_visibility_id(
    const ModelPackVisibility value) noexcept {
    switch (value) {
    case ModelPackVisibility::internal: return "internal";
    case ModelPackVisibility::user_selectable: return "user_selectable";
    }
    return "internal";
}

}  // namespace pts::model
