#pragma once

#include <nlohmann/json.hpp>

#include <cstddef>
#include <cstdint>
#include <deque>
#include <filesystem>

namespace pts::model {

inline constexpr std::uint32_t current_editor_layout_schema_version = 1U;

struct EditorLayoutCreationOptions {
    double grid_size_px{20.0};
    bool snap_to_grid{true};
};

// Creates an empty graphical-editor sidecar associated with model.model_id.
// Source-model objects are deliberately not copied into the layout document.
[[nodiscard]] nlohmann::json make_empty_editor_layout_document(
    const nlohmann::json& model_document,
    const EditorLayoutCreationOptions& options = {});

// Upgrades a supported historical layout document to the current schema.
// Schema v0 was the development draft with canvas fields at the document root;
// it is accepted for import but is never emitted.
[[nodiscard]] nlohmann::json migrate_editor_layout_document(
    const nlohmann::json& layout_document);

// Reads and migrates a layout document. Saving validates it against the source
// model and replaces the destination through a same-directory temporary file.
[[nodiscard]] nlohmann::json load_editor_layout_document(
    const std::filesystem::path& path);

void save_editor_layout_document(
    const std::filesystem::path& path,
    const nlohmann::json& layout_document,
    const nlohmann::json& model_document);

// Validates graphical-editor placement data against a source model. The
// layout is deliberately a sidecar document: it is not consumed by the model
// compiler and is never serialized into a .simpkg solver artifact.
[[nodiscard]] nlohmann::json make_editor_layout_validation_report(
    const nlohmann::json& layout_document,
    const nlohmann::json& model_document);

// Snapshot history for layout-only edits. A replace operation records one
// user-visible edit; callers may batch pointer-move events before replacing.
class EditorLayoutHistory final {
public:
    explicit EditorLayoutHistory(
        nlohmann::json document,
        std::size_t maximum_undo_steps = 100U);

    [[nodiscard]] const nlohmann::json& document() const noexcept;
    [[nodiscard]] bool replace(nlohmann::json document);
    [[nodiscard]] bool can_undo() const noexcept;
    [[nodiscard]] bool can_redo() const noexcept;
    [[nodiscard]] bool undo();
    [[nodiscard]] bool redo();
    void mark_saved() noexcept;
    [[nodiscard]] bool has_unsaved_changes() const noexcept;
    [[nodiscard]] std::size_t undo_size() const noexcept;
    [[nodiscard]] std::size_t redo_size() const noexcept;

private:
    struct Revision {
        nlohmann::json document;
        std::uint64_t id{};
    };

    void push_undo(Revision revision);

    Revision current_;
    std::deque<Revision> undo_;
    std::deque<Revision> redo_;
    std::size_t maximum_undo_steps_{};
    std::uint64_t next_revision_id_{1U};
    std::uint64_t saved_revision_id_{};
};

}  // namespace pts::model
