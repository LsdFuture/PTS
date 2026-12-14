#pragma once

#include "pts/solver/dof_layout.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace pts::solver {

struct FlowConnection {
    std::size_t from_node{};
    std::size_t to_node{};
};

struct WallConnection {
    std::size_t node{};
};

struct SparseEntry {
    std::size_t row{};
    std::size_t column{};
};

class CscPattern {
public:
    CscPattern(
        DofLayout layout,
        std::span<const FlowConnection> flows,
        std::span<const WallConnection> walls = {});
    CscPattern(
        DofLayout layout,
        std::span<const FlowConnection> flows,
        std::span<const WallConnection> walls,
        std::span<const SparseEntry> additional_entries);

    [[nodiscard]] const DofLayout& layout() const noexcept { return layout_; }
    [[nodiscard]] std::span<const std::size_t> column_offsets() const noexcept {
        return column_offsets_;
    }
    [[nodiscard]] std::span<const std::size_t> row_indices() const noexcept {
        return row_indices_;
    }
    [[nodiscard]] std::size_t nonzero_count() const noexcept { return row_indices_.size(); }
    [[nodiscard]] std::optional<std::size_t> find_slot(
        std::size_t row,
        std::size_t column) const noexcept;

private:
    DofLayout layout_;
    std::vector<std::size_t> column_offsets_;
    std::vector<std::size_t> row_indices_;
};

class SparseSystem {
public:
    explicit SparseSystem(CscPattern pattern);

    [[nodiscard]] const CscPattern& pattern() const noexcept { return pattern_; }
    [[nodiscard]] std::span<const double> residual() const noexcept { return residual_; }
    [[nodiscard]] std::span<const double> jacobian_values() const noexcept {
        return jacobian_values_;
    }
    [[nodiscard]] std::span<double> mutable_residual() noexcept { return residual_; }
    [[nodiscard]] std::span<double> mutable_jacobian_values() noexcept {
        return jacobian_values_;
    }
    // Called at the start of an iteration. Vector storage and addresses remain stable.
    void reset_numeric() noexcept;
    // Replaces an active-equation row without changing the compiled CSC pattern.
    void clear_row(std::size_t row);
    // Accumulates an already assembled source row into a destination row.
    // The destination must contain every compiled slot used by the source.
    void add_row(std::size_t destination, std::size_t source, double scale = 1.0);
    void add_residual(std::size_t row, double contribution);
    [[nodiscard]] std::size_t jacobian_slot(std::size_t row, std::size_t column) const;
    void add_jacobian(std::size_t slot, double contribution);

private:
    CscPattern pattern_;
    std::vector<double> residual_;
    std::vector<double> jacobian_values_;
};

struct AssemblyContext {
    double step_s{};
    std::span<const double> previous_state;
    std::span<const double> candidate_state;
};

class ResidualContributor {
public:
    virtual ~ResidualContributor() = default;
    virtual void assemble(const AssemblyContext& context, SparseSystem& system) const = 0;
};

}  // namespace pts::solver
