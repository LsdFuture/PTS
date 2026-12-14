#include "pts/solver/assembly.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

namespace pts::solver {
namespace {

void add_node_rows(
    std::vector<std::set<std::size_t>>& rows_by_column,
    const DofLayout& layout,
    const std::size_t node,
    const std::size_t state_node) {
    for (std::size_t variable = 0; variable < DofLayout::node_width; ++variable) {
        const std::size_t column =
            layout.node_dof(state_node, static_cast<NodeVariable>(variable));
        for (std::size_t equation = 0; equation < DofLayout::node_width; ++equation) {
            rows_by_column[column].insert(
                layout.node_row(node, static_cast<NodeEquation>(equation)));
        }
    }
}

}  // namespace

CscPattern::CscPattern(
    const DofLayout layout,
    const std::span<const FlowConnection> flows,
    const std::span<const WallConnection> walls)
    : CscPattern(layout, flows, walls, {}) {}

CscPattern::CscPattern(
    const DofLayout layout,
    const std::span<const FlowConnection> flows,
    const std::span<const WallConnection> walls,
    const std::span<const SparseEntry> additional_entries)
    : layout_(layout) {
    if (flows.size() != layout_.flow_count()) {
        throw std::invalid_argument("flow topology count does not match solver layout");
    }
    if (walls.size() != layout_.wall_count()) {
        throw std::invalid_argument("wall topology count does not match solver layout");
    }

    std::vector<std::set<std::size_t>> rows_by_column(layout_.size());
    for (std::size_t node = 0; node < layout_.node_count(); ++node) {
        add_node_rows(rows_by_column, layout_, node, node);
    }

    for (std::size_t flow = 0; flow < flows.size(); ++flow) {
        const FlowConnection connection = flows[flow];
        if (connection.from_node >= layout_.node_count() ||
            connection.to_node >= layout_.node_count()) {
            throw std::out_of_range("flow endpoint is outside solver layout");
        }
        if (connection.from_node == connection.to_node) {
            throw std::invalid_argument("a flow may not connect a node to itself");
        }

        // Endpoint inventory/flux rows may depend on both endpoint states.
        add_node_rows(rows_by_column, layout_, connection.from_node, connection.to_node);
        add_node_rows(rows_by_column, layout_, connection.to_node, connection.from_node);

        const std::size_t flow_column = layout_.flow_dof(flow);
        for (const std::size_t node : {connection.from_node, connection.to_node}) {
            for (std::size_t equation = 0; equation < DofLayout::node_width; ++equation) {
                rows_by_column[flow_column].insert(
                    layout_.node_row(node, static_cast<NodeEquation>(equation)));
            }
        }

        const std::size_t momentum = layout_.momentum_row(flow);
        rows_by_column[flow_column].insert(momentum);
        for (const std::size_t node : {connection.from_node, connection.to_node}) {
            for (std::size_t variable = 0; variable < DofLayout::node_width; ++variable) {
                rows_by_column[layout_.node_dof(node, static_cast<NodeVariable>(variable))]
                    .insert(momentum);
            }
        }
    }

    for (std::size_t wall = 0; wall < walls.size(); ++wall) {
        const std::size_t node = walls[wall].node;
        if (node >= layout_.node_count()) {
            throw std::out_of_range("heat-wall node is outside solver layout");
        }
        const std::size_t wall_row = layout_.wall_energy_row(wall);
        const std::size_t wall_column = layout_.wall_dof(wall);
        rows_by_column[wall_column].insert(wall_row);
        rows_by_column[wall_column].insert(
            layout_.node_row(node, NodeEquation::vapor_energy));
        rows_by_column[wall_column].insert(
            layout_.node_row(node, NodeEquation::liquid_energy));
        for (std::size_t variable = 0; variable < DofLayout::node_width; ++variable) {
            rows_by_column[
                layout_.node_dof(node, static_cast<NodeVariable>(variable))]
                .insert(wall_row);
        }
    }

    for (const SparseEntry entry : additional_entries) {
        if (entry.row >= layout_.size() || entry.column >= layout_.size()) {
            throw std::out_of_range(
                "additional sparse entry is outside solver layout");
        }
        rows_by_column[entry.column].insert(entry.row);
    }

    column_offsets_.reserve(layout_.size() + 1);
    column_offsets_.push_back(0);
    for (const auto& rows : rows_by_column) {
        row_indices_.insert(row_indices_.end(), rows.begin(), rows.end());
        column_offsets_.push_back(row_indices_.size());
    }
}

std::optional<std::size_t> CscPattern::find_slot(
    const std::size_t row,
    const std::size_t column) const noexcept {
    if (row >= layout_.size() || column >= layout_.size()) {
        return std::nullopt;
    }
    const auto begin = row_indices_.begin() + static_cast<std::ptrdiff_t>(column_offsets_[column]);
    const auto end =
        row_indices_.begin() + static_cast<std::ptrdiff_t>(column_offsets_[column + 1]);
    const auto found = std::lower_bound(begin, end, row);
    if (found == end || *found != row) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(std::distance(row_indices_.begin(), found));
}

SparseSystem::SparseSystem(CscPattern pattern)
    : pattern_(std::move(pattern)),
      residual_(pattern_.layout().size(), 0.0),
      jacobian_values_(pattern_.nonzero_count(), 0.0) {}

void SparseSystem::reset_numeric() noexcept {
    std::ranges::fill(residual_, 0.0);
    std::ranges::fill(jacobian_values_, 0.0);
}

void SparseSystem::clear_row(const std::size_t row) {
    if (row >= residual_.size()) {
        throw std::out_of_range("residual row is outside sparse system");
    }
    residual_[row] = 0.0;
    for (std::size_t column = 0; column < pattern_.layout().size(); ++column) {
        const auto slot = pattern_.find_slot(row, column);
        if (slot.has_value()) {
            jacobian_values_[*slot] = 0.0;
        }
    }
}

void SparseSystem::add_row(
    const std::size_t destination,
    const std::size_t source,
    const double scale) {
    if (destination >= residual_.size() || source >= residual_.size()) {
        throw std::out_of_range("row combination is outside sparse system");
    }
    residual_[destination] += scale * residual_[source];
    for (std::size_t column = 0; column < pattern_.layout().size(); ++column) {
        const auto source_slot = pattern_.find_slot(source, column);
        if (!source_slot.has_value() ||
            jacobian_values_[*source_slot] == 0.0) {
            continue;
        }
        const auto destination_slot = pattern_.find_slot(destination, column);
        if (!destination_slot.has_value()) {
            throw std::logic_error(
                "row combination exceeds compiled sparse pattern");
        }
        jacobian_values_[*destination_slot] +=
            scale * jacobian_values_[*source_slot];
    }
}

void SparseSystem::add_residual(const std::size_t row, const double contribution) {
    if (row >= residual_.size()) {
        throw std::out_of_range("residual row is outside sparse system");
    }
    residual_[row] += contribution;
}

std::size_t SparseSystem::jacobian_slot(
    const std::size_t row,
    const std::size_t column) const {
    const auto slot = pattern_.find_slot(row, column);
    if (!slot.has_value()) {
        throw std::out_of_range("Jacobian entry is outside compiled sparse pattern");
    }
    return *slot;
}

void SparseSystem::add_jacobian(const std::size_t slot, const double contribution) {
    if (slot >= jacobian_values_.size()) {
        throw std::out_of_range("Jacobian slot is outside sparse system");
    }
    jacobian_values_[slot] += contribution;
}

}  // namespace pts::solver
