#include "pts/solver/static_condensation_solver.hpp"

#include "pts/solver/klu_linear_solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pts::solver {
namespace {

constexpr std::size_t missing_slot = std::numeric_limits<std::size_t>::max();
using ProfileClock = std::chrono::steady_clock;

std::uint64_t elapsed_nanoseconds(
    const ProfileClock::time_point started) noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            ProfileClock::now() - started)
            .count());
}

bool factor_dense_lu(
    const std::span<double> matrix,
    const std::span<std::size_t> pivots,
    const std::size_t size) {
    if (matrix.size() < size * size || pivots.size() < size) {
        throw std::invalid_argument("internal LU workspace is too small");
    }
    double matrix_scale = 0.0;
    for (const double value : matrix.first(size * size)) {
        if (!std::isfinite(value)) {
            return false;
        }
        matrix_scale = std::max(matrix_scale, std::abs(value));
    }
    const double minimum_pivot =
        std::numeric_limits<double>::epsilon() *
        std::max(matrix_scale, 1.0) *
        std::max<std::size_t>(size * 16U, 16U);
    for (std::size_t column = 0U; column < size; ++column) {
        std::size_t pivot = column;
        double pivot_magnitude =
            std::abs(matrix[column * size + column]);
        for (std::size_t row = column + 1U; row < size; ++row) {
            const double magnitude = std::abs(matrix[row * size + column]);
            if (magnitude > pivot_magnitude) {
                pivot = row;
                pivot_magnitude = magnitude;
            }
        }
        if (!(pivot_magnitude > minimum_pivot)) {
            return false;
        }
        pivots[column] = pivot;
        if (pivot != column) {
            for (std::size_t entry = 0U; entry < size; ++entry) {
                std::swap(
                    matrix[column * size + entry],
                    matrix[pivot * size + entry]);
            }
        }
        const double diagonal = matrix[column * size + column];
        for (std::size_t row = column + 1U; row < size; ++row) {
            double& multiplier = matrix[row * size + column];
            multiplier /= diagonal;
            for (std::size_t entry = column + 1U; entry < size; ++entry) {
                matrix[row * size + entry] -=
                    multiplier * matrix[column * size + entry];
            }
        }
    }
    return true;
}

bool solve_dense_lu(
    const std::span<const double> lu,
    const std::span<const std::size_t> pivots,
    const std::span<double> right_hand_side,
    const std::size_t size) {
    if (lu.size() < size * size || pivots.size() < size ||
        right_hand_side.size() < size) {
        throw std::invalid_argument("internal LU solve workspace is too small");
    }
    for (std::size_t column = 0U; column < size; ++column) {
        if (pivots[column] != column) {
            std::swap(
                right_hand_side[column],
                right_hand_side[pivots[column]]);
        }
    }
    for (std::size_t row = 0U; row < size; ++row) {
        for (std::size_t column = 0U; column < row; ++column) {
            right_hand_side[row] -=
                lu[row * size + column] * right_hand_side[column];
        }
    }
    for (std::size_t reverse = 0U; reverse < size; ++reverse) {
        const std::size_t row = size - 1U - reverse;
        for (std::size_t column = row + 1U; column < size; ++column) {
            right_hand_side[row] -=
                lu[row * size + column] * right_hand_side[column];
        }
        const double diagonal = lu[row * size + row];
        if (!std::isfinite(diagonal) || diagonal == 0.0) {
            return false;
        }
        right_hand_side[row] /= diagonal;
        if (!std::isfinite(right_hand_side[row])) {
            return false;
        }
    }
    return true;
}

}  // namespace

struct StaticCondensationSolver::Impl {
    Impl(
        const CscPattern& pattern,
        const std::span<const std::size_t> requested_internal_rows,
        const std::span<const std::size_t> requested_internal_columns)
        : dimension(pattern.layout().size()),
          global_nonzero_count(pattern.nonzero_count()),
          internal_rows(requested_internal_rows.begin(),
                        requested_internal_rows.end()),
          internal_columns(requested_internal_columns.begin(),
                           requested_internal_columns.end()) {
        if (internal_rows.empty() ||
            internal_rows.size() != internal_columns.size() ||
            internal_rows.size() >= dimension) {
            throw std::invalid_argument(
                "static-condensation internal block must be a proper square subset");
        }
        internal_size_value = internal_rows.size();
        row_to_internal.assign(dimension, missing_slot);
        column_to_internal.assign(dimension, missing_slot);
        for (std::size_t local = 0U; local < internal_size_value; ++local) {
            if (internal_rows[local] >= dimension ||
                row_to_internal[internal_rows[local]] != missing_slot ||
                internal_columns[local] >= dimension ||
                column_to_internal[internal_columns[local]] != missing_slot) {
                throw std::invalid_argument(
                    "static-condensation internal indices are invalid");
            }
            row_to_internal[internal_rows[local]] = local;
            column_to_internal[internal_columns[local]] = local;
        }
        row_to_reduced.assign(dimension, missing_slot);
        column_to_reduced.assign(dimension, missing_slot);
        for (std::size_t global = 0U; global < dimension; ++global) {
            if (row_to_internal[global] == missing_slot) {
                row_to_reduced[global] = reduced_rows.size();
                reduced_rows.push_back(global);
            }
            if (column_to_internal[global] == missing_slot) {
                column_to_reduced[global] = reduced_columns.size();
                reduced_columns.push_back(global);
            }
        }
        if (reduced_rows.size() != reduced_columns.size()) {
            throw std::logic_error(
                "static-condensation reduced system is not square");
        }
        reduced_size_value = reduced_rows.size();

        internal_sources.assign(
            internal_size_value * internal_size_value, missing_slot);
        internal_to_reduced_sources.assign(
            internal_size_value * reduced_size_value, missing_slot);
        reduced_to_internal_sources.assign(
            reduced_size_value * internal_size_value, missing_slot);
        std::vector<std::uint8_t> reduced_structure(
            reduced_size_value * reduced_size_value, 0U);
        std::vector<std::uint8_t> internal_row_coupled(
            reduced_size_value, 0U);
        std::vector<std::uint8_t> internal_column_coupled(
            reduced_size_value, 0U);

        const auto offsets = pattern.column_offsets();
        const auto rows = pattern.row_indices();
        for (std::size_t global_column = 0U;
             global_column < dimension; ++global_column) {
            const std::size_t internal_column =
                column_to_internal[global_column];
            const std::size_t reduced_column =
                column_to_reduced[global_column];
            for (std::size_t slot = offsets[global_column];
                 slot < offsets[global_column + 1U]; ++slot) {
                const std::size_t global_row = rows[slot];
                const std::size_t internal_row =
                    row_to_internal[global_row];
                const std::size_t reduced_row =
                    row_to_reduced[global_row];
                if (internal_column != missing_slot) {
                    if (internal_row != missing_slot) {
                        internal_sources[
                            internal_row * internal_size_value +
                            internal_column] = slot;
                    } else {
                        reduced_to_internal_sources[
                            reduced_row * internal_size_value +
                            internal_column] = slot;
                        internal_row_coupled[reduced_row] = 1U;
                    }
                } else if (internal_row != missing_slot) {
                    internal_to_reduced_sources[
                        internal_row * reduced_size_value +
                        reduced_column] = slot;
                    internal_column_coupled[reduced_column] = 1U;
                } else {
                    reduced_structure[
                        reduced_row * reduced_size_value +
                        reduced_column] = 1U;
                }
            }
        }
        for (std::size_t reduced_row = 0U;
             reduced_row < reduced_size_value; ++reduced_row) {
            if (internal_row_coupled[reduced_row] == 0U) {
                continue;
            }
            for (std::size_t reduced_column = 0U;
                 reduced_column < reduced_size_value; ++reduced_column) {
                if (internal_column_coupled[reduced_column] != 0U) {
                    reduced_structure[
                        reduced_row * reduced_size_value +
                        reduced_column] = 1U;
                }
            }
        }

        reduced_column_offsets.reserve(reduced_size_value + 1U);
        reduced_column_offsets.push_back(0U);
        reduced_slots.assign(
            reduced_size_value * reduced_size_value, missing_slot);
        for (std::size_t column = 0U;
             column < reduced_size_value; ++column) {
            for (std::size_t row = 0U; row < reduced_size_value; ++row) {
                if (reduced_structure[row * reduced_size_value + column] ==
                    0U) {
                    continue;
                }
                reduced_slots[row * reduced_size_value + column] =
                    reduced_row_indices.size();
                reduced_row_indices.push_back(row);
            }
            reduced_column_offsets.push_back(reduced_row_indices.size());
        }
        if (reduced_row_indices.empty()) {
            throw std::invalid_argument(
                "static-condensation reduced pattern is empty");
        }

        for (std::size_t global_column = 0U;
             global_column < dimension; ++global_column) {
            const std::size_t reduced_column =
                column_to_reduced[global_column];
            if (reduced_column == missing_slot) {
                continue;
            }
            for (std::size_t slot = offsets[global_column];
                 slot < offsets[global_column + 1U]; ++slot) {
                const std::size_t reduced_row =
                    row_to_reduced[rows[slot]];
                if (reduced_row == missing_slot) {
                    continue;
                }
                const std::size_t destination =
                    reduced_slots[
                        reduced_row * reduced_size_value +
                        reduced_column];
                if (destination == missing_slot) {
                    throw std::logic_error(
                        "static-condensation reduced pattern lost an exterior entry");
                }
                exterior_source_slots.push_back(slot);
                exterior_destination_slots.push_back(destination);
            }
        }

        internal_lu.resize(
            internal_size_value * internal_size_value, 0.0);
        internal_pivots.resize(internal_size_value, 0U);
        internal_work.resize(internal_size_value, 0.0);
        internal_right_hand_side.resize(internal_size_value, 0.0);
        reduced_values.resize(reduced_row_indices.size(), 0.0);
        reduced_right_hand_side.resize(reduced_size_value, 0.0);
        initialization_right_hand_side.resize(dimension, 0.0);
        reduced_solver = std::make_unique<KluLinearSolver>(
            reduced_size_value,
            reduced_column_offsets,
            reduced_row_indices);
    }

    void factor_internal_block(const std::span<const double> global_values) {
        if (global_values.size() != global_nonzero_count) {
            throw std::invalid_argument(
                "static-condensation global value count is invalid");
        }
        for (std::size_t index = 0U;
             index < internal_sources.size(); ++index) {
            const std::size_t source = internal_sources[index];
            internal_lu[index] =
                source == missing_slot ? 0.0 : global_values[source];
        }
        if (!factor_dense_lu(
                internal_lu, internal_pivots, internal_size_value)) {
            throw std::runtime_error(
                "static-condensation internal Jacobian is singular");
        }
    }

    void build_reduced_system(
        const std::span<const double> global_values,
        const std::span<const double> global_right_hand_side,
        StaticCondensationSolveProfile* const profile = nullptr) {
        if (global_right_hand_side.size() != dimension) {
            throw std::invalid_argument(
                "static-condensation right-hand-side size is invalid");
        }
        const ProfileClock::time_point factor_started =
            profile == nullptr ? ProfileClock::time_point{}
                               : ProfileClock::now();
        factor_internal_block(global_values);
        if (profile != nullptr) {
            profile->internal_factorization_ns +=
                elapsed_nanoseconds(factor_started);
        }
        const ProfileClock::time_point assembly_started =
            profile == nullptr ? ProfileClock::time_point{}
                               : ProfileClock::now();
        std::ranges::fill(reduced_values, 0.0);
        for (std::size_t index = 0U;
             index < exterior_source_slots.size(); ++index) {
            reduced_values[exterior_destination_slots[index]] =
                global_values[exterior_source_slots[index]];
        }
        for (std::size_t local = 0U;
             local < internal_size_value; ++local) {
            internal_right_hand_side[local] =
                global_right_hand_side[internal_rows[local]];
            internal_work[local] = internal_right_hand_side[local];
        }
        if (!solve_dense_lu(
                internal_lu,
                internal_pivots,
                internal_work,
                internal_size_value)) {
            throw std::runtime_error(
                "static-condensation internal right-hand-side solve failed");
        }
        for (std::size_t reduced_row = 0U;
             reduced_row < reduced_size_value; ++reduced_row) {
            double correction = 0.0;
            for (std::size_t internal_column = 0U;
                 internal_column < internal_size_value; ++internal_column) {
                const std::size_t source = reduced_to_internal_sources[
                    reduced_row * internal_size_value + internal_column];
                if (source != missing_slot) {
                    correction +=
                        global_values[source] * internal_work[internal_column];
                }
            }
            reduced_right_hand_side[reduced_row] =
                global_right_hand_side[reduced_rows[reduced_row]] -
                correction;
        }

        for (std::size_t reduced_column = 0U;
             reduced_column < reduced_size_value; ++reduced_column) {
            bool has_coupling = false;
            for (std::size_t internal_row = 0U;
                 internal_row < internal_size_value; ++internal_row) {
                const std::size_t source = internal_to_reduced_sources[
                    internal_row * reduced_size_value + reduced_column];
                internal_work[internal_row] =
                    source == missing_slot ? 0.0 : global_values[source];
                has_coupling =
                    has_coupling || source != missing_slot;
            }
            if (!has_coupling) {
                continue;
            }
            if (!solve_dense_lu(
                    internal_lu,
                    internal_pivots,
                    internal_work,
                    internal_size_value)) {
                throw std::runtime_error(
                    "static-condensation port-sensitivity solve failed");
            }
            for (std::size_t reduced_row = 0U;
                 reduced_row < reduced_size_value; ++reduced_row) {
                double correction = 0.0;
                for (std::size_t internal_column = 0U;
                     internal_column < internal_size_value;
                     ++internal_column) {
                    const std::size_t source = reduced_to_internal_sources[
                        reduced_row * internal_size_value +
                        internal_column];
                    if (source != missing_slot) {
                        correction += global_values[source] *
                            internal_work[internal_column];
                    }
                }
                if (correction == 0.0) {
                    continue;
                }
                const std::size_t destination = reduced_slots[
                    reduced_row * reduced_size_value + reduced_column];
                if (destination == missing_slot) {
                    throw std::logic_error(
                        "static-condensation Schur fill is outside its pattern");
                }
                reduced_values[destination] -= correction;
            }
        }
        if (profile != nullptr) {
            profile->schur_assembly_ns +=
                elapsed_nanoseconds(assembly_started);
        }
    }

    void recover_full_solution(const std::span<double> global_solution) {
        for (std::size_t internal_row = 0U;
             internal_row < internal_size_value; ++internal_row) {
            double value = internal_right_hand_side[internal_row];
            for (std::size_t reduced_column = 0U;
                 reduced_column < reduced_size_value; ++reduced_column) {
                const std::size_t source = internal_to_reduced_sources[
                    internal_row * reduced_size_value + reduced_column];
                if (source != missing_slot) {
                    value -= global_values_for_recovery[source] *
                        reduced_right_hand_side[reduced_column];
                }
            }
            internal_work[internal_row] = value;
        }
        if (!solve_dense_lu(
                internal_lu,
                internal_pivots,
                internal_work,
                internal_size_value)) {
            throw std::runtime_error(
                "static-condensation internal increment recovery failed");
        }
        for (std::size_t reduced = 0U;
             reduced < reduced_size_value; ++reduced) {
            global_solution[reduced_columns[reduced]] =
                reduced_right_hand_side[reduced];
        }
        for (std::size_t internal = 0U;
             internal < internal_size_value; ++internal) {
            global_solution[internal_columns[internal]] =
                internal_work[internal];
        }
    }

    std::size_t dimension{};
    std::size_t global_nonzero_count{};
    std::size_t internal_size_value{};
    std::size_t reduced_size_value{};
    std::vector<std::size_t> internal_rows;
    std::vector<std::size_t> internal_columns;
    std::vector<std::size_t> reduced_rows;
    std::vector<std::size_t> reduced_columns;
    std::vector<std::size_t> row_to_internal;
    std::vector<std::size_t> column_to_internal;
    std::vector<std::size_t> row_to_reduced;
    std::vector<std::size_t> column_to_reduced;
    std::vector<std::size_t> internal_sources;
    std::vector<std::size_t> internal_to_reduced_sources;
    std::vector<std::size_t> reduced_to_internal_sources;
    std::vector<std::size_t> reduced_column_offsets;
    std::vector<std::size_t> reduced_row_indices;
    std::vector<std::size_t> reduced_slots;
    std::vector<std::size_t> exterior_source_slots;
    std::vector<std::size_t> exterior_destination_slots;
    std::vector<double> internal_lu;
    std::vector<std::size_t> internal_pivots;
    std::vector<double> internal_work;
    std::vector<double> internal_right_hand_side;
    std::vector<double> reduced_values;
    std::vector<double> reduced_right_hand_side;
    std::vector<double> initialization_right_hand_side;
    std::span<const double> global_values_for_recovery;
    std::unique_ptr<KluLinearSolver> reduced_solver;
    bool initialized{};
};

StaticCondensationSolver::StaticCondensationSolver(
    const CscPattern& global_pattern,
    const std::span<const std::size_t> internal_rows,
    const std::span<const std::size_t> internal_columns)
    : impl_(std::make_unique<Impl>(
          global_pattern, internal_rows, internal_columns)) {}

StaticCondensationSolver::~StaticCondensationSolver() = default;

void StaticCondensationSolver::initialize_numeric(
    const std::span<const double> global_values) {
    if (impl_->initialized) {
        throw std::logic_error(
            "static-condensation numeric object is already initialized");
    }
    impl_->build_reduced_system(
        global_values, impl_->initialization_right_hand_side);
    impl_->reduced_solver->initialize_numeric(impl_->reduced_values);
    impl_->initialized = true;
}

void StaticCondensationSolver::solve(
    const std::span<const double> global_values,
    const std::span<double> right_hand_side,
    StaticCondensationSolveProfile* const profile,
    KluPivotUpdateStatistics* const pivot_updates) {
    if (!impl_->initialized) {
        throw std::logic_error(
            "static-condensation solver must be initialized before solve");
    }
    if (profile != nullptr) {
        *profile = {};
    }
    impl_->build_reduced_system(global_values, right_hand_side, profile);
    const ProfileClock::time_point refactor_started =
        profile == nullptr ? ProfileClock::time_point{}
                           : ProfileClock::now();
    impl_->reduced_solver->refactor(impl_->reduced_values, pivot_updates);
    if (profile != nullptr) {
        profile->reduced_refactorization_ns +=
            elapsed_nanoseconds(refactor_started);
    }
    const ProfileClock::time_point solve_started =
        profile == nullptr ? ProfileClock::time_point{}
                           : ProfileClock::now();
    impl_->reduced_solver->solve_in_place(impl_->reduced_right_hand_side);
    if (profile != nullptr) {
        profile->reduced_solve_ns +=
            elapsed_nanoseconds(solve_started);
    }
    impl_->global_values_for_recovery = global_values;
    const ProfileClock::time_point recovery_started =
        profile == nullptr ? ProfileClock::time_point{}
                           : ProfileClock::now();
    impl_->recover_full_solution(right_hand_side);
    if (profile != nullptr) {
        profile->internal_recovery_ns +=
            elapsed_nanoseconds(recovery_started);
    }
}

std::size_t StaticCondensationSolver::internal_size() const noexcept {
    return impl_->internal_size_value;
}

std::size_t StaticCondensationSolver::reduced_size() const noexcept {
    return impl_->reduced_size_value;
}

std::size_t StaticCondensationSolver::reduced_nonzero_count() const noexcept {
    return impl_->reduced_values.size();
}

bool StaticCondensationSolver::numeric_initialized() const noexcept {
    return impl_->initialized;
}

}  // namespace pts::solver
