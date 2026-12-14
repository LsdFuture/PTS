#include "pts/solver/klu_linear_solver.hpp"

#include <klu.h>

#include <algorithm>
#include <cstdint>
#include <chrono>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace pts::solver {
namespace {

[[nodiscard]] std::int32_t checked_int32(
    const std::size_t value,
    const char* const description) {
    if (value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        throw std::overflow_error(std::string(description) + " exceeds KLU int32 capacity");
    }
    return static_cast<std::int32_t>(value);
}

}  // namespace

struct KluLinearSolver::Impl {
    explicit Impl(const CscPattern& pattern)
        : Impl(
              pattern.layout().size(),
              pattern.column_offsets(),
              pattern.row_indices()) {}

    Impl(
        const std::size_t requested_dimension,
        const std::span<const std::size_t> requested_column_offsets,
        const std::span<const std::size_t> requested_row_indices)
        : dimension(checked_int32(requested_dimension, "matrix dimension")),
          column_offsets(requested_column_offsets.size()),
          row_indices(requested_row_indices.size()),
          numeric_values(requested_row_indices.size(), 0.0) {
        if (requested_dimension == 0U ||
            requested_column_offsets.size() != requested_dimension + 1U ||
            requested_column_offsets.front() != 0U ||
            requested_column_offsets.back() != requested_row_indices.size()) {
            throw std::invalid_argument("KLU CSC pattern shape is invalid");
        }
        for (std::size_t column = 0U; column < requested_dimension; ++column) {
            if (requested_column_offsets[column] >
                requested_column_offsets[column + 1U]) {
                throw std::invalid_argument(
                    "KLU CSC column offsets are not monotonic");
            }
            std::size_t previous_row = 0U;
            bool has_previous = false;
            for (std::size_t slot = requested_column_offsets[column];
                 slot < requested_column_offsets[column + 1U]; ++slot) {
                const std::size_t row = requested_row_indices[slot];
                if (row >= requested_dimension ||
                    (has_previous && row <= previous_row)) {
                    throw std::invalid_argument(
                        "KLU CSC row indices are invalid");
                }
                previous_row = row;
                has_previous = true;
            }
        }
        std::ranges::transform(
            requested_column_offsets,
            column_offsets.begin(),
            [](const std::size_t value) { return checked_int32(value, "column offset"); });
        std::ranges::transform(
            requested_row_indices,
            row_indices.begin(),
            [](const std::size_t value) { return checked_int32(value, "row index"); });

        if (klu_defaults(&common) == 0) {
            throw std::runtime_error("KLU failed to initialize default controls");
        }
        common.halt_if_singular = 1;
        symbolic = klu_analyze(
            dimension, column_offsets.data(), row_indices.data(), &common);
        if (symbolic == nullptr) {
            throw std::runtime_error("KLU symbolic analysis failed with status " +
                                     std::to_string(common.status));
        }
    }

    ~Impl() {
        if (numeric != nullptr) {
            static_cast<void>(klu_free_numeric(&numeric, &common));
        }
        if (symbolic != nullptr) {
            static_cast<void>(klu_free_symbolic(&symbolic, &common));
        }
    }

    void copy_values(const std::span<const double> values) {
        if (values.size() != numeric_values.size()) {
            throw std::invalid_argument("KLU numeric value count does not match CSC pattern");
        }
        std::ranges::copy(values, numeric_values.begin());
    }

    std::int32_t dimension{};
    std::vector<std::int32_t> column_offsets;
    std::vector<std::int32_t> row_indices;
    std::vector<double> numeric_values;
    klu_common common{};
    klu_symbolic* symbolic{};
    klu_numeric* numeric{};
    bool numeric_valid{};
};

KluLinearSolver::KluLinearSolver(const CscPattern& pattern)
    : impl_(std::make_unique<Impl>(pattern)) {}

KluLinearSolver::KluLinearSolver(
    const std::size_t dimension,
    const std::span<const std::size_t> column_offsets,
    const std::span<const std::size_t> row_indices)
    : impl_(std::make_unique<Impl>(
          dimension, column_offsets, row_indices)) {}

KluLinearSolver::~KluLinearSolver() = default;

void KluLinearSolver::initialize_numeric(const std::span<const double> values) {
    if (impl_->numeric != nullptr) {
        throw std::logic_error("KLU numeric object is already initialized");
    }
    impl_->copy_values(values);
    impl_->numeric = klu_factor(
        impl_->column_offsets.data(),
        impl_->row_indices.data(),
        impl_->numeric_values.data(),
        impl_->symbolic,
        &impl_->common);
    if (impl_->numeric == nullptr) {
        throw std::runtime_error("KLU numeric factorization failed with status " +
                                 std::to_string(impl_->common.status));
    }
    impl_->numeric_valid = true;
}

void KluLinearSolver::refactor(
    const std::span<const double> values,
    KluPivotUpdateStatistics* const pivot_updates) {
    if (impl_->numeric == nullptr) {
        throw std::logic_error("KLU numeric object must be initialized before refactor");
    }
    impl_->copy_values(values);
    impl_->numeric_valid = false;
    if (klu_refactor(
            impl_->column_offsets.data(),
            impl_->row_indices.data(),
            impl_->numeric_values.data(),
            impl_->symbolic,
            impl_->numeric,
            &impl_->common) == 0) {
        const auto rank = impl_->common.numerical_rank;
        const auto refactor_status = impl_->common.status;
        const auto singular_column = impl_->common.singular_col;
        const auto pivot_row =
            rank >= 0 && rank < impl_->dimension
            ? impl_->numeric->Pnum[rank]
            : -1;
        if (refactor_status == KLU_SINGULAR) {
            const auto started = std::chrono::steady_clock::now();
            const auto previous_peak = impl_->common.mempeak;
            const auto memory_before = impl_->common.memusage;
            impl_->common.mempeak = memory_before;
            // Refactor may leave Numeric partially updated. Do not solve with
            // it after failure; replace it only with a complete exact factor.
            auto* replacement = klu_factor(
                impl_->column_offsets.data(), impl_->row_indices.data(),
                impl_->numeric_values.data(), impl_->symbolic, &impl_->common);
            const auto extra_memory = impl_->common.mempeak - memory_before;
            impl_->common.mempeak = std::max(previous_peak, impl_->common.mempeak);
            if (replacement != nullptr) {
                static_cast<void>(klu_free_numeric(&impl_->numeric, &impl_->common));
                impl_->numeric = replacement;
                impl_->numeric_valid = true;
            }
            const auto elapsed = static_cast<std::uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - started).count());
            if (pivot_updates != nullptr) {
                ++pivot_updates->attempts;
                pivot_updates->successes += impl_->numeric_valid ? 1U : 0U;
                pivot_updates->failures += impl_->numeric_valid ? 0U : 1U;
                pivot_updates->elapsed_ns += elapsed;
                pivot_updates->maximum_elapsed_ns = std::max(
                    pivot_updates->maximum_elapsed_ns, elapsed);
                pivot_updates->maximum_extra_memory_bytes = std::max(
                    pivot_updates->maximum_extra_memory_bytes, extra_memory);
            }
            if (impl_->numeric_valid) return;
        }
        throw std::runtime_error("KLU refactorization failed with status " +
                                 std::to_string(refactor_status) +
                                 ", numerical_rank=" +
                                 std::to_string(rank) +
                                 ", singular_column=" +
                                 std::to_string(singular_column) +
                                 ", fixed_pivot_row=" +
                                 std::to_string(pivot_row) +
                                 (refactor_status == KLU_SINGULAR
                                      ? "; fresh numeric factorization also failed with status " +
                                            std::to_string(impl_->common.status)
                                      : ""));
    }
    impl_->numeric_valid = true;
}

void KluLinearSolver::solve_in_place(const std::span<double> right_hand_side) {
    if (impl_->numeric == nullptr || !impl_->numeric_valid) {
        throw std::logic_error("KLU numeric factorization must be valid before solve");
    }
    if (right_hand_side.size() != static_cast<std::size_t>(impl_->dimension)) {
        throw std::invalid_argument("KLU right-hand-side size does not match matrix");
    }
    if (klu_solve(
            impl_->symbolic,
            impl_->numeric,
            impl_->dimension,
            1,
            right_hand_side.data(),
            &impl_->common) == 0) {
        throw std::runtime_error("KLU solve failed with status " +
                                 std::to_string(impl_->common.status));
    }
}

bool KluLinearSolver::numeric_initialized() const noexcept {
    return impl_->numeric != nullptr && impl_->numeric_valid;
}

int KluLinearSolver::status() const noexcept {
    return impl_->common.status;
}

}  // namespace pts::solver
