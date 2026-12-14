#pragma once

#include "pts/solver/assembly.hpp"

#include <memory>
#include <cstdint>
#include <span>

namespace pts::solver {

struct KluPivotUpdateStatistics {
    std::uint64_t attempts{};
    std::uint64_t successes{};
    std::uint64_t failures{};
    std::uint64_t elapsed_ns{};
    std::uint64_t maximum_elapsed_ns{};
    std::size_t maximum_extra_memory_bytes{};
};

class KluLinearSolver {
public:
    explicit KluLinearSolver(const CscPattern& pattern);
    KluLinearSolver(
        std::size_t dimension,
        std::span<const std::size_t> column_offsets,
        std::span<const std::size_t> row_indices);
    ~KluLinearSolver();

    KluLinearSolver(const KluLinearSolver&) = delete;
    KluLinearSolver& operator=(const KluLinearSolver&) = delete;
    KluLinearSolver(KluLinearSolver&&) = delete;
    KluLinearSolver& operator=(KluLinearSolver&&) = delete;

    // Performs the allocating numeric factorization and must run before a real-time cycle.
    void initialize_numeric(std::span<const double> values);

    // Normally reuses the fixed numeric pivots. On KLU_SINGULAR only, attempts
    // one allocating numeric factorization with new pivots, retaining the
    // symbolic pattern and exact matrix values. True singularity still fails.
    // Statistics accumulate across calls, including failed recovery attempts.
    void refactor(std::span<const double> values,
                  KluPivotUpdateStatistics* pivot_updates = nullptr);
    void solve_in_place(std::span<double> right_hand_side);

    [[nodiscard]] bool numeric_initialized() const noexcept;
    [[nodiscard]] int status() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace pts::solver
