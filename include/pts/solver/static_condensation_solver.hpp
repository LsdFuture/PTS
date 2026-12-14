#pragma once

#include "pts/solver/assembly.hpp"
#include "pts/solver/klu_linear_solver.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace pts::solver {

struct StaticCondensationSolveProfile {
    std::uint64_t internal_factorization_ns{};
    std::uint64_t schur_assembly_ns{};
    std::uint64_t reduced_refactorization_ns{};
    std::uint64_t reduced_solve_ns{};
    std::uint64_t internal_recovery_ns{};
};

// Eliminates one square internal equation/variable block from a fixed global
// Jacobian, solves the reduced Schur-complement system, and restores the full
// Newton increment. All model-sized storage and KLU objects are allocated
// before initialize_numeric() returns. A failed reduced fixed-pivot refactor
// may allocate once to update numerical pivots, like the full KLU solve.
class StaticCondensationSolver {
public:
    StaticCondensationSolver(
        const CscPattern& global_pattern,
        std::span<const std::size_t> internal_rows,
        std::span<const std::size_t> internal_columns);
    ~StaticCondensationSolver();

    StaticCondensationSolver(const StaticCondensationSolver&) = delete;
    StaticCondensationSolver& operator=(const StaticCondensationSolver&) = delete;
    StaticCondensationSolver(StaticCondensationSolver&&) = delete;
    StaticCondensationSolver& operator=(StaticCondensationSolver&&) = delete;

    // Performs the allocating reduced KLU factorization during stepper setup.
    void initialize_numeric(std::span<const double> global_values);

    // Uses the current scaled global Jacobian and right-hand side. On success,
    // right_hand_side contains the complete global Newton increment.
    void solve(
        std::span<const double> global_values,
        std::span<double> right_hand_side,
        StaticCondensationSolveProfile* profile = nullptr,
        KluPivotUpdateStatistics* pivot_updates = nullptr);

    [[nodiscard]] std::size_t internal_size() const noexcept;
    [[nodiscard]] std::size_t reduced_size() const noexcept;
    [[nodiscard]] std::size_t reduced_nonzero_count() const noexcept;
    [[nodiscard]] bool numeric_initialized() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace pts::solver
