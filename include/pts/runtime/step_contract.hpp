#pragma once

#include "pts/core/state.hpp"

#include <chrono>
#include <cstdint>
#include <string_view>

namespace pts::runtime {

enum class StepStatus {
    committed,
    solver_failure,
    deadline_miss,
    stopped,
};

struct StepRequest {
    std::chrono::nanoseconds outer_step{std::chrono::milliseconds(20)};
    std::uint32_t allowed_substeps{1};
};

struct StepReport {
    StepStatus status{StepStatus::stopped};
    std::uint64_t cycle{};
    std::chrono::nanoseconds elapsed{};
    core::ResidualNorms residual_norms{};
    std::string_view reason{};
};

// A cycle is transactional: only a successful step may replace committed.
// A guarded approximate result is successful only after the solver's relaxed
// physical/numerical acceptance checks and is reported separately by the
// nonlinear result. Failure and deadline miss leave committed unchanged and
// transition to stopped.
class StepTransaction {
public:
    explicit StepTransaction(const core::ModelState& committed)
        : candidate_(committed) {}

    [[nodiscard]] core::ModelState& candidate() noexcept { return candidate_; }

    void commit_to(core::ModelState& committed) {
        candidate_.committed_cycle = committed.committed_cycle + 1;
        committed = candidate_;
        committed_ = true;
    }

    [[nodiscard]] bool committed() const noexcept { return committed_; }

private:
    core::ModelState candidate_;
    bool committed_{};
};

}  // namespace pts::runtime
