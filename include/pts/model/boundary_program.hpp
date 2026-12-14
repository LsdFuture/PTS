#pragma once

#include "pts/model/minimal_compiler.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pts::model {

struct BoundarySetpoint {
    std::size_t boundary_index{};
    std::size_t node_index{};
    std::optional<std::size_t> flow_index;
    core::NodeState node_state;
    double mass_flow_kg_s{};
};

struct BoundaryProgramKnot {
    double time_s{};
    core::NodeState node_state;
    double mass_flow_kg_s{};
};

struct BoundaryProgramTrack {
    std::size_t boundary_index{};
    std::vector<BoundaryProgramKnot> knots;
};

class CompiledBoundaryProgram {
public:
    [[nodiscard]] double duration_s() const noexcept { return duration_s_; }
    [[nodiscard]] double sample_period_s() const noexcept { return sample_period_s_; }
    [[nodiscard]] std::size_t track_count() const noexcept { return tracks_.size(); }

    [[nodiscard]] BoundarySetpoint setpoint(
        const CompiledNetwork& network,
        std::size_t track_index,
        double time_s) const;

    void apply(
        const CompiledNetwork& network,
        double time_s,
        solver::FiveEquationNetworkStepper& stepper) const;

private:
    friend CompiledBoundaryProgram compile_boundary_program(
        const CompiledNetwork&,
        const nlohmann::json&);

    double duration_s_{};
    double sample_period_s_{};
    std::vector<BoundaryProgramTrack> tracks_;
};

[[nodiscard]] CompiledBoundaryProgram compile_boundary_program(
    const CompiledNetwork& network,
    const nlohmann::json& scenario_document);

}  // namespace pts::model
