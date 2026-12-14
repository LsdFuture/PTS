#pragma once

#include "pts/solver/equation_block.hpp"
#include "pts/thermo/phase_state.hpp"

#include <cstddef>
#include <memory>

namespace pts::devices {

struct CheckValveParameters {
    std::size_t flow_index{};
    std::size_t from_node{};
    std::size_t to_node{};
    double open_loss_coefficient{};
    double closed_leakage_relative_flow_coefficient{};
    double opening_differential_pressure_pa{};
    double closing_differential_pressure_pa{};
    double flow_area_m2{1.0};
    // The disc seats after this much reverse velocity develops. Zero retains
    // the ideal instantaneous no-reverse-flow behavior.
    double closure_reverse_velocity_m_s{};
    // Zero wave speed disables the concentrated Joukowsky pressure-pulse
    // model. It does not represent distributed pipe-wave propagation.
    double water_hammer_wave_speed_m_s{};
    double water_hammer_decay_time_s{};
    double maximum_water_hammer_pressure_pa{};
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
};

struct CheckValveEvaluation {
    bool is_open{};
    double endpoint_pressure_difference_pa{};
    double active_relative_flow_coefficient{};
    double local_loss_coefficient{};
    double switch_count{};
    double water_hammer_pressure_pa{};
    double estimated_upstream_peak_pressure_pa{};
    double estimated_downstream_minimum_pressure_pa{};
};

[[nodiscard]] CheckValveEvaluation evaluate_check_valve(
    const CheckValveParameters& parameters,
    const core::ModelState& state,
    std::size_t device_value_begin);

class CheckValveEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit CheckValveEquationBlockDefinition(CheckValveParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const CheckValveParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    CheckValveParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_check_valve_equation_block(CheckValveParameters parameters);

}  // namespace pts::devices
