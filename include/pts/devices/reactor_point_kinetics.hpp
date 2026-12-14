#pragma once

#include <array>
#include <cstddef>
#include "pts/solver/equation_block.hpp"

namespace pts::devices {

// Space-independent, six delayed-neutron-group kinetics with two lumped
// thermal masses. All reactor-specific coefficients must be supplied; this
// kernel intentionally has no implicit fuel- or reactor-design data set.
struct ReactorPointKineticsParameters {
    std::array<double, 6> delayed_neutron_fractions{};
    std::array<double, 6> delayed_neutron_decay_constants_per_s{};
    double prompt_generation_time_s{};
    double fuel_heat_capacity_j_k{};
    double structure_heat_capacity_j_k{};
    double fuel_to_structure_conductance_w_k{};
    double fuel_feedback_pcm_per_k{};
    double structure_feedback_pcm_per_k{};
    double reference_fuel_temperature_k{};
    double reference_structure_temperature_k{};
    // A single effective decay-heat group, not an ANSI/ANS 5.1 model.
    double decay_heat_fraction{};
    double decay_heat_time_constant_s{};
};

inline constexpr std::size_t reactor_point_kinetics_state_count = 12;
using ReactorPointKineticsState = std::array<double, reactor_point_kinetics_state_count>;
// State/row order: fission power, six scaled precursor powers, scaled
// decay-heat inventory, fuel T, structure T, total reactivity pcm, heat power.
// Each precursor power equals the fission power at equilibrium. It is a
// scaled neutron precursor inventory, NOT a separate heat source.
struct ReactorPointKineticsEvaluation {
    ReactorPointKineticsState residuals{};
    std::array<double, reactor_point_kinetics_state_count * reactor_point_kinetics_state_count> jacobian{};
    double fuel_to_structure_heat_w{};
    double stored_thermal_energy_j{};
};

void validate_reactor_point_kinetics_parameters(const ReactorPointKineticsParameters& parameters);

[[nodiscard]] ReactorPointKineticsEvaluation evaluate_reactor_point_kinetics(
    const ReactorPointKineticsParameters& parameters,
    const ReactorPointKineticsState& previous,
    const ReactorPointKineticsState& candidate,
    double step_s,
    double external_reactivity_pcm);

struct ReactorPointKineticsBlockParameters {
    ReactorPointKineticsParameters physics;
    double nominal_power_w{};
    double maximum_power_w{};
    double minimum_temperature_k{250.};
    double maximum_temperature_k{2000.};
    double minimum_external_reactivity_pcm{-1000.};
    double maximum_external_reactivity_pcm{100.};
};
class ReactorPointKineticsEquationBlockDefinition final : public solver::EquationBlockDefinition {
public:
    explicit ReactorPointKineticsEquationBlockDefinition(ReactorPointKineticsBlockParameters parameters);
    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor() const noexcept override;
    void append_sparsity(solver::EquationBlockLocation location, const solver::DofLayout& layout,
                         std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location, const solver::CscPattern& pattern) const override;
    [[nodiscard]] const ReactorPointKineticsBlockParameters& parameters() const noexcept { return parameters_; }
private:
    ReactorPointKineticsBlockParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};
[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_reactor_point_kinetics_equation_block(ReactorPointKineticsBlockParameters parameters);

} // namespace pts::devices
