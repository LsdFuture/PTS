#pragma once

#include <array>
#include <cstddef>
#include "pts/solver/equation_block.hpp"

namespace pts::devices {

// Hot-operation, lumped thermal-resistance/capacitance heat-pipe bundle.
// Transport capacity is supplied by design/test data; it is not predicted
// from capillary, sonic, entrainment, boiling or frozen-startup correlations.
struct HeatPipeParameters {
    std::size_t pipe_count{};
    double evaporator_heat_capacity_per_pipe_j_k{};
    double condenser_heat_capacity_per_pipe_j_k{};
    double axial_conductance_per_pipe_w_k{};
    double transport_capacity_per_pipe_w{};
};

using HeatPipeState = std::array<double,3>; // evaporator T, condenser T, axial Q
struct HeatPipeEvaluation {
    HeatPipeState residuals{};
    std::array<double,9> jacobian{};
    double axial_heat_flow_w{};
    double stored_thermal_energy_j{};
};

void validate_heat_pipe_parameters(const HeatPipeParameters& parameters);
[[nodiscard]] HeatPipeEvaluation evaluate_heat_pipe(
    const HeatPipeParameters& parameters, const HeatPipeState& previous,
    const HeatPipeState& candidate, double step_s, double available_fraction = 1.);

struct HeatPipeBlockParameters {
    HeatPipeParameters physics;
    double minimum_temperature_k{250.};
    double maximum_temperature_k{2000.};
    double nominal_temperature_k{900.};
};
class HeatPipeEquationBlockDefinition final : public solver::EquationBlockDefinition {
public:
    explicit HeatPipeEquationBlockDefinition(HeatPipeBlockParameters parameters);
    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor() const noexcept override;
    void append_sparsity(solver::EquationBlockLocation location, const solver::DofLayout& layout,
                         std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location, const solver::CscPattern& pattern) const override;
    [[nodiscard]] const HeatPipeBlockParameters& parameters() const noexcept { return parameters_; }
private:
    HeatPipeBlockParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};
[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_heat_pipe_equation_block(HeatPipeBlockParameters parameters);

} // namespace pts::devices
