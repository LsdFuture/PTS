#pragma once

#include "pts/solver/equation_block.hpp"

#include <memory>
#include <string>
#include <vector>

namespace pts::devices {

struct ThermalCapacitanceParameters {
    double heat_capacity_j_k{};
    double minimum_temperature_k{250.0};
    double maximum_temperature_k{2000.0};
    double nominal_temperature_k{500.0};
    std::vector<std::string> thermal_port_ids{"thermal"};
};

struct ThermalCapacitanceEvaluation {
    double residual_w{};
    double d_residual_d_temperature_w_k{};
    double stored_thermal_energy_j{};
};

[[nodiscard]] ThermalCapacitanceEvaluation evaluate_thermal_capacitance(
    const ThermalCapacitanceParameters& parameters,
    double previous_temperature_k,
    double candidate_temperature_k,
    double step_s);

class ThermalCapacitanceEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit ThermalCapacitanceEquationBlockDefinition(
        ThermalCapacitanceParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const ThermalCapacitanceParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    ThermalCapacitanceParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_thermal_capacitance_equation_block(
    ThermalCapacitanceParameters parameters);

}  // namespace pts::devices
