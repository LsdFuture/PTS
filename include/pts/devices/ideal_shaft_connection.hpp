#pragma once

#include "pts/solver/equation_block.hpp"

#include <memory>

namespace pts::devices {

struct IdealShaftConnectionParameters {
    std::string from_device_id;
    std::string from_port_id;
    std::string to_device_id;
    std::string to_port_id;
    std::size_t from_speed_device_value{};
    std::size_t from_torque_equation{};
    std::size_t to_speed_device_value{};
    std::size_t to_torque_equation{};
    double maximum_torque_nm{};
    double nominal_speed_rad_s{};
};

struct IdealShaftConnectionEvaluation {
    double speed_constraint_rad_s{};
    double from_residual_torque_nm{};
    double to_residual_torque_nm{};
    double transmitted_power_w{};
};

[[nodiscard]] IdealShaftConnectionEvaluation evaluate_ideal_shaft_connection(
    double from_speed_rad_s,
    double to_speed_rad_s,
    double transmitted_torque_nm);

class IdealShaftConnectionEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit IdealShaftConnectionEquationBlockDefinition(
        IdealShaftConnectionParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const IdealShaftConnectionParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    IdealShaftConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_ideal_shaft_connection_equation_block(
    IdealShaftConnectionParameters parameters);

}  // namespace pts::devices
