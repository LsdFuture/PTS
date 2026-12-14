#pragma once

#include "pts/solver/equation_block.hpp"
#include "pts/thermo/phase_state.hpp"
#include "pts/physics/vessel_heat_contact.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>

namespace pts::devices {

struct ThermalPhaseChangeTarget {
    double volume_m3{};
    // State order: [p, alpha, h_g, h_l]. Indices are in device_values.
    std::array<std::size_t, 4> state_device_value_indices{};
    // Balance order: [vapor mass, liquid mass, vapor energy, liquid energy].
    // Indices are in the device-equation portion of the global layout.
    std::array<std::size_t, 4> balance_equation_indices{};
};

struct ThermalEndpoint {
    std::string component_id;
    std::string port_id;
    solver::ThermalAcrossModel temperature_model{
        solver::ThermalAcrossModel::explicit_temperature};
    std::array<std::size_t, 4> device_value_indices{};
    std::size_t device_value_count{1U};
    std::size_t energy_equation_index{};
    // Present only for the aggregate two-phase wall port. The primary row is
    // the vapor energy balance and the secondary row is the liquid balance.
    std::optional<std::size_t> secondary_energy_equation_index;
    // Derived by the compiler from a two-phase control-volume thermal port.
    // It is intentionally not a source-model or IR field.
    std::optional<ThermalPhaseChangeTarget> phase_change_target;
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
};

struct VesselThermalContact {
    physics::VesselHeatContactGeometry geometry;
    // Compiler-derived from the one vessel endpoint; never an independent input.
    std::size_t void_fraction_device_value{};
    bool vapor_contact{};
};

struct FiniteThermalConnectionParameters {
    ThermalEndpoint from;
    ThermalEndpoint to;
    double conductance_w_k{};
    double maximum_heat_flow_w{};
    std::size_t heat_flow_device_value{};
    std::optional<VesselThermalContact> vessel_contact;
};

struct ThermalEndpointEvaluation {
    double temperature_k{};
    std::array<double, 4> derivatives{};
    std::size_t derivative_count{};
};

struct FiniteThermalConnectionEvaluation {
    ThermalEndpointEvaluation from;
    ThermalEndpointEvaluation to;
    double heat_flow_w{};
    double constitutive_residual_w{};
    double effective_conductance_w_k{};
    double d_conductance_d_alpha{};
};

[[nodiscard]] ThermalEndpointEvaluation evaluate_thermal_endpoint(
    const ThermalEndpoint& endpoint,
    const core::ModelState& state);

[[nodiscard]] FiniteThermalConnectionEvaluation
evaluate_finite_thermal_connection(
    const FiniteThermalConnectionParameters& parameters,
    const core::ModelState& candidate);

class FiniteThermalConnectionEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit FiniteThermalConnectionEquationBlockDefinition(
        FiniteThermalConnectionParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const FiniteThermalConnectionParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    FiniteThermalConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_finite_thermal_connection_equation_block(
    FiniteThermalConnectionParameters parameters);

}  // namespace pts::devices
