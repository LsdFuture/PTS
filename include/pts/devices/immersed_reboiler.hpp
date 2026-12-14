#pragma once

#include "pts/devices/two_phase_control_volume.hpp"

#include <array>

namespace pts::devices {

struct ReboilerNozzle {
    double center_height_m{};
    double diameter_m{};
};

// Constant-area vertical vessel with uniformly distributed heat-transfer area.
// Port names describe nominal service, not a constraint on flow direction.
struct ImmersedReboilerSideParameters {
    double volume_m3{};
    double elevation_m{};
    double height_m{};
    ReboilerNozzle inlet;
    ReboilerNozzle outlet;
    double lower_heat_transfer_height_m{};
    double upper_heat_transfer_height_m{};
    double vapor_conductance_w_k{};
    double liquid_conductance_w_k{};
    physics::PhaseChangeParameters phase_change;
    physics::InterfacialHeatParameters interfacial_heat;
    std::string fluid_system_id;
    std::shared_ptr<const thermo::PhasePropertyBackend> phase_property_backend;
};

struct ImmersedReboilerParameters {
    ImmersedReboilerSideParameters hot;
    ImmersedReboilerSideParameters cold;
    double wall_heat_capacity_j_k{};
    double minimum_wall_temperature_k{250.0};
    double maximum_wall_temperature_k{2000.0};
    double nominal_wall_temperature_k{500.0};
    double maximum_heat_flow_w{};
};

inline constexpr std::array<std::string_view,30> immersed_reboiler_output_ids{
    "hot_pressure_pa","hot_void_fraction","hot_liquid_level_m","hot_vapor_temperature_k","hot_liquid_temperature_k",
    "hot_vapor_mass_kg","hot_liquid_mass_kg","hot_total_mass_kg","hot_total_internal_energy_j",
    "hot_vapor_conductance_w_k","hot_liquid_conductance_w_k","hot_vapor_heat_flow_w","hot_liquid_heat_flow_w","hot_heat_flow_w",
    "cold_pressure_pa","cold_void_fraction","cold_liquid_level_m","cold_vapor_temperature_k","cold_liquid_temperature_k",
    "cold_vapor_mass_kg","cold_liquid_mass_kg","cold_total_mass_kg","cold_total_internal_energy_j",
    "cold_vapor_conductance_w_k","cold_liquid_conductance_w_k","cold_vapor_heat_flow_w","cold_liquid_heat_flow_w","cold_heat_flow_w",
    "wall_temperature_k","wall_stored_energy_j"};
using ImmersedReboilerOutput = std::array<double,immersed_reboiler_output_ids.size()>;
inline constexpr std::array<std::string_view,30> immersed_reboiler_output_names{
    "热侧压力","热侧空泡份额","热侧液位","热侧汽相温度","热侧液相温度",
    "热侧汽相质量","热侧液相质量","热侧总质量","热侧流体内能",
    "热侧汽相有效传热能力","热侧液相有效传热能力","热侧汽相热流","热侧液相热流","热侧总热流",
    "冷侧压力","冷侧空泡份额","冷侧液位","冷侧汽相温度","冷侧液相温度",
    "冷侧汽相质量","冷侧液相质量","冷侧总质量","冷侧流体内能",
    "冷侧汽相有效传热能力","冷侧液相有效传热能力","冷侧汽相热流","冷侧液相热流","冷侧总热流",
    "壁面温度","壁面储能"};
inline constexpr std::array<std::string_view,30> immersed_reboiler_output_units{
    "Pa","1","m","K","K","kg","kg","kg","J","W/K","W/K","W","W","W",
    "Pa","1","m","K","K","kg","kg","kg","J","W/K","W/K","W","W","W","K","J"};
// On-demand result evaluation, outside residual/Jacobian assembly.
[[nodiscard]] ImmersedReboilerOutput evaluate_immersed_reboiler_output(
    const ImmersedReboilerParameters& parameters, const core::ModelState& state, std::size_t device_value_begin);

// One device, not a second set of equations: two existing control volumes,
// one existing thermal capacitance and four existing phase heat connections.
// Local coordinates: hot [p,alpha,hg,hl], cold [p,alpha,hg,hl], wall T,
// Q_hot_vapor, Q_hot_liquid, Q_cold_vapor, Q_cold_liquid. Positive Q is
// hot -> wall -> cold. All 13 coordinates participate in the network Newton
// solve. Internal heat ports and neutral CV heat inputs are not public ports.
class ImmersedReboilerEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    static constexpr std::size_t value_count = 13U;
    static constexpr std::array<std::string_view, 4> fluid_port_ids{
        "hot_inlet", "hot_outlet", "cold_inlet", "cold_outlet"};

    explicit ImmersedReboilerEquationBlockDefinition(ImmersedReboilerParameters parameters);
    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor() const noexcept override;
    void append_sparsity(solver::EquationBlockLocation location,
        const solver::DofLayout& layout, std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location, const solver::CscPattern& pattern) const override;
    [[nodiscard]] const ImmersedReboilerParameters& parameters() const noexcept { return parameters_; }
    [[nodiscard]] physics::VesselPortGeometry nozzle_geometry(std::string_view port_id) const;
    [[nodiscard]] double control_measurement_at(std::size_t measurement_index,
        const core::ModelState& committed, std::size_t device_value_begin) const override;

private:
    ImmersedReboilerParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_immersed_reboiler_equation_block(ImmersedReboilerParameters parameters);

}  // namespace pts::devices
