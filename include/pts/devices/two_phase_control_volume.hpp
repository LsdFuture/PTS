#pragma once

#include "pts/physics/inventory.hpp"
#include "pts/physics/interfacial_heat.hpp"
#include "pts/physics/phase_change.hpp"
#include "pts/physics/vessel_port.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace pts::devices {

struct OpenVesselNozzle {
    std::string id;
    double center_height_m{};
    double diameter_m{};
};

struct TwoPhaseVesselGeometry {
    double height_m{};
    std::vector<OpenVesselNozzle> nozzles;
};

struct TwoPhaseControlVolumeParameters {
    double volume_m3{};
    double elevation_m{};
    std::vector<std::string> fluid_port_ids{"fluid"};
    physics::PhaseChangeParameters phase_change;
    // Shared model closure, in W/(m^3 K). With phase change enabled, heat and
    // mass exchange use one saturated interface; otherwise this is sensible
    // heat only. Zero disables the interfacial heat-driven contribution.
    physics::InterfacialHeatParameters interfacial_heat;
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
    // Optional constant-area open vessel. elevation_m is then the bottom
    // elevation; stored pressure is referenced to the phase interface.
    std::optional<TwoPhaseVesselGeometry> vessel_geometry;
};

[[nodiscard]] std::optional<physics::VesselPortGeometry> vessel_nozzle_geometry(
    const TwoPhaseControlVolumeParameters& parameters, std::string_view port_id);

enum class TwoPhaseControlVolumePhaseMode {
    two_phase,
    liquid_only,
    vapor_only,
};

[[nodiscard]] TwoPhaseControlVolumePhaseMode
two_phase_control_volume_phase_mode(const core::NodeState& state) noexcept;

struct TwoPhaseControlVolumeEvaluation {
    // Row order: vapor mass, liquid mass, vapor energy, liquid energy.
    std::array<double, 4> residuals{};
    // Row-major derivatives against [p, alpha, h_g, h_l].
    std::array<double, 16> jacobian{};
    physics::InventoryEvaluation inventory;
};

// Storage and pressure work, plus sensible exchange only when phase change is
// disabled. The compiled block adds coupled heat/mass exchange using the
// saturation state and wall inputs when phase change is enabled.
[[nodiscard]] TwoPhaseControlVolumeEvaluation evaluate_two_phase_control_volume(
    const TwoPhaseControlVolumeParameters& parameters,
    const core::NodeState& previous,
    const core::NodeState& candidate,
    const thermo::PhaseState& previous_vapor,
    const thermo::PhaseState& previous_liquid,
    const thermo::PhaseState& candidate_vapor,
    const thermo::PhaseState& candidate_liquid,
    double step_s);

class TwoPhaseControlVolumeEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit TwoPhaseControlVolumeEquationBlockDefinition(
        TwoPhaseControlVolumeParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const TwoPhaseControlVolumeParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    TwoPhaseControlVolumeParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_two_phase_control_volume_equation_block(
    TwoPhaseControlVolumeParameters parameters);

}  // namespace pts::devices
