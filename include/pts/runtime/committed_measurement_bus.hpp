#pragma once

#include "pts/model/engineering_results.hpp"

#include <cstddef>
#include <vector>

namespace pts::model {
struct CompiledNetwork;
}

namespace pts::runtime {

// Read-only adapter between a successfully committed solver state and
// real-time control consumers. Node engineering quantities are preallocated
// and refreshed once per control interval; flow quantities are read from the
// solver's already committed lightweight observations. No property query or
// allocation is performed while a controller reads a measurement.
class CommittedMeasurementBus {
public:
    void configure_node_measurements(std::size_t node_count);

    [[nodiscard]] bool node_measurements_enabled() const noexcept {
        return !node_results_.empty();
    }

    void refresh_node_measurements(
        const model::CompiledNetwork& network,
        const core::ModelState& committed,
        const solver::FiveEquationNetworkStepper& stepper);

    [[nodiscard]] double node_value(
        std::size_t node_index,
        model::EngineeringNodeMeasurement measurement) const;

    [[nodiscard]] double network_flow_value(
        const solver::FiveEquationNetworkStepper& stepper,
        std::size_t flow_index,
        model::EngineeringFlowMeasurement measurement) const;

    [[nodiscard]] double equation_block_flow_value(
        const solver::FiveEquationNetworkStepper& stepper,
        std::size_t block_index,
        model::EngineeringFlowMeasurement measurement) const;

private:
    std::vector<model::EngineeringNodeResult> node_results_;
};

}  // namespace pts::runtime
