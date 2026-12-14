#include "pts/runtime/committed_measurement_bus.hpp"

#include "pts/model/minimal_compiler.hpp"

#include <stdexcept>

namespace pts::runtime {

void CommittedMeasurementBus::configure_node_measurements(
    const std::size_t node_count) {
    node_results_.assign(node_count, model::EngineeringNodeResult{});
}

void CommittedMeasurementBus::refresh_node_measurements(
    const model::CompiledNetwork& network,
    const core::ModelState& committed,
    const solver::FiveEquationNetworkStepper& stepper) {
    if (node_results_.empty()) {
        return;
    }
    const solver::CommittedNodePropertyView properties =
        stepper.committed_node_properties();
    if (node_results_.size() != committed.nodes.size() ||
        network.network.nodes.size() != committed.nodes.size() ||
        properties.vapor.size() != committed.nodes.size() ||
        properties.liquid.size() != committed.nodes.size() ||
        properties.saturation.size() != committed.nodes.size()) {
        throw std::logic_error(
            "committed node measurement view has an invalid shape");
    }
    for (std::size_t node = 0U; node < committed.nodes.size(); ++node) {
        node_results_[node] = model::make_engineering_node_result(
            committed.nodes[node],
            network.network.nodes[node].volume_m3,
            properties.vapor[node],
            properties.liquid[node],
            properties.saturation[node]);
    }
}

double CommittedMeasurementBus::node_value(
    const std::size_t node_index,
    const model::EngineeringNodeMeasurement measurement) const {
    return model::engineering_node_measurement_value(
        node_results_.at(node_index), measurement);
}

double CommittedMeasurementBus::network_flow_value(
    const solver::FiveEquationNetworkStepper& stepper,
    const std::size_t flow_index,
    const model::EngineeringFlowMeasurement measurement) const {
    const auto observations = stepper.committed_flow_observations();
    if (flow_index >= observations.size()) {
        throw std::out_of_range(
            "committed network flow measurement index is outside the model");
    }
    return model::engineering_flow_measurement_value(
        observations[flow_index], measurement);
}

double CommittedMeasurementBus::equation_block_flow_value(
    const solver::FiveEquationNetworkStepper& stepper,
    const std::size_t block_index,
    const model::EngineeringFlowMeasurement measurement) const {
    const solver::CommittedFlowObservation* observation =
        stepper.committed_equation_block_flow_observation(block_index);
    if (observation == nullptr) {
        throw std::logic_error("committed flow observation is unavailable");
    }
    return model::engineering_flow_measurement_value(*observation, measurement);
}

}  // namespace pts::runtime
