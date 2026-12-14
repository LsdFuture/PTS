#include "pts/devices/heat_pipe.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pts::devices {
namespace {
bool positive(double value) { return std::isfinite(value) && value > 0.; }
}
void validate_heat_pipe_parameters(const HeatPipeParameters& p) {
    if (p.pipe_count < 1 || p.pipe_count > 100000 ||
        !positive(p.evaporator_heat_capacity_per_pipe_j_k) ||
        !positive(p.condenser_heat_capacity_per_pipe_j_k) ||
        !positive(p.axial_conductance_per_pipe_w_k) || !positive(p.transport_capacity_per_pipe_w)) {
        throw std::invalid_argument("equivalent heat-pipe parameters are outside their domain");
    }
}
HeatPipeEvaluation evaluate_heat_pipe(const HeatPipeParameters& p, const HeatPipeState& old,
    const HeatPipeState& x, double dt, double fraction) {
    validate_heat_pipe_parameters(p);
    if (!positive(dt) || !std::isfinite(fraction) || fraction < 0. || fraction > 1. ||
        !std::ranges::all_of(old, [](double v) { return std::isfinite(v); }) ||
        !std::ranges::all_of(x, [](double v) { return std::isfinite(v); })) {
        throw std::invalid_argument("equivalent heat-pipe state, availability or step is invalid");
    }
    const double count = static_cast<double>(p.pipe_count);
    const double ce = count*p.evaporator_heat_capacity_per_pipe_j_k;
    const double cc = count*p.condenser_heat_capacity_per_pipe_j_k;
    // Smooth, passive, capacity-bounded equivalent constitutive law. The
    // selected sign follows the thermal gradient, not an imposed heat source.
    const double limit = count*p.transport_capacity_per_pipe_w*fraction;
    const double g = count*p.axial_conductance_per_pipe_w_k*fraction;
    const double z = p.axial_conductance_per_pipe_w_k*(x[0]-x[1])/p.transport_capacity_per_pipe_w;
    const double shape = std::tanh(z);
    const double q = limit*shape;
    const double derivative = g*(1.-shape*shape);
    return {
        .residuals = {ce*(x[0]-old[0])/dt+x[2], cc*(x[1]-old[1])/dt-x[2], x[2]-q},
        .jacobian = {ce/dt,0.,1., 0.,cc/dt,-1., -derivative,derivative,1.},
        .axial_heat_flow_w = q,
        .stored_thermal_energy_j = ce*x[0]+cc*x[1],
    };
}
} // namespace pts::devices
