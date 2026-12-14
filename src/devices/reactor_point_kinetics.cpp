#include "pts/devices/reactor_point_kinetics.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace pts::devices {
namespace {
bool positive(double value) { return std::isfinite(value) && value > 0.; }
}

void validate_reactor_point_kinetics_parameters(const ReactorPointKineticsParameters& p) {
    const double beta = std::accumulate(p.delayed_neutron_fractions.begin(), p.delayed_neutron_fractions.end(), 0.);
    if (!std::ranges::all_of(p.delayed_neutron_fractions, positive) || beta >= 1. ||
        !std::ranges::all_of(p.delayed_neutron_decay_constants_per_s, positive) ||
        !positive(p.prompt_generation_time_s) || !positive(p.fuel_heat_capacity_j_k) ||
        !positive(p.structure_heat_capacity_j_k) || !positive(p.fuel_to_structure_conductance_w_k) ||
        !positive(p.reference_fuel_temperature_k) || !positive(p.reference_structure_temperature_k) ||
        !std::isfinite(p.fuel_feedback_pcm_per_k) || !std::isfinite(p.structure_feedback_pcm_per_k) ||
        !std::isfinite(p.decay_heat_fraction) || p.decay_heat_fraction < 0. || p.decay_heat_fraction >= 1. ||
        !positive(p.decay_heat_time_constant_s)) {
        throw std::invalid_argument("point-kinetics reactor parameters are outside their domain");
    }
}

ReactorPointKineticsEvaluation evaluate_reactor_point_kinetics(
    const ReactorPointKineticsParameters& p, const ReactorPointKineticsState& old,
    const ReactorPointKineticsState& x, double dt, double external_pcm) {
    validate_reactor_point_kinetics_parameters(p);
    if (!positive(dt) || !std::isfinite(external_pcm) ||
        !std::ranges::all_of(old, [](double v) { return std::isfinite(v); }) ||
        !std::ranges::all_of(x, [](double v) { return std::isfinite(v); })) {
        throw std::invalid_argument("point-kinetics reactor state, reactivity or step is invalid");
    }
    ReactorPointKineticsEvaluation v;
    auto j = [&](std::size_t row, std::size_t column) -> double& { return v.jacobian[row*12+column]; };
    const double beta = std::accumulate(p.delayed_neutron_fractions.begin(), p.delayed_neutron_fractions.end(), 0.);
    const double rho = x[10]*1.e-5;
    v.residuals[0] = (x[0]-old[0])/dt - (rho-beta)*x[0]/p.prompt_generation_time_s;
    j(0,0) = 1./dt-(rho-beta)/p.prompt_generation_time_s;
    j(0,10) = -1.e-5*x[0]/p.prompt_generation_time_s;
    for (std::size_t i = 0; i < 6; ++i) {
        const auto k = i+1;
        const double lambda = p.delayed_neutron_decay_constants_per_s[i];
        v.residuals[0] -= p.delayed_neutron_fractions[i]*x[k]/p.prompt_generation_time_s;
        j(0,k) = -p.delayed_neutron_fractions[i]/p.prompt_generation_time_s;
        v.residuals[k] = (x[k]-old[k])/dt-lambda*(x[0]-x[k]);
        j(k,k) = 1./dt+lambda;
        j(k,0) = -lambda;
    }
    const double decay_rate = 1./p.decay_heat_time_constant_s;
    v.residuals[7] = (x[7]-old[7])/dt-decay_rate*(x[0]-x[7]);
    j(7,7) = 1./dt+decay_rate;
    j(7,0) = -decay_rate;
    const double g = p.fuel_to_structure_conductance_w_k;
    v.fuel_to_structure_heat_w = g*(x[8]-x[9]);
    v.stored_thermal_energy_j = p.fuel_heat_capacity_j_k*x[8]+p.structure_heat_capacity_j_k*x[9];
    v.residuals[8] = p.fuel_heat_capacity_j_k*(x[8]-old[8])/dt+v.fuel_to_structure_heat_w-x[11];
    v.residuals[9] = p.structure_heat_capacity_j_k*(x[9]-old[9])/dt-v.fuel_to_structure_heat_w;
    j(8,8) = p.fuel_heat_capacity_j_k/dt+g;
    j(8,9) = -g;
    j(8,11) = -1.;
    j(9,9) = p.structure_heat_capacity_j_k/dt+g;
    j(9,8) = -g;
    v.residuals[10] = x[10]-external_pcm-p.fuel_feedback_pcm_per_k*(x[8]-p.reference_fuel_temperature_k)
        -p.structure_feedback_pcm_per_k*(x[9]-p.reference_structure_temperature_k);
    j(10,10) = 1.;
    j(10,8) = -p.fuel_feedback_pcm_per_k;
    j(10,9) = -p.structure_feedback_pcm_per_k;
    v.residuals[11] = x[11]-(1.-p.decay_heat_fraction)*x[0]-p.decay_heat_fraction*x[7];
    j(11,11) = 1.;
    j(11,0) = -(1.-p.decay_heat_fraction);
    j(11,7) = -p.decay_heat_fraction;
    return v;
}
} // namespace pts::devices
