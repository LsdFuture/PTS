#include "pts/model/engineering_input.hpp"

#include "pts/thermo/seuif97_backend.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>

namespace pts::model {
namespace {

using Json = nlohmann::json;

[[noreturn]] void fail(
    const std::string_view context,
    const std::string& message) {
    throw EngineeringInputError(std::string(context) + ": " + message);
}

double number(
    const Json& object,
    const std::string_view field,
    const std::string_view context) {
    if (!object.contains(field) || !object.at(field).is_number()) {
        fail(context, "property '" + std::string(field) + "' must be numeric");
    }
    const double value = object.at(field).get<double>();
    if (!std::isfinite(value)) {
        fail(context, "property '" + std::string(field) + "' must be finite");
    }
    return value;
}

std::string basis(const Json& input, const std::string_view context) {
    const bool has_temperature = input.contains("temperature_k");
    const bool has_vapor_temperature = input.contains("vapor_temperature_k");
    const bool has_liquid_temperature = input.contains("liquid_temperature_k");
    const bool has_phase_temperatures =
        has_vapor_temperature || has_liquid_temperature;
    const bool has_quality = input.contains("equilibrium_vapor_mass_fraction");
    const bool has_void_fraction = input.contains("void_fraction");
    const bool has_phase_enthalpy = input.contains("vapor_enthalpy_j_kg") ||
        input.contains("liquid_enthalpy_j_kg");
    const bool has_void_equilibrium =
        has_void_fraction && !has_phase_enthalpy && !has_phase_temperatures;
    const bool has_canonical = has_phase_enthalpy;
    const int supplied = static_cast<int>(has_temperature) +
        static_cast<int>(has_quality) + static_cast<int>(has_void_equilibrium) +
        static_cast<int>(has_phase_temperatures) + static_cast<int>(has_canonical);
    if (supplied != 1) {
        fail(
            context,
            "exactly one node input basis must be supplied: phase_ph, "
            "pressure_temperature, pressure_void_fraction, "
            "pressure_void_phase_temperatures, or "
            "pressure_equilibrium_quality");
    }
    const std::string inferred = has_temperature
        ? "pressure_temperature"
        : has_quality ? "pressure_equilibrium_quality"
        : has_phase_temperatures ? "pressure_void_phase_temperatures"
        : has_void_equilibrium ? "pressure_void_fraction" : "phase_ph";
    if (!input.contains("state_basis")) {
        return inferred;
    }
    if (!input.at("state_basis").is_string()) {
        fail(context, "property 'state_basis' must be a string");
    }
    const std::string declared = input.at("state_basis").get<std::string>();
    if (declared != inferred) {
        fail(
            context,
            "state_basis '" + declared + "' conflicts with supplied fields");
    }
    return declared;
}

void validate_canonical(
    const core::NodeState& state,
    const std::string_view context,
    const thermo::PhasePropertyBackend& properties) {
    if (state.void_fraction < 0.0 || state.void_fraction > 1.0) {
        fail(context, "void_fraction must be in [0,1]");
    }
    try {
        static_cast<void>(properties.evaluate({
            thermo::Phase::vapor,
            state.pressure_pa,
            state.vapor_enthalpy_j_kg,
        }));
        static_cast<void>(properties.evaluate({
            thermo::Phase::liquid,
            state.pressure_pa,
            state.liquid_enthalpy_j_kg,
        }));
    } catch (const std::exception& error) {
        fail(context, "property validation failed: " + std::string(error.what()));
    }
}

double enthalpy_matching_temperature(
    const thermo::Phase phase,
    const double pressure_pa,
    const double target_temperature_k,
    double enthalpy_j_kg,
    const std::string_view context,
    const thermo::PhasePropertyBackend& properties) {
    for (int iteration = 0; iteration < 8; ++iteration) {
        const thermo::PhaseState state = properties.evaluate({
            phase,
            pressure_pa,
            enthalpy_j_kg,
        });
        const double error_k = state.temperature_k - target_temperature_k;
        if (std::abs(error_k) <= 1.0e-8) {
            return enthalpy_j_kg;
        }
        if (!std::isfinite(state.d_temperature_d_enthalpy) ||
            std::abs(state.d_temperature_d_enthalpy) < 1.0e-12) {
            fail(context, "p-h temperature derivative is singular during p-T conversion");
        }
        enthalpy_j_kg -= error_k / state.d_temperature_d_enthalpy;
    }
    const double remaining_error = properties.evaluate({
        phase,
        pressure_pa,
        enthalpy_j_kg,
    }).temperature_k - target_temperature_k;
    if (std::abs(remaining_error) > 1.0e-6) {
        fail(context, "p-T to canonical p-h conversion did not converge");
    }
    return enthalpy_j_kg;
}

}  // namespace

double rotational_speed_rpm_to_rad_s(const double speed_rpm) {
    if (!std::isfinite(speed_rpm)) {
        throw EngineeringInputError("rotational speed in rpm must be finite");
    }
    return speed_rpm * (2.0 * std::numbers::pi / 60.0);
}

double rotational_speed_rad_s_to_rpm(const double speed_rad_s) {
    if (!std::isfinite(speed_rad_s)) {
        throw EngineeringInputError("rotational speed in rad/s must be finite");
    }
    return speed_rad_s * (60.0 / (2.0 * std::numbers::pi));
}

double resolve_rotational_speed_rad_s_input(
    const Json& input,
    const std::string_view rpm_field,
    const std::string_view legacy_rad_s_field,
    const std::string_view context) {
    const bool has_rpm = input.contains(rpm_field);
    const bool has_rad_s = input.contains(legacy_rad_s_field);
    if (has_rpm == has_rad_s) {
        fail(
            context,
            "exactly one of '" + std::string(rpm_field) + "' or legacy '" +
                std::string(legacy_rad_s_field) + "' must be supplied");
    }
    if (has_rpm) {
        return rotational_speed_rpm_to_rad_s(
            number(input, rpm_field, context));
    }
    return number(input, legacy_rad_s_field, context);
}

core::NodeState resolve_node_state_input(
    const Json& input,
    const std::string_view context) {
    const thermo::Seuif97Backend properties;
    const thermo::Seuif97PhaseBackend phase_properties;
    return resolve_node_state_input(
        input, context, properties, phase_properties);
}

core::NodeState resolve_node_state_input(
    const Json& input,
    const std::string_view context,
    const thermo::PropertyBackend& properties,
    const thermo::PhasePropertyBackend& phase_properties) {
    if (!input.is_object()) {
        fail(context, "node state must be an object");
    }
    const double pressure_pa = number(input, "pressure_pa", context);
    const std::string selected_basis = basis(input, context);
    core::NodeState state;
    if (selected_basis == "phase_ph") {
        if (!input.contains("void_fraction") ||
            !input.contains("vapor_enthalpy_j_kg") ||
            !input.contains("liquid_enthalpy_j_kg")) {
            fail(context, "phase_ph requires void_fraction and both phase enthalpies");
        }
        state = {
            .pressure_pa = pressure_pa,
            .void_fraction = number(input, "void_fraction", context),
            .vapor_enthalpy_j_kg =
                number(input, "vapor_enthalpy_j_kg", context),
            .liquid_enthalpy_j_kg =
                number(input, "liquid_enthalpy_j_kg", context),
        };
    } else if (selected_basis == "pressure_temperature") {
        const double temperature_k = number(input, "temperature_k", context);
        try {
            const thermo::SaturationState saturation =
                phase_properties.evaluate_saturation(pressure_pa);
            constexpr double saturation_ambiguity_k = 1.0e-4;
            if (std::abs(temperature_k - saturation.temperature_k) <=
                saturation_ambiguity_k) {
                fail(
                    context,
                    "pressure_temperature lies on the saturation line; use "
                    "pressure_equilibrium_quality to specify the two-phase proportion");
            }
            const thermo::PropertyResult value = properties.evaluate({
                .pressure_pa = pressure_pa,
                .temperature_k = temperature_k,
            });
            if (temperature_k < saturation.temperature_k) {
                const double enthalpy = enthalpy_matching_temperature(
                    thermo::Phase::liquid,
                    pressure_pa,
                    temperature_k,
                    value.specific_enthalpy_j_kg,
                    context, phase_properties);
                state = {
                    .pressure_pa = pressure_pa,
                    .void_fraction = 0.0,
                    .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
                    .liquid_enthalpy_j_kg = enthalpy,
                };
            } else {
                const double enthalpy = enthalpy_matching_temperature(
                    thermo::Phase::vapor,
                    pressure_pa,
                    temperature_k,
                    value.specific_enthalpy_j_kg,
                    context, phase_properties);
                state = {
                    .pressure_pa = pressure_pa,
                    .void_fraction = 1.0,
                    .vapor_enthalpy_j_kg = enthalpy,
                    .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
                };
            }
        } catch (const EngineeringInputError&) {
            throw;
        } catch (const std::exception& error) {
            fail(context, "pressure-temperature conversion failed: " +
                              std::string(error.what()));
        }
    } else if (selected_basis == "pressure_void_phase_temperatures") {
        if (!input.contains("void_fraction") ||
            !input.contains("vapor_temperature_k") ||
            !input.contains("liquid_temperature_k")) {
            fail(
                context,
                "pressure_void_phase_temperatures requires void_fraction and "
                "both phase temperatures");
        }
        const double void_fraction = number(input, "void_fraction", context);
        if (void_fraction < 0.0 || void_fraction > 1.0) {
            fail(context, "void_fraction must be in [0,1]");
        }
        try {
            const thermo::SaturationState saturation =
                phase_properties.evaluate_saturation(pressure_pa);
            state = {
                .pressure_pa = pressure_pa,
                .void_fraction = void_fraction,
                .vapor_enthalpy_j_kg = enthalpy_matching_temperature(
                    thermo::Phase::vapor, pressure_pa,
                    number(input, "vapor_temperature_k", context),
                    saturation.vapor_enthalpy_j_kg,
                    context, phase_properties),
                .liquid_enthalpy_j_kg = enthalpy_matching_temperature(
                    thermo::Phase::liquid, pressure_pa,
                    number(input, "liquid_temperature_k", context),
                    saturation.liquid_enthalpy_j_kg,
                    context, phase_properties),
            };
        } catch (const EngineeringInputError&) {
            throw;
        } catch (const std::exception& error) {
            fail(context, "phase-temperature conversion failed: " +
                              std::string(error.what()));
        }
    } else if (selected_basis == "pressure_void_fraction") {
        const double void_fraction = number(input, "void_fraction", context);
        if (void_fraction < 0.0 || void_fraction > 1.0) {
            fail(context, "void_fraction must be in [0,1]");
        }
        try {
            const thermo::SaturationState saturation =
                phase_properties.evaluate_saturation(pressure_pa);
            state = {
                .pressure_pa = pressure_pa,
                .void_fraction = void_fraction,
                .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
                .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
            };
        } catch (const std::exception& error) {
            fail(context, "pressure-void-fraction conversion failed: " +
                              std::string(error.what()));
        }
    } else {
        const double quality =
            number(input, "equilibrium_vapor_mass_fraction", context);
        if (quality < 0.0 || quality > 1.0) {
            fail(context, "equilibrium_vapor_mass_fraction must be in [0,1]");
        }
        try {
            const thermo::SaturationState saturation =
                phase_properties.evaluate_saturation(pressure_pa);
            double void_fraction = 0.0;
            if (quality >= 1.0) {
                void_fraction = 1.0;
            } else if (quality > 0.0) {
                const double vapor_volume = quality / saturation.vapor_density_kg_m3;
                const double liquid_volume =
                    (1.0 - quality) / saturation.liquid_density_kg_m3;
                void_fraction = vapor_volume / (vapor_volume + liquid_volume);
            }
            state = {
                .pressure_pa = pressure_pa,
                .void_fraction = void_fraction,
                .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
                .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
            };
        } catch (const std::exception& error) {
            fail(context, "equilibrium-quality conversion failed: " +
                              std::string(error.what()));
        }
    }
    validate_canonical(state, context, phase_properties);
    return state;
}

thermo::PressureEnthalpyPoint resolve_single_phase_state_input(
    const Json& input,
    const std::string_view context,
    const thermo::PropertyBackend& properties) {
    if (!input.is_object()) {
        fail(context, "single-phase state must be an object");
    }
    const double pressure_pa = number(input, "pressure_pa", context);
    const bool has_temperature = input.contains("temperature_k");
    const bool has_enthalpy = input.contains("specific_enthalpy_j_kg");
    if (has_temperature == has_enthalpy) {
        fail(
            context,
            "exactly one of temperature_k or specific_enthalpy_j_kg must be supplied");
    }
    const std::string inferred = has_temperature
        ? "pressure_temperature" : "pressure_specific_enthalpy";
    if (input.contains("state_basis")) {
        if (!input.at("state_basis").is_string()) {
            fail(context, "property 'state_basis' must be a string");
        }
        const std::string declared = input.at("state_basis").get<std::string>();
        if (declared != inferred) {
            fail(
                context,
                "state_basis '" + declared + "' conflicts with supplied fields");
        }
    }
    try {
        if (has_temperature) {
            const thermo::PropertyResult state = properties.evaluate({
                .pressure_pa = pressure_pa,
                .temperature_k = number(input, "temperature_k", context),
            });
            return {
                .pressure_pa = pressure_pa,
                .specific_enthalpy_j_kg = state.specific_enthalpy_j_kg,
            };
        }
        const thermo::PressureEnthalpyPoint result{
            .pressure_pa = pressure_pa,
            .specific_enthalpy_j_kg =
                number(input, "specific_enthalpy_j_kg", context),
        };
        static_cast<void>(properties.evaluate(result));
        return result;
    } catch (const EngineeringInputError&) {
        throw;
    } catch (const std::exception& error) {
        fail(context, "single-phase state conversion failed: " +
                          std::string(error.what()));
    }
}

double resolve_phase_specific_enthalpy_input(
    const double pressure_pa,
    const double temperature_k,
    const thermo::Phase phase,
    const std::string_view context,
    const thermo::PhasePropertyBackend& properties) {
    if (!std::isfinite(pressure_pa) || pressure_pa <= 0.0) {
        fail(context, "pressure must be positive and finite");
    }
    if (!std::isfinite(temperature_k) || temperature_k <= 0.0) {
        fail(context, "temperature must be positive and finite");
    }
    try {
        const thermo::SaturationState saturation =
            properties.evaluate_saturation(pressure_pa);
        if (phase == thermo::Phase::liquid &&
            temperature_k > saturation.temperature_k + 1.0e-4) {
            fail(context, "liquid temperature is above saturation at the given pressure");
        }
        if (phase == thermo::Phase::vapor &&
            temperature_k < saturation.temperature_k - 1.0e-4) {
            fail(context, "vapor temperature is below saturation at the given pressure");
        }
        const double initial_enthalpy = phase == thermo::Phase::liquid
            ? saturation.liquid_enthalpy_j_kg
            : saturation.vapor_enthalpy_j_kg;
        return enthalpy_matching_temperature(
            phase, pressure_pa, temperature_k, initial_enthalpy,
            context, properties);
    } catch (const EngineeringInputError&) {
        throw;
    } catch (const std::exception& error) {
        fail(context, "pressure-temperature conversion failed: " +
                          std::string(error.what()));
    }
}

double node_mixture_density_kg_m3(const core::NodeState& state) {
    const thermo::Seuif97PhaseBackend properties;
    return node_mixture_density_kg_m3(state, properties);
}

double node_mixture_density_kg_m3(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    const double vapor_density = properties.evaluate({
        thermo::Phase::vapor,
        state.pressure_pa,
        state.vapor_enthalpy_j_kg,
    }).density_kg_m3;
    const double liquid_density = properties.evaluate({
        thermo::Phase::liquid,
        state.pressure_pa,
        state.liquid_enthalpy_j_kg,
    }).density_kg_m3;
    return state.void_fraction * vapor_density +
        (1.0 - state.void_fraction) * liquid_density;
}

double resolve_mass_flow_input(
    const Json& input,
    const double area_m2,
    const core::NodeState& reference_node_state,
    const std::string_view context) {
    const thermo::Seuif97PhaseBackend properties;
    return resolve_mass_flow_input(
        input, area_m2, reference_node_state, context, properties);
}

double resolve_mass_flow_input(
    const Json& input,
    const double area_m2,
    const core::NodeState& reference_node_state,
    const std::string_view context,
    const thermo::PhasePropertyBackend& properties) {
    if (!(area_m2 > 0.0) || !std::isfinite(area_m2)) {
        fail(context, "flow area must be finite and positive");
    }
    const bool has_mass_flow = input.contains("mass_flow_kg_s");
    const bool has_velocity = input.contains("mixture_velocity_m_s");
    if (has_mass_flow == has_velocity) {
        fail(
            context,
            "exactly one of mass_flow_kg_s or mixture_velocity_m_s must be supplied");
    }
    if (has_mass_flow) {
        return number(input, "mass_flow_kg_s", context);
    }
    const double velocity = number(input, "mixture_velocity_m_s", context);
    try {
        return velocity * area_m2 *
            node_mixture_density_kg_m3(reference_node_state, properties);
    } catch (const std::exception& error) {
        fail(context, "velocity-to-mass-flow conversion failed: " +
                          std::string(error.what()));
    }
}

}  // namespace pts::model
