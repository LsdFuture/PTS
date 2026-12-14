#include "pts/devices/surge_tank.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <unordered_set>
#include <utility>

namespace pts::devices {
namespace {

constexpr double gravity_m_s2 = 9.80665;
constexpr double liquid_port_void_fraction_floor = 1.0e-8;
constexpr std::size_t cover_gas_pressure = 0U;
constexpr std::size_t liquid_level = 1U;
constexpr std::size_t liquid_enthalpy = 2U;
constexpr std::size_t first_port_pressure = 3U;

std::size_t port_void_fraction(
    const SurgeTankParameters& parameters) noexcept {
    return first_port_pressure + parameters.fluid_ports.size();
}

std::size_t port_vapor_enthalpy(
    const SurgeTankParameters& parameters) noexcept {
    return port_void_fraction(parameters) + 1U;
}

double value_at(
    const SurgeTankParameters& parameters,
    const core::ModelState& state,
    const std::size_t local_coordinate) {
    const std::size_t index =
        parameters.first_device_value + local_coordinate;
    if (index >= state.device_values.size()) {
        throw std::invalid_argument(
            "surge-tank state has the wrong device-value shape");
    }
    return state.device_values[index];
}

double reference_cover_gas_volume(
    const SurgeTankParameters& parameters) noexcept {
    return parameters.total_volume_m3 -
        parameters.cross_section_area_m2 *
            parameters.nominal_liquid_level_m;
}

double cover_gas_volume(
    const SurgeTankParameters& parameters,
    const double level_m) noexcept {
    return parameters.total_volume_m3 -
        parameters.cross_section_area_m2 * level_m;
}

double cover_gas_target_pressure(
    const SurgeTankParameters& parameters,
    const double level_m) {
    const double gas_volume = cover_gas_volume(parameters, level_m);
    if (!(gas_volume > 0.0)) {
        throw std::invalid_argument(
            "surge-tank non-condensable-gas-space volume is not positive");
    }
    return parameters.reference_cover_gas_pressure_pa *
        std::pow(
            reference_cover_gas_volume(parameters) / gas_volume,
            parameters.cover_gas_polytropic_exponent);
}

void validate_parameters(const SurgeTankParameters& parameters) {
    const auto positive_finite = [](const double value) {
        return std::isfinite(value) && value > 0.0;
    };
    if (!positive_finite(parameters.total_volume_m3) ||
        !positive_finite(parameters.cross_section_area_m2) ||
        !std::isfinite(parameters.bottom_elevation_m) ||
        !std::isfinite(parameters.minimum_liquid_level_m) ||
        parameters.minimum_liquid_level_m < 0.0 ||
        !positive_finite(parameters.maximum_liquid_level_m) ||
        !std::isfinite(parameters.nominal_liquid_level_m) ||
        parameters.minimum_liquid_level_m >=
            parameters.maximum_liquid_level_m ||
        parameters.nominal_liquid_level_m <
            parameters.minimum_liquid_level_m ||
        parameters.nominal_liquid_level_m >
            parameters.maximum_liquid_level_m ||
        parameters.cross_section_area_m2 *
                parameters.maximum_liquid_level_m >=
            parameters.total_volume_m3 ||
        !positive_finite(parameters.reference_cover_gas_pressure_pa) ||
        !std::isfinite(parameters.cover_gas_polytropic_exponent) ||
        parameters.cover_gas_polytropic_exponent < 1.0 ||
        parameters.cover_gas_polytropic_exponent > 1.67 ||
        !positive_finite(parameters.minimum_cover_gas_pressure_pa) ||
        !positive_finite(parameters.maximum_cover_gas_pressure_pa) ||
        parameters.minimum_cover_gas_pressure_pa >=
            parameters.maximum_cover_gas_pressure_pa ||
        parameters.minimum_cover_gas_pressure_pa <
            thermo::first_release_minimum_pressure_pa ||
        parameters.maximum_cover_gas_pressure_pa >
            thermo::first_release_maximum_pressure_pa ||
        !positive_finite(parameters.minimum_liquid_temperature_k) ||
        !positive_finite(parameters.maximum_liquid_temperature_k) ||
        !positive_finite(parameters.nominal_liquid_temperature_k) ||
        parameters.minimum_liquid_temperature_k >=
            parameters.nominal_liquid_temperature_k ||
        parameters.nominal_liquid_temperature_k >=
            parameters.maximum_liquid_temperature_k ||
        !positive_finite(parameters.minimum_internal_liquid_enthalpy_j_kg) ||
        !positive_finite(parameters.maximum_internal_liquid_enthalpy_j_kg) ||
        !positive_finite(parameters.nominal_internal_liquid_enthalpy_j_kg) ||
        parameters.minimum_internal_liquid_enthalpy_j_kg >=
            parameters.maximum_internal_liquid_enthalpy_j_kg ||
        parameters.nominal_internal_liquid_enthalpy_j_kg <
            parameters.minimum_internal_liquid_enthalpy_j_kg ||
        parameters.nominal_internal_liquid_enthalpy_j_kg >
            parameters.maximum_internal_liquid_enthalpy_j_kg ||
        !positive_finite(parameters.port_protocol_vapor_enthalpy_j_kg) ||
        !positive_finite(parameters.maximum_liquid_mass_flow_kg_s) ||
        parameters.fluid_ports.empty() ||
        parameters.fluid_ports.size() > maximum_surge_tank_fluid_ports) {
        throw std::invalid_argument(
            "surge-tank parameters are outside their domain");
    }
    const double minimum_target = cover_gas_target_pressure(
        parameters, parameters.minimum_liquid_level_m);
    const double maximum_target = cover_gas_target_pressure(
        parameters, parameters.maximum_liquid_level_m);
    if (minimum_target < parameters.minimum_cover_gas_pressure_pa ||
        maximum_target > parameters.maximum_cover_gas_pressure_pa) {
        throw std::invalid_argument(
            "surge-tank non-condensable-gas-space pressure limits do not contain the level range");
    }
    std::unordered_set<std::string> port_ids;
    for (const SurgeTankFluidPortParameters& port : parameters.fluid_ports) {
        if (port.id.empty() || !port_ids.insert(port.id).second ||
            !std::isfinite(port.elevation_m) ||
            port.elevation_m < parameters.bottom_elevation_m ||
            port.elevation_m >
                parameters.bottom_elevation_m +
                    parameters.minimum_liquid_level_m) {
            throw std::invalid_argument(
                "surge-tank fluid port is invalid or may become uncovered");
        }
    }
    const auto properties = parameters.phase_property_backend != nullptr
        ? parameters.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    const auto liquid = properties->evaluate({
        thermo::Phase::liquid,
        parameters.reference_cover_gas_pressure_pa,
        parameters.nominal_internal_liquid_enthalpy_j_kg});
    if (liquid.status == thermo::PhasePropertyStatus::metastable_linearized) {
        throw std::invalid_argument(
            "surge-tank nominal liquid is metastable: this sealed gas-cushion tank "
            "does not model evaporation or steam storage; use a two-phase vessel");
    }
    for (const SurgeTankFluidPortParameters& port : parameters.fluid_ports) {
        const double submergence =
            parameters.nominal_liquid_level_m -
            (port.elevation_m - parameters.bottom_elevation_m);
        const double pressure = parameters.reference_cover_gas_pressure_pa +
            liquid.density_kg_m3 * gravity_m_s2 * submergence;
        static_cast<void>(properties->evaluate({
            thermo::Phase::liquid,
            pressure,
            parameters.nominal_internal_liquid_enthalpy_j_kg}));
        static_cast<void>(properties->evaluate({
            thermo::Phase::vapor,
            pressure,
            parameters.port_protocol_vapor_enthalpy_j_kg}));
    }
}

std::vector<solver::EquationBlockPortDefinition> make_ports(
    const SurgeTankParameters& parameters) {
    std::vector<solver::EquationBlockPortDefinition> ports;
    ports.reserve(parameters.fluid_ports.size());
    for (std::size_t index = 0U;
         index < parameters.fluid_ports.size(); ++index) {
        ports.push_back({
            .id = parameters.fluid_ports[index].id,
            .kind = solver::PhysicalPortKind::two_phase_fluid,
            .across_variable_indices = {
                first_port_pressure + index,
                port_void_fraction(parameters),
                port_vapor_enthalpy(parameters),
                liquid_enthalpy,
            },
            .through_equation_indices = {
                port_void_fraction(parameters),
                liquid_level,
                port_vapor_enthalpy(parameters),
                liquid_enthalpy,
            },
            .elevation_m = parameters.fluid_ports[index].elevation_m,
            .fluid_medium = solver::FluidMedium::water_steam,
            .fluid_phase_capability = solver::FluidPhaseCapability::liquid,
        });
    }
    return ports;
}

// Equation-block parameters are immutable and are validated when the
// definition is constructed.  Keep the public evaluator defensive, but let
// the compiled runtime path avoid repeating parameter-domain property flashes
// for every Newton candidate.
SurgeTankEvaluation evaluate_surge_tank_prevalidated(
    const SurgeTankParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    const thermo::PhaseState* previous_liquid_override);

class CompiledSurgeTankBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledSurgeTankBlock(
        SurgeTankParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          coordinate_count_(descriptor_.variables.size()) {
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "surge-tank coordinates are misaligned");
        }
        for (std::size_t row = 0U; row < coordinate_count_; ++row) {
            for (std::size_t column = 0U;
                 column < coordinate_count_; ++column) {
                slots_[row * maximum_surge_tank_coordinates + column] =
                    required_slot(
                        pattern,
                        location_.global_equation_begin + row,
                        location_.global_variable_begin + column);
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (!inputs.empty()) {
            throw std::invalid_argument(
                "surge tank does not accept runtime scalar inputs");
        }
        static_cast<void>(evaluate_surge_tank_prevalidated(
            parameters_, initial, initial, 0.02,
            &previous_liquid_state(initial)));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t,
        const double) const noexcept override {
        return false;
    }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <
                location_.global_equation_begin + coordinate_count_ ||
            column_scales.size() <
                location_.global_variable_begin + coordinate_count_) {
            throw std::invalid_argument(
                "surge-tank scale context is invalid");
        }
        const double mass_scale =
            parameters_.maximum_liquid_mass_flow_kg_s;
        const double power_scale = mass_scale *
            parameters_.maximum_internal_liquid_enthalpy_j_kg;
        row_scales[location_.global_equation_begin + cover_gas_pressure] =
            parameters_.reference_cover_gas_pressure_pa;
        row_scales[location_.global_equation_begin + liquid_level] =
            mass_scale;
        row_scales[location_.global_equation_begin + liquid_enthalpy] =
            power_scale;
        for (std::size_t port = 0U;
             port < parameters_.fluid_ports.size(); ++port) {
            row_scales[
                location_.global_equation_begin +
                first_port_pressure + port] =
                parameters_.reference_cover_gas_pressure_pa;
        }
        row_scales[
            location_.global_equation_begin +
            port_void_fraction(parameters_)] = mass_scale;
        row_scales[
            location_.global_equation_begin +
            port_vapor_enthalpy(parameters_)] = power_scale;
        for (std::size_t index = 0U; index < coordinate_count_; ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "surge tank received unexpected runtime inputs");
        }
        const SurgeTankEvaluation value = [&]() {
            if (validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                return retained;
            }
            return evaluate_surge_tank_prevalidated(
                parameters_, context.previous, context.candidate,
                context.step_s, &previous_liquid_state(context.previous));
        }();
        for (std::size_t row = 0U; row < coordinate_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row,
                value.residuals[row]);
            for (std::size_t column = 0U;
                 column < coordinate_count_; ++column) {
                system.add_jacobian(
                    slots_[
                        row * maximum_surge_tank_coordinates + column],
                    value.jacobian[
                        row * maximum_surge_tank_coordinates + column]);
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        validation_failure_ = nullptr;
        validation_exception_ = nullptr;
        try {
            const core::ModelState& previous = validation_previous_ != nullptr
                ? *validation_previous_
                : candidate;
            const double step_s = validation_previous_ != nullptr
                ? validation_step_s_
                : 0.02;
            const SurgeTankEvaluation value =
                evaluate_surge_tank_prevalidated(
                    parameters_, previous, candidate, step_s,
                    &previous_liquid_state(previous));
            validation_pressure_pa_ = value.cover_gas_pressure_pa;
            validation_enthalpy_j_kg_ = value.liquid_enthalpy_j_kg;
            validation_temperature_k_ = value.liquid_temperature_k;
            const auto in_range = [this](const double actual, const double minimum,
                                        const double maximum, const char* name) {
                if (!std::isfinite(actual) || actual < minimum || actual > maximum) {
                    validation_failure_ = name;
                    validation_value_ = actual;
                    validation_minimum_ = minimum;
                    validation_maximum_ = maximum;
                    return false;
                }
                return true;
            };
            if (!in_range(value.cover_gas_pressure_pa,
                          parameters_.minimum_cover_gas_pressure_pa,
                          parameters_.maximum_cover_gas_pressure_pa, "cover_gas_pressure_pa") ||
                !in_range(value.liquid_level_m, parameters_.minimum_liquid_level_m,
                          parameters_.maximum_liquid_level_m, "liquid_level_m") ||
                !in_range(value.liquid_temperature_k, parameters_.minimum_liquid_temperature_k,
                          parameters_.maximum_liquid_temperature_k, "liquid_temperature_k")) {
                return false;
            }
            // The property backend's metastable extension supports Newton
            // trials in models with phase change. It is not a boiling model
            // for this sealed, liquid-only tank. Reuse the evaluated status;
            // do not add a saturation query for every valid candidate.
            if (value.liquid_property_status == thermo::PhasePropertyStatus::metastable_linearized) {
                validation_failure_ = "metastable_liquid_without_phase_change";
                return false;
            }
            const double alpha = value_at(
                parameters_, candidate, port_void_fraction(parameters_));
            const double vapor_h = value_at(
                parameters_, candidate, port_vapor_enthalpy(parameters_));
            if (!in_range(alpha, 0.0, 1.0e-4, "port_void_fraction") ||
                !in_range(vapor_h, std::numeric_limits<double>::lowest(),
                          std::numeric_limits<double>::max(), "port_vapor_enthalpy_j_kg")) {
                return false;
            }
            // Fluid connectors validate the thermodynamic state presented at
            // each connected port.  Repeating liquid and vapor property
            // flashes here does not contribute to the surge-tank equations
            // and made the same endpoint state execute twice per candidate.
            if (retain_validated_step_evaluation_) {
                validated_step_evaluation_ = value;
            }
            return true;
        } catch (...) {
            validation_exception_ = std::current_exception();
            return false;
        }
    }

    [[nodiscard]] std::string state_validation_detail(
        const core::ModelState&) const override {
        if (validation_exception_ != nullptr) {
            try {
                std::rethrow_exception(validation_exception_);
            } catch (const std::exception& error) {
                return std::string("surge-tank evaluation failed: ") + error.what();
            } catch (...) {
                return "surge-tank evaluation failed: unknown exception";
            }
        }
        if (validation_failure_ == nullptr) return {};
        std::ostringstream detail;
        detail << std::setprecision(17) << validation_failure_;
        if (std::string_view(validation_failure_) == "metastable_liquid_without_phase_change") {
            detail << "; liquid-only gas-cushion tank has no evaporation or steam storage; "
                      "use a two-phase vessel or change the physical inlet/pressure conditions";
        } else {
            detail << " outside configured range: value=" << validation_value_
                   << ", limits=[" << validation_minimum_ << ',' << validation_maximum_ << ']';
        }
        detail << "; candidate liquid temperature_k=" << validation_temperature_k_
               << ", cover_gas_pressure_pa=" << validation_pressure_pa_
               << ", liquid_enthalpy_j_kg=" << validation_enthalpy_j_kg_;
        return detail.str();
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        discard_step_validation_cache();
        validation_previous_ = &previous;
        validation_step_s_ = step_s;
        retain_validated_step_evaluation_ = true;
        const bool valid = state_is_valid(candidate);
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
        if (!valid) {
            validated_step_evaluation_.reset();
        }
        return valid;
    }

    void discard_step_validation_cache() const noexcept override {
        validated_step_evaluation_.reset();
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
    }

private:
    [[nodiscard]] const thermo::PhaseState& previous_liquid_state(
        const core::ModelState& previous) const {
        const double pressure =
            value_at(parameters_, previous, cover_gas_pressure);
        const double enthalpy =
            value_at(parameters_, previous, liquid_enthalpy);
        if (!previous_liquid_.has_value() ||
            previous_liquid_pressure_pa_ != pressure ||
            previous_liquid_enthalpy_j_kg_ != enthalpy) {
            const auto properties =
                parameters_.phase_property_backend != nullptr
                ? parameters_.phase_property_backend
                : thermo::default_water_steam_phase_property_backend();
            previous_liquid_ = properties->evaluate({
                thermo::Phase::liquid, pressure, enthalpy});
            previous_liquid_pressure_pa_ = pressure;
            previous_liquid_enthalpy_j_kg_ = enthalpy;
        }
        return *previous_liquid_;
    }

    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot =
            pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "surge-tank sparse entry was not declared");
        }
        return *slot;
    }

    SurgeTankParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t coordinate_count_{};
    std::array<
        std::size_t,
        maximum_surge_tank_coordinates * maximum_surge_tank_coordinates>
        slots_{};
    mutable std::optional<SurgeTankEvaluation> validated_step_evaluation_;
    mutable const core::ModelState* validation_previous_{};
    mutable double validation_step_s_{};
    mutable bool retain_validated_step_evaluation_{};
    mutable std::optional<thermo::PhaseState> previous_liquid_;
    mutable double previous_liquid_pressure_pa_{};
    mutable double previous_liquid_enthalpy_j_kg_{};
    mutable const char* validation_failure_{};
    mutable std::exception_ptr validation_exception_;
    mutable double validation_value_{};
    mutable double validation_minimum_{};
    mutable double validation_maximum_{};
    mutable double validation_pressure_pa_{};
    mutable double validation_enthalpy_j_kg_{};
    mutable double validation_temperature_k_{};
};

}  // namespace

std::size_t surge_tank_coordinate_count(
    const SurgeTankParameters& parameters) noexcept {
    return 5U + parameters.fluid_ports.size();
}

namespace {

SurgeTankEvaluation evaluate_surge_tank_prevalidated(
    const SurgeTankParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const thermo::PhaseState* previous_liquid_override) {
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument(
            "surge-tank step must be finite and positive");
    }
    const std::size_t coordinates =
        surge_tank_coordinate_count(parameters);
    if (parameters.first_device_value + coordinates >
            previous.device_values.size() ||
        parameters.first_device_value + coordinates >
            candidate.device_values.size()) {
        throw std::invalid_argument(
            "surge-tank state shape is invalid");
    }

    const double previous_pressure =
        value_at(parameters, previous, cover_gas_pressure);
    const double previous_level =
        value_at(parameters, previous, liquid_level);
    const double previous_enthalpy =
        value_at(parameters, previous, liquid_enthalpy);
    const double pressure =
        value_at(parameters, candidate, cover_gas_pressure);
    const double level =
        value_at(parameters, candidate, liquid_level);
    const double enthalpy =
        value_at(parameters, candidate, liquid_enthalpy);
    if (!std::isfinite(previous_pressure) ||
        !std::isfinite(previous_level) ||
        !std::isfinite(previous_enthalpy) ||
        !std::isfinite(pressure) ||
        !std::isfinite(level) ||
        !std::isfinite(enthalpy)) {
        throw std::invalid_argument(
            "surge-tank physical state is not finite");
    }

    const auto properties = parameters.phase_property_backend != nullptr
        ? parameters.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    const std::optional<thermo::PhaseState> evaluated_previous_liquid =
        previous_liquid_override == nullptr
        ? std::optional<thermo::PhaseState>(properties->evaluate({
              thermo::Phase::liquid, previous_pressure, previous_enthalpy}))
        : std::nullopt;
    const thermo::PhaseState& previous_liquid =
        previous_liquid_override == nullptr
        ? *evaluated_previous_liquid
        : *previous_liquid_override;
    const thermo::PhaseState liquid = properties->evaluate({
        thermo::Phase::liquid, pressure, enthalpy});
    const double area = parameters.cross_section_area_m2;
    const double previous_volume = area * previous_level;
    const double liquid_volume = area * level;
    const double gas_volume = cover_gas_volume(parameters, level);
    if (!(previous_volume >= 0.0) || !(liquid_volume >= 0.0) ||
        !(gas_volume > 0.0)) {
        throw std::invalid_argument(
            "surge-tank volumes are outside their physical domain");
    }

    const double previous_mass =
        previous_liquid.density_kg_m3 * previous_volume;
    const double mass = liquid.density_kg_m3 * liquid_volume;
    const double previous_energy =
        previous_mass * previous_liquid.specific_internal_energy_j_kg;
    const double energy =
        mass * liquid.specific_internal_energy_j_kg;
    const double inverse_step = 1.0 / step_s;
    const double mass_rate = (mass - previous_mass) * inverse_step;
    const double energy_rate = (energy - previous_energy) * inverse_step;
    const double volume_rate =
        area * (level - previous_level) * inverse_step;
    const double compression_power = pressure * volume_rate;

    const double d_mass_d_pressure =
        liquid_volume * liquid.d_density_d_pressure;
    const double d_mass_d_level = area * liquid.density_kg_m3;
    const double d_mass_d_enthalpy =
        liquid_volume * liquid.d_density_d_enthalpy;
    const double d_energy_d_pressure =
        d_mass_d_pressure * liquid.specific_internal_energy_j_kg +
        mass * liquid.d_internal_energy_d_pressure;
    const double d_energy_d_level =
        d_mass_d_level * liquid.specific_internal_energy_j_kg;
    const double d_energy_d_enthalpy =
        d_mass_d_enthalpy * liquid.specific_internal_energy_j_kg +
        mass * liquid.d_internal_energy_d_enthalpy;

    SurgeTankEvaluation result{
        .port_count = parameters.fluid_ports.size(),
        .coordinate_count = coordinates,
        .cover_gas_pressure_pa = pressure,
        .liquid_level_m = level,
        .liquid_volume_m3 = liquid_volume,
        .cover_gas_volume_m3 = gas_volume,
        .liquid_enthalpy_j_kg = enthalpy,
        .liquid_temperature_k = liquid.temperature_k,
        .liquid_property_status = liquid.status,
        .liquid_density_kg_m3 = liquid.density_kg_m3,
        .liquid_mass_kg = mass,
        .liquid_internal_energy_j = energy,
        .liquid_mass_storage_rate_kg_s = mass_rate,
        .liquid_energy_storage_rate_w = energy_rate,
        .cover_gas_compression_power_w = compression_power,
        .minimum_port_pressure_pa =
            std::numeric_limits<double>::infinity(),
        .maximum_port_pressure_pa =
            -std::numeric_limits<double>::infinity(),
    };

    const double target_pressure =
        cover_gas_target_pressure(parameters, level);
    result.cover_gas_law_residual_pa = pressure - target_pressure;
    result.residuals[cover_gas_pressure] =
        result.cover_gas_law_residual_pa;
    result.jacobian[
        cover_gas_pressure * maximum_surge_tank_coordinates +
        cover_gas_pressure] = 1.0;
    result.jacobian[
        cover_gas_pressure * maximum_surge_tank_coordinates +
        liquid_level] =
        -target_pressure * parameters.cover_gas_polytropic_exponent *
        area / gas_volume;

    result.residuals[liquid_level] = mass_rate;
    result.jacobian[
        liquid_level * maximum_surge_tank_coordinates +
        cover_gas_pressure] = d_mass_d_pressure * inverse_step;
    result.jacobian[
        liquid_level * maximum_surge_tank_coordinates +
        liquid_level] = d_mass_d_level * inverse_step;
    result.jacobian[
        liquid_level * maximum_surge_tank_coordinates +
        liquid_enthalpy] = d_mass_d_enthalpy * inverse_step;

    result.residuals[liquid_enthalpy] =
        energy_rate + compression_power;
    result.jacobian[
        liquid_enthalpy * maximum_surge_tank_coordinates +
        cover_gas_pressure] =
        d_energy_d_pressure * inverse_step + volume_rate;
    result.jacobian[
        liquid_enthalpy * maximum_surge_tank_coordinates +
        liquid_level] =
        d_energy_d_level * inverse_step + pressure * area * inverse_step;
    result.jacobian[
        liquid_enthalpy * maximum_surge_tank_coordinates +
        liquid_enthalpy] =
        d_energy_d_enthalpy * inverse_step;

    for (std::size_t port = 0U;
         port < parameters.fluid_ports.size(); ++port) {
        const std::size_t row = first_port_pressure + port;
        const double port_pressure =
            value_at(parameters, candidate, row);
        const double submergence =
            level -
            (parameters.fluid_ports[port].elevation_m -
             parameters.bottom_elevation_m);
        const double hydrostatic_pressure =
            liquid.density_kg_m3 * gravity_m_s2 * submergence;
        result.port_pressures_pa[port] = port_pressure;
        result.minimum_port_pressure_pa =
            std::min(result.minimum_port_pressure_pa, port_pressure);
        result.maximum_port_pressure_pa =
            std::max(result.maximum_port_pressure_pa, port_pressure);
        result.residuals[row] =
            port_pressure - pressure - hydrostatic_pressure;
        result.jacobian[
            row * maximum_surge_tank_coordinates + row] = 1.0;
        result.jacobian[
            row * maximum_surge_tank_coordinates +
            cover_gas_pressure] =
            -1.0 -
            liquid.d_density_d_pressure * gravity_m_s2 * submergence;
        result.jacobian[
            row * maximum_surge_tank_coordinates +
            liquid_level] =
            -liquid.density_kg_m3 * gravity_m_s2;
        result.jacobian[
            row * maximum_surge_tank_coordinates +
            liquid_enthalpy] =
            -liquid.d_density_d_enthalpy * gravity_m_s2 * submergence;
    }

    const double mass_scale =
        parameters.maximum_liquid_mass_flow_kg_s;
    const double power_scale = mass_scale *
        parameters.maximum_internal_liquid_enthalpy_j_kg;
    const std::size_t alpha_index =
        port_void_fraction(parameters);
    const std::size_t vapor_h_index =
        port_vapor_enthalpy(parameters);
    const double alpha =
        value_at(parameters, candidate, alpha_index);
    const double vapor_h =
        value_at(parameters, candidate, vapor_h_index);
    result.residuals[alpha_index] =
        mass_scale * (alpha - liquid_port_void_fraction_floor);
    result.jacobian[
        alpha_index * maximum_surge_tank_coordinates + alpha_index] =
        mass_scale;
    result.residuals[vapor_h_index] =
        power_scale *
        (vapor_h - parameters.port_protocol_vapor_enthalpy_j_kg) /
        parameters.port_protocol_vapor_enthalpy_j_kg;
    result.jacobian[
        vapor_h_index * maximum_surge_tank_coordinates +
        vapor_h_index] =
        power_scale /
        parameters.port_protocol_vapor_enthalpy_j_kg;
    return result;
}

}  // namespace

SurgeTankEvaluation evaluate_surge_tank(
    const SurgeTankParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    validate_parameters(parameters);
    return evaluate_surge_tank_prevalidated(
        parameters, previous, candidate, step_s, nullptr);
}

SurgeTankEquationBlockDefinition::SurgeTankEquationBlockDefinition(
    SurgeTankParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    descriptor_.type_id = "surge_tank_v1";
    descriptor_.variables.reserve(
        surge_tank_coordinate_count(parameters_));
    descriptor_.variables.push_back({
        .id = "cover_gas_pressure_state_pa",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.reference_cover_gas_pressure_pa,
        .minimum = parameters_.minimum_cover_gas_pressure_pa,
        .maximum = parameters_.maximum_cover_gas_pressure_pa,
        .snapshot_required = true,
        .unit = "Pa",
    });
    descriptor_.variables.push_back({
        .id = "liquid_level_state_m",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = parameters_.nominal_liquid_level_m,
        .minimum = parameters_.minimum_liquid_level_m,
        .maximum = parameters_.maximum_liquid_level_m,
        .snapshot_required = true,
        .unit = "m",
        .steady_state_storage_equation = liquid_level,
    });
    descriptor_.variables.push_back({
        .id = "liquid_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = parameters_.nominal_internal_liquid_enthalpy_j_kg,
        // Temperature limits describe a curved domain in (p,h), not a
        // constant enthalpy interval evaluated at the reference pressure.
        // The phase backend and state_is_valid enforce that physical domain
        // using the already evaluated candidate temperature. Keep these
        // scalar bounds finite for source/catalog serialization.
        .minimum = std::numeric_limits<double>::lowest(),
        .maximum = std::numeric_limits<double>::max(),
        .snapshot_required = true,
        .unit = "J/kg",
        .steady_state_storage_equation = liquid_enthalpy,
    });
    for (const SurgeTankFluidPortParameters& port :
         parameters_.fluid_ports) {
        descriptor_.variables.push_back({
            .id = port.id + "_pressure_pa",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale =
                parameters_.reference_cover_gas_pressure_pa,
            .minimum = thermo::first_release_minimum_pressure_pa,
            .maximum = thermo::first_release_maximum_pressure_pa,
            .snapshot_required = true,
            .unit = "Pa",
        });
    }
    descriptor_.variables.push_back({
        .id = "port_void_fraction",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = 1.0,
        .minimum = 0.0,
        .maximum = 1.0e-4,
        .snapshot_required = true,
        .unit = "1",
    });
    descriptor_.variables.push_back({
        .id = "port_vapor_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale =
            parameters_.port_protocol_vapor_enthalpy_j_kg,
        .minimum = 1.0,
        .maximum = 5.0e6,
        .snapshot_required = true,
        .unit = "J/kg",
    });
    descriptor_.equation_count = descriptor_.variables.size();
    descriptor_.ports = make_ports(parameters_);
    descriptor_.equation_ids = {
        "cover_gas_pressure_relation",
        "liquid_mass_balance",
        "liquid_energy_balance",
    };
    for (const SurgeTankFluidPortParameters& port :
         parameters_.fluid_ports) {
        descriptor_.equation_ids.push_back(
            port.id + "_hydrostatic_pressure");
    }
    descriptor_.equation_ids.push_back("liquid_port_vapor_mass_isolation");
    descriptor_.equation_ids.push_back("liquid_port_vapor_energy_isolation");
    descriptor_.control_measurements = {
        {
            .id = "liquid_level_m",
            .minimum = parameters_.minimum_liquid_level_m,
            .maximum = parameters_.maximum_liquid_level_m,
            .unit = "m",
        },
        {
            .id = "cover_gas_pressure_pa",
            .minimum = parameters_.minimum_cover_gas_pressure_pa,
            .maximum = parameters_.maximum_cover_gas_pressure_pa,
            .unit = "Pa",
        },
        {
            .id = "liquid_temperature_k",
            .minimum = 273.16,
            .maximum = 650.0,
            .unit = "K",
        },
    };
}

const solver::EquationBlockDescriptor&
SurgeTankEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

double SurgeTankEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    const SurgeTankEvaluation value =
        evaluate_surge_tank(parameters_, committed, committed, 0.02);
    if (measurement_index == 0U) {
        return value.liquid_level_m;
    }
    if (measurement_index == 1U) {
        return value.cover_gas_pressure_pa;
    }
    if (measurement_index == 2U) {
        return value.liquid_temperature_k;
    }
    throw std::out_of_range(
        "surge-tank control measurement index is invalid");
}

void SurgeTankEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t coordinates = descriptor_.variables.size();
    if (location.device_value_begin + coordinates >
        layout.device_value_count()) {
        throw std::out_of_range(
            "surge-tank location is outside the layout");
    }
    for (std::size_t row = 0U; row < coordinates; ++row) {
        for (std::size_t column = 0U; column < coordinates; ++column) {
            entries.push_back({
                .row = location.global_equation_begin + row,
                .column = location.global_variable_begin + column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
SurgeTankEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledSurgeTankBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_surge_tank_equation_block(SurgeTankParameters parameters) {
    return std::make_shared<SurgeTankEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
