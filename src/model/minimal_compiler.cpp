#include "pts/model/minimal_compiler.hpp"

#include "model_materialization.hpp"

#include "pts/model/authoring_semantics.hpp"
#include "pts/model/component_description.hpp"

#include "pts/devices/actuated_valve.hpp"
#include "pts/devices/check_valve.hpp"
#include "pts/devices/centrifugal_pump.hpp"
#include "pts/devices/closed_feedwater_heater.hpp"
#include "pts/devices/compressible_gas_compressor.hpp"
#include "pts/devices/compressible_gas_turbine.hpp"
#include "pts/devices/condenser_air_removal_device.hpp"
#include "pts/devices/deaerator.hpp"
#include "pts/devices/once_through_steam_generator.hpp"
#include "pts/devices/pwr_u_tube_steam_generator.hpp"
#include "pts/devices/shell_and_tube_surface_condenser.hpp"
#include "pts/devices/single_phase_compressible_control_volume.hpp"
#include "pts/devices/single_phase_compressible_flow_connection.hpp"
#include "pts/devices/surge_tank.hpp"
#include "pts/devices/double_inertia_shaft.hpp"
#include "pts/devices/finite_thermal_connection.hpp"
#include "pts/devices/ideal_shaft_connection.hpp"
#include "pts/devices/multi_medium_recuperator.hpp"
#include "pts/devices/moisture_separator_reheater.hpp"
#include "pts/devices/steam_turbine_stage_group.hpp"
#include "pts/devices/thermal_capacitance.hpp"
#include "pts/devices/two_phase_control_volume.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/devices/two_stream_heat_exchanger.hpp"
#include "pts/model/engineering_input.hpp"
#include "pts/model/immersed_reboiler_source.hpp"
#include "pts/model/reactor_heat_pipe_source.hpp"
#include "pts/model/electrical_machine_source.hpp"
#include "pts/physics/flow_domain.hpp"
#include "pts/thermo/helium_xenon_ideal_gas_backend.hpp"
#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"
#include "pts/thermo/coolprop_water_steam_backend.hpp"
#include "pts/thermo/property_package_backend.hpp"
#include "pts/thermo/phase_property_access.hpp"
#include "pts/thermo/seuif97_backend.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <limits>
#include <regex>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace pts::model {
namespace {

using Json = nlohmann::json;

constexpr std::size_t maximum_node_count = 200;
constexpr std::size_t maximum_flow_count = 300;
constexpr std::size_t maximum_wall_count = 200;
constexpr std::size_t maximum_device_count = 200;
constexpr std::size_t maximum_fluid_system_count = 32;

[[noreturn]] void fail(const std::string& message) {
    throw ModelCompileError(message);
}

std::string environment_variable(const char* name) {
#ifdef _WIN32
    char* value = nullptr;
    std::size_t size = 0U;
    if (_dupenv_s(&value, &size, name) != 0 || value == nullptr) {
        std::free(value);
        return {};
    }
    std::string result(value);
    std::free(value);
    return result;
#else
    const char* value = std::getenv(name);
    return value == nullptr ? std::string{} : std::string(value);
#endif
}

void require_object(const Json& value, const std::string_view context) {
    if (!value.is_object()) {
        fail(std::string(context) + " must be an object");
    }
}

void require_array(const Json& value, const std::string_view context) {
    if (!value.is_array()) {
        fail(std::string(context) + " must be an array");
    }
}

void require_only_fields(
    const Json& object,
    const std::initializer_list<std::string_view> allowed,
    const std::string_view context) {
    require_object(object, context);
    for (const auto& [name, value] : object.items()) {
        static_cast<void>(value);
        if (std::ranges::find(allowed, name) == allowed.end()) {
            fail("unexpected property '" + name + "' in " + std::string(context));
        }
    }
}

const Json& require_field(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    require_object(object, context);
    if (!object.contains(name)) {
        fail("missing required property '" + std::string(name) + "' in " +
             std::string(context));
    }
    return object.at(name);
}

std::string require_string(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_string() || value.get_ref<const std::string&>().empty()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be a non-empty string");
    }
    return value.get<std::string>();
}

double require_number(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_number()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be numeric");
    }
    const double result = value.get<double>();
    if (!std::isfinite(result)) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be finite");
    }
    return result;
}

std::optional<devices::ConnectionRegulatingValveParameters>
parse_two_phase_connection_regulating_valve(
    const Json& connection,
    const std::string_view context) {
    if (!connection.contains("regulating_valve")) {
        return std::nullopt;
    }
    const std::string valve_context =
        std::string(context) + ".regulating_valve";
    const Json& valve = connection.at("regulating_valve");
    require_only_fields(
        valve,
        {"characteristic", "full_open_loss_coefficient",
         "leakage_relative_flow_coefficient", "rangeability", "table",
         "minimum_opening", "maximum_opening", "default_opening"},
        valve_context);

    const std::string characteristic =
        require_string(valve, "characteristic", valve_context);
    physics::RegulatingValveCharacteristic characteristic_kind;
    if (characteristic == "linear") {
        characteristic_kind =
            physics::RegulatingValveCharacteristic::linear;
        if (valve.contains("rangeability") || valve.contains("table")) {
            fail(valve_context +
                 " linear characteristic may not define rangeability or table");
        }
    } else if (characteristic == "equal_percentage") {
        characteristic_kind =
            physics::RegulatingValveCharacteristic::equal_percentage;
        if (valve.contains("table")) {
            fail(valve_context +
                 " equal_percentage characteristic may not define table");
        }
    } else if (characteristic == "tabulated") {
        characteristic_kind =
            physics::RegulatingValveCharacteristic::tabulated;
        if (valve.contains("rangeability")) {
            fail(valve_context +
                 " tabulated characteristic may not define rangeability");
        }
    } else {
        fail(valve_context + " has an unsupported characteristic: " +
             characteristic);
    }

    std::vector<physics::RegulatingValvePoint> table;
    if (characteristic_kind ==
        physics::RegulatingValveCharacteristic::tabulated) {
        const Json& points = require_field(valve, "table", valve_context);
        require_array(points, valve_context + ".table");
        table.reserve(points.size());
        for (std::size_t point = 0U; point < points.size(); ++point) {
            const std::string point_context = valve_context + ".table[" +
                std::to_string(point) + "]";
            require_only_fields(
                points[point], {"opening", "relative_flow_coefficient"},
                point_context);
            table.push_back({
                .opening = require_number(
                    points[point], "opening", point_context),
                .relative_flow_coefficient = require_number(
                    points[point], "relative_flow_coefficient", point_context),
            });
        }
    }

    return devices::ConnectionRegulatingValveParameters{
        .characteristic = characteristic_kind,
        .full_open_loss_coefficient = require_number(
            valve, "full_open_loss_coefficient", valve_context),
        .leakage_relative_flow_coefficient = require_number(
            valve, "leakage_relative_flow_coefficient", valve_context),
        .rangeability = characteristic_kind ==
                physics::RegulatingValveCharacteristic::equal_percentage
            ? require_number(valve, "rangeability", valve_context)
            : 1.0,
        .table = std::move(table),
        .minimum_opening = require_number(
            valve, "minimum_opening", valve_context),
        .maximum_opening = require_number(
            valve, "maximum_opening", valve_context),
        .default_opening = require_number(
            valve, "default_opening", valve_context),
    };
}

std::optional<devices::RecuperatorSideCorrelation>
parse_recuperator_side_correlation(
    const Json& connection,
    const std::string_view field_name,
    const std::string_view context) {
    if (!connection.contains(field_name)) {
        return std::nullopt;
    }
    const std::string correlation_context =
        std::string(context) + "." + std::string(field_name);
    const Json& correlation = connection.at(field_name);
    require_only_fields(
        correlation,
        {"reference_pressure_pa", "reference_temperature_k",
         "heat_transfer_mass_flow_exponent",
         "heat_transfer_temperature_exponent",
         "heat_transfer_pressure_exponent",
         "pressure_drop_mass_flow_exponent",
         "pressure_drop_temperature_exponent",
         "pressure_drop_pressure_exponent", "heat_transfer_model",
         "flow_area_m2", "hydraulic_diameter_m",
         "minimum_heat_transfer_multiplier",
         "maximum_heat_transfer_multiplier"},
        correlation_context);
    physics::SinglePhaseHeatTransferModel heat_transfer_model =
        physics::SinglePhaseHeatTransferModel::design_point_power_law;
    if (correlation.contains("heat_transfer_model")) {
        const std::string model = require_string(
            correlation, "heat_transfer_model", correlation_context);
        if (model == "design_point_power_law") {
            heat_transfer_model =
                physics::SinglePhaseHeatTransferModel::design_point_power_law;
        } else if (model == "reynolds_prandtl") {
            heat_transfer_model =
                physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
        } else {
            fail(correlation_context +
                 ".heat_transfer_model must be design_point_power_law or "
                 "reynolds_prandtl");
        }
    }
    const auto optional_number = [&] (
        const std::string_view name,
        const double default_value) {
        return correlation.contains(name)
            ? require_number(correlation, name, correlation_context)
            : default_value;
    };
    if (heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        (!correlation.contains("flow_area_m2") ||
         !correlation.contains("hydraulic_diameter_m"))) {
        fail(correlation_context +
             " Reynolds-Prandtl model requires flow_area_m2 and "
             "hydraulic_diameter_m");
    }
    return devices::HeatExchangerSideCorrelation{
        .reference_pressure_pa = require_number(
            correlation, "reference_pressure_pa", correlation_context),
        .reference_temperature_k = require_number(
            correlation, "reference_temperature_k", correlation_context),
        .heat_transfer_mass_flow_exponent = optional_number(
            "heat_transfer_mass_flow_exponent", 0.8),
        .heat_transfer_temperature_exponent = optional_number(
            "heat_transfer_temperature_exponent", 0.0),
        .heat_transfer_pressure_exponent = optional_number(
            "heat_transfer_pressure_exponent", 0.0),
        .pressure_drop_mass_flow_exponent = optional_number(
            "pressure_drop_mass_flow_exponent", 2.0),
        .pressure_drop_temperature_exponent = optional_number(
            "pressure_drop_temperature_exponent", 0.0),
        .pressure_drop_pressure_exponent = optional_number(
            "pressure_drop_pressure_exponent", 0.0),
        .heat_transfer_model = heat_transfer_model,
        .flow_area_m2 = optional_number("flow_area_m2", 0.0),
        .hydraulic_diameter_m = optional_number(
            "hydraulic_diameter_m", 0.0),
        .minimum_heat_transfer_multiplier = optional_number(
            "minimum_heat_transfer_multiplier", 0.05),
        .maximum_heat_transfer_multiplier = optional_number(
            "maximum_heat_transfer_multiplier", 5.0),
    };
}

std::optional<physics::PhaseChangeHeatTransferParameters>
parse_phase_change_heat_transfer_correlation(
    const Json& connection,
    const std::string_view field_name,
    const std::string_view context) {
    if (!connection.contains(field_name)) {
        return std::nullopt;
    }
    const std::string correlation_context =
        std::string(context) + "." + std::string(field_name);
    const Json& correlation = connection.at(field_name);
    require_only_fields(
        correlation,
        {"model", "reference_pressure_pa", "reference_wall_temperature_k",
         "boiling_prandtl_exponent", "minimum_temperature_difference_k",
         "minimum_heat_transfer_multiplier",
         "maximum_heat_transfer_multiplier"},
        correlation_context);
    const std::string model = require_string(
        correlation, "model", correlation_context);
    physics::PhaseChangeHeatTransferModel model_kind;
    if (model == "nusselt_film_condensation") {
        model_kind = physics::PhaseChangeHeatTransferModel::
            nusselt_film_condensation;
    } else if (model == "rohsenow_nucleate_boiling") {
        model_kind = physics::PhaseChangeHeatTransferModel::
            rohsenow_nucleate_boiling;
    } else {
        fail(correlation_context +
             ".model must be nusselt_film_condensation or "
             "rohsenow_nucleate_boiling");
    }
    const auto optional_number = [&] (
        const std::string_view name,
        const double default_value) {
        return correlation.contains(name)
            ? require_number(correlation, name, correlation_context)
            : default_value;
    };
    return physics::PhaseChangeHeatTransferParameters{
        .model = model_kind,
        .reference_pressure_pa = require_number(
            correlation, "reference_pressure_pa", correlation_context),
        .reference_wall_temperature_k = require_number(
            correlation, "reference_wall_temperature_k", correlation_context),
        .boiling_prandtl_exponent = optional_number(
            "boiling_prandtl_exponent", 1.0),
        .minimum_temperature_difference_k = optional_number(
            "minimum_temperature_difference_k", 0.25),
        .minimum_multiplier = optional_number(
            "minimum_heat_transfer_multiplier", 0.05),
        .maximum_multiplier = optional_number(
            "maximum_heat_transfer_multiplier", 5.0),
    };
}

std::optional<devices::CondenserNoncondensableGasParameters>
parse_condenser_noncondensable_gas(
    const Json& connection,
    const std::string_view context,
    const bool external_air_removal_connected) {
    constexpr std::string_view field_name = "noncondensable_gas";
    if (!connection.contains(field_name)) {
        return std::nullopt;
    }
    const std::string gas_context =
        std::string(context) + "." + std::string(field_name);
    const Json& gas = connection.at(field_name);
    require_only_fields(
        gas,
        {"model", "air_removal_mode", "ingress_temperature_k",
         "default_ingress_mass_flow_kg_s",
         "fixed_extraction_mass_flow_kg_s",
         "default_extraction_mass_flow_kg_s",
         "maximum_ingress_mass_flow_kg_s",
         "maximum_extraction_mass_flow_kg_s",
         "maximum_partial_pressure_pa",
         "heat_transfer_degradation_coefficient",
         "heat_transfer_degradation_exponent",
         "minimum_heat_transfer_multiplier"},
        gas_context);
    if (gas.contains("model") &&
        require_string(gas, "model", gas_context) != "lumped_dry_air") {
        fail(gas_context + ".model must be lumped_dry_air");
    }
    const auto optional_number = [&] (
        const std::string_view name,
        const double default_value) {
        return gas.contains(name)
            ? require_number(gas, name, gas_context)
            : default_value;
    };
    const auto air_removal_mode = [&]() {
        if (!gas.contains("air_removal_mode")) {
            if (external_air_removal_connected) {
                return devices::CondenserAirRemovalModel::prescribed_mass_flow;
            }
            return gas.contains("fixed_extraction_mass_flow_kg_s") ||
                    gas.contains("default_extraction_mass_flow_kg_s")
                ? devices::CondenserAirRemovalModel::prescribed_mass_flow
                : devices::CondenserAirRemovalModel::none;
        }
        const std::string value = require_string(
            gas, "air_removal_mode", gas_context);
        if (value == "none") {
            if (external_air_removal_connected) {
                fail(gas_context +
                     ".air_removal_mode is none but an independent "
                     "air-removal device is connected");
            }
            return devices::CondenserAirRemovalModel::none;
        }
        if (value == "fixed_mass_flow") {
            if (external_air_removal_connected) {
                fail(gas_context +
                     ".air_removal_mode is fixed_mass_flow but an "
                     "independent air-removal device is connected");
            }
            return devices::CondenserAirRemovalModel::prescribed_mass_flow;
        }
        if (value == "external_device") {
            if (!external_air_removal_connected) {
                fail(gas_context +
                     ".air_removal_mode is external_device but no steam-jet "
                     "ejector or liquid-ring vacuum pump is connected");
            }
            return devices::CondenserAirRemovalModel::prescribed_mass_flow;
        }
        fail(gas_context +
             ".air_removal_mode must be none, fixed_mass_flow, or "
             "external_device");
    }();
    const double fixed_extraction_mass_flow_kg_s =
        gas.contains("fixed_extraction_mass_flow_kg_s")
        ? require_number(
              gas, "fixed_extraction_mass_flow_kg_s", gas_context)
        : optional_number("default_extraction_mass_flow_kg_s", 0.0);
    if (air_removal_mode == devices::CondenserAirRemovalModel::none &&
        fixed_extraction_mass_flow_kg_s != 0.0) {
        fail(gas_context +
             ".fixed_extraction_mass_flow_kg_s must be zero or omitted when "
             "air_removal_mode is none");
    }
    return devices::CondenserNoncondensableGasParameters{
        .ingress_temperature_k = optional_number(
            "ingress_temperature_k", 293.15),
        .default_ingress_mass_flow_kg_s = optional_number(
            "default_ingress_mass_flow_kg_s", 0.0),
        .default_extraction_mass_flow_kg_s =
            fixed_extraction_mass_flow_kg_s,
        .maximum_ingress_mass_flow_kg_s = require_number(
            gas, "maximum_ingress_mass_flow_kg_s", gas_context),
        .maximum_extraction_mass_flow_kg_s = optional_number(
            "maximum_extraction_mass_flow_kg_s",
            require_number(
                gas, "maximum_ingress_mass_flow_kg_s", gas_context)),
        .maximum_partial_pressure_pa = require_number(
            gas, "maximum_partial_pressure_pa", gas_context),
        .heat_transfer_degradation_coefficient = optional_number(
            "heat_transfer_degradation_coefficient", 0.0),
        .heat_transfer_degradation_exponent = optional_number(
            "heat_transfer_degradation_exponent", 1.0),
        .minimum_heat_transfer_multiplier = optional_number(
            "minimum_heat_transfer_multiplier", 0.1),
        .air_removal_device = {
            .model = air_removal_mode,
        },
    };
}

std::optional<devices::TwoSideHeatTransferGeometry>
parse_two_side_heat_transfer_geometry(
    const Json& connection,
    const std::string_view first_side_name,
    const std::string_view second_side_name,
    const std::string_view context) {
    constexpr std::string_view field_name = "heat_transfer_geometry";
    if (!connection.contains(field_name)) {
        return std::nullopt;
    }
    const std::string geometry_context =
        std::string(context) + "." + std::string(field_name);
    const Json& geometry = connection.at(field_name);
    const std::string first_area =
        std::string(first_side_name) + "_side_area_m2";
    const std::string second_area =
        std::string(second_side_name) + "_side_area_m2";
    const std::string first_fouling =
        std::string(first_side_name) +
        "_side_fouling_resistance_m2_k_w";
    const std::string second_fouling =
        std::string(second_side_name) +
        "_side_fouling_resistance_m2_k_w";
    require_only_fields(
        geometry,
        {"model", first_area, second_area, first_fouling, second_fouling,
         "wall_thermal_resistance_k_w"},
        geometry_context);
    if (require_string(geometry, "model", geometry_context) !=
        "explicit_surface_resistance") {
        fail(geometry_context +
             ".model must be explicit_surface_resistance");
    }
    const auto optional_number = [&] (const std::string& name) {
        return geometry.contains(name)
            ? require_number(geometry, name, geometry_context)
            : 0.0;
    };
    return devices::TwoSideHeatTransferGeometry{
        .first_side_area_m2 =
            require_number(geometry, first_area, geometry_context),
        .second_side_area_m2 =
            require_number(geometry, second_area, geometry_context),
        .first_side_fouling_resistance_m2_k_w =
            optional_number(first_fouling),
        .second_side_fouling_resistance_m2_k_w =
            optional_number(second_fouling),
        .wall_thermal_resistance_k_w = optional_number(
            std::string("wall_thermal_resistance_k_w")),
    };
}

std::uint32_t require_uint32(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (value.is_number_unsigned()) {
        const std::uint64_t unsigned_value = value.get<std::uint64_t>();
        if (unsigned_value == 0 ||
            unsigned_value > std::numeric_limits<std::uint32_t>::max()) {
            fail("property '" + std::string(name) + "' in " + std::string(context) +
                 " is outside uint32 range");
        }
        return static_cast<std::uint32_t>(unsigned_value);
    }
    if (!value.is_number_integer()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be an integer");
    }
    const std::int64_t signed_value = value.get<std::int64_t>();
    if (signed_value <= 0 ||
        signed_value > static_cast<std::int64_t>(std::numeric_limits<std::uint32_t>::max())) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " is outside uint32 range");
    }
    return static_cast<std::uint32_t>(signed_value);
}

void require_schema_version(const Json& object, const std::string_view context) {
    const Json& value = require_field(object, "schema_version", context);
    const bool signed_one =
        value.is_number_integer() && value.get<std::int64_t>() == 1;
    const bool unsigned_one =
        value.is_number_unsigned() && value.get<std::uint64_t>() == 1;
    if (!signed_one && !unsigned_one) {
        fail(std::string(context) + " schema_version must be integer 1");
    }
}

void require_exact_string(
    const Json& object,
    const std::string_view name,
    const std::string_view expected,
    const std::string_view context) {
    const std::string value = require_string(object, name, context);
    if (value != expected) {
        fail("unsupported '" + std::string(name) + "' in " + std::string(context) +
             ": " + value);
    }
}

void require_exact_number(
    const Json& object,
    const std::string_view name,
    const double expected,
    const std::string_view context) {
    if (require_number(object, name, context) != expected) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " differs from the supported B0 value");
    }
}

void validate_id(const std::string& id, const std::string_view context) {
    static const std::regex pattern(R"(^[A-Za-z][A-Za-z0-9_.-]{0,63}$)");
    if (!std::regex_match(id, pattern)) {
        fail(std::string(context) + " id is invalid: " + id);
    }
}

devices::QuadraticHydraulicCharacteristicParameters parse_pump_characteristic(
    const Json& value, const std::string& context) {
    require_only_fields(value, {"mode", "design_volume_flow_m3_s", "design_head_m",
        "design_speed_rpm", "design_speed_rad_s", "shutoff_head_ratio", "affinity_scaling", "curves"}, context);
    const auto mode = value.contains("mode") ? require_string(value, "mode", context) : "design_point";
    devices::QuadraticHydraulicCharacteristicParameters result;
    if (mode == "design_point") {
        if (value.contains("curves") || value.contains("affinity_scaling")) fail(context + ": design_point does not accept curve settings");
        result.design_volume_flow_m3_s = require_number(value, "design_volume_flow_m3_s", context);
        result.design_head_m = require_number(value, "design_head_m", context);
        result.design_speed_rad_s = resolve_rotational_speed_rad_s_input(value, "design_speed_rpm", "design_speed_rad_s", context);
        result.shutoff_head_ratio = require_number(value, "shutoff_head_ratio", context);
    } else {
        if (mode != "single_speed_curve" && mode != "multi_speed_curves") fail(context + ".mode is invalid");
        for (const char* key : {"design_volume_flow_m3_s", "design_head_m", "design_speed_rpm", "design_speed_rad_s", "shutoff_head_ratio"})
            if (value.contains(key)) fail(context + ": curve mode must not include design-point estimates: " + key);
        result.mode = mode == "single_speed_curve" ? devices::PumpCharacteristicMode::single_speed_curve : devices::PumpCharacteristicMode::multi_speed_curves;
        if (value.contains("affinity_scaling")) {
            if (mode != "single_speed_curve" || !value.at("affinity_scaling").is_boolean()) fail(context + ".affinity_scaling is only a boolean for single_speed_curve");
            result.affinity_scaling = value.at("affinity_scaling").get<bool>();
        }
        const auto& curves = require_field(value, "curves", context);
        require_array(curves, context + ".curves");
        for (std::size_t i = 0U; i < curves.size(); ++i) {
            const auto& curve = curves[i];
            const auto path = context + ".curves[" + std::to_string(i) + "]";
            require_only_fields(curve, {"speed_rpm", "volume_flow_m3_s", "head_m", "hydraulic_efficiency"}, path);
            const auto numbers = [&](const char* key) {
                const auto& values = require_field(curve, key, path);
                require_array(values, path + "." + key);
                std::vector<double> parsed;
                for (const auto& item : values) {
                    if (!item.is_number() || !std::isfinite(item.get<double>())) fail(path + "." + key + " must contain finite numbers");
                    parsed.push_back(item.get<double>());
                }
                return parsed;
            };
            result.curves.push_back({.speed_rad_s = require_number(curve, "speed_rpm", path) * (2.0 * std::acos(-1.0) / 60.0),
                .volume_flow_m3_s = numbers("volume_flow_m3_s"), .head_m = numbers("head_m"),
                .hydraulic_efficiency = curve.contains("hydraulic_efficiency") ? numbers("hydraulic_efficiency") : std::vector<double>{}});
        }
    }
    // Also derives the scaling reference for table modes. Block construction
    // prepares its own copy so direct API callers follow the same contract.
    devices::prepare_pump_characteristic(result);
    return result;
}

std::vector<std::string> parse_optional_port_ids(
    const Json& object,
    const std::string_view field_name,
    std::vector<std::string> defaults,
    const std::string_view context) {
    if (!object.contains(field_name)) {
        return defaults;
    }
    const Json& values = object.at(field_name);
    const std::string field_context =
        std::string(context) + "." + std::string(field_name);
    require_array(values, field_context);
    if (values.empty()) {
        fail(field_context + " must contain at least one physical port id");
    }
    std::vector<std::string> result;
    result.reserve(values.size());
    std::unordered_set<std::string> unique;
    for (std::size_t index = 0U; index < values.size(); ++index) {
        if (!values[index].is_string() ||
            values[index].get_ref<const std::string&>().empty()) {
            fail(field_context + "[" + std::to_string(index) +
                 "] must be a non-empty string");
        }
        std::string id = values[index].get<std::string>();
        validate_id(id, field_context);
        if (!unique.insert(id).second) {
            fail(field_context + " contains a duplicate port id: " + id);
        }
        result.push_back(std::move(id));
    }
    return result;
}

std::shared_ptr<const thermo::PropertyBackend>
parse_helium_xenon_property_backend(
    const Json& configuration,
    const std::string& context) {
    require_only_fields(
        configuration,
        {"composition_basis", "helium_mole_fraction",
         "xenon_mole_fraction", "parameter_set",
         "reference_temperature_k", "reference_pressure_pa",
         "minimum_pressure_pa", "maximum_pressure_pa",
         "minimum_temperature_k", "maximum_temperature_k"},
        context);
    require_exact_string(
        configuration, "composition_basis", "mole_fraction",
        context);
    require_exact_string(
        configuration, "parameter_set",
        "ciaaw_2024_codata_2022_monatomic_v1",
        context);
    thermo::HeliumXenonIdealGasConfiguration parsed{
        .composition_basis =
            thermo::HeliumXenonCompositionBasis::mole_fraction,
        .helium_mole_fraction = require_number(
            configuration, "helium_mole_fraction", context),
        .xenon_mole_fraction = require_number(
            configuration, "xenon_mole_fraction", context),
        .parameter_set = thermo::HeliumXenonIdealGasParameterSet::
            ciaaw_2024_codata_2022_monatomic_v1,
        .reference_temperature_k = require_number(
            configuration, "reference_temperature_k", context),
        .reference_pressure_pa = require_number(
            configuration, "reference_pressure_pa", context),
        .minimum_pressure_pa = require_number(
            configuration, "minimum_pressure_pa", context),
        .maximum_pressure_pa = require_number(
            configuration, "maximum_pressure_pa", context),
        .minimum_temperature_k = require_number(
            configuration, "minimum_temperature_k", context),
        .maximum_temperature_k = require_number(
            configuration, "maximum_temperature_k", context),
    };
    try {
        return std::make_shared<thermo::HeliumXenonIdealGasBackend>(parsed);
    } catch (const std::exception& error) {
        fail(context + " is invalid: " + error.what());
    }
}

std::shared_ptr<const thermo::PropertyBackend>
parse_single_phase_compressible_property_backend(
    const Json& control_volume,
    const std::string& context) {
    require_exact_string(
        control_volume, "medium", "helium_xenon_mixture", context);
    require_exact_string(control_volume, "phase_capability", "gas", context);
    require_exact_string(
        control_volume, "property_backend",
        "pts_hexe_ideal_monatomic_v1", context);
    return parse_helium_xenon_property_backend(
        require_field(control_volume, "property_configuration", context),
        context + ".property_configuration");
}

struct ResolvedFluidSystem {
    FluidSystemDefinition definition;
    std::shared_ptr<const thermo::PropertyBackend> property_backend;
    std::shared_ptr<const thermo::PhasePropertyBackend> phase_property_backend;
};

struct FluidSystemRegistry {
    bool explicitly_declared{};
    std::vector<ResolvedFluidSystem> systems;
    std::unordered_map<std::string, std::size_t> indices;
    std::unordered_map<std::string, std::string> legacy_hexe_by_configuration;
};

FluidSystemRegistry parse_fluid_systems(const Json& model_document) {
    FluidSystemRegistry result;
    if (!model_document.contains("fluid_systems")) {
        result.systems.push_back({
            .definition = {
                .id = "default_water_steam",
                .medium = solver::FluidMedium::water_steam,
                .property_backend_id = "seuif97_c_1_2_2",
                .property_configuration = Json::object(),
            },
            .property_backend = std::make_shared<thermo::Seuif97Backend>(),
            .phase_property_backend =
                std::make_shared<thermo::Seuif97PhaseBackend>(),
        });
        result.indices.emplace("default_water_steam", 0U);
        return result;
    }

    result.explicitly_declared = true;
    const Json& systems = model_document.at("fluid_systems");
    require_array(systems, "model.fluid_systems");
    if (systems.empty() || systems.size() > maximum_fluid_system_count) {
        fail("model.fluid_systems count must be in [1,32]");
    }
    result.systems.reserve(systems.size());
    for (std::size_t index = 0U; index < systems.size(); ++index) {
        const Json& system = systems[index];
        const std::string context =
            "model.fluid_systems[" + std::to_string(index) + "]";
        require_only_fields(
            system,
            {"id", "medium", "property_backend", "property_configuration"},
            context);
        const std::string id = require_string(system, "id", context);
        validate_id(id, context);
        if (result.indices.contains(id)) {
            fail("duplicate fluid-system id: " + id);
        }
        const std::string medium = require_string(system, "medium", context);
        const std::string backend =
            require_string(system, "property_backend", context);
        ResolvedFluidSystem parsed;
        parsed.definition.id = id;
        parsed.definition.property_backend_id = backend;
        parsed.definition.property_configuration = Json::object();
        if (medium == "water_steam") {
            const bool seuif97 = backend == "seuif97_c_1_2_2";
            const bool coolprop_heos =
                backend == thermo::coolprop_water_steam_backend_id;
            if (!seuif97 && !coolprop_heos) {
                fail(context +
                     " water_steam requires property_backend "
                     "seuif97_c_1_2_2 or " +
                     std::string(
                         thermo::coolprop_water_steam_backend_id));
            }
            if (system.contains("property_configuration")) {
                fail(context +
                     " water_steam does not accept property_configuration");
            }
            parsed.definition.medium = solver::FluidMedium::water_steam;
            try {
                if (coolprop_heos) {
                    auto properties = std::make_shared<
                        thermo::CoolPropWaterSteamBackend>();
                    parsed.property_backend = properties;
                    parsed.phase_property_backend = properties;
                } else {
                    parsed.property_backend =
                        std::make_shared<thermo::Seuif97Backend>();
                    parsed.phase_property_backend =
                        std::make_shared<thermo::Seuif97PhaseBackend>();
                }
            } catch (const std::exception& error) {
                fail(context +
                     " cannot activate the selected CoolProp 8.0.0 water/steam "
                     "property backend; set PTS_COOLPROP_DLL or place "
                     "CoolProp.dll beside sim-cli: " + error.what());
            }
        } else if (medium == "helium_xenon_mixture") {
            if (backend != "pts_hexe_ideal_monatomic_v1") {
                fail(context +
                     " helium_xenon_mixture requires property_backend "
                     "pts_hexe_ideal_monatomic_v1");
            }
            const Json& configuration = require_field(
                system, "property_configuration", context);
            parsed.definition.medium =
                solver::FluidMedium::helium_xenon_mixture;
            parsed.definition.property_configuration = configuration;
            parsed.property_backend = parse_helium_xenon_property_backend(
                configuration, context + ".property_configuration");
        } else if (medium == "carbon_dioxide") {
            const bool heos_reference =
                backend == "coolprop_8_0_0_heos_co2";
            const bool hybrid_temperature_mapping = backend ==
                "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental";
            const bool adaptive_property_package = backend ==
                "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental";
            if (!heos_reference && !hybrid_temperature_mapping &&
                !adaptive_property_package) {
                fail(context +
                     " carbon_dioxide requires property_backend "
                     "coolprop_8_0_0_heos_co2 or an explicitly supported "
                     "experimental CO2 backend");
            }
            if (system.contains("property_configuration")) {
                fail(context +
                     " carbon_dioxide does not accept property_configuration");
            }
            parsed.definition.medium = solver::FluidMedium::carbon_dioxide;
            try {
                if (adaptive_property_package) {
                    const std::string package_path =
                        environment_variable("PTS_CO2_PROPERTY_PACKAGE");
                    if (package_path.empty()) {
                        fail(context +
                             " adaptive property package backend requires "
                             "PTS_CO2_PROPERTY_PACKAGE");
                    }
                    // Keep complete states and transport properties on HEOS,
                    // but let temperature-only (p,h) mappings that are not
                    // covered by the certified package use the monitored
                    // BICUBIC path.  That path periodically cross-checks HEOS
                    // and disables itself on the first tolerance violation, so
                    // this composes the generic property tiers without adding
                    // a model-specific approximation.
                    auto authoritative = std::make_shared<
                        thermo::CoolPropCarbonDioxideBackend>(
                            thermo::CoolPropCarbonDioxideBackendOptions{
                                .evaluation_mode = thermo::
                                    CoolPropCarbonDioxideEvaluationMode::
                                        heos_with_bicubic_temperature_mapping,
                            });
                    auto package = thermo::read_property_package(
                        std::filesystem::path(package_path));
                    if (package.reference_backend_version !=
                        authoritative->library_version()) {
                        fail(context +
                             " property package reference version does not "
                             "match the active CoolProp library");
                    }
                    parsed.property_backend = std::make_shared<
                        thermo::PropertyPackageBackedBackend>(
                            std::move(authoritative),
                            std::move(package),
                            backend,
                            "coolprop_8_0_0_heos_co2");
                } else if (hybrid_temperature_mapping) {
                    parsed.property_backend = std::make_shared<
                        thermo::CoolPropCarbonDioxideBackend>(
                            thermo::CoolPropCarbonDioxideBackendOptions{
                                .evaluation_mode = thermo::
                                    CoolPropCarbonDioxideEvaluationMode::
                                        heos_with_bicubic_temperature_mapping,
                            });
                } else {
                    parsed.property_backend = std::make_shared<
                        thermo::CoolPropCarbonDioxideBackend>();
                }
            } catch (const std::exception& error) {
                fail(context +
                     " cannot activate the selected CoolProp 8.0.0 CO2 "
                     "property backend; set PTS_COOLPROP_DLL or place "
                     "CoolProp.dll beside sim-cli, and set "
                     "PTS_CO2_PROPERTY_PACKAGE when the adaptive package "
                     "backend is selected: " +
                     error.what());
            }
        } else {
            fail(context + " has an unsupported medium: " + medium);
        }
        result.indices.emplace(id, result.systems.size());
        result.systems.push_back(std::move(parsed));
    }
    return result;
}

const ResolvedFluidSystem& require_fluid_system_any(
    const FluidSystemRegistry& registry,
    const std::string& id,
    const std::string& context) {
    const auto found = registry.indices.find(id);
    if (found == registry.indices.end()) {
        fail(context + " references an unknown fluid system: " + id);
    }
    const ResolvedFluidSystem& result = registry.systems[found->second];
    if (result.property_backend == nullptr) {
        fail(context + " references a fluid system without an executable "
             "pressure-enthalpy property backend: " + id);
    }
    return result;
}

const ResolvedFluidSystem& require_fluid_system(
    const FluidSystemRegistry& registry,
    const std::string& id,
    const std::string& context,
    const solver::FluidMedium expected_medium) {
    const auto found = registry.indices.find(id);
    if (found == registry.indices.end()) {
        fail(context + " references an unknown fluid system: " + id);
    }
    const ResolvedFluidSystem& result = registry.systems[found->second];
    if (result.definition.medium != expected_medium) {
        fail(context + " references fluid system '" + id +
             "' with an incompatible working medium");
    }
    return result;
}

std::string require_component_fluid_system(
    const Json& object,
    const std::string& context,
    const FluidSystemRegistry& registry,
    const solver::FluidMedium expected_medium) {
    if (!registry.explicitly_declared) {
        if (object.contains("fluid_system")) {
            fail(context +
                 " cannot reference fluid_system without model.fluid_systems");
        }
        if (expected_medium == solver::FluidMedium::water_steam) {
            return "default_water_steam";
        }
        if (expected_medium == solver::FluidMedium::helium_xenon_mixture &&
            registry.legacy_hexe_by_configuration.size() == 1U) {
            return registry.legacy_hexe_by_configuration.begin()->second;
        }
        fail(context +
             " must identify its non-water fluid system explicitly");
    }
    if (!object.contains("fluid_system")) {
        if (expected_medium != solver::FluidMedium::water_steam) {
            fail(context +
                 " must specify fluid_system for a non-water working fluid");
        }
        const ResolvedFluidSystem* default_water_system = nullptr;
        for (const ResolvedFluidSystem& system : registry.systems) {
            if (system.definition.medium != solver::FluidMedium::water_steam) {
                continue;
            }
            if (default_water_system != nullptr) {
                fail(context +
                     " omits fluid_system but the model declares multiple "
                     "water/steam systems");
            }
            default_water_system = &system;
        }
        if (default_water_system == nullptr) {
            fail(context +
                 " omits fluid_system and the model declares no water/steam "
                 "system");
        }
        return default_water_system->definition.id;
    }
    const std::string id = require_string(object, "fluid_system", context);
    static_cast<void>(require_fluid_system(
        registry, id, context + ".fluid_system", expected_medium));
    return id;
}

std::pair<std::string, std::shared_ptr<const thermo::PropertyBackend>>
register_legacy_hexe_fluid_system(
    FluidSystemRegistry& registry,
    const Json& control_volume,
    const std::string& context) {
    const Json& configuration = require_field(
        control_volume, "property_configuration", context);
    const auto backend = parse_single_phase_compressible_property_backend(
        control_volume, context);
    const std::string signature = configuration.dump();
    const auto existing = registry.legacy_hexe_by_configuration.find(signature);
    if (existing != registry.legacy_hexe_by_configuration.end()) {
        return {existing->second, backend};
    }
    const std::string id =
        "legacy_hexe_" + std::to_string(registry.legacy_hexe_by_configuration.size());
    registry.indices.emplace(id, registry.systems.size());
    registry.systems.push_back({
        .definition = {
            .id = id,
            .medium = solver::FluidMedium::helium_xenon_mixture,
            .property_backend_id = "pts_hexe_ideal_monatomic_v1",
            .property_configuration = configuration,
        },
        .property_backend = backend,
    });
    registry.legacy_hexe_by_configuration.emplace(signature, id);
    return {id, backend};
}

struct ValidatedClosures {
    physics::DriftFluxParameters drift_flux;
    physics::InterfacialHeatParameters interfacial_heat;
    physics::PhaseChangeParameters phase_change;
    bool wall_heat_enabled{};
};

physics::PhaseChangeParameters validate_phase_change(
    const Json& phase_change,
    const std::string_view context) {
    require_only_fields(
        phase_change,
        {"enabled", "evaporation_relaxation_s", "condensation_relaxation_s"},
        context);
    const Json& enabled = require_field(phase_change, "enabled", context);
    if (!enabled.is_boolean()) {
        fail("property 'enabled' in " + std::string(context) +
             " must be boolean");
    }
    physics::PhaseChangeParameters parameters{
        .enabled = enabled.get<bool>(),
    };
    if (parameters.enabled) {
        parameters.evaporation_relaxation_s = require_number(
            phase_change, "evaporation_relaxation_s", context);
        parameters.condensation_relaxation_s = require_number(
            phase_change, "condensation_relaxation_s", context);
        if (parameters.evaporation_relaxation_s <= 0.0 ||
            parameters.condensation_relaxation_s <= 0.0) {
            fail(std::string(context) +
                 " relaxation times must be positive");
        }
    } else if (phase_change.contains("evaporation_relaxation_s") ||
               phase_change.contains("condensation_relaxation_s")) {
        fail("disabled " + std::string(context) +
             " may only contain 'enabled'");
    }
    return parameters;
}

ValidatedClosures validate_closures(const Json& closures) {
    require_only_fields(
        closures,
        {"drift_flux", "friction", "phase_change", "interfacial_heat_w_m3_k",
         "wall_heat"},
        "model.closures");
    const Json& drift = require_field(closures, "drift_flux", "model.closures");
    const std::string drift_mode = require_string(drift, "mode", "drift_flux");
    physics::DriftFluxParameters drift_parameters;
    if (drift_mode == "homogeneous") {
        require_only_fields(
            drift, {"mode", "c0", "drift_velocity_m_s"}, "drift_flux");
        require_exact_number(drift, "c0", 1.0, "drift_flux");
        require_exact_number(drift, "drift_velocity_m_s", 0.0, "drift_flux");
    } else if (drift_mode == "ishii_harmathy") {
        require_only_fields(drift, {"mode"}, "drift_flux");
        drift_parameters.mode = physics::DriftFluxMode::ishii_harmathy;
    } else {
        fail("unsupported 'mode' in drift_flux: " + drift_mode);
    }

    const Json& friction = require_field(closures, "friction", "model.closures");
    require_only_fields(friction, {"model"}, "friction");
    require_exact_string(friction, "model", "churchill_homogeneous", "friction");

    const Json& phase_change =
        require_field(closures, "phase_change", "model.closures");
    const physics::PhaseChangeParameters parameters =
        validate_phase_change(phase_change, "phase_change");
    const double interfacial_heat = require_number(
        closures, "interfacial_heat_w_m3_k", "model.closures");
    if (interfacial_heat < 0.0) {
        fail("interfacial_heat_w_m3_k must be non-negative");
    }
    const Json& wall_heat = require_field(closures, "wall_heat", "model.closures");
    require_only_fields(wall_heat, {"enabled"}, "wall_heat");
    const Json& wall_heat_enabled = require_field(wall_heat, "enabled", "wall_heat");
    if (!wall_heat_enabled.is_boolean()) {
        fail("property 'enabled' in wall_heat must be boolean");
    }
    return ValidatedClosures{
        .drift_flux = drift_parameters,
        .interfacial_heat = {
            .coefficient_w_m3_k = interfacial_heat,
        },
        .phase_change = parameters,
        .wall_heat_enabled = wall_heat_enabled.get<bool>(),
    };
}

}  // namespace

const thermo::PropertyBackend& property_backend_for_node(
    const CompiledNetwork& network,
    const std::size_t node_index) {
    if (node_index >= network.node_fluid_system_ids.size()) {
        throw std::out_of_range("node property-backend index is outside the network");
    }
    const auto system = std::ranges::find(
        network.fluid_systems,
        network.node_fluid_system_ids[node_index],
        &FluidSystemDefinition::id);
    if (system == network.fluid_systems.end()) {
        throw std::logic_error("node references an unresolved fluid system");
    }
    const std::size_t index = static_cast<std::size_t>(
        std::distance(network.fluid_systems.begin(), system));
    if (index >= network.property_backends.size() ||
        network.property_backends[index] == nullptr) {
        throw std::logic_error("node fluid system has no property backend");
    }
    return *network.property_backends[index];
}

const thermo::PhasePropertyBackend& phase_property_backend_for_node(
    const CompiledNetwork& network,
    const std::size_t node_index) {
    if (node_index >= network.network.node_phase_property_backends.size() ||
        network.network.node_phase_property_backends[node_index] == nullptr) {
        throw std::logic_error(
            "node fluid system has no water/steam phase-property backend");
    }
    return *network.network.node_phase_property_backends[node_index];
}

void bind_equipment_characteristic_mass_flows(CompiledNetwork& compiled) {
    auto& mappings = compiled.network.
        equation_block_characteristic_mass_flow_device_values;
    mappings.assign(compiled.network.equation_blocks.size(), std::nullopt);
    std::unordered_map<std::string, std::size_t> blocks_by_id;
    blocks_by_id.reserve(compiled.device_ids.size());
    for (std::size_t block = 0U; block < compiled.device_ids.size(); ++block) {
        blocks_by_id.emplace(compiled.device_ids[block], block);
    }
    const auto bind_endpoint = [&] (
        const devices::SinglePhaseCompressibleFluidEndpoint& endpoint,
        const std::size_t mass_flow_device_value) {
        if (endpoint.port_id != "inlet") {
            return;
        }
        const auto found = blocks_by_id.find(endpoint.component_id);
        if (found == blocks_by_id.end()) {
            return;
        }
        const auto* volume = dynamic_cast<const devices::
            SinglePhaseCompressibleControlVolumeEquationBlockDefinition*>(
                compiled.network.equation_blocks[found->second].get());
        if (volume == nullptr ||
            !volume->parameters().structure_to_fluid_correlation.has_value()) {
            return;
        }
        if (mappings[found->second].has_value() &&
            mappings[found->second] != mass_flow_device_value) {
            throw ModelCompileError(
                "electric heater " + endpoint.component_id +
                " has more than one connected inlet flow for its "
                "heat-transfer correlation");
        }
        mappings[found->second] = mass_flow_device_value;
    };
    for (const auto& definition : compiled.network.equation_blocks) {
        const auto* connection = dynamic_cast<const devices::
            SinglePhaseCompressibleFlowConnectionEquationBlockDefinition*>(
                definition.get());
        if (connection == nullptr) {
            continue;
        }
        const auto& parameters = connection->parameters();
        bind_endpoint(parameters.from, parameters.mass_flow_device_value);
        bind_endpoint(parameters.to, parameters.mass_flow_device_value);
    }
    for (std::size_t block = 0U;
         block < compiled.network.equation_blocks.size(); ++block) {
        const auto* volume = dynamic_cast<const devices::
            SinglePhaseCompressibleControlVolumeEquationBlockDefinition*>(
                compiled.network.equation_blocks[block].get());
        if (volume != nullptr &&
            volume->parameters().structure_to_fluid_correlation.has_value() &&
            !mappings[block].has_value()) {
            throw ModelCompileError(
                "electric heater " + compiled.device_ids.at(block) +
                " uses an off-design heat-transfer correlation but its inlet "
                "is not connected to a single-phase compressible flow path");
        }
    }
}

CompiledNetwork detail::materialize_normalized_network(
    Json model_document,
    const Json& initial_condition_document) {
    require_only_fields(
        model_document,
        {"schema_version", "model_id", "model_type", "property_backend", "pipe_segments",
         "flow_paths", "heat_walls", "devices", "connections", "boundary_ports",
         "closures", "fluid_systems"},
        "model");
    require_schema_version(model_document, "model");
    require_exact_string(
        model_document, "model_type", "five_equation_network", "model");
    // `property_backend` is a legacy top-level water/steam marker.  Executable
    // working-fluid selection lives in `fluid_systems[]`; documents that omit
    // that section use the separate legacy default in parse_fluid_systems().
    // Keep the marker readable only for compatibility with old source files.
    if (model_document.contains("property_backend")) {
        require_exact_string(
            model_document, "property_backend", "seuif97_c_1_2_2", "model");
    }
    const std::string model_id = require_string(model_document, "model_id", "model");
    validate_id(model_id, "model");

    const Json& nodes = require_field(model_document, "pipe_segments", "model");
    const Json& flows = require_field(model_document, "flow_paths", "model");
    require_array(nodes, "model.pipe_segments");
    require_array(flows, "model.flow_paths");
    if (nodes.size() > maximum_node_count) {
        fail("model pipe-segment count must not exceed 200");
    }
    if (flows.size() > maximum_flow_count) {
        fail("model flow count must not exceed 300");
    }
    const ValidatedClosures closures =
        validate_closures(require_field(model_document, "closures", "model"));
    FluidSystemRegistry fluid_systems = parse_fluid_systems(model_document);

    CompiledNetwork compiled;
    compiled.model_id = model_id;
    compiled.network.drift_flux = closures.drift_flux;
    compiled.network.interfacial_heat = closures.interfacial_heat;
    compiled.network.phase_change = closures.phase_change;
    compiled.pipe_segment_ids.reserve(nodes.size());
    compiled.node_fluid_system_ids.reserve(nodes.size());
    compiled.network.nodes.reserve(nodes.size());
    std::unordered_map<std::string, std::size_t> node_indices;
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        const Json& node = nodes[index];
        const std::string context = "model.pipe_segments[" + std::to_string(index) + "]";
        require_only_fields(
            node,
            {"id", "volume_m3", "elevation_m", "phase_change",
             "phase_constraint", "fluid_system"},
            context);
        const std::string id = require_string(node, "id", context);
        validate_id(id, context);
        if (!node_indices.emplace(id, index).second) {
            fail("duplicate pipe-segment id: " + id);
        }
        const double volume = require_number(node, "volume_m3", context);
        const double elevation = require_number(node, "elevation_m", context);
        if (volume <= 0.0) {
            fail(context + " volume_m3 must be positive");
        }
        compiled.pipe_segment_ids.push_back(id);
        compiled.node_fluid_system_ids.push_back(
            require_component_fluid_system(
                node, context, fluid_systems,
                solver::FluidMedium::water_steam));
        const ResolvedFluidSystem& node_fluid_system = require_fluid_system(
            fluid_systems, compiled.node_fluid_system_ids.back(), context,
            solver::FluidMedium::water_steam);
        if (node_fluid_system.phase_property_backend == nullptr) {
            fail(context + " does not have a water/steam phase-property backend");
        }
        compiled.network.node_phase_property_backends.push_back(
            node_fluid_system.phase_property_backend);
        std::optional<physics::PhaseChangeParameters> phase_change_override;
        if (node.contains("phase_change")) {
            phase_change_override = validate_phase_change(
                node.at("phase_change"), context + ".phase_change");
        }
        solver::NodePhaseConstraint phase_constraint =
            solver::NodePhaseConstraint::automatic;
        if (node.contains("phase_constraint")) {
            const std::string value =
                require_string(node, "phase_constraint", context);
            if (value == "liquid_only") {
                phase_constraint = solver::NodePhaseConstraint::liquid_only;
            } else if (value == "vapor_only") {
                phase_constraint = solver::NodePhaseConstraint::vapor_only;
            } else if (value != "automatic") {
                fail(context +
                     " phase_constraint must be automatic, liquid_only, or vapor_only");
            }
        }
        compiled.network.nodes.push_back(solver::VolumeNodeModel{
            .volume_m3 = volume,
            .elevation_m = elevation,
            .phase_change_override = phase_change_override,
            .phase_constraint = phase_constraint,
        });
    }

    const Json empty_walls = Json::array();
    const Json& heat_walls = model_document.contains("heat_walls")
        ? model_document.at("heat_walls")
        : empty_walls;
    require_array(heat_walls, "model.heat_walls");
    if (heat_walls.size() > maximum_wall_count ||
        closures.wall_heat_enabled != !heat_walls.empty()) {
        fail("wall_heat.enabled must exactly match a non-empty heat_walls table");
    }
    compiled.wall_ids.reserve(heat_walls.size());
    compiled.network.heat_walls.reserve(heat_walls.size());
    std::unordered_map<std::string, std::size_t> wall_indices;
    for (std::size_t index = 0; index < heat_walls.size(); ++index) {
        const Json& wall = heat_walls[index];
        const std::string context =
            "model.heat_walls[" + std::to_string(index) + "]";
        require_only_fields(
            wall,
            {"id", "pipe_segment", "heat_capacity_j_k", "vapor_conductance_w_k",
             "liquid_conductance_w_k"},
            context);
        const std::string id = require_string(wall, "id", context);
        validate_id(id, context);
        if (!wall_indices.emplace(id, index).second) {
            fail("duplicate heat-wall id: " + id);
        }
        const std::string node_id = require_string(wall, "pipe_segment", context);
        if (!node_indices.contains(node_id)) {
            fail(context + " references an unknown pipe segment: " + node_id);
        }
        const double heat_capacity =
            require_number(wall, "heat_capacity_j_k", context);
        const double vapor_conductance =
            require_number(wall, "vapor_conductance_w_k", context);
        const double liquid_conductance =
            require_number(wall, "liquid_conductance_w_k", context);
        if (heat_capacity <= 0.0 || vapor_conductance < 0.0 ||
            liquid_conductance < 0.0 ||
            vapor_conductance + liquid_conductance <= 0.0) {
            fail(context + " thermal parameters are outside their domain");
        }
        compiled.wall_ids.push_back(id);
        compiled.network.heat_walls.push_back(solver::BasicHeatWallModel{
            .node_index = node_indices.at(node_id),
            .parameters = {
                .heat_capacity_j_k = heat_capacity,
                .vapor_conductance_w_k = vapor_conductance,
                .liquid_conductance_w_k = liquid_conductance,
            },
        });
    }

    compiled.flow_ids.reserve(flows.size());
    compiled.flow_fluid_system_ids.reserve(flows.size());
    compiled.network.flows.reserve(flows.size());
    std::unordered_map<std::string, std::size_t> flow_indices;
    for (std::size_t index = 0; index < flows.size(); ++index) {
        const Json& flow = flows[index];
        const std::string context = "model.flow_paths[" + std::to_string(index) + "]";
        require_only_fields(
            flow,
            {"id", "from", "to", "length_m", "hydraulic_diameter_m", "area_m2",
             "roughness_m", "local_loss_coefficient", "local_loss_direction",
             "local_loss_source", "design_mass_flux_kg_m2_s",
             "fluid_system"},
            context);
        const std::string id = require_string(flow, "id", context);
        validate_id(id, context);
        if (!flow_indices.emplace(id, index).second) {
            fail("duplicate flow id: " + id);
        }
        const std::string from = require_string(flow, "from", context);
        const std::string to = require_string(flow, "to", context);
        if (!node_indices.contains(from) || !node_indices.contains(to)) {
            fail(context + " references an unknown endpoint");
        }
        if (from == to) {
            fail(context + " may not connect a pipe segment to itself");
        }
        require_exact_string(
            flow, "local_loss_direction", "bidirectional_symmetric", context);
        static_cast<void>(require_string(flow, "local_loss_source", context));
        const double length = require_number(flow, "length_m", context);
        const double diameter = require_number(flow, "hydraulic_diameter_m", context);
        const double area = require_number(flow, "area_m2", context);
        const double roughness = require_number(flow, "roughness_m", context);
        const double local_loss = require_number(flow, "local_loss_coefficient", context);
        const double design_mass_flux = flow.contains("design_mass_flux_kg_m2_s")
            ? require_number(flow, "design_mass_flux_kg_m2_s", context)
            : 5000.0;
        if (length <= 0.0 || diameter < 0.005 || diameter > 2.0 || area <= 0.0 ||
            roughness < 0.0 || roughness / diameter > 0.05 || local_loss < 0.0 ||
            design_mass_flux <= 0.0 ||
            design_mass_flux > physics::maximum_allowed_mass_flux_kg_m2_s) {
            fail(context + " geometry is outside the frozen validation domain");
        }
        const std::size_t from_index = node_indices.at(from);
        const std::size_t to_index = node_indices.at(to);
        const std::string flow_fluid_system = require_component_fluid_system(
            flow, context, fluid_systems, solver::FluidMedium::water_steam);
        if (compiled.node_fluid_system_ids[from_index] != flow_fluid_system ||
            compiled.node_fluid_system_ids[to_index] != flow_fluid_system) {
            fail(context +
                 " and both endpoint nodes must reference the same fluid system");
        }
        const double elevation_change =
            compiled.network.nodes[to_index].elevation_m -
            compiled.network.nodes[from_index].elevation_m;
        if (std::abs(elevation_change) > length * (1.0 + 1.0e-12)) {
            fail(context + " length_m is shorter than its endpoint elevation change");
        }
        compiled.flow_ids.push_back(id);
        compiled.flow_fluid_system_ids.push_back(flow_fluid_system);
        compiled.network.flows.push_back(solver::FlowPathModel{
            .connection = {
                .from_node = from_index,
                .to_node = to_index,
            },
            .geometry = {
                .length_m = length,
                .hydraulic_diameter_m = diameter,
                .area_m2 = area,
                .roughness_m = roughness,
                .local_loss_coefficient = local_loss,
                .design_mass_flux_kg_m2_s = design_mass_flux,
                .axial_gravity_m_s2 = -9.80665 * elevation_change / length,
            },
        });
    }

    const Json empty_devices = Json::array();
    const Json& device_documents = model_document.contains("devices")
        ? model_document.at("devices")
        : empty_devices;
    require_array(device_documents, "model.devices");
    const Json empty_connections = Json::array();
    const Json& connection_documents = model_document.contains("connections")
        ? model_document.at("connections")
        : empty_connections;
    require_array(connection_documents, "model.connections");
    if (device_documents.size() + connection_documents.size() >
        maximum_device_count) {
        fail("model device count must not exceed 200");
    }
    compiled.device_ids.reserve(
        device_documents.size() + connection_documents.size());
    compiled.connection_ids.reserve(connection_documents.size());
    compiled.network.equation_blocks.reserve(
        device_documents.size() + connection_documents.size());
    std::unordered_map<std::string, std::size_t> device_indices;
    std::unordered_map<std::string, std::string> component_fluid_system_ids;
    for (std::size_t index = 0; index < device_documents.size(); ++index) {
        const Json& device = device_documents[index];
        const std::string context =
            "model.devices[" + std::to_string(index) + "]";
        const std::string type = require_string(device, "type", context);
        if (type == "actuated_regulating_valve_v1") {
            require_only_fields(
                device, {"id", "type", "flow_path", "actuator", "valve"},
                context);
        } else if (type == "check_valve_v1") {
            require_only_fields(
                device, {"id", "type", "flow_path", "valve"}, context);
        } else if (type == "double_inertia_torsional_shaft_v1") {
            require_only_fields(device, {"id", "type", "shaft"}, context);
        } else if (type == "electric_motor_v1" || type == "resistive_generator_v1") {
            require_only_fields(device,{"id","type",type=="electric_motor_v1"?"motor":"generator"},context);
        } else if (type == "immersed_reboiler_v1") {
            require_only_fields(device, {"id", "type", "reboiler"}, context);
        } else if (type == "reactor_point_kinetics_v1" || type == "heat_pipe_v1") {
            require_only_fields(device, {"id", "type", type == "heat_pipe_v1" ? "heat_pipe" : "reactor"}, context);
        } else if (type == "two_phase_control_volume_v1") {
            require_only_fields(
                device, {"id", "type", "fluid_system", "control_volume"},
                context);
        } else if (type ==
                       "single_phase_compressible_control_volume_v1" ||
                   type == "electric_heater_v1" || type == "single_phase_heat_receiver_v1") {
            if (type == "electric_heater_v1" || type == "single_phase_heat_receiver_v1") {
                require_only_fields(
                    device,
                    {"id", "type", "fluid_system", "control_volume",
                     type == "single_phase_heat_receiver_v1" ? "heat_receiver" : "electric_heater"},
                    context);
            } else {
                require_only_fields(
                    device,
                    {"id", "type", "fluid_system", "control_volume"},
                    context);
            }
        } else if (type == "surge_tank_v1") {
            require_only_fields(
                device, {"id", "type", "fluid_system", "surge_tank"},
                context);
        } else if (type == "deaerator_v1" || type == "flash_tank_v1") {
            require_only_fields(
                device,
                {"id", "type", "fluid_system",
                 type == "flash_tank_v1" ? "flash_tank" : "deaerator"},
                context);
        } else if (type == "thermal_capacitance_v1") {
            require_only_fields(
                device, {"id", "type", "thermal_capacitance"}, context);
        } else {
            fail(context + " has an unsupported device type: " + type);
        }
        const std::string id = require_string(device, "id", context);
        validate_id(id, context);
        if (!device_indices.emplace(id, index).second) {
            fail("duplicate device id: " + id);
        }
        if (type == "double_inertia_torsional_shaft_v1") {
            const Json& shaft = require_field(device, "shaft", context);
            require_only_fields(
                shaft,
                {"driver_inertia_kg_m2", "load_inertia_kg_m2",
                 "torsional_stiffness_nm_rad", "torsional_damping_nm_s_rad",
                 "minimum_speed_rpm", "maximum_speed_rpm",
                 "nominal_speed_rpm",
                 "minimum_speed_rad_s", "maximum_speed_rad_s",
                 "maximum_relative_angle_rad", "maximum_torque_nm",
                 "nominal_speed_rad_s", "maximum_brake_torque_nm",
                 "brake_engagement_speed_rpm",
                 "brake_engagement_speed_rad_s", "driver_shaft_ports",
                 "load_shaft_ports", "resistive_generator"},
                context + ".shaft");
            const double maximum_brake_torque_nm =
                shaft.contains("maximum_brake_torque_nm")
                ? require_number(
                      shaft, "maximum_brake_torque_nm", context + ".shaft")
                : 0.0;
            const bool has_brake_engagement_speed =
                shaft.contains("brake_engagement_speed_rpm") ||
                shaft.contains("brake_engagement_speed_rad_s");
            devices::DoubleInertiaShaftParameters parameters{
                .driver_inertia_kg_m2 = require_number(
                    shaft, "driver_inertia_kg_m2", context + ".shaft"),
                .load_inertia_kg_m2 = require_number(
                    shaft, "load_inertia_kg_m2", context + ".shaft"),
                .torsional_stiffness_nm_rad = require_number(
                    shaft, "torsional_stiffness_nm_rad", context + ".shaft"),
                .torsional_damping_nm_s_rad = require_number(
                    shaft, "torsional_damping_nm_s_rad", context + ".shaft"),
                .minimum_speed_rad_s =
                    resolve_rotational_speed_rad_s_input(
                        shaft, "minimum_speed_rpm", "minimum_speed_rad_s",
                        context + ".shaft"),
                .maximum_speed_rad_s =
                    resolve_rotational_speed_rad_s_input(
                        shaft, "maximum_speed_rpm", "maximum_speed_rad_s",
                        context + ".shaft"),
                .maximum_relative_angle_rad = require_number(
                    shaft, "maximum_relative_angle_rad", context + ".shaft"),
                .maximum_torque_nm = require_number(
                    shaft, "maximum_torque_nm", context + ".shaft"),
                .nominal_speed_rad_s =
                    resolve_rotational_speed_rad_s_input(
                        shaft, "nominal_speed_rpm", "nominal_speed_rad_s",
                        context + ".shaft"),
                .maximum_brake_torque_nm = maximum_brake_torque_nm,
                .brake_engagement_speed_rad_s = has_brake_engagement_speed
                    ? resolve_rotational_speed_rad_s_input(
                          shaft, "brake_engagement_speed_rpm",
                          "brake_engagement_speed_rad_s", context + ".shaft")
                    : 0.0,
                .driver_shaft_port_ids = parse_optional_port_ids(
                    shaft, "driver_shaft_ports", {"driver_shaft"},
                    context + ".shaft"),
                .load_shaft_port_ids = parse_optional_port_ids(
                    shaft, "load_shaft_ports", {"load_shaft"},
                    context + ".shaft"),
            };
            if (shaft.contains("resistive_generator")) {
                const auto& g=shaft.at("resistive_generator");
                require_only_fields(g,{"emf_constant_v_s_rad","internal_resistance_ohm","load_resistance_ohm",
                    "minimum_load_resistance_ohm","maximum_load_resistance_ohm"},context+".shaft.resistive_generator");
                parameters.resistive_generator=devices::ResistiveGeneratorParameters{
                    require_number(g,"emf_constant_v_s_rad",context),require_number(g,"internal_resistance_ohm",context),
                    require_number(g,"load_resistance_ohm",context),require_number(g,"minimum_load_resistance_ohm",context),
                    require_number(g,"maximum_load_resistance_ohm",context)};
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_double_inertia_shaft_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "immersed_reboiler_v1") {
            try {
                auto parameters = parse_immersed_reboiler_source(require_field(device,"reboiler",context),
                    closures.phase_change, closures.interfacial_heat);
                for (auto* side : {&parameters.hot, &parameters.cold}) {
                    side->phase_property_backend = require_fluid_system(fluid_systems,
                        side->fluid_system_id, context + ".reboiler", solver::FluidMedium::water_steam).phase_property_backend;
                }
                compiled.network.equation_blocks.push_back(devices::make_immersed_reboiler_equation_block(std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "two_phase_control_volume_v1") {
            const std::string fluid_system_id =
                require_component_fluid_system(
                    device, context, fluid_systems,
                    solver::FluidMedium::water_steam);
            component_fluid_system_ids.emplace(id, fluid_system_id);
            const Json& control_volume =
                require_field(device, "control_volume", context);
            require_only_fields(
                control_volume, {"volume_m3", "elevation_m", "fluid_ports",
                                 "port_model", "height_m", "nozzles"},
                context + ".control_volume");
            const std::string port_model = control_volume.contains("port_model")
                ? require_string(control_volume, "port_model", context + ".control_volume")
                : "bulk_state";
            if (port_model != "bulk_state" && port_model != "open_nozzle") {
                fail(context + ".control_volume.port_model must be bulk_state or open_nozzle");
            }
            if ((port_model == "bulk_state" &&
                 (control_volume.contains("height_m") || control_volume.contains("nozzles"))) ||
                (port_model == "open_nozzle" && control_volume.contains("fluid_ports"))) {
                fail(context + ".control_volume mixes bulk-state ports and open-nozzle geometry");
            }
            std::vector<std::string> fluid_port_ids{"fluid"};
            if (control_volume.contains("fluid_ports")) {
                const Json& fluid_ports = control_volume.at("fluid_ports");
                require_array(fluid_ports, context + ".control_volume.fluid_ports");
                fluid_port_ids.clear();
                fluid_port_ids.reserve(fluid_ports.size());
                for (std::size_t port_index = 0U;
                     port_index < fluid_ports.size(); ++port_index) {
                    if (!fluid_ports[port_index].is_string() ||
                        fluid_ports[port_index].get_ref<const std::string&>().empty()) {
                        fail(context + ".control_volume.fluid_ports[" +
                             std::to_string(port_index) +
                             "] must be a non-empty string");
                    }
                    const std::string port_id =
                        fluid_ports[port_index].get<std::string>();
                    validate_id(port_id, context + ".control_volume.fluid_ports");
                    fluid_port_ids.push_back(port_id);
                }
            }
            devices::TwoPhaseControlVolumeParameters parameters{
                .volume_m3 = require_number(
                    control_volume, "volume_m3", context + ".control_volume"),
                .elevation_m = require_number(
                    control_volume, "elevation_m", context + ".control_volume"),
                .fluid_port_ids = std::move(fluid_port_ids),
                .phase_change = closures.phase_change,
                .interfacial_heat = closures.interfacial_heat,
                .phase_property_backend = require_fluid_system(
                    fluid_systems, fluid_system_id, context,
                    solver::FluidMedium::water_steam).phase_property_backend,
            };
            if (port_model == "open_nozzle") {
                devices::TwoPhaseVesselGeometry geometry{
                    .height_m = require_number(control_volume, "height_m", context + ".control_volume")};
                const auto& nozzles = require_field(control_volume, "nozzles", context + ".control_volume");
                require_array(nozzles, context + ".control_volume.nozzles");
                parameters.fluid_port_ids.clear();
                for (std::size_t n = 0; n < nozzles.size(); ++n) {
                    const auto& nozzle = nozzles[n];
                    const auto path = context + ".control_volume.nozzles[" + std::to_string(n) + "]";
                    require_only_fields(nozzle, {"id", "center_height_m", "diameter_m"}, path);
                    const auto nozzle_id = require_string(nozzle, "id", path);
                    validate_id(nozzle_id, path);
                    parameters.fluid_port_ids.push_back(nozzle_id);
                    geometry.nozzles.push_back({nozzle_id,
                        require_number(nozzle, "center_height_m", path),
                        require_number(nozzle, "diameter_m", path)});
                }
                parameters.vessel_geometry = std::move(geometry);
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_two_phase_control_volume_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "single_phase_compressible_control_volume_v1" ||
            type == "electric_heater_v1" || type == "single_phase_heat_receiver_v1") {
            const bool structured_heater = type != "single_phase_compressible_control_volume_v1";
            const bool receiver = type == "single_phase_heat_receiver_v1";
            const Json& control_volume =
                require_field(device, "control_volume", context);
            double input_heat_efficiency = 1.0;
            double maximum_input_power_w = 1.0e9;
            double structure_heat_capacity_j_k = 0.0;
            double structure_to_fluid_conductance_w_k = 0.0;
            double minimum_structure_temperature_k = 0.0;
            double maximum_structure_temperature_k = 0.0;
            double nominal_structure_temperature_k = 0.0;
            double design_mass_flow_kg_s = 0.0;
            std::optional<devices::HeatExchangerSideCorrelation>
                structure_to_fluid_correlation;
            if (structured_heater) {
                const Json& heater =
                    require_field(device, receiver ? "heat_receiver" : "electric_heater", context);
                require_only_fields(
                    heater,
                    {"rated_electrical_power_w",
                     "electrical_to_fluid_efficiency",
                     "structure_heat_capacity_j_k",
                     "structure_to_fluid_conductance_w_k",
                     "design_mass_flow_kg_s",
                     "structure_to_fluid_correlation",
                     "minimum_structure_temperature_k",
                     "maximum_structure_temperature_k",
                     "nominal_structure_temperature_k"},
                    context + ".electric_heater");
                if (receiver) {
                    if (heater.contains("rated_electrical_power_w") || heater.contains("electrical_to_fluid_efficiency"))
                        fail(context+".heat_receiver must not define electric-power parameters");
                    maximum_input_power_w=1.0; input_heat_efficiency=1.0;
                    if (!heater.contains("structure_heat_capacity_j_k")) fail(context+".heat_receiver requires an independent structure");
                } else {
                    maximum_input_power_w = require_number(heater, "rated_electrical_power_w",context + ".electric_heater");
                    input_heat_efficiency = require_number(heater, "electrical_to_fluid_efficiency",context + ".electric_heater");
                }
                if (heater.contains("structure_heat_capacity_j_k")) {
                    structure_heat_capacity_j_k = require_number(
                        heater, "structure_heat_capacity_j_k",
                        context + ".electric_heater");
                    structure_to_fluid_conductance_w_k = require_number(
                        heater, "structure_to_fluid_conductance_w_k",
                        context + ".electric_heater");
                    minimum_structure_temperature_k = require_number(
                        heater, "minimum_structure_temperature_k",
                        context + ".electric_heater");
                    maximum_structure_temperature_k = require_number(
                        heater, "maximum_structure_temperature_k",
                        context + ".electric_heater");
                    nominal_structure_temperature_k = require_number(
                        heater, "nominal_structure_temperature_k",
                        context + ".electric_heater");
                    structure_to_fluid_correlation =
                        parse_recuperator_side_correlation(
                            heater, "structure_to_fluid_correlation",
                            context + ".electric_heater");
                    if (structure_to_fluid_correlation.has_value()) {
                        design_mass_flow_kg_s = require_number(
                            heater, "design_mass_flow_kg_s",
                            context + ".electric_heater");
                    } else if (heater.contains("design_mass_flow_kg_s")) {
                        fail(context +
                             ".electric_heater.design_mass_flow_kg_s requires "
                             "structure_to_fluid_correlation");
                    }
                }
            }
            std::string fluid_system_id;
            std::shared_ptr<const thermo::PropertyBackend> property_backend;
            if (fluid_systems.explicitly_declared) {
                if (structured_heater) {
                    require_only_fields(
                        control_volume,
                        {"volume_m3", "elevation_m", "phase_capability"},
                        context + ".control_volume");
                } else {
                    require_only_fields(
                        control_volume,
                        {"volume_m3", "elevation_m", "fluid_ports",
                         "phase_capability"},
                        context + ".control_volume");
                }
                fluid_system_id = require_string(
                    device, "fluid_system", context);
                const ResolvedFluidSystem& system = require_fluid_system_any(
                    fluid_systems, fluid_system_id,
                    context + ".fluid_system");
                if (system.definition.medium !=
                        solver::FluidMedium::helium_xenon_mixture &&
                    system.definition.medium !=
                        solver::FluidMedium::carbon_dioxide) {
                    fail(context +
                         " requires a helium-xenon or carbon-dioxide fluid system");
                }
                property_backend = system.property_backend;
            } else {
                if (structured_heater) {
                    require_only_fields(
                        control_volume,
                        {"volume_m3", "elevation_m", "medium",
                         "phase_capability", "property_backend",
                         "property_configuration"},
                        context + ".control_volume");
                } else {
                    require_only_fields(
                        control_volume,
                        {"volume_m3", "elevation_m", "fluid_ports", "medium",
                         "phase_capability", "property_backend",
                         "property_configuration"},
                        context + ".control_volume");
                }
                std::tie(fluid_system_id, property_backend) =
                    register_legacy_hexe_fluid_system(
                        fluid_systems, control_volume,
                        context + ".control_volume");
            }
            component_fluid_system_ids.emplace(id, fluid_system_id);
            std::vector<std::string> fluid_port_ids =
                structured_heater
                    ? std::vector<std::string>{"inlet", "outlet"}
                    : std::vector<std::string>{"fluid"};
            if (!structured_heater &&
                control_volume.contains("fluid_ports")) {
                const Json& fluid_ports = control_volume.at("fluid_ports");
                require_array(
                    fluid_ports, context + ".control_volume.fluid_ports");
                fluid_port_ids.clear();
                fluid_port_ids.reserve(fluid_ports.size());
                for (std::size_t port_index = 0U;
                     port_index < fluid_ports.size(); ++port_index) {
                    if (!fluid_ports[port_index].is_string() ||
                        fluid_ports[port_index]
                            .get_ref<const std::string&>().empty()) {
                        fail(context + ".control_volume.fluid_ports[" +
                             std::to_string(port_index) +
                             "] must be a non-empty string");
                    }
                    const std::string port_id =
                        fluid_ports[port_index].get<std::string>();
                    validate_id(
                        port_id, context + ".control_volume.fluid_ports");
                    fluid_port_ids.push_back(port_id);
                }
            }
            const ResolvedFluidSystem& resolved_system =
                require_fluid_system_any(
                    fluid_systems, fluid_system_id, context + ".fluid_system");
            const std::string phase = require_string(
                control_volume, "phase_capability",
                context + ".control_volume");
            solver::FluidPhaseCapability phase_capability =
                solver::FluidPhaseCapability::none;
            if (resolved_system.definition.medium ==
                    solver::FluidMedium::helium_xenon_mixture &&
                phase == "gas") {
                phase_capability = solver::FluidPhaseCapability::gas;
            } else if (resolved_system.definition.medium ==
                           solver::FluidMedium::carbon_dioxide &&
                       phase == "supercritical") {
                phase_capability = solver::FluidPhaseCapability::supercritical;
            } else if (resolved_system.definition.medium ==
                           solver::FluidMedium::carbon_dioxide &&
                       phase == "gas_supercritical") {
                phase_capability =
                    solver::FluidPhaseCapability::gas_supercritical;
            } else if (resolved_system.definition.medium ==
                           solver::FluidMedium::carbon_dioxide &&
                       phase == "gas") {
                phase_capability = solver::FluidPhaseCapability::gas;
            } else {
                fail(context +
                     ".control_volume.phase_capability is incompatible with "
                     "the assigned fluid system");
            }
            const std::size_t first_device_value =
                solver::equation_block_value_count(
                    compiled.network.equation_blocks);
            devices::SinglePhaseCompressibleControlVolumeParameters parameters{
                .component_type_id = type,
                .fluid_system_id = fluid_system_id,
                .volume_m3 = require_number(
                    control_volume, "volume_m3",
                    context + ".control_volume"),
                .elevation_m = require_number(
                    control_volume, "elevation_m",
                    context + ".control_volume"),
                .fluid_port_ids = std::move(fluid_port_ids),
                .fluid_medium = resolved_system.definition.medium,
                .fluid_phase_capability = phase_capability,
                .property_backend = std::move(property_backend),
                .first_device_value = first_device_value,
                .input_heat_efficiency = input_heat_efficiency,
                .maximum_input_power_w = maximum_input_power_w,
                .structure_heat_capacity_j_k =
                    structure_heat_capacity_j_k,
                .structure_to_fluid_conductance_w_k =
                    structure_to_fluid_conductance_w_k,
                .design_mass_flow_kg_s = design_mass_flow_kg_s,
                .structure_to_fluid_correlation =
                    structure_to_fluid_correlation,
                .minimum_structure_temperature_k =
                    minimum_structure_temperature_k,
                .maximum_structure_temperature_k =
                    maximum_structure_temperature_k,
                .nominal_structure_temperature_k =
                    nominal_structure_temperature_k,
            };
            try {
                compiled.network.equation_blocks.push_back(
                    devices::
                        make_single_phase_compressible_control_volume_equation_block(
                            std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "surge_tank_v1") {
            const std::string fluid_system_id =
                require_component_fluid_system(
                    device, context, fluid_systems,
                    solver::FluidMedium::water_steam);
            component_fluid_system_ids.emplace(id, fluid_system_id);
            const Json& tank =
                require_field(device, "surge_tank", context);
            require_only_fields(
                tank,
                {"total_volume_m3", "cross_section_area_m2",
                 "bottom_elevation_m", "minimum_liquid_level_m",
                 "maximum_liquid_level_m", "nominal_liquid_level_m",
                 "reference_cover_gas_pressure_pa",
                 "cover_gas_polytropic_exponent",
                 "minimum_cover_gas_pressure_pa",
                 "maximum_cover_gas_pressure_pa",
                 "minimum_liquid_temperature_k",
                 "maximum_liquid_temperature_k",
                 "nominal_liquid_temperature_k",
                 "maximum_liquid_mass_flow_kg_s", "fluid_ports"},
                context + ".surge_tank");
            const Json& ports =
                require_field(tank, "fluid_ports", context + ".surge_tank");
            require_array(ports, context + ".surge_tank.fluid_ports");
            std::vector<devices::SurgeTankFluidPortParameters> fluid_ports;
            fluid_ports.reserve(ports.size());
            for (std::size_t port_index = 0U;
                 port_index < ports.size(); ++port_index) {
                const Json& port = ports[port_index];
                const std::string port_context =
                    context + ".surge_tank.fluid_ports[" +
                    std::to_string(port_index) + "]";
                require_only_fields(port, {"id", "elevation_m"}, port_context);
                const std::string port_id =
                    require_string(port, "id", port_context);
                validate_id(port_id, port_context);
                fluid_ports.push_back({
                    .id = port_id,
                    .elevation_m =
                        require_number(port, "elevation_m", port_context),
                });
            }
            const std::size_t first_device_value =
                solver::equation_block_value_count(
                    compiled.network.equation_blocks);
            try {
                const auto& fluid_system = require_fluid_system(
                    fluid_systems, fluid_system_id, context,
                    solver::FluidMedium::water_steam);
                const double reference_pressure_pa = require_number(
                    tank, "reference_cover_gas_pressure_pa",
                    context + ".surge_tank");
                const double minimum_temperature_k = require_number(
                    tank, "minimum_liquid_temperature_k",
                    context + ".surge_tank");
                const double maximum_temperature_k = require_number(
                    tank, "maximum_liquid_temperature_k",
                    context + ".surge_tank");
                const double nominal_temperature_k = require_number(
                    tank, "nominal_liquid_temperature_k",
                    context + ".surge_tank");
                if (!(minimum_temperature_k < nominal_temperature_k) ||
                    !(nominal_temperature_k < maximum_temperature_k)) {
                    fail(context +
                         ".surge_tank liquid temperatures must satisfy "
                         "minimum < nominal < maximum");
                }
                const double minimum_enthalpy_j_kg =
                    fluid_system.property_backend->evaluate(
                        thermo::PressureTemperaturePoint{
                        reference_pressure_pa,
                        minimum_temperature_k}).specific_enthalpy_j_kg;
                const double maximum_enthalpy_j_kg =
                    fluid_system.property_backend->evaluate(
                        thermo::PressureTemperaturePoint{
                        reference_pressure_pa,
                        maximum_temperature_k}).specific_enthalpy_j_kg;
                const double nominal_enthalpy_j_kg =
                    fluid_system.property_backend->evaluate(
                        thermo::PressureTemperaturePoint{
                        reference_pressure_pa,
                        nominal_temperature_k}).specific_enthalpy_j_kg;
                static_cast<void>(fluid_system.phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    reference_pressure_pa,
                    minimum_enthalpy_j_kg}));
                static_cast<void>(fluid_system.phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    reference_pressure_pa,
                    maximum_enthalpy_j_kg}));
                static_cast<void>(fluid_system.phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    reference_pressure_pa,
                    nominal_enthalpy_j_kg}));
                const double reference_vapor_enthalpy_j_kg =
                    fluid_system.phase_property_backend->evaluate_saturation(
                        reference_pressure_pa).vapor_enthalpy_j_kg;
                compiled.network.equation_blocks.push_back(
                    devices::make_surge_tank_equation_block({
                        .total_volume_m3 = require_number(
                            tank, "total_volume_m3",
                            context + ".surge_tank"),
                        .cross_section_area_m2 = require_number(
                            tank, "cross_section_area_m2",
                            context + ".surge_tank"),
                        .bottom_elevation_m = require_number(
                            tank, "bottom_elevation_m",
                            context + ".surge_tank"),
                        .minimum_liquid_level_m = require_number(
                            tank, "minimum_liquid_level_m",
                            context + ".surge_tank"),
                        .maximum_liquid_level_m = require_number(
                            tank, "maximum_liquid_level_m",
                            context + ".surge_tank"),
                        .nominal_liquid_level_m = require_number(
                            tank, "nominal_liquid_level_m",
                            context + ".surge_tank"),
                        .reference_cover_gas_pressure_pa = reference_pressure_pa,
                        .cover_gas_polytropic_exponent = require_number(
                            tank, "cover_gas_polytropic_exponent",
                            context + ".surge_tank"),
                        .minimum_cover_gas_pressure_pa = require_number(
                            tank, "minimum_cover_gas_pressure_pa",
                            context + ".surge_tank"),
                        .maximum_cover_gas_pressure_pa = require_number(
                            tank, "maximum_cover_gas_pressure_pa",
                            context + ".surge_tank"),
                        .minimum_liquid_temperature_k = minimum_temperature_k,
                        .maximum_liquid_temperature_k = maximum_temperature_k,
                        .nominal_liquid_temperature_k = nominal_temperature_k,
                        .minimum_internal_liquid_enthalpy_j_kg =
                            minimum_enthalpy_j_kg,
                        .maximum_internal_liquid_enthalpy_j_kg =
                            maximum_enthalpy_j_kg,
                        .nominal_internal_liquid_enthalpy_j_kg =
                            nominal_enthalpy_j_kg,
                        .port_protocol_vapor_enthalpy_j_kg =
                            reference_vapor_enthalpy_j_kg,
                        .maximum_liquid_mass_flow_kg_s = require_number(
                            tank, "maximum_liquid_mass_flow_kg_s",
                            context + ".surge_tank"),
                        .fluid_ports = std::move(fluid_ports),
                        .first_device_value = first_device_value,
                        .phase_property_backend =
                            fluid_system.phase_property_backend,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "deaerator_v1" || type == "flash_tank_v1") {
            const std::string fluid_system_id =
                require_component_fluid_system(
                    device, context, fluid_systems,
                    solver::FluidMedium::water_steam);
            component_fluid_system_ids.emplace(id, fluid_system_id);
            const bool flash_tank = type == "flash_tank_v1";
            const std::string vessel_field =
                flash_tank ? "flash_tank" : "deaerator";
            const std::string vessel_context = context + "." + vessel_field;
            const Json& vessel = require_field(device, vessel_field, context);
            require_only_fields(
                vessel,
                {"total_volume_m3", "cross_section_area_m2",
                 "minimum_liquid_level_m", "maximum_liquid_level_m",
                 "nominal_liquid_level_m", "minimum_pressure_pa",
                 "maximum_pressure_pa", "nominal_pressure_pa",
                 "liquid_subcooling_k", "phase_equilibration_time_s",
                 "direct_contact_conductance_w_k",
                 "maximum_total_mass_flow_kg_s", "liquid_outlet_elevation_m"},
                vessel_context);
            const std::size_t first_device_value =
                solver::equation_block_value_count(
                    compiled.network.equation_blocks);
            try {
                devices::DeaeratorParameters parameters{
                        .total_volume_m3 = require_number(
                            vessel, "total_volume_m3",
                            vessel_context),
                        .cross_section_area_m2 = require_number(
                            vessel, "cross_section_area_m2",
                            vessel_context),
                        .minimum_liquid_level_m = require_number(
                            vessel, "minimum_liquid_level_m",
                            vessel_context),
                        .maximum_liquid_level_m = require_number(
                            vessel, "maximum_liquid_level_m",
                            vessel_context),
                        .nominal_liquid_level_m = require_number(
                            vessel, "nominal_liquid_level_m",
                            vessel_context),
                        .minimum_pressure_pa = require_number(
                            vessel, "minimum_pressure_pa",
                            vessel_context),
                        .maximum_pressure_pa = require_number(
                            vessel, "maximum_pressure_pa",
                            vessel_context),
                        .nominal_pressure_pa = require_number(
                            vessel, "nominal_pressure_pa",
                            vessel_context),
                        .liquid_subcooling_k = require_number(
                            vessel, "liquid_subcooling_k",
                            vessel_context),
                        .phase_equilibration_time_s = require_number(
                            vessel, "phase_equilibration_time_s",
                            vessel_context),
                        .direct_contact_conductance_w_k = require_number(
                            vessel, "direct_contact_conductance_w_k",
                            vessel_context),
                        .maximum_total_mass_flow_kg_s = require_number(
                            vessel, "maximum_total_mass_flow_kg_s",
                            vessel_context),
                        .application = flash_tank
                            ? devices::TwoPhaseVesselApplication::
                                drain_flash_separation
                            : devices::TwoPhaseVesselApplication::deaeration,
                        .first_device_value = first_device_value,
                        .phase_property_backend = require_fluid_system(
                            fluid_systems, fluid_system_id, context,
                            solver::FluidMedium::water_steam)
                            .phase_property_backend,
                    };
                if (vessel.contains("liquid_outlet_elevation_m")) {
                    parameters.liquid_outlet_elevation_m = require_number(
                        vessel, "liquid_outlet_elevation_m", vessel_context);
                }
                compiled.network.equation_blocks.push_back(
                    flash_tank
                        ? devices::make_flash_tank_equation_block(
                              std::move(parameters))
                        : devices::make_deaerator_equation_block(
                              std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "electric_motor_v1" || type == "resistive_generator_v1") {
            try {
                const bool motor=type=="electric_motor_v1";
                compiled.network.equation_blocks.push_back(devices::make_electrical_machine_equation_block(
                    parse_electrical_machine_source(require_field(device,motor?"motor":"generator",context),
                        motor?devices::ElectricalMachineKind::motor:devices::ElectricalMachineKind::generator)));
            } catch(const std::exception& error) { fail(context+" parameters are invalid: "+error.what()); }
            compiled.device_ids.push_back(id);continue;
        }
        if (type == "reactor_point_kinetics_v1" || type == "heat_pipe_v1") {
            try {
                if (type == "reactor_point_kinetics_v1") compiled.network.equation_blocks.push_back(
                    devices::make_reactor_point_kinetics_equation_block(parse_reactor_point_kinetics_source(require_field(device,"reactor",context))));
                else compiled.network.equation_blocks.push_back(
                    devices::make_heat_pipe_equation_block(parse_heat_pipe_source(require_field(device,"heat_pipe",context))));
            } catch (const std::exception& error) { fail(context+" parameters are invalid: "+error.what()); }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "thermal_capacitance_v1") {
            const Json& thermal =
                require_field(device, "thermal_capacitance", context);
            require_only_fields(
                thermal,
                {"heat_capacity_j_k", "minimum_temperature_k",
                 "maximum_temperature_k", "nominal_temperature_k",
                 "thermal_ports"},
                context + ".thermal_capacitance");
            std::vector<std::string> thermal_port_ids{"thermal"};
            if (thermal.contains("thermal_ports")) {
                const Json& ports = thermal.at("thermal_ports");
                require_array(
                    ports, context + ".thermal_capacitance.thermal_ports");
                thermal_port_ids.clear();
                thermal_port_ids.reserve(ports.size());
                for (std::size_t port_index = 0U;
                     port_index < ports.size(); ++port_index) {
                    if (!ports[port_index].is_string() ||
                        ports[port_index].get_ref<const std::string&>().empty()) {
                        fail(context + ".thermal_capacitance.thermal_ports[" +
                             std::to_string(port_index) +
                             "] must be a non-empty string");
                    }
                    const std::string port_id =
                        ports[port_index].get<std::string>();
                    validate_id(
                        port_id,
                        context + ".thermal_capacitance.thermal_ports");
                    thermal_port_ids.push_back(port_id);
                }
            }
            devices::ThermalCapacitanceParameters parameters{
                .heat_capacity_j_k = require_number(
                    thermal, "heat_capacity_j_k",
                    context + ".thermal_capacitance"),
                .minimum_temperature_k = require_number(
                    thermal, "minimum_temperature_k",
                    context + ".thermal_capacitance"),
                .maximum_temperature_k = require_number(
                    thermal, "maximum_temperature_k",
                    context + ".thermal_capacitance"),
                .nominal_temperature_k = require_number(
                    thermal, "nominal_temperature_k",
                    context + ".thermal_capacitance"),
                .thermal_port_ids = std::move(thermal_port_ids),
            };
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_thermal_capacitance_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        if (type == "check_valve_v1") {
            const std::string flow_id =
                require_string(device, "flow_path", context);
            if (!flow_indices.contains(flow_id)) {
                fail(context + " references an unknown flow path: " + flow_id);
            }
            const Json& valve = require_field(device, "valve", context);
            require_only_fields(
                valve,
                {"open_loss_coefficient",
                 "closed_leakage_relative_flow_coefficient",
                 "opening_differential_pressure_pa",
                 "closing_differential_pressure_pa",
                 "closure_reverse_velocity_m_s",
                 "water_hammer_wave_speed_m_s",
                 "water_hammer_decay_time_s",
                 "maximum_water_hammer_pressure_pa"},
                context + ".valve");
            const std::size_t flow_index = flow_indices.at(flow_id);
            const solver::FlowConnection connection =
                compiled.network.flows[flow_index].connection;
            devices::CheckValveParameters parameters{
                .flow_index = flow_index,
                .from_node = connection.from_node,
                .to_node = connection.to_node,
                .open_loss_coefficient = require_number(
                    valve, "open_loss_coefficient", context + ".valve"),
                .closed_leakage_relative_flow_coefficient = require_number(
                    valve,
                    "closed_leakage_relative_flow_coefficient",
                    context + ".valve"),
                .opening_differential_pressure_pa = require_number(
                    valve,
                    "opening_differential_pressure_pa",
                    context + ".valve"),
                .closing_differential_pressure_pa = require_number(
                    valve,
                    "closing_differential_pressure_pa",
                    context + ".valve"),
                .flow_area_m2 =
                    compiled.network.flows[flow_index].geometry.area_m2,
                .closure_reverse_velocity_m_s =
                    valve.contains("closure_reverse_velocity_m_s")
                    ? require_number(
                          valve, "closure_reverse_velocity_m_s",
                          context + ".valve")
                    : 0.0,
                .water_hammer_wave_speed_m_s =
                    valve.contains("water_hammer_wave_speed_m_s")
                    ? require_number(
                          valve, "water_hammer_wave_speed_m_s",
                          context + ".valve")
                    : 0.0,
                .water_hammer_decay_time_s =
                    valve.contains("water_hammer_decay_time_s")
                    ? require_number(
                          valve, "water_hammer_decay_time_s",
                          context + ".valve")
                    : 0.0,
                .maximum_water_hammer_pressure_pa =
                    valve.contains("maximum_water_hammer_pressure_pa")
                    ? require_number(
                          valve, "maximum_water_hammer_pressure_pa",
                          context + ".valve")
                    : 0.0,
                .phase_property_backend =
                    compiled.network.node_phase_property_backends[
                        connection.from_node],
            };
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_check_valve_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
            compiled.device_ids.push_back(id);
            continue;
        }
        const std::string flow_id = require_string(device, "flow_path", context);
        if (!flow_indices.contains(flow_id)) {
            fail(context + " references an unknown flow path: " + flow_id);
        }

        const Json& actuator = require_field(device, "actuator", context);
        require_only_fields(
            actuator,
            {"time_constant_s", "maximum_opening_rate_per_s", "minimum_opening",
             "maximum_opening"},
            context + ".actuator");
        const Json& valve = require_field(device, "valve", context);
        require_only_fields(
            valve,
            {"characteristic", "full_open_loss_coefficient",
             "leakage_relative_flow_coefficient", "rangeability", "table"},
            context + ".valve");
        const std::string characteristic =
            require_string(valve, "characteristic", context + ".valve");
        physics::RegulatingValveCharacteristic characteristic_kind;
        if (characteristic == "linear") {
            characteristic_kind = physics::RegulatingValveCharacteristic::linear;
            if (valve.contains("rangeability") || valve.contains("table")) {
                fail(context +
                     ".valve linear characteristic may not define rangeability or table");
            }
        } else if (characteristic == "equal_percentage") {
            characteristic_kind =
                physics::RegulatingValveCharacteristic::equal_percentage;
            if (valve.contains("table")) {
                fail(context +
                     ".valve equal_percentage characteristic may not define table");
            }
        } else if (characteristic == "tabulated") {
            characteristic_kind = physics::RegulatingValveCharacteristic::tabulated;
            if (valve.contains("rangeability")) {
                fail(context +
                     ".valve tabulated characteristic may not define rangeability");
            }
        } else {
            fail(context + ".valve has an unsupported characteristic: " +
                 characteristic);
        }

        std::vector<physics::RegulatingValvePoint> table;
        if (characteristic_kind ==
            physics::RegulatingValveCharacteristic::tabulated) {
            const Json& points = require_field(valve, "table", context + ".valve");
            require_array(points, context + ".valve.table");
            table.reserve(points.size());
            for (std::size_t point = 0; point < points.size(); ++point) {
                const std::string point_context = context + ".valve.table[" +
                    std::to_string(point) + "]";
                require_only_fields(
                    points[point], {"opening", "relative_flow_coefficient"},
                    point_context);
                table.push_back({
                    .opening = require_number(points[point], "opening", point_context),
                    .relative_flow_coefficient = require_number(
                        points[point], "relative_flow_coefficient", point_context),
                });
            }
        }
        devices::ActuatedValveParameters parameters{
            .flow_index = flow_indices.at(flow_id),
            .actuator_time_constant_s = require_number(
                actuator, "time_constant_s", context + ".actuator"),
            .maximum_opening_rate_per_s = require_number(
                actuator, "maximum_opening_rate_per_s", context + ".actuator"),
            .minimum_opening = require_number(
                actuator, "minimum_opening", context + ".actuator"),
            .maximum_opening = require_number(
                actuator, "maximum_opening", context + ".actuator"),
            .characteristic = characteristic_kind,
            .full_open_loss_coefficient = require_number(
                valve, "full_open_loss_coefficient", context + ".valve"),
            .leakage_relative_flow_coefficient = require_number(
                valve, "leakage_relative_flow_coefficient", context + ".valve"),
            .rangeability = characteristic_kind ==
                    physics::RegulatingValveCharacteristic::equal_percentage
                ? require_number(valve, "rangeability", context + ".valve")
                : 1.0,
            .table = std::move(table),
        };
        try {
            compiled.network.equation_blocks.push_back(
                devices::make_actuated_valve_equation_block(std::move(parameters)));
        } catch (const std::exception& error) {
            fail(context + " parameters are invalid: " + error.what());
        }
        compiled.device_ids.push_back(id);
    }

    compiled.fluid_systems.reserve(fluid_systems.systems.size());
    compiled.property_backends.reserve(fluid_systems.systems.size());
    compiled.phase_property_backends.reserve(fluid_systems.systems.size());
    for (const ResolvedFluidSystem& system : fluid_systems.systems) {
        compiled.fluid_systems.push_back(system.definition);
        compiled.property_backends.push_back(system.property_backend);
        compiled.phase_property_backends.push_back(
            system.phase_property_backend);
    }
    compiled.network.equation_block_parallel_evaluation_safe =
        std::ranges::all_of(
            compiled.property_backends,
            [](const auto& backend) {
                return backend == nullptr ||
                    backend->supports_concurrent_evaluation();
            }) &&
        std::ranges::all_of(
            compiled.phase_property_backends,
            [](const auto& backend) {
                return backend == nullptr ||
                    backend->supports_concurrent_evaluation();
            });
    compiled.device_fluid_system_ids.reserve(
        device_documents.size() + connection_documents.size());
    for (std::size_t index = 0U; index < device_documents.size(); ++index) {
        const Json& device = device_documents[index];
        const std::string id = require_string(
            device, "id",
            "model.devices[" + std::to_string(index) + "]");
        const std::string type = require_string(
            device, "type",
            "model.devices[" + std::to_string(index) + "]");
        if (type == "actuated_regulating_valve_v1" ||
            type == "check_valve_v1") {
            const std::string flow_id = require_string(
                device, "flow_path",
                "model.devices[" + std::to_string(index) + "]");
            component_fluid_system_ids.emplace(
                id, compiled.flow_fluid_system_ids.at(flow_indices.at(flow_id)));
        }
        const auto fluid_system = component_fluid_system_ids.find(id);
        compiled.device_fluid_system_ids.push_back(
            fluid_system == component_fluid_system_ids.end()
                ? std::string{}
                : fluid_system->second);
    }

    std::vector<std::size_t> physical_device_value_offsets;
    physical_device_value_offsets.reserve(device_documents.size());
    std::size_t next_physical_device_value = 0U;
    for (const auto& definition : compiled.network.equation_blocks) {
        physical_device_value_offsets.push_back(next_physical_device_value);
        next_physical_device_value += definition->descriptor().variables.size();
    }
    std::unordered_map<std::string, std::size_t> connection_indices;
    std::unordered_set<std::string> connected_ports;
    const auto physical_port_allows_multiple_connections = [](
        const solver::EquationBlockDescriptor& descriptor,
        const std::string_view port_id) {
        const ModelComponentDescription* component_description =
            find_model_component_description(descriptor.type_id);
        return component_description != nullptr &&
            std::ranges::any_of(
                component_description->ports,
                [&](const ComponentPortDescription& description) {
                    return description.id == port_id &&
                        description.cardinality ==
                            ComponentPortCardinality::one_to_many;
                });
    };
    std::unordered_map<std::string, std::string>
        external_air_removal_by_condenser;
    for (std::size_t index = 0U; index < connection_documents.size(); ++index) {
        const Json& source = connection_documents[index];
        const std::string type = require_string(
            source, "type", "model.connections[" + std::to_string(index) + "]");
        if (type != "steam_jet_air_ejector_v1" &&
            type != "liquid_ring_vacuum_pump_v1") {
            continue;
        }
        const std::string context =
            "model.connections[" + std::to_string(index) + "]";
        const Json& suction = require_field(source, "suction", context);
        require_only_fields(suction, {"device", "port"}, context + ".suction");
        const std::string condenser_id =
            require_string(suction, "device", context + ".suction");
        if (require_string(suction, "port", context + ".suction") !=
            "noncondensable_gas_out") {
            fail(context +
                 ".suction.port must be noncondensable_gas_out");
        }
        if (type == "steam_jet_air_ejector_v1") {
            const Json& condensate_return =
                require_field(source, "condensate_return", context);
            require_only_fields(
                condensate_return, {"device", "port"},
                context + ".condensate_return");
            if (require_string(
                    condensate_return, "device",
                    context + ".condensate_return") != condenser_id ||
                require_string(
                    condensate_return, "port",
                    context + ".condensate_return") !=
                    "air_ejector_condensate_in") {
                fail(context +
                     ".condensate_return must reference the suction "
                     "condenser air_ejector_condensate_in port");
            }
        }
        const std::string device_id = require_string(source, "id", context);
        if (!external_air_removal_by_condenser
                 .emplace(condenser_id, device_id).second) {
            fail("only one air-removal device may connect to condenser " +
                 condenser_id);
        }
    }
    compiled.connection_fluid_system_ids.reserve(connection_documents.size());
    std::size_t next_connection_device_value = next_physical_device_value;
    for (std::size_t index = 0U; index < connection_documents.size(); ++index) {
        const Json& connection = connection_documents[index];
        const std::string context =
            "model.connections[" + std::to_string(index) + "]";
        const std::string type = require_string(connection, "type", context);
        std::string connection_fluid_system_id;
        if (type == "ideal_shaft_connection_v1") {
            require_only_fields(
                connection,
                {"id", "type", "from", "to", "maximum_torque_nm",
                 "nominal_speed_rpm", "nominal_speed_rad_s"},
                context);
        } else if (type == "two_phase_flow_connection_v1") {
            require_only_fields(
                connection,
                {"id", "type", "fluid_system", "from", "to", "length_m",
                 "hydraulic_diameter_m", "area_m2", "roughness_m",
                 "local_loss_coefficient", "local_loss_direction",
                 "local_loss_source", "design_mass_flux_kg_m2_s",
                 "regulating_valve", "inlet_vapor_pickup_fraction"},
                context);
        } else if (type ==
                   "single_phase_compressible_flow_connection_v1") {
            require_only_fields(
                connection,
                {"id", "type", "fluid_system", "from", "to",
                 "flow_inertia_pa_s2_kg", "linear_resistance_pa_s_kg",
                 "upwind_smoothing_mass_flow_kg_s",
                 "maximum_mass_flow_kg_s", "valve_flow_area_m2", "regulating_valve"},
                context);
        } else if (type == "finite_thermal_connection_v1") {
            require_only_fields(
                connection,
                {"id", "type", "from", "to", "conductance_w_k",
                 "maximum_heat_flow_w", "vessel_contact"},
                context);
        } else if (type == "steam_turbine_stage_group_v1") {
            require_only_fields(
                connection,
                {"id", "type", "inlet", "outlet", "shaft",
                 "design_inlet_pressure_pa", "design_outlet_pressure_pa",
                 "design_inlet_temperature_k", "design_mass_flow_kg_s",
                 "isentropic_efficiency", "mechanical_efficiency", "efficiency_model", "efficiency_map", "wetness_correction",
                 "inlet_wet_steam_alarm_quality",
                 "inlet_wet_steam_trip_quality",
                 "minimum_exhaust_quality",
                 "wetness_efficiency_loss_coefficient",
                 "maximum_mass_flow_kg_s", "maximum_torque_nm",
                 "nominal_speed_rpm", "nominal_speed_rad_s"},
                context);
        } else if (type == "moisture_separator_reheater_v1") {
            require_only_fields(
                connection,
                {"id", "type", "wet_steam_in", "reheated_steam_out",
                 "separator_drain_out", "heating_steam_in",
                 "heating_drain_out", "design_main_steam_mass_flow_kg_s",
                 "design_main_steam_pressure_drop_pa",
                 "design_wet_steam_temperature_k", "separation_efficiency",
                 "design_heating_steam_mass_flow_kg_s",
                 "design_heating_steam_pressure_drop_pa",
                 "design_heating_steam_temperature_k",
                 "reheat_effectiveness", "minimum_wet_steam_inlet_quality",
                 "minimum_reheated_steam_quality",
                 "maximum_main_steam_mass_flow_kg_s",
                 "maximum_heating_steam_mass_flow_kg_s",
                 "maximum_reheated_steam_temperature_k"},
                context);
        } else if (type == "closed_feedwater_heater_v1") {
            require_only_fields(
                connection,
                {"id", "type", "extraction_steam_in", "drain_out",
                 "feedwater_in", "feedwater_out",
                 "design_extraction_steam_mass_flow_kg_s",
                 "design_feedwater_mass_flow_kg_s",
                 "design_steam_side_pressure_drop_pa",
                 "design_feedwater_pressure_drop_pa",
                 "design_extraction_steam_temperature_k",
                 "condensation_effectiveness", "drain_subcooling_k",
                 "minimum_extraction_steam_quality",
                 "maximum_drain_vapor_mass_fraction",
                 "minimum_feedwater_liquid_mass_fraction",
                 "minimum_terminal_temperature_difference_k",
                 "maximum_feedwater_outlet_temperature_k",
                 "maximum_extraction_steam_mass_flow_kg_s",
                 "maximum_feedwater_mass_flow_kg_s", "model_variant",
                 "shell_total_volume_m3", "shell_cross_section_area_m2",
                 "minimum_drain_level_m", "maximum_drain_level_m",
                 "nominal_drain_level_m", "minimum_shell_pressure_pa",
                 "maximum_shell_pressure_pa", "nominal_shell_pressure_pa",
                 "design_drain_mass_flow_kg_s",
                 "design_drain_pressure_drop_pa",
                 "maximum_drain_mass_flow_kg_s",
                 "default_drain_valve_opening"},
                context);
        } else if (type == "centrifugal_pump_v1") {
            require_only_fields(
                connection,
                {"id", "type", "inlet", "outlet", "shaft",
                 "characteristic", "hydraulic_efficiency",
                 "minimum_liquid_mass_fraction", "maximum_mass_flow_kg_s",
                 "maximum_torque_nm", "nominal_speed_rpm",
                 "nominal_speed_rad_s", "design_required_npsh_m",
                 "minimum_cavitation_head_factor", "npsh_reference_volume_flow_m3_s", "npsh_reference_speed_rpm"},
                context);
        } else if (type == "compressible_gas_compressor_v1" ||
                   type == "compressible_gas_turbine_v1") {
            require_only_fields(
                connection,
                {"id", "type", "fluid_system", "inlet", "outlet",
                 "shaft", "performance_map", "reference_state",
                 "mechanical_efficiency", "maximum_mass_flow_kg_s",
                 "maximum_torque_nm"},
                context);
        } else if (type == "once_through_steam_generator_v1") {
            require_only_fields(
                connection,
                {"id", "type", "primary_in", "primary_out",
                 "feedwater_in", "steam_out", "segment_count",
                 "flow_arrangement", "primary_side_conductance_w_k",
                 "secondary_side_conductance_w_k",
                 "tube_wall_heat_capacity_j_k",
                 "secondary_heated_volume_m3", "secondary_flow_length_m",
                 "secondary_hydraulic_diameter_m", "secondary_flow_area_m2",
                 "secondary_absolute_roughness_m",
                 "secondary_local_loss_coefficient",
                 "secondary_flow_inertia_pa_s2_kg",
                 "design_primary_mass_flow_kg_s",
                 "design_secondary_mass_flow_kg_s",
                 "design_primary_pressure_drop_pa",
                 "maximum_primary_mass_flow_kg_s",
                 "maximum_secondary_mass_flow_kg_s",
                 "minimum_external_liquid_mass_fraction",
                 "minimum_secondary_pressure_pa",
                 "maximum_secondary_pressure_pa",
                 "minimum_secondary_enthalpy_j_kg",
                 "maximum_secondary_enthalpy_j_kg",
                 "minimum_wall_temperature_k",
                 "maximum_wall_temperature_k",
                 "nominal_wall_temperature_k",
                 "secondary_boiling_correlation", "heat_transfer_geometry"},
                context);
        } else if (type == "two_stream_heat_exchanger_v1" ||
                   type == "drain_cooler_v1") {
            require_only_fields(
                connection,
                {"id", "type", "hot_inlet", "hot_outlet", "cold_inlet",
                 "cold_outlet", "segment_count", "flow_arrangement",
                 "hot_side_conductance_w_k", "cold_side_conductance_w_k",
                 "wall_heat_capacity_j_k", "hot_design_mass_flow_kg_s",
                 "cold_design_mass_flow_kg_s",
                 "hot_design_pressure_drop_pa",
                 "cold_design_pressure_drop_pa",
                 "maximum_hot_mass_flow_kg_s",
                 "maximum_cold_mass_flow_kg_s",
                 "minimum_liquid_mass_fraction",
                 "minimum_wall_temperature_k",
                 "maximum_wall_temperature_k",
                 "nominal_wall_temperature_k",
                 "hot_side_correlation", "cold_side_correlation",
                 "heat_transfer_geometry"},
                context);
        } else if (type == "multi_medium_recuperator_v1" ||
                   type == "multi_medium_heat_exchanger_v1") {
            require_only_fields(
                connection,
                {"id", "type", "hot_fluid_system", "cold_fluid_system",
                 "hot_inlet", "hot_outlet", "cold_inlet", "cold_outlet",
                 "segment_count", "flow_arrangement",
                 "hot_side_conductance_w_k", "cold_side_conductance_w_k",
                 "wall_heat_capacity_j_k", "hot_design_mass_flow_kg_s",
                 "cold_design_mass_flow_kg_s",
                 "hot_design_pressure_drop_pa",
                 "cold_design_pressure_drop_pa",
                 "maximum_hot_mass_flow_kg_s",
                 "maximum_cold_mass_flow_kg_s",
                 "minimum_wall_temperature_k",
                 "maximum_wall_temperature_k",
                 "nominal_wall_temperature_k",
                 "hot_side_correlation", "cold_side_correlation",
                 "heat_transfer_geometry"},
                context);
        } else if (type == "shell_and_tube_surface_condenser_v1") {
            require_only_fields(
                connection,
                {"id", "type", "exhaust_steam_in", "condensate_out",
                 "cooling_water_in", "cooling_water_out", "tube_pass_count",
                 "segments_per_pass", "steam_side_conductance_w_k",
                 "cooling_water_side_conductance_w_k",
                 "tube_wall_heat_capacity_j_k", "shell_volume_m3",
                 "hotwell_cross_section_area_m2", "minimum_hotwell_level_m",
                 "maximum_hotwell_level_m", "nominal_hotwell_level_m",
                 "design_steam_mass_flow_kg_s",
                 "design_condensate_mass_flow_kg_s",
                 "design_cooling_water_mass_flow_kg_s",
                 "design_steam_pressure_drop_pa",
                 "design_condensate_pressure_drop_pa",
                 "design_cooling_water_pressure_drop_pa",
                 "maximum_steam_mass_flow_kg_s",
                 "maximum_condensate_mass_flow_kg_s",
                 "maximum_cooling_water_mass_flow_kg_s",
                 "minimum_inlet_vapor_mass_fraction",
                 "minimum_liquid_mass_fraction", "minimum_shell_pressure_pa",
                 "maximum_shell_pressure_pa", "minimum_wall_temperature_k",
                 "maximum_wall_temperature_k", "nominal_wall_temperature_k",
                 "steam_side_correlation",
                 "cooling_water_side_correlation",
                 "heat_transfer_geometry", "noncondensable_gas"},
                context);
        } else if (type == "steam_jet_air_ejector_v1") {
            require_only_fields(
                connection,
                {"id", "type", "suction", "motive_steam_in",
                 "condensate_return", "performance",
                 "rated_motive_steam_mass_flow_kg_s",
                 "reference_motive_steam_pressure_pa",
                 "motive_steam_pressure_exponent",
                 "minimum_motive_steam_capacity_multiplier",
                 "maximum_motive_steam_capacity_multiplier"},
                context);
        } else if (type == "liquid_ring_vacuum_pump_v1") {
            require_only_fields(
                connection,
                {"id", "type", "suction", "performance",
                 "rated_electrical_power_w",
                 "minimum_running_power_fraction",
                 "rated_seal_water_mass_flow_kg_s"},
                context);
        } else if (type ==
                   "pwr_u_tube_natural_circulation_steam_generator_v1") {
            require_only_fields(
                connection,
                {"id", "type", "primary_in", "primary_out",
                 "feedwater_in", "steam_out", "blowdown_out",
                 "primary_segment_count", "secondary_riser_segment_count",
                 "primary_side_conductance_w_k",
                 "secondary_side_conductance_w_k",
                 "tube_wall_heat_capacity_j_k", "steam_space_volume_m3",
                 "riser_volume_m3", "level_reference_area_m2",
                 "minimum_true_level_m", "maximum_true_level_m",
                 "nominal_true_level_m",
                 "indicated_level_swell_coefficient", "circulation_height_m",
                 "circulation_absolute_roughness_m",
                 "downcomer_flow_length_m",
                 "downcomer_hydraulic_diameter_m",
                 "downcomer_flow_area_m2",
                 "downcomer_volume_m3",
                 "downcomer_local_loss_coefficient",
                 "lower_plenum_flow_area_m2",
                 "lower_plenum_local_loss_coefficient",
                 "riser_flow_length_m",
                 "riser_hydraulic_diameter_m",
                 "riser_flow_area_m2",
                 "riser_local_loss_coefficient",
                 "circulation_inertia_pa_s2_kg",
                 "void_fraction_relaxation_s", "riser_slip_ratio",
                 "secondary_preheater_conductance_fraction",
                 "preheater_residence_time_s",
                  "separator_liquid_removal_efficiency",
                  "separator_liquid_residence_time_s",
                  "separator_carryover_response_time_s",
                  "separator_pressure_equalization_time_s",
                 "design_primary_mass_flow_kg_s",
                 "design_feedwater_mass_flow_kg_s",
                 "design_steam_mass_flow_kg_s",
                 "design_blowdown_mass_flow_kg_s",
                 "design_circulation_mass_flow_kg_s",
                 "design_primary_pressure_drop_pa",
                 "design_feedwater_pressure_drop_pa",
                 "design_steam_pressure_drop_pa",
                 "design_circulation_pressure_drop_pa",
                 "maximum_primary_mass_flow_kg_s",
                 "maximum_feedwater_mass_flow_kg_s",
                 "maximum_steam_mass_flow_kg_s",
                 "maximum_blowdown_mass_flow_kg_s",
                 "maximum_circulation_mass_flow_kg_s",
                 "minimum_external_liquid_mass_fraction",
                 "minimum_steam_vapor_mass_fraction",
                 "minimum_secondary_pressure_pa",
                 "maximum_secondary_pressure_pa",
                 "minimum_riser_void_fraction",
                 "maximum_riser_void_fraction",
                 "minimum_wall_temperature_k", "maximum_wall_temperature_k",
                 "nominal_wall_temperature_k", "boiling_side_correlation",
                 "heat_transfer_geometry"},
                context);
        } else {
            fail(context + " has an unsupported connection type: " + type);
        }
        const std::string id = require_string(connection, "id", context);
        validate_id(id, context);
        if (device_indices.contains(id) ||
            !connection_indices.emplace(
                id, compiled.network.equation_blocks.size()).second) {
            fail("duplicate device or connection id: " + id);
        }

        const auto resolve_shaft_endpoint = [&] (
            const Json& endpoint, const std::string& endpoint_context) {
            require_only_fields(endpoint, {"device", "port"}, endpoint_context);
            const std::string device_id =
                require_string(endpoint, "device", endpoint_context);
            const std::string port_id =
                require_string(endpoint, "port", endpoint_context);
            if (!device_indices.contains(device_id)) {
                fail(endpoint_context + " references an unknown device: " +
                     device_id);
            }
            const std::size_t block = device_indices.at(device_id);
            const solver::EquationBlockDescriptor& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const auto port = std::ranges::find_if(
                descriptor.ports,
                [&](const solver::EquationBlockPortDefinition& definition) {
                    return definition.id == port_id;
                });
            if (port == descriptor.ports.end()) {
                fail(endpoint_context + " references an unknown physical port: " +
                     port_id);
            }
            if (port->kind != solver::PhysicalPortKind::shaft ||
                port->across_variable_indices.size() != 1U ||
                port->through_equation_indices.size() != 1U) {
                fail(endpoint_context + " is not a scalar shaft port");
            }
            if (!connected_ports.insert(device_id + "\n" + port_id).second) {
                fail(endpoint_context + " connects a physical port more than once");
            }
            return std::array<std::size_t, 3>{
                block,
                physical_device_value_offsets[block] +
                    port->across_variable_indices.front(),
                physical_device_value_offsets[block] +
                    port->through_equation_indices.front(),
            };
        };

        const auto require_supported_vessel_connection = [&](std::size_t block, const std::string& endpoint_context) {
            const auto* volume = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                compiled.network.equation_blocks[block].get());
            if ((volume && volume->parameters().vessel_geometry) ||
                dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(compiled.network.equation_blocks[block].get())) {
                fail(endpoint_context + " open vessel nozzles currently require two_phase_flow_connection_v1; "
                     "this equipment endpoint does not evaluate nozzle phase and hydrostatic pressure");
            }
        };
        const auto resolve_compressible_endpoint = [&] (
            const Json& endpoint, const std::string& endpoint_context) {
            require_only_fields(
                endpoint, {"device", "port"}, endpoint_context);
            const std::string device_id =
                require_string(endpoint, "device", endpoint_context);
            const std::string port_id =
                require_string(endpoint, "port", endpoint_context);
            if (!device_indices.contains(device_id)) {
                fail(endpoint_context + " references an unknown device: " +
                     device_id);
            }
            const std::size_t block = device_indices.at(device_id);
            const solver::EquationBlockDescriptor& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const auto port = std::ranges::find_if(
                descriptor.ports,
                [&](const solver::EquationBlockPortDefinition& definition) {
                    return definition.id == port_id;
                });
            if (port == descriptor.ports.end()) {
                fail(endpoint_context +
                     " references an unknown physical port: " + port_id);
            }
            if (!connected_ports.insert(device_id + "\n" + port_id).second) {
                fail(endpoint_context +
                     " connects a physical port more than once");
            }
            const auto fluid_system = component_fluid_system_ids.find(device_id);
            if (fluid_system == component_fluid_system_ids.end()) {
                fail(endpoint_context + " has no assigned fluid system");
            }
            const ResolvedFluidSystem& system = require_fluid_system_any(
                fluid_systems, fluid_system->second,
                endpoint_context + ".fluid_system");
            devices::SinglePhaseCompressibleFluidEndpoint result{
                .component_id = device_id,
                .port_id = port_id,
                .fluid_system_id = fluid_system->second,
                .elevation_m = port->elevation_m,
                .fluid_medium = port->fluid_medium,
                .fluid_phase_capability = port->fluid_phase_capability,
                .property_backend = system.property_backend,
            };
            if (port->kind == solver::PhysicalPortKind::
                    single_phase_compressible_fluid &&
                port->across_variable_indices.size() == 2U &&
                port->through_equation_indices.size() == 2U) {
                for (std::size_t coordinate = 0U; coordinate < 2U; ++coordinate) {
                    result.device_value_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->across_variable_indices[coordinate];
                    result.device_equation_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->through_equation_indices[coordinate];
                }
                return result;
            }
            if (port->kind == solver::PhysicalPortKind::two_phase_fluid &&
                port->fluid_medium == solver::FluidMedium::water_steam &&
                solver::fluid_phase_is_supported(
                    port->fluid_phase_capability,
                    solver::FluidPhaseCapability::liquid) &&
                port->across_variable_indices.size() == 4U &&
                port->through_equation_indices.size() == 4U) {
                // A subcooled-water port already stores the exact p-h state
                // required by the generic heat-exchanger kernel.  Map its
                // pressure/liquid-enthalpy coordinates and liquid mass/energy
                // rows directly; no duplicate adapter state or equations are
                // introduced.
                result.device_value_indices = {
                    physical_device_value_offsets[block] +
                        port->across_variable_indices[0U],
                    physical_device_value_offsets[block] +
                        port->across_variable_indices[3U],
                };
                result.device_equation_indices = {
                    physical_device_value_offsets[block] +
                        port->through_equation_indices[1U],
                    physical_device_value_offsets[block] +
                        port->through_equation_indices[3U],
                };
                result.liquid_two_phase_adapter = true;
                result.companion_device_equation_indices = {
                    physical_device_value_offsets[block] +
                        port->through_equation_indices[0U],
                    physical_device_value_offsets[block] +
                        port->through_equation_indices[2U],
                };
                result.fluid_phase_capability =
                    solver::FluidPhaseCapability::liquid;
                return result;
            }
            fail(endpoint_context +
                 " is neither a two-coordinate compressible-fluid port nor "
                 "a liquid-capable four-coordinate water/steam port");
        };
        const auto resolve_phase_fluid_endpoint = [&] (
            const Json& endpoint,
            const std::string& endpoint_context,
            const solver::FluidPhaseCapability required_phase) {
            devices::TwoPhaseFluidEndpoint result;
            if (endpoint.contains("pipe_segment")) {
                require_only_fields(endpoint, {"pipe_segment"}, endpoint_context);
                const std::string node_id =
                    require_string(endpoint, "pipe_segment", endpoint_context);
                if (!node_indices.contains(node_id)) {
                    fail(endpoint_context + " references an unknown pipe segment: " +
                         node_id);
                }
                result.kind =
                    devices::TwoPhaseFluidEndpointKind::network_node;
                result.component_id = node_id;
                result.node_index = node_indices.at(node_id);
                result.fluid_system_id =
                    compiled.node_fluid_system_ids[result.node_index];
                const auto& system = require_fluid_system(
                    fluid_systems, result.fluid_system_id,
                    endpoint_context, solver::FluidMedium::water_steam);
                result.phase_property_backend = system.phase_property_backend;
                result.property_backend = system.property_backend;
                result.elevation_m =
                    compiled.network.nodes[result.node_index].elevation_m;
                result.fluid_medium = solver::FluidMedium::water_steam;
                result.fluid_phase_capability =
                    solver::FluidPhaseCapability::liquid_vapor;
                return result;
            }
            require_only_fields(endpoint, {"device", "port"}, endpoint_context);
            const std::string device_id =
                require_string(endpoint, "device", endpoint_context);
            const std::string port_id =
                require_string(endpoint, "port", endpoint_context);
            if (!device_indices.contains(device_id)) {
                fail(endpoint_context + " references an unknown device: " +
                     device_id);
            }
            const std::size_t block = device_indices.at(device_id);
            const solver::EquationBlockDescriptor& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const auto port = std::ranges::find_if(
                descriptor.ports,
                [&](const solver::EquationBlockPortDefinition& definition) {
                    return definition.id == port_id;
                });
            if (port == descriptor.ports.end() ||
                port->kind != solver::PhysicalPortKind::two_phase_fluid ||
                port->across_variable_indices.size() != 4U ||
                port->through_equation_indices.size() != 4U ||
                port->fluid_medium != solver::FluidMedium::water_steam ||
                !solver::fluid_phase_is_supported(
                    port->fluid_phase_capability,
                    required_phase)) {
                fail(endpoint_context +
                     " is not a water/steam phase-compatible fluid port");
            }
            require_supported_vessel_connection(block, endpoint_context);
            if (!connected_ports.insert(device_id + "\n" + port_id).second &&
                !physical_port_allows_multiple_connections(
                    descriptor, port_id)) {
                fail(endpoint_context +
                     " connects a physical port more than once");
            }
            result.kind = devices::TwoPhaseFluidEndpointKind::equation_block;
            result.component_id = device_id;
            result.port_id = port_id;
            const auto fluid_system = component_fluid_system_ids.find(device_id);
            if (fluid_system == component_fluid_system_ids.end()) {
                fail(endpoint_context +
                     " has no assigned water/steam fluid system");
            }
            result.fluid_system_id = fluid_system->second;
            const auto& system = require_fluid_system(
                fluid_systems, result.fluid_system_id, endpoint_context,
                solver::FluidMedium::water_steam);
            result.phase_property_backend = system.phase_property_backend;
            result.property_backend = system.property_backend;
            result.elevation_m = port->elevation_m;
            result.fluid_medium = port->fluid_medium;
            result.fluid_phase_capability = port->fluid_phase_capability;
            for (std::size_t coordinate = 0U; coordinate < 4U; ++coordinate) {
                result.device_value_indices[coordinate] =
                    physical_device_value_offsets[block] +
                    port->across_variable_indices[coordinate];
                result.device_equation_indices[coordinate] =
                    physical_device_value_offsets[block] +
                    port->through_equation_indices[coordinate];
            }
            return result;
        };
        if (type == "ideal_shaft_connection_v1") {
            const auto from = resolve_shaft_endpoint(
                require_field(connection, "from", context), context + ".from");
            const auto to = resolve_shaft_endpoint(
                require_field(connection, "to", context), context + ".to");
            if (from[0] == to[0]) {
                fail(context + " may not connect two ports of the same device");
            }
            devices::IdealShaftConnectionParameters parameters{
                .from_device_id = require_string(
                    require_field(connection, "from", context),
                    "device", context + ".from"),
                .from_port_id = require_string(
                    require_field(connection, "from", context),
                    "port", context + ".from"),
                .to_device_id = require_string(
                    require_field(connection, "to", context),
                    "device", context + ".to"),
                .to_port_id = require_string(
                    require_field(connection, "to", context),
                    "port", context + ".to"),
                .from_speed_device_value = from[1],
                .from_torque_equation = from[2],
                .to_speed_device_value = to[1],
                .to_torque_equation = to[2],
                .maximum_torque_nm = require_number(
                    connection, "maximum_torque_nm", context),
                .nominal_speed_rad_s =
                    resolve_rotational_speed_rad_s_input(
                        connection, "nominal_speed_rpm",
                        "nominal_speed_rad_s", context),
            };
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_ideal_shaft_connection_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "two_phase_flow_connection_v1") {
            const auto resolve_fluid_endpoint = [&] (
                const Json& endpoint, const std::string& endpoint_context) {
                devices::TwoPhaseFluidEndpoint result;
                if (endpoint.contains("pipe_segment")) {
                    require_only_fields(endpoint, {"pipe_segment"}, endpoint_context);
                    const std::string node_id =
                        require_string(endpoint, "pipe_segment", endpoint_context);
                    if (!node_indices.contains(node_id)) {
                        fail(endpoint_context + " references an unknown pipe segment: " +
                             node_id);
                    }
                    result.kind =
                        devices::TwoPhaseFluidEndpointKind::network_node;
                    result.component_id = node_id;
                    result.node_index = node_indices.at(node_id);
                    result.fluid_system_id =
                        compiled.node_fluid_system_ids[result.node_index];
                    result.phase_property_backend =
                        require_fluid_system(
                            fluid_systems, result.fluid_system_id,
                            endpoint_context,
                            solver::FluidMedium::water_steam)
                            .phase_property_backend;
                    result.elevation_m =
                        compiled.network.nodes[result.node_index].elevation_m;
                    result.fluid_medium = solver::FluidMedium::water_steam;
                    result.fluid_phase_capability =
                        solver::FluidPhaseCapability::liquid_vapor;
                    return result;
                }
                require_only_fields(
                    endpoint, {"device", "port"}, endpoint_context);
                const std::string device_id =
                    require_string(endpoint, "device", endpoint_context);
                const std::string port_id =
                    require_string(endpoint, "port", endpoint_context);
                if (!device_indices.contains(device_id)) {
                    fail(endpoint_context + " references an unknown device: " +
                         device_id);
                }
                const std::size_t block = device_indices.at(device_id);
                const auto& block_definition =
                    compiled.network.equation_blocks[block];
                const solver::EquationBlockDescriptor& descriptor =
                    block_definition->descriptor();
                const auto port = std::ranges::find_if(
                    descriptor.ports,
                    [&](const solver::EquationBlockPortDefinition& definition) {
                        return definition.id == port_id;
                    });
                if (port == descriptor.ports.end() ||
                    port->kind != solver::PhysicalPortKind::two_phase_fluid ||
                    port->across_variable_indices.size() != 4U ||
                    port->through_equation_indices.size() != 4U) {
                    fail(endpoint_context +
                         " is not a four-coordinate two-phase fluid port");
                }
                if (!connected_ports.insert(device_id + "\n" + port_id).second &&
                    !physical_port_allows_multiple_connections(
                        descriptor, port_id)) {
                    fail(endpoint_context +
                         " connects a physical port more than once");
                }
                result.kind =
                    devices::TwoPhaseFluidEndpointKind::equation_block;
                result.component_id = device_id;
                result.port_id = port_id;
                if (const auto* reboiler = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(block_definition.get())) {
                    const auto& side = port_id.starts_with("hot_") ? reboiler->parameters().hot : reboiler->parameters().cold;
                    result.fluid_system_id = side.fluid_system_id;
                }
                const auto fluid_system =
                    component_fluid_system_ids.find(device_id);
                if (result.fluid_system_id.empty() && fluid_system == component_fluid_system_ids.end()) {
                    fail(endpoint_context +
                         " has no assigned water/steam fluid system");
                }
                if (result.fluid_system_id.empty()) result.fluid_system_id = fluid_system->second;
                result.phase_property_backend = require_fluid_system(
                    fluid_systems, result.fluid_system_id, endpoint_context,
                    solver::FluidMedium::water_steam).phase_property_backend;
                result.elevation_m = port->elevation_m;
                result.fluid_medium = port->fluid_medium;
                result.fluid_phase_capability =
                    port->fluid_phase_capability;
                for (std::size_t coordinate = 0U; coordinate < 4U; ++coordinate) {
                    result.device_value_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->across_variable_indices[coordinate];
                    result.device_equation_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->through_equation_indices[coordinate];
                }
                return result;
            };
            require_exact_string(
                connection, "local_loss_direction",
                "bidirectional_symmetric", context);
            static_cast<void>(
                require_string(connection, "local_loss_source", context));
            const auto from = resolve_fluid_endpoint(
                require_field(connection, "from", context), context + ".from");
            const auto to = resolve_fluid_endpoint(
                require_field(connection, "to", context), context + ".to");
            const std::string connection_fluid_system =
                require_component_fluid_system(
                    connection, context, fluid_systems,
                    solver::FluidMedium::water_steam);
            if (from.fluid_system_id != connection_fluid_system ||
                to.fluid_system_id != connection_fluid_system) {
                fail(context +
                     " and both endpoints must reference the same fluid system");
            }
            connection_fluid_system_id = connection_fluid_system;
            const double length = require_number(connection, "length_m", context);
            const double elevation_change = to.elevation_m - from.elevation_m;
            if (length <= 0.0 ||
                std::abs(elevation_change) > length * (1.0 + 1.0e-12)) {
                fail(context +
                     " length_m must cover the endpoint elevation change");
            }
            devices::TwoPhaseFlowConnectionParameters parameters{
                .from = from,
                .to = to,
                .geometry = {
                    .length_m = length,
                    .hydraulic_diameter_m = require_number(
                        connection, "hydraulic_diameter_m", context),
                    .area_m2 = require_number(connection, "area_m2", context),
                    .roughness_m = require_number(
                        connection, "roughness_m", context),
                    .local_loss_coefficient = require_number(
                        connection, "local_loss_coefficient", context),
                    .design_mass_flux_kg_m2_s = require_number(
                        connection, "design_mass_flux_kg_m2_s", context),
                    .axial_gravity_m_s2 =
                        -9.80665 * elevation_change / length,
                },
                .drift_flux = compiled.network.drift_flux,
                .regulating_valve =
                    parse_two_phase_connection_regulating_valve(
                        connection, context),
                .mass_flow_device_value = next_connection_device_value,
            };
            const auto resolve_nozzle = [&](const devices::TwoPhaseFluidEndpoint& endpoint)
                -> std::optional<physics::VesselPortGeometry> {
                if (endpoint.kind != devices::TwoPhaseFluidEndpointKind::equation_block) return std::nullopt;
                const auto* reboiler = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(
                    compiled.network.equation_blocks[device_indices.at(endpoint.component_id)].get());
                if (reboiler) return reboiler->nozzle_geometry(endpoint.port_id);
                const auto* volume = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                    compiled.network.equation_blocks[device_indices.at(endpoint.component_id)].get());
                return volume ? devices::vessel_nozzle_geometry(volume->parameters(), endpoint.port_id) : std::nullopt;
            };
            parameters.from_vessel_port = resolve_nozzle(from);
            parameters.to_vessel_port = resolve_nozzle(to);
            if (connection.contains("inlet_vapor_pickup_fraction")) {
                parameters.inlet_vapor_pickup_fraction = require_number(connection, "inlet_vapor_pickup_fraction", context);
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_two_phase_flow_connection_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type ==
                   "single_phase_compressible_flow_connection_v1") {
            devices::SinglePhaseCompressibleFlowConnectionParameters parameters{
                .from = resolve_compressible_endpoint(
                    require_field(connection, "from", context),
                    context + ".from"),
                .to = resolve_compressible_endpoint(
                    require_field(connection, "to", context),
                    context + ".to"),
                .flow_inertia_pa_s2_kg = require_number(
                    connection, "flow_inertia_pa_s2_kg", context),
                .linear_resistance_pa_s_kg = require_number(
                    connection, "linear_resistance_pa_s_kg", context),
                .upwind_smoothing_mass_flow_kg_s = require_number(
                    connection, "upwind_smoothing_mass_flow_kg_s", context),
                .maximum_mass_flow_kg_s = require_number(
                    connection, "maximum_mass_flow_kg_s", context),
                .valve_flow_area_m2 = connection.contains("valve_flow_area_m2")
                    ? require_number(connection,"valve_flow_area_m2",context) : 0.0,
                .regulating_valve = parse_two_phase_connection_regulating_valve(connection,context),
                .mass_flow_device_value = next_connection_device_value,
            };
            const std::string connection_fluid_system =
                fluid_systems.explicitly_declared
                ? require_string(connection, "fluid_system", context)
                : require_component_fluid_system(
                      connection, context, fluid_systems,
                      solver::FluidMedium::helium_xenon_mixture);
            const ResolvedFluidSystem& connection_system =
                require_fluid_system_any(
                    fluid_systems, connection_fluid_system,
                    context + ".fluid_system");
            if (connection_system.definition.medium !=
                    solver::FluidMedium::helium_xenon_mixture &&
                connection_system.definition.medium !=
                    solver::FluidMedium::carbon_dioxide) {
                fail(context +
                     " requires a helium-xenon or carbon-dioxide fluid system");
            }
            if (parameters.from.fluid_system_id != connection_fluid_system ||
                parameters.to.fluid_system_id != connection_fluid_system) {
                fail(context +
                     " and both endpoints must reference the same fluid system");
            }
            connection_fluid_system_id = connection_fluid_system;
            try {
                compiled.network.equation_blocks.push_back(
                    devices::
                        make_single_phase_compressible_flow_connection_equation_block(
                            std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "compressible_gas_compressor_v1" ||
                   type == "compressible_gas_turbine_v1") {
            const auto inlet = resolve_compressible_endpoint(
                require_field(connection, "inlet", context),
                context + ".inlet");
            const auto outlet = resolve_compressible_endpoint(
                require_field(connection, "outlet", context),
                context + ".outlet");
            const std::string connection_fluid_system =
                fluid_systems.explicitly_declared
                ? require_string(connection, "fluid_system", context)
                : require_component_fluid_system(
                      connection, context, fluid_systems,
                      solver::FluidMedium::helium_xenon_mixture);
            const ResolvedFluidSystem& connection_system =
                require_fluid_system_any(
                    fluid_systems, connection_fluid_system,
                    context + ".fluid_system");
            if (connection_system.definition.medium !=
                    solver::FluidMedium::helium_xenon_mixture &&
                connection_system.definition.medium !=
                    solver::FluidMedium::carbon_dioxide) {
                fail(context +
                     " requires a helium-xenon or carbon-dioxide fluid system");
            }
            if (inlet.fluid_system_id != connection_fluid_system ||
                outlet.fluid_system_id != connection_fluid_system) {
                fail(context +
                     " and both endpoints must reference the same fluid system");
            }
            connection_fluid_system_id = connection_fluid_system;

            const auto shaft = resolve_shaft_endpoint(
                require_field(connection, "shaft", context),
                context + ".shaft");
            const Json& shaft_document =
                require_field(connection, "shaft", context);
            const Json& map =
                require_field(connection, "performance_map", context);
            require_only_fields(
                map,
                {"corrected_speed_ratios", "corrected_mass_flow_ratios",
                 "pressure_ratios", "isentropic_efficiencies"},
                context + ".performance_map");
            const auto number_array = [&](const Json& parent,
                                          const std::string_view name,
                                          const std::string& parent_context) {
                const Json& values = require_field(parent, name, parent_context);
                require_array(values, parent_context + "." + std::string(name));
                std::vector<double> result;
                result.reserve(values.size());
                for (std::size_t value_index = 0U;
                     value_index < values.size(); ++value_index) {
                    if (!values[value_index].is_number()) {
                        fail(parent_context + "." + std::string(name) + "[" +
                             std::to_string(value_index) + "] must be a number");
                    }
                    const double value = values[value_index].get<double>();
                    if (!std::isfinite(value)) {
                        fail(parent_context + "." + std::string(name) + "[" +
                             std::to_string(value_index) + "] must be finite");
                    }
                    result.push_back(value);
                }
                return result;
            };
            const Json& reference =
                require_field(connection, "reference_state", context);
            require_only_fields(
                reference,
                {"inlet_pressure_pa", "inlet_temperature_k",
                 "mass_flow_kg_s", "speed_rpm", "speed_rad_s"},
                context + ".reference_state");
            try {
                const auto make_performance_map = [&]() {
                    return devices::CompressibleRotatingMachinePerformanceMap(
                        number_array(
                            map, "corrected_speed_ratios",
                            context + ".performance_map"),
                        number_array(
                            map, "corrected_mass_flow_ratios",
                            context + ".performance_map"),
                        number_array(
                            map, "pressure_ratios",
                            context + ".performance_map"),
                        number_array(
                            map, "isentropic_efficiencies",
                            context + ".performance_map"));
                };
                const devices::ShaftPowerEndpoint shaft_endpoint{
                    .component_id = require_string(
                        shaft_document, "device", context + ".shaft"),
                    .port_id = require_string(
                        shaft_document, "port", context + ".shaft"),
                    .speed_device_value = shaft[1],
                    .torque_equation = shaft[2],
                };
                const devices::CompressibleRotatingMachineReferenceState
                    reference_state{
                        .inlet_pressure_pa = require_number(
                            reference, "inlet_pressure_pa",
                            context + ".reference_state"),
                        .inlet_temperature_k = require_number(
                            reference, "inlet_temperature_k",
                            context + ".reference_state"),
                        .mass_flow_kg_s = require_number(
                            reference, "mass_flow_kg_s",
                            context + ".reference_state"),
                        .speed_rad_s = resolve_rotational_speed_rad_s_input(
                            reference, "speed_rpm", "speed_rad_s",
                            context + ".reference_state"),
                    };
                const double mechanical_efficiency = require_number(
                    connection, "mechanical_efficiency", context);
                const double maximum_mass_flow_kg_s = require_number(
                    connection, "maximum_mass_flow_kg_s", context);
                const double maximum_torque_nm = require_number(
                    connection, "maximum_torque_nm", context);
                if (type == "compressible_gas_compressor_v1") {
                    compiled.network.equation_blocks.push_back(
                        devices::
                            make_compressible_gas_compressor_equation_block({
                                .inlet = inlet,
                                .outlet = outlet,
                                .shaft = shaft_endpoint,
                                .performance_map = make_performance_map(),
                                .reference_state = reference_state,
                                .mechanical_efficiency = mechanical_efficiency,
                                .maximum_mass_flow_kg_s =
                                    maximum_mass_flow_kg_s,
                                .maximum_torque_nm = maximum_torque_nm,
                                .mass_flow_device_value =
                                    next_connection_device_value,
                                .torque_device_value =
                                    next_connection_device_value + 1U,
                            }));
                } else {
                    compiled.network.equation_blocks.push_back(
                        devices::make_compressible_gas_turbine_equation_block({
                            .inlet = inlet,
                            .outlet = outlet,
                            .shaft = shaft_endpoint,
                            .performance_map = make_performance_map(),
                            .reference_state = reference_state,
                            .mechanical_efficiency = mechanical_efficiency,
                            .maximum_mass_flow_kg_s =
                                maximum_mass_flow_kg_s,
                            .maximum_torque_nm = maximum_torque_nm,
                            .mass_flow_device_value =
                                next_connection_device_value,
                            .torque_device_value =
                                next_connection_device_value + 1U,
                        }));
                }
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "finite_thermal_connection_v1") {
            const auto resolve_thermal_endpoint = [&] (
                const Json& endpoint, const std::string& endpoint_context) {
                require_only_fields(
                    endpoint, {"device", "port"}, endpoint_context);
                const std::string device_id =
                    require_string(endpoint, "device", endpoint_context);
                const std::string port_id =
                    require_string(endpoint, "port", endpoint_context);
                if (!device_indices.contains(device_id)) {
                    fail(endpoint_context + " references an unknown device: " +
                         device_id);
                }
                const std::size_t block = device_indices.at(device_id);
                const auto& block_definition =
                    compiled.network.equation_blocks[block];
                const solver::EquationBlockDescriptor& descriptor =
                    block_definition->descriptor();
                const auto port = std::ranges::find_if(
                    descriptor.ports,
                    [&](const solver::EquationBlockPortDefinition& definition) {
                        return definition.id == port_id;
                    });
                if (port == descriptor.ports.end() ||
                    port->kind != solver::PhysicalPortKind::thermal ||
                    !solver::physical_port_dimensions_are_valid(*port)) {
                    fail(endpoint_context + " is not a supported thermal port");
                }
                if (!connected_ports.insert(device_id + "\n" + port_id).second) {
                    fail(endpoint_context +
                         " connects a physical port more than once");
                }
                devices::ThermalEndpoint result{
                    .component_id = device_id,
                    .port_id = port_id,
                    .temperature_model = port->thermal_across_model,
                    .device_value_count = port->across_variable_indices.size(),
                    .energy_equation_index =
                        physical_device_value_offsets[block] +
                        port->through_equation_indices.front(),
                };
                if (port->through_equation_indices.size() == 2U) {
                    result.secondary_energy_equation_index =
                        physical_device_value_offsets[block] +
                        port->through_equation_indices[1U];
                }
                if (port->thermal_across_model !=
                    solver::ThermalAcrossModel::explicit_temperature) {
                    const auto fluid_system =
                        component_fluid_system_ids.find(device_id);
                    if (fluid_system == component_fluid_system_ids.end()) {
                        fail(endpoint_context +
                             " has no assigned water/steam fluid system");
                    }
                    result.phase_property_backend = require_fluid_system(
                        fluid_systems, fluid_system->second, endpoint_context,
                        solver::FluidMedium::water_steam)
                        .phase_property_backend;
                }
                for (std::size_t coordinate = 0U;
                     coordinate < result.device_value_count; ++coordinate) {
                    result.device_value_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->across_variable_indices[coordinate];
                }
                const auto* control_volume = dynamic_cast<const
                    devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                        block_definition.get());
                if (control_volume != nullptr &&
                    control_volume->parameters().phase_change.enabled &&
                    port->thermal_across_model !=
                        solver::ThermalAcrossModel::explicit_temperature) {
                    devices::ThermalPhaseChangeTarget target{
                        .volume_m3 =
                            control_volume->parameters().volume_m3,
                    };
                    for (std::size_t coordinate = 0U;
                         coordinate < target.state_device_value_indices.size();
                         ++coordinate) {
                        target.state_device_value_indices[coordinate] =
                            physical_device_value_offsets[block] + coordinate;
                        target.balance_equation_indices[coordinate] =
                            physical_device_value_offsets[block] + coordinate;
                    }
                    result.phase_change_target = target;
                }
                return result;
            };
            const auto from = resolve_thermal_endpoint(
                require_field(connection, "from", context), context + ".from");
            const auto to = resolve_thermal_endpoint(
                require_field(connection, "to", context), context + ".to");
            devices::FiniteThermalConnectionParameters parameters{
                .from = from,
                .to = to,
                .conductance_w_k = require_number(
                    connection, "conductance_w_k", context),
                .maximum_heat_flow_w = require_number(
                    connection, "maximum_heat_flow_w", context),
                .heat_flow_device_value = next_connection_device_value,
            };
            if (connection.contains("vessel_contact")) {
                const auto& contact = connection.at("vessel_contact");
                const auto contact_context = context + ".vessel_contact";
                require_only_fields(contact, {"area_distribution", "lower_height_m", "upper_height_m"}, contact_context);
                if (require_string(contact, "area_distribution", contact_context) != "uniform_height")
                    fail(contact_context + " only supports uniform_height area distribution");
                const devices::ThermalEndpoint* vessel_endpoint = nullptr;
                const devices::TwoPhaseControlVolumeParameters* vessel = nullptr;
                for (const auto* endpoint : {&from, &to}) {
                    const auto* definition = dynamic_cast<const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                        compiled.network.equation_blocks[device_indices.at(endpoint->component_id)].get());
                    if (!definition) continue;
                    if (vessel) fail(contact_context + " requires exactly one vessel endpoint");
                    vessel = &definition->parameters();
                    vessel_endpoint = endpoint;
                }
                if (!vessel || !vessel->vessel_geometry || !vessel_endpoint)
                    fail(contact_context + " requires a vessel with explicit height and nozzle geometry");
                parameters.vessel_contact = devices::VesselThermalContact{
                    .geometry = {vessel->vessel_geometry->height_m,
                        require_number(contact, "lower_height_m", contact_context),
                        require_number(contact, "upper_height_m", contact_context)},
                    .void_fraction_device_value = vessel_endpoint->device_value_indices[0] + 1U,
                    .vapor_contact = vessel_endpoint->temperature_model == solver::ThermalAcrossModel::vapor_temperature_ph,
                };
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_finite_thermal_connection_equation_block(
                        std::move(parameters)));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "once_through_steam_generator_v1") {
            const std::string arrangement = require_string(
                connection, "flow_arrangement", context);
            devices::OnceThroughSteamGeneratorFlowArrangement arrangement_kind;
            if (arrangement == "co_current") {
                arrangement_kind = devices::
                    OnceThroughSteamGeneratorFlowArrangement::co_current;
            } else if (arrangement == "counter_current") {
                arrangement_kind = devices::
                    OnceThroughSteamGeneratorFlowArrangement::counter_current;
            } else {
                fail(context + " has an unsupported flow_arrangement: " +
                     arrangement);
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_once_through_steam_generator_equation_block({
                        .primary_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "primary_in", context),
                            context + ".primary_in",
                            solver::FluidPhaseCapability::liquid),
                        .primary_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "primary_out", context),
                            context + ".primary_out",
                            solver::FluidPhaseCapability::liquid),
                        .feedwater_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "feedwater_in", context),
                            context + ".feedwater_in",
                            solver::FluidPhaseCapability::liquid),
                        .steam_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "steam_out", context),
                            context + ".steam_out",
                            solver::FluidPhaseCapability::liquid_vapor),
                        .segment_count = require_uint32(
                            connection, "segment_count", context),
                        .flow_arrangement = arrangement_kind,
                        .primary_side_conductance_w_k = require_number(
                            connection, "primary_side_conductance_w_k", context),
                        .secondary_side_conductance_w_k = require_number(
                            connection, "secondary_side_conductance_w_k", context),
                        .tube_wall_heat_capacity_j_k = require_number(
                            connection, "tube_wall_heat_capacity_j_k", context),
                        .secondary_heated_volume_m3 = require_number(
                            connection, "secondary_heated_volume_m3", context),
                        .secondary_flow_length_m = require_number(
                            connection, "secondary_flow_length_m", context),
                        .secondary_hydraulic_diameter_m = require_number(
                            connection, "secondary_hydraulic_diameter_m", context),
                        .secondary_flow_area_m2 = require_number(
                            connection, "secondary_flow_area_m2", context),
                        .secondary_absolute_roughness_m = require_number(
                            connection, "secondary_absolute_roughness_m", context),
                        .secondary_local_loss_coefficient = require_number(
                            connection, "secondary_local_loss_coefficient", context),
                        .secondary_flow_inertia_pa_s2_kg = require_number(
                            connection, "secondary_flow_inertia_pa_s2_kg", context),
                        .design_primary_mass_flow_kg_s = require_number(
                            connection, "design_primary_mass_flow_kg_s", context),
                        .design_secondary_mass_flow_kg_s = require_number(
                            connection, "design_secondary_mass_flow_kg_s", context),
                        .design_primary_pressure_drop_pa = require_number(
                            connection, "design_primary_pressure_drop_pa", context),
                        .maximum_primary_mass_flow_kg_s = require_number(
                            connection, "maximum_primary_mass_flow_kg_s", context),
                        .maximum_secondary_mass_flow_kg_s = require_number(
                            connection, "maximum_secondary_mass_flow_kg_s", context),
                        .minimum_external_liquid_mass_fraction = require_number(
                            connection, "minimum_external_liquid_mass_fraction",
                            context),
                        .minimum_secondary_pressure_pa = require_number(
                            connection, "minimum_secondary_pressure_pa", context),
                        .maximum_secondary_pressure_pa = require_number(
                            connection, "maximum_secondary_pressure_pa", context),
                        .minimum_secondary_enthalpy_j_kg = require_number(
                            connection, "minimum_secondary_enthalpy_j_kg", context),
                        .maximum_secondary_enthalpy_j_kg = require_number(
                            connection, "maximum_secondary_enthalpy_j_kg", context),
                        .minimum_wall_temperature_k = require_number(
                            connection, "minimum_wall_temperature_k", context),
                        .maximum_wall_temperature_k = require_number(
                            connection, "maximum_wall_temperature_k", context),
                        .nominal_wall_temperature_k = require_number(
                            connection, "nominal_wall_temperature_k", context),
                        .secondary_boiling_correlation =
                            parse_phase_change_heat_transfer_correlation(
                                connection,
                                "secondary_boiling_correlation",
                                context),
                        .heat_transfer_geometry =
                            parse_two_side_heat_transfer_geometry(
                                connection, "primary", "secondary", context),
                        .first_device_value = next_connection_device_value,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "multi_medium_recuperator_v1" ||
                   type == "multi_medium_heat_exchanger_v1") {
            const std::string hot_fluid_system_id = require_string(
                connection, "hot_fluid_system", context);
            const std::string cold_fluid_system_id = require_string(
                connection, "cold_fluid_system", context);
            const ResolvedFluidSystem& hot_fluid_system =
                require_fluid_system_any(
                fluid_systems, hot_fluid_system_id,
                context + ".hot_fluid_system");
            const ResolvedFluidSystem& cold_fluid_system =
                require_fluid_system_any(
                fluid_systems, cold_fluid_system_id,
                context + ".cold_fluid_system");
            auto hot_inlet = resolve_compressible_endpoint(
                require_field(connection, "hot_inlet", context),
                context + ".hot_inlet");
            auto hot_outlet = resolve_compressible_endpoint(
                require_field(connection, "hot_outlet", context),
                context + ".hot_outlet");
            auto cold_inlet = resolve_compressible_endpoint(
                require_field(connection, "cold_inlet", context),
                context + ".cold_inlet");
            auto cold_outlet = resolve_compressible_endpoint(
                require_field(connection, "cold_outlet", context),
                context + ".cold_outlet");
            if (hot_inlet.fluid_system_id != hot_fluid_system_id ||
                hot_outlet.fluid_system_id != hot_fluid_system_id) {
                fail(context +
                     " hot side endpoints must reference hot_fluid_system");
            }
            if (cold_inlet.fluid_system_id != cold_fluid_system_id ||
                cold_outlet.fluid_system_id != cold_fluid_system_id) {
                fail(context +
                     " cold side endpoints must reference cold_fluid_system");
            }
            const std::string arrangement = require_string(
                connection, "flow_arrangement", context);
            devices::RecuperatorFlowArrangement arrangement_kind;
            if (arrangement == "co_current") {
                arrangement_kind =
                    devices::RecuperatorFlowArrangement::co_current;
            } else if (arrangement == "counter_current") {
                arrangement_kind =
                    devices::RecuperatorFlowArrangement::counter_current;
            } else {
                fail(context + " has an unsupported flow_arrangement: " +
                     arrangement);
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_multi_medium_recuperator_equation_block({
                        .model = {
                            .hot_fluid_system_id = hot_fluid_system_id,
                            .cold_fluid_system_id = cold_fluid_system_id,
                            .hot_property_backend =
                                hot_fluid_system.property_backend,
                            .cold_property_backend =
                                cold_fluid_system.property_backend,
                            .segment_count = require_uint32(
                                connection, "segment_count", context),
                            .flow_arrangement = arrangement_kind,
                            .hot_side_conductance_w_k = require_number(
                                connection, "hot_side_conductance_w_k", context),
                            .cold_side_conductance_w_k = require_number(
                                connection, "cold_side_conductance_w_k", context),
                            .wall_heat_capacity_j_k = require_number(
                                connection, "wall_heat_capacity_j_k", context),
                            .hot_design_mass_flow_kg_s = require_number(
                                connection, "hot_design_mass_flow_kg_s", context),
                            .cold_design_mass_flow_kg_s = require_number(
                                connection, "cold_design_mass_flow_kg_s", context),
                            .hot_design_pressure_drop_pa = require_number(
                                connection, "hot_design_pressure_drop_pa", context),
                            .cold_design_pressure_drop_pa = require_number(
                                connection, "cold_design_pressure_drop_pa", context),
                            .maximum_hot_mass_flow_kg_s = require_number(
                                connection, "maximum_hot_mass_flow_kg_s", context),
                            .maximum_cold_mass_flow_kg_s = require_number(
                                connection, "maximum_cold_mass_flow_kg_s", context),
                            .minimum_wall_temperature_k = require_number(
                                connection, "minimum_wall_temperature_k", context),
                            .maximum_wall_temperature_k = require_number(
                                connection, "maximum_wall_temperature_k", context),
                            .nominal_wall_temperature_k = require_number(
                                connection, "nominal_wall_temperature_k", context),
                            .hot_side_correlation =
                                parse_recuperator_side_correlation(
                                    connection,
                                    "hot_side_correlation",
                                    context),
                            .cold_side_correlation =
                                parse_recuperator_side_correlation(
                                    connection,
                                    "cold_side_correlation",
                                    context),
                            .heat_transfer_geometry =
                                parse_two_side_heat_transfer_geometry(
                                    connection, "hot", "cold", context),
                        },
                        .hot_inlet = std::move(hot_inlet),
                        .hot_outlet = std::move(hot_outlet),
                        .cold_inlet = std::move(cold_inlet),
                        .cold_outlet = std::move(cold_outlet),
                        .first_device_value = next_connection_device_value,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "two_stream_heat_exchanger_v1" ||
                   type == "drain_cooler_v1") {
            const std::string arrangement = require_string(
                connection, "flow_arrangement", context);
            devices::HeatExchangerFlowArrangement arrangement_kind;
            if (arrangement == "co_current") {
                arrangement_kind =
                    devices::HeatExchangerFlowArrangement::co_current;
            } else if (arrangement == "counter_current") {
                arrangement_kind =
                    devices::HeatExchangerFlowArrangement::counter_current;
            } else {
                fail(context + " has an unsupported flow_arrangement: " +
                     arrangement);
            }
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_two_stream_heat_exchanger_equation_block({
                        .application = type == "drain_cooler_v1"
                            ? devices::TwoStreamHeatExchangerApplication::
                                drain_cooling
                            : devices::TwoStreamHeatExchangerApplication::
                                generic_heat_exchange,
                        .hot_inlet = resolve_phase_fluid_endpoint(
                            require_field(connection, "hot_inlet", context),
                            context + ".hot_inlet",
                            solver::FluidPhaseCapability::liquid),
                        .hot_outlet = resolve_phase_fluid_endpoint(
                            require_field(connection, "hot_outlet", context),
                            context + ".hot_outlet",
                            solver::FluidPhaseCapability::liquid),
                        .cold_inlet = resolve_phase_fluid_endpoint(
                            require_field(connection, "cold_inlet", context),
                            context + ".cold_inlet",
                            solver::FluidPhaseCapability::liquid),
                        .cold_outlet = resolve_phase_fluid_endpoint(
                            require_field(connection, "cold_outlet", context),
                            context + ".cold_outlet",
                            solver::FluidPhaseCapability::liquid),
                        .segment_count = require_uint32(
                            connection, "segment_count", context),
                        .flow_arrangement = arrangement_kind,
                        .hot_side_conductance_w_k = require_number(
                            connection, "hot_side_conductance_w_k", context),
                        .cold_side_conductance_w_k = require_number(
                            connection, "cold_side_conductance_w_k", context),
                        .wall_heat_capacity_j_k = require_number(
                            connection, "wall_heat_capacity_j_k", context),
                        .hot_design_mass_flow_kg_s = require_number(
                            connection, "hot_design_mass_flow_kg_s", context),
                        .cold_design_mass_flow_kg_s = require_number(
                            connection, "cold_design_mass_flow_kg_s", context),
                        .hot_design_pressure_drop_pa = require_number(
                            connection, "hot_design_pressure_drop_pa", context),
                        .cold_design_pressure_drop_pa = require_number(
                            connection, "cold_design_pressure_drop_pa", context),
                        .maximum_hot_mass_flow_kg_s = require_number(
                            connection, "maximum_hot_mass_flow_kg_s", context),
                        .maximum_cold_mass_flow_kg_s = require_number(
                            connection, "maximum_cold_mass_flow_kg_s", context),
                        .minimum_liquid_mass_fraction = require_number(
                            connection, "minimum_liquid_mass_fraction", context),
                        .minimum_wall_temperature_k = require_number(
                            connection, "minimum_wall_temperature_k", context),
                        .maximum_wall_temperature_k = require_number(
                            connection, "maximum_wall_temperature_k", context),
                        .nominal_wall_temperature_k = require_number(
                            connection, "nominal_wall_temperature_k", context),
                        .hot_side_correlation =
                            parse_recuperator_side_correlation(
                                connection,
                                "hot_side_correlation",
                                context),
                        .cold_side_correlation =
                            parse_recuperator_side_correlation(
                                connection,
                                "cold_side_correlation",
                                context),
                        .heat_transfer_geometry =
                            parse_two_side_heat_transfer_geometry(
                                connection, "hot", "cold", context),
                        .first_device_value = next_connection_device_value,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "shell_and_tube_surface_condenser_v1") {
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_shell_and_tube_surface_condenser_equation_block({
                        .exhaust_steam_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "exhaust_steam_in", context),
                            context + ".exhaust_steam_in",
                            solver::FluidPhaseCapability::vapor),
                        .condensate_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "condensate_out", context),
                            context + ".condensate_out",
                            solver::FluidPhaseCapability::liquid),
                        .cooling_water_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "cooling_water_in", context),
                            context + ".cooling_water_in",
                            solver::FluidPhaseCapability::liquid),
                        .cooling_water_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "cooling_water_out", context),
                            context + ".cooling_water_out",
                            solver::FluidPhaseCapability::liquid),
                        .tube_pass_count = require_uint32(
                            connection, "tube_pass_count", context),
                        .segments_per_pass = require_uint32(
                            connection, "segments_per_pass", context),
                        .steam_side_conductance_w_k = require_number(
                            connection, "steam_side_conductance_w_k", context),
                        .cooling_water_side_conductance_w_k = require_number(
                            connection, "cooling_water_side_conductance_w_k",
                            context),
                        .tube_wall_heat_capacity_j_k = require_number(
                            connection, "tube_wall_heat_capacity_j_k", context),
                        .shell_volume_m3 = require_number(
                            connection, "shell_volume_m3", context),
                        .hotwell_cross_section_area_m2 = require_number(
                            connection, "hotwell_cross_section_area_m2", context),
                        .minimum_hotwell_level_m = require_number(
                            connection, "minimum_hotwell_level_m", context),
                        .maximum_hotwell_level_m = require_number(
                            connection, "maximum_hotwell_level_m", context),
                        .nominal_hotwell_level_m = require_number(
                            connection, "nominal_hotwell_level_m", context),
                        .design_steam_mass_flow_kg_s = require_number(
                            connection, "design_steam_mass_flow_kg_s", context),
                        .design_condensate_mass_flow_kg_s = require_number(
                            connection, "design_condensate_mass_flow_kg_s",
                            context),
                        .design_cooling_water_mass_flow_kg_s = require_number(
                            connection, "design_cooling_water_mass_flow_kg_s",
                            context),
                        .design_steam_pressure_drop_pa = require_number(
                            connection, "design_steam_pressure_drop_pa", context),
                        .design_condensate_pressure_drop_pa = require_number(
                            connection, "design_condensate_pressure_drop_pa",
                            context),
                        .design_cooling_water_pressure_drop_pa = require_number(
                            connection, "design_cooling_water_pressure_drop_pa",
                            context),
                        .maximum_steam_mass_flow_kg_s = require_number(
                            connection, "maximum_steam_mass_flow_kg_s", context),
                        .maximum_condensate_mass_flow_kg_s = require_number(
                            connection, "maximum_condensate_mass_flow_kg_s",
                            context),
                        .maximum_cooling_water_mass_flow_kg_s = require_number(
                            connection, "maximum_cooling_water_mass_flow_kg_s",
                            context),
                        .minimum_inlet_vapor_mass_fraction = require_number(
                            connection, "minimum_inlet_vapor_mass_fraction",
                            context),
                        .minimum_liquid_mass_fraction = require_number(
                            connection, "minimum_liquid_mass_fraction", context),
                        .minimum_shell_pressure_pa = require_number(
                            connection, "minimum_shell_pressure_pa", context),
                        .maximum_shell_pressure_pa = require_number(
                            connection, "maximum_shell_pressure_pa", context),
                        .minimum_wall_temperature_k = require_number(
                            connection, "minimum_wall_temperature_k", context),
                        .maximum_wall_temperature_k = require_number(
                            connection, "maximum_wall_temperature_k", context),
                        .nominal_wall_temperature_k = require_number(
                            connection, "nominal_wall_temperature_k", context),
                        .steam_side_correlation =
                            parse_phase_change_heat_transfer_correlation(
                                connection, "steam_side_correlation", context),
                        .cooling_water_side_correlation =
                            parse_recuperator_side_correlation(
                                connection,
                                "cooling_water_side_correlation",
                                context),
                        .heat_transfer_geometry =
                            parse_two_side_heat_transfer_geometry(
                                connection, "steam", "cooling_water", context),
                        .noncondensable_gas =
                            parse_condenser_noncondensable_gas(
                                connection, context,
                                external_air_removal_by_condenser.contains(id)),
                        .external_air_removal_connected =
                            external_air_removal_by_condenser.contains(id),
                        .first_device_value = next_connection_device_value,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "steam_jet_air_ejector_v1" ||
                   type == "liquid_ring_vacuum_pump_v1") {
            const Json& suction = require_field(connection, "suction", context);
            const std::string condenser_id =
                require_string(suction, "device", context + ".suction");
            if (!connection_indices.contains(condenser_id)) {
                fail(context +
                     " must follow and reference a surface condenser: " +
                     condenser_id);
            }
            const std::size_t condenser_block =
                connection_indices.at(condenser_id);
            const auto* condenser = dynamic_cast<const devices::
                ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                    compiled.network.equation_blocks[condenser_block].get());
            if (condenser == nullptr ||
                !condenser->parameters().noncondensable_gas.has_value() ||
                !condenser->parameters().external_air_removal_connected) {
                fail(context +
                     " suction must reference a condenser with the "
                     "noncondensable-gas model enabled");
            }
            const auto& descriptor = condenser->descriptor();
            const auto energy = std::ranges::find(
                descriptor.equation_ids, "shell_total_energy_balance");
            const auto mass = std::ranges::find(
                descriptor.equation_ids, "shell_total_mass_balance");
            const auto gas_mass = std::ranges::find(
                descriptor.equation_ids,
                "noncondensable_gas_mass_balance");
            if (mass == descriptor.equation_ids.end() ||
                energy == descriptor.equation_ids.end() ||
                gas_mass == descriptor.equation_ids.end()) {
                fail(context + " referenced condenser lacks gas balances");
            }
            std::optional<devices::TwoPhaseFluidEndpoint> motive_steam_in;
            std::string condensate_return_port_id;
            if (type == "steam_jet_air_ejector_v1") {
                motive_steam_in = resolve_phase_fluid_endpoint(
                    require_field(connection, "motive_steam_in", context),
                    context + ".motive_steam_in",
                    solver::FluidPhaseCapability::vapor);
                connection_fluid_system_id =
                    motive_steam_in->fluid_system_id;
                const Json& condensate_return = require_field(
                    connection, "condensate_return", context);
                require_only_fields(
                    condensate_return, {"device", "port"},
                    context + ".condensate_return");
                if (require_string(
                        condensate_return, "device",
                        context + ".condensate_return") != condenser_id) {
                    fail(context +
                         ".condensate_return must reference the suction "
                         "condenser");
                }
                condensate_return_port_id = require_string(
                    condensate_return, "port",
                    context + ".condensate_return");
                if (condensate_return_port_id !=
                    "air_ejector_condensate_in") {
                    fail(context +
                         ".condensate_return.port must be "
                         "air_ejector_condensate_in");
                }
            }
            const Json& performance =
                require_field(connection, "performance", context);
            require_only_fields(
                performance,
                {"default_command", "rated_extraction_mass_flow_kg_s",
                 "maximum_extraction_mass_flow_kg_s",
                 "reference_noncondensable_partial_pressure_pa",
                 "capacity_pressure_exponent"},
                context + ".performance");
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_condenser_air_removal_device_equation_block({
                        .component_type_id = type,
                        .condenser_id = condenser_id,
                        .technology = type == "steam_jet_air_ejector_v1"
                            ? devices::CondenserAirRemovalTechnology::
                                  steam_jet_air_ejector
                            : devices::CondenserAirRemovalTechnology::
                                  liquid_ring_vacuum_pump,
                        .condenser_parameters = condenser->parameters(),
                        .motive_steam_in = std::move(motive_steam_in),
                        .condensate_return_port_id =
                            std::move(condensate_return_port_id),
                        .condenser_mass_equation =
                            condenser->parameters().first_device_value +
                            static_cast<std::size_t>(std::distance(
                                descriptor.equation_ids.begin(), mass)),
                        .condenser_energy_equation =
                            condenser->parameters().first_device_value +
                            static_cast<std::size_t>(std::distance(
                                descriptor.equation_ids.begin(), energy)),
                        .condenser_noncondensable_mass_equation =
                            condenser->parameters().first_device_value +
                            static_cast<std::size_t>(std::distance(
                                descriptor.equation_ids.begin(), gas_mass)),
                        .extraction_mass_flow_device_value =
                            next_connection_device_value,
                        .default_command = require_number(
                            performance, "default_command",
                            context + ".performance"),
                        .rated_extraction_mass_flow_kg_s = require_number(
                            performance, "rated_extraction_mass_flow_kg_s",
                            context + ".performance"),
                        .maximum_extraction_mass_flow_kg_s = require_number(
                            performance, "maximum_extraction_mass_flow_kg_s",
                            context + ".performance"),
                        .reference_noncondensable_partial_pressure_pa =
                            require_number(
                                performance,
                                "reference_noncondensable_partial_pressure_pa",
                                context + ".performance"),
                        .capacity_pressure_exponent = require_number(
                            performance, "capacity_pressure_exponent",
                            context + ".performance"),
                        .reference_motive_steam_pressure_pa =
                            type == "steam_jet_air_ejector_v1"
                            ? (connection.contains(
                                   "reference_motive_steam_pressure_pa")
                                   ? require_number(
                                         connection,
                                         "reference_motive_steam_pressure_pa",
                                         context)
                                   : 600000.0)
                            : 600000.0,
                        .motive_steam_pressure_exponent =
                            type == "steam_jet_air_ejector_v1"
                            ? (connection.contains(
                                   "motive_steam_pressure_exponent")
                                   ? require_number(
                                         connection,
                                         "motive_steam_pressure_exponent",
                                         context)
                                   : 1.0)
                            : 1.0,
                        .minimum_motive_steam_capacity_multiplier =
                            type == "steam_jet_air_ejector_v1"
                            ? (connection.contains(
                                   "minimum_motive_steam_capacity_multiplier")
                                   ? require_number(
                                         connection,
                                         "minimum_motive_steam_capacity_multiplier",
                                         context)
                                   : 0.25)
                            : 0.25,
                        .maximum_motive_steam_capacity_multiplier =
                            type == "steam_jet_air_ejector_v1"
                            ? (connection.contains(
                                   "maximum_motive_steam_capacity_multiplier")
                                   ? require_number(
                                         connection,
                                         "maximum_motive_steam_capacity_multiplier",
                                         context)
                                   : 2.0)
                            : 2.0,
                        .rated_motive_steam_mass_flow_kg_s =
                            type == "steam_jet_air_ejector_v1"
                            ? require_number(
                                  connection,
                                  "rated_motive_steam_mass_flow_kg_s",
                                  context)
                            : 0.0,
                        .rated_electrical_power_w =
                            type == "liquid_ring_vacuum_pump_v1"
                            ? require_number(
                                  connection, "rated_electrical_power_w",
                                  context)
                            : 0.0,
                        .minimum_running_power_fraction =
                            type == "liquid_ring_vacuum_pump_v1"
                            ? require_number(
                                  connection,
                                  "minimum_running_power_fraction", context)
                            : 0.0,
                        .rated_seal_water_mass_flow_kg_s =
                            type == "liquid_ring_vacuum_pump_v1"
                            ? require_number(
                                  connection,
                                  "rated_seal_water_mass_flow_kg_s", context)
                            : 0.0,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type ==
                   "pwr_u_tube_natural_circulation_steam_generator_v1") {
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_pwr_u_tube_steam_generator_equation_block({
                        .primary_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "primary_in", context),
                            context + ".primary_in",
                            solver::FluidPhaseCapability::liquid),
                        .primary_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "primary_out", context),
                            context + ".primary_out",
                            solver::FluidPhaseCapability::liquid),
                        .feedwater_in = resolve_phase_fluid_endpoint(
                            require_field(connection, "feedwater_in", context),
                            context + ".feedwater_in",
                            solver::FluidPhaseCapability::liquid),
                        .steam_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "steam_out", context),
                            context + ".steam_out",
                            solver::FluidPhaseCapability::liquid_vapor),
                        .blowdown_out = resolve_phase_fluid_endpoint(
                            require_field(connection, "blowdown_out", context),
                            context + ".blowdown_out",
                            solver::FluidPhaseCapability::liquid),
                        .primary_segment_count = require_uint32(
                            connection, "primary_segment_count", context),
                        .secondary_riser_segment_count = require_uint32(
                            connection, "secondary_riser_segment_count",
                            context),
                        .primary_side_conductance_w_k = require_number(
                            connection, "primary_side_conductance_w_k", context),
                        .secondary_side_conductance_w_k = require_number(
                            connection, "secondary_side_conductance_w_k", context),
                        .tube_wall_heat_capacity_j_k = require_number(
                            connection, "tube_wall_heat_capacity_j_k", context),
                        .steam_space_volume_m3 = require_number(
                            connection, "steam_space_volume_m3", context),
                        .riser_volume_m3 = require_number(
                            connection, "riser_volume_m3", context),
                        .level_reference_area_m2 = require_number(
                            connection, "level_reference_area_m2", context),
                        .minimum_true_level_m = require_number(
                            connection, "minimum_true_level_m", context),
                        .maximum_true_level_m = require_number(
                            connection, "maximum_true_level_m", context),
                        .nominal_true_level_m = require_number(
                            connection, "nominal_true_level_m", context),
                        .indicated_level_swell_coefficient = require_number(
                            connection, "indicated_level_swell_coefficient",
                            context),
                        .circulation_height_m = require_number(
                            connection, "circulation_height_m", context),
                        .circulation_absolute_roughness_m = require_number(
                            connection, "circulation_absolute_roughness_m",
                            context),
                        .downcomer_flow_length_m = require_number(
                            connection, "downcomer_flow_length_m", context),
                        .downcomer_hydraulic_diameter_m = require_number(
                            connection, "downcomer_hydraulic_diameter_m",
                            context),
                        .downcomer_flow_area_m2 = require_number(
                            connection, "downcomer_flow_area_m2", context),
                        .downcomer_volume_m3 = require_number(
                            connection, "downcomer_volume_m3", context),
                        .downcomer_local_loss_coefficient = require_number(
                            connection, "downcomer_local_loss_coefficient",
                            context),
                        .lower_plenum_flow_area_m2 = require_number(
                            connection, "lower_plenum_flow_area_m2", context),
                        .lower_plenum_local_loss_coefficient = require_number(
                            connection,
                            "lower_plenum_local_loss_coefficient", context),
                        .riser_flow_length_m = require_number(
                            connection, "riser_flow_length_m", context),
                        .riser_hydraulic_diameter_m = require_number(
                            connection, "riser_hydraulic_diameter_m", context),
                        .riser_flow_area_m2 = require_number(
                            connection, "riser_flow_area_m2", context),
                        .riser_local_loss_coefficient = require_number(
                            connection, "riser_local_loss_coefficient", context),
                        .circulation_inertia_pa_s2_kg = require_number(
                            connection, "circulation_inertia_pa_s2_kg", context),
                        .void_fraction_relaxation_s = require_number(
                            connection, "void_fraction_relaxation_s", context),
                        .riser_slip_ratio = require_number(
                            connection, "riser_slip_ratio", context),
                        .secondary_preheater_conductance_fraction =
                            require_number(
                                connection,
                                "secondary_preheater_conductance_fraction",
                                context),
                        .preheater_residence_time_s = require_number(
                            connection, "preheater_residence_time_s", context),
                        .separator_liquid_removal_efficiency = require_number(
                            connection,
                            "separator_liquid_removal_efficiency", context),
                        .separator_liquid_residence_time_s = require_number(
                            connection,
                            "separator_liquid_residence_time_s", context),
                        .separator_carryover_response_time_s = require_number(
                            connection,
                            "separator_carryover_response_time_s", context),
                        .separator_pressure_equalization_time_s =
                            require_number(
                                connection,
                                "separator_pressure_equalization_time_s",
                                context),
                        .design_primary_mass_flow_kg_s = require_number(
                            connection, "design_primary_mass_flow_kg_s", context),
                        .design_feedwater_mass_flow_kg_s = require_number(
                            connection, "design_feedwater_mass_flow_kg_s", context),
                        .design_steam_mass_flow_kg_s = require_number(
                            connection, "design_steam_mass_flow_kg_s", context),
                        .design_blowdown_mass_flow_kg_s = require_number(
                            connection, "design_blowdown_mass_flow_kg_s",
                            context),
                        .design_circulation_mass_flow_kg_s = require_number(
                            connection, "design_circulation_mass_flow_kg_s",
                            context),
                        .design_primary_pressure_drop_pa = require_number(
                            connection, "design_primary_pressure_drop_pa", context),
                        .design_feedwater_pressure_drop_pa = require_number(
                            connection, "design_feedwater_pressure_drop_pa", context),
                        .design_steam_pressure_drop_pa = require_number(
                            connection, "design_steam_pressure_drop_pa", context),
                        .design_circulation_pressure_drop_pa = require_number(
                            connection, "design_circulation_pressure_drop_pa",
                            context),
                        .maximum_primary_mass_flow_kg_s = require_number(
                            connection, "maximum_primary_mass_flow_kg_s", context),
                        .maximum_feedwater_mass_flow_kg_s = require_number(
                            connection, "maximum_feedwater_mass_flow_kg_s",
                            context),
                        .maximum_steam_mass_flow_kg_s = require_number(
                            connection, "maximum_steam_mass_flow_kg_s", context),
                        .maximum_blowdown_mass_flow_kg_s = require_number(
                            connection, "maximum_blowdown_mass_flow_kg_s",
                            context),
                        .maximum_circulation_mass_flow_kg_s = require_number(
                            connection, "maximum_circulation_mass_flow_kg_s",
                            context),
                        .minimum_external_liquid_mass_fraction = require_number(
                            connection,
                            "minimum_external_liquid_mass_fraction", context),
                        .minimum_steam_vapor_mass_fraction = require_number(
                            connection, "minimum_steam_vapor_mass_fraction",
                            context),
                        .minimum_secondary_pressure_pa = require_number(
                            connection, "minimum_secondary_pressure_pa", context),
                        .maximum_secondary_pressure_pa = require_number(
                            connection, "maximum_secondary_pressure_pa", context),
                        .minimum_riser_void_fraction = require_number(
                            connection, "minimum_riser_void_fraction", context),
                        .maximum_riser_void_fraction = require_number(
                            connection, "maximum_riser_void_fraction", context),
                        .minimum_wall_temperature_k = require_number(
                            connection, "minimum_wall_temperature_k", context),
                        .maximum_wall_temperature_k = require_number(
                            connection, "maximum_wall_temperature_k", context),
                        .nominal_wall_temperature_k = require_number(
                            connection, "nominal_wall_temperature_k", context),
                        .boiling_side_correlation =
                            parse_phase_change_heat_transfer_correlation(
                                connection, "boiling_side_correlation", context),
                        .heat_transfer_geometry =
                            parse_two_side_heat_transfer_geometry(
                                connection, "primary", "secondary", context),
                        .first_device_value = next_connection_device_value,
                    }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "moisture_separator_reheater_v1") {
            const auto wet_steam_in = resolve_phase_fluid_endpoint(
                require_field(connection, "wet_steam_in", context),
                context + ".wet_steam_in",
                solver::FluidPhaseCapability::liquid_vapor);
            const auto reheated_steam_out = resolve_phase_fluid_endpoint(
                require_field(connection, "reheated_steam_out", context),
                context + ".reheated_steam_out",
                solver::FluidPhaseCapability::liquid_vapor);
            const auto separator_drain_out = resolve_phase_fluid_endpoint(
                require_field(connection, "separator_drain_out", context),
                context + ".separator_drain_out",
                solver::FluidPhaseCapability::liquid);
            const auto heating_steam_in = resolve_phase_fluid_endpoint(
                require_field(connection, "heating_steam_in", context),
                context + ".heating_steam_in",
                solver::FluidPhaseCapability::vapor);
            const auto heating_drain_out = resolve_phase_fluid_endpoint(
                require_field(connection, "heating_drain_out", context),
                context + ".heating_drain_out",
                solver::FluidPhaseCapability::liquid);
            const std::array<const devices::TwoPhaseFluidEndpoint*, 5U>
                endpoints{
                    &wet_steam_in,
                    &reheated_steam_out,
                    &separator_drain_out,
                    &heating_steam_in,
                    &heating_drain_out,
                };
            for (const auto* endpoint : endpoints) {
                if (endpoint->fluid_system_id !=
                    wet_steam_in.fluid_system_id) {
                    fail(context +
                         " requires one common water/steam fluid system at all ports");
                }
            }
            connection_fluid_system_id = wet_steam_in.fluid_system_id;
            try {
                compiled.network.equation_blocks.push_back(
                    devices::make_moisture_separator_reheater_equation_block(
                        devices::MoistureSeparatorReheaterParameters{
                            .wet_steam_in = wet_steam_in,
                            .reheated_steam_out = reheated_steam_out,
                            .separator_drain_out = separator_drain_out,
                            .heating_steam_in = heating_steam_in,
                            .heating_drain_out = heating_drain_out,
                            .design_main_steam_mass_flow_kg_s = require_number(
                                connection,
                                "design_main_steam_mass_flow_kg_s", context),
                            .design_main_steam_pressure_drop_pa = require_number(
                                connection,
                                "design_main_steam_pressure_drop_pa", context),
                            .design_wet_steam_temperature_k = require_number(
                                connection,
                                "design_wet_steam_temperature_k", context),
                            .separation_efficiency = require_number(
                                connection, "separation_efficiency", context),
                            .design_heating_steam_mass_flow_kg_s = require_number(
                                connection,
                                "design_heating_steam_mass_flow_kg_s", context),
                            .design_heating_steam_pressure_drop_pa = require_number(
                                connection,
                                "design_heating_steam_pressure_drop_pa", context),
                            .design_heating_steam_temperature_k = require_number(
                                connection,
                                "design_heating_steam_temperature_k", context),
                            .reheat_effectiveness = require_number(
                                connection, "reheat_effectiveness", context),
                            .minimum_wet_steam_inlet_quality = require_number(
                                connection,
                                "minimum_wet_steam_inlet_quality", context),
                            .minimum_reheated_steam_quality = require_number(
                                connection,
                                "minimum_reheated_steam_quality", context),
                            .maximum_main_steam_mass_flow_kg_s = require_number(
                                connection,
                                "maximum_main_steam_mass_flow_kg_s", context),
                            .maximum_heating_steam_mass_flow_kg_s = require_number(
                                connection,
                                "maximum_heating_steam_mass_flow_kg_s", context),
                            .maximum_reheated_steam_temperature_k = require_number(
                                connection,
                                "maximum_reheated_steam_temperature_k", context),
                            .main_inlet_mass_flow_device_value =
                                next_connection_device_value,
                            .separated_drain_mass_flow_device_value =
                                next_connection_device_value + 1U,
                            .reheated_outlet_mass_flow_device_value =
                                next_connection_device_value + 2U,
                            .heating_inlet_mass_flow_device_value =
                                next_connection_device_value + 3U,
                            .heating_drain_mass_flow_device_value =
                                next_connection_device_value + 4U,
                        }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else if (type == "closed_feedwater_heater_v1") {
            const auto extraction_steam_in = resolve_phase_fluid_endpoint(
                require_field(connection, "extraction_steam_in", context),
                context + ".extraction_steam_in",
                solver::FluidPhaseCapability::vapor);
            const auto drain_out = resolve_phase_fluid_endpoint(
                require_field(connection, "drain_out", context),
                context + ".drain_out",
                solver::FluidPhaseCapability::liquid);
            const auto feedwater_in = resolve_phase_fluid_endpoint(
                require_field(connection, "feedwater_in", context),
                context + ".feedwater_in",
                solver::FluidPhaseCapability::liquid);
            const auto feedwater_out = resolve_phase_fluid_endpoint(
                require_field(connection, "feedwater_out", context),
                context + ".feedwater_out",
                solver::FluidPhaseCapability::liquid);
            const std::array<const devices::TwoPhaseFluidEndpoint*, 4U>
                endpoints{
                    &extraction_steam_in,
                    &drain_out,
                    &feedwater_in,
                    &feedwater_out,
                };
            for (const auto* endpoint : endpoints) {
                if (endpoint->fluid_system_id !=
                    extraction_steam_in.fluid_system_id) {
                    fail(context +
                         " requires one common water/steam fluid system at all ports");
                }
            }
            connection_fluid_system_id = extraction_steam_in.fluid_system_id;
            try {
                devices::ClosedFeedwaterHeaterModel heater_model =
                    devices::ClosedFeedwaterHeaterModel::quasi_steady;
                if (connection.contains("model_variant")) {
                    const std::string model_variant = require_string(
                        connection, "model_variant", context);
                    if (model_variant == "dynamic_shell") {
                        heater_model =
                            devices::ClosedFeedwaterHeaterModel::dynamic_shell;
                    } else if (model_variant != "quasi_steady") {
                        fail(context +
                             ".model_variant must be quasi_steady or "
                             "dynamic_shell");
                    }
                }
                const bool dynamic_shell = heater_model ==
                    devices::ClosedFeedwaterHeaterModel::dynamic_shell;
                const auto dynamic_number = [&](
                    const std::string_view name,
                    const double quasi_steady_default = 0.0) {
                    if (connection.contains(name)) {
                        return require_number(connection, name, context);
                    }
                    if (dynamic_shell) {
                        fail("missing required property '" +
                             std::string(name) + "' in " + context);
                    }
                    return quasi_steady_default;
                };
                compiled.network.equation_blocks.push_back(
                    devices::make_closed_feedwater_heater_equation_block(
                        devices::ClosedFeedwaterHeaterParameters{
                            .extraction_steam_in = extraction_steam_in,
                            .drain_out = drain_out,
                            .feedwater_in = feedwater_in,
                            .feedwater_out = feedwater_out,
                            .design_extraction_steam_mass_flow_kg_s =
                                require_number(
                                    connection,
                                    "design_extraction_steam_mass_flow_kg_s",
                                    context),
                            .design_feedwater_mass_flow_kg_s = require_number(
                                connection,
                                "design_feedwater_mass_flow_kg_s", context),
                            .design_steam_side_pressure_drop_pa = require_number(
                                connection,
                                "design_steam_side_pressure_drop_pa", context),
                            .design_feedwater_pressure_drop_pa = require_number(
                                connection,
                                "design_feedwater_pressure_drop_pa", context),
                            .design_extraction_steam_temperature_k =
                                require_number(
                                    connection,
                                    "design_extraction_steam_temperature_k",
                                    context),
                            .condensation_effectiveness = require_number(
                                connection,
                                "condensation_effectiveness", context),
                            .drain_subcooling_k = require_number(
                                connection, "drain_subcooling_k", context),
                            .minimum_extraction_steam_quality = require_number(
                                connection,
                                "minimum_extraction_steam_quality", context),
                            .maximum_drain_vapor_mass_fraction = require_number(
                                connection,
                                "maximum_drain_vapor_mass_fraction", context),
                            .minimum_feedwater_liquid_mass_fraction =
                                require_number(
                                    connection,
                                    "minimum_feedwater_liquid_mass_fraction",
                                    context),
                            .minimum_terminal_temperature_difference_k =
                                require_number(
                                    connection,
                                    "minimum_terminal_temperature_difference_k",
                                    context),
                            .maximum_feedwater_outlet_temperature_k =
                                require_number(
                                    connection,
                                    "maximum_feedwater_outlet_temperature_k",
                                    context),
                            .maximum_extraction_steam_mass_flow_kg_s =
                                require_number(
                                    connection,
                                    "maximum_extraction_steam_mass_flow_kg_s",
                                    context),
                            .maximum_feedwater_mass_flow_kg_s = require_number(
                                connection,
                                "maximum_feedwater_mass_flow_kg_s", context),
                            .model = heater_model,
                            .shell_total_volume_m3 = dynamic_number(
                                "shell_total_volume_m3"),
                            .shell_cross_section_area_m2 = dynamic_number(
                                "shell_cross_section_area_m2"),
                            .minimum_drain_level_m = dynamic_number(
                                "minimum_drain_level_m"),
                            .maximum_drain_level_m = dynamic_number(
                                "maximum_drain_level_m"),
                            .nominal_drain_level_m = dynamic_number(
                                "nominal_drain_level_m"),
                            .minimum_shell_pressure_pa = dynamic_number(
                                "minimum_shell_pressure_pa"),
                            .maximum_shell_pressure_pa = dynamic_number(
                                "maximum_shell_pressure_pa"),
                            .nominal_shell_pressure_pa = dynamic_number(
                                "nominal_shell_pressure_pa"),
                            .design_drain_mass_flow_kg_s = dynamic_number(
                                "design_drain_mass_flow_kg_s"),
                            .design_drain_pressure_drop_pa = dynamic_number(
                                "design_drain_pressure_drop_pa"),
                            .maximum_drain_mass_flow_kg_s = dynamic_number(
                                "maximum_drain_mass_flow_kg_s"),
                            .default_drain_valve_opening =
                                connection.contains(
                                    "default_drain_valve_opening")
                                ? require_number(
                                      connection,
                                      "default_drain_valve_opening", context)
                                : 1.0,
                            .extraction_steam_mass_flow_device_value =
                                next_connection_device_value,
                            .drain_mass_flow_device_value =
                                next_connection_device_value + 1U,
                            .feedwater_inlet_mass_flow_device_value =
                                next_connection_device_value + 2U,
                            .feedwater_outlet_mass_flow_device_value =
                                next_connection_device_value + 3U,
                        }));
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        } else {
            const solver::FluidPhaseCapability required_phase =
                type == "steam_turbine_stage_group_v1"
                ? solver::FluidPhaseCapability::vapor
                : solver::FluidPhaseCapability::liquid;
            const auto resolve_rotating_machine_fluid_endpoint = [&] (
                const Json& endpoint, const std::string& endpoint_context) {
                devices::TwoPhaseFluidEndpoint result;
                if (endpoint.contains("pipe_segment")) {
                    require_only_fields(endpoint, {"pipe_segment"}, endpoint_context);
                    const std::string node_id =
                        require_string(endpoint, "pipe_segment", endpoint_context);
                    if (!node_indices.contains(node_id)) {
                        fail(endpoint_context +
                             " references an unknown pipe segment: " + node_id);
                    }
                    result.kind =
                        devices::TwoPhaseFluidEndpointKind::network_node;
                    result.component_id = node_id;
                    result.node_index = node_indices.at(node_id);
                    result.fluid_system_id =
                        compiled.node_fluid_system_ids[result.node_index];
                    result.phase_property_backend =
                        require_fluid_system(
                            fluid_systems, result.fluid_system_id,
                            endpoint_context,
                            solver::FluidMedium::water_steam)
                            .phase_property_backend;
                    result.elevation_m =
                        compiled.network.nodes[result.node_index].elevation_m;
                    result.fluid_medium = solver::FluidMedium::water_steam;
                    result.fluid_phase_capability =
                        solver::FluidPhaseCapability::liquid_vapor;
                    return result;
                }
                require_only_fields(
                    endpoint, {"device", "port"}, endpoint_context);
                const std::string device_id =
                    require_string(endpoint, "device", endpoint_context);
                const std::string port_id =
                    require_string(endpoint, "port", endpoint_context);
                if (!device_indices.contains(device_id)) {
                    fail(endpoint_context + " references an unknown device: " +
                         device_id);
                }
                const std::size_t block = device_indices.at(device_id);
                const solver::EquationBlockDescriptor& descriptor =
                    compiled.network.equation_blocks[block]->descriptor();
                const auto port = std::ranges::find_if(
                    descriptor.ports,
                    [&](const solver::EquationBlockPortDefinition& definition) {
                        return definition.id == port_id;
                    });
                if (port == descriptor.ports.end() ||
                    port->kind != solver::PhysicalPortKind::two_phase_fluid ||
                    port->across_variable_indices.size() != 4U ||
                    port->through_equation_indices.size() != 4U ||
                    port->fluid_medium != solver::FluidMedium::water_steam ||
                    !solver::fluid_phase_is_supported(
                        port->fluid_phase_capability,
                        required_phase)) {
                    fail(endpoint_context +
                         " is not a water/steam phase-compatible fluid port");
                }
                require_supported_vessel_connection(block, endpoint_context);
                if (!connected_ports.insert(device_id + "\n" + port_id).second) {
                    fail(endpoint_context +
                         " connects a physical port more than once");
                }
                result.kind =
                    devices::TwoPhaseFluidEndpointKind::equation_block;
                result.component_id = device_id;
                result.port_id = port_id;
                const auto fluid_system =
                    component_fluid_system_ids.find(device_id);
                if (fluid_system == component_fluid_system_ids.end()) {
                    fail(endpoint_context +
                         " has no assigned water/steam fluid system");
                }
                result.fluid_system_id = fluid_system->second;
                result.phase_property_backend = require_fluid_system(
                    fluid_systems, result.fluid_system_id, endpoint_context,
                    solver::FluidMedium::water_steam).phase_property_backend;
                result.elevation_m = port->elevation_m;
                result.fluid_medium = port->fluid_medium;
                result.fluid_phase_capability =
                    port->fluid_phase_capability;
                for (std::size_t coordinate = 0U; coordinate < 4U;
                     ++coordinate) {
                    result.device_value_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->across_variable_indices[coordinate];
                    result.device_equation_indices[coordinate] =
                        physical_device_value_offsets[block] +
                        port->through_equation_indices[coordinate];
                }
                return result;
            };
            const auto inlet = resolve_rotating_machine_fluid_endpoint(
                require_field(connection, "inlet", context),
                context + ".inlet");
            const auto outlet = resolve_rotating_machine_fluid_endpoint(
                require_field(connection, "outlet", context),
                context + ".outlet");
            if (inlet.fluid_system_id != outlet.fluid_system_id) {
                fail(context +
                     " inlet and outlet must reference the same fluid system");
            }
            connection_fluid_system_id = inlet.fluid_system_id;
            const auto shaft = resolve_shaft_endpoint(
                require_field(connection, "shaft", context),
                context + ".shaft");
            const Json& shaft_document =
                require_field(connection, "shaft", context);
            const devices::ShaftPowerEndpoint shaft_endpoint{
                .component_id = require_string(
                    shaft_document, "device", context + ".shaft"),
                .port_id = require_string(
                    shaft_document, "port", context + ".shaft"),
                .speed_device_value = shaft[1],
                .torque_equation = shaft[2],
            };
            try {
                if (type == "steam_turbine_stage_group_v1") {
                    const std::string efficiency_model = connection.contains("efficiency_model")
                        ? require_string(connection,"efficiency_model",context) : "constant";
                    if (efficiency_model != "constant" && efficiency_model != "flow_speed_table")
                        fail(context + ".efficiency_model must be constant or flow_speed_table");
                    std::optional<devices::SteamTurbineEfficiencyMap> efficiency_map;
                    if (efficiency_model == "flow_speed_table") {
                        if (connection.contains("isentropic_efficiency")) fail(context + " tabulated efficiency may not contain a fixed isentropic_efficiency");
                        const auto& map = require_field(connection,"efficiency_map",context);
                        require_only_fields(map,{"speed_ratios","mass_flow_ratios","isentropic_efficiencies"},context+".efficiency_map");
                        const auto numbers = [&](const char* key) {
                            const auto& array = require_field(map,key,context+".efficiency_map");
                            require_array(array,context+".efficiency_map."+key);
                            std::vector<double> result;
                            for (const auto& value : array) {
                                if (!value.is_number()) fail(context+".efficiency_map."+key+" must contain numbers");
                                result.push_back(value.get<double>());
                            }
                            return result;
                        };
                        efficiency_map.emplace(numbers("speed_ratios"),numbers("mass_flow_ratios"),numbers("isentropic_efficiencies"));
                    } else if (connection.contains("efficiency_map")) fail(context + " constant efficiency may not contain efficiency_map");
                    const std::string wetness = connection.contains("wetness_correction")
                        ? require_string(connection,"wetness_correction",context) : "inlet_quality";
                    if (wetness != "inlet_quality" && wetness != "included_in_efficiency")
                        fail(context + ".wetness_correction must be inlet_quality or included_in_efficiency");
                    if (wetness == "included_in_efficiency" && connection.contains("wetness_efficiency_loss_coefficient"))
                        fail(context + " efficiency already includes wetness; remove wetness_efficiency_loss_coefficient");
                    compiled.network.equation_blocks.push_back(
                        devices::make_steam_turbine_stage_group_equation_block({
                            .inlet = inlet,
                            .outlet = outlet,
                            .shaft = shaft_endpoint,
                            .design_inlet_pressure_pa = require_number(
                                connection, "design_inlet_pressure_pa", context),
                            .design_outlet_pressure_pa = require_number(
                                connection, "design_outlet_pressure_pa", context),
                            .design_inlet_temperature_k = require_number(
                                connection, "design_inlet_temperature_k", context),
                            .design_mass_flow_kg_s = require_number(
                                connection, "design_mass_flow_kg_s", context),
                            .isentropic_efficiency = efficiency_map ? 1.0 : require_number(
                                connection, "isentropic_efficiency", context),
                            .mechanical_efficiency = require_number(
                                connection, "mechanical_efficiency", context),
                            .inlet_wet_steam_alarm_quality = require_number(
                                connection, "inlet_wet_steam_alarm_quality",
                                context),
                            .inlet_wet_steam_trip_quality = require_number(
                                connection, "inlet_wet_steam_trip_quality",
                                context),
                            .minimum_exhaust_quality = require_number(
                                connection, "minimum_exhaust_quality", context),
                            .wetness_efficiency_loss_coefficient =
                                wetness == "included_in_efficiency" ? 0.0 : require_number(
                                    connection,
                                    "wetness_efficiency_loss_coefficient",
                                    context),
                            .maximum_mass_flow_kg_s = require_number(
                                connection, "maximum_mass_flow_kg_s", context),
                            .maximum_torque_nm = require_number(
                                connection, "maximum_torque_nm", context),
                            .nominal_speed_rad_s =
                                resolve_rotational_speed_rad_s_input(
                                    connection, "nominal_speed_rpm",
                                    "nominal_speed_rad_s", context),
                            .efficiency_map = std::move(efficiency_map),
                            .efficiency_includes_wetness = wetness == "included_in_efficiency",
                            .mass_flow_device_value = next_connection_device_value,
                            .torque_device_value =
                                next_connection_device_value + 1U,
                        }));
                } else {
                    const Json& characteristic = require_field(
                        connection, "characteristic", context);
                    compiled.network.equation_blocks.push_back(
                        devices::make_centrifugal_pump_equation_block({
                            .inlet = inlet,
                            .outlet = outlet,
                            .shaft = shaft_endpoint,
                            .characteristic = parse_pump_characteristic(characteristic, context + ".characteristic"),
                            .hydraulic_efficiency = require_number(
                                connection, "hydraulic_efficiency", context),
                            .minimum_liquid_mass_fraction = require_number(
                                connection, "minimum_liquid_mass_fraction",
                                context),
                            .maximum_mass_flow_kg_s = require_number(
                                connection, "maximum_mass_flow_kg_s", context),
                            .maximum_torque_nm = require_number(
                                connection, "maximum_torque_nm", context),
                            .nominal_speed_rad_s =
                                resolve_rotational_speed_rad_s_input(
                                    connection, "nominal_speed_rpm",
                                    "nominal_speed_rad_s", context),
                            .design_required_npsh_m =
                                connection.contains("design_required_npsh_m")
                                ? require_number(
                                      connection,
                                      "design_required_npsh_m",
                                      context)
                                : 0.0,
                            .minimum_cavitation_head_factor =
                                connection.contains(
                                    "minimum_cavitation_head_factor")
                                ? require_number(
                                      connection,
                                      "minimum_cavitation_head_factor",
                                      context)
                                : 0.1,
                            .npsh_reference_volume_flow_m3_s = connection.contains("npsh_reference_volume_flow_m3_s")
                                ? require_number(connection,"npsh_reference_volume_flow_m3_s",context) : 0.0,
                            .npsh_reference_speed_rad_s = connection.contains("npsh_reference_speed_rpm")
                                ? require_number(connection,"npsh_reference_speed_rpm",context) * (2.0*std::acos(-1.0)/60.0) : 0.0,
                            .mass_flow_device_value = next_connection_device_value,
                            .torque_device_value =
                                next_connection_device_value + 1U,
                        }));
                }
            } catch (const std::exception& error) {
                fail(context + " parameters are invalid: " + error.what());
            }
        }
        next_connection_device_value +=
            compiled.network.equation_blocks.back()->descriptor().variables.size();
        compiled.device_ids.push_back(id);
        compiled.device_fluid_system_ids.push_back(
            connection_fluid_system_id);
        compiled.connection_ids.push_back(id);
        compiled.connection_fluid_system_ids.push_back(
            connection_fluid_system_id);
    }

    const auto require_same_fluid_system = [&](const auto& first,
                                               const auto& second,
                                               const std::string& context) {
        if (first.fluid_system_id.empty() || second.fluid_system_id.empty() ||
            first.fluid_system_id != second.fluid_system_id) {
            fail(context + " must use the same fluid system at its inlet and outlet");
        }
    };
    for (const auto& block : compiled.network.equation_blocks) {
        if (const auto* steam_generator = dynamic_cast<const
                devices::OnceThroughSteamGeneratorEquationBlockDefinition*>(
                block.get())) {
            const auto& parameters = steam_generator->parameters();
            require_same_fluid_system(
                parameters.primary_in, parameters.primary_out,
                "once-through steam generator primary side");
            require_same_fluid_system(
                parameters.feedwater_in, parameters.steam_out,
                "once-through steam generator secondary side");
        } else if (const auto* pwr_steam_generator = dynamic_cast<const
                       devices::PwrUTubeSteamGeneratorEquationBlockDefinition*>(
                       block.get())) {
            const auto& parameters = pwr_steam_generator->parameters();
            require_same_fluid_system(
                parameters.primary_in, parameters.primary_out,
                "PWR U-tube steam generator primary side");
            require_same_fluid_system(
                parameters.feedwater_in, parameters.steam_out,
                "PWR U-tube steam generator secondary side");
            require_same_fluid_system(
                parameters.feedwater_in, parameters.blowdown_out,
                "PWR U-tube steam generator secondary/blowdown side");
        } else if (const auto* heat_exchanger = dynamic_cast<const
                       devices::TwoStreamHeatExchangerEquationBlockDefinition*>(
                       block.get())) {
            const auto& parameters = heat_exchanger->parameters();
            require_same_fluid_system(
                parameters.hot_inlet, parameters.hot_outlet,
                "two-stream heat exchanger hot side");
            require_same_fluid_system(
                parameters.cold_inlet, parameters.cold_outlet,
                "two-stream heat exchanger cold side");
        } else if (const auto* condenser = dynamic_cast<const
                       devices::ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                       block.get())) {
            const auto& parameters = condenser->parameters();
            require_same_fluid_system(
                parameters.exhaust_steam_in, parameters.condensate_out,
                "shell-and-tube condenser shell side");
            require_same_fluid_system(
                parameters.cooling_water_in, parameters.cooling_water_out,
                "shell-and-tube condenser cooling-water side");
        }
    }

    if (model_document.contains("boundary_ports")) {
        const Json& boundary_ports = model_document.at("boundary_ports");
        require_array(boundary_ports, "model.boundary_ports");
        if (boundary_ports.size() > nodes.size() + flows.size()) {
            fail("model boundary-port count exceeds the compiled topology");
        }
        std::unordered_set<std::string> boundary_ids;
        std::unordered_set<std::size_t> boundary_nodes;
        std::unordered_set<std::size_t> boundary_flows;
        compiled.boundary_ports.reserve(boundary_ports.size());
        for (std::size_t index = 0; index < boundary_ports.size(); ++index) {
            const Json& boundary = boundary_ports[index];
            const std::string context =
                "model.boundary_ports[" + std::to_string(index) + "]";
            const std::string kind = require_string(boundary, "kind", context);
            if (kind == "prescribed_state") {
                require_only_fields(boundary, {"id", "kind", "pipe_segment"}, context);
            } else if (kind == "prescribed_flow_state") {
                require_only_fields(
                    boundary, {"id", "kind", "pipe_segment", "flow_path"}, context);
            } else {
                fail(context + " has an unsupported boundary kind: " + kind);
            }
            const std::string id = require_string(boundary, "id", context);
            validate_id(id, context);
            if (!boundary_ids.insert(id).second) {
                fail("duplicate boundary-port id: " + id);
            }
            const std::string node_id = require_string(boundary, "pipe_segment", context);
            if (!node_indices.contains(node_id)) {
                fail(context + " references an unknown pipe segment: " + node_id);
            }
            const std::size_t node_index = node_indices.at(node_id);
            if (!boundary_nodes.insert(node_index).second) {
                fail(context + " duplicates a prescribed-state node");
            }
            BoundaryPort port{
                .id = id,
                .kind = kind == "prescribed_flow_state"
                    ? BoundaryPortKind::prescribed_flow_state
                    : BoundaryPortKind::prescribed_state,
                .node_index = node_index,
            };
            if (port.kind == BoundaryPortKind::prescribed_flow_state) {
                const std::string flow_id =
                    require_string(boundary, "flow_path", context);
                if (!flow_indices.contains(flow_id)) {
                    fail(context + " references an unknown flow path: " + flow_id);
                }
                const std::size_t flow_index = flow_indices.at(flow_id);
                if (!boundary_flows.insert(flow_index).second) {
                    fail(context + " duplicates a prescribed-flow path");
                }
                const solver::FlowConnection connection =
                    compiled.network.flows[flow_index].connection;
                if (connection.from_node != node_index &&
                    connection.to_node != node_index) {
                    fail(context + " flow_path is not incident on its boundary node");
                }
                port.flow_index = flow_index;
            }
            compiled.boundary_ports.push_back(std::move(port));
        }
    }

    require_only_fields(
        initial_condition_document,
        {"schema_version", "units", "pipe_segment_states", "flow_states", "wall_states",
         "device_states", "connection_states"},
        "initial_condition");
    require_schema_version(initial_condition_document, "initial_condition");
    require_exact_string(initial_condition_document, "units", "SI", "initial_condition");
    const Json& node_states =
        require_field(initial_condition_document, "pipe_segment_states", "initial_condition");
    const Json& flow_states =
        require_field(initial_condition_document, "flow_states", "initial_condition");
    const Json empty_wall_states = Json::array();
    const Json& wall_states = initial_condition_document.contains("wall_states")
        ? initial_condition_document.at("wall_states")
        : empty_wall_states;
    const Json empty_device_states = Json::array();
    const Json& device_states = initial_condition_document.contains("device_states")
        ? initial_condition_document.at("device_states")
        : empty_device_states;
    const Json empty_connection_states = Json::array();
    const Json& connection_states =
        initial_condition_document.contains("connection_states")
        ? initial_condition_document.at("connection_states")
        : empty_connection_states;
    require_array(node_states, "initial_condition.pipe_segment_states");
    require_array(flow_states, "initial_condition.flow_states");
    require_array(wall_states, "initial_condition.wall_states");
    require_array(device_states, "initial_condition.device_states");
    require_array(connection_states, "initial_condition.connection_states");
    if (node_states.size() != nodes.size() || flow_states.size() != flows.size() ||
        wall_states.size() != heat_walls.size() ||
        device_states.size() != device_documents.size() ||
        connection_states.size() != connection_documents.size()) {
        fail("initial-condition state counts do not match the compiled model");
    }

    compiled.initial_state.nodes.resize(nodes.size());
    compiled.initial_state.flows.resize(flows.size());
    compiled.initial_state.walls.resize(heat_walls.size());
    compiled.initial_state.device_values.resize(
        solver::equation_block_value_count(compiled.network.equation_blocks));
    std::vector<std::size_t> device_value_offsets;
    device_value_offsets.reserve(compiled.network.equation_blocks.size());
    std::size_t next_device_value = 0U;
    for (const auto& definition : compiled.network.equation_blocks) {
        device_value_offsets.push_back(next_device_value);
        next_device_value += definition->descriptor().variables.size();
    }
    std::unordered_set<std::string> seen_nodes;
    for (std::size_t index = 0; index < node_states.size(); ++index) {
        const Json& state = node_states[index];
        const std::string context =
            "initial_condition.pipe_segment_states[" + std::to_string(index) + "]";
        require_only_fields(
            state,
            {"id", "state_basis", "pressure_pa", "void_fraction",
             "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg", "temperature_k",
             "vapor_temperature_k", "liquid_temperature_k",
             "equilibrium_vapor_mass_fraction"},
            context);
        const std::string id = require_string(state, "id", context);
        if (!node_indices.contains(id) || !seen_nodes.insert(id).second) {
            fail(context + " has an unknown or duplicate pipe-segment id: " + id);
        }
        core::NodeState value;
        const std::size_t node_index = node_indices.at(id);
        try {
            const ResolvedFluidSystem& system = require_fluid_system(
                fluid_systems,
                compiled.node_fluid_system_ids[node_index], context,
                solver::FluidMedium::water_steam);
            value = resolve_node_state_input(
                state, context, *system.property_backend,
                *system.phase_property_backend);
        } catch (const std::exception& error) {
            fail(error.what());
        }
        const solver::NodePhaseConstraint phase_constraint =
            compiled.network.nodes[node_index].phase_constraint;
        if (phase_constraint == solver::NodePhaseConstraint::liquid_only &&
            value.void_fraction > 1.0e-10) {
            fail(context +
                 " must be liquid because model.pipe_segments phase_constraint is liquid_only");
        }
        if (phase_constraint == solver::NodePhaseConstraint::vapor_only &&
            1.0 - value.void_fraction > 1.0e-10) {
            fail(context +
                 " must be vapor because model.pipe_segments phase_constraint is vapor_only");
        }
        compiled.initial_state.nodes[node_index] = value;
    }

    std::unordered_set<std::string> seen_flows;
    for (std::size_t index = 0; index < flow_states.size(); ++index) {
        const Json& state = flow_states[index];
        const std::string context =
            "initial_condition.flow_states[" + std::to_string(index) + "]";
        require_only_fields(
            state,
            {"id", "mass_flow_kg_s", "mixture_velocity_m_s",
             "velocity_reference_pipe_segment"},
            context);
        const std::string id = require_string(state, "id", context);
        if (!flow_indices.contains(id) || !seen_flows.insert(id).second) {
            fail(context + " has an unknown or duplicate flow id: " + id);
        }
        const std::size_t flow_index = flow_indices.at(id);
        const solver::FlowConnection connection =
            compiled.network.flows[flow_index].connection;
        std::size_t reference_node_index = connection.from_node;
        if (state.contains("mixture_velocity_m_s")) {
            const std::string reference_node =
                require_string(state, "velocity_reference_pipe_segment", context);
            if (!node_indices.contains(reference_node)) {
                fail(context + " velocity_reference_pipe_segment is unknown: " + reference_node);
            }
            reference_node_index = node_indices.at(reference_node);
            if (reference_node_index != connection.from_node &&
                reference_node_index != connection.to_node) {
                fail(context + " velocity_reference_pipe_segment must be a flow endpoint");
            }
        } else if (state.contains("velocity_reference_pipe_segment")) {
            fail(context +
                 " velocity_reference_pipe_segment is only valid with mixture_velocity_m_s");
        }
        double mass_flow = 0.0;
        try {
            mass_flow = resolve_mass_flow_input(
                state,
                compiled.network.flows[flow_index].geometry.area_m2,
                compiled.initial_state.nodes[reference_node_index],
                context,
                *compiled.network.node_phase_property_backends[
                    reference_node_index]);
        } catch (const std::exception& error) {
            fail(error.what());
        }
        const double mass_flux =
            mass_flow / compiled.network.flows[flow_index].geometry.area_m2;
        if (std::abs(mass_flux) > physics::maximum_allowed_mass_flux_kg_m2_s) {
            fail(context + " mass flux exceeds the frozen domain");
        }
        compiled.initial_state.flows[flow_index] =
            core::FlowState{.mass_flow_kg_s = mass_flow};
    }

    std::unordered_set<std::string> seen_walls;
    for (std::size_t index = 0; index < wall_states.size(); ++index) {
        const Json& state = wall_states[index];
        const std::string context =
            "initial_condition.wall_states[" + std::to_string(index) + "]";
        require_only_fields(state, {"id", "temperature_k"}, context);
        const std::string id = require_string(state, "id", context);
        if (!wall_indices.contains(id) || !seen_walls.insert(id).second) {
            fail(context + " has an unknown or duplicate heat-wall id: " + id);
        }
        const double temperature = require_number(state, "temperature_k", context);
        if (temperature < 250.0 || temperature > 2000.0) {
            fail(context + " temperature_k must be in [250,2000]");
        }
        compiled.initial_state.walls[wall_indices.at(id)] =
            core::WallState{.temperature_k = temperature};
    }

    std::unordered_set<std::string> seen_devices;
    for (std::size_t index = 0; index < device_states.size(); ++index) {
        const Json& state = device_states[index];
        const std::string context =
            "initial_condition.device_states[" + std::to_string(index) + "]";
        const std::string id = require_string(state, "id", context);
        if (!device_indices.contains(id) || !seen_devices.insert(id).second) {
            fail(context + " has an unknown or duplicate device id: " + id);
        }
        const std::size_t block = device_indices.at(id);
        const std::size_t value_begin = device_value_offsets[block];
        const solver::EquationBlockDescriptor& descriptor =
            compiled.network.equation_blocks[block]->descriptor();
        const auto component_system =
            component_fluid_system_ids.find(id);
        const ResolvedFluidSystem* component_system_definition =
            component_system == component_fluid_system_ids.end()
            ? nullptr
            : &require_fluid_system_any(
                  fluid_systems, component_system->second, context);
        const ResolvedFluidSystem* water_system =
            component_system_definition != nullptr &&
                    component_system_definition->definition.medium ==
                        solver::FluidMedium::water_steam
            ? component_system_definition
            : nullptr;
        if (descriptor.type_id == "electric_motor_v1" || descriptor.type_id == "resistive_generator_v1") {
            require_only_fields(state,{"id","speed_rpm"},context);
            const double speed=require_number(state,"speed_rpm",context)*2.*3.14159265358979323846/60.;
            if(speed<descriptor.variables[0].minimum || speed>descriptor.variables[0].maximum)
                fail(context+" speed outside electrical machine limits");
            compiled.initial_state.device_values[value_begin]=speed;
        } else if (descriptor.type_id == "reactor_point_kinetics_v1" || descriptor.type_id == "heat_pipe_v1") {
            try {
                const auto values = reactor_heat_pipe_initial_values(*compiled.network.equation_blocks[block],state);
                std::copy(values.begin(),values.end(),compiled.initial_state.device_values.begin()+value_begin);
            } catch(const std::exception& error) { fail(context+": "+error.what()); }
        } else if (descriptor.type_id == "actuated_regulating_valve_v1") {
            require_only_fields(state, {"id", "opening"}, context);
            const double opening = require_number(state, "opening", context);
            if (opening < descriptor.variables[0].minimum ||
                opening > descriptor.variables[0].maximum) {
                fail(context + " opening is outside the device travel limits");
            }
            compiled.initial_state.device_values[value_begin] = opening;
        } else if (descriptor.type_id == "check_valve_v1") {
            require_only_fields(state, {"id", "open"}, context);
            const Json& open = require_field(state, "open", context);
            if (!open.is_boolean()) {
                fail(context + " open must be boolean");
            }
            compiled.initial_state.device_values[value_begin] =
                open.get<bool>() ? 1.0 : 0.0;
            compiled.initial_state.device_values[value_begin + 1U] = 0.0;
            compiled.initial_state.device_values[value_begin + 2U] = 0.0;
        } else if (descriptor.type_id ==
                   "double_inertia_torsional_shaft_v1") {
            require_only_fields(
                state,
                 {"id", "driver_speed_rpm", "load_speed_rpm",
                  "driver_speed_rad_s", "load_speed_rad_s",
                  "relative_angle_rad",
                  "driver_brake_reaction_torque_nm",
                  "load_brake_reaction_torque_nm",
                  "brake_command_state", "brake_locked_state"},
                 context);
            const std::array<double, 7> values{
                resolve_rotational_speed_rad_s_input(
                    state, "driver_speed_rpm", "driver_speed_rad_s", context),
                resolve_rotational_speed_rad_s_input(
                    state, "load_speed_rpm", "load_speed_rad_s", context),
                require_number(state, "relative_angle_rad", context),
                state.contains("driver_brake_reaction_torque_nm")
                    ? require_number(
                          state, "driver_brake_reaction_torque_nm", context)
                    : 0.0,
                state.contains("load_brake_reaction_torque_nm")
                    ? require_number(
                          state, "load_brake_reaction_torque_nm", context)
                    : 0.0,
                state.contains("brake_command_state")
                    ? require_number(state, "brake_command_state", context)
                    : 0.0,
                state.contains("brake_locked_state")
                    ? require_number(state, "brake_locked_state", context)
                    : 0.0,
            };
            const std::array<std::string_view, 7> engineering_fields{
                "driver_speed_rpm", "load_speed_rpm", "relative_angle_rad",
                "driver_brake_reaction_torque_nm",
                "load_brake_reaction_torque_nm",
                "brake_command_state", "brake_locked_state"};
            for (std::size_t variable = 0U; variable < values.size(); ++variable) {
                const double value = values[variable];
                if (value < descriptor.variables[variable].minimum ||
                    value > descriptor.variables[variable].maximum) {
                    fail(context + " " +
                         std::string(engineering_fields[variable]) +
                         " is outside the device-state limits");
                }
                compiled.initial_state.device_values[value_begin + variable] = value;
            }
        } else if (descriptor.type_id == "immersed_reboiler_v1") {
            require_only_fields(state,{"id","hot","cold","wall_temperature_k","heat_flow_w"},context);
            const auto& parameters = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition&>(
                *compiled.network.equation_blocks[block]).parameters();
            for (std::size_t side_index=0;side_index<2;++side_index) {
                const auto& side=side_index==0?parameters.hot:parameters.cold;
                const std::string name=side_index==0?"hot":"cold";
                const auto& input=require_field(state,name,context);
                require_only_fields(input,{"state_basis","pressure_pa","temperature_k","void_fraction",
                    "vapor_temperature_k","liquid_temperature_k","equilibrium_vapor_mass_fraction",
                    "vapor_enthalpy_j_kg","liquid_enthalpy_j_kg"},context+"."+name);
                const auto& system=require_fluid_system(fluid_systems,side.fluid_system_id,context,solver::FluidMedium::water_steam);
                core::NodeState resolved;
                try { resolved=resolve_node_state_input(input,context+"."+name,*system.property_backend,*system.phase_property_backend); }
                catch(const std::exception& error) { fail(context+"."+name+": "+error.what()); }
                const std::array<double,4> values{resolved.pressure_pa,resolved.void_fraction,resolved.vapor_enthalpy_j_kg,resolved.liquid_enthalpy_j_kg};
                std::copy(values.begin(),values.end(),compiled.initial_state.device_values.begin()+value_begin+side_index*4);
            }
            compiled.initial_state.device_values[value_begin+8]=require_number(state,"wall_temperature_k",context);
            if (state.contains("heat_flow_w")) {
                const auto& heat=state.at("heat_flow_w");
                if(!heat.is_array()||heat.size()!=4) fail(context+".heat_flow_w must contain exactly four internal heat-flow guesses");
                for(std::size_t i=0;i<4;++i) {
                    if(!heat[i].is_number()||!std::isfinite(heat[i].get<double>())) fail(context+".heat_flow_w must be finite numbers");
                    compiled.initial_state.device_values[value_begin+9+i]=heat[i].get<double>();
                }
            }
            for(std::size_t i=0;i<13;++i) {
                const double value=compiled.initial_state.device_values[value_begin+i];
                if(value<descriptor.variables[i].minimum||value>descriptor.variables[i].maximum)
                    fail(context+" resolved "+descriptor.variables[i].id+" is outside the device-state limits");
            }
        } else if (descriptor.type_id == "two_phase_control_volume_v1") {
            require_only_fields(
                state,
                {"id", "state_basis", "pressure_pa", "temperature_k",
                 "vapor_temperature_k", "liquid_temperature_k",
                 "equilibrium_vapor_mass_fraction", "void_fraction",
                 "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg"},
                context);
            core::NodeState control_volume_state;
            try {
                control_volume_state =
                    resolve_node_state_input(
                        state, context, *water_system->property_backend,
                        *water_system->phase_property_backend);
            } catch (const std::exception& error) {
                fail(error.what());
            }
            const std::array<double, 4> values{
                control_volume_state.pressure_pa,
                control_volume_state.void_fraction,
                control_volume_state.vapor_enthalpy_j_kg,
                control_volume_state.liquid_enthalpy_j_kg,
            };
            for (std::size_t variable = 0U; variable < values.size(); ++variable) {
                const double value = values[variable];
                if (value < descriptor.variables[variable].minimum ||
                    value > descriptor.variables[variable].maximum) {
                    fail(context + " resolved " +
                         descriptor.variables[variable].id +
                         " is outside the device-state limits");
                }
                compiled.initial_state.device_values[value_begin + variable] = value;
            }
            try {
                static_cast<void>(water_system->phase_property_backend->evaluate({
                    thermo::Phase::vapor,
                    compiled.initial_state.device_values[value_begin],
                    compiled.initial_state.device_values[value_begin + 2U],
                }));
                static_cast<void>(water_system->phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    compiled.initial_state.device_values[value_begin],
                    compiled.initial_state.device_values[value_begin + 3U],
                }));
            } catch (const std::exception& error) {
                fail(context + " thermodynamic state is invalid: " + error.what());
            }
        } else if (descriptor.type_id ==
                       "single_phase_compressible_control_volume_v1" ||
                   descriptor.type_id == "electric_heater_v1" || descriptor.type_id == "single_phase_heat_receiver_v1") {
            if (descriptor.type_id == "electric_heater_v1" || descriptor.type_id == "single_phase_heat_receiver_v1") {
                require_only_fields(
                    state,
                    {"id", "state_basis", "pressure_pa", "temperature_k",
                     "specific_enthalpy_j_kg", "structure_temperature_k"},
                    context);
            } else {
                require_only_fields(
                    state,
                    {"id", "state_basis", "pressure_pa", "temperature_k",
                     "specific_enthalpy_j_kg"},
                    context);
            }
            const auto* control_volume = dynamic_cast<const devices::
                SinglePhaseCompressibleControlVolumeEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (control_volume == nullptr) {
                fail(context +
                     " single-phase compressible definition is unavailable");
            }
            try {
                const thermo::PressureEnthalpyPoint resolved =
                    resolve_single_phase_state_input(
                        state, context,
                        *control_volume->parameters().property_backend);
                const std::array<double, 2> values{
                    resolved.pressure_pa, resolved.specific_enthalpy_j_kg};
                for (std::size_t variable = 0U;
                     variable < values.size(); ++variable) {
                    if (values[variable] < descriptor.variables[variable].minimum ||
                        values[variable] > descriptor.variables[variable].maximum) {
                        fail(context + " resolved " +
                             descriptor.variables[variable].id +
                             " is outside the device-state limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + variable] = values[variable];
                }
                if (descriptor.variables.size() > values.size()) {
                    const double structure_temperature_k =
                        state.contains("structure_temperature_k")
                        ? require_number(
                              state, "structure_temperature_k", context)
                        : control_volume->parameters().property_backend
                              ->evaluate(resolved)
                              .temperature_k;
                    const auto& variable = descriptor.variables[2U];
                    if (structure_temperature_k < variable.minimum ||
                        structure_temperature_k > variable.maximum) {
                        fail(context + " resolved " + variable.id +
                             " is outside the device-state limits");
                    }
                    compiled.initial_state.device_values[value_begin + 2U] =
                        structure_temperature_k;
                }
            } catch (const std::exception& error) {
                fail(context + " thermodynamic state is invalid: " +
                     error.what());
            }
        } else if (descriptor.type_id == "surge_tank_v1") {
            require_only_fields(
                state,
                {"id", "cover_gas_pressure_pa", "liquid_level_m",
                 "liquid_temperature_k"},
                context);
            const auto* tank = dynamic_cast<const
                devices::SurgeTankEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (tank == nullptr) {
                fail(context + " surge-tank definition is unavailable");
            }
            const devices::SurgeTankParameters& parameters =
                tank->parameters();
            try {
                const double pressure = require_number(
                    state, "cover_gas_pressure_pa", context);
                const double level = require_number(
                    state, "liquid_level_m", context);
                Json liquid_state{
                    {"pressure_pa", pressure},
                    {"state_basis", "pressure_temperature"},
                    {"temperature_k", require_number(
                        state, "liquid_temperature_k", context)},
                };
                const thermo::PressureEnthalpyPoint resolved =
                    resolve_single_phase_state_input(
                        liquid_state, context + ".liquid_state",
                        *water_system->property_backend);
                const double enthalpy = resolved.specific_enthalpy_j_kg;
                const std::array<double, 3> values{pressure, level, enthalpy};
                for (std::size_t variable = 0U;
                     variable < values.size(); ++variable) {
                    if (values[variable] < descriptor.variables[variable].minimum ||
                        values[variable] > descriptor.variables[variable].maximum) {
                        fail(context + " resolved " +
                             descriptor.variables[variable].id +
                             " is outside the device-state limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + variable] = values[variable];
                }
                const thermo::PhaseState liquid =
                    water_system->phase_property_backend->evaluate({
                        thermo::Phase::liquid, pressure, enthalpy});
                for (std::size_t port = 0U;
                     port < parameters.fluid_ports.size(); ++port) {
                    const double submergence =
                        level -
                        (parameters.fluid_ports[port].elevation_m -
                         parameters.bottom_elevation_m);
                    const double port_pressure =
                        pressure +
                        liquid.density_kg_m3 * 9.80665 * submergence;
                    const std::size_t port_value =
                        value_begin + 3U + port;
                    if (port_pressure <
                            descriptor.variables[3U + port].minimum ||
                        port_pressure >
                            descriptor.variables[3U + port].maximum) {
                        fail(context +
                             " derived port pressure is outside the state limits");
                    }
                    compiled.initial_state.device_values[port_value] =
                        port_pressure;
                    static_cast<void>(water_system->phase_property_backend->evaluate({
                        thermo::Phase::liquid,
                        port_pressure,
                        enthalpy}));
                    static_cast<void>(water_system->phase_property_backend->evaluate({
                        thermo::Phase::vapor,
                        port_pressure,
                        parameters.port_protocol_vapor_enthalpy_j_kg}));
                }
                const std::size_t alpha =
                    value_begin + 3U + parameters.fluid_ports.size();
                compiled.initial_state.device_values[alpha] = 1.0e-8;
                compiled.initial_state.device_values[alpha + 1U] =
                    parameters.port_protocol_vapor_enthalpy_j_kg;
            } catch (const std::exception& error) {
                fail(context + " thermodynamic state is invalid: " +
                     error.what());
            }
        } else if (descriptor.type_id == "deaerator_v1" ||
                   descriptor.type_id == "flash_tank_v1") {
            require_only_fields(
                state,
                {"id", "pressure_pa", "liquid_level_fraction"},
                context);
            const auto* deaerator = dynamic_cast<const
                devices::DeaeratorEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (deaerator == nullptr) {
                fail(context + " two-phase vessel definition is unavailable");
            }
            const devices::DeaeratorParameters& parameters =
                deaerator->parameters();
            try {
                const double pressure_value = require_number(
                    state, "pressure_pa", context);
                const double level_fraction = require_number(
                    state, "liquid_level_fraction", context);
                if (level_fraction < 0.0 || level_fraction > 1.0) {
                    fail(context +
                         " liquid_level_fraction must be within [0, 1]");
                }
                const double level_value =
                    parameters.minimum_liquid_level_m + level_fraction *
                    (parameters.maximum_liquid_level_m -
                     parameters.minimum_liquid_level_m);
                const auto saturation =
                    parameters.phase_property_backend->evaluate_saturation(
                        pressure_value);
                const auto saturated_liquid =
                    parameters.phase_property_backend->evaluate({
                        thermo::Phase::liquid,
                        pressure_value,
                        saturation.liquid_enthalpy_j_kg,
                    });
                const double liquid_h =
                    saturation.liquid_enthalpy_j_kg -
                    saturated_liquid.specific_heat_cp_j_kg_k *
                        parameters.liquid_subcooling_k;
                std::vector<double>
                    values{
                        pressure_value,
                        level_value,
                        liquid_h,
                        saturation.vapor_enthalpy_j_kg,
                        1.0e-8,
                        1.0 - 1.0e-8,
                    };
                if (parameters.liquid_outlet_elevation_m) {
                    const auto liquid = parameters.phase_property_backend->evaluate({
                        thermo::Phase::liquid, pressure_value, liquid_h});
                    values.push_back(pressure_value + liquid.density_kg_m3 *
                        9.80665 * (level_value - *parameters.liquid_outlet_elevation_m));
                }
                for (std::size_t variable = 0U;
                     variable < values.size(); ++variable) {
                    if (values[variable] <
                            descriptor.variables[variable].minimum ||
                        values[variable] >
                            descriptor.variables[variable].maximum) {
                        fail(context + " resolved " +
                             descriptor.variables[variable].id +
                             " is outside the device-state limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + variable] = values[variable];
                }
            } catch (const ModelCompileError&) {
                throw;
            } catch (const std::exception& error) {
                fail(context + " thermodynamic state is invalid: " +
                     error.what());
            }
        } else if (descriptor.type_id == "thermal_capacitance_v1") {
            require_only_fields(state, {"id", "temperature_k"}, context);
            const double temperature =
                require_number(state, "temperature_k", context);
            if (temperature < descriptor.variables[0].minimum ||
                temperature > descriptor.variables[0].maximum) {
                fail(context +
                     " temperature_k is outside the device-state limits");
            }
            compiled.initial_state.device_values[value_begin] = temperature;
        } else {
            fail(context + " targets an unsupported device type");
        }
    }

    std::unordered_set<std::string> seen_connections;
    for (std::size_t index = 0U; index < connection_states.size(); ++index) {
        const Json& state = connection_states[index];
        const std::string context =
            "initial_condition.connection_states[" + std::to_string(index) + "]";
        const std::string id = require_string(state, "id", context);
        if (!connection_indices.contains(id) ||
            !seen_connections.insert(id).second) {
            fail(context + " has an unknown or duplicate connection id: " + id);
        }
        const std::size_t block = connection_indices.at(id);
        const std::size_t value_begin = device_value_offsets[block];
        const solver::EquationBlockVariableDefinition& variable =
            compiled.network.equation_blocks[block]->descriptor().variables.front();
        const std::string& type =
            compiled.network.equation_blocks[block]->descriptor().type_id;
        const std::string& connection_fluid_system_id =
            compiled.connection_fluid_system_ids[index];
        const ResolvedFluidSystem* connection_system_definition =
            connection_fluid_system_id.empty()
            ? nullptr
            : &require_fluid_system_any(
                  fluid_systems, connection_fluid_system_id, context);
        if (connection_system_definition == nullptr &&
            type == "once_through_steam_generator_v1") {
            const auto* steam_generator = dynamic_cast<const devices::
                OnceThroughSteamGeneratorEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (steam_generator == nullptr) {
                fail(context +
                     " once-through steam-generator definition is unavailable");
            }
            connection_system_definition = &require_fluid_system(
                fluid_systems,
                steam_generator->parameters().feedwater_in.fluid_system_id,
                context, solver::FluidMedium::water_steam);
        }
        const ResolvedFluidSystem* water_system =
            connection_system_definition != nullptr &&
                    connection_system_definition->definition.medium ==
                        solver::FluidMedium::water_steam
            ? connection_system_definition
            : nullptr;
        const auto two_phase_endpoint_pressure = [&] (
            const devices::TwoPhaseFluidEndpoint& endpoint) {
            return endpoint.kind == devices::TwoPhaseFluidEndpointKind::network_node
                ? compiled.initial_state.nodes.at(endpoint.node_index).pressure_pa
                : compiled.initial_state.device_values.at(
                      endpoint.device_value_indices[0U]);
        };
        const auto compressible_endpoint_pressure = [&] (
            const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
            return compiled.initial_state.device_values.at(
                endpoint.device_value_indices[0U]);
        };
        const auto uses_temperature_array = [&] (
            const Json& object,
            const std::string_view basis_field,
            const std::string_view temperature_field,
            const std::string_view enthalpy_field,
            const std::string_view state_context) {
            const bool has_temperature = object.contains(temperature_field);
            const bool has_enthalpy = object.contains(enthalpy_field);
            if (has_temperature == has_enthalpy) {
                fail(std::string(state_context) + " requires exactly one of " +
                     std::string(temperature_field) + " or " +
                     std::string(enthalpy_field));
            }
            const std::string inferred = has_temperature
                ? "pressure_temperature" : "pressure_specific_enthalpy";
            if (object.contains(basis_field) &&
                require_string(object, basis_field, state_context) != inferred) {
                fail(std::string(state_context) + "." +
                     std::string(basis_field) + " conflicts with supplied fields");
            }
            return has_temperature;
        };
        std::string_view field;
        if (type == "ideal_shaft_connection_v1") {
            require_only_fields(state, {"id", "transmitted_torque_nm"}, context);
            field = "transmitted_torque_nm";
        } else if (type == "steam_jet_air_ejector_v1" ||
                   type == "liquid_ring_vacuum_pump_v1") {
            require_only_fields(
                state,
                {"id", "noncondensable_extraction_mass_flow_kg_s"},
                context);
            field = "noncondensable_extraction_mass_flow_kg_s";
        } else if (type == "two_phase_flow_connection_v1") {
            require_only_fields(state, {"id", "mass_flow_kg_s"}, context);
            field = "mass_flow_kg_s";
        } else if (type ==
                   "single_phase_compressible_flow_connection_v1") {
            require_only_fields(state, {"id", "mass_flow_kg_s"}, context);
            field = "mass_flow_kg_s";
        } else if (type == "finite_thermal_connection_v1") {
            require_only_fields(state, {"id", "heat_flow_w"}, context);
            field = "heat_flow_w";
        } else if (type == "steam_turbine_stage_group_v1") {
            require_only_fields(
                state,
                {"id", "mass_flow_kg_s", "transmitted_torque_nm"},
                context);
            const double mass_flow =
                require_number(state, "mass_flow_kg_s", context);
            const double transmitted_torque =
                require_number(state, "transmitted_torque_nm", context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            if (mass_flow < descriptor.variables[0].minimum ||
                mass_flow > descriptor.variables[0].maximum ||
                transmitted_torque < descriptor.variables[1].minimum ||
                transmitted_torque > descriptor.variables[1].maximum) {
                fail(context + " turbine state is outside its effective domain");
            }
            compiled.initial_state.device_values[value_begin] = mass_flow;
            compiled.initial_state.device_values[value_begin + 1U] =
                transmitted_torque;
            continue;
        } else if (type == "moisture_separator_reheater_v1") {
            require_only_fields(
                state,
                {"id", "wet_steam_inlet_mass_flow_kg_s",
                 "separated_drain_mass_flow_kg_s",
                 "reheated_steam_mass_flow_kg_s",
                 "heating_steam_mass_flow_kg_s",
                 "heating_drain_mass_flow_kg_s"},
                context);
            const std::array<const char*, 5U> fields{
                "wet_steam_inlet_mass_flow_kg_s",
                "separated_drain_mass_flow_kg_s",
                "reheated_steam_mass_flow_kg_s",
                "heating_steam_mass_flow_kg_s",
                "heating_drain_mass_flow_kg_s",
            };
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            for (std::size_t item = 0U; item < fields.size(); ++item) {
                const double value = require_number(state, fields[item], context);
                if (value < descriptor.variables[item].minimum ||
                    value > descriptor.variables[item].maximum) {
                    fail(context + " moisture-separator-reheater state is outside its effective domain");
                }
                compiled.initial_state.device_values[value_begin + item] = value;
            }
            continue;
        } else if (type == "closed_feedwater_heater_v1") {
            const auto* heater_definition = dynamic_cast<const
                devices::ClosedFeedwaterHeaterEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (heater_definition == nullptr) {
                fail(context + " closed-feedwater-heater type mismatch");
            }
            const bool dynamic_shell = heater_definition->parameters().model ==
                devices::ClosedFeedwaterHeaterModel::dynamic_shell;
            if (dynamic_shell) {
                require_only_fields(
                    state,
                    {"id", "extraction_steam_mass_flow_kg_s",
                     "drain_mass_flow_kg_s",
                     "feedwater_inlet_mass_flow_kg_s",
                     "feedwater_outlet_mass_flow_kg_s",
                     "shell_pressure_pa", "drain_liquid_level_fraction"},
                    context);
            } else {
                require_only_fields(
                    state,
                    {"id", "extraction_steam_mass_flow_kg_s",
                     "drain_mass_flow_kg_s",
                     "feedwater_inlet_mass_flow_kg_s",
                     "feedwater_outlet_mass_flow_kg_s"},
                    context);
            }
            const std::array<const char*, 4U> fields{
                "extraction_steam_mass_flow_kg_s",
                "drain_mass_flow_kg_s",
                "feedwater_inlet_mass_flow_kg_s",
                "feedwater_outlet_mass_flow_kg_s",
            };
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            for (std::size_t item = 0U; item < fields.size(); ++item) {
                const double value = require_number(state, fields[item], context);
                if (value < descriptor.variables[item].minimum ||
                    value > descriptor.variables[item].maximum) {
                    fail(context +
                         " closed-feedwater-heater state is outside its effective domain");
                }
                compiled.initial_state.device_values[value_begin + item] = value;
            }
            if (dynamic_shell) {
                const auto& parameters = heater_definition->parameters();
                const double pressure_pa = require_number(
                    state, "shell_pressure_pa", context);
                const double level_fraction = require_number(
                    state, "drain_liquid_level_fraction", context);
                if (pressure_pa < parameters.minimum_shell_pressure_pa ||
                    pressure_pa > parameters.maximum_shell_pressure_pa ||
                    level_fraction < 0.0 || level_fraction > 1.0) {
                    fail(context +
                         " dynamic shell pressure or liquid level is outside "
                         "its effective domain");
                }
                const auto properties =
                    parameters.extraction_steam_in.phase_property_backend !=
                            nullptr
                    ? parameters.extraction_steam_in.phase_property_backend
                    : thermo::default_water_steam_phase_property_backend();
                const auto saturation =
                    properties->evaluate_saturation(pressure_pa);
                const auto saturated_liquid = properties->evaluate({
                    thermo::Phase::liquid,
                    pressure_pa,
                    saturation.liquid_enthalpy_j_kg,
                });
                const double liquid_enthalpy_j_kg =
                    saturation.liquid_enthalpy_j_kg -
                    saturated_liquid.specific_heat_cp_j_kg_k *
                        parameters.drain_subcooling_k;
                const double level_m = parameters.minimum_drain_level_m +
                    level_fraction *
                        (parameters.maximum_drain_level_m -
                         parameters.minimum_drain_level_m);
                compiled.initial_state.device_values[value_begin + 4U] =
                    pressure_pa;
                compiled.initial_state.device_values[value_begin + 5U] =
                    level_m;
                compiled.initial_state.device_values[value_begin + 6U] =
                    liquid_enthalpy_j_kg;
                compiled.initial_state.device_values[value_begin + 7U] =
                    saturation.vapor_enthalpy_j_kg;
            }
            continue;
        } else if (type == "centrifugal_pump_v1" ||
                   type == "compressible_gas_compressor_v1" ||
                   type == "compressible_gas_turbine_v1") {
            require_only_fields(
                state,
                {"id", "mass_flow_kg_s", "transmitted_torque_nm"},
                context);
            const double mass_flow =
                require_number(state, "mass_flow_kg_s", context);
            const double transmitted_torque =
                require_number(state, "transmitted_torque_nm", context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            if (mass_flow < descriptor.variables[0].minimum ||
                mass_flow > descriptor.variables[0].maximum ||
                transmitted_torque < descriptor.variables[1].minimum ||
                transmitted_torque > descriptor.variables[1].maximum) {
                fail(context + " rotating-machine state is outside its effective domain");
            }
            compiled.initial_state.device_values[value_begin] = mass_flow;
            compiled.initial_state.device_values[value_begin + 1U] =
                transmitted_torque;
            continue;
        } else if (type == "once_through_steam_generator_v1") {
            require_only_fields(
                state,
                {"id", "primary_mass_flow_kg_s",
                 "secondary_face_mass_flow_kg_s",
                 "secondary_segment_states",
                 "primary_state_basis",
                 "primary_segment_outlet_temperature_k",
                 "primary_segment_outlet_enthalpy_j_kg",
                 "wall_temperature_k"},
                context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const std::size_t segments =
                (descriptor.variables.size() - 2U) / 5U;
            const auto assign_array = [&] (
                const std::string_view name,
                const std::size_t offset,
                const std::size_t count) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != count) {
                    fail(context + "." + std::string(name) +
                         " length does not match segment_count");
                }
                for (std::size_t item = 0U; item < count; ++item) {
                    if (!values[item].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double numeric = values[item].get<double>();
                    const auto& variable = descriptor.variables[offset + item];
                    if (!std::isfinite(numeric) || numeric < variable.minimum ||
                        numeric > variable.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + item] = numeric;
                }
            };
            const double primary_flow = require_number(
                state, "primary_mass_flow_kg_s", context);
            if (primary_flow < descriptor.variables[0U].minimum ||
                primary_flow > descriptor.variables[0U].maximum) {
                fail(context + " primary flow is outside its limits");
            }
            compiled.initial_state.device_values[value_begin] = primary_flow;
            assign_array(
                "secondary_face_mass_flow_kg_s", 1U, segments + 1U);
            const Json& segment_states =
                require_field(state, "secondary_segment_states", context);
            require_array(segment_states, context + ".secondary_segment_states");
            if (segment_states.size() != segments) {
                fail(context +
                     ".secondary_segment_states length does not match segment_count");
            }
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                const std::string state_context =
                    context + ".secondary_segment_states[" +
                    std::to_string(segment) + "]";
                require_only_fields(
                    segment_states[segment],
                    {"state_basis", "pressure_pa", "temperature_k",
                     "vapor_temperature_k", "liquid_temperature_k",
                     "equilibrium_vapor_mass_fraction", "void_fraction",
                     "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg"},
                    state_context);
                const core::NodeState resolved = resolve_node_state_input(
                    segment_states[segment], state_context,
                    *water_system->property_backend,
                    *water_system->phase_property_backend);
                double mixture_enthalpy{};
                if (segment_states[segment].contains(
                        "equilibrium_vapor_mass_fraction")) {
                    const double quality = require_number(
                        segment_states[segment],
                        "equilibrium_vapor_mass_fraction", state_context);
                    mixture_enthalpy =
                        quality * resolved.vapor_enthalpy_j_kg +
                        (1.0 - quality) * resolved.liquid_enthalpy_j_kg;
                } else if (segment_states[segment].contains("void_fraction") &&
                           !segment_states[segment].contains(
                               "vapor_enthalpy_j_kg")) {
                    const thermo::SaturationState saturation =
                        water_system->phase_property_backend->evaluate_saturation(
                            resolved.pressure_pa);
                    const double vapor_mass = resolved.void_fraction *
                        saturation.vapor_density_kg_m3;
                    const double liquid_mass = (1.0 - resolved.void_fraction) *
                        saturation.liquid_density_kg_m3;
                    const double quality = vapor_mass / (vapor_mass + liquid_mass);
                    mixture_enthalpy =
                        quality * resolved.vapor_enthalpy_j_kg +
                        (1.0 - quality) * resolved.liquid_enthalpy_j_kg;
                } else if (resolved.void_fraction >= 1.0) {
                    mixture_enthalpy = resolved.vapor_enthalpy_j_kg;
                } else if (resolved.void_fraction <= 0.0) {
                    mixture_enthalpy = resolved.liquid_enthalpy_j_kg;
                } else {
                    fail(state_context +
                         " phase_ph is ambiguous for a mixed segment; use "
                         "pressure_void_fraction or pressure_equilibrium_quality");
                }
                const std::size_t pressure_offset = segments + 2U + segment;
                const std::size_t enthalpy_offset =
                    2U * segments + 2U + segment;
                if (resolved.pressure_pa <
                        descriptor.variables[pressure_offset].minimum ||
                    resolved.pressure_pa >
                        descriptor.variables[pressure_offset].maximum ||
                    mixture_enthalpy <
                        descriptor.variables[enthalpy_offset].minimum ||
                    mixture_enthalpy >
                        descriptor.variables[enthalpy_offset].maximum) {
                    fail(state_context +
                         " is outside the secondary segment limits");
                }
                compiled.initial_state.device_values[
                    value_begin + pressure_offset] = resolved.pressure_pa;
                compiled.initial_state.device_values[
                    value_begin + enthalpy_offset] = mixture_enthalpy;
            }
            const bool primary_uses_temperature = uses_temperature_array(
                state, "primary_state_basis",
                "primary_segment_outlet_temperature_k",
                "primary_segment_outlet_enthalpy_j_kg", context);
            if (primary_uses_temperature) {
                const Json& temperatures = require_field(
                    state, "primary_segment_outlet_temperature_k", context);
                require_array(
                    temperatures,
                    context + ".primary_segment_outlet_temperature_k");
                if (temperatures.size() != segments) {
                    fail(context +
                         ".primary_segment_outlet_temperature_k length does not match segment_count");
                }
                const auto* generator = dynamic_cast<const devices::
                    OnceThroughSteamGeneratorEquationBlockDefinition*>(
                        compiled.network.equation_blocks[block].get());
                const double pressure = 0.5 * (
                    two_phase_endpoint_pressure(generator->parameters().primary_in) +
                    two_phase_endpoint_pressure(generator->parameters().primary_out));
                for (std::size_t segment = 0U; segment < segments; ++segment) {
                    if (!temperatures[segment].is_number()) {
                        fail(context +
                             ".primary_segment_outlet_temperature_k entries must be numeric");
                    }
                    const double enthalpy = resolve_phase_specific_enthalpy_input(
                        pressure,
                        temperatures[segment].get<double>(),
                        thermo::Phase::liquid,
                        context + ".primary_segment_outlet_temperature_k[" +
                            std::to_string(segment) + "]",
                        *generator->parameters().primary_in.phase_property_backend);
                    const auto& definition = descriptor.variables[
                        3U * segments + 2U + segment];
                    if (enthalpy < definition.minimum || enthalpy > definition.maximum) {
                        fail(context +
                             ".primary_segment_outlet_temperature_k entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + 3U * segments + 2U + segment] = enthalpy;
                }
            } else {
                assign_array(
                    "primary_segment_outlet_enthalpy_j_kg",
                    3U * segments + 2U, segments);
            }
            assign_array(
                "wall_temperature_k", 4U * segments + 2U, segments);
            continue;
        } else if (type == "two_stream_heat_exchanger_v1" ||
                   type == "drain_cooler_v1" ||
                   type == "multi_medium_recuperator_v1" ||
                   type == "multi_medium_heat_exchanger_v1") {
            require_only_fields(
                state,
                {"id", "hot_mass_flow_kg_s", "cold_mass_flow_kg_s",
                 "hot_state_basis", "cold_state_basis",
                 "hot_segment_outlet_temperature_k",
                 "cold_segment_outlet_temperature_k",
                 "hot_segment_outlet_enthalpy_j_kg",
                 "cold_segment_outlet_enthalpy_j_kg",
                 "wall_temperature_k"},
                context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const std::size_t segments = (descriptor.variables.size() - 2U) / 3U;
            const auto assign_array = [&] (
                const std::string_view name,
                const std::size_t offset,
                const std::size_t count) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != count) {
                    fail(context + "." + std::string(name) +
                         " length does not match segment_count");
                }
                for (std::size_t item = 0U; item < count; ++item) {
                    if (!values[item].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double numeric = values[item].get<double>();
                    const auto& variable = descriptor.variables[offset + item];
                    if (!std::isfinite(numeric) || numeric < variable.minimum ||
                        numeric > variable.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + item] = numeric;
                }
            };
            const double hot_flow = require_number(
                state, "hot_mass_flow_kg_s", context);
            const double cold_flow = require_number(
                state, "cold_mass_flow_kg_s", context);
            if (hot_flow < descriptor.variables[0].minimum ||
                hot_flow > descriptor.variables[0].maximum ||
                cold_flow < descriptor.variables[1].minimum ||
                cold_flow > descriptor.variables[1].maximum) {
                fail(context + " heat-exchanger flow is outside its limits");
            }
            compiled.initial_state.device_values[value_begin] = hot_flow;
            compiled.initial_state.device_values[value_begin + 1U] = cold_flow;
            const auto assign_temperature_array = [&] (
                const std::string_view name,
                const std::size_t offset,
                const double pressure,
                const thermo::PropertyBackend& properties) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != segments) {
                    fail(context + "." + std::string(name) +
                         " length does not match segment_count");
                }
                for (std::size_t segment = 0U; segment < segments; ++segment) {
                    if (!values[segment].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double enthalpy = resolve_single_phase_state_input(
                        {{"state_basis", "pressure_temperature"},
                         {"pressure_pa", pressure},
                         {"temperature_k", values[segment].get<double>()}},
                        context + "." + std::string(name) + "[" +
                            std::to_string(segment) + "]",
                        properties).specific_enthalpy_j_kg;
                    const auto& definition = descriptor.variables[offset + segment];
                    if (enthalpy < definition.minimum || enthalpy > definition.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + segment] = enthalpy;
                }
            };
            const auto assign_liquid_temperature_array = [&] (
                const std::string_view name,
                const std::size_t offset,
                const double pressure,
                const thermo::PhasePropertyBackend& properties) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != segments) {
                    fail(context + "." + std::string(name) +
                         " length does not match segment_count");
                }
                for (std::size_t segment = 0U; segment < segments; ++segment) {
                    if (!values[segment].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double enthalpy = resolve_phase_specific_enthalpy_input(
                        pressure, values[segment].get<double>(),
                        thermo::Phase::liquid,
                        context + "." + std::string(name) + "[" +
                            std::to_string(segment) + "]",
                        properties);
                    const auto& definition = descriptor.variables[offset + segment];
                    if (enthalpy < definition.minimum || enthalpy > definition.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + segment] = enthalpy;
                }
            };
            const bool hot_uses_temperature = uses_temperature_array(
                state, "hot_state_basis",
                "hot_segment_outlet_temperature_k",
                "hot_segment_outlet_enthalpy_j_kg", context);
            const bool cold_uses_temperature = uses_temperature_array(
                state, "cold_state_basis",
                "cold_segment_outlet_temperature_k",
                "cold_segment_outlet_enthalpy_j_kg", context);
            if (const auto* water_exchanger = dynamic_cast<const devices::
                    TwoStreamHeatExchangerEquationBlockDefinition*>(
                        compiled.network.equation_blocks[block].get())) {
                const auto& parameters = water_exchanger->parameters();
                const double hot_pressure = 0.5 * (
                    two_phase_endpoint_pressure(parameters.hot_inlet) +
                    two_phase_endpoint_pressure(parameters.hot_outlet));
                const double cold_pressure = 0.5 * (
                    two_phase_endpoint_pressure(parameters.cold_inlet) +
                    two_phase_endpoint_pressure(parameters.cold_outlet));
                if (hot_uses_temperature) {
                    assign_liquid_temperature_array(
                        "hot_segment_outlet_temperature_k", 2U,
                        hot_pressure, *parameters.hot_inlet.phase_property_backend);
                } else {
                    assign_array("hot_segment_outlet_enthalpy_j_kg", 2U, segments);
                }
                if (cold_uses_temperature) {
                    assign_liquid_temperature_array(
                        "cold_segment_outlet_temperature_k", 2U + segments,
                        cold_pressure, *parameters.cold_inlet.phase_property_backend);
                } else {
                    assign_array(
                        "cold_segment_outlet_enthalpy_j_kg",
                        2U + segments, segments);
                }
            } else {
                const auto* exchanger = dynamic_cast<const devices::
                    MultiMediumRecuperatorEquationBlockDefinition*>(
                        compiled.network.equation_blocks[block].get());
                if (exchanger == nullptr) {
                    fail(context + " has an inconsistent heat-exchanger block");
                }
                const auto& parameters = exchanger->parameters();
                const double hot_pressure = 0.5 * (
                    compressible_endpoint_pressure(parameters.hot_inlet) +
                    compressible_endpoint_pressure(parameters.hot_outlet));
                const double cold_pressure = 0.5 * (
                    compressible_endpoint_pressure(parameters.cold_inlet) +
                    compressible_endpoint_pressure(parameters.cold_outlet));
                if (hot_uses_temperature) {
                    assign_temperature_array(
                        "hot_segment_outlet_temperature_k", 2U,
                        hot_pressure, *parameters.model.hot_property_backend);
                } else {
                    assign_array("hot_segment_outlet_enthalpy_j_kg", 2U, segments);
                }
                if (cold_uses_temperature) {
                    assign_temperature_array(
                        "cold_segment_outlet_temperature_k", 2U + segments,
                        cold_pressure, *parameters.model.cold_property_backend);
                } else {
                    assign_array(
                        "cold_segment_outlet_enthalpy_j_kg",
                        2U + segments, segments);
                }
            }
            assign_array("wall_temperature_k", 2U + 2U * segments, segments);
            continue;
        } else if (type == "shell_and_tube_surface_condenser_v1") {
            require_only_fields(
                state,
                {"id", "shell_pressure_pa", "steam_partial_pressure_pa",
                 "noncondensable_partial_pressure_pa",
                 "noncondensable_gas_mass_kg",
                 "hotwell_level_fraction",
                 "hotwell_liquid_mass_kg",
                 "steam_mass_flow_kg_s", "condensate_mass_flow_kg_s",
                 "cooling_water_mass_flow_kg_s",
                 "cooling_water_state_basis",
                 "cooling_water_segment_outlet_temperature_k",
                 "cooling_water_segment_outlet_enthalpy_j_kg",
                 "wall_temperature_k"},
                context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const auto* condenser = dynamic_cast<const devices::
                ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (condenser == nullptr) {
                fail(context + " has an inconsistent condenser block");
            }
            const auto& parameters = condenser->parameters();
            const bool gas_enabled = parameters.noncondensable_gas.has_value();
            if (gas_enabled) {
                if (state.contains("shell_pressure_pa") ||
                    !state.contains("steam_partial_pressure_pa") ||
                    !state.contains("noncondensable_partial_pressure_pa")) {
                    fail(context +
                         " requires steam_partial_pressure_pa and "
                         "noncondensable_partial_pressure_pa when the "
                         "noncondensable-gas model is enabled");
                }
            } else if (!state.contains("shell_pressure_pa") ||
                       state.contains("steam_partial_pressure_pa") ||
                       state.contains("noncondensable_partial_pressure_pa")) {
                fail(context +
                     " requires shell_pressure_pa when the "
                     "noncondensable-gas model is disabled");
            }
            const std::size_t base_variable_count = gas_enabled ? 6U : 5U;
            const std::size_t segments =
                (descriptor.variables.size() - base_variable_count) / 2U;
            if (state.contains("hotwell_level_fraction") ==
                state.contains("hotwell_liquid_mass_kg")) {
                fail(context +
                     " requires exactly one of hotwell_level_fraction or "
                     "hotwell_liquid_mass_kg");
            }
            const double initial_steam_pressure_pa = require_number(
                state,
                gas_enabled ? "steam_partial_pressure_pa" : "shell_pressure_pa",
                context);
            const auto initial_saturation = parameters.exhaust_steam_in
                .phase_property_backend->evaluate_saturation(
                    initial_steam_pressure_pa);
            const auto initial_saturated_liquid = parameters.exhaust_steam_in
                .phase_property_backend->evaluate({
                    thermo::Phase::liquid,
                    initial_steam_pressure_pa,
                    initial_saturation.liquid_enthalpy_j_kg});
            const double initial_hotwell_mass_kg = [&]() {
                if (state.contains("hotwell_level_fraction")) {
                    const double fraction = require_number(
                        state, "hotwell_level_fraction", context);
                    if (!std::isfinite(fraction) || fraction < 0.0 ||
                        fraction > 1.0) {
                        fail(context +
                             ".hotwell_level_fraction must be between 0 and 1");
                    }
                    const double level_m = parameters.minimum_hotwell_level_m +
                        fraction * (parameters.maximum_hotwell_level_m -
                                    parameters.minimum_hotwell_level_m);
                    return initial_saturated_liquid.density_kg_m3 *
                        parameters.hotwell_cross_section_area_m2 * level_m;
                }
                return require_number(
                    state, "hotwell_liquid_mass_kg", context);
            }();
            for (std::size_t variable_index = 0U; variable_index < 5U;
                 ++variable_index) {
                const std::array<std::string_view, 5U> fields{
                    gas_enabled
                        ? "steam_partial_pressure_pa"
                        : "shell_pressure_pa",
                    "hotwell_liquid_mass_kg",
                    "steam_mass_flow_kg_s", "condensate_mass_flow_kg_s",
                    "cooling_water_mass_flow_kg_s"};
                const double numeric = variable_index == 1U
                    ? initial_hotwell_mass_kg
                    : require_number(state, fields[variable_index], context);
                const auto& definition = descriptor.variables[variable_index];
                if (numeric < definition.minimum || numeric > definition.maximum) {
                    fail(context + " " + std::string(fields[variable_index]) +
                         " is outside the connection limits");
                }
                compiled.initial_state.device_values[
                    value_begin + variable_index] = numeric;
            }
            if (gas_enabled) {
                const double steam_pressure = compiled.initial_state
                    .device_values[value_begin];
                const double hotwell_mass = compiled.initial_state
                    .device_values[value_begin + 1U];
                const double gas_partial_pressure = require_number(
                    state, "noncondensable_partial_pressure_pa", context);
                const auto properties =
                    parameters.exhaust_steam_in.phase_property_backend;
                const auto saturation =
                    properties->evaluate_saturation(steam_pressure);
                const auto liquid = properties->evaluate({
                    thermo::Phase::liquid,
                    steam_pressure,
                    saturation.liquid_enthalpy_j_kg});
                const double gas_volume = parameters.shell_volume_m3 -
                    hotwell_mass / liquid.density_kg_m3;
                if (!std::isfinite(gas_partial_pressure) ||
                    gas_partial_pressure < 0.0 ||
                    gas_partial_pressure > parameters.noncondensable_gas
                        ->maximum_partial_pressure_pa ||
                    !(gas_volume > 0.0)) {
                    fail(context +
                         " noncondensable_partial_pressure_pa is outside "
                         "the condenser limits");
                }
                const double gas_mass = state.contains(
                        "noncondensable_gas_mass_kg")
                    ? require_number(
                          state, "noncondensable_gas_mass_kg", context)
                    : gas_partial_pressure * gas_volume /
                          (287.05 * saturation.temperature_k);
                const auto& definition = descriptor.variables[5U];
                if (gas_mass < definition.minimum ||
                    gas_mass > definition.maximum) {
                    fail(context +
                         " derived noncondensable-gas mass is outside the "
                         "condenser limits");
                }
                compiled.initial_state.device_values[value_begin + 5U] =
                    gas_mass;
            }
            const auto assign_array = [&] (
                const std::string_view name,
                const std::size_t offset) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != segments) {
                    fail(context + "." + std::string(name) +
                         " length does not match tube segments");
                }
                for (std::size_t item = 0U; item < segments; ++item) {
                    if (!values[item].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double numeric = values[item].get<double>();
                    const auto& definition = descriptor.variables[offset + item];
                    if (!std::isfinite(numeric) ||
                        numeric < definition.minimum ||
                        numeric > definition.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + item] = numeric;
                }
            };
            const bool cooling_uses_temperature = uses_temperature_array(
                state, "cooling_water_state_basis",
                "cooling_water_segment_outlet_temperature_k",
                "cooling_water_segment_outlet_enthalpy_j_kg", context);
            if (cooling_uses_temperature) {
                const Json& temperatures = require_field(
                    state, "cooling_water_segment_outlet_temperature_k", context);
                require_array(
                    temperatures,
                    context + ".cooling_water_segment_outlet_temperature_k");
                if (temperatures.size() != segments) {
                    fail(context +
                         ".cooling_water_segment_outlet_temperature_k length does not match tube segments");
                }
                const double pressure = 0.5 * (
                    two_phase_endpoint_pressure(parameters.cooling_water_in) +
                    two_phase_endpoint_pressure(parameters.cooling_water_out));
                for (std::size_t segment = 0U; segment < segments; ++segment) {
                    if (!temperatures[segment].is_number()) {
                        fail(context +
                             ".cooling_water_segment_outlet_temperature_k entries must be numeric");
                    }
                    const double enthalpy = resolve_phase_specific_enthalpy_input(
                        pressure, temperatures[segment].get<double>(),
                        thermo::Phase::liquid,
                        context + ".cooling_water_segment_outlet_temperature_k[" +
                            std::to_string(segment) + "]",
                        *parameters.cooling_water_in.phase_property_backend);
                    const auto& definition = descriptor.variables[
                        base_variable_count + segment];
                    if (enthalpy < definition.minimum || enthalpy > definition.maximum) {
                        fail(context +
                             ".cooling_water_segment_outlet_temperature_k entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + base_variable_count + segment] = enthalpy;
                }
            } else {
                assign_array(
                    "cooling_water_segment_outlet_enthalpy_j_kg",
                    base_variable_count);
            }
            assign_array(
                "wall_temperature_k", base_variable_count + segments);
            continue;
        } else if (type ==
                   "pwr_u_tube_natural_circulation_steam_generator_v1") {
            require_only_fields(
                state,
                {"id", "secondary_pressure_pa",
                 "secondary_liquid_level_fraction", "secondary_liquid_mass_kg",
                 "preheater_liquid_inventory_factor", "preheater_liquid_mass_kg",
                 "secondary_internal_state_basis",
                 "preheater_liquid_temperature_k",
                 "preheater_liquid_enthalpy_j_kg",
                  "separator_liquid_inventory_factor",
                  "separator_liquid_mass_kg",
                  "separator_liquid_temperature_k",
                  "separator_liquid_enthalpy_j_kg",
                  "downcomer_liquid_fill_fraction",
                  "downcomer_liquid_mass_kg",
                  "downcomer_liquid_temperature_k",
                  "downcomer_liquid_enthalpy_j_kg",
                  "separator_vapor_pressure_pa",
                  "separator_vapor_temperature_k",
                  "separator_vapor_enthalpy_j_kg",
                  "separator_outlet_vapor_mass_fraction",
                 "primary_mass_flow_kg_s", "feedwater_mass_flow_kg_s",
                 "steam_mass_flow_kg_s", "blowdown_mass_flow_kg_s",
                 "circulation_mass_flow_kg_s",
                 "riser_segment_void_fraction",
                 "primary_state_basis",
                 "primary_segment_outlet_temperature_k",
                 "primary_segment_outlet_enthalpy_j_kg",
                 "wall_temperature_k"},
                context);
            const auto& descriptor =
                compiled.network.equation_blocks[block]->descriptor();
            const auto* steam_generator_definition = dynamic_cast<const devices::
                PwrUTubeSteamGeneratorEquationBlockDefinition*>(
                    compiled.network.equation_blocks[block].get());
            if (steam_generator_definition == nullptr) {
                fail(context + " has an inconsistent steam-generator block");
            }
            const std::size_t segments =
                steam_generator_definition->parameters().primary_segment_count;
            const std::size_t secondary_segments =
                steam_generator_definition->parameters().
                    secondary_riser_segment_count;
            constexpr std::array<std::string_view, 16U> fields{
                "secondary_pressure_pa", "secondary_liquid_mass_kg",
                "preheater_liquid_mass_kg",
                "preheater_liquid_enthalpy_j_kg",
                "separator_liquid_mass_kg",
                "separator_liquid_enthalpy_j_kg",
                "downcomer_liquid_mass_kg",
                "downcomer_liquid_enthalpy_j_kg",
                "separator_vapor_pressure_pa",
                "separator_vapor_enthalpy_j_kg",
                "separator_outlet_vapor_mass_fraction",
                "primary_mass_flow_kg_s", "feedwater_mass_flow_kg_s",
                "steam_mass_flow_kg_s", "blowdown_mass_flow_kg_s",
                "circulation_mass_flow_kg_s"};
            const bool internal_uses_temperature = state.contains(
                "preheater_liquid_temperature_k") ||
                state.contains("separator_liquid_temperature_k") ||
                state.contains("downcomer_liquid_temperature_k") ||
                state.contains("separator_vapor_temperature_k");
            const std::string internal_basis = internal_uses_temperature
                ? "pressure_temperature" : "pressure_specific_enthalpy";
            if (state.contains("secondary_internal_state_basis") &&
                require_string(
                    state, "secondary_internal_state_basis", context) !=
                    internal_basis) {
                fail(context +
                     ".secondary_internal_state_basis conflicts with supplied fields");
            }
            const std::array<std::string_view, 4U> temperature_fields{
                "preheater_liquid_temperature_k",
                "separator_liquid_temperature_k",
                "downcomer_liquid_temperature_k",
                "separator_vapor_temperature_k"};
            const std::array<std::string_view, 4U> enthalpy_fields{
                "preheater_liquid_enthalpy_j_kg",
                "separator_liquid_enthalpy_j_kg",
                "downcomer_liquid_enthalpy_j_kg",
                "separator_vapor_enthalpy_j_kg"};
            for (const auto& alternatives : std::array{
                     std::array<std::string_view, 2U>{
                         "secondary_liquid_level_fraction",
                         "secondary_liquid_mass_kg"},
                     std::array<std::string_view, 2U>{
                         "preheater_liquid_inventory_factor",
                         "preheater_liquid_mass_kg"},
                     std::array<std::string_view, 2U>{
                         "separator_liquid_inventory_factor",
                         "separator_liquid_mass_kg"},
                     std::array<std::string_view, 2U>{
                         "downcomer_liquid_fill_fraction",
                         "downcomer_liquid_mass_kg"}}) {
                if (state.contains(alternatives[0]) ==
                    state.contains(alternatives[1])) {
                    fail(context + " requires exactly one of " +
                         std::string(alternatives[0]) + " or " +
                         std::string(alternatives[1]));
                }
            }
            const auto& parameters = steam_generator_definition->parameters();
            const double secondary_pressure_pa = require_number(
                state, "secondary_pressure_pa", context);
            const auto& properties =
                *parameters.feedwater_in.phase_property_backend;
            const auto saturation = properties.evaluate_saturation(
                secondary_pressure_pa);
            const auto saturated_liquid = properties.evaluate({
                thermo::Phase::liquid,
                secondary_pressure_pa,
                saturation.liquid_enthalpy_j_kg});
            const auto bounded_fraction = [&] (
                const std::string_view name,
                const double maximum) {
                const double value = require_number(state, name, context);
                if (!std::isfinite(value) || value < 0.0 || value > maximum) {
                    fail(context + "." + std::string(name) +
                         " is outside its engineering range");
                }
                return value;
            };
            const double downcomer_enthalpy_j_kg = internal_uses_temperature
                ? resolve_phase_specific_enthalpy_input(
                      secondary_pressure_pa,
                      require_number(
                          state, "downcomer_liquid_temperature_k", context),
                      thermo::Phase::liquid,
                      context + ".downcomer_liquid_temperature_k",
                      properties)
                : require_number(
                      state, "downcomer_liquid_enthalpy_j_kg", context);
            const auto downcomer_liquid = properties.evaluate({
                thermo::Phase::liquid,
                secondary_pressure_pa,
                downcomer_enthalpy_j_kg});
            const double full_downcomer_mass =
                downcomer_liquid.density_kg_m3 * parameters.downcomer_volume_m3;
            if ((state.contains("downcomer_liquid_fill_fraction") &&
                 std::abs(require_number(state, "downcomer_liquid_fill_fraction", context) - 1.0) > 1.0e-12) ||
                (state.contains("downcomer_liquid_mass_kg") &&
                 std::abs(require_number(state, "downcomer_liquid_mass_kg", context) - full_downcomer_mass) >
                     1.0e-6 * full_downcomer_mass)) {
                fail(context + " downcomer must be flooded: initial mass must equal density * downcomer_volume_m3; use fill fraction 1");
            }
            const std::array<double, 4U> engineering_inventory_masses{
                state.contains("secondary_liquid_level_fraction")
                    ? saturated_liquid.density_kg_m3 *
                        parameters.level_reference_area_m2 *
                        (parameters.minimum_true_level_m +
                         bounded_fraction(
                             "secondary_liquid_level_fraction", 1.0) *
                         (parameters.maximum_true_level_m -
                          parameters.minimum_true_level_m))
                    : require_number(
                        state, "secondary_liquid_mass_kg", context),
                state.contains("preheater_liquid_inventory_factor")
                    ? bounded_fraction(
                        "preheater_liquid_inventory_factor", 5.0) *
                        parameters.design_feedwater_mass_flow_kg_s *
                        parameters.preheater_residence_time_s
                    : require_number(
                        state, "preheater_liquid_mass_kg", context),
                state.contains("separator_liquid_inventory_factor")
                    ? bounded_fraction(
                        "separator_liquid_inventory_factor", 5.0) *
                        (parameters.design_circulation_mass_flow_kg_s -
                         parameters.design_steam_mass_flow_kg_s) *
                        parameters.separator_liquid_residence_time_s
                    : require_number(
                        state, "separator_liquid_mass_kg", context),
                state.contains("downcomer_liquid_fill_fraction")
                    ? bounded_fraction(
                        "downcomer_liquid_fill_fraction", 1.0) *
                        downcomer_liquid.density_kg_m3 *
                        parameters.downcomer_volume_m3
                    : require_number(
                        state, "downcomer_liquid_mass_kg", context),
            };
            for (std::size_t thermal = 0U; thermal < temperature_fields.size(); ++thermal) {
                if (state.contains(temperature_fields[thermal]) !=
                    internal_uses_temperature ||
                    state.contains(enthalpy_fields[thermal]) ==
                    internal_uses_temperature) {
                    fail(context +
                         " secondary internal states must all use the selected input basis");
                }
            }
            for (std::size_t variable_index = 0U;
                 variable_index < fields.size(); ++variable_index) {
                double numeric{};
                if (internal_uses_temperature &&
                    (variable_index == 3U || variable_index == 5U ||
                     variable_index == 7U || variable_index == 9U)) {
                    const std::size_t thermal_index = (variable_index - 3U) / 2U;
                    const double pressure = variable_index == 9U
                        ? require_number(
                              state, "separator_vapor_pressure_pa", context)
                        : require_number(state, "secondary_pressure_pa", context);
                    numeric = resolve_phase_specific_enthalpy_input(
                        pressure,
                        require_number(
                            state, temperature_fields[thermal_index], context),
                        variable_index == 9U
                            ? thermo::Phase::vapor : thermo::Phase::liquid,
                        context + "." +
                            std::string(temperature_fields[thermal_index]),
                        *steam_generator_definition->parameters().
                            feedwater_in.phase_property_backend);
                } else if (variable_index == 1U) {
                    numeric = engineering_inventory_masses[0U];
                } else if (variable_index == 2U) {
                    numeric = engineering_inventory_masses[1U];
                } else if (variable_index == 4U) {
                    numeric = engineering_inventory_masses[2U];
                } else if (variable_index == 6U) {
                    numeric = engineering_inventory_masses[3U];
                } else {
                    numeric = require_number(state, fields[variable_index], context);
                }
                const auto& definition = descriptor.variables[variable_index];
                if (numeric < definition.minimum ||
                    numeric > definition.maximum) {
                    fail(context + " " + std::string(fields[variable_index]) +
                         " is outside the connection limits");
                }
                compiled.initial_state.device_values[
                    value_begin + variable_index] = numeric;
            }
            const auto assign_array = [&] (
                const std::string_view name,
                const std::size_t offset,
                const std::size_t count,
                const std::string_view role) {
                const Json& values = require_field(state, name, context);
                require_array(values, context + "." + std::string(name));
                if (values.size() != count) {
                    fail(context + "." + std::string(name) +
                         " length does not match " + std::string(role));
                }
                for (std::size_t item = 0U; item < count; ++item) {
                    if (!values[item].is_number()) {
                        fail(context + "." + std::string(name) +
                             " entries must be numeric");
                    }
                    const double numeric = values[item].get<double>();
                    const auto& definition = descriptor.variables[offset + item];
                    if (!std::isfinite(numeric) ||
                        numeric < definition.minimum ||
                        numeric > definition.maximum) {
                        fail(context + "." + std::string(name) +
                             " entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + offset + item] = numeric;
                }
            };
            assign_array(
                "riser_segment_void_fraction", 16U, secondary_segments,
                "secondary riser segments");
            const bool primary_uses_temperature = uses_temperature_array(
                state, "primary_state_basis",
                "primary_segment_outlet_temperature_k",
                "primary_segment_outlet_enthalpy_j_kg", context);
            if (primary_uses_temperature) {
                const Json& temperatures = require_field(
                    state, "primary_segment_outlet_temperature_k", context);
                require_array(
                    temperatures,
                    context + ".primary_segment_outlet_temperature_k");
                if (temperatures.size() != segments) {
                    fail(context +
                         ".primary_segment_outlet_temperature_k length does not match primary segments");
                }
                const double pressure = 0.5 * (
                    two_phase_endpoint_pressure(parameters.primary_in) +
                    two_phase_endpoint_pressure(parameters.primary_out));
                for (std::size_t segment = 0U; segment < segments; ++segment) {
                    if (!temperatures[segment].is_number()) {
                        fail(context +
                             ".primary_segment_outlet_temperature_k entries must be numeric");
                    }
                    const double enthalpy = resolve_phase_specific_enthalpy_input(
                        pressure, temperatures[segment].get<double>(),
                        thermo::Phase::liquid,
                        context + ".primary_segment_outlet_temperature_k[" +
                            std::to_string(segment) + "]",
                        *parameters.primary_in.phase_property_backend);
                    const auto& definition = descriptor.variables[
                        16U + secondary_segments + segment];
                    if (enthalpy < definition.minimum || enthalpy > definition.maximum) {
                        fail(context +
                             ".primary_segment_outlet_temperature_k entry is outside the connection limits");
                    }
                    compiled.initial_state.device_values[
                        value_begin + 16U + secondary_segments + segment] =
                            enthalpy;
                }
            } else {
                assign_array(
                    "primary_segment_outlet_enthalpy_j_kg",
                    16U + secondary_segments, segments, "primary segments");
            }
            assign_array(
                "wall_temperature_k", 16U + secondary_segments + segments,
                segments, "primary segments");
            continue;
        } else {
            fail(context + " targets an unsupported connection type");
        }
        const double value = require_number(state, field, context);
        if (value < variable.minimum || value > variable.maximum) {
            fail(context + " " + std::string(field) +
                 " is outside the connection limits");
        }
        compiled.initial_state.device_values[value_begin] = value;
    }

    if (compiled.network.nodes.empty() &&
        compiled.network.equation_blocks.empty()) {
        fail("model requires at least one pipe segment or equation block");
    }
    bind_equipment_characteristic_mass_flows(compiled);
    compiled.normalized_model = model_document;
    compiled.normalized_initial_condition = initial_condition_document;
    // Model-library resolution is a compile-time integrity check. It is kept
    // outside the fixed-cycle runtime and is recomputed from executable
    // topology when a package is inspected.
    static_cast<void>(resolve_compiled_model_packs(compiled));
    return compiled;
}

CompiledNetwork compile_minimal_network(
    const Json& source_model_document,
    const Json& initial_condition_document) {
    Json model_document;
    try {
        model_document =
            normalize_model_authoring_document(source_model_document);
    } catch (const ModelAuthoringError& error) {
        fail(error.what());
    }
    return detail::materialize_normalized_network(
        std::move(model_document), initial_condition_document);
}

ModelPackResolution resolve_compiled_model_packs(
    const CompiledNetwork& compiled) {
    std::vector<std::string_view> component_type_ids;
    component_type_ids.reserve(
        compiled.network.equation_blocks.size() + 4U);
    if (!compiled.network.nodes.empty()) {
        component_type_ids.push_back("pipe_segment_v1");
    }
    if (!compiled.network.flows.empty()) {
        component_type_ids.push_back("network_flow_path_v1");
    }
    if (!compiled.network.heat_walls.empty()) {
        component_type_ids.push_back("network_heat_wall_v1");
    }
    if (!compiled.boundary_ports.empty()) {
        component_type_ids.push_back("boundary_port_v1");
    }
    for (const auto& block : compiled.network.equation_blocks) {
        component_type_ids.push_back(block->descriptor().type_id);
    }

    std::vector<std::string_view> working_fluid_ids;
    std::vector<std::string_view> property_backend_ids;
    working_fluid_ids.reserve(compiled.fluid_systems.size());
    property_backend_ids.reserve(compiled.fluid_systems.size());
    for (const FluidSystemDefinition& system : compiled.fluid_systems) {
        working_fluid_ids.push_back(solver::fluid_medium_id(system.medium));
        property_backend_ids.push_back(system.property_backend_id);
    }
    return resolve_model_packs(
        component_type_ids, working_fluid_ids, property_backend_ids);
}

Json make_model_pack_resolution_document(
    const ModelPackResolution& resolution) {
    return Json{
        {"schema_version", 1},
        {"inferred_user_pack_ids", resolution.inferred_user_pack_ids},
        {"resolved_pack_ids", resolution.resolved_pack_ids},
        {"recommended_pack_ids", resolution.recommended_pack_ids},
    };
}

Json make_compiled_artifact(const CompiledNetwork& compiled) {
    const ModelPackResolution model_packs =
        resolve_compiled_model_packs(compiled);
    return Json{
        {"schema_version", 1},
        {"artifact_type", "pts_b0_five_equation_network"},
        {"compiler", "pts_minimal_model_compiler_0_35_0"},
        {"model_id", compiled.model_id},
        {"pipe_segment_count", compiled.network.nodes.size()},
        {"flow_count", compiled.network.flows.size()},
        {"device_count", compiled.network.equation_blocks.size()},
        {"model_packs", make_model_pack_resolution_document(model_packs)},
        {"model", compiled.normalized_model},
        {"initial_condition", compiled.normalized_initial_condition},
    };
}

CompiledNetwork load_compiled_artifact(const Json& artifact) {
    require_only_fields(
        artifact,
        {"schema_version", "artifact_type", "compiler", "model_id", "pipe_segment_count",
         "flow_count", "device_count", "model_packs", "model",
         "initial_condition"},
        "compiled artifact");
    require_schema_version(artifact, "compiled artifact");
    require_exact_string(
        artifact,
        "artifact_type",
        "pts_b0_five_equation_network",
        "compiled artifact");
    require_exact_string(
        artifact,
        "compiler",
        "pts_minimal_model_compiler_0_35_0",
        "compiled artifact");
    CompiledNetwork compiled = compile_minimal_network(
        require_field(artifact, "model", "compiled artifact"),
        require_field(artifact, "initial_condition", "compiled artifact"));
    if (require_string(artifact, "model_id", "compiled artifact") != compiled.model_id ||
        require_field(artifact, "pipe_segment_count", "compiled artifact") !=
            compiled.network.nodes.size() ||
        require_field(artifact, "flow_count", "compiled artifact") !=
            compiled.network.flows.size() ||
        require_field(artifact, "device_count", "compiled artifact") !=
            compiled.network.equation_blocks.size() ||
        (artifact.contains("model_packs") &&
         artifact.at("model_packs") !=
             make_model_pack_resolution_document(
                 resolve_compiled_model_packs(compiled)))) {
        fail("compiled artifact metadata does not match its embedded model");
    }
    return compiled;
}

solver::NetworkStepSettings compile_rt_solver_settings(const Json& solver_document) {
    require_only_fields(
        solver_document,
        {"schema_version", "mode", "outer_step_s", "deadline_s", "allowed_substeps",
         "max_newton_iterations", "max_linear_solves", "residual_tolerance",
         "increment_tolerance", "property_backend", "on_failure"},
        "RT solver settings");
    require_schema_version(solver_document, "RT solver settings");
    require_exact_string(solver_document, "mode", "RT", "RT solver settings");
    // Solver files describe numerical integration only.  Older files may
    // retain this field, but material properties are selected by model fluid
    // systems rather than by the solver document.
    if (solver_document.contains("property_backend")) {
        require_exact_string(
            solver_document,
            "property_backend",
            "seuif97_c_1_2_2",
            "RT solver settings");
    }
    require_exact_string(solver_document, "on_failure", "stop", "RT solver settings");

    solver::NetworkStepSettings settings{
        .outer_step_s = require_number(
            solver_document, "outer_step_s", "RT solver settings"),
        .deadline_s = require_number(
            solver_document, "deadline_s", "RT solver settings"),
        .max_newton_iterations = require_uint32(
            solver_document, "max_newton_iterations", "RT solver settings"),
        .max_linear_solves = require_uint32(
            solver_document, "max_linear_solves", "RT solver settings"),
        .residual_tolerance = require_number(
            solver_document, "residual_tolerance", "RT solver settings"),
        .increment_tolerance = require_number(
            solver_document, "increment_tolerance", "RT solver settings"),
    };
    if (settings.outer_step_s != 0.02 || settings.deadline_s != 0.02 ||
        settings.max_newton_iterations > 10 || settings.max_linear_solves > 56 ||
        settings.residual_tolerance <= 0.0 || settings.increment_tolerance <= 0.0) {
        fail("RT solver settings exceed the approved first-release budget");
    }
    const Json& substeps =
        require_field(solver_document, "allowed_substeps", "RT solver settings");
    require_array(substeps, "RT solver settings.allowed_substeps");
    if (substeps.empty() || substeps.size() > settings.allowed_substeps.size()) {
        fail("RT allowed_substeps must contain one to three levels");
    }
    settings.allowed_substep_count = substeps.size();
    std::uint32_t previous = 0;
    for (std::size_t index = 0; index < substeps.size(); ++index) {
        const Json& item = substeps[index];
        if (!item.is_number_integer() && !item.is_number_unsigned()) {
            fail("RT allowed_substeps values must be integers");
        }
        std::uint64_t raw_value = 0;
        if (item.is_number_unsigned()) {
            raw_value = item.get<std::uint64_t>();
        } else {
            const std::int64_t signed_value = item.get<std::int64_t>();
            if (signed_value <= 0) {
                fail("RT allowed_substeps must be an increasing subset of [1,2,4]");
            }
            raw_value = static_cast<std::uint64_t>(signed_value);
        }
        if (raw_value > std::numeric_limits<std::uint32_t>::max()) {
            fail("RT allowed_substeps must be an increasing subset of [1,2,4]");
        }
        const std::uint32_t value = static_cast<std::uint32_t>(raw_value);
        if ((value != 1 && value != 2 && value != 4) || value <= previous) {
            fail("RT allowed_substeps must be an increasing subset of [1,2,4]");
        }
        settings.allowed_substeps[index] = value;
        previous = value;
    }
    return settings;
}

solver::NetworkStepSettings compile_reference_solver_settings(
    const Json& solver_document) {
    constexpr std::string_view context = "reference solver settings";
    require_only_fields(
        solver_document,
        {"schema_version", "mode", "outer_step_s", "deadline_s",
         "allowed_substeps", "max_newton_iterations", "max_linear_solves",
         "residual_tolerance", "increment_tolerance", "property_backend",
         "on_failure"},
        context);
    require_schema_version(solver_document, context);
    require_exact_string(solver_document, "mode", "reference", context);
    if (solver_document.contains("property_backend")) {
        require_exact_string(
            solver_document,
            "property_backend",
            "seuif97_c_1_2_2",
            context);
    }
    require_exact_string(solver_document, "on_failure", "stop", context);

    solver::NetworkStepSettings settings{
        .outer_step_s = require_number(solver_document, "outer_step_s", context),
        .deadline_s = require_number(solver_document, "deadline_s", context),
        .max_newton_iterations = require_uint32(
            solver_document, "max_newton_iterations", context),
        .max_linear_solves = require_uint32(
            solver_document, "max_linear_solves", context),
        .residual_tolerance = require_number(
            solver_document, "residual_tolerance", context),
        .increment_tolerance = require_number(
            solver_document, "increment_tolerance", context),
    };
    const double subdivision = 0.02 / settings.outer_step_s;
    if (settings.outer_step_s <= 0.0 || settings.outer_step_s >= 0.02 ||
        std::abs(subdivision - std::round(subdivision)) > 1.0e-12 ||
        settings.deadline_s < settings.outer_step_s ||
        settings.max_newton_iterations < 8U ||
        settings.max_newton_iterations > 50U ||
        settings.max_linear_solves < settings.max_newton_iterations ||
        settings.max_linear_solves > 500U ||
        settings.residual_tolerance <= 0.0 ||
        settings.residual_tolerance > 1.0e-8 ||
        settings.increment_tolerance <= 0.0 ||
        settings.increment_tolerance > 1.0e-9) {
        fail("reference solver settings are outside the offline reference domain");
    }
    const Json& substeps =
        require_field(solver_document, "allowed_substeps", context);
    require_array(substeps, "reference solver settings.allowed_substeps");
    bool single_step = false;
    if (substeps.size() == 1U) {
        const Json& value = substeps[0];
        single_step = value.is_number_unsigned()
            ? value.get<std::uint64_t>() == 1U
            : (value.is_number_integer() && value.get<std::int64_t>() == 1);
    }
    if (!single_step) {
        fail("reference allowed_substeps must be exactly [1]");
    }
    settings.allowed_substeps = {1U, 2U, 4U};
    settings.allowed_substep_count = 1U;
    return settings;
}

}  // namespace pts::model
