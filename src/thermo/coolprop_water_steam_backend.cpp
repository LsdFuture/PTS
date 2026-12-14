#include "pts/thermo/coolprop_water_steam_backend.hpp"

#include <Windows.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>

namespace pts::thermo {
namespace {

constexpr std::array supported_input_pairs{
    PropertyInputPair::pressure_temperature,
    PropertyInputPair::pressure_specific_enthalpy,
    PropertyInputPair::pressure_specific_entropy,
};

constexpr std::array supported_quantities{
    PropertyQuantity::pressure,
    PropertyQuantity::temperature,
    PropertyQuantity::density,
    PropertyQuantity::specific_volume,
    PropertyQuantity::specific_enthalpy,
    PropertyQuantity::specific_entropy,
    PropertyQuantity::specific_internal_energy,
    PropertyQuantity::specific_heat_cp,
    PropertyQuantity::speed_of_sound,
    PropertyQuantity::dynamic_viscosity,
    PropertyQuantity::thermal_conductivity,
    PropertyQuantity::prandtl_number,
    PropertyQuantity::region,
};

constexpr PropertyBackendCapabilities capabilities{
    .backend_id = coolprop_water_steam_backend_id,
    .medium_id = "water_steam",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope = {
        .minimum_pressure_pa = first_release_minimum_pressure_pa,
        .maximum_pressure_pa = first_release_maximum_pressure_pa,
        .minimum_temperature_k = 273.15,
        .maximum_temperature_k = 1073.15,
        .minimum_specific_enthalpy_j_kg = 1.0,
        .maximum_specific_enthalpy_j_kg = 5.0e6,
        .rectangular = false,
    },
};

using GetGlobalParamString = long(__stdcall*)(const char*, char*, int);
using PropsSi = double(__stdcall*)(
    const char*, const char*, double, const char*, double, const char*);

template <typename Function>
Function load_required_function(HMODULE module, const char* name) {
    const FARPROC address = GetProcAddress(module, name);
    if (address == nullptr) {
        throw std::runtime_error(
            std::string("CoolProp 8.0.0 library is missing export: ") + name);
    }
    return reinterpret_cast<Function>(address);
}

std::filesystem::path application_directory() {
    std::array<wchar_t, 32768U> buffer{};
    const DWORD length = GetModuleFileNameW(
        nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
    if (length == 0U || length >= buffer.size()) {
        throw std::system_error(
            static_cast<int>(GetLastError()), std::system_category(),
            "cannot locate the PTS executable directory");
    }
    return std::filesystem::path(
        std::wstring_view(buffer.data(), length)).parent_path();
}

std::filesystem::path resolve_library_path(
    const std::filesystem::path& requested) {
    if (!requested.empty()) {
        return std::filesystem::absolute(requested).lexically_normal();
    }
    const DWORD required = GetEnvironmentVariableW(
        L"PTS_COOLPROP_DLL", nullptr, 0U);
    if (required > 0U) {
        std::wstring value(required, L'\0');
        const DWORD written = GetEnvironmentVariableW(
            L"PTS_COOLPROP_DLL", value.data(), required);
        if (written == 0U || written >= required) {
            throw std::system_error(
                static_cast<int>(GetLastError()), std::system_category(),
                "cannot read PTS_COOLPROP_DLL");
        }
        value.resize(written);
        return std::filesystem::absolute(value).lexically_normal();
    }
    return (application_directory() / "CoolProp.dll").lexically_normal();
}

void require_pressure(const double pressure_pa) {
    if (!std::isfinite(pressure_pa) ||
        pressure_pa < first_release_minimum_pressure_pa ||
        pressure_pa > first_release_maximum_pressure_pa) {
        throw std::out_of_range(
            "CoolProp water pressure is outside the supported 0.001-22 MPa domain");
    }
}

void require_finite(const double value, const char* name) {
    if (!std::isfinite(value) || std::abs(value) > 1.0e100) {
        throw std::runtime_error(
            std::string("CoolProp water returned invalid ") + name);
    }
}

void require_positive(const double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(
            std::string("CoolProp water returned invalid ") + name);
    }
}

double derivative_step(const double value, const double relative, const double minimum) {
    return std::max(relative * std::abs(value), minimum);
}

struct PressureStencil {
    double lower{};
    double upper{};
};

PressureStencil pressure_stencil(
    const double pressure_pa,
    const double preferred_step_pa) {
    const double lower = std::max(
        first_release_minimum_pressure_pa,
        pressure_pa - preferred_step_pa);
    const double upper = std::min(
        first_release_maximum_pressure_pa,
        pressure_pa + preferred_step_pa);
    if (!(upper > lower)) {
        throw std::out_of_range(
            "CoolProp water cannot form a pressure derivative stencil");
    }
    return {.lower = lower, .upper = upper};
}

}  // namespace

struct CoolPropWaterSteamBackend::Implementation {
    explicit Implementation(const std::filesystem::path& requested)
        : loaded_path(resolve_library_path(requested)) {
        module = LoadLibraryExW(
            loaded_path.c_str(), nullptr,
            LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR |
                LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
        if (module == nullptr) {
            throw std::system_error(
                static_cast<int>(GetLastError()), std::system_category(),
                "cannot load optional CoolProp library " + loaded_path.string());
        }
        try {
            get_global_param_string = load_required_function<GetGlobalParamString>(
                module, "get_global_param_string");
            props_si = load_required_function<PropsSi>(module, "PropsSI");
            std::array<char, 128U> buffer{};
            if (get_global_param_string(
                    "version", buffer.data(), static_cast<int>(buffer.size())) == 0) {
                throw std::runtime_error("CoolProp library did not report its version");
            }
            version = buffer.data();
            if (version != "8.0.0") {
                throw std::runtime_error(
                    "CoolProp water backend requires version 8.0.0, but loaded " +
                    version);
            }
        } catch (...) {
            FreeLibrary(module);
            module = nullptr;
            throw;
        }
    }

    ~Implementation() {
        if (module != nullptr) FreeLibrary(module);
    }

    double value(
        const char* output,
        const char* first_name,
        const double first,
        const char* second_name,
        const double second) const {
        const double result = props_si(
            output, first_name, first, second_name, second, "Water");
        require_finite(result, output);
        return result;
    }

    PropertyResult state(
        const char* first_name,
        const double first,
        const char* second_name,
        const double second) const {
        const double pressure = value(
            "P", first_name, first, second_name, second);
        require_pressure(pressure);
        const auto optional_positive_value = [&] (
            const char* output) noexcept {
            const double result = props_si(
                output, first_name, first, second_name, second, "Water");
            return std::isfinite(result) && result > 0.0 &&
                    std::abs(result) <= 1.0e100
                ? result
                : 0.0;
        };
        PropertyResult result{
            .region = static_cast<int>(std::lround(value(
                "Phase", first_name, first, second_name, second))),
            .pressure_pa = pressure,
            .temperature_k = value("T", first_name, first, second_name, second),
            .density_kg_m3 = value("Dmass", first_name, first, second_name, second),
            .specific_enthalpy_j_kg = value(
                "Hmass", first_name, first, second_name, second),
            .specific_entropy_j_kg_k = value(
                "Smass", first_name, first, second_name, second),
            .specific_internal_energy_j_kg = value(
                "Umass", first_name, first, second_name, second),
            .specific_heat_cp_j_kg_k = optional_positive_value("Cpmass"),
            .speed_of_sound_m_s = optional_positive_value("speed_of_sound"),
            .dynamic_viscosity_pa_s = value(
                "viscosity", first_name, first, second_name, second),
            .thermal_conductivity_w_m_k = value(
                "conductivity", first_name, first, second_name, second),
        };
        result.specific_volume_m3_kg = 1.0 / result.density_kg_m3;
        result.prandtl_number =
            result.specific_heat_cp_j_kg_k * result.dynamic_viscosity_pa_s /
            result.thermal_conductivity_w_m_k;
        require_positive(result.temperature_k, "temperature");
        require_positive(result.density_kg_m3, "density");
        require_positive(result.dynamic_viscosity_pa_s, "viscosity");
        require_positive(result.thermal_conductivity_w_m_k, "conductivity");
        return result;
    }

    HMODULE module{};
    std::filesystem::path loaded_path;
    std::string version;
    GetGlobalParamString get_global_param_string{};
    PropsSi props_si{};
};

CoolPropWaterSteamBackend::CoolPropWaterSteamBackend()
    : CoolPropWaterSteamBackend(std::filesystem::path{}) {}

CoolPropWaterSteamBackend::CoolPropWaterSteamBackend(
    const std::filesystem::path& library_path)
    : implementation_(std::make_unique<Implementation>(library_path)) {}

CoolPropWaterSteamBackend::~CoolPropWaterSteamBackend() = default;

std::string_view CoolPropWaterSteamBackend::id() const noexcept {
    return coolprop_water_steam_backend_id;
}

const PropertyBackendCapabilities& CoolPropWaterSteamBackend::capabilities()
    const noexcept {
    return coolprop_water_steam_backend_capabilities();
}

const PropertyBackendCapabilities&
coolprop_water_steam_backend_capabilities() noexcept {
    return capabilities;
}

PropertyResult CoolPropWaterSteamBackend::evaluate(
    const PressureTemperaturePoint point) const {
    require_pressure(point.pressure_pa);
    if (!std::isfinite(point.temperature_k) || point.temperature_k <= 0.0) {
        throw std::invalid_argument("CoolProp water requires finite positive temperature");
    }
    return implementation_->state(
        "P", point.pressure_pa, "T", point.temperature_k);
}

PropertyResult CoolPropWaterSteamBackend::evaluate(
    const PressureEnthalpyPoint point) const {
    require_pressure(point.pressure_pa);
    if (!std::isfinite(point.specific_enthalpy_j_kg)) {
        throw std::invalid_argument("CoolProp water requires finite enthalpy");
    }
    return implementation_->state(
        "P", point.pressure_pa, "Hmass", point.specific_enthalpy_j_kg);
}

PropertyResult CoolPropWaterSteamBackend::evaluate_pressure_entropy(
    const PressureEntropyPoint point) const {
    require_pressure(point.pressure_pa);
    if (!std::isfinite(point.specific_entropy_j_kg_k)) {
        throw std::invalid_argument("CoolProp water requires finite entropy");
    }
    return implementation_->state(
        "P", point.pressure_pa, "Smass", point.specific_entropy_j_kg_k);
}

PressureEnthalpyPropertyDerivatives
CoolPropWaterSteamBackend::evaluate_with_derivatives(
    const PressureEnthalpyPoint point) const {
    return PropertyBackend::evaluate_with_derivatives(point);
}

SaturationState CoolPropWaterSteamBackend::evaluate_saturation(
    const double pressure_pa) const {
    require_pressure(pressure_pa);
    const auto sat = [&](const char* output, const double quality) {
        return implementation_->value(output, "P", pressure_pa, "Q", quality);
    };
    const PressureStencil pressure_points = pressure_stencil(
        pressure_pa, derivative_step(pressure_pa, 1.0e-6, 10.0));
    const auto sat_at = [&](const char* output, const double pressure, const double quality) {
        return implementation_->value(output, "P", pressure, "Q", quality);
    };
    const double pressure_span = pressure_points.upper - pressure_points.lower;
    return {
        .pressure_pa = pressure_pa,
        .temperature_k = sat("T", 0.0),
        .liquid_enthalpy_j_kg = sat("Hmass", 0.0),
        .vapor_enthalpy_j_kg = sat("Hmass", 1.0),
        .liquid_density_kg_m3 = sat("Dmass", 0.0),
        .vapor_density_kg_m3 = sat("Dmass", 1.0),
        .surface_tension_n_m = sat("surface_tension", 0.0),
        .d_liquid_enthalpy_d_pressure =
            (sat_at("Hmass", pressure_points.upper, 0.0) -
             sat_at("Hmass", pressure_points.lower, 0.0)) / pressure_span,
        .d_vapor_enthalpy_d_pressure =
            (sat_at("Hmass", pressure_points.upper, 1.0) -
             sat_at("Hmass", pressure_points.lower, 1.0)) / pressure_span,
        .d_surface_tension_d_pressure =
            (sat_at("surface_tension", pressure_points.upper, 0.0) -
             sat_at("surface_tension", pressure_points.lower, 0.0)) /
            pressure_span,
        .d_temperature_d_pressure =
            (sat_at("T", pressure_points.upper, 0.0) -
             sat_at("T", pressure_points.lower, 0.0)) / pressure_span,
    };
}

PhaseState CoolPropWaterSteamBackend::evaluate(
    const PhaseStatePoint point) const {
    require_pressure(point.pressure_pa);
    if (!std::isfinite(point.specific_enthalpy_j_kg) ||
        point.specific_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument("CoolProp phase enthalpy must be finite and positive");
    }
    const SaturationState saturation = evaluate_saturation(point.pressure_pa);
    const double h_sat = point.phase == Phase::liquid
        ? saturation.liquid_enthalpy_j_kg
        : saturation.vapor_enthalpy_j_kg;
    const bool stable = point.phase == Phase::liquid
        ? point.specific_enthalpy_j_kg <= h_sat
        : point.specific_enthalpy_j_kg >= h_sat;
    const double branch_violation = point.phase == Phase::liquid
        ? point.specific_enthalpy_j_kg - h_sat
        : h_sat - point.specific_enthalpy_j_kg;
    constexpr double metastable_band_j_kg = 50000.0;
    if (!stable && branch_violation > metastable_band_j_kg) {
        throw std::out_of_range("CoolProp p-h state is outside the selected phase branch");
    }

    const double dh = derivative_step(point.specific_enthalpy_j_kg, 1.0e-6, 100.0);
    const PressureStencil pressure_points = pressure_stencil(
        point.pressure_pa,
        derivative_step(point.pressure_pa, 1.0e-6, 10.0));
    const double side = point.phase == Phase::liquid ? -1.0 : 1.0;
    const double stable_h = stable && std::abs(point.specific_enthalpy_j_kg - h_sat) > dh
        ? point.specific_enthalpy_j_kg
        : h_sat + side * dh;
    const auto raw = [&](const double pressure, const double enthalpy) {
        return implementation_->state("P", pressure, "Hmass", enthalpy);
    };
    PropertyResult center = raw(point.pressure_pa, stable_h);
    const PropertyResult p_lower = raw(pressure_points.lower, stable_h);
    const PropertyResult p_upper = raw(pressure_points.upper, stable_h);
    const PropertyResult h_lower = raw(point.pressure_pa, stable_h - dh);
    const PropertyResult h_upper = raw(point.pressure_pa, stable_h + dh);
    const auto dp_value = [&](const double lower_value, const double upper_value) {
        return (upper_value - lower_value) /
            (pressure_points.upper - pressure_points.lower);
    };
    const auto dh_value = [&](const double lower_value, const double upper_value) {
        return (upper_value - lower_value) / (2.0 * dh);
    };
    const double delta_h = point.specific_enthalpy_j_kg - stable_h;
    const double d_t_d_h = dh_value(h_lower.temperature_k, h_upper.temperature_k);
    const double d_rho_d_h = dh_value(h_lower.density_kg_m3, h_upper.density_kg_m3);
    const double d_mu_d_h = dh_value(
        h_lower.dynamic_viscosity_pa_s, h_upper.dynamic_viscosity_pa_s);
    if (delta_h != 0.0) {
        center.temperature_k += d_t_d_h * delta_h;
        center.density_kg_m3 += d_rho_d_h * delta_h;
        center.dynamic_viscosity_pa_s += d_mu_d_h * delta_h;
    }
    const double rho = center.density_kg_m3;
    const double d_rho_d_p = dp_value(
        p_lower.density_kg_m3, p_upper.density_kg_m3);
    return {
        .status = delta_h == 0.0
            ? PhasePropertyStatus::ok
            : (stable ? PhasePropertyStatus::derivative_one_sided
                      : PhasePropertyStatus::metastable_linearized),
        .region = center.region,
        .temperature_k = center.temperature_k,
        .density_kg_m3 = rho,
        .specific_internal_energy_j_kg =
            point.specific_enthalpy_j_kg - point.pressure_pa / rho,
        .dynamic_viscosity_pa_s = center.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = center.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = center.specific_heat_cp_j_kg_k,
        .d_density_d_pressure = d_rho_d_p,
        .d_density_d_enthalpy = d_rho_d_h,
        .d_internal_energy_d_pressure =
            -1.0 / rho + point.pressure_pa * d_rho_d_p / (rho * rho),
        .d_internal_energy_d_enthalpy =
            1.0 + point.pressure_pa * d_rho_d_h / (rho * rho),
        .d_temperature_d_pressure = dp_value(
            p_lower.temperature_k, p_upper.temperature_k),
        .d_temperature_d_enthalpy = d_t_d_h,
        .d_viscosity_d_pressure = dp_value(
            p_lower.dynamic_viscosity_pa_s, p_upper.dynamic_viscosity_pa_s),
        .d_viscosity_d_enthalpy = d_mu_d_h,
    };
}

VaporIsentropicExpansion
CoolPropWaterSteamBackend::evaluate_steam_isentropic_expansion(
    const double inlet_pressure_pa,
    const double inlet_enthalpy_j_kg,
    const double outlet_pressure_pa) const {
    require_pressure(inlet_pressure_pa);
    require_pressure(outlet_pressure_pa);
    if (!(inlet_pressure_pa > outlet_pressure_pa)) {
        throw std::invalid_argument("steam expansion requires a pressure drop");
    }
    const auto drop = [&](const double inlet_p, const double inlet_h, const double outlet_p) {
        const double entropy = implementation_->value(
            "Smass", "P", inlet_p, "Hmass", inlet_h);
        const double outlet_h = implementation_->value(
            "Hmass", "P", outlet_p, "Smass", entropy);
        return inlet_h - outlet_h;
    };
    const double center = drop(
        inlet_pressure_pa, inlet_enthalpy_j_kg, outlet_pressure_pa);
    const double gap = inlet_pressure_pa - outlet_pressure_pa;
    const double inlet_dp = std::min(
        derivative_step(inlet_pressure_pa, 1.0e-6, 10.0), 0.2 * gap);
    const double outlet_dp = std::min(
        derivative_step(outlet_pressure_pa, 1.0e-6, 10.0), 0.2 * gap);
    const double dh = derivative_step(inlet_enthalpy_j_kg, 1.0e-5, 100.0);
    return {
        .enthalpy_drop_j_kg = center,
        .d_enthalpy_drop_d_inlet_pressure =
            (drop(inlet_pressure_pa + inlet_dp, inlet_enthalpy_j_kg, outlet_pressure_pa) -
             drop(inlet_pressure_pa - inlet_dp, inlet_enthalpy_j_kg, outlet_pressure_pa)) /
            (2.0 * inlet_dp),
        .d_enthalpy_drop_d_inlet_enthalpy =
            (drop(inlet_pressure_pa, inlet_enthalpy_j_kg + dh, outlet_pressure_pa) -
             drop(inlet_pressure_pa, inlet_enthalpy_j_kg - dh, outlet_pressure_pa)) /
            (2.0 * dh),
        .d_enthalpy_drop_d_outlet_pressure =
            (drop(inlet_pressure_pa, inlet_enthalpy_j_kg, outlet_pressure_pa + outlet_dp) -
             drop(inlet_pressure_pa, inlet_enthalpy_j_kg, outlet_pressure_pa - outlet_dp)) /
            (2.0 * outlet_dp),
    };
}

std::string_view CoolPropWaterSteamBackend::library_version() const noexcept {
    return implementation_->version;
}

const std::filesystem::path& CoolPropWaterSteamBackend::library_path() const noexcept {
    return implementation_->loaded_path;
}

}  // namespace pts::thermo
