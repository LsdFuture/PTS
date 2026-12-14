#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"

#include <Windows.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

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

// This is the first Brayton-cycle engineering acceptance envelope, not the
// complete CoolProp carbon-dioxide domain. The deliberately bounded envelope
// contains the critical region and the expected compressor/turbine states.
constexpr PropertyBackendCapabilities coolprop_capabilities{
    .backend_id = "coolprop_8_0_0_heos_co2",
    .medium_id = "carbon_dioxide",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope = {
        .minimum_pressure_pa = 1.0e6,
        .maximum_pressure_pa = 35.0e6,
        .minimum_temperature_k = 280.0,
        .maximum_temperature_k = 1100.0,
        .minimum_specific_enthalpy_j_kg = -1.0e6,
        .maximum_specific_enthalpy_j_kg = 3.0e6,
        .rectangular = false,
    },
};

constexpr PropertyBackendCapabilities coolprop_fast_engineering_capabilities{
    .backend_id = "coolprop_8_0_0_svdsbtl_heos_co2_experimental",
    .medium_id = "carbon_dioxide",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope = {
        .minimum_pressure_pa = 7.38e6,
        .maximum_pressure_pa = 35.0e6,
        .minimum_temperature_k = 280.0,
        .maximum_temperature_k = 1100.0,
        .minimum_specific_enthalpy_j_kg = -1.0e6,
        .maximum_specific_enthalpy_j_kg = 3.0e6,
        .rectangular = false,
    },
};

constexpr PropertyBackendCapabilities coolprop_ttse_fast_capabilities{
    .backend_id = "coolprop_8_0_0_ttse_heos_co2_experimental",
    .medium_id = "carbon_dioxide",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope =
        coolprop_fast_engineering_capabilities.validity_envelope,
};

constexpr PropertyBackendCapabilities coolprop_bicubic_fast_capabilities{
    .backend_id = "coolprop_8_0_0_bicubic_heos_co2_experimental",
    .medium_id = "carbon_dioxide",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope =
        coolprop_fast_engineering_capabilities.validity_envelope,
};

constexpr PropertyBackendCapabilities coolprop_hybrid_capabilities{
    .backend_id =
        "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental",
    .medium_id = "carbon_dioxide",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope = coolprop_capabilities.validity_envelope,
};

constexpr long coolprop_phase_liquid = 0;
constexpr long coolprop_phase_two_phase = 6;
constexpr long invalid_handle = -1;
constexpr std::size_t message_buffer_size = 2048U;

struct CachedIsentropicEnthalpyMapping {
    PressureEntropyEnthalpyDerivatives value;
    PropertyEvaluationRegion region{PropertyEvaluationRegion::undetermined};
};

template <typename Value, std::size_t Capacity>
class ExactTwoCoordinateCache {
    static_assert(Capacity > 0U && (Capacity & (Capacity - 1U)) == 0U);

public:
    [[nodiscard]] const Value* find(
        const double first,
        const double second) const noexcept {
        const Entry& entry = entries_[slot(first, second)];
        if (entry.occupied && entry.first == first && entry.second == second) {
            ++hits_;
            return &entry.value;
        }
        ++misses_;
        return nullptr;
    }

    void insert(
        const double first,
        const double second,
        const Value& value) const noexcept {
        entries_[slot(first, second)] = Entry{
            .first = first,
            .second = second,
            .value = value,
            .occupied = true,
        };
    }

    void clear() const noexcept {
        entries_.fill(Entry{});
        hits_ = 0U;
        misses_ = 0U;
    }

    [[nodiscard]] std::uint64_t hits() const noexcept {
        return hits_;
    }

    [[nodiscard]] std::uint64_t misses() const noexcept {
        return misses_;
    }

private:
    struct Entry {
        double first{};
        double second{};
        Value value{};
        bool occupied{};
    };

    [[nodiscard]] static std::uint64_t mix(std::uint64_t value) noexcept {
        value ^= value >> 30U;
        value *= 0xbf58476d1ce4e5b9ULL;
        value ^= value >> 27U;
        value *= 0x94d049bb133111ebULL;
        return value ^ (value >> 31U);
    }

    [[nodiscard]] static std::size_t slot(
        const double first,
        const double second) noexcept {
        const std::uint64_t first_bits = std::bit_cast<std::uint64_t>(first);
        const std::uint64_t second_bits = std::bit_cast<std::uint64_t>(second);
        const std::uint64_t key =
            mix(first_bits) ^ std::rotl(mix(second_bits), 29);
        return static_cast<std::size_t>(key) & (Capacity - 1U);
    }

    mutable std::array<Entry, Capacity> entries_{};
    mutable std::uint64_t hits_{};
    mutable std::uint64_t misses_{};
};

using GetGlobalParamString = long(__stdcall*)(const char*, char*, int);
using SetConfigString = void(__stdcall*)(const char*, const char*);
using GetIndex = long(__stdcall*)(const char*);
using AbstractStateFactory = long(__stdcall*)(
    const char*, const char*, long*, char*, long);
using AbstractStateFree = void(__stdcall*)(long, long*, char*, long);
using AbstractStateUpdate = void(__stdcall*)(
    long, long, double, double, long*, char*, long);
using AbstractStateKeyedOutput = double(__stdcall*)(
    long, long, long*, char*, long);
using AbstractStateFirstPartialDerivative = double(__stdcall*)(
    long, long, long, long, long*, char*, long);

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
    std::array<wchar_t, 32768U> path_buffer{};
    const DWORD length = GetModuleFileNameW(
        nullptr, path_buffer.data(), static_cast<DWORD>(path_buffer.size()));
    if (length == 0U || length >= path_buffer.size()) {
        throw std::system_error(
            static_cast<int>(GetLastError()),
            std::system_category(),
            "cannot locate the PTS executable directory");
    }
    return std::filesystem::path(
        std::wstring_view(path_buffer.data(), length)).parent_path();
}

std::filesystem::path resolve_library_path(
    const std::filesystem::path& requested_path) {
    std::filesystem::path candidate;
    if (!requested_path.empty()) {
        candidate = std::filesystem::absolute(requested_path);
    } else {
        const DWORD required = GetEnvironmentVariableW(
            L"PTS_COOLPROP_DLL", nullptr, 0U);
        if (required > 0U) {
            std::wstring value(required, L'\0');
            const DWORD written = GetEnvironmentVariableW(
                L"PTS_COOLPROP_DLL", value.data(), required);
            if (written == 0U || written >= required) {
                throw std::system_error(
                    static_cast<int>(GetLastError()),
                    std::system_category(),
                    "cannot read PTS_COOLPROP_DLL");
            }
            value.resize(written);
            candidate = std::filesystem::absolute(value);
        } else {
            candidate = application_directory() / "CoolProp.dll";
        }
    }
    return candidate.lexically_normal();
}

std::filesystem::path resolve_table_cache_directory(
    const std::filesystem::path& requested_path) {
    if (!requested_path.empty()) {
        return std::filesystem::absolute(requested_path).lexically_normal();
    }
    const DWORD required = GetEnvironmentVariableW(
        L"PTS_COOLPROP_TABLE_CACHE_DIR", nullptr, 0U);
    if (required > 0U) {
        std::wstring value(required, L'\0');
        const DWORD written = GetEnvironmentVariableW(
            L"PTS_COOLPROP_TABLE_CACHE_DIR", value.data(), required);
        if (written == 0U || written >= required) {
            throw std::system_error(
                static_cast<int>(GetLastError()),
                std::system_category(),
                "cannot read PTS_COOLPROP_TABLE_CACHE_DIR");
        }
        value.resize(written);
        return std::filesystem::absolute(value).lexically_normal();
    }
    return (application_directory() / "CoolPropTables").lexically_normal();
}

void require_in_range(
    const double value,
    const double minimum,
    const double maximum,
    const char* name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(
            std::string("CoolProp CO2 requires a finite ") + name);
    }
    if (value < minimum || value > maximum) {
        throw std::out_of_range(
            std::string("CoolProp CO2 ") + name +
            " is outside the P0 engineering acceptance envelope: value=" +
            std::to_string(value) + " limits=[" +
            std::to_string(minimum) + "," + std::to_string(maximum) + "]");
    }
}

void require_returned_in_range(
    const double value,
    const double minimum,
    const double maximum,
    const char* name) {
    const double tolerance =
        1.0e-9 * std::max({std::abs(minimum), std::abs(maximum), 1.0});
    require_in_range(
        value,
        minimum - tolerance,
        maximum + tolerance,
        name);
}

void require_finite(const double value, const char* name) {
    if (!std::isfinite(value)) {
        throw std::runtime_error(
            std::string("CoolProp CO2 returned invalid ") + name);
    }
}

void require_finite_positive(const double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(
            std::string("CoolProp CO2 returned invalid ") + name);
    }
}

}  // namespace

PropertyRegionClassification classify_carbon_dioxide_region(
    const PressureTemperaturePoint point) noexcept {
    const auto& envelope = coolprop_capabilities.validity_envelope;
    const auto inside_with_return_tolerance = [](
        const double value,
        const double minimum,
        const double maximum) {
        const double tolerance =
            1.0e-9 * std::max({std::abs(minimum), std::abs(maximum), 1.0});
        return value >= minimum - tolerance && value <= maximum + tolerance;
    };
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.temperature_k) ||
        !inside_with_return_tolerance(
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa) ||
        !inside_with_return_tolerance(
            point.temperature_k,
            envelope.minimum_temperature_k,
            envelope.maximum_temperature_k)) {
        return {
            .region = PropertyEvaluationRegion::outside_supported_domain,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = 1.0,
        };
    }

    const auto policy = carbon_dioxide_property_region_policy();
    const double pressure_distance = std::abs(std::log(
        point.pressure_pa / carbon_dioxide_critical_pressure_pa));
    const double temperature_distance = std::abs(std::log(
        point.temperature_k / carbon_dioxide_critical_temperature_k));
    const double pressure_indicator =
        policy.maximum_absolute_log_reduced_pressure /
        std::max(pressure_distance, 1.0e-12);
    const double temperature_indicator =
        policy.maximum_absolute_log_reduced_temperature /
        std::max(temperature_distance, 1.0e-12);
    const double coordinate_indicator =
        std::min(pressure_indicator, temperature_indicator);
    if (coordinate_indicator >= 1.0) {
        return {
            .region = PropertyEvaluationRegion::critical_protection,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = coordinate_indicator,
        };
    }

    // Below both critical coordinates the same rectangular p-T envelope can
    // contain liquid, gas and two-phase states. A future compiled property
    // package resolves these with its phase-boundary index; until then the
    // reference backend must classify the state.
    if (point.pressure_pa < carbon_dioxide_critical_pressure_pa &&
        point.temperature_k < carbon_dioxide_critical_temperature_k) {
        return {
            .region = PropertyEvaluationRegion::undetermined,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = coordinate_indicator,
        };
    }
    return {
        .region = PropertyEvaluationRegion::regular_single_phase,
        .requires_high_fidelity_evaluation = false,
        .protection_indicator = coordinate_indicator,
    };
}

PropertyRegionClassification classify_carbon_dioxide_region(
    const PropertyResult& state) noexcept {
    PropertyRegionClassification classification =
        classify_carbon_dioxide_region(PressureTemperaturePoint{
            .pressure_pa = state.pressure_pa,
            .temperature_k = state.temperature_k,
        });
    if (classification.region ==
        PropertyEvaluationRegion::outside_supported_domain) {
        return classification;
    }

    // CoolProp phase codes: liquid=0, supercritical=1,
    // supercritical_gas=2, supercritical_liquid=3, critical_point=4,
    // gas=5, two_phase=6, unknown=7, not_imposed=8.
    if (state.region == 6) {
        return {
            .region = PropertyEvaluationRegion::two_phase,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = 1.0,
        };
    }
    if (state.region == 4) {
        classification.region = PropertyEvaluationRegion::critical_protection;
        classification.requires_high_fidelity_evaluation = true;
        classification.protection_indicator = std::max(
            classification.protection_indicator, 1.0);
        return classification;
    }
    if (state.region < 0 || state.region > 8 || state.region == 7 ||
        state.region == 8) {
        classification.region = PropertyEvaluationRegion::undetermined;
        classification.requires_high_fidelity_evaluation = true;
    } else if (classification.region ==
               PropertyEvaluationRegion::undetermined) {
        classification.region = PropertyEvaluationRegion::regular_single_phase;
        classification.requires_high_fidelity_evaluation = false;
    }

    const auto policy = carbon_dioxide_property_region_policy();
    if (state.pressure_pa >= carbon_dioxide_critical_pressure_pa &&
        std::isfinite(state.specific_heat_cp_j_kg_k)) {
        const double heat_capacity_indicator =
            state.specific_heat_cp_j_kg_k /
            policy.minimum_sensitive_specific_heat_j_kg_k;
        classification.protection_indicator = std::max(
            classification.protection_indicator, heat_capacity_indicator);
        // A large cp is a useful warning that the state lies on the
        // pseudocritical ridge, but it is not by itself proof that a local
        // polynomial is inaccurate. The adaptive package compiler validates
        // both values and gradients on every cell and omits any cell that
        // cannot meet its limits. Keep the sensitivity indicator for
        // diagnostics while allowing certified cells outside the hard core.
    }
    return classification;
}

struct CoolPropCarbonDioxideBackend::Implementation {
    explicit Implementation(CoolPropCarbonDioxideBackendOptions options)
        : mode(options.evaluation_mode),
          loaded_path(resolve_library_path(options.library_path)),
          configured_table_cache_directory(
              std::move(options.table_cache_directory)),
          temperature_mapping_validation_stride(
              options.temperature_mapping_validation_stride),
          maximum_temperature_mapping_error_k(
              options.maximum_temperature_mapping_error_k),
          maximum_temperature_mapping_derivative_relative_error(
              options.maximum_temperature_mapping_derivative_relative_error) {
        if (!std::isfinite(maximum_temperature_mapping_error_k) ||
            maximum_temperature_mapping_error_k < 0.0 ||
            !std::isfinite(
                maximum_temperature_mapping_derivative_relative_error) ||
            maximum_temperature_mapping_derivative_relative_error < 0.0) {
            throw std::invalid_argument(
                "CoolProp CO2 temperature-mapping validation tolerances "
                "must be finite and non-negative");
        }
        module = LoadLibraryExW(
            loaded_path.c_str(),
            nullptr,
            LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR |
                LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
        if (module == nullptr) {
            throw std::system_error(
                static_cast<int>(GetLastError()),
                std::system_category(),
                "cannot load optional CoolProp library " +
                    loaded_path.string());
        }

        try {
            get_global_param_string =
                load_required_function<GetGlobalParamString>(
                    module, "get_global_param_string");
            if (mode != CoolPropCarbonDioxideEvaluationMode::heos_reference) {
                configured_table_cache_directory =
                    resolve_table_cache_directory(
                        configured_table_cache_directory);
                std::filesystem::create_directories(
                    configured_table_cache_directory);
                set_config_string = load_required_function<SetConfigString>(
                    module, "set_config_string");
                std::string cache_path =
                    configured_table_cache_directory.string();
                if (!cache_path.empty() && cache_path.back() != '/' &&
                    cache_path.back() != '\\') {
                    cache_path.push_back(
                        std::filesystem::path::preferred_separator);
                }
                const char* directory_key =
                    mode == CoolPropCarbonDioxideEvaluationMode::
                                svdsbtl_heos_fast_engineering
                    ? "ALTERNATIVE_SVDTABLES_DIRECTORY"
                    : "ALTERNATIVE_TABLES_DIRECTORY";
                set_config_string(directory_key, cache_path.c_str());
            }
            get_param_index = load_required_function<GetIndex>(
                module, "get_param_index");
            get_input_pair_index = load_required_function<GetIndex>(
                module, "get_input_pair_index");
            abstract_state_factory =
                load_required_function<AbstractStateFactory>(
                    module, "AbstractState_factory");
            abstract_state_free = load_required_function<AbstractStateFree>(
                module, "AbstractState_free");
            abstract_state_update =
                load_required_function<AbstractStateUpdate>(
                    module, "AbstractState_update");
            abstract_state_keyed_output =
                load_required_function<AbstractStateKeyedOutput>(
                    module, "AbstractState_keyed_output");
            abstract_state_first_partial_derivative =
                load_required_function<AbstractStateFirstPartialDerivative>(
                    module, "AbstractState_first_partial_deriv");

            std::array<char, message_buffer_size> version_buffer{};
            if (get_global_param_string(
                    "version",
                    version_buffer.data(),
                    static_cast<int>(version_buffer.size())) == 0) {
                throw std::runtime_error(
                    "CoolProp library did not report its version");
            }
            version = version_buffer.data();
            if (version != required_coolprop_carbon_dioxide_version()) {
                throw std::runtime_error(
                    "CoolProp CO2 backend requires version " +
                    std::string(required_coolprop_carbon_dioxide_version()) +
                    ", but the loaded library reports " + version);
            }

            pressure_temperature_input = required_index(
                get_input_pair_index, "PT_INPUTS", "input pair");
            enthalpy_pressure_input = required_index(
                get_input_pair_index, "HmassP_INPUTS", "input pair");
            pressure_entropy_input = required_index(
                get_input_pair_index, "PSmass_INPUTS", "input pair");
            pressure_output = required_index(
                get_param_index, "P", "parameter");
            temperature_output = required_index(
                get_param_index, "T", "parameter");
            density_output = required_index(
                get_param_index, "Dmass", "parameter");
            enthalpy_output = required_index(
                get_param_index, "Hmass", "parameter");
            entropy_output = required_index(
                get_param_index, "Smass", "parameter");
            internal_energy_output = required_index(
                get_param_index, "Umass", "parameter");
            specific_heat_output = required_index(
                get_param_index, "Cpmass", "parameter");
            speed_of_sound_output = required_index(
                get_param_index, "speed_of_sound", "parameter");
            viscosity_output = required_index(
                get_param_index, "viscosity", "parameter");
            conductivity_output = required_index(
                get_param_index, "conductivity", "parameter");
            phase_output = required_index(
                get_param_index, "Phase", "parameter");

            std::array<char, message_buffer_size> message{};
            long error_code = 0;
            const char* state_backend = "HEOS";
            switch (mode) {
                case CoolPropCarbonDioxideEvaluationMode::heos_reference:
                    break;
                case CoolPropCarbonDioxideEvaluationMode::
                        svdsbtl_heos_fast_engineering:
                    state_backend = "SVDSBTL&HEOS";
                    break;
                case CoolPropCarbonDioxideEvaluationMode::
                        ttse_heos_fast_engineering:
                    state_backend = "TTSE&HEOS";
                    break;
                case CoolPropCarbonDioxideEvaluationMode::
                        bicubic_heos_fast_engineering:
                    state_backend = "BICUBIC&HEOS";
                    break;
                case CoolPropCarbonDioxideEvaluationMode::
                        heos_with_bicubic_temperature_mapping:
                    break;
            }
            state_handle = abstract_state_factory(
                state_backend,
                "CarbonDioxide",
                &error_code,
                message.data(),
                static_cast<long>(message.size()));
            require_success(error_code, message, "create CO2 state");
            if (state_handle == invalid_handle) {
                throw std::runtime_error(
                    "CoolProp returned an invalid CO2 state handle for " +
                    std::string(state_backend));
            }
            if (mode == CoolPropCarbonDioxideEvaluationMode::
                    heos_with_bicubic_temperature_mapping) {
                message.fill('\0');
                error_code = 0;
                temperature_mapping_state_handle = abstract_state_factory(
                    "BICUBIC&HEOS",
                    "CarbonDioxide",
                    &error_code,
                    message.data(),
                    static_cast<long>(message.size()));
                require_success(
                    error_code,
                    message,
                    "create BICUBIC CO2 temperature-mapping state");
                if (temperature_mapping_state_handle == invalid_handle) {
                    throw std::runtime_error(
                        "CoolProp returned an invalid BICUBIC CO2 "
                        "temperature-mapping state handle");
                }
            }
        } catch (...) {
            release();
            throw;
        }
    }

    ~Implementation() {
        release();
    }

    static long required_index(
        const GetIndex get_index,
        const char* name,
        const char* kind) {
        const long index = get_index(name);
        if (index < 0) {
            throw std::runtime_error(
                std::string("CoolProp 8.0.0 does not provide ") + kind +
                ": " + name);
        }
        return index;
    }

    static void require_success(
        const long error_code,
        const std::array<char, message_buffer_size>& message,
        const char* operation) {
        if (error_code != 0) {
            const std::string detail = message.data();
            throw std::out_of_range(
                std::string("CoolProp CO2 failed to ") + operation +
                (detail.empty() ? std::string{} : ": " + detail));
        }
    }

    void release() noexcept {
        if (temperature_mapping_state_handle != invalid_handle &&
            abstract_state_free != nullptr) {
            std::array<char, message_buffer_size> message{};
            long error_code = 0;
            abstract_state_free(
                temperature_mapping_state_handle,
                &error_code,
                message.data(),
                static_cast<long>(message.size()));
            temperature_mapping_state_handle = invalid_handle;
        }
        if (state_handle != invalid_handle && abstract_state_free != nullptr) {
            std::array<char, message_buffer_size> message{};
            long error_code = 0;
            abstract_state_free(
                state_handle,
                &error_code,
                message.data(),
                static_cast<long>(message.size()));
            state_handle = invalid_handle;
        }
        active_state_valid = false;
        temperature_mapping_active_state_valid = false;
        if (module != nullptr) {
            FreeLibrary(module);
            module = nullptr;
        }
    }

    void update(const long input_pair, const double first, const double second)
        const {
        if (active_state_valid && active_input_pair == input_pair &&
            active_first == first && active_second == second) {
            return;
        }
        std::array<char, message_buffer_size> message{};
        long error_code = 0;
        abstract_state_update(
            state_handle,
            input_pair,
            first,
            second,
            &error_code,
            message.data(),
            static_cast<long>(message.size()));
        require_success(error_code, message, "update the state");
        active_input_pair = input_pair;
        active_first = first;
        active_second = second;
        active_state_valid = true;
        ++native_state_updates;
    }

    void update_temperature_mapping(
        const long input_pair,
        const double first,
        const double second) const {
        if (temperature_mapping_state_handle == invalid_handle) {
            throw std::logic_error(
                "CoolProp CO2 accelerated temperature mapping is not active");
        }
        if (temperature_mapping_active_state_valid &&
            temperature_mapping_active_input_pair == input_pair &&
            temperature_mapping_active_first == first &&
            temperature_mapping_active_second == second) {
            return;
        }
        std::array<char, message_buffer_size> message{};
        long error_code = 0;
        abstract_state_update(
            temperature_mapping_state_handle,
            input_pair,
            first,
            second,
            &error_code,
            message.data(),
            static_cast<long>(message.size()));
        require_success(
            error_code, message, "update the accelerated temperature state");
        temperature_mapping_active_input_pair = input_pair;
        temperature_mapping_active_first = first;
        temperature_mapping_active_second = second;
        temperature_mapping_active_state_valid = true;
        ++temperature_mapping_native_state_updates;
    }

    void clear_query_cache() const noexcept {
        pressure_temperature_cache.clear();
        pressure_enthalpy_cache.clear();
        pressure_entropy_cache.clear();
        pressure_entropy_enthalpy_derivative_cache.clear();
        pressure_enthalpy_derivative_cache.clear();
        pressure_enthalpy_temperature_derivative_cache.clear();
        active_state_valid = false;
        active_input_pair = -1;
        active_first = 0.0;
        active_second = 0.0;
        native_state_updates = 0U;
        temperature_mapping_active_state_valid = false;
        temperature_mapping_active_input_pair = -1;
        temperature_mapping_active_first = 0.0;
        temperature_mapping_active_second = 0.0;
        temperature_mapping_native_state_updates = 0U;
        temperature_mapping_fast_attempts = 0U;
        temperature_mapping_fast_successes = 0U;
        temperature_mapping_fallbacks = 0U;
        temperature_mapping_validation_checks = 0U;
        temperature_mapping_validation_failures = 0U;
        pressure_temperature_region_queries.clear();
        pressure_enthalpy_region_queries.clear();
        pressure_entropy_region_queries.clear();
        pressure_enthalpy_derivative_region_queries.clear();
        temperature_mapping_region_queries.clear();
    }

    double output_from(
        const long handle,
        const long parameter,
        const char* name) const {
        std::array<char, message_buffer_size> message{};
        long error_code = 0;
        const double value = abstract_state_keyed_output(
            handle,
            parameter,
            &error_code,
            message.data(),
            static_cast<long>(message.size()));
        require_success(error_code, message, name);
        return value;
    }

    double output(const long parameter, const char* name) const {
        return output_from(state_handle, parameter, name);
    }

    double first_partial_derivative(
        const long output_parameter,
        const long with_respect_to,
        const long held_constant,
        const char* name) const {
        std::array<char, message_buffer_size> message{};
        long error_code = 0;
        const double value = abstract_state_first_partial_derivative(
            state_handle,
            output_parameter,
            with_respect_to,
            held_constant,
            &error_code,
            message.data(),
            static_cast<long>(message.size()));
        require_success(error_code, message, name);
        require_finite(value, name);
        return value;
    }

    double temperature_mapping_output(
        const long parameter,
        const char* name) const {
        return output_from(temperature_mapping_state_handle, parameter, name);
    }

    double first_partial_derivative_from(
        const long handle,
        const long output_parameter,
        const long with_respect_to,
        const long held_constant,
        const char* name) const {
        std::array<char, message_buffer_size> message{};
        long error_code = 0;
        const double value = abstract_state_first_partial_derivative(
            handle,
            output_parameter,
            with_respect_to,
            held_constant,
            &error_code,
            message.data(),
            static_cast<long>(message.size()));
        require_success(error_code, message, name);
        require_finite(value, name);
        return value;
    }

    double temperature_mapping_first_partial_derivative(
        const long output_parameter,
        const long with_respect_to,
        const long held_constant,
        const char* name) const {
        return first_partial_derivative_from(
            temperature_mapping_state_handle,
            output_parameter,
            with_respect_to,
            held_constant,
            name);
    }

    double finite_difference_specific_heat() const {
        if (!active_state_valid) {
            throw std::logic_error(
                "CoolProp CO2 specific-heat evaluation has no active state");
        }
        const long saved_input_pair = active_input_pair;
        const double saved_first = active_first;
        const double saved_second = active_second;
        const double pressure = output(pressure_output, "read pressure for Cp");
        const double enthalpy =
            output(enthalpy_output, "read enthalpy for Cp");
        const auto& envelope = coolprop_capabilities.validity_envelope;
        const double step = std::max(1.0e-3, 1.0e-6 * std::abs(enthalpy));
        const double lower_enthalpy = std::max(
            envelope.minimum_specific_enthalpy_j_kg, enthalpy - step);
        const double upper_enthalpy = std::min(
            envelope.maximum_specific_enthalpy_j_kg, enthalpy + step);
        if (!(lower_enthalpy < upper_enthalpy)) {
            throw std::out_of_range(
                "CoolProp CO2 cannot form a finite-difference Cp stencil");
        }
        try {
            update(
                enthalpy_pressure_input, lower_enthalpy, pressure);
            const double lower_temperature =
                output(temperature_output, "read lower temperature for Cp");
            update(
                enthalpy_pressure_input, upper_enthalpy, pressure);
            const double upper_temperature =
                output(temperature_output, "read upper temperature for Cp");
            update(saved_input_pair, saved_first, saved_second);
            const double d_temperature_d_enthalpy =
                (upper_temperature - lower_temperature) /
                (upper_enthalpy - lower_enthalpy);
            const double result = 1.0 / d_temperature_d_enthalpy;
            require_finite_positive(result, "finite-difference specific heat");
            return result;
        } catch (...) {
            try {
                update(saved_input_pair, saved_first, saved_second);
            } catch (...) {
                active_state_valid = false;
            }
            throw;
        }
    }

    PropertyResult result() const {
        const double phase_value = output(phase_output, "read the phase");
        require_finite(phase_value, "phase classification");
        const long phase = std::lround(phase_value);
        const double state_pressure = output(pressure_output, "read pressure");
        const double state_temperature =
            output(temperature_output, "read temperature");
        const bool fast_table_unclassified =
            mode == CoolPropCarbonDioxideEvaluationMode::
                        svdsbtl_heos_fast_engineering &&
            phase == 8 && state_pressure >=
                coolprop_fast_engineering_capabilities.validity_envelope
                    .minimum_pressure_pa;
        if (!fast_table_unclassified &&
            (phase <= coolprop_phase_liquid ||
             phase >= coolprop_phase_two_phase)) {
            throw std::out_of_range(
                "CoolProp CO2 state is not single-phase gas or "
                "supercritical fluid: phase=" + std::to_string(phase) +
                " pressure_pa=" + std::to_string(state_pressure) +
                " temperature_k=" + std::to_string(state_temperature));
        }

        const double specific_heat =
            mode == CoolPropCarbonDioxideEvaluationMode::
                        svdsbtl_heos_fast_engineering
            ? finite_difference_specific_heat()
            : output(specific_heat_output, "read specific heat");
        PropertyResult value{
            .region = static_cast<int>(phase),
            .pressure_pa = state_pressure,
            .temperature_k = state_temperature,
            .density_kg_m3 = output(density_output, "read density"),
            .specific_enthalpy_j_kg =
                output(enthalpy_output, "read specific enthalpy"),
            .specific_entropy_j_kg_k =
                output(entropy_output, "read specific entropy"),
            .specific_internal_energy_j_kg =
                output(internal_energy_output, "read specific internal energy"),
            .specific_heat_cp_j_kg_k = specific_heat,
            .speed_of_sound_m_s =
                output(speed_of_sound_output, "read speed of sound"),
            .dynamic_viscosity_pa_s =
                output(viscosity_output, "read dynamic viscosity"),
            .thermal_conductivity_w_m_k =
                output(conductivity_output, "read thermal conductivity"),
        };
        value.specific_volume_m3_kg = 1.0 / value.density_kg_m3;
        value.prandtl_number =
            value.specific_heat_cp_j_kg_k *
            value.dynamic_viscosity_pa_s /
            value.thermal_conductivity_w_m_k;

        require_finite_positive(value.pressure_pa, "pressure");
        require_finite_positive(value.temperature_k, "temperature");
        require_finite_positive(value.density_kg_m3, "density");
        require_finite_positive(value.specific_volume_m3_kg, "specific volume");
        require_finite(value.specific_enthalpy_j_kg, "specific enthalpy");
        require_finite(value.specific_entropy_j_kg_k, "specific entropy");
        require_finite(
            value.specific_internal_energy_j_kg, "specific internal energy");
        require_finite_positive(value.specific_heat_cp_j_kg_k, "specific heat");
        require_finite_positive(value.speed_of_sound_m_s, "speed of sound");
        require_finite_positive(
            value.dynamic_viscosity_pa_s, "dynamic viscosity");
        require_finite_positive(
            value.thermal_conductivity_w_m_k, "thermal conductivity");
        require_finite_positive(value.prandtl_number, "Prandtl number");

        const auto& envelope = coolprop_capabilities.validity_envelope;
        require_returned_in_range(
            value.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa,
            "pressure");
        require_returned_in_range(
            value.temperature_k,
            envelope.minimum_temperature_k,
            envelope.maximum_temperature_k,
            "temperature");
        return value;
    }

    PressureEnthalpyPropertyDerivatives derivatives_from_active_state(
        const PropertyResult& state) const {
        const long pressure = pressure_output;
        const long enthalpy = enthalpy_output;
        return {
            .state = state,
            .d_temperature_d_pressure_at_enthalpy =
                first_partial_derivative(
                    temperature_output,
                    pressure, enthalpy,
                    "read dT/dP at constant enthalpy"),
            .d_temperature_d_enthalpy_at_pressure =
                first_partial_derivative(
                    temperature_output,
                    enthalpy, pressure,
                    "read dT/dH at constant pressure"),
            .d_density_d_pressure_at_enthalpy =
                first_partial_derivative(
                    density_output,
                    pressure, enthalpy,
                    "read dD/dP at constant enthalpy"),
            .d_density_d_enthalpy_at_pressure =
                first_partial_derivative(
                    density_output,
                    enthalpy, pressure,
                    "read dD/dH at constant pressure"),
            .d_internal_energy_d_pressure_at_enthalpy =
                first_partial_derivative(
                    internal_energy_output,
                    pressure, enthalpy,
                    "read dU/dP at constant enthalpy"),
            .d_internal_energy_d_enthalpy_at_pressure =
                first_partial_derivative(
                    internal_energy_output,
                    enthalpy, pressure,
                    "read dU/dH at constant pressure"),
            .d_entropy_d_pressure_at_enthalpy =
                first_partial_derivative(
                    entropy_output,
                    pressure, enthalpy,
                    "read dS/dP at constant enthalpy"),
            .d_entropy_d_enthalpy_at_pressure =
                first_partial_derivative(
                    entropy_output,
                    enthalpy, pressure,
                    "read dS/dH at constant pressure"),
        };
    }

    HMODULE module{};
    long state_handle{invalid_handle};
    long temperature_mapping_state_handle{invalid_handle};
    CoolPropCarbonDioxideEvaluationMode mode{
        CoolPropCarbonDioxideEvaluationMode::heos_reference};
    std::filesystem::path loaded_path;
    std::filesystem::path configured_table_cache_directory;
    std::string version;
    std::size_t temperature_mapping_validation_stride{1024U};
    double maximum_temperature_mapping_error_k{0.05};
    double maximum_temperature_mapping_derivative_relative_error{0.01};

    GetGlobalParamString get_global_param_string{};
    SetConfigString set_config_string{};
    GetIndex get_param_index{};
    GetIndex get_input_pair_index{};
    AbstractStateFactory abstract_state_factory{};
    AbstractStateFree abstract_state_free{};
    AbstractStateUpdate abstract_state_update{};
    AbstractStateKeyedOutput abstract_state_keyed_output{};
    AbstractStateFirstPartialDerivative
        abstract_state_first_partial_derivative{};

    long pressure_temperature_input{-1};
    long enthalpy_pressure_input{-1};
    long pressure_entropy_input{-1};
    long pressure_output{-1};
    long temperature_output{-1};
    long density_output{-1};
    long enthalpy_output{-1};
    long entropy_output{-1};
    long internal_energy_output{-1};
    long specific_heat_output{-1};
    long speed_of_sound_output{-1};
    long viscosity_output{-1};
    long conductivity_output{-1};
    long phase_output{-1};

    mutable ExactTwoCoordinateCache<PropertyResult, 128U>
        pressure_temperature_cache;
    mutable ExactTwoCoordinateCache<PropertyResult, 512U>
        pressure_enthalpy_cache;
    mutable ExactTwoCoordinateCache<PropertyResult, 128U>
        pressure_entropy_cache;
    mutable ExactTwoCoordinateCache<CachedIsentropicEnthalpyMapping, 128U>
        pressure_entropy_enthalpy_derivative_cache;
    mutable ExactTwoCoordinateCache<
        PressureEnthalpyPropertyDerivatives, 512U>
        pressure_enthalpy_derivative_cache;
    mutable ExactTwoCoordinateCache<
        PressureEnthalpyTemperatureDerivatives, 512U>
        pressure_enthalpy_temperature_derivative_cache;
    mutable long active_input_pair{-1};
    mutable double active_first{};
    mutable double active_second{};
    mutable bool active_state_valid{};
    mutable std::uint64_t native_state_updates{};
    mutable long temperature_mapping_active_input_pair{-1};
    mutable double temperature_mapping_active_first{};
    mutable double temperature_mapping_active_second{};
    mutable bool temperature_mapping_active_state_valid{};
    mutable std::uint64_t temperature_mapping_native_state_updates{};
    mutable std::uint64_t temperature_mapping_fast_attempts{};
    mutable std::uint64_t temperature_mapping_fast_successes{};
    mutable std::uint64_t temperature_mapping_fallbacks{};
    mutable std::uint64_t temperature_mapping_validation_checks{};
    mutable std::uint64_t temperature_mapping_validation_failures{};
    mutable bool temperature_mapping_fast_path_disabled{};
    mutable PropertyRegionQueryStatistics pressure_temperature_region_queries;
    mutable PropertyRegionQueryStatistics pressure_enthalpy_region_queries;
    mutable PropertyRegionQueryStatistics pressure_entropy_region_queries;
    mutable PropertyRegionQueryStatistics
        pressure_enthalpy_derivative_region_queries;
    mutable PropertyRegionQueryStatistics temperature_mapping_region_queries;
};

CoolPropCarbonDioxideBackend::CoolPropCarbonDioxideBackend()
    : CoolPropCarbonDioxideBackend(std::filesystem::path{}) {}

CoolPropCarbonDioxideBackend::CoolPropCarbonDioxideBackend(
    const std::filesystem::path& library_path)
    : CoolPropCarbonDioxideBackend(CoolPropCarbonDioxideBackendOptions{
          .library_path = library_path,
      }) {}

CoolPropCarbonDioxideBackend::CoolPropCarbonDioxideBackend(
    CoolPropCarbonDioxideBackendOptions options)
    : implementation_(std::make_unique<Implementation>(std::move(options))) {}

CoolPropCarbonDioxideBackend::~CoolPropCarbonDioxideBackend() = default;

std::string_view CoolPropCarbonDioxideBackend::id() const noexcept {
    return capabilities().backend_id;
}

const PropertyBackendCapabilities&
CoolPropCarbonDioxideBackend::capabilities() const noexcept {
    switch (implementation_->mode) {
        case CoolPropCarbonDioxideEvaluationMode::heos_reference:
            return coolprop_capabilities;
        case CoolPropCarbonDioxideEvaluationMode::
                svdsbtl_heos_fast_engineering:
            return coolprop_fast_engineering_capabilities;
        case CoolPropCarbonDioxideEvaluationMode::
                ttse_heos_fast_engineering:
            return coolprop_ttse_fast_capabilities;
        case CoolPropCarbonDioxideEvaluationMode::
                bicubic_heos_fast_engineering:
            return coolprop_bicubic_fast_capabilities;
        case CoolPropCarbonDioxideEvaluationMode::
                heos_with_bicubic_temperature_mapping:
            return coolprop_hybrid_capabilities;
    }
    return coolprop_capabilities;
}

PropertyRegionClassification CoolPropCarbonDioxideBackend::classify_region(
    const PressureTemperaturePoint point) const noexcept {
    return classify_carbon_dioxide_region(point);
}

PropertyRegionClassification CoolPropCarbonDioxideBackend::classify_region(
    const PressureEnthalpyPoint point) const noexcept {
    const auto& envelope = capabilities().validity_envelope;
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.specific_enthalpy_j_kg) ||
        point.pressure_pa < envelope.minimum_pressure_pa ||
        point.pressure_pa > envelope.maximum_pressure_pa ||
        point.specific_enthalpy_j_kg <
            envelope.minimum_specific_enthalpy_j_kg ||
        point.specific_enthalpy_j_kg >
            envelope.maximum_specific_enthalpy_j_kg) {
        return {
            .region = PropertyEvaluationRegion::outside_supported_domain,
            .requires_high_fidelity_evaluation = true,
            .protection_indicator = 1.0,
        };
    }
    // A p-h classifier needs a compiled backward map to recover temperature
    // without performing the expensive reference flash. Until that general
    // property-package layer is installed, request the high-fidelity path.
    return {
        .region = PropertyEvaluationRegion::undetermined,
        .requires_high_fidelity_evaluation = true,
        .protection_indicator = 0.0,
    };
}

PropertyRegionClassification CoolPropCarbonDioxideBackend::classify_region(
    const PropertyResult& state) const noexcept {
    return classify_carbon_dioxide_region(state);
}

PropertyResult CoolPropCarbonDioxideBackend::evaluate(
    const PressureTemperaturePoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    require_in_range(
        point.temperature_k,
        envelope.minimum_temperature_k,
        envelope.maximum_temperature_k,
        "temperature");
    if (const PropertyResult* cached =
            implementation_->pressure_temperature_cache.find(
                point.pressure_pa, point.temperature_k)) {
        implementation_->pressure_temperature_region_queries.record(
            classify_carbon_dioxide_region(*cached).region);
        return *cached;
    }
    implementation_->update(
        implementation_->pressure_temperature_input,
        point.pressure_pa,
        point.temperature_k);
    const PropertyResult result = implementation_->result();
    implementation_->pressure_temperature_region_queries.record(
        classify_carbon_dioxide_region(result).region);
    implementation_->pressure_temperature_cache.insert(
        point.pressure_pa, point.temperature_k, result);
    return result;
}

PropertyResult CoolPropCarbonDioxideBackend::evaluate(
    const PressureEnthalpyPoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    require_in_range(
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg,
        "specific enthalpy");
    if (const PropertyResult* cached =
            implementation_->pressure_enthalpy_cache.find(
                point.pressure_pa, point.specific_enthalpy_j_kg)) {
        implementation_->pressure_enthalpy_region_queries.record(
            classify_carbon_dioxide_region(*cached).region);
        return *cached;
    }
    implementation_->update(
        implementation_->enthalpy_pressure_input,
        point.specific_enthalpy_j_kg,
        point.pressure_pa);
    const PropertyResult result = implementation_->result();
    implementation_->pressure_enthalpy_region_queries.record(
        classify_carbon_dioxide_region(result).region);
    implementation_->pressure_enthalpy_cache.insert(
        point.pressure_pa, point.specific_enthalpy_j_kg, result);
    return result;
}

PropertyResult CoolPropCarbonDioxideBackend::evaluate_pressure_entropy(
    const PressureEntropyPoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    if (!std::isfinite(point.specific_entropy_j_kg_k)) {
        throw std::invalid_argument(
            "CoolProp CO2 requires a finite specific entropy");
    }
    if (const PropertyResult* cached =
            implementation_->pressure_entropy_cache.find(
                point.pressure_pa, point.specific_entropy_j_kg_k)) {
        implementation_->pressure_entropy_region_queries.record(
            classify_carbon_dioxide_region(*cached).region);
        return *cached;
    }
    implementation_->update(
        implementation_->pressure_entropy_input,
        point.pressure_pa,
        point.specific_entropy_j_kg_k);
    const PropertyResult result = implementation_->result();
    implementation_->pressure_entropy_region_queries.record(
        classify_carbon_dioxide_region(result).region);
    implementation_->pressure_entropy_cache.insert(
        point.pressure_pa, point.specific_entropy_j_kg_k, result);
    return result;
}

PressureEntropyEnthalpyDerivatives
CoolPropCarbonDioxideBackend::
    evaluate_isentropic_enthalpy_with_derivatives(
        const PressureEntropyPoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    if (!std::isfinite(point.specific_entropy_j_kg_k)) {
        throw std::invalid_argument(
            "CoolProp CO2 requires a finite specific entropy");
    }
    if (implementation_->mode == CoolPropCarbonDioxideEvaluationMode::
            svdsbtl_heos_fast_engineering) {
        return PropertyBackend::
            evaluate_isentropic_enthalpy_with_derivatives(point);
    }

    if (const CachedIsentropicEnthalpyMapping* cached =
            implementation_->pressure_entropy_enthalpy_derivative_cache.find(
                point.pressure_pa, point.specific_entropy_j_kg_k)) {
        implementation_->pressure_entropy_region_queries.record(
            cached->region);
        return cached->value;
    }

    implementation_->update(
        implementation_->pressure_entropy_input,
        point.pressure_pa,
        point.specific_entropy_j_kg_k);
    const double phase_value = implementation_->output(
        implementation_->phase_output, "read the isentropic outlet phase");
    require_finite(phase_value, "isentropic outlet phase classification");
    const long phase = std::lround(phase_value);
    const double temperature_k = implementation_->output(
        implementation_->temperature_output,
        "read the isentropic outlet temperature");
    if (phase <= coolprop_phase_liquid || phase >= coolprop_phase_two_phase) {
        throw std::out_of_range(
            "CoolProp CO2 isentropic outlet is not single-phase gas or "
            "supercritical fluid: phase=" + std::to_string(phase) +
            " pressure_pa=" + std::to_string(point.pressure_pa) +
            " temperature_k=" + std::to_string(temperature_k));
    }
    const double specific_heat = implementation_->output(
        implementation_->specific_heat_output,
        "read the isentropic outlet specific heat");
    const auto region = classify_carbon_dioxide_region(PropertyResult{
        .region = static_cast<int>(phase),
        .pressure_pa = point.pressure_pa,
        .temperature_k = temperature_k,
        .specific_heat_cp_j_kg_k = specific_heat,
    }).region;
    implementation_->pressure_entropy_region_queries.record(region);
    const PressureEntropyEnthalpyDerivatives result{
        .specific_enthalpy_j_kg = implementation_->output(
            implementation_->enthalpy_output,
            "read the isentropic outlet specific enthalpy"),
        .d_enthalpy_d_pressure_at_entropy =
            implementation_->first_partial_derivative(
                implementation_->enthalpy_output,
                implementation_->pressure_output,
                implementation_->entropy_output,
                "calculate dh/dp at constant entropy"),
        .d_enthalpy_d_entropy_at_pressure =
            implementation_->first_partial_derivative(
                implementation_->enthalpy_output,
                implementation_->entropy_output,
                implementation_->pressure_output,
                "calculate dh/ds at constant pressure"),
    };
    implementation_->pressure_entropy_enthalpy_derivative_cache.insert(
        point.pressure_pa,
        point.specific_entropy_j_kg_k,
        CachedIsentropicEnthalpyMapping{result, region});
    return result;
}

PressureEnthalpyPropertyDerivatives
CoolPropCarbonDioxideBackend::evaluate_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    require_in_range(
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg,
        "specific enthalpy");
    if (implementation_->mode == CoolPropCarbonDioxideEvaluationMode::
            svdsbtl_heos_fast_engineering) {
        return PropertyBackend::evaluate_with_derivatives(point);
    }
    if (const PressureEnthalpyPropertyDerivatives* cached =
            implementation_->pressure_enthalpy_derivative_cache.find(
                point.pressure_pa, point.specific_enthalpy_j_kg)) {
        implementation_->pressure_enthalpy_derivative_region_queries.record(
            classify_carbon_dioxide_region(cached->state).region);
        return *cached;
    }
    implementation_->update(
        implementation_->enthalpy_pressure_input,
        point.specific_enthalpy_j_kg,
        point.pressure_pa);
    const PropertyResult state = implementation_->result();
    const PressureEnthalpyPropertyDerivatives result =
        implementation_->derivatives_from_active_state(state);
    implementation_->pressure_enthalpy_derivative_cache.insert(
        point.pressure_pa, point.specific_enthalpy_j_kg, result);
    implementation_->pressure_enthalpy_cache.insert(
        point.pressure_pa, point.specific_enthalpy_j_kg, state);
    implementation_->pressure_enthalpy_derivative_region_queries.record(
        classify_carbon_dioxide_region(state).region);
    return result;
}

PressureEnthalpyTemperatureDerivatives
CoolPropCarbonDioxideBackend::evaluate_temperature_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const auto& envelope = capabilities().validity_envelope;
    require_in_range(
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        "pressure");
    require_in_range(
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg,
        "specific enthalpy");
    if (const PressureEnthalpyTemperatureDerivatives* cached =
            implementation_->pressure_enthalpy_temperature_derivative_cache
                .find(point.pressure_pa, point.specific_enthalpy_j_kg)) {
        implementation_->temperature_mapping_region_queries.record(
            classify_carbon_dioxide_region(PressureTemperaturePoint{
                .pressure_pa = point.pressure_pa,
                .temperature_k = cached->temperature_k,
            }).region);
        return *cached;
    }

    const auto validate_mapping = [&envelope](
        const PressureEnthalpyTemperatureDerivatives& value) {
        require_finite_positive(value.temperature_k, "temperature");
        require_returned_in_range(
            value.temperature_k,
            envelope.minimum_temperature_k,
            envelope.maximum_temperature_k,
            "temperature");
        require_finite(
            value.d_temperature_d_pressure_at_enthalpy,
            "dT/dP at constant enthalpy");
        require_finite(
            value.d_temperature_d_enthalpy_at_pressure,
            "dT/dH at constant pressure");
    };
    const auto evaluate_heos_mapping = [this, point, &validate_mapping] {
        implementation_->update(
            implementation_->enthalpy_pressure_input,
            point.specific_enthalpy_j_kg,
            point.pressure_pa);
        PressureEnthalpyTemperatureDerivatives value{
            .temperature_k = implementation_->output(
                implementation_->temperature_output, "read HEOS temperature"),
            .d_temperature_d_pressure_at_enthalpy =
                implementation_->first_partial_derivative(
                    implementation_->temperature_output,
                    implementation_->pressure_output,
                    implementation_->enthalpy_output,
                    "read HEOS dT/dP at constant enthalpy"),
            .d_temperature_d_enthalpy_at_pressure =
                implementation_->first_partial_derivative(
                    implementation_->temperature_output,
                    implementation_->enthalpy_output,
                    implementation_->pressure_output,
                    "read HEOS dT/dH at constant pressure"),
        };
        validate_mapping(value);
        return value;
    };

    if (implementation_->mode == CoolPropCarbonDioxideEvaluationMode::
            heos_with_bicubic_temperature_mapping) {
        PressureEnthalpyTemperatureDerivatives result;
        bool use_reference =
            implementation_->temperature_mapping_fast_path_disabled;
        if (!use_reference) {
            ++implementation_->temperature_mapping_fast_attempts;
            try {
                implementation_->update_temperature_mapping(
                    implementation_->enthalpy_pressure_input,
                    point.specific_enthalpy_j_kg,
                    point.pressure_pa);
                result = {
                    .temperature_k =
                        implementation_->temperature_mapping_output(
                            implementation_->temperature_output,
                            "read BICUBIC temperature"),
                    .d_temperature_d_pressure_at_enthalpy =
                        implementation_->
                            temperature_mapping_first_partial_derivative(
                                implementation_->temperature_output,
                                implementation_->pressure_output,
                                implementation_->enthalpy_output,
                                "read BICUBIC dT/dP at constant enthalpy"),
                    .d_temperature_d_enthalpy_at_pressure =
                        implementation_->
                            temperature_mapping_first_partial_derivative(
                                implementation_->temperature_output,
                                implementation_->enthalpy_output,
                                implementation_->pressure_output,
                                "read BICUBIC dT/dH at constant pressure"),
                };
                validate_mapping(result);

                const std::size_t stride =
                    implementation_->temperature_mapping_validation_stride;
                const bool validate_against_reference = stride > 0U &&
                    (implementation_->temperature_mapping_fast_attempts - 1U) %
                            stride ==
                        0U;
                if (validate_against_reference) {
                    ++implementation_->temperature_mapping_validation_checks;
                    const PressureEnthalpyTemperatureDerivatives reference =
                        evaluate_heos_mapping();
                    const auto relative_error = [](const double actual,
                                                   const double expected) {
                        return std::abs(actual - expected) /
                            std::max(std::abs(expected), 1.0e-12);
                    };
                    const bool accepted =
                        std::abs(
                            result.temperature_k - reference.temperature_k) <=
                            implementation_->
                                maximum_temperature_mapping_error_k &&
                        relative_error(
                            result.d_temperature_d_pressure_at_enthalpy,
                            reference.d_temperature_d_pressure_at_enthalpy) <=
                            implementation_->
                                maximum_temperature_mapping_derivative_relative_error &&
                        relative_error(
                            result.d_temperature_d_enthalpy_at_pressure,
                            reference.d_temperature_d_enthalpy_at_pressure) <=
                            implementation_->
                                maximum_temperature_mapping_derivative_relative_error;
                    if (!accepted) {
                        ++implementation_->
                            temperature_mapping_validation_failures;
                        implementation_->temperature_mapping_fast_path_disabled =
                            true;
                        result = reference;
                        use_reference = true;
                    }
                }
            } catch (const std::exception&) {
                implementation_->temperature_mapping_active_state_valid = false;
                implementation_->temperature_mapping_fast_path_disabled = true;
                result = {};
                use_reference = true;
            }
        }
        if (use_reference) {
            ++implementation_->temperature_mapping_fallbacks;
            if (result.temperature_k == 0.0) {
                result = evaluate_heos_mapping();
            }
        } else {
            ++implementation_->temperature_mapping_fast_successes;
        }
        implementation_->pressure_enthalpy_temperature_derivative_cache.insert(
            point.pressure_pa, point.specific_enthalpy_j_kg, result);
        implementation_->temperature_mapping_region_queries.record(
            classify_carbon_dioxide_region(PressureTemperaturePoint{
                .pressure_pa = point.pressure_pa,
                .temperature_k = result.temperature_k,
            }).region);
        return result;
    }

    implementation_->update(
        implementation_->enthalpy_pressure_input,
        point.specific_enthalpy_j_kg,
        point.pressure_pa);
    const double temperature = implementation_->output(
        implementation_->temperature_output, "read temperature");
    require_finite_positive(temperature, "temperature");
    require_returned_in_range(
        temperature,
        envelope.minimum_temperature_k,
        envelope.maximum_temperature_k,
        "temperature");

    PressureEnthalpyTemperatureDerivatives result{
        .temperature_k = temperature,
    };
    if (implementation_->mode != CoolPropCarbonDioxideEvaluationMode::
            svdsbtl_heos_fast_engineering) {
        result.d_temperature_d_pressure_at_enthalpy =
            implementation_->first_partial_derivative(
                implementation_->temperature_output,
                implementation_->pressure_output,
                implementation_->enthalpy_output,
                "read dT/dP at constant enthalpy");
        result.d_temperature_d_enthalpy_at_pressure =
            implementation_->first_partial_derivative(
                implementation_->temperature_output,
                implementation_->enthalpy_output,
                implementation_->pressure_output,
                "read dT/dH at constant pressure");
    } else {
        const double pressure_step =
            std::max(1.0e-3, 1.0e-6 * std::abs(point.pressure_pa));
        const double enthalpy_step = std::max(
            1.0e-3, 1.0e-6 * std::abs(point.specific_enthalpy_j_kg));
        const double lower_pressure = std::max(
            envelope.minimum_pressure_pa, point.pressure_pa - pressure_step);
        const double upper_pressure = std::min(
            envelope.maximum_pressure_pa, point.pressure_pa + pressure_step);
        const double lower_enthalpy = std::max(
            envelope.minimum_specific_enthalpy_j_kg,
            point.specific_enthalpy_j_kg - enthalpy_step);
        const double upper_enthalpy = std::min(
            envelope.maximum_specific_enthalpy_j_kg,
            point.specific_enthalpy_j_kg + enthalpy_step);
        if (!(lower_pressure < upper_pressure) ||
            !(lower_enthalpy < upper_enthalpy)) {
            throw std::out_of_range(
                "CoolProp CO2 cannot form a local temperature derivative "
                "stencil");
        }

        try {
            implementation_->update(
                implementation_->enthalpy_pressure_input,
                point.specific_enthalpy_j_kg,
                lower_pressure);
            const double lower_pressure_temperature = implementation_->output(
                implementation_->temperature_output,
                "read lower-pressure temperature");
            implementation_->update(
                implementation_->enthalpy_pressure_input,
                point.specific_enthalpy_j_kg,
                upper_pressure);
            const double upper_pressure_temperature = implementation_->output(
                implementation_->temperature_output,
                "read upper-pressure temperature");
            implementation_->update(
                implementation_->enthalpy_pressure_input,
                lower_enthalpy,
                point.pressure_pa);
            const double lower_enthalpy_temperature =
                implementation_->output(
                    implementation_->temperature_output,
                    "read lower-enthalpy temperature");
            implementation_->update(
                implementation_->enthalpy_pressure_input,
                upper_enthalpy,
                point.pressure_pa);
            const double upper_enthalpy_temperature =
                implementation_->output(
                    implementation_->temperature_output,
                    "read upper-enthalpy temperature");
            implementation_->update(
                implementation_->enthalpy_pressure_input,
                point.specific_enthalpy_j_kg,
                point.pressure_pa);

            result.d_temperature_d_pressure_at_enthalpy =
                (upper_pressure_temperature - lower_pressure_temperature) /
                (upper_pressure - lower_pressure);
            result.d_temperature_d_enthalpy_at_pressure =
                (upper_enthalpy_temperature - lower_enthalpy_temperature) /
                (upper_enthalpy - lower_enthalpy);
        } catch (...) {
            try {
                implementation_->update(
                    implementation_->enthalpy_pressure_input,
                    point.specific_enthalpy_j_kg,
                    point.pressure_pa);
            } catch (...) {
                implementation_->active_state_valid = false;
            }
            throw;
        }
    }

    require_finite(
        result.d_temperature_d_pressure_at_enthalpy,
        "dT/dP at constant enthalpy");
    require_finite(
        result.d_temperature_d_enthalpy_at_pressure,
        "dT/dH at constant pressure");
    implementation_->pressure_enthalpy_temperature_derivative_cache.insert(
        point.pressure_pa, point.specific_enthalpy_j_kg, result);
    implementation_->temperature_mapping_region_queries.record(
        classify_carbon_dioxide_region(PressureTemperaturePoint{
            .pressure_pa = point.pressure_pa,
            .temperature_k = result.temperature_k,
        }).region);
    return result;
}

std::string_view CoolPropCarbonDioxideBackend::library_version() const noexcept {
    return implementation_->version;
}

const std::filesystem::path&
CoolPropCarbonDioxideBackend::library_path() const noexcept {
    return implementation_->loaded_path;
}

CoolPropCarbonDioxideEvaluationMode
CoolPropCarbonDioxideBackend::evaluation_mode() const noexcept {
    return implementation_->mode;
}

std::string_view
CoolPropCarbonDioxideBackend::evaluation_mode_id() const noexcept {
    switch (implementation_->mode) {
        case CoolPropCarbonDioxideEvaluationMode::heos_reference:
            return "heos_reference";
        case CoolPropCarbonDioxideEvaluationMode::
                svdsbtl_heos_fast_engineering:
            return "svdsbtl_heos_fast_engineering";
        case CoolPropCarbonDioxideEvaluationMode::
                ttse_heos_fast_engineering:
            return "ttse_heos_fast_engineering";
        case CoolPropCarbonDioxideEvaluationMode::
                bicubic_heos_fast_engineering:
            return "bicubic_heos_fast_engineering";
        case CoolPropCarbonDioxideEvaluationMode::
                heos_with_bicubic_temperature_mapping:
            return "heos_with_bicubic_temperature_mapping";
    }
    return "unknown";
}

const std::filesystem::path&
CoolPropCarbonDioxideBackend::table_cache_directory() const noexcept {
    return implementation_->configured_table_cache_directory;
}

CoolPropCarbonDioxideCacheStatistics
CoolPropCarbonDioxideBackend::cache_statistics() const noexcept {
    return {
        .pressure_temperature_hits =
            implementation_->pressure_temperature_cache.hits(),
        .pressure_temperature_misses =
            implementation_->pressure_temperature_cache.misses(),
        .pressure_enthalpy_hits =
            implementation_->pressure_enthalpy_cache.hits(),
        .pressure_enthalpy_misses =
            implementation_->pressure_enthalpy_cache.misses(),
        .pressure_entropy_hits =
            implementation_->pressure_entropy_cache.hits() +
            implementation_->pressure_entropy_enthalpy_derivative_cache.hits(),
        .pressure_entropy_misses =
            implementation_->pressure_entropy_cache.misses() +
            implementation_->pressure_entropy_enthalpy_derivative_cache.misses(),
        .pressure_enthalpy_derivative_hits =
            implementation_->pressure_enthalpy_derivative_cache.hits(),
        .pressure_enthalpy_derivative_misses =
            implementation_->pressure_enthalpy_derivative_cache.misses(),
        .pressure_enthalpy_temperature_derivative_hits =
            implementation_->pressure_enthalpy_temperature_derivative_cache
                .hits(),
        .pressure_enthalpy_temperature_derivative_misses =
            implementation_->pressure_enthalpy_temperature_derivative_cache
                .misses(),
        .native_state_updates = implementation_->native_state_updates,
        .temperature_mapping_native_state_updates =
            implementation_->temperature_mapping_native_state_updates,
        .temperature_mapping_fast_attempts =
            implementation_->temperature_mapping_fast_attempts,
        .temperature_mapping_fast_successes =
            implementation_->temperature_mapping_fast_successes,
        .temperature_mapping_fallbacks =
            implementation_->temperature_mapping_fallbacks,
        .temperature_mapping_validation_checks =
            implementation_->temperature_mapping_validation_checks,
        .temperature_mapping_validation_failures =
            implementation_->temperature_mapping_validation_failures,
        .temperature_mapping_fast_path_disabled =
            implementation_->temperature_mapping_fast_path_disabled,
        .pressure_temperature_region_queries =
            implementation_->pressure_temperature_region_queries,
        .pressure_enthalpy_region_queries =
            implementation_->pressure_enthalpy_region_queries,
        .pressure_entropy_region_queries =
            implementation_->pressure_entropy_region_queries,
        .pressure_enthalpy_derivative_region_queries =
            implementation_->pressure_enthalpy_derivative_region_queries,
        .temperature_mapping_region_queries =
            implementation_->temperature_mapping_region_queries,
    };
}

void CoolPropCarbonDioxideBackend::clear_query_cache() const noexcept {
    implementation_->clear_query_cache();
}

const PropertyBackendCapabilities&
coolprop_carbon_dioxide_backend_capabilities() noexcept {
    return coolprop_capabilities;
}

}  // namespace pts::thermo
