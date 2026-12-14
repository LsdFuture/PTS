#pragma once

#include "pts/thermo/property_backend.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string_view>

namespace pts::thermo {

struct CoolPropCarbonDioxideCacheStatistics {
    std::uint64_t pressure_temperature_hits{};
    std::uint64_t pressure_temperature_misses{};
    std::uint64_t pressure_enthalpy_hits{};
    std::uint64_t pressure_enthalpy_misses{};
    std::uint64_t pressure_entropy_hits{};
    std::uint64_t pressure_entropy_misses{};
    std::uint64_t pressure_enthalpy_derivative_hits{};
    std::uint64_t pressure_enthalpy_derivative_misses{};
    std::uint64_t pressure_enthalpy_temperature_derivative_hits{};
    std::uint64_t pressure_enthalpy_temperature_derivative_misses{};
    std::uint64_t native_state_updates{};
    std::uint64_t temperature_mapping_native_state_updates{};
    std::uint64_t temperature_mapping_fast_attempts{};
    std::uint64_t temperature_mapping_fast_successes{};
    std::uint64_t temperature_mapping_fallbacks{};
    std::uint64_t temperature_mapping_validation_checks{};
    std::uint64_t temperature_mapping_validation_failures{};
    bool temperature_mapping_fast_path_disabled{};
    PropertyRegionQueryStatistics pressure_temperature_region_queries;
    PropertyRegionQueryStatistics pressure_enthalpy_region_queries;
    PropertyRegionQueryStatistics pressure_entropy_region_queries;
    PropertyRegionQueryStatistics pressure_enthalpy_derivative_region_queries;
    PropertyRegionQueryStatistics temperature_mapping_region_queries;
};

inline constexpr double carbon_dioxide_critical_pressure_pa =
    7.377298373446752e6;
inline constexpr double carbon_dioxide_critical_temperature_k =
    304.1282000029807;

// Fluid-level policy used by every carbon-dioxide model. It is deliberately
// independent of a cycle, device or acceptance case. Only the small critical
// core is an unconditional high-fidelity region. The heat-capacity threshold
// marks the wider pseudocritical ridge as numerically sensitive, but an
// independently certified property-package cell may still evaluate it.
struct CarbonDioxidePropertyRegionPolicy {
    // ln(1.10) and ln(1.03): approximately 0.91..1.10 pc and
    // 0.97..1.03 Tc. This retains an unconditional core around the true
    // critical singularity without excluding the whole engineering cooling
    // and compression band.
    double maximum_absolute_log_reduced_pressure{0.09531017980432486};
    double maximum_absolute_log_reduced_temperature{0.02955880224154443};
    double minimum_sensitive_specific_heat_j_kg_k{2500.0};
};

[[nodiscard]] constexpr CarbonDioxidePropertyRegionPolicy
carbon_dioxide_property_region_policy() noexcept {
    return {};
}

[[nodiscard]] PropertyRegionClassification classify_carbon_dioxide_region(
    PressureTemperaturePoint point) noexcept;
[[nodiscard]] PropertyRegionClassification classify_carbon_dioxide_region(
    const PropertyResult& state) noexcept;

enum class CoolPropCarbonDioxideEvaluationMode {
    heos_reference,
    svdsbtl_heos_fast_engineering,
    ttse_heos_fast_engineering,
    bicubic_heos_fast_engineering,
    heos_with_bicubic_temperature_mapping,
};

struct CoolPropCarbonDioxideBackendOptions {
    std::filesystem::path library_path;
    CoolPropCarbonDioxideEvaluationMode evaluation_mode{
        CoolPropCarbonDioxideEvaluationMode::heos_reference};
    // Tabular modes persist generated tables. Resolution order is: this
    // explicit directory, PTS_COOLPROP_TABLE_CACHE_DIR, then CoolPropTables
    // beside the executable. This keeps generated data out of an implicit
    // user-profile cache.
    std::filesystem::path table_cache_directory;
    // The hybrid path periodically compares the accelerated mapping with the
    // HEOS reference. A mismatch disables acceleration for the remainder of
    // the backend lifetime. Zero disables periodic checks after construction.
    std::size_t temperature_mapping_validation_stride{1024U};
    double maximum_temperature_mapping_error_k{0.05};
    double maximum_temperature_mapping_derivative_relative_error{0.01};
};

// CoolProp 8.0.0 HEOS adapter for executable carbon-dioxide models. The shared
// library is still loaded at runtime, so normal PTS builds do not acquire a
// CoolProp build dependency. Resolution order is: explicit constructor path,
// PTS_COOLPROP_DLL, then CoolProp.dll beside the executable.
//
// One instance owns and reuses one low-level AbstractState handle. It is
// intentionally not thread-safe; real-time callers must create one instance
// per property worker and must not share an instance between workers.
class CoolPropCarbonDioxideBackend final : public PropertyBackend {
public:
    CoolPropCarbonDioxideBackend();
    explicit CoolPropCarbonDioxideBackend(
        const std::filesystem::path& library_path);
    explicit CoolPropCarbonDioxideBackend(
        CoolPropCarbonDioxideBackendOptions options);
    ~CoolPropCarbonDioxideBackend() override;

    CoolPropCarbonDioxideBackend(
        const CoolPropCarbonDioxideBackend&) = delete;
    CoolPropCarbonDioxideBackend& operator=(
        const CoolPropCarbonDioxideBackend&) = delete;
    CoolPropCarbonDioxideBackend(CoolPropCarbonDioxideBackend&&) = delete;
    CoolPropCarbonDioxideBackend& operator=(
        CoolPropCarbonDioxideBackend&&) = delete;

    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] const PropertyBackendCapabilities& capabilities()
        const noexcept override;
    [[nodiscard]] PropertyResult evaluate(
        PressureTemperaturePoint point) const override;
    [[nodiscard]] PropertyResult evaluate(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureTemperaturePoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        PressureEnthalpyPoint point) const noexcept override;
    [[nodiscard]] PropertyRegionClassification classify_region(
        const PropertyResult& state) const noexcept override;
    [[nodiscard]] PropertyResult evaluate_pressure_entropy(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEntropyEnthalpyDerivatives
    evaluate_isentropic_enthalpy_with_derivatives(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEnthalpyPropertyDerivatives
    evaluate_with_derivatives(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] PressureEnthalpyTemperatureDerivatives
    evaluate_temperature_with_derivatives(
        PressureEnthalpyPoint point) const override;

    [[nodiscard]] std::string_view library_version() const noexcept;
    [[nodiscard]] const std::filesystem::path& library_path() const noexcept;
    [[nodiscard]] CoolPropCarbonDioxideEvaluationMode evaluation_mode()
        const noexcept;
    [[nodiscard]] std::string_view evaluation_mode_id() const noexcept;
    [[nodiscard]] const std::filesystem::path& table_cache_directory()
        const noexcept;
    [[nodiscard]] CoolPropCarbonDioxideCacheStatistics
    cache_statistics() const noexcept;
    void clear_query_cache() const noexcept;

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

[[nodiscard]] const PropertyBackendCapabilities&
coolprop_carbon_dioxide_backend_capabilities() noexcept;
[[nodiscard]] constexpr std::string_view
required_coolprop_carbon_dioxide_version() noexcept {
    return "8.0.0";
}

}  // namespace pts::thermo
