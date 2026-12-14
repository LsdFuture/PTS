#pragma once

#include "pts/thermo/phase_state.hpp"
#include "pts/thermo/property_backend.hpp"

#include <filesystem>
#include <memory>
#include <string_view>

namespace pts::thermo {

// CoolProp 8.0.0 HEOS reference backend for water and steam. The adapter uses
// the stateless high-level API so one immutable instance can be shared by the
// network and equipment kernels. Resolution order is an explicit constructor
// path, PTS_COOLPROP_DLL, then CoolProp.dll beside the executable.
class CoolPropWaterSteamBackend final
    : public PropertyBackend,
      public PhasePropertyBackend {
public:
    CoolPropWaterSteamBackend();
    explicit CoolPropWaterSteamBackend(const std::filesystem::path& library_path);
    ~CoolPropWaterSteamBackend() override;

    CoolPropWaterSteamBackend(const CoolPropWaterSteamBackend&) = delete;
    CoolPropWaterSteamBackend& operator=(const CoolPropWaterSteamBackend&) = delete;
    CoolPropWaterSteamBackend(CoolPropWaterSteamBackend&&) = delete;
    CoolPropWaterSteamBackend& operator=(CoolPropWaterSteamBackend&&) = delete;

    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] bool supports_concurrent_evaluation()
        const noexcept override {
        return true;
    }
    [[nodiscard]] const PropertyBackendCapabilities& capabilities()
        const noexcept override;
    [[nodiscard]] PropertyResult evaluate(PressureTemperaturePoint point) const override;
    [[nodiscard]] PropertyResult evaluate(PressureEnthalpyPoint point) const override;
    [[nodiscard]] PropertyResult evaluate_pressure_entropy(
        PressureEntropyPoint point) const override;
    [[nodiscard]] PressureEnthalpyPropertyDerivatives evaluate_with_derivatives(
        PressureEnthalpyPoint point) const override;

    [[nodiscard]] PhaseState evaluate(PhaseStatePoint point) const override;
    [[nodiscard]] SaturationState evaluate_saturation(double pressure_pa) const override;
    [[nodiscard]] VaporIsentropicExpansion evaluate_steam_isentropic_expansion(
        double inlet_pressure_pa,
        double inlet_enthalpy_j_kg,
        double outlet_pressure_pa) const override;

    [[nodiscard]] std::string_view library_version() const noexcept;
    [[nodiscard]] const std::filesystem::path& library_path() const noexcept;

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

[[nodiscard]] const PropertyBackendCapabilities&
coolprop_water_steam_backend_capabilities() noexcept;

inline constexpr std::string_view coolprop_water_steam_backend_id =
    "coolprop_8_0_0_heos_water";

}  // namespace pts::thermo
