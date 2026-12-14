#pragma once

#include "pts/thermo/property_backend.hpp"

namespace pts::thermo {

class Seuif97Backend final : public PropertyBackend {
public:
    [[nodiscard]] std::string_view id() const noexcept override;
    [[nodiscard]] bool supports_concurrent_evaluation()
        const noexcept override {
        return true;
    }
    [[nodiscard]] const PropertyBackendCapabilities& capabilities()
        const noexcept override;
    [[nodiscard]] PropertyResult evaluate(PressureTemperaturePoint point) const override;
    [[nodiscard]] PropertyResult evaluate(PressureEnthalpyPoint point) const override;
    [[nodiscard]] PressureEnthalpyPropertyDerivatives
    evaluate_with_derivatives(PressureEnthalpyPoint point) const override;
    [[nodiscard]] PressureEnthalpyTemperatureDerivatives
    evaluate_temperature_with_derivatives(
        PressureEnthalpyPoint point) const override;
    [[nodiscard]] PressureEnthalpyTransportDerivatives
    evaluate_transport_with_derivatives(
        PressureEnthalpyPoint point) const override;
};

[[nodiscard]] const PropertyBackendCapabilities&
seuif97_backend_capabilities() noexcept;

}  // namespace pts::thermo
