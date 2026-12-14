#pragma once

#include "pts/thermo/seuif97_phase_backend.hpp"

#include <memory>

namespace pts::thermo {

[[nodiscard]] inline std::shared_ptr<const PhasePropertyBackend>
default_water_steam_phase_property_backend() {
    static const auto backend = std::make_shared<Seuif97PhaseBackend>();
    return backend;
}

[[nodiscard]] inline const PhasePropertyBackend&
phase_property_backend_or_default(
    const std::shared_ptr<const PhasePropertyBackend>& backend) noexcept {
    return backend != nullptr
        ? *backend
        : *default_water_steam_phase_property_backend();
}

}  // namespace pts::thermo
