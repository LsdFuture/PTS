#pragma once

#include <cstddef>
#include <string>

namespace pts::devices {

// Compiler-resolved scalar shaft endpoint shared by turbines, pumps, and
// future rotating equipment. The endpoint owns no state; it maps the machine
// torque contribution to the connected shaft equation and reads shaft speed.
struct ShaftPowerEndpoint {
    std::string component_id;
    std::string port_id;
    std::size_t speed_device_value{};
    std::size_t torque_equation{};
};

}  // namespace pts::devices
