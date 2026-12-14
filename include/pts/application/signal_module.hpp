#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <nlohmann/json.hpp>

namespace pts::application {

// Source-level application API. Not a stable C++ DLL ABI. Each instance must
// be used serially by one owner thread; transports must queue their requests.
// Physical ports are deliberately absent from this first signal-only contract.
class SignalModule final {
public:
    SignalModule(const nlohmann::json& configuration,
                 const std::filesystem::path& configuration_directory);
    ~SignalModule();
    SignalModule(const SignalModule&) = delete;
    SignalModule& operator=(const SignalModule&) = delete;

    [[nodiscard]] nlohmann::json describe() const;
    [[nodiscard]] nlohmann::json outputs() const;
    [[nodiscard]] bool is_time_master() const;
    [[nodiscard]] bool wall_clock_paced() const;
    [[nodiscard]] double communication_step_s() const;
    [[nodiscard]] bool finished() const;

    // Atomically validate a complete batch before staging any member. Values
    // are held until a successful communication interval; failed intervals
    // restore physical, solver and operating-program state together.
    void set_inputs(const nlohmann::json& values, std::uint64_t sequence,
                    std::uint64_t expected_cycle);
    [[nodiscard]] nlohmann::json advance(std::uint64_t expected_cycle,
                                       bool master_tick = false);

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

} // namespace pts::application
