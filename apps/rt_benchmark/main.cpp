#include "pts/solver/five_equation_network.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <CLI/CLI.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace {

double percentile(const std::vector<double>& sorted, const double probability) {
    if (sorted.empty()) {
        throw std::invalid_argument("cannot compute a percentile of an empty sample");
    }
    const std::size_t index = static_cast<std::size_t>(
        std::ceil(probability * static_cast<double>(sorted.size())) - 1.0);
    return sorted[std::min(index, sorted.size() - 1)];
}

}  // namespace

int main(int argc, char** argv) {
    CLI::App app{"PTS 200-pipe-segment Windows real-time benchmark"};
    std::size_t node_count = 200;
    std::size_t flow_count = 300;
    std::uint32_t warmup_cycles = 20;
    std::uint32_t measured_cycles = 200;
    double minimum_warmup_seconds = 0.0;
    double deadline_ms = 20.0;
    bool ishii_harmathy = false;
    std::string acceptance_profile = "standard";
    std::string priority_class = "normal";
    std::string core_allocation_policy = "shared";
    std::uint32_t pinned_physical_cores = 0U;
    std::filesystem::path report_json;
    app.add_option("--pipe-segments", node_count)->check(CLI::Range(2U, 200U));
    app.add_option("--flows", flow_count)->check(CLI::Range(1U, 300U));
    app.add_option("--warmup-cycles", warmup_cycles)->check(CLI::Range(0U, 10000U));
    app.add_option("--measured-cycles", measured_cycles)->check(CLI::Range(1U, 2000000U));
    app.add_option("--minimum-warmup-seconds", minimum_warmup_seconds)
        ->check(CLI::Range(0.0, 3600.0));
    app.add_option("--deadline-ms", deadline_ms)->check(CLI::PositiveNumber);
    app.add_option("--acceptance-profile", acceptance_profile)
        ->check(CLI::IsMember({"standard", "worst-transient"}));
    app.add_option("--priority-class", priority_class)
        ->check(CLI::IsMember({"normal", "high"}));
    app.add_option("--pin-physical-cores", pinned_physical_cores)
        ->check(CLI::Range(0U, 64U));
    app.add_option("--core-allocation-policy", core_allocation_policy)
        ->check(CLI::IsMember({"shared", "role-based"}));
    app.add_option("--report-json", report_json);
    app.add_flag(
        "--ishii-harmathy",
        ishii_harmathy,
        "Enable the frozen vertical Ishii/Harmathy drift-flux closure on every path");
    CLI11_PARSE(app, argc, argv);

    try {
        const auto requested_priority =
            priority_class == "high"
            ? pts::runtime::WindowsPriorityClass::high
            : pts::runtime::WindowsPriorityClass::normal;
        const auto requested_core_allocation =
            core_allocation_policy == "role-based"
            ? pts::runtime::WindowsCoreAllocationPolicy::role_based
            : pts::runtime::WindowsCoreAllocationPolicy::shared;
        const pts::runtime::ScopedWindowsScheduling scheduling({
            .priority_class = requested_priority,
            .pinned_physical_cores = pinned_physical_cores,
            .core_allocation_policy = requested_core_allocation,
        });
        const auto& scheduling_report = scheduling.report();
        const std::uint32_t cores =
            scheduling_report.physical_core_count;
        if (cores < 6) {
            std::cerr << "FAILED physical_cores=" << cores << " required=6\n";
            return 2;
        }
        const std::uint64_t affinity_mask =
            scheduling_report.affinity_mask;
        if (node_count > 200 || flow_count < node_count - 1 || flow_count > 300) {
            throw std::invalid_argument(
                "benchmark requires pipe-segments<=200 and pipe-segments-1<=flows<=300");
        }

        pts::solver::BasicNetworkModel model;
        if (ishii_harmathy) {
            model.drift_flux.mode = pts::physics::DriftFluxMode::ishii_harmathy;
        }
        model.nodes.resize(node_count, pts::solver::VolumeNodeModel{.volume_m3 = 0.01});
        model.flows.reserve(flow_count);
        const auto add_flow = [&](const std::size_t from, const std::size_t to) {
            model.flows.push_back(pts::solver::FlowPathModel{
                .connection = {.from_node = from, .to_node = to},
                .geometry = {
                    .length_m = 1.0,
                    .hydraulic_diameter_m = 0.05,
                    .area_m2 = 0.001963495408493621,
                    .roughness_m = 1.0e-5,
                    .local_loss_coefficient = 5.0,
                    .axial_gravity_m_s2 = ishii_harmathy ? -9.80665 : 0.0,
                },
            });
        };
        if (ishii_harmathy) {
            if (flow_count < node_count || flow_count - node_count == 1U) {
                throw std::invalid_argument(
                    "drift benchmark requires flows-pipe-segments to be zero or decomposable into cycles");
            }
            for (std::size_t node = 0; node < node_count; ++node) {
                add_flow(node, (node + 1U) % node_count);
            }
            std::size_t remaining = flow_count - node_count;
            while (remaining > 0U) {
                std::size_t cycle_size = std::min(remaining, node_count);
                if (remaining - cycle_size == 1U) {
                    --cycle_size;
                }
                if (cycle_size < 2U) {
                    throw std::invalid_argument(
                        "drift benchmark cannot form a balanced extra-flow cycle");
                }
                for (std::size_t node = 0; node < cycle_size; ++node) {
                    add_flow(node, (node + 1U) % cycle_size);
                }
                remaining -= cycle_size;
            }
        } else {
            for (std::size_t flow = 0; flow + 1 < node_count; ++flow) {
                add_flow(flow, flow + 1U);
            }
            for (std::size_t extra = 0; model.flows.size() < flow_count; ++extra) {
                const std::size_t from = extra % node_count;
                const std::size_t stride = 17 + extra / node_count;
                const std::size_t candidate_to = (from + stride) % node_count;
                const std::size_t to = candidate_to == from ? (from + 1) % node_count
                                                            : candidate_to;
                add_flow(from, to);
            }
        }

        pts::core::ModelState state;
        state.nodes.resize(node_count);
        state.flows.resize(flow_count);
        constexpr double pi = 3.14159265358979323846;
        for (std::size_t node = 0; node < node_count; ++node) {
            const double phase =
                2.0 * pi * static_cast<double>(node) / static_cast<double>(node_count);
            // The drift option is a closure-throughput benchmark on a uniform balanced
            // network. Dynamic vertical-network stability is a separate system test.
            const double pressure_amplitude_pa = ishii_harmathy ? 0.0 : 1000.0;
            state.nodes[node] = pts::core::NodeState{
                .pressure_pa = 1.0e6 + pressure_amplitude_pa * std::sin(phase),
                .void_fraction = 0.1,
                .vapor_enthalpy_j_kg = 2.8e6,
                .liquid_enthalpy_j_kg = 7.5e5,
            };
        }

        pts::solver::NetworkStepSettings settings;
        settings.deadline_s = deadline_ms * 1.0e-3;
        settings.allowed_substep_count = 1;
        pts::solver::SolverParallelExecutionConfig parallel_execution;
        if (requested_core_allocation ==
            pts::runtime::WindowsCoreAllocationPolicy::role_based) {
            parallel_execution.maximum_lanes =
                1U + scheduling_report.compute_affinity_masks.size();
            parallel_execution.worker_affinity_masks =
                scheduling_report.compute_affinity_masks;
        }
        pts::solver::FiveEquationNetworkStepper stepper(
            std::move(model), std::move(parallel_execution));
        stepper.prepare(state, settings.outer_step_s);

        const auto warmup_start = std::chrono::steady_clock::now();
        std::uint64_t actual_warmup_cycles = 0U;
        while (actual_warmup_cycles < warmup_cycles ||
               std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - warmup_start)
                       .count() < minimum_warmup_seconds) {
            const auto result = stepper.step(state, settings);
            if (result.report.status != pts::runtime::StepStatus::committed) {
                std::cerr << "FAILED phase=warmup cycle=" << actual_warmup_cycles
                          << " reason=" << result.report.reason << '\n';
                return 2;
            }
            ++actual_warmup_cycles;
        }
        const double actual_warmup_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - warmup_start).count();

        std::vector<double> wall_time_us;
        std::vector<double> solver_elapsed_us;
        std::vector<double> thread_cpu_time_us;
        std::vector<double> scheduling_delay_us;
        wall_time_us.reserve(measured_cycles);
        solver_elapsed_us.reserve(measured_cycles);
        thread_cpu_time_us.reserve(measured_cycles);
        scheduling_delay_us.reserve(measured_cycles);
        std::uint32_t maximum_newton = 0;
        std::uint64_t deadline_overrun_count = 0U;
        const auto measurement_start = std::chrono::steady_clock::now();
        for (std::uint32_t cycle = 0; cycle < measured_cycles; ++cycle) {
            const std::uint64_t cpu_started =
                pts::runtime::current_thread_cpu_time_100ns();
            const auto wall_started = std::chrono::steady_clock::now();
            const auto result = stepper.step(state, settings);
            const auto wall_finished = std::chrono::steady_clock::now();
            const std::uint64_t cpu_finished =
                pts::runtime::current_thread_cpu_time_100ns();
            if (result.report.status != pts::runtime::StepStatus::committed) {
                std::cerr << "FAILED phase=measurement cycle=" << cycle
                          << " reason=" << result.report.reason << '\n';
                return 2;
            }
            const double wall_us = std::chrono::duration<double, std::micro>(
                wall_finished - wall_started).count();
            const double cpu_us = static_cast<double>(cpu_finished - cpu_started) * 0.1;
            wall_time_us.push_back(wall_us);
            solver_elapsed_us.push_back(
                std::chrono::duration<double, std::micro>(result.report.elapsed).count());
            thread_cpu_time_us.push_back(cpu_us);
            scheduling_delay_us.push_back(std::max(0.0, wall_us - cpu_us));
            if (wall_us > deadline_ms * 1000.0) {
                ++deadline_overrun_count;
            }
            maximum_newton = std::max(maximum_newton, result.newton_iterations);
        }
        std::ranges::sort(wall_time_us);
        std::ranges::sort(solver_elapsed_us);
        std::ranges::sort(thread_cpu_time_us);
        std::ranges::sort(scheduling_delay_us);
        const double mean_us =
            std::accumulate(wall_time_us.begin(), wall_time_us.end(), 0.0) /
            static_cast<double>(wall_time_us.size());
        const double p999_us = percentile(wall_time_us, 0.999);
        const double maximum_us = wall_time_us.back();
        const double measurement_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - measurement_start).count();
        const double mean_budget_us =
            acceptance_profile == "standard" ? 8000.0 : 11000.0;
        const double p999_budget_us =
            acceptance_profile == "standard" ? 14000.0 : 17000.0;
        const double maximum_budget_us =
            acceptance_profile == "standard" ? 18000.0 : 20000.0;
        const bool passed = mean_us <= mean_budget_us &&
                            p999_us <= p999_budget_us &&
                            maximum_us <= std::min(
                                maximum_budget_us, deadline_ms * 1000.0);
        const nlohmann::json report = {
            {"schema_version", 2},
            {"passed", passed},
            {"acceptance_profile", acceptance_profile},
            {"physical_cores", cores},
            {"available_group0_physical_cores",
                scheduling_report.available_group0_physical_core_count},
            {"pinned_physical_cores", pinned_physical_cores},
            {"core_allocation_policy", core_allocation_policy},
            {"coordinator_affinity_mask",
             scheduling_report.coordinator_affinity_mask},
            {"compute_affinity_masks",
             scheduling_report.compute_affinity_masks},
            {"background_affinity_mask",
             scheduling_report.background_affinity_mask},
            {"affinity_mask", static_cast<std::uint64_t>(affinity_mask)},
            {"priority_class", priority_class},
            {"thread_priority", priority_class == "high" ? "highest" : "normal"},
            {"pipe_segments", node_count},
            {"flows", flow_count},
            {"outer_step_ms", 20.0},
            {"deadline_ms", deadline_ms},
            {"drift_flux", ishii_harmathy ? "ishii_harmathy" : "homogeneous"},
            {"actual_warmup_cycles", actual_warmup_cycles},
            {"actual_warmup_seconds", actual_warmup_seconds},
            {"measured_cycles", measured_cycles},
            {"measurement_seconds", measurement_seconds},
            {"acceptance_clock", "outer_wall_time"},
            {"mean_us", mean_us},
            {"p50_us", percentile(wall_time_us, 0.5)},
            {"p99_us", percentile(wall_time_us, 0.99)},
            {"p999_us", p999_us},
            {"maximum_us", maximum_us},
            {"solver_elapsed_us", {
                {"mean", std::accumulate(
                    solver_elapsed_us.begin(), solver_elapsed_us.end(), 0.0) /
                    static_cast<double>(solver_elapsed_us.size())},
                {"p99", percentile(solver_elapsed_us, 0.99)},
                {"p999", percentile(solver_elapsed_us, 0.999)},
                {"maximum", solver_elapsed_us.back()},
            }},
            {"thread_cpu_time_us", {
                {"mean", std::accumulate(
                    thread_cpu_time_us.begin(), thread_cpu_time_us.end(), 0.0) /
                    static_cast<double>(thread_cpu_time_us.size())},
                {"p99", percentile(thread_cpu_time_us, 0.99)},
                {"p999", percentile(thread_cpu_time_us, 0.999)},
                {"maximum", thread_cpu_time_us.back()},
            }},
            {"scheduling_delay_us", {
                {"mean", std::accumulate(
                    scheduling_delay_us.begin(), scheduling_delay_us.end(), 0.0) /
                    static_cast<double>(scheduling_delay_us.size())},
                {"p99", percentile(scheduling_delay_us, 0.99)},
                {"p999", percentile(scheduling_delay_us, 0.999)},
                {"maximum", scheduling_delay_us.back()},
            }},
            {"deadline_overrun_count", deadline_overrun_count},
            {"deadline_overrun_fraction",
                static_cast<double>(deadline_overrun_count) /
                    static_cast<double>(measured_cycles)},
            {"maximum_newton_iterations", maximum_newton},
            {"budgets_us", {
                {"mean", mean_budget_us},
                {"p999", p999_budget_us},
                {"maximum", std::min(maximum_budget_us, deadline_ms * 1000.0)},
            }},
        };
        if (!report_json.empty()) {
            if (!report_json.parent_path().empty()) {
                std::filesystem::create_directories(report_json.parent_path());
            }
            std::ofstream report_stream(report_json, std::ios::trunc);
            if (!report_stream) {
                throw std::runtime_error(
                    "cannot create benchmark JSON report: " + report_json.string());
            }
            report_stream << report.dump(2) << '\n';
            if (!report_stream) {
                throw std::runtime_error(
                    "cannot write benchmark JSON report: " + report_json.string());
            }
        }
        std::ostringstream affinity_text;
        affinity_text << "0x" << std::hex << affinity_mask;
        std::cout << (passed ? "PASS" : "FAILED")
                  << " physical_cores=" << cores
                  << " available_group0_physical_cores="
                  << scheduling_report.available_group0_physical_core_count
                  << " pinned_physical_cores=" << pinned_physical_cores
                  << " core_allocation_policy=" << core_allocation_policy
                  << " affinity_mask=" << affinity_text.str()
                  << " priority_class=" << priority_class
                  << " acceptance_profile=" << acceptance_profile
                  << " pipe_segments=" << node_count
                  << " flows=" << flow_count
                  << " step_ms=20"
                  << " drift_flux="
                  << (ishii_harmathy ? "ishii_harmathy" : "homogeneous")
                  << " pressure_amplitude_pa="
                  << (ishii_harmathy ? 0.0 : 1000.0)
                  << " warmup_cycles=" << actual_warmup_cycles
                  << " warmup_seconds=" << actual_warmup_seconds
                  << " samples=" << measured_cycles
                  << " acceptance_clock=outer_wall_time"
                  << " mean_us=" << mean_us
                  << " p50_us=" << percentile(wall_time_us, 0.5)
                  << " p99_us=" << percentile(wall_time_us, 0.99)
                  << " p999_us=" << p999_us
                  << " max_us=" << maximum_us
                  << " scheduling_delay_p999_us="
                  << percentile(scheduling_delay_us, 0.999)
                  << " deadline_overruns=" << deadline_overrun_count
                  << " max_newton=" << maximum_newton << '\n';
        return passed ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 2;
    }
}
