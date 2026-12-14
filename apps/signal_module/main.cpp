#include "pts/application/signal_module.hpp"
#include "pts/model/document_io.hpp"

#include <CLI/CLI.hpp>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>

namespace {
using Json = nlohmann::json;
std::uint64_t integer(const Json& request, const char* key) {
    const auto& value = request.at(key);
    if ((!value.is_number_integer() && !value.is_number_unsigned()) ||
        (value.is_number_integer() && !value.is_number_unsigned() && value.get<std::int64_t>() < 0)) {
        throw std::invalid_argument(std::string{key}+" must be a nonnegative integer");
    }
    return value.get<std::uint64_t>();
}
void emit(const Json& value) { std::cout << value.dump() << '\n' << std::flush; }
}

int main(int argc, char** argv) {
    CLI::App app{"PTS headless signal module (JSON Lines on stdin/stdout)"};
    std::filesystem::path configuration;
    app.add_option("--config", configuration)->required();
    CLI11_PARSE(app, argc, argv);
    try {
        const auto path = std::filesystem::absolute(configuration);
        pts::application::SignalModule module(pts::model::read_json_document(path), path.parent_path());
        emit({{"event", "ready"}, {"protocol", "pts_signal_module_v1"}, {"catalog", module.describe()}, {"frame", module.outputs()}});
        std::mutex mutex;
        std::condition_variable changed;
        std::deque<Json> queue;
        bool eof = false;
        bool closed = false;
        std::jthread worker([&] {
            bool running = false;
            auto next_tick = std::chrono::steady_clock::now();
            const auto period = std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                std::chrono::duration<double>{module.communication_step_s()});
            for (;;) {
                Json request;
                {
                    std::unique_lock lock(mutex);
                    if (running && module.wall_clock_paced()) changed.wait_until(lock, next_tick, [&] { return eof || !queue.empty(); });
                    else if (!running) changed.wait(lock, [&] { return eof || !queue.empty(); });
                    if (!queue.empty()) { request = std::move(queue.front()); queue.pop_front(); changed.notify_all(); }
                    else if (eof) break;
                }
                if (!request.is_null()) {
                    Json response{{"request_id", request.value("request_id", Json{})}};
                    try {
                        const auto op = request.at("op").get<std::string>();
                        if (op == "describe") response["result"] = module.describe();
                        else if (op == "read") response["result"] = module.outputs();
                        else if (op == "set_inputs") {
                            const auto timing = request.value("timing", std::string{"exact_cycle"});
                            std::uint64_t cycle{};
                            if (timing == "next_interval") {
                                if (!module.is_time_master() || request.contains("expected_cycle"))
                                    throw std::invalid_argument("next_interval requires a time master and no expected_cycle");
                                cycle = module.outputs().at("cycle").get<std::uint64_t>();
                            } else if (timing == "exact_cycle") cycle = integer(request, "expected_cycle");
                            else throw std::invalid_argument("input timing must be exact_cycle or next_interval");
                            module.set_inputs(request.at("values"), integer(request, "sequence"), cycle);
                            response["result"] = module.outputs();
                        } else if (op == "step") {
                            response["result"] = module.advance(integer(request, "expected_cycle"));
                        } else if (op == "start") {
                            if (!module.is_time_master() || module.finished()) throw std::invalid_argument("start requires a ready time-master module");
                            if (!running) next_tick = std::chrono::steady_clock::now()+period;
                            running = true;
                            response["result"] = module.outputs();
                        } else if (op == "pause") {
                            running = false;
                            response["result"] = module.outputs();
                        } else if (op == "close") {
                            response["ok"] = true;
                            emit(response);
                            { std::lock_guard lock(mutex); closed = true; }
                            changed.notify_all();
                            return;
                        } else throw std::invalid_argument("unknown module operation");
                        response["ok"] = true;
                        response["running"] = running;
                    } catch (const std::exception& error) {
                        response["ok"] = false;
                        response["error"] = error.what();
                        if (module.finished()) running = false;
                    }
                    emit(response);
                }
                if (running && (!module.wall_clock_paced() || std::chrono::steady_clock::now() >= next_tick)) {
                    try {
                        const auto cycle = module.outputs().at("cycle").get<std::uint64_t>();
                        static_cast<void>(module.advance(cycle, true));
                    } catch (...) { running = false; }
                    if (module.finished()) running = false;
                    next_tick += period; // no physical-cycle skipping during catch-up
                }
            }
        });
        for (std::string line; std::getline(std::cin, line);) {
            Json request;
            try {
                if (line.size() > 1024*1024) throw std::invalid_argument("request exceeds 1 MiB");
                request = Json::parse(line);
                if (!request.is_object() || !request.contains("op") || !request.at("op").is_string())
                    throw std::invalid_argument("request must be an object with a string operation");
            } catch (...) { request = {{"op", "invalid_protocol_request"}}; }
            const bool closing = request.value("op", std::string{}) == "close";
            std::unique_lock lock(mutex);
            changed.wait(lock, [&] { return closed || queue.size() < 64; });
            if (closed) break;
            queue.push_back(std::move(request));
            changed.notify_all();
            if (closing) break;
        }
        { std::lock_guard lock(mutex); eof = true; }
        changed.notify_all();
        worker.join();
        return 0;
    } catch (const std::exception& error) {
        emit({{"event", "load_failed"}, {"error", error.what()}});
        return 2;
    }
}
