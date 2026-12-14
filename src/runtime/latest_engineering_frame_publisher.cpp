#include "pts/runtime/latest_engineering_frame_publisher.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <WinSock2.h>
#include <WS2tcpip.h>
#include <Windows.h>

#include <algorithm>
#include <charconv>
#include <limits>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace pts::runtime {
namespace {

constexpr std::uintptr_t invalid_socket_handle =
    static_cast<std::uintptr_t>(INVALID_SOCKET);

[[nodiscard]] std::pair<std::string, std::uint16_t> parse_endpoint(
    const std::string_view endpoint) {
    const std::size_t separator = endpoint.rfind(':');
    if (separator == std::string_view::npos || separator == 0U ||
        separator + 1U >= endpoint.size()) {
        throw std::invalid_argument(
            "live-result endpoint must use 127.0.0.1:PORT");
    }
    const std::string host(endpoint.substr(0U, separator));
    if (host != "127.0.0.1") {
        throw std::invalid_argument(
            "live-result endpoint is restricted to 127.0.0.1");
    }
    unsigned int port = 0U;
    const auto port_text = endpoint.substr(separator + 1U);
    const auto [end, error] = std::from_chars(
        port_text.data(), port_text.data() + port_text.size(), port);
    if (error != std::errc{} || end != port_text.data() + port_text.size() ||
        port == 0U || port > std::numeric_limits<std::uint16_t>::max()) {
        throw std::invalid_argument("live-result endpoint port is invalid");
    }
    return {host, static_cast<std::uint16_t>(port)};
}

void validate_token(const std::string_view token) {
    if (token.size() < 16U || token.size() > 256U ||
        !std::ranges::all_of(token, [](const char value) {
            return (value >= 'A' && value <= 'Z') ||
                (value >= 'a' && value <= 'z') ||
                (value >= '0' && value <= '9') || value == '-' ||
                value == '_';
        })) {
        throw std::invalid_argument(
            "live-result token must contain 16-256 URL-safe characters");
    }
}

[[nodiscard]] std::string one_line(std::string value) {
    while (!value.empty() &&
           (value.back() == '\r' || value.back() == '\n')) {
        value.pop_back();
    }
    if (value.empty() || value.find_first_of("\r\n\t") != std::string::npos) {
        throw std::invalid_argument(
            "live engineering header must be one non-empty tab-free line");
    }
    return value;
}

[[nodiscard]] SOCKET as_socket(const std::uintptr_t handle) noexcept {
    return static_cast<SOCKET>(handle);
}

}  // namespace

LatestEngineeringFramePublisher::LatestEngineeringFramePublisher(
    std::string endpoint,
    std::string token,
    std::string csv_header,
    const std::uint64_t worker_affinity_mask)
    : socket_handle_(invalid_socket_handle),
      worker_affinity_mask_(worker_affinity_mask) {
    const auto [host, port] = parse_endpoint(endpoint);
    validate_token(token);
    csv_header = one_line(std::move(csv_header));

    WSADATA winsock_data{};
    const int startup_result = WSAStartup(MAKEWORD(2, 2), &winsock_data);
    if (startup_result != 0) {
        throw std::system_error(
            startup_result,
            std::system_category(),
            "cannot initialize live-result loopback transport");
    }
    winsock_started_ = true;
    try {
        const SOCKET connected_socket = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
        if (connected_socket == INVALID_SOCKET) {
            throw std::system_error(
                WSAGetLastError(),
                std::system_category(),
                "cannot create live-result loopback socket");
        }
        socket_handle_ = static_cast<std::uintptr_t>(connected_socket);
        const DWORD send_timeout_ms = 1000U;
        if (setsockopt(
                connected_socket,
                SOL_SOCKET,
                SO_SNDTIMEO,
                reinterpret_cast<const char*>(&send_timeout_ms),
                static_cast<int>(sizeof(send_timeout_ms))) == SOCKET_ERROR) {
            throw std::system_error(
                WSAGetLastError(),
                std::system_category(),
                "cannot configure live-result socket timeout");
        }
        sockaddr_in address{};
        address.sin_family = AF_INET;
        address.sin_port = htons(port);
        if (inet_pton(AF_INET, host.c_str(), &address.sin_addr) != 1) {
            throw std::invalid_argument("live-result loopback address is invalid");
        }
        if (connect(
                connected_socket,
                reinterpret_cast<const sockaddr*>(&address),
                static_cast<int>(sizeof(address))) == SOCKET_ERROR) {
            throw std::system_error(
                WSAGetLastError(),
                std::system_category(),
                "cannot connect live-result loopback consumer");
        }
        std::string hello = "PTS-LIVE-ENGINEERING/1\t" + token + "\t" +
            csv_header + "\n";
        send_all(hello);
        statistics_.connected = true;
        statistics_.bytes_sent = static_cast<std::uint64_t>(hello.size());
        worker_ = std::thread([this] { worker_loop(); });
    } catch (...) {
        if (socket_handle_ != invalid_socket_handle) {
            closesocket(as_socket(socket_handle_));
            socket_handle_ = invalid_socket_handle;
        }
        WSACleanup();
        winsock_started_ = false;
        throw;
    }
}

LatestEngineeringFramePublisher::~LatestEngineeringFramePublisher() {
    close();
}

bool LatestEngineeringFramePublisher::publish(
    const std::uint64_t sequence,
    const std::string_view csv_row) {
    std::string row(csv_row);
    while (!row.empty() && (row.back() == '\r' || row.back() == '\n')) {
        row.pop_back();
    }
    if (row.empty() || row.find_first_of("\r\n\t") != std::string::npos) {
        return false;
    }
    std::string message =
        "R\t" + std::to_string(sequence) + "\t" + row + "\n";
    std::lock_guard lock(mutex_);
    if (closing_ || closed_ || statistics_.failed) {
        ++statistics_.rejected_after_failure;
        return false;
    }
    ++statistics_.published_frames;
    if (pending_.has_value()) {
        ++statistics_.overwritten_frames;
    }
    pending_ = std::move(message);
    pending_sequence_ = sequence;
    changed_.notify_one();
    return true;
}

void LatestEngineeringFramePublisher::close() noexcept {
    {
        std::lock_guard lock(mutex_);
        if (closed_) {
            return;
        }
        closing_ = true;
    }
    changed_.notify_one();
    if (worker_.joinable()) {
        worker_.join();
    }
    if (socket_handle_ != invalid_socket_handle) {
        static_cast<void>(shutdown(as_socket(socket_handle_), SD_SEND));
        closesocket(as_socket(socket_handle_));
        socket_handle_ = invalid_socket_handle;
    }
    if (winsock_started_) {
        WSACleanup();
        winsock_started_ = false;
    }
    std::lock_guard lock(mutex_);
    closed_ = true;
}

LatestEngineeringFramePublisherStatistics
LatestEngineeringFramePublisher::statistics() const {
    std::lock_guard lock(mutex_);
    return statistics_;
}

void LatestEngineeringFramePublisher::worker_loop() noexcept {
    static_cast<void>(try_set_current_thread_affinity(
        worker_affinity_mask_));
    static_cast<void>(SetThreadPriority(
        GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL));
    while (true) {
        std::string message;
        std::uint64_t sequence = 0U;
        {
            std::unique_lock lock(mutex_);
            changed_.wait(lock, [this] {
                return pending_.has_value() || closing_;
            });
            if (!pending_.has_value() && closing_) {
                break;
            }
            message = std::move(*pending_);
            pending_.reset();
            sequence = pending_sequence_;
        }
        try {
            send_all(message);
            std::lock_guard lock(mutex_);
            ++statistics_.sent_frames;
            statistics_.bytes_sent +=
                static_cast<std::uint64_t>(message.size());
            statistics_.last_sequence_sent = sequence;
        } catch (...) {
            std::lock_guard lock(mutex_);
            statistics_.failed = true;
            statistics_.connected = false;
            if (pending_.has_value()) {
                ++statistics_.rejected_after_failure;
                pending_.reset();
            }
            break;
        }
    }
}

void LatestEngineeringFramePublisher::send_all(
    const std::string_view message) {
    std::size_t offset = 0U;
    while (offset < message.size()) {
        const std::size_t remaining = message.size() - offset;
        const int chunk_size = static_cast<int>(std::min<std::size_t>(
            remaining,
            static_cast<std::size_t>(std::numeric_limits<int>::max())));
        const int sent = send(
            as_socket(socket_handle_),
            message.data() + offset,
            chunk_size,
            0);
        if (sent == SOCKET_ERROR || sent == 0) {
            throw std::system_error(
                WSAGetLastError(),
                std::system_category(),
                "live-result loopback send failed");
        }
        offset += static_cast<std::size_t>(sent);
    }
}

}  // namespace pts::runtime
