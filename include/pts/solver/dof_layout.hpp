#pragma once

#include <cstddef>
#include <limits>
#include <stdexcept>

namespace pts::solver {

enum class NodeVariable : std::size_t {
    pressure = 0,
    void_fraction = 1,
    vapor_enthalpy = 2,
    liquid_enthalpy = 3,
};

enum class NodeEquation : std::size_t {
    vapor_mass = 0,
    liquid_mass = 1,
    vapor_energy = 2,
    liquid_energy = 3,
};

class DofLayout {
public:
    static constexpr std::size_t node_width = 4;

    DofLayout(
        const std::size_t node_count,
        const std::size_t flow_count,
        const std::size_t wall_count = 0U,
        const std::size_t device_value_count = 0U)
        : node_count_(node_count),
          flow_count_(flow_count),
          wall_count_(wall_count),
          device_value_count_(device_value_count) {
        if (node_count == 0 && flow_count == 0 && wall_count == 0 &&
            device_value_count == 0) {
            throw std::invalid_argument(
                "a solver layout requires at least one degree of freedom");
        }
        if (flow_count > std::numeric_limits<std::size_t>::max() - wall_count ||
            flow_count + wall_count >
                std::numeric_limits<std::size_t>::max() - device_value_count ||
            node_count >
                (std::numeric_limits<std::size_t>::max() - flow_count - wall_count -
                 device_value_count) / node_width) {
            throw std::overflow_error("solver degree-of-freedom count overflow");
        }
    }

    [[nodiscard]] std::size_t node_count() const noexcept { return node_count_; }
    [[nodiscard]] std::size_t flow_count() const noexcept { return flow_count_; }
    [[nodiscard]] std::size_t wall_count() const noexcept { return wall_count_; }
    [[nodiscard]] std::size_t device_value_count() const noexcept {
        return device_value_count_;
    }
    [[nodiscard]] std::size_t size() const noexcept {
        return node_count_ * node_width + flow_count_ + wall_count_ +
            device_value_count_;
    }

    [[nodiscard]] std::size_t node_dof(
        const std::size_t node,
        const NodeVariable variable) const {
        check_node(node);
        return node * node_width + static_cast<std::size_t>(variable);
    }

    [[nodiscard]] std::size_t flow_dof(const std::size_t flow) const {
        check_flow(flow);
        return node_count_ * node_width + flow;
    }

    [[nodiscard]] std::size_t node_row(
        const std::size_t node,
        const NodeEquation equation) const {
        check_node(node);
        return node * node_width + static_cast<std::size_t>(equation);
    }

    [[nodiscard]] std::size_t momentum_row(const std::size_t flow) const {
        check_flow(flow);
        return node_count_ * node_width + flow;
    }

    [[nodiscard]] std::size_t wall_dof(const std::size_t wall) const {
        check_wall(wall);
        return node_count_ * node_width + flow_count_ + wall;
    }

    [[nodiscard]] std::size_t wall_energy_row(const std::size_t wall) const {
        return wall_dof(wall);
    }

    [[nodiscard]] std::size_t device_dof(const std::size_t value) const {
        check_device_value(value);
        return node_count_ * node_width + flow_count_ + wall_count_ + value;
    }

    [[nodiscard]] std::size_t device_row(const std::size_t equation) const {
        return device_dof(equation);
    }

private:
    void check_node(const std::size_t node) const {
        if (node >= node_count_) {
            throw std::out_of_range("node index is outside solver layout");
        }
    }

    void check_flow(const std::size_t flow) const {
        if (flow >= flow_count_) {
            throw std::out_of_range("flow index is outside solver layout");
        }
    }

    void check_wall(const std::size_t wall) const {
        if (wall >= wall_count_) {
            throw std::out_of_range("wall index is outside solver layout");
        }
    }

    void check_device_value(const std::size_t value) const {
        if (value >= device_value_count_) {
            throw std::out_of_range("device value index is outside solver layout");
        }
    }

    std::size_t node_count_{};
    std::size_t flow_count_{};
    std::size_t wall_count_{};
    std::size_t device_value_count_{};
};

}  // namespace pts::solver
