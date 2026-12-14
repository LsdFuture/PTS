#include "pts/model/model_pack_description.hpp"

#include "pts/model/component_description.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace pts::model {
namespace {

const std::vector<ModelPackDescription>& descriptions() {
    static const std::vector<ModelPackDescription> values{
        {
            .id = "pts.foundation",
            .version = "1.0.0",
            .display_name_zh = "公共建模基础",
            .description_zh =
                "提供与工质无关的轴系、固体热容和有限导热连接。",
            .visibility = ModelPackVisibility::internal,
            .component_type_ids = {
                "double_inertia_torsional_shaft_v1",
                "electric_motor_v1", "resistive_generator_v1",
                "thermal_capacitance_v1",
                "ideal_shaft_connection_v1",
                "finite_thermal_connection_v1",
            },
        },
        {
            .id = "pts.water_auxiliaries",
            .version = "1.0.0",
            .display_name_zh = "通用泵阀与水力系统",
            .description_zh =
                "提供水和水蒸气管网、边界、泵、阀门及液体缓冲容器。",
            .visibility = ModelPackVisibility::user_selectable,
            .required_pack_ids = {"pts.foundation"},
            .component_type_ids = {
                "pipe_segment_v1",
                "network_flow_path_v1",
                "network_heat_wall_v1",
                "boundary_port_v1",
                "actuated_regulating_valve_v1",
                "check_valve_v1",
                "two_phase_control_volume_v1",
                "surge_tank_v1",
                "two_phase_flow_connection_v1",
                "centrifugal_pump_v1",
            },
            .working_fluid_ids = {"water_steam"},
            .property_backend_ids = {
                "seuif97_c_1_2_2",
                "coolprop_8_0_0_heos_water",
            },
            .example_case_ids = {"M4-INT03"},
        },
        {
            .id = "pts.rankine.water_steam",
            .version = "1.0.0",
            .display_name_zh = "水和水蒸气朗肯循环",
            .description_zh =
                "提供汽轮机、冷凝器、汽水换热器和两类蒸汽发生器。",
            .visibility = ModelPackVisibility::user_selectable,
            .required_pack_ids = {"pts.water_auxiliaries"},
            .component_type_ids = {
                "steam_turbine_stage_group_v1",
                "moisture_separator_reheater_v1",
                "closed_feedwater_heater_v1",
                "drain_cooler_v1",
                "deaerator_v1",
                "flash_tank_v1",
                "two_stream_heat_exchanger_v1",
                "immersed_reboiler_v1",
                "shell_and_tube_surface_condenser_v1",
                "steam_jet_air_ejector_v1",
                "liquid_ring_vacuum_pump_v1",
                "pwr_u_tube_natural_circulation_steam_generator_v1",
                "once_through_steam_generator_v1",
            },
            .example_case_ids = {"M4-SYS02"},
        },
        {
            .id = "pts.brayton.common",
            .version = "1.0.0",
            .display_name_zh = "布雷顿循环公共设备",
            .description_zh =
                "提供单相可压缩控制容积、流动、旋转机械和换热设备。",
            .visibility = ModelPackVisibility::internal,
            .required_pack_ids = {"pts.foundation"},
            .component_type_ids = {
                "single_phase_compressible_control_volume_v1",
                "electric_heater_v1",
                "single_phase_heat_receiver_v1",
                "single_phase_compressible_flow_connection_v1",
                "compressible_gas_compressor_v1",
                "compressible_gas_turbine_v1",
                "multi_medium_heat_exchanger_v1",
            },
        },
        {
            .id = "pts.brayton.sco2",
            .version = "1.0.0",
            .display_name_zh = "超临界二氧化碳布雷顿循环",
            .description_zh =
                "提供二氧化碳工质、物性后端和超临界循环工程模板。",
            .visibility = ModelPackVisibility::user_selectable,
            .required_pack_ids = {"pts.brayton.common"},
            .recommended_pack_ids = {"pts.water_auxiliaries"},
            .working_fluid_ids = {"carbon_dioxide"},
            .property_backend_ids = {
                "coolprop_8_0_0_heos_co2",
                "coolprop_8_0_0_heos_with_ptsprop_v1_co2_experimental",
                "coolprop_8_0_0_heos_bicubic_temperature_co2_experimental",
            },
            .example_case_ids = {"M4-B06"},
        },
        {
            .id = "pts.heat_pipe_reactor",
            .version = "1.0.0",
            .display_name_zh = "热管堆集总演示",
            .description_zh = "提供点堆动力学、堆芯热惯性和热管束热态等效模型；不用于安全分析。",
            .visibility = ModelPackVisibility::user_selectable,
            .required_pack_ids = {"pts.foundation"},
            .recommended_pack_ids = {"pts.brayton.sco2", "pts.water_auxiliaries"},
            .component_type_ids = {"reactor_point_kinetics_v1", "heat_pipe_v1"},
            .example_case_ids = {"M4-B07"},
        },
        {
            .id = "pts.brayton.hexe",
            .version = "1.0.0",
            .display_name_zh = "氦氙布雷顿循环",
            .description_zh =
                "提供固定组成氦氙混合气物性和布雷顿循环工程模板。",
            .visibility = ModelPackVisibility::user_selectable,
            .required_pack_ids = {"pts.brayton.common"},
            .recommended_pack_ids = {"pts.water_auxiliaries"},
            .working_fluid_ids = {"helium_xenon_mixture"},
            .property_backend_ids = {"pts_hexe_ideal_monatomic_v1"},
            .example_case_ids = {"M4-B03"},
        },
    };
    return values;
}

template <typename Projection>
const ModelPackDescription* find_owner(
    const std::string_view value,
    Projection projection) noexcept {
    for (const ModelPackDescription& pack : descriptions()) {
        const auto& values = projection(pack);
        if (std::ranges::find(values, value) != values.end()) {
            return &pack;
        }
    }
    return nullptr;
}

}  // namespace

std::span<const ModelPackDescription> model_pack_descriptions() noexcept {
    return descriptions();
}

const ModelPackDescription* find_model_pack_description(
    const std::string_view id) noexcept {
    const auto& values = descriptions();
    const auto found = std::ranges::find(values, id, &ModelPackDescription::id);
    return found == values.end() ? nullptr : &*found;
}

const ModelPackDescription* find_model_pack_owning_component(
    const std::string_view type_id) noexcept {
    return find_owner(type_id, [](const ModelPackDescription& pack)
        -> const auto& { return pack.component_type_ids; });
}

const ModelPackDescription* find_model_pack_owning_working_fluid(
    const std::string_view working_fluid_id) noexcept {
    return find_owner(working_fluid_id, [](const ModelPackDescription& pack)
        -> const auto& { return pack.working_fluid_ids; });
}

const ModelPackDescription* find_model_pack_owning_property_backend(
    const std::string_view property_backend_id) noexcept {
    return find_owner(property_backend_id, [](const ModelPackDescription& pack)
        -> const auto& { return pack.property_backend_ids; });
}

ModelPackResolution resolve_model_packs(
    const std::span<const std::string_view> component_type_ids,
    const std::span<const std::string_view> working_fluid_ids,
    const std::span<const std::string_view> property_backend_ids) {
    validate_model_pack_descriptions();
    std::unordered_set<std::string_view> direct_pack_ids;
    const auto add_owner = [&direct_pack_ids](
        const ModelPackDescription* owner,
        const std::string_view kind,
        const std::string_view id) {
        if (owner == nullptr) {
            throw std::logic_error(
                std::string(kind) + " has no model-pack owner: " +
                std::string(id));
        }
        direct_pack_ids.insert(owner->id);
    };
    for (const std::string_view type_id : component_type_ids) {
        add_owner(
            find_model_pack_owning_component(type_id), "component", type_id);
    }
    for (const std::string_view fluid_id : working_fluid_ids) {
        add_owner(
            find_model_pack_owning_working_fluid(fluid_id),
            "working fluid",
            fluid_id);
    }
    for (const std::string_view backend_id : property_backend_ids) {
        add_owner(
            find_model_pack_owning_property_backend(backend_id),
            "property backend",
            backend_id);
    }

    std::unordered_set<std::string_view> resolved_ids;
    const std::function<void(std::string_view)> add_required =
        [&resolved_ids, &add_required](const std::string_view pack_id) {
            if (!resolved_ids.insert(pack_id).second) {
                return;
            }
            const ModelPackDescription* pack =
                find_model_pack_description(pack_id);
            if (pack == nullptr) {
                throw std::logic_error(
                    "model-pack dependency is not registered: " +
                    std::string(pack_id));
            }
            for (const std::string_view dependency : pack->required_pack_ids) {
                add_required(dependency);
            }
        };
    for (const std::string_view pack_id : direct_pack_ids) {
        add_required(pack_id);
    }

    std::unordered_set<std::string_view> inferred_user_ids;
    for (const std::string_view pack_id : direct_pack_ids) {
        const ModelPackDescription* pack = find_model_pack_description(pack_id);
        if (pack != nullptr &&
            pack->visibility == ModelPackVisibility::user_selectable) {
            inferred_user_ids.insert(pack_id);
        }
    }
    for (const std::string_view candidate : direct_pack_ids) {
        for (const std::string_view other : direct_pack_ids) {
            if (candidate == other) {
                continue;
            }
            std::unordered_set<std::string_view> other_closure;
            const std::function<void(std::string_view)> add_other_required =
                [&other_closure, &add_other_required](
                    const std::string_view pack_id) {
                    if (!other_closure.insert(pack_id).second) {
                        return;
                    }
                    const ModelPackDescription* pack =
                        find_model_pack_description(pack_id);
                    for (const std::string_view dependency :
                         pack->required_pack_ids) {
                        add_other_required(dependency);
                    }
                };
            add_other_required(other);
            if (other_closure.contains(candidate)) {
                inferred_user_ids.erase(candidate);
                break;
            }
        }
    }

    std::unordered_set<std::string_view> recommended_ids;
    for (const std::string_view pack_id : resolved_ids) {
        const ModelPackDescription* pack = find_model_pack_description(pack_id);
        for (const std::string_view recommended : pack->recommended_pack_ids) {
            if (!resolved_ids.contains(recommended)) {
                recommended_ids.insert(recommended);
            }
        }
    }

    ModelPackResolution result;
    for (const ModelPackDescription& pack : descriptions()) {
        if (inferred_user_ids.contains(pack.id)) {
            result.inferred_user_pack_ids.emplace_back(pack.id);
        }
        if (resolved_ids.contains(pack.id)) {
            result.resolved_pack_ids.emplace_back(pack.id);
        }
        if (recommended_ids.contains(pack.id)) {
            result.recommended_pack_ids.emplace_back(pack.id);
        }
    }
    return result;
}

void validate_model_pack_descriptions() {
    std::unordered_set<std::string_view> pack_ids;
    std::unordered_map<std::string_view, std::string_view> component_owners;
    std::unordered_map<std::string_view, std::string_view> fluid_owners;
    std::unordered_map<std::string_view, std::string_view> backend_owners;
    std::unordered_map<std::string_view, std::string_view>
        representative_case_owners;
    for (const ModelPackDescription& pack : descriptions()) {
        if (pack.id.empty() || pack.version.empty() ||
            !pack_ids.insert(pack.id).second) {
            throw std::logic_error(
                "model-pack registry contains an invalid or duplicate id");
        }
        for (const std::string_view component : pack.component_type_ids) {
            if (!component_owners.emplace(component, pack.id).second) {
                throw std::logic_error(
                    "component has multiple model-pack owners: " +
                    std::string(component));
            }
        }
        for (const std::string_view fluid : pack.working_fluid_ids) {
            if (!fluid_owners.emplace(fluid, pack.id).second) {
                throw std::logic_error(
                    "working fluid has multiple model-pack owners: " +
                    std::string(fluid));
            }
        }
        for (const std::string_view backend : pack.property_backend_ids) {
            if (!backend_owners.emplace(backend, pack.id).second) {
                throw std::logic_error(
                    "property backend has multiple model-pack owners: " +
                    std::string(backend));
            }
        }
        if (pack.visibility == ModelPackVisibility::user_selectable &&
            pack.example_case_ids.size() != 1U) {
            throw std::logic_error(
                "user-selectable model pack must declare exactly one "
                "representative case: " + std::string(pack.id));
        }
        for (const std::string_view case_id : pack.example_case_ids) {
            if (case_id.empty() ||
                !representative_case_owners.emplace(case_id, pack.id).second) {
                throw std::logic_error(
                    "model-pack representative case is empty or assigned "
                    "more than once: " + std::string(case_id));
            }
        }
    }
    std::unordered_map<std::string_view, std::uint8_t> dependency_state;
    const std::function<void(std::string_view)> visit_required =
        [&dependency_state, &visit_required](const std::string_view pack_id) {
            const std::uint8_t state = dependency_state[pack_id];
            if (state == 2U) {
                return;
            }
            if (state == 1U) {
                throw std::logic_error(
                    "model-pack registry contains a required-dependency cycle at " +
                    std::string(pack_id));
            }
            dependency_state[pack_id] = 1U;
            const ModelPackDescription* pack =
                find_model_pack_description(pack_id);
            for (const std::string_view dependency : pack->required_pack_ids) {
                visit_required(dependency);
            }
            dependency_state[pack_id] = 2U;
        };
    for (const ModelPackDescription& pack : descriptions()) {
        visit_required(pack.id);
    }
    for (const ModelPackDescription& pack : descriptions()) {
        for (const std::string_view dependency : pack.required_pack_ids) {
            if (dependency == pack.id || !pack_ids.contains(dependency)) {
                throw std::logic_error(
                    "model-pack registry has an unresolved required dependency: " +
                    std::string(pack.id) + " -> " + std::string(dependency));
            }
        }
        for (const std::string_view dependency : pack.recommended_pack_ids) {
            if (dependency == pack.id || !pack_ids.contains(dependency)) {
                throw std::logic_error(
                    "model-pack registry has an unresolved recommended dependency: " +
                    std::string(pack.id) + " -> " + std::string(dependency));
            }
        }
    }
    for (const ModelComponentDescription& component :
         model_component_descriptions()) {
        if (!component_owners.contains(component.type_id)) {
            throw std::logic_error(
                "component has no model-pack owner: " +
                std::string(component.type_id));
        }
    }
    for (const auto& [component, owner] : component_owners) {
        static_cast<void>(owner);
        if (find_model_component_description(component) == nullptr) {
            throw std::logic_error(
                "model pack owns an unknown component: " +
                std::string(component));
        }
    }
}

}  // namespace pts::model
