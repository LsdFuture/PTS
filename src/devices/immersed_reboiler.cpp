#include "pts/devices/immersed_reboiler.hpp"

#include "pts/devices/finite_thermal_connection.hpp"
#include "pts/devices/thermal_capacitance.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::array<std::size_t, 7> offsets{0U, 4U, 8U, 9U, 10U, 11U, 12U};
constexpr std::array<std::string_view, 7> prefixes{
    "hot_", "cold_", "wall_", "hot_vapor_", "hot_liquid_", "cold_vapor_", "cold_liquid_"};
using Definitions = std::array<std::shared_ptr<const solver::EquationBlockDefinition>, 7>;
using Kernels = std::array<std::unique_ptr<solver::CompiledEquationBlock>, 7>;
constexpr std::array<double, 2> neutral_heat_inputs{0.0, 0.0};

solver::EquationBlockLocation child_location(solver::EquationBlockLocation location, std::size_t child) {
    location.device_value_begin += offsets[child];
    location.global_variable_begin += offsets[child];
    location.global_equation_begin += offsets[child];
    return location;
}

TwoPhaseControlVolumeParameters volume_parameters(const ImmersedReboilerSideParameters& side) {
    return {
        .volume_m3 = side.volume_m3,
        .elevation_m = side.elevation_m,
        .fluid_port_ids = {"inlet", "outlet"},
        .phase_change = side.phase_change,
        .interfacial_heat = side.interfacial_heat,
        .phase_property_backend = side.phase_property_backend,
        .vessel_geometry = TwoPhaseVesselGeometry{side.height_m, {
            {"inlet", side.inlet.center_height_m, side.inlet.diameter_m},
            {"outlet", side.outlet.center_height_m, side.outlet.diameter_m}}},
    };
}

// Bind internal endpoints only at compilation. No global state index is an
// engineering parameter; relocating the device rebuilds all seven mappings.
Definitions make_children(const ImmersedReboilerParameters& parameters, const std::size_t begin) {
    Definitions children;
    children[0] = make_two_phase_control_volume_equation_block(volume_parameters(parameters.hot));
    children[1] = make_two_phase_control_volume_equation_block(volume_parameters(parameters.cold));
    children[2] = make_thermal_capacitance_equation_block({
        .heat_capacity_j_k = parameters.wall_heat_capacity_j_k,
        .minimum_temperature_k = parameters.minimum_wall_temperature_k,
        .maximum_temperature_k = parameters.maximum_wall_temperature_k,
        .nominal_temperature_k = parameters.nominal_wall_temperature_k,
        .thermal_port_ids = {"hot_vapor", "hot_liquid", "cold_vapor", "cold_liquid"},
    });
    for (std::size_t i = 0; i < 4; ++i) {
        const bool hot = i < 2, vapor = i % 2 == 0;
        const auto& side = hot ? parameters.hot : parameters.cold;
        const std::size_t vessel_begin = begin + (hot ? 0U : 4U);
        ThermalEndpoint fluid{
            .component_id = hot ? "hot" : "cold",
            .port_id = vapor ? "vapor_thermal" : "liquid_thermal",
            .temperature_model = vapor ? solver::ThermalAcrossModel::vapor_temperature_ph
                                       : solver::ThermalAcrossModel::liquid_temperature_ph,
            .device_value_indices = {vessel_begin, vessel_begin + (vapor ? 2U : 3U)},
            .device_value_count = 2U,
            .energy_equation_index = vessel_begin + (vapor ? 2U : 3U),
            .phase_property_backend = side.phase_property_backend,
        };
        if (side.phase_change.enabled) {
            const std::array<std::size_t, 4> coordinates{
                vessel_begin, vessel_begin + 1U, vessel_begin + 2U, vessel_begin + 3U};
            fluid.phase_change_target = ThermalPhaseChangeTarget{side.volume_m3, coordinates, coordinates};
        }
        const ThermalEndpoint wall{
            .component_id = "wall",
            .port_id = std::string(prefixes[i + 3]),
            .device_value_indices = {begin + 8U},
            .energy_equation_index = begin + 8U,
        };
        children[i + 3] = make_finite_thermal_connection_equation_block({
            .from = hot ? fluid : wall,
            .to = hot ? wall : fluid,
            .conductance_w_k = vapor ? side.vapor_conductance_w_k : side.liquid_conductance_w_k,
            .maximum_heat_flow_w = parameters.maximum_heat_flow_w,
            .heat_flow_device_value = begin + 9U + i,
            .vessel_contact = VesselThermalContact{
                {side.height_m, side.lower_heat_transfer_height_m, side.upper_heat_transfer_height_m},
                vessel_begin + 1U, vapor},
        });
    }
    return children;
}

solver::EquationBlockDescriptor make_descriptor(const Definitions& children) {
    solver::EquationBlockDescriptor result{.type_id = "immersed_reboiler_v1"};
    for (std::size_t i = 0; i < children.size(); ++i) {
        const auto& child = children[i]->descriptor();
        for (auto variable : child.variables) {
            variable.id = std::string(prefixes[i]) + variable.id;
            if (variable.steady_state_storage_equation)
                *variable.steady_state_storage_equation += offsets[i];
            result.variables.push_back(std::move(variable));
        }
        result.equation_count += child.equation_count;
        // Only the two fluid ports of each vessel belong to the public device.
        if (i < 2) {
            for (auto port : child.ports) {
                if (port.kind != solver::PhysicalPortKind::two_phase_fluid) continue;
                port.id = std::string(prefixes[i]) + port.id;
                for (auto& index : port.across_variable_indices) index += offsets[i];
                for (auto& index : port.through_equation_indices) index += offsets[i];
                result.ports.push_back(std::move(port));
            }
        }
    }
    result.equation_ids = {"hot_vapor_mass", "hot_liquid_mass", "hot_vapor_energy", "hot_liquid_energy",
        "cold_vapor_mass", "cold_liquid_mass", "cold_vapor_energy", "cold_liquid_energy", "wall_energy",
        "hot_vapor_heat_law", "hot_liquid_heat_law", "cold_vapor_heat_law", "cold_liquid_heat_law"};
    for(std::size_t i=0;i<immersed_reboiler_output_ids.size();++i) {
        const auto id=immersed_reboiler_output_ids[i];
        if(std::ranges::any_of(result.variables,[&](const auto& v){return v.id==id;})) continue;
        result.control_measurements.push_back({std::string(id),-1e30,1e30,std::string(immersed_reboiler_output_units[i])});
    }
    return result;
}

solver::EquationBlockAssemblyContext child_context(
    const solver::EquationBlockAssemblyContext& context, const std::size_t child) {
    if (!context.inputs.empty())
        throw std::invalid_argument("immersed reboiler has no external heat inputs");
    auto result = context;
    result.inputs = child < 2 ? std::span<const double>(neutral_heat_inputs) : std::span<const double>();
    return result;
}

class CompiledImmersedReboilerBlock final : public solver::CompiledEquationBlock {
public:
    CompiledImmersedReboilerBlock(const ImmersedReboilerParameters& parameters,
        solver::EquationBlockDescriptor descriptor, const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) : descriptor_(std::move(descriptor)), location_(location) {
        const auto children = make_children(parameters, location.device_value_begin);
        for (std::size_t i = 0; i < children.size(); ++i)
            children_[i] = children[i]->compile(child_location(location, i), pattern);
    }
    const solver::EquationBlockDescriptor& descriptor() const noexcept override { return descriptor_; }
    solver::EquationBlockLocation location() const noexcept override { return location_; }
    void initialize_inputs(const core::ModelState& initial, std::span<double> inputs) const override {
        if (!inputs.empty()) throw std::invalid_argument("immersed reboiler has no external inputs");
        for (std::size_t i = 0; i < children_.size(); ++i) {
            std::array<double, 2> zero{};
            children_[i]->initialize_inputs(initial, i < 2 ? std::span<double>(zero) : std::span<double>());
        }
    }
    bool input_is_valid(std::size_t, double) const noexcept override { return false; }
    void update_scales(const core::ModelState& previous, double step_s,
        std::span<double> rows, std::span<double> columns) const override {
        for (const auto& child : children_) child->update_scales(previous, step_s, rows, columns);
    }
    void accumulate_flow_local_loss(const core::ModelState& candidate, std::span<double> losses) const override {
        for (const auto& child : children_) child->accumulate_flow_local_loss(candidate, losses);
    }
    void assemble(const solver::EquationBlockAssemblyContext& context, solver::SparseSystem& system) const override {
        for (std::size_t i = 0; i < children_.size(); ++i) children_[i]->assemble(child_context(context, i), system);
    }
    void apply_active_equations(const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        // The solver invokes this after *all* external connections assembled.
        // Applying it inside assemble() would leave inactive phase rows polluted.
        for (std::size_t i = 0; i < children_.size(); ++i)
            children_[i]->apply_active_equations(child_context(context, i), system);
    }
    bool apply_post_convergence_transition(core::ModelState& candidate) const noexcept override {
        for (const auto& child : children_)
            if (!child->apply_post_convergence_transition(candidate)) return false;
        return true;
    }
    bool state_is_valid(const core::ModelState& candidate) const noexcept override {
        return std::ranges::all_of(children_, [&](const auto& child) { return child->state_is_valid(candidate); });
    }
    bool state_is_valid_for_step(const core::ModelState& previous, const core::ModelState& candidate,
        double step_s) const noexcept override {
        return std::ranges::all_of(children_, [&](const auto& child) {
            return child->state_is_valid_for_step(previous, candidate, step_s); });
    }
    void discard_step_validation_cache() const noexcept override {
        for (const auto& child : children_) child->discard_step_validation_cache();
    }

private:
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    Kernels children_;
};
}  // namespace

ImmersedReboilerEquationBlockDefinition::ImmersedReboilerEquationBlockDefinition(ImmersedReboilerParameters parameters)
    : parameters_(std::move(parameters)), descriptor_(make_descriptor(make_children(parameters_, 0U))) {}

const solver::EquationBlockDescriptor& ImmersedReboilerEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void ImmersedReboilerEquationBlockDefinition::append_sparsity(const solver::EquationBlockLocation location,
    const solver::DofLayout& layout, std::vector<solver::SparseEntry>& entries) const {
    if (location.device_value_begin > layout.device_value_count() ||
        value_count > layout.device_value_count() - location.device_value_begin ||
        location.global_variable_begin != layout.device_dof(location.device_value_begin) ||
        location.global_equation_begin != layout.device_row(location.device_value_begin))
        throw std::invalid_argument("immersed reboiler location is outside the device layout");
    const auto children = make_children(parameters_, location.device_value_begin);
    for (std::size_t i = 0; i < children.size(); ++i)
        children[i]->append_sparsity(child_location(location, i), layout, entries);
}

std::unique_ptr<solver::CompiledEquationBlock> ImmersedReboilerEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location, const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledImmersedReboilerBlock>(parameters_, descriptor_, location, pattern);
}

physics::VesselPortGeometry ImmersedReboilerEquationBlockDefinition::nozzle_geometry(std::string_view port_id) const {
    for (std::size_t i = 0; i < fluid_port_ids.size(); ++i) {
        if (fluid_port_ids[i] != port_id) continue;
        const auto& side = i < 2 ? parameters_.hot : parameters_.cold;
        const auto& nozzle = i % 2 == 0 ? side.inlet : side.outlet;
        return {side.height_m, nozzle.center_height_m, nozzle.diameter_m};
    }
    throw std::invalid_argument("unknown immersed reboiler fluid port: " + std::string(port_id));
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_immersed_reboiler_equation_block(ImmersedReboilerParameters parameters) {
    return std::make_shared<ImmersedReboilerEquationBlockDefinition>(std::move(parameters));
}
ImmersedReboilerOutput evaluate_immersed_reboiler_output(const ImmersedReboilerParameters& parameters,
    const core::ModelState& state, const std::size_t begin) {
    if(begin>state.device_values.size() || 13>state.device_values.size()-begin)
        throw std::invalid_argument("immersed reboiler result state is incomplete");
    ImmersedReboilerOutput result{};
    for(std::size_t side_index=0;side_index<2;++side_index) {
        const auto& side=side_index==0?parameters.hot:parameters.cold;
        const auto offset=begin+4*side_index;
        const core::NodeState fluid{state.device_values[offset],state.device_values[offset+1],
            state.device_values[offset+2],state.device_values[offset+3]};
        const auto& properties=thermo::phase_property_backend_or_default(side.phase_property_backend);
        const auto vapor=properties.evaluate({thermo::Phase::vapor,fluid.pressure_pa,fluid.vapor_enthalpy_j_kg});
        const auto liquid=properties.evaluate({thermo::Phase::liquid,fluid.pressure_pa,fluid.liquid_enthalpy_j_kg});
        const double mg=side.volume_m3*fluid.void_fraction*vapor.density_kg_m3;
        const double ml=side.volume_m3*(1-fluid.void_fraction)*liquid.density_kg_m3;
        const double energy=mg*fluid.vapor_enthalpy_j_kg+ml*fluid.liquid_enthalpy_j_kg-fluid.pressure_pa*side.volume_m3;
        const auto contact=physics::evaluate_vessel_heat_contact(
            {side.height_m,side.lower_heat_transfer_height_m,side.upper_heat_transfer_height_m},fluid.void_fraction);
        const double qg=state.device_values[begin+9+2*side_index],ql=state.device_values[begin+10+2*side_index];
        const std::array<double,14> values{fluid.pressure_pa,fluid.void_fraction,side.height_m*(1-fluid.void_fraction),
            vapor.temperature_k,liquid.temperature_k,mg,ml,mg+ml,energy,
            side.vapor_conductance_w_k*(1-contact.liquid_fraction),side.liquid_conductance_w_k*contact.liquid_fraction,qg,ql,qg+ql};
        std::copy(values.begin(),values.end(),result.begin()+14*side_index);
    }
    result[28]=state.device_values[begin+8]; result[29]=parameters.wall_heat_capacity_j_k*result[28];
    return result;
}
double ImmersedReboilerEquationBlockDefinition::control_measurement_at(
    const std::size_t measurement_index, const core::ModelState& state, const std::size_t begin) const {
    const auto& id=descriptor_.control_measurements.at(measurement_index).id;
    const auto found=std::ranges::find(immersed_reboiler_output_ids,id);
    if(found==immersed_reboiler_output_ids.end() || begin>state.device_values.size() ||
       value_count>state.device_values.size()-begin) throw std::invalid_argument("invalid reboiler measurement state");
    const auto index=static_cast<std::size_t>(found-immersed_reboiler_output_ids.begin());
    if(index==29) return parameters_.wall_heat_capacity_j_k*state.device_values[begin+8];
    const auto side_index=index/14, quantity=index%14;
    const auto& side=side_index==0?parameters_.hot:parameters_.cold;
    const auto offset=begin+4*side_index;
    const double p=state.device_values[offset],alpha=state.device_values[offset+1];
    if(quantity==2) return side.height_m*(1-alpha);
    if(quantity==13) return state.device_values[begin+9+2*side_index]+state.device_values[begin+10+2*side_index];
    if(quantity==9 || quantity==10) {
        const auto contact=physics::evaluate_vessel_heat_contact(
            {side.height_m,side.lower_heat_transfer_height_m,side.upper_heat_transfer_height_m},alpha);
        return quantity==9?side.vapor_conductance_w_k*(1-contact.liquid_fraction):side.liquid_conductance_w_k*contact.liquid_fraction;
    }
    // Only requested thermodynamic measurements query properties; level and
    // heat measurements do not evaluate the unrelated fluid state.
    const auto& backend=thermo::phase_property_backend_or_default(side.phase_property_backend);
    const double hg=state.device_values[offset+2],hl=state.device_values[offset+3];
    if(quantity==3 || quantity==5) {
        const auto vapor=backend.evaluate({thermo::Phase::vapor,p,hg});
        return quantity==3?vapor.temperature_k:side.volume_m3*alpha*vapor.density_kg_m3;
    }
    if(quantity==4 || quantity==6) {
        const auto liquid=backend.evaluate({thermo::Phase::liquid,p,hl});
        return quantity==4?liquid.temperature_k:side.volume_m3*(1-alpha)*liquid.density_kg_m3;
    }
    if(quantity!=7 && quantity!=8) throw std::invalid_argument("unsupported reboiler engineering measurement");
    const auto vapor=backend.evaluate({thermo::Phase::vapor,p,hg});
    const auto liquid=backend.evaluate({thermo::Phase::liquid,p,hl});
    const double mg=side.volume_m3*alpha*vapor.density_kg_m3,ml=side.volume_m3*(1-alpha)*liquid.density_kg_m3;
    return quantity==7?mg+ml:mg*hg+ml*hl-p*side.volume_m3;
}
}  // namespace pts::devices
