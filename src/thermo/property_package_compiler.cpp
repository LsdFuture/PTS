#include "pts/thermo/property_package_compiler.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <functional>
#include <limits>
#include <unordered_map>

namespace pts::thermo {
namespace {

std::vector<PropertyQuantity> quantities_in_mask(
    const PropertyQuantityMask mask) {
    std::vector<PropertyQuantity> result;
    for (unsigned int index = 0U;
         index <= static_cast<unsigned int>(PropertyQuantity::region);
         ++index) {
        const auto quantity = static_cast<PropertyQuantity>(index);
        if (property_quantity_is_requested(mask, quantity)) {
            result.push_back(quantity);
        }
    }
    return result;
}

double property_value(
    const PropertyResult& state,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::pressure:
        return state.pressure_pa;
    case PropertyQuantity::temperature:
        return state.temperature_k;
    case PropertyQuantity::density:
        return state.density_kg_m3;
    case PropertyQuantity::specific_volume:
        return state.specific_volume_m3_kg;
    case PropertyQuantity::specific_enthalpy:
        return state.specific_enthalpy_j_kg;
    case PropertyQuantity::specific_entropy:
        return state.specific_entropy_j_kg_k;
    case PropertyQuantity::specific_internal_energy:
        return state.specific_internal_energy_j_kg;
    case PropertyQuantity::specific_heat_cp:
        return state.specific_heat_cp_j_kg_k;
    case PropertyQuantity::speed_of_sound:
        return state.speed_of_sound_m_s;
    case PropertyQuantity::dynamic_viscosity:
        return state.dynamic_viscosity_pa_s;
    case PropertyQuantity::thermal_conductivity:
        return state.thermal_conductivity_w_m_k;
    case PropertyQuantity::prandtl_number:
        return state.prandtl_number;
    case PropertyQuantity::region:
        return static_cast<double>(state.region);
    }
    return std::numeric_limits<double>::quiet_NaN();
}

PropertyPackageQuantityErrorLimit default_error_limit(
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {quantity, 0.02, 2.0e-5};
    case PropertyQuantity::density:
        return {quantity, 0.10, 2.0e-4};
    case PropertyQuantity::specific_volume:
        return {quantity, 1.0e-5, 2.0e-4};
    case PropertyQuantity::specific_entropy:
        return {quantity, 0.10, 2.0e-4};
    case PropertyQuantity::specific_internal_energy:
        return {quantity, 20.0, 2.0e-4};
    case PropertyQuantity::specific_heat_cp:
        return {quantity, 2.0, 2.0e-3};
    case PropertyQuantity::speed_of_sound:
        return {quantity, 0.10, 2.0e-4};
    case PropertyQuantity::dynamic_viscosity:
        return {quantity, 1.0e-8, 5.0e-4};
    case PropertyQuantity::thermal_conductivity:
        return {quantity, 1.0e-5, 5.0e-4};
    case PropertyQuantity::prandtl_number:
        return {quantity, 1.0e-3, 1.0e-3};
    case PropertyQuantity::pressure:
        return {quantity, 1.0, 1.0e-10};
    case PropertyQuantity::specific_enthalpy:
        return {quantity, 5.0, 2.0e-5};
    case PropertyQuantity::region:
        break;
    }
    return {quantity, 0.0, 0.0};
}

inline constexpr PropertyQuantityMask supported_gradient_quantities =
    property_quantity_bit(PropertyQuantity::temperature) |
    property_quantity_bit(PropertyQuantity::density) |
    property_quantity_bit(PropertyQuantity::specific_entropy) |
    property_quantity_bit(PropertyQuantity::specific_internal_energy) |
    property_quantity_bit(PropertyQuantity::specific_heat_cp) |
    property_quantity_bit(PropertyQuantity::dynamic_viscosity) |
    property_quantity_bit(PropertyQuantity::thermal_conductivity) |
    property_quantity_bit(PropertyQuantity::specific_enthalpy);

inline constexpr PropertyQuantityMask transport_gradient_quantities =
    property_quantity_bit(PropertyQuantity::specific_heat_cp) |
    property_quantity_bit(PropertyQuantity::dynamic_viscosity) |
    property_quantity_bit(PropertyQuantity::thermal_conductivity);

inline constexpr PropertyQuantityMask thermodynamic_gradient_quantities =
    property_quantity_bit(PropertyQuantity::temperature) |
    property_quantity_bit(PropertyQuantity::density) |
    property_quantity_bit(PropertyQuantity::specific_entropy) |
    property_quantity_bit(PropertyQuantity::specific_internal_energy);

PropertyPackageQuantityGradientErrorLimit default_gradient_error_limit(
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {quantity, 2.0e-8, 5.0e-2, 2.0e-6, 2.0e-2};
    case PropertyQuantity::density:
        return {quantity, 2.0e-7, 5.0e-2, 2.0e-6, 5.0e-2};
    case PropertyQuantity::specific_entropy:
        return {quantity, 2.0e-8, 5.0e-2, 2.0e-6, 2.0e-2};
    case PropertyQuantity::specific_internal_energy:
        return {quantity, 2.0e-5, 5.0e-2, 2.0e-4, 5.0e-3};
    case PropertyQuantity::specific_heat_cp:
        return {quantity, 2.0e-5, 5.0e-2, 2.0e-3, 5.0e-2};
    case PropertyQuantity::dynamic_viscosity:
        return {quantity, 1.0e-14, 5.0e-2, 1.0e-12, 5.0e-2};
    case PropertyQuantity::thermal_conductivity:
        return {quantity, 1.0e-11, 5.0e-2, 1.0e-8, 5.0e-2};
    case PropertyQuantity::specific_enthalpy:
        return {quantity, 5.0e-5, 5.0e-2, 5.0e-2, 1.0e-2};
    default:
        break;
    }
    return {quantity, 0.0, 0.0, 0.0, 0.0};
}

std::array<double, 2U> property_gradient_value(
    const PressureEntropyEnthalpyDerivatives& derivatives,
    const PropertyQuantity quantity) {
    if (quantity == PropertyQuantity::specific_enthalpy) {
        return {
            derivatives.d_enthalpy_d_pressure_at_entropy,
            derivatives.d_enthalpy_d_entropy_at_pressure,
        };
    }
    throw PropertyPackageError(
        "adaptive property compiler: requested quantity has no native "
        "pressure-entropy derivative contract");
}

std::array<double, 2U> property_gradient_value(
    const PressureEnthalpyPropertyDerivatives& derivatives,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {
            derivatives.d_temperature_d_pressure_at_enthalpy,
            derivatives.d_temperature_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::density:
        return {
            derivatives.d_density_d_pressure_at_enthalpy,
            derivatives.d_density_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_entropy:
        return {
            derivatives.d_entropy_d_pressure_at_enthalpy,
            derivatives.d_entropy_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_internal_energy:
        return {
            derivatives.d_internal_energy_d_pressure_at_enthalpy,
            derivatives.d_internal_energy_d_enthalpy_at_pressure,
        };
    default:
        break;
    }
    throw PropertyPackageError(
        "adaptive property compiler: requested quantity has no native "
        "pressure-enthalpy derivative contract");
}

std::array<double, 2U> property_gradient_value(
    const PressureEnthalpyTransportDerivatives& derivatives,
    const PropertyQuantity quantity) {
    switch (quantity) {
    case PropertyQuantity::temperature:
        return {
            derivatives.d_temperature_d_pressure_at_enthalpy,
            derivatives.d_temperature_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::specific_heat_cp:
        return {
            derivatives.d_specific_heat_cp_d_pressure_at_enthalpy,
            derivatives.d_specific_heat_cp_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::dynamic_viscosity:
        return {
            derivatives.d_viscosity_d_pressure_at_enthalpy,
            derivatives.d_viscosity_d_enthalpy_at_pressure,
        };
    case PropertyQuantity::thermal_conductivity:
        return {
            derivatives.d_conductivity_d_pressure_at_enthalpy,
            derivatives.d_conductivity_d_enthalpy_at_pressure,
        };
    default:
        break;
    }
    throw PropertyPackageError(
        "adaptive property compiler: requested quantity has no native "
        "pressure-enthalpy transport derivative contract");
}

double transform_axis_value(
    const PropertyPackageAxis& axis,
    const double value) {
    if (axis.transform == PropertyCoordinateTransform::natural_logarithm) {
        if (!(value > 0.0)) {
            throw PropertyPackageError(
                "adaptive property compiler: logarithmic axis requires "
                "positive limits");
        }
        return std::log(value);
    }
    return value;
}

double inverse_transform_axis_value(
    const PropertyPackageAxis& axis,
    const double coordinate) {
    const double value = axis.transform ==
            PropertyCoordinateTransform::natural_logarithm
        ? std::exp(coordinate)
        : coordinate;
    return std::clamp(value, axis.minimum, axis.maximum);
}

void validate_options(
    const PropertyBackend& backend,
    const AdaptivePropertyCompilationOptions& options) {
    if (options.input_pair !=
            PropertyInputPair::pressure_specific_enthalpy &&
        options.input_pair !=
            PropertyInputPair::pressure_specific_entropy) {
        throw PropertyPackageError(
            "adaptive property compiler: version 1 generation currently "
            "supports pressure-specific-enthalpy and pressure-specific-"
            "entropy inputs");
    }
    if (!supports_property_input_pair(
            backend.capabilities(), options.input_pair)) {
        throw PropertyPackageError(
            "adaptive property compiler: reference backend does not support "
            "the selected input pair");
    }
    const PropertyQuantity expected_second_quantity =
        options.input_pair == PropertyInputPair::pressure_specific_enthalpy
        ? PropertyQuantity::specific_enthalpy
        : PropertyQuantity::specific_entropy;
    if (options.first_axis.quantity != PropertyQuantity::pressure ||
        options.second_axis.quantity != expected_second_quantity) {
        throw PropertyPackageError(
            "adaptive property compiler: axes must be pressure followed by "
            "the selected thermodynamic coordinate");
    }
    const auto& envelope = backend.capabilities().validity_envelope;
    if (!std::isfinite(options.first_axis.minimum) ||
        !std::isfinite(options.first_axis.maximum) ||
        !std::isfinite(options.second_axis.minimum) ||
        !std::isfinite(options.second_axis.maximum) ||
        !(options.first_axis.minimum < options.first_axis.maximum) ||
        !(options.second_axis.minimum < options.second_axis.maximum) ||
        options.first_axis.minimum < envelope.minimum_pressure_pa ||
        options.first_axis.maximum > envelope.maximum_pressure_pa ||
        (options.input_pair ==
                PropertyInputPair::pressure_specific_enthalpy &&
         (options.second_axis.minimum <
              envelope.minimum_specific_enthalpy_j_kg ||
          options.second_axis.maximum >
              envelope.maximum_specific_enthalpy_j_kg))) {
        throw PropertyPackageError(
            "adaptive property compiler: axes are outside the reference "
            "backend envelope");
    }
    static_cast<void>(
        transform_axis_value(options.first_axis, options.first_axis.minimum));
    static_cast<void>(
        transform_axis_value(options.first_axis, options.first_axis.maximum));
    static_cast<void>(transform_axis_value(
        options.second_axis, options.second_axis.minimum));
    static_cast<void>(transform_axis_value(
        options.second_axis, options.second_axis.maximum));
    if (options.interpolation !=
            PropertyInterpolationFamily::tensor_product_linear &&
        options.interpolation !=
            PropertyInterpolationFamily::tensor_product_cubic) {
        throw PropertyPackageError(
            "adaptive property compiler: unsupported interpolation family");
    }
    if (options.maximum_refinement_level > 20U ||
        options.maximum_terminal_cells == 0U ||
        options.maximum_terminal_cells > 5U * 1024U * 1024U) {
        throw PropertyPackageError(
            "adaptive property compiler: refinement or cell budget is "
            "outside the supported range");
    }
    if (options.fulfilled_quantities == 0U ||
        (options.fulfilled_quantities & ~all_property_quantities) != 0U ||
        property_quantity_is_requested(
            options.fulfilled_quantities, PropertyQuantity::pressure) ||
        property_quantity_is_requested(
            options.fulfilled_quantities, expected_second_quantity) ||
        property_quantity_is_requested(
            options.fulfilled_quantities, PropertyQuantity::region)) {
        throw PropertyPackageError(
            "adaptive property compiler: output mask must contain known "
            "non-coordinate numeric properties");
    }
    const auto quantities = quantities_in_mask(options.fulfilled_quantities);
    if (quantities.size() != options.error_limits.size()) {
        throw PropertyPackageError(
            "adaptive property compiler: each output requires one error "
            "limit");
    }
    for (std::size_t index = 0U; index < quantities.size(); ++index) {
        if (options.error_limits[index].quantity != quantities[index] ||
            !supports_property_quantity(
                backend.capabilities(), quantities[index]) ||
            !std::isfinite(
                options.error_limits[index].maximum_absolute_error) ||
            !std::isfinite(
                options.error_limits[index].maximum_relative_error) ||
            options.error_limits[index].maximum_absolute_error < 0.0 ||
            options.error_limits[index].maximum_relative_error < 0.0 ||
            (options.error_limits[index].maximum_absolute_error == 0.0 &&
             options.error_limits[index].maximum_relative_error == 0.0)) {
            throw PropertyPackageError(
                "adaptive property compiler: output error limits are "
                "unsupported, unordered or non-positive");
        }
    }
    if ((options.gradient_quantities & ~options.fulfilled_quantities) != 0U ||
        (options.gradient_quantities & ~supported_gradient_quantities) != 0U) {
        throw PropertyPackageError(
            "adaptive property compiler: gradient outputs must be a subset "
            "of supported thermodynamic or transport outputs");
    }
    if (options.input_pair == PropertyInputPair::pressure_specific_entropy &&
        (options.gradient_quantities &
         ~property_quantity_bit(PropertyQuantity::specific_enthalpy)) != 0U) {
        throw PropertyPackageError(
            "adaptive property compiler: pressure-entropy generation "
            "supports certified specific-enthalpy gradients only");
    }
    const auto gradient_quantities =
        quantities_in_mask(options.gradient_quantities);
    if (gradient_quantities.size() !=
        options.gradient_error_limits.size()) {
        throw PropertyPackageError(
            "adaptive property compiler: each gradient output requires one "
            "gradient error limit");
    }
    for (std::size_t index = 0U;
         index < gradient_quantities.size();
         ++index) {
        const auto& limit = options.gradient_error_limits[index];
        const std::array values{
            limit.first_maximum_absolute_error,
            limit.first_maximum_relative_error,
            limit.second_maximum_absolute_error,
            limit.second_maximum_relative_error,
        };
        if (limit.quantity != gradient_quantities[index] ||
            !std::ranges::all_of(values, [](const double value) {
                return std::isfinite(value) && value >= 0.0;
            }) ||
            (limit.first_maximum_absolute_error == 0.0 &&
             limit.first_maximum_relative_error == 0.0) ||
            (limit.second_maximum_absolute_error == 0.0 &&
             limit.second_maximum_relative_error == 0.0)) {
            throw PropertyPackageError(
                "adaptive property compiler: gradient error limits are "
                "unordered, invalid or non-positive");
        }
    }
}

struct CoordinateKey {
    std::uint64_t first{};
    std::uint64_t second{};

    bool operator==(const CoordinateKey&) const noexcept = default;
};

struct CoordinateKeyHash {
    std::size_t operator()(const CoordinateKey& value) const noexcept {
        const std::uint64_t mixed = value.first ^
            (value.second + 0x9e3779b97f4a7c15ULL +
             (value.first << 6U) + (value.first >> 2U));
        return static_cast<std::size_t>(mixed ^ (mixed >> 32U));
    }
};

struct ReferenceSample {
    bool regular{};
    std::vector<double> values;
    std::vector<std::array<double, 2U>> gradients;
};

struct CandidateCell {
    double first_minimum{};
    double first_maximum{};
    double second_minimum{};
    double second_maximum{};
    std::uint32_t level{};
};

struct PolynomialValueAndPartials {
    double value{};
    double derivative_u{};
    double derivative_v{};
};

PolynomialValueAndPartials evaluate_polynomial(
    const PropertyInterpolationFamily family,
    const std::span<const double> coefficients,
    const double u,
    const double v) {
    if (family == PropertyInterpolationFamily::tensor_product_linear) {
        return {
            .value = coefficients[0U] + coefficients[1U] * u +
                coefficients[2U] * v + coefficients[3U] * u * v,
            .derivative_u = coefficients[1U] + coefficients[3U] * v,
            .derivative_v = coefficients[2U] + coefficients[3U] * u,
        };
    }
    const std::array powers_u{1.0, u, u * u, u * u * u};
    const std::array powers_v{1.0, v, v * v, v * v * v};
    const std::array derivative_powers_u{0.0, 1.0, 2.0 * u, 3.0 * u * u};
    const std::array derivative_powers_v{0.0, 1.0, 2.0 * v, 3.0 * v * v};
    PolynomialValueAndPartials result;
    for (std::size_t i = 0U; i < 4U; ++i) {
        for (std::size_t j = 0U; j < 4U; ++j) {
            const double coefficient = coefficients[i * 4U + j];
            result.value += coefficient * powers_u[i] * powers_v[j];
            result.derivative_u +=
                coefficient * derivative_powers_u[i] * powers_v[j];
            result.derivative_v +=
                coefficient * powers_u[i] * derivative_powers_v[j];
        }
    }
    return result;
}

std::vector<double> make_bilinear_coefficients(
    const PropertyInterpolationFamily family,
    const double q00,
    const double q10,
    const double q01,
    const double q11) {
    const std::array linear{
        q00,
        q10 - q00,
        q01 - q00,
        q11 - q10 - q01 + q00,
    };
    if (family == PropertyInterpolationFamily::tensor_product_linear) {
        return {linear.begin(), linear.end()};
    }
    std::vector<double> cubic(16U, 0.0);
    cubic[0U] = linear[0U];
    cubic[4U] = linear[1U];
    cubic[1U] = linear[2U];
    cubic[5U] = linear[3U];
    return cubic;
}

std::array<double, 2U> local_gradient(
    const std::array<double, 2U>& physical_gradient,
    const PropertyPackageAxis& first_axis,
    const PropertyPackageAxis& second_axis,
    const double first_coordinate,
    const double second_coordinate,
    const double first_width,
    const double second_width) {
    const double first_physical =
        inverse_transform_axis_value(first_axis, first_coordinate);
    const double second_physical =
        inverse_transform_axis_value(second_axis, second_coordinate);
    return {
        physical_gradient[0U] * first_width *
            (first_axis.transform ==
                     PropertyCoordinateTransform::natural_logarithm
                 ? first_physical
                 : 1.0),
        physical_gradient[1U] * second_width *
            (second_axis.transform ==
                     PropertyCoordinateTransform::natural_logarithm
                 ? second_physical
                 : 1.0),
    };
}

std::vector<double> make_bicubic_hermite_coefficients(
    const std::array<const ReferenceSample*, 9U>& samples,
    const std::size_t quantity,
    const PropertyPackageAxis& first_axis,
    const PropertyPackageAxis& second_axis,
    const CandidateCell& candidate) {
    const double first_width =
        candidate.first_maximum - candidate.first_minimum;
    const double second_width =
        candidate.second_maximum - candidate.second_minimum;
    const auto g00 = local_gradient(
        samples[0U]->gradients[quantity],
        first_axis, second_axis,
        candidate.first_minimum, candidate.second_minimum,
        first_width, second_width);
    const auto g01 = local_gradient(
        samples[2U]->gradients[quantity],
        first_axis, second_axis,
        candidate.first_minimum, candidate.second_maximum,
        first_width, second_width);
    const auto g10 = local_gradient(
        samples[6U]->gradients[quantity],
        first_axis, second_axis,
        candidate.first_maximum, candidate.second_minimum,
        first_width, second_width);
    const auto g11 = local_gradient(
        samples[8U]->gradients[quantity],
        first_axis, second_axis,
        candidate.first_maximum, candidate.second_maximum,
        first_width, second_width);
    // The mixed derivative is not part of the public backend contract. Use
    // the symmetric secant estimate from both available first derivatives;
    // the independent midpoint checks below decide whether it is adequate.
    const double cross = 0.25 * (
        (g01[0U] - g00[0U]) + (g11[0U] - g10[0U]) +
        (g10[1U] - g00[1U]) + (g11[1U] - g01[1U]));
    const std::array<std::array<double, 4U>, 4U> data{{
        {{samples[0U]->values[quantity],
          samples[2U]->values[quantity], g00[1U], g01[1U]}},
        {{samples[6U]->values[quantity],
          samples[8U]->values[quantity], g10[1U], g11[1U]}},
        {{g00[0U], g01[0U], cross, cross}},
        {{g10[0U], g11[0U], cross, cross}},
    }};
    constexpr std::array<std::array<double, 4U>, 4U> hermite{{
        {{1.0, 0.0, 0.0, 0.0}},
        {{0.0, 0.0, 1.0, 0.0}},
        {{-3.0, 3.0, -2.0, -1.0}},
        {{2.0, -2.0, 1.0, 1.0}},
    }};
    std::array<std::array<double, 4U>, 4U> left{};
    std::vector<double> result(16U, 0.0);
    for (std::size_t i = 0U; i < 4U; ++i) {
        for (std::size_t j = 0U; j < 4U; ++j) {
            for (std::size_t k = 0U; k < 4U; ++k) {
                left[i][j] += hermite[i][k] * data[k][j];
            }
        }
    }
    for (std::size_t i = 0U; i < 4U; ++i) {
        for (std::size_t j = 0U; j < 4U; ++j) {
            for (std::size_t k = 0U; k < 4U; ++k) {
                result[i * 4U + j] += left[i][k] * hermite[j][k];
            }
        }
    }
    return result;
}

}  // namespace

AdaptivePropertyCompilationOptions
make_default_pressure_enthalpy_compilation_options(
    const PropertyBackendCapabilities& capabilities) {
    AdaptivePropertyCompilationOptions options{
        .region_id = "regular_pressure_enthalpy",
        .input_pair = PropertyInputPair::pressure_specific_enthalpy,
        .first_axis = {
            .quantity = PropertyQuantity::pressure,
            .transform =
                PropertyCoordinateTransform::natural_logarithm,
            .minimum = capabilities.validity_envelope.minimum_pressure_pa,
            .maximum = capabilities.validity_envelope.maximum_pressure_pa,
        },
        .second_axis = {
            .quantity = PropertyQuantity::specific_enthalpy,
            .transform = PropertyCoordinateTransform::linear,
            .minimum = capabilities.validity_envelope
                .minimum_specific_enthalpy_j_kg,
            .maximum = capabilities.validity_envelope
                .maximum_specific_enthalpy_j_kg,
        },
        .interpolation =
            PropertyInterpolationFamily::tensor_product_cubic,
    };
    for (unsigned int index = 0U;
         index <= static_cast<unsigned int>(PropertyQuantity::region);
         ++index) {
        const auto quantity = static_cast<PropertyQuantity>(index);
        if (quantity == PropertyQuantity::pressure ||
            quantity == PropertyQuantity::specific_enthalpy ||
            quantity == PropertyQuantity::region ||
            !supports_property_quantity(capabilities, quantity)) {
            continue;
        }
        options.fulfilled_quantities |= property_quantity_bit(quantity);
        options.error_limits.push_back(default_error_limit(quantity));
        if (property_quantity_is_requested(
                supported_gradient_quantities, quantity)) {
            options.gradient_quantities |= property_quantity_bit(quantity);
            options.gradient_error_limits.push_back(
                default_gradient_error_limit(quantity));
        }
    }
    return options;
}

AdaptivePropertyCompilationOptions
make_pressure_entropy_enthalpy_compilation_options(
    const PropertyBackendCapabilities& capabilities,
    const double minimum_specific_entropy_j_kg_k,
    const double maximum_specific_entropy_j_kg_k) {
    AdaptivePropertyCompilationOptions options{
        .region_id = "regular_pressure_entropy",
        .input_pair = PropertyInputPair::pressure_specific_entropy,
        .first_axis = {
            .quantity = PropertyQuantity::pressure,
            .transform = PropertyCoordinateTransform::natural_logarithm,
            .minimum = capabilities.validity_envelope.minimum_pressure_pa,
            .maximum = capabilities.validity_envelope.maximum_pressure_pa,
        },
        .second_axis = {
            .quantity = PropertyQuantity::specific_entropy,
            .transform = PropertyCoordinateTransform::linear,
            .minimum = minimum_specific_entropy_j_kg_k,
            .maximum = maximum_specific_entropy_j_kg_k,
        },
        .fulfilled_quantities = property_quantity_bit(
            PropertyQuantity::specific_enthalpy),
        .interpolation =
            PropertyInterpolationFamily::tensor_product_cubic,
        .error_limits = {
            default_error_limit(PropertyQuantity::specific_enthalpy),
        },
        .gradient_quantities = property_quantity_bit(
            PropertyQuantity::specific_enthalpy),
        .gradient_error_limits = {
            default_gradient_error_limit(PropertyQuantity::specific_enthalpy),
        },
    };
    return options;
}

AdaptivePropertyCompilationResult compile_adaptive_property_package(
    const PropertyBackend& reference_backend,
    std::string reference_backend_version,
    std::string generator_id,
    const AdaptivePropertyCompilationOptions& options) {
    validate_options(reference_backend, options);
    if (reference_backend_version.empty() || generator_id.empty()) {
        throw PropertyPackageError(
            "adaptive property compiler: backend version and generator id "
            "are required");
    }

    const auto quantities = quantities_in_mask(options.fulfilled_quantities);
    AdaptivePropertyCompilationStatistics statistics;
    std::unordered_map<CoordinateKey, ReferenceSample, CoordinateKeyHash>
        sample_cache;
    sample_cache.reserve(65536U);

    const auto sample = [&](const double first_coordinate,
                            const double second_coordinate)
        -> const ReferenceSample& {
        const CoordinateKey key{
            std::bit_cast<std::uint64_t>(first_coordinate),
            std::bit_cast<std::uint64_t>(second_coordinate),
        };
        if (const auto found = sample_cache.find(key);
            found != sample_cache.end()) {
            ++statistics.reference_cache_hits;
            return found->second;
        }
        ReferenceSample value;
        ++statistics.reference_queries;
        try {
            PressureEnthalpyPropertyDerivatives derivatives;
            PressureEnthalpyTransportDerivatives transport_derivatives;
            PressureEntropyEnthalpyDerivatives isentropic_derivatives;
            PropertyResult state;
            const double pressure_pa = inverse_transform_axis_value(
                options.first_axis, first_coordinate);
            const double second_value = inverse_transform_axis_value(
                options.second_axis, second_coordinate);
            const bool needs_transport_derivatives =
                options.input_pair ==
                    PropertyInputPair::pressure_specific_enthalpy &&
                (options.gradient_quantities &
                 transport_gradient_quantities) != 0U;
            const bool needs_thermodynamic_derivatives =
                options.input_pair ==
                    PropertyInputPair::pressure_specific_enthalpy &&
                (options.gradient_quantities &
                 thermodynamic_gradient_quantities) != 0U &&
                (!needs_transport_derivatives ||
                 (options.gradient_quantities &
                  (thermodynamic_gradient_quantities &
                   ~property_quantity_bit(
                       PropertyQuantity::temperature))) != 0U);
            if (options.input_pair ==
                PropertyInputPair::pressure_specific_enthalpy) {
                const PressureEnthalpyPoint point{
                    .pressure_pa = pressure_pa,
                    .specific_enthalpy_j_kg = second_value,
                };
                if (needs_transport_derivatives) {
                    transport_derivatives = reference_backend
                        .evaluate_transport_with_derivatives(point);
                    state = transport_derivatives.state;
                }
                if (needs_thermodynamic_derivatives) {
                    derivatives =
                        reference_backend.evaluate_with_derivatives(point);
                    state = derivatives.state;
                }
                if (!needs_transport_derivatives &&
                    !needs_thermodynamic_derivatives) {
                    state = reference_backend.evaluate(point);
                }
            } else {
                if (options.gradient_quantities != 0U) {
                    isentropic_derivatives = reference_backend
                        .evaluate_isentropic_enthalpy_with_derivatives({
                            .pressure_pa = pressure_pa,
                            .specific_entropy_j_kg_k = second_value,
                        });
                }
                state = reference_backend.evaluate_pressure_entropy({
                    .pressure_pa = pressure_pa,
                    .specific_entropy_j_kg_k = second_value,
                });
            }
            const PropertyRegionClassification classification =
                reference_backend.classify_region(state);
            statistics.reference_regions.record(classification.region);
            value.regular =
                classification.region ==
                    PropertyEvaluationRegion::regular_single_phase &&
                !classification.requires_high_fidelity_evaluation;
            if (value.regular) {
                value.values.reserve(quantities.size());
                value.gradients.reserve(quantities.size());
                for (const PropertyQuantity quantity : quantities) {
                    const double output = property_value(state, quantity);
                    if (!std::isfinite(output)) {
                        value.regular = false;
                        value.values.clear();
                        break;
                    }
                    value.values.push_back(output);
                    if (property_quantity_is_requested(
                            options.gradient_quantities, quantity)) {
                        const auto gradient = options.input_pair ==
                                PropertyInputPair::pressure_specific_enthalpy
                            ? (property_quantity_is_requested(
                                   transport_gradient_quantities, quantity)
                                   ? property_gradient_value(
                                         transport_derivatives, quantity)
                                   : (quantity == PropertyQuantity::temperature &&
                                              !needs_thermodynamic_derivatives
                                          ? property_gradient_value(
                                                transport_derivatives,
                                                quantity)
                                          : property_gradient_value(
                                                derivatives, quantity)))
                            : property_gradient_value(
                                  isentropic_derivatives, quantity);
                        if (!std::isfinite(gradient[0U]) ||
                            !std::isfinite(gradient[1U])) {
                            value.regular = false;
                            value.values.clear();
                            value.gradients.clear();
                            break;
                        }
                        value.gradients.push_back(gradient);
                    } else {
                        value.gradients.push_back({0.0, 0.0});
                    }
                }
            }
        } catch (const std::exception&) {
            ++statistics.rejected_reference_queries;
        }
        return sample_cache.emplace(key, std::move(value)).first->second;
    };

    const double first_minimum =
        transform_axis_value(options.first_axis, options.first_axis.minimum);
    const double first_maximum =
        transform_axis_value(options.first_axis, options.first_axis.maximum);
    const double second_minimum = transform_axis_value(
        options.second_axis, options.second_axis.minimum);
    const double second_maximum = transform_axis_value(
        options.second_axis, options.second_axis.maximum);
    const double root_area =
        (first_maximum - first_minimum) *
        (second_maximum - second_minimum);
    double accepted_area = 0.0;
    std::size_t terminal_cells = 0U;
    std::vector<PropertyPackageCell> accepted_cells;
    accepted_cells.reserve(4096U);

    std::function<void(const CandidateCell&)> compile_cell;
    compile_cell = [&](const CandidateCell& candidate) {
        ++statistics.attempted_cells;
        const double first_middle =
            0.5 * (candidate.first_minimum + candidate.first_maximum);
        const double second_middle =
            0.5 * (candidate.second_minimum + candidate.second_maximum);
        const std::array first_values{
            candidate.first_minimum,
            0.5 * (candidate.first_minimum + first_middle),
            first_middle,
            0.5 * (first_middle + candidate.first_maximum),
            candidate.first_maximum,
        };
        const std::array second_values{
            candidate.second_minimum,
            0.5 * (candidate.second_minimum + second_middle),
            second_middle,
            0.5 * (second_middle + candidate.second_maximum),
            candidate.second_maximum,
        };
        std::array<const ReferenceSample*, 25U> samples{};
        bool all_regular = true;
        for (std::size_t first = 0U; first < 5U; ++first) {
            for (std::size_t second = 0U; second < 5U; ++second) {
                const ReferenceSample& current =
                    sample(first_values[first], second_values[second]);
                samples[first * 5U + second] = &current;
                all_regular = all_regular && current.regular;
            }
        }

        std::vector<double> coefficients;
        double maximum_normalized_error =
            std::numeric_limits<double>::infinity();
        double maximum_normalized_gradient_error =
            std::numeric_limits<double>::infinity();
        if (all_regular) {
            const std::size_t coefficient_stride =
                property_interpolation_coefficients_per_quantity(
                    options.interpolation);
            coefficients.reserve(quantities.size() * coefficient_stride);
            maximum_normalized_error = 0.0;
            maximum_normalized_gradient_error = 0.0;
            constexpr std::array validation_points{
                std::array<std::size_t, 2>{1U, 0U},
                std::array<std::size_t, 2>{2U, 0U},
                std::array<std::size_t, 2>{3U, 0U},
                std::array<std::size_t, 2>{0U, 1U},
                std::array<std::size_t, 2>{1U, 1U},
                std::array<std::size_t, 2>{2U, 1U},
                std::array<std::size_t, 2>{3U, 1U},
                std::array<std::size_t, 2>{4U, 1U},
                std::array<std::size_t, 2>{0U, 2U},
                std::array<std::size_t, 2>{1U, 2U},
                std::array<std::size_t, 2>{2U, 2U},
                std::array<std::size_t, 2>{3U, 2U},
                std::array<std::size_t, 2>{4U, 2U},
                std::array<std::size_t, 2>{0U, 3U},
                std::array<std::size_t, 2>{1U, 3U},
                std::array<std::size_t, 2>{2U, 3U},
                std::array<std::size_t, 2>{3U, 3U},
                std::array<std::size_t, 2>{4U, 3U},
                std::array<std::size_t, 2>{1U, 4U},
                std::array<std::size_t, 2>{2U, 4U},
                std::array<std::size_t, 2>{3U, 4U},
            };
            for (std::size_t quantity = 0U;
                 quantity < quantities.size();
                 ++quantity) {
                const double q00 = samples[0U]->values[quantity];
                const double q10 = samples[20U]->values[quantity];
                const double q01 = samples[4U]->values[quantity];
                const double q11 = samples[24U]->values[quantity];
                const bool gradient_certified =
                    property_quantity_is_requested(
                        options.gradient_quantities,
                        quantities[quantity]);
                const std::array<const ReferenceSample*, 9U>
                    coefficient_samples{
                        samples[0U], samples[2U], samples[4U],
                        samples[10U], samples[12U], samples[14U],
                        samples[20U], samples[22U], samples[24U],
                    };
                const std::vector<double> current_coefficients =
                    options.interpolation ==
                                PropertyInterpolationFamily::
                                    tensor_product_cubic &&
                            gradient_certified
                    ? make_bicubic_hermite_coefficients(
                          coefficient_samples,
                          quantity,
                          options.first_axis,
                          options.second_axis,
                          candidate)
                    : make_bilinear_coefficients(
                          options.interpolation, q00, q10, q01, q11);
                coefficients.insert(
                    coefficients.end(),
                    current_coefficients.begin(),
                    current_coefficients.end());
                for (const auto& point : validation_points) {
                    const double u = 0.25 * static_cast<double>(point[0U]);
                    const double v = 0.25 * static_cast<double>(point[1U]);
                    const double approximate = evaluate_polynomial(
                        options.interpolation,
                        current_coefficients,
                        u,
                        v).value;
                    const double reference =
                        samples[point[0U] * 5U + point[1U]]
                            ->values[quantity];
                    const auto& limit = options.error_limits[quantity];
                    const double scale = limit.maximum_absolute_error +
                        limit.maximum_relative_error * std::abs(reference);
                    const double normalized = scale > 0.0
                        ? std::abs(approximate - reference) / scale
                        : (approximate == reference
                               ? 0.0
                               : std::numeric_limits<double>::infinity());
                    maximum_normalized_error = std::max(
                        maximum_normalized_error, normalized);
                }
                if (gradient_certified) {
                    const auto gradient_limit = std::ranges::find_if(
                        options.gradient_error_limits,
                        [&](const auto& limit) {
                            return limit.quantity == quantities[quantity];
                        });
                    if (gradient_limit ==
                        options.gradient_error_limits.end()) {
                        throw PropertyPackageError(
                            "adaptive property compiler: internal gradient "
                            "limit lookup failed");
                    }
                    const double first_width =
                        candidate.first_maximum - candidate.first_minimum;
                    const double second_width =
                        candidate.second_maximum - candidate.second_minimum;
                    for (const auto& point : validation_points) {
                        const double u =
                            0.25 * static_cast<double>(point[0U]);
                        const double v =
                            0.25 * static_cast<double>(point[1U]);
                        const double first_physical =
                            inverse_transform_axis_value(
                                options.first_axis,
                                first_values[point[0U]]);
                        const double first_transform_derivative =
                            options.first_axis.transform ==
                                    PropertyCoordinateTransform::
                                        natural_logarithm
                            ? 1.0 / first_physical
                            : 1.0;
                        const double second_physical =
                            inverse_transform_axis_value(
                                options.second_axis,
                                second_values[point[1U]]);
                        const double second_transform_derivative =
                            options.second_axis.transform ==
                                    PropertyCoordinateTransform::
                                        natural_logarithm
                            ? 1.0 / second_physical
                            : 1.0;
                        const auto polynomial = evaluate_polynomial(
                            options.interpolation,
                            current_coefficients,
                            u,
                            v);
                        const std::array approximate_gradient{
                            polynomial.derivative_u /
                                first_width * first_transform_derivative,
                            polynomial.derivative_v /
                                second_width * second_transform_derivative,
                        };
                        const auto& reference_gradient =
                            samples[point[0U] * 5U + point[1U]]
                                ->gradients[quantity];
                        const std::array absolute_limits{
                            gradient_limit->first_maximum_absolute_error,
                            gradient_limit->second_maximum_absolute_error,
                        };
                        const std::array relative_limits{
                            gradient_limit->first_maximum_relative_error,
                            gradient_limit->second_maximum_relative_error,
                        };
                        for (std::size_t direction = 0U;
                             direction < 2U;
                             ++direction) {
                            const double scale =
                                absolute_limits[direction] +
                                relative_limits[direction] *
                                    std::abs(reference_gradient[direction]);
                            const double normalized =
                                std::abs(
                                    approximate_gradient[direction] -
                                    reference_gradient[direction]) /
                                scale;
                            maximum_normalized_gradient_error = std::max(
                                maximum_normalized_gradient_error,
                                normalized);
                        }
                    }
                }
            }
        }

        if (all_regular && maximum_normalized_error <= 1.0 &&
            maximum_normalized_gradient_error <= 1.0) {
            if (terminal_cells >= options.maximum_terminal_cells) {
                throw PropertyPackageError(
                    "adaptive property compiler: terminal cell budget "
                    "exceeded");
            }
            ++terminal_cells;
            ++statistics.accepted_cells;
            statistics.deepest_accepted_refinement_level = std::max(
                statistics.deepest_accepted_refinement_level,
                candidate.level);
            statistics.maximum_accepted_normalized_error = std::max(
                statistics.maximum_accepted_normalized_error,
                maximum_normalized_error);
            statistics.maximum_accepted_normalized_gradient_error = std::max(
                statistics.maximum_accepted_normalized_gradient_error,
                maximum_normalized_gradient_error);
            accepted_area +=
                (candidate.first_maximum - candidate.first_minimum) *
                (candidate.second_maximum - candidate.second_minimum);
            accepted_cells.push_back({
                .first_coordinate_minimum = candidate.first_minimum,
                .first_coordinate_maximum = candidate.first_maximum,
                .second_coordinate_minimum = candidate.second_minimum,
                .second_coordinate_maximum = candidate.second_maximum,
                .refinement_level = candidate.level,
                .maximum_normalized_error = std::max(
                    maximum_normalized_error,
                    maximum_normalized_gradient_error),
                .coefficients = std::move(coefficients),
            });
            return;
        }

        if (candidate.level >= options.maximum_refinement_level) {
            if (terminal_cells >= options.maximum_terminal_cells) {
                throw PropertyPackageError(
                    "adaptive property compiler: terminal cell budget "
                    "exceeded");
            }
            ++terminal_cells;
            ++statistics.omitted_cells_at_maximum_depth;
            return;
        }

        ++statistics.subdivided_cells;
        const std::uint32_t child_level = candidate.level + 1U;
        compile_cell({
            candidate.first_minimum,
            first_middle,
            candidate.second_minimum,
            second_middle,
            child_level});
        compile_cell({
            candidate.first_minimum,
            first_middle,
            second_middle,
            candidate.second_maximum,
            child_level});
        compile_cell({
            first_middle,
            candidate.first_maximum,
            candidate.second_minimum,
            second_middle,
            child_level});
        compile_cell({
            first_middle,
            candidate.first_maximum,
            second_middle,
            candidate.second_maximum,
            child_level});
    };

    compile_cell({
        first_minimum,
        first_maximum,
        second_minimum,
        second_maximum,
        0U});
    if (accepted_cells.empty()) {
        throw PropertyPackageError(
            "adaptive property compiler: no regular cell met the requested "
            "error limits; increase refinement depth or inspect the "
            "reference classification");
    }
    statistics.rectangular_fast_path_fraction = accepted_area / root_area;

    AdaptivePropertyCompilationResult result{
        .package = {
            .medium_id =
                std::string(reference_backend.capabilities().medium_id),
            .reference_backend_id = std::string(reference_backend.id()),
            .reference_backend_version =
                std::move(reference_backend_version),
            .generator_id = std::move(generator_id),
            .validity_envelope =
                reference_backend.capabilities().validity_envelope,
            .high_fidelity_region_mask =
                property_package_required_high_fidelity_region_mask,
            .regions = {
                PropertyPackageRegion{
                    .id = options.input_pair ==
                            PropertyInputPair::pressure_specific_enthalpy
                        ? (options.region_id.empty()
                               ? "regular_pressure_enthalpy"
                               : options.region_id)
                        : (options.region_id.empty()
                               ? "regular_pressure_entropy"
                               : options.region_id),
                    .input_pair = options.input_pair,
                    .classification = PropertyEvaluationRegion::
                        regular_single_phase,
                    .first_axis = options.first_axis,
                    .second_axis = options.second_axis,
                    .fulfilled_quantities =
                        options.fulfilled_quantities,
                    .interpolation = options.interpolation,
                    .maximum_refinement_level =
                        options.maximum_refinement_level,
                    .error_limits = options.error_limits,
                    .gradient_certified_quantities =
                        options.gradient_quantities,
                    .gradient_error_limits =
                        options.gradient_error_limits,
                    .cells = std::move(accepted_cells),
                },
            },
        },
        .statistics = statistics,
    };
    // Exercise the same complete validation used before serialization.
    static_cast<void>(make_property_package(result.package));
    return result;
}

}  // namespace pts::thermo
