#pragma once

#include "pts/thermo/property_backend.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace pts::thermo {

inline constexpr std::uint16_t property_package_format_major = 1U;
inline constexpr std::uint16_t property_package_format_minor = 1U;

enum class PropertyCoordinateTransform : std::uint8_t {
    linear,
    natural_logarithm,
};

[[nodiscard]] constexpr std::string_view property_coordinate_transform_id(
    const PropertyCoordinateTransform transform) noexcept {
    switch (transform) {
    case PropertyCoordinateTransform::linear:
        return "linear";
    case PropertyCoordinateTransform::natural_logarithm:
        return "natural_logarithm";
    }
    return "unknown";
}

enum class PropertyInterpolationFamily : std::uint8_t {
    tensor_product_linear,
    tensor_product_cubic,
};

[[nodiscard]] constexpr std::string_view property_interpolation_family_id(
    const PropertyInterpolationFamily family) noexcept {
    switch (family) {
    case PropertyInterpolationFamily::tensor_product_linear:
        return "tensor_product_linear";
    case PropertyInterpolationFamily::tensor_product_cubic:
        return "tensor_product_cubic";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::size_t
property_interpolation_coefficients_per_quantity(
    const PropertyInterpolationFamily family) noexcept {
    switch (family) {
    case PropertyInterpolationFamily::tensor_product_linear:
        return 4U;
    case PropertyInterpolationFamily::tensor_product_cubic:
        return 16U;
    }
    return 0U;
}

struct PropertyPackageAxis {
    PropertyQuantity quantity{PropertyQuantity::pressure};
    PropertyCoordinateTransform transform{
        PropertyCoordinateTransform::linear};
    double minimum{};
    double maximum{};
};

struct PropertyPackageQuantityErrorLimit {
    PropertyQuantity quantity{PropertyQuantity::temperature};
    double maximum_absolute_error{};
    double maximum_relative_error{};
};

// A gradient certificate is independent of the value-error certificate.
// Absolute limits use the SI unit of the property divided by the SI unit of
// the corresponding input coordinate. Relative limits are dimensionless.
struct PropertyPackageQuantityGradientErrorLimit {
    PropertyQuantity quantity{PropertyQuantity::temperature};
    double first_maximum_absolute_error{};
    double first_maximum_relative_error{};
    double second_maximum_absolute_error{};
    double second_maximum_relative_error{};
};

// Cell bounds are stored after applying the corresponding axis transform.
// Coefficients are grouped by ascending PropertyQuantity enum value. Within
// each quantity, the local coordinates u and v both span [0, 1]. Linear
// coefficients are [1, u, v, u*v]; cubic coefficients are ordered u^i*v^j
// with i as the outer index and j as the inner index.
struct PropertyPackageCell {
    double first_coordinate_minimum{};
    double first_coordinate_maximum{};
    double second_coordinate_minimum{};
    double second_coordinate_maximum{};
    std::uint32_t refinement_level{};
    double maximum_normalized_error{};
    std::vector<double> coefficients;
};

struct PropertyPackageRegion {
    std::string id;
    PropertyInputPair input_pair{
        PropertyInputPair::pressure_specific_enthalpy};
    PropertyEvaluationRegion classification{
        PropertyEvaluationRegion::regular_single_phase};
    PropertyPackageAxis first_axis;
    PropertyPackageAxis second_axis;
    PropertyQuantityMask fulfilled_quantities{};
    PropertyInterpolationFamily interpolation{
        PropertyInterpolationFamily::tensor_product_cubic};
    std::uint32_t maximum_refinement_level{};
    std::vector<PropertyPackageQuantityErrorLimit> error_limits;
    // Only these quantities may use polynomial gradients in a Newton
    // linearization. Value interpolation remains available for every
    // fulfilled quantity even when this mask is empty (as in a v1.0 file).
    PropertyQuantityMask gradient_certified_quantities{};
    std::vector<PropertyPackageQuantityGradientErrorLimit>
        gradient_error_limits;
    std::vector<PropertyPackageCell> cells;
};

struct CompiledPropertyPackage {
    std::string medium_id;
    std::string reference_backend_id;
    std::string reference_backend_version;
    std::string generator_id;
    PropertyValidityEnvelope validity_envelope;
    // Version 1 deliberately excludes every non-regular region from the fast
    // polynomial path. Those states must be evaluated by the authoritative
    // property backend selected by the caller.
    std::uint32_t high_fidelity_region_mask{};
    std::vector<PropertyPackageRegion> regions;
};

[[nodiscard]] constexpr std::uint32_t property_evaluation_region_bit(
    const PropertyEvaluationRegion region) noexcept {
    return std::uint32_t{1U} << static_cast<unsigned int>(region);
}

inline constexpr std::uint32_t
    property_package_required_high_fidelity_region_mask =
        property_evaluation_region_bit(
            PropertyEvaluationRegion::undetermined) |
        property_evaluation_region_bit(
            PropertyEvaluationRegion::critical_protection) |
        property_evaluation_region_bit(
            PropertyEvaluationRegion::phase_boundary) |
        property_evaluation_region_bit(PropertyEvaluationRegion::two_phase) |
        property_evaluation_region_bit(
            PropertyEvaluationRegion::outside_supported_domain);

class PropertyPackageError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// The .ptsprop v1 container is deterministic: a fixed binary header, a
// canonical JSON manifest, binary cell payloads and a trailing SHA-256 digest.
// Loading always validates structure and digest before returning any table.
[[nodiscard]] std::vector<std::uint8_t> make_property_package(
    const CompiledPropertyPackage& package);
[[nodiscard]] CompiledPropertyPackage load_property_package(
    std::span<const std::uint8_t> bytes);
void write_property_package(
    const std::filesystem::path& path,
    const CompiledPropertyPackage& package);
[[nodiscard]] CompiledPropertyPackage read_property_package(
    const std::filesystem::path& path);

enum class PropertyPackageEvaluationStatus : std::uint8_t {
    evaluated,
    high_fidelity_required,
    unsupported_input_pair,
    unsupported_quantity,
};

[[nodiscard]] constexpr std::string_view property_package_evaluation_status_id(
    const PropertyPackageEvaluationStatus status) noexcept {
    switch (status) {
    case PropertyPackageEvaluationStatus::evaluated:
        return "evaluated";
    case PropertyPackageEvaluationStatus::high_fidelity_required:
        return "high_fidelity_required";
    case PropertyPackageEvaluationStatus::unsupported_input_pair:
        return "unsupported_input_pair";
    case PropertyPackageEvaluationStatus::unsupported_quantity:
        return "unsupported_quantity";
    }
    return "unknown";
}

struct PropertyPackageEvaluation {
    PropertyPackageEvaluationStatus status{
        PropertyPackageEvaluationStatus::high_fidelity_required};
    RequestedPropertyResult result;
    std::string_view region_id;
    std::uint32_t refinement_level{};
    double maximum_normalized_error{};
};

// Derivatives are with respect to the physical input coordinates rather than
// transformed table coordinates. For pressure-enthalpy input the first result
// is d()/dp|h and the second is d()/dh|p; for pressure-entropy input they are
// d()/dp|s and d()/ds|p.
struct PropertyPackageGradientEvaluation {
    PropertyPackageEvaluation evaluation;
    PropertyResult derivative_wrt_first_input;
    PropertyResult derivative_wrt_second_input;
};

// Startup builds a bounded two-dimensional bin index. A query performs no
// allocation and evaluates only the coefficients of the selected leaf cell.
// Missing cells are intentional: they route critical, phase-boundary,
// two-phase and unresolved states to the caller's high-fidelity backend.
class PropertyPackageEvaluator {
public:
    explicit PropertyPackageEvaluator(CompiledPropertyPackage package);
    ~PropertyPackageEvaluator();

    PropertyPackageEvaluator(const PropertyPackageEvaluator&) = delete;
    PropertyPackageEvaluator& operator=(const PropertyPackageEvaluator&) =
        delete;
    PropertyPackageEvaluator(PropertyPackageEvaluator&&) noexcept;
    PropertyPackageEvaluator& operator=(
        PropertyPackageEvaluator&&) noexcept;

    [[nodiscard]] const CompiledPropertyPackage& package() const noexcept;
    [[nodiscard]] PropertyPackageEvaluation evaluate(
        PressureTemperaturePoint point,
        PropertyEvaluationRequest request) const noexcept;
    [[nodiscard]] PropertyPackageEvaluation evaluate(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const noexcept;
    [[nodiscard]] PropertyPackageGradientEvaluation evaluate_with_gradients(
        PressureEnthalpyPoint point,
        PropertyEvaluationRequest request) const noexcept;
    [[nodiscard]] PropertyPackageEvaluation evaluate(
        PressureEntropyPoint point,
        PropertyEvaluationRequest request) const noexcept;
    [[nodiscard]] PropertyPackageGradientEvaluation evaluate_with_gradients(
        PressureEntropyPoint point,
        PropertyEvaluationRequest request) const noexcept;

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

}  // namespace pts::thermo
