#pragma once

#include "pts/thermo/property_package.hpp"

#include <cstddef>
#include <cstdint>
#include <string>

namespace pts::thermo {

struct AdaptivePropertyCompilationOptions {
    // Region ids are unique inside a package. Separate ids allow independently
    // certified thermodynamic and transport surfaces to share the same input
    // coordinates without forcing both parameter groups into identical cells.
    std::string region_id;
    PropertyInputPair input_pair{
        PropertyInputPair::pressure_specific_enthalpy};
    PropertyPackageAxis first_axis;
    PropertyPackageAxis second_axis;
    PropertyQuantityMask fulfilled_quantities{};
    PropertyInterpolationFamily interpolation{
        PropertyInterpolationFamily::tensor_product_cubic};
    std::uint32_t maximum_refinement_level{7U};
    std::size_t maximum_terminal_cells{250000U};
    std::vector<PropertyPackageQuantityErrorLimit> error_limits;
    PropertyQuantityMask gradient_quantities{};
    std::vector<PropertyPackageQuantityGradientErrorLimit>
        gradient_error_limits;
};

struct AdaptivePropertyCompilationStatistics {
    std::uint64_t attempted_cells{};
    std::uint64_t accepted_cells{};
    std::uint64_t subdivided_cells{};
    std::uint64_t omitted_cells_at_maximum_depth{};
    std::uint64_t reference_queries{};
    std::uint64_t reference_cache_hits{};
    std::uint64_t rejected_reference_queries{};
    PropertyRegionQueryStatistics reference_regions;
    std::uint32_t deepest_accepted_refinement_level{};
    double maximum_accepted_normalized_error{};
    double maximum_accepted_normalized_gradient_error{};
    // Fraction of the requested transformed-coordinate rectangle covered by
    // accepted fast cells. It is not a fraction of the thermodynamically valid
    // domain because the validity domain is generally non-rectangular.
    double rectangular_fast_path_fraction{};
};

struct AdaptivePropertyCompilationResult {
    CompiledPropertyPackage package;
    AdaptivePropertyCompilationStatistics statistics;
};

// Builds a backend-wide pressure-enthalpy profile from the backend's declared
// envelope. No system model, device or transient case is consulted.
[[nodiscard]] AdaptivePropertyCompilationOptions
make_default_pressure_enthalpy_compilation_options(
    const PropertyBackendCapabilities& capabilities);

// Builds a pressure-entropy profile for the isentropic enthalpy mapping used
// by rotating machinery. PropertyBackendCapabilities does not yet declare an
// entropy envelope, so the caller must supply backend-wide limits obtained
// independently of any system case.
[[nodiscard]] AdaptivePropertyCompilationOptions
make_pressure_entropy_enthalpy_compilation_options(
    const PropertyBackendCapabilities& capabilities,
    double minimum_specific_entropy_j_kg_k,
    double maximum_specific_entropy_j_kg_k);

// Version 1.1 generates adaptive tensor-product cells. Gradient-certified
// fields use a bicubic Hermite surface constrained by authoritative corner
// values and first derivatives. Cells touching a protected, unresolved or
// invalid state are recursively refined; unresolved terminal cells are
// omitted and therefore use runtime fallback.
[[nodiscard]] AdaptivePropertyCompilationResult
compile_adaptive_property_package(
    const PropertyBackend& reference_backend,
    std::string reference_backend_version,
    std::string generator_id,
    const AdaptivePropertyCompilationOptions& options);

}  // namespace pts::thermo
