#include "pts/thermo/property_package.hpp"

#include <Windows.h>
#include <bcrypt.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <limits>
#include <ranges>
#include <set>
#include <sstream>

namespace pts::thermo {
namespace {

using Bytes = std::vector<std::uint8_t>;
using Json = nlohmann::json;

constexpr std::array<std::uint8_t, 8> package_magic{
    'P', 'T', 'S', 'P', 'R', 'O', 'P', 0};
constexpr std::size_t fixed_header_bytes = 24U;
constexpr std::size_t digest_bytes = 32U;
constexpr std::size_t fixed_cell_bytes = 48U;
constexpr std::size_t maximum_package_bytes = 512U * 1024U * 1024U;
constexpr std::size_t maximum_manifest_bytes = 4U * 1024U * 1024U;
constexpr std::size_t maximum_regions = 64U;
constexpr std::size_t maximum_cells = 5U * 1024U * 1024U;

[[noreturn]] void fail(const std::string& message) {
    throw PropertyPackageError("property package: " + message);
}

void append_u16(Bytes& output, const std::uint16_t value) {
    output.push_back(static_cast<std::uint8_t>(value));
    output.push_back(static_cast<std::uint8_t>(value >> 8U));
}

void append_u32(Bytes& output, const std::uint32_t value) {
    for (std::uint32_t shift = 0U; shift < 32U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_u64(Bytes& output, const std::uint64_t value) {
    for (std::uint32_t shift = 0U; shift < 64U; shift += 8U) {
        output.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

void append_double(Bytes& output, const double value) {
    append_u64(output, std::bit_cast<std::uint64_t>(value));
}

std::uint16_t read_u16(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 2U) {
        fail("truncated uint16 field");
    }
    return static_cast<std::uint16_t>(input[offset]) |
        static_cast<std::uint16_t>(input[offset + 1U] << 8U);
}

std::uint32_t read_u32(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 4U) {
        fail("truncated uint32 field");
    }
    std::uint32_t value = 0U;
    for (std::size_t index = 0U; index < 4U; ++index) {
        value |= static_cast<std::uint32_t>(input[offset + index]) <<
            (8U * index);
    }
    return value;
}

std::uint64_t read_u64(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    if (offset > input.size() || input.size() - offset < 8U) {
        fail("truncated uint64 field");
    }
    std::uint64_t value = 0U;
    for (std::size_t index = 0U; index < 8U; ++index) {
        value |= static_cast<std::uint64_t>(input[offset + index]) <<
            (8U * index);
    }
    return value;
}

double read_double(
    const std::span<const std::uint8_t> input,
    const std::size_t offset) {
    return std::bit_cast<double>(read_u64(input, offset));
}

class AlgorithmHandle {
public:
    ~AlgorithmHandle() {
        if (value != nullptr) {
            BCryptCloseAlgorithmProvider(value, 0);
        }
    }
    BCRYPT_ALG_HANDLE value{};
};

class HashHandle {
public:
    ~HashHandle() {
        if (value != nullptr) {
            BCryptDestroyHash(value);
        }
    }
    BCRYPT_HASH_HANDLE value{};
};

std::array<std::uint8_t, digest_bytes> sha256(
    const std::span<const std::uint8_t> input) {
    if (input.size() > std::numeric_limits<ULONG>::max()) {
        fail("SHA-256 input exceeds the Windows provider limit");
    }
    AlgorithmHandle algorithm;
    if (!BCRYPT_SUCCESS(BCryptOpenAlgorithmProvider(
            &algorithm.value, BCRYPT_SHA256_ALGORITHM, nullptr, 0))) {
        fail("cannot open the Windows SHA-256 provider");
    }
    DWORD object_size = 0U;
    DWORD result_size = 0U;
    if (!BCRYPT_SUCCESS(BCryptGetProperty(
            algorithm.value,
            BCRYPT_OBJECT_LENGTH,
            reinterpret_cast<PUCHAR>(&object_size),
            sizeof(object_size),
            &result_size,
            0))) {
        fail("cannot query the Windows SHA-256 object size");
    }
    std::vector<std::uint8_t> object(object_size);
    HashHandle hash;
    if (!BCRYPT_SUCCESS(BCryptCreateHash(
            algorithm.value,
            &hash.value,
            object.data(),
            static_cast<ULONG>(object.size()),
            nullptr,
            0U,
            0U))) {
        fail("cannot create the Windows SHA-256 hash");
    }
    if (!input.empty() && !BCRYPT_SUCCESS(BCryptHashData(
            hash.value,
            const_cast<PUCHAR>(input.data()),
            static_cast<ULONG>(input.size()),
            0U))) {
        fail("cannot update the Windows SHA-256 hash");
    }
    std::array<std::uint8_t, digest_bytes> result{};
    if (!BCRYPT_SUCCESS(BCryptFinishHash(
            hash.value,
            result.data(),
            static_cast<ULONG>(result.size()),
            0U))) {
        fail("cannot finish the Windows SHA-256 hash");
    }
    return result;
}

std::size_t checked_size(
    const std::uint64_t value,
    const std::string_view field) {
    if (value > std::numeric_limits<std::size_t>::max()) {
        fail(std::string(field) + " exceeds the host size range");
    }
    return static_cast<std::size_t>(value);
}

std::uint32_t checked_u32(
    const std::size_t value,
    const std::string_view field) {
    if (value > std::numeric_limits<std::uint32_t>::max()) {
        fail(std::string(field) + " exceeds uint32 range");
    }
    return static_cast<std::uint32_t>(value);
}

double transformed_coordinate(
    const PropertyPackageAxis& axis,
    const double value) {
    if (axis.transform == PropertyCoordinateTransform::natural_logarithm) {
        if (!(value > 0.0)) {
            fail("a logarithmic axis requires positive limits");
        }
        return std::log(value);
    }
    return value;
}

std::array<PropertyQuantity, 2> expected_axis_quantities(
    const PropertyInputPair input_pair) {
    switch (input_pair) {
    case PropertyInputPair::pressure_temperature:
        return {PropertyQuantity::pressure, PropertyQuantity::temperature};
    case PropertyInputPair::pressure_specific_enthalpy:
        return {
            PropertyQuantity::pressure,
            PropertyQuantity::specific_enthalpy};
    case PropertyInputPair::pressure_specific_entropy:
        return {
            PropertyQuantity::pressure,
            PropertyQuantity::specific_entropy};
    }
    fail("unknown property input pair");
}

std::size_t numeric_quantity_count(const PropertyQuantityMask mask) {
    return static_cast<std::size_t>(std::popcount(mask));
}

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

PropertyQuantity parse_quantity(const std::string_view value) {
    for (unsigned int index = 0U;
         index <= static_cast<unsigned int>(PropertyQuantity::region);
         ++index) {
        const auto quantity = static_cast<PropertyQuantity>(index);
        if (property_quantity_id(quantity) == value) {
            return quantity;
        }
    }
    fail("unknown property quantity '" + std::string(value) + "'");
}

PropertyInputPair parse_input_pair(const std::string_view value) {
    constexpr std::array values{
        PropertyInputPair::pressure_temperature,
        PropertyInputPair::pressure_specific_enthalpy,
        PropertyInputPair::pressure_specific_entropy,
    };
    for (const auto item : values) {
        if (property_input_pair_id(item) == value) {
            return item;
        }
    }
    fail("unknown property input pair '" + std::string(value) + "'");
}

PropertyEvaluationRegion parse_region(const std::string_view value) {
    for (std::size_t index = 0U;
         index < property_evaluation_region_count;
         ++index) {
        const auto region = static_cast<PropertyEvaluationRegion>(index);
        if (property_evaluation_region_id(region) == value) {
            return region;
        }
    }
    fail("unknown property region '" + std::string(value) + "'");
}

PropertyCoordinateTransform parse_transform(const std::string_view value) {
    constexpr std::array values{
        PropertyCoordinateTransform::linear,
        PropertyCoordinateTransform::natural_logarithm,
    };
    for (const auto item : values) {
        if (property_coordinate_transform_id(item) == value) {
            return item;
        }
    }
    fail("unknown coordinate transform '" + std::string(value) + "'");
}

PropertyInterpolationFamily parse_interpolation(
    const std::string_view value) {
    constexpr std::array values{
        PropertyInterpolationFamily::tensor_product_linear,
        PropertyInterpolationFamily::tensor_product_cubic,
    };
    for (const auto item : values) {
        if (property_interpolation_family_id(item) == value) {
            return item;
        }
    }
    fail("unknown interpolation family '" + std::string(value) + "'");
}

void validate_identifier(
    const std::string& value,
    const std::string_view field) {
    if (value.empty() || value.size() > 255U) {
        fail(std::string(field) + " must contain 1 to 255 bytes");
    }
}

void validate_envelope(const PropertyValidityEnvelope& envelope) {
    const std::array values{
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa,
        envelope.minimum_temperature_k,
        envelope.maximum_temperature_k,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg,
    };
    if (!std::ranges::all_of(values, [](const double value) {
            return std::isfinite(value);
        })) {
        fail("validity envelope contains a non-finite limit");
    }
    if (!(envelope.minimum_pressure_pa > 0.0) ||
        !(envelope.minimum_pressure_pa < envelope.maximum_pressure_pa) ||
        !(envelope.minimum_temperature_k > 0.0) ||
        !(envelope.minimum_temperature_k < envelope.maximum_temperature_k) ||
        !(envelope.minimum_specific_enthalpy_j_kg <
          envelope.maximum_specific_enthalpy_j_kg)) {
        fail("validity envelope limits are not strictly ordered");
    }
}

void validate_axis(
    const PropertyPackageAxis& axis,
    const PropertyQuantity expected_quantity,
    const std::string_view context) {
    if (axis.quantity != expected_quantity) {
        fail(std::string(context) + " has the wrong physical quantity");
    }
    if (!std::isfinite(axis.minimum) || !std::isfinite(axis.maximum) ||
        !(axis.minimum < axis.maximum)) {
        fail(std::string(context) + " limits are not finite and ordered");
    }
    static_cast<void>(transformed_coordinate(axis, axis.minimum));
    static_cast<void>(transformed_coordinate(axis, axis.maximum));
}

void validate_package(const CompiledPropertyPackage& package) {
    validate_identifier(package.medium_id, "medium_id");
    validate_identifier(package.reference_backend_id, "reference_backend_id");
    validate_identifier(
        package.reference_backend_version, "reference_backend_version");
    validate_identifier(package.generator_id, "generator_id");
    validate_envelope(package.validity_envelope);

    constexpr std::uint32_t known_region_mask =
        (std::uint32_t{1U} << property_evaluation_region_count) - 1U;
    if ((package.high_fidelity_region_mask & ~known_region_mask) != 0U ||
        (package.high_fidelity_region_mask &
         property_package_required_high_fidelity_region_mask) !=
            property_package_required_high_fidelity_region_mask ||
        (package.high_fidelity_region_mask & property_evaluation_region_bit(
             PropertyEvaluationRegion::regular_single_phase)) != 0U) {
        fail(
            "high-fidelity region set must contain every protected region "
            "and exclude regular_single_phase");
    }
    if (package.regions.empty() || package.regions.size() > maximum_regions) {
        fail("region count must be between 1 and 64");
    }

    std::set<std::string> region_ids;
    std::size_t total_cells = 0U;
    for (const PropertyPackageRegion& region : package.regions) {
        validate_identifier(region.id, "region id");
        if (!region_ids.insert(region.id).second) {
            fail("duplicate region id '" + region.id + "'");
        }
        if (region.classification !=
            PropertyEvaluationRegion::regular_single_phase) {
            fail(
                "version 1 tables may only approximate "
                "regular_single_phase regions");
        }
        const auto expected_axes = expected_axis_quantities(region.input_pair);
        validate_axis(region.first_axis, expected_axes[0], "first axis");
        validate_axis(region.second_axis, expected_axes[1], "second axis");
        if (region.fulfilled_quantities == 0U ||
            (region.fulfilled_quantities & ~all_property_quantities) != 0U ||
            property_quantity_is_requested(
                region.fulfilled_quantities, PropertyQuantity::region)) {
            fail(
                "fulfilled quantity mask must contain known numeric "
                "properties and must not interpolate the region id");
        }
        if (property_quantity_is_requested(
                region.fulfilled_quantities, expected_axes[0]) ||
            property_quantity_is_requested(
                region.fulfilled_quantities, expected_axes[1])) {
            fail(
                "input coordinates are fulfilled exactly and must not be "
                "stored as interpolation coefficients");
        }
        const auto quantities = quantities_in_mask(region.fulfilled_quantities);
        if (region.error_limits.size() != quantities.size()) {
            fail("each fulfilled quantity requires one error limit");
        }
        for (std::size_t index = 0U; index < quantities.size(); ++index) {
            const auto& limit = region.error_limits[index];
            if (limit.quantity != quantities[index]) {
                fail(
                    "error limits must follow ascending PropertyQuantity "
                    "order");
            }
            if (!std::isfinite(limit.maximum_absolute_error) ||
                !std::isfinite(limit.maximum_relative_error) ||
                limit.maximum_absolute_error < 0.0 ||
                limit.maximum_relative_error < 0.0) {
                fail("property error limits must be finite and non-negative");
            }
        }
        if ((region.gradient_certified_quantities &
             ~region.fulfilled_quantities) != 0U ||
            property_quantity_is_requested(
                region.gradient_certified_quantities,
                PropertyQuantity::region)) {
            fail(
                "gradient-certified quantities must be a subset of the "
                "interpolated numeric properties");
        }
        const auto gradient_quantities =
            quantities_in_mask(region.gradient_certified_quantities);
        if (region.gradient_error_limits.size() !=
            gradient_quantities.size()) {
            fail(
                "each gradient-certified quantity requires one gradient "
                "error limit");
        }
        for (std::size_t index = 0U;
             index < gradient_quantities.size();
             ++index) {
            const auto& limit = region.gradient_error_limits[index];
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
                fail(
                    "gradient error limits must be ordered, finite and "
                    "positive for both input coordinates");
            }
        }
        if (region.cells.empty()) {
            fail("each regular property region requires at least one cell");
        }
        if (region.cells.size() > maximum_cells - total_cells) {
            fail("property package contains too many cells");
        }
        total_cells += region.cells.size();
        const std::size_t expected_coefficients =
            quantities.size() *
            property_interpolation_coefficients_per_quantity(
                region.interpolation);
        if (expected_coefficients == 0U) {
            fail("interpolation family has no coefficient layout");
        }
        const double first_minimum =
            transformed_coordinate(region.first_axis, region.first_axis.minimum);
        const double first_maximum =
            transformed_coordinate(region.first_axis, region.first_axis.maximum);
        const double second_minimum = transformed_coordinate(
            region.second_axis, region.second_axis.minimum);
        const double second_maximum = transformed_coordinate(
            region.second_axis, region.second_axis.maximum);
        const double first_tolerance =
            1.0e-12 * std::max(1.0, std::abs(first_maximum));
        const double second_tolerance =
            1.0e-12 * std::max(1.0, std::abs(second_maximum));
        for (const PropertyPackageCell& cell : region.cells) {
            const std::array bounds{
                cell.first_coordinate_minimum,
                cell.first_coordinate_maximum,
                cell.second_coordinate_minimum,
                cell.second_coordinate_maximum,
                cell.maximum_normalized_error,
            };
            if (!std::ranges::all_of(bounds, [](const double value) {
                    return std::isfinite(value);
                }) ||
                !(cell.first_coordinate_minimum <
                  cell.first_coordinate_maximum) ||
                !(cell.second_coordinate_minimum <
                  cell.second_coordinate_maximum) ||
                cell.first_coordinate_minimum <
                    first_minimum - first_tolerance ||
                cell.first_coordinate_maximum >
                    first_maximum + first_tolerance ||
                cell.second_coordinate_minimum <
                    second_minimum - second_tolerance ||
                cell.second_coordinate_maximum >
                    second_maximum + second_tolerance) {
                fail("property cell bounds are invalid or outside its axes");
            }
            if (cell.refinement_level > region.maximum_refinement_level) {
                fail("property cell exceeds the declared refinement depth");
            }
            if (cell.maximum_normalized_error < 0.0 ||
                cell.maximum_normalized_error > 1.0) {
                fail("property cell did not meet its normalized error limit");
            }
            if (cell.coefficients.size() != expected_coefficients ||
                !std::ranges::all_of(
                    cell.coefficients, [](const double value) {
                        return std::isfinite(value);
                    })) {
                fail("property cell coefficient payload is invalid");
            }
        }
    }
}

Json axis_json(const PropertyPackageAxis& axis) {
    return {
        {"quantity", property_quantity_id(axis.quantity)},
        {"transform", property_coordinate_transform_id(axis.transform)},
        {"minimum", axis.minimum},
        {"maximum", axis.maximum},
    };
}

PropertyPackageAxis parse_axis(const Json& value) {
    return {
        .quantity = parse_quantity(value.at("quantity").get<std::string>()),
        .transform =
            parse_transform(value.at("transform").get<std::string>()),
        .minimum = value.at("minimum").get<double>(),
        .maximum = value.at("maximum").get<double>(),
    };
}

Json envelope_json(const PropertyValidityEnvelope& envelope) {
    return {
        {"minimum_pressure_pa", envelope.minimum_pressure_pa},
        {"maximum_pressure_pa", envelope.maximum_pressure_pa},
        {"minimum_temperature_k", envelope.minimum_temperature_k},
        {"maximum_temperature_k", envelope.maximum_temperature_k},
        {"minimum_specific_enthalpy_j_kg",
         envelope.minimum_specific_enthalpy_j_kg},
        {"maximum_specific_enthalpy_j_kg",
         envelope.maximum_specific_enthalpy_j_kg},
        {"rectangular", envelope.rectangular},
    };
}

PropertyValidityEnvelope parse_envelope(const Json& value) {
    return {
        .minimum_pressure_pa =
            value.at("minimum_pressure_pa").get<double>(),
        .maximum_pressure_pa =
            value.at("maximum_pressure_pa").get<double>(),
        .minimum_temperature_k =
            value.at("minimum_temperature_k").get<double>(),
        .maximum_temperature_k =
            value.at("maximum_temperature_k").get<double>(),
        .minimum_specific_enthalpy_j_kg =
            value.at("minimum_specific_enthalpy_j_kg").get<double>(),
        .maximum_specific_enthalpy_j_kg =
            value.at("maximum_specific_enthalpy_j_kg").get<double>(),
        .rectangular = value.at("rectangular").get<bool>(),
    };
}

std::string canonical_manifest(const Json& manifest) {
    return manifest.dump();
}

}  // namespace

std::vector<std::uint8_t> make_property_package(
    const CompiledPropertyPackage& package) {
    validate_package(package);

    Bytes payload;
    Json region_manifests = Json::array();
    for (const PropertyPackageRegion& region : package.regions) {
        const std::size_t coefficient_count =
            numeric_quantity_count(region.fulfilled_quantities) *
            property_interpolation_coefficients_per_quantity(
                region.interpolation);
        const std::size_t cell_record_bytes = fixed_cell_bytes +
            coefficient_count * sizeof(double);
        const std::size_t payload_offset = payload.size();
        for (const PropertyPackageCell& cell : region.cells) {
            append_double(payload, cell.first_coordinate_minimum);
            append_double(payload, cell.first_coordinate_maximum);
            append_double(payload, cell.second_coordinate_minimum);
            append_double(payload, cell.second_coordinate_maximum);
            append_u32(payload, cell.refinement_level);
            append_u32(payload, 0U);
            append_double(payload, cell.maximum_normalized_error);
            for (const double coefficient : cell.coefficients) {
                append_double(payload, coefficient);
            }
        }
        Json errors = Json::array();
        for (const auto& limit : region.error_limits) {
            errors.push_back({
                {"quantity", property_quantity_id(limit.quantity)},
                {"maximum_absolute_error", limit.maximum_absolute_error},
                {"maximum_relative_error", limit.maximum_relative_error},
            });
        }
        Json gradient_errors = Json::array();
        for (const auto& limit : region.gradient_error_limits) {
            gradient_errors.push_back({
                {"quantity", property_quantity_id(limit.quantity)},
                {"first_maximum_absolute_error",
                 limit.first_maximum_absolute_error},
                {"first_maximum_relative_error",
                 limit.first_maximum_relative_error},
                {"second_maximum_absolute_error",
                 limit.second_maximum_absolute_error},
                {"second_maximum_relative_error",
                 limit.second_maximum_relative_error},
            });
        }
        region_manifests.push_back({
            {"id", region.id},
            {"input_pair", property_input_pair_id(region.input_pair)},
            {"classification",
             property_evaluation_region_id(region.classification)},
            {"axes", Json::array({
                 axis_json(region.first_axis), axis_json(region.second_axis)})},
            {"fulfilled_quantities", region.fulfilled_quantities},
            {"interpolation",
             property_interpolation_family_id(region.interpolation)},
            {"maximum_refinement_level",
             region.maximum_refinement_level},
            {"error_limits", errors},
            {"gradient_certified_quantities",
             region.gradient_certified_quantities},
            {"gradient_error_limits", gradient_errors},
            {"cell_count", region.cells.size()},
            {"coefficient_count_per_cell", coefficient_count},
            {"cell_record_bytes", cell_record_bytes},
            {"payload_offset_bytes", payload_offset},
            {"payload_bytes", payload.size() - payload_offset},
        });
    }

    Json high_fidelity_regions = Json::array();
    for (std::size_t index = 0U;
         index < property_evaluation_region_count;
         ++index) {
        const auto region = static_cast<PropertyEvaluationRegion>(index);
        if ((package.high_fidelity_region_mask &
             property_evaluation_region_bit(region)) != 0U) {
            high_fidelity_regions.push_back(
                property_evaluation_region_id(region));
        }
    }
    const Json manifest{
        {"schema_version", 1},
        {"package_type", "pts_compiled_property_package"},
        {"medium_id", package.medium_id},
        {"reference_backend", {
             {"id", package.reference_backend_id},
             {"version", package.reference_backend_version},
         }},
        {"generator_id", package.generator_id},
        {"validity_envelope", envelope_json(package.validity_envelope)},
        {"high_fidelity_regions", high_fidelity_regions},
        {"region_count", package.regions.size()},
        {"regions", region_manifests},
        {"payload_layout", "adaptive_tensor_cells_v1"},
    };
    const std::string manifest_text = canonical_manifest(manifest);
    if (manifest_text.size() > maximum_manifest_bytes) {
        fail("manifest exceeds 4 MiB");
    }
    if (payload.size() > maximum_package_bytes) {
        fail("numeric payload exceeds the package size limit");
    }

    Bytes result;
    result.reserve(
        fixed_header_bytes + manifest_text.size() + payload.size() +
        digest_bytes);
    result.insert(result.end(), package_magic.begin(), package_magic.end());
    append_u16(result, property_package_format_major);
    append_u16(result, property_package_format_minor);
    append_u32(result, checked_u32(manifest_text.size(), "manifest"));
    append_u64(result, static_cast<std::uint64_t>(payload.size()));
    result.insert(result.end(), manifest_text.begin(), manifest_text.end());
    result.insert(result.end(), payload.begin(), payload.end());
    if (result.size() + digest_bytes > maximum_package_bytes) {
        fail("complete property package exceeds 512 MiB");
    }
    const auto digest = sha256(result);
    result.insert(result.end(), digest.begin(), digest.end());
    return result;
}

CompiledPropertyPackage load_property_package(
    const std::span<const std::uint8_t> bytes) {
    try {
        if (bytes.size() < fixed_header_bytes + digest_bytes ||
            bytes.size() > maximum_package_bytes) {
            fail("file size is outside the supported range");
        }
        if (!std::ranges::equal(package_magic, bytes.first(package_magic.size()))) {
            fail("magic identifier is invalid");
        }
        const std::uint16_t major = read_u16(bytes, 8U);
        const std::uint16_t minor = read_u16(bytes, 10U);
        if (major != property_package_format_major ||
            minor > property_package_format_minor) {
            fail(
                "unsupported format version " + std::to_string(major) + "." +
                std::to_string(minor));
        }
        const std::size_t manifest_bytes = read_u32(bytes, 12U);
        const std::size_t payload_bytes = checked_size(
            read_u64(bytes, 16U), "numeric payload");
        if (manifest_bytes > maximum_manifest_bytes ||
            fixed_header_bytes + manifest_bytes > bytes.size() ||
            payload_bytes > bytes.size() - fixed_header_bytes - manifest_bytes ||
            fixed_header_bytes + manifest_bytes + payload_bytes + digest_bytes !=
                bytes.size()) {
            fail("header sizes do not match the file length");
        }
        const auto content = bytes.first(bytes.size() - digest_bytes);
        const auto stored_digest = bytes.last(digest_bytes);
        const auto computed_digest = sha256(content);
        if (!std::ranges::equal(computed_digest, stored_digest)) {
            fail("SHA-256 integrity check failed");
        }
        const std::string manifest_text(
            reinterpret_cast<const char*>(bytes.data() + fixed_header_bytes),
            manifest_bytes);
        const Json manifest = Json::parse(manifest_text);
        if (manifest.at("schema_version").get<int>() != 1 ||
            manifest.at("package_type").get<std::string>() !=
                "pts_compiled_property_package" ||
            manifest.at("payload_layout").get<std::string>() !=
                "adaptive_tensor_cells_v1") {
            fail("manifest schema or package type is unsupported");
        }

        CompiledPropertyPackage package{
            .medium_id = manifest.at("medium_id").get<std::string>(),
            .reference_backend_id =
                manifest.at("reference_backend").at("id").get<std::string>(),
            .reference_backend_version = manifest.at("reference_backend")
                .at("version")
                .get<std::string>(),
            .generator_id = manifest.at("generator_id").get<std::string>(),
            .validity_envelope =
                parse_envelope(manifest.at("validity_envelope")),
        };
        for (const Json& item : manifest.at("high_fidelity_regions")) {
            const auto region = parse_region(item.get<std::string>());
            const auto bit = property_evaluation_region_bit(region);
            if ((package.high_fidelity_region_mask & bit) != 0U) {
                fail("high_fidelity_regions contains a duplicate value");
            }
            package.high_fidelity_region_mask |= bit;
        }

        const Json& regions = manifest.at("regions");
        if (!regions.is_array() ||
            manifest.at("region_count").get<std::size_t>() != regions.size()) {
            fail("region_count does not match the region manifest");
        }
        const std::span<const std::uint8_t> payload = bytes.subspan(
            fixed_header_bytes + manifest_bytes, payload_bytes);
        std::size_t expected_payload_offset = 0U;
        for (const Json& item : regions) {
            const Json& axes = item.at("axes");
            if (!axes.is_array() || axes.size() != 2U) {
                fail("each region requires exactly two coordinate axes");
            }
            PropertyPackageRegion region{
                .id = item.at("id").get<std::string>(),
                .input_pair =
                    parse_input_pair(item.at("input_pair").get<std::string>()),
                .classification = parse_region(
                    item.at("classification").get<std::string>()),
                .first_axis = parse_axis(axes.at(0U)),
                .second_axis = parse_axis(axes.at(1U)),
                .fulfilled_quantities =
                    item.at("fulfilled_quantities")
                        .get<PropertyQuantityMask>(),
                .interpolation = parse_interpolation(
                    item.at("interpolation").get<std::string>()),
                .maximum_refinement_level =
                    item.at("maximum_refinement_level").get<std::uint32_t>(),
            };
            for (const Json& error : item.at("error_limits")) {
                region.error_limits.push_back({
                    .quantity = parse_quantity(
                        error.at("quantity").get<std::string>()),
                    .maximum_absolute_error =
                        error.at("maximum_absolute_error").get<double>(),
                    .maximum_relative_error =
                        error.at("maximum_relative_error").get<double>(),
                });
            }
            // v1.0 packages remain valid for value interpolation but did not
            // certify gradients. Their gradient mask therefore stays empty
            // and every derivative request uses the authoritative backend.
            if (item.contains("gradient_certified_quantities")) {
                region.gradient_certified_quantities =
                    item.at("gradient_certified_quantities")
                        .get<PropertyQuantityMask>();
            }
            if (item.contains("gradient_error_limits")) {
                for (const Json& error :
                     item.at("gradient_error_limits")) {
                    region.gradient_error_limits.push_back({
                        .quantity = parse_quantity(
                            error.at("quantity").get<std::string>()),
                        .first_maximum_absolute_error = error
                            .at("first_maximum_absolute_error")
                            .get<double>(),
                        .first_maximum_relative_error = error
                            .at("first_maximum_relative_error")
                            .get<double>(),
                        .second_maximum_absolute_error = error
                            .at("second_maximum_absolute_error")
                            .get<double>(),
                        .second_maximum_relative_error = error
                            .at("second_maximum_relative_error")
                            .get<double>(),
                    });
                }
            }
            const std::size_t cell_count =
                item.at("cell_count").get<std::size_t>();
            const std::size_t coefficient_count =
                item.at("coefficient_count_per_cell").get<std::size_t>();
            const std::size_t cell_record_bytes =
                item.at("cell_record_bytes").get<std::size_t>();
            const std::size_t payload_offset =
                item.at("payload_offset_bytes").get<std::size_t>();
            const std::size_t region_payload_bytes =
                item.at("payload_bytes").get<std::size_t>();
            const std::size_t expected_coefficients =
                numeric_quantity_count(region.fulfilled_quantities) *
                property_interpolation_coefficients_per_quantity(
                    region.interpolation);
            if (coefficient_count != expected_coefficients ||
                cell_record_bytes !=
                    fixed_cell_bytes + coefficient_count * sizeof(double) ||
                payload_offset != expected_payload_offset ||
                cell_count > maximum_cells ||
                cell_count >
                    std::numeric_limits<std::size_t>::max() /
                        cell_record_bytes ||
                region_payload_bytes != cell_count * cell_record_bytes ||
                payload_offset > payload.size() ||
                region_payload_bytes > payload.size() - payload_offset) {
                fail("region payload descriptor is inconsistent");
            }
            region.cells.reserve(cell_count);
            std::size_t offset = payload_offset;
            for (std::size_t cell_index = 0U;
                 cell_index < cell_count;
                 ++cell_index) {
                PropertyPackageCell cell{
                    .first_coordinate_minimum = read_double(payload, offset),
                    .first_coordinate_maximum =
                        read_double(payload, offset + 8U),
                    .second_coordinate_minimum =
                        read_double(payload, offset + 16U),
                    .second_coordinate_maximum =
                        read_double(payload, offset + 24U),
                    .refinement_level = read_u32(payload, offset + 32U),
                    .maximum_normalized_error =
                        read_double(payload, offset + 40U),
                };
                if (read_u32(payload, offset + 36U) != 0U) {
                    fail("cell reserved field is nonzero");
                }
                cell.coefficients.reserve(coefficient_count);
                for (std::size_t coefficient = 0U;
                     coefficient < coefficient_count;
                     ++coefficient) {
                    cell.coefficients.push_back(read_double(
                        payload,
                        offset + fixed_cell_bytes +
                            coefficient * sizeof(double)));
                }
                region.cells.push_back(std::move(cell));
                offset += cell_record_bytes;
            }
            expected_payload_offset += region_payload_bytes;
            package.regions.push_back(std::move(region));
        }
        if (expected_payload_offset != payload.size()) {
            fail("numeric payload contains unreferenced bytes");
        }
        validate_package(package);
        return package;
    } catch (const PropertyPackageError&) {
        throw;
    } catch (const std::exception& error) {
        fail(std::string("cannot decode manifest: ") + error.what());
    }
}

void write_property_package(
    const std::filesystem::path& path,
    const CompiledPropertyPackage& package) {
    const Bytes bytes = make_property_package(package);
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) {
        fail("cannot open output file '" + path.string() + "'");
    }
    output.write(
        reinterpret_cast<const char*>(bytes.data()),
        static_cast<std::streamsize>(bytes.size()));
    if (!output) {
        fail("failed while writing '" + path.string() + "'");
    }
}

CompiledPropertyPackage read_property_package(
    const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    if (!input) {
        fail("cannot open input file '" + path.string() + "'");
    }
    const std::streampos end = input.tellg();
    if (end < 0 || static_cast<std::uintmax_t>(end) > maximum_package_bytes) {
        fail("input file size is outside the supported range");
    }
    Bytes bytes(static_cast<std::size_t>(end));
    input.seekg(0, std::ios::beg);
    if (!bytes.empty()) {
        input.read(
            reinterpret_cast<char*>(bytes.data()),
            static_cast<std::streamsize>(bytes.size()));
    }
    if (!input) {
        fail("failed while reading '" + path.string() + "'");
    }
    return load_property_package(bytes);
}

struct PropertyPackageEvaluator::Implementation {
    static constexpr std::size_t bins_per_axis = 64U;

    struct RegionIndex {
        std::size_t region_index{};
        double first_minimum{};
        double first_maximum{};
        double second_minimum{};
        double second_maximum{};
        std::vector<std::vector<std::size_t>> bins{
            bins_per_axis * bins_per_axis};
    };

    explicit Implementation(CompiledPropertyPackage value)
        : package(std::move(value)) {
        validate_package(package);
        indices.reserve(package.regions.size());
        for (std::size_t region_index = 0U;
             region_index < package.regions.size();
             ++region_index) {
            const auto& region = package.regions[region_index];
            RegionIndex index{
                .region_index = region_index,
                .first_minimum = transformed_coordinate(
                    region.first_axis, region.first_axis.minimum),
                .first_maximum = transformed_coordinate(
                    region.first_axis, region.first_axis.maximum),
                .second_minimum = transformed_coordinate(
                    region.second_axis, region.second_axis.minimum),
                .second_maximum = transformed_coordinate(
                    region.second_axis, region.second_axis.maximum),
            };
            for (std::size_t cell_index = 0U;
                 cell_index < region.cells.size();
                 ++cell_index) {
                const auto& cell = region.cells[cell_index];
                const std::size_t first_begin = bin_index(
                    cell.first_coordinate_minimum,
                    index.first_minimum,
                    index.first_maximum);
                const std::size_t first_end = bin_index(
                    cell.first_coordinate_maximum,
                    index.first_minimum,
                    index.first_maximum);
                const std::size_t second_begin = bin_index(
                    cell.second_coordinate_minimum,
                    index.second_minimum,
                    index.second_maximum);
                const std::size_t second_end = bin_index(
                    cell.second_coordinate_maximum,
                    index.second_minimum,
                    index.second_maximum);
                for (std::size_t first = first_begin;
                     first <= first_end;
                     ++first) {
                    for (std::size_t second = second_begin;
                         second <= second_end;
                         ++second) {
                        index.bins[first * bins_per_axis + second]
                            .push_back(cell_index);
                    }
                }
            }
            indices.push_back(std::move(index));
        }
    }

    static std::size_t bin_index(
        const double coordinate,
        const double minimum,
        const double maximum) noexcept {
        const double fraction = std::clamp(
            (coordinate - minimum) / (maximum - minimum), 0.0, 1.0);
        return std::min(
            static_cast<std::size_t>(
                fraction * static_cast<double>(bins_per_axis)),
            bins_per_axis - 1U);
    }

    static bool transform_query(
        const PropertyPackageAxis& axis,
        const double value,
        double& coordinate) noexcept {
        if (!std::isfinite(value)) {
            return false;
        }
        if (axis.transform ==
            PropertyCoordinateTransform::natural_logarithm) {
            if (!(value > 0.0)) {
                return false;
            }
            coordinate = std::log(value);
        } else {
            coordinate = value;
        }
        return std::isfinite(coordinate);
    }

    static void set_property(
        PropertyResult& state,
        const PropertyQuantity quantity,
        const double value) noexcept {
        switch (quantity) {
        case PropertyQuantity::pressure:
            state.pressure_pa = value;
            break;
        case PropertyQuantity::temperature:
            state.temperature_k = value;
            break;
        case PropertyQuantity::density:
            state.density_kg_m3 = value;
            break;
        case PropertyQuantity::specific_volume:
            state.specific_volume_m3_kg = value;
            break;
        case PropertyQuantity::specific_enthalpy:
            state.specific_enthalpy_j_kg = value;
            break;
        case PropertyQuantity::specific_entropy:
            state.specific_entropy_j_kg_k = value;
            break;
        case PropertyQuantity::specific_internal_energy:
            state.specific_internal_energy_j_kg = value;
            break;
        case PropertyQuantity::specific_heat_cp:
            state.specific_heat_cp_j_kg_k = value;
            break;
        case PropertyQuantity::speed_of_sound:
            state.speed_of_sound_m_s = value;
            break;
        case PropertyQuantity::dynamic_viscosity:
            state.dynamic_viscosity_pa_s = value;
            break;
        case PropertyQuantity::thermal_conductivity:
            state.thermal_conductivity_w_m_k = value;
            break;
        case PropertyQuantity::prandtl_number:
            state.prandtl_number = value;
            break;
        case PropertyQuantity::region:
            break;
        }
    }

    struct PolynomialValueAndPartials {
        double value{};
        double derivative_u{};
        double derivative_v{};
    };

    static PolynomialValueAndPartials evaluate_coefficients(
        const PropertyInterpolationFamily family,
        const std::span<const double> coefficients,
        const double u,
        const double v) noexcept {
        if (family ==
            PropertyInterpolationFamily::tensor_product_linear) {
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

    PropertyPackageEvaluation evaluate(
        const PropertyInputPair input_pair,
        const double first_value,
        const double second_value,
        const PropertyEvaluationRequest request,
        PropertyResult* derivative_wrt_first_input = nullptr,
        PropertyResult* derivative_wrt_second_input = nullptr) const noexcept {
        if ((request.quantities & ~all_property_quantities) != 0U ||
            property_quantity_is_requested(
                request.quantities, PropertyQuantity::region)) {
            return {
                .status =
                    PropertyPackageEvaluationStatus::unsupported_quantity};
        }
        const auto input_quantities = expected_axis_quantities(input_pair);
        const PropertyQuantityMask input_mask =
            property_quantity_bit(input_quantities[0U]) |
            property_quantity_bit(input_quantities[1U]);
        bool found_input_pair = false;
        bool found_quantity_capable_region = false;
        for (const RegionIndex& index : indices) {
            const auto& region = package.regions[index.region_index];
            if (region.input_pair != input_pair) {
                continue;
            }
            found_input_pair = true;
            const PropertyQuantityMask available =
                region.fulfilled_quantities | input_mask;
            if ((request.quantities & ~available) != 0U) {
                continue;
            }
            if (derivative_wrt_first_input != nullptr &&
                derivative_wrt_second_input != nullptr) {
                const PropertyQuantityMask gradient_available =
                    region.gradient_certified_quantities | input_mask;
                if ((request.quantities & ~gradient_available) != 0U) {
                    continue;
                }
            }
            found_quantity_capable_region = true;
            double first_coordinate = 0.0;
            double second_coordinate = 0.0;
            if (!transform_query(
                    region.first_axis, first_value, first_coordinate) ||
                !transform_query(
                    region.second_axis, second_value, second_coordinate) ||
                first_coordinate < index.first_minimum ||
                first_coordinate > index.first_maximum ||
                second_coordinate < index.second_minimum ||
                second_coordinate > index.second_maximum) {
                continue;
            }
            const std::size_t bin = bin_index(
                    first_coordinate,
                    index.first_minimum,
                    index.first_maximum) *
                    bins_per_axis +
                bin_index(
                    second_coordinate,
                    index.second_minimum,
                    index.second_maximum);
            const PropertyPackageCell* selected = nullptr;
            for (const std::size_t cell_index : index.bins[bin]) {
                const auto& cell = region.cells[cell_index];
                if (first_coordinate < cell.first_coordinate_minimum ||
                    first_coordinate > cell.first_coordinate_maximum ||
                    second_coordinate < cell.second_coordinate_minimum ||
                    second_coordinate > cell.second_coordinate_maximum) {
                    continue;
                }
                if (selected == nullptr ||
                    cell.refinement_level > selected->refinement_level) {
                    selected = &cell;
                }
            }
            if (selected == nullptr) {
                continue;
            }
            const double u =
                (first_coordinate - selected->first_coordinate_minimum) /
                (selected->first_coordinate_maximum -
                 selected->first_coordinate_minimum);
            const double v =
                (second_coordinate - selected->second_coordinate_minimum) /
                (selected->second_coordinate_maximum -
                 selected->second_coordinate_minimum);
            RequestedPropertyResult result{
                .fulfilled_quantities = request.quantities,
            };
            set_property(result.state, input_quantities[0U], first_value);
            set_property(result.state, input_quantities[1U], second_value);
            if (derivative_wrt_first_input != nullptr &&
                derivative_wrt_second_input != nullptr) {
                *derivative_wrt_first_input = {};
                *derivative_wrt_second_input = {};
                if (property_quantity_is_requested(
                        request.quantities, input_quantities[0U])) {
                    set_property(
                        *derivative_wrt_first_input,
                        input_quantities[0U],
                        1.0);
                }
                if (property_quantity_is_requested(
                        request.quantities, input_quantities[1U])) {
                    set_property(
                        *derivative_wrt_second_input,
                        input_quantities[1U],
                        1.0);
                }
            }
            const std::size_t coefficient_stride =
                property_interpolation_coefficients_per_quantity(
                    region.interpolation);
            const double first_derivative_scale =
                (region.first_axis.transform ==
                         PropertyCoordinateTransform::natural_logarithm
                     ? 1.0 / first_value
                     : 1.0) /
                (selected->first_coordinate_maximum -
                 selected->first_coordinate_minimum);
            const double second_derivative_scale =
                (region.second_axis.transform ==
                         PropertyCoordinateTransform::natural_logarithm
                     ? 1.0 / second_value
                     : 1.0) /
                (selected->second_coordinate_maximum -
                 selected->second_coordinate_minimum);
            std::size_t quantity_index = 0U;
            for (unsigned int raw_quantity = 0U;
                 raw_quantity <=
                    static_cast<unsigned int>(PropertyQuantity::region);
                 ++raw_quantity) {
                const auto quantity =
                    static_cast<PropertyQuantity>(raw_quantity);
                if (!property_quantity_is_requested(
                        region.fulfilled_quantities, quantity)) {
                    continue;
                }
                if (!property_quantity_is_requested(
                        request.quantities, quantity)) {
                    ++quantity_index;
                    continue;
                }
                const std::span coefficients(
                    selected->coefficients.data() +
                        quantity_index * coefficient_stride,
                    coefficient_stride);
                const PolynomialValueAndPartials polynomial =
                    evaluate_coefficients(
                        region.interpolation, coefficients, u, v);
                set_property(
                    result.state,
                    quantity,
                    polynomial.value);
                if (derivative_wrt_first_input != nullptr &&
                    derivative_wrt_second_input != nullptr) {
                    set_property(
                        *derivative_wrt_first_input,
                        quantity,
                        polynomial.derivative_u * first_derivative_scale);
                    set_property(
                        *derivative_wrt_second_input,
                        quantity,
                        polynomial.derivative_v * second_derivative_scale);
                }
                ++quantity_index;
            }
            return {
                .status = PropertyPackageEvaluationStatus::evaluated,
                .result = result,
                .region_id = region.id,
                .refinement_level = selected->refinement_level,
                .maximum_normalized_error =
                    selected->maximum_normalized_error,
            };
        }
        if (!found_input_pair) {
            return {
                .status = PropertyPackageEvaluationStatus::
                    unsupported_input_pair};
        }
        if (!found_quantity_capable_region) {
            return {
                .status =
                    PropertyPackageEvaluationStatus::unsupported_quantity};
        }
        return {
            .status =
                PropertyPackageEvaluationStatus::high_fidelity_required};
    }

    CompiledPropertyPackage package;
    std::vector<RegionIndex> indices;
};

PropertyPackageEvaluator::PropertyPackageEvaluator(
    CompiledPropertyPackage package)
    : implementation_(
          std::make_unique<Implementation>(std::move(package))) {}

PropertyPackageEvaluator::~PropertyPackageEvaluator() = default;
PropertyPackageEvaluator::PropertyPackageEvaluator(
    PropertyPackageEvaluator&&) noexcept = default;
PropertyPackageEvaluator& PropertyPackageEvaluator::operator=(
    PropertyPackageEvaluator&&) noexcept = default;

const CompiledPropertyPackage& PropertyPackageEvaluator::package()
    const noexcept {
    return implementation_->package;
}

PropertyPackageEvaluation PropertyPackageEvaluator::evaluate(
    const PressureTemperaturePoint point,
    const PropertyEvaluationRequest request) const noexcept {
    return implementation_->evaluate(
        PropertyInputPair::pressure_temperature,
        point.pressure_pa,
        point.temperature_k,
        request);
}

PropertyPackageGradientEvaluation
PropertyPackageEvaluator::evaluate_with_gradients(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const noexcept {
    PropertyPackageGradientEvaluation result;
    result.evaluation = implementation_->evaluate(
        PropertyInputPair::pressure_specific_enthalpy,
        point.pressure_pa,
        point.specific_enthalpy_j_kg,
        request,
        &result.derivative_wrt_first_input,
        &result.derivative_wrt_second_input);
    return result;
}

PropertyPackageEvaluation PropertyPackageEvaluator::evaluate(
    const PressureEnthalpyPoint point,
    const PropertyEvaluationRequest request) const noexcept {
    return implementation_->evaluate(
        PropertyInputPair::pressure_specific_enthalpy,
        point.pressure_pa,
        point.specific_enthalpy_j_kg,
        request);
}

PropertyPackageEvaluation PropertyPackageEvaluator::evaluate(
    const PressureEntropyPoint point,
    const PropertyEvaluationRequest request) const noexcept {
    return implementation_->evaluate(
        PropertyInputPair::pressure_specific_entropy,
        point.pressure_pa,
        point.specific_entropy_j_kg_k,
        request);
}

PropertyPackageGradientEvaluation
PropertyPackageEvaluator::evaluate_with_gradients(
    const PressureEntropyPoint point,
    const PropertyEvaluationRequest request) const noexcept {
    PropertyPackageGradientEvaluation result;
    result.evaluation = implementation_->evaluate(
        PropertyInputPair::pressure_specific_entropy,
        point.pressure_pa,
        point.specific_entropy_j_kg_k,
        request,
        &result.derivative_wrt_first_input,
        &result.derivative_wrt_second_input);
    return result;
}

}  // namespace pts::thermo
