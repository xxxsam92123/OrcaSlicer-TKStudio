#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace Slic3r {

class DynamicPrintConfig;

// Only values stated by a config source, before defaults, padding or projection.
// The vectors are indexed by logical filament, not extruder variant.
class OverhangFanSource
{
public:
    static constexpr const char* legacy_speed = "overhang_fan_speed";
    static constexpr const char* legacy_threshold = "overhang_fan_threshold";
    static constexpr std::array<const char*, 4> legacy_bands {
        "overhang_fan_speed_1_4", "overhang_fan_speed_2_4", "overhang_fan_speed_3_4", "overhang_fan_speed_4_4"
    };
    static constexpr std::array<const char*, 5> bands {
        "overhang_fan_speed_1_5", "overhang_fan_speed_2_5", "overhang_fan_speed_3_5", "overhang_fan_speed_4_5", "overhang_fan_speed_5_5"
    };

    using Slots = std::vector<std::optional<int>>;

    static OverhangFanSource read(const DynamicPrintConfig& sparse);
    // Archive loads must call this with the decoded project, not a prefilled destination.
    static void materialize_project(DynamicPrintConfig& sparse);
    void overlay(const OverhangFanSource& source);
    bool empty() const;
    void materialize(DynamicPrintConfig& config, std::size_t filament_count = 0) const;
    void preserve_explicit_bands(const DynamicPrintConfig& config, DynamicPrintConfig& diff) const;

private:
    static constexpr std::size_t band_offset = 2 + legacy_bands.size();
    using Options = std::array<Slots, band_offset + bands.size()>;
    Options m_values;
    // Only the final source layer owns these prefixes; inherited values do not.
    std::array<std::size_t, bands.size()> m_own_band_sizes {};
};

} // namespace Slic3r
