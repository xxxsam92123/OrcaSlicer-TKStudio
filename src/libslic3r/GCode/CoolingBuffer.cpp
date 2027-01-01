#include "../GCode.hpp"
#include "../LocalesUtils.hpp"
#include "libslic3r/Extruder.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/Circle.hpp"
#include "CoolingBuffer.hpp"
#include "GCodeProcessor.hpp"
#include "libslic3r/Machine.hpp"
#include <algorithm>
#include <array>
#include <boost/algorithm/string/predicate.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <boost/log/trivial.hpp>
#include <cstddef>
#include <cstdlib>
#include <cmath>
#include <charconv>
#include <cstring>
#include <cstdio>
#include <iostream>
#include <initializer_list>
#include <memory>
#include <float.h>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <vector>
#include <utility>

#if 0
    #define DEBUG
    #define _DEBUG
    #undef NDEBUG
#endif

#include <assert.h>
#include "libslic3r/Config.hpp"
#include "libslic3r/GCodeWriter.hpp"
#include "libslic3r/PrintConfig.hpp"

#include <tbb/enumerable_thread_specific.h>

namespace Slic3r {

struct CoolingBuffer::LayerTimers
{
    explicit LayerTimers(const Machine machine)
        : timers([machine] {
            auto timer = std::make_unique<GCodeProcessor>();
            timer->skip_masses();
            timer->set_machine(machine);
            return timer;
        })
    {}
    tbb::enumerable_thread_specific<std::unique_ptr<GCodeProcessor>> timers;
};

CoolingBuffer::CoolingBuffer(GCode &gcodegen) : m_config(gcodegen.config()), m_gcodegen(gcodegen), m_toolchange_prefix(gcodegen.writer().toolchange_prefix()), m_current_extruder(0), m_current_nozzle(0),
    m_layer_timers(std::make_unique<LayerTimers>(Machine::from_bambu_flag(gcodegen.writer().is_bbl_printers()))),
    m_layer_timer_config(gcodegen.config())
{
    m_layer_timer_config.machine_load_filament_time.value   = 0.;
    m_layer_timer_config.machine_unload_filament_time.value = 0.;
    m_layer_timer_config.machine_tool_change_time.value     = 0.;
    this->reset(gcodegen.writer().get_position());

    const std::vector<Extruder> &extruders = gcodegen.writer().extruders();
    m_extruder_ids.reserve(extruders.size());
    for (const Extruder &ex : extruders) {
        m_num_extruders = std::max(ex.id() + 1, m_num_extruders);
        m_extruder_ids.emplace_back(ex.id());
    }

}

CoolingBuffer::~CoolingBuffer() = default;

void CoolingBuffer::reset(const Vec3d &position)
{
    m_belt_band_active = false;
    m_relative_e_distances = m_config.use_relative_e_distances.value;
    m_absolute_e = 0.;
    // BBS: add I and J axis to store center of arc
    m_current_pos.assign(7, 0.f);
    m_current_pos[0] = float(position.x());
    m_current_pos[1] = float(position.y());
    m_current_pos[2] = float(position.z());
    m_current_pos[4] = float(m_config.travel_speed.get_at(m_current_nozzle));
    m_fan_speed = -1;
    m_additional_fan_speed = -1;
    m_current_fan_speed = -1;
}

struct CoolingLine
{
    enum Type {
        TYPE_SET_TOOL           = 1 << 0,
        TYPE_EXTRUDE_END        = 1 << 1,
        TYPE_OVERHANG_FAN_START = 1 << 2,
        TYPE_OVERHANG_FAN_END   = 1 << 3,
        TYPE_G0                 = 1 << 4,
        TYPE_G1                 = 1 << 5,
        TYPE_ADJUSTABLE         = 1 << 6,
        TYPE_EXTERNAL_PERIMETER = 1 << 7,
        // The line sets a feedrate.
        TYPE_HAS_F              = 1 << 8,
        TYPE_WIPE               = 1 << 9,
        TYPE_G4                 = 1 << 10,
        TYPE_G92                = 1 << 11,
        //BBS: add G2 G3 type
        TYPE_G2                 = 1 << 12,
        TYPE_G3                 = 1 << 13,
        TYPE_FORCE_RESUME_FAN   = 1 << 14,
        TYPE_SUPPORT_INTERFACE_FAN_START     = 1 << 15,
        TYPE_SUPPORT_INTERFACE_FAN_END       = 1 << 16,
        // ORCA: Add support for separate internal bridge fan speed control
        TYPE_INTERNAL_BRIDGE_FAN_START = 1 << 17,
        TYPE_INTERNAL_BRIDGE_FAN_END   = 1 << 18,
        // ORCA: Add support for ironing fan speed control
        TYPE_IRONING_FAN_START         = 1 << 19,
        TYPE_IRONING_FAN_END           = 1 << 20,
        // Belt printers: extrusions within the first-layer band above the belt.
        TYPE_BELT_BAND_START           = 1 << 21,
        TYPE_BELT_BAND_END             = 1 << 22,
        // ORCA: separate external bridge fan speed.
        TYPE_EXTERNAL_BRIDGE_FAN_START = 1 << 23,
        TYPE_EXTERNAL_BRIDGE_FAN_END   = 1 << 24,
        // ORCA: motion-local external bridge seam fan. The generator appends the reserved
        // `;_EXTERNAL_BRIDGE_SEAM_FAN` suffix to the depositing move that forms the seam against an
        // external bridge; the token opens no region and takes the fan for that move only.
        TYPE_EXTERNAL_BRIDGE_SEAM_FAN    = 1 << 25,
        // The line carries the suffix, so its text has to lose it whether the seam is in force or not.
        TYPE_EXTERNAL_BRIDGE_SEAM_STRIP  = 1 << 26,
        // A stand-in for a marked move that was folded into a speed owner and has no line of its own.
        TYPE_EXTERNAL_BRIDGE_SEAM_ANCHOR = 1 << 27,
        // A G1/G2/G3 that deposits material, or the speed owner of a block of deposits. Used to place
        // the motion-local fan boundaries; it does not change how the line itself is emitted.
        TYPE_DEPOSIT                     = 1 << 28,
        TYPE_WALL_FAN_START              = 1 << 29,
        TYPE_WALL_FAN_END                = 1 << 30,
    };

    CoolingLine(unsigned int type, size_t  line_start, size_t  line_end) :
        type(type), line_start(line_start), line_end(line_end),
        length(0.f), feedrate(0.f), time(0.f), time_max(0.f), slowdown(false) {}

    bool adjustable(bool slowdown_external_perimeters) const {
        return (this->type & TYPE_ADJUSTABLE) &&
               (! (this->type & TYPE_EXTERNAL_PERIMETER) || slowdown_external_perimeters) &&
               this->time < this->time_max;
    }

    bool adjustable() const {
        return (this->type & TYPE_ADJUSTABLE) && this->time < this->time_max;
    }

    size_t  type;
    // 0 for a plain bridge request, 1..4 for a legacy bridge tier, or 1..5 for a wall tier.
    unsigned int overhang_tier = 0;
    // Logical filament parsed once, shared by the timing and fan-emission passes.
    unsigned int extruder_id = 0;
    // Unlike TYPE_DEPOSIT, excludes speed owners and E-only recovery moves.
    bool deposits_material = false;
    // Start of this line at the G-code snippet.
    size_t  line_start;
    // End of this line at the G-code snippet.
    size_t  line_end;
    // XY Euclidian length of this segment.
    float   length;
    // Current feedrate, possibly adjusted.
    float   feedrate;
    // Current duration of this segment.
    float   time;
    // Maximum duration of this segment.
    float   time_max;
    // If marked with the "slowdown" flag, the line has been slowed down.
    bool    slowdown;
};

// ORCA: the reserved motion-local annotation the G-code generator appends to a seam deposit. It is the
// only thing the cooling buffer removes from such a line; every other comment stays as it was.
static constexpr const char EXTERNAL_BRIDGE_SEAM_FAN_TOKEN[]      = ";_EXTERNAL_BRIDGE_SEAM_FAN";
static constexpr size_t       EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN  = sizeof(EXTERNAL_BRIDGE_SEAM_FAN_TOKEN) - 1;
// The two ASCII line endings and the two separators the generator may put in front of the annotation;
// spelled numerically to keep the text plain.
static constexpr char         CS_SEAM_NEWLINE                     = 10;
static constexpr char         CS_SEAM_CARRIAGE_RETURN             = 13;
static constexpr char         CS_SEAM_SPACE                       = 32;
static constexpr char         CS_SEAM_TAB                         = 9;

// ORCA: the reserved suffix at the very end of `begin..end`, ignoring the line ending that follows it.
// Returns the start of the token, or nullptr when the range does not end with exactly that suffix.
static const char *external_bridge_seam_token(const char *begin, const char *end)
{
    if (end > begin && end[-1] == CS_SEAM_NEWLINE)
        -- end;
    if (end > begin && end[-1] == CS_SEAM_CARRIAGE_RETURN)
        -- end;
    return size_t(end - begin) >= EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN &&
           std::memcmp(end - EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN, EXTERNAL_BRIDGE_SEAM_FAN_TOKEN,
                       EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN) == 0 ?
        end - EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN : nullptr;
}

// ORCA: what has to disappear for a marked line to read like the same line without the annotation: the
// suffix and the single separator the generator wrote in front of it. Nothing else changes, so a line
// that only carried the annotation ends exactly where it did, with no trailing blank left behind.
static const char *external_bridge_seam_removal_begin(const char *begin, const char *token)
{
    return token > begin && (token[-1] == CS_SEAM_SPACE || token[-1] == CS_SEAM_TAB) ? token - 1 : token;
}

// ORCA: remove the annotation and its separator from a whole line, keeping everything else byte for byte,
// the line ending included.
static void strip_external_bridge_seam_token(std::string &line)
{
    const char *token = external_bridge_seam_token(line.data(), line.data() + line.size());
    if (token == nullptr)
        return;
    const char *removal = external_bridge_seam_removal_begin(line.data(), token);
    line.erase(size_t(removal - line.data()), size_t(token - removal) + EXTERNAL_BRIDGE_SEAM_FAN_TOKEN_LEN);
}

// ORCA: the command kinds that end a motion-local seam run. A deposit is a boundary because the fan has
// to be resolved before it prints; the markers are boundaries because each one re-resolves the fan for
// what follows it. Travels, waits, G92 and pure E moves are not boundaries: the speed they run at does
// not matter, so they neither end the run nor cause a command. `;_EXTRUDE_END` is not one either: it
// changes nothing about the fan, so the run may still be open when the next block starts.
static constexpr size_t external_bridge_seam_boundary_mask()
{
    return CoolingLine::TYPE_SET_TOOL |
           CoolingLine::TYPE_OVERHANG_FAN_START | CoolingLine::TYPE_OVERHANG_FAN_END |
           CoolingLine::TYPE_FORCE_RESUME_FAN |
           CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START | CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_END |
           CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START | CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_END |
           CoolingLine::TYPE_IRONING_FAN_START | CoolingLine::TYPE_IRONING_FAN_END |
           CoolingLine::TYPE_BELT_BAND_START | CoolingLine::TYPE_BELT_BAND_END |
           CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START | CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_END |
           CoolingLine::TYPE_DEPOSIT;
}

// Calculate the required per extruder time stretches.
struct PerExtruderAdjustments
{
    // Calculate the total elapsed time per this extruder, adjusted for the slowdown.
    float elapsed_time_total() const {
        float time_total = 0.f;
        for (const CoolingLine &line : lines)
            time_total += line.time;
        return time_total;
    }
    // Calculate the total elapsed time when slowing down
    // to the minimum extrusion feed rate defined for the current material.
    float maximum_time_after_slowdown(bool slowdown_external_perimeters) const {
        float time_total = 0.f;
        for (const CoolingLine &line : lines)
            if (line.adjustable(slowdown_external_perimeters)) {
                if (line.time_max == FLT_MAX)
                    return FLT_MAX;
                else
                    time_total += line.time_max;
            } else
                time_total += line.time;
        return time_total;
    }
    // Calculate the adjustable part of the total time.
    float adjustable_time(bool slowdown_external_perimeters) const {
        float time_total = 0.f;
        for (const CoolingLine &line : lines)
            if (line.adjustable(slowdown_external_perimeters))
                time_total += line.time;
        return time_total;
    }
    // Calculate the non-adjustable part of the total time.
    float non_adjustable_time(bool slowdown_external_perimeters) const {
        float time_total = 0.f;
        for (const CoolingLine &line : lines)
            if (! line.adjustable(slowdown_external_perimeters))
                time_total += line.time;
        return time_total;
    }
    // Slow down the adjustable extrusions to the minimum feedrate allowed for the current extruder material.
    // Used by both proportional and non-proportional slow down.
    float slowdown_to_minimum_feedrate(bool slowdown_external_perimeters) {
        float time_total = 0.f;
        for (CoolingLine &line : lines) {
            if (line.adjustable(slowdown_external_perimeters)) {
                assert(line.time_max >= 0.f && line.time_max < FLT_MAX);
                line.slowdown = true;
                line.time     = line.time_max;
                if (line.time > 0.f)
                    line.feedrate = line.length / line.time;
            }
            time_total += line.time;
        }
        this->time_total = time_total;
        return time_total;
    }
    // Slow down each adjustable G-code line proportionally by a factor.
    // Used by the proportional slow down.
    float slow_down_proportional(float factor, bool slowdown_external_perimeters) {
        assert(factor >= 1.f);
        float time_total = 0.f;
        for (CoolingLine &line : lines) {
            if (line.adjustable(slowdown_external_perimeters)) {
                line.slowdown = true;
                line.time     = std::min(line.time_max, line.time * factor);
                if (line.time > 0.f)
                    line.feedrate = line.length / line.time;
            }
            time_total += line.time;
        }
        this->time_total = time_total;
        return time_total;
    }

    // Sort the lines, adjustable first, higher feedrate first.
    // Used by non-proportional slow down.
    void sort_lines_by_decreasing_feedrate() {
        std::sort(lines.begin(), lines.end(), [](const CoolingLine &l1, const CoolingLine &l2) {
            bool adj1 = l1.adjustable();
            bool adj2 = l2.adjustable();
            return (adj1 == adj2) ? l1.feedrate > l2.feedrate : adj1;
        });
        for (n_lines_adjustable = 0;
            n_lines_adjustable < lines.size() && this->lines[n_lines_adjustable].adjustable();
            ++ n_lines_adjustable);
        time_non_adjustable = 0.f;
        for (size_t i = n_lines_adjustable; i < lines.size(); ++ i)
            time_non_adjustable += lines[i].time;
    }

    // Calculate the maximum time stretch when slowing down to min_feedrate.
    // Slowdown to min_feedrate shall be allowed for this extruder's material.
    // Used by non-proportional slow down.
    float time_stretch_when_slowing_down_to_feedrate(float min_feedrate) const {
        float time_stretch = 0.f;
        assert(this->slow_down_min_speed < min_feedrate + EPSILON);
        for (size_t i = 0; i < n_lines_adjustable; ++ i) {
            const CoolingLine &line = lines[i];
            if (line.feedrate > min_feedrate)
                time_stretch += line.time * (line.feedrate / min_feedrate - 1.f);
        }
        return time_stretch;
    }

    // Slow down all adjustable lines down to min_feedrate.
    // Slowdown to min_feedrate shall be allowed for this extruder's material.
    // Used by non-proportional slow down.
    void slow_down_to_feedrate(float min_feedrate) {
        assert(this->slow_down_min_speed < min_feedrate + EPSILON);
        float time_total = 0.f;
        for (size_t i = 0; i < n_lines_adjustable; ++ i) {
            CoolingLine &line = lines[i];
            if (line.feedrate > min_feedrate) {
                line.time *= std::max(1.f, line.feedrate / min_feedrate);
                line.feedrate = min_feedrate;
                line.slowdown = true;
            }
            time_total += line.time;
        }
        this->time_total = time_total;
    }

    // Extruder, for which the G-code will be adjusted.
    unsigned int                extruder_id         = 0;
    // Is the cooling slow down logic enabled for this extruder's material?
    bool                        cooling_slow_down_enabled = false;
    // Slow down the print down to slow_down_min_speed if the total layer time is below slow_down_layer_time.
    float                       slow_down_layer_time = 0.f;
    // Minimum print speed allowed for this extruder.
    float                       slow_down_min_speed     = 0.f;
    
    bool                        dont_slow_down_outer_wall = false;


    // Parsed lines.
    std::vector<CoolingLine>    lines;
    // The following two values are set by sort_lines_by_decreasing_feedrate():
    // Number of adjustable lines, at the start of lines.
    size_t                      n_lines_adjustable  = 0;
    // Non-adjustable time of lines starting with n_lines_adjustable.
    float                       time_non_adjustable = 0;
    // Current total time for this extruder.
    float                       time_total          = 0;
    // Maximum time for this extruder, when the maximum slow down is applied.
    float                       time_maximum        = 0;

    // Temporaries for processing the slow down. Both thresholds go from 0 to n_lines_adjustable.
    size_t                      idx_line_begin      = 0;
    size_t                      idx_line_end        = 0;
};

// A layer on its way through the steps of the CoolingBuffer.
struct CoolingLayer
{
    std::string                         gcode;
    size_t                              layer_id { 0 };
    std::vector<PerExtruderAdjustments> per_extruder_adjustments;
    // Where the layer's timed part starts in its G-code, and the G-code that sets the timer up for it. The whole layer is
    // timed, unless a filament change comes before its first extrusion: then it is timed from that extrusion.
    size_t                              timed_from { std::string::npos };
    std::string                         timer_setup;
    // Total time of the layer after the slowdown.
    float                               time { 0.f };
};

// Calculate a new feedrate when slowing down by time_stretch for segments faster than min_feedrate.
// Used by non-proportional slow down.
float new_feedrate_to_reach_time_stretch(
    std::vector<PerExtruderAdjustments*>::const_iterator it_begin, std::vector<PerExtruderAdjustments*>::const_iterator it_end,
    float min_feedrate, float time_stretch, size_t max_iter = 20)
{
	float new_feedrate = min_feedrate;
    for (size_t iter = 0; iter < max_iter; ++ iter) {
        double nomin = 0;
        double denom = time_stretch;
        for (auto it = it_begin; it != it_end; ++ it) {
			assert((*it)->slow_down_min_speed < min_feedrate + EPSILON);
			for (size_t i = 0; i < (*it)->n_lines_adjustable; ++i) {
				const CoolingLine &line = (*it)->lines[i];
                if (line.feedrate > min_feedrate) {
                    nomin += (double)line.time * (double)line.feedrate;
                    denom += (double)line.time;
                }
            }
        }
        assert(denom > 0);
        if (denom < 0)
            return min_feedrate;
        new_feedrate = (float)(nomin / denom);
        assert(new_feedrate > min_feedrate - EPSILON);
        if (new_feedrate < min_feedrate + EPSILON)
            goto finished;
        for (auto it = it_begin; it != it_end; ++ it)
			for (size_t i = 0; i < (*it)->n_lines_adjustable; ++i) {
				const CoolingLine &line = (*it)->lines[i];
                if (line.feedrate > min_feedrate && line.feedrate < new_feedrate)
                    // Some of the line segments taken into account in the calculation of nomin / denom are now slower than new_feedrate,
                    // which makes the new_feedrate lower than it should be.
                    // Re-run the calculation with a new min_feedrate limit, so that the segments with current feedrate lower than new_feedrate
                    // are not taken into account.
                    goto not_finished_yet;
            }
        goto finished;
not_finished_yet:
        min_feedrate = new_feedrate;
    }
    // Failed to find the new feedrate for the time_stretch.

finished:
    // Test whether the time_stretch was achieved.
#ifndef NDEBUG
    {
        float time_stretch_final = 0.f;
        for (auto it = it_begin; it != it_end; ++ it)
            time_stretch_final += (*it)->time_stretch_when_slowing_down_to_feedrate(new_feedrate);
        assert(std::abs(time_stretch - time_stretch_final) < EPSILON);
    }
#endif /* NDEBUG */

	return new_feedrate;
}

static bool outer_wall_slowed_into_range(const PerExtruderAdjustments &adj, float min_speed, float max_speed)
{
    return std::any_of(adj.lines.begin(), adj.lines.end(), [min_speed, max_speed](const CoolingLine &line) {
        return line.slowdown && (line.type & CoolingLine::TYPE_EXTERNAL_PERIMETER) && line.feedrate > min_speed + EPSILON &&
               line.feedrate < max_speed - EPSILON;
    });
}

// Fixes the outer walls printed at or above max_speed at speed, for the extruders whose walls the slowdown brought into the range.
static void hold_outer_walls(std::vector<PerExtruderAdjustments>       &unslowed,
                             const std::vector<PerExtruderAdjustments> &slowed,
                             float                                      min_speed,
                             float                                      max_speed,
                             float                                      speed)
{
    for (size_t i = 0; i < unslowed.size(); ++i)
        if (outer_wall_slowed_into_range(slowed[i], min_speed, max_speed))
            for (CoolingLine &line : unslowed[i].lines)
                if ((line.type & CoolingLine::TYPE_ADJUSTABLE) && (line.type & CoolingLine::TYPE_EXTERNAL_PERIMETER) &&
                    line.feedrate > max_speed - EPSILON) {
                    line.type &= ~size_t(CoolingLine::TYPE_ADJUSTABLE);
                    line.feedrate = speed;
                    line.time     = line.length / speed;
                    line.slowdown = true;
                }
}

// The longest minimum layer time among the filaments whose layer may slow down.
static float longest_minimum_layer_time(const std::vector<PerExtruderAdjustments> &per_extruder_adjustments)
{
    float longest = 0.f;
    for (const PerExtruderAdjustments &adj : per_extruder_adjustments)
        if (adj.cooling_slow_down_enabled && ! adj.lines.empty())
            longest = std::max(longest, adj.slow_down_layer_time);
    return longest;
}

std::shared_ptr<CoolingLayer> CoolingBuffer::read_layer(std::string &&gcode, size_t layer_id, bool flush)
{
    // Cache the input G-code.
    if (m_gcode.empty())
        m_gcode = std::move(gcode);
    else
        m_gcode += gcode;
    if (! flush)
        return {};

    // This is either an object layer or the very last print layer. Calculate cool down over the collected support layers
    // and one object layer.
    auto layer      = std::make_shared<CoolingLayer>();
    layer->gcode    = std::move(m_gcode);
    layer->layer_id = layer_id;
    m_gcode.clear();
    this->parse_layer_gcode(*layer, m_current_pos);
    return layer;
}

void CoolingBuffer::slow_down_layer(CoolingLayer &layer)
{
    std::vector<PerExtruderAdjustments> &per_extruder_adjustments = layer.per_extruder_adjustments;
    const float ra_min          = float(m_config.min_resonance_avoidance_speed.value);
    const float ra_max          = float(m_config.max_resonance_avoidance_speed.value);
    const bool  avoid_resonance = m_config.resonance_avoidance.value && ra_min > 0.f;
    std::vector<PerExtruderAdjustments> unslowed;
    if (avoid_resonance)
        unslowed = per_extruder_adjustments;
    layer.time = this->slow_down_to_minimum_time(layer, per_extruder_adjustments);
    if (avoid_resonance && std::any_of(per_extruder_adjustments.begin(), per_extruder_adjustments.end(),
                                       [ra_min, ra_max](const PerExtruderAdjustments &adj) {
                                           return outer_wall_slowed_into_range(adj, ra_min, ra_max);
                                       })) {
        // ORCA: Hold those outer walls at the top of the resonance range and slow the rest of the layer more,
        // or at the bottom of the range when that cannot reach the layer time.
        std::vector<PerExtruderAdjustments> held = unslowed;
        hold_outer_walls(held, per_extruder_adjustments, ra_min, ra_max, ra_max);
        float held_time = this->slow_down_to_minimum_time(layer, held);
        // The slowdown accepts a layer up to 0.2% short of its target.
        if (held_time < 0.998f * std::min(layer.time, longest_minimum_layer_time(unslowed))) {
            held = std::move(unslowed);
            hold_outer_walls(held, per_extruder_adjustments, ra_min, ra_max, ra_min);
            held_time = this->slow_down_to_minimum_time(layer, held);
        }
        per_extruder_adjustments = std::move(held);
        layer.time               = held_time;
    }
}

std::string CoolingBuffer::write_layer(CoolingLayer &layer)
{
    return this->apply_layer_cooldown(layer.gcode, layer.layer_id, layer.time, layer.per_extruder_adjustments);
}

// The kind of a line that sets a limit the time estimate follows, such as "M204 P T" or "SET_VELOCITY_LIMIT ACCEL",
// from its command and parameter names; empty for any other line.
static std::string motion_setting_kind(const std::string &line)
{
    const size_t start = line.empty() || (line.front() != ' ' && line.front() != '\t') ? 0 : line.find_first_not_of(" \t");
    if (start >= line.size() || (line[start] != 'M' && line[start] != 'S'))
        return {};
    static constexpr std::array<std::string_view, 7> commands{ "M201", "M203", "M204", "M205", "M221", "M566", "SET_VELOCITY_LIMIT" };
    const size_t           end     = std::min(line.find(';'), line.size());
    const std::string_view command = std::string_view(line).substr(start, std::min(line.find_first_of(" \t", start), end) - start);
    if (std::find(commands.begin(), commands.end(), command) == commands.end())
        return {};
    std::vector<std::string_view> names;
    for (size_t word = start + command.size(); word < end;) {
        word = line.find_first_not_of(" \t", word);
        if (word >= end)
            break;
        const size_t word_end = std::min(line.find_first_of(" \t", word), end);
        const size_t equals   = line.find('=', word);
        names.emplace_back(std::string_view(line).substr(word, equals < word_end ? equals - word : 1));
        word = word_end;
    }
    std::sort(names.begin(), names.end());
    std::string kind(command);
    for (const std::string_view name : names)
        (kind += ' ') += name;
    return kind;
}

void CoolingBuffer::remember_motion_setting(const std::string &line)
{
    if (std::string kind = motion_setting_kind(line); ! kind.empty())
        m_motion_settings[std::move(kind)] = { m_motion_settings_count ++, line };
}

void CoolingBuffer::remember_motion_settings(const std::string &gcode)
{
    for (size_t begin = 0; begin < gcode.size();) {
        const size_t end      = std::min(gcode.find('\n', begin), gcode.size());
        const size_t line_end = end > begin && gcode[end - 1] == '\r' ? end - 1 : end;
        this->remember_motion_setting(gcode.substr(begin, line_end - begin));
        begin = end + 1;
    }
}

std::string CoolingBuffer::timer_setup(unsigned int extruder, const std::vector<float> &position) const
{
    std::string setup = "T" + std::to_string(extruder) + '\n';
    setup += m_relative_e_distances ? "M83\n" : "M82\n";
    std::vector<const std::pair<size_t, std::string> *> settings;
    for (const auto &[kind, setting] : m_motion_settings)
        settings.emplace_back(&setting);
    std::sort(settings.begin(), settings.end(), [](const auto *a, const auto *b) { return a->first < b->first; });
    for (const auto *setting : settings)
        (setup += setting->second) += '\n';
    return setup + "G92 X" + float_to_string_decimal_point(position[0]) + " Y" + float_to_string_decimal_point(position[1]) + " Z" +
           float_to_string_decimal_point(position[2]) + " E" +
           float_to_string_decimal_point(m_relative_e_distances ? 0. : position[3]) + '\n';
}

// Parse the logical filament, never the physical nozzle (H) of a Bambu change.
// Leave the original command untouched; the parsed ID is only cooling metadata.
static bool cooling_toolchange(std::string_view line, std::string_view prefix, unsigned int &filament)
{
    const auto parse_id = [&](std::string_view word) {
        const auto result = std::from_chars(word.data(), word.data() + word.size(), filament);
        return result.ec == std::errc{} && result.ptr == word.data() + word.size();
    };
    if (boost::starts_with(line, prefix)) {
        const size_t end = line.find_first_of(" \t\r;", prefix.size());
        return parse_id(line.substr(prefix.size(), end == std::string_view::npos ? end : end - prefix.size()));
    }
    if (!boost::starts_with(line, "M1020 ") && !boost::starts_with(line, "M1020\t"))
        return false;
    line.remove_prefix(6);
    bool found = false;
    while (!line.empty()) {
        const size_t start = line.find_first_not_of(" \t\r");
        if (start == std::string_view::npos || line[start] == ';')
            break;
        line.remove_prefix(start);
        const size_t end = line.find_first_of(" \t\r;");
        const std::string_view word = line.substr(0, end);
        if (word.front() == 'S') {
            if (found || !parse_id(word.substr(1)))
                return false;
            found = true;
        }
        if (end == std::string_view::npos)
            break;
        line.remove_prefix(end);
    }
    return found;
}

// Parse the layer G-code for the moves, which could be adjusted.
// Return the list of parsed lines, bucketed by an extruder.
void CoolingBuffer::parse_layer_gcode(CoolingLayer &layer, std::vector<float> &current_pos)
{
    const std::string                   &gcode                    = layer.gcode;
    std::vector<PerExtruderAdjustments> &per_extruder_adjustments = layer.per_extruder_adjustments;
    per_extruder_adjustments.resize(m_extruder_ids.size());
    std::vector<size_t>                 map_extruder_to_per_extruder_adjustment(m_num_extruders, 0);
    for (size_t i = 0; i < m_extruder_ids.size(); ++ i) {
        PerExtruderAdjustments &adj         = per_extruder_adjustments[i];
        unsigned int            extruder_id = m_extruder_ids[i];
        adj.extruder_id               = extruder_id;
        adj.cooling_slow_down_enabled = m_config.slow_down_for_layer_cooling.get_at(extruder_id);
        adj.slow_down_layer_time = float(m_config.slow_down_layer_time.get_at(extruder_id));
        adj.slow_down_min_speed           = float(m_config.slow_down_min_speed.get_at(extruder_id));
        // ORCA: To enable dont slow down external perimeters feature per filament (extruder)
        adj.dont_slow_down_outer_wall   = m_config.dont_slow_down_outer_wall.get_at(extruder_id);
        map_extruder_to_per_extruder_adjustment[extruder_id] = i;
    }

    unsigned int      current_extruder  = m_read_extruder;
    PerExtruderAdjustments *adjustment  = &per_extruder_adjustments[map_extruder_to_per_extruder_adjustment[current_extruder]];
    const char       *line_start = gcode.c_str();
    const char       *line_end   = line_start;
    // Index of an existing CoolingLine of the current adjustment, which holds the feedrate setting command
    // for a sequence of extrusion moves.
    size_t            active_speed_modifier = size_t(-1);
    // ORCA: whether the fan will still be on the motion-local seam when the next folded move prints.
    bool              seam_anchor_open = false;
    bool              wall_fan_region = false;
    bool              fan_resume_pending = false;

    // Orca: Whether we had our first extrusion in this layer.
    bool layer_had_extrusion = false;
    // ORCA: A filament change before the first extrusion leaves the time before that extrusion out of the layer time,
    // so the change cannot make a quick layer look long enough.
    bool        changed_filament  = false;
    std::string layer_start_setup = this->timer_setup(current_extruder, current_pos);

    // Kept between the lines to reuse their memory.
    std::string        sline;
    std::vector<float> new_pos;
    for (; *line_start != 0; line_start = line_end)
    {
        while (*line_end != '\n' && *line_end != 0)
            ++ line_end;
        // sline will not contain the trailing '\n'.
        sline.assign(line_start, line_end);
        // CoolingLine will contain the trailing '\n'.
        if (*line_end == '\n')
            ++ line_end;
        CoolingLine line(0, line_start - gcode.c_str(), line_end - gcode.c_str());
        this->remember_motion_setting(sline);
        if (boost::starts_with(sline, "G0 "))
            line.type = CoolingLine::TYPE_G0;
        else if (boost::starts_with(sline, "G1 "))
            line.type = CoolingLine::TYPE_G1;
        else if (boost::starts_with(sline, "G92 "))
            line.type = CoolingLine::TYPE_G92;
        else if (boost::starts_with(sline, "G2 "))
            line.type = CoolingLine::TYPE_G2;
        else if (boost::starts_with(sline, "G3 "))
            line.type = CoolingLine::TYPE_G3;
        if (line.type) {
            // G0, G1 or G92
            // Parse the G-code line.
            if (m_relative_e_distances)
                // Reset extruder accumulator before the copy, so a line without an E word does not repeat the last one.
                current_pos[3] = (line.type & CoolingLine::TYPE_G92) ? float(m_absolute_e) : 0.f;
            new_pos = current_pos;
            if (line.type & (CoolingLine::TYPE_G2 | CoolingLine::TYPE_G3)) {
                // I/J are move-local offsets, including an omitted (zero) offset.
                new_pos[5] = current_pos[0];
                new_pos[6] = current_pos[1];
            }
            const char *c = sline.data() + 3;
            for (;;) {
                // Skip whitespaces.
                for (; *c == ' ' || *c == '\t'; ++ c);
                if (*c == 0 || *c == ';')
                    break;

                //BBS: Parse the axis.
                size_t axis = (*c >= 'X' && *c <= 'Z') ? (*c - 'X') :
                              (*c == 'E') ? 3 : (*c == 'F') ? 4 :
                              (*c == 'I') ? 5 : (*c == 'J') ? 6 : size_t(-1);
                if (axis != size_t(-1)) {
                    ++ c;
                    new_pos[axis] = float(atof_decimal_point(std::string_view(c, sline.data() + sline.size() - c)));
                    if (axis == 4) {
                        // Convert mm/min to mm/sec.
                        new_pos[4] /= 60.f;
                        if ((line.type & CoolingLine::TYPE_G92) == 0)
                            // This is G0 or G1 line and it sets the feedrate. This mark is used for reducing the duplicate F calls.
                            line.type |= CoolingLine::TYPE_HAS_F;
                    } else if (axis == 5 || axis == 6) {
                        // BBS: get position of arc center
                        new_pos[axis] += current_pos[axis - 5];
                    }
                }
                // Skip this word.
                for (; *c != ' ' && *c != '\t' && *c != 0; ++ c);
            }
            // Few lines have a mark at all.
            const size_t           first_mark = sline.find(";_");
            const std::string_view marks      = first_mark == std::string::npos ? std::string_view() : std::string_view(sline).substr(first_mark);
            bool external_perimeter = boost::contains(marks, ";_EXTERNAL_PERIMETER");
            bool wipe               = boost::contains(marks, ";_WIPE");
            const bool set_speed    = boost::contains(marks, ";_EXTRUDE_SET_SPEED");
            if (external_perimeter)
                line.type |= CoolingLine::TYPE_EXTERNAL_PERIMETER;
            if (wipe)
                line.type |= CoolingLine::TYPE_WIPE;

            if (! layer_had_extrusion && set_speed) {
                layer_had_extrusion = true;
                if (changed_filament) {
                    layer.timed_from  = line.line_start;
                    layer.timer_setup = this->timer_setup(current_extruder, current_pos);
                    for (PerExtruderAdjustments &adj : per_extruder_adjustments)
                        for (CoolingLine &earlier : adj.lines)
                            earlier.time = earlier.time_max = 0;
                } else {
                    layer.timed_from  = 0;
                    layer.timer_setup = std::move(layer_start_setup);
                }
            }
            
            // ORCA: Dont slowdown external perimeters for layer time feature
            // use the adjustment pointer to ensure the value for the current extruder (filament) is used.
            bool adjust_external = true;
            if(adjustment->dont_slow_down_outer_wall && external_perimeter) adjust_external = false;
            
            // ORCA: Dont slowdown external perimeters for layer time works by not marking the external perimeter as adjustable, 
            // hence the slowdown algorithm ignores it.
            if (set_speed && ! wipe && adjust_external) {
                line.type |= CoolingLine::TYPE_ADJUSTABLE;
                active_speed_modifier = adjustment->lines.size();
            }
            // ORCA: the seam annotation is a reserved suffix of the move it marks. It is carried by a
            // depositing G1/G2/G3 only, and it is removed from the emitted text here and nowhere else.
            const bool seam_token = (line.type & (CoolingLine::TYPE_G1 | CoolingLine::TYPE_G2 | CoolingLine::TYPE_G3)) != 0 &&
                                    external_bridge_seam_token(sline.data(), sline.data() + sline.size()) != nullptr;
            if (seam_token)
                line.type |= CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_STRIP;
            if ((line.type & CoolingLine::TYPE_G92) == 0) {
                //BBS: G0, G1, G2, G3. Calculate the duration.
                float dif[4];
                for (size_t i = 0; i < 4; ++ i)
                    dif[i] = new_pos[i] - current_pos[i];
                // ORCA: a speed owner stands for a block of deposits, so it is a fan boundary even when
                // its own move does not deposit. The marker itself only rides a positive deposit.
                if (dif[3] > 0.f || (line.type & CoolingLine::TYPE_ADJUSTABLE) != 0)
                    line.type |= CoolingLine::TYPE_DEPOSIT;
                if (seam_token && dif[3] > 0.f)
                    line.type |= CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN;
                float dxy2 = 0;
                //BBS: support to calculate length of arc
                if (line.type & CoolingLine::TYPE_G2 || line.type & CoolingLine::TYPE_G3) {
                    Vec3f start(current_pos[0], current_pos[1], 0);
                    Vec3f end(new_pos[0], new_pos[1], 0);
                    Vec3f center(new_pos[5], new_pos[6], 0);
                    bool is_ccw = line.type & CoolingLine::TYPE_G3;
                    float dxy = ArcSegment::calc_arc_length(start, end, center, is_ccw);
                    dxy2 = dxy * dxy;
                } else {
                    dxy2 = dif[0] * dif[0] + dif[1] * dif[1];
                }
                line.deposits_material = dif[3] > 0.f && dxy2 > 0.f &&
                    (line.type & (CoolingLine::TYPE_G1 | CoolingLine::TYPE_G2 | CoolingLine::TYPE_G3)) != 0;
                float dxyz2 = dxy2 + dif[2] * dif[2];
                if (dxyz2 > 0.f) {
                    // Movement in xyz, calculate time from the xyz Euclidian distance.
                    line.length = sqrt(dxyz2);
                } else if (std::abs(dif[3]) > 0.f) {
                    // Movement in the extruder axis.
                    line.length = std::abs(dif[3]);
                }
                line.feedrate = new_pos[4];
                assert((line.type & CoolingLine::TYPE_ADJUSTABLE) == 0 || line.feedrate > 0.f);
                if (line.length > 0)
                    line.time = line.length / line.feedrate;
                line.time_max = line.time;
                if ((line.type & CoolingLine::TYPE_ADJUSTABLE) || active_speed_modifier != size_t(-1))
                    line.time_max = (adjustment->slow_down_min_speed == 0.f) ? FLT_MAX : std::max(line.time, line.length / adjustment->slow_down_min_speed);
                // BBS: add G2 and G3 support
                if (active_speed_modifier < adjustment->lines.size() && ((line.type & CoolingLine::TYPE_G1) ||
                                                                         (line.type & CoolingLine::TYPE_G2) ||
                                                                         (line.type & CoolingLine::TYPE_G3))) {
                    // Inside the ";_EXTRUDE_SET_SPEED" blocks, there must not be a G1 Fxx entry.
                    assert((line.type & CoolingLine::TYPE_HAS_F) == 0);
                    CoolingLine &sm = adjustment->lines[active_speed_modifier];
                    assert(sm.feedrate > 0.f);
                    sm.length   += line.length;
                    sm.time     += line.time;
                    if (sm.time_max != FLT_MAX) {
                        if (line.time_max == FLT_MAX)
                            sm.time_max = FLT_MAX;
                        else
                            sm.time_max += line.time_max;
                    }
                    // ORCA: the move is folded into its speed owner, so it has no line of its own in the
                    // emission list and a fan boundary on it would be lost together with its text. Both
                    // are anchored separately: the marked move gets a stand-in that spans its text and is
                    // a deposit in its own right (so the fan is resolved before that text), and the first
                    // ordinary deposit after an open seam run gets an empty one that only gives the fan
                    // back. A stand-in carries no length, time or slowdown state, so the owner keeps its
                    // accumulated timing and the line order, the slowdown spans and the feedrate branches
                    // are all untouched.
                    if (line.type & (CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN | CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_STRIP)) {
                        // The stand-in spans the folded text so the emission can place the fan boundary in
                        // front of it; a marked deposit is a deposit here too, otherwise the transition it
                        // carries would resolve after the text and only reach the next move.
                        size_t anchor = CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_ANCHOR |
                                        CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_STRIP;
                        if (line.type & CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN)
                            anchor |= CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN | CoolingLine::TYPE_DEPOSIT;
                        adjustment->lines.emplace_back(anchor, line.line_start, line.line_end);
                        adjustment->lines.back().deposits_material = line.deposits_material;
                        seam_anchor_open = (line.type & CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN) != 0;
                    } else if ((seam_anchor_open && (line.type & CoolingLine::TYPE_DEPOSIT)) ||
                               ((wall_fan_region || fan_resume_pending) && line.deposits_material)) {
                        // Empty stand-in at the start of the deposit: the text stays where it is, only the
                        // fan boundary moves in front of it.
                        adjustment->lines.emplace_back(size_t(CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_ANCHOR |
                                                              CoolingLine::TYPE_DEPOSIT),
                                                       line.line_start, line.line_start);
                        adjustment->lines.back().deposits_material = line.deposits_material;
                        seam_anchor_open = false;
                    }
                    // Don't store this line.
                    line.type = 0;
                }
            }
            // Keep a separate absolute accumulator for M83 -> M82 switches. Relative
            // deltas remain unaccumulated floats above, so tiny deposits do not disappear
            // as the print grows. G92 resets the logical coordinate in either mode.
            if (m_relative_e_distances && !(line.type & CoolingLine::TYPE_G92))
                m_absolute_e += new_pos[3];
            else
                m_absolute_e = new_pos[3];
            current_pos = std::move(new_pos);
        } else if (sline == "M82" || sline == "M83" || boost::starts_with(sline, "M82 ") ||
                   boost::starts_with(sline, "M83 ")) {
            m_relative_e_distances = sline[2] == '3';
            if (!m_relative_e_distances)
                current_pos[3] = float(m_absolute_e);
        } else if (boost::starts_with(sline, ";_EXTRUDE_END")) {
            line.type = CoolingLine::TYPE_EXTRUDE_END;
            active_speed_modifier = size_t(-1);
        } else if (cooling_toolchange(sline, m_toolchange_prefix, line.extruder_id)) {
            const unsigned int new_extruder = line.extruder_id;
            // Custom G-code may name an absent filament. Never index it into the adjustment map.
            if (std::find(m_extruder_ids.begin(), m_extruder_ids.end(), new_extruder) != m_extruder_ids.end()) {
                if (new_extruder != current_extruder) {
                    line.type        = CoolingLine::TYPE_SET_TOOL;
                    current_extruder = new_extruder;
                    adjustment       = &per_extruder_adjustments[map_extruder_to_per_extruder_adjustment[current_extruder]];
                    changed_filament |= ! layer_had_extrusion;
                }
            } else if (m_extruder_ids.size() > 1) {
                BOOST_LOG_TRIVIAL(error) << "CoolingBuffer encountered an invalid toolchange, maybe from a custom gcode: " << sline;
            }
        } else if (boost::starts_with(sline, ";_OVERHANG_FAN_START")) {
            line.type = CoolingLine::TYPE_OVERHANG_FAN_START;
            line.overhang_tier = 0; // ORCA: tiered overhang fan speed: the plain marker cools by the overhang fan speed.
        } else if (boost::starts_with(sline, ";_OVERHANG_FAN_END")) {
            line.type = CoolingLine::TYPE_OVERHANG_FAN_END;
        } else if (boost::starts_with(sline, ";_OVERHANG_") && sline.size() > 12 &&
                   sline[11] >= '1' && sline[11] <= '5') {
            const std::string_view suffix = std::string_view(sline).substr(12);
            if (boost::starts_with(suffix, "_5_FAN_START") || boost::starts_with(suffix, "_5_FAN_END")) {
                line.type = suffix[7] == 'S' ? CoolingLine::TYPE_WALL_FAN_START : CoolingLine::TYPE_WALL_FAN_END;
                line.overhang_tier = sline[11] - '0';
                wall_fan_region = (line.type & CoolingLine::TYPE_WALL_FAN_START) != 0;
            } else if (sline[11] <= '4' &&
                       (boost::starts_with(suffix, "_4_FAN_START") || boost::starts_with(suffix, "_4_FAN_END"))) {
                line.type = suffix[7] == 'S' ? CoolingLine::TYPE_OVERHANG_FAN_START : CoolingLine::TYPE_OVERHANG_FAN_END;
                line.overhang_tier = sline[11] - '0';
            }
        } else if (boost::starts_with(sline, ";_INTERNAL_BRIDGE_FAN_START")) { // ORCA: Add support for separate internal bridge fan speed control
            line.type = CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START;
        } else if (boost::starts_with(sline, ";_INTERNAL_BRIDGE_FAN_END")) { // ORCA: Add support for separate internal bridge fan speed control
            line.type = CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_END;
        } else if (boost::starts_with(sline, ";_EXTERNAL_BRIDGE_FAN_START")) { // ORCA: separate external bridge fan speed
            line.type = CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START;
        } else if (boost::starts_with(sline, ";_EXTERNAL_BRIDGE_FAN_END")) { // ORCA: separate external bridge fan speed
            line.type = CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_END;
        } else if (boost::starts_with(sline, ";_SUPP_INTERFACE_FAN_START")) {
            line.type = CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START;
        } else if (boost::starts_with(sline, ";_SUPP_INTERFACE_FAN_END")) {
            line.type = CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_END;
        } else if (boost::starts_with(sline, ";_IRONING_FAN_START")) { // ORCA: Add support for ironing fan speed control
            line.type = CoolingLine::TYPE_IRONING_FAN_START;
        } else if (boost::starts_with(sline, ";_IRONING_FAN_END")) { // ORCA: Add support for ironing fan speed control
            line.type = CoolingLine::TYPE_IRONING_FAN_END;
        } else if (boost::starts_with(sline, ";_BELT_BAND_START")) {
            line.type = CoolingLine::TYPE_BELT_BAND_START;
        } else if (boost::starts_with(sline, ";_BELT_BAND_END")) {
            line.type = CoolingLine::TYPE_BELT_BAND_END;
        } else if (boost::starts_with(sline, "G4 ")) {
            // Parse the wait time.
            line.type = CoolingLine::TYPE_G4;
            size_t pos_S = sline.find('S', 3);
            size_t pos_P = sline.find('P', 3);
            line.time = line.time_max = float(
                (pos_S > 0) ? atof_decimal_point(sline.c_str() + pos_S + 1) :
                (pos_P > 0) ? atof_decimal_point(sline.c_str() + pos_P + 1) * 0.001 : 0.);
        } else if (boost::starts_with(sline, ";_FORCE_RESUME_FAN_SPEED")) {
            line.type = CoolingLine::TYPE_FORCE_RESUME_FAN;
            fan_resume_pending = true;
        }

        if (line.deposits_material)
            fan_resume_pending = false;
        if (line.type != 0) {
            // ORCA: a stored boundary line is seen by the emission, so it closes the seam run itself; a
            // stored travel does not, so the flag has to survive it. The marked line reopens the run.
            if (line.type & external_bridge_seam_boundary_mask())
                seam_anchor_open = (line.type & CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN) != 0;
            adjustment->lines.emplace_back(std::move(line));
        }
    }

    // A layer without extrusion is not timed.
    if (! layer_had_extrusion)
        for (PerExtruderAdjustments &adj : per_extruder_adjustments)
            for (CoolingLine &line : adj.lines)
                line.time = line.time_max = 0;

    m_read_extruder = current_extruder;
}

// Slow down an extruder range to slow_down_layer_time.
// Return the total time for the complete layer.
static inline void extruder_range_slow_down_non_proportional(
    std::vector<PerExtruderAdjustments*>::iterator it_begin,
    std::vector<PerExtruderAdjustments*>::iterator it_end,
    float time_stretch)
{
    // Slow down. Try to equalize the feedrates.
    std::vector<PerExtruderAdjustments*> by_min_print_speed(it_begin, it_end);
    // Find the next highest adjustable feedrate among the extruders.
    float feedrate = 0;
    for (PerExtruderAdjustments *adj : by_min_print_speed) {
        adj->idx_line_begin = 0;
        adj->idx_line_end   = 0;
        if (adj->idx_line_begin < adj->n_lines_adjustable && adj->lines[adj->idx_line_begin].feedrate> feedrate)
            feedrate = adj->lines[adj->idx_line_begin].feedrate;
    }
    assert(feedrate > 0.f);
    // Sort by slow_down_min_speed, maximum speed first.
    std::sort(by_min_print_speed.begin(), by_min_print_speed.end(),
        [](const PerExtruderAdjustments *p1, const PerExtruderAdjustments *p2){ return p1->slow_down_min_speed > p2->slow_down_min_speed; });
    // Slow down, fast moves first.
    for (;;) {
        // For each extruder, find the span of lines with a feedrate close to feedrate.
        for (PerExtruderAdjustments *adj : by_min_print_speed) {
            for (adj->idx_line_end = adj->idx_line_begin;
                adj->idx_line_end < adj->n_lines_adjustable && adj->lines[adj->idx_line_end].feedrate > feedrate - EPSILON;
                 ++ adj->idx_line_end) ;
        }
        // Find the next highest adjustable feedrate among the extruders.
        float feedrate_next = 0.f;
        for (PerExtruderAdjustments *adj : by_min_print_speed)
            if (adj->idx_line_end < adj->n_lines_adjustable && adj->lines[adj->idx_line_end].feedrate > feedrate_next)
                feedrate_next = adj->lines[adj->idx_line_end].feedrate;
        // Slow down, limited by max(feedrate_next, slow_down_min_speed).
        for (auto adj = by_min_print_speed.begin(); adj != by_min_print_speed.end();) {
            // Slow down at most by time_stretch.
            if ((*adj)->slow_down_min_speed == 0.f) {
                // All the adjustable speeds are now lowered to the same speed,
                // and the minimum speed is set to zero.
                float time_adjustable = 0.f;
                for (auto it = adj; it != by_min_print_speed.end(); ++ it)
                    time_adjustable += (*it)->adjustable_time(true);
                float rate = (time_adjustable + time_stretch) / time_adjustable;
                for (auto it = adj; it != by_min_print_speed.end(); ++ it)
                    (*it)->slow_down_proportional(rate, true);
                return;
            } else {
                float feedrate_limit = std::max(feedrate_next, (*adj)->slow_down_min_speed);
                bool  done           = false;
                float time_stretch_max = 0.f;
                for (auto it = adj; it != by_min_print_speed.end(); ++ it)
                    time_stretch_max += (*it)->time_stretch_when_slowing_down_to_feedrate(feedrate_limit);
                if (time_stretch_max >= time_stretch) {
                    feedrate_limit = new_feedrate_to_reach_time_stretch(adj, by_min_print_speed.end(), feedrate_limit, time_stretch, 20);
                    done = true;
                } else
                    time_stretch -= time_stretch_max;
                for (auto it = adj; it != by_min_print_speed.end(); ++ it)
                    (*it)->slow_down_to_feedrate(feedrate_limit);
                if (done)
                    return;
            }
            // Skip the other extruders with nearly the same slow_down_min_speed, as they have been processed already.
            auto next = adj;
            for (++ next; next != by_min_print_speed.end() && (*next)->slow_down_min_speed > (*adj)->slow_down_min_speed - EPSILON; ++ next);
            adj = next;
        }
        if (feedrate_next == 0.f)
            // There are no other extrusions available for slow down.
            break;
        for (PerExtruderAdjustments *adj : by_min_print_speed) {
            adj->idx_line_begin = adj->idx_line_end;
            feedrate = feedrate_next;
        }
    }
}

// Calculate slow down for all the extruders.
float CoolingBuffer::calculate_layer_slowdown(std::vector<PerExtruderAdjustments> &per_extruder_adjustments, float time_scale)
{
    // Sort the extruders by an increasing slow_down_layer_time.
    // The layers with a lower slow_down_layer_time are slowed down
    // together with all the other layers with slow_down_layer_time above.
    std::vector<PerExtruderAdjustments*> by_slowdown_time;
    by_slowdown_time.reserve(per_extruder_adjustments.size());
    // Only insert entries, which are adjustable (have cooling enabled and non-zero stretchable time).
    // Collect total print time of non-adjustable extruders.
    float elapsed_time_total0 = 0.f;
    for (PerExtruderAdjustments &adj : per_extruder_adjustments) {
        // Curren total time for this extruder.
        adj.time_total  = adj.elapsed_time_total();
        // Maximum time for this extruder, when all extrusion moves are slowed down to min_extrusion_speed.
        adj.time_maximum = adj.maximum_time_after_slowdown(true);
        if (adj.cooling_slow_down_enabled && adj.lines.size() > 0) {
            by_slowdown_time.emplace_back(&adj);
            // sorts the lines, also sets adj.time_non_adjustable
            adj.sort_lines_by_decreasing_feedrate();
        } else
            elapsed_time_total0 += adj.elapsed_time_total();
    }

    std::sort(by_slowdown_time.begin(), by_slowdown_time.end(),
        [](const PerExtruderAdjustments *adj1, const PerExtruderAdjustments *adj2)
            { return adj1->slow_down_layer_time < adj2->slow_down_layer_time; });

    for (auto cur_begin = by_slowdown_time.begin(); cur_begin != by_slowdown_time.end(); ++ cur_begin) {
        PerExtruderAdjustments &adj = *(*cur_begin);
        // Calculate the current adjusted elapsed_time_total over the non-finalized extruders.
        float total = elapsed_time_total0;
        for (auto it = cur_begin; it != by_slowdown_time.end(); ++ it)
            total += (*it)->time_total;
        float slow_down_layer_time = adj.slow_down_layer_time * time_scale * 1.001f;
        if (total > slow_down_layer_time) {
            // The current total time is above the minimum threshold of the rest of the extruders, don't adjust anything.
        } else {
            // Adjust this and all the following (higher m_config.slow_down_layer_time) extruders.
            // Sum maximum slow down time as if everything was slowed down including the external perimeters.
            float max_time = elapsed_time_total0;
            for (auto it = cur_begin; it != by_slowdown_time.end(); ++ it)
                max_time += (*it)->time_maximum;
            if (max_time > slow_down_layer_time) {
                extruder_range_slow_down_non_proportional(cur_begin, by_slowdown_time.end(), slow_down_layer_time - total);
            } else {
                // Slow down to maximum possible.
                for (auto it = cur_begin; it != by_slowdown_time.end(); ++ it)
                    (*it)->slowdown_to_minimum_feedrate(true);
            }
        }
        elapsed_time_total0 += adj.elapsed_time_total();
    }

    return elapsed_time_total0;
}

float CoolingBuffer::estimate_layer_time(const CoolingLayer &layer, const std::vector<PerExtruderAdjustments> &per_extruder_adjustments)
{
    if (layer.timed_from == std::string::npos)
        return 0.f;
    std::vector<const CoolingLine *> slowed;
    for (const PerExtruderAdjustments &adj : per_extruder_adjustments)
        for (const CoolingLine &line : adj.lines)
            if (line.slowdown && line.line_start >= layer.timed_from)
                slowed.emplace_back(&line);
    std::sort(slowed.begin(), slowed.end(), [](const CoolingLine *l1, const CoolingLine *l2) { return l1->line_start < l2->line_start; });

    std::string timed = layer.timer_setup;
    size_t      from  = layer.timed_from;
    for (const CoolingLine *line : slowed) {
        // A slowed line only sets the feed rate.
        timed.append(layer.gcode, from, line->line_start - from);
        timed += "G1 F" + std::to_string(int(std::floor(60. * line->feedrate + 0.5))) + '\n';
        from = line->line_end;
    }
    timed.append(layer.gcode, from, std::string::npos);
    // Plans the last moves to a stop.
    timed += "\nG4 P0\n";

    GCodeProcessor &timer = *m_layer_timers->timers.local();
    timer.reset();
    timer.initialize_result_moves();
    timer.apply_config(m_layer_timer_config);
    timer.process_buffer(timed);
    return float(timer.get_time(PrintEstimatedStatistics::ETimeMode::Normal));
}

float CoolingBuffer::slow_down_to_minimum_time(const CoolingLayer &layer, std::vector<PerExtruderAdjustments> &per_extruder_adjustments)
{
    float time_at_feed_rates = 0.f;
    for (const PerExtruderAdjustments &adj : per_extruder_adjustments)
        time_at_feed_rates += adj.elapsed_time_total();
    // Acceleration only lengthens a layer, so one past every cooling threshold at its feed rates needs no estimate.
    float longest_threshold = 0.f;
    for (const unsigned int extruder_id : m_extruder_ids)
        longest_threshold = std::max({ longest_threshold, float(m_config.fan_cooling_layer_time.get_at(extruder_id)),
                                       float(m_config.slow_down_layer_time.get_at(extruder_id)) });
    if (time_at_feed_rates > 1.1f * longest_threshold)
        return time_at_feed_rates;

    const float time = this->estimate_layer_time(layer, per_extruder_adjustments);
    if (time <= 0.f || time_at_feed_rates <= 0.f)
        return this->calculate_layer_slowdown(per_extruder_adjustments, 1.f);
    const float target = longest_minimum_layer_time(per_extruder_adjustments) * 1.001f;
    if (time >= target)
        return time;

    // The slowdown works in the time at the feed rates, which is shorter than the estimate, so its targets are scaled.
    // The scale is searched for until a slowed layer reaches the target, then by false position between the two.
    const std::vector<PerExtruderAdjustments> unslowed = per_extruder_adjustments;
    const auto slow_down = [&](float scale) {
        per_extruder_adjustments = unslowed;
        return this->calculate_layer_slowdown(per_extruder_adjustments, scale);
    };
    float lo_scale = time_at_feed_rates / target, lo_time = time, hi_scale = 0.f, hi_time = 0.f;
    float scale = time_at_feed_rates / time, slowed_time = time, at_feed_rates = time_at_feed_rates;
    for (int i = 0; i < 6; ++ i) {
        const float prev_at_feed_rates = at_feed_rates;
        at_feed_rates = slow_down(scale);
        slowed_time   = this->estimate_layer_time(layer, per_extruder_adjustments);
        // A little longer than the target only cools the layer more.
        if (slowed_time >= 0.998f * target && slowed_time <= 1.01f * target)
            return slowed_time;
        if (slowed_time >= target) {
            hi_scale = scale;
            hi_time  = slowed_time;
        } else {
            // The moves are at the minimum print speed already.
            if (hi_scale == 0.f && at_feed_rates <= prev_at_feed_rates * 1.0001f)
                return slowed_time;
            lo_scale = scale;
            lo_time  = slowed_time;
        }
        if (hi_scale > 0.f) {
            scale = std::clamp(lo_scale + (target - lo_time) * (hi_scale - lo_scale) / (hi_time - lo_time),
                               lo_scale + 0.1f * (hi_scale - lo_scale), hi_scale - 0.1f * (hi_scale - lo_scale));
        } else {
            // Slowed to one speed, the moves spend about k / t accelerating in a layer taking t at its feed rates.
            // Where they never reach their speed, slowing barely lengthens the layer, and the time is taken as proportional.
            const float k            = (slowed_time - at_feed_rates) * at_feed_rates;
            const float discriminant = target * target - 4.f * k;
            const float proportional = scale * target / slowed_time;
            scale = std::min(std::max(discriminant > 0.f ? 0.5f * (target + std::sqrt(discriminant)) / target : proportional, proportional), 1.2f);
        }
    }
    // Rather the layer slowed down past the target than short of it.
    if (slowed_time < target && hi_scale > 0.f) {
        slow_down(hi_scale);
        return hi_time;
    }
    return slowed_time;
}

// Apply slow down over G-code lines stored in per_extruder_adjustments, enable fan if needed.
// Returns the adjusted G-code.
std::string CoolingBuffer::apply_layer_cooldown(
    // Source G-code for the current layer.
    const std::string                      &gcode,
    // ID of the current layer, used to disable fan for the first n layers.
    size_t                                  layer_id,
    // Total time of this layer after slow down, used to control the fan.
    float                                   layer_time,
    // Per extruder list of G-code lines and their cool down attributes.
    std::vector<PerExtruderAdjustments>    &per_extruder_adjustments)
{
    // First sort the adjustment lines by of multiple extruders by their position in the source G-code.
    std::vector<const CoolingLine*> lines;
    {
        size_t n_lines = 0;
        for (const PerExtruderAdjustments &adj : per_extruder_adjustments)
            n_lines += adj.lines.size();
        lines.reserve(n_lines);
        for (const PerExtruderAdjustments &adj : per_extruder_adjustments)
            for (const CoolingLine &line : adj.lines)
                lines.emplace_back(&line);
        // ORCA: the seam stand-ins are placed at their own source offsets, so no two of them share one; the
        // end offset is the tie-break merely to keep the order of this sort total instead of unspecified.
        std::sort(lines.begin(), lines.end(), [](const CoolingLine *ln1, const CoolingLine *ln2) {
            return ln1->line_start != ln2->line_start ? ln1->line_start < ln2->line_start
                                                      : ln1->line_end < ln2->line_end; } );
    }
    // Second generate the adjusted G-code.
    std::string new_gcode;
    new_gcode.reserve(gcode.size() * 2);
    // ORCA: per-printer minimum non-zero fan PWM. Applied at every part-cooling fan emission below so any
    // non-zero command is raised to at least this percent (0 disables the clamp).
    const unsigned int part_cooling_fan_min_pwm = static_cast<unsigned int>(std::max(0, m_config.part_cooling_fan_min_pwm.value));
    bool overhang_fan_control= false;
    int  overhang_fan_speed   = 0;
    // ORCA: separate external bridge fan speed. -1 (the default) leaves external bridges on the
    // overhang fan speed, so `external_bridge_fan_control` stays false and the marker never takes over.
    // The role only exists while the filament's own "force cooling for overhangs and bridges" switch is
    // on, the same switch the overhang markers answer to.
    bool overhang_bridge_fan_enabled = false;
    bool overhang_role_gated       = false;
    bool internal_bridge_role_gated = false;
    bool external_bridge_fan_control = false;
    int  external_bridge_fan_speed   = 0;
    // ORCA: tiered overhang fan speed, one value per overlap bracket of the overhang cooling activation,
    // in tier order 1_4..4_4. -1 (the default) leaves the bracket on the overhang fan speed; every other
    // value from 0 up is used as it is, the way an external bridge fan speed is.
    int tier_fan_speed[4] = { -1, -1, -1, -1 };
    int wall_fan_speeds[5] = { -1, -1, -1, -1, -1 };
    bool internal_bridge_fan_control= false; // ORCA: Add support for separate internal bridge fan speed control
    int  internal_bridge_fan_speed   = 0; // ORCA: Add support for separate internal bridge fan speed control
    bool supp_interface_fan_control= false;
    int  supp_interface_fan_speed = 0;
    bool ironing_fan_control= false; // ORCA: Add support for ironing fan speed control
    int  ironing_fan_speed   = 0; // ORCA: Add support for ironing fan speed control
    auto change_extruder_set_fan = [ this, layer_id, layer_time, &new_gcode, part_cooling_fan_min_pwm,
        &overhang_fan_control, &overhang_fan_speed,
        &overhang_bridge_fan_enabled, &overhang_role_gated, &internal_bridge_role_gated,
        &external_bridge_fan_control, &external_bridge_fan_speed,
        &tier_fan_speed, &wall_fan_speeds,
        &internal_bridge_fan_control, &internal_bridge_fan_speed,
        &supp_interface_fan_control, &supp_interface_fan_speed,
        &ironing_fan_control, &ironing_fan_speed
    ](bool apply_part_fan, bool apply_aux_fan) {
#define EXTRUDER_CONFIG(OPT) m_config.OPT.get_at(m_current_extruder)
        // The per-variant options take the extruder variant the filament prints with on this layer
        const size_t config_index = m_gcodegen.get_filament_config_index(m_current_extruder, layer_id);
        float fan_min_speed = m_config.fan_min_speed.get_at(config_index);
        float fan_speed_new = EXTRUDER_CONFIG(reduce_fan_stop_start_freq) ? fan_min_speed : 0;
        //BBS
        int additional_fan_speed_new = m_config.additional_cooling_fan_speed.get_at(config_index);
        int close_fan_the_first_x_layers = EXTRUDER_CONFIG(close_fan_the_first_x_layers);
        overhang_bridge_fan_enabled = EXTRUDER_CONFIG(enable_overhang_bridge_fan);
        for (int &speed : wall_fan_speeds)
            speed = -1;
        // Is the fan speed ramp enabled?
        int full_fan_speed_layer = EXTRUDER_CONFIG(full_fan_speed_layer);
        // ORCA: explicit per-filament first-layer override (-1 = disabled, 0-100 = forced PWM percent on layer 0).
        // The override is only honoured when the "No cooling for the first" gate is 0; otherwise the gate would
        // force layers 1..N-1 to zero while the override sets layer 0 to a non-zero value, which is confusing
        // and non-monotonic. The UI greys out and resets the value in that case, but we also guard here so
        // legacy profiles loaded with both set are neutralised at the slicer level.
        int initial_layer_fan_speed = EXTRUDER_CONFIG(initial_layer_fan_speed);
        const bool has_initial_layer_override = initial_layer_fan_speed >= 0 && close_fan_the_first_x_layers <= 0;
        supp_interface_fan_speed = EXTRUDER_CONFIG(support_material_interface_fan_speed);

        // ORCA: previously a silent override forced `close_fan_the_first_x_layers` from 0 up to 1 whenever a ramp
        // was configured (`full_fan_speed_layer > 0`), so the first printed layer always had the fan disabled.
        // That hid the user's literal "no cooling for the first 0 layers" setting and produced a non-zero starting
        // factor on the ramp denominator. The override has been removed: with N=0 and M>0 the ramp now genuinely
        // starts on layer 0 at a factor of 1/M and reaches 100% at layer M-1, matching the intent of the option.
        //
        // ORCA: First-layer hard override (`initial_layer_fan_speed`). When the user has set this option to a
        // value >= 0, layer 0 emits exactly that percentage so the entire first layer
        // is at one stable fan speed. The override wins over the `close_fan_the_first_x_layers` gate when
        // layer_id == 0. From layer 1 onwards the regular logic resumes. 
        if (has_initial_layer_override && layer_id == 0) {
            fan_speed_new             = initial_layer_fan_speed;
            overhang_fan_speed        = initial_layer_fan_speed;
            overhang_fan_control      = false;
            // ORCA: the layer 0 override is the fan speed of the whole layer, external bridges included.
            external_bridge_fan_speed   = initial_layer_fan_speed;
            external_bridge_fan_control = false;
            // ORCA: tiered overhang fan speed. The override covers every wall of the layer, so the tier
            // markers are inert here and their keys stand down for the layer.
            for (int &tier_speed : tier_fan_speed)
                tier_speed = -1;
            internal_bridge_fan_speed   = initial_layer_fan_speed;
            internal_bridge_fan_control = false;
            supp_interface_fan_speed    = initial_layer_fan_speed;
            supp_interface_fan_control  = false;
            ironing_fan_speed           = initial_layer_fan_speed;
            ironing_fan_control         = false;
            // additional_fan_speed_new is left at its configured value (auxiliary fan is independent of the
            // part-cooling override).
        } else if (int(layer_id) >= close_fan_the_first_x_layers) {
            float   fan_max_speed             = m_config.fan_max_speed.get_at(config_index);
            float slow_down_layer_time = float(EXTRUDER_CONFIG(slow_down_layer_time));
            float fan_cooling_layer_time      = float(EXTRUDER_CONFIG(fan_cooling_layer_time));
            //BBS: always enable the fan speed interpolation according to layer time
            //if (EXTRUDER_CONFIG(cooling)) {
                if (layer_time < slow_down_layer_time) {
                    // Layer time very short. Enable the fan to a full throttle.
                    fan_speed_new = fan_max_speed;
                } else if (layer_time < fan_cooling_layer_time) {
                    // Layer time quite short. Enable the fan proportionally according to the current layer time.
                    assert(layer_time >= slow_down_layer_time);
                    double t = (layer_time - slow_down_layer_time) / (fan_cooling_layer_time - slow_down_layer_time);
                    fan_speed_new = int(floor(t * fan_min_speed + (1. - t) * fan_max_speed) + 0.5);
                }
            //}
            overhang_fan_speed   = EXTRUDER_CONFIG(overhang_fan_speed);
            // ORCA: an explicit external bridge fan speed is a real value, 0 and below the layer fan included.
            external_bridge_fan_speed   = EXTRUDER_CONFIG(external_bridge_fan_speed);
            external_bridge_fan_control = external_bridge_fan_speed >= 0 && overhang_bridge_fan_enabled;
            // ORCA: tiered overhang fan speed. Read in tier order 1_4..4_4; -1 leaves the bracket on the
            // overhang fan speed above.
            tier_fan_speed[0] = EXTRUDER_CONFIG(overhang_fan_speed_1_4);
            tier_fan_speed[1] = EXTRUDER_CONFIG(overhang_fan_speed_2_4);
            tier_fan_speed[2] = EXTRUDER_CONFIG(overhang_fan_speed_3_4);
            tier_fan_speed[3] = EXTRUDER_CONFIG(overhang_fan_speed_4_4);
            wall_fan_speeds[0] = EXTRUDER_CONFIG(overhang_fan_speed_1_5);
            wall_fan_speeds[1] = EXTRUDER_CONFIG(overhang_fan_speed_2_5);
            wall_fan_speeds[2] = EXTRUDER_CONFIG(overhang_fan_speed_3_5);
            wall_fan_speeds[3] = EXTRUDER_CONFIG(overhang_fan_speed_4_5);
            wall_fan_speeds[4] = EXTRUDER_CONFIG(overhang_fan_speed_5_5);
            if (int(layer_id) >= close_fan_the_first_x_layers && int(layer_id) + 1 < full_fan_speed_layer) {
                if (has_initial_layer_override && close_fan_the_first_x_layers == 0 && full_fan_speed_layer > 1) {
                    // ORCA: Option-B anchored ramp. When the first-layer override is configured and there's
                    // no "no cooling" gate, the ramp interpolates linearly from `initial_layer_fan_speed` on
                    // layer 0 up to the computed target on layer `full_fan_speed_layer - 1` instead of
                    // scaling the target by `factor` from zero. Layer 0 itself is handled by the override
                    // branch above; this branch only runs for layer_id >= 1, but the formula uses t = 0 at
                    // layer 0 conceptually so the curve is continuous. Guarantees a monotonic transition
                    // even when the override is larger than the natural 1/M starting value.
                    const float anchor = float(initial_layer_fan_speed);
                    const float denom  = float(full_fan_speed_layer - 1);
                    const float t      = float(int(layer_id)) / denom;
                    fan_speed_new      = std::clamp(int(anchor + t * (float(fan_speed_new) - anchor) + 0.5f), 0, 255);
                    overhang_fan_speed = std::clamp(int(anchor + t * (float(overhang_fan_speed) - anchor) + 0.5f), 0, 255);
                    // ORCA: the external bridge value rides the same anchored curve. 0 is a request for no
                    // cooling, not "unset", so the anchor must not lift it off zero.
                    if (external_bridge_fan_speed > 0)
                        external_bridge_fan_speed = std::clamp(int(anchor + t * (float(external_bridge_fan_speed) - anchor) + 0.5f), 0, 255);
                    // ORCA: tiered overhang fan speed. Every real tier value rides the same anchored curve,
                    // and 0 stays 0 the way an external bridge's does.
                    for (int &tier_speed : tier_fan_speed)
                        if (tier_speed > 0)
                            tier_speed = std::clamp(int(anchor + t * (float(tier_speed) - anchor) + 0.5f), 0, 255);
                    for (int &tier_speed : wall_fan_speeds)
                        if (tier_speed > 0)
                            tier_speed = std::clamp(int(anchor + t * (float(tier_speed) - anchor) + 0.5f), 0, 255);
                } else {
                    // Ramp up the fan speed from close_fan_the_first_x_layers to full_fan_speed_layer.
                    float factor = float(int(layer_id + 1) - close_fan_the_first_x_layers) / float(full_fan_speed_layer - close_fan_the_first_x_layers);
                    fan_speed_new    = std::clamp(int(float(fan_speed_new) * factor + 0.5f), 0, 255);
                    overhang_fan_speed = std::clamp(int(float(overhang_fan_speed) * factor + 0.5f), 0, 255);
                    // ORCA: same ramp as the overhang fan speed, except that 0 stays 0.
                    if (external_bridge_fan_speed > 0)
                        external_bridge_fan_speed = std::clamp(int(float(external_bridge_fan_speed) * factor + 0.5f), 0, 255);
                    // ORCA: tiered overhang fan speed. Same ramp, 0 stays 0.
                    for (int &tier_speed : tier_fan_speed)
                        if (tier_speed > 0)
                            tier_speed = std::clamp(int(float(tier_speed) * factor + 0.5f), 0, 255);
                    for (int &tier_speed : wall_fan_speeds)
                        if (tier_speed > 0)
                            tier_speed = std::clamp(int(float(tier_speed) * factor + 0.5f), 0, 255);
                }
            }
            supp_interface_fan_speed = EXTRUDER_CONFIG(support_material_interface_fan_speed);
            supp_interface_fan_control = supp_interface_fan_speed >= 0;

            overhang_fan_control = overhang_fan_speed > fan_speed_new;
            // ORCA: tiered overhang fan speed. A filament that set a tier key cools overhang walls itself
            // even when the plain overhang speed would not win the layer fan: its tier values are used as
            // they are, so a bridge takeover must not silence them either.
            const bool overhang_tier_configured =
                tier_fan_speed[0] >= 0 || tier_fan_speed[1] >= 0 || tier_fan_speed[2] >= 0 || tier_fan_speed[3] >= 0;
            // The same role, also answering to this filament's "force cooling for overhangs and bridges"
            // switch. Only used in a layer an external bridge has been taken over in: everywhere else the
            // rules stay exactly what they have always been.
            overhang_role_gated = overhang_bridge_fan_enabled && (overhang_fan_control || overhang_tier_configured);
            
            // ORCA: Add support for separate internal bridge fan speed control
            internal_bridge_fan_speed   = EXTRUDER_CONFIG(internal_bridge_fan_speed);
            internal_bridge_fan_control = internal_bridge_fan_speed >=0;
            
            if( internal_bridge_fan_speed < 0 ) { // ORCA: Backwards compatibility setting for Orca internal bridge fan speed setting - if set at -1 (which is the default) use the overhang fan speed settings.
                internal_bridge_fan_speed = overhang_fan_speed;
                internal_bridge_fan_control = overhang_fan_control;
            }
            internal_bridge_role_gated = overhang_bridge_fan_enabled && internal_bridge_fan_control;

            // ORCA: Add support for ironing fan speed control
            ironing_fan_speed   = EXTRUDER_CONFIG(ironing_fan_speed);
            ironing_fan_control = ironing_fan_speed >= 0;
#undef EXTRUDER_CONFIG
            
        } else {
            overhang_fan_control = false;
            overhang_fan_speed   = 0;
            fan_speed_new      = 0;
            additional_fan_speed_new = 0;
            external_bridge_fan_control = false;
            external_bridge_fan_speed   = 0;
            // ORCA: tiered overhang fan speed. The fan is off for these layers, so a real tier value has
            // to resolve to off too: 0 keeps the "used as it is" semantics without lighting the fan.
            for (int &tier_speed : tier_fan_speed)
                tier_speed = 0;
            supp_interface_fan_control = false; 
            supp_interface_fan_speed   = 0;
            internal_bridge_fan_control = false; // ORCA: Add support for separate internal bridge fan speed control
            internal_bridge_fan_speed = 0; // ORCA: Add support for separate internal bridge fan speed control
            ironing_fan_control = false; // ORCA: Add support for ironing fan speed control
            ironing_fan_speed = 0; // ORCA: Add support for ironing fan speed control
        }
        // A tool change may keep the same configured base fan speed while the physical fan is
        // still running at the previous filament's overhang speed. Restore the base speed before
        // emitting G-code for the new tool in that case. `apply_part_fan` is false only for a tool change
        // that lands inside a role region: there the caller resolves the role speed instead, and the base
        // speed is recorded without being written out, so no base speed is pulsed into the role.
        if (fan_speed_new != m_fan_speed || (apply_part_fan && m_current_fan_speed != fan_speed_new)) {
            m_fan_speed = fan_speed_new;
            // The base speed `m_fan_speed` is remembered either way; only the emission is optional, so a
            // caller that resolves a role speed afterwards still knows what leaving the role returns to.
            if (apply_part_fan) {
                m_current_fan_speed = fan_speed_new;
                new_gcode  += GCodeWriter::set_fan(m_config.gcode_flavor, m_fan_speed, part_cooling_fan_min_pwm);
            }
        }
        //BBS
        if (additional_fan_speed_new != m_additional_fan_speed) {
            m_additional_fan_speed = additional_fan_speed_new;
            if (apply_aux_fan && m_config.auxiliary_fan.value)
                new_gcode += GCodeWriter::set_additional_fan(m_additional_fan_speed, m_config.sync_auxiliary_fan_to_second_fan.value);
        }
    };

    const char         *pos               = gcode.c_str();
    int                 current_feedrate  = 0;
    change_extruder_set_fan(true, true);

    // Orca: Reduce set fan commands by deferring the GCodeWriter::set_fan calls. Inspired by SuperSlicer
    // define fan_speed_change_requests and initialize it with all possible types fan speed change requests
    std::unordered_map<int, bool> fan_speed_change_requests = {{CoolingLine::TYPE_OVERHANG_FAN_START, false},
                                                               {CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START, false}, // ORCA: separate external bridge fan speed
                                                               {CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START, false}, // ORCA: Add support for separate internal bridge fan speed control
                                                               {CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START, false},
                                                               {CoolingLine::TYPE_IRONING_FAN_START, false}, // ORCA: Add support for ironing fan speed control
                                                               {CoolingLine::TYPE_FORCE_RESUME_FAN, false}};
    // Belt printers: a band still open from the previous layer has to take the fan back from
    // the layer-level speed issued just above.
    bool need_set_fan = m_belt_band_active;
    // ORCA: tiered overhang fan speed. The overlap bracket the open overhang request speaks for: 0 for
    // the plain `_OVERHANG` marker, 1..4 for the `_OVERHANG_<tier>` variants. The bracket rides the
    // overhang request, so it lives and dies with it and survives a tool change the same way the
    // request itself does; the speed it asks for is resolved per filament at the flush below.
    int overhang_tier_request = 0;
    unsigned int wall_fan_tier = 0;
    unsigned int wall_fan_tier_request = 0;
    // Whether an explicit external bridge fan speed took a bridge over anywhere in this layer. Only then
    // does a tool change resolve a role instead of writing the base speed, so a print that never uses the
    // new key keeps the tool change behaviour it had.
    bool layer_external_bridge_used = false;
    // ORCA: the motion-local external bridge seam fan. `;_EXTERNAL_BRIDGE_SEAM_FAN` marks one depositing
    // move; the fan it asks for is in force for that move only and handed back at the next deposit or at
    // the next role, tool, belt or block boundary. The token never opens a bridge region, never sets the
    // layer's bridge state and never raises a role request: those stay with the start/end markers.
    bool seam_fan_active = false;
    bool defer_wall_resume = false;
    bool depositing_now = false;
    // Resolve the part cooling fan from the pending requests and write it when it changed. The order is
    // the one the deferred block below always had, with the motion-local seam between the belt mask and
    // the legacy roles. It is a lambda because a seam boundary has to be resolved before the deposit it
    // applies to prints, while every other request keeps being flushed after its own (textless) marker.
    const auto apply_fan_requests = [&]() {
        // A macro may have changed hardware without updating our cache. Within a wall
        // interval wait for a real deposit, after any following logical tool change.
        if (defer_wall_resume && !depositing_now)
            return;
        const bool force_resume = fan_speed_change_requests[CoolingLine::TYPE_FORCE_RESUME_FAN];
        const auto set_fan = [&](int speed) {
            if (force_resume || m_current_fan_speed != speed) {
                new_gcode += GCodeWriter::set_fan(m_config.gcode_flavor, speed, part_cooling_fan_min_pwm);
                m_current_fan_speed = speed;
            }
        };
        if (m_belt_band_active) {
            // Belt printers: a tilted layer runs from the belt to the top of the part, so
            // "the first layers" are a band along the belt rather than the first slicing
            // layers. Extrusions GCode::_extrude() marks as inside that band print with the
            // fan off, whatever overhang, bridge or resume request is pending, as the first
            // layers of a flat bed do. Leaving the band falls through to the branches below.
            set_fan(0);
            fan_speed_change_requests[CoolingLine::TYPE_FORCE_RESUME_FAN] = false;
        } else if (seam_fan_active && external_bridge_fan_control) { // ORCA: motion-local external bridge seam fan
            // The seam outranks the overhang request the same wall may also have raised, but it is not
            // the bridge take-over: the layer's bridge state and the start/end requests are untouched.
            set_fan(external_bridge_fan_speed);
        } else if (external_bridge_fan_control && fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START]){ // ORCA: separate external bridge fan speed
            // An external bridge that took itself over outranks the overhang request its path also raised.
            set_fan(external_bridge_fan_speed);
        } else if (wall_fan_tier != 0) {
            const int speed = wall_fan_speeds[wall_fan_tier - 1];
            set_fan(overhang_bridge_fan_enabled && speed >= 0 ? speed : m_fan_speed);
        } else if ((! layer_external_bridge_used || overhang_role_gated) &&
                   fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START]){
            // ORCA: tiered overhang fan speed. The request names the bracket the open walls sit in; a
            // tier key that is a real value takes the fan for those walls, and -1 keeps the overhang fan
            // speed exactly what it always was.
            const int tier_speed = overhang_tier_request != 0 ? tier_fan_speed[overhang_tier_request - 1] : -1;
            // Once the layer is under the feature, a request opened by the previous filament outlives a
            // tool change only while this filament still cools overhangs itself; otherwise the layer fan
            // is the right answer for it.
            set_fan(tier_speed >= 0 ? tier_speed : overhang_fan_speed);
        } else if ((! layer_external_bridge_used || internal_bridge_role_gated) &&
                   fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START]){ // ORCA: Add support for separate internal bridge fan speed control
            set_fan(internal_bridge_fan_speed);
        }
        else if (fan_speed_change_requests[CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START]){
            set_fan(supp_interface_fan_speed);
        }
        else if (fan_speed_change_requests[CoolingLine::TYPE_IRONING_FAN_START]){
            set_fan(ironing_fan_speed);
        }
        else {
            set_fan(m_fan_speed);
        }
        fan_speed_change_requests[CoolingLine::TYPE_FORCE_RESUME_FAN] = false;
        defer_wall_resume = false;
        need_set_fan = false;
    };

    for (size_t line_index = 0; line_index < lines.size(); ++ line_index) {
        const CoolingLine *line = lines[line_index];
        depositing_now = line->deposits_material;
        if (depositing_now && defer_wall_resume)
            need_set_fan = true;
        const char *line_start  = gcode.c_str() + line->line_start;
        const char *line_end    = gcode.c_str() + line->line_end;
        // ORCA: Until this layer's first external bridge takeover the overhang and internal bridge roles
        // follow the rules they always had. From that takeover on they also answer to the filament printing
        // them, so a filament that forces no bridge cooling neither starts nor keeps them. Read per line so
        // a tool change takes effect at once.
        const bool overhang_starts = layer_external_bridge_used ? overhang_role_gated : overhang_fan_control;
        const bool internal_starts = layer_external_bridge_used ? internal_bridge_role_gated : internal_bridge_fan_control;
        if (line_start > pos)
            new_gcode.append(pos, line_start - pos);
        // The source position advances on the raw G-code, before any line view below is rebuilt.
        pos = line_end;
        // ORCA: the reserved seam annotation never reaches the output, and taking only the token away would
        // leave the separator in front of it behind. A marked line is therefore rebuilt once here, without
        // the annotation and its separator, so every branch below - the feedrate rewrite, the comment
        // rewrite and the plain copy - sees exactly the line the generator would have written without it,
        // byte for byte, with or without the seam in force.
        std::string seam_stripped_line;
        if (line->type & CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_STRIP) {
            seam_stripped_line.assign(line_start, line_end - line_start);
            strip_external_bridge_seam_token(seam_stripped_line);
            line_start = seam_stripped_line.data();
            line_end   = line_start + seam_stripped_line.size();
        }
        // ORCA: motion-local seam fan. A marked deposit takes the external bridge fan for its own move;
        // the next deposit, or the next marker that re-resolves the fan, gives it back. A deposit is
        // resolved here, before its own text, because a fan command written after it would only reach the
        // move after it. A stand-in that only had to drop the annotation also ends an open run: it exists
        // because the generator marked a move this buffer does not deposit for, and the fan must not wait
        // for the next stored boundary. Everything else keeps the deferred resolution it always had.
        if (line->deposits_material && wall_fan_tier != wall_fan_tier_request) {
            wall_fan_tier = wall_fan_tier_request;
            need_set_fan = true;
        }
        const bool  seam_marked     = (line->type & CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_FAN) != 0;
        const size_t seam_strip_only = CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_ANCHOR | CoolingLine::TYPE_EXTERNAL_BRIDGE_SEAM_STRIP;
        if (seam_fan_active != seam_marked &&
            (seam_marked || (line->type & seam_strip_only) == seam_strip_only ||
             (line->type & external_bridge_seam_boundary_mask()) != 0)) {
            seam_fan_active = seam_marked;
            if (line->type & CoolingLine::TYPE_BELT_BAND_START) {
                // The band writes its own (off) fan just below; resolving again here would pulse the
                // previous speed in between.
            } else if (line->type & CoolingLine::TYPE_DEPOSIT) {
                // Only when the filament actually has an external bridge fan to give: with -1, with the
                // force-overhang switch off or under a layer gate the seam is inert and must not write.
                if (external_bridge_fan_control) {
                    need_set_fan = true;
                    apply_fan_requests();
                }
            } else if (external_bridge_fan_control) {
                // A marker resolves after its own text, exactly as it always did. An inert seam never wrote
                // a command of its own, so there is nothing to take back and nothing to flush.
                need_set_fan = true;
            }
        }
        if (line->deposits_material && need_set_fan)
            apply_fan_requests();
        if (line->type & CoolingLine::TYPE_SET_TOOL) {
            const unsigned int new_extruder = line->extruder_id;
            {
                if (new_extruder != m_current_extruder) {
                    // The requests belong to the generator's markers, which keep a role region open across a
                    // tool change, so they are left exactly as they are: only what the fan does with them
                    // changes with the filament. In a layer where an external bridge was taken over, resolve
                    // the role once for the new filament instead of writing the base speed and pulsing it
                    // through the region; every other layer keeps the old tool change behaviour.
                    const bool roles_open = wall_fan_tier_request != 0 || wall_fan_tier != 0 || (layer_external_bridge_used &&
                        (fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START] ||
                         fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START] ||
                         fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START]));
                    m_current_extruder = new_extruder;
                    if (roles_open) {
                        change_extruder_set_fan(false, true);
                        // An empty wall interval must not activate its pending tier at a tool change.
                        need_set_fan = wall_fan_tier != 0 || layer_external_bridge_used;
                    } else {
                        change_extruder_set_fan(true, true);
                        if (m_belt_band_active)
                            need_set_fan = true;
                    }
                }
            }
            new_gcode.append(line_start, line_end - line_start);
        } else if (line->type & CoolingLine::TYPE_WALL_FAN_START) {
            // BEGIN describes the next wall deposits, not its feedrate owner or travel.
            wall_fan_tier_request = line->overhang_tier;
        } else if (line->type & CoolingLine::TYPE_WALL_FAN_END) {
            wall_fan_tier_request = 0;
            // Keep adjacent requests merged; an empty interval never acquired the fan.
            const bool adjacent_start = line_index + 1 < lines.size() &&
                (lines[line_index + 1]->type & CoolingLine::TYPE_WALL_FAN_START) &&
                line_end == gcode.c_str() + lines[line_index + 1]->line_start;
            if (wall_fan_tier != 0 && !adjacent_start) {
                wall_fan_tier = 0;
                need_set_fan = true;
            }
        } else if (line->type & CoolingLine::TYPE_OVERHANG_FAN_START) {
            // ORCA: tiered overhang fan speed. The marker names the overlap bracket it opens. A bracket
            // whose key is a real value starts even when the plain overhang speed would not win the layer
            // fan - the tier value is used as it is, the way an external bridge fan is - while a plain
            // marker, or one whose key is -1, keeps the rules the overhang channel always had.
            const int  tier       = int(line->overhang_tier);
            const int  tier_speed = tier != 0 ? tier_fan_speed[tier - 1] : -1;
            const bool starts     = tier_speed >= 0 ?
                (layer_external_bridge_used ? overhang_role_gated : overhang_bridge_fan_enabled) :
                overhang_starts;
            if (starts && (! fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START] ||
                           overhang_tier_request != tier)) {
                need_set_fan = true;
                fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START] = true;
                overhang_tier_request = tier;
           }
        } else if (line->type & CoolingLine::TYPE_OVERHANG_FAN_END) {
            // A tiered END releases its acquired request even below the layer fan. Keep the
            // pre-existing, untiered tool-change fallback unchanged when this feature is absent.
            if ((overhang_tier_request != 0 || layer_external_bridge_used || overhang_fan_control) &&
                fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_OVERHANG_FAN_START] = false;
            }
            // ORCA: tiered overhang fan speed. No bracket is open once its region is.
            overhang_tier_request = 0;
            // A tier change closes its bracket and opens the next: when the very next line opens the
            // overhang channel on another bracket again, the fan steps straight from the closed
            // bracket's speed to the opened one and never dips to the layer fan in between. The gate
            // below is the same one that start will be judged by, and it cannot change across two
            // adjacent comment lines. Everywhere else (the last bracket of the layer included) the
            // close hands the fan back to the layer speed exactly as it always did.
            bool next_tier_start = false;
            if (line_index + 1 < lines.size()) {
                const CoolingLine *next_line = lines[line_index + 1];
                if ((next_line->type & CoolingLine::TYPE_OVERHANG_FAN_START) && next_line->overhang_tier != 0) {
                    const int next_tier_speed = tier_fan_speed[next_line->overhang_tier - 1];
                    next_tier_start = next_tier_speed >= 0 ?
                        (layer_external_bridge_used ? overhang_role_gated : overhang_bridge_fan_enabled) :
                        overhang_starts;
                }
            }
            if (! next_tier_start)
                need_set_fan = true;
        } else if (line->type & CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START) { // ORCA: separate external bridge fan speed
            if (external_bridge_fan_control && !fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START]) {
                need_set_fan = true;
                fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START] = true;
                layer_external_bridge_used = true;
            }
        } else if (line->type & CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_END) { // ORCA: separate external bridge fan speed
            // Only an open request can be closed, and only closing one has to re-emit the fan: a bridge
            // that was never taken over leaves the fan where the other requests put it.
            if (fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_EXTERNAL_BRIDGE_FAN_START] = false;
                need_set_fan = true;
            }
        } else if (line->type & CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START) { // ORCA: Add support for separate internal bridge fan speed control
            if (internal_starts && !fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START]) {
                need_set_fan = true;
                fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START] = true;
           }
        } else if (line->type & CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_END) { // ORCA: Add support for separate internal bridge fan speed control
            if ((layer_external_bridge_used || internal_bridge_fan_control) &&
                fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_INTERNAL_BRIDGE_FAN_START] = false;
            }
            need_set_fan = true;
        } else if (line->type & CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START) {
            if (supp_interface_fan_control && !fan_speed_change_requests[CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START] = true;
                need_set_fan = true;
            }
        } else if (line->type & CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_END) {
            if (supp_interface_fan_control && fan_speed_change_requests[CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_SUPPORT_INTERFACE_FAN_START] = false;
            }
            need_set_fan = true;
        } else if (line->type & CoolingLine::TYPE_IRONING_FAN_START) {
            if (ironing_fan_control && !fan_speed_change_requests[CoolingLine::TYPE_IRONING_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_IRONING_FAN_START] = true;
                need_set_fan = true;
            }
        } else if (line->type & CoolingLine::TYPE_IRONING_FAN_END) {
            if (ironing_fan_control && fan_speed_change_requests[CoolingLine::TYPE_IRONING_FAN_START]) {
                fan_speed_change_requests[CoolingLine::TYPE_IRONING_FAN_START] = false;
            }
            need_set_fan = true;
        } else if (line->type & CoolingLine::TYPE_FORCE_RESUME_FAN) {
            if (m_fan_speed != -1) {
                fan_speed_change_requests[CoolingLine::TYPE_FORCE_RESUME_FAN] = true;
                defer_wall_resume = wall_fan_tier_request != 0 || wall_fan_tier != 0;
                need_set_fan = true;
            }
            if (m_additional_fan_speed != -1 && m_config.auxiliary_fan.value)
                new_gcode += GCodeWriter::set_additional_fan(m_additional_fan_speed, m_config.sync_auxiliary_fan_to_second_fan.value);
        }
        else if (line->type & CoolingLine::TYPE_BELT_BAND_START) {
            m_belt_band_active = true;
            need_set_fan       = true;
        } else if (line->type & CoolingLine::TYPE_BELT_BAND_END) {
            m_belt_band_active = false;
            need_set_fan       = true;
        }
        else if (line->type & CoolingLine::TYPE_EXTRUDE_END) {
            // Just remove this comment.
        } else if (line->type & (CoolingLine::TYPE_ADJUSTABLE | CoolingLine::TYPE_EXTERNAL_PERIMETER | CoolingLine::TYPE_WIPE | CoolingLine::TYPE_HAS_F)) {
            // Find the start of a comment, or roll to the end of line.
            const char *end = line_start;
            for (; end < line_end && *end != ';'; ++ end);
            // Find the 'F' word.
            const char *fpos            = strstr(line_start + 2, " F") + 2;
            int         new_feedrate    = current_feedrate;
            // Modify the F word of the current G-code line.
            bool        modify          = false;
            // Remove the F word from the current G-code line.
            bool        remove          = false;
            assert(fpos != nullptr);
            new_feedrate = line->slowdown ? int(floor(60. * line->feedrate + 0.5)) : atoi(fpos);
            if (new_feedrate == current_feedrate) {
                // No need to change the F value.
                if ((line->type & (CoolingLine::TYPE_ADJUSTABLE | CoolingLine::TYPE_EXTERNAL_PERIMETER | CoolingLine::TYPE_WIPE)) || line->length == 0.)
                    // Feedrate does not change and this line does not move the print head. Skip the complete G-code line including the G-code comment.
                    end = line_end;
                else
                    // Remove the feedrate from the G0/G1 line. The G-code line may become empty!
                    remove = true;
            } else if (line->slowdown) {
                // The F value will be overwritten.
                modify = true;
            } else {
                // The F value is different from current_feedrate, but not slowed down, thus the G-code line will not be modified.
                // Emit the line without the comment.
                new_gcode.append(line_start, end - line_start);
                current_feedrate = new_feedrate;
            }
            if (modify || remove) {
                if (modify) {
                    // Replace the feedrate.
                    new_gcode.append(line_start, fpos - line_start);
                    current_feedrate = new_feedrate;
                    char buf[64];
                    sprintf(buf, "%d", int(current_feedrate));
                    new_gcode += buf;
                } else {
                    // Remove the feedrate word.
                    const char *f = fpos;
                    // Roll the pointer before the 'F' word.
                    for (f -= 2; f > line_start && (*f == ' ' || *f == '\t'); -- f);

                    if ((f - line_start == 1) && *line_start == 'G' && (*f == '1' || *f == '0')) {
                        // BBS: only remain "G1" or "G0" of this line after remove 'F' part, don't save
                    } else {
                        // Append up to the F word, without the trailing whitespace.
                        new_gcode.append(line_start, f - line_start + 1);
                    }
                }
                // Skip the non-whitespaces of the F parameter up the comment or end of line.
                for (; fpos != end && *fpos != ' ' && *fpos != ';' && *fpos != '\n'; ++ fpos);
                // Append the rest of the line without the comment.
                if (fpos < end)
                    // The G-code line is not empty yet. Emit the rest of it.
                    new_gcode.append(fpos, end - fpos);
                else if (remove && new_gcode == "G1") {
                    // The G-code line only contained the F word, now it is empty. Remove it completely including the comments.
                    new_gcode.resize(new_gcode.size() - 2);
                    end = line_end;
                }
            }
            // Process the rest of the line.
            if (end < line_end) {
                if (line->type & (CoolingLine::TYPE_ADJUSTABLE | CoolingLine::TYPE_EXTERNAL_PERIMETER | CoolingLine::TYPE_WIPE)) {
                    // Process comments, remove ";_EXTRUDE_SET_SPEED", ";_EXTERNAL_PERIMETER", ";_WIPE"
                    std::string comment(end, line_end);
                    boost::replace_all(comment, ";_EXTRUDE_SET_SPEED", "");
                    if (line->type & CoolingLine::TYPE_EXTERNAL_PERIMETER)
                        boost::replace_all(comment, ";_EXTERNAL_PERIMETER", "");
                    if (line->type & CoolingLine::TYPE_WIPE)
                        boost::replace_all(comment, ";_WIPE", "");
                    new_gcode += comment;
                } else {
                    // Just attach the rest of the source line.
                    new_gcode.append(end, line_end - end);
                }
            }
        } else {
            new_gcode.append(line_start, line_end - line_start);
        }

        if (need_set_fan)
            apply_fan_requests();
    }
    const char *gcode_end = gcode.c_str() + gcode.size();
    if (pos < gcode_end)
        new_gcode.append(pos, gcode_end - pos);

    return new_gcode;
}

} // namespace Slic3r
