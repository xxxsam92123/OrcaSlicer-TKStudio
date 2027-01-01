#ifndef slic3r_GCode_PressureEqualizer_hpp_
#define slic3r_GCode_PressureEqualizer_hpp_

#include "../ExtrusionEntity.hpp"
#include "../PrintConfig.hpp"
#include <string>
#include <cstddef>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cassert>

#include <queue>

namespace Slic3r {

struct LayerResult;

class GCodeG1Formatter;

//#define PRESSURE_EQUALIZER_STATISTIC
//#define PRESSURE_EQUALIZER_DEBUG

// Processes a G-code. Finds changes in the volumetric extrusion speed and adjusts the transitions
// between these paths to limit fast changes in the volumetric extrusion speed.
class PressureEqualizer
{
public:
    PressureEqualizer() = delete;
    // Orca: `overhang_metadata` says whether the G-code carries overhang metadata comments, which then stay out of the
    // look-back windows. Without it, comments that look like them are ordinary lines. `bbl_tags` picks the tag family
    // the G-code is written with.
    explicit PressureEqualizer(const Slic3r::GCodeConfig &config, bool overhang_metadata, bool bbl_tags);
    ~PressureEqualizer() = default;

    // Process a next batch of G-code lines.
    // The last LayerResult must be LayerResult::make_nop_layer_result() because it always returns GCode for the previous layer.
    // When process_layer is called for the first layer, then LayerResult::make_nop_layer_result() is returned.
    LayerResult process_layer(LayerResult &&input);
private:

    void process_layer(const std::string &gcode);

#ifdef PRESSURE_EQUALIZER_STATISTIC
    struct Statistics
    {
        void reset()
        {
            volumetric_extrusion_rate_min = std::numeric_limits<float>::max();
            volumetric_extrusion_rate_max = 0.f;
            volumetric_extrusion_rate_avg = 0.f;
            extrusion_length              = 0.f;
        }
        void update(float volumetric_extrusion_rate, float length)
        {
            volumetric_extrusion_rate_min  = std::min(volumetric_extrusion_rate_min, volumetric_extrusion_rate);
            volumetric_extrusion_rate_max  = std::max(volumetric_extrusion_rate_max, volumetric_extrusion_rate);
            volumetric_extrusion_rate_avg += volumetric_extrusion_rate * length;
            extrusion_length              += length;
        }
        float volumetric_extrusion_rate_min;
        float volumetric_extrusion_rate_max;
        float volumetric_extrusion_rate_avg;
        float extrusion_length;
    };

    struct Statistics m_stat;
#endif

    // Private configuration values
    // How fast could the volumetric extrusion rate increase / decrase? mm^3/sec^2
    struct ExtrusionRateSlope {
        float positive;
        float negative;
    };
    ExtrusionRateSlope              m_max_volumetric_extrusion_rate_slopes[size_t(ExtrusionRole::erCount)];
    float                           m_max_volumetric_extrusion_rate_slope_positive = 0.f;
    float                           m_max_volumetric_extrusion_rate_slope_negative = 0.f;

    // Configuration extracted from config.
    // Area of the crossestion of each filament. Necessary to calculate the volumetric flow rate.
    std::vector<float>              m_filament_crossections;

    // Internal data.
    // X,Y,Z,E,F
    float                           m_current_pos[5];
    // High precision extrusion axis accumulator (double) so large cumulative E values keep
    // the small deltas of subdivided short segments.
    double                          m_current_e = 0.0;
    size_t                          m_current_extruder;
    ExtrusionRole     m_current_extrusion_role;
    bool                            m_retracted;
    bool                            m_use_relative_e_distances;
    bool                            m_high_precision;

    // Maximum segment length to split a long segment if the initial and the final flow rate differ.
    // Smaller value means a smoother transition between two different flow rates.
    float                           m_max_segment_length;
    // Minimum length of a piece a modified short segment may be split into.
    // Only used when a short segment is modified by a non-trivial extrusion rate change.
    float                           m_min_segment_length = 0.2f;
    static constexpr size_t         MAX_SHORT_SEGMENT_SPLITS = 8;

    // Apply ERS only on external perimeters and overhangs
    bool                           m_extrusion_rate_smoothing_external_perimeter_only = false;

    // Active arc plane (17 = XY, 18 = ZX, 19 = YZ) and whether G90.1 absolute I/J is active.
    // Arcs outside the XY plane or with absolute I/J are passed through unchanged.
    int                             m_arc_plane = 17;
    bool                            m_use_absolute_ij = false;

    // Indicate if extrude set speed block was opened using the tag ";_EXTRUDE_SET_SPEED"
    // or not (not opened, or it was closed using the tag ";_EXTRUDE_END").
    bool                            opened_extrude_set_speed_block = false;

    enum GCodeLineType {
        GCODELINETYPE_INVALID,
        GCODELINETYPE_NOOP,
        GCODELINETYPE_OTHER,
        GCODELINETYPE_RETRACT,
        GCODELINETYPE_UNRETRACT,
        GCODELINETYPE_TOOL_CHANGE,
        GCODELINETYPE_MOVE,
        GCODELINETYPE_EXTRUDE,
    };

    struct GCodeLine
    {
        GCodeLine() : 
            type(GCODELINETYPE_INVALID),
            raw_length(0),
            modified(false),
            extruder_id(0), 
            volumetric_extrusion_rate(0.f), 
            volumetric_extrusion_rate_start(0.f), 
            volumetric_extrusion_rate_end(0.f) 
            {}

        bool        moving_xy()     const {
            if (is_arc)
                return arc_length > 0.f;
            return fabs(pos_end[0] - pos_start[0]) > 0.f || fabs(pos_end[1] - pos_start[1]) > 0.f;
        }
        bool        moving_z ()     const { return fabs(pos_end[2] - pos_start[2]) > 0.f; }
        bool        extruding()     const { return type == GCODELINETYPE_EXTRUDE && moving_xy() && e_end > e_start; }
        bool        retracting()    const { return e_end < e_start; }
        bool        deretracting()  const { return ! moving_xy() && e_end > e_start; }

        float       dist_xy2()      const { return (pos_end[0] - pos_start[0]) * (pos_end[0] - pos_start[0]) + (pos_end[1] - pos_start[1]) * (pos_end[1] - pos_start[1]); }
        float       dist_xyz2()     const { return (pos_end[0] - pos_start[0]) * (pos_end[0] - pos_start[0]) + (pos_end[1] - pos_start[1]) * (pos_end[1] - pos_start[1]) + (pos_end[2] - pos_start[2]) * (pos_end[2] - pos_start[2]); }
        float       dist_xy()       const { return is_arc ? arc_length : sqrt(dist_xy2()); }
        float       dist_xyz()      const { return is_arc ? arc_length : sqrt(dist_xyz2()); }
        float       path_length()   const { return is_arc ? arc_length : dist_xyz(); }
        float       dist_e()        const { return float(fabs(e_end - e_start)); }

        float       feedrate()      const { return pos_end[4]; }
        float       time()          const { return dist_xyz() / feedrate(); }
        float       time_inv()      const { return feedrate() / dist_xyz(); }
        float       volumetric_correction_avg() const { 
        // Orca: cap the correction to 0.05 - 1.00000001 to avoid zero feedrate
            float avg_correction = std::max(0.05f,0.5f * (volumetric_extrusion_rate_start + volumetric_extrusion_rate_end) / volumetric_extrusion_rate); 
            assert(avg_correction > 0.f);
            assert(avg_correction <= 1.00000001f);
            return avg_correction;
        }

        GCodeLineType type;

        // We try to keep the string buffer once it has been allocated, so it will not be reallocated over and over.
        std::vector<char>   raw;
        size_t              raw_length;
        // If modified, the raw text has to be adapted by the new extrusion rate,
        // or maybe the line needs to be split into multiple lines.
        bool                modified;

        // X,Y,Z,E,F. Storing the state of the currently active extruder only.
        float       pos_start[5];
        float       pos_end[5];
        // High precision E at the start / end of the segment (double, keeps small deltas at
        // large cumulative E values). The float pos_start/pos_end E entries mirror these.
        double      e_start = 0.0;
        double      e_end   = 0.0;
        // Was the axis found on the G-code line? X,Y,Z,E,F
        bool        pos_provided[5];

        // Index of the active extruder.
        size_t      extruder_id;
        // Extrusion role of this segment.
        ExtrusionRole extrusion_role;

        // Current volumetric extrusion rate.
        float       volumetric_extrusion_rate;
        // Volumetric extrusion rate at the start of this segment.
        float       volumetric_extrusion_rate_start;
        // Volumetric extrusion rate at the end of this segment.
        float       volumetric_extrusion_rate_end;

        // Volumetric extrusion rate slope limiting this segment.
        // If set to zero, the slope is unlimited.
        float       max_volumetric_extrusion_rate_slope_positive;
        float       max_volumetric_extrusion_rate_slope_negative;

        bool        adjustable_flow       = false;

        bool        extrude_set_speed_tag = false;
        bool        extrude_end_tag       = false;

        // Orca: Overhang metadata lines written before this line, with their line ends.
        std::string overhang_metadata;

        // Arc geometry (G2/G3). Valid only when is_arc is true.
        bool        is_arc           = false;
        bool        arc_ccw          = false;
        float       arc_center[2]    = { 0.f, 0.f };
        float       arc_radius       = 0.f;
        float       arc_start_angle  = 0.f;
        float       arc_sweep        = 0.f;
        float       arc_length       = 0.f;
    };

    // Orca: Whether overhang metadata comments are recognised, and those waiting for the line they precede.
    bool        m_overhang_metadata_enabled;
    bool        m_bbl_tags;
    std::string m_overhang_metadata;

    // Output buffer will only grow. It will not be reallocated over and over.
    std::vector<char>               output_buffer;
    size_t                          output_buffer_length;
    size_t                          output_buffer_prev_length;

#ifdef PRESSURE_EQUALIZER_DEBUG
    // For debugging purposes. Index of the G-code line processed.
    size_t                          line_idx;
#endif

    bool process_line(const char *line, const char *line_end, GCodeLine &buf);
    long advance_segment_beyond_small_gap(long idx_cur_pos);
    void output_gcode_line(size_t line_idx);
    // Number of pieces a modified segment is split into for a rate change of `rate_delta` (mm3/min)
    // from/to a nominal rate. Short segments below the segment length are split according to
    // m_min_segment_length when the rate change is non-trivial.
    size_t num_segments_for_length(double length, double rate_delta, double nominal_rate) const;

    // Go back from the current circular_buffer_pos and lower the feedtrate to decrease the slope of the extrusion rate changes.
    // Then go forward and adjust the feedrate to decrease the slope of the extrusion rate changes.
    void adjust_volumetric_rate(size_t first_line_idx, size_t last_line_idx);

    // Push the text to the end of the output_buffer.
    inline void push_to_output(GCodeG1Formatter &formatter);
    inline void push_to_output(const std::string &text, bool add_eol);
    inline void push_to_output(const char *text, size_t len, bool add_eol = true);
    // Push a G-code line to the output.
    void push_line_to_output(size_t line_idx, float new_feedrate, const char *comment);

public:
    std::queue<LayerResult*> m_layer_results;

    std::vector<GCodeLine> m_gcode_lines;
};

} // namespace Slic3r

#endif /* slic3r_GCode_PressureEqualizer_hpp_ */
