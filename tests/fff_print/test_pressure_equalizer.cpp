#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/GCode/PressureEqualizer.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <ios>
#include <map>
#include <math.h>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace Slic3r;

namespace {

constexpr double FILAMENT_AREA_175 = M_PI * (1.75 * 0.5) * (1.75 * 0.5);

GCodeConfig make_config(bool relative_e, double slope = 50.0, double segment_length = 3.0,
                        double min_segment_length = 0.2, bool external_only = false,
                        bool high_precision = false)
{
    GCodeConfig config;
    config.use_relative_e_distances.value = relative_e;
    config.high_precision_gcode.value = high_precision;
    config.filament_diameter.values = { 1.75 };
    config.max_volumetric_extrusion_rate_slope.value = slope;
    config.max_volumetric_extrusion_rate_slope_segment_length.value = segment_length;
    config.extrusion_rate_smoothing_min_segment_length.value = min_segment_length;
    config.extrusion_rate_smoothing_external_perimeter_only.value = external_only;
    return config;
}

std::string run_layer(const GCodeConfig &config, const std::string &gcode)
{
    PressureEqualizer equalizer(config);
    LayerResult first;
    first.gcode = gcode;
    first.layer_id = 0;
    (void) equalizer.process_layer(std::move(first));
    return equalizer.process_layer(LayerResult::make_nop_layer_result()).gcode;
}

struct ParsedLine {
    std::string command;
    std::map<char, double> words;
};

bool parse_move_line(const std::string &line, ParsedLine &parsed)
{
    std::string code = line;
    const size_t comment = code.find(';');
    if (comment != std::string::npos)
        code.resize(comment);
    std::istringstream input(code);
    std::string token;
    if (!(input >> token))
        return false;
    if (token.size() < 2 || token[0] != 'G')
        return false;
    parsed.command = token;
    parsed.words.clear();
    while (input >> token) {
        if (token.size() < 2 || !std::isalpha(static_cast<unsigned char>(token[0])))
            continue;
        try {
            parsed.words[token[0]] = std::stod(token.substr(1));
        } catch (...) {
            return false;
        }
    }
    return true;
}

struct CollectedMove {
    std::string command;
    std::map<char, double> words;
    double feedrate = 0.0;
};

std::vector<CollectedMove> collect_moves(const std::string &gcode)
{
    std::vector<CollectedMove> moves;
    double current_feedrate = 0.0;
    std::istringstream input(gcode);
    std::string line;
    while (std::getline(input, line)) {
        ParsedLine parsed;
        if (!parse_move_line(line, parsed))
            continue;
        if (parsed.command == "G1" && parsed.words.count('F'))
            current_feedrate = parsed.words['F'];
        const bool has_xy = parsed.words.count('X') || parsed.words.count('Y');
        const bool is_move = (parsed.command == "G1" || parsed.command == "G2" || parsed.command == "G3") &&
                             has_xy && parsed.words.count('E');
        if (is_move) {
            CollectedMove move;
            move.command = parsed.command;
            move.words = parsed.words;
            move.feedrate = current_feedrate;
            moves.push_back(std::move(move));
        }
    }
    return moves;
}

std::vector<std::string> split_lines(const std::string &gcode)
{
    std::vector<std::string> lines;
    std::istringstream input(gcode);
    std::string line;
    while (std::getline(input, line))
        lines.push_back(line);
    return lines;
}

std::map<char, size_t> max_decimals_for_command(const std::string &gcode, const std::string &command)
{
    std::map<char, size_t> decimals;
    std::istringstream input(gcode);
    std::string line;
    while (std::getline(input, line)) {
        ParsedLine parsed;
        if (!parse_move_line(line, parsed) || parsed.command != command)
            continue;
        const size_t comment = line.find(';');
        std::istringstream words(comment == std::string::npos ? line : line.substr(0, comment));
        std::string token;
        words >> token; // command
        while (words >> token) {
            if (token.size() < 2 || !std::isalpha(static_cast<unsigned char>(token[0])))
                continue;
            const char axis = token[0];
            const size_t dot = token.find('.');
            const size_t digits = dot == std::string::npos ? 0 : token.size() - dot - 1;
            decimals[axis] = std::max(decimals[axis], digits);
        }
    }
    return decimals;
}

double arc_sweep_angle(double sx, double sy, double ex, double ey, double cx, double cy, bool ccw)
{
    if (std::hypot(ex - sx, ey - sy) < 1e-4)
        return 2.0 * M_PI;
    const double a0 = std::atan2(sy - cy, sx - cx);
    const double a1 = std::atan2(ey - cy, ex - cx);
    double delta = a1 - a0;
    if (ccw) {
        while (delta <= 0.0)
            delta += 2.0 * M_PI;
    } else {
        while (delta >= 0.0)
            delta -= 2.0 * M_PI;
    }
    return std::fabs(delta);
}

std::string coord(double value)
{
    std::ostringstream out;
    out << std::fixed << std::setprecision(3) << value;
    return out.str();
}

std::string e_word(double value)
{
    std::ostringstream out;
    out << std::fixed << std::setprecision(6) << value;
    return out.str();
}

std::string arc_split_input(int role, bool relative_e, bool with_z = false)
{
    const double arc_extrusion = 0.07 * (10.0 * M_PI);
    const double e_before_arc = 0.70;
    std::ostringstream input;
    input << "G92 E0\n"
          << ";_EXTRUSION_ROLE:" << role << "\n"
          << "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
          << "G1 X10.000 Y0.000 E" << e_word(0.35) << "\n"
          << "G1 X20.000 Y0.000 E" << e_word(relative_e ? 0.35 : e_before_arc) << "\n"
          << "G2 X40.000 Y0.000 ";
    if (with_z)
        input << "Z1.500 ";
    input << "I10.000 J0.000 E" << e_word(relative_e ? arc_extrusion : e_before_arc + arc_extrusion) << "\n"
          << "G1 X50.000 Y0.000 E" << e_word(relative_e ? 0.35 : e_before_arc + arc_extrusion + 0.35) << "\n"
          << ";_EXTRUDE_END\n";
    return input.str();
}

struct ArcCheckOptions {
    std::string command = "G2";
    double center_x = 0.0;
    double center_y = 0.0;
    double radius = 0.0;
    double expected_sweep = M_PI;
    bool ccw = false;
    bool relative_e = true;
    double e_before_arc = 0.0;
    double arc_extrusion = 0.0;
    double geometry_tolerance = 0.02;
    double e_tolerance = 0.002;
    bool expect_z = false;
    double z_start = 0.0;
    double z_end = 0.0;
    double max_subarc_length = 0.0;
    double max_rate_slope = 0.0; // internal units mm^3/min^2; 0 disables the check
};

struct ArcCheckResult {
    size_t count = 0;
    double last_x = 0.0;
    double last_y = 0.0;
    double sum_sweep = 0.0;
    double sum_e = 0.0;
    double max_rate_slope_seen = 0.0;
    std::vector<double> feeds;
    std::vector<double> z_values;
    std::vector<double> e_values; // raw E words
    std::vector<double> lengths;
};

ArcCheckResult check_arcs(const std::vector<CollectedMove> &moves, const ArcCheckOptions &options)
{
    ArcCheckResult result;
    double cur_x = 0.0;
    double cur_y = 0.0;
    double previous_e = options.e_before_arc;
    double previous_rate = 0.0;
    double previous_time = 0.0;
    for (const CollectedMove &move : moves) {
        const bool target = move.command == options.command && move.words.count('X') && move.words.count('Y') &&
                            move.words.count('I') && move.words.count('J') && move.words.count('E');
        if (!target) {
            if ((move.command == "G1" || move.command == "G2" || move.command == "G3") &&
                move.words.count('X')) {
                cur_x = move.words.at('X');
                if (move.words.count('Y'))
                    cur_y = move.words.at('Y');
            }
            continue;
        }
        CHECK(move.words.count('F') == 0);
        const double x = move.words.at('X');
        const double y = move.words.at('Y');
        const double cx = cur_x + move.words.at('I');
        const double cy = cur_y + move.words.at('J');
        CHECK_THAT(cx, Catch::Matchers::WithinAbs(options.center_x, options.geometry_tolerance));
        CHECK_THAT(cy, Catch::Matchers::WithinAbs(options.center_y, options.geometry_tolerance));
        CHECK_THAT(std::hypot(cur_x - cx, cur_y - cy),
                   Catch::Matchers::WithinAbs(options.radius, options.geometry_tolerance));
        CHECK_THAT(std::hypot(x - cx, y - cy),
                   Catch::Matchers::WithinAbs(options.radius, options.geometry_tolerance));

        const double sweep = arc_sweep_angle(cur_x, cur_y, x, y, cx, cy, options.ccw);
        const double subarc_length = options.radius * sweep;
        if (options.max_subarc_length > 0.0)
            CHECK(subarc_length <= options.max_subarc_length + 0.05);

        const double e_value = move.words.at('E');
        const double e_delta = options.relative_e ? e_value : e_value - previous_e;
        if (!options.relative_e)
            previous_e = e_value;
        CHECK_THAT(e_delta, Catch::Matchers::WithinAbs(options.arc_extrusion * sweep / options.expected_sweep,
                                                       options.e_tolerance));

        if (options.expect_z) {
            REQUIRE(move.words.count('Z'));
            const double z = move.words.at('Z');
            const double cumulative_sweep = result.sum_sweep + sweep;
            const double expected_z = options.z_start +
                                      (options.z_end - options.z_start) * cumulative_sweep / options.expected_sweep;
            CHECK_THAT(z, Catch::Matchers::WithinAbs(expected_z, 0.002));
            result.z_values.push_back(z);
        }

        if (move.feedrate > 0.0 && subarc_length > 1e-9) {
            const double piece_rate = FILAMENT_AREA_175 * move.feedrate * (e_delta / subarc_length);
            const double piece_time = subarc_length / move.feedrate; // minutes
            if (previous_time > 0.0) {
                const double slope = std::fabs(piece_rate - previous_rate) /
                                     (0.5 * (piece_time + previous_time));
                result.max_rate_slope_seen = std::max(result.max_rate_slope_seen, slope);
            }
            previous_rate = piece_rate;
            previous_time = piece_time;
        }

        result.sum_sweep += sweep;
        result.sum_e += e_delta;
        result.feeds.push_back(move.feedrate);
        result.e_values.push_back(e_value);
        result.lengths.push_back(subarc_length);
        result.last_x = x;
        result.last_y = y;
        ++result.count;
        cur_x = x;
        cur_y = y;
    }
    if (options.max_rate_slope > 0.0)
        CHECK(result.max_rate_slope_seen <= options.max_rate_slope * 1.5);
    return result;
}

std::string short_gcode(double length, double short_extrusion)
{
    std::ostringstream input;
    input << ";_EXTRUSION_ROLE:1\n"
          << "G1 F600 ;_EXTRUDE_SET_SPEED\n"
          << "G1 X10.000 Y0.000 E0.17500\n"
          << "G1 X20.000 Y0.000 E0.17500\n"
          << "G1 X" << coord(20.0 + length) << " Y0.000 E" << e_word(short_extrusion) << "\n"
          << "G1 X" << coord(30.0 + length) << " Y0.000 E0.17500\n"
          << ";_EXTRUDE_END\n";
    return input.str();
}

} // namespace

TEST_CASE("Extrusion rate smoothing does nothing when the rate slope is zero", "[PressureEqualizer][Regression]")
{
    const std::string role_line = ";_EXTRUSION_ROLE:1\n";
    const std::string body =
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.35000\n"
        "G2 X20.000 Y0.000 I5.000 J0.000 E0.70000 ; arc comment\n"
        "G3 X30.000 Y0.000 I5.000 J0.000 E1.05000\n"
        "G1 X40.000 Y0.000 E1.40000\n"
        ";_EXTRUDE_END\n";

    const std::string output = run_layer(make_config(true, 0.0), role_line + body);
    // The equalizer consumes the extrusion role marker, everything else is untouched.
    CHECK(output == body);
}

TEST_CASE("An unmodified arc is passed through byte-for-byte with its comment intact", "[PressureEqualizer][Arc]")
{
    const std::string speed_line = "G1 F6000 ;_EXTRUDE_SET_SPEED";
    const std::string slow_line = "G1 X10.000 Y0.000 E0.35000";
    const std::string arc_line = "G2 X20.000 Y0.000 I5.000 J0.000 E0.70000 ; keep this arc comment";
    const std::string input =
        ";_EXTRUSION_ROLE:1\n" +
        speed_line + "\n" +
        slow_line + "\n" +
        arc_line + "\n"
        "G1 X30.000 Y0.000 E1.05000\n"
        ";_EXTRUDE_END\n";

    const std::vector<std::string> lines = split_lines(run_layer(make_config(true), input));
    REQUIRE(lines.size() == 5);
    CHECK(lines[0] == speed_line);
    CHECK(lines[1] == slow_line);
    CHECK(lines[2] == arc_line);
    size_t arc_occurrences = 0;
    for (const std::string &line : lines)
        if (line == arc_line)
            ++arc_occurrences;
    CHECK(arc_occurrences == 1);
}

TEST_CASE("Short straight segments split according to the minimum piece length", "[PressureEqualizer]")
{
    const auto [length, segment_length, min_segment_length, expected_pieces] =
        GENERATE(table<double, double, double, size_t>({
            { 0.5, 3.0, 0.2, 2 },
            { 1.0, 3.0, 0.2, 5 },
            { 2.0, 3.0, 0.2, 8 },   // capped at 8 pieces
            { 0.5, 3.0, 0.05, 8 },  // lower clamp/floor -> capped at 8
            { 2.0, 3.0, 2.0, 2 },   // upper clamp to 1.0 mm
            { 1.5, 3.0, 0.5, 3 },   // custom minimum
        }));
    CAPTURE(length, segment_length, min_segment_length, expected_pieces);

    const double short_extrusion = 0.035 * length;
    const std::vector<CollectedMove> moves =
        collect_moves(run_layer(make_config(true, 50.0, segment_length, min_segment_length),
                                short_gcode(length, short_extrusion)));

    std::vector<CollectedMove> pieces;
    double total_e = 0.0;
    for (const CollectedMove &move : moves) {
        if (move.command != "G1" || !move.words.count('X') || !move.words.count('E'))
            continue;
        total_e += move.words.at('E');
        const double x = move.words.at('X');
        if (x > 20.0 + 1e-4 && x <= 20.0 + length + 1e-4)
            pieces.push_back(move);
    }

    REQUIRE(pieces.size() == expected_pieces);
    CHECK_THAT(total_e, Catch::Matchers::WithinAbs(0.525 + short_extrusion, 1e-4));

    double previous_x = 20.0;
    double previous_f = 0.0;
    double previous_rate = 0.0;
    double previous_time = 0.0;
    std::vector<double> distinct_feeds;
    const double expected_piece_length = length / double(expected_pieces);
    const double expected_piece_e = short_extrusion / double(expected_pieces);
    double max_slope = 0.0;
    for (const CollectedMove &piece : pieces) {
        const double x = piece.words.at('X');
        const double piece_length = x - previous_x;
        const double piece_e = piece.words.at('E');
        // Endpoints are written with 3 decimals, so allow half of the last digit.
        CHECK_THAT(piece_length, Catch::Matchers::WithinAbs(expected_piece_length, 1e-3));
        CHECK_THAT(piece_e, Catch::Matchers::WithinAbs(expected_piece_e, 1e-4));
        CHECK_THAT(piece_e / piece_length, Catch::Matchers::WithinAbs(0.035, 1e-3));
        CHECK(piece.feedrate >= previous_f);
        if (distinct_feeds.empty() || piece.feedrate != distinct_feeds.back())
            distinct_feeds.push_back(piece.feedrate);

        const double piece_rate = FILAMENT_AREA_175 * piece.feedrate * (piece_e / piece_length);
        const double piece_time = piece_length / piece.feedrate;
        if (previous_time > 0.0)
            max_slope = std::max(max_slope, std::fabs(piece_rate - previous_rate) /
                                              (0.5 * (piece_time + previous_time)));
        previous_rate = piece_rate;
        previous_time = piece_time;
        previous_x = x;
        previous_f = piece.feedrate;
    }

    const double start_feed = 300.0;
    const double end_feed = 600.0;
    CHECK(distinct_feeds.size() >= std::min<size_t>(expected_pieces, 3));
    CHECK(std::fabs(pieces.front().feedrate - start_feed) <= 60.0 + 1e-6);
    CHECK(std::fabs(pieces.back().feedrate - end_feed) <= 60.0 + 1e-6);
    CHECK(max_slope <= 50.0 * 3600.0 * 1.5);
}

TEST_CASE("Short split applies at exactly two minimum lengths and not below", "[PressureEqualizer]")
{
    const auto [length, expected_pieces] = GENERATE(table<double, size_t>({
        { 0.4, 2 },
        { 0.39, 1 },
    }));
    CAPTURE(length, expected_pieces);
    const double short_extrusion = 0.035 * length;
    const std::vector<CollectedMove> moves =
        collect_moves(run_layer(make_config(true), short_gcode(length, short_extrusion)));

    std::vector<CollectedMove> pieces;
    double total_e = 0.0;
    for (const CollectedMove &move : moves) {
        if (move.command != "G1" || !move.words.count('X') || !move.words.count('E'))
            continue;
        total_e += move.words.at('E');
        const double x = move.words.at('X');
        if (x > 20.0 + 1e-4 && x <= 20.0 + length + 1e-4)
            pieces.push_back(move);
    }
    REQUIRE(pieces.size() == expected_pieces);
    CHECK_THAT(total_e, Catch::Matchers::WithinAbs(0.525 + short_extrusion, 1e-4));
    CHECK_THAT(pieces.back().words.at('X'), Catch::Matchers::WithinAbs(20.0 + length, 0.02));
    if (expected_pieces == 1) {
        CHECK_THAT(pieces.front().words.at('E'), Catch::Matchers::WithinAbs(short_extrusion, 1e-4));
        // Single average feed rate for the unsplit segment.
        CHECK(pieces.front().feedrate > 300.0);
        CHECK(pieces.front().feedrate < 600.0);
    }
}

TEST_CASE("A modified arc is split into subarcs that keep the circle geometry and conserve extrusion", "[PressureEqualizer][Arc]")
{
    const bool relative_e = GENERATE(false, true);
    CAPTURE(relative_e);
    const double arc_radius = 10.0;
    const double arc_extrusion = 0.07 * (arc_radius * M_PI);

    const std::vector<CollectedMove> moves =
        collect_moves(run_layer(make_config(relative_e), arc_split_input(1, relative_e)));

    ArcCheckOptions options;
    options.command = "G2";
    options.center_x = 30.0;
    options.center_y = 0.0;
    options.radius = arc_radius;
    options.expected_sweep = M_PI;
    options.ccw = false;
    options.relative_e = relative_e;
    options.e_before_arc = relative_e ? 0.0 : 0.70;
    options.arc_extrusion = arc_extrusion;
    options.max_subarc_length = 3.0;
    options.max_rate_slope = 50.0 * 3600.0;
    const ArcCheckResult result = check_arcs(moves, options);

    CHECK(result.count == 12);
    CHECK_THAT(result.last_x, Catch::Matchers::WithinAbs(40.0, 0.02));
    CHECK_THAT(result.last_y, Catch::Matchers::WithinAbs(0.0, 0.02));
    CHECK_THAT(result.sum_sweep, Catch::Matchers::WithinAbs(M_PI, 0.05));
    CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.01));
    REQUIRE(result.feeds.size() == result.count);
    CHECK_THAT(result.feeds.front(), Catch::Matchers::WithinAbs(3300.0, 60.0));
    CHECK(result.feeds.front() > 3000.0 + 60.0);
    CHECK_THAT(result.feeds.back(), Catch::Matchers::WithinAbs(6000.0, 1e-6));
}

TEST_CASE("A modified arc interpolates a Z word across its subarcs", "[PressureEqualizer][Arc]")
{
    const double arc_radius = 10.0;
    const double arc_extrusion = 0.07 * (arc_radius * M_PI);
    const std::vector<CollectedMove> moves =
        collect_moves(run_layer(make_config(true), arc_split_input(1, true, true)));

    ArcCheckOptions options;
    options.command = "G2";
    options.center_x = 30.0;
    options.center_y = 0.0;
    options.radius = arc_radius;
    options.expected_sweep = M_PI;
    options.ccw = false;
    options.relative_e = true;
    options.arc_extrusion = arc_extrusion;
    options.expect_z = true;
    options.z_start = 0.0;
    options.z_end = 1.5;
    options.max_subarc_length = 3.0;
    const ArcCheckResult result = check_arcs(moves, options);

    CHECK(result.count > 1);
    REQUIRE(result.z_values.size() == result.count);
    CHECK(result.z_values.front() > 0.0);
    CHECK_THAT(result.z_values.back(), Catch::Matchers::WithinAbs(1.5, 0.002));
    for (size_t i = 1; i < result.z_values.size(); ++i)
        CHECK(result.z_values[i] >= result.z_values[i - 1]);
}

TEST_CASE("A modified full-circle G3 is split around the whole circle", "[PressureEqualizer][Arc]")
{
    const double arc_radius = 10.0;
    const double arc_extrusion = 0.07 * (2.0 * M_PI * arc_radius);
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n"
        "G1 X20.000 Y0.000 E0.350000\n"
        "G3 X20.000 Y0.000 I0.000 J10.000 E" + e_word(arc_extrusion) + "\n"
        "G1 X30.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::vector<CollectedMove> moves =
        collect_moves(run_layer(make_config(true), input));

    ArcCheckOptions options;
    options.command = "G3";
    options.center_x = 20.0;
    options.center_y = 10.0;
    options.radius = arc_radius;
    options.expected_sweep = 2.0 * M_PI;
    options.ccw = true;
    options.relative_e = true;
    options.arc_extrusion = arc_extrusion;
    options.max_subarc_length = 3.0;
    options.max_rate_slope = 50.0 * 3600.0;
    const ArcCheckResult result = check_arcs(moves, options);

    CHECK(result.count == 22);
    CHECK_THAT(result.last_x, Catch::Matchers::WithinAbs(20.0, 0.02));
    CHECK_THAT(result.last_y, Catch::Matchers::WithinAbs(0.0, 0.02));
    CHECK_THAT(result.sum_sweep, Catch::Matchers::WithinAbs(2.0 * M_PI, 0.05));
    CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.02));
    REQUIRE(result.feeds.size() == result.count);
    CHECK(result.feeds.front() > 3000.0 + 60.0);
    CHECK_THAT(result.feeds.back(), Catch::Matchers::WithinAbs(6000.0, 1e-6));
}

TEST_CASE("A radius-form arc passes through untouched while advancing the position of the next arc", "[PressureEqualizer][Arc][Regression]")
{
    const std::string radius_arc = "G2 X10.500 Y0.000 R20.000 E0.050000";
    const double arc_extrusion = 0.07 * (5.0 * M_PI);
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n" +
        radius_arc + "\n" +
        "G3 X20.500 Y0.000 I5.000 J0.000 E" + e_word(arc_extrusion) + "\n"
        "G1 X30.500 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::string output = run_layer(make_config(true), input);
    CHECK(output.find(radius_arc + "\n") != std::string::npos);
    CHECK(output.find("F60;") == std::string::npos);
    CHECK(split_lines(output).size() >= 5);

    const std::vector<CollectedMove> moves = collect_moves(output);
    ArcCheckOptions options;
    options.command = "G3";
    options.center_x = 15.5;
    options.center_y = 0.0;
    options.radius = 5.0;
    options.expected_sweep = M_PI;
    options.ccw = true;
    options.relative_e = true;
    options.arc_extrusion = arc_extrusion;
    options.max_subarc_length = 3.0;
    const ArcCheckResult result = check_arcs(moves, options);
    CHECK(result.count == 7);
    CHECK_THAT(result.last_x, Catch::Matchers::WithinAbs(20.5, 0.02));
    CHECK_THAT(result.last_y, Catch::Matchers::WithinAbs(0.0, 0.02));
    CHECK_THAT(result.sum_sweep, Catch::Matchers::WithinAbs(M_PI, 0.05));
    CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.01));
}

TEST_CASE("Arcs in the G18 and G19 planes pass through untouched while advancing position", "[PressureEqualizer][Arc][Regression]")
{
    const bool g19 = GENERATE(false, true);
    CAPTURE(g19);
    const double arc_extrusion = 0.07 * (5.0 * M_PI);
    const std::string plane_gcode = g19 ? "G19" : "G18";
    const std::string plane_arc = g19
        ? "G2 X10.000 Y1.000 Z5.000 J5.000 K0.000 E0.050000"
        : "G2 X10.500 Y0.000 Z5.000 I5.000 K0.000 E0.050000";
    const std::string target_arc = g19
        ? "G3 X20.000 Y1.000 I5.000 J0.000 E" + e_word(arc_extrusion)
        : "G3 X20.500 Y0.000 I5.000 J0.000 E" + e_word(arc_extrusion);
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n" +
        plane_gcode + "\n" +
        plane_arc + "\n"
        "G17\n" +
        target_arc + "\n"
        "G1 X30.500 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::string output = run_layer(make_config(true), input);
    CHECK(output.find(plane_gcode + "\n") != std::string::npos);
    CHECK(output.find(plane_arc + "\n") != std::string::npos);
    CHECK(output.find("G17\n") != std::string::npos);
    CHECK(output.find("F60;") == std::string::npos);

    const std::vector<CollectedMove> moves = collect_moves(output);
    ArcCheckOptions options;
    options.command = "G3";
    options.center_x = g19 ? 15.0 : 15.5;
    options.center_y = g19 ? 1.0 : 0.0;
    options.radius = 5.0;
    options.expected_sweep = M_PI;
    options.ccw = true;
    options.relative_e = true;
    options.arc_extrusion = arc_extrusion;
    options.max_subarc_length = 3.0;
    const ArcCheckResult result = check_arcs(moves, options);
    CHECK(result.count == 7);
    CHECK_THAT(result.last_x, Catch::Matchers::WithinAbs(g19 ? 20.0 : 20.5, 0.02));
    CHECK_THAT(result.last_y, Catch::Matchers::WithinAbs(g19 ? 1.0 : 0.0, 0.02));
    CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.01));
}

TEST_CASE("A modified short arc with a trivial length is emitted as one arc", "[PressureEqualizer][Arc]")
{
    // Sweep 0.3 rad on radius 1 -> arc length 0.3 mm, below 2 * min_segment_length.
    const std::string arc_line = "G3 X20.296 Y0.045 I0.000 J1.000 E0.021000";
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n"
        "G1 X20.000 Y0.000 E0.350000\n" +
        arc_line + "\n"
        "G1 X30.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::string output = run_layer(make_config(true), input);
    const std::vector<CollectedMove> moves = collect_moves(output);
    ArcCheckOptions options;
    options.command = "G3";
    options.center_x = 20.0;
    options.center_y = 1.0;
    options.radius = 1.0;
    options.expected_sweep = 0.3;
    options.ccw = true;
    options.relative_e = true;
    options.arc_extrusion = 0.021;
    options.geometry_tolerance = 0.02;
    options.e_tolerance = 0.002;
    const ArcCheckResult result = check_arcs(moves, options);
    CHECK(result.count == 1);
    REQUIRE(result.feeds.size() == 1);
    CHECK(output.find("G3 ") != std::string::npos);
    CHECK(result.feeds.front() < 6000.0);
    CHECK(result.feeds.front() > 3000.0);
}

TEST_CASE("A modified long straight segment keeps a steady piece after the ramp", "[PressureEqualizer][Regression]")
{
    const double arc_extrusion = 0.07 * 45.0;
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n"
        "G1 X20.000 Y0.000 E0.350000\n"
        "G1 X65.000 Y0.000 E" + e_word(arc_extrusion) + "\n"
        "G1 X75.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";
    const std::vector<CollectedMove> moves = collect_moves(run_layer(make_config(true), input));

    std::vector<CollectedMove> pieces;
    double sum_e = 0.0;
    for (const CollectedMove &move : moves) {
        if (move.command != "G1" || !move.words.count('X') || !move.words.count('E'))
            continue;
        const double x = move.words.at('X');
        if (x > 20.0 + 1e-4 && x <= 65.0 + 1e-4) {
            pieces.push_back(move);
            sum_e += move.words.at('E');
        }
    }
    REQUIRE(pieces.size() == 6);
    CHECK_THAT(sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.001));
    CHECK_THAT(pieces.back().words.at('X'), Catch::Matchers::WithinAbs(65.0, 0.02));
    CHECK_THAT(pieces.front().feedrate, Catch::Matchers::WithinAbs(3300.0, 60.0));
    CHECK_THAT(pieces.back().feedrate, Catch::Matchers::WithinAbs(6000.0, 1e-6));
    for (size_t i = 1; i < pieces.size(); ++i) {
        CHECK(pieces[i].feedrate >= pieces[i - 1].feedrate);
        CHECK(pieces[i].words.at('X') > pieces[i - 1].words.at('X') + 0.1);
    }

    double previous_x = 20.0;
    double previous_rate = 0.0;
    double previous_time = 0.0;
    double max_slope = 0.0;
    for (const CollectedMove &piece : pieces) {
        const double x = piece.words.at('X');
        const double length = x - previous_x;
        const double piece_rate = FILAMENT_AREA_175 * piece.feedrate * (piece.words.at('E') / length);
        const double piece_time = length / piece.feedrate;
        if (previous_time > 0.0)
            max_slope = std::max(max_slope, std::fabs(piece_rate - previous_rate) /
                                              (0.5 * (piece_time + previous_time)));
        previous_rate = piece_rate;
        previous_time = piece_time;
        previous_x = x;
    }
    CHECK(max_slope <= 50.0 * 3600.0 * 1.5);
}

TEST_CASE("A modified straight segment with accel-then-decel peaks above both end rates", "[PressureEqualizer][Regression]")
{
    const double high_extrusion = 0.07 * 8.0;
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n"
        "G1 X18.000 Y0.000 E" + e_word(high_extrusion) + "\n"
        "G1 X26.000 Y0.000 E0.280000\n"
        "G1 X36.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";
    const std::vector<CollectedMove> moves = collect_moves(run_layer(make_config(true), input));

    std::vector<CollectedMove> pieces;
    double sum_e = 0.0;
    for (const CollectedMove &move : moves) {
        if (move.command != "G1" || !move.words.count('X') || !move.words.count('E'))
            continue;
        const double x = move.words.at('X');
        if (x > 10.0 + 1e-4 && x <= 18.0 + 1e-4) {
            pieces.push_back(move);
            sum_e += move.words.at('E');
        }
    }
    REQUIRE(pieces.size() == 17);
    CHECK_THAT(sum_e, Catch::Matchers::WithinAbs(high_extrusion, 0.001));
    CHECK_THAT(pieces.back().words.at('X'), Catch::Matchers::WithinAbs(18.0, 0.02));
    CHECK_THAT(pieces.front().feedrate, Catch::Matchers::WithinAbs(3060.0, 60.0));
    CHECK_THAT(pieces.back().feedrate, Catch::Matchers::WithinAbs(3060.0, 60.0));
    const auto peak = std::max_element(pieces.begin(), pieces.end(),
        [](const CollectedMove &a, const CollectedMove &b) { return a.feedrate < b.feedrate; });
    REQUIRE(peak != pieces.end());
    CHECK_THAT(peak->feedrate, Catch::Matchers::WithinAbs(3780.0, 60.0));
    CHECK(peak->feedrate > pieces.front().feedrate + 300.0);
    const size_t peak_index = size_t(peak - pieces.begin());
    for (size_t i = 1; i <= peak_index; ++i)
        CHECK(pieces[i].feedrate >= pieces[i - 1].feedrate);
    for (size_t i = peak_index + 1; i < pieces.size(); ++i)
        CHECK(pieces[i].feedrate <= pieces[i - 1].feedrate);
    double previous_x = 10.0;
    for (const CollectedMove &piece : pieces) {
        const double x = piece.words.at('X');
        CHECK(x > previous_x + 0.01);
        previous_x = x;
    }
}

TEST_CASE("External-perimeter-only smoothing rewrites only external perimeter arcs", "[PressureEqualizer][Arc]")
{
    const int role = GENERATE(1, 2);
    CAPTURE(role);
    const double arc_radius = 10.0;
    const double arc_extrusion = 0.07 * (arc_radius * M_PI);
    const std::string raw_arc = "G2 X40.000 Y0.000 I10.000 J0.000 E" + e_word(arc_extrusion);
    const std::string output = run_layer(make_config(true, 50.0, 3.0, 0.2, true),
                                         arc_split_input(role, true));
    const std::vector<CollectedMove> moves = collect_moves(output);

    if (role == 1) {
        CHECK(output.find(raw_arc + "\n") != std::string::npos);
        size_t g2_count = 0;
        for (const CollectedMove &move : moves)
            if (move.command == "G2")
                ++g2_count;
        CHECK(g2_count == 1);
        CHECK(output.find(";_EXTERNAL_PERIMETER") == std::string::npos);
    } else {
        ArcCheckOptions options;
        options.command = "G2";
        options.center_x = 30.0;
        options.center_y = 0.0;
        options.radius = arc_radius;
        options.expected_sweep = M_PI;
        options.ccw = false;
        options.relative_e = true;
        options.arc_extrusion = arc_extrusion;
        options.max_subarc_length = 3.0;
        const ArcCheckResult result = check_arcs(moves, options);
        CHECK(result.count == 12);
        CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.01));
        CHECK(output.find(";_EXTERNAL_PERIMETER") != std::string::npos);
    }
}

TEST_CASE("High precision arc output follows the configured and support digit counts", "[PressureEqualizer][Arc]")
{
    const auto [role, expected_xyz_digits, expected_e_digits] =
        GENERATE(table<int, size_t, size_t>({
            { 1, 4, 6 },   // erPerimeter, high precision enabled
            { 14, 3, 5 },  // erSupportMaterial keeps standard precision
        }));
    CAPTURE(role, expected_xyz_digits, expected_e_digits);
    const std::string output = run_layer(make_config(true, 50.0, 3.0, 0.2, false, true),
                                         arc_split_input(role, true));
    const std::map<char, size_t> g2_decimals = max_decimals_for_command(output, "G2");
    CHECK(g2_decimals.at('X') == expected_xyz_digits);
    CHECK(g2_decimals.at('Y') == expected_xyz_digits);
    CHECK(g2_decimals.at('I') == expected_xyz_digits);
    CHECK(g2_decimals.at('J') == expected_xyz_digits);
    CHECK(g2_decimals.at('E') == expected_e_digits);

    const std::vector<CollectedMove> moves = collect_moves(output);
    ArcCheckOptions options;
    options.command = "G2";
    options.center_x = 30.0;
    options.center_y = 0.0;
    options.radius = 10.0;
    options.expected_sweep = M_PI;
    options.ccw = false;
    options.relative_e = true;
    options.arc_extrusion = 0.07 * (10.0 * M_PI);
    options.e_tolerance = role == 1 ? 0.002 : 0.01;
    options.geometry_tolerance = role == 1 ? 0.01 : 0.02;
    const ArcCheckResult result = check_arcs(moves, options);
    CHECK(result.count == 12);
}

TEST_CASE("Large cumulative E keeps short split extrusion deltas intact", "[PressureEqualizer][Regression]")
{
    SECTION("short straight segment") {
        const std::string input =
            "G92 E65000\n"
            ";_EXTRUSION_ROLE:1\n"
            "G1 F600 ;_EXTRUDE_SET_SPEED\n"
            "G1 X10.000 Y0.000 E65000.175000\n"
            "G1 X20.000 Y0.000 E65000.350000\n"
            "G1 X20.500 Y0.000 E65000.363500\n"
            "G1 X30.500 Y0.000 E65000.538500\n"
            ";_EXTRUDE_END\n";
        const std::vector<CollectedMove> moves = collect_moves(run_layer(make_config(false), input));
        std::vector<double> piece_e;
        for (const CollectedMove &move : moves) {
            if (move.command != "G1" || !move.words.count('X'))
                continue;
            const double x = move.words.at('X');
            if (x > 20.0 + 1e-4 && x <= 20.5 + 1e-4)
                piece_e.push_back(move.words.at('E'));
        }
        REQUIRE(piece_e.size() == 2);
        CHECK_THAT(piece_e[0], Catch::Matchers::WithinAbs(65000.35675, 1e-4));
        CHECK_THAT(piece_e[1], Catch::Matchers::WithinAbs(65000.3635, 1e-4));
        CHECK_THAT(piece_e[1] - piece_e[0], Catch::Matchers::WithinAbs(0.00675, 1e-4));
    }

    SECTION("short arc") {
        const std::string arc_line = "G3 X20.479 Y0.122 I0.000 J1.000 E65000.363500";
        const std::string input =
            "G92 E65000\n"
            ";_EXTRUSION_ROLE:1\n"
            "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
            "G1 X10.000 Y0.000 E65000.175000\n"
            "G1 X20.000 Y0.000 E65000.350000\n" +
            arc_line + "\n"
            "G1 X30.000 Y0.000 E65000.538500\n"
            ";_EXTRUDE_END\n";
        const std::vector<CollectedMove> moves = collect_moves(run_layer(make_config(false), input));

        ArcCheckOptions options;
        options.command = "G3";
        options.center_x = 20.0;
        options.center_y = 1.0;
        options.radius = 1.0;
        options.expected_sweep = 0.5;
        options.ccw = true;
        options.relative_e = false;
        options.e_before_arc = 65000.35;
        options.arc_extrusion = 0.0135;
        options.e_tolerance = 2e-4;
        options.geometry_tolerance = 0.02;
        const ArcCheckResult result = check_arcs(moves, options);
        CHECK(result.count == 2);
        CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(0.0135, 1e-4));
        REQUIRE(result.e_values.size() == 2);
        CHECK_THAT(result.e_values[0], Catch::Matchers::WithinAbs(65000.35675, 1e-4));
        CHECK_THAT(result.e_values[1], Catch::Matchers::WithinAbs(65000.3635, 1e-4));
    }
}

TEST_CASE("An arc advances the position used to split the following straight move", "[PressureEqualizer][Arc][Regression]")
{
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G2 X10.000 Y0.000 I5.000 J0.000 E0.550000\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X15.000 Y0.000 E0.350000\n"
        "G1 X20.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::vector<CollectedMove> moves = collect_moves(run_layer(make_config(true), input));

    std::vector<CollectedMove> pieces;
    for (const CollectedMove &move : moves) {
        if (move.command != "G1" || !move.words.count('X'))
            continue;
        const double x = move.words.at('X');
        if (x >= 10.0 - 1e-4 && x <= 15.0 + 1e-4)
            pieces.push_back(move);
    }

    REQUIRE(pieces.size() == 2);
    CHECK_THAT(pieces[0].words.at('X'), Catch::Matchers::WithinAbs(12.5, 0.02));
    CHECK(pieces[0].words.at('X') > 10.0 + 0.1);
    CHECK_THAT(pieces[1].words.at('X'), Catch::Matchers::WithinAbs(15.0, 0.02));
    CHECK_THAT(pieces[0].words.at('E'), Catch::Matchers::WithinAbs(0.175, 1e-4));
    CHECK_THAT(pieces[1].words.at('E'), Catch::Matchers::WithinAbs(0.175, 1e-4));
    CHECK(pieces[0].feedrate <= pieces[1].feedrate);
}

TEST_CASE("Absolute I/J arc mode passes arcs through untouched while advancing position", "[PressureEqualizer][Arc][Regression]")
{
    const std::string abs_arc = "G2 X20.000 Y0.000 I15.000 J0.000 E0.050000";
    const double arc_extrusion = 0.07 * (5.0 * M_PI);
    const std::string input =
        ";_EXTRUSION_ROLE:1\n"
        "G1 F6000 ;_EXTRUDE_SET_SPEED\n"
        "G1 X10.000 Y0.000 E0.350000\n"
        "G90.1\n" +
        abs_arc + "\n"
        "G91.1\n"
        "G3 X30.000 Y0.000 I5.000 J0.000 E" + e_word(arc_extrusion) + "\n"
        "G1 X40.000 Y0.000 E0.350000\n"
        "G1 X50.000 Y0.000 E0.350000\n"
        "G1 X60.000 Y0.000 E0.350000\n"
        ";_EXTRUDE_END\n";

    const std::string output = run_layer(make_config(true), input);
    CHECK(output.find("G90.1\n") != std::string::npos);
    CHECK(output.find("G91.1\n") != std::string::npos);
    CHECK(output.find(abs_arc + "\n") != std::string::npos);
    CHECK(output.find("F60;") == std::string::npos);

    const std::vector<CollectedMove> moves = collect_moves(output);
    ArcCheckOptions options;
    options.command = "G3";
    options.center_x = 25.0;
    options.center_y = 0.0;
    options.radius = 5.0;
    options.expected_sweep = M_PI;
    options.ccw = true;
    options.relative_e = true;
    options.arc_extrusion = arc_extrusion;
    options.max_subarc_length = 3.0;
    const ArcCheckResult result = check_arcs(moves, options);
    CHECK(result.count == 7);
    CHECK_THAT(result.last_x, Catch::Matchers::WithinAbs(30.0, 0.02));
    CHECK_THAT(result.last_y, Catch::Matchers::WithinAbs(0.0, 0.02));
    CHECK_THAT(result.sum_e, Catch::Matchers::WithinAbs(arc_extrusion, 0.01));
}
