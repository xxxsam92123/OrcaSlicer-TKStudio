#include <catch2/catch_all.hpp>

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "libslic3r/libslic3r.h"
#include "libslic3r/BeltTransform.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCode/GCodeStatistics.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/GCode/SpareBlocks.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Machine.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/MultiNozzleUtils.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Utils.hpp"

#include "libvgcode/include/PathVertex.hpp"

#include "test_helpers.hpp"
#include "test_utils.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <boost/filesystem/operations.hpp>
#include <boost/system/error_code.hpp>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <initializer_list>
#include <ios>
#include <iterator>
#include <math.h>
#include <map>
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Point.hpp"
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace Slic3r;

// Bambu firmware uses the " FEATURE: " style reserved tags, everything else the Slic3r-compatible
// "TYPE:" style, so which list applies depends on the printer kind passed in.
TEST_CASE("Reserved keyword detection follows the printer kind it is given", "[GCodeProcessor]")
{
    struct Case
    {
        const char* name;
        std::string gcode;
        bool        reserved_on_bbl;
        bool        reserved_on_non_bbl;
    };

    const auto test_case = GENERATE(values<Case>({
        {"compatible feature tag", ";TYPE:Prime tower", false, true},
        {"compatible layer tag", ";LAYER_CHANGE", false, true},
        {"bbl feature tag", "; FEATURE: Outer wall", true, false},
        {"tag shared by both lists", ";_GP_FIRST_LINE_M73_PLACEHOLDER", true, true},
        {"bbl spells this one with a leading space", ";COLOR_CHANGE", false, true},
        {"ordinary comment", "; heat the bed", false, false},
        {"not a comment at all", "G1 X10 Y10 F3000", false, false},
        // A tag counts only as the whole comment's prefix, so neither a tag mentioned mid-comment
        // nor one trailing a real command is a reserved use.
        {"tag text later in the comment", "; the TYPE:Prime tower marker", false, false},
        {"tag trailing a command", "G1 X10 ;TYPE:Prime tower", false, false},
        // The processor takes an indented tag as a tag, so it is a reserved use too.
        {"indented tag", "  ;TYPE:Prime tower", false, true},
    }));

    DYNAMIC_SECTION(test_case.name)
    {
        std::vector<std::string> tags;
        REQUIRE(GCodeProcessor::contains_reserved_tags(test_case.gcode, 5, tags, true) == test_case.reserved_on_bbl);

        tags.clear();
        REQUIRE(GCodeProcessor::contains_reserved_tags(test_case.gcode, 5, tags, false) == test_case.reserved_on_non_bbl);
    }
}

TEST_CASE("Temperature preview follows the targeted nozzle across mapped tool changes", "[GCodeProcessor]")
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    config.single_extruder_multi_material.value = true;
    config.filament_diameter.values = {1.75, 1.75};
    config.filament_map.values = {2, 1};
    config.physical_extruder_map.values = {1, 0};
    config.nozzle_diameter.values = {0.4, 0.4};
    config.nozzle_volume.values = {0.0, 0.0};

    ScopedTemporaryFile temp(".gcode");
    {
        std::ofstream output(temp.string());
        output << "M83\n"
                  "M104 S270 T1\n"
                  "T1 H-1\n"
                  "; FEATURE: Outer wall\n"
                  "G1 X10 Y10 Z0.2 F600\n"
                  "G1 X20 Y20 E1 F1200\n"
                  "M104 S140 T0\n"
                  "G1 X30 Y30 E1\n"
                  "M109 S230 T0\n"
                  "G1 X35 Y35 E1\n"
                  "T0 H-1\n"
                  "G1 X40 Y40 E1\n";
    }

    GCodeProcessor processor;
    processor.apply_config(config);
    processor.process_file(temp.string());

    std::vector<float> extrusion_temperatures;
    for (const GCodeProcessorResult::MoveVertex& move : processor.get_result().moves) {
        if (move.type == EMoveType::Extrude &&
            (move.position[Y] == 20.0f || move.position[Y] == 30.0f || move.position[Y] == 35.0f ||
            move.position[Y] == 40.0f))
            extrusion_temperatures.push_back(move.temperature);
    }

    REQUIRE(extrusion_temperatures.size() == 4);
    CHECK_THAT(extrusion_temperatures[0], Catch::Matchers::WithinAbs(270.0f, 0.01f));
    CHECK_THAT(extrusion_temperatures[1], Catch::Matchers::WithinAbs(270.0f, 0.01f));
    CHECK_THAT(extrusion_temperatures[2], Catch::Matchers::WithinAbs(270.0f, 0.01f));
    CHECK_THAT(extrusion_temperatures[3], Catch::Matchers::WithinAbs(230.0f, 0.01f));
}

namespace {

// Temperatures of the extrusion vertices at the given Y positions, in file order (MoveVertex::position
// is in mm).
std::vector<float> extrusion_temperatures_at(const Slic3r::GCodeProcessor& processor, const std::vector<float>& ys)
{
    std::vector<float> temperatures;
    for (const Slic3r::GCodeProcessorResult::MoveVertex& move : processor.get_result().moves) {
        if (move.type != Slic3r::EMoveType::Extrude)
            continue;
        for (float y : ys)
            if (move.position[Slic3r::Y] == y) {
                temperatures.push_back(move.temperature);
                break;
            }
    }
    return temperatures;
}

// Two filaments on one physical hotend: the temperature commands carry no T, and the A parameter is a
// plain "every hotend" flag.
void write_single_hotend_two_filament_gcode(const std::string& path)
{
    std::ofstream output(path);
    output << "M83\n"
              "M104 S240\n"
              "T0 H-1\n"
              "; FEATURE: Outer wall\n"
              "G1 X10 Y10 Z0.2 F600\n"
              "G1 X20 Y20 E1 F1200\n"
              "M104 S230\n"
              "T1 H-1\n"
              "G1 X30 Y30 E1 F1200\n";
}

} // namespace

// The A parameter is a "every hotend" flag only in its valueless form. Other dialects use it as a
// valued parameter (Snapmaker U1 ships `M104 S0 T0 A0`), where it must not swallow the T target and
// must not fan the temperature out to every hotend.
TEST_CASE("Temperature preview does not let a valued A parameter override the T target", "[GCodeProcessor]")
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    config.single_extruder_multi_material.value = true;
    config.filament_diameter.values = {1.75, 1.75};
    config.filament_map.values = {2, 1};
    config.physical_extruder_map.values = {1, 0};
    config.nozzle_diameter.values = {0.4, 0.4};
    config.nozzle_volume.values = {0.0, 0.0};

    ScopedTemporaryFile temp(".gcode");
    {
        std::ofstream output(temp.string());
        output << "M83\n"
                  "M104 S270 T1\n"
                  "T1 H-1\n"
                  "; FEATURE: Outer wall\n"
                  "G1 X10 Y10 Z0.2 F600\n"
                  "G1 X20 Y20 E1 F1200\n"
                  "M104 S0 T0 A0\n"
                  "G1 X30 Y30 E1 F1200\n"
                  "T0 H-1\n"
                  "M104 S240 A\n"
                  "T1 H-1\n"
                  "G1 X40 Y40 E1 F1200\n";
    }

    GCodeProcessor processor;
    processor.apply_config(config);
    processor.process_file(temp.string());

    const std::vector<float> temperatures = extrusion_temperatures_at(processor, {20.0f, 30.0f, 40.0f});
    REQUIRE(temperatures.size() == 3);
    CHECK_THAT(temperatures[0], Catch::Matchers::WithinAbs(270.0f, 0.01f));
    // `M104 S0 T0 A0` addresses hotend 0 only: the active hotend (1) keeps its own temperature.
    CHECK_THAT(temperatures[1], Catch::Matchers::WithinAbs(270.0f, 0.01f));
    // The valueless `M104 S240 A` does address every hotend. It is issued while hotend 0 is the active
    // one, so hotend 1 reading 240 afterwards is only possible if the command really wrote every slot:
    // a predicate that missed the valueless form would leave hotend 1 at its previous 270.
    CHECK_THAT(temperatures[2], Catch::Matchers::WithinAbs(240.0f, 0.01f));
}

// The same resolution on a printer that does not map filaments to physical hotends: the commands carry
// no T, so every filament's path has to show the temperature that was set while it was printing.
TEST_CASE("Temperature preview follows the active hotend without a physical extruder map", "[GCodeProcessor]")
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    config.single_extruder_multi_material.value = true;
    config.filament_diameter.values = {1.75, 1.75};
    config.filament_map.values = {1, 1};
    config.physical_extruder_map.values = {0, 0};
    config.nozzle_diameter.values = {0.4, 0.4};
    config.nozzle_volume.values = {0.0, 0.0};

    ScopedTemporaryFile temp(".gcode");
    write_single_hotend_two_filament_gcode(temp.string());

    GCodeProcessor processor;
    processor.apply_config(config);
    processor.process_file(temp.string());

    const std::vector<float> temperatures = extrusion_temperatures_at(processor, {20.0f, 30.0f});
    REQUIRE(temperatures.size() == 2);
    CHECK_THAT(temperatures[0], Catch::Matchers::WithinAbs(240.0f, 0.01f));
    CHECK_THAT(temperatures[1], Catch::Matchers::WithinAbs(230.0f, 0.01f));
}

TEST_CASE("Reserved keyword detection reports every offending line", "[GCodeProcessor]")
{
    const std::string gcode = ";TYPE:Prime tower\nG1 X10\n;LAYER_CHANGE\n";

    std::vector<std::string> tags;
    REQUIRE(GCodeProcessor::contains_reserved_tags(gcode, 5, tags, false));
    REQUIRE(tags.size() == 2);
    // Reported in the order they appear, which is what makes the max_count cut-off meaningful.
    CHECK(tags[0] == "TYPE:Prime tower");
    CHECK(tags[1] == "LAYER_CHANGE");

    SECTION("the reported count is capped at max_count")
    {
        tags.clear();
        REQUIRE(GCodeProcessor::contains_reserved_tags(gcode, 1, tags, false));
        CHECK(tags.size() == 1);
        CHECK(tags[0] == "TYPE:Prime tower");
    }

    SECTION("a max_count of zero still reports the first tag")
    {
        tags.clear();
        REQUIRE(GCodeProcessor::contains_reserved_tags(gcode, 0, tags, false));
        CHECK(tags.size() == 1);
    }

    SECTION("g-code with nothing reserved in it reports nothing")
    {
        tags.clear();
        CHECK_FALSE(GCodeProcessor::contains_reserved_tags("G28\n; home all axes\n", 5, tags, false));
        CHECK(tags.empty());
    }
}

namespace {

void process_gcode(const std::string &gcode, GCodeProcessorResult &result, const FullPrintConfig &config)
{
    ScopedTemporaryFile temp(".gcode");
    std::ofstream(temp.string()) << gcode;
    // A Bambu machine reads the "; FEATURE: " role tags the G-code uses.
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(true));
    processor.apply_config(config);
    processor.process_file(temp.string());
    result = std::move(processor.extract_result());
}

void process_gcode(const std::string &gcode, GCodeProcessorResult &result, const DynamicPrintConfig &overrides = {})
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    config.apply(overrides, true);
    process_gcode(gcode, result, config);
}

// Closed outer-wall squares, each after a fast travel and before an inner-wall move, so the processor
// records seams and inserts actual speed moves. virtual_moves adds a VG1 move after each square.
void process_squares(int squares, GCodeProcessorResult &result, bool virtual_moves = false)
{
    std::ostringstream gcode;
    gcode << "M83\nG90\n";
    for (int i = 0; i < squares; ++i) {
        gcode << "G1 X10 Y10 Z" << 0.2 * (i + 1) << " F12000\n"
              << "; FEATURE: Outer wall\n"
              << "G1 X50 Y10 E2 F3000\nG1 X50 Y50 E2\nG1 X10 Y50 E2\nG1 X10 Y10 E2\n"
              << "; FEATURE: Inner wall\n"
              << "G1 X12 Y12 E0.1\nG1 X30 Y12 E1\n";
        if (virtual_moves)
            gcode << "VG1 X20 Y30 F12000\n";
    }
    process_gcode(gcode.str(), result);
}

// Objects A and B on the first layer and A again on the second, with A's brim and support. The skirt and the
// prime tower belong to neither.
void process_two_objects(GCodeProcessorResult &result, const DynamicPrintConfig &overrides = {})
{
    std::ostringstream gcode;
    gcode << "M83\nG90\n"
          << "; CHANGE_LAYER\n; LAYER_HEIGHT: 0.2\nG1 Z0.2 F12000\n"
          << "; FEATURE: Skirt\nG1 X0 Y100 E5 F3000\n"
          << "; FEATURE: Brim\nG1 X8 Y8 F12000\nG1 X12 Y8 E1 F3000\n"
          << "; FEATURE: Support\nG1 X10 Y20 F12000\nG1 X10 Y30 E1 F3000\n"
          << "; FEATURE: Outer wall\nG1 X10 Y10 F12000\nG1 X20 Y10 E1 F3000\n"
          << "; FEATURE: Outer wall\nG1 X50 Y50 F12000\nG1 X60 Y50 E2 F3000\n"
          << "; FEATURE: Prime tower\nG1 X80 Y80 F12000\nG1 X90 Y80 E1 F3000\n"
          << "; CHANGE_LAYER\n; LAYER_HEIGHT: 0.2\nG1 Z0.4 F12000\n"
          << "; FEATURE: Outer wall\nG1 X10 Y10 F12000\nG1 X20 Y10 E1 F3000\n";
    process_gcode(gcode.str(), result, overrides);
}

// Bead centers of process_two_objects(), half the 0.2 mm layer below the nozzle.
const Vec3d a_brim(10., 8., 0.1), a_support(10., 25., 0.1), a_wall_0(15., 10., 0.1), a_wall_1(15., 10., 0.3), b_wall(55., 50., 0.1);

Vec3d center_of(const GCodeProcessorResult::ObjectMass::Sum &sum) { return sum.moment / sum.mass; }

// One filament, so each bead weighs as much as the E it was extruded with.
Vec3d weighted_center(std::initializer_list<std::pair<double, Vec3d>> beads)
{
    double mass = 0.;
    Vec3d  moment = Vec3d::Zero();
    for (const auto &[e, center] : beads) {
        mass += e;
        moment += e * center;
    }
    return moment / mass;
}

bool is_block_move(const GCodeProcessorResult::MoveVertex &move)
{
    return !move.internal_only && (move.type == EMoveType::Extrude || move.type == EMoveType::Travel);
}

} // namespace

TEST_CASE("An opened G-code file of a hotend rack takes the hotends from its settings", "[GCodeProcessor][Rack]")
{
    struct Case
    {
        const char                   *used; // the filaments in the header, which is left out when empty
        const char                   *nozzle_map;
        std::vector<int>              hotends;
        std::vector<int>              used_hotends;
        std::vector<NozzleVolumeType> flow_types; // of the hotend of each filament
    };
    // A map that leaves a filament out or has a used one out of range names no hotends, so the filaments share one.
    // Filaments on one hotend can have different flow types when the header lists only one of them as used.
    const auto test_case = GENERATE(values<Case>({
        { "", "3,1", { 3, 1 }, { 1, 3 }, { nvtStandard, nvtHighFlow } },
        { "", "3", { 0, 0 }, { 0 }, { nvtStandard, nvtStandard } },
        { "", "3,-1", { 0, 0 }, { 0 }, { nvtStandard, nvtStandard } },
        { "", "3,1000000", { 0, 0 }, { 0 }, { nvtStandard, nvtStandard } },
        { "1,2", "3,1", { 3, 1 }, { 1, 3 }, { nvtStandard, nvtHighFlow } },
        { "1,2", "3,-1", { 0, 0 }, { 0 }, { nvtStandard, nvtStandard } },
        { "1", "3,1", { 3, 1 }, { 3 }, { nvtStandard, nvtHighFlow } },
        { "1", "3,-1", { 3, 0 }, { 3 }, { nvtStandard, nvtHighFlow } },
        { "1", "3,3", { 3, 3 }, { 3 }, { nvtStandard, nvtStandard } },
        { "2", "3,3", { 3, 3 }, { 3 }, { nvtHighFlow, nvtHighFlow } },
    }));
    CAPTURE(test_case.used, test_case.nozzle_map);
    DynamicPrintConfig config = Test::multifilament_config(2, {
        { "extruder_max_nozzle_count", "4" },
        { "filament_map",              "1,1" },
        { "filament_volume_map",       "0,1" },
        { "filament_nozzle_map",       test_case.nozzle_map },
    });
    config.set_key_value("handle_hotend_as_extruder", new ConfigOptionBool(true));
    ScopedTemporaryFile temp(".gcode");
    {
        std::ofstream out(temp.string());
        REQUIRE(out.is_open());
        // The custom file start G-code can name the slicer and hold a command before the header.
        out << "; generated by OrcaSlicer\nM118 start\n";
        if (*test_case.used != 0)
            out << "; HEADER_BLOCK_START\n; filament: " << test_case.used << "\n; HEADER_BLOCK_END\n";
        out << "G90\nM83\nT0\nG1 X10 Y10 Z0.2 F3000\nT1\nG1 X20\n; CONFIG_BLOCK_START\n";
        for (const std::string &key : config.keys())
            out << "; " << key << " = " << config.opt_serialize(key) << '\n';
        out << "; CONFIG_BLOCK_END\n";
        REQUIRE(out.good());
    }

    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(true));
    processor.process_file(temp.string());
    const auto &group = processor.get_result().nozzle_group_result;
    REQUIRE(group);
    for (int filament = 0; filament < 2; ++filament) {
        CAPTURE(filament);
        const auto hotend = group->get_first_nozzle_for_filament(filament);
        REQUIRE(hotend);
        CHECK(hotend->group_id == test_case.hotends[filament]);
        CHECK(hotend->extruder_id == 0);
        CHECK(hotend->volume_type == test_case.flow_types[filament]);
    }
    std::vector<int> used_hotends;
    for (const MultiNozzleUtils::NozzleInfo &hotend : group->get_used_nozzles_in_extruder())
        used_hotends.push_back(hotend.group_id);
    CHECK(used_hotends == test_case.used_hotends);
}

TEST_CASE("Loaded manual tool change comments switch subsequent moves when enabled", "[GCodeProcessor][Regression]")
{
    const bool manual_filament_change = GENERATE(false, true);
    CAPTURE(manual_filament_change);
    const DynamicPrintConfig config = Test::multifilament_config(2, {
        { "gcode_flavor",           "marlin" },
        { "filament_type",          "PLA;PETG" },
        { "manual_filament_change", manual_filament_change },
    });
    ScopedTemporaryFile temp(".gcode");
    {
        std::ofstream out(temp.string());
        REQUIRE(out.is_open());
        out << "; generated by OrcaSlicer\n"
            << "G90\nM83\nT0\n"
            << "G1 X10 Y10 Z0.2 F3000\n"
            << "G1 X20 E1\n"
            << "; MANUAL_TOOL_CHANGE T1\n"
            << "G1 X30\nG1 X40 E1\nG1 X50\nG1 X60 E1\n";
        // Let process_file load the embedded DynamicPrintConfig, as the standalone viewer does.
        out << "; CONFIG_BLOCK_START\n";
        for (const std::string &key : config.keys())
            out << "; " << key << " = " << config.opt_serialize(key) << '\n';
        out << "; CONFIG_BLOCK_END\n";
        REQUIRE(out.good());
    }

    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(false));
    processor.process_file(temp.string());
    const auto &result = processor.get_result();
    REQUIRE(result.filaments_count == 2);

    constexpr unsigned int tool_change_line = 7;
    size_t before = 0;
    size_t after = 0;
    for (const auto &move : result.moves) {
        if (!is_block_move(move))
            continue;
        CAPTURE(move.gcode_id, move.type);
        if (move.gcode_id < tool_change_line) {
            ++before;
            CHECK(move.extruder_id == 0);
        } else if (move.gcode_id > tool_change_line) {
            ++after;
            CHECK(move.extruder_id == (manual_filament_change ? 1 : 0));
        }
    }
    REQUIRE(before > 0);
    REQUIRE(after > 0);
}

TEST_CASE("Actual speed moves are inserted on their block's segment just before its move", "[GCodeProcessor]")
{
    // 60 squares take several planner passes, which remap the blocks kept between passes.
    const int                  squares       = GENERATE(10, 60);
    const bool                 virtual_moves = GENERATE(false, true);
    GCodeProcessorResult       result;
    process_squares(squares, result, virtual_moves);
    const auto                &moves   = result.moves;
    constexpr size_t           normal  = size_t(PrintEstimatedStatistics::ETimeMode::Normal);

    size_t inserted = 0;
    for (size_t i = 1; i < moves.size(); ++i) {
        if (!moves[i].internal_only)
            continue;
        ++inserted;
        // Inserted moves have zero time, but a VG1 block's time is written to whatever move its move_id names.
        if (!virtual_moves)
            CHECK(moves[i].time[normal] == 0.f);
        size_t block = i + 1;
        while (block < moves.size() && moves[block].internal_only)
            ++block;
        size_t previous = i - 1;
        while (previous > 0 && moves[previous].internal_only)
            --previous;
        REQUIRE(block < moves.size());
        CHECK(moves[block].gcode_id == moves[i].gcode_id);
        const Vec3f segment = moves[block].position - moves[previous].position;
        const Vec3f offset  = moves[i].position - moves[previous].position;
        CHECK(segment.cross(offset).norm() / segment.norm() < 1e-3f);
    }
    REQUIRE(inserted > 0);
}

TEST_CASE("A seam takes the actual speed of the move it follows", "[GCodeProcessor]")
{
    GCodeProcessorResult result;
    // 10 squares fit in one planner pass, so the seam's move and the block after it are timed together.
    process_squares(10, result);
    const auto                &moves  = result.moves;

    size_t seams = 0;
    for (size_t i = 1; i < moves.size(); ++i)
        if (moves[i].type == EMoveType::Seam && is_block_move(moves[i - 1])) {
            ++seams;
            CHECK_THAT(moves[i].actual_feedrate, Catch::Matchers::WithinAbs(moves[i - 1].actual_feedrate, 1e-4));
        }
    REQUIRE(seams > 0);
}

TEST_CASE("A pause keeps the moves around it in order and on their own layers", "[GCodeProcessor][Regression]")
{
    // libvgcode numbers layers from the order of the moves, so the moves around a pause must stay in layer and
    // line order. The pause vertex itself moves to the first extrusion after it and keeps its own line.
    std::ostringstream gcode;
    gcode << "M83\nG90\n";
    for (int layer = 1; layer <= 3; ++layer) {
        gcode << "; CHANGE_LAYER\n; LAYER_HEIGHT: 0.2\n";
        if (layer == 2)
            gcode << "G1 E-0.8 F3000\n; PAUSE_PRINTING\nM601\n";
        gcode << "G1 X10 Y10 F12000\nG1 Z" << 0.2 * layer << "\n";
        if (layer == 2)
            gcode << "G1 E0.8 F3000\n";
        gcode << "; FEATURE: Outer wall\n"
              << "G1 X50 Y10 E2 F3000\nG1 X50 Y50 E2\nG1 X10 Y50 E2\nG1 X10 Y10 E2\n";
    }
    GCodeProcessorResult result;
    process_gcode(gcode.str(), result);
    const auto &moves = result.moves;

    REQUIRE(result.custom_gcode_per_print_z.size() == 1);
    CHECK_THAT(result.custom_gcode_per_print_z.front().print_z, Catch::Matchers::WithinAbs(0.4, 1e-4));
    REQUIRE(std::count_if(moves.begin(), moves.end(), [](const auto &move) { return move.internal_only; }) > 0);

    const auto pause = std::find_if(moves.begin(), moves.end(), [](const auto &move) { return move.type == EMoveType::Pause_Print; });
    REQUIRE(pause != moves.end());
    CHECK(pause->layer_id == 1);
    CHECK_THAT(pause->position.z(), Catch::Matchers::WithinAbs(0.4f, 1e-4f));

    const GCodeProcessorResult::MoveVertex *previous = nullptr;
    for (const auto &move : moves) {
        if (move.type == EMoveType::Pause_Print)
            continue;
        if (previous != nullptr) {
            CAPTURE(previous->gcode_id, move.gcode_id, static_cast<int>(move.type));
            CHECK(move.layer_id >= previous->layer_id);
            CHECK(move.gcode_id >= previous->gcode_id);
        }
        previous = &move;
    }
}

TEST_CASE("Disabling M73 leaves none in G-code with several pauses", "[GCodeProcessor][Regression]")
{
    const bool disable_m73 = GENERATE(false, true);
    CAPTURE(disable_m73);
    DynamicPrintConfig config = Test::multifilament_config(1, {
        { "layer_height", 0.2 }, { "initial_layer_print_height", 0.2 },
        { "machine_pause_gcode", "M601" }, { "disable_m73", disable_m73 },
    });
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model, config);
    CustomGCode::Info &custom = model.plates_custom_gcodes[model.curr_plate_index];
    custom.mode = CustomGCode::SingleExtruder;
    for (const double z : { 5., 10., 15. })
        custom.gcodes.push_back({ z, CustomGCode::PausePrint, 1, "", "" });
    print.apply(model, print.full_print_config());
    const std::string gcode = Test::gcode(print);

    REQUIRE_THAT(gcode, Catch::Matchers::ContainsSubstring("\nM601\n"));
    // With M73 enabled, every pause but the last gets an M73 C with a fraction of a minute.
    CHECK((gcode.find("\nM73 C0.") == std::string::npos) == disable_m73);
    CHECK((gcode.find("\nM73 ") == std::string::npos) == disable_m73);
}

TEST_CASE("Line ends of the exported G-code mark every newline in the file", "[GCodeProcessor]")
{
    struct Case
    {
        const char* name;
        bool        preheat_backtrace;
        bool        pre_heating;
    };
    const auto test_case = GENERATE(values<Case>({
        { "written by size", false, false },
        { "written by time for the preheat backtrace", true, false },
        { "rewritten by the pre-heating pass", false, true },
    }));
    INFO(test_case.name);
    DynamicPrintConfig config = Test::multifilament_config(2, {
        { "single_extruder_multi_material", 0 },
        { "ooze_prevention",                test_case.preheat_backtrace },
        { "preheat_time",                   30 },
        { "enable_pre_heating",             test_case.pre_heating },
    });
    Print print;
    Model model;
    const std::vector<std::vector<ConfigBase::SetDeserializeItem>> overrides{ { { "extruder", 1 } }, { { "extruder", 2 } } };
    Test::init_print({ Test::cube(20), Test::cube(20) }, print, model, config, &overrides);
    GCodeProcessorResult result;
    const std::string    gcode = Test::gcode(print, &result);
    REQUIRE((gcode.find("preheat T") != std::string::npos) == test_case.preheat_backtrace);
    REQUIRE((gcode.find(GCodeProcessor::Machine_Start_GCode_End_Tag) != std::string::npos) == test_case.pre_heating);
    REQUIRE(gcode.size() > GCodeProcessor::Output_Block_Size);

    std::vector<size_t> newline_ends;
    for (size_t i = gcode.find('\n'); i != std::string::npos; i = gcode.find('\n', i + 1))
        newline_ends.push_back(i + 1);
    REQUIRE(result.lines_ends.size() == newline_ends.size());
    const auto difference = std::mismatch(result.lines_ends.begin(), result.lines_ends.end(), newline_ends.begin());
    INFO("first difference at line " << difference.first - result.lines_ends.begin() + 1);
    CHECK(difference.first == result.lines_ends.end());
}

TEST_CASE("Reloaded moves name their lines in G-code a script rewrote in place", "[GCodeProcessor]")
{
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model);
    GCodeProcessorResult result;
    const std::string    gcode          = Test::gcode(print, &result);
    const auto           exported_moves = result.moves;

    // A script that prepends one comment and, writing in text mode on Windows, turns every LF into CRLF.
    const std::string prepended = ";EDITED\r\n";
    std::string       edited    = prepended;
    for (const char c : gcode) {
        if (c == '\n')
            edited += '\r';
        edited += c;
    }
    ScopedTemporaryFile temp(".gcode");
    save_string_file(temp.path(), edited);
    result.filename = temp.string();
    print.reload_gcode_moves(&result);

    std::vector<size_t> newline_ends;
    for (size_t i = edited.find('\n'); i != std::string::npos; i = edited.find('\n', i + 1))
        newline_ends.push_back(i + 1);
    CHECK(result.lines_ends == newline_ends);

    // Every move that came from a line now names the same line one further down.
    REQUIRE(result.moves.size() == exported_moves.size());
    const auto difference = std::mismatch(exported_moves.begin(), exported_moves.end(), result.moves.begin(),
                                          [](const auto &exported, const auto &reloaded) {
                                              return reloaded.gcode_id == (exported.gcode_id == 0 ? 0 : exported.gcode_id + 1);
                                          });
    INFO("first difference at move " << difference.first - exported_moves.begin());
    CHECK(difference.first == exported_moves.end());
}

TEST_CASE("Reloaded moves take the overhang metadata of the edited G-code", "[GCodeProcessor][Overhang]")
{
    // A script that removes every overhang metadata comment, or one that only prepends a comment.
    const bool strip = GENERATE(true, false);
    CAPTURE(strip);
    Print print;
    Model model;
    Test::init_print({ Test::TestMesh::overhang }, print, model, { { "gcode_overhangs", 1 } });
    GCodeProcessorResult result;
    const std::string    gcode = Test::gcode(print, &result);
    REQUIRE(result.has_overhang_metadata);
    // The model overhangs, so the readings checked below are not all zero.
    REQUIRE(std::any_of(result.moves.begin(), result.moves.end(), [](const GCodeProcessorResult::MoveVertex &move) {
        return move.type == EMoveType::Extrude && move.overhang_percentage > 0.f;
    }));
    const auto exported_moves    = result.moves;
    const auto exported_profiles = result.overhang_line_profiles;
    // Stands in for a line profile of the exported file, which the moves of the edited file do not index.
    result.overhang_line_profiles.push_back({ Vec3f::Zero(), Vec3f::UnitX(), { { 1, 0.f }, { 2, 100.f } } });

    std::string        edited = strip ? "" : ";EDITED\n";
    std::istringstream lines(gcode);
    for (std::string line; std::getline(lines, line);)
        if (!strip || line.rfind(';', 0) != 0 || line.find("OVERHANG") == std::string::npos)
            edited += line + "\n";
    ScopedTemporaryFile temp(".gcode");
    save_string_file(temp.path(), edited);
    result.filename = temp.string();
    print.reload_gcode_moves(&result);

    CHECK(result.has_overhang_metadata == !strip);
    if (strip) {
        CHECK(result.overhang_line_profiles.empty());
        return;
    }
    // The kept metadata is read again: the edited file's own profiles replace the stand-in, and every extrusion keeps
    // its reading.
    CHECK(result.overhang_line_profiles.size() == exported_profiles.size());
    REQUIRE(result.moves.size() == exported_moves.size());
    size_t extrusions = 0;
    size_t changed    = 0;
    for (size_t i = 0; i < exported_moves.size(); ++i) {
        if (exported_moves[i].type != EMoveType::Extrude || exported_moves[i].internal_only)
            continue;
        ++extrusions;
        if (std::abs(result.moves[i].overhang_percentage - exported_moves[i].overhang_percentage) > 1e-5f ||
            std::abs(result.moves[i].overhang_width_ratio - exported_moves[i].overhang_width_ratio) > 1e-5f)
            ++changed;
    }
    CHECK(extrusions > 0);
    CHECK(changed == 0);
}

TEST_CASE("Rewritten G-code that cannot be re-read keeps the moves and hides the G-code window", "[GCodeProcessor]")
{
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model);
    GCodeProcessorResult result;
    const std::string    gcode          = Test::gcode(print, &result);
    const auto           exported_moves = result.moves;

    // A script that strips the trailing config block, which the G-code reader needs.
    const size_t config_block = gcode.find("; CONFIG_BLOCK_START");
    REQUIRE(config_block != std::string::npos);
    ScopedTemporaryFile temp(".gcode");
    save_string_file(temp.path(), gcode.substr(0, config_block));
    result.filename = temp.string();
    print.reload_gcode_moves(&result);

    CHECK(result.lines_ends.empty());
    REQUIRE(result.moves.size() == exported_moves.size());
    CHECK(result.moves.back().gcode_id == exported_moves.back().gcode_id);
}

TEST_CASE("The plate's center of mass takes every extrusion of G-code without a print behind it", "[GCodeProcessor]")
{
    GCodeProcessorResult result;
    process_two_objects(result);

    CHECK(result.object_masses.empty());
    CHECK(result.body_masses.empty());
    const GCodeProcessorResult::ObjectMass &plate = result.plate_mass;
    REQUIRE(plate.printed_up_to_layer.size() == 2);
    CHECK_THAT((center_of(plate.printed_up_to_layer.front()) -
                weighted_center({ { 1., a_brim }, { 1., a_support }, { 1., a_wall_0 }, { 2., b_wall } })).norm(),
               Catch::Matchers::WithinAbs(0., 1e-5));
    CHECK_THAT((center_of(plate.printed_up_to_layer.back()) -
                weighted_center({ { 1., a_brim }, { 1., a_support }, { 1., a_wall_0 }, { 2., b_wall }, { 1., a_wall_1 } })).norm(),
               Catch::Matchers::WithinAbs(0., 1e-5));

    // Each bead weighs its volume at the default density and spreads along its move, (a^2 + ab + b^2) / 3 for one from
    // a to b: the brim from x 8 to 12 at y 8, the support at x 10 from y 20 to 30, A's walls from x 10 to 20 at y 10 and
    // B's from x 50 to 60 at y 50 with twice the filament, all at z 0.1 but A's second wall at 0.3.
    const GCodeProcessorResult::ObjectMass::Sum total = plate.total();
    CHECK_THAT(total.mass / total.volume, Catch::Matchers::WithinRel(double(DEFAULT_FILAMENT_DENSITY), 1e-6));
    const Vec3d second = total.second / total.mass;
    CHECK_THAT(second.x(), Catch::Matchers::WithinRel((304. / 3. + 100. + 2. * 700. / 3. + 2. * 9100. / 3.) / 6., 1e-6));
    CHECK_THAT(second.y(), Catch::Matchers::WithinRel((64. + 1900. / 3. + 2. * 100. + 2. * 2500.) / 6., 1e-6));
    CHECK_THAT(second.z(), Catch::Matchers::WithinRel((5. * 0.01 + 0.09) / 6., 1e-5));
    // Each bead runs along one axis, so x y is the fixed coordinate times the middle of the other.
    CHECK_THAT(total.cross.x() / total.mass,
               Catch::Matchers::WithinRel((8. * 10. + 10. * 25. + 2. * 10. * 15. + 2. * 50. * 55.) / 6., 1e-6));
    // The beads' center lines, brim and support included, from the first layer's bottom to the second's top.
    CHECK_THAT((plate.box.min - Vec3d(8., 8., 0.)).norm(), Catch::Matchers::WithinAbs(0., 1e-5));
    CHECK_THAT((plate.box.max - Vec3d(60., 50., 0.4)).norm(), Catch::Matchers::WithinAbs(0., 1e-5));
    CHECK_FALSE(plate.belt_box.defined);
}

TEST_CASE("A belt print's mass keeps its weight and takes its center, spread and box to the model's frame", "[GCodeProcessor]")
{
    DynamicPrintConfig belt;
    belt.set_deserialize_strict({ { "belt_printer", 1 }, { "belt_slice_rotation", "x" }, { "belt_slice_rotation_angle", 45 } });
    GCodeProcessorResult result;
    process_two_objects(result, belt);
    FullPrintConfig belt_config;
    belt_config.apply(belt, true);
    // The back-transform shears; the preview moves it as well, to lay the toolpaths on the model.
    const Transform3d trafo = Geometry::translation_transform(Vec3d(5., -20., 3.)) *
                              BeltTransformPipeline::build_gcode_back_transform(belt_config);
    REQUIRE_FALSE(trafo.linear().isDiagonal());
    const GCodeProcessorResult::ObjectMass &plate  = result.plate_mass;
    GCodeProcessorResult::ObjectMass        mapped = plate;
    mapped.transform(trafo);

    const auto spread = [](const GCodeProcessorResult::ObjectMass::Sum &sum) {
        const Vec3d center = center_of(sum);
        return Matrix3d(sum.second_moments() / sum.mass - center * center.transpose());
    };
    REQUIRE(mapped.printed_up_to_layer.size() == plate.printed_up_to_layer.size());
    for (size_t layer = 0; layer < plate.printed_up_to_layer.size(); ++layer) {
        const GCodeProcessorResult::ObjectMass::Sum &before = plate.printed_up_to_layer[layer];
        const GCodeProcessorResult::ObjectMass::Sum &after  = mapped.printed_up_to_layer[layer];
        CHECK_THAT(after.mass, Catch::Matchers::WithinRel(before.mass, 1e-12));
        CHECK_THAT(after.volume, Catch::Matchers::WithinRel(before.volume, 1e-12));
        CHECK_THAT((center_of(after) - trafo * center_of(before)).norm(), Catch::Matchers::WithinAbs(0., 1e-9));
        CHECK_THAT((spread(after) - trafo.linear() * spread(before) * trafo.linear().transpose()).norm(),
                   Catch::Matchers::WithinAbs(0., 1e-6));
    }

    // The mapped ends of the beads' center lines at the bottom and the top of their layers: the brim, the support, A's and B's
    // walls on the first layer and A's on the second.
    BoundingBoxf3 beads;
    for (const auto &[from, to, bottom] : { std::tuple(Vec2d(8., 8.), Vec2d(12., 8.), 0.), std::tuple(Vec2d(10., 20.), Vec2d(10., 30.), 0.),
                                            std::tuple(Vec2d(10., 10.), Vec2d(20., 10.), 0.), std::tuple(Vec2d(50., 50.), Vec2d(60., 50.), 0.),
                                            std::tuple(Vec2d(10., 10.), Vec2d(20., 10.), 0.2) })
        for (const Vec2d &end : { from, to })
            for (const double z : { bottom, bottom + 0.2 })
                beads.merge(trafo * Vec3d(end.x(), end.y(), z));
    REQUIRE(mapped.box.defined);
    CHECK_THAT((mapped.box.min - beads.min).norm(), Catch::Matchers::WithinAbs(0., 1e-5));
    CHECK_THAT((mapped.box.max - beads.max).norm(), Catch::Matchers::WithinAbs(0., 1e-5));
}

TEST_CASE("Each sliced cube's center of mass is its center, and the brim lowers the plate's printed one", "[GCodeProcessor]")
{
    const bool copies = GENERATE(false, true);
    INFO((copies ? "two copies of one cube" : "two cubes"));
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "skirt_loops", 0 }, { "brim_type", "outer_only" }, { "brim_width", 5 }, { "combine_brims", 0 } });
    std::vector<TriangleMesh> cubes{ Test::cube(20) };
    if (!copies)
        cubes.emplace_back(Test::cube(20));
    Print print;
    Model model;
    Test::init_print(std::move(cubes), print, model, config, nullptr, true, copies ? 2 : 1);
    GCodeProcessorResult result;
    Test::gcode(print, &result);

    CHECK(result.body_masses.empty());
    REQUIRE(result.object_masses.size() == 2);
    for (const ModelObject *object : model.objects)
        for (size_t instance = 0; instance < object->instances.size(); ++instance) {
            const Vec3d center = object->instance_bounding_box(instance).center();
            const auto  mass   = std::min_element(result.object_masses.begin(), result.object_masses.end(), [&center](const auto &l, const auto &r) {
                return (center_of(l.total()) - center).squaredNorm() < (center_of(r.total()) - center).squaredNorm();
            });
            // Off the center only by the infill's alignment and the top and bottom shells.
            const Vec3d part = center_of(mass->total());
            CHECK_THAT(part.x(), Catch::Matchers::WithinAbs(center.x(), 0.5));
            CHECK_THAT(part.y(), Catch::Matchers::WithinAbs(center.y(), 0.5));
            CHECK_THAT(part.z(), Catch::Matchers::WithinAbs(center.z(), 1.));
            // The outer walls' center lines run half a line inside the cube's sides, of copies touching each other too.
            const BoundingBoxf3 box = object->instance_bounding_box(instance);
            for (int axis = 0; axis < 3; ++axis) {
                CHECK_THAT(mass->box.min[axis], Catch::Matchers::WithinAbs(box.min[axis], 0.3));
                CHECK_THAT(mass->box.max[axis], Catch::Matchers::WithinAbs(box.max[axis], 0.3));
            }
        }
    GCodeProcessorResult::ObjectMass::Sum objects;
    for (const GCodeProcessorResult::ObjectMass &object : result.object_masses)
        objects.add(object.total());
    const GCodeProcessorResult::ObjectMass::Sum plate = result.plate_mass.total();
    CHECK(plate.mass > objects.mass);
    CHECK(center_of(plate).z() < center_of(objects).z());
}

TEST_CASE("Each cube's raft is its support, centered below it", "[GCodeProcessor]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "skirt_loops", 0 }, { "brim_type", "no_brim" }, { "raft_layers", 3 } });
    Print print;
    Model model;
    Test::init_print({ Test::cube(20), Test::cube(20) }, print, model, config);
    GCodeProcessorResult result;
    Test::gcode(print, &result);

    REQUIRE(result.support_masses.size() == 2);
    for (size_t i = 0; i < 2; ++i) {
        const GCodeProcessorResult::ObjectMass::Sum support = result.support_masses[i].total();
        const Vec3d                                 object  = center_of(result.object_masses[i].total());
        REQUIRE(support.mass > 0.);
        CHECK_THAT(center_of(support).x(), Catch::Matchers::WithinAbs(object.x(), 1.));
        CHECK_THAT(center_of(support).y(), Catch::Matchers::WithinAbs(object.y(), 1.));
        CHECK(center_of(support).z() < 1.);
    }
}

TEST_CASE("A spiral vase cube counts all its extrusions, rising through each layer", "[GCodeProcessor]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "skirt_loops", 0 }, { "brim_type", "no_brim" }, { "spiral_mode", 1 }, { "wall_loops", 1 },
                                    { "top_shell_layers", 0 }, { "sparse_infill_density", 0 } });
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model, config);
    GCodeProcessorResult result;
    Test::gcode(print, &result);

    REQUIRE(result.object_masses.size() == 1);
    CHECK_THAT(result.object_masses.front().total().mass, Catch::Matchers::WithinRel(result.plate_mass.total().mass, 1e-6));
}

TEST_CASE("Each separate part of an assembly gets its center of mass, overlapping parts one", "[GCodeProcessor]")
{
    const bool overlapping = GENERATE(false, true);
    // Separated infills finds the bodies first, which the G-code export then takes.
    const bool separated = GENERATE(false, true);
    INFO((overlapping ? "overlapping parts" : "separate parts") << (separated ? ", separated infills" : ""));
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "skirt_loops", 0 }, { "brim_type", "no_brim" }, { "separated_infills", separated ? 1 : 0 } });
    TriangleMesh first = make_cube(20, 20, 20);
    TriangleMesh second = make_cube(20, 20, 20);
    first.translate(50, 50, 0);
    second.translate(overlapping ? 60 : 90, 50, 0);
    Print print;
    Model model;
    Test::init_print({ first }, print, model, config, nullptr, false);
    model.objects.front()->add_volume(std::move(second), ModelVolumeType::MODEL_PART, false);
    print.apply(model, config);
    GCodeProcessorResult result;
    Test::gcode(print, &result);

    REQUIRE(result.object_masses.size() == 1);
    CHECK(result.object_masses.front().assembly);
    // One body is the object itself.
    if (overlapping) {
        CHECK(result.body_masses.empty());
        return;
    }
    REQUIRE(result.body_masses.size() == 2);
    CHECK(print.objects().front()->separated_body_bboxes().size() == (separated ? 2 : 0));
    const ModelObject &object = *model.objects.front();
    for (const ModelVolume *volume : object.volumes) {
        const Vec3d center = volume->mesh().transformed_bounding_box(object.instances.front()->get_matrix() * volume->get_matrix()).center();
        const auto  body   = std::min_element(result.body_masses.begin(), result.body_masses.end(), [&center](const auto &l, const auto &r) {
            return (center_of(l.total()) - center).squaredNorm() < (center_of(r.total()) - center).squaredNorm();
        });
        const Vec3d part = center_of(body->total());
        CHECK_THAT(part.x(), Catch::Matchers::WithinAbs(center.x(), 0.5));
        CHECK_THAT(part.y(), Catch::Matchers::WithinAbs(center.y(), 0.5));
        CHECK_THAT(part.z(), Catch::Matchers::WithinAbs(center.z(), 1.));
    }
}

TEST_CASE("Each extrusion weighs its filament's density", "[GCodeProcessor]")
{
    // Two like cubes, the second's filament three times as dense.
    DynamicPrintConfig config = Test::multifilament_config(2, { { "filament_density", "1,3" }, { "skirt_loops", 0 }, { "brim_type", "no_brim" } });
    const std::vector<std::vector<ConfigBase::SetDeserializeItem>> overrides{ { { "extruder", 1 } }, { { "extruder", 2 } } };
    Print print;
    Model model;
    Test::init_print({ Test::cube(20), Test::cube(20) }, print, model, config, &overrides);
    GCodeProcessorResult result;
    Test::gcode(print, &result);

    REQUIRE(result.object_masses.size() == 2);
    std::vector<const GCodeProcessorResult::ObjectMass *> masses;
    for (const ModelObject *object : model.objects) {
        const Vec3d center = object->instance_bounding_box(0).center();
        masses.emplace_back(&*std::min_element(result.object_masses.begin(), result.object_masses.end(), [&center](const auto &l, const auto &r) {
            return (center_of(l.total()) - center).squaredNorm() < (center_of(r.total()) - center).squaredNorm();
        }));
    }
    CHECK_THAT(masses[1]->total().mass / masses[0]->total().mass, Catch::Matchers::WithinRel(3., 0.02));
    // The plate's center lies three quarters of the way to the dense cube.
    const Vec3d plate = center_of(result.plate_mass.total());
    const Vec3d light = center_of(masses[0]->total());
    const Vec3d dense = center_of(masses[1]->total());
    CHECK_THAT((plate - light).dot(dense - light) / (dense - light).squaredNorm(), Catch::Matchers::WithinAbs(0.75, 0.01));
}

TEST_CASE("Prime tower volume is credited to the filament that extruded it", "[GCodeProcessor][Regression]")
{
    // T0 prints a sparse tower stretch of 2 mm of filament with no tool change block around it, then a
    // tool change block switches to T1, which purges 1 mm. Both filaments share one nozzle, or each
    // has its own.
    const bool own_nozzles = GENERATE(false, true);
    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75, 1.75 };
    config.filament_map.values      = own_nozzles ? std::vector<int>{ 1, 2 } : std::vector<int>{ 1, 1 };
    if (own_nozzles) {
        config.nozzle_diameter.values = { 0.4, 0.4 };
        config.nozzle_volume.values   = { 0., 0. };
    }
    const std::string tower       = "; FEATURE: " + ExtrusionEntity::role_to_string(erWipeTower) + "\n";
    const std::string tower_start = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Wipe_Tower_Start, true) + "\n";
    const std::string tower_end   = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Wipe_Tower_End, true) + "\n";
    const std::string gcode = "M83\nG90\nT0\n; CHANGE_LAYER\nG1 X10 Y10 Z0.2 F12000\n" + tower +
                              "G1 X20 Y10 E1\nG1 X20 Y20 E1\n" + tower_start + "T1\n" + tower + "G1 X30 Y20 E1\n" + tower_end;

    GCodeProcessor processor;
    // A Bambu machine reads the "; FEATURE: " tags this G-code uses.
    processor.set_machine(Machine::from_bambu_flag(true));
    processor.reset();
    processor.initialize("tower.gcode");
    processor.initialize_result_moves();
    processor.apply_config(config);
    processor.process_buffer(gcode);
    processor.finalize(false);

    INFO("own nozzles " << own_nozzles);
    const std::map<size_t, double> &volumes    = processor.result().print_statistics.wipe_tower_volumes_per_extruder;
    const double                    mm3_per_mm = PI / 4. * 1.75 * 1.75;
    REQUIRE(volumes.count(0) == 1);
    REQUIRE(volumes.count(1) == 1);
    CHECK_THAT(volumes.at(0), Catch::Matchers::WithinRel(2. * mm3_per_mm, 0.01));
    CHECK_THAT(volumes.at(1), Catch::Matchers::WithinRel(1. * mm3_per_mm, 0.01));
}

namespace {

const std::string OUTER_OVERHANG_TAG = "; OUTER_OVERHANG_WALL\n";

// A closed square at X/Y 10..50, printed from where the nozzle stands.
std::string square_moves() { return "G1 X10.1 Y10 E0.01 F3000\nG1 X50 Y10 E2\nG1 X50 Y50 E2\nG1 X10 Y50 E2\nG1 X10 Y10 E2\n"; }

std::string layer_start() { return "M83\nG90\n; CHANGE_LAYER\nG1 X10 Y10 Z0.2 F12000\n"; }
std::string feature(ExtrusionRole role) { return "; FEATURE: " + ExtrusionEntity::role_to_string(role) + "\n"; }

// Closes the seam candidate with an inner-wall move.
std::string inner_wall_end() { return feature(erPerimeter) + "G1 X12 Y12 E0.1\nG1 X30 Y12 E1\n"; }

// Streams G-code through the processor as an export does and returns its moves.
GCodeProcessorResult::Moves process_stream(const std::string &gcode)
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    // A Bambu machine reads the "; FEATURE: " tags these fixtures use.
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(true));
    processor.reset();
    processor.initialize("stream.gcode");
    processor.initialize_result_moves();
    processor.apply_config(config);
    processor.process_buffer(gcode);
    processor.finalize(false);
    return std::move(processor.result().moves);
}

GCodeProcessorResult::Moves seams_of(const GCodeProcessorResult::Moves &moves)
{
    GCodeProcessorResult::Moves seams;
    std::copy_if(moves.begin(), moves.end(), std::back_inserter(seams),
                 [](const GCodeProcessorResult::MoveVertex &move) { return move.type == EMoveType::Seam; });
    return seams;
}

void check_same_seams(const GCodeProcessorResult::Moves &actual, const GCodeProcessorResult::Moves &expected,
                      float tolerance)
{
    REQUIRE_FALSE(expected.empty());
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < actual.size(); ++i) {
        INFO("seam " << i);
        CHECK(actual[i].gcode_id == expected[i].gcode_id);
        CHECK_THAT(actual[i].position.x(), Catch::Matchers::WithinAbs(expected[i].position.x(), tolerance));
        CHECK_THAT(actual[i].position.y(), Catch::Matchers::WithinAbs(expected[i].position.y(), tolerance));
        CHECK_THAT(actual[i].position.z(), Catch::Matchers::WithinAbs(expected[i].position.z(), tolerance));
        CHECK_THAT(actual[i].actual_feedrate, Catch::Matchers::WithinAbs(expected[i].actual_feedrate, 1e-4));
    }
}

} // namespace

TEST_CASE("A tagged overhang wall gets the seam an outer wall would get", "[GCodeProcessor][OverhangSeam]")
{
    // An "Outer wall" tag with no move leaves the seam detector active without a first vertex.
    const bool outer_tag_first = GENERATE(false, true);
    INFO("outer tag first " << outer_tag_first);
    const auto wall = [&](ExtrusionRole role) {
        return layer_start() + (outer_tag_first ? feature(erExternalPerimeter) : "") + feature(role) + OUTER_OVERHANG_TAG +
               square_moves() + inner_wall_end();
    };
    const auto overhang = process_stream(wall(erOverhangPerimeter));
    check_same_seams(seams_of(overhang), seams_of(process_stream(wall(erExternalPerimeter))), 1e-5f);
    REQUIRE(seams_of(overhang).size() == 1);

    // The wall keeps its real role.
    CHECK(std::any_of(overhang.begin(), overhang.end(), [](const GCodeProcessorResult::MoveVertex &move) {
        return move.type == EMoveType::Extrude && move.extrusion_role == erOverhangPerimeter;
    }));
}

TEST_CASE("An overhang wall without the tag gets no seam", "[GCodeProcessor][OverhangSeam]")
{
    CHECK(seams_of(process_stream(layer_start() + feature(erOverhangPerimeter) + square_moves() + inner_wall_end())).empty());
}

TEST_CASE("The tag marks only the wall that follows it", "[GCodeProcessor][OverhangSeam]")
{
    const std::string travel = "G1 X80 Y80 F12000\nG1 X10 Y10 F12000\n";

    SECTION("an overhang wall after a tagged one")
    {
        const std::string gcode = layer_start() + feature(erOverhangPerimeter) + OUTER_OVERHANG_TAG + square_moves() + travel + square_moves() + travel;
        CHECK(seams_of(process_stream(gcode)).size() == 1);
    }
    SECTION("an overhang wall after a tagged wall that started as an outer wall")
    {
        const std::string gcode = layer_start() + feature(erExternalPerimeter) + OUTER_OVERHANG_TAG + square_moves() + travel +
                                  feature(erOverhangPerimeter) + square_moves() + travel;
        CHECK(seams_of(process_stream(gcode)).size() == 1);
    }
}

TEST_CASE("The tag waits for the printing move while the previous candidate closes", "[GCodeProcessor][OverhangSeam]")
{
    // No travel between the walls; the unretract after the tag closes the first wall's candidate.
    const std::string gcode = layer_start() + feature(erExternalPerimeter) + square_moves() + feature(erOverhangPerimeter) + OUTER_OVERHANG_TAG +
                              "G1 F3000\nG1 E0.8 F1800\n" + square_moves() + inner_wall_end();
    CHECK(seams_of(process_stream(gcode)).size() == 2);
}

TEST_CASE("A tagged wall with no move before it merges like an outer wall", "[GCodeProcessor][OverhangSeam]")
{
    // Two walls with no move between them: the detector keeps the first wall's candidate.
    const auto two_walls = [](ExtrusionRole second) {
        return layer_start() + feature(erExternalPerimeter) + square_moves() + feature(second) + OUTER_OVERHANG_TAG +
               "G1 X30 Y10 E1\nG1 X30 Y30 E1\nG1 X10 Y30 E1\nG1 X10 Y10 E1\n" + inner_wall_end();
    };
    check_same_seams(seams_of(process_stream(two_walls(erOverhangPerimeter))), seams_of(process_stream(two_walls(erExternalPerimeter))), 1e-5f);
}

TEST_CASE("Exported overhang outer walls get the seams of outer walls", "[GCodeProcessor][OverhangSeam]")
{
    // One wall, so every wall is an outer wall. Replaying the same G-code with "Overhang wall"
    // relabelled "Outer wall" gives the reference seams.
    const std::string seam_slope = GENERATE("none", "all");
    INFO("seam slope " << seam_slope);
    Print print;
    Model model;
    TriangleMesh sphere = make_sphere(25., PI / 36.);
    Test::init_print({ sphere }, print, model,
                     { { "detect_overhang_wall", true }, { "layer_height", 0.4 }, { "initial_layer_print_height", 0.4 },
                       { "wall_loops", 1 }, { "sparse_infill_density", "0%" }, { "top_shell_layers", 0 }, { "bottom_shell_layers", 0 },
                       { "skirt_loops", 0 }, { "brim_type", "no_brim" }, { "seam_slope_type", seam_slope }, { "seam_gap", "10%" },
                       { "z_offset", 0 } });
    GCodeProcessorResult exported;
    std::string          gcode = Test::gcode(print, &exported);
    REQUIRE(gcode.find("OUTER_OVERHANG_WALL") != std::string::npos);

    const std::string overhang = ExtrusionEntity::role_to_string(erOverhangPerimeter);
    const std::string outer    = ExtrusionEntity::role_to_string(erExternalPerimeter);
    for (size_t pos = gcode.find(overhang); pos != std::string::npos; pos = gcode.find(overhang, pos + outer.size()))
        gcode.replace(pos, overhang.size(), outer);
    ScopedTemporaryFile temp(".gcode");
    // Preserve exported line endings: Windows text mode can split a CRLF at a reader buffer
    // boundary and introduce an extra parsed line, invalidating the gcode_id comparison.
    std::ofstream(temp.string(), std::ios::binary) << gcode;
    GCodeProcessor processor;
    processor.set_machine(print.machine());
    processor.process_file(temp.string());

    check_same_seams(seams_of(exported.moves), seams_of(processor.get_result().moves), 1e-4f);
}

TEST_CASE("Inner walls of an exported sphere are not tagged", "[GCodeProcessor][OverhangSeam]")
{
    // A single island per layer has one outer wall, so one seam at most per layer.
    Print print;
    Model model;
    Test::init_print({ Test::TestMesh::sphere_50mm }, print, model,
                     { { "detect_overhang_wall", true }, { "layer_height", 0.4 }, { "initial_layer_print_height", 0.4 },
                       { "wall_loops", 2 }, { "sparse_infill_density", "0%" }, { "top_shell_layers", 0 }, { "bottom_shell_layers", 0 } });
    GCodeProcessorResult result;
    const std::string gcode = Test::gcode(print, &result);
    REQUIRE(gcode.find("OUTER_OVERHANG_WALL") != std::string::npos);

    std::set<int> layers;
    const auto seams = seams_of(result.moves);
    for (const GCodeProcessorResult::MoveVertex &seam : seams)
        layers.insert(int(std::lround(seam.position.z() * 10.f)));
    CHECK(layers.size() == seams.size());
}

TEST_CASE("A reset processor does not keep the previous G-code's pressure advance", "[GCodeProcessor][Regression]")
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    GCodeProcessor processor;
    // Streams G-code through the same processor, resetting it first as a reused one is.
    const auto process = [&](const std::string &gcode) {
        processor.reset();
        processor.initialize("stream.gcode");
        processor.initialize_result_moves();
        processor.apply_config(config);
        processor.process_buffer(gcode);
        processor.finalize(false);
        return processor.result().moves;
    };
    const auto is_extrusion = [](const GCodeProcessorResult::MoveVertex &move) { return move.type == EMoveType::Extrude; };
    const std::string square = "M83\nG90\nG1 X10 Y10 Z0.2 F12000\nG1 X50 Y10 E2 F3000\nG1 X50 Y50 E2\nG1 X10 Y50 E2\nG1 X10 Y10 E2\n";

    const GCodeProcessorResult::Moves with_pa = process("M900 K0.05\n" + square);
    REQUIRE(std::any_of(with_pa.begin(), with_pa.end(), is_extrusion));
    for (const GCodeProcessorResult::MoveVertex &move : with_pa)
        if (is_extrusion(move))
            CHECK_THAT(move.pressure_advance, Catch::Matchers::WithinAbs(0.05, 1e-6));

    const GCodeProcessorResult::Moves without_pa = process(square);
    REQUIRE(std::any_of(without_pa.begin(), without_pa.end(), is_extrusion));
    for (const GCodeProcessorResult::MoveVertex &move : without_pa)
        CHECK(move.pressure_advance == 0.0f);
}

namespace {

// A printer with `nozzles` nozzles over a 200 mm square bed: nozzle `filament_1_nozzle` reaches only
// `nozzle_area`, the others the whole bed. A 20 mm cube centered on `center` prints with filament 1,
// mapped to that nozzle and printable on every nozzle.
void slice_cube_in_nozzle_area(const Vec2ds &nozzle_area, const Vec2d &center, GCodeProcessorResult &result, int nozzles = 2,
                               int filament_1_nozzle = 1)
{
    const auto per_nozzle = [nozzles](const std::string &value) {
        std::string values = value;
        for (int i = 1; i < nozzles; ++i)
            values += "," + value;
        return values;
    };
    std::string extruder_ids = "1";
    for (int i = 2; i <= nozzles; ++i)
        extruder_ids += "," + std::to_string(i);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "nozzle_diameter",           per_nozzle("0.4") },
        { "printer_extruder_id",       extruder_ids },
        { "printer_extruder_variant",  per_nozzle("Direct Drive Standard") },
        { "extruder_offset",           per_nozzle("0x0") },
        { "printable_area",            "0x0,200x0,200x200,0x200" },
        { "printable_height",          100 },
        { "extruder_printable_height", per_nozzle("100") },
        // One filament, so one purge volume per nozzle, as the GUI and the CLI size it.
        { "flush_volumes_matrix",      per_nozzle("0") },
        { "skirt_loops",               0 },
        { "brim_type",                 "no_brim" },
        { "layer_change_gcode",        "G92 E0\n" }, // validate() relative-E reset
        { "filament_map_mode",         "Manual" },
        { "filament_map",              filament_1_nozzle },
        { "filament_printable",        -1 },
    });
    // Other per-nozzle printer options, at their defaults.
    for (const char *key : { "extruder_type", "nozzle_volume_type", "min_layer_height", "max_layer_height", "extruder_max_nozzle_count" })
        dynamic_cast<ConfigOptionVectorBase *>(config.option(key))->resize(nozzles);
    const Vec2ds bed { Vec2d(0., 0.), Vec2d(200., 0.), Vec2d(200., 200.), Vec2d(0., 200.) };
    std::vector<Vec2ds> areas(nozzles, bed);
    areas[filament_1_nozzle - 1] = nozzle_area;
    config.set_key_value("extruder_printable_area", new ConfigOptionPointsGroups(areas));

    TriangleMesh mesh = Test::cube(20);
    mesh.translate(float(center.x() - 10.), float(center.y() - 10.), 0.f);
    Print print;
    Model model;
    Test::init_print(std::vector<TriangleMesh>{ std::move(mesh) }, print, model, config, nullptr, false);
    REQUIRE_THAT(print.validate().string, Catch::Matchers::Equals(std::string()));
    Test::gcode(print, &result);
}

// A nozzle's area inset from the bed on one side, on two adjacent sides (leaving an L-shaped
// unprintable region), on three (a U) and on all four (a frame). Each contains the bed center and
// has an X 150 edge; all but the first also have a Y 50 edge, meeting it in an inner corner.
Vec2ds inset_nozzle_area(int sides)
{
    switch (sides) {
    case 1: return { Vec2d(0., 0.), Vec2d(150., 0.), Vec2d(150., 200.), Vec2d(0., 200.) };
    case 2: return { Vec2d(0., 50.), Vec2d(150., 50.), Vec2d(150., 200.), Vec2d(0., 200.) };
    case 3: return { Vec2d(50., 50.), Vec2d(150., 50.), Vec2d(150., 200.), Vec2d(50., 200.) };
    default: return { Vec2d(50., 50.), Vec2d(150., 50.), Vec2d(150., 150.), Vec2d(50., 150.) };
    }
}

// Runs the post-slice area check alone on one object whose filament 1 extrudes through `path`, in bed
// coordinates, on a plate whose origin is `plate_origin`. Filament 1 maps to `filament_1_nozzle`;
// nozzle 1 reaches only `nozzle_1_area` of a 200 mm square bed and nozzle 2 all of it.
void check_path_in_nozzle_area(const Vec2ds &nozzle_1_area, const Vec2ds &path, const Vec2d &plate_origin, GCodeProcessorResult &result,
                               int filament_1_nozzle = 1)
{
    const Vec2ds bed { Vec2d(0., 0.), Vec2d(200., 0.), Vec2d(200., 200.), Vec2d(0., 200.) };
    // Built as Print::get_extruder_unprintable_polygons() builds them.
    const std::vector<Polygons> unprintable_areas { diff(Polygon::new_scale(bed), Polygon::new_scale(nozzle_1_area)), Polygons() };

    GCodeProcessor processor;
    processor.set_xy_offset(plate_origin.x(), plate_origin.y());
    for (const Vec2d &point : path) {
        GCodeProcessorResult::MoveVertex move;
        move.type            = EMoveType::Extrude;
        move.extrusion_role  = erExternalPerimeter;
        move.extruder_id     = 0; // filament 1
        move.object_label_id = 1;
        // The processor stores moves with the plate origin added.
        move.position = Vec3f(float(point.x() + plate_origin.x()), float(point.y() + plate_origin.y()), 0.2f);
        move.print_z  = 0.2f;
        processor.result().moves.emplace_back(move);
    }
    processor.check_multi_extruder_gcode_valid(2, bed, 100., {}, unprintable_areas, { 100., 100. }, { filament_1_nozzle }, { {}, {} });
    result = std::move(processor.extract_result());
}

// The tag family of the overhang tests and helpers below that do not choose one, and of the machine those tests give
// their processors.
constexpr bool bambu_tags = true;

// Orca: Attach the same standalone inline marker emitted by GCode.cpp without coupling tests to
// comment spacing. Callers may retain an existing description before the added semicolon-delimited field.
std::string bind_overhang_profile(std::string arc,
    GCodeProcessor::ETags marker = GCodeProcessor::ETags::Overhang_Arc_Apply, bool bbl_tags = bambu_tags)
{
    assert(!arc.empty() && arc.back() == '\n');
    arc.insert(arc.size() - 1, ";" + GCodeProcessor::reserved_tag(marker, bbl_tags));
    return arc;
}

// Orca: The processor keeps overhang readings only for the roles GCode.cpp measures, so moves without
// a role tag read N/A. `bbl_tags` is the tag family of the processor that reads it.
std::string measured_role_tag(bool bbl_tags = bambu_tags)
{
    return ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, bbl_tags) + ExtrusionEntity::role_to_string(erPerimeter) + "\n";
}

} // namespace

TEST_CASE("A path inside its nozzle's printable area passes the area check however many sides the area is inset on", "[GCodeProcessor][Regression]")
{
    // A cube at the bed center, or at X 125-145, Y 55-75: 5 mm inside the X 150 and Y 50 edges, in the
    // inner corner where they meet. The area inset on one side has no Y 50 edge, so no corner.
    const auto [sides, in_corner] = GENERATE(table<int, bool>(
        { { 1, false }, { 2, false }, { 2, true }, { 3, false }, { 3, true }, { 4, false }, { 4, true } }));
    const Vec2d center = in_corner ? Vec2d(135., 65.) : Vec2d(100., 100.);
    INFO("area inset on " << sides << " side(s), cube " << (in_corner ? "in the inner corner" : "at the bed center"));
    GCodeProcessorResult result;
    slice_cube_in_nozzle_area(inset_nozzle_area(sides), center, result);

    CHECK((result.gcode_check_result.error_code & 1) == 0);
    CHECK(result.gcode_check_result.print_area_error_infos.empty());
    // Nor is nozzle 1 marked as unable to print filament 1.
    REQUIRE_FALSE(result.limit_filament_maps.empty());
    CHECK((result.limit_filament_maps[0] & 1) == 0);
}

TEST_CASE("A path leaving its nozzle's printable area fails the area check however many sides the area is inset on", "[GCodeProcessor][Regression]")
{
    const int sides = GENERATE(1, 2, 3, 4);
    INFO("area inset on " << sides << " side(s)");
    // X 165-185: on the bed, past the area's X 150 edge in every shape.
    GCodeProcessorResult result;
    slice_cube_in_nozzle_area(inset_nozzle_area(sides), Vec2d(175., 100.), result);

    CHECK((result.gcode_check_result.error_code & 1) == 1);
    REQUIRE(result.gcode_check_result.print_area_error_infos.count(0) == 1);
    CHECK_FALSE(result.gcode_check_result.print_area_error_infos.at(0).empty());
    REQUIRE_FALSE(result.limit_filament_maps.empty());
    CHECK((result.limit_filament_maps[0] & 1) == 1);
}

TEST_CASE("A path flush against its nozzle's printable area edge fails the area check and one 0.1 mm inside it passes", "[GCodeProcessor][Regression]")
{
    // Nozzle 1 reaches X 0-150, Y 50-200, leaving an L-shaped unprintable region whose bounding box is
    // the whole bed. The check tests path centerlines, not the width of the extruded line.
    const Vec2ds nozzle_1_area = inset_nozzle_area(2);
    const bool   x_edge        = GENERATE(true, false);
    const bool   flush         = GENERATE(true, false);
    // A 20 mm square with one side along the edge, or that side alone, whose bounding box has no area.
    const bool line = GENERATE(false, true);
    // A plate origin shifts the path but not the areas, and the check must undo the shift. Plates
    // after the first sit at positive X and negative Y.
    const bool  first_plate  = GENERATE(true, false);
    const Vec2d plate_origin = first_plate ? Vec2d(0., 0.) : Vec2d(240., -240.);
    INFO((line ? "line " : "square ") << (flush ? "flush against" : "0.1 mm inside") << " the " << (x_edge ? "X 150" : "Y 50")
                                      << " edge, plate origin at " << plate_origin.x() << ", " << plate_origin.y());
    const double gap    = flush ? 0. : 0.1;
    const Vec2d  a      = x_edge ? Vec2d(150. - gap, 100.) : Vec2d(100., 50. + gap);
    const Vec2d  b      = x_edge ? Vec2d(150. - gap, 120.) : Vec2d(120., 50. + gap);
    const Vec2d  inward = x_edge ? Vec2d(-20., 0.) : Vec2d(0., 20.);
    const Vec2ds path   = line ? Vec2ds{ a, b } : Vec2ds{ a, b, Vec2d(b + inward), Vec2d(a + inward) };

    GCodeProcessorResult result;
    check_path_in_nozzle_area(nozzle_1_area, path, plate_origin, result);

    const int expected = flush ? 1 : 0;
    CHECK((result.gcode_check_result.error_code & 1) == expected);
    REQUIRE_FALSE(result.limit_filament_maps.empty());
    CHECK((result.limit_filament_maps[0] & 1) == expected);
}

TEST_CASE("A filament mapped to no nozzle has no errors listed under a nozzle", "[GCodeProcessor][Regression]")
{
    // A filament map entry of 0 names no nozzle. This path, past the bed's X 200 edge, would otherwise
    // be listed under nozzle index -1, which the error message uses to look up the nozzle's name.
    const Vec2ds path { Vec2d(210., 100.), Vec2d(230., 100.), Vec2d(230., 120.), Vec2d(210., 120.) };
    GCodeProcessorResult result;
    check_path_in_nozzle_area(inset_nozzle_area(2), path, Vec2d(0., 0.), result, 0);

    CHECK(result.gcode_check_result.print_area_error_infos.count(-1) == 0);
}

TEST_CASE("A released preview payload keeps its metadata and comes back from the plate's G-code file", "[GCodeProcessor]")
{
    // A real slice, so the result carries everything a plate reports from it: filename, statistics,
    // filament data and the per-move payload.
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model, DynamicPrintConfig::full_print_config());

    GCodeProcessorResult result;
    const std::string    gcode_text = Test::gcode(print, &result);
    REQUIRE(result.moves.size() > 0);

    // The plate keeps its G-code file after releasing the payload, and restores from it.
    ScopedTemporaryFile gcode_file(".gcode");
    {
        std::ofstream output(gcode_file.string());
        output << gcode_text;
    }
    result.filename = gcode_file.string();

    constexpr size_t normal   = static_cast<size_t>(PrintEstimatedStatistics::ETimeMode::Normal);
    const size_t     moves    = result.moves.size();
    const size_t     lines    = result.lines_ends.size();
    const double     time     = result.print_statistics.modes[normal].time;
    const size_t     extruders = result.filaments_count;
    REQUIRE(time > 0.0);

    // The per-layer statistics document was produced by the export, while the moves were there.
    const std::string statistics = gcode_statistics_json(result);
    REQUIRE_FALSE(statistics.empty());

    result.release_preview_payload();

    // The per-move payload is what a project with many plates must not keep for every plate, and
    // swapping the block deque for an empty one is what actually gives the memory back.
    CHECK(result.moves.empty());
    CHECK(result.lines_ends.empty());
    // Everything the plate list, the all-plate statistics and the 3MF export read stays put.
    CHECK(result.filename == gcode_file.string());
    CHECK(result.filaments_count == extruders);
    CHECK_THAT(result.print_statistics.modes[normal].time, Catch::Matchers::WithinAbs(time, 1e-9));
    // Including the statistics document itself: it is not summed from moves again, so it is the
    // same text the export produced and the 3MF export can still write it.
    CHECK(gcode_statistics_json(result) == statistics);

    // Restoring is the same GCodeProcessor::process_file() path a reloaded project takes.
    print.reload_gcode_moves(&result);

    CHECK(result.moves.size() == moves);
    CHECK(result.lines_ends.size() == lines);
    // Reading the moves back must not rewrite the statistics the plate already reports.
    CHECK_THAT(result.print_statistics.modes[normal].time, Catch::Matchers::WithinAbs(time, 1e-9));

    // A plate that has the file but neither the document nor the moves - what opening a sliced 3MF
    // gives - produces the document by summing the file instead of reporting empty statistics.
    // Clearing the cache is what forces that path; it is the fallback the plate relies on.
    result.statistics_json.clear();
    const std::string from_file = print.gcode_statistics_from_file(result);
    CHECK_FALSE(from_file.empty());
    // And the fallback keeps what it summed, so the next export of this plate does not parse the
    // file again.
    CHECK(result.statistics_json == from_file);
    // The document of an empty move list has no layers; this file has them.
    CHECK(from_file.find("\"layers\": []") == std::string::npos);
}

TEST_CASE("Statistics availability follows the cached document and the moves", "[GCodeProcessor]")
{
    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model, DynamicPrintConfig::full_print_config());

    GCodeProcessorResult result;
    const std::string    gcode_text = Test::gcode(print, &result);
    REQUIRE(result.moves.size() > 0);

    // Resident moves are enough to sum the document from, and are what the export has.
    CHECK(has_gcode_statistics(result));
    const std::string from_moves = gcode_statistics_json(result);
    REQUIRE_FALSE(from_moves.empty());
    // Empty, non-empty; the document is summed either way.
    CHECK(from_moves.find("\"layers\": []") == std::string::npos);

    result.cache_statistics_json();
    REQUIRE_FALSE(result.statistics_json.empty());
    // The cache is what keeps the document available once the moves are gone.
    result.release_preview_payload();
    REQUIRE(result.moves.empty());
    CHECK(has_gcode_statistics(result));
    CHECK(gcode_statistics_json(result) == result.statistics_json);

    // A copy carries both, so a result handed between the export and the plate data keeps its
    // document.
    GCodeProcessorResult copy;
    copy = result;
    CHECK(copy.statistics_json == result.statistics_json);
    CHECK(copy.moves.empty());

    // reset() starts a new round: the payload and the document of the round it named are dropped,
    // so nothing may serve them as if they described the new one.
    result.reset();
    CHECK(result.statistics_json.empty());
    CHECK(result.moves.empty());
    CHECK_FALSE(has_gcode_statistics(result));
    // The filename survives a reset, so "there is a file" must not be taken for "there is a
    // document or a payload".
    result.filename = "some/earlier/plate.gcode";
    CHECK_FALSE(has_gcode_statistics(result));
}

TEST_CASE("A statistics document without layers holds no statistics", "[GCodeProcessor]")
{
    // The document a result without moves sums to: well formed, and empty. It is what an export
    // would otherwise write while reporting success, so "the string is not empty" is not the test.
    GCodeProcessorResult empty;
    const std::string    empty_document = gcode_statistics_json(empty);
    REQUIRE_FALSE(empty_document.empty());
    CHECK(empty_document.find("\"layers\": []") != std::string::npos);
    CHECK_FALSE(statistics_json_has_data(empty_document));

    for (const char *not_a_document : { "{ this is not json", "[]", "" })
        CHECK_FALSE(statistics_json_has_data(not_a_document));

    Print print;
    Model model;
    Test::init_print({ Test::cube(20) }, print, model, DynamicPrintConfig::full_print_config());
    GCodeProcessorResult result;
    Test::gcode(print, &result);
    result.cache_statistics_json();
    REQUIRE_FALSE(result.statistics_json.empty());
    CHECK(statistics_json_has_data(result.statistics_json));
}

TEST_CASE("A preview payload is restorable only from the G-code its own export completed", "[GCodeProcessor]")
{
    // A plate that gets re-sliced goes through GCodeProcessorResult::reset(), and reset() keeps the
    // filename: until the new export has completed, the result still names the file of the earlier
    // round, and that file is still on disk. Dropping the payload against it - or reading that file
    // back - would present an old slice as the current one, which is exactly the state a plate is
    // left in when its slice or its G-code export fails.
    ScopedTemporaryFile gcode_file(".gcode");
    {
        std::ofstream output(gcode_file.string());
        output << "; G-code of an earlier round, still on disk\n";
    }

    GCodeProcessorResult result;
    result.filename = gcode_file.string();
    // The file exists, but no export of this result wrote it.
    CHECK_FALSE(result.preview_payload_restorable());

    // The export that wrote this file completed: now the payload may go and come back from it.
    result.mark_export_completed();
    CHECK(result.preview_payload_restorable());

    // Dropping the payload must not drop the source - that is what makes releasing it safe.
    result.moves.resize(4);
    result.lines_ends = { 10, 20, 30 };
    result.release_preview_payload();
    CHECK(result.moves.empty());
    CHECK(result.preview_payload_restorable());

    // A new round starts and fails before its export completes: reset() drops the payload and the
    // "export completed" state, while the earlier round's filename is left pointing at a file that
    // is still there. Neither of those may be taken for a source of this round's result.
    result.reset();
    result.filename = gcode_file.string();
    CHECK_FALSE(result.preview_payload_restorable());

    // A restorable result whose file has gone is not restorable, and probing it must not throw.
    result.mark_export_completed();
    CHECK(result.preview_payload_restorable());
    boost::system::error_code remove_ec;
    boost::filesystem::remove(gcode_file.string(), remove_ec);
    REQUIRE_FALSE(remove_ec);
    CHECK_FALSE(result.preview_payload_restorable());

    // An existing directory is not a readable G-code source either.
    result.filename = boost::filesystem::path(gcode_file.string()).parent_path().string();
    result.mark_export_completed();
    CHECK_FALSE(result.preview_payload_restorable());

    // Nor is a path that cannot be probed at all: a removed drive, or a vanished share.
    result.filename = (boost::filesystem::path(gcode_file.string()).parent_path() / "gone" / "plate.gcode").string();
    CHECK_FALSE(result.preview_payload_restorable());
}

TEST_CASE("Nozzles up to the 64th are marked as unable to print a filament they can't", "[GCodeProcessor][Regression]")
{
    // 64 nozzles over a 200 mm square bed. Filament 1 maps to one of them and prints a 20 mm square
    // at X 160-180, Y 100-120, Z 10, which that nozzle alone can't print.
    const int nozzle = GENERATE(1, 31, 32, 63); // 0-based
    // It can't reach the square, the square is above its printable height, or it can't print the filament's type.
    const std::string limit = GENERATE(as<std::string>{}, "area", "height", "filament type");
    CAPTURE(nozzle, limit);
    const Vec2ds bed { Vec2d(0., 0.), Vec2d(200., 0.), Vec2d(200., 200.), Vec2d(0., 200.) };
    std::vector<Polygons>      unprintable_areas(MAXIMUM_EXTRUDER_NUMBER);
    std::vector<double>        printable_heights(MAXIMUM_EXTRUDER_NUMBER, 100.);
    std::vector<std::set<int>> unprintable_filament_types(MAXIMUM_EXTRUDER_NUMBER);
    int                        expected_error = 0;
    if (limit == "area") {
        const Vec2ds nozzle_area { Vec2d(0., 0.), Vec2d(150., 0.), Vec2d(150., 200.), Vec2d(0., 200.) };
        unprintable_areas[nozzle] = diff(Polygon::new_scale(bed), Polygon::new_scale(nozzle_area));
        expected_error            = 1;
    } else if (limit == "height") {
        printable_heights[nozzle] = 5.;
        expected_error            = 1 << 1;
    } else {
        REQUIRE(limit == "filament type");
        unprintable_filament_types[nozzle] = { 0 };
    }

    GCodeProcessor processor;
    for (const Vec2d &point : { Vec2d(160., 100.), Vec2d(180., 100.), Vec2d(180., 120.), Vec2d(160., 120.) }) {
        GCodeProcessorResult::MoveVertex move;
        move.type            = EMoveType::Extrude;
        move.extrusion_role  = erExternalPerimeter;
        move.extruder_id     = 0; // filament 1
        move.object_label_id = 1;
        move.position        = Vec3f(float(point.x()), float(point.y()), 10.f);
        move.print_z         = 10.f;
        processor.result().moves.emplace_back(move);
    }
    processor.check_multi_extruder_gcode_valid(int(MAXIMUM_EXTRUDER_NUMBER), bed, 100., {}, unprintable_areas, printable_heights,
                                               { nozzle + 1 }, unprintable_filament_types);
    const GCodeProcessorResult &result = processor.result();

    CHECK(result.gcode_check_result.error_code == expected_error);
    REQUIRE(result.limit_filament_maps.size() == 1);
    CHECK(result.limit_filament_maps[0] == uint64_t(1) << nozzle);
}

TEST_CASE("A cube on the 64th nozzle of a 64-nozzle printer slices, and fails the area check only outside that nozzle's area", "[GCodeProcessor][Regression]")
{
    // Filament 1 maps to nozzle 64, which reaches X 0-150. The cube sits at the bed center, or at X 165-185.
    const int  nozzles = 64;
    const bool outside = GENERATE(false, true);
    INFO("cube " << (outside ? "outside" : "inside") << " nozzle 64's area");
    GCodeProcessorResult result;
    slice_cube_in_nozzle_area(inset_nozzle_area(1), outside ? Vec2d(175., 100.) : Vec2d(100., 100.), result, nozzles, nozzles);

    const int expected = outside ? 1 : 0;
    CHECK((result.gcode_check_result.error_code & 1) == expected);
    CHECK(result.gcode_check_result.print_area_error_infos.count(nozzles - 1) == size_t(expected));
    REQUIRE(result.limit_filament_maps.size() == 1);
    CHECK(result.limit_filament_maps[0] == uint64_t(expected) << (nozzles - 1));
}


TEST_CASE("Start G-code prepare-stage moves are marked apart from the first printed layer", "[GCodeProcessor]")
{
    // The role tag before the first G1 opens the prepare stage. The prime line is an extrusion that
    // belongs to no layer, pinned to the first layer's Z.
    const std::string gcode =
        "M83\n"
        "G90\n"
        "; FEATURE: Custom\n"
        "G1 Z5.8 F600\n"
        "G1 X290 Y10 E10 F12000\n"
        "; CHANGE_LAYER\n"
        "; LAYER_HEIGHT: 0.2\n"
        "; FEATURE: Outer wall\n"
        "G1 X10 Y50 Z0.2 F12000\n"
        "G1 X200 Y50 E5 F1800\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result);

    const auto extrusion_ending_at = [&result](float x) {
        return std::find_if(result.moves.begin(), result.moves.end(), [x](const GCodeProcessorResult::MoveVertex& move) {
            return move.type == EMoveType::Extrude && std::fabs(move.position[X] - x) < 0.001f;
        });
    };

    const auto prime = extrusion_ending_at(290.0f);
    REQUIRE(prime != result.moves.end());
    CHECK(prime->prepare_stage);

    const auto wall = extrusion_ending_at(200.0f);
    REQUIRE(wall != result.moves.end());
    CHECK_FALSE(wall->prepare_stage);
    // A prepare-stage move precedes the first printed one, so the preview has the position to start
    // the first printed path from instead of the origin.
    CHECK(std::any_of(result.moves.begin(), wall, [](const GCodeProcessorResult::MoveVertex& move) { return move.prepare_stage; }));

    SECTION("every vertex of the prepare-stage extrusion is marked, its actual-speed splits too")
    {
        // The prime line's vertices are the only extrusions below Y 20, and the move is long and fast
        // enough for the acceleration to split it into more than its own vertex.
        size_t vertices = 0;
        for (const GCodeProcessorResult::MoveVertex& move : result.moves) {
            if (move.type != EMoveType::Extrude || move.position[Y] >= 20.0f)
                continue;
            CAPTURE(move.position[X], move.position[Y], move.internal_only);
            ++vertices;
            CHECK(move.prepare_stage);
        }
        CHECK(vertices > 1);
    }

    SECTION("no vertex of the first printed extrusion is marked")
    {
        size_t vertices = 0;
        for (const GCodeProcessorResult::MoveVertex& move : result.moves) {
            if (move.type != EMoveType::Extrude || move.position[Y] < 20.0f)
                continue;
            CAPTURE(move.position[X], move.position[Y], move.internal_only);
            ++vertices;
            CHECK_FALSE(move.prepare_stage);
        }
        CHECK(vertices > 1);
    }

    SECTION("the prepare stage's time is counted as prepare time, not as a layer's")
    {
        const size_t normal = static_cast<size_t>(PrintEstimatedStatistics::ETimeMode::Normal);
        double       prepare_move_time = 0.0;
        for (const GCodeProcessorResult::MoveVertex& move : result.moves)
            if (move.prepare_stage)
                prepare_move_time += double(move.time[normal]);
        CHECK(prepare_move_time > 0.0);
        // The same time the time blocks tagged, so the total print time still holds it.
        CHECK_THAT(double(result.print_statistics.modes[normal].prepare_time), Catch::Matchers::WithinRel(prepare_move_time, 1e-3));
        CHECK(result.print_statistics.modes[normal].prepare_time < result.print_statistics.modes[normal].time);
    }
}


TEST_CASE("A sub-resolution extrusion reports no bead cross section", "[GCodeProcessor][Regression]")
{
    // The middle move covers 3.32e-6 mm in X and Y, five and thirteen steps of the float the processor
    // holds Marlin coordinates in at this magnitude: below both the 0.001 mm the writer prints and the
    // 1e-4 EPSILON the processor treats as no displacement. Only its E is a real, positive amount.
    const std::string gcode =
        "M83\n"
        "G90\n"
        "; FEATURE: Outer wall\n"
        "G1 Z0.2 F12000\n"
        "G1 X8 Y2 F12000\n"
        "G1 X2 Y2 E0.2 F3000\n"
        "G1 X2.000001192 Y2.0000031 E.00003\n"
        "G1 X12 Y2 E0.33 F3000\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result);

    // A bead cannot be wider than a nozzle nor taller than a layer: the real moves here are 0.4 x 0.2 mm,
    // 0.08 mm2, and even 1 mm2 would take a nozzle this printer does not have. The division above reports
    // about 21 mm2 instead.
    //
    // Flow alone is not enough to pin the defect down: clamping mm3_per_mm would satisfy it while still
    // recording a bead on a move the head never made. So the recorded geometry is judged too, but only for
    // vertices whose reported flow is already plausible - a vertex that fails the flow check is reported
    // once, not twice. The head travelled 3.32e-6 mm, which the processor itself treats as no displacement
    // (EPSILON, 1e-4), so that vertex must not survive as an extrusion vertex within EPSILON of the
    // extrusion vertex before it. Every Extrude move does carry some XY displacement (a move without one
    // is not typed Extrude), so a legitimate extrusion vertex cannot trip this check.
    bool  has_previous_extrusion = false;
    Vec2f previous_extrusion     = Vec2f::Zero();
    for (const GCodeProcessorResult::MoveVertex &move : result.moves) {
        if (move.type != EMoveType::Extrude)
            continue;
        CAPTURE(move.position[X], move.position[Y], move.mm3_per_mm, move.volumetric_rate());
        CHECK(move.mm3_per_mm < 1.0f);
        const Vec2f end(move.position[X], move.position[Y]);
        if (move.mm3_per_mm < 1.0f && has_previous_extrusion) {
            CAPTURE(previous_extrusion[X], previous_extrusion[Y], (end - previous_extrusion).norm());
            CHECK((end - previous_extrusion).norm() >= float(EPSILON));
        }
        previous_extrusion     = end;
        has_previous_extrusion = true;
    }

    // Leaving the sub-resolution move out must keep the two real extrusions, and their flow, where they
    // were: the one before it ends at X 2 and the one after it at X 12. The sub-resolution endpoint sits
    // 1.19e-6 further in X (and 3.32e-6 further in the plane), so a 5e-7 window - about two float steps at
    // this magnitude - matches the intended endpoint and can capture neither of the other two.
    const auto extrusion_ending_at = [&result](float x) {
        return std::find_if(result.moves.begin(), result.moves.end(), [x](const GCodeProcessorResult::MoveVertex &move) {
            return move.type == EMoveType::Extrude && std::fabs(move.position[X] - x) < 5.0e-7f;
        });
    };
    // 1.75 mm filament is 2.405 mm2 across, so 0.2 mm of it over 6 mm is a 0.080 mm2 bead.
    const double filament_cross_section = M_PI * 0.875 * 0.875;
    // Both real extrusions run at F3000, i.e. 50 mm/s, so their preview flow is their bead times 50.
    const double feedrate_mm_s = 3000.0 / 60.0;
    const auto   before        = extrusion_ending_at(2.0f);
    REQUIRE(before != result.moves.end());
    CAPTURE(before->position[X], before->position[Y], before->mm3_per_mm, before->volumetric_rate());
    CHECK_THAT(double(before->mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section * 0.2 / 6.0, 1e-3));
    CHECK_THAT(double(before->volumetric_rate()), Catch::Matchers::WithinRel(filament_cross_section * 0.2 / 6.0 * feedrate_mm_s, 1e-3));

    // And 0.33 mm of it over 10 mm is a 0.079 mm2 bead.
    const auto after = extrusion_ending_at(12.0f);
    REQUIRE(after != result.moves.end());
    CAPTURE(after->position[X], after->position[Y], after->mm3_per_mm, after->volumetric_rate());
    CHECK_THAT(double(after->mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section * 0.33 / 10.0, 1e-3));
    CHECK_THAT(double(after->volumetric_rate()), Catch::Matchers::WithinRel(filament_cross_section * 0.33 / 10.0 * feedrate_mm_s, 1e-3));
}


TEST_CASE("A G1 that repeats the current point records no extrusion vertex", "[GCodeProcessor][Regression]")
{
    // These boundary cases assert flow in mm3_per_mm, i.e. extruded filament volume over path length,
    // so the filament diameter they depend on is pinned instead of inherited from the config defaults.
    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75 };
    config.nozzle_diameter.values   = { 0.4 };

    const std::string gcode =
        "M83\n"
        "G90\n"
        "; FEATURE: Outer wall\n"
        "G1 Z0.2 F12000\n"
        "G1 X20 Y10 F12000\n"
        "G1 X30 Y10 E1 F1800\n"
        "G1 X30 Y10 E.00003\n"
        "G1 X40 Y10 E1 F1800\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result, config);

    // The time estimator splits long moves into internal_only vertices of its own; those are not what
    // the G-code asked for, so every count below is over the command vertices.
    std::vector<size_t> extrusions;
    for (size_t i = 0; i < result.moves.size(); ++i)
        if (result.moves[i].type == EMoveType::Extrude && !result.moves[i].internal_only)
            extrusions.push_back(i);
    REQUIRE(extrusions.size() == 2);

    // 1 mm of 1.75 mm filament (2.405 mm2) over a 10 mm path is a 0.2405 mm2 bead.
    const double filament_cross_section = M_PI * 0.875 * 0.875;
    CHECK_THAT(result.moves[extrusions[0]].position[X], Catch::Matchers::WithinAbs(30.0f, 1e-5f));
    CHECK_THAT(result.moves[extrusions[1]].position[X], Catch::Matchers::WithinAbs(40.0f, 1e-5f));
    CHECK_THAT(double(result.moves[extrusions[0]].mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section / 10.0, 1e-3));
    CHECK_THAT(double(result.moves[extrusions[1]].mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section / 10.0, 1e-3));

    // At the repeated point itself there is one arriving extrusion and then the E-only move, which is
    // typed Unretract. A second Extrude there would be a bead on a zero-length path.
    size_t extrusions_at_repeat = 0;
    bool   unretract_at_repeat  = false;
    for (const GCodeProcessorResult::MoveVertex &move : result.moves) {
        if (move.internal_only || std::fabs(move.position[X] - 30.0f) > 1e-6f || std::fabs(move.position[Y] - 10.0f) > 1e-6f)
            continue;
        CAPTURE(static_cast<int>(move.type), move.delta_extruder);
        extrusions_at_repeat += (move.type == EMoveType::Extrude) ? 1 : 0;
        unretract_at_repeat |= (move.type == EMoveType::Unretract);
    }
    CHECK(extrusions_at_repeat == 1);
    CHECK(unretract_at_repeat);
}


TEST_CASE("A retract and its unretract keep their own types at a standstill", "[GCodeProcessor][Regression]")
{
    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75 };
    config.nozzle_diameter.values   = { 0.4 };

    const std::string gcode =
        "M83\n"
        "G90\n"
        "; FEATURE: Outer wall\n"
        "G1 Z0.2 F12000\n"
        "G1 X50 Y10 F12000\n"
        "G1 X70 Y10 E1 F1800\n"
        "G1 E-.8 F1800\n"
        "G1 E.8 F1800\n"
        "G1 X90 Y10 E1 F1800\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result, config);

    const auto vertex_at = [&result](float x, EMoveType type) {
        return std::find_if(result.moves.begin(), result.moves.end(), [x, type](const GCodeProcessorResult::MoveVertex &move) {
            return move.type == type && !move.internal_only && std::fabs(move.position[X] - x) < 1e-6f;
        });
    };

    size_t retracts = 0;
    size_t unretracts = 0;
    for (const GCodeProcessorResult::MoveVertex &move : result.moves) {
        retracts += (move.type == EMoveType::Retract) ? 1 : 0;
        unretracts += (move.type == EMoveType::Unretract) ? 1 : 0;
    }
    CHECK(retracts == 1);
    CHECK(unretracts == 1);

    const auto retract = vertex_at(70.0f, EMoveType::Retract);
    REQUIRE(retract != result.moves.end());
    CAPTURE(retract->position[X], retract->position[Y], retract->delta_extruder, retract->travel_dist);
    CHECK_THAT(retract->position[Y], Catch::Matchers::WithinAbs(10.0f, 1e-6f));
    CHECK_THAT(double(retract->delta_extruder), Catch::Matchers::WithinAbs(-0.8, 1e-6));
    // No path at all: the whole move is E, so its travel distance is zero, not a sub-resolution sliver.
    CHECK_THAT(double(retract->travel_dist), Catch::Matchers::WithinAbs(0.0, 1e-6));

    const auto unretract = vertex_at(70.0f, EMoveType::Unretract);
    REQUIRE(unretract != result.moves.end());
    CAPTURE(unretract->position[X], unretract->position[Y], unretract->delta_extruder, unretract->travel_dist);
    CHECK_THAT(unretract->position[Y], Catch::Matchers::WithinAbs(10.0f, 1e-6f));
    CHECK_THAT(double(unretract->delta_extruder), Catch::Matchers::WithinAbs(0.8, 1e-6));
    CHECK_THAT(double(unretract->travel_dist), Catch::Matchers::WithinAbs(0.0, 1e-6));

    // The two real extrusions around them are untouched: 1 mm of filament over 20 mm of path each.
    const double filament_cross_section = M_PI * 0.875 * 0.875;
    const auto   before = vertex_at(70.0f, EMoveType::Extrude);
    REQUIRE(before != result.moves.end());
    CHECK_THAT(double(before->mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section / 20.0, 1e-3));
    const auto after = vertex_at(90.0f, EMoveType::Extrude);
    REQUIRE(after != result.moves.end());
    CHECK_THAT(double(after->mm3_per_mm), Catch::Matchers::WithinRel(filament_cross_section / 20.0, 1e-3));
}


TEST_CASE("A 0.001 mm XY extrusion keeps its path length and its flow", "[GCodeProcessor][Regression]")
{
    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75 };
    config.nozzle_diameter.values   = { 0.4 };

    const std::string gcode =
        "M83\n"
        "G90\n"
        "; FEATURE: Outer wall\n"
        "G1 Z0.2 F12000\n"
        "G1 X60 Y10 F12000\n"
        "G1 X60.001 Y10 E0.0000333 F1800\n"
        "G1 X60.051 Y10 E0.001665 F1800\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result, config);

    std::vector<size_t> extrusions;
    for (size_t i = 0; i < result.moves.size(); ++i)
        if (result.moves[i].type == EMoveType::Extrude && !result.moves[i].internal_only)
            extrusions.push_back(i);
    REQUIRE(extrusions.size() == 2);

    // Walk back over the internal_only vertices the time estimator may have added to the travel, so
    // the path length is measured from the vertex the G-code itself asked for.
    size_t previous = extrusions[0];
    while (previous > 0 && result.moves[previous - 1].internal_only)
        --previous;
    REQUIRE(previous > 0);
    const GCodeProcessorResult::MoveVertex &travel_end = result.moves[previous - 1];
    REQUIRE(travel_end.type == EMoveType::Travel);

    const GCodeProcessorResult::MoveVertex &shortest = result.moves[extrusions[0]];
    const double distance = std::hypot(double(shortest.position[X]) - double(travel_end.position[X]),
                                       double(shortest.position[Y]) - double(travel_end.position[Y]));
    CAPTURE(distance, shortest.position[X], shortest.mm3_per_mm);
    // 60.001 is held as a float, i.e. 60.0009995, so the recorded length is 9.9945e-4 mm.
    CHECK_THAT(distance, Catch::Matchers::WithinAbs(0.001, 1e-6));
    // Ten EPSILONs: the sub-resolution cut must be far below this move.
    CHECK(distance > 5.0 * double(EPSILON));

    const double filament_cross_section = M_PI * 0.875 * 0.875;
    const double expected = filament_cross_section * 0.0000333 / distance;
    CHECK_THAT(double(shortest.mm3_per_mm), Catch::Matchers::WithinRel(expected, 2e-3));
    // A bead, not the blow-up the sub-resolution division produced (tens of mm2).
    CHECK(shortest.mm3_per_mm < 1.0f);

    // The following move is fifty times longer and carries fifty times the E, so it is the same bead:
    // the position bookkeeping still makes the two agree.
    const GCodeProcessorResult::MoveVertex &follow_up = result.moves[extrusions[1]];
    const double follow_distance = std::hypot(double(follow_up.position[X]) - double(shortest.position[X]),
                                              double(follow_up.position[Y]) - double(shortest.position[Y]));
    CAPTURE(follow_distance, follow_up.position[X], follow_up.mm3_per_mm);
    CHECK_THAT(follow_distance, Catch::Matchers::WithinAbs(0.05, 1e-6));
    CHECK_THAT(double(follow_up.mm3_per_mm),
               Catch::Matchers::WithinRel(filament_cross_section * 0.001665 / follow_distance, 2e-3));
    CHECK_THAT(double(follow_up.mm3_per_mm), Catch::Matchers::WithinRel(double(shortest.mm3_per_mm), 2e-3));
}


TEST_CASE("A G2/G3 semicircle keeps every discretized extrusion segment", "[GCodeProcessor][Regression]")
{
    const bool clockwise = GENERATE(false, true);
    CAPTURE(clockwise);

    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75 };
    config.nozzle_diameter.values   = { 0.4 };

    // Centre (40, 10), radius 10, half turn, F1200 = 20 mm/s.
    const std::string gcode =
        std::string("M83\n"
                    "G90\n"
                    "; FEATURE: Outer wall\n"
                    "G1 Z0.2 F12000\n"
                    "G1 X50 Y10 F12000\n") +
        (clockwise ? "G2" : "G3") + " X30 Y10 I-10 J0 E0.5 F1200\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result, config);

    std::vector<size_t> arc_vertices;
    for (size_t i = 0; i < result.moves.size(); ++i)
        if (result.moves[i].type == EMoveType::Extrude && !result.moves[i].internal_only)
            arc_vertices.push_back(i);
    REQUIRE(!arc_vertices.empty());

    // segment_mm = clamp(min(sqrt(8 * 10 * 0.02), 20 / 50), 0.1, 2.0) = 0.4 and
    // segments = max(10 * pi / 0.4 + 0.8, 1) = 79, the Marlin branch's own count. Every segment ends in
    // its own extrusion vertex; a dropped one would show up here.
    CHECK(arc_vertices.size() == 79);

    // From the first to the last arc vertex every move is an extrusion: the arc is not interrupted.
    for (size_t i = arc_vertices.front(); i <= arc_vertices.back(); ++i) {
        CAPTURE(i, static_cast<int>(result.moves[i].type), result.moves[i].position[X], result.moves[i].position[Y]);
        CHECK(result.moves[i].type == EMoveType::Extrude);
    }

    const Vec2f  center(40.0f, 10.0f);
    double       total_e     = 0.0;
    double       min_segment = 1e9;
    for (size_t k = 0; k < arc_vertices.size(); ++k) {
        const GCodeProcessorResult::MoveVertex &move = result.moves[arc_vertices[k]];
        const Vec2f                              point(move.position[X], move.position[Y]);
        CAPTURE(k, point[X], point[Y], move.delta_extruder);
        // On the circle the arc was asked for.
        CHECK_THAT(double((point - center).norm()), Catch::Matchers::WithinAbs(10.0, 1e-3));
        total_e += double(move.delta_extruder);
        if (k > 0) {
            const GCodeProcessorResult::MoveVertex &previous = result.moves[arc_vertices[k - 1]];
            const Vec2f                              previous_point(previous.position[X], previous.position[Y]);
            min_segment = std::min(min_segment, double((point - previous_point).norm()));
        }
    }
    // The arc delivers exactly the E the file asked for, so no segment's filament was dropped.
    CAPTURE(total_e, min_segment);
    CHECK_THAT(total_e, Catch::Matchers::WithinRel(0.5, 1e-4));
    // Segments are ~0.3976 mm, three orders of magnitude above EPSILON, so the guard's delta_xyz < 1e-4
    // test is false on every one of them: the pre-Task-2 code and the current code take the same branch,
    // and the arc path is untouched by construction.
    CHECK_THAT(min_segment, Catch::Matchers::WithinAbs(0.3976, 1e-3));
    CHECK(min_segment > 100.0 * double(EPSILON));

    // First vertex one segment along the circle, last exactly at the commanded endpoint.
    const GCodeProcessorResult::MoveVertex &first_arc = result.moves[arc_vertices.front()];
    CAPTURE(first_arc.position[X], first_arc.position[Y]);
    CHECK_THAT(first_arc.position[X], Catch::Matchers::WithinAbs(49.9921f, 1e-3f));
    CHECK_THAT(first_arc.position[Y], Catch::Matchers::WithinAbs(clockwise ? 9.6024f : 10.3976f, 1e-3f));
    // The turn direction survives the discretization: G2 runs below Y 10, G3 above it.
    CHECK((first_arc.position[Y] < 10.0f) == clockwise);

    const GCodeProcessorResult::MoveVertex &last_arc = result.moves[arc_vertices.back()];
    CAPTURE(last_arc.position[X], last_arc.position[Y], last_arc.delta_extruder);
    CHECK_THAT(last_arc.position[X], Catch::Matchers::WithinAbs(30.0f, 1e-5f));
    CHECK_THAT(last_arc.position[Y], Catch::Matchers::WithinAbs(10.0f, 1e-5f));
}

namespace {

// Streams G-code through the processor for a Klipper printer and returns its moves.
GCodeProcessorResult::Moves process_klipper_stream(const std::string &gcode)
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfKlipper;
    GCodeProcessor processor;
    processor.reset();
    processor.initialize("klipper.gcode");
    processor.initialize_result_moves();
    processor.apply_config(config);
    processor.process_buffer(gcode);
    processor.finalize(false);
    return std::move(processor.result().moves);
}

GCodeProcessorResult::Moves extrusions_of(const GCodeProcessorResult::Moves &moves)
{
    GCodeProcessorResult::Moves extrusions;
    std::copy_if(moves.begin(), moves.end(), std::back_inserter(extrusions),
                 [](const GCodeProcessorResult::MoveVertex &move) { return move.type == EMoveType::Extrude; });
    return extrusions;
}

// Nozzle temperatures of the extrusions of Marlin G-code, streamed with `filaments` filaments.
std::vector<float> extrusion_temperatures(const std::string &gcode, size_t filaments, bool bbl_printer = false, bool imex = false)
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    config.filament_diameter.values.assign(filaments, 1.75);
    config.filament_map.values.assign(filaments, 1);
    config.is_imex.value = imex;
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bbl_printer));
    processor.reset();
    processor.initialize("temperature.gcode");
    processor.initialize_result_moves();
    processor.apply_config(config);
    processor.process_buffer(gcode);
    processor.finalize(false);
    std::vector<float> temperatures;
    for (const GCodeProcessorResult::MoveVertex &move : extrusions_of(processor.result().moves))
        temperatures.push_back(move.temperature);
    return temperatures;
}

const std::string extrude_once = "G90\nM83\nG1 X10 Y10 Z0.2 F3000\nG1 X20 Y10 E1 F1200\n";

struct VirtualFlushEstimate
{
    double time;
    double flush;
};

// The estimate of G-code with a virtual flush whose lines are indented by `indent`, as in a custom G-code
// {if} block, streamed through the processor as an export does or loaded from a .gcode file.
VirtualFlushEstimate estimate_virtual_flush(const std::string &indent, bool load_from_file)
{
    const std::string gcode = "M83\nG90\nG1 X10 Y10 Z0.2 F3000\nG1 X20 Y10 E1 F1200\n" +
                              indent + "; VFLUSH_START\n" +
                              indent + ";VG1 E4 F200\n" +
                              indent + "; VFLUSH_END\n" +
                              "G1 X30 Y10 E1 F1200\n";
    FullPrintConfig config;
    config.gcode_flavor.value       = gcfMarlinFirmware;
    config.filament_diameter.values = { 1.75 };
    GCodeProcessor processor;
    if (load_from_file) {
        ScopedTemporaryFile temp(".gcode");
        std::ofstream(temp.string()) << gcode;
        processor.apply_config(config);
        processor.process_file(temp.string());
    } else {
        processor.reset();
        processor.initialize("stream.gcode");
        processor.initialize_result_moves();
        processor.apply_config(config);
        processor.process_buffer(gcode);
        processor.finalize(false);
    }
    double flush = 0.;
    for (const auto &[filament, volume] : processor.get_result().print_statistics.flush_per_filament)
        flush += volume;
    return { processor.get_time(PrintEstimatedStatistics::ETimeMode::Normal), flush };
}

} // namespace

TEST_CASE("Klipper RESTORE_GCODE_STATE undoes a G92 made after SAVE_GCODE_STATE", "[GCodeProcessor][Regression]")
{
    // GH #17428: start G-code raised Z, saved the state, set Z0 and restored it.
    const std::string name = GENERATE(std::string(), std::string(" NAME=preview_test"));
    INFO("state name '" << name << "'");
    const auto extrusions = extrusions_of(process_klipper_stream("G90\nM83\nG1 Z12 F600\n"
                                                                 "SAVE_GCODE_STATE" + name + "\n"
                                                                 "G92 Z0\n"
                                                                 "RESTORE_GCODE_STATE" + name + "\n"
                                                                 "G1 X10 Y10 Z0.25 F3000\nG1 X30 Y10 E1\n"));
    REQUIRE_FALSE(extrusions.empty());
    CHECK_THAT(extrusions.back().position.z(), Catch::Matchers::WithinAbs(0.25, 1e-5));
}

TEST_CASE("Klipper RESTORE_GCODE_STATE restores only the state with its name", "[GCodeProcessor]")
{
    const auto extrusions = extrusions_of(process_klipper_stream("G90\nM83\nG1 Z12 F600\n"
                                                                 "SAVE_GCODE_STATE NAME=a\n"
                                                                 "G92 Z0\n"
                                                                 "RESTORE_GCODE_STATE NAME=b\n"
                                                                 "G1 X10 Y10 Z0.25 F3000\nG1 X30 Y10 E1\n"));
    REQUIRE_FALSE(extrusions.empty());
    // No state "b" was saved, so the G92 offset stays, as on the printer.
    CHECK_THAT(extrusions.back().position.z(), Catch::Matchers::WithinAbs(12.25, 1e-5));
}

TEST_CASE("Klipper RESTORE_GCODE_STATE reads its name up to a trailing comment", "[GCodeProcessor]")
{
    const auto extrusions = extrusions_of(process_klipper_stream("G90\nM83\nG1 Z12 F600\n"
                                                                 "SAVE_GCODE_STATE NAME=park\n"
                                                                 "G92 Z0\n"
                                                                 "RESTORE_GCODE_STATE NAME=park;back\n"
                                                                 "G1 X10 Y10 Z0.25 F3000\nG1 X30 Y10 E1\n"));
    REQUIRE_FALSE(extrusions.empty());
    // State "park" is restored, so the G92 offset is gone.
    CHECK_THAT(extrusions.back().position.z(), Catch::Matchers::WithinAbs(0.25, 1e-5));
}

TEST_CASE("Klipper RESTORE_GCODE_STATE MOVE=1 travels back to the saved position", "[GCodeProcessor]")
{
    // The state is saved at X20 Y20 Z1 with F3000 (50 mm/s). MOVE_SPEED is in mm/s.
    const bool  with_move_speed = GENERATE(false, true);
    const float travel_speed    = with_move_speed ? 80.f : 50.f;
    CAPTURE(with_move_speed);
    const auto moves = process_klipper_stream(std::string("G90\nM83\nG1 X20 Y20 Z1 F3000\n"
                                                          "SAVE_GCODE_STATE NAME=park\n"
                                                          "G1 X100 Y100 Z5 F6000\n"
                                                          "RESTORE_GCODE_STATE NAME=park MOVE=1") +
                                              (with_move_speed ? " MOVE_SPEED=80" : "") + "\nG91\nG1 X10 E1\n");
    // The restore is the last travel. It ends at the saved position, so the extrusion is drawn from there.
    const auto last_travel = std::find_if(moves.rbegin(), moves.rend(),
                                          [](const GCodeProcessorResult::MoveVertex &move) { return move.type == EMoveType::Travel; });
    REQUIRE(last_travel != moves.rend());
    REQUIRE(last_travel != moves.rbegin());
    const GCodeProcessorResult::MoveVertex &travel    = *last_travel;
    const GCodeProcessorResult::MoveVertex &extrusion = moves.back();
    // Every move after the restore's travel belongs to the extrusion.
    CHECK(std::all_of(moves.rbegin(), last_travel,
                      [](const GCodeProcessorResult::MoveVertex &move) { return move.type == EMoveType::Extrude; }));
    CHECK_THAT(travel.position.x(), Catch::Matchers::WithinAbs(20., 1e-5));
    CHECK_THAT(travel.position.y(), Catch::Matchers::WithinAbs(20., 1e-5));
    CHECK_THAT(travel.position.z(), Catch::Matchers::WithinAbs(1., 1e-5));
    CHECK_THAT(travel.feedrate, Catch::Matchers::WithinAbs(travel_speed, 1e-3));

    // G91 after the restore: the relative move starts from X20 Y20 Z1, at the restored 50 mm/s.
    CHECK(extrusion.type == EMoveType::Extrude);
    CHECK_THAT(extrusion.position.x(), Catch::Matchers::WithinAbs(30., 1e-5));
    CHECK_THAT(extrusion.position.y(), Catch::Matchers::WithinAbs(20., 1e-5));
    CHECK_THAT(extrusion.position.z(), Catch::Matchers::WithinAbs(1., 1e-5));
    CHECK_THAT(extrusion.feedrate, Catch::Matchers::WithinAbs(50., 1e-3));
}

TEST_CASE("Klipper state restore keeps exported progress aligned with following moves", "[GCodeProcessor][Regression][sync-klipper]")
{
    struct Case
    {
        const char *name;
        const char *excursion;
        const char *restore;
        const char *explicit_return;
    };
    const auto test_case = GENERATE(values<Case>({
        {"return move", "G1 X130\n", " \trestore_gcode_state NAME=park MOVE=1 ; park\n", "G1 X10 Y10 Z0.2 F120\n"},
        {"MOVE=0", "G1 X130\n", "RESTORE_GCODE_STATE NAME=park MOVE=0\n", ""},
        {"unknown state", "G1 X130\n", "RESTORE_GCODE_STATE NAME=missing MOVE=1\n", ""},
        // Even a stationary return consumes a G1 command slot; the explicit control must
        // consume the same slot without adding motion or time.
        {"already at saved position", "", "RESTORE_GCODE_STATE NAME=park MOVE=1\n", "G1 X10 Y10 Z0.2 F120\n"},
    }));
    CAPTURE(test_case.name);

    const auto export_probe_progress = [&](const char *return_command) {
        // At 2 mm/s, the return and following moves each take about a minute. A one-move
        // shift cannot hide in the rounding of M73's integer percent or remaining minutes.
        const std::string gcode = std::string("G90\nM83\nG1 X10 Y10 Z0.2 F120\nSAVE_GCODE_STATE NAME=park\n") +
                                  test_case.excursion + return_command +
                                  "G1 X10 Y140 ; sync-klipper lead-in\n"
                                  "G1 X160 Y140 ; sync-klipper probe\n"
                                  "G1 X160 Y20 ; sync-klipper next\n";
        const ScopedTemporaryDir temp;
        const std::string filename = (temp.path() / "progress.gcode").string();
        {
            std::ofstream output(filename, std::ios::binary);
            output << gcode;
            output.close();
            REQUIRE(output.good());
        }

        FullPrintConfig config;
        config.gcode_flavor.value        = gcfKlipper;
        config.ooze_prevention.value    = false;
        config.enable_pre_heating.value = false;
        Print print;
        GCodeProcessor processor;
        processor.reset();
        processor.set_print(&print);
        processor.initialize(filename);
        processor.initialize_result_moves();
        processor.apply_config(config);
        processor.process_buffer(gcode);
        processor.finalize(true);

        // Compare numeric M73 P/R updates between the same two commands, irrespective of
        // the surrounding lines or formatting.
        std::vector<std::pair<int, int>> progress;
        bool saw_probe = false;
        bool saw_next  = false;
        GCodeReader reader;
        const bool read_ok = reader.parse_file(filename, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
            if (line.cmd() == "G1") {
                if (line.comment().find("sync-klipper probe") != std::string::npos)
                    saw_probe = true;
                else if (line.comment().find("sync-klipper next") != std::string::npos)
                    saw_next = saw_probe;
            } else if (saw_probe && !saw_next && line.cmd() == "M73") {
                float percent, remaining;
                if (line.has_value('P', percent) && line.has_value('R', remaining))
                    progress.emplace_back(static_cast<int>(percent), static_cast<int>(remaining));
            }
        });
        REQUIRE(read_ok);
        REQUIRE(saw_probe);
        REQUIRE(saw_next);
        return progress;
    };

    const auto expected = export_probe_progress(test_case.explicit_return);
    REQUIRE_FALSE(expected.empty());
    const auto restored = export_probe_progress(test_case.restore);
    CHECK(restored == expected);
}

TEST_CASE("Klipper state restore preserves small absolute increments at large E coordinates", "[GCodeProcessor][Regression][sync-klipper]")
{
    // G92 uses an exactly representable seed; G1 establishes the fractional E using the
    // precise motion parser. The second G92 makes the restore necessary without a large extrusion.
    const auto moves = process_klipper_stream("G90\nM82\nG1 X10 Y10 Z0.2 F1200\n"
                                              "G92 E8192\nG1 X11 E8192.0007\n"
                                              "SAVE_GCODE_STATE NAME=precise\nG92 E0\n"
                                              "RESTORE_GCODE_STATE NAME=precise\n"
                                              "G1 X20 Y20 E8192.0008\n");
    const auto move = std::find_if(moves.rbegin(), moves.rend(),
                                   [](const GCodeProcessorResult::MoveVertex &vertex) { return !vertex.internal_only; });
    REQUIRE(move != moves.rend());
    REQUIRE_THAT(move->position.x(), Catch::Matchers::WithinAbs(20., 1e-5));
    REQUIRE_THAT(move->position.y(), Catch::Matchers::WithinAbs(20., 1e-5));
    CHECK(move->type == EMoveType::Extrude);
    CHECK_THAT(move->delta_extruder, Catch::Matchers::WithinAbs(0.0001, 1e-8));
}

TEST_CASE("Turning off another tool's heater keeps the selected tool's temperature", "[GCodeProcessor][Regression]")
{
    // Start G-code of a single-nozzle printer that heats T0 and switches off a T1 it does not have.
    const std::string off = GENERATE(std::string("M104 S0 T1\n"), std::string("M109 S0 T1\n"), std::string("M109 R0 T1\n"));
    CAPTURE(off);
    const auto temperatures = extrusion_temperatures("M104 S210 T0\n" + off + extrude_once, 1);
    REQUIRE_FALSE(temperatures.empty());
    CHECK_THAT(temperatures.back(), Catch::Matchers::WithinAbs(210., 1e-3));
}

TEST_CASE("A temperature for the selected tool reaches its filament even when the tool number has no filament", "[GCodeProcessor]")
{
    // A profile that prints its one filament through the right nozzle selects T1 and heats it.
    const auto temperatures = extrusion_temperatures("T1\nM109 T1 S215\n" + extrude_once, 1);
    REQUIRE_FALSE(temperatures.empty());
    CHECK_THAT(temperatures.back(), Catch::Matchers::WithinAbs(215., 1e-3));
}

TEST_CASE("A temperature set for another tool is the one its filament prints at", "[GCodeProcessor]")
{
    const auto temperatures = extrusion_temperatures("T0\nM104 S200\nM104 S230 T1\n" + extrude_once +
                                                     "T1\nG1 X30 Y10 E1\n", 2);
    REQUIRE(temperatures.size() >= 2);
    CHECK_THAT(temperatures.front(), Catch::Matchers::WithinAbs(200., 1e-3));
    CHECK_THAT(temperatures.back(), Catch::Matchers::WithinAbs(230., 1e-3));
}

TEST_CASE("On Bambu and IDEX printers a temperature's T does not choose the filament", "[GCodeProcessor]")
{
    // Their T numbers physical extruders or heads, which need not match the filament numbers.
    const bool bbl_printer = GENERATE(true, false);
    CAPTURE(bbl_printer);
    const auto temperatures = extrusion_temperatures("T0\nM104 S220 T1\n" + extrude_once, 2, bbl_printer, !bbl_printer);
    REQUIRE_FALSE(temperatures.empty());
    CHECK_THAT(temperatures.back(), Catch::Matchers::WithinAbs(220., 1e-3));
}

TEST_CASE("Indented virtual commands and tags count in the estimate like unindented ones", "[GCodeProcessor][Regression]")
{
    const bool        load_from_file = GENERATE(false, true);
    const std::string indent         = GENERATE(std::string("  "), std::string("\t"));
    CAPTURE(load_from_file, indent.size());

    const VirtualFlushEstimate flat     = estimate_virtual_flush("", load_from_file);
    const VirtualFlushEstimate indented = estimate_virtual_flush(indent, load_from_file);
    // The ";VG1 E4" inside the VFLUSH markers flushes 4 mm of the 1.75 mm filament.
    CHECK_THAT(flat.flush, Catch::Matchers::WithinRel(PI * 0.875 * 0.875 * 4., 1e-4));
    CHECK_THAT(indented.flush, Catch::Matchers::WithinRel(flat.flush, 1e-6));
    CHECK_THAT(indented.time, Catch::Matchers::WithinRel(flat.time, 1e-6));
}

TEST_CASE("SEMM Type 2 wipe tower cooling, stamping, and load moves do not inflate tower filament statistics", "[GCodeProcessor][WipeTower][Regression]")
{
    FullPrintConfig config;
    config.gcode_flavor.value                   = gcfMarlinFirmware;
    config.single_extruder_multi_material.value = true;
    config.enable_prime_tower.value             = true;
    config.wipe_tower_type.value                = WipeTowerType::Type2;
    config.enable_filament_ramming.value        = true;
    config.parking_pos_retraction.value         = 84.0;
    config.extra_loading_move.value             = -52.0;
    config.filament_diameter.values             = {1.75, 1.75};
    config.filament_density.values              = {1.24, 1.24};
    config.filament_colour.values               = {"#FF0000", "#00FF00"};
    config.filament_type.values                 = {"PLA", "PLA"};
    config.filament_cost.values                 = {20.0, 20.0};
    config.filament_map.values                  = {1, 1};
    config.nozzle_diameter.values               = {0.4};
    config.nozzle_volume.values                 = {0.0};

    // MK4 MMU3-style relative-E sequence:
    // - T0 loads 32 mm (parking 84 + extra_loading -52), extrudes 5 mm on model.
    // - Wipe tower: 3 mm ramming, -55 mm unload, 2x cooling (+/-20 mm), stamping (+50/+5/-55 mm), -29 mm park.
    // - T1 loads 32 mm (6.4 + 22.4 + 3.2 mm), wipes 10 mm on tower.
    const std::string gcode =
        "G90\nM83\n"
        "T0\n"
        "G1 E32 F1000\n"
        ";TYPE:Outer wall\n"
        "G1 X10 Y10 Z0.2 F6000\n"
        "G1 X20 Y10 E5 F1800\n"
        ";WIPE_TOWER_START\n"
        ";TYPE:Prime tower\n"
        "G1 X40 Y10 E3 F1800\n"
        "G1 E-55 F4200\n"
        "G1 X60 Y10 E20 F1200\n"
        "G1 X40 Y10 E-20 F1200\n"
        "G1 X60 Y10 E50 F1200\n"
        "G1 X40 Y10 E5 F6000\n"
        "G1 E-55 F4200\n"
        "G1 X60 Y10 E20 F1200\n"
        "G1 X40 Y10 E-20 F1200\n"
        "G1 E-29 F4200\n"
        "T1\n"
        "; CP TOOLCHANGE LOAD\n"
        "G1 E6.4 F1000\n"
        "G1 X60 Y10 E22.4 F1800\n"
        "G1 X40 Y10 E3.2 F300\n"
        "; CP TOOLCHANGE WIPE\n"
        "G1 X60 Y10 E10 F1800\n"
        ";WIPE_TOWER_END\n";

    ScopedTemporaryFile temp(".gcode");
    {
        std::ofstream os(temp.string());
        os << gcode;
    }

    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(false));
    processor.apply_config(config);
    processor.process_file(temp.string());
    const GCodeProcessorResult &result = processor.get_result();
    const auto                &stats  = result.print_statistics;

    const double area = PI * 0.875 * 0.875;
    REQUIRE(stats.model_volumes_per_extruder.count(0) == 1);
    REQUIRE(stats.wipe_tower_volumes_per_extruder.count(0) == 1);
    REQUIRE(stats.wipe_tower_volumes_per_extruder.count(1) == 1);
    CHECK_THAT(stats.model_volumes_per_extruder.at(0), Catch::Matchers::WithinRel(area * 5.0, 1e-4));
    CHECK_THAT(stats.wipe_tower_volumes_per_extruder.at(0), Catch::Matchers::WithinRel(area * 3.0, 1e-4));
    CHECK_THAT(stats.wipe_tower_volumes_per_extruder.at(1), Catch::Matchers::WithinRel(area * 10.0, 1e-4));
    CHECK_THAT(stats.total_volumes_per_extruder.at(0), Catch::Matchers::WithinRel(area * 8.0, 1e-4));
    CHECK_THAT(stats.total_volumes_per_extruder.at(1), Catch::Matchers::WithinRel(area * 10.0, 1e-4));
}

TEST_CASE("Retraction-aware filament tracking stays disabled for Bambu printers", "[GCodeProcessor][WipeTower]")
{
    DynamicPrintConfig overrides;
    overrides.set_deserialize_strict({
        {"single_extruder_multi_material", 1},
        {"enable_prime_tower",             1},
        {"enable_filament_ramming",        1},
        {"parking_pos_retraction",         92.0},
        {"extra_loading_move",             -2.0},
        {"filament_diameter",              "1.75,1.75"},
        {"filament_density",               "1.24,1.24"},
        {"filament_colour",                "#FF0000;#00FF00"},
        {"filament_type",                  "PLA;PLA"},
        {"filament_cost",                  "20;20"},
        {"filament_map",                   "1,1"},
    });

    const std::string gcode =
        "G90\nM83\n"
        "T0\n"
        "; FEATURE: Outer wall\n"
        "G1 X10 Y10 Z0.2 F6000\n"
        "G1 X20 Y10 E5 F1800\n";

    GCodeProcessorResult result;
    process_gcode(gcode, result, overrides);
    const double area = PI * 0.875 * 0.875;
    REQUIRE(result.print_statistics.model_volumes_per_extruder.count(0) == 1);
    CHECK_THAT(result.print_statistics.model_volumes_per_extruder.at(0), Catch::Matchers::WithinRel(area * 5.0, 1e-4));
}

TEST_CASE("A reserved tag is spelled by the family it is asked for", "[GCodeProcessor][Machine]")
{
    CHECK(GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, true) == " FEATURE: ");
    CHECK(GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false) == "TYPE:");
}

namespace {

std::string read_text_file(const std::string &path)
{
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Runs a processor over a G-code file the way GCode::do_export does, so the post-process pass
// replaces the file's placeholders.
struct PostProcessedFile
{
    ScopedTemporaryFile file{".gcode"};
    GCodeProcessor      processor;
    std::string         gcode;

    explicit PostProcessedFile(bool bambu)
    {
        gcode = "G90\nM83\n;" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Estimated_Printing_Time_Placeholder, bambu) +
                "\nG1 X10 Y10 F3000\nG1 X20 E1 F1200\n";
        std::ofstream(file.string(), std::ios::binary) << gcode;
        FullPrintConfig config;
        config.gcode_flavor.value = gcfMarlinFirmware;
        processor.set_machine(Machine::from_bambu_flag(bambu));
        processor.apply_config(config);
        processor.initialize(file.string());
        processor.initialize_result_moves();
    }
};

} // namespace

TEST_CASE("Two processors with different machines write their own time lines", "[GCodeProcessor][Machine]")
{
    PostProcessedFile bambu(true);
    PostProcessedFile generic(false);
    bambu.processor.process_buffer(bambu.gcode);
    generic.processor.process_buffer(generic.gcode);
    bambu.processor.finalize(true);
    generic.processor.finalize(true);

    const std::string bambu_out   = read_text_file(bambu.file.string());
    const std::string generic_out = read_text_file(generic.file.string());
    CHECK(bambu_out.find("; model printing time: ") != std::string::npos);
    CHECK(bambu_out.find("; estimated printing time (normal mode) = ") == std::string::npos);
    CHECK(generic_out.find("; estimated printing time (normal mode) = ") != std::string::npos);
    CHECK(generic_out.find("; model printing time: ") == std::string::npos);
}

TEST_CASE("Remaining time runs down to the end when arcs follow a move that is not a G1 line", "[GCodeProcessor][ArcFitting][Regression]")
{
    // The M73 lines are placed by counting moves, and an arc counts once per chord. A move the estimate makes
    // up for another command has no G1 line, so counting it would shift every arc after it.
    const auto [flavor, not_g1] = GENERATE(table<GCodeFlavor, std::string>({
        { gcfMarlinLegacy, "" },
        { gcfMarlinLegacy, ";VG1 E4 F200\n" },
        { gcfMarlinLegacy, "G10\nG11\n" },
        { gcfKlipper, "SAVE_GCODE_STATE NAME=park\nG1 X50 Y50 F3000\nRESTORE_GCODE_STATE NAME=park MOVE=1\n" },
    }));
    CAPTURE(not_g1);

    // Half circles with a varying number of straight moves between them, ending with an arc.
    const std::string arc   = "G2 X20 Y0 I10 J0 E1 F1200\n";
    std::string       gcode = "G90\nM83\nG1 X10 Y10 Z0.2 F3000\n" + not_g1 + "G91\n";
    for (int i = 0; i < 60; ++i) {
        gcode += arc;
        for (int line = 0; line < i % 7; ++line)
            gcode += "G1 X-10 E0.5\n";
    }
    gcode += arc;

    ScopedTemporaryFile file(".gcode");
    std::ofstream(file.string(), std::ios::binary) << gcode;
    FullPrintConfig config;
    config.gcode_flavor.value = flavor;
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(flavor != gcfKlipper));
    processor.apply_config(config);
    processor.initialize(file.string());
    processor.initialize_result_moves();
    processor.process_buffer(gcode);
    processor.finalize(true);

    const std::string out  = read_text_file(file.string());
    const size_t      last = out.rfind("M73 P");
    REQUIRE(last != std::string::npos);
    // The last arc ends the print. The percentage is rounded down.
    CHECK(std::stoi(out.substr(last + 5)) >= 99);
}

TEST_CASE("A processor nobody configured answers as a Bambu printer", "[GCodeProcessor][Machine]")
{
    GCodeProcessor processor;
    CHECK(processor.machine().is_bambu());
}

TEST_CASE("A processor keeps its machine across reset", "[GCodeProcessor][Machine]")
{
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(false));
    processor.reset();
    CHECK_FALSE(processor.machine().is_bambu());
}

TEST_CASE("A G-code file's printer model overrides the processor's machine", "[GCodeProcessor][Machine]")
{
    const auto process = [](const std::string &printer_model, bool bambu_before) {
        ScopedTemporaryFile temp(".gcode");
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_key_value("printer_model", new ConfigOptionString(printer_model));
        {
            std::ofstream out(temp.string());
            out << "; generated by OrcaSlicer\nG90\nM83\nG1 X10 Y10 Z0.2 F3000\nG1 X20 E1\n; CONFIG_BLOCK_START\n";
            for (const std::string &key : config.keys())
                out << "; " << key << " = " << config.opt_serialize(key) << '\n';
            out << "; CONFIG_BLOCK_END\n";
        }
        GCodeProcessor processor;
        processor.set_machine(Machine::from_bambu_flag(bambu_before));
        processor.process_file(temp.string());
        return processor.machine().is_bambu();
    };
    CHECK(process("Bambu Lab X1 Carbon", false));
    CHECK_FALSE(process("Voron 2.4 350", true));
    CHECK(process("", true));
    CHECK_FALSE(process("", false));
}

// A G29 in a non-Bambu layer counts as 260 s of levelling, so the cooling buffer's own layer timer
// sees a long layer and does not slow it down. If that timer answered as a Bambu printer it would
// skip the G29 time and slow the layer like one without a G29.
TEST_CASE("The cooling buffer times a layer with the print's machine", "[GCodeProcessor][Machine][Cooling]")
{
    const auto extrusion_feedrate_sum = [](const std::string &layer_change_gcode) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({
            // High enough that the defaults print at their own speeds.
            { "filament_max_volumetric_speed", 100 },
            { "initial_layer_print_height",    0.3 },
            { "layer_height",                  0.3 },
            { "slow_down_for_layer_cooling",   true },
            // Longer than the cube's layers take, so a layer without a counted G29 is slowed down.
            { "slow_down_layer_time",          10 },
            { "slow_down_min_speed",           1 },
            { "layer_change_gcode",            layer_change_gcode },
        });
        const std::string gcode = Test::slice({ Test::cube(20) }, config);
        // Feed rates are modal, and a slowed-down speed is often set on a line of its own.
        std::istringstream in(gcode);
        std::string        line;
        double             feedrate = 0.;
        double             sum_f    = 0.;
        while (std::getline(in, line)) {
            if (line.rfind("G1 ", 0) != 0)
                continue;
            if (const size_t f = line.find(" F"); f != std::string::npos)
                feedrate = std::stod(line.substr(f + 2));
            if (line.find(" E") != std::string::npos)
                sum_f += feedrate;
        }
        return sum_f;
    };
    // Slowed layers set lower feedrates, so the layers with a counted G29 sum to more.
    CHECK(extrusion_feedrate_sum("G29") > extrusion_feedrate_sum(";no levelling"));
}

TEST_CASE("Line overhang profiles color local spans while preserving processor moves",
          "[GCodeProcessor][Overhang][Regression]")
{
    const bool bbl = GENERATE(false, true);
    const bool reverse = GENERATE(false, true);
    const bool interior = GENERATE(false, true);
    const auto tag = [bbl](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bbl) + value + "\n";
    };
    const std::string setup = "G90\nM83\nT0\nG1 X0 Y0 Z0.2 F600\n" +
        tag(GCodeProcessor::ETags::Role, ExtrusionEntity::role_to_string(erBridgeInfill)) +
        tag(GCodeProcessor::ETags::Height, "0.2") + tag(GCodeProcessor::ETags::Width, "0.4") +
        tag(GCodeProcessor::ETags::Overhang, "100");
    const std::string line = "G1 X8 Y4 Z0.6 E1 F3600 ; external bridge\n";
    GCodeProcessor baseline;
    baseline.set_machine(Machine::from_bambu_flag(bbl));
    baseline.apply_config(FullPrintConfig());
    baseline.initialize_result_moves();
    baseline.process_buffer(setup + "M106 S128\nG1 F1800\n" + line);
    baseline.finalize(false);
    GCodeProcessor profiled;
    profiled.set_machine(Machine::from_bambu_flag(bbl));
    profiled.apply_config(FullPrintConfig());
    profiled.initialize_result_moves();
    profiled.process_buffer(setup + tag(GCodeProcessor::ETags::Overhang_Line, interior ? "4,0,0,100" :
        (reverse ? "4,0,0,0" : "4,0,100,0")));
    profiled.process_buffer(tag(GCodeProcessor::ETags::Overhang_Line, interior ? "4,2,0,0" :
        (reverse ? "4,2,0,100" : "4,2,0,0")) + "M106 S128\nG1 F1800\n" +
        bind_overhang_profile(line, GCodeProcessor::ETags::Overhang_Line_Apply, bbl));
    profiled.finalize(false);
    const auto &result = profiled.get_result();
    const auto &original = baseline.get_result().moves;
    REQUIRE(result.overhang_line_profiles.size() == 1);
    REQUIRE(result.moves.size() == original.size());
    for (size_t i = 0; i < original.size(); ++i) {
        CHECK_THAT((result.moves[i].position - original[i].position).norm(), Catch::Matchers::WithinAbs(0.0, 1e-6));
        CHECK_THAT(result.moves[i].delta_extruder, Catch::Matchers::WithinAbs(original[i].delta_extruder, 1e-6));
        CHECK_THAT(result.moves[i].feedrate, Catch::Matchers::WithinAbs(original[i].feedrate, 1e-6));
        CHECK_THAT(result.moves[i].actual_feedrate, Catch::Matchers::WithinAbs(original[i].actual_feedrate, 1e-6));
        CHECK_THAT(result.moves[i].fan_speed, Catch::Matchers::WithinAbs(original[i].fan_speed, 1e-6));
        for (size_t mode = 0; mode < result.moves[i].time.size(); ++mode)
            CHECK_THAT(result.moves[i].time[mode], Catch::Matchers::WithinAbs(original[i].time[mode], 1e-6));
    }
    const auto mode = PrintEstimatedStatistics::ETimeMode::Normal;
    CHECK_THAT(profiled.get_time(mode), Catch::Matchers::WithinAbs(baseline.get_time(mode), 1e-6));
    const size_t unsupported_cell = interior ? 1 : (reverse ? 3 : 0);
    double covered_length = 0.0;
    double unsupported_length = 0.0;
    std::array<double, 2> preview_time{};
    result.for_each_preview_move([&](const auto &prev, const auto &curr, bool) {
        for (size_t i = 0; i < preview_time.size(); ++i)
            preview_time[i] += curr.time[i];
        if (curr.type != EMoveType::Extrude)
            return;
        const double middle = 0.5 * (prev.position.x() + curr.position.x());
        const bool unsupported = middle >= 2.0 * unsupported_cell && middle < 2.0 * (unsupported_cell + 1);
        CHECK_THAT(curr.overhang_percentage, Catch::Matchers::WithinAbs(unsupported ? 100.0 : 0.0, 1e-6));
        const double length = (curr.position - prev.position).norm();
        covered_length += length;
        if (unsupported)
            unsupported_length += length;
    });
    const double length = Vec3d(8.0, 4.0, 0.4).norm();
    CHECK_THAT(covered_length, Catch::Matchers::WithinAbs(length, 1e-5));
    CHECK_THAT(unsupported_length, Catch::Matchers::WithinAbs(length / 4.0, 1e-5));
    for (size_t i = 0; i < preview_time.size(); ++i) {
        double total = 0.0;
        for (const auto &move : original)
            total += move.time[i];
        CHECK_THAT(preview_time[i], Catch::Matchers::WithinAbs(total, 1e-5));
    }
    GCodeProcessorResult copied;
    copied = result;
    REQUIRE(copied.overhang_line_profiles.size() == 1);
    const auto &copied_runs = copied.overhang_line_profiles.front().runs;
    const auto &runs        = result.overhang_line_profiles.front().runs;
    REQUIRE(copied_runs.size() == runs.size());
    for (size_t i = 0; i < runs.size(); ++i) {
        CHECK(copied_runs[i].end_cell == runs[i].end_cell);
        CHECK_THAT(copied_runs[i].percentage, Catch::Matchers::WithinAbs(runs[i].percentage, 1e-6));
    }
    copied.reset();
    CHECK(copied.overhang_line_profiles.empty());
}

TEST_CASE("Line overhang profiles reject incomplete data and unrelated motions",
          "[GCodeProcessor][Overhang][Regression]")
{
    const std::string data = GENERATE("", "4,0", "1,0,100", "65537,0,0", "4,1,0,100,0", "4,0,0,nan,0,0",
        "4,0,0,inf,0,0", "4,0,0,1001,0,0", "4,0,0,-1,0,0", "4,0,0,100junk,0,0", "4,0,0,100,0,0,", "4,0,0,100");
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(FullPrintConfig());
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 Z0.2\n" + tag(GCodeProcessor::ETags::Overhang, "33") +
        tag(GCodeProcessor::ETags::Overhang_Line, data) +
        bind_overhang_profile("G1 X8 E1 F600\n", GCodeProcessor::ETags::Overhang_Line_Apply));
    CHECK(processor.get_result().overhang_line_profiles.empty());
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(33.0, 1e-6));
    const std::string complete = tag(GCodeProcessor::ETags::Overhang_Line, "4,0,0,100,0,0");
    processor.process_buffer(complete + "G1 X9 E0.1 ; mentions OVERHANG_LINE_APPLY here\n" +
        bind_overhang_profile("G1 X10 E0.1\n", GCodeProcessor::ETags::Overhang_Line_Apply));
    CHECK(processor.get_result().overhang_line_profiles.empty());
    processor.process_buffer(complete + "G3 X11 Y1 I0 J1 E0.1\n" +
        bind_overhang_profile("G1 X12 E0.1\n", GCodeProcessor::ETags::Overhang_Line_Apply));
    CHECK(processor.get_result().overhang_line_profiles.empty());
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, "4,0,0,100,0,0") +
        bind_overhang_profile("G1 X13 E0.1\n", GCodeProcessor::ETags::Overhang_Line_Apply));
    CHECK(processor.get_result().overhang_line_profiles.empty());
    processor.process_buffer(complete);
    processor.reset();
    processor.apply_config(FullPrintConfig());
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 Z0.2\n" +
        bind_overhang_profile("G1 X8 E1 F600\n", GCodeProcessor::ETags::Overhang_Line_Apply));
    CHECK(processor.get_result().overhang_line_profiles.empty());
}

// A complete, marked profile is overhang metadata only once it colours an extrusion the processor keeps. Bound to a
// travel, or to an arc that extrudes nothing, it leaves the Overhang view unavailable.
TEST_CASE("Overhang profiles make the Overhang view available only on extrusions",
          "[GCodeProcessor][Overhang][Regression]")
{
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    const std::string line_profile = tag(GCodeProcessor::ETags::Overhang_Line, "4,0,0,100,0,0");
    const std::string arc_profile  = tag(GCodeProcessor::ETags::Overhang_Arc, "4,0,0,100,0,0");
    struct Case
    {
        const char *name;
        std::string motion;
        bool        metadata;
    };
    const Case test = GENERATE_COPY(values<Case>({
        {"line on a travel",
         line_profile + bind_overhang_profile("G1 X8 F600\n", GCodeProcessor::ETags::Overhang_Line_Apply), false},
        {"arc on a travel", arc_profile + bind_overhang_profile("G3 X0 Y10 I-10 J0 F600\n"), false},
        {"line on an extrusion",
         line_profile + bind_overhang_profile("G1 X8 E1 F600\n", GCodeProcessor::ETags::Overhang_Line_Apply), true},
        {"arc on an extrusion", arc_profile + bind_overhang_profile("G3 X0 Y10 I-10 J0 E1 F600\n"), true},
    }));
    CAPTURE(test.name);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(FullPrintConfig());
    // No scalar tag: it alone would make the view available.
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X10 Y0 Z0.2 F600\n" + test.motion);
    CHECK(processor.get_result().has_overhang_metadata == test.metadata);
}

// The cap of a wall's profile stands for no lower edge within reach, not for a distance. A planner chord that ends
// between a measured sample and a capped one reads the sample nearer to its end, not a blend of the two.
TEST_CASE("Overhang arc chords read a capped wall sample without blending it", "[GCodeProcessor][Overhang][ArcFitting][Regression]")
{
    const auto flavor = GENERATE(gcfMarlinFirmware, gcfKlipper);
    CAPTURE(flavor);
    FullPrintConfig config;
    config.gcode_flavor.value = flavor;
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(config);
    const std::string profile =
        ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Arc, bambu_tags) + "2,0,200,1000\n";
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X10 Y0 Z0.2 F600\n" + profile +
        bind_overhang_profile("G3 X0 Y10 I-10 J0 E1 F600\n"));
    struct Chord
    {
        double end; // Where the chord ends along the quarter circle around the origin, from 0 to 1.
        float  percentage;
    };
    std::vector<Chord> chords;
    for (const GCodeProcessorResult::MoveVertex &move : processor.get_result().moves)
        if (move.type == EMoveType::Extrude && !move.internal_only)
            chords.push_back({std::atan2(double(move.position.y()), double(move.position.x())) / (0.5 * PI),
                              move.overhang_percentage});
    REQUIRE(chords.size() > 4);
    using Catch::Matchers::WithinAbs;
    // A chord ending at the middle, up to the firmware's rounding of the arc, may read either sample. The chords are
    // more than a hundred times as long.
    constexpr double middle_band = 1e-4;
    // The first chord ends before the middle of the arc, nearer the measured sample, and the last one at the cap.
    REQUIRE(chords.front().end < 0.5 - middle_band);
    REQUIRE(chords.back().end > 0.5 + middle_band);
    for (const Chord &chord : chords) {
        CAPTURE(chord.end);
        if (chord.end < 0.5 - middle_band)
            CHECK_THAT(chord.percentage, WithinAbs(200.0, 1e-3));
        else if (chord.end > 0.5 + middle_band)
            CHECK_THAT(chord.percentage, WithinAbs(1000.0, 1e-3));
        else
            CHECK_THAT(chord.percentage, WithinAbs(200.0, 1e-3) || WithinAbs(1000.0, 1e-3));
    }
}

// Orca: Both firmware tessellations retain their original move count and timing inputs. A monotone
// profile has an exact local maximum at one segment endpoint, independent of its geometric direction.
TEST_CASE("Overhang arc profiles color local segments without changing motion", "[GCodeProcessor][Overhang][ArcFitting][Regression]")
{
    const auto flavor = GENERATE(gcfMarlinFirmware, gcfKlipper);
    const bool clockwise = GENERATE(false, true);
    const bool decreasing = GENERATE(false, true);
    FullPrintConfig config;
    config.gcode_flavor.value = flavor;
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    const std::string setup = "G90\nM83\nT0\n" + measured_role_tag() + "G1 X10 Y0 Z0.2 F600\n" +
        tag(GCodeProcessor::ETags::Height, "0.2") + tag(GCodeProcessor::ETags::Width, "0.4") +
        tag(GCodeProcessor::ETags::Overhang_Z_Distance, "0.2") + tag(GCodeProcessor::ETags::Overhang, "100");
    const std::string arc = std::string(clockwise ? "G2" : "G3") + " X0 Y10 I-10 J0 E1 F600 ; arc description\n";
    const std::string marked_arc = bind_overhang_profile(arc);
    // Orca: Arbitrary non-motion commands may appear between chunks and the explicitly marked arc;
    // they require no whitelist. A lower-case Klipper command also exercises case-insensitive handling.
    const std::string control = "M106 S128\nM73 P50\nM107\nG4 P1\nM104 S200\nM204 S1000\nM400\n;VM104 S200\n" +
        std::string(flavor == gcfKlipper ?
            "set_velocity_limit SQUARE_CORNER_VELOCITY=5\nSET_PRESSURE_ADVANCE ADVANCE=0.04\nRESPOND TYPE=echo MSG=preview\n" : "");
    GCodeProcessor baseline;
    baseline.set_machine(Machine::from_bambu_flag(bambu_tags));
    baseline.apply_config(config);
    baseline.process_buffer(setup + control + arc);
    GCodeProcessor profiled;
    profiled.set_machine(Machine::from_bambu_flag(bambu_tags));
    profiled.apply_config(config);
    profiled.process_buffer(setup);
    // Orca: Chunk boundaries may coincide with streaming-buffer boundaries.
    profiled.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, decreasing ? "5,0,100,75,50" : "5,0,0,25,50"));
    profiled.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, decreasing ? "5,3,25,0" : "5,3,75,100") + control + marked_arc);
    const auto &original = baseline.get_result().moves;
    const auto &moves = profiled.get_result().moves;
    REQUIRE(moves.size() == original.size());
    // Orca: Timing may insert extra speed markers; profile progress follows the original arc segments.
    const size_t count = std::count_if(moves.begin(), moves.end(), [](const auto &move) {
        return move.type == EMoveType::Extrude && !move.internal_only;
    });
    REQUIRE(count > 2);
    size_t segment = 0;
    for (size_t i = 0; i < moves.size(); ++i) {
        CHECK_THAT((moves[i].position - original[i].position).norm(), Catch::Matchers::WithinAbs(0.0, 1e-6));
        CHECK_THAT(moves[i].delta_extruder, Catch::Matchers::WithinAbs(original[i].delta_extruder, 1e-6));
        CHECK_THAT(moves[i].feedrate, Catch::Matchers::WithinAbs(original[i].feedrate, 1e-6));
        if (moves[i].type == EMoveType::Extrude && !moves[i].internal_only) {
            const double expected = 100.0 * (decreasing ? count - segment : segment + 1) / count;
            ++segment;
            CHECK_THAT(moves[i].overhang_percentage, Catch::Matchers::WithinAbs(expected, 1e-3));
            CHECK_THAT(moves[i].overhang_width_ratio, Catch::Matchers::WithinAbs(0.4 / 0.2, 1e-5));
        }
    }
    // Orca: Neither the next line nor the next untagged arc may inherit the local profile.
    profiled.process_buffer("G1 X1 Y10 E1\n");
    CHECK_THAT(profiled.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(100.0, 1e-6));
    profiled.process_buffer("G3 X11 Y0 I10 J0 E1\n");
    CHECK_THAT(profiled.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(100.0, 1e-6));
}

// Orca: A tiny arc becomes one preview segment, but an unsupported interior sample must still survive
// even when both endpoints are fully supported. The following move keeps the independent scalar value.
TEST_CASE("Overhang arc profiles preserve interior peaks on short arcs", "[GCodeProcessor][Overhang][ArcFitting][Regression]")
{
    FullPrintConfig config;
    config.gcode_flavor.value = gcfMarlinFirmware;
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(config);
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X0.05 Y0 Z0.2 F600\n" + tag(GCodeProcessor::ETags::Overhang, "33") +
        tag(GCodeProcessor::ETags::Overhang_Arc, "5,0,0,0,100,0,0") +
        bind_overhang_profile("G3 X0 Y0.05 I-0.05 J0 E0.01\n"));
    const auto &moves = processor.get_result().moves;
    REQUIRE(std::count_if(moves.begin(), moves.end(), [](const auto &move) { return move.type == EMoveType::Extrude; }) == 1);
    CHECK_THAT(moves.back().overhang_percentage, Catch::Matchers::WithinAbs(100.0, 1e-6));
    processor.process_buffer("G1 X10 E1\n");
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(33.0, 1e-6));
    // Orca: Complete samples without a standalone marker must not color or leak past an unrelated arc;
    // merely mentioning the marker inside human-readable text is intentionally insufficient.
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, "3,0,0,50,100") +
        "G3 X9.95 Y0 I-0.05 J0 E0.01 ; do not apply OVERHANG_ARC_APPLY here\n");
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(33.0, 1e-6));
}

// Orca: Corrupt, incomplete or stale chunks must fall back to the scalar tag, never partially color
// an arc or carry a previous profile across an intervening command or a parser reset.
TEST_CASE("Overhang arc profiles reject invalid chunks and stale associations", "[GCodeProcessor][Overhang][ArcFitting][Regression]")
{
    // Orca: Empty headers and samples must be invalid with both std::from_chars and the legacy
    // floating-point backend used by older macOS standard libraries, not silently become zero.
    const std::string data = GENERATE("", "3", "3,0", "1,0,0", "65537,0,0", "3,-1,0", "3,1,50,100", "3,0,0,nan,100", "3,0,0,inf,100",
        "3,0,0,1001,100", "3,0,0,-1,100", "3,0,0,50,100junk", "3,0,0,50,100,", "3,0,0,50", "3,0,0,,100",
        ",0,0,50,100", "3,,0,50,100", "3,0,,50,100",
        "3,0,0,50,100,0", "3,0,0,50,100\nG2 X1 Y1 E1");
    CAPTURE(data);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    const auto setup = [&]() {
        processor.apply_config(FullPrintConfig());
        processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X10 Y0 Z0.2 F600\n" + tag(GCodeProcessor::ETags::Overhang, "33"));
    };
    setup();
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, data) +
        bind_overhang_profile("G3 X0 Y10 I-10 J0 E1\n"));
    size_t checked = 0;
    for (const auto &move : processor.get_result().moves)
        if (move.type == EMoveType::Extrude) {
            CHECK_THAT(move.overhang_percentage, Catch::Matchers::WithinAbs(33.0, 1e-6));
            ++checked;
        }
    REQUIRE(checked > 1);
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Arc, "3,0,0,50,100"));
    processor.reset();
    setup();
    processor.process_buffer("G3 X0 Y10 I-10 J0 E1\n");
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(33.0, 1e-6));
}

// Orca: Post-processing may retain an arc's marker after removing or damaging its chunks. Such an
// arc must keep the preview unavailable unless a complete, valid profile was actually supplied.
TEST_CASE("Overhang arc markers require complete profiles to enable the preview", "[GCodeProcessor][Overhang][ArcFitting][Regression]")
{
    const bool bbl_printer = GENERATE(false, true);
    const std::string profile = GENERATE("", "3,0,0,50", "3,0,0,,100", "3,0,0,50,100");
    CAPTURE(bbl_printer, profile);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bbl_printer));
    processor.apply_config(FullPrintConfig());
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag(bbl_printer) + "G1 X10 Y0 Z0.2 F600\n");
    if (!profile.empty())
        processor.process_buffer(";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Arc, bbl_printer) + profile + "\n");
    CHECK_FALSE(processor.get_result().has_overhang_metadata);
    processor.process_buffer(bind_overhang_profile("G3 X0 Y10 I-10 J0 E1\n", GCodeProcessor::ETags::Overhang_Arc_Apply, bbl_printer));
    const bool complete = profile == "3,0,0,50,100";
    CHECK(processor.get_result().has_overhang_metadata == complete);
    REQUIRE_FALSE(processor.get_result().moves.empty());
    REQUIRE(processor.get_result().moves.back().type == EMoveType::Extrude);
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage,
        Catch::Matchers::WithinAbs(complete ? 100.0 : 0.0, 1e-5));
}

TEST_CASE("Overhang metadata availability follows valid G-code tags", "[GCodeProcessor][Overhang]")
{
    const bool bbl_printer = GENERATE(false, true);
    CAPTURE(bbl_printer);
    // Orca: Drive the streaming parser used for freshly generated G-code and verify that only a
    // valid tag advertises the optional preview mode in both supported tag dialects.
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bbl_printer));
    const std::string tag_prefix = bbl_printer ? "; OVERHANG: " : ";OVERHANG:";
    CHECK(GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang, bbl_printer) == tag_prefix.substr(1));
    // Orca: Reference spacing alone is not sufficient to offer the Overhang view.
    processor.process_buffer(";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Z_Distance, bbl_printer) + "0.2\n");
    CHECK_FALSE(processor.get_result().has_overhang_metadata);
    processor.process_buffer(tag_prefix + "37.5\n");
    CHECK(processor.get_result().has_overhang_metadata);

    // Orca: Resetting the processor must hide the mode again until another valid tag is parsed.
    processor.reset();
    CHECK_FALSE(processor.get_result().has_overhang_metadata);
    processor.process_buffer(tag_prefix + "invalid\n");
    CHECK_FALSE(processor.get_result().has_overhang_metadata);

    // Orca: Complete samples alone remain inert; only the inline marker on their exact arc publishes them.
    processor.reset();
    processor.apply_config(FullPrintConfig());
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag(bbl_printer) + "G1 X10 Y0 Z0.2 F600\n;" +
        GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Arc, bbl_printer) + "3,0,0,50,100\n");
    CHECK_FALSE(processor.get_result().has_overhang_metadata);
    processor.process_buffer(bind_overhang_profile("G3 X0 Y10 I-10 J0 E1\n", GCodeProcessor::ETags::Overhang_Arc_Apply, bbl_printer));
    CHECK(processor.get_result().has_overhang_metadata);
}

// Orca: The markers of the two dialects differ only in spacing, so one check finds a marker in either.
TEST_CASE("An inline overhang marker is found in either tag dialect", "[GCodeProcessor][Overhang]")
{
    using Tag = GCodeProcessor::ETags;
    const bool bbl_tags = GENERATE(false, true);
    CAPTURE(bbl_tags);
    for (const auto [marker, other] : {std::pair{Tag::Overhang_Line_Apply, Tag::Overhang_Arc_Apply},
                                       std::pair{Tag::Overhang_Arc_Apply, Tag::Overhang_Line_Apply}}) {
        const std::string tag = GCodeProcessor::reserved_tag(marker, bbl_tags);
        // The text after a move's first ';', where GCode.cpp appends the marker alone or after a description.
        CHECK(GCodeProcessor::has_inline_tag(tag, marker));
        CHECK(GCodeProcessor::has_inline_tag(" outer wall ;" + tag, marker));
        CHECK_FALSE(GCodeProcessor::has_inline_tag(" mentions " + tag + " here", marker));
        CHECK_FALSE(GCodeProcessor::has_inline_tag(tag, other));
    }
}

// Orca: Malformed or non-finite percentages must neither enable the view nor leak into its color lookup.
TEST_CASE("Overhang percentages reject malformed and non-finite metadata", "[GCodeProcessor][Overhang][Regression]")
{
    // Orca: An empty scalar tag must not advertise metadata, just like an empty arc sample.
    const std::string value = GENERATE("", "nan", "inf", "-inf", "37.5garbage", "invalid");
    const bool preceding_valid_tag = GENERATE(false, true);
    CAPTURE(value, preceding_valid_tag);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(FullPrintConfig());
    const std::string tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang, bambu_tags);
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag());
    if (preceding_valid_tag)
        processor.process_buffer(tag + "50\n");
    processor.process_buffer(tag + value + "\nG1 X10 Z0.2 E1 F600\n");
    CHECK(processor.get_result().has_overhang_metadata == preceding_valid_tag);
    REQUIRE_FALSE(processor.get_result().moves.empty());
    CHECK_THAT(processor.get_result().moves.back().overhang_percentage, Catch::Matchers::WithinAbs(0.0, 1e-6));
}

// Orca: A 0.2 mm contour offset over a 0.2 mm slice-plane gap remains 45 degrees even when
// the current extrusion is 0.1 or 0.3 mm tall. Missing metadata retains the old height-based estimate.
TEST_CASE("Overhang angles use slice spacing rather than extrusion height", "[GCodeProcessor][Overhang][Regression]")
{
    const float height = GENERATE(0.1f, 0.3f);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    const auto setup = [&]() {
        processor.apply_config(FullPrintConfig());
        processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + tag(GCodeProcessor::ETags::Height, std::to_string(height)) +
            tag(GCodeProcessor::ETags::Width, "0.4") + tag(GCodeProcessor::ETags::Overhang, "50"));
    };
    setup();
    const auto check_angle = [&](float expected_spacing, double expected_angle) {
        const auto &move = processor.get_result().moves.back();
        REQUIRE(move.type == EMoveType::Extrude);
        CHECK_THAT(move.width / move.overhang_width_ratio, Catch::Matchers::WithinAbs(expected_spacing, 1e-6));
        libvgcode::PathVertex vertex;
        vertex.overhang_percentage = move.overhang_percentage;
        vertex.overhang_width_ratio = move.overhang_width_ratio;
        CHECK_THAT(vertex.overhang_degree(), Catch::Matchers::WithinAbs(expected_angle, 1e-4));
    };
    const double legacy_angle = std::atan(0.2 / height) * 180.0 / PI;
    processor.process_buffer("G1 X10 Z0.3 E1 F600\n");
    check_angle(height, legacy_angle);
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Z_Distance, "0.2") + "G1 X20 E1\n");
    check_angle(0.2f, 45.0);

    // Orca: Explicit zero, malformed values and non-finite values must not retain a preceding override.
    for (const std::string &value : {"0", "-0.1", "nan", "inf", "invalid"}) {
        processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Z_Distance, "0.2"));
        processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Z_Distance, value) + "G91\nG1 X10 E1\n");
        check_angle(height, legacy_angle);
    }
    // Orca: Reusing a parser for legacy G-code must clear a valid override from its previous input.
    processor.process_buffer(tag(GCodeProcessor::ETags::Overhang_Z_Distance, "0.2"));
    processor.reset();
    setup();
    processor.process_buffer("G1 X10 Z0.3 E1 F600\n");
    check_angle(height, legacy_angle);
}

TEST_CASE("Only walls, top and bottom surfaces and external bridges consume overhang tags, even in older files", "[GCodeProcessor][Overhang][Regression]")
{
    struct Case {
        ExtrusionRole role;
        float expected_percentage;
    };
    const std::array<Case, 19> cases{{
        {erPerimeter, 42.0f},
        {erOverhangPerimeter, 42.0f},
        {erExternalPerimeter, 42.0f},
        {erBridgeInfill, 42.0f},
        {erInternalBridgeInfill, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erInternalInfill, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erSolidInfill, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erTopSolidInfill, 42.0f},
        {erBottomSurface, 42.0f},
        {erGapFill, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erIroning, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erSupportMaterial, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erSupportMaterialInterface, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erSupportTransition, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erSkirt, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erBrim, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erWipeTower, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erCustom, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
        {erNone, GCodeProcessor::NO_OVERHANG_PERCENTAGE},
    }};

    for (const Case &test : cases) {
        DYNAMIC_SECTION(ExtrusionEntity::role_to_string(test.role)) {
            GCodeProcessor processor;
            processor.set_machine(Machine::from_bambu_flag(bambu_tags));
            processor.apply_config(FullPrintConfig());
            const std::string overhang_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang, bambu_tags) + "42\n";
            const std::string role_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, bambu_tags) +
                ExtrusionEntity::role_to_string(test.role) + "\n";
            const std::string profile_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Line, bambu_tags) + "4,0,0*3,100\n";
            const auto marked = [](const std::string &line) {
                return bind_overhang_profile(line, GCodeProcessor::ETags::Overhang_Line_Apply);
            };
            const bool measured = test.expected_percentage >= 0.0f;
            processor.process_buffer("G90\nM83\nT0\n" + overhang_tag + role_tag + profile_tag + marked("G1 X10 Z0.2 E1 F600\n"));

            REQUIRE_FALSE(processor.get_result().moves.empty());
            const auto &move = processor.get_result().moves.back();
            REQUIRE(move.type == EMoveType::Extrude);
            CHECK(move.extrusion_role == test.role);
            CHECK(GCodeProcessor::measures_overhang(test.role) == measured);
            CHECK_THAT(move.overhang_percentage, Catch::Matchers::WithinAbs(test.expected_percentage, 1e-6));
            // A line profile on an unmeasured role would color it in the preview.
            CHECK(processor.get_result().overhang_line_profiles.size() == size_t(measured ? 1 : 0));
            // A measured role entered after an unmeasured one does not inherit the reading before it.
            processor.process_buffer(";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, bambu_tags) +
                ExtrusionEntity::role_to_string(erExternalPerimeter) + "\nG1 X20 E1\n");
            CHECK_THAT(processor.get_result().moves.back().overhang_percentage,
                Catch::Matchers::WithinAbs(measured ? 42.0 : 0.0, 1e-6));
            // A marked piece in an unmeasured role does not extend the split line before it.
            processor.process_buffer(profile_tag + marked("G1 X30 E1\n") + role_tag + marked("G1 X40 E1\n"));
            const auto &result = processor.get_result();
            CHECK(result.moves.back().overhang_profile_id == (measured ? result.overhang_line_profiles.size() : size_t(0)));
        }
    }
}

// Orca: A run of equal cells is written once as value*count, and equal cells are kept as one run however they were
// written. Chunk offsets count cells, and a run may neither overflow the declared total nor stand for fewer than two cells.
TEST_CASE("Overhang line profiles keep runs of equal cells", "[GCodeProcessor][Overhang][Regression]")
{
    using Run      = GCodeProcessorResult::OverhangRun;
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    const auto runs_of = [&](const std::vector<std::string> &chunks) {
        GCodeProcessor processor;
        processor.set_machine(Machine::from_bambu_flag(bambu_tags));
        processor.apply_config(FullPrintConfig());
        std::string gcode = "G90\nM83\nT0\n" + measured_role_tag() + "G1 Z0.2\n" + tag(GCodeProcessor::ETags::Overhang, "33");
        for (const std::string &chunk : chunks)
            gcode += tag(GCodeProcessor::ETags::Overhang_Line, chunk);
        processor.process_buffer(gcode + bind_overhang_profile("G1 X8 E1 F600\n", GCodeProcessor::ETags::Overhang_Line_Apply));
        const auto &profiles = processor.get_result().overhang_line_profiles;
        return profiles.empty() ? std::vector<Run>{} : profiles.front().runs;
    };
    // Cells 0 and 1 at 0 %, cell 2 at 250.5 %, cells 3 to 5 at 100 %.
    const std::vector<Run> expected{{2, 0.f}, {3, 250.5f}, {6, 100.f}};
    const auto chunks = GENERATE(as<std::vector<std::string>>{},
        std::vector<std::string>{"6,0,0*2,250.5,100*3"},
        std::vector<std::string>{"6,0,0*2,250.5", "6,3,100*3"},
        std::vector<std::string>{"6,0,0,0", "6,2,250.5,100,100*2"});
    CAPTURE(chunks);
    const auto runs = runs_of(chunks);
    REQUIRE(runs.size() == expected.size());
    for (size_t i = 0; i < expected.size(); ++i) {
        CHECK(runs[i].end_cell == expected[i].end_cell);
        CHECK_THAT(runs[i].percentage, Catch::Matchers::WithinAbs(expected[i].percentage, 1e-6));
    }

    // A profile costs its changes: a few bytes declaring the largest allowed profile keep two runs, not a cell each.
    const auto longest = runs_of({"65536,0,0*65535,100"});
    REQUIRE(longest.size() == 2);
    CHECK(longest.back().end_cell == 65536u);

    for (const char *invalid : {"4,0,0*1,100*3", "4,0,0*5", "4,0,0*", "4,0,*2,0*2", "4,0,0*2.5,0*2", "4,0,0*-2,0*2",
             "4,0,1001*4"}) {
        CAPTURE(invalid);
        CHECK(runs_of({invalid}).empty());
    }
}

// Orca: The pressure equalizer and the fan mover split a G1 after its profile was written, keeping the marker on
// every piece. The preview spreads the profile over all the pieces as it does over the unsplit line.
TEST_CASE("Line overhang profiles cover every piece of a split G1", "[GCodeProcessor][Overhang][Regression]")
{
    const auto mark = [](const std::string &line) {
        return bind_overhang_profile(line, GCodeProcessor::ETags::Overhang_Line_Apply);
    };
    const std::string pieces = GENERATE_COPY(
        // Unsplit.
        std::string("G1 X40 E4\n"),
        // Pressure equalizer: equal pieces, each after its own feedrate, the first with the line's comment.
        "G1 F1200\n" + mark("G1 X10 E1 ; solid infill\n") + "G1 F1500\n" + mark("G1 X20 E1\n") +
            "G1 F1800\n" + mark("G1 X30 E1\n") + mark("G1 X40 E1\n"),
        // Fan mover: two halves around the fan command it moved into the line.
        mark("G1 X25 E2.5\n") + "M106 S255\n" + mark("G1 X40 E1.5\n"));
    const bool unsplit = pieces == "G1 X40 E4\n";
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(FullPrintConfig());
    processor.initialize_result_moves();
    // The last quarter of the line, x = 30 .. 40, is unsupported.
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X0 Y0 Z0.2 F600\n" + tag(GCodeProcessor::ETags::Overhang, "100") +
        tag(GCodeProcessor::ETags::Overhang_Line, "4,0,0*3,100") + (unsplit ? mark(pieces) : pieces));
    processor.finalize(false);
    const auto &result = processor.get_result();
    REQUIRE(result.overhang_line_profiles.size() == 1);
    CHECK_THAT(result.overhang_line_profiles.front().end.x(), Catch::Matchers::WithinAbs(40.0, 1e-4));
    double length = 0.0;
    double unsupported_length = 0.0;
    result.for_each_preview_move([&](const auto &prev, const auto &curr, bool) {
        if (curr.type != EMoveType::Extrude)
            return;
        const double middle = 0.5 * (prev.position.x() + curr.position.x());
        CHECK_THAT(curr.overhang_percentage, Catch::Matchers::WithinAbs(middle > 30.0 ? 100.0 : 0.0, 1e-6));
        length += (curr.position - prev.position).norm();
        if (middle > 30.0)
            unsupported_length += (curr.position - prev.position).norm();
    });
    CHECK_THAT(length, Catch::Matchers::WithinAbs(40.0, 1e-4));
    CHECK_THAT(unsupported_length, Catch::Matchers::WithinAbs(10.0, 1e-4));
}

// Orca: Only marked, collinear pieces continuing the line extend its profile. An unmarked G1, a turn, a travel or
// new metadata ends it, so a later move keeps its own scalar reading.
TEST_CASE("Line overhang profiles stop at the first move that does not continue the split line", "[GCodeProcessor][Overhang][Regression]")
{
    const auto mark = [](const std::string &line) {
        return bind_overhang_profile(line, GCodeProcessor::ETags::Overhang_Line_Apply);
    };
    // A damaged chunk of the next line's own profile also ends the split line: that line falls back to its scalar.
    const std::string next = GENERATE_COPY(std::string("G1 X40 E2\n"), mark("G1 X20 Y20 E2\n"),
        "G1 X30\n" + mark("G1 X40 E1\n"), mark("G1 X10 E1\n"),
        ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Line, bambu_tags) + "4,0,0,abc,0,0\n" + mark("G1 X40 E2\n"),
        ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Line, bambu_tags) + "4,2,0,0\n" + mark("G1 X40 E2\n"));
    CAPTURE(next);
    const auto tag = [](GCodeProcessor::ETags type, const std::string &value) {
        return ";" + GCodeProcessor::reserved_tag(type, bambu_tags) + value + "\n";
    };
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bambu_tags));
    processor.apply_config(FullPrintConfig());
    processor.process_buffer("G90\nM83\nT0\n" + measured_role_tag() + "G1 X0 Y0 Z0.2 F600\n" + tag(GCodeProcessor::ETags::Overhang, "100") +
        tag(GCodeProcessor::ETags::Overhang_Line, "4,0,0*3,100") + mark("G1 X20 E2\n") + next);
    const auto &result = processor.get_result();
    REQUIRE(result.overhang_line_profiles.size() == 1);
    CHECK_THAT(result.overhang_line_profiles.front().end.x(), Catch::Matchers::WithinAbs(20.0, 1e-4));
    REQUIRE(result.moves.back().type == EMoveType::Extrude);
    CHECK(result.moves.back().overhang_profile_id == 0);
    CHECK_THAT(result.moves.back().overhang_percentage, Catch::Matchers::WithinAbs(100.0, 1e-6));
}

TEST_CASE("Parsed G-code gives the same moves with and without prepared memory", "[GCodeProcessor]")
{
    std::string gcode = "G90\nM83\nG1 X0 Y0 Z0.2 F6000\n";
    for (int i = 0; i < 10000; ++i)
        gcode += "G1 X" + std::to_string(i % 2 * 20) + " Y" + std::to_string(i % 100) + " E1\n";

    GCodeProcessor plain;
    plain.apply_config(FullPrintConfig());
    plain.initialize_result_moves();
    plain.process_buffer(gcode);

    // Fewer blocks than the moves need, so some are allocated the usual way.
    SpareBlocks spare(GCodeProcessorResult::MOVES_PER_BLOCK * sizeof(GCodeProcessorResult::MoveVertex));
    spare.prepare(2);
    REQUIRE(spare.size() == 2);
    GCodeProcessor prepared;
    prepared.apply_config(FullPrintConfig());
    prepared.initialize_result_moves();
    std::vector<GCodeProcessor::ExtrusionMass> masses;
    prepared.process_buffer(GCodeReader::ParsedBuffer(gcode), masses, &spare);
    CHECK(spare.size() == 0);
    CHECK(SpareBlocks::current == nullptr);

    const GCodeProcessorResult::Moves &expected = plain.get_result().moves;
    const GCodeProcessorResult::Moves &moves    = prepared.get_result().moves;
    REQUIRE(expected.size() > 2 * GCodeProcessorResult::MOVES_PER_BLOCK);
    REQUIRE(moves.size() == expected.size());
    CHECK(std::equal(moves.begin(), moves.end(), expected.begin(), [](const auto &l, const auto &r) {
        return l.type == r.type && l.position == r.position && l.actual_feedrate == r.actual_feedrate && l.time == r.time;
    }));
}
