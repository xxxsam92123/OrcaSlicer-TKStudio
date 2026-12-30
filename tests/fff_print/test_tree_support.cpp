#include <catch2/catch_all.hpp>

#include <algorithm>
#include <initializer_list>
#include <utility>
#include <vector>
#include "libslic3r/Config.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include <cstddef>
#include <cstdlib>
#include "libslic3r/libslic3r.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "libslic3r/BuildVolume.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "test_helpers.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Support/TreeModelVolumes.hpp"

#include <string>

using namespace Slic3r::Test;
using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {

// The upper plate overhangs both the lower plate and open air, so branches land on the model and on
// the bed in the same slice.
TriangleMesh two_tier_mesh()
{
    TriangleMesh lower  = make_cube(30, 30, 3);
    TriangleMesh column = make_cube(8, 8, 15);
    TriangleMesh upper  = make_cube(50, 50, 3);
    // Each part overlaps the one below rather than resting on it; a coplanar join slices ambiguously.
    column.translate(11.f, 11.f, 2.f);
    upper.translate(-10.f, -10.f, 16.f);
    TriangleMesh mesh = lower;
    mesh.merge(column);
    mesh.merge(upper);
    return mesh;
}

// A slab on a column overhangs it on one side. One layer higher, two wings leave the slab's other
// two sides, so both wings are new overhangs on the same layer, next to the slab's overhang.
TriangleMesh slab_with_two_wings_mesh()
{
    TriangleMesh column = make_cube(10, 10, 5.1);
    TriangleMesh slab   = make_cube(14, 10, 5);
    TriangleMesh front  = make_cube(4, 6.1, 4.8);
    TriangleMesh back   = make_cube(4, 6.1, 4.8);
    // Each part overlaps the one it joins rather than resting on it; a coplanar join slices ambiguously.
    slab.translate(0.f, 0.f, 5.f);
    front.translate(10.f, -6.f, 5.2f);
    back.translate(10.f, 9.9f, 5.2f);
    TriangleMesh mesh = column;
    mesh.merge(slab);
    mesh.merge(front);
    mesh.merge(back);
    return mesh;
}

TriangleMesh scaled(TestMesh id, float scale)
{
    TriangleMesh mesh = Slic3r::Test::mesh(id);
    mesh.scale(scale);
    return mesh;
}

// `extra` is applied last, so a caller can add or override any key.
void slice_with_tree_support(const TriangleMesh &mesh, Slic3r::Print &print, const char *style,
                             int threshold_angle = 30, int build_plate_only = 0, int raft_layers = 0,
                             std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> extra = {})
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "enable_support",              1 },
        { "support_type",                "tree(auto)" },
        { "support_style",               style },
        { "support_on_build_plate_only", build_plate_only },
        { "support_threshold_angle",     threshold_angle },
        { "raft_layers",                 raft_layers },
        { "layer_height",                0.2 },
    });
    config.set_deserialize_strict(extra);
    Slic3r::Test::init_and_process_print({ mesh }, print, config);
}

Points support_points(const Slic3r::Print &print)
{
    Points points;
    for (const SupportLayer *layer : print.objects().front()->support_layers())
        layer->support_fills.collect_points(points);
    return points;
}

size_t support_point_count(const TriangleMesh &mesh, const char *style, int threshold_angle = 30,
                           int build_plate_only = 0)
{
    Slic3r::Print print;
    slice_with_tree_support(mesh, print, style, threshold_angle, build_plate_only);
    return support_points(print).size();
}

// Index of the first differing point, or the common length when they match. An index keeps a
// failure readable; comparing the vectors themselves dumps thousands of points.
size_t first_difference(const Points &a, const Points &b)
{
    const size_t common = std::min(a.size(), b.size());
    for (size_t i = 0; i < common; ++i)
        if (a[i] != b[i])
            return i;
    return common;
}

// Slice `mesh` twice and require an identical support point sequence. Point counts and total
// length are order insensitive, so the sequence is what a reordering shows up in.
void sliced_twice_matches(const TriangleMesh &mesh, int build_plate_only, const char *style = "tree_slim",
                          std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> extra = {})
{
    Slic3r::Print first_print, second_print;
    slice_with_tree_support(mesh, first_print, style, 30, build_plate_only, 0, extra);
    slice_with_tree_support(mesh, second_print, style, 30, build_plate_only, 0, extra);
    const Points first  = support_points(first_print);
    const Points second = support_points(second_print);
    REQUIRE(first.size() > 1000); // without support the comparison below passes vacuously
    REQUIRE(second.size() == first.size());
    REQUIRE(first_difference(first, second) == first.size());
}

// A blind pocket like the one the feature targets: a 7 x 10 x 20 mm slot (x 14.5..21.5, y 9..19,
// z 2..22) closed by walls and a roof, with its one overhang at the slot ceiling. Placed with its
// origin at (20, 20) so the whole print sits in positive bed coordinates. Each part overlaps the
// one it joins by 0.05 mm rather than touching it; a coplanar join slices ambiguously.
TriangleMesh narrow_pocket_mesh()
{
    const float ox = 20.f, oy = 20.f;
    TriangleMesh base      = make_cube(36, 28, 2);
    TriangleMesh left      = make_cube(10.5, 28, 20.1); // x 4..14.5, z 1.95..22.05
    TriangleMesh right     = make_cube(10.5, 28, 20.1); // x 21.5..32
    TriangleMesh roof      = make_cube(28, 28, 3);      // x 4..32, z 22..25
    TriangleMesh front_end = make_cube(7, 9, 20.1);     // x 14.5..21.5, y 0..9
    TriangleMesh back_end  = make_cube(7, 9, 20.1);     // x 14.5..21.5, y 19..28
    base.translate(ox, oy, 0.f);
    left.translate(ox + 4.f, oy, 1.95f);
    right.translate(ox + 21.5f, oy, 1.95f);
    roof.translate(ox + 4.f, oy, 22.f);
    front_end.translate(ox + 14.5f, oy, 1.95f);
    back_end.translate(ox + 14.5f, oy + 19.f, 1.95f);
    TriangleMesh mesh = base;
    mesh.merge(left);
    mesh.merge(right);
    mesh.merge(roof);
    mesh.merge(front_end);
    mesh.merge(back_end);
    return mesh;
}

// Organic tree support config matched to the pocket fixture. `expansion` -1 leaves the new keys
// unset (defaults), 0 disables the expansion, 1 enables it.
DynamicPrintConfig narrow_pocket_config(int expansion, double max_extra = 2.0)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "printable_area",                    "0x0,120x0,120x100,0x100" },
        { "enable_support",                    1 },
        { "support_type",                      "tree(auto)" },
        { "support_style",                     "organic" },
        { "support_threshold_angle",           35 },
        { "support_on_build_plate_only",       0 },
        { "raft_layers",                       0 },
        { "layer_height",                      0.2 },
        { "initial_layer_print_height",        0.2 },
        { "support_object_xy_distance",        0.2 },
        { "support_top_z_distance",            0.2 },
        { "support_bottom_z_distance",         0.2 },
        { "support_line_width",                0.42 },
        { "outer_wall_line_width",             0.42 },
        { "tree_support_branch_diameter_organic", 4.0 },
        { "tree_support_branch_diameter_angle",   8.0 },
        { "tree_support_wall_count",           2 },
    });
    if (expansion >= 0)
        config.set_deserialize_strict({
            { "tree_support_channel_expansion",     expansion },
            { "tree_support_channel_expansion_max", max_extra },
        });
    return config;
}

void slice_narrow_pocket(const TriangleMesh &mesh, int expansion, Slic3r::Print &print, double max_extra = 2.0)
{
    Slic3r::Model model;
    Slic3r::Test::init_print(std::vector<TriangleMesh>{ mesh }, print, model, narrow_pocket_config(expansion, max_extra), nullptr, false);
    print.process();
}

void slice_with_config(const TriangleMesh &mesh, const DynamicPrintConfig &config, Slic3r::Print &print)
{
    Slic3r::Model model;
    Slic3r::Test::init_print(std::vector<TriangleMesh>{ mesh }, print, model, config, nullptr, false);
    print.process();
}

// Two blind pockets side by side whose ceilings sit at different heights: the left pocket ceiling is
// at z=22, the right one at z=12, so the left branch keeps growing through the right pocket's roof
// band at mid height. Placed with origin (20, 20) like the single pocket fixture.
TriangleMesh staggered_pockets_mesh()
{
    const float ox = 20.f, oy = 20.f;
    TriangleMesh mesh = make_cube(65, 28, 2);
    auto add_pocket = [&mesh](float dx, float depth) {
        const float wall_h = depth + 0.1f; // walls reach 0.05 into the roof and base
        TriangleMesh left      = make_cube(10.5f, 28, wall_h);
        TriangleMesh right     = make_cube(10.5f, 28, wall_h);
        TriangleMesh roof      = make_cube(28, 28, 3);
        TriangleMesh front_end = make_cube(7, 9, wall_h);
        TriangleMesh back_end  = make_cube(7, 9, wall_h);
        const float z0 = 1.95f;
        left.translate(dx + 4.f, 0.f, z0);
        right.translate(dx + 21.5f, 0.f, z0);
        roof.translate(dx + 4.f, 0.f, 2.f + depth);
        front_end.translate(dx + 14.5f, 0.f, z0);
        back_end.translate(dx + 14.5f, 19.f, z0);
        mesh.merge(left);
        mesh.merge(right);
        mesh.merge(roof);
        mesh.merge(front_end);
        mesh.merge(back_end);
    };
    add_pocket(0.f, 20.f);   // pocket x 14.5..21.5, z 2..22
    add_pocket(29.f, 10.f);  // pocket x 43.5..50.5, z 2..12
    mesh.translate(ox, oy, 0.f);
    return mesh;
}

double test_scaled_mm2() { return sqr(double(scale_(1.))); }

Polygon scaled_rect(double x0, double y0, double x1, double y1)
{
    Polygon polygon;
    polygon.points = { Point::new_scale(x0, y0), Point::new_scale(x1, y0),
                       Point::new_scale(x1, y1), Point::new_scale(x0, y1) };
    return polygon;
}

// One support layer's covered geometry and extrusion target points in model coordinates.
struct SupportShape {
    double   print_z;
    double   area;
    double   width_x;
    double   min_x, max_x, min_y, max_y;
    Polygons covered;
    Points   points;
};

void translate_polygons(Polygons &polygons, const Point &shift)
{
    if (shift.x() == 0 && shift.y() == 0)
        return;
    for (Polygon &polygon : polygons)
        for (Point &point : polygon.points)
            point += shift;
}

void translate_points(Points &points, const Point &shift)
{
    if (shift.x() == 0 && shift.y() == 0)
        return;
    for (Point &point : points)
        point += shift;
}

// Support sections of layers with z_lo <= print_z <= z_hi, ascending by print_z.
std::vector<SupportShape> support_shapes(const Slic3r::Print &print, double z_lo, double z_hi)
{
    const PrintObject *object = print.objects().front();
    const Point shift = object->instances().front().shift;
    std::vector<SupportShape> shapes;
    for (const SupportLayer *layer : object->support_layers()) {
        if (layer->print_z < z_lo || layer->print_z > z_hi)
            continue;
        Polygons covered = layer->support_fills.polygons_covered_by_width(0.f);
        Points points;
        layer->support_fills.collect_points(points);
        if (covered.empty() || points.empty())
            continue;
        translate_polygons(covered, shift);
        translate_points(points, shift);
        const ExPolygons merged = union_ex(covered);
        const BoundingBox box   = get_extents(points);
        shapes.push_back({ layer->print_z, area(merged) / test_scaled_mm2(),
                           unscale<double>(box.max.x() - box.min.x()),
                           unscale<double>(box.min.x()), unscale<double>(box.max.x()),
                           unscale<double>(box.min.y()), unscale<double>(box.max.y()),
                           std::move(covered), std::move(points) });
    }
    return shapes;
}

double median(std::vector<double> values)
{
    std::sort(values.begin(), values.end());
    const size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

std::vector<std::pair<double, Points>> interface_points_by_layer(const Slic3r::Print &print)
{
    const PrintObject *object = print.objects().front();
    const Point shift = object->instances().front().shift;
    std::vector<std::pair<double, Points>> layers;
    for (const SupportLayer *layer : object->support_layers()) {
        Points points;
        const ExtrusionEntityCollection flat = layer->support_fills.flatten();
        for (const ExtrusionEntity *entity : flat.entities) {
            if (entity->role() == ExtrusionRole::erSupportMaterialInterface)
                entity->collect_points(points);
        }
        if (points.empty())
            continue;
        for (Point &point : points)
            point += shift;
        layers.emplace_back(layer->print_z, std::move(points));
    }
    return layers;
}

std::vector<std::pair<double, double>> interface_length_by_layer(const Slic3r::Print &print)
{
    std::vector<std::pair<double, double>> layers;
    for (const SupportLayer *layer : print.objects().front()->support_layers()) {
        double length = 0.;
        const ExtrusionEntityCollection flat = layer->support_fills.flatten();
        for (const ExtrusionEntity *entity : flat.entities)
            if (entity->role() == ExtrusionRole::erSupportMaterialInterface)
                length += entity->length();
        if (length > 0.)
            layers.emplace_back(layer->print_z, unscale<double>(length));
    }
    return layers;
}

double support_extrusion_length(const Slic3r::Print &print)
{
    double length = 0.;
    for (const SupportLayer *layer : print.objects().front()->support_layers()) {
        const ExtrusionEntityCollection flat = layer->support_fills.flatten();
        for (const ExtrusionEntity *entity : flat.entities)
            length += entity->length();
    }
    return unscale<double>(length);
}

} // namespace

TEST_CASE("Tree support is generated for an overhang and not for a plain cube", "[TreeSupport]")
{
    REQUIRE(support_point_count(scaled(TestMesh::overhang, 2.f), "tree_slim") > 1000);
    REQUIRE(support_point_count(Slic3r::Test::cube(20), "tree_slim") == 0);
}

TEST_CASE("Restricting tree support to the build plate changes what is generated", "[TreeSupport]")
{
    const TriangleMesh mesh = two_tier_mesh();
    const size_t anywhere    = support_point_count(mesh, "tree_slim", 30, 0);
    const size_t plate_only  = support_point_count(mesh, "tree_slim", 30, 1);
    REQUIRE(anywhere > 1000);
    REQUIRE(plate_only > 1000);
    // The upper plate overhangs the lower one, so some branches would land on the model.
    REQUIRE(plate_only != anywhere);
}

TEST_CASE("Tree support layers rise monotonically within the layer height limits", "[TreeSupport]")
{
    Slic3r::Print print;
    slice_with_tree_support(scaled(TestMesh::overhang, 2.f), print, "tree_slim");
    const double nozzle = print.config().nozzle_diameter.values.front();

    size_t checked = 0;
    double previous = 0;
    bool   previous_was_adjacent = false;
    for (const SupportLayer *layer : print.objects().front()->support_layers()) {
        if (layer->print_z <= 0 || layer->height <= 0) {
            // Layers with no nodes are left at zero. Skipping one leaves a hole, so the next pair
            // spans more than one layer and its gap says nothing about the layer height limit.
            previous_was_adjacent = false;
            continue;
        }
        if (previous > 0) {
            CAPTURE(previous, layer->print_z);
            REQUIRE(layer->print_z > previous);
            if (previous_was_adjacent)
                REQUIRE(layer->print_z - previous <= nozzle + EPSILON);
        }
        previous = layer->print_z;
        previous_was_adjacent = true;
        ++checked;
    }
    REQUIRE(checked > 10);
}

TEST_CASE("A raft is still generated under tree support", "[TreeSupport]")
{
    // The mesh supports itself, so a layer count alone passes with no raft at all.
    Slic3r::Print rafted, unrafted;
    slice_with_tree_support(scaled(TestMesh::overhang, 2.f), rafted, "tree_slim", 30, 0, 3);
    slice_with_tree_support(scaled(TestMesh::overhang, 2.f), unrafted, "tree_slim", 30, 0, 0);
    const PrintObject *rafted_object   = rafted.objects().front();
    const PrintObject *unrafted_object = unrafted.objects().front();
    REQUIRE(rafted_object->support_layers().size() > unrafted_object->support_layers().size());
    // The raft goes under the object.
    REQUIRE(rafted_object->layers().front()->print_z > unrafted_object->layers().front()->print_z);
}

// A plate on a column overhangs a slab that covers the whole bed, so support could only land on the slab.
TEST_CASE("Tree support on the build plate only leaves out branches that land on the first layer of the model", "[TreeSupport][Regression]")
{
    const double slab_height = GENERATE(0.2, 0.6);
    CAPTURE(slab_height);
    TriangleMesh mesh   = make_cube(80, 80, slab_height);
    TriangleMesh column = make_cube(6, 6, 5.1 - slab_height);
    TriangleMesh plate  = make_cube(30, 30, 1);
    // Each part overlaps the one below rather than resting on it; a coplanar join slices ambiguously.
    column.translate(37.f, 37.f, float(slab_height) - 0.05f);
    plate.translate(25.f, 25.f, 5.f);
    mesh.merge(column);
    mesh.merge(plate);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "tree_slim", 30, 1);
    CHECK(support_points(print).empty());
}

TEST_CASE("Organic tree support prints every layer under a low overhang", "[TreeSupport][Regression]")
{
    // Single interface tips hold the 0.5 mm overhang, a continuous interface holds the 2 mm one.
    const double overhang = GENERATE(0.5, 2.0);
    CAPTURE(overhang);
    const double plate_size = 10. + 2. * overhang;
    TriangleMesh mesh  = make_cube(10, 10, 1);
    TriangleMesh plate = make_cube(plate_size, plate_size, 2);
    plate.translate(float(-overhang), float(-overhang), 0.8f);
    mesh.merge(plate);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "initial_layer_print_height",           0.2 },
        { "support_top_z_distance",               0.2 },
        { "support_remove_small_overhang",        0 },
        { "support_interface_top_layers",         2 },
        { "tree_support_branch_diameter_organic", 2.0 },
        { "tree_support_tip_diameter",            2.0 },
    });

    // The plate is 0.8 mm above the bed and the gap under it takes one layer of 0.2 mm, so three are left.
    const auto &layers = print.objects().front()->support_layers();
    REQUIRE(layers.size() == 3);
    for (const SupportLayer *layer : layers) {
        CAPTURE(layer->print_z);
        CHECK_FALSE(layer->support_fills.empty());
    }
}

TEST_CASE("A one layer raft under tree support is one first layer below the object", "[TreeSupport][Regression]")
{
    Slic3r::Print print;
    slice_with_tree_support(make_cube(20, 20, 5), print, "tree_hybrid", 30, 0, 1);
    const PrintObject &object = *print.objects().front();
    const Layer       &first  = *object.layers().front();
    const auto        &layers = object.support_layers();
    REQUIRE_FALSE(layers.empty());
    CHECK_THAT(layers.front()->print_z, Catch::Matchers::WithinAbs(print.config().initial_layer_print_height.value, EPSILON));
    CHECK_FALSE(layers.front()->support_fills.entities.empty());
    // The raft and the gap above it end where the object's first layer starts.
    for (const SupportLayer *layer : layers)
        if (layer->print_z < first.print_z + EPSILON)
            CHECK(layer->print_z < first.print_z - first.height + EPSILON);
}

// Slim, Strong and Hybrid size their raft by the first layer expansion instead of the raft expansion.
TEST_CASE("The first layer expansion widens every layer of a tree support raft once", "[TreeSupport][Regression]")
{
    // With 4 raft layers, the first two are raft base layers. A one layer raft is an interface layer only.
    const int raft_layers = GENERATE(1, 4);
    CAPTURE(raft_layers);
    auto raft_widths = [raft_layers](double expansion) {
        Slic3r::Print print;
        slice_with_tree_support(make_cube(20, 20, 5), print, "tree_hybrid", 30, 0, raft_layers, { { "raft_first_layer_expansion", expansion } });
        const auto &layers = print.objects().front()->support_layers();
        REQUIRE(layers.size() > 1);
        // Along its fill lines, which end at the raft's edge. Across them, sparse lines stop short of it.
        auto width = [&layers](size_t idx) {
            Points points;
            layers[idx]->support_fills.collect_points(points);
            const Point size = BoundingBox(points).size();
            return unscaled(std::max(size.x(), size.y()));
        };
        return std::make_pair(width(0), raft_layers > 1 ? width(1) : 0.);
    };
    const auto [first_narrow, second_narrow] = raft_widths(2.);
    const auto [first_wide, second_wide]     = raft_widths(6.);
    // 4 mm more on each side.
    CHECK_THAT(first_wide - first_narrow, Catch::Matchers::WithinAbs(8., 0.5));
    if (raft_layers > 1)
        CHECK_THAT(second_wide - second_narrow, Catch::Matchers::WithinAbs(8., 0.5));
}

// drop_nodes() decides the node merges and spawns the next layer's nodes in parallel. Every one of
// those decisions has to be applied in a fixed order, or the same model gives different branches on
// each slice.
TEST_CASE("Tree support toolpaths do not depend on thread scheduling", "[TreeSupport][Regression]")
{
    // Scaled up so that a layer holds enough nodes for the parallel range to be split. At stock
    // size it stays in one chunk and the order never varies.
    SECTION("overhang")            { sliced_twice_matches(scaled(TestMesh::overhang, 2.f), 0); }
    SECTION("bridge with hole")    { sliced_twice_matches(scaled(TestMesh::bridge_with_hole, 3.f), 0); }
    // Dropping every branch that cannot reach the bed leaves the survivors dense enough that the
    // neighbour merge fires in bulk.
    SECTION("on the build plate")  { sliced_twice_matches(scaled(TestMesh::overhang, 4.f), 1); }
    // Branches resting on the model are what put nodes in a part group other than 0, which is the
    // only way to reach the prune in the second pass. tree_hybrid additionally builds polygon
    // nodes, so it is the only style that exercises the overhang merge.
    SECTION("resting on the model") { sliced_twice_matches(two_tier_mesh(), 0); }
    SECTION("hybrid on the model")  { sliced_twice_matches(two_tier_mesh(), 0, "tree_hybrid"); }
}

// Prim breaks equal-distance ties by heap address. A 1 mm branch diameter puts neighbours close
// enough to tie, and an explicit line width pins max_move_dist, so the moved tie winner reaches
// the support toolpaths.
TEST_CASE("Tree support toolpaths do not depend on the MST tie order", "[TreeSupport][Regression]")
{
    sliced_twice_matches(two_tier_mesh(), 0, "tree_hybrid", {
        { "tree_support_branch_diameter", 1.0 },
        { "tree_support_branch_distance", 5.0 },
        { "tree_support_branch_angle",    40 },
        { "support_line_width",           0.4 },
    });
}

TEST_CASE("Collision areas of tree support stay in place when higher layers are calculated", "[TreeSupport][Regression]")
{
    Slic3r::Print print;
    slice_with_tree_support(Slic3r::Test::cube(20), print, "organic"); // 100 layers
    const std::vector<Vec2d> bed = { { 0., 0. }, { 200., 0. }, { 200., 200. }, { 0., 200. } };
    const BuildVolume        build_volume{ bed, 200., {}, {} };
    const TreeSupport3D::TreeModelVolumes volumes{ *print.objects().front(), build_volume, scaled<coord_t>(1.), scaled<coord_t>(0.5), 0 };

    const Polygons *low = &volumes.getCollision(0, 10, true);
    REQUIRE(! low->empty());
    REQUIRE(! volumes.getCollision(0, 90, true).empty());
    CHECK(&volumes.getCollision(0, 10, true) == low);
}

// Branches landing on the lower plate get the bottom gap and then every bottom interface layer asked for. The contact
// search stops at the gap and interface height below each layer, so it must still reach the plate from the highest
// interface layer, and the layers above must not get an interface.
TEST_CASE("Tree support resting on the model gets every bottom interface layer above the gap", "[TreeSupport]")
{
    const int    interface_layers = 2;
    const double lower_top = 3., upper_bottom = 16.; // two_tier_mesh()
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "tree_slim", 30, 0, 0, {
        { "support_interface_top_layers",    interface_layers },
        { "support_interface_bottom_layers", interface_layers },
        { "support_bottom_z_distance",       0.2 },
    });

    int above_plate = 0, between_plates = 0;
    for (const SupportLayer *layer : print.objects().front()->support_layers()) {
        bool has_interface = false;
        for (const ExtrusionEntity *entity : layer->support_fills.flatten().entities)
            has_interface |= entity->role() == erSupportMaterialInterface;
        if (! has_interface)
            continue;
        if (layer->print_z > lower_top && layer->print_z < lower_top + 1.5)
            ++above_plate;
        else if (layer->print_z < upper_bottom - 1.5)
            ++between_plates;
    }
    CHECK(above_plate == interface_layers);
    CHECK(between_plates == 0);
}

// Each node under an overhang adds the whole overhang to its roof list, so the top interface is a solid sheet rather
// than the branch circles alone. Counting interface layers would not notice the sheet missing.
TEST_CASE("Tree support top interface covers the whole overhang", "[TreeSupport]")
{
    const double upper_bottom = 16.; // two_tier_mesh()
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "tree_slim", 30, 0, 0, {
        // The test print is centred on the origin, and tree support drops nodes off the bed.
        { "printable_area",               "-100x-100,100x-100,100x100,-100x100" },
        { "support_interface_top_layers", 2 },
        { "support_interface_spacing",    0 },
    });
    const PrintObject &object = *print.objects().front();

    // The underside of the upper plate, less the column and a margin for the xy distance kept around it.
    ExPolygons underside, column;
    for (const Layer *layer : object.layers())
        if (layer->print_z < upper_bottom)
            column = layer->lslices;
        else if (underside.empty())
            underside = layer->lslices;
    const ExPolygons overhang = diff_ex(underside, offset_ex(column, scaled<float>(2.)));
    REQUIRE(area(overhang) > 0);

    const SupportLayer *top_interface = nullptr;
    for (const SupportLayer *layer : object.support_layers())
        if (layer->print_z < upper_bottom)
            for (const ExtrusionEntity *entity : layer->support_fills.flatten().entities)
                if (entity->role() == erSupportMaterialInterface)
                    top_interface = layer;
    REQUIRE(top_interface != nullptr);

    Polygons covered;
    for (const ExtrusionEntity *entity : top_interface->support_fills.flatten().entities)
        if (entity->role() == erSupportMaterialInterface)
            entity->polygons_covered_by_width(covered, scaled<float>(0.05));
    const double uncovered = area(diff_ex(overhang, covered)) / area(overhang);
    INFO("uncovered fraction " << uncovered);
    CHECK(uncovered < 0.02);
}

// Both wings join the cluster of the slab's overhang on the same layer, and each must still get its own support.
TEST_CASE("Tree support reaches every overhang that joins a cluster on the same layer", "[TreeSupport][Regression]")
{
    const char *style = GENERATE("tree_hybrid", "organic");
    CAPTURE(style);
    Slic3r::Print print;
    slice_with_tree_support(slab_with_two_wings_mesh(), print, style, 30, 0, 0, {
        // The test print is centred on the origin, and tree support drops nodes off the bed.
        { "printable_area",             "-100x-100,100x-100,100x100,-100x100" },
        { "initial_layer_print_height", 0.2 },
        // Overhangs join a cluster within one line width, and the default of 0 never joins them.
        { "line_width",                 0.45 },
    });
    const PrintObject *object = print.objects().front();

    // The slab is 10 mm deep and centred between the wings, which reach 6 mm past it on each side.
    const BoundingBox top        = get_extents(object->layers().back()->lslices);
    const coord_t     wing_depth = (top.size().y() - scaled<coord_t>(10.)) / 2;
    REQUIRE(wing_depth > scaled<coord_t>(5.));
    // Points more than 1 mm past the slab's edge are under a wing, not under the slab's own overhang.
    const coord_t front_limit = top.min.y() + wing_depth - scaled<coord_t>(1.);
    const coord_t back_limit  = top.max.y() - wing_depth + scaled<coord_t>(1.);

    // The wings start at 5.2 mm, so their contact is in the support layers just below.
    size_t under_front = 0;
    size_t under_back  = 0;
    for (const SupportLayer *layer : object->support_layers()) {
        if (layer->print_z < 4. || layer->print_z > 5.2 + EPSILON)
            continue;
        Points points;
        layer->support_fills.collect_points(points);
        for (const Point &pt : points) {
            if (pt.y() < front_limit)
                ++under_front;
            else if (pt.y() > back_limit)
                ++under_back;
        }
    }
    // The wings mirror each other, so each gets a similar amount. Branches spreading from the slab
    // put a little under a wing even when the wing itself has no contact.
    CAPTURE(under_front, under_back);
    REQUIRE(under_back > 0);
    REQUIRE(2 * under_front > under_back);
    REQUIRE(2 * under_back > under_front);
}

// A cube tipped onto an edge has a steep underside, which overhangs each layer below by a narrow strip only.
TEST_CASE("Organic support reaches a steep underside when the XY distance is at most half the outer wall", "[TreeSupport][Regression]")
{
    // Half of the 0.42 mm outer wall is 0.21 mm: 0.2 is below it, 0.3 above it.
    const double xy_distance = GENERATE(0.2, 0.3);
    CAPTURE(xy_distance);
    TriangleMesh mesh = make_cube(20, 20, 20);
    mesh.rotate_y(float(35. * PI / 180.));
    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 60, 0, 0, {
        // The test print is centred on the origin, and tree support drops nodes off the bed.
        { "printable_area",             "-100x-100,100x-100,100x100,-100x100" },
        { "outer_wall_line_width",      0.42 },
        { "support_object_xy_distance", xy_distance },
    });
    CHECK(support_points(print).size() > 1000);
}

// Hybrid tree support grows its first layer by raft_first_layer_expansion after the support was clipped to
// the bed, so the grown footprint must be clipped again.
TEST_CASE("Hybrid tree support first layer expansion stays on the bed", "[TreeSupport][Regression]")
{
    const double bed_max_x = 56.;
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "printable_area",             "0x0,56x0,56x100,0x100" },
        { "enable_support",             1 },
        { "support_type",               "tree(auto)" },
        { "support_style",              "tree_hybrid" },
        { "raft_layers",                0 },
        { "raft_first_layer_expansion", 5 },
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
    });
    // A block with a ledge that overhangs to 2 mm from the bed's right edge, closer than the expansion.
    TriangleMesh block = make_cube(20, 40, 8);
    TriangleMesh ledge = make_cube(9.1, 40, 1.9);
    block.translate(25.f, 30.f, 0.f);
    // The ledge overlaps the block rather than touching it; a coplanar join slices ambiguously.
    ledge.translate(44.9f, 30.f, 6.f);
    block.merge(ledge);

    Slic3r::Print print;
    Slic3r::Model model;
    Slic3r::Test::init_print(std::vector<TriangleMesh>{ std::move(block) }, print, model, config, nullptr, false);
    print.process();

    const PrintObject *object = print.objects().front();
    REQUIRE(!object->support_layers().empty());
    Points first_layer;
    object->support_layers().front()->support_fills.collect_points(first_layer);
    REQUIRE(!first_layer.empty());
    const Point shift = object->instances().front().shift;
    double max_x = 0.;
    for (const Point &pt : first_layer)
        max_x = std::max(max_x, unscale<double>(pt.x() + shift.x()));
    // Without the expansion the support stops near the ledge's edge at 54 mm, so this shows the expansion ran.
    REQUIRE(max_x > 55.);
    CHECK(max_x <= bed_max_x);
}

// The narrow pocket fixture's walls in model coordinates (mesh shifted to 20, 20).
namespace {
constexpr double kPocketX0 = 34.5, kPocketX1 = 41.5; // 7 mm wide
constexpr double kPocketY0 = 29.0, kPocketY1 = 39.0; // 10 mm long
constexpr double kClearance = 0.2;
constexpr double kHalfLineWidth = 0.21; // support line width 0.42
} // namespace

TEST_CASE("Channel expansion options default off and stay out of the G-code config block", "[TreeSupport]")
{
    const DynamicPrintConfig defaults = DynamicPrintConfig::full_print_config();
    REQUIRE(defaults.has("tree_support_channel_expansion"));
    REQUIRE(defaults.has("tree_support_channel_expansion_max"));
    CHECK_FALSE(defaults.opt_bool("tree_support_channel_expansion"));
    CHECK_THAT(defaults.opt_float("tree_support_channel_expansion_max"), WithinAbs(2.0, 1e-9));

    const std::vector<std::string> &print_options = Preset::print_options();
    CHECK(std::find(print_options.begin(), print_options.end(), "tree_support_channel_expansion") != print_options.end());
    CHECK(std::find(print_options.begin(), print_options.end(), "tree_support_channel_expansion_max") != print_options.end());

    const TriangleMesh mesh = narrow_pocket_mesh();
    const std::string gcode_default = Slic3r::Test::slice({ mesh }, narrow_pocket_config(-1));
    const std::string gcode_off     = Slic3r::Test::slice({ mesh }, narrow_pocket_config(0));
    REQUIRE(!gcode_default.empty());
    CHECK(gcode_default.find("tree_support_channel_expansion") == std::string::npos);
    CHECK(gcode_off == gcode_default);

    const std::string gcode_on = Slic3r::Test::slice({ mesh }, narrow_pocket_config(1));
    CHECK(gcode_on.find("; tree_support_channel_expansion = 1") != std::string::npos);
    CHECK(gcode_on.find("; tree_support_channel_expansion_max = 2") != std::string::npos);
}

TEST_CASE("Channel expansion widens the trunk inside a narrow pocket", "[TreeSupport]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    Slic3r::Print off, on;
    slice_narrow_pocket(mesh, 0, off);
    slice_narrow_pocket(mesh, 1, on);

    const std::vector<SupportShape> off_shapes = support_shapes(off, 6., 14.);
    const std::vector<SupportShape> on_shapes  = support_shapes(on, 6., 14.);
    REQUIRE(off_shapes.size() > 20);
    REQUIRE(on_shapes.size() == off_shapes.size());

    std::vector<double> off_widths, on_widths, ratios;
    for (size_t i = 0; i < off_shapes.size(); ++i) {
        CAPTURE(off_shapes[i].print_z);
        CHECK_THAT(on_shapes[i].print_z, WithinAbs(off_shapes[i].print_z, 1e-6));
        off_widths.push_back(off_shapes[i].width_x);
        on_widths.push_back(on_shapes[i].width_x);
        ratios.push_back(on_shapes[i].area / off_shapes[i].area);
    }
    const double off_median = median(off_widths);
    const double on_median  = median(on_widths);
    CAPTURE(off_median, on_median);
    CHECK(off_median >= 4.3);
    CHECK(off_median <= 5.2);
    CHECK(on_median >= off_median + 0.4);
    CHECK(on_median <= 6.6);
    CHECK(median(ratios) >= 1.25);

    const double max_extra = 2.0; // tree_support_channel_expansion_max in narrow_pocket_config()
    for (size_t i = 0; i < off_shapes.size(); ++i) {
        const SupportShape &shape = on_shapes[i];
        CAPTURE(shape.print_z);
        // The extrusion center line keeps at least half a line width plus the XY clearance to a wall.
        CHECK(shape.min_x >= kPocketX0 + kClearance + kHalfLineWidth - 0.05);
        CHECK(shape.max_x <= kPocketX1 - kClearance - kHalfLineWidth + 0.05);
        CHECK(shape.min_y >= kPocketY0 + kClearance + kHalfLineWidth - 0.05);
        CHECK(shape.max_y <= kPocketY1 - kClearance - kHalfLineWidth + 0.05);
        // No new detached island: every component is solid support from the outer wall loop plus the
        // inner wall loop of the two-wall trunk, and each component stays within the expansion cap
        // of the baseline section.
        const ExPolygons on_components = union_ex(shape.covered);
        CHECK(on_components.size() <= 2);
        const ExPolygons near_baseline = offset_ex(off_shapes[i].covered, float(scale_(max_extra + 0.5)), jtRound, 1.0);
        for (const ExPolygon &component : on_components)
            CHECK(!intersection_ex(ExPolygons{ component }, near_baseline).empty());
    }
}

TEST_CASE("Expansion ramps in and obeys the per-layer slope limit", "[TreeSupport]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    Slic3r::Print off, on;
    slice_narrow_pocket(mesh, 0, off);
    slice_narrow_pocket(mesh, 1, on);

    // Cover the pocket floor ramp and the stable trunk; the branch splits near the ceiling and
    // those layers are covered by the contact test.
    const std::vector<SupportShape> off_shapes = support_shapes(off, 2., 14.85);
    const std::vector<SupportShape> on_shapes  = support_shapes(on, 2., 14.85);
    REQUIRE(off_shapes.size() > 50);
    REQUIRE(on_shapes.size() == off_shapes.size());
    const double step    = 0.2; // layer height at 45 degrees
    const double allowed = step + 0.05;
    for (size_t i = 1; i < on_shapes.size(); ++i) {
        const SupportShape &previous_on = on_shapes[i - 1];
        const SupportShape &current_on  = on_shapes[i];
        CAPTURE(previous_on.print_z, current_on.print_z);
        // No missing support layers: consecutive sections are one layer height apart.
        CHECK_THAT(current_on.print_z - previous_on.print_z, WithinAbs(0.2, 1e-6));
        // The section ramps in from the floor: it grows every layer by at most one step per side
        // (2 * 0.2 mm) and never shrinks.
        CHECK(current_on.width_x - previous_on.width_x <= 2. * step + 0.05);
        CHECK(current_on.width_x >= previous_on.width_x - 0.02);
        if (current_on.print_z < 4.35 || current_on.print_z > 14.85)
            continue;
        // In the stable trunk, added support (everything beyond the baseline section) stays within
        // one slope step of the previous layer's support. The baseline's own profile changes are
        // allowed for.
        const ExPolygons allowed_region = union_ex(union_ex(off_shapes[i].covered),
            offset_ex(previous_on.covered, float(scale_(allowed)), jtRound, 1.0));
        const ExPolygons outside        = diff_ex(current_on.covered, allowed_region);
        CHECK_THAT(area(outside) / test_scaled_mm2(), WithinAbs(0., 0.1));
    }
    // The ramp actually happened: the first section is at baseline width and the trunk reached the
    // expanded width a few layers above the pocket floor.
    CHECK_THAT(on_shapes.front().width_x, WithinAbs(off_shapes.front().width_x, 0.2));
    CHECK(on_shapes.front().width_x < 6.0);
    CHECK(on_shapes.back().width_x >= off_shapes.back().width_x + 0.4);
}

TEST_CASE("Top and bottom contacts are unchanged by channel expansion", "[TreeSupport]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    Slic3r::Print off, on;
    slice_narrow_pocket(mesh, 0, off);
    slice_narrow_pocket(mesh, 1, on);

    const std::vector<std::pair<double, Points>> off_layers = interface_points_by_layer(off);
    const std::vector<std::pair<double, Points>> on_layers  = interface_points_by_layer(on);
    REQUIRE(!off_layers.empty());
    REQUIRE(on_layers.size() == off_layers.size());
    for (size_t i = 0; i < off_layers.size(); ++i) {
        CAPTURE(off_layers[i].first);
        CHECK_THAT(on_layers[i].first, WithinAbs(off_layers[i].first, 1e-6));
        REQUIRE(on_layers[i].second.size() == off_layers[i].second.size());
        CHECK(first_difference(off_layers[i].second, on_layers[i].second) == off_layers[i].second.size());
    }
}

TEST_CASE("Channel expansion keeps organic tree walls and bounded material growth", "[TreeSupport]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    Slic3r::Print off, on;
    slice_narrow_pocket(mesh, 0, off);
    slice_narrow_pocket(mesh, 1, on);

    auto roles = [](const Slic3r::Print &print) {
        std::vector<int> result;
        for (const SupportLayer *layer : print.objects().front()->support_layers()) {
            const ExtrusionEntityCollection flat = layer->support_fills.flatten();
            for (const ExtrusionEntity *entity : flat.entities) {
                const int role = int(entity->role());
                if (std::find(result.begin(), result.end(), role) == result.end())
                    result.push_back(role);
            }
        }
        std::sort(result.begin(), result.end());
        return result;
    };
    const std::vector<int> off_roles = roles(off);
    const std::vector<int> on_roles  = roles(on);
    CHECK(on_roles == off_roles);
    // Organic support only emits support material walls and interface/contact paths, never infill.
    CHECK(std::find(off_roles.begin(), off_roles.end(), int(ExtrusionRole::erSupportMaterial)) != off_roles.end());
    for (const int role : on_roles)
        CHECK((role == int(ExtrusionRole::erSupportMaterial) || role == int(ExtrusionRole::erSupportMaterialInterface)));

    const double off_length = support_extrusion_length(off);
    const double on_length  = support_extrusion_length(on);
    CAPTURE(off_length, on_length);
    REQUIRE(off_length > 0.);
    // The trunk fills the 6.6 mm wide, 10 mm long free pocket up to the 2 mm cap on each side, so
    // both wall loops get roughly twice as long; a detached or runaway fill would exceed that.
    CHECK(on_length >= off_length * 1.2);
    CHECK(on_length <= off_length * 2.5);
}

TEST_CASE("Changing either channel expansion option invalidates the support step", "[TreeSupport][Regression]")
{
    const std::string key = GENERATE("tree_support_channel_expansion", "tree_support_channel_expansion_max");
    CAPTURE(key);
    // init_print turns gcode_comments on in its own copy, so the re-applied config matches it there.
    DynamicPrintConfig config = narrow_pocket_config(0);
    config.set_deserialize_strict("gcode_comments", "1");
    Slic3r::Print print;
    Slic3r::Model model;
    Slic3r::Test::init_print(std::vector<TriangleMesh>{ narrow_pocket_mesh() }, print, model, config);
    print.process();
    REQUIRE(print.objects().front()->is_step_done(posSupportMaterial));

    // Applying the unchanged config keeps the finished support step.
    print.apply(model, config);
    CHECK(print.objects().front()->is_step_done(posSupportMaterial));

    // Moving either option away from its current value reruns the support step.
    if (key == "tree_support_channel_expansion")
        config.set_deserialize_strict(key, "1");
    else
        config.set_deserialize_strict(key, "1.5");
    print.apply(model, config);
    CHECK_FALSE(print.objects().front()->is_step_done(posSupportMaterial));
}

TEST_CASE("A zero channel expansion cap leaves support unchanged while the config block still records both options", "[TreeSupport][Regression]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    Slic3r::Print off, capped;
    slice_narrow_pocket(mesh, 0, off);
    // The switch is on, but a per-side cap of 0 leaves no room to grow.
    slice_narrow_pocket(mesh, 1, capped, 0.0);

    const Points off_points    = support_points(off);
    const Points capped_points = support_points(capped);
    REQUIRE(off_points.size() > 1000);
    REQUIRE(capped_points.size() == off_points.size());
    CHECK(first_difference(off_points, capped_points) == off_points.size());
    CHECK_THAT(support_extrusion_length(capped), WithinAbs(support_extrusion_length(off), 1e-6));

    const std::string gcode = Slic3r::Test::gcode(capped);
    CHECK(gcode.find("; tree_support_channel_expansion = 1") != std::string::npos);
    CHECK(gcode.find("; tree_support_channel_expansion_max = 0") != std::string::npos);
}

TEST_CASE("Channel expansion keeps every interface layer identical and every layer within one slope step", "[TreeSupport][Regression]")
{
    const TriangleMesh mesh = narrow_pocket_mesh();
    // Cover both the top contact roof band and the bottom contact band above the gap.
    DynamicPrintConfig off_config = narrow_pocket_config(0);
    DynamicPrintConfig on_config  = narrow_pocket_config(1);
    off_config.set_deserialize_strict("support_interface_bottom_layers", "2");
    on_config.set_deserialize_strict("support_interface_bottom_layers", "2");
    Slic3r::Print off, on;
    slice_with_config(mesh, off_config, off);
    slice_with_config(mesh, on_config, on);

    // Every Support interface extrusion length is identical layer by layer, on both the top and
    // the bottom contact side.
    const std::vector<std::pair<double, double>> off_interfaces = interface_length_by_layer(off);
    const std::vector<std::pair<double, double>> on_interfaces  = interface_length_by_layer(on);
    REQUIRE(off_interfaces.size() >= 5);
    REQUIRE(on_interfaces.size() == off_interfaces.size());
    for (size_t i = 0; i < off_interfaces.size(); ++i) {
        CAPTURE(off_interfaces[i].first);
        CHECK_THAT(on_interfaces[i].first, WithinAbs(off_interfaces[i].first, 1e-6));
        CHECK(std::abs(on_interfaces[i].second - off_interfaces[i].second) <=
              1e-6 * std::max(1., std::abs(off_interfaces[i].second)));
    }

    // All support layers of the pocket, through the roof band at its ceiling.
    const std::vector<SupportShape> off_shapes = support_shapes(off, 0., 100.);
    const std::vector<SupportShape> on_shapes  = support_shapes(on, 0., 100.);
    REQUIRE(off_shapes.size() > 90);
    REQUIRE(on_shapes.size() == off_shapes.size());
    for (size_t i = 0; i < on_shapes.size(); ++i) {
        CAPTURE(on_shapes[i].print_z);
        CHECK_THAT(off_shapes[i].print_z, WithinAbs(on_shapes[i].print_z, 1e-6));
    }

    // Every layer's full geometry stays within one 45 degree slip step of the previous layer's
    // printed support, on top of the baseline section of the current layer. Covers all layers
    // including the roof band and the pocket floor ramp.
    const double step    = 0.2;
    const double allowed = step + 0.05;
    for (size_t i = 1; i < on_shapes.size(); ++i) {
        CAPTURE(on_shapes[i - 1].print_z, on_shapes[i].print_z);
        CHECK_THAT(on_shapes[i].print_z - on_shapes[i - 1].print_z, WithinAbs(step, 1e-6));
        const ExPolygons allowed_region = union_ex(union_ex(off_shapes[i].covered),
            offset_ex(on_shapes[i - 1].covered, float(scale_(allowed)), jtRound, 1.0));
        const ExPolygons outside        = diff_ex(on_shapes[i].covered, allowed_region);
        CHECK_THAT(area(outside) / test_scaled_mm2(), WithinAbs(0., 0.1));
    }

    // The trunk still widened; only the interface regions were held back.
    const std::vector<SupportShape> off_trunk = support_shapes(off, 6., 14.);
    const std::vector<SupportShape> on_trunk  = support_shapes(on, 6., 14.);
    REQUIRE(on_trunk.size() == off_trunk.size());
    std::vector<double> ratios;
    for (size_t i = 0; i < off_trunk.size(); ++i)
        ratios.push_back(on_trunk[i].area / off_trunk[i].area);
    CHECK(median(ratios) >= 1.25);
}

TEST_CASE("A mid-height roof band does not freeze another branch crossing that height", "[TreeSupport][Regression]")
{
    const TriangleMesh mesh = staggered_pockets_mesh();
    DynamicPrintConfig off_config = narrow_pocket_config(0);
    DynamicPrintConfig on_config  = narrow_pocket_config(1);
    off_config.set_deserialize_strict("support_interface_bottom_layers", "2");
    on_config.set_deserialize_strict("support_interface_bottom_layers", "2");
    Slic3r::Print off, on;
    slice_with_config(mesh, off_config, off);
    slice_with_config(mesh, on_config, on);

    const std::vector<std::pair<double, double>> off_interfaces = interface_length_by_layer(off);
    const std::vector<std::pair<double, double>> on_interfaces  = interface_length_by_layer(on);
    REQUIRE(!off_interfaces.empty());
    REQUIRE(on_interfaces.size() == off_interfaces.size());
    for (size_t i = 0; i < off_interfaces.size(); ++i) {
        CAPTURE(off_interfaces[i].first);
        CHECK_THAT(on_interfaces[i].first, WithinAbs(off_interfaces[i].first, 1e-6));
        CHECK(std::abs(on_interfaces[i].second - off_interfaces[i].second) <=
              1e-6 * std::max(1., std::abs(off_interfaces[i].second)));
    }

    // Left pocket branch only: the right pocket's roof band sits at mid height (z 11.4..11.8)
    // while the left branch continues up to its own ceiling at z=22.
    const double split_x = 52.5; // between the two pocket bodies in model coordinates
    auto left_branch = [split_x](const Slic3r::Print &print, double z_lo, double z_hi) {
        const Polygon clip_box = scaled_rect(0., 0., split_x, 100.);
        std::vector<SupportShape> shapes;
        for (SupportShape &shape : support_shapes(print, z_lo, z_hi)) {
            const Polygons clipped = intersection(shape.covered, Polygons{ clip_box });
            if (clipped.empty())
                continue;
            const BoundingBox box = get_extents(clipped);
            shape.width_x = unscale<double>(box.max.x() - box.min.x());
            shape.covered = clipped;
            shapes.push_back(std::move(shape));
        }
        return shapes;
    };
    const std::vector<SupportShape> off_left = left_branch(off, 10., 14.);
    const std::vector<SupportShape> on_left  = left_branch(on, 10., 14.);
    REQUIRE(off_left.size() > 12);
    REQUIRE(on_left.size() == off_left.size());

    const double allowed = 0.2 + 0.05;
    for (size_t i = 0; i < on_left.size(); ++i) {
        CAPTURE(on_left[i].print_z);
        CHECK_THAT(on_left[i].print_z, WithinAbs(off_left[i].print_z, 1e-6));
        // The crossing branch stays widened through the other pocket's roof band, including the
        // band layers themselves, instead of dropping back to the baseline section.
        CHECK(on_left[i].width_x >= off_left[i].width_x + 0.4);
        if (i > 0) {
            CAPTURE(on_left[i - 1].print_z);
            CHECK(on_left[i].width_x >= on_left[i - 1].width_x - 0.02);
            const ExPolygons allowed_region = union_ex(union_ex(off_left[i].covered),
                offset_ex(on_left[i - 1].covered, float(scale_(allowed)), jtRound, 1.0));
            const ExPolygons outside        = diff_ex(on_left[i].covered, allowed_region);
            CHECK_THAT(area(outside) / test_scaled_mm2(), WithinAbs(0., 0.1));
        }
    }
    // Confirm the window really covers the right pocket's roof interface layers.
    bool saw_mid_roof = false;
    for (const auto &interface_layer : off_interfaces)
        if (interface_layer.first > 11. && interface_layer.first < 12.5)
            saw_mid_roof = true;
    CHECK(saw_mid_roof);
}
