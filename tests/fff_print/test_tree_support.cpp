#include <catch2/catch_all.hpp>

#include <algorithm>
#include <initializer_list>
#include <utility>
#include <vector>
#include <limits>
#include "libslic3r/Config.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include <cstddef>
#include <cstdlib>
#include <cstdint>
#include "libslic3r/libslic3r.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "libslic3r/BuildVolume.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"

#include "test_helpers.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Support/TreeSupport3D.hpp"
#include "libslic3r/Support/TreeSupportContact.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Support/TreeSupportCommon.hpp"
#include "libslic3r/Support/OrganicSupportOutputLayer.hpp"
#include "libslic3r/Support/OrganicSupportSlab.hpp"
#include "libslic3r/Support/SupportParameters.hpp"
#include "libslic3r/Support/SupportLayer.hpp"
#include "libslic3r/Support/SupportCommon.hpp"

#include <algorithm>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <utility>
#include <math.h>
#include <optional>
#include <set>
#include <stdio.h>
#include <string>
#include <string_view>
#include <sstream>
#include <vector>
#ifdef _WIN32
    #include <io.h>
#else
    #include <unistd.h>
#endif
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/Support/TreeModelVolumes.hpp"

using namespace Slic3r::Test;
using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {

// The upper plate overhangs both the lower plate and open air, so branches land on the model and on
// the bed in the same slice. `upper_bottom_z` is the plate's underside: 16.0 lands on a 0.2 mm layer
// boundary, so it is also the bottom of the layer that owns the overhang; any other value sits inside
// that layer's slab and only its slice, not its bottom, reaches it.
TriangleMesh two_tier_mesh(float upper_bottom_z = 16.f)
{
    TriangleMesh lower  = make_cube(30, 30, 3);
    TriangleMesh column = make_cube(8, 8, 15);
    TriangleMesh upper  = make_cube(50, 50, 3);
    // Each part overlaps the one below rather than resting on it; a coplanar join slices ambiguously.
    column.translate(11.f, 11.f, 2.f);
    upper.translate(-10.f, -10.f, upper_bottom_z);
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

// two_tier_mesh() plus a wider plate at 24 mm. Its support tree runs from its own contact layer down to
// the bed, so a support layer exists at the object grid layers under the 16 mm plate - including the grid
// top directly above that plate's contact layer, which is the layer the exact contact would be grouped with.
TriangleMesh two_tier_mesh_with_support_above(float upper_bottom_z = 16.f)
{
    TriangleMesh mesh = two_tier_mesh(upper_bottom_z);
    TriangleMesh wide = make_cube(70, 70, 3);
    wide.translate(-20.f, -20.f, 24.f);
    mesh.merge(wide);
    return mesh;
}

// Two free-standing tables `offset` apart in X, built the same way: an 8 mm column under a 30 mm plate that
// overhangs it by 11 mm on every side, with both plate undersides at z = 16. The two overhang roofs are
// therefore planned over the same slab and at the same gap Z, which is the geometry in which two top-local
// stacks end up in one merged output layer - the case the post-trim account has to settle per stack.
TriangleMesh two_table_mesh(float offset = 60.f)
{
    TriangleMesh mesh;
    for (const float x : { 10.f, 10.f + offset }) {
        TriangleMesh column = make_cube(8, 8, 17);
        column.translate(x + 11.f, 11.f, 0.f);
        TriangleMesh plate = make_cube(30, 30, 3);
        plate.translate(x, 0.f, 16.f);
        mesh.merge(column);
        mesh.merge(plate);
    }
    return mesh;
}

// A 36 x 36 frame with a 16 x 16 hole, 0.1 mm thick at z = 1.0, closed by a plate at z = 1.1 that has the
// frame's own footprint, so the plate's only overhang is the hole. A column carries the frame from the bed.
// With a layer stack that prints 0.2 mm layers up to z = 1.0 and 0.1 mm above it, the frame's underside is
// the bottom of one layer and the plate's underside the bottom of the next: both overhangs end their gap
// above the SAME contact layer, 0.06 mm and 0.16 mm above it. That is the one shape in which two additive
// stacks stand on one contact layer at two different print_z with overlapping roofs - the frame's roof
// covers the ring, the plate's roof reaches over it around the hole.
TriangleMesh ring_shelf_mesh()
{
    TriangleMesh mesh;
    // Four bars, overlapping at the corners instead of meeting on a face, reaching 0.05 mm into the plate
    // above so the two solids never join on a coplanar face.
    const float bars[4][4] = { { -18.f, -18.f, 10.f, 36.f }, { 8.f, -18.f, 10.f, 36.f },
                               { -18.f, -18.f, 36.f, 10.f }, { -18.f, 8.f, 36.f, 10.f } };
    for (const auto &bar : bars) {
        TriangleMesh piece = make_cube(bar[2], bar[3], 0.15f);
        piece.translate(bar[0], bar[1], 1.f);
        mesh.merge(piece);
    }
    TriangleMesh plate = make_cube(36, 36, 3);
    plate.translate(-18.f, -18.f, 1.1f);
    mesh.merge(plate);
    TriangleMesh column = make_cube(8, 8, 1.05f);
    column.translate(-17.f, -4.f, 0.f);
    mesh.merge(column);
    return mesh;
}

// What the exact-gap contract says the printed support under the overhang ends at. `layer_bottom` is the
// bottom of the object layer that carries the overhang (`print_z - height`): where that layer's material
// starts, and therefore the plane `support_top_z_distance` is measured from. `grid_top` is the top of the
// highest object layer that keeps the requested gap - the contact layer. When the requested Z lies above
// that layer by at least the profile's minimum layer height, one thin contact layer finishes at that Z
// (`top == target` up to the micron floor below, `exact`); otherwise the request cannot be printed on
// this profile and the support really ends on the whole layer (`top == grid_top`), i.e. the air gap is
// wider than asked.
//
// `target` is the raw millimetre the gap asks for, but the thin layer is not created at the raw double:
// plan_top_local_layers() floors it to the micron the slicer's Z axis resolves
// (`std::floor(contact_top_z * 1e6) / 1e6`, TreeSupport3D.cpp). `top` is that floored Z, so it can sit up
// to one micron below `target` and the printed air gap is that much wider - never narrower. On the
// uniform 0.2 mm stack the layer bottom is `print_z - height` of accumulated doubles, e.g.
// 15.999999999999975, so a requested 0.1 gives a raw target a few 1e-14 below 15.9 and the micron floor
// lands on 15.899999. Reflecting that floor is what makes the Z checks here 1e-9 tight again.
struct ContactExpectation
{
    double grid_top { 0. };  // top of the object layer that carries the contact
    double target   { 0. };  // layer_bottom - gap, the raw requested Z
    double top      { 0. };  // Z the printed support really ends at
    bool   exact    { false };
    // True when the gap is exact only because the contact layer's slab (or the band's source slabs) is
    // replaced: the stack stands lower (`stack_bottom`) and prints that material plus the material it adds.
    bool   replacement { false };
    double stack_bottom { 0. };
    size_t stack_layers { 0 };  // how many support layers the replacement stack is split into
    // A graded top-interface band (band_layers > 0): `band_layers` consecutive off-grid layers spanning
    // [band_bottom, top], with heights bottom-up in `band_heights` and print_z in `band_print_zs`.
    size_t              band_layers { 0 };
    double              band_bottom { 0. };
    std::vector<double> band_heights;
    std::vector<double> band_print_zs;

    // Index of the planned band layer printed at `print_z`, or -1 when none is planned there.
    int band_layer_index(const double print_z) const
    {
        for (size_t i = 0; i < band_print_zs.size(); ++ i)
            if (std::abs(band_print_zs[i] - print_z) < 1e-6)
                return int(i);
        return -1;
    }

    // Height of the top finishing layer: the last band layer, or the single exact contact.
    double top_height() const { return band_layers > 0 ? band_heights.back() : top - grid_top; }
};

double floor_to_micron(const double z) { return std::floor(z * 1e6) / 1e6; }

// Plans the graded top-interface band of `band_slabs` source slabs below the contact layer the same way
// plan_top_interface_band() does (A2 arithmetic, step cap, micron-floored internal boundaries, top equal
// to the floored request) and states the expected heights from the design. Returns false when the planner
// would refuse the band and fall back to the single-layer chain. Does not read the planner's result.
bool expect_graded_band(const PrintObject &po, const int contact_index, const double target,
                        const size_t band_slabs, ContactExpectation &expected)
{
    const auto layers = po.layers();
    if (contact_index < int(band_slabs) || contact_index + 1 >= int(layers.size()))
        return false;
    const double band_top = floor_to_micron(target);
    if (band_top <= layers[size_t(contact_index)]->print_z + EPSILON)
        return false;
    if (band_top + EPSILON >= layers[size_t(contact_index + 1)]->print_z)
        return false;
    const double band_bottom = layers[size_t(contact_index) - band_slabs]->print_z;
    const double depth       = band_top - band_bottom;
    const double mean        = depth / double(band_slabs);
    const double min_h       = po.slicing_parameters().min_layer_height;
    const double max_h       = po.slicing_parameters().max_suport_layer_height;
    if (depth < double(band_slabs) * min_h - EPSILON)
        return false;
    if (max_h > EPSILON && depth > double(band_slabs) * max_h + EPSILON)
        return false;

    std::vector<double> ideal(band_slabs, mean);
    double              step = 0.;
    if (band_slabs > 1 && max_h > EPSILON) {
        const double s_max = std::max(0., (2. * std::min(max_h - mean, mean - min_h) -
                                         TreeSupport3D::kGradedGuard) / double(band_slabs - 1));
        step = std::min(s_max, TreeSupport3D::kGradedStepCap);
        if (step < TreeSupport3D::kGradedGuard)
            step = 0.;
        if (step > 0.)
            for (size_t i = 0; i < band_slabs; ++ i)
                ideal[i] = mean + step * (double(band_slabs - 1) / 2. - double(i));
    }

    std::vector<double> boundaries(band_slabs + 1);
    boundaries[0] = band_bottom;
    double accumulated = 0.;
    for (size_t i = 1; i < band_slabs; ++ i) {
        accumulated += ideal[i - 1];
        boundaries[i] = floor_to_micron(band_bottom + accumulated);
    }
    boundaries[band_slabs] = band_top;

    std::vector<double> heights(band_slabs);
    for (size_t i = 1; i <= band_slabs; ++ i) {
        const double height = boundaries[i] - boundaries[i - 1];
        if (height <= EPSILON || height < min_h - EPSILON)
            return false;
        if (max_h > EPSILON && height > max_h + EPSILON)
            return false;
        if (i < band_slabs)
            for (const Layer *layer : layers)
                if (std::abs(boundaries[i] - layer->print_z) <= EPSILON)
                    return false;
        if (i > 1 && height > heights[i - 2] + TreeSupport3D::kGradedGuard)
            return false;
        heights[i - 1] = height;
    }

    expected.band_layers  = band_slabs;
    expected.band_bottom  = band_bottom;
    expected.band_heights = std::move(heights);
    expected.band_print_zs.assign(boundaries.begin() + 1, boundaries.end());
    expected.top          = band_top;
    expected.exact        = true;
    expected.replacement  = true;
    expected.stack_bottom = band_bottom;
    expected.stack_layers = band_slabs;
    return true;
}

// `band_slabs` is the configured number of top interface layers (0 or 1 keeps the old single-layer
// expectation): with two or more, a graded band replaces the whole top-interface slab chain first and the
// single-layer chain is only the fallback.
ContactExpectation expected_contact(const PrintObject &po, const double layer_bottom, const double gap,
                                    const size_t band_slabs = 0)
{
    ContactExpectation expected;
    expected.target = layer_bottom - gap;
    const auto layers = po.layers();
    int        contact_index = -1;
    for (int i = 0; i < int(layers.size()); ++ i)
        if (layers[size_t(i)]->print_z <= expected.target + TreeSupport3D::TreeSupportLayerGrid::z_roundoff)
            contact_index = i;
    if (contact_index >= 0)
        expected.grid_top = layers[size_t(contact_index)]->print_z;
    const double remainder = expected.target - expected.grid_top;
    if (remainder <= EPSILON) {
        expected.top = expected.grid_top; // the request already lands on a grid top: no output layer
        return expected;
    }
    if (band_slabs >= 2 && contact_index >= 0)
        if (expect_graded_band(po, contact_index, expected.target, band_slabs, expected))
            return expected;

    // The same test the planner applies: a layer thinner than the profile's minimum layer
    // height is refused, and with it the exact gap.
    expected.exact = remainder > EPSILON &&
        remainder + EPSILON >= po.slicing_parameters().min_layer_height;
    // Only the thin exact layer is floored to the micron; a whole object layer keeps its own print_z.
    expected.top = expected.exact ? std::floor(expected.target * 1e6) / 1e6 : expected.grid_top;
    expected.stack_bottom = expected.grid_top;
    if (expected.exact)
        return expected;

    // The remainder is below the minimum, so it cannot finish the gap on top of the contact layer. It can
    // still be printed exactly by replacing that layer's slab: the stack starts on the grid top below and
    // prints a whole object layer plus the remainder, split into layers this profile accepts. Stated from the
    // design (the split rule and the bounds), not read back from the planner.
    double below = 0.;
    for (const Layer *layer : po.layers())
        if (layer->print_z < expected.grid_top - 1e-9 && layer->print_z > below)
            below = layer->print_z;
    const double slab  = expected.target - below;
    const double min_h = po.slicing_parameters().min_layer_height;
    const double max_h = po.slicing_parameters().max_suport_layer_height;
    const size_t n_min = max_h > EPSILON ?
        std::max<size_t>(1, size_t(std::ceil((slab - EPSILON) / max_h))) : 1;
    const size_t n_max = min_h > EPSILON ? size_t(std::floor((slab + EPSILON) / min_h)) : n_min;
    bool         on_grid_top = false;
    if (n_min <= n_max) {
        const double step = slab / double(n_min);
        for (size_t i = 1; i < n_min; ++ i)
            if (std::abs(std::floor((below + step * double(i)) * 1e6) / 1e6 - expected.grid_top) <= EPSILON)
                on_grid_top = true;
    }
    if (n_min <= n_max && ! on_grid_top) {
        expected.exact        = true;
        expected.replacement  = true;
        expected.stack_bottom = below;
        expected.stack_layers = n_min;
        expected.top          = std::floor(expected.target * 1e6) / 1e6;
    }
    return expected;
}

// The printed air gap between the object layer's bottom and the exact contact's top. The contact Z is
// floored to the micron (see expected_contact()), so the gap may be up to one micron wider than the
// request and never narrower. The 1e-9 on either side absorbs double round-off only; 1e-6 is the same
// 1e-3 mm resolution the G-code Z and micron_rounded() use, not a tolerance for the geometry.
void check_exact_gap(const double printed_gap, const double requested_gap)
{
    CHECK(printed_gap >= requested_gap - 1e-9);
    CHECK(printed_gap - requested_gap < 1e-6 + 1e-9);
}

// The object layer printed at `print_z`, or nullptr when no object layer is there.
const Layer *object_layer_at(const PrintObject &po, const double print_z)
{
    for (const Layer *layer : po.layers())
        if (std::abs(layer->print_z - print_z) < 1e-9)
            return layer;
    return nullptr;
}

// The object layer directly above `print_z`, or nullptr at the top of the stack.
const Layer *object_layer_above(const PrintObject &po, const double print_z)
{
    const Layer *above = nullptr;
    for (const Layer *layer : po.layers())
        if (layer->print_z > print_z + 1e-9 && (above == nullptr || layer->print_z < above->print_z))
            above = layer;
    return above;
}

// The bottom of the object layer that carries the upper plate - the Z the layer's material really starts
// at, and the plane the air gap of its overhang is measured from. Derived from the sliced stack instead of
// assumed: the first layer whose slice is the plate footprint (the column alone is far smaller) begins
// there. This is `print_z - height`, not the mesh face: the slicer prints the whole layer slab, so a face
// anywhere inside that slab does not move where the material starts.
double plate_underside_z(const PrintObject &po)
{
    for (const Layer *layer : po.layers()) {
        const Polygons polygons = to_polygons(layer->lslices);
        if (! polygons.empty() && area(polygons) * SCALING_FACTOR * SCALING_FACTOR > 1000.)
            return layer->print_z - layer->height;
    }
    return 0.;
}

// Bottom of the object layer that owns a down facing face: the first layer whose slice plane lies above
// the face, because that is the layer whose slice first sees material under it. `slice_z` is in the frame
// the mesh was sliced in (it does not carry the raft or belt offset `print_z` gets), so a face measured by
// face_above() can be compared with it directly; the returned bottom is `print_z - height`, i.e. the same
// frame as a support layer's print_z. That boundary - not the face - is where the layer's printed material
// starts, the plane `support_top_z_distance` is measured from. A face may sit up to half a layer height
// below it (the area of a layer spans `[slice_z - h/2, slice_z + h/2]`), which is why per-point checks
// against this bottom are the contract and per-point checks against the face are not.
//
// The strict `slice_z > face + 1e-9` makes this an off-slice-plane oracle: a face lying exactly on a slice
// plane is attributed to the next layer up, so its bottom comes out up to one layer high. Every face these
// tests sample sits strictly between planes; a caller that samples on a slice plane has to follow the
// slicer's own boundary ownership instead of this helper.
std::optional<double> owning_layer_bottom(const PrintObject &po, const double face_z)
{
    const Layer *owning = nullptr;
    for (const Layer *layer : po.layers())
        if (layer->slice_z > face_z + 1e-9 && (owning == nullptr || layer->slice_z < owning->slice_z))
            owning = layer;
    if (owning == nullptr)
        return std::nullopt;
    return owning->print_z - owning->height;
}

// `extra` is applied last, so a caller can add or override any key. `arrange` false keeps the mesh where it
// was built, which a fixture whose parts must both stay on the bed needs (the arranger centres the print on
// the origin, and half of it would then lie outside the printable area).
void slice_with_tree_support(const TriangleMesh &mesh, Slic3r::Print &print, const char *style,
                             int threshold_angle = 30, int build_plate_only = 0, int raft_layers = 0,
                             std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> extra = {},
                             const bool arrange = true)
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
    Slic3r::Model model;
    Slic3r::Test::init_print(std::vector<TriangleMesh>{ mesh }, print, model, config, nullptr, arrange);
    print.process();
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

// The organic generator reports a branch it could not keep connected by printing to stdout, and the
// geometry it returns is unchanged when that happens - so a test that only looks at Zs and heights stays
// green while branches are missing. Redirect stdout for the duration of a call and assert on the text
// afterwards instead of trusting the exit code.
class ScopedStdoutCapture
{
public:
    ScopedStdoutCapture() :
        m_file(std::tmpfile())
    {
        if (m_file == nullptr)
            FAIL("could not open a temporary file to capture the support diagnostics");
        std::fflush(stdout);
        m_saved = fd_dup(file_fd(stdout));
        fd_dup2(file_fd(m_file), file_fd(stdout));
    }
    ~ScopedStdoutCapture() { finish(); }
    ScopedStdoutCapture(const ScopedStdoutCapture &) = delete;
    ScopedStdoutCapture &operator=(const ScopedStdoutCapture &) = delete;

    // Ends the capture and returns everything printed to stdout in between.
    std::string finish()
    {
        if (m_file == nullptr)
            return {};
        std::fflush(stdout);
        fd_dup2(m_saved, file_fd(stdout));
        fd_close(m_saved);
        std::rewind(m_file);
        std::string text;
        char        buffer[4096];
        for (size_t read; (read = std::fread(buffer, 1, sizeof(buffer), m_file)) > 0;)
            text.append(buffer, read);
        std::fclose(m_file);
        m_file = nullptr;
        return text;
    }

private:
#ifdef _WIN32
    static int  file_fd(std::FILE *file) { return _fileno(file); }
    static int  fd_dup(int fd) { return _dup(fd); }
    static int  fd_dup2(int from, int to) { return _dup2(from, to); }
    static void fd_close(int fd) { _close(fd); }
#else
    static int  file_fd(std::FILE *file) { return fileno(file); }
    static int  fd_dup(int fd) { return dup(fd); }
    static int  fd_dup2(int from, int to) { return dup2(from, to); }
    static void fd_close(int fd) { close(fd); }
#endif

    std::FILE *m_file  { nullptr };
    int        m_saved { -1 };
};

size_t occurrences(const std::string &text, const std::string &needle)
{
    size_t count = 0;
    for (size_t pos = text.find(needle); pos != std::string::npos; pos = text.find(needle, pos + needle.size()))
        ++ count;
    return count;
}

// Support diagnostics are printed by tree_supports_show_error() as "Error: <message>, critical: <0|1>".
// Counting the records rather than a list of messages catches a critical one the test does not know the
// wording of; every critical diagnostic of the generator goes through that one function.
size_t diagnostic_count(const std::string &text) { return occurrences(text, "Error: "); }

// The top-local report goes through tree_supports_show_warning(), which prints a stable "Warning: <message>"
// line to stdout so a test can assert a warning through ScopedStdoutCapture. The prefix keeps it out of
// diagnostic_count(), which only counts tree_supports_show_error()'s "Error: " records.
size_t warning_count(const std::string &text) { return occurrences(text, "Warning: "); }

size_t critical_diagnostic_count(const std::string &text) { return occurrences(text, ", critical: 1"); }

// The grid entry whose top is `print_z`, or null when that Z is not a layer of the grid.
const Slic3r::TreeSupport3D::TreeSupportLayerGrid::Entry *grid_entry_at(
    const Slic3r::TreeSupport3D::TreeSupportLayerGrid &grid, double print_z)
{
    for (const Slic3r::TreeSupport3D::TreeSupportLayerGrid::Entry &entry : grid.entries)
        if (std::abs(entry.print_z - print_z) < 1e-9)
            return &entry;
    return nullptr;
}

// The layer counts of two prints have to match: a raft or a thicker first layer is not a variable layer
// height, so it may not move a single one of them.
void check_counts_unchanged(const Slic3r::TreeSupport3D::TreeSupportSettings &config,
                            const Slic3r::TreeSupport3D::TreeSupportSettings &reference)
{
    INFO("tip_layers " << config.tip_layers << " vs " << reference.tip_layers);
    CHECK(config.tip_layers == reference.tip_layers);
    INFO("support_bottom_layers " << config.support_bottom_layers << " vs " << reference.support_bottom_layers);
    CHECK(config.support_bottom_layers == reference.support_bottom_layers);
    INFO("min_dtt_to_model " << config.min_dtt_to_model << " vs " << reference.min_dtt_to_model);
    CHECK(config.min_dtt_to_model == reference.min_dtt_to_model);
    INFO("increase_radius_until_layer " << config.increase_radius_until_layer << " vs " << reference.increase_radius_until_layer);
    CHECK(config.increase_radius_until_layer == reference.increase_radius_until_layer);
    INFO("layer_start_bp_radius " << config.layer_start_bp_radius << " vs " << reference.layer_start_bp_radius);
    CHECK(config.layer_start_bp_radius == reference.layer_start_bp_radius);
}

// A prism with a sloped underside that runs into a horizontal shelf, extruded along Y. Its cross section
// in XZ is (0, 2.0) -> (13.5, 3.35) -> (25, 3.35) -> (25, 4.0) -> (0, 4.0), so one overhang area holds two
// downward faces: the slope, whose lowest vertex at 2.0 lies below the window a layer searches, and the
// shelf at 3.35, whose own lowest vertex lies inside that window. The slope rises 0.1 mm per mm, i.e. 5.7
// degrees, which is below the 30 degree support threshold - a steeper face than that leaves no overhang
// area behind the threshold offset at all.
TriangleMesh sloped_shelf_mesh()
{
    const float y0 = 0.f, y1 = 10.f;
    const std::vector<Vec3f> vertices {
        { 0.f, y0, 2.000f }, { 13.5f, y0, 3.35f }, { 25.f, y0, 3.35f }, { 25.f, y0, 4.f }, { 0.f, y0, 4.f },
        { 0.f, y1, 2.000f }, { 13.5f, y1, 3.35f }, { 25.f, y1, 3.35f }, { 25.f, y1, 4.f }, { 0.f, y1, 4.f },
    };
    // Outward facing throughout: the caps close the ends, the walls run along the cross section.
    const std::vector<Vec3i32> indices {
        { 1, 3, 2 }, { 1, 4, 3 }, { 1, 0, 4 },   // the y = 0 cap
        { 6, 7, 8 }, { 6, 8, 9 }, { 6, 9, 5 },   // the y = 10 cap
        { 0, 5, 6 }, { 0, 6, 1 },                // the sloped underside
        { 1, 6, 7 }, { 1, 7, 2 },                // the shelf
        { 2, 7, 8 }, { 2, 8, 3 },                // the wall at x = 25
        { 3, 8, 9 }, { 3, 9, 4 },                // the top
        { 4, 9, 5 }, { 4, 5, 0 },                // the wall at x = 0
    };
    return TriangleMesh(vertices, indices);
}

// Lowest Z at which the mesh has material above `z` at (x, y), i.e. the surface above a support point at
// that Z. Nothing when the point is outside the object's projection. The air gap is measured from the
// object layer's bottom, not from this surface (see owning_layer_bottom()), so this is used to check what
// the contact reports and to prove the sampled support points sit under the overhang.
std::optional<double> face_above(const TriangleMesh &mesh, const double x, const double y, const double z)
{
    auto cross = [](double ax, double ay, double bx, double by) { return ax * by - ay * bx; };
    std::optional<double> face;
    for (const Vec3i32 &triangle : mesh.its.indices) {
        const Vec3f &a = mesh.its.vertices[triangle[0]];
        const Vec3f &b = mesh.its.vertices[triangle[1]];
        const Vec3f &c = mesh.its.vertices[triangle[2]];
        const double det = cross(double(b.x()) - a.x(), double(b.y()) - a.y(),
                                 double(c.x()) - a.x(), double(c.y()) - a.y());
        if (std::abs(det) < 1e-12)
            continue;
        // Barycentrics of (x, y) in the XY projection of the facet; Z is affine over it.
        const double wa = cross(double(b.x()) - x, double(b.y()) - y, double(c.x()) - x, double(c.y()) - y) / det;
        const double wb = cross(double(c.x()) - x, double(c.y()) - y, double(a.x()) - x, double(a.y()) - y) / det;
        const double wc = 1. - wa - wb;
        if (wa < -1e-9 || wb < -1e-9 || wc < -1e-9)
            continue;
        const double facet_z = wa * double(a.z()) + wb * double(b.z()) + wc * double(c.z());
        if (facet_z > z && (! face || facet_z < *face))
            face = facet_z;
    }
    return face;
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

// The grid build_layer_grid() produces for a list of layer heights: one entry per layer, the first
// `raft` entries standing for raft layers, which own no object layer. The top-interface band planner
// tests build their grids by hand so that every band fence and every boundary can be placed exactly.
TreeSupport3D::TreeSupportLayerGrid make_top_band_grid(const std::vector<double> &heights, const size_t raft = 0)
{
    TreeSupport3D::TreeSupportLayerGrid grid;
    double                            bottom = 0.;
    for (size_t i = 0; i < heights.size(); ++ i) {
        TreeSupport3D::TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + heights[i];
        entry.height        = heights[i];
        entry.obj_layer_idx = i < raft ? Slic3r::TreeSupport3D::LayerIndex(-1)
                                       : Slic3r::TreeSupport3D::LayerIndex(i - raft);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    grid.raft_layers = raft;
    return grid;
}

// A hollow cap: 20 x 20 mm outside, 10.6 mm tall, with 0.5 mm walls and 0.6 mm plates. The wall
// is thinner than the 0.8 mm blind enforcer overhang offset, so a one-shot offset of the ceiling
// overhang spills past the wall to the outside. The cavity is 19 x 19 x 9.4 mm: its floor is the
// base top at z=0.6 and its ceiling is the roof underside at z=10.0. Each part is shifted 0.05 mm
// into the neighbour it joins along the join direction, so the mating faces are not coplanar.
TriangleMesh thin_shell_cap_mesh()
{
    const float wall = 0.5f;
    TriangleMesh base  = make_cube(20, 20, 0.6);      // z 0..0.6, cavity floor at z=0.6
    TriangleMesh left  = make_cube(wall, 20, 9.5);    // x 0..wall, z 0.55..10.05
    TriangleMesh right = make_cube(wall, 20, 9.5);    // x 20-wall..20
    TriangleMesh front = make_cube(20 - wall, wall, 9.5); // y 0..wall
    TriangleMesh back  = make_cube(20 - wall, wall, 9.5); // y 20-wall..20
    TriangleMesh roof  = make_cube(20, 20, 0.6);      // z 10.0..10.6, cavity ceiling at z=10.0
    left.translate(0.f, 0.f, 0.55f);
    right.translate(20.f - wall, 0.f, 0.55f);
    front.translate(0.05f, 0.f, 0.55f);
    back.translate(0.05f, 20.f - wall, 0.55f);
    roof.translate(0.f, 0.f, 10.f);
    TriangleMesh mesh = base;
    mesh.merge(left);
    mesh.merge(right);
    mesh.merge(front);
    mesh.merge(back);
    mesh.merge(roof);
    return mesh;
}

// Paints the roof underside (the downward facing facets 0.6 mm below the mesh top) as a support
// ENFORCER, stored in the volume's supported_facets annotation the way the painting gizmo stores it.
bool paint_ceiling_enforcer(ModelVolume &volume)
{
    const indexed_triangle_set &its = volume.mesh().its;
    TriangleSelector selector(volume.mesh());
    float           z_max = 0.f;
    for (const Vec3f &v : its.vertices)
        z_max = std::max(z_max, v.z());
    int painted = 0;
    for (int facet_idx = 0; facet_idx < int(its.indices.size()); ++facet_idx) {
        if (its_face_normal(its, facet_idx).z() > -0.99f)
            continue;
        const auto &triangle = its.indices[facet_idx];
        bool on_ceiling = true;
        for (int corner = 0; corner < 3; ++corner) {
            const float z = its.vertices[triangle[corner]].z();
            if (z < z_max - 0.65f || z > z_max - 0.55f)
                on_ceiling = false;
        }
        if (! on_ceiling)
            continue;
        selector.set_facet(facet_idx, EnforcerBlockerType::ENFORCER);
        ++painted;
    }
    return painted > 0 && volume.supported_facets.set(selector);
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

// The gap is measured from the bottom of the object layer that carries the overhang, so it is never
// narrower than requested: the contact is placed on the highest support layer that keeps the whole
// requested distance under that boundary, and a thin layer finishes the exact remainder unless the
// profile's minimum layer height refuses it (then the gap is at most one object layer wider).
TEST_CASE("Organic support places its top contact at least the configured gap below the overhang", "[TreeSupportOrganicGap]")
{
    // The upper plate of two_tier_mesh() starts at z = 16.0, so every point of its lower face is an
    // overhang bottom.
    const TriangleMesh mesh = two_tier_mesh();
    const double     gap    = GENERATE(0.1, 0.2, 0.3);
    INFO("support_top_z_distance=" << gap);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "support_top_z_distance",      gap },
        { "support_interface_top_layers", 2 },
    });

    const PrintObject &po = *print.objects().front();
    REQUIRE(! po.support_layers().empty());
    // The contact is the highest support layer, and its top is its own print_z: the support material
    // ends there, so the air gap under the overhang is layer_bottom - print_z. The requested Z is printed
    // by a thin contact layer on top of the whole object layer that carries it, unless that remainder is
    // below the profile's minimum layer height.
    const double            layer_bottom = plate_underside_z(po);
    const ContactExpectation expected     = expected_contact(po, layer_bottom, gap, 2);
    const SupportLayer      &contact      = *po.support_layers().back();
    INFO("contact layer print_z=" << contact.print_z << " height=" << contact.height
                                  << " layer bottom=" << layer_bottom
                                  << " expected top=" << expected.top << " grid top=" << expected.grid_top
                                  << " exact=" << expected.exact
                                  << " band layers=" << expected.band_layers);
    CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(expected.top, 1e-9));
    if (expected.exact) {
        // The gap is the requested distance - up to the micron the exact layer's Z is floored to, and
        // never narrower - not an upward quantisation of it ...
        check_exact_gap(layer_bottom - contact.print_z, gap);
        // ... and the top finishing layer prints exactly the height its band (or single remainder) planned.
        CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(expected.top_height(), 1e-6));
    } else {
        // The profile cannot print the remainder: the support stays on the whole layer, so the gap is a
        // lower bound and at most one layer wider - never narrower.
        CHECK(contact.print_z <= layer_bottom - gap + 1e-9);
        CHECK(contact.print_z > layer_bottom - gap - 0.2 - 1e-9);
        const Layer *object_layer = object_layer_at(po, contact.print_z);
        REQUIRE(object_layer != nullptr);
        CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(object_layer->height, 1e-12));
    }
}

TEST_CASE("Support layer grid resolves Z and places the top contact on whole layers", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    // Tops 0.2, 0.4, 0.8, 1.2, 1.4, 1.6: two 0.2 layers, two 0.4 layers, two 0.2 layers.
    const std::vector<double> heights { 0.2, 0.2, 0.4, 0.4, 0.2, 0.2 };
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (const double h : heights) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z     = bottom;
        entry.obj_bottom_z = bottom; // build_layer_grid() starts the object's material at the layer bottom
        entry.print_z      = bottom + h;
        entry.height       = h;
        bottom         = entry.print_z;
        grid.entries.emplace_back(entry);
    }

    CHECK_THAT(grid.z(2), Catch::Matchers::WithinAbs(0.8, 1e-9));
    CHECK_THAT(grid.h(2), Catch::Matchers::WithinAbs(0.4, 1e-9));
    CHECK(grid.idx_ceil(0.7) == 2);
    CHECK(grid.idx_floor(0.7) == 1);
    CHECK_THAT(grid.z_span(1, 4), Catch::Matchers::WithinAbs(1.0, 1e-9));

    SECTION("A gap that lands on a layer top takes that layer") {
        // Overhang bottom 1.6 and a 0.2 gap give 1.4, which is layer 4's own top.
        CHECK(grid.place_top_contact(1.6, 0.2) == 4);
        CHECK_THAT(grid.z(4), Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(grid.h(4), Catch::Matchers::WithinAbs(0.2, 1e-9));
    }

    SECTION("A gap of zero puts the contact on the layer whose top is the face") {
        CHECK(grid.place_top_contact(1.6, 0.) == 5);
    }

    SECTION("A gap inside a layer takes the layer below, widening it by less than a layer") {
        // Overhang bottom 1.6 and a 0.3 gap ask for 1.3, which is inside layer 4 (1.2 .. 1.4). The
        // contact goes to layer 3, whose top 1.2 leaves 0.4 of air: wider than asked, never narrower.
        CHECK(grid.place_top_contact(1.6, 0.3) == 3);
        CHECK_THAT(grid.z(3), Catch::Matchers::WithinAbs(1.2, 1e-9));
        CHECK_THAT(grid.h(3), Catch::Matchers::WithinAbs(0.4, 1e-9));
    }

    SECTION("Placing a contact never rewrites the object layer stack") {
        // The stack is the object's: Z, height and the material start stay exactly what was built,
        // whatever gap is requested. A rewritten stack is what put 0.14 / 0.23 into the layer height
        // legend.
        const std::vector<TreeSupportLayerGrid::Entry> before = grid.entries;
        CHECK(grid.place_top_contact(1.6, 0.3) == 3);
        // 0.5 is inside layer 2 (0.4 .. 0.8), so the contact lands on layer 1.
        CHECK(grid.place_top_contact(1.6, 1.1) == 1);
        REQUIRE(grid.entries.size() == before.size());
        for (size_t i = 0; i < before.size(); ++ i) {
            INFO("layer " << i);
            CHECK_THAT(grid.entries[i].print_z, Catch::Matchers::WithinAbs(before[i].print_z, 0.));
            CHECK_THAT(grid.entries[i].bottom_z, Catch::Matchers::WithinAbs(before[i].bottom_z, 0.));
            CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(before[i].height, 0.));
            CHECK_THAT(grid.entries[i].obj_bottom_z, Catch::Matchers::WithinAbs(before[i].obj_bottom_z, 0.));
        }
    }

    SECTION("Layer counts follow the grid heights") {
        // Tops 0.2, 0.4, 0.8, 1.2, 1.4, 1.6: 0.6 is covered by 0.2 + 0.2 + 0.4 but only 0.2 + 0.2 fit into it.
        CHECK(grid.layers_fitting(0.6) == 2);
        CHECK(grid.layers_covering(0.6) == 3);
        CHECK(grid.layers_rounding(0.6) == 3);
        // 0.5 sits 0.1 above the 0.4 top and 0.3 below the 0.8 top, so it rounds down to two layers.
        CHECK(grid.layers_fitting(0.5) == 2);
        CHECK(grid.layers_covering(0.5) == 3);
        CHECK(grid.layers_rounding(0.5) == 2);
    }
}

// The two tiers give a uniform 0.2 mm grid with an overhang at z = 16, so every per-layer limit has
// to land exactly on the nominal value it replaced (contract §4.1/§5.1). getRadius_at() integrates the
// Z between a branch tip and the element, and the tips near the bed used to ask for a span below the
// first layer: clamping that Z shortened the span and changed the radius, which moved the branch.
TEST_CASE("A uniform layer grid keeps every per-layer growth limit at its nominal value", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "support_top_z_distance",      0.2 },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject           &po = *print.objects().front();
    TreeSupportMeshGroupSettings ms(po);
    TreeSupportSettings          cfg(ms, po.slicing_parameters());

    REQUIRE(cfg.layer_grid.size() == size_t(po.layer_count()));
    REQUIRE(cfg.layer_grid.raft_layers == 0);

    for (size_t i = 0; i < cfg.layer_grid.size(); ++ i) {
        const LayerIndex layer_idx = LayerIndex(i);
        INFO("layer " << i);
        CHECK(cfg.maximum_move_distance_at(layer_idx) == cfg.maximum_move_distance);
        CHECK(cfg.maximum_move_distance_slow_at(layer_idx) == cfg.maximum_move_distance_slow);
        CHECK_THAT(cfg.branch_radius_increase_at(layer_idx), Catch::Matchers::WithinAbs(cfg.branch_radius_increase_per_layer, 1e-6));
        CHECK_THAT(cfg.bp_radius_increase_at(layer_idx), Catch::Matchers::WithinAbs(cfg.bp_radius_increase_per_layer, 1e-6));
    }

    // Tips anywhere in the grid, including the bottom ones whose growth span reaches below the first
    // layer and the top ones whose span runs past the object.
    const std::vector<size_t> tip_layers { 0, 1, 2, 5, 6, 7, 20, size_t(po.layer_count()) - 1 };
    for (const size_t tip : tip_layers)
        for (size_t distance_to_top = 0; distance_to_top <= 2 * cfg.tip_layers; ++ distance_to_top) {
            INFO("tip layer " << tip << ", distance_to_top " << distance_to_top);
            CHECK(cfg.getRadius_at(LayerIndex(tip), distance_to_top) == cfg.getRadius(distance_to_top));
        }

    // The radius the tree aims for at least has to stay the nominal layer count times the nominal
    // growth: on a uniform grid every layer grows the foot by exactly that much.
    for (size_t i = 0; i < cfg.layer_grid.size(); ++ i) {
        const LayerIndex layer_idx = LayerIndex(i);
        INFO("layer " << i);
        if (layer_idx < cfg.layer_start_bp_radius)
            CHECK(cfg.recommendedMinRadius(layer_idx) ==
                  coord_t(cfg.branch_radius + double(cfg.layer_start_bp_radius - layer_idx) * cfg.bp_radius_increase_per_layer));
        else
            CHECK(cfg.recommendedMinRadius(layer_idx) == 0);
    }
}

// The radius the tree aims for follows the growth of the elephant foot, which is integrated over the
// real layer heights by bp_radius_increase_at(). Multiplying a layer count by the nominal growth asks
// for a radius the branches below never reach as soon as the layers are thinner or thicker than the
// nominal one, which is what a variable layer height produces.
TEST_CASE("The recommended root radius accumulates the real layer heights", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "support_top_z_distance",       0.2 },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject            &po = *print.objects().front();
    TreeSupportMeshGroupSettings  ms(po);

    // Same settings, but a grid of 0.1 mm layers: every layer grows the foot by half of what a nominal
    // 0.2 mm layer does, so the number of growth layers no longer says how much the foot grew.
    TreeSupportMeshGroupSettings mixed = ms;
    mixed.layer_grid.entries.clear();
    mixed.layer_grid.raft_layers = 0;
    double bottom                = 0.;
    for (size_t i = 0; i < 8; ++ i) {
        const double                height = 0.1;
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z     = bottom;
        entry.obj_bottom_z = bottom;
        entry.print_z      = bottom + height;
        entry.height       = height;
        bottom             = entry.print_z;
        mixed.layer_grid.entries.emplace_back(entry);
    }
    TreeSupportSettings cfg(mixed, po.slicing_parameters());

    const size_t widened = size_t(cfg.layer_start_bp_radius);
    // At least two growth layers, otherwise one increment would equal the nominal projection.
    REQUIRE(widened >= 2);
    double integrated = cfg.branch_radius;
    for (size_t idx = 1; idx <= widened; ++ idx)
        integrated += cfg.bp_radius_increase_at(LayerIndex(idx));
    const double nominal_projection = cfg.branch_radius + double(widened) * cfg.bp_radius_increase_per_layer;
    // Half as thick layers add up to less than the nominal projection ...
    CHECK(integrated < nominal_projection - 1.);
    // ... and the recommendation at the bottom layer follows the grid, not the layer count.
    CHECK_THAT(double(cfg.recommendedMinRadius(0)), Catch::Matchers::WithinAbs(integrated, 1.));
    CHECK(cfg.recommendedMinRadius(0) < coord_t(nominal_projection));
}

TEST_CASE("The top contact of an overhang never lands in the raft", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    // Two raft layers (tops 0.2 and 0.4) followed by four 0.2 mm object layers (tops 0.6 .. 1.2).
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (const double height : { 0.2, 0.2, 0.2, 0.2, 0.2, 0.2 }) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z     = bottom;
        entry.obj_bottom_z = bottom;
        entry.print_z      = bottom + height;
        entry.height       = height;
        bottom             = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    grid.raft_layers = 2;

    SECTION("A contact requested inside the raft is refused instead of drawn there") {
        // Overhang at 0.9 with a 0.55 gap wants its top at 0.35, which is inside the first raft layer.
        CHECK(grid.place_top_contact(0.9, 0.55) == -1);
        CHECK_THAT(grid.z(0), Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(grid.z(1), Catch::Matchers::WithinAbs(0.4, 1e-9));
        CHECK_THAT(grid.z(2), Catch::Matchers::WithinAbs(0.6, 1e-9));
    }

    SECTION("A gap that does not fit into a whole layer takes the layer below") {
        // 1.4 - 0.395 asks for 1.005: layer 5's own top 1.0 is 0.4 away, so the contact takes layer 4
        // even though layer 5 would be closer. Refusing to overstep keeps the gap >= the request.
        CHECK(grid.place_top_contact(1.4, 0.395) == 4);
        CHECK_THAT(grid.z(4), Catch::Matchers::WithinAbs(1.0, 1e-9));
        CHECK_THAT(grid.h(4), Catch::Matchers::WithinAbs(0.2, 1e-9));
    }

    SECTION("A contact above the raft lands on a whole layer and leaves the raft alone") {
        // 1.4 - 0.35 asks for 1.05, so layer 4 (top 1.0) carries it with 0.4 of air.
        CHECK(grid.place_top_contact(1.4, 0.35) == 4);
        CHECK_THAT(grid.z(4), Catch::Matchers::WithinAbs(1.0, 1e-9));
        CHECK_THAT(grid.h(4), Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(grid.z(0), Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(grid.z(1), Catch::Matchers::WithinAbs(0.4, 1e-9));
    }
}

TEST_CASE("Organic support accepts a variable layer height profile", "[TreeSupportOrganicGap]")
{
    Slic3r::Model model;
    ModelObject *object = model.add_object();
    object->name        = "tshape.stl";
    object->add_volume(two_tier_mesh());
    object->add_instance();
    // 0.2 mm up to z=15, 0.4 mm above it up to the model top at z=16.
    object->layer_height_profile.set({ 0., 0.2, 15.0, 0.4, 16.0, 0.2 });
    object->ensure_on_bed();

    Slic3r::Print print;
    print.auto_assign_extruders(object);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "enable_support", 1 },
        { "support_type",   "tree(auto)" },
        { "support_style",  "organic" },
        // Relative extruder addressing needs a reset at each layer, as validate() points out.
        { "before_layer_change_gcode", "G92 E0" },
    });
    print.apply(model, config);

    REQUIRE(print.objects().front()->model_object()->has_custom_layering());
    // Before the change this returned "Variable layer height is not supported with Organic supports."
    const StringObjectException error = print.validate();
    INFO("validate: " << error.string);
    CHECK(error.string.empty());
}

// The Cura derived engines (tree_slim / strong / hybrid) derive their clearance layer counts from
// settings.support_top_distance, which SlicingParameters rounds to whole layers unless support layers
// are independent of the object's. The organic generator needs the raw millimetres. Both have to be
// carried side by side: feeding the raw value to the quantised member shifts a tree_slim contact
// layer by one layer in that configuration.
TEST_CASE("The clearance is quantised for the layer synchronised engines and raw for the organic grid", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    constexpr double top_z_distance = 0.3; // 1.5 layer heights at 0.2, so the rounding decides the count

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "tree_slim", 30, 0, 0, {
        // 0 is the configuration in which SlicingParameters quantises the clearance, and the one where
        // feeding the raw value to the quantised member moved the contact layer.
        { "independent_support_layer_height", 0 },
        { "support_top_z_distance",          top_z_distance },
        { "support_interface_top_layers",    2 },
    });
    const PrintObject            &po = *print.objects().front();
    TreeSupportMeshGroupSettings mesh_settings(po);
    TreeSupportSettings          config(mesh_settings, po.slicing_parameters());

    // Quantised to whole layers for the layer synchronised engine ...
    CHECK_THAT(unscale<double>(mesh_settings.support_top_distance), Catch::Matchers::WithinAbs(0.4, 1e-9));
    // ... two of them at 0.2 mm; the raw 0.3 mm would round to one.
    CHECK(config.z_distance_top_layers == 2);
    // The raw millimetre value is the lower bound the organic grid places its contact layers from.
    CHECK_THAT(mesh_settings.support_top_z_distance_mm, Catch::Matchers::WithinAbs(top_z_distance, 1e-9));
}

// The layer heights the G-code reports, i.e. what the preview's layer-height legend shows: the
// `;HEIGHT:` comment printed right after a layer change is `print_z - m_last_layer_z`. It is a report,
// not the flow - the flow comes from `SupportLayer::height` and from the per-path height - so the layer
// heights are asserted on the support layers themselves and this comparison is the display cross-check.
std::multiset<double> gcode_layer_heights(const std::string &gcode)
{
    std::multiset<double> heights;
    std::istringstream    lines(gcode);
    std::string           line;
    bool                  after_layer_z = false;
    while (std::getline(lines, line)) {
        if (! line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.rfind(";Z:", 0) == 0 || line.rfind("; Z_HEIGHT:", 0) == 0) {
            after_layer_z = true;
            continue;
        }
        if (after_layer_z) {
            after_layer_z = false;
            if (line.rfind(";HEIGHT:", 0) == 0)
                heights.insert(std::round(std::stod(line.substr(8)) * 1000.) / 1000.);
        }
    }
    return heights;
}

// Heights of the extrusion paths a support layer prints. This is the number Flow is built from
// (`ExtrusionPath::height`), so a gap remainder that leaked into a layer height shows up here as well -
// asserting on `SupportLayer::height` alone would not prove what the extrusions actually lay down.
//
// The role comes along because the base of the support is printed as erSupportMaterial and the interface
// and roof stack as erSupportMaterialInterface with a flow of its own: a test that only looked at one of
// the two would not see a remainder that leaked into the other.
struct SupportPathRole
{
    ExtrusionRole role;
    double        height;
};

std::vector<SupportPathRole> support_path_roles(const SupportLayer &layer)
{
    std::vector<SupportPathRole> paths;
    const ExtrusionEntityCollection flat = layer.support_fills.flatten();
    for (const ExtrusionEntity *entity : flat.entities)
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity))
            paths.push_back({ path->role(), std::round(double(path->height) * 1000.) / 1000. });
    return paths;
}

// A layer height at the micron resolution support_path_roles() reports path heights with.
double micron_rounded(const double value) { return std::round(value * 1000.) / 1000.; }

// Both heights judged at that same micron resolution. A layer height is a sum of doubles that are not
// exactly representable (0.19 is stored as 0.189999...) and a path height is the float the extrusion was
// built with, so the two can differ by a few 1e-7 while being the same printed height. Rounding both
// sides to the micron the slicer quantises to accepts exactly that, and nothing wider: 0.14 / 0.23 stay
// different heights from a 0.2 layer at micron resolution, so a gap remainder still fails.
bool same_micron_height(const double a, const double b) { return micron_rounded(a) == micron_rounded(b); }

// Every height a support path of `layer` may legitimately carry: the layer's own height (what it lays down
// where nothing else is in its slab), and - for a support layer whose print_z falls inside this layer's
// slab - the thinner height the over-extrusion mitigation reduces that overlap to
// (SupportCommon.cpp, modulate_extrusion_by_overlapping_layers(): this print_z - the overlapping print_z).
// Anything else is a contract violation: a gap remainder may not leak into another layer's paths, and a
// reduced height may not be invented either. The comparison is at micron resolution (same_micron_height),
// not on the raw doubles: a legitimate height is allowed to round to the same micron, a gap remainder on a
// 0.2 mm profile (0.14 / 0.23) is not.
bool is_allowed_support_path_height(const PrintObject &po, const SupportLayer &layer, const double height)
{
    if (same_micron_height(height, layer.height))
        return true;
    for (const SupportLayer *other : po.support_layers())
        if (other->print_z > layer.bottom_z() + 1e-6 && other->print_z < layer.print_z - 1e-6 &&
            same_micron_height(height, layer.print_z - other->print_z))
            return true;
    return false;
}

// The object layer these tests expect the top contact on, below `layer_bottom`: the highest one whose top
// keeps at least `gap` of air under the layer bottom, or nullptr when every layer is too close to it. It
// applies the same rule as TreeSupportLayerGrid::place_top_contact() to the object layers a test can see,
// so an expectation never has to hard-code a layer Z - but only as this scenario's expected-layer lookup:
// these tests print no raft and their gap sits above the first layer's top. It does not restate the grid's
// raft exclusion (the grid's lowest candidate is above the raft layers) nor its -1 when no layer is left
// to carry the contact; the object layer list a test sees has neither of those cases.
const Layer *top_contact_layer(const PrintObject &po, double layer_bottom, double gap)
{
    const Layer *contact = nullptr;
    for (const Layer *layer : po.layers())
        if (layer->print_z <= layer_bottom - gap + TreeSupport3D::TreeSupportLayerGrid::z_roundoff)
            contact = layer;
    return contact;
}

// The layer directly above `layer` in the object's stack, or nullptr at the top of it.
const Layer *layer_above(const PrintObject &po, const Layer &layer)
{
    const Layer *above = nullptr;
    for (const Layer *candidate : po.layers())
        if (candidate->print_z > layer.print_z + 1e-9 && (above == nullptr || candidate->print_z < above->print_z))
            above = candidate;
    return above;
}

// The support layer that prints at `print_z`, or nullptr. A contact is looked up by Z instead of taken
// from the end of the stack: the object layers above it are in the grid too, they just print nothing.
const SupportLayer *support_layer_at(const PrintObject &po, double print_z)
{
    for (const SupportLayer *layer : po.support_layers())
        if (std::abs(layer->print_z - print_z) < 1e-9)
            return layer;
    return nullptr;
}

// Every support layer prints on an object layer at that layer's own height, except the layers of the
// graded top-interface band (or a single exact/replacement contact when no band applies): those print
// exactly the Z span they stand over, in the planned order, and every one of their paths carries that
// height (it is the number Flow is built from). Returns the number of paths checked, so a caller can tell
// that the assertions were not vacuous.
//
// Scoped to what these tests print: an organic stack with no raft, where every support layer Z is either an
// object layer Z or a layer of the finishing stack. It is not a general layer grid check - a raft puts
// support layers below the object's first layer, which have no object layer to match.
size_t check_support_layers_on_object_grid(const PrintObject &po, const ContactExpectation &expected)
{
    size_t                      paths_checked   = 0;
    size_t                      exact_layers    = 0;
    // A replacement stack prints *off* the object grid, so its layers are exactly the support layers in the
    // replaced Z range that no object layer sits on. The contact layer it replaced is still on the grid and is
    // not one of them, even though it shares the stack's bottom.
    const auto is_replacement_layer = [&po, &expected](const SupportLayer &layer) {
        return expected.replacement && layer.print_z > expected.stack_bottom + 1e-9 &&
               layer.print_z <= expected.top + 1e-9 && object_layer_at(po, layer.print_z) == nullptr;
    };
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " expected contact " << expected.top << " exact " << expected.exact);
        const int  band_index     = expected.band_layers > 0 ? expected.band_layer_index(layer->print_z) : -1;
        const bool exact_contact  = expected.band_layers == 0 && expected.exact &&
            std::abs(layer->print_z - expected.top) < 1e-9 && ! expected.replacement;
        if (exact_contact) {
            ++ exact_layers;
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - expected.grid_top, 1e-6));
            for (const SupportPathRole &path : support_path_roles(*layer)) {
                INFO("exact contact path role " << int(path.role) << " height " << path.height);
                CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(layer->height), 1e-6));
                ++ paths_checked;
            }
            continue;
        }
        if (is_replacement_layer(*layer)) {
            ++ exact_layers;
            CHECK(layer->height >= po.slicing_parameters().min_layer_height - EPSILON);
            CHECK(layer->height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - layer->bottom_z(), 1e-6));
            if (expected.band_layers > 0) {
                // Every off-grid layer in the band's Z range is a planned band layer, at its planned height
                // and never rising from the bottom up (within the micron guard).
                REQUIRE(band_index >= 0);
                CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.band_heights[size_t(band_index)], 1e-6));
                if (band_index > 0)
                    CHECK(layer->height <= expected.band_heights[size_t(band_index) - 1] + TreeSupport3D::kGradedGuard);
            }
            for (const SupportPathRole &path : support_path_roles(*layer)) {
                INFO("replacement path role " << int(path.role) << " height " << path.height);
                CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(layer->height), 1e-6));
                ++ paths_checked;
            }
            continue;
        }
        const Layer *object_layer = object_layer_at(po, layer->print_z);
        REQUIRE(object_layer != nullptr);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(object_layer->height, 1e-12));
        for (const SupportPathRole &path : support_path_roles(*layer)) {
            INFO("support path role " << int(path.role) << " height " << path.height);
            // Either the object layer's own height or - only where a support layer sits inside this
            // layer's slab - the thinner overlap height. A gap remainder shows up as neither.
            CHECK(is_allowed_support_path_height(po, *layer, path.height));
            ++ paths_checked;
        }
    }
    if (expected.replacement)
        CHECK(exact_layers == expected.stack_layers);
    else if (expected.exact)
        CHECK(exact_layers == 1);
    else
        CHECK(exact_layers == 0);
    return paths_checked;
}

// Off-grid support layers are the graded top-interface band (or a single exact contact): consecutive
// off-grid layers form one contiguous stack that starts on an object layer top, prints exactly the Z span
// each layer covers, keeps every height inside the profile's support layer bounds, and never rises from
// the bottom up (within the micron guard). Returns the stacks in ascending Z so a caller can inspect
// them, and a count of the off-grid layers checked.
std::vector<std::vector<const SupportLayer *>> off_grid_band_stacks(const PrintObject &po)
{
    std::vector<const SupportLayer *> printed;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed.push_back(layer);
    std::sort(printed.begin(), printed.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });

    const double min_height = po.slicing_parameters().min_layer_height;
    const double max_height = po.slicing_parameters().max_suport_layer_height;
    std::vector<std::vector<const SupportLayer *>> stacks;
    for (const SupportLayer *layer : printed) {
        if (object_layer_at(po, layer->print_z) != nullptr)
            continue;
        INFO("off-grid support layer print_z " << layer->print_z << " height " << layer->height
                                               << " bottom " << layer->bottom_z());
        CHECK(layer->height > 0.);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - layer->bottom_z(), 1e-6));
        CHECK(layer->height >= min_height - EPSILON);
        CHECK(layer->height <= max_height + EPSILON);
        for (const SupportPathRole &path : support_path_roles(*layer)) {
            INFO("off-grid path role " << int(path.role) << " height " << path.height);
            CHECK(is_allowed_support_path_height(po, *layer, path.height));
        }
        if (! stacks.empty() && std::abs(layer->bottom_z() - stacks.back().back()->print_z) < 1e-6) {
            CHECK(layer->height <= stacks.back().back()->height + TreeSupport3D::kGradedGuard);
            stacks.back().push_back(layer);
            continue;
        }
        // A new off-grid stack has to start on a real object layer top (the band fence).
        const Layer *below = nullptr;
        for (const Layer *object_layer : po.layers())
            if (std::abs(object_layer->print_z - layer->bottom_z()) < 1e-6)
                below = object_layer;
        REQUIRE(below != nullptr);
        stacks.push_back({ layer });
    }
    return stacks;
}

// The `;HEIGHT:` report the machine would emit for a layer stack made of the object's own layers plus
// `finishing_zs` (the off-grid support layers that finish the gap): each entry is the advance from the
// previous print_z, rounded to the three decimals the report carries.
std::multiset<double> layer_heights_from_zs(const PrintObject &po, const std::vector<double> &finishing_zs)
{
    std::vector<double> zs;
    zs.reserve(po.layers().size() + finishing_zs.size());
    for (const Layer *layer : po.layers())
        zs.push_back(layer->print_z);
    zs.insert(zs.end(), finishing_zs.begin(), finishing_zs.end());
    std::sort(zs.begin(), zs.end());
    std::multiset<double> heights;
    double                previous = 0.;
    for (const double z : zs) {
        if (z <= previous + 1e-9)
            continue;
        heights.insert(std::round((z - previous) * 1000.) / 1000.);
        previous = z;
    }
    return heights;
}

// The G-code layer-height report of a print whose exact gap is finished by a support layer or a graded
// band differs from the same print without support only where those finishing layers split the Z advance
// of the object layers they stand between. Every other height has to be identical, so the report shows the
// split the machine really makes instead of a fabricated height.
void check_gcode_heights_with_exact_contact(const std::string &supported, const std::string &plain,
                                            const PrintObject &po, const ContactExpectation &expected)
{
    const std::multiset<double> heights       = gcode_layer_heights(supported);
    const std::multiset<double> plain_heights = gcode_layer_heights(plain);
    // Both sides parse the report; two empty sets would compare equal and prove nothing.
    REQUIRE(! heights.empty());
    REQUIRE(! plain_heights.empty());
    if (! expected.exact) {
        CHECK(heights == plain_heights);
        return;
    }
    // The object stack alone reproduces the unsupported report: the finishing layers are the only addition.
    const std::vector<double> finishing_zs = expected.band_layers > 0 ?
        expected.band_print_zs : std::vector<double>{ expected.top };
    CHECK(heights == layer_heights_from_zs(po, finishing_zs));
}

// A 0.2 mm profile with a gap the user did not round to it. The object's layers are the slicing result and
// are not touched. The contact stays on the highest object layer that keeps at least the requested air
// under the overhang; when the requested Z lies above that layer's top, a graded top-interface band
// replaces the top interface slabs and its falling layers end exactly at the requested Z. Every band layer
// is off the object grid, prints the Z span it really covers and its paths carry that height, so Flow is
// the real material thickness. A gap that lands on a grid top needs no output layer at all.
TEST_CASE("An organic top gap keeps the object's layers and only its top interface band off the grid",
          "[TreeSupportOrganicGap]")
{
    const double gap = GENERATE(0.1, 0.2, 0.3);
    INFO("gap " << gap);

    const TriangleMesh mesh = two_tier_mesh();
    Slic3r::Print     supported;
    slice_with_tree_support(mesh, supported, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    // Same profile, no support: the reference for both the object layers and the layer height report.
    Slic3r::Print unsupported;
    {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({
            { "enable_support",          0 },
            { "layer_height",            0.2 },
            { "support_threshold_angle", 30 },
        });
        Slic3r::Test::init_and_process_print({ mesh }, unsupported, config);
    }

    const PrintObject &po       = *supported.objects().front();
    const PrintObject &po_plain = *unsupported.objects().front();
    REQUIRE(po.layer_count() == po_plain.layer_count());
    REQUIRE(po.layer_count() == 95);
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer       = *po.get_layer(i);
        const Layer &layer_plain = *po_plain.get_layer(i);
        INFO("object layer " << i);
        // Every object layer keeps exactly the print_z / height / slice_z the slicing produced.
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(layer_plain.print_z, 1e-12));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(layer_plain.height, 1e-12));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(layer_plain.slice_z, 1e-12));
        // ... and that is the 0.2 mm profile.
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(0.2 * double(i + 1), 1e-9));
    }

    const double layer_bottom = plate_underside_z(po);
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);

    // SupportLayer::height: every support layer is an object layer at that layer's height, except the
    // layers of the graded top-interface band that finish the gap. Those print exactly the Z span they
    // cover (planned bottom-up with the graded step), and their paths - base and interface alike - are
    // built with the same height. A gap that lands on a grid top has no band at all.
    REQUIRE(! po.support_layers().empty());
    size_t                      base_paths      = 0;
    size_t                      interface_paths = 0;
    size_t                      finishing_layers = 0;
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " expected top " << expected.top << " exact " << expected.exact
                                      << " band layers " << expected.band_layers);
        const int  band_index    = expected.band_layer_index(layer->print_z);
        const bool band_layer    = expected.band_layers > 0 && band_index >= 0;
        const bool exact_contact = ! band_layer && expected.exact &&
            std::abs(layer->print_z - expected.top) < 1e-9;
        if (band_layer) {
            ++ finishing_layers;
            REQUIRE(band_index >= 0);
            REQUIRE(size_t(band_index) < expected.band_heights.size());
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.band_heights[size_t(band_index)], 1e-6));
            CHECK(layer->height >= po.slicing_parameters().min_layer_height - EPSILON);
            CHECK(layer->height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - layer->bottom_z(), 1e-6));
            if (band_index > 0)
                CHECK(layer->height <= expected.band_heights[size_t(band_index) - 1] + TreeSupport3D::kGradedGuard);
        } else if (exact_contact) {
            ++ finishing_layers;
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
        } else {
            const Layer *object_layer = object_layer_at(po, layer->print_z);
            REQUIRE(object_layer != nullptr);
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(object_layer->height, 1e-12));
        }
        // Flow / path height: what the extrusions of this layer are actually built with, base and
        // interface stack alike.
        for (const SupportPathRole &path : support_path_roles(*layer)) {
            INFO("support path role " << int(path.role) << " height " << path.height);
            if (band_layer || exact_contact)
                CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(layer->height), 1e-6));
            else
                CHECK(is_allowed_support_path_height(po, *layer, path.height));
            (path.role == erSupportMaterialInterface ? interface_paths : base_paths) += 1;
        }
    }
    const size_t expected_finishing = expected.band_layers > 0 ? expected.band_layers : (expected.exact ? 1u : 0u);
    CHECK(finishing_layers == expected_finishing);
    // The interface stack has a flow of its own, so both kinds have to have been looked at.
    REQUIRE(base_paths > 0);
    REQUIRE(interface_paths > 0);

    // The top contact is the highest support layer, and its top is that layer's own print_z. The air gap
    // under the overhang, measured from the object layer's bottom, is the requested one when the thin
    // layer exists, and at least the request (at most one layer wider) when the profile refuses it.
    const SupportLayer &contact = *po.support_layers().back();
    INFO("contact print_z " << contact.print_z << " = gap " << layer_bottom - contact.print_z);
    CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(expected.top, 1e-9));
    CHECK(contact.print_z <= layer_bottom - gap + 1e-9);
    CHECK(contact.print_z > layer_bottom - gap - 0.2 - 1e-9);
    if (expected.exact)
        check_exact_gap(layer_bottom - contact.print_z, gap);

    // The G-code legend reports the machine's real layer changes: the object stack, and where the thin
    // contact layer exists, the split of the object layer above it. No fabricated height appears.
    check_gcode_heights_with_exact_contact(Slic3r::Test::gcode(supported), Slic3r::Test::gcode(unsupported),
                                           po, expected);
}

// The zero the tests below assert is only meaningful if the capture reads the stream the generator
// writes and the counters match its format, so both are checked against the function that emits the
// record instead of against a string this test made up.
//
// What the count covers is exactly this one function: every support diagnostic goes through
// tree_supports_show_error(), which prints "Error: <message>, critical: <0|1>" to stdout. Diagnostics the
// generator writes through BOOST_LOG_TRIVIAL instead - the "detect_overhangs takes more than 30 secs"
// warning and the informational progress lines - are not part of the count and are not asserted on, so a
// zero here says nothing about them.
TEST_CASE("The support diagnostic count sees what the generator prints", "[TreeSupport]")
{
    ScopedStdoutCapture capture;
    TreeSupport3D::tree_supports_show_error(std::string_view("Uninitialized support element. A branch may be missing.\n"), true);
    TreeSupport3D::tree_supports_show_error(std::string_view("Not precalculated Collision requested."), false);
    const std::string text = capture.finish();
    CHECK(diagnostic_count(text) == 2);
    CHECK(critical_diagnostic_count(text) == 1);
}

// The same property on variable layer height profiles: 0.2 mm up to z = 15 and 0.4 mm above it, with the
// overhang face at z = 16 - once with that profile alone, once with a 0.1 mm section in the middle. The
// object's layers stay the profile's, every support layer takes the height of the object layer it sits
// on, and the gap is quantised to those layers.
TEST_CASE("An organic top gap keeps a variable layer height profile's support layers on its heights", "[TreeSupportOrganicGap]")
{
    const double gap = GENERATE(0.1, 0.3);
    INFO("gap " << gap);

    // (z, layer height) pairs; each pair is the height used from that z upwards.
    const std::vector<std::vector<double>> profiles {
        { 0., 0.2, 15.0, 0.4, 19.0, 0.4 },
        { 0., 0.2, 8.0, 0.4, 12.0, 0.1, 14.0, 0.2, 15.0, 0.4, 19.0, 0.4 },
    };
    for (const std::vector<double> &profile : profiles) {
        INFO("profile with " << profile.size() / 2 << " sections");

        auto slice = [&profile, gap](Slic3r::Print &print, bool with_support) {
            Slic3r::Model  model;
            ModelObject   *object = model.add_object();
            object->name          = "tshape.stl";
            object->add_volume(two_tier_mesh());
            object->add_instance();
            object->layer_height_profile.set(profile);
            object->ensure_on_bed();
            DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
            config.set_deserialize_strict({
                { "enable_support",               with_support ? 1 : 0 },
                { "support_type",                 "tree(auto)" },
                { "support_style",                "organic" },
                { "support_threshold_angle",      30 },
                { "support_top_z_distance",       gap },
                { "support_interface_top_layers", 2 },
                // Relative extruder addressing needs a reset at each layer, as validate() points out.
                { "before_layer_change_gcode",    "G92 E0" },
            });
            print.apply(model, config);
            REQUIRE(print.validate().string.empty());
            ScopedStdoutCapture capture;
            print.process();
            return capture.finish();
        };

        Slic3r::Print supported;
        Slic3r::Print unsupported;
        const std::string diagnostics = slice(supported, true);
        slice(unsupported, false);

        // A branch the generator had to drop is reported on stdout and leaves the geometry it returns
        // unchanged, so the assertions below would stay green while branches are missing. On a variable
        // layer height the generator must not have to drop one.
        //
        // Every support diagnostic goes through tree_supports_show_error(), which prints
        // "Error: <message>, critical: <0|1>" - the same stream this capture reads. Counting the records
        // covers every critical diagnostic of the path, including the ones this test cannot name.
        CHECK(diagnostic_count(diagnostics) == 0);
        CHECK(critical_diagnostic_count(diagnostics) == 0);
        // Named as well, so a failure points at the branch that was lost rather than only at a count.
        CHECK(occurrences(diagnostics, "Uninitialized support element") == 0);
        CHECK(occurrences(diagnostics, "Potentially lost branch") == 0);

        const PrintObject &po       = *supported.objects().front();
        const PrintObject &po_plain = *unsupported.objects().front();
        REQUIRE(po.layer_count() == po_plain.layer_count());
        REQUIRE(! po.support_layers().empty());

        for (size_t i = 0; i < po.layer_count(); ++ i) {
            const Layer &layer = *po.get_layer(i);
            const Layer &plain = *po_plain.get_layer(i);
            INFO("object layer " << i << " z " << layer.print_z << " h " << layer.height);
            // The profile's own layers, unchanged by the support.
            CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(plain.print_z, 1e-12));
            CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(plain.height, 1e-12));
            CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(plain.slice_z, 1e-12));
        }

        const double layer_bottom = plate_underside_z(po);
        const ContactExpectation expected = expected_contact(po, layer_bottom, gap);

        // Every support layer sits on one of those Zs and prints *that* layer's height, except the one thin
        // contact layer that finishes the exact gap: it prints the remainder it really covers, at the same
        // height in every path. A run the overlap mitigation thinned is allowed as well - here it has nothing
        // to thin, so this stays the object's height.
        size_t                      base_paths      = 0;
        size_t                      interface_paths = 0;
        size_t                      thin_layers     = 0;
        double                      contact_print_z = 0.;
        for (const SupportLayer *layer : po.support_layers()) {
            INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                          << " expected contact " << expected.top << " exact " << expected.exact);
            const bool exact_contact = expected.exact && std::abs(layer->print_z - expected.top) < 1e-9;
            if (exact_contact) {
                ++ thin_layers;
                CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
            } else {
                const Layer *object_layer = object_layer_at(po, layer->print_z);
                REQUIRE(object_layer != nullptr);
                CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(object_layer->height, 1e-12));
            }
            // Base and interface / roof paths both take their height from the layer, so both are checked.
            for (const SupportPathRole &path : support_path_roles(*layer)) {
                INFO("support path role " << int(path.role) << " height " << path.height);
                if (exact_contact)
                    CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(layer->height), 1e-6));
                else
                    CHECK(is_allowed_support_path_height(po, *layer, path.height));
                (path.role == erSupportMaterialInterface ? interface_paths : base_paths) += 1;
            }
            contact_print_z = std::max(contact_print_z, layer->print_z);
        }
        CHECK(thin_layers == (expected.exact ? 1u : 0u));
        REQUIRE(base_paths > 0);
        REQUIRE(interface_paths > 0);

        // The gap is the requested one when the profile can print the remainder, and one whole layer wider
        // when it cannot - never narrower above the layer's bottom.
        INFO("contact print_z " << contact_print_z << " expected " << expected.top
                                << " = gap " << layer_bottom - contact_print_z);
        CHECK_THAT(contact_print_z, Catch::Matchers::WithinAbs(expected.top, 1e-9));
        CHECK(contact_print_z <= layer_bottom - gap + 1e-9);
        CHECK(contact_print_z > layer_bottom - gap - 0.4 - 1e-9);
        if (expected.exact)
            check_exact_gap(layer_bottom - contact_print_z, gap);

        // The G-code legend reports the real machine layer changes: the profile's stack plus the split of
        // the object layer above the thin contact layer, and nothing fabricated.
        check_gcode_heights_with_exact_contact(Slic3r::Test::gcode(supported), Slic3r::Test::gcode(unsupported),
                                               po, expected);
    }
}

// Slices `mesh` - two_tier_mesh() when none is given - with `profile` as the object's layer height profile
// and the settings a tree print of a 0.2 mm profile carries. `with_support` false slices the same profile
// with support off: the reference for the object's own stack.
void slice_with_layer_height_profile(Slic3r::Print &print, const std::vector<double> &profile, double gap,
                                     bool with_support = true, const TriangleMesh *mesh = nullptr,
                                     std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> extra = {})
{
    Slic3r::Model  model;
    ModelObject   *object = model.add_object();
    object->name          = "tshape.stl";
    const TriangleMesh part = mesh != nullptr ? *mesh : two_tier_mesh();
    object->add_volume(part);
    object->add_instance();
    object->layer_height_profile.set(profile);
    object->ensure_on_bed();
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "layer_height",                     0.2 },
        { "enable_support",                   with_support ? 1 : 0 },
        { "support_type",                     "tree(auto)" },
        // tree(auto) resolves the default style to organic, which is what an unset project gets.
        { "support_style",                    "default" },
        { "support_threshold_angle",          30 },
        // Carried in the config, as a project that had it on does. Organic's layer grid is the object's
        // layers either way; the 0.2 mm profile case below says what that means for the gap.
        { "independent_support_layer_height", 1 },
        { "support_top_z_distance",           gap },
        { "support_interface_top_layers",     2 },
        // Relative extruder addressing needs a reset at each layer, as validate() points out.
        { "before_layer_change_gcode",        "G92 E0" },
    });
    config.set_deserialize_strict(extra);
    print.apply(model, config);
    REQUIRE(print.validate().string.empty());
    print.process();
}

// A gap narrower than the nominal layer height is reachable only because the layers there are thinner: the
// contact is the highest object layer whose top still leaves the requested distance under the owning
// layer's bottom, and on a 0.1 mm section that layer is one 0.1 mm step down. Both requests here leave a
// 0.05 mm remainder above that layer, below the profile's 0.07 mm minimum, so no single finishing layer
// fits on top of it. The graded band instead replaces the top interface slabs with falling layers that are
// all printable and end at the requested Z. Quantising the gap to `layer_height` instead would put every
// request below 0.2 on the same 0.2 mm layer - the "0.12 comes out as 0.2" shape.
//
// What this adds over "An organic top gap keeps a variable layer height profile's support layers on its
// heights": that case keeps the requested gap at or above the nominal layer height and asserts the layer
// heights are not bent to reach it. This one requests a gap below the nominal, so the contact has to be
// placed on a sub-nominal layer.
TEST_CASE("An organic top gap follows a variable layer height below the nominal layer height", "[TreeSupportOrganicGap]")
{
    // 0.2 mm up to z = 15 and 0.1 mm above it, so the layers under the overhang are thinner than the
    // nominal layer height. The upper plate of two_tier_mesh() starts at z = 16.0, its underside being the
    // overhang face. The profile is resampled, so the layer Zs are not 15.1 / 15.2 / ...: every expectation
    // below is derived from the stack the slice actually produced.
    const std::vector<double> profile { 0., 0.2, 15.0, 0.1, 19.0, 0.1 };
    const double              gap     = GENERATE(0.05, 0.15);
    INFO("support_top_z_distance=" << gap);

    Slic3r::Print supported;
    Slic3r::Print unsupported;
    slice_with_layer_height_profile(supported, profile, gap);
    slice_with_layer_height_profile(unsupported, profile, gap, false);

    const PrintObject &po       = *supported.objects().front();
    const PrintObject &po_plain = *unsupported.objects().front();
    REQUIRE(po.layer_count() == po_plain.layer_count());

    // The support left the object's stack - Z, height and slice plane - exactly as the same print without
    // support had it.
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        const Layer &plain = *po_plain.get_layer(i);
        INFO("object layer " << i);
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(plain.print_z, 1e-12));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(plain.height, 1e-12));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(plain.slice_z, 1e-12));
    }

    // The slicer prints the whole slab of the layer that owns the plate, so the plane the gap is measured
    // from is that layer's bottom - not the plate's mesh face, which can sit anywhere inside the slab.
    const double            layer_bottom = plate_underside_z(po);
    const ContactExpectation expected   = expected_contact(po, layer_bottom, gap, 2);
    const Layer            *grid_layer = top_contact_layer(po, layer_bottom, gap);
    REQUIRE(grid_layer != nullptr);
    CHECK_THAT(grid_layer->print_z, Catch::Matchers::WithinAbs(expected.grid_top, 1e-9));

    // The premise this case rests on: the layer the gap has to clear is thinner than the nominal layer
    // height, so the contact can sit closer to the face than one nominal layer. If the resampling stopped
    // producing such a layer, the case would only prove that a 0.2 mm grid quantises to 0.2 - fail here
    // instead of passing on that.
    const Layer *above = layer_above(po, *grid_layer);
    REQUIRE(above != nullptr);
    REQUIRE(above->height < 0.2 - 1e-6);

    const SupportLayer *contact = support_layer_at(po, expected.top);
    REQUIRE(contact != nullptr);
    REQUIRE(contact->has_extrusions());
    // Nothing is printed above the contact: it is the top of the support stack under this face, not just
    // the last layer of a list.
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions()) {
            INFO("support layer print_z " << layer->print_z << " above the contact " << contact->print_z);
            CHECK(layer->print_z <= contact->print_z + 1e-9);
        }

    const double actual_gap = layer_bottom - contact->print_z;
    INFO("contact print_z " << contact->print_z << " expected " << expected.top << " = gap " << actual_gap
         << " contact layer height " << contact->height << " grid top " << expected.grid_top
         << " exact " << expected.exact);
    CHECK_THAT(contact->print_z, Catch::Matchers::WithinAbs(expected.top, 1e-9));
    // At least the requested distance. When the profile can print the remainder it is exactly the request;
    // when it cannot, the overshoot is bounded by the step to the next object layer that is really there.
    CHECK(actual_gap >= gap - 1e-9);
    if (expected.exact) {
        // The printed gap is the requested one, up to the micron the exact layer's Z is floored to.
        check_exact_gap(actual_gap, gap);
        // A band layer prints its planned height; a single finishing layer prints the remainder above the
        // contact layer; a single replacement layer prints the whole replaced slab and is only bounded.
        if (expected.band_layers > 0)
            CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
        else if (! expected.replacement)
            CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
        else
            CHECK(contact->height >= po.slicing_parameters().min_layer_height - EPSILON);
        // A request below 0.2 still gives less than 0.2 of air when the profile can print the remainder:
        // the contact is the thin layer at the requested Z, not an upward quantisation to the nominal
        // 0.2 mm layer height. Only an exact placement can claim this - when the minimum layer height
        // refuses the remainder the contact stays on the whole object layer below the requested Z and the
        // gap is wider by up to that layer's step, which the else branch bounds.
        CHECK(actual_gap < 0.2 - 1e-6);
    } else {
        CHECK(actual_gap < gap + (above->print_z - contact->print_z) + 1e-9);
    }
    CHECK(grid_layer->height < 0.2 - 1e-6);

    // The 0.1 mm grid layers are printed as 0.1; the one thin contact layer, if any, as the remainder it
    // covers - base paths and interface alike.
    const size_t paths_checked = check_support_layers_on_object_grid(po, expected);
    REQUIRE(paths_checked > 0);
}

// The settings of a reported project in the small: support_top_z_distance 0.12 on a 0.2 mm profile,
// tree(auto) with the default style - organic - and independent_support_layer_height on. The object's
// 0.2 mm layers are untouched; with three top interface layers the graded band replaces the top three
// interface slabs (0.68 mm deep) and prints three falling layers 0.246666 / 0.226667 / 0.206667 mm, so the
// printed air gap is the 0.12 the config asked for rather than a whole object layer, and the old single
// 0.08 mm finishing layer no longer exists.
//
// independent_support_layer_height is set here because a reported project that had it on carries it in
// its config, and organic honours it: the top contact may be finished by an output layer of its own when
// it is on, while off keeps every support layer on the object grid. Slicing's layer synchronized gap
// processing reads the same key (it decides whether the top, bottom and raft gaps are rounded to whole
// object layers, and the Cura derived support planner plans on those gaps); none of that moves the organic
// grid, whose branch/collision index stays the object's layer stack. The GUI does not offer the setting
// for organic yet ("Independent support layer height is unavailable for organic tree supports"), so this
// case pins the core behaviour only.
//
// What this case covers: the raw millimetre in the config, the style routing to the organic generator, and
// that the gap stays exact below the nominal layer height. The two variable layer height cases ("... follows
// a variable layer height below the nominal layer height" and "... takes its contact from the layers a mixed
// profile produced") are the ones that separate the rules - a fix that scales the gap by the nominal layer
// height instead of following the actual stack lands on a different layer there.
//
// The numbers are this test's own mesh and config. A real project's slice depends on its geometry and its
// profile and is not reproducible from this repository.
TEST_CASE("A gap below the layer height is printed exactly on a 0.2 mm profile", "[TreeSupportOrganicGap]")
{
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "default", 30, 0, 0, {
        { "independent_support_layer_height", 1 },
        { "support_top_z_distance",           0.12 },
        { "support_interface_top_layers",     3 },
    });
    const PrintObject &po = *print.objects().front();

    // default + tree(auto) is the organic generator, the one that places the contact on the object's grid.
    Slic3r::SupportParameters support_params(po);
    CHECK(support_params.support_style == smsTreeOrganic);

    // The raw millimetre reaches the organic settings: it is not the round-to-whole-layers value the Cura
    // derived engines read from the same struct.
    Slic3r::TreeSupport3D::TreeSupportMeshGroupSettings mesh_settings(po);
    CHECK_THAT(mesh_settings.support_top_z_distance_mm, Catch::Matchers::WithinAbs(0.12, 1e-9));

    const double            layer_bottom = plate_underside_z(po);
    const ContactExpectation expected = expected_contact(po, layer_bottom, 0.12, 3);
    INFO("expected contact " << expected.top << " grid top " << expected.grid_top << " exact " << expected.exact
                             << " band layers " << expected.band_layers);
    REQUIRE(expected.exact);
    // The reported project asks for a 0.12 gap on a 0.2 mm profile with three top interface layers: the
    // graded band splits the top three interface slabs (0.68 mm deep) into three falling layers. The old
    // single-layer plan put one 0.08 mm layer on top of a 0.2 mm contact layer; that shape is gone.
    REQUIRE(expected.band_layers == 3);
    const double expected_heights[3] = { 0.246666, 0.226667, 0.206667 };
    REQUIRE(expected.band_heights.size() == 3);
    for (size_t i = 0; i < 3; ++ i)
        CHECK_THAT(expected.band_heights[i], Catch::Matchers::WithinAbs(expected_heights[i], 2e-6));

    const SupportLayer *contact = support_layer_at(po, expected.top);
    REQUIRE(contact != nullptr);
    REQUIRE(contact->has_extrusions());
    INFO("contact print_z " << contact->print_z << " = gap " << layer_bottom - contact->print_z
                            << " height " << contact->height);
    // The printed gap is the requested distance, up to the micron the exact layer's Z is floored to ...
    check_exact_gap(layer_bottom - contact->print_z, 0.12);
    // ... finished by the top band layer: the thinnest of the graded sequence, not the old 0.08 mm layer
    // and not an object layer's 0.2 mm.
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
    CHECK(std::abs(contact->height - 0.08) > 1e-3);
    CHECK(contact->height > 0.2);

    // Every band layer exists, is really printed, spans exactly its planned Z and carries a path height
    // that matches the material it lays down.
    for (size_t i = 0; i < 3; ++ i) {
        const SupportLayer *band_layer = support_layer_at(po, expected.band_print_zs[i]);
        INFO("band layer " << i << " print_z " << expected.band_print_zs[i]);
        REQUIRE(band_layer != nullptr);
        REQUIRE(band_layer->has_extrusions());
        CHECK_THAT(band_layer->height, Catch::Matchers::WithinAbs(expected_heights[i], 2e-6));
        CHECK_THAT(band_layer->height, Catch::Matchers::WithinAbs(band_layer->print_z - band_layer->bottom_z(), 1e-6));
        CHECK(object_layer_at(po, band_layer->print_z) == nullptr);
        CHECK(band_layer->height >= po.slicing_parameters().min_layer_height - EPSILON);
        CHECK(band_layer->height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
        for (const SupportPathRole &path : support_path_roles(*band_layer))
            CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(band_layer->height), 1e-6));
    }
}

// The same question on a profile that is not one uniform thin section under the face: 0.2 mm layers up to
// z = 15, a thin dip towards 0.1 mm, and back towards 0.2 mm at the face. The resampling spreads both
// transitions, so the grid under the face is a graded set of heights rather than a 0.1 or a 0.2 step, and
// the contact has to be the highest of those layers that keeps the gap - neither a copy of a nominal 0.2 mm
// grid nor a fixed 0.1 mm one.
TEST_CASE("An organic top gap takes its contact from the layers a mixed profile produced", "[TreeSupportOrganicGap]")
{
    const std::vector<double> profile { 0., 0.2, 15.0, 0.1, 15.9, 0.2, 19.0, 0.2 };
    const double              gap     = GENERATE(0.05, 0.15);
    INFO("support_top_z_distance=" << gap);

    Slic3r::Print print;
    slice_with_layer_height_profile(print, profile, gap);
    const PrintObject &po = *print.objects().front();

    // The gap is measured from the bottom of the object layer that owns the plate, and this graded profile
    // puts that bottom below the mesh face at 16.0 rather than on it: the plate's underside sits inside the
    // layer's slab, so the layer's own bottom - derived from the stack, not assumed - is the plane.
    const double            layer_bottom = plate_underside_z(po);
    const ContactExpectation expected   = expected_contact(po, layer_bottom, gap, 2);
    const Layer            *grid_layer = top_contact_layer(po, layer_bottom, gap);
    REQUIRE(grid_layer != nullptr);
    CHECK_THAT(grid_layer->print_z, Catch::Matchers::WithinAbs(expected.grid_top, 1e-9));

    // The premise: the layer spanning the face is a nominal one, the contact layer under it is thinner, and
    // it is not the 0.1 mm of the dip either. Without all three this case could pass on a uniform grid.
    const Layer *below_face = top_contact_layer(po, layer_bottom, 0.);
    REQUIRE(below_face != nullptr);
    const Layer *face_layer = layer_above(po, *below_face);
    REQUIRE(face_layer != nullptr);
    CHECK(face_layer->height > 0.195);
    REQUIRE(grid_layer->height < 0.195);
    CHECK(grid_layer->height > 0.1 + 1e-6);

    const Layer *above = layer_above(po, *grid_layer);
    REQUIRE(above != nullptr);

    const SupportLayer *contact = support_layer_at(po, expected.top);
    REQUIRE(contact != nullptr);
    REQUIRE(contact->has_extrusions());
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions()) {
            INFO("support layer print_z " << layer->print_z << " above the contact " << contact->print_z);
            CHECK(layer->print_z <= contact->print_z + 1e-9);
        }

    const double actual_gap = layer_bottom - contact->print_z;
    INFO("contact print_z " << contact->print_z << " expected " << expected.top << " = gap " << actual_gap
         << " contact layer height " << contact->height << " exact " << expected.exact);
    CHECK_THAT(contact->print_z, Catch::Matchers::WithinAbs(expected.top, 1e-9));
    // At least the requested distance; exactly it whenever the profile can print the remainder, and otherwise
    // bounded by the step to the next object layer that is really there.
    CHECK(actual_gap >= gap - 1e-9);
    if (expected.exact)
        check_exact_gap(actual_gap, gap);
    else
        CHECK(actual_gap < gap + (above->print_z - contact->print_z) + 1e-9);

    const size_t paths_checked = check_support_layers_on_object_grid(po, expected);
    REQUIRE(paths_checked > 0);
}

// tree_slim does not go through the organic grid - generate_tree_support_3D() runs for smsTreeOrganic
// only - so the organic contact placement must leave it alone. With independent_support_layer_height
// off the Cura derived planner keeps its support layers on the object's grid, so the control is: the
// grid stays a verbatim copy of the object layers and every support layer prints one of those heights.
TEST_CASE("A tree_slim print keeps its own support layer heights", "[TreeSupportOrganicGap]")
{
    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "tree_slim", 30, 0, 0, {
        // The layer synchronised mode: tree_slim then plans one support layer per object layer, so a
        // height that is not the object's could only come from the organic gap logic.
        { "independent_support_layer_height", 0 },
        { "support_top_z_distance",           0.3 },
        { "support_interface_top_layers",     2 },
    });
    const PrintObject &po = *print.objects().front();
    REQUIRE(! po.support_layers().empty());

    // The grid is the object's layer stack, whatever the gap: no organic contact logic writes into it.
    using namespace Slic3r::TreeSupport3D;
    TreeSupportMeshGroupSettings mesh_settings(po);
    REQUIRE(mesh_settings.layer_grid.size() == size_t(po.layer_count()));
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        INFO("layer " << i);
        CHECK_THAT(mesh_settings.layer_grid.z(LayerIndex(i)), Catch::Matchers::WithinAbs(layer.print_z, 1e-9));
        CHECK_THAT(mesh_settings.layer_grid.h(LayerIndex(i)), Catch::Matchers::WithinAbs(layer.height, 1e-12));
        CHECK_THAT(mesh_settings.layer_grid.bottom_z(LayerIndex(i)),
                   Catch::Matchers::WithinAbs(layer.print_z - layer.height, 1e-12));
    }

    // Every support layer sits on an object layer Z and prints that layer's height - the same property
    // the organic generator has to keep, reached by its own planner rather than by the organic grid.
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height);
        const auto it = std::find_if(po.layers().begin(), po.layers().end(),
            [&layer](const Layer *object_layer) { return std::abs(object_layer->print_z - layer->print_z) < 1e-9; });
        CHECK(it != po.layers().end());
        if (it == po.layers().end())
            continue;
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs((*it)->height, 1e-12));
    }
}


// A layer's slices are taken at its mid-plane, so the overhang area of a layer is caused by a face that
// lies in the slab of the layer *below* it: with 0.4 mm layers and a plate starting at 15.9, only the
// layer 16.0 .. 16.4 sees the plate, and its face sits inside 15.6 .. 16.0. The reported face therefore
// has to be searched in that slab; a window narrowed to the area's own slab finds nothing. A face further
// down belongs to a different overhang and must not be taken. The face is reported on the contact, not
// used for the gap: that is measured from the bottom of the layer the area belongs to.
TEST_CASE("The overhang face is searched in the slab of the layer below the area's layer", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    // Two shelves sharing one XY footprint: the plate whose underside at 15.9 is the face of the area,
    // and a second shelf at 15.1, a whole layer further down, whose underside is a different overhang.
    TriangleMesh mesh = make_cube(10.f, 10.f, 0.1f);
    mesh.translate(0.f, 0.f, 15.1f);
    TriangleMesh face_plate = make_cube(10.f, 10.f, 0.1f);
    face_plate.translate(0.f, 0.f, 15.9f);
    mesh.merge(face_plate);

    // A 0.4 mm grid: layer 40 tops out at 16.4 and starts at 16.0, so the face at 15.9 lies in the slab
    // (15.6, 16.0] of layer 39.
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 50; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.4;
        entry.height        = 0.4;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }

    OverhangFacetZIndex facets;
    facets.build(mesh);
    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(10., 0.),
                                   Point::new_scale(10., 10.), Point::new_scale(0., 10.) } } };

    // The face is still found and reported ... the contact itself is placed from the bottom of the layer
    // the area belongs to (16.0), not from the face inside the layer below.
    const OverhangContact contact = place_overhang_contact(grid, 40, mesh, facets, area, 0.2);
    REQUIRE(contact.face_z.has_value());
    // The mesh is a float mesh, so the face carries its vertex precision.
    CHECK_THAT(*contact.face_z, Catch::Matchers::WithinAbs(15.9, 1e-4));
    // 16.0 - 0.2 asks for 15.8: the contact layer is layer 38 at 15.6, finished by a thin layer at 15.8.
    CHECK(contact.contact_layer == 38);
    CHECK_THAT(grid.z(contact.contact_layer), Catch::Matchers::WithinAbs(15.6, 1e-4));
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(15.8, 1e-4));
    CHECK_THAT(grid.bottom_z(40) - grid.z(contact.contact_layer), Catch::Matchers::WithinAbs(0.4, 1e-4));
    // The lower shelf sits below the window of the area, so it never becomes this area's face ...
    CHECK_THAT(*overhang_face_z(mesh, facets, area, grid.bottom_z(38), grid.z(39)), Catch::Matchers::WithinAbs(15.9, 1e-4));
    // ... while a window that starts at the area's own layer bottom does not see the real face at all.
    CHECK_FALSE(overhang_face_z(mesh, facets, area, grid.bottom_z(40), grid.z(40)).has_value());
}

// A sloped face can cross the whole search window while its lowest vertex lies below it. Such a facet is
// a candidate - its Z range overlaps the window - and what it contributes is the window bottom, the lowest
// Z its face inside the window can have. The gap itself is measured from the layer bottom, so it is kept
// even here; the reported face is a lower bound of the slope, not the plane that places the contact. The
// case that a *higher* face of the same area could stand in for the slope is the next test's.
TEST_CASE("A sloped overhang face below the search window still keeps the requested gap", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    // One down facing triangle: 16.2 at the origin, 15.0 at y = 10 and 16.0 at x = 10. Its lowest vertex
    // is below the slab the area's layer searches, the facet itself reaches up into it.
    TriangleMesh mesh(std::vector<Vec3f>{ Vec3f(0.f, 0.f, 16.2f), Vec3f(0.f, 10.f, 15.0f), Vec3f(10.f, 0.f, 16.f) },
                      std::vector<Vec3i32>{ Vec3i32(0, 1, 2) });

    // 0.4 mm layers: layer 40 tops out at 16.4, so the face of its area is searched in (15.6, 16.4].
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 50; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.4;
        entry.height        = 0.4;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    const double window_lo = grid.bottom_z(39);
    REQUIRE_THAT(window_lo, Catch::Matchers::WithinAbs(15.6, 1e-9));
    // The premise of the case: the facet's lowest vertex is outside the window it spans.
    REQUIRE(15.0 < window_lo);

    OverhangFacetZIndex facets;
    facets.build(mesh);
    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(2., 0.),
                                   Point::new_scale(2., 2.), Point::new_scale(0., 2.) } } };

    const std::vector<TreeSupportLayerGrid::Entry> before = grid.entries;
    constexpr double                               requested = 0.4;
    const OverhangContact contact = place_overhang_contact(grid, 40, mesh, facets, area, requested);
    REQUIRE(contact.contact_layer >= 1);

    // The contact is one of the grid's own layers, printed at that layer's height: no remainder of the
    // gap became a Z or a layer height.
    const TreeSupportLayerGrid::Entry *entry = grid_entry_at(grid, grid.z(contact.contact_layer));
    REQUIRE(entry != nullptr);
    CHECK_THAT(entry->height, Catch::Matchers::WithinAbs(0.4, 1e-12));
    CHECK_THAT(grid.z(contact.contact_layer) - grid.bottom_z(contact.contact_layer),
               Catch::Matchers::WithinAbs(0.4, 1e-12));
    REQUIRE(grid.entries.size() == before.size());
    for (size_t i = 0; i < before.size(); ++ i) {
        INFO("grid layer " << i);
        CHECK_THAT(grid.entries[i].print_z, Catch::Matchers::WithinAbs(before[i].print_z, 1e-12));
        CHECK_THAT(grid.entries[i].bottom_z, Catch::Matchers::WithinAbs(before[i].bottom_z, 1e-12));
        CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(before[i].height, 1e-12));
    }

    // The contact stays on the layer the gap from the layer bottom lands on: 16.0 - 0.4 = 15.6 is a grid
    // top, so no extra layer is created. The air gap above the layer bottom is the requested distance.
    // The facet is still found and reported, as the window bottom it spans - the coverage this case is
    // named for: a facet whose lowest vertex is outside the window must not be dropped.
    INFO("contact print_z " << grid.z(contact.contact_layer) << " contact top " << contact.contact_top_z);
    REQUIRE(contact.face_z.has_value());
    CHECK_THAT(*contact.face_z, Catch::Matchers::WithinAbs(15.6, 1e-4));
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(15.6, 1e-9));
    CHECK(grid.bottom_z(40) - contact.contact_top_z >= requested - 1e-9);
}

// A raft is not part of the layered object: its layers are thicker (0.3 on a 0.2 mm profile) and it is
// not a stack the branch grows along, so letting them into the layer counts would shorten every count
// and change the support of every existing raft print. The counts keep the fixed layer values, and the
// support layers still sit on the grid the raft and the object layers form together.
TEST_CASE("An organic raft keeps the layer counts of the object's own layers", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    const TriangleMesh mesh = two_tier_mesh();
    auto               slice = [&mesh](Slic3r::Print &print, int raft_layers) {
        slice_with_tree_support(mesh, print, "organic", 30, 0, raft_layers, {
            { "support_top_z_distance",       0.2 },
            { "support_interface_top_layers", 2 },
        });
    };

    Slic3r::Print rafted;
    Slic3r::Print plain;
    slice(rafted, 2);
    slice(plain, 0);

    const PrintObject            &po            = *rafted.objects().front();
    const PrintObject            &po_plain      = *plain.objects().front();
    TreeSupportMeshGroupSettings  mesh_settings(po);
    TreeSupportMeshGroupSettings  mesh_settings_plain(po_plain);
    REQUIRE(mesh_settings.layer_grid.raft_layers > 0);
    // The case is really exercised: a raft layer is thicker than the object's 0.2 mm layers, so a count
    // that walked through it would come out shorter.
    double thickest_raft_layer = 0.;
    for (size_t i = 0; i < mesh_settings.layer_grid.raft_layers; ++ i)
        thickest_raft_layer = std::max(thickest_raft_layer, mesh_settings.layer_grid.entries[i].height);
    CHECK(thickest_raft_layer > 0.2 + 1e-9);

    TreeSupportSettings config(mesh_settings, po.slicing_parameters());
    TreeSupportSettings config_plain(mesh_settings_plain, po_plain.slicing_parameters());

    // Machine readable control against the fixed layer height formulas the grid replaced.
    CHECK(config.layer_start_bp_radius ==
          LayerIndex((config.bp_radius - config.branch_radius) / config.bp_radius_increase_per_layer));
    check_counts_unchanged(config, config_plain);

    // Every support layer prints a layer of that grid, at that layer's own height - the raft layers
    // included, and never a gap remainder.
    REQUIRE(! po.support_layers().empty());
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height);
        const TreeSupportLayerGrid::Entry *entry = grid_entry_at(mesh_settings.layer_grid, layer->print_z);
        REQUIRE(entry != nullptr);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(entry->height, 1e-12));
    }
}

// The first object layer is printed thicker for bed adhesion - a first layer setting, not a variable
// layer height - so it must not move the layer counts either. The object keeps its own 0.32 / 0.2
// layers, untouched by the support, and every support layer prints one of them.
TEST_CASE("A thicker first layer keeps the organic layer counts", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    const TriangleMesh mesh = two_tier_mesh();
    auto               slice = [&mesh](Slic3r::Print &print, double first_layer_height, int support) {
        slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
            { "enable_support",               support },
            { "initial_layer_print_height",   first_layer_height },
            { "support_top_z_distance",       0.2 },
            { "support_interface_top_layers", 2 },
        });
    };

    Slic3r::Print thick;
    Slic3r::Print thick_plain;
    Slic3r::Print uniform;
    slice(thick, 0.32, 1);
    slice(thick_plain, 0.32, 0);
    slice(uniform, 0.2, 1);

    const PrintObject            &po       = *thick.objects().front();
    const PrintObject            &po_plain = *thick_plain.objects().front();
    TreeSupportMeshGroupSettings  mesh_settings(po);
    TreeSupportMeshGroupSettings  mesh_settings_uniform(*uniform.objects().front());

    // The case is really exercised: the first layer is thicker than the regular ones.
    REQUIRE(po.layer_count() > 1);
    CHECK_THAT(po.get_layer(0)->height, Catch::Matchers::WithinAbs(0.32, 1e-9));
    CHECK(po.get_layer(1)->height < 0.32 - 1e-9);

    TreeSupportSettings config(mesh_settings, po.slicing_parameters());
    TreeSupportSettings config_uniform(mesh_settings_uniform, uniform.objects().front()->slicing_parameters());
    CHECK(config.layer_start_bp_radius ==
          LayerIndex((config.bp_radius - config.branch_radius) / config.bp_radius_increase_per_layer));
    check_counts_unchanged(config, config_uniform);

    // The support does not touch the object's layer stack ...
    REQUIRE(po.layer_count() == po_plain.layer_count());
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        INFO("object layer " << i);
        CHECK_THAT(po.get_layer(i)->print_z, Catch::Matchers::WithinAbs(po_plain.get_layer(i)->print_z, 1e-12));
        CHECK_THAT(po.get_layer(i)->height, Catch::Matchers::WithinAbs(po_plain.get_layer(i)->height, 1e-12));
    }
    // ... and every support layer prints one of those layers at its height: the first layer's 0.32 mm
    // shifts the whole stack, so the plate's owning layer starts at 15.92 and the requested 0.2 lands on
    // the top of the layer whose print_z is 15.72 (0.32 + 77 * 0.2) - the contact is that whole layer, no
    // remainder layer is printed.
    REQUIRE(! po.support_layers().empty());
    const double            layer_bottom = plate_underside_z(po);
    const ContactExpectation expected     = expected_contact(po, layer_bottom, 0.2);
    size_t                   thin_layers = 0;
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " expected contact " << expected.top << " exact " << expected.exact);
        if (expected.exact && std::abs(layer->print_z - expected.top) < 1e-9) {
            ++ thin_layers;
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
            continue;
        }
        const Layer *object_layer = object_layer_at(po, layer->print_z);
        REQUIRE(object_layer != nullptr);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(object_layer->height, 1e-12));
    }
    CHECK(thin_layers == (expected.exact ? 1u : 0u));
}

// One overhang area can hold two downward faces at different heights: a slope whose lowest vertex sits
// below the window the layer searches, and a higher face of the very same area whose vertex sits inside
// it. Indexing the facets by their lowest vertex alone dropped the slope and kept the higher face, so the
// contact reported a surface that is not the lowest one over the area. The candidates are now the facets
// whose Z range *overlaps* the window, so the lower face wins. The contact itself is placed from the
// object layer's bottom, and this case checks that the higher face does not move that either.
TEST_CASE("A higher face of the same overhang area does not lift the contact above the slope crossing the window",
          "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    // The slope reaches from 15.0 at y = 10 up to 16.2 at the origin, and over the area (0, 0) .. (2, 2)
    // its face drops to 16.2 - 0.02 * 2 - 0.12 * 2 = 15.92. The two triangles at 16.1 are a down facing
    // shelf over the same XY, well above the relevant part of the slope.
    const TriangleMesh mesh(
        std::vector<Vec3f>{ { 0.f, 0.f, 16.2f }, { 0.f, 10.f, 15.0f }, { 10.f, 0.f, 16.f },
                            { 0.f, 0.f, 16.1f }, { 0.f, 2.f, 16.1f }, { 2.f, 2.f, 16.1f },
                            { 0.f, 0.f, 16.1f }, { 2.f, 2.f, 16.1f }, { 2.f, 0.f, 16.1f } },
        std::vector<Vec3i32>{ { 0, 1, 2 }, { 3, 4, 5 }, { 6, 7, 8 } });

    // 0.4 mm layers: layer 40 tops out at 16.4 and starts at 16.0, so the window it searches is
    // [15.6, 16.4] and the slope's own lowest vertex at 15.0 lies below it.
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 50; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.4;
        entry.height        = 0.4;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    const double window_lo = grid.bottom_z(39);
    REQUIRE_THAT(window_lo, Catch::Matchers::WithinAbs(15.6, 1e-9));
    // The premise of the case: the slope's lowest vertex is outside the window, the shelf's is inside it.
    REQUIRE(15.0 < window_lo);
    REQUIRE(16.1 > window_lo);

    OverhangFacetZIndex facets;
    facets.build(mesh);
    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(2., 0.),
                                   Point::new_scale(2., 2.), Point::new_scale(0., 2.) } } };
    const double   slope_face_over_area = 16.2 - 0.02 * 2. - 0.12 * 2.;

    const std::vector<TreeSupportLayerGrid::Entry> before = grid.entries;
    constexpr double                               requested = 0.4;
    const OverhangContact contact = place_overhang_contact(grid, 40, mesh, facets, area, requested);
    REQUIRE(contact.face_z.has_value());
    INFO("reported face " << *contact.face_z << " slope face over the area " << slope_face_over_area
                          << " contact " << grid.z(contact.contact_layer));

    // The reported face is no higher than the surface the slope holds over the area, and it is not the
    // shelf's 16.1: taking that one is what reported the wrong surface.
    CHECK(*contact.face_z <= slope_face_over_area + 1e-6);
    CHECK(*contact.face_z < 16.1 - 1e-6);
    // The contact is one of the grid's own layers, at that layer's height.
    REQUIRE(contact.contact_layer >= 1);
    REQUIRE(grid_entry_at(grid, grid.z(contact.contact_layer)) != nullptr);
    CHECK_THAT(grid.z(contact.contact_layer) - grid.bottom_z(contact.contact_layer),
               Catch::Matchers::WithinAbs(0.4, 1e-12));
    // The contact is placed from the area's layer bottom (16.0), not from the slope face at 15.92: the gap
    // above the boundary the layer's material starts at is exactly the requested 0.4. The face sits 0.08
    // below that boundary, so the air under it is that much shorter - the face is reported, not used.
    CHECK(contact.contact_layer == 38);
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(15.6, 1e-9));
    CHECK(grid.bottom_z(40) - contact.contact_top_z >= requested - 1e-9);
    // No gap remainder became a Z or a layer height anywhere in the grid.
    REQUIRE(grid.entries.size() == before.size());
    for (size_t i = 0; i < before.size(); ++ i) {
        INFO("grid layer " << i);
        CHECK_THAT(grid.entries[i].print_z, Catch::Matchers::WithinAbs(before[i].print_z, 1e-12));
        CHECK_THAT(grid.entries[i].bottom_z, Catch::Matchers::WithinAbs(before[i].bottom_z, 1e-12));
        CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(before[i].height, 1e-12));
    }
}

// The same property on a real model and through the real pipeline: a prism whose underside is a shallow
// slope (5.7 degrees below horizontal) that runs into a horizontal shelf 0.35 mm above where the slope
// leaves the layer below. With 0.4 mm layers the overhang area of one layer covers both faces - the
// slope's portion and the whole shelf - so the gap must be measured from the layer that owns both, not
// from one of the faces.
//
// The numbers are derived from the settings, not measured: the layer below is expanded by
// layer_height / tan(31 deg) = 0.666 before the slices are differenced, so the area of the layer whose
// slice is at 3.4 starts at x = 10 + 0.666, where the slope (z = 2 + 0.1 * x) is at 3.067; the shelf is at
// 3.35. That layer spans 3.2 .. 3.6, so its bottom - where its material starts - is 3.2, and a 0.4 gap
// asks for a top at 2.8, exactly a layer top. The faces over the area run from 3.067 to 3.35, i.e. up to
// 0.133 below that bottom; the air under them is correspondingly shorter than the requested gap, which is
// the layer's own overhang and not a placement error (the layer prints its whole slab from 3.2 up).
TEST_CASE("A shallow slope sharing its overhang area with a shelf keeps the requested top gap", "[TreeSupportOrganicGap]")
{
    const TriangleMesh mesh = sloped_shelf_mesh();
    constexpr double   gap  = 0.4;

    Slic3r::Model         model;
    Slic3r::ModelObject  *object = model.add_object();
    object->name = "sloped_shelf.stl";
    object->add_volume(mesh);
    // No instance offset: the Zs this test asserts are the mesh's own.
    object->add_instance();
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "enable_support",               1 },
        { "support_type",                 "tree(auto)" },
        { "support_style",                "organic" },
        { "support_threshold_angle",      30 },
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
        { "layer_height",                 0.4 },
        { "initial_layer_print_height",   0.4 },
        // A 0.4 mm layer has to be thinner than every extrusion width, as validate() points out, so the
        // print runs a 0.6 mm nozzle instead of the default one.
        { "nozzle_diameter",              "0.6" },
        // Relative extruder addressing needs a reset at each layer, as validate() points out.
        { "before_layer_change_gcode",    "G92 E0" },
    });
    Slic3r::Print print;
    print.apply(model, config);
    const std::string validation = print.validate().string;
    INFO("validate: " << validation);
    REQUIRE(validation.empty());
    print.process();

    const PrintObject &po = *print.objects().front();
    // The top contact of the highest overhang is the highest support layer that carries fill.
    const SupportLayer *contact = nullptr;
    for (const SupportLayer *layer : po.support_layers()) {
        Points points;
        layer->support_fills.collect_points(points);
        if (! points.empty() && (contact == nullptr || layer->print_z > contact->print_z))
            contact = layer;
    }
    REQUIRE(contact != nullptr);
    INFO("contact print_z " << contact->print_z << " height " << contact->height);

    // The contact is one of the object's own layers, never a Z of its own and never a gap remainder.
    CHECK_THAT(contact->print_z - 0.4,
               Catch::Matchers::WithinAbs(std::round((contact->print_z - 0.4) / 0.4) * 0.4, 1e-9));
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(0.4, 1e-9));

    // The plane the contact was placed from: the bottom of the object layer that owns the area, derived
    // from the slice stack and the lowest face over the area (the slope at the lower edge of the area).
    const double area_edge_x        = 10. + 0.4 / std::tan(M_PI * 31. / 180.);
    const double slope_face_at_edge = 2. + 0.1 * area_edge_x;
    INFO("slope face at the area edge " << slope_face_at_edge);
    const std::optional<double> layer_bottom = owning_layer_bottom(po, slope_face_at_edge);
    REQUIRE(layer_bottom.has_value());
    INFO("owning layer bottom " << *layer_bottom << " contact " << contact->print_z);
    CHECK_THAT(*layer_bottom, Catch::Matchers::WithinAbs(3.2, 1e-6));
    // The requested gap above the boundary the layer's material starts at ...
    CHECK_THAT(contact->print_z, Catch::Matchers::WithinAbs(*layer_bottom - gap, 1e-6));
    CHECK(*layer_bottom - contact->print_z >= gap - 1e-6);
    // ... and not taken from the slope's face, which would place it a whole layer lower (2.4).
    CHECK(contact->print_z > slope_face_at_edge - gap + 1e-6);

    // The same statement per support point, measured against that boundary instead of the mesh face: no
    // point of the contact may sit closer than the requested gap below where its layer's material starts.
    // The slices live in the print frame, which is the mesh frame moved onto the bed, so the shift between
    // the two is taken from the slices of a layer that spans the whole footprint instead of being assumed.
    const BoundingBox  slices_bb  = get_extents(po.get_layer(8)->lslices);
    const BoundingBoxf3 mesh_bb   = mesh.bounding_box();
    const double       shift_x    = unscaled(slices_bb.min.x()) - double(mesh_bb.min.x());
    const double       shift_y    = unscaled(slices_bb.min.y()) - double(mesh_bb.min.y());
    INFO("print frame shift " << shift_x << ", " << shift_y);
    Points points;
    contact->support_fills.collect_points(points);
    REQUIRE(! points.empty());
    size_t                checked = 0;
    std::optional<double> lowest_face;
    for (const Point &p : points) {
        const double                x    = unscaled(p.x()) - shift_x;
        const double                y    = unscaled(p.y()) - shift_y;
        const std::optional<double> face = face_above(mesh, x, y, contact->print_z + 1e-6);
        if (! face)
            continue;
        ++ checked;
        if (! lowest_face || *face < *lowest_face)
            lowest_face = *face;
        const std::optional<double> owning = owning_layer_bottom(po, *face);
        INFO("support point " << x << ", " << y << " at " << contact->print_z << " under " << *face
                              << " owning layer bottom " << (owning ? *owning : -1.));
        CHECK(owning.has_value());
        if (owning)
            CHECK(*owning - contact->print_z >= gap - 1e-6);
        // A face can sit up to half a layer below that bottom (the area of a layer spans its own slab), so
        // the air under the CAD surface is at most that much shorter than the requested gap.
        CHECK(*face - contact->print_z >= gap - 0.5 * contact->height - 1e-6);
    }
    // The loop has to have looked at points under the slope, not only under the shelf, or the assertion
    // above says nothing about this case.
    REQUIRE(checked > 10);
    REQUIRE(lowest_face.has_value());
    INFO("lowest face above the contact " << *lowest_face);
    CHECK(*lowest_face < 3.35 - 1e-6);
}

// A belt print slices its mesh in the frame `trafo_sliced()` describes - belt rotation and min-Z lift
// included - and adds `belt_global_z_offset()` to `Layer::print_z` only afterwards (PrintObject::slice()).
// The organic layer grid is built from those layers with that offset removed (TreeSupportMeshGroupSettings
// ::build_layer_grid()), so the transformed mesh and the grid are in one and the same frame and the
// overhang search must not convert between them. This runs the whole pipeline on a belt printer, where the
// offset is not zero, and measures the gap under every point of the contact against the mesh.
// The belt fixture: two_tier_mesh() on a 45 degree belt printer, with and without organic support.
// Returns what the generator printed to stdout, i.e. the support diagnostics.
std::string slice_belt_two_tier(Slic3r::Print &print, const TriangleMesh &mesh, const bool with_support, const double gap,
                                std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> extra = {})
{

    Slic3r::Model        model;
    Slic3r::ModelObject *object = model.add_object();
    object->name = "two_tier.stl";
    object->add_volume(mesh);
    object->add_instance();
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "belt_printer",                 1 },
        { "belt_slice_rotation",          "x" },
        { "belt_slice_rotation_angle",    45 },
        { "gcode_remap_x",                "rev_x" },
        { "gcode_remap_y",                "pos_z" },
        { "gcode_remap_z",                "pos_y" },
        { "enable_support",               with_support ? 1 : 0 },
        { "support_type",                 "tree(auto)" },
        { "support_style",                "organic" },
        { "support_threshold_angle",      30 },
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
        { "layer_height",                 0.2 },
        { "initial_layer_print_height",   0.2 },
        { "skirt_loops",                  0 },
        { "z_hop",                        0 },
        { "machine_start_gcode",          "T[initial_tool]\n" },
        { "before_layer_change_gcode",    "G92 E0" },
    });
    config.set_deserialize_strict(extra);
    print.apply(model, config);
    const std::string validation = print.validate().string;
    INFO("validate: " << validation);
    REQUIRE(validation.empty());
    ScopedStdoutCapture capture;
    print.process();
    return capture.finish();
}

TEST_CASE("A belt print keeps the organic top gap it asked for", "[TreeSupportOrganicGap][belt]")
{
    // Move the part 40 mm further along the bed Y. The belt rotation is applied to the centered mesh
    // while the printable bed polygon is not rotated, so at the default placement the rotated slicing
    // frame of the part reaches y = -31 mm while the bed polygon starts at y = -15 mm: the leading
    // overhang strip (and the graded band planned for it) sits outside the printable area and the
    // existing bed intersection clips it away. Placing the part further back keeps the whole rotated
    // footprint inside the bed polygon so the band can print and the gap is finished exactly.
    TriangleMesh mesh = two_tier_mesh();
    mesh.translate(0.f, 40.f, 0.f);
    constexpr double  gap   = 0.25;


    Slic3r::Print     supported;
    Slic3r::Print     unsupported;
    const std::string diagnostics = slice_belt_two_tier(supported, mesh, true, gap);
    slice_belt_two_tier(unsupported, mesh, false, gap);
    CHECK(diagnostic_count(diagnostics) == 0);
    CHECK(critical_diagnostic_count(diagnostics) == 0);

    const PrintObject &po       = *supported.objects().front();
    const PrintObject &po_plain = *unsupported.objects().front();
    // The offset this regression is about: it must be there, and the frame the organic generator works in
    // must not carry it a second time.
    const double z_offset = po.belt_global_z_offset();
    INFO("belt global z offset " << z_offset);
    REQUIRE(std::abs(z_offset) > 0.1);

    // The object's layer stack is the slicing result, whatever the gap asks for.
    REQUIRE(po.layer_count() == po_plain.layer_count());
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        const Layer &plain = *po_plain.get_layer(i);
        INFO("object layer " << i << " z " << layer.print_z << " h " << layer.height
                             << " slice_z " << layer.slice_z);
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(plain.print_z, 1e-12));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(plain.height, 1e-12));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(plain.slice_z, 1e-12));
    }

    // The top contact: the highest support layer that carries fill. On a belt print the requested gap
    // does not have to land on a layer top either. Where two top interface layers exist under one overhang
    // a graded band replaces them and prints two falling layers; where only the contact roof exists the
    // single exact contact finishes the gap. Every off-grid layer is checked as part of such a stack.
    const SupportLayer *contact = nullptr;
    for (const SupportLayer *layer : po.support_layers()) {
        Points points;
        layer->support_fills.collect_points(points);
        if (! points.empty() && (contact == nullptr || layer->print_z > contact->print_z))
            contact = layer;
    }
    REQUIRE(contact != nullptr);
    INFO("contact print_z " << contact->print_z << " height " << contact->height);

    REQUIRE(! po.support_layers().empty());
    // Off-grid band layers: contiguous stacks that start on an object layer top, carry their own printed
    // height and never rise from bottom to top.
    const auto band_stacks = off_grid_band_stacks(po);
    size_t     off_grid_layers = 0;
    for (const auto &stack : band_stacks)
        off_grid_layers += stack.size();
    CHECK(off_grid_layers > 0);
    size_t base_paths = 0;
    for (const SupportLayer *layer : po.support_layers()) {
        const auto it = std::find_if(po.layers().begin(), po.layers().end(),
            [&layer](const Layer *object_layer) { return std::abs(object_layer->print_z - layer->print_z) < 1e-9; });
        INFO("support layer print_z " << layer->print_z << " height " << layer->height);
        if (it == po.layers().end())
            continue; // an off-grid layer of the graded band: validated by off_grid_band_stacks()
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs((*it)->height, 1e-12));
        for (const SupportPathRole &path : support_path_roles(*layer)) {
            INFO("support path role " << int(path.role) << " height " << path.height);
            CHECK(is_allowed_support_path_height(po, *layer, path.height));
            ++base_paths;
        }
    }
    REQUIRE(base_paths > 0);


    // The mesh in the frame it was sliced in. Applying `trafo_sliced()` puts the vertices in the frame of
    // `Layer::lslices`, and that frame carries the belt rotation but not the global offset the layers got
    // afterwards, so a support point's XY is a point of this mesh and the contact's local Z is its
    // print_z minus the offset.
    TriangleMesh sliced_mesh = mesh;
    sliced_mesh.transform(po.trafo_sliced());
    const double contact_local_z = contact->print_z - z_offset;
    INFO("contact local z " << contact_local_z);

    Points points;
    contact->support_fills.collect_points(points);
    REQUIRE(! points.empty());
    size_t                checked = 0;
    std::optional<double> lowest_face;
    for (const Point &p : points) {
        const double                x    = unscaled(p.x());
        const double                y    = unscaled(p.y());
        const std::optional<double> face = face_above(sliced_mesh, x, y, contact_local_z + 1e-6);
        if (! face)
            continue;
        ++ checked;
        if (! lowest_face || *face < *lowest_face)
            lowest_face = *face;
        // The plane the gap is measured from is the bottom of the object layer that owns this face. That
        // bottom is `print_z - height`, i.e. the object/support print frame - it carries the belt offset,
        // like the support layer Zs compared below - while the face itself is in the sliced frame, which
        // is why the lookup is done through `slice_z`.
        const std::optional<double> owning = owning_layer_bottom(po, *face);
        INFO("support point " << x << ", " << y << " at " << contact_local_z << " under " << *face
                              << " owning layer bottom " << (owning ? *owning : -1.)
                              << " gap " << (owning ? *owning - contact->print_z : -1.));
        CHECK(owning.has_value());
        if (owning)
            CHECK(*owning - contact->print_z >= gap - 1e-6);
    }
    // The mapping has to have found the mesh under the contact, or the assertion above says nothing.
    REQUIRE(checked > 10);
    REQUIRE(lowest_face.has_value());
    // The contact sits on a whole layer of the object, not on a Z of its own...
    const auto contact_layer = std::find_if(po.layers().begin(), po.layers().end(),
        [contact](const Layer *object_layer) { return std::abs(object_layer->print_z - contact->print_z) < 1e-9; });
    REQUIRE(contact_layer != po.layers().end());
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs((*contact_layer)->height, 1e-12));
    // ... and, measured against the lowest face above it, the gap can only look shorter by the amount that
    // face sits below the layer bottom (at most half a layer: the belt rotation tilts every face, so the
    // area of one layer is a strip whose faces are not at a single Z) and can look wider by a refused
    // remainder, at most one more layer.
    INFO("lowest face above the contact " << *lowest_face << " gap " << *lowest_face - contact_local_z);
    CHECK(*lowest_face - contact_local_z > gap - 0.5 * contact->height - 1e-6);
    CHECK(*lowest_face - contact_local_z < gap + 2. * contact->height + 1e-6);

    // The G-code is produced and carries the support: the print is not empty and its output is not
    // dropped. Its layer-height legend is not compared on a belt - the belt axis is machine Z, so the
    // legend carries machine-frame entries that are not layer heights - the heights are asserted above,
    // on the object layers and on every support path.
    const std::string gcode = Slic3r::Test::gcode(supported);
    REQUIRE(! gcode.empty());
    CHECK(gcode.find("; support") != std::string::npos);
    CHECK(! Slic3r::Test::gcode(unsupported).empty());
}

// The grid and the mesh the organic generator searches are in one frame: the grid stores each object
// layer's Z with `belt_global_z_offset()` removed (TreeSupportMeshGroupSettings::build_layer_grid()), and
// `trafo_sliced()` - the frame the layers were sliced in - does not carry that offset either, it is added
// to `Layer::print_z` only after slicing. This case pins the frame of the reported face: it sits exactly
// on the window bottom, as a uniform grid puts it, so a search window moved by the belt offset (negative on
// a lifted belt mesh) misses it. The contact itself is placed from the layer bottom and uses no mesh Z at
// all, so the synthetic face below that bottom - which a horizontal face cannot produce - does not pull it
// down any more; that is exactly the change this case pins down.
TEST_CASE("A belt Z offset does not shift the overhang search frame", "[TreeSupportOrganicGap][belt]")
{
    using namespace Slic3r::TreeSupport3D;

    // One down facing face at 15.6, over the area the layer's overhang covers.
    const TriangleMesh mesh(std::vector<Vec3f>{ { 0.f, 0.f, 15.6f }, { 0.f, 2.f, 15.6f }, { 2.f, 2.f, 15.6f },
                                                { 0.f, 0.f, 15.6f }, { 2.f, 2.f, 15.6f }, { 2.f, 0.f, 15.6f } },
                            std::vector<Vec3i32>{ { 0, 1, 2 }, { 3, 4, 5 } });

    // 0.4 mm layers: layer 40 tops out at 16.4 and starts at 16.0, so the face at 15.6 sits on the bottom
    // of the window [15.6, 16.4] the layer searches.
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 50; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.4;
        entry.height        = 0.4;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    REQUIRE_THAT(grid.bottom_z(39), Catch::Matchers::WithinAbs(15.6, 1e-9));

    OverhangFacetZIndex facets;
    facets.build(mesh);
    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(2., 0.),
                                   Point::new_scale(2., 2.), Point::new_scale(0., 2.) } } };

    const std::vector<TreeSupportLayerGrid::Entry> before = grid.entries;
    constexpr double                               requested = 0.1;
    // No belt offset is handed to the placement: the grid already holds the frame the mesh was sliced in.
    const OverhangContact contact = place_overhang_contact(grid, 40, mesh, facets, area, requested);
    REQUIRE(contact.face_z.has_value());
    REQUIRE(contact.contact_layer >= 1);
    INFO("reported face " << *contact.face_z << " contact " << grid.z(contact.contact_layer));
    // The reported face is the face itself, not the face moved by an offset.
    CHECK_THAT(*contact.face_z, Catch::Matchers::WithinAbs(15.6, 1e-6));
    // The gap is taken under the bottom of the layer the area belongs to (16.0), not under that face:
    // 16.0 - 0.1 asks for a top at 15.9, on top of layer 38 (top 15.6), finished by the exact contact
    // layer. A reference taken from the face used to ask for 15.5 and drop the contact to 15.2.
    CHECK(contact.contact_layer == 38);
    CHECK_THAT(grid.z(contact.contact_layer), Catch::Matchers::WithinAbs(15.6, 1e-6));
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(15.9, 1e-6));
    CHECK(grid.bottom_z(40) - contact.contact_top_z >= requested - 1e-9);
    // No layer height or object Z was rewritten to absorb anything.
    REQUIRE(grid.entries.size() == before.size());
    for (size_t i = 0; i < before.size(); ++ i) {
        INFO("grid layer " << i);
        CHECK_THAT(grid.entries[i].print_z, Catch::Matchers::WithinAbs(before[i].print_z, 1e-12));
        CHECK_THAT(grid.entries[i].bottom_z, Catch::Matchers::WithinAbs(before[i].bottom_z, 1e-12));
        CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(before[i].height, 1e-12));
    }
}

// An overhang area with no down facing facet behind it - a support enforcer adds areas that no mesh face
// backs - has no face to report either. The gap is measured from the bottom of the layer that carries the
// area, exactly as for an area that does have a face, and the layer's material start is its bottom.
TEST_CASE("An overhang area with no face behind it measures the gap from the object layer's bottom", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 50; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.4;
        entry.height        = 0.4;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }

    // One up facing facet over the area: no down facing face anywhere, so the search finds nothing even
    // though the facet's Z range overlaps the window.
    const TriangleMesh  mesh(std::vector<Vec3f>{ { 0.f, 0.f, 16.2f }, { 10.f, 0.f, 16.2f }, { 0.f, 10.f, 16.2f } },
                             std::vector<Vec3i32>{ { 0, 1, 2 } });
    OverhangFacetZIndex facets;
    facets.build(mesh);
    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(2., 0.),
                                   Point::new_scale(2., 2.), Point::new_scale(0., 2.) } } };

    constexpr double     requested = 0.4;
    const OverhangContact contact  = place_overhang_contact(grid, 40, mesh, facets, area, requested);
    CHECK_FALSE(contact.face_z.has_value());
    // 16.0 - 0.4 asks for a top at or below 15.6, which is the top of layer 38.
    CHECK(contact.contact_layer == 38);
    CHECK_THAT(grid.z(contact.contact_layer), Catch::Matchers::WithinAbs(15.6, 1e-9));
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(15.6, 1e-9));
    // The material over that area starts where the layer starts, so the gap is exactly the request ...
    CHECK(grid.bottom_z(40) - contact.contact_top_z >= requested - 1e-9);
    // ... and the layer's material start is left at its bottom.
    CHECK_THAT(grid.obj_bottom_z(40), Catch::Matchers::WithinAbs(16.0, 1e-12));
    // No layer height was touched.
    for (size_t i = 0; i < grid.entries.size(); ++ i) {
        INFO("grid layer " << i);
        CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(0.4, 1e-12));
    }
}

// The air gap is measured from the bottom of the object layer that carries the overhang - where the
// slicer starts printing that layer - not from the raw mesh face. A face can sit anywhere inside the
// layer's slab, so measuring from it misses by up to half a layer height in either direction. These are
// a real project's numbers: the plate's underside at Z 29.42767 lands in the object layer [29.4, 29.6],
// so a requested 0.1 mm has to end the support at 29.3. Measuring from the face instead ended it at
// 29.32767, only 0.072 mm above the layer bottom; a face just under the layer's mid-plane (29.4999)
// ended it at 29.3999, i.e. 0.0001 mm of air.
TEST_CASE("An off-grid overhang face still leaves the requested gap above the object layer's bottom",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact]")
{
    using namespace Slic3r::TreeSupport3D;

    // 0.2 mm layers: layer 147 spans [29.4, 29.6], the layer under the overhang area.
    TreeSupportLayerGrid grid;
    double               bottom = 0.;
    for (int i = 0; i < 160; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = bottom;
        entry.obj_bottom_z  = bottom;
        entry.print_z       = bottom + 0.2;
        entry.height        = 0.2;
        entry.obj_layer_idx = LayerIndex(i);
        bottom              = entry.print_z;
        grid.entries.emplace_back(entry);
    }
    constexpr double layer_bottom = 29.4;
    REQUIRE_THAT(grid.bottom_z(147), Catch::Matchers::WithinAbs(layer_bottom, 1e-9));

    const Polygons area{ Polygon{ { Point::new_scale(0., 0.), Point::new_scale(10., 0.),
                                   Point::new_scale(10., 10.), Point::new_scale(0., 10.) } } };
    constexpr double requested = 0.1;
    // Anywhere inside the layer's slab: 29.42767 is the project's face, 29.4999 the worst case just
    // under the layer's mid-plane.
    const double face = GENERATE(29.42767, 29.4999);
    INFO("face " << face);

    const TriangleMesh mesh(std::vector<Vec3f>{ { 0.f, 0.f, float(face) }, { 0.f, 10.f, float(face) },
                                               { 10.f, 0.f, float(face) } },
                            std::vector<Vec3i32>{ { 0, 1, 2 } });
    REQUIRE(face > grid.bottom_z(147));
    REQUIRE(face < grid.z(147));
    OverhangFacetZIndex facets;
    facets.build(mesh);

    const OverhangContact contact = place_overhang_contact(grid, 147, mesh, facets, area, requested);
    INFO("face_z " << (contact.face_z ? *contact.face_z : -1.) << " contact top " << contact.contact_top_z);
    // The face is still reported ...
    REQUIRE(contact.face_z.has_value());
    CHECK_THAT(*contact.face_z, Catch::Matchers::WithinAbs(face, 1e-4));
    // ... but it does not place the contact: 29.4 - 0.1 = 29.3, on top of layer 145 (top 29.2).
    CHECK_THAT(contact.contact_top_z, Catch::Matchers::WithinAbs(29.3, 1e-9));
    CHECK_THAT(grid.z(contact.contact_layer), Catch::Matchers::WithinAbs(29.2, 1e-9));
    // The printed air gap above the object layer's bottom is the requested one, never narrower.
    CHECK(layer_bottom - contact.contact_top_z >= requested - 1e-9);
    // No object layer Z or height moved to reach it. `obj_bottom_z` is the one that used to be raised to
    // the face by set_obj_bottom_z(): it must still be the layer bottom, not the face inside its slab.
    CHECK_THAT(grid.obj_bottom_z(147), Catch::Matchers::WithinAbs(layer_bottom, 1e-12));
    CHECK_THAT(grid.h(contact.contact_layer), Catch::Matchers::WithinAbs(0.2, 1e-12));
}

// The contact is the highest layer whose top keeps the whole gap, so the tolerance of that comparison may
// only cover the round-off of the Zs themselves. The geometric EPSILON used to be applied there, which let
// a contact sit 1e-4 mm too high; the other half of the test is that a layer top that *is* the requested Z
// up to round-off is still taken, so the tolerance cannot be dropped either.
TEST_CASE("The top contact comparison only tolerates round-off, never a shorter gap", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    auto grid_with_heights = [](const std::vector<double> &heights) {
        TreeSupportLayerGrid grid;
        double               bottom = 0.;
        for (const double height : heights) {
            TreeSupportLayerGrid::Entry entry;
            entry.bottom_z     = bottom;
            entry.obj_bottom_z = bottom;
            entry.print_z      = bottom + height;
            entry.height       = height;
            bottom             = entry.print_z;
            grid.entries.emplace_back(entry);
        }
        return grid;
    };

    SECTION("A layer top that is the requested Z up to round-off is taken") {
        // A top one ULP above the requested Z is that Z: refusing it would drop the contact a whole layer
        // for no reason, and the double round-off of a sum of layer heights is that order of magnitude.
        std::vector<double> tops { 0.2, 0.4, 0.6, std::nextafter(0.8, 1.0), 1.0 };
        TreeSupportLayerGrid grid;
        double               bottom = 0.;
        for (const double top : tops) {
            TreeSupportLayerGrid::Entry entry;
            entry.bottom_z     = bottom;
            entry.obj_bottom_z = bottom;
            entry.print_z      = top;
            entry.height       = top - bottom;
            bottom             = top;
            grid.entries.emplace_back(entry);
        }
        REQUIRE(grid.z(3) > 0.8);
        REQUIRE(grid.z(3) - 0.8 < 1e-12);
        CHECK(grid.place_top_contact(1.0, 0.2) == 3);
        CHECK(1.0 - grid.z(3) >= 0.2 - 1e-9);
    }

    SECTION("A layer top that is a ten-thousandth too high is refused") {
        // Tops 0.2, 0.4, 0.6, 0.80005, 1.0. A face at 1.0 with a 0.2 gap asks for a top at or below 0.8:
        // taking 0.80005 would leave 0.19995 mm of air, which is what the geometric EPSILON allowed.
        TreeSupportLayerGrid grid = grid_with_heights({ 0.2, 0.2, 0.2, 0.20005, 0.19995 });
        REQUIRE_THAT(grid.z(3), Catch::Matchers::WithinAbs(0.80005, 1e-9));
        CHECK(grid.place_top_contact(1.0, 0.2) == 2);
        CHECK(1.0 - grid.z(2) >= 0.2 - 1e-9);
        // A face one ten-thousandth higher does land on it, and then the gap is exactly the requested one.
        CHECK(grid.place_top_contact(1.00005, 0.2) == 3);
        CHECK_THAT(1.00005 - grid.z(3), Catch::Matchers::WithinAbs(0.2, 1e-9));
    }
}

// A raft layer is thicker so it can be peeled off and a thicker first layer is a first layer setting;
// neither says how the object stacks, which is why the layer *counts* stay the historical scalars on such
// a print. The per-layer growth has to stay the scalar with them: deriving it from the raft's 0.3 mm or the
// first layer's 0.32 mm would move the branches while the counts that sized them still assume nominal
// layers.
TEST_CASE("A raft and a thicker first layer keep the per-layer growth at its nominal value", "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;
    const TriangleMesh mesh = two_tier_mesh();

    const bool   with_raft   = GENERATE(false, true);
    const double first_layer = GENERATE(0.2, 0.32);
    INFO("raft " << with_raft << ", first layer height " << first_layer);

    auto slice = [&mesh](Slic3r::Print &print, int raft_layers, double first_layer_height) {
        slice_with_tree_support(mesh, print, "organic", 30, 0, raft_layers, {
            { "initial_layer_print_height",   first_layer_height },
            { "support_top_z_distance",       0.2 },
            { "support_interface_top_layers", 2 },
        });
    };

    Slic3r::Print print;
    Slic3r::Print uniform;
    slice(print, with_raft ? 2 : 0, first_layer);
    slice(uniform, 0, 0.2);

    const PrintObject &po = *print.objects().front();
    TreeSupportMeshGroupSettings ms(po);
    TreeSupportMeshGroupSettings ms_uniform(*uniform.objects().front());
    TreeSupportSettings          config(ms, po.slicing_parameters());
    TreeSupportSettings          config_uniform(ms_uniform, uniform.objects().front()->slicing_parameters());

    if (with_raft)
        REQUIRE(config.layer_grid.raft_layers > 0);
    else
        REQUIRE(config.layer_grid.raft_layers == 0);
    // The case is really exercised: the grid holds layers thicker than the nominal 0.2 mm - the raft's own
    // layers and/or the first object layer.
    size_t thicker = 0;
    for (const TreeSupportLayerGrid::Entry &entry : config.layer_grid.entries)
        if (entry.height > 0.2 + 1e-9)
            ++ thicker;
    if (with_raft || first_layer > 0.2)
        // Everything but the plain 0.2 mm profile has a layer thicker than nominal ...
        REQUIRE(thicker > 0);
    else
        // ... and the plain one has none, which is the baseline the other cases are compared against.
        REQUIRE(thicker == 0);
    if (! with_raft && first_layer > 0.2)
        // No raft: the only thicker layer is the object's first one.
        CHECK(thicker == 1);
    // ... and the counts are the historical scalars anyway.
    check_counts_unchanged(config, config_uniform);

    // Every layer therefore reports the nominal growth, the raft layers and the first one included.
    for (size_t i = 0; i < config.layer_grid.size(); ++ i) {
        const LayerIndex layer_idx = LayerIndex(i);
        INFO("layer " << i << " height " << config.layer_grid.h(layer_idx));
        CHECK(config.maximum_move_distance_at(layer_idx) == config.maximum_move_distance);
        CHECK(config.maximum_move_distance_slow_at(layer_idx) == config.maximum_move_distance_slow);
        CHECK_THAT(config.branch_radius_increase_at(layer_idx),
                   Catch::Matchers::WithinAbs(config.branch_radius_increase_per_layer, 1e-6));
        CHECK_THAT(config.bp_radius_increase_at(layer_idx),
                   Catch::Matchers::WithinAbs(config.bp_radius_increase_per_layer, 1e-6));
    }
}

// ---------------------------------------------------------------------------------------------------
// Exact top gap: what organic and tree_slim actually print on a fixed 0.2 mm profile.
//
// The cases above pin the layer synchronised semantics: the contact takes a whole existing layer, so a
// requested 0.1 mm comes out as 0.2. The measurement below records what each engine really produces -
// the support Z and height of every printed support layer, the air gap measured point by point against
// the mesh, and the Z the G-code actually prints the support at - so a change that makes the gap exact
// is judged on the printed result rather than on the layer grid.
// ---------------------------------------------------------------------------------------------------

namespace {

// The plate's underside in the mesh frame - not the plane the gap is measured from, only the filter that
// picks the support points under the overhang in `overhang_support_samples` below.
constexpr double upper_plate_underside_z = 16.0; // underside of two_tier_mesh()'s upper plate

struct SupportPathSample
{
    ExtrusionRole role;
    double        height;
    double        width;
    double        mm3_per_mm;
};

std::vector<SupportPathSample> support_path_samples(const SupportLayer &layer)
{
    std::vector<SupportPathSample> paths;
    for (const ExtrusionEntity *entity : layer.support_fills.flatten().entities)
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity))
            paths.push_back({ path->role(), double(path->height), double(path->width), double(path->mm3_per_mm) });
    return paths;
}

// Shift from the print frame (scaled Points of the slices and support fills) to the mesh frame, taken
// from a layer whose slice spans the whole model footprint instead of being assumed.
std::optional<std::pair<double, double>> print_to_mesh_shift(const PrintObject &po, const TriangleMesh &mesh)
{
    const BoundingBoxf3 mesh_bb = mesh.bounding_box();
    for (const Layer *layer : po.layers()) {
        if (layer->lslices.empty())
            continue;
        const BoundingBox bb = get_extents(layer->lslices);
        if (std::abs(unscaled(bb.max.x() - bb.min.x()) - double(mesh_bb.max.x() - mesh_bb.min.x())) > 1e-3)
            continue;
        if (std::abs(unscaled(bb.max.y() - bb.min.y()) - double(mesh_bb.max.y() - mesh_bb.min.y())) > 1e-3)
            continue;
        return std::make_pair(unscaled(bb.min.x()) - double(mesh_bb.min.x()),
                              unscaled(bb.min.y()) - double(mesh_bb.min.y()));
    }
    return std::nullopt;
}

struct OverhangSupportSample
{
    double face_z;   // lowest mesh face above this support point
    double print_z;  // support layer Z the point is printed at
    double height;   // SupportLayer::height of that layer
};

// Every support point printed under the upper plate's underside (the face at z = 16.0), with the face
// above it. Points over the column, the lower plate or open air are dropped, so the sample is the top
// contact under the overhang and not some unrelated highest support Z.
std::vector<OverhangSupportSample> overhang_support_samples(const PrintObject &po, const TriangleMesh &mesh,
                                                            double shift_x, double shift_y)
{
    std::vector<OverhangSupportSample> samples;
    for (const SupportLayer *layer : po.support_layers()) {
        Points points;
        layer->support_fills.collect_points(points);
        for (const Point &p : points) {
            const double                x    = unscaled(p.x()) - shift_x;
            const double                y    = unscaled(p.y()) - shift_y;
            const std::optional<double> face = face_above(mesh, x, y, layer->print_z + 1e-6);
            if (face && std::abs(*face - upper_plate_underside_z) < 1e-3)
                samples.push_back({ *face, layer->print_z, layer->height });
        }
    }
    return samples;
}

// One extruding move of the emitted G-code: the machine Z it is printed at and the extruded length. The Z
// is the modal machine state (G90/G91 for XYZ, G92 for the current position, G0/G1/G2/G3 for the move),
// not the ;Z: / ;HEIGHT: comments, so a layer model that never reaches the machine cannot pass.
struct SupportMotionSample
{
    double z;
    double e_length;
};

struct GcodeMotion
{
    std::vector<SupportMotionSample> support_moves;
    std::set<double>                 support_z;
    // Extruded length at a Z, within `tolerance`.
    double extrusion_at(const double z, const double tolerance = 1e-3) const
    {
        double total = 0.;
        for (const SupportMotionSample &move : support_moves)
            if (std::abs(move.z - z) <= tolerance)
                total += move.e_length;
        return total;
    }
};

// Axis words of one G-code line, without the command number. A command letter (G/M/T) is skipped with
// its number; every other letter carries the value that follows it.
std::vector<std::pair<char, double>> gcode_axis_words(const std::string &line)
{
    std::vector<std::pair<char, double>> words;
    for (size_t i = 0; i < line.size(); ++ i) {
        const char c = line[i];
        if (c == ';')
            break;
        if (! std::isalpha(static_cast<unsigned char>(c)))
            continue;
        size_t j = i + 1;
        while (j < line.size() && (line[j] == ' ' || line[j] == '='))
            ++ j;
        if (c == 'G' || c == 'M' || c == 'T') {
            while (j < line.size() && std::isdigit(static_cast<unsigned char>(line[j])))
                ++ j;
            i = j - 1;
            continue;
        }
        char        *end   = nullptr;
        const double value = std::strtod(line.c_str() + j, &end);
        if (end == line.c_str() + j)
            continue;
        words.emplace_back(c, value);
        i = size_t(end - line.c_str()) - 1;
    }
    return words;
}

bool gcode_is_command(const std::string &line, const char *command)
{
    const size_t first = line.find_first_not_of(" \t");
    if (first == std::string::npos || line.compare(first, strlen(command), command) != 0)
        return false;
    const size_t after = first + strlen(command);
    return after >= line.size() || line[after] == ' ' || line[after] == '\t' || line[after] == ';';
}

// Every extruding move of the G-code that prints support, with its machine Z. G90/G91 switch all axes
// between absolute and relative, G92 defines the current position, M82/M83 switch the extruder axis. The
// emitted G-code starts in the absolute XYZ / absolute E default the machine is reset to.
GcodeMotion support_gcode_motion(const std::string &gcode)
{
    GcodeMotion motion;
    double      x = 0., y = 0., z = 0., e = 0.;
    bool        xyz_relative = false;
    bool        e_relative   = false;
    bool        support      = false;
    std::istringstream lines(gcode);
    std::string        line;
    while (std::getline(lines, line)) {
        if (! line.empty() && line.back() == char(13))
            line.pop_back();
        if (line.rfind(";TYPE:", 0) == 0) {
            support = line.rfind(";TYPE:Support", 0) == 0;
            continue;
        }
        if (line.rfind(";", 0) == 0)
            continue;
        if (gcode_is_command(line, "G90")) { xyz_relative = false; continue; }
        if (gcode_is_command(line, "G91")) { xyz_relative = true;  continue; }
        if (gcode_is_command(line, "M82")) { e_relative   = false; continue; }
        if (gcode_is_command(line, "M83")) { e_relative   = true;  continue; }
        const std::vector<std::pair<char, double>> words = gcode_axis_words(line);
        if (gcode_is_command(line, "G92")) {
            for (const std::pair<char, double> &word : words) {
                if (word.first == 'X') x = word.second;
                else if (word.first == 'Y') y = word.second;
                else if (word.first == 'Z') z = word.second;
                else if (word.first == 'E') e = word.second;
            }
            continue;
        }
        if (! gcode_is_command(line, "G0") && ! gcode_is_command(line, "G1") &&
            ! gcode_is_command(line, "G2") && ! gcode_is_command(line, "G3"))
            continue;
        const double old_e = e;
        bool         has_xy = false;
        for (const std::pair<char, double> &word : words) {
            switch (word.first) {
            case 'X': x = xyz_relative ? x + word.second : word.second; has_xy = true; break;
            case 'Y': y = xyz_relative ? y + word.second : word.second; has_xy = true; break;
            case 'Z': z = xyz_relative ? z + word.second : word.second; break;
            case 'E': e = e_relative ? e + word.second : word.second;   break;
            default: break;
            }
        }
        const double extruded = e - old_e;
        if (support && has_xy && extruded > 0.) {
            motion.support_moves.push_back({ z, extruded });
            motion.support_z.insert(std::round(z * 1e6) / 1e6);
        }
    }
    return motion;
}

// FNV-1a over the object layer stack and every object extruding move of the G-code. A support-layer change
// must leave both untouched, and a hash makes that one comparable number instead of a move-by-move diff.
void hash_mix(uint64_t &hash, const double value)
{
    uint64_t bits = 0;
    static_assert(sizeof(bits) == sizeof(value));
    std::memcpy(&bits, &value, sizeof(bits));
    hash ^= bits;
    hash *= 1099511628211ull;
}

uint64_t object_stack_and_extrusion_hash(const PrintObject &po, const std::string &gcode)
{
    uint64_t hash = 1469598103934665603ull;
    for (const Layer *layer : po.layers()) {
        hash_mix(hash, layer->print_z);
        hash_mix(hash, layer->height);
        hash_mix(hash, layer->slice_z);
    }
    double      x = 0., y = 0., z = 0., e = 0.;
    bool        xyz_relative = false;
    bool        e_relative   = false;
    bool        support      = false;
    std::istringstream lines(gcode);
    std::string        line;
    while (std::getline(lines, line)) {
        if (! line.empty() && line.back() == char(13))
            line.pop_back();
        if (line.rfind(";TYPE:", 0) == 0) {
            support = line.rfind(";TYPE:Support", 0) == 0;
            continue;
        }
        if (line.rfind(";", 0) == 0)
            continue;
        if (gcode_is_command(line, "G90")) { xyz_relative = false; continue; }
        if (gcode_is_command(line, "G91")) { xyz_relative = true;  continue; }
        if (gcode_is_command(line, "M82")) { e_relative   = false; continue; }
        if (gcode_is_command(line, "M83")) { e_relative   = true;  continue; }
        const std::vector<std::pair<char, double>> words = gcode_axis_words(line);
        if (gcode_is_command(line, "G92")) {
            for (const std::pair<char, double> &word : words) {
                if (word.first == 'X') x = word.second;
                else if (word.first == 'Y') y = word.second;
                else if (word.first == 'Z') z = word.second;
                else if (word.first == 'E') e = word.second;
            }
            continue;
        }
        if (! gcode_is_command(line, "G0") && ! gcode_is_command(line, "G1") &&
            ! gcode_is_command(line, "G2") && ! gcode_is_command(line, "G3"))
            continue;
        const double old_e = e;
        bool         has_xy = false;
        for (const std::pair<char, double> &word : words) {
            switch (word.first) {
            case 'X': x = xyz_relative ? x + word.second : word.second; has_xy = true; break;
            case 'Y': y = xyz_relative ? y + word.second : word.second; has_xy = true; break;
            case 'Z': z = xyz_relative ? z + word.second : word.second; break;
            case 'E': e = e_relative ? e + word.second : word.second;   break;
            default: break;
            }
        }
        const double extruded = e - old_e;
        if (! support && has_xy && extruded > 0.) {
            // Position only: the extruded length of a move depends on the extrusion mode (an absolute E axis
            // counts support material printed between object moves), so it is not part of the object's
            // geometry. The machine position is.
            hash_mix(hash, x);
            hash_mix(hash, y);
            hash_mix(hash, z);
        }
    }
    return hash;
}

// Object filament laid down per object layer Z, from the machine G-code's extruding moves outside the
// support sections. The object's material per layer must not change when the support stack changes.
std::map<double, double> object_filament_by_layer(const std::string &gcode)
{
    std::map<double, double> by_layer;
    double      x = 0., y = 0., z = 0., e = 0.;
    bool        xyz_relative = false;
    bool        e_relative   = false;
    bool        support      = false;
    std::istringstream lines(gcode);
    std::string        line;
    while (std::getline(lines, line)) {
        if (! line.empty() && line.back() == char(13))
            line.pop_back();
        if (line.rfind(";TYPE:", 0) == 0) {
            support = line.rfind(";TYPE:Support", 0) == 0;
            continue;
        }
        if (line.rfind(";", 0) == 0)
            continue;
        if (gcode_is_command(line, "G90")) { xyz_relative = false; continue; }
        if (gcode_is_command(line, "G91")) { xyz_relative = true;  continue; }
        if (gcode_is_command(line, "M82")) { e_relative   = false; continue; }
        if (gcode_is_command(line, "M83")) { e_relative   = true;  continue; }
        const std::vector<std::pair<char, double>> words = gcode_axis_words(line);
        if (gcode_is_command(line, "G92")) {
            for (const std::pair<char, double> &word : words) {
                if (word.first == 'X') x = word.second;
                else if (word.first == 'Y') y = word.second;
                else if (word.first == 'Z') z = word.second;
                else if (word.first == 'E') e = word.second;
            }
            continue;
        }
        if (! gcode_is_command(line, "G0") && ! gcode_is_command(line, "G1") &&
            ! gcode_is_command(line, "G2") && ! gcode_is_command(line, "G3"))
            continue;
        const double old_e = e;
        bool         has_xy = false;
        for (const std::pair<char, double> &word : words) {
            switch (word.first) {
            case 'X': x = xyz_relative ? x + word.second : word.second; has_xy = true; break;
            case 'Y': y = xyz_relative ? y + word.second : word.second; has_xy = true; break;
            case 'Z': z = xyz_relative ? z + word.second : word.second; break;
            case 'E': e = e_relative ? e + word.second : word.second;   break;
            default: break;
            }
        }
        const double extruded = e - old_e;
        if (! support && has_xy && extruded > 0.)
            by_layer[std::round(z * 1e6) / 1e6] += extruded;
    }
    return by_layer;
}

// ---------------------------------------------------------------------------------------------------
// The object's own layer stack and the support stack's own fields, read as fields rather than through a hash
// of the whole print. Installing, replacing or withdrawing a support stack may not move an object layer, and
// an organic support layer's three fields follow one convention that is worth pinning down explicitly.
// ---------------------------------------------------------------------------------------------------

// Every object layer against the same fixture sliced with the feature off, field by field, and against the
// uniform profile the fixture sets. The hash only says "equal"; this says which field moved and what it had
// to be. The absolute expectations are the fixtures' profile, asserted as such first: the fixtures start on
// the bed with no raft and no zaa, so layer i is the slab (i*h, (i+1)*h) and its slice plane is the middle of
// that slab (PrintObjectSlice.cpp:56-106).
size_t check_object_layer_fields(const PrintObject &po, const PrintObject &reference, const double layer_height)
{
    // The absolute expectations below assume zaa (a region option) is off and the fixtures add no raft.
    for (size_t r = 0; r < po.num_printing_regions(); ++ r)
        REQUIRE_FALSE(po.printing_region(r).config().zaa_enabled.value);
    REQUIRE(po.config().raft_layers.value == 0);
    REQUIRE(po.layer_count() == reference.layer_count());
    size_t checked = 0;
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        const Layer &plain = *reference.get_layer(i);
        INFO("object layer " << i << " print_z " << layer.print_z << " height " << layer.height
                             << " slice_z " << layer.slice_z);
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(plain.print_z, 1e-12));
        CHECK_THAT(layer.height,  Catch::Matchers::WithinAbs(plain.height,  1e-12));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(plain.slice_z, 1e-12));
        CHECK_THAT(layer.height,  Catch::Matchers::WithinAbs(layer_height, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(layer_height * double(i + 1), 1e-9));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(layer.print_z - 0.5 * layer.height, 1e-9));
        ++ checked;
    }
    return checked;
}

// The field convention of an organic support stack in a print without a wipe tower, read from the layers
// themselves. Organic support never goes through PrintObject::add_tree_support_layer(): every one of its
// layers is created by add_support_layer() from SupportCommon.cpp:1610, which passes `slice_z = -1` and
// leaves `support_type` at stInnerNormal (PrintObject.cpp:1443-1447). The tree engine's layers instead carry
// `slice_z = print_z` (TreeSupport.cpp:3599), so this pins down which of the two conventions an organic print
// is on. `slice_z` has no reader on a support layer - it is only written to JSON and dropped on load - so
// this is a convention, not a claim about the printed geometry. print_z and height are the real ones: they
// place the material and set its Flow. The stack's height is its own, not bounded by an object slab: on the
// 0.15 mm gap fixtures a replacement layer prints 0.25 mm across an object layer boundary, which is exactly
// what replaces the contact layer's slab.
//
// The premise is that this is an organic fixture with no wipe tower: a wipe tower brings layers of its own
// convention, and this helper makes no claim about them. The guard below asserts that premise instead of
// leaving the `-1` in the comment reading like a universal theorem.
size_t check_organic_support_layer_fields(const PrintObject &po)
{
    REQUIRE_FALSE(po.print()->has_wipe_tower());
    size_t checked = 0;
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " slice_z " << layer->slice_z << " prints " << layer->has_extrusions());
        CHECK(layer->print_z > 0.);
        CHECK(layer->height > 0.);
        // A sentinel, not a slice plane: add_support_layer() writes -1 into every organic support layer.
        CHECK_THAT(layer->slice_z, Catch::Matchers::WithinAbs(-1., 0.));
        CHECK(layer->support_type == stInnerNormal);
        ++ checked;
    }
    return checked;
}

// The Flow every path of a layer really carries, against its own height and width. check_layer_paths_thickness()
// compares mm3_per_mm only where a path is thinner than its layer; a base path at the layer's own height is
// only checked to be positive there. Here every path is compared with Flow(width, height) - the constructor
// the support generator builds its flows from - and that mm3_per_mm is what the G-code turns into e_per_mm.
size_t check_support_path_flow(const SupportLayer &layer)
{
    size_t checked = 0;
    for (const SupportPathSample &path : support_path_samples(layer)) {
        INFO("path role " << int(path.role) << " height " << path.height << " width " << path.width
                          << " mm3_per_mm " << path.mm3_per_mm);
        CHECK_THAT(path.mm3_per_mm,
                   Catch::Matchers::WithinRel(Flow(path.width, float(path.height), -1.f).mm3_per_mm(), 1e-6));
        ++ checked;
    }
    return checked;
}

// The filament one support layer's paths account for: the sum of their length times mm3_per_mm, scaled by the
// flow ratios GCode.cpp applies before dividing by the bare filament cross-section (`print_flow_ratio` and the
// filament's own flow ratio, see GCode.cpp:9811-9866). The fixtures leave the per-role ratios off, which the
// caller asserts. With that, the G-code of the layer and this sum have to agree. The caller also asserts the
// filament diameter, so a non-positive cross-section is a call-site bug rather than something to swallow here.
double expected_support_filament(const SupportLayer &layer, const double filament_cross_section,
                                 const double flow_ratio)
{
    double volume = 0.;
    for (const ExtrusionEntity *entity : layer.support_fills.flatten().entities)
        if (const auto *path = dynamic_cast<const ExtrusionPath*>(entity))
            // ExtrusionPath::length() is the polyline length in scaled units (Line::length over scaled points).
            volume += unscaled(path->length()) * double(path->mm3_per_mm);
    return volume * flow_ratio / filament_cross_section;
}

// The support area a layer covers including the spacing between its lines: what it really lays under the
// layer above, as opposed to the individual line polygons.
Polygons support_covered_area(const SupportLayer &layer)
{
    return layer.support_fills.polygons_covered_by_spacing();
}

// Every printed path of `layer` must be as thick as the material this layer really lays down at that XY:
// its own height where nothing else is in its slab, and - where a support layer sits inside the slab - the
// thinner height the over-extrusion mitigation leaves above it (is_allowed_support_path_height()). The
// height reaches Flow::with_height(), so a wrong one is a wrong material thickness, not a cosmetic value;
// and a reduced height has to carry the flow that height implies, because the mitigation rebuilds the
// fragment with Flow(width, height, -1).
size_t check_layer_paths_thickness(const SupportLayer &layer, const PrintObject &po)
{
    size_t checked = 0;
    for (const SupportPathSample &path : support_path_samples(layer)) {
        INFO("path role " << int(path.role) << " height " << path.height << " width " << path.width
                          << " mm3_per_mm " << path.mm3_per_mm << " layer height " << layer.height
                          << " layer print_z " << layer.print_z);
        CHECK(path.width > 0.);
        CHECK(path.mm3_per_mm > 0.);
        CHECK(is_allowed_support_path_height(po, layer, path.height));
        if (std::abs(path.height - layer.height) > 1e-6)
            CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinRel(Flow(path.width, float(path.height), -1.f).mm3_per_mm(), 1e-6));
        ++ checked;
    }
    return checked;
}

// `upper` stands on `lower`: no covered part of the upper layer lies outside the lower one, allowing one
// line width for the pattern/spacing difference between two interface layers.
void check_supported_from_below(const SupportLayer &upper, const SupportLayer &lower)
{
    const Polygons upper_area = support_covered_area(upper);
    const Polygons lower_area = support_covered_area(lower);
    REQUIRE(! upper_area.empty());
    REQUIRE(! lower_area.empty());
    const Polygons uncovered = diff(upper_area, offset(lower_area, scale_(0.05)));
    INFO("upper print_z " << upper.print_z << " lower print_z " << lower.print_z
                          << " uncovered area " << area(uncovered) << " of " << area(upper_area));
    CHECK(area(uncovered) < 0.01 * area(upper_area));
    CHECK_THAT(upper.bottom_z(), Catch::Matchers::WithinAbs(lower.print_z, 1e-6));
}

// ---------------------------------------------------------------------------------------------------
// The over-extrusion mitigation: where a support layer overlaps another support layer inside its own slab,
// modulate_extrusion_by_overlapping_layers() re-fragments its toolpaths so the overlap is printed thinner.
// A support material layer is not a flat list of paths - a large island is wrapped in an
// ExtrusionEntityCollection (no_sort) and plain ExtrusionPath objects are appended next to it - so the
// mitigation has to dispatch per entity instead of skipping the whole list.
// ---------------------------------------------------------------------------------------------------
struct ModulatedPathSample
{
    ExtrusionRole role;
    double        height;
    float         width;
    double        mm3_per_mm;
    double        min_x;
    double        max_x;
    bool          nested;   // the path came out of an ExtrusionEntityCollection of the list
};

void collect_modulated_paths(const ExtrusionEntity &entity, const bool nested, std::vector<ModulatedPathSample> &out)
{
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection*>(&entity); collection != nullptr) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_modulated_paths(*child, true, out);
        return;
    }
    if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath*>(&entity); multipath != nullptr) {
        for (const ExtrusionPath &path : multipath->paths)
            collect_modulated_paths(path, nested, out);
        return;
    }
    if (const auto *path = dynamic_cast<const ExtrusionPath*>(&entity); path != nullptr) {
        double min_x = 0.;
        double max_x = 0.;
        bool   first = true;
        for (const Point3 &point : path->polyline.points) {
            const double x = unscaled(point.x());
            min_x = first ? x : std::min(min_x, x);
            max_x = first ? x : std::max(max_x, x);
            first = false;
        }
        out.push_back({ path->role(), double(path->height), path->width, double(path->mm3_per_mm), min_x, max_x, nested });
    }
}

// The runs of a support layer that the mitigation reduced below the layer's own height, and the ones that
// still carry it.
struct OverlapThinning
{
    std::vector<ModulatedPathSample> reduced;
    std::vector<ModulatedPathSample> full;
    size_t                           reduced_nested { 0 };
    size_t                           reduced_plain  { 0 };
};

OverlapThinning overlap_thinning(const SupportLayer &layer)
{
    OverlapThinning                  result;
    std::vector<ModulatedPathSample> paths;
    for (const ExtrusionEntity *entity : layer.support_fills.entities)
        collect_modulated_paths(*entity, false, paths);
    for (const ModulatedPathSample &path : paths) {
        if (path.height < layer.height - 1e-6) {
            result.reduced.push_back(path);
            (path.nested ? result.reduced_nested : result.reduced_plain) += 1;
        } else
            result.full.push_back(path);
    }
    return result;
}

void delete_toolpath_entities(ExtrusionEntitiesPtr &entities)
{
    for (ExtrusionEntity *entity : entities)
        delete entity;
    entities.clear();
}

Polygons axis_rectangle(const double x0, const double y0, const double x1, const double y1)
{
    Polygon polygon;
    polygon.points = { Point(coord_t(scale_(x0)), coord_t(scale_(y0))),
                       Point(coord_t(scale_(x1)), coord_t(scale_(y0))),
                       Point(coord_t(scale_(x1)), coord_t(scale_(y1))),
                       Point(coord_t(scale_(x0)), coord_t(scale_(y1))) };
    return { polygon };
}

// One straight support line of a synthetic layer, built exactly as the generator builds them.
void append_test_support_line(ExtrusionEntitiesPtr &dst, const double y, const double x0, const double x1,
                              const double mm3_per_mm, const float width, const float height)
{
    Polylines lines;
    lines.push_back(Polyline(Points{ Point(coord_t(scale_(x0)), coord_t(scale_(y))),
                                     Point(coord_t(scale_(x1)), coord_t(scale_(y))) }));
    extrusion_entities_append_paths(dst, std::move(lines), ExtrusionRole::erSupportMaterial, mm3_per_mm, width, height);
}

} // namespace

TEST_CASE("The overlap modulation thins the runs of a support layer that holds island collections",
          "[TreeSupportOrganicGap]")
{
    constexpr float  width     = 0.4f;
    constexpr float  height    = 0.2f;
    const double     mm3_full  = Flow(width, height, -1.f).mm3_per_mm();
    constexpr double overlap_x = 5.;   // the layer above covers x in [0, 5] of this layer's x in [0, 10]

    SupportGeneratorLayer layer;
    layer.print_z  = 0.4;
    layer.bottom_z = 0.2;
    layer.height   = 0.2;

    SupportGeneratorLayer overlapping_layer;
    overlapping_layer.print_z  = 0.3;
    overlapping_layer.bottom_z = 0.1;
    overlapping_layer.height   = 0.2;
    overlapping_layer.polygons = axis_rectangle(0., 0., overlap_x, 10.);
    SupportGeneratorLayersPtr overlapping{ &overlapping_layer };

    // [plain path][island collection: 2 paths, no_sort][plain path], the shape a support material layer of
    // tree_supports_generate_paths() has when it holds a large island next to small ones.
    ExtrusionEntitiesPtr entities;
    append_test_support_line(entities, 1., 0., 10., mm3_full, width, height);
    auto *island = new ExtrusionEntityCollection();
    island->no_sort = true;
    append_test_support_line(island->entities, 3., 0., 10., mm3_full, width, height);
    append_test_support_line(island->entities, 7., 0., 10., mm3_full, width, height);
    entities.push_back(island);
    append_test_support_line(entities, 9., 0., 10., mm3_full, width, height);
    REQUIRE(entities.size() == 3);
    REQUIRE(island->entities.size() == 2);

    modulate_extrusion_by_overlapping_layers(entities, layer, overlapping);

    // The list keeps its structure: the island is the same collection object, still no_sort, still one entry
    // per generated path, in the same position.
    REQUIRE(entities.size() == 3);
    CHECK(entities[1] == island);
    CHECK(island->no_sort);
    REQUIRE(island->entities.size() == 2);

    std::vector<ModulatedPathSample> paths;
    for (const ExtrusionEntity *entity : entities)
        collect_modulated_paths(*entity, false, paths);

    const double thin_height = layer.print_z - overlapping_layer.print_z;   // 0.1
    const double thin_mm3    = Flow(width, float(thin_height), -1.f).mm3_per_mm();
    size_t thin = 0, full = 0, thin_nested = 0, thin_plain = 0, full_nested = 0, full_plain = 0;
    double thin_length = 0., full_length = 0., total_length = 0.;
    for (const ModulatedPathSample &path : paths) {
        INFO("path role " << int(path.role) << " height " << path.height << " x " << path.min_x << ".." << path.max_x
                          << " nested " << path.nested << " mm3_per_mm " << path.mm3_per_mm);
        CHECK_THAT(double(path.width), Catch::Matchers::WithinAbs(double(width), 1e-9));
        CHECK(path.role == erSupportMaterial);
        const double length = path.max_x - path.min_x;
        total_length += length;
        CHECK(length > 0.);
        if (std::abs(path.height - thin_height) < 1e-6) {
            ++ thin;
            (path.nested ? thin_nested : thin_plain) += 1;
            // The reduced run is the part inside the overlapping area and it carries the flow its own
            // thickness implies - not the full layer's flow spread over a thinner layer.
            CHECK(path.min_x >= -1e-6);
            CHECK(path.max_x <= overlap_x + 0.5 * double(width) + 1e-3);
            CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinRel(thin_mm3, 1e-6));
            thin_length += length;
        } else {
            ++ full;
            (path.nested ? full_nested : full_plain) += 1;
            // The rest of that path lies outside the overlap and keeps the layer's full thickness.
            CHECK_THAT(path.height, Catch::Matchers::WithinAbs(double(height), 1e-6));
            CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinRel(mm3_full, 1e-6));
            CHECK(path.min_x >= overlap_x - 1e-3);
            CHECK(path.max_x <= 10. + 1e-6);
            full_length += length;
        }
    }
    // Four generated paths (two plain, two inside the island), each split into a thin and a full run.
    CHECK(thin == 4);
    CHECK(full == 4);
    CHECK(thin_nested == 2);
    CHECK(thin_plain == 2);
    CHECK(full_nested == 2);
    CHECK(full_plain == 2);
    CHECK(thin_length > 0.);
    CHECK(full_length > 0.);
    // Nothing is lost: the four 10 mm lines still total 40 mm of extrusion.
    CHECK_THAT(total_length, Catch::Matchers::WithinAbs(40., 0.05));

    delete_toolpath_entities(entities);

    // With nothing inside the slab the list is left exactly as generated: same entities, same numbers.
    ExtrusionEntitiesPtr untouched;
    append_test_support_line(untouched, 1., 0., 10., mm3_full, width, height);
    auto *untouched_island = new ExtrusionEntityCollection();
    untouched_island->no_sort = true;
    append_test_support_line(untouched_island->entities, 3., 0., 10., mm3_full, width, height);
    untouched.push_back(untouched_island);
    ExtrusionEntity *const plain_before  = untouched[0];
    ExtrusionEntity *const nested_before = untouched_island->entities[0];
    modulate_extrusion_by_overlapping_layers(untouched, layer, SupportGeneratorLayersPtr{});
    REQUIRE(untouched.size() == 2);
    CHECK(untouched[0] == plain_before);
    CHECK(untouched[1] == untouched_island);
    REQUIRE(untouched_island->entities.size() == 1);
    CHECK(untouched_island->entities[0] == nested_before);
    CHECK_THAT(dynamic_cast<ExtrusionPath*>(untouched[0])->height, Catch::Matchers::WithinAbs(double(height), 1e-9));
    delete_toolpath_entities(untouched);
}

// The user-visible requirement: support_top_z_distance is a distance in millimetres, so 0.1 mm on a
// 0.2 mm profile has to leave 0.1 mm of air under the overhang, not one whole 0.2 mm layer. With two
// top interface layers the graded band replaces both interface slabs under the overhang and prints a
// falling pair of layers whose top ends at the requested Z; no support layer is left on the object grid
// inside the band.
//
// The object's own stack is untouched - that constraint is not negotiable - and the assertions refuse the
// shortcuts: every band layer's height is the Z span it really prints over, every path of it carries that
// height (it reaches Flow::with_height()), the top layer stands on the one below at the same XY, and the
// G-code moves the machine to that Z and extrudes support there. The G-code Z comes from the modal motion
// state, not from the ;Z: / ;HEIGHT: comments.
TEST_CASE("An organic top gap of 0.1 mm leaves 0.1 mm of air under the overhang on a 0.2 mm profile",
          "[TreeSupportOrganicGapExact]")
{
    constexpr double   gap  = 0.1;
    const TriangleMesh mesh = two_tier_mesh();

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();

    // The object's real layers are the slicing result and stay 0.2 mm; a fix may not buy the exact gap
    // by rewriting them.
    REQUIRE(po.layer_count() == 95);
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        INFO("object layer " << i << " print_z " << layer.print_z << " height " << layer.height
                             << " slice_z " << layer.slice_z);
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(0.2 * double(i + 1), 1e-9));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(0.2 * double(i + 1) - 0.1, 1e-9));
    }

    const std::optional<std::pair<double, double>> shift = print_to_mesh_shift(po, mesh);
    REQUIRE(shift.has_value());
    // The plane the gap is measured from: the bottom of the object layer that owns the plate.
    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);
    const std::vector<OverhangSupportSample> samples = overhang_support_samples(po, mesh, shift->first, shift->second);
    REQUIRE(samples.size() > 10);
    REQUIRE(! po.support_layers().empty());

    double contact_print_z = 0.;
    for (const OverhangSupportSample &sample : samples)
        contact_print_z = std::max(contact_print_z, sample.print_z);
    REQUIRE(contact_print_z > 15.);
    INFO("contact print_z " << contact_print_z << " measured air gap " << layer_bottom - contact_print_z
                            << " samples " << samples.size());

    // No printed support point under the overhang may sit closer than the requested gap above the object
    // layer's bottom ...
    for (const OverhangSupportSample &sample : samples) {
        INFO("support point at " << sample.print_z << " under face " << sample.face_z);
        CHECK(layer_bottom - sample.print_z >= gap - 1e-6);
    }
    // ... and the gap itself has to be the requested distance, not an upward quantisation of it.
    CHECK_THAT(layer_bottom - contact_print_z, Catch::Matchers::WithinAbs(gap, 1e-3));

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(printed_layers.size() > 1);
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });

    // Every printed support layer covers exactly the Z span it reports, and its material is as thick as
    // that height - base and interface paths alike. The stack is the object's grid plus the two-layer
    // graded band; the fix may not move or retime any other layer.
    size_t off_grid_layers = 0;
    for (const SupportLayer *layer : printed_layers) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " bottom " << layer->bottom_z());
        CHECK(layer->height > 0.);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - layer->bottom_z(), 1e-6));
        CHECK(check_layer_paths_thickness(*layer, po) > 0);
        if (std::abs(layer->print_z / 0.2 - std::round(layer->print_z / 0.2)) > 1e-6)
            ++ off_grid_layers;
        const int band_index = expected.band_layer_index(layer->print_z);
        if (band_index >= 0)
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(expected.band_heights[size_t(band_index)], 1e-6));
        else
            CHECK(object_layer_at(po, layer->print_z) != nullptr);
    }
    CHECK(off_grid_layers == expected.band_layers);
    CHECK_THAT(printed_layers.front()->bottom_z(), Catch::Matchers::WithinAbs(0., 1e-6));

    // The band's top layer is the top of the stack and stands on the band layer below at the same XY:
    // no part of it hangs in the air and no other layer is inserted under it.
    const SupportLayer &contact = *printed_layers.back();
    const SupportLayer &below   = *printed_layers[printed_layers.size() - 2];
    CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(contact_print_z, 1e-9));
    CHECK_THAT(contact.print_z - contact.height, Catch::Matchers::WithinAbs(below.print_z, 1e-6));
    check_supported_from_below(contact, below);

    // The G-code moves to the contact Z to print support there; a Z that only exists in the layer model
    // would mean the fix never reached the machine. Every printed support layer is really printed at its
    // own Z, and no support is extruded at a Z the layer model does not know.
    const std::string         gcode  = Slic3r::Test::gcode(print);
    const GcodeMotion         motion = support_gcode_motion(gcode);
    REQUIRE(! motion.support_moves.empty());
    for (const SupportLayer *layer : printed_layers) {
        INFO("support layer print_z " << layer->print_z);
        CHECK(motion.extrusion_at(layer->print_z) > 0.);
    }
    INFO("contact z " << contact.print_z << " extrusion " << motion.extrusion_at(contact.print_z));
    CHECK(motion.extrusion_at(contact.print_z) > 0.);
    for (const double z : motion.support_z) {
        const auto it = std::find_if(printed_layers.begin(), printed_layers.end(),
            [z](const SupportLayer *layer) { return std::abs(layer->print_z - z) < 1e-3; });
        INFO("support G-code Z " << z);
        CHECK(it != printed_layers.end());
    }

    // Same input, same stack and same support Z set.
    Slic3r::Print again;
    slice_with_tree_support(mesh, again, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &repeated = *again.objects().front();
    REQUIRE(repeated.support_layers().size() == po.support_layers().size());
    for (size_t i = 0; i < po.support_layers().size(); ++ i) {
        INFO("support layer " << i << " print_z " << po.support_layers()[i]->print_z);
        CHECK_THAT(repeated.support_layers()[i]->print_z, Catch::Matchers::WithinAbs(po.support_layers()[i]->print_z, 1e-12));
        CHECK_THAT(repeated.support_layers()[i]->height,  Catch::Matchers::WithinAbs(po.support_layers()[i]->height, 1e-12));
    }
    CHECK(support_gcode_motion(Slic3r::Test::gcode(again)).support_z == motion.support_z);
}

// The requested gap is a millimetre distance, so it is printed exactly whenever the material under it can be
// printed at all: whole multiples of the layer height need no extra layer, a fraction gets one thin layer,
// and a fraction thinner than the profile's minimum is printed by replacing the contact layer's slab with a
// stack that starts one grid layer lower. Only when even that slab is unprintable does the contact stay on
// the whole layer below, and the gap comes out wider than requested - never narrower.
TEST_CASE("An organic top gap ends at the requested Z unless its remainder is below the minimum layer height",
          "[TreeSupportOrganicGapExact]")
{
    const TriangleMesh mesh = two_tier_mesh();
    const double       gap  = GENERATE(0.0, 0.1, 0.12, 0.19, 0.199999, 0.2, 0.3, 0.399999);
    INFO("support_top_z_distance " << gap);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();
    // The plane the gap is measured from: the bottom of the object layer that owns the plate.
    const double layer_bottom = plate_underside_z(po);

    // The object layers are the 0.2 mm stack, whatever the gap asked for.
    REQUIRE(po.layer_count() == 95);
    for (const Layer *layer : po.layers()) {
        INFO("object layer " << layer->print_z);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(0.2, 1e-9));
    }

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    const SupportLayer &contact = *printed_layers.back();

    // The gap split: the contact layer of the object grid, the remainder above it, and whether that
    // remainder is printable on this profile. The printable minimum is the profile's own
    // min_layer_height, the same number the planner refuses on.
    const double min_layer_height = po.slicing_parameters().min_layer_height;
    const double max_layer_height = po.slicing_parameters().max_suport_layer_height;
    const double target     = layer_bottom - gap;
    const double grid_top   = std::floor((target + 1e-9) / 0.2) * 0.2;
    const double remainder  = target - grid_top;
    const bool   thin_layer = remainder > EPSILON && remainder + EPSILON >= min_layer_height;
    // A remainder below the minimum cannot finish the gap on top of the contact layer. It can still be
    // printed exactly by replacing that layer's slab: the stack starts one object layer lower, so it prints
    // a whole layer height plus the remainder, and that material has to split into layers this profile
    // accepts. The bounds below are stated from the design, not read back from the planner.
    const double replaced_slab = remainder + 0.2;
    const size_t replaced_min  = max_layer_height > EPSILON ?
        std::max<size_t>(1, size_t(std::ceil((replaced_slab - EPSILON) / max_layer_height))) : 1;
    const size_t replaced_max  = min_layer_height > EPSILON ?
        (std::floor((replaced_slab + EPSILON) / min_layer_height) >= 1. ?
            size_t(std::floor((replaced_slab + EPSILON) / min_layer_height)) : 0) : replaced_min;
    const bool   replacement = !thin_layer && remainder > EPSILON && replaced_min <= replaced_max;
    const bool   exact_gap   = thin_layer || replacement;
    const double expected    = exact_gap ? std::floor(target * 1e6) / 1e6 : grid_top;
    INFO("contact print_z " << contact.print_z << " height " << contact.height << " expected " << expected
                            << " remainder " << remainder << " min layer height " << min_layer_height
                            << " replacement " << replacement);
    CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(expected, 1e-6));
    // The air gap never gets narrower than requested: a rounded-up remainder could lift the contact onto a
    // grid top that sits above the requested Z.
    CHECK(contact.print_z <= target + 1e-9);
    // No two support layers share a print_z. If a remainder were lifted onto a grid layer top, the two top
    // contacts at that Z would merge into one support layer and one of the two areas would lose its
    // toolpaths (generate_support_layers() keeps at most one top contact per print_z).
    std::set<double> support_print_zs;
    for (const SupportLayer *layer : po.support_layers())
        CHECK(support_print_zs.insert(micron_rounded(layer->print_z)).second);
    if (exact_gap)
        CHECK_THAT(layer_bottom - contact.print_z, Catch::Matchers::WithinAbs(gap, 1e-6));
    else {
        // A requested Z that already is a layer top (gap 0, or a whole multiple of the layer height) needs
        // no extra layer and is exact; any other remainder the profile cannot print leaves the contact on
        // the whole layer below, so the gap is wider - up to one layer, never narrower.
        CHECK(layer_bottom - contact.print_z >= gap - 1e-9);
        CHECK(layer_bottom - contact.print_z < gap + 0.2);
    }
    // An exact request is a layer of its own; anything else leaves the top on the object grid.
    for (const SupportLayer *layer : printed_layers) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer->print_z - layer->bottom_z(), 1e-6));
        CHECK(check_layer_paths_thickness(*layer, po) > 0);
    }
    if (thin_layer && std::abs(contact.print_z - target) < 1e-6) {
        REQUIRE(printed_layers.size() > 1);
        check_supported_from_below(contact, *printed_layers[printed_layers.size() - 2]);
    }

    const GcodeMotion motion = support_gcode_motion(Slic3r::Test::gcode(print));
    REQUIRE(! motion.support_moves.empty());
    CHECK(motion.extrusion_at(contact.print_z) > 0.);
}

// independent_support_layer_height is the switch for whether support may print layers of its own between
// the object's layers. Organic plans its branches, its collision volumes and its branch indices on the
// object's layer grid either way - none of that may move - and the top-interface band is the one place where
// it can print support layers that are not object layers. On a fixed 0.2 mm profile,
// support_top_z_distance 0.15 leaves a 0.05 mm remainder above the object layer that carries the plate;
// with two top interface layers the band replaces both interface slabs and prints a falling pair of layers
// ending at the requested Z. With the option off the contact stays on the whole object layer, so the
// printed air gap is one whole layer - wider than requested, never narrower - and no support layer leaves
// the object's grid.
TEST_CASE("An organic top gap prints its own interface band only with independent support layer heights on",
          "[TreeSupportOrganicGap]")
{
    constexpr double layer_height = 0.2;
    constexpr double gap          = 0.15;
    const bool       independent  = GENERATE(true, false);
    INFO("independent_support_layer_height " << independent);

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "independent_support_layer_height", independent ? 1 : 0 },
        { "support_top_z_distance",           gap },
        { "support_interface_top_layers",     2 },
        // The 0.05 remainder above the contact layer has to be printable for the exact output layer to
        // exist. The test states that bound instead of relying on a profile default it never set.
        { "min_layer_height",                 0.04 },
    });
    const PrintObject &po = *print.objects().front();
    REQUIRE_THAT(po.slicing_parameters().min_layer_height, Catch::Matchers::WithinAbs(0.04, 1e-9));

    // The object's own stack is the slicing result and stays the 0.2 mm stack: no support setting may buy
    // the gap by rewriting it.
    REQUIRE(po.layer_count() == 95);
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        INFO("object layer " << i);
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(layer_height, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(layer_height * double(i + 1), 1e-9));
    }

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    // The requested Z, and the highest object layer that still keeps the requested gap under the plate.
    const double target   = layer_bottom - gap;
    const double grid_top = std::floor((target + 1e-9) / layer_height) * layer_height;
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });

    // A layer that is not on an object layer top is a support output layer of its own.
    const auto off_grid = [&po](const SupportLayer &layer) { return object_layer_at(po, layer.print_z) == nullptr; };
    const SupportLayer &contact = *printed_layers.back();

    if (independent) {
        // The band's top layer reaches the requested Z, is a real layer of its own and stands on the band's
        // lower layer, which in turn stands on the grid fence below both interface slabs.
        CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(target, 1e-6));
        CHECK(contact.print_z <= target + 1e-9);
        CHECK_THAT(contact.bottom_z(), Catch::Matchers::WithinAbs(expected.band_print_zs.front(), 1e-6));
        CHECK(contact.height > 0.);
        CHECK(contact.height >= po.slicing_parameters().min_layer_height - 1e-9);
        CHECK(contact.height <= po.slicing_parameters().max_suport_layer_height + 1e-9);
        CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
        CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(contact.print_z - contact.bottom_z(), 1e-6));
        REQUIRE(printed_layers.size() > 1);
        const SupportLayer &below = *printed_layers[printed_layers.size() - 2];
        CHECK_THAT(below.print_z, Catch::Matchers::WithinAbs(expected.band_print_zs.front(), 1e-6));
        CHECK_THAT(below.bottom_z(), Catch::Matchers::WithinAbs(expected.band_bottom, 1e-6));
        CHECK_THAT(below.height, Catch::Matchers::WithinAbs(expected.band_heights.front(), 1e-6));
        // The graded sequence falls from the bottom layer to the top one.
        CHECK(contact.height < below.height);
        check_supported_from_below(contact, below);
        // Real material: the contact area has toolpaths, and every path is as thick as the layer.
        CHECK(! support_covered_area(contact).empty());
        CHECK(check_layer_paths_thickness(contact, po) > 0);
        // The rest of the stack never left the object grid: only the two band layers are off-grid.
        size_t off_grid_layers = 0;
        for (const SupportLayer *layer : printed_layers)
            off_grid_layers += off_grid(*layer) ? 1 : 0;
        CHECK(off_grid_layers == expected.band_layers);
        // The layer is really printed: the machine moves to its Z and extrudes support there.
        const GcodeMotion motion = support_gcode_motion(Slic3r::Test::gcode(print));
        CHECK(motion.extrusion_at(contact.print_z) > 0.);
        // Same input, same layers.
        Slic3r::Print again;
        slice_with_tree_support(two_tier_mesh(), again, "organic", 30, 0, 0, {
            { "independent_support_layer_height", 1 },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
            { "min_layer_height",                 0.04 },
        });
        const PrintObject &repeated = *again.objects().front();
        REQUIRE(repeated.support_layers().size() == po.support_layers().size());
        for (size_t i = 0; i < po.support_layers().size(); ++ i)
            CHECK_THAT(repeated.support_layers()[i]->print_z, Catch::Matchers::WithinAbs(po.support_layers()[i]->print_z, 1e-12));
    } else {
        // I1 compatibility semantics: this branch is what an existing project with the key stored
        // explicitly off takes, and it is also the state DynamicPrintConfig::normalize_fdm_2() produces
        // for the key whenever a prime tower is printed (the two are mutually exclusive in that
        // normalisation; that half is covered by test_print.cpp "A released print reproduces the config
        // normalization it sliced with"). No migration key is added, so those projects silently lose the
        // top-local layer - the assertions below state what that means: the gap widens by up to one layer
        // height and never narrows.
        CHECK_FALSE(print.config().independent_support_layer_height);
        // No output layer of its own: every printed support layer sits on an object layer and prints that
        // layer's height, the top contact included. The gap is therefore one whole layer wide.
        for (const SupportLayer *layer : printed_layers) {
            INFO("support layer print_z " << layer->print_z << " height " << layer->height);
            const Layer *owning = object_layer_at(po, layer->print_z);
            CHECK(owning != nullptr);
            // Nothing is printed at the requested Z: without the independent layer the gap can only widen.
            CHECK(std::abs(layer->print_z - target) > 1e-6);
            if (owning != nullptr)
                CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(owning->height, 1e-9));
        }
        CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-9));
        CHECK(layer_bottom - contact.print_z >= gap - 1e-9);
        CHECK_THAT(layer_bottom - contact.print_z, Catch::Matchers::WithinAbs(layer_height, 1e-9));
    }
}

// With independent_support_layer_height off the exact gap cannot be finished by a support layer of its
// own: the contact stays on the whole object layer and the printed gap widens. The widening is reported
// through the warning channel so the user can see why the requested gap was not printed - never silent.
TEST_CASE("An organic top gap with independent support layer height off is reported and only widened",
          "[TreeSupportOrganicGap]")
{
    constexpr double layer_height = 0.2;
    constexpr double gap          = 0.15;
    const bool       independent  = GENERATE(true, false);
    INFO("independent_support_layer_height " << independent);

    Slic3r::Print print;
    std::string    text;
    {
        ScopedStdoutCapture capture;
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", independent ? 1 : 0 },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
        });
        text = capture.finish();
    }
    const PrintObject &po = *print.objects().front();

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    const double target   = layer_bottom - gap;
    const double grid_top = std::floor((target + 1e-9) / layer_height) * layer_height;
    // The fixture really needs an output layer of its own: 0.05 mm is below the profile's minimum height.
    REQUIRE_THAT(target - grid_top, Catch::Matchers::WithinAbs(0.05, 1e-6));
    REQUIRE(po.slicing_parameters().min_layer_height > 0.05 + EPSILON);

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    size_t off_grid_layers = 0;
    for (const SupportLayer *layer : printed_layers)
        off_grid_layers += object_layer_at(po, layer->print_z) == nullptr ? 1 : 0;
    const SupportLayer &contact = *printed_layers.back();

    INFO("independent " << independent << " off-grid layers " << off_grid_layers << " warnings "
                        << warning_count(text));
    if (independent) {
        // Negative control: with the switch on the gap is finished by an off-grid output layer and the
        // off warning is not emitted - so the off branch cannot pass on a warning that is always printed.
        REQUIRE(off_grid_layers >= 1);
        CHECK(text.find("independent support layer height") == std::string::npos);
        CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(std::floor(target * 1e6) / 1e6, 1e-9));
    } else {
        // The widening is reported, and only the widening happens: every printed layer stays on an object
        // layer, the contact ends at the grid top and the gap is wider than requested, never narrower.
        CHECK(warning_count(text) >= 1);
        CHECK(text.find("independent support layer height is off") != std::string::npos);
        CHECK(off_grid_layers == 0);
        CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-9));
        CHECK(layer_bottom - contact.print_z >= gap - 1e-9);
    }
}

// The contract of a top-local output layer on its own, without a slice: G is read and never renumbered, O
// names the object layers on either side of the finished slab, P is only the output stack's order, and
// exact / refuse / widen are decided by the planner and the installer together. The plan carries the Z
// boundaries, the material is resolved separately from the source layer, and the installer validates both.
TEST_CASE("An organic output layer maps back to its source slab and refuses an unprintable remainder",
          "[TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    // The object grid of a fixed 0.2 mm profile: entry 7 is the layer [1.4, 1.6].
    TreeSupportLayerGrid grid;
    for (int i = 0; i < 10; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.print_z       = 0.2 * double(i + 1);
        entry.bottom_z      = 0.2 * double(i);
        entry.obj_bottom_z  = entry.bottom_z;
        entry.height        = 0.2;
        entry.obj_layer_idx = LayerIndex(i);
        grid.entries.emplace_back(entry);
    }
    REQUIRE(grid.raft_layers == 0);

    const Polygons area_a { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(5., 0.),
                                       Point::new_scale(5., 5.), Point::new_scale(0., 5.) } } };
    const Polygons area_b { Polygon{ { Point::new_scale(6., 0.), Point::new_scale(10., 0.),
                                       Point::new_scale(10., 5.), Point::new_scale(6., 5.) } } };

    // Plans and installs one contact area, naming the G entry its material was taken from.
    const auto install = [&grid](std::map<double, OrganicSupportOutputLayer> &layers, LayerIndex contact,
                                 double contact_top_z, double min_height, const Polygons &polygons,
                                 LayerIndex material_source) {
        return add_top_local_output_layers(
            layers, plan_top_local_layers(grid, contact, contact_top_z, min_height, 0.2),
            { polygons, material_source });
    };

    std::map<double, OrganicSupportOutputLayer> layers;
    // G 7 stands on [1.4, 1.6]; the requested 1.65 finishes 0.05 above its top, inside the next slab.
    REQUIRE(install(layers, 7, 1.65, 0.04, area_a, 7) == TopLocalOutputLayerResult::Added);
    REQUIRE(layers.size() == 1);
    {
        const OrganicSupportOutputLayer &layer = layers.begin()->second;
        CHECK_THAT(layer.bottom_z, Catch::Matchers::WithinAbs(1.6, 1e-12));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(1.65, 1e-12));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(0.05, 1e-12));
        CHECK(! layer.polygons.empty());
        CHECK(area(layer.polygons) > 0.);
        // G and O map back to the slab the layer stands on and to the next grid entry above that slab.
        // The upper entry is the slab's bound, not necessarily the layer that owns the overhang.
        CHECK(layer.mapping.source_layer_below == 7);
        CHECK(layer.mapping.source_layer_above == 8);
        CHECK(layer.mapping.object_layer_below == 7);
        CHECK(layer.mapping.object_layer_above == 8);
        CHECK_THAT(layer.mapping.source_bottom_z, Catch::Matchers::WithinAbs(1.6, 1e-12));
        CHECK_THAT(layer.mapping.source_next_top_z, Catch::Matchers::WithinAbs(1.8, 1e-12));
        CHECK(layer.mapping.plan_index == 0);
        CHECK(layer.mapping.plan_size == 1);
    }

    // A second area at the same Z joins that output layer instead of creating a near duplicate.
    const double area_before_merge = area(layers.begin()->second.polygons);
    REQUIRE(install(layers, 7, 1.65, 0.04, area_b, 7) == TopLocalOutputLayerResult::Added);
    CHECK(layers.size() == 1);
    CHECK(area(layers.begin()->second.polygons) > area_before_merge);

    // A different Z in the same slab is a second output layer; P is their ascending print_z order.
    REQUIRE(install(layers, 7, 1.7, 0.04, area_a, 7) == TopLocalOutputLayerResult::Added);
    REQUIRE(layers.size() == 2);
    CHECK_THAT(layers.begin()->second.print_z, Catch::Matchers::WithinAbs(1.65, 1e-12));
    CHECK_THAT(layers.rbegin()->second.print_z, Catch::Matchers::WithinAbs(1.7, 1e-12));

    // A remainder thinner than the printable minimum is refused: the contact stays on the whole layer
    // below, which widens the gap instead of printing a layer the profile cannot print.
    REQUIRE(install(layers, 7, 1.65, 0.08, area_a, 7) == TopLocalOutputLayerResult::Refused);
    CHECK(layers.size() == 2);
    // A remainder within EPSILON of the next grid top would be grouped onto that layer and lifted, which
    // would narrow the gap: refused, same as before.
    REQUIRE(install(layers, 7, 1.8 - 0.5 * EPSILON, 0.04, area_a, 7) == TopLocalOutputLayerResult::Refused);
    CHECK(layers.size() == 2);
    // A gap that already ends on the contact layer's top needs no output layer at all.
    REQUIRE(install(layers, 7, 1.6, 0.04, area_a, 7) == TopLocalOutputLayerResult::None);
    CHECK(layers.size() == 2);
    // Empty material and a G outside the grid are no-ops, not empty layers. Empty material is reported as
    // NoMaterial: a Z-only placeholder is never installed. A negative G is out of range in the same way;
    // a grid is never indexed backwards.
    REQUIRE(install(layers, 7, 1.65, 0.04, Polygons{}, 7) == TopLocalOutputLayerResult::NoMaterial);
    REQUIRE(install(layers, LayerIndex(grid.size()), 1.65, 0.04, area_a, LayerIndex(grid.size())) ==
            TopLocalOutputLayerResult::None);
    REQUIRE(install(layers, -1, 1.65, 0.04, area_a, -1) == TopLocalOutputLayerResult::None);
    // The topmost entry has no next entry: a gap that would end inside the slab above it has no entity to
    // name as source_layer_above, and reading entries[contact_layer + 1] there would run off the vector.
    // It is rejected outright rather than served by extrapolating grid.z() past the last entry.
    REQUIRE(install(layers, LayerIndex(grid.size()) - 1, 2.05, 0.04, area_a, LayerIndex(grid.size()) - 1) ==
            TopLocalOutputLayerResult::None);
    CHECK(layers.size() == 2);

    // The key is the existing bool and defaults on: a project that does not carry it keeps the organic
    // behaviour this branch already has, and only an explicit false turns the output layer off.
    const DynamicPrintConfig defaults = DynamicPrintConfig::full_print_config();
    REQUIRE(defaults.has("independent_support_layer_height"));
    CHECK(defaults.option<ConfigOptionBool>("independent_support_layer_height")->value);

    // The planner only read the grid: same entries, same G and O, nothing inserted, no object layer moved.
    REQUIRE(grid.size() == 10);
    for (size_t i = 0; i < grid.size(); ++ i) {
        INFO("grid entry " << i);
        CHECK_THAT(grid.entries[i].print_z, Catch::Matchers::WithinAbs(0.2 * double(i + 1), 1e-12));
        CHECK_THAT(grid.entries[i].bottom_z, Catch::Matchers::WithinAbs(0.2 * double(i), 1e-12));
        CHECK_THAT(grid.entries[i].height, Catch::Matchers::WithinAbs(0.2, 1e-12));
        CHECK(grid.entries[i].obj_layer_idx == LayerIndex(i));
    }
}

// The top-local layer plan on its own: the Z boundaries, the heights and the P order of the support
// layers that finish one air gap. Every layer is real material with a height inside the support
// profile's [min_layer_height, max_suport_layer_height], the layers are contiguous and every one maps
// back to the G slab and the O layers it finishes. The object grid is only read, never rewritten.
TEST_CASE("A top-local layer plan splits its slab into layers of a printable height",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapPlanner]")
{
    using namespace Slic3r::TreeSupport3D;

    // The grid build_layer_grid() produces for a list of layer heights: one entry per layer, with the
    // first `raft` entries standing for raft layers, which own no object layer.
    auto make_grid = [](const std::vector<double> &heights, size_t raft = 0) {
        TreeSupportLayerGrid grid;
        double               bottom = 0.;
        for (size_t i = 0; i < heights.size(); ++ i) {
            TreeSupportLayerGrid::Entry entry;
            entry.bottom_z      = bottom;
            entry.obj_bottom_z  = bottom;
            entry.print_z       = bottom + heights[i];
            entry.height        = heights[i];
            entry.obj_layer_idx = i < raft ? LayerIndex(-1) : LayerIndex(i - raft);
            bottom              = entry.print_z;
            grid.entries.emplace_back(entry);
        }
        grid.raft_layers = raft;
        return grid;
    };

    SECTION("A fixed 0.2 mm grid finishes a 0.1 mm gap in one layer of its own height") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // Entry 6 is the layer [1.2, 1.4] and the overhang starts at 1.6, so a 0.1 mm gap asks for a
        // support top at 1.5: 0.1 mm of material on top of the grid layer.
        const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 6, 1.5, 0.08, 0.2);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 1);
        CHECK(plan.refusal == TopLocalRefusalReason::None);
        const OrganicSupportOutputLayer &layer = plan.layers.front();
        CHECK_THAT(layer.bottom_z, Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(1.5, 1e-9));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(0.1, 1e-9));
        // The layer is thinner than the object's 0.2 mm: this different height is the point of an
        // independent support layer.
        CHECK(layer.height < grid.h(6) - 1e-9);
        // G and O map back to the slab it stands on and to the entry directly above that slab.
        CHECK(layer.mapping.source_layer_below == 6);
        CHECK(layer.mapping.source_layer_above == 7);
        CHECK(layer.mapping.object_layer_below == 6);
        CHECK(layer.mapping.object_layer_above == 7);
        CHECK_THAT(layer.mapping.source_bottom_z, Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(layer.mapping.source_next_top_z, Catch::Matchers::WithinAbs(1.6, 1e-9));
        CHECK(layer.mapping.plan_index == 0);
        CHECK(layer.mapping.plan_size == 1);
    }

    SECTION("A 0.15 mm gap on a 0.2 mm grid is refused at min 0.08 instead of faked") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // The requested top is 0.05 above the contact layer's top. That is the whole material a finishing
        // layer could print, and 0.05 is below the profile's 0.08 minimum. No split helps - splitting can
        // only make the pieces thinner - and ending the support higher would narrow the gap. So the
        // contact stays on the whole layer below and the printed gap widens from 0.15 to 0.2.
        const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 6, 1.45, 0.08, 0.2);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Refused);
        CHECK(plan.refusal == TopLocalRefusalReason::BelowMinHeight);
        CHECK(plan.layers.empty());
        // The refusal is caused by the minimum layer height and by nothing else: the material it would
        // have to print is exactly this thick.
        CHECK_THAT(grid.z(7) - 0.15 - grid.z(6), Catch::Matchers::WithinAbs(0.05, 1e-9));
        CHECK(0.05 < 0.08);
    }

    SECTION("A slab thicker than the support maximum is split into two printable layers") {
        // 0.3 mm object layers - a 0.4 mm nozzle printing at its maximum - with the support printed
        // through a 0.2 mm support nozzle, whose maximum layer height is 0.15. A 0.1 mm gap under a
        // 0.3 mm layer leaves 0.2 mm of material, which no single support layer may print.
        const TreeSupportLayerGrid grid  = make_grid(std::vector<double>(6, 0.3));
        // Entry 2 is the layer [0.6, 0.9] and the overhang starts at 1.2.
        const OrganicTopLocalPlan  plan  = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.15);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 2);
        CHECK(plan.refusal == TopLocalRefusalReason::None);
        CHECK_THAT(plan.layers[0].bottom_z, Catch::Matchers::WithinAbs(0.9, 1e-9));
        CHECK_THAT(plan.layers[0].print_z, Catch::Matchers::WithinAbs(1.0, 1e-9));
        CHECK_THAT(plan.layers[0].height, Catch::Matchers::WithinAbs(0.1, 1e-9));
        CHECK_THAT(plan.layers[1].bottom_z, Catch::Matchers::WithinAbs(1.0, 1e-9));
        CHECK_THAT(plan.layers[1].print_z, Catch::Matchers::WithinAbs(1.1, 1e-9));
        CHECK_THAT(plan.layers[1].height, Catch::Matchers::WithinAbs(0.1, 1e-9));
        for (const OrganicSupportOutputLayer &layer : plan.layers) {
            INFO("layer " << layer.mapping.plan_index);
            // Every layer of the plan is printable on this profile ...
            CHECK(layer.height >= 0.08 - 1e-9);
            CHECK(layer.height <= 0.15 + 1e-9);
            // ... and is a support layer, not an object layer: 0.1 against the object's 0.3.
            CHECK(layer.height < grid.h(3) - 1e-9);
            // All of them finish the same source slab, so they share its G and O mapping.
            CHECK(layer.mapping.source_layer_below == 2);
            CHECK(layer.mapping.source_layer_above == 3);
            CHECK(layer.mapping.object_layer_below == 2);
            CHECK(layer.mapping.object_layer_above == 3);
            CHECK_THAT(layer.mapping.source_bottom_z, Catch::Matchers::WithinAbs(0.9, 1e-9));
            CHECK_THAT(layer.mapping.source_next_top_z, Catch::Matchers::WithinAbs(1.2, 1e-9));
            CHECK(layer.mapping.plan_size == 2);
        }
        // P order is the print order: 0 stands on the grid top, 1 stands on 0, and nothing is missing in
        // between, so the stack is contiguous.
        CHECK(plan.layers[0].mapping.plan_index == 0);
        CHECK(plan.layers[1].mapping.plan_index == 1);
        CHECK_THAT(plan.layers[1].bottom_z, Catch::Matchers::WithinAbs(plan.layers[0].print_z, 1e-12));
        CHECK_THAT(plan.layers[0].bottom_z, Catch::Matchers::WithinAbs(grid.z(2), 1e-12));
    }

    SECTION("The minimum and the maximum layer height bound the plan") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(6, 0.3));
        // Exactly the maximum: one layer of 0.2 is still allowed.
        const OrganicTopLocalPlan at_max = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.2);
        REQUIRE(at_max.result == TopLocalOutputLayerResult::Added);
        REQUIRE(at_max.layers.size() == 1);
        CHECK_THAT(at_max.layers.front().height, Catch::Matchers::WithinAbs(0.2, 1e-9));
        // Just above the maximum: split instead of printing a layer that is too thick.
        const OrganicTopLocalPlan above_max = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.19);
        REQUIRE(above_max.result == TopLocalOutputLayerResult::Added);
        REQUIRE(above_max.layers.size() == 2);
        for (const OrganicSupportOutputLayer &layer : above_max.layers)
            CHECK(layer.height <= 0.19 + 1e-9);
        // Exactly the minimum: one layer of 0.08 is still allowed.
        const OrganicTopLocalPlan at_min = plan_top_local_layers(grid, 2, 0.98, 0.08, 0.2);
        REQUIRE(at_min.result == TopLocalOutputLayerResult::Added);
        REQUIRE(at_min.layers.size() == 1);
        CHECK_THAT(at_min.layers.front().height, Catch::Matchers::WithinAbs(0.08, 1e-9));
        // Below the minimum: refused, because printing it would need a layer the profile cannot print.
        const OrganicTopLocalPlan below_min = plan_top_local_layers(grid, 2, 0.979, 0.08, 0.2);
        REQUIRE(below_min.result == TopLocalOutputLayerResult::Refused);
        CHECK(below_min.refusal == TopLocalRefusalReason::BelowMinHeight);
        CHECK(below_min.layers.empty());
        // 0.23 does not fit either bound: two layers would be 0.115 each, below the 0.12 minimum.
        const OrganicTopLocalPlan unsplittable = plan_top_local_layers(grid, 2, 1.13, 0.12, 0.2);
        REQUIRE(unsplittable.result == TopLocalOutputLayerResult::Refused);
        CHECK(unsplittable.refusal == TopLocalRefusalReason::InfeasibleSplit);
        CHECK(unsplittable.layers.empty());
    }

    SECTION("A contact standing on a raft layer is refused and an object contact above it is planned") {
        // Two raft layers, then 0.2 mm object layers: entries 0 and 1 are the raft.
        const TreeSupportLayerGrid grid = make_grid({ 0.3, 0.3, 0.2, 0.2, 0.2, 0.2 }, 2);
        REQUIRE(grid.raft_layers == 2);
        REQUIRE(grid.entries[1].obj_layer_idx == -1);
        // A slab above a raft layer is the raft-to-object gap, which the raft contact owns: no top-local
        // layer stands on a raft layer, because there is no object layer below it to map onto.
        const OrganicTopLocalPlan on_raft = plan_top_local_layers(grid, 1, 0.5, 0.08, 0.2);
        REQUIRE(on_raft.result == TopLocalOutputLayerResult::Refused);
        CHECK(on_raft.refusal == TopLocalRefusalReason::NotAnObjectLayer);
        CHECK(on_raft.layers.empty());
        // Entry 3 is the object layer [0.8, 1.0] and is planned exactly as it is on a raftless grid.
        const OrganicTopLocalPlan on_object = plan_top_local_layers(grid, 3, 1.13, 0.08, 0.2);
        REQUIRE(on_object.result == TopLocalOutputLayerResult::Added);
        REQUIRE(on_object.layers.size() == 1);
        CHECK_THAT(on_object.layers.front().bottom_z, Catch::Matchers::WithinAbs(1.0, 1e-9));
        CHECK_THAT(on_object.layers.front().print_z, Catch::Matchers::WithinAbs(1.13, 1e-9));
        CHECK(on_object.layers.front().mapping.object_layer_below == 1);
        CHECK(on_object.layers.front().mapping.object_layer_above == 2);
    }

    SECTION("The plan is the same in a shifted Z frame, as a belt print's grid is") {
        // build_layer_grid() removes the belt's global Z offset from the object layers, so the plan may
        // not depend on where the stack starts. The same stack shifted down by an offset gives the same
        // heights at the shifted Zs.
        TreeSupportLayerGrid shifted = make_grid(std::vector<double>(6, 0.3));
        const TreeSupportLayerGrid grid = shifted;
        const double offset = 0.32;
        for (TreeSupportLayerGrid::Entry &entry : shifted.entries) {
            entry.print_z      -= offset;
            entry.bottom_z     -= offset;
            entry.obj_bottom_z -= offset;
        }
        const OrganicTopLocalPlan plan         = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.15);
        const OrganicTopLocalPlan shifted_plan = plan_top_local_layers(shifted, 2, 1.1 - offset, 0.08, 0.15);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(shifted_plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == shifted_plan.layers.size());
        for (size_t i = 0; i < plan.layers.size(); ++ i) {
            INFO("layer " << i);
            // The frame shift is exact in double, but the plan floors its Zs to the micron, so compare
            // the height with that resolution.
            CHECK_THAT(shifted_plan.layers[i].height, Catch::Matchers::WithinAbs(plan.layers[i].height, 1e-6));
            CHECK_THAT(shifted_plan.layers[i].print_z, Catch::Matchers::WithinAbs(plan.layers[i].print_z - offset, 1e-6));
            CHECK_THAT(shifted_plan.layers[i].bottom_z, Catch::Matchers::WithinAbs(plan.layers[i].bottom_z - offset, 1e-6));
            CHECK(shifted_plan.layers[i].mapping.plan_index == plan.layers[i].mapping.plan_index);
            CHECK(shifted_plan.layers[i].mapping.plan_size == plan.layers[i].mapping.plan_size);
        }
    }

    SECTION("The installer adds every planned layer in P order with the same contact area") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(6, 0.3));
        const Polygons contact_area { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(5., 0.),
                                                Point::new_scale(5., 5.), Point::new_scale(0., 5.) } } };
        const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.15);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        std::map<double, OrganicSupportOutputLayer> layers;
        // The material is resolved from the slab the plan stands on, so the installer checks its G.
        REQUIRE(add_top_local_output_layers(layers, plan, { contact_area, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 2);
        // The map is keyed by print_z, so iterating it is the P order the installer relies on.
        size_t index = 0;
        for (const auto &entry : layers) {
            INFO("output layer " << index);
            CHECK_THAT(entry.second.print_z, Catch::Matchers::WithinAbs(0.9 + 0.1 * double(index + 1), 1e-9));
            CHECK_THAT(entry.second.bottom_z, Catch::Matchers::WithinAbs(0.9 + 0.1 * double(index), 1e-9));
            CHECK(entry.second.mapping.plan_index == index);
            CHECK(entry.second.mapping.plan_size == 2);
            // Every layer carries the real contact area, not an empty Z-only placeholder.
            CHECK_THAT(area(entry.second.polygons), Catch::Matchers::WithinAbs(area(contact_area), 1e-6));
            ++ index;
        }
        // A refused plan installs nothing.
        std::map<double, OrganicSupportOutputLayer> refused;
        REQUIRE(add_top_local_output_layers(
                    refused, plan_top_local_layers(grid, 2, 0.98 - 0.001, 0.08, 0.15),
                    { contact_area, 2 }) == TopLocalOutputLayerResult::Refused);
        CHECK(refused.empty());
    }

    SECTION("A thick first layer sets where the support stands") {
        // 0.3 mm first layer, then 0.2 mm layers - a 0.4 mm nozzle at its first-layer maximum. The support
        // stands on the second layer at 0.5, so the thick first layer shifts every Z. It is never the slab
        // that gets split: material starts on an object layer top, and place_top_contact never returns layer
        // 0 either, so the first layer has no layer below it to carry a top-local output layer.
        const TreeSupportLayerGrid grid = make_grid({ 0.3, 0.2, 0.2, 0.2, 0.2, 0.2 });
        REQUIRE_THAT(grid.h(0), Catch::Matchers::WithinAbs(0.3, 1e-12));
        REQUIRE_THAT(grid.z(1), Catch::Matchers::WithinAbs(0.5, 1e-9));
        // The slab above the contact is [0.5, 0.7]; a 0.1 gap under the overhang at 0.7 asks for a top at
        // 0.6, i.e. 0.1 of support material on top of the second layer.
        const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 1, 0.6, 0.08, 0.2);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 1);
        CHECK_THAT(plan.layers.front().bottom_z, Catch::Matchers::WithinAbs(0.5, 1e-9));
        CHECK_THAT(plan.layers.front().print_z, Catch::Matchers::WithinAbs(0.6, 1e-9));
        CHECK_THAT(plan.layers.front().height, Catch::Matchers::WithinAbs(0.1, 1e-9));
        CHECK(plan.layers.front().mapping.source_layer_below == 1);
        CHECK(plan.layers.front().mapping.source_layer_above == 2);
        CHECK(plan.layers.front().mapping.object_layer_below == 1);
        CHECK(plan.layers.front().mapping.object_layer_above == 2);
        // A 0.08 maximum would need the same 0.1 as two 0.05 layers, below the minimum: refused rather than
        // printed thin, and the thick layer is left alone either way.
        const OrganicTopLocalPlan too_thin = plan_top_local_layers(grid, 1, 0.6, 0.08, 0.08);
        REQUIRE(too_thin.result == TopLocalOutputLayerResult::Refused);
        CHECK(too_thin.refusal == TopLocalRefusalReason::InfeasibleSplit);
        CHECK(too_thin.layers.empty());
        REQUIRE_THAT(grid.h(0), Catch::Matchers::WithinAbs(0.3, 1e-12));
    }

    SECTION("A variable layer height grid plans against the slab it stands on") {
        // 0.2 mm layers below, then 0.23 mm layers. The slab entry 2 stands on is 0.23 mm high - thicker
        // than the 0.2 mm support maximum - so the remainder is split by the slab's own height, not by the
        // object's nominal layer height.
        const TreeSupportLayerGrid grid = make_grid({ 0.2, 0.2, 0.23, 0.23, 0.23, 0.23 });
        REQUIRE_THAT(grid.h(2), Catch::Matchers::WithinAbs(0.23, 1e-12));
        // Entry 2 stands at 0.63 and the next top is 0.86, so 0.23 is the slab the support reaches into; a
        // 0.06 gap leaves 0.17 of material, which no single 0.15 layer may print.
        const OrganicTopLocalPlan split = plan_top_local_layers(grid, 2, 0.8, 0.08, 0.15);
        REQUIRE(split.result == TopLocalOutputLayerResult::Added);
        REQUIRE(split.layers.size() == 2);
        // The boundaries are floored to the micron, so compare the heights with that resolution.
        CHECK_THAT(split.layers[0].bottom_z, Catch::Matchers::WithinAbs(0.63, 1e-6));
        CHECK_THAT(split.layers[0].height, Catch::Matchers::WithinAbs(0.085, 2e-6));
        CHECK_THAT(split.layers[1].height, Catch::Matchers::WithinAbs(0.085, 2e-6));
        CHECK_THAT(split.layers[1].print_z, Catch::Matchers::WithinAbs(0.8, 1e-6));
        for (const OrganicSupportOutputLayer &layer : split.layers) {
            INFO("layer " << layer.mapping.plan_index);
            CHECK(layer.height >= 0.08 - 1e-9);
            CHECK(layer.height <= 0.15 + 1e-9);
            CHECK(layer.mapping.source_layer_below == 2);
            CHECK(layer.mapping.source_layer_above == 3);
            CHECK_THAT(layer.mapping.source_bottom_z, Catch::Matchers::WithinAbs(0.63, 1e-9));
            CHECK_THAT(layer.mapping.source_next_top_z, Catch::Matchers::WithinAbs(0.86, 1e-9));
        }
        // A 0.15 gap under the top of that 0.23 mm slab leaves exactly the 0.08 minimum: one layer, no split.
        const OrganicTopLocalPlan exact = plan_top_local_layers(grid, 2, 0.71, 0.08, 0.2);
        REQUIRE(exact.result == TopLocalOutputLayerResult::Added);
        REQUIRE(exact.layers.size() == 1);
        CHECK_THAT(exact.layers.front().height, Catch::Matchers::WithinAbs(0.08, 1e-9));
        CHECK_THAT(exact.layers.front().bottom_z, Catch::Matchers::WithinAbs(0.63, 1e-6));
    }

    SECTION("A fixed 0.2 mm grid finishes a 0.12 mm gap with one minimum-height layer") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // Entry 6 is [1.2, 1.4] and the overhang starts at 1.6, so a 0.12 gap asks for a top at 1.48: 0.08
        // of material, exactly the minimum. One layer, no split and no refusal.
        const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 6, 1.48, 0.08, 0.2);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 1);
        CHECK(plan.refusal == TopLocalRefusalReason::None);
        CHECK_THAT(plan.layers.front().bottom_z, Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(plan.layers.front().print_z, Catch::Matchers::WithinAbs(1.48, 1e-9));
        CHECK_THAT(plan.layers.front().height, Catch::Matchers::WithinAbs(0.08, 1e-9));
        CHECK(plan.layers.front().mapping.plan_index == 0);
        CHECK(plan.layers.front().mapping.plan_size == 1);
    }

    SECTION("The EPSILON slack at the slab top decides between a plan and a refusal") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // 1.6 is the next grid top. A requested top within EPSILON of it would be grouped with the layer
        // printed there and lifted, which narrows the gap: refused even though it is still below the top.
        const OrganicTopLocalPlan touching = plan_top_local_layers(grid, 6, 1.6 - 0.5 * EPSILON, 0.08, 0.2);
        REQUIRE(touching.result == TopLocalOutputLayerResult::Refused);
        CHECK(touching.refusal == TopLocalRefusalReason::CrossesNextGridTop);
        CHECK(touching.layers.empty());
        // The same request 1.5 EPSILON below the top is planned normally.
        const OrganicTopLocalPlan clear = plan_top_local_layers(grid, 6, 1.6 - 1.5 * EPSILON, 0.08, 0.2);
        REQUIRE(clear.result == TopLocalOutputLayerResult::Added);
        REQUIRE(clear.layers.size() == 1);
        CHECK_THAT(clear.layers.front().height, Catch::Matchers::WithinAbs(0.2 - 1.5 * EPSILON, 2e-6));
        CHECK(clear.layers.front().print_z + EPSILON < 1.6);
    }

    SECTION("The height bounds are enforced with EPSILON slack, not exactly") {
        // Entry 2 stands at 0.9 and the next grid top is 1.2, so the slab is 0.3 mm high.
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(6, 0.3));
        // Half an EPSILON over the 0.2 maximum is inside the slack: one layer, accepted.
        const OrganicTopLocalPlan above_max = plan_top_local_layers(grid, 2, 0.9 + 0.2 + 0.5 * EPSILON, 0.08, 0.2);
        REQUIRE(above_max.result == TopLocalOutputLayerResult::Added);
        REQUIRE(above_max.layers.size() == 1);
        CHECK(above_max.layers.front().height <= 0.2 + EPSILON);
        // 1.5 EPSILON over it no longer fits one layer, so the plan splits instead of printing it.
        const OrganicTopLocalPlan split = plan_top_local_layers(grid, 2, 0.9 + 0.2 + 1.5 * EPSILON, 0.08, 0.2);
        REQUIRE(split.result == TopLocalOutputLayerResult::Added);
        REQUIRE(split.layers.size() == 2);
        for (const OrganicSupportOutputLayer &layer : split.layers) {
            INFO("layer " << layer.mapping.plan_index);
            CHECK(layer.height <= 0.2 + EPSILON);
        }
        // Half an EPSILON under the 0.08 minimum is still one layer ...
        const OrganicTopLocalPlan under_min = plan_top_local_layers(grid, 2, 0.9 + 0.08 - 0.5 * EPSILON, 0.08, 0.2);
        REQUIRE(under_min.result == TopLocalOutputLayerResult::Added);
        REQUIRE(under_min.layers.size() == 1);
        CHECK(under_min.layers.front().height >= 0.08 - EPSILON);
        // ... 2 EPSILON under it is refused rather than printed thin.
        const OrganicTopLocalPlan too_thin = plan_top_local_layers(grid, 2, 0.9 + 0.08 - 2. * EPSILON, 0.08, 0.2);
        REQUIRE(too_thin.result == TopLocalOutputLayerResult::Refused);
        CHECK(too_thin.refusal == TopLocalRefusalReason::BelowMinHeight);
        CHECK(too_thin.layers.empty());
    }

    SECTION("A non-positive maximum means no maximum, and never bypasses the minimum") {
        // Entry 2 stands at 0.9 on the 0.3 mm grid; a requested top at 1.15 leaves 0.25 of material, more
        // than the profile's 0.2 maximum.
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(6, 0.3));
        // A real maximum splits it ...
        const OrganicTopLocalPlan limited = plan_top_local_layers(grid, 2, 1.15, 0.08, 0.2);
        REQUIRE(limited.result == TopLocalOutputLayerResult::Added);
        REQUIRE(limited.layers.size() == 2);
        for (const OrganicSupportOutputLayer &layer : limited.layers) {
            INFO("layer " << layer.mapping.plan_index);
            CHECK(layer.height <= 0.2 + EPSILON);
        }
        // ... while 0, a negative value and +infinity all mean "no maximum is known" and print it as one
        // layer, the shape the single-layer entry has always had.
        for (const double no_max : { 0., -1., std::numeric_limits<double>::infinity() }) {
            INFO("maximum " << no_max);
            const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 2, 1.15, 0.08, no_max);
            REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
            REQUIRE(plan.layers.size() == 1);
            CHECK(plan.refusal == TopLocalRefusalReason::None);
            CHECK_THAT(plan.layers.front().bottom_z, Catch::Matchers::WithinAbs(0.9, 1e-9));
            CHECK_THAT(plan.layers.front().print_z, Catch::Matchers::WithinAbs(1.15, 1e-9));
            CHECK_THAT(plan.layers.front().height, Catch::Matchers::WithinAbs(0.25, 1e-9));
        }
        // No maximum does not switch the minimum off either: 0.05 of material stays refused.
        for (const double no_max : { 0., -1., std::numeric_limits<double>::infinity() }) {
            INFO("maximum " << no_max);
            const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 2, 0.95, 0.08, no_max);
            REQUIRE(plan.result == TopLocalOutputLayerResult::Refused);
            CHECK(plan.refusal == TopLocalRefusalReason::BelowMinHeight);
            CHECK(plan.layers.empty());
        }
        // The installer path follows the same contract and still carries the real contact area.
        const Polygons contact_area { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(5., 0.),
                                                Point::new_scale(5., 5.), Point::new_scale(0., 5.) } } };
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, plan_top_local_layers(grid, 2, 1.15, 0.08, 0.),
                                            { contact_area, 2 }) == TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 1);
        CHECK_THAT(layers.begin()->second.height, Catch::Matchers::WithinAbs(0.25, 1e-9));
        CHECK(! layers.begin()->second.polygons.empty());
    }
}

// The replacement plan: when the gap above the contact layer is thinner than the profile can print, the only
// printable material sits one grid layer lower, so the stack starts there and takes the contact layer's slab
// over. The sliced test below exercises that end to end; this locks the Z arithmetic and the refusals.
TEST_CASE("A gap too thin to print above the contact layer is planned one grid layer lower",
          "[TreeSupportOrganicGapPlanner][TreeSupportOrganicGapReplace]")
{
    using namespace Slic3r::TreeSupport3D;

    auto make_grid = [](const std::vector<double> &heights, size_t raft = 0) {
        TreeSupportLayerGrid grid;
        double               bottom = 0.;
        for (size_t i = 0; i < heights.size(); ++ i) {
            TreeSupportLayerGrid::Entry entry;
            entry.bottom_z      = bottom;
            entry.obj_bottom_z  = bottom;
            entry.print_z       = bottom + heights[i];
            entry.height        = heights[i];
            entry.obj_layer_idx = i < raft ? LayerIndex(-1) : LayerIndex(i - raft);
            bottom              = entry.print_z;
            grid.entries.emplace_back(entry);
        }
        grid.raft_layers = raft;
        return grid;
    };

    SECTION("0.05 above the contact layer becomes one 0.25 layer on the grid top below it") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // Entry 7 is [1.4, 1.6] and the overhang starts at 1.8, so a 0.15 gap asks for a top at 1.65: 0.05 of
        // material above the contact layer, below the 0.08 minimum. Standing one entry lower gives 0.25.
        const OrganicTopLocalPlan finish = plan_top_local_layers(grid, 7, 1.65, 0.08, 0.3);
        REQUIRE(finish.result == TopLocalOutputLayerResult::Refused);
        CHECK(finish.refusal == TopLocalRefusalReason::BelowMinHeight);
        CHECK(finish.placement == OrganicTopLocalPlacement::FinishGap);

        const OrganicTopLocalPlan plan = plan_top_local_layers_replacing_contact(grid, 7, 1.65, 0.08, 0.3);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        CHECK(plan.refusal == TopLocalRefusalReason::None);
        CHECK(plan.placement == OrganicTopLocalPlacement::ReplaceContactSlab);
        REQUIRE(plan.layers.size() == 1);
        const OrganicSupportOutputLayer &layer = plan.layers.front();
        CHECK_THAT(layer.bottom_z, Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(1.65, 1e-9));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(0.25, 1e-9));
        CHECK(layer.height >= 0.08 - EPSILON);
        CHECK(layer.height <= 0.3 + EPSILON);
        // The stack stands on entry 6 and prints the contact of entry 7, which is the layer it takes over.
        CHECK(layer.mapping.source_layer_below == 6);
        CHECK(layer.mapping.source_layer_above == 7);
        CHECK(layer.mapping.material_layer == 7);
        CHECK(layer.mapping.object_layer_below == 6);
        CHECK(layer.mapping.object_layer_above == 7);
        CHECK_THAT(layer.mapping.source_bottom_z, Catch::Matchers::WithinAbs(1.4, 1e-9));
        CHECK_THAT(layer.mapping.source_next_top_z, Catch::Matchers::WithinAbs(1.6, 1e-9));
    }

    SECTION("The taller slab is split inside the same maximum and minimum") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // 0.25 of material with a 0.12 maximum: three layers of 0.0833, every one above the 0.08 minimum.
        const OrganicTopLocalPlan plan = plan_top_local_layers_replacing_contact(grid, 7, 1.65, 0.08, 0.12);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 3);
        for (const OrganicSupportOutputLayer &layer : plan.layers) {
            INFO("layer " << layer.mapping.plan_index << " height " << layer.height);
            CHECK(layer.height >= 0.08 - EPSILON);
            CHECK(layer.height <= 0.12 + EPSILON);
            // No boundary may fall on the contact layer's own top: the object prints there.
            CHECK(std::abs(layer.print_z - grid.z(7)) > EPSILON);
        }
        // 0.25 cannot be one 0.15-thick layer and cannot be split into 0.15 ones either: refused, never
        // lowered to the minimum.
        const OrganicTopLocalPlan refused = plan_top_local_layers_replacing_contact(grid, 7, 1.65, 0.15, 0.2);
        REQUIRE(refused.result == TopLocalOutputLayerResult::Refused);
        CHECK(refused.refusal == TopLocalRefusalReason::InfeasibleSplit);
        CHECK(refused.layers.empty());
    }

    SECTION("A boundary landing on the contact layer's own top is refused") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        // A 0.1 gap above the top at 1.6 asks for 1.7, i.e. 0.3 of material from 1.4. With a 0.1 maximum that
        // is three 0.1 layers, and the middle one lands exactly on 1.6 - the object layer's own print_z.
        const OrganicTopLocalPlan plan = plan_top_local_layers_replacing_contact(grid, 7, 1.7, 0.08, 0.1);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Refused);
        CHECK(plan.refusal == TopLocalRefusalReason::LayerOnGridTop);
        CHECK(plan.layers.empty());
    }

    SECTION("A raft layer below the contact, or no entry below it, refuses the replacement") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(6, 0.2), /*raft=*/1);
        const OrganicTopLocalPlan raft_below = plan_top_local_layers_replacing_contact(grid, 1, 0.45, 0.08, 0.3);
        REQUIRE(raft_below.result == TopLocalOutputLayerResult::Refused);
        CHECK(raft_below.refusal == TopLocalRefusalReason::NotAnObjectLayer);
        const OrganicTopLocalPlan bottom = plan_top_local_layers_replacing_contact(grid, 0, 0.25, 0.08, 0.3);
        REQUIRE(bottom.result == TopLocalOutputLayerResult::Refused);
        CHECK(bottom.refusal == TopLocalRefusalReason::OutsideGrid);
        CHECK(bottom.layers.empty());
    }

    SECTION("A replacement that would have to be clipped is refused whole") {
        const TreeSupportLayerGrid grid = make_grid(std::vector<double>(10, 0.2));
        const OrganicTopLocalPlan  plan = plan_top_local_layers_replacing_contact(grid, 7, 1.65, 0.08, 0.3);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        const Polygons material { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(4., 0.),
                                            Point::new_scale(4., 4.), Point::new_scale(0., 4.) } } };
        const OrganicSupportMaterialSlab slab = resolve_material_slab(grid,
            OrganicSlabRequest{ 6, plan.layers.front().bottom_z, plan.layers.back().print_z,
                                plan.layers.front().height, 0.15, 0.08 });
        REQUIRE(slab.complete());
        // Object material covering half of the footprint: a finishing stack would be clipped to the free half,
        // a replacement may not be - the clipped half would keep printing at the contact layer's own top.
        const std::optional<Polygons> collision = Polygons{ Polygon{ { Point::new_scale(0., 0.),
            Point::new_scale(2., 0.), Point::new_scale(2., 4.), Point::new_scale(0., 4.) } } };

        std::map<double, OrganicSupportOutputLayer> replacing;
        const OrganicSlabInstallResult refused = check_and_install_top_local_stack(
            replacing, plan, { material, 6 }, material, slab, collision, Polygons(), true);
        CHECK(refused.install == TopLocalOutputLayerResult::Refused);
        CHECK(refused.verdict == OrganicSlabVerdict::ReplacementTrimmed);
        CHECK(replacing.empty());

        // Fully clear: the same check installs it and hands the exact claimed material back, which is what
        // the caller removes from the contact layer.
        std::map<double, OrganicSupportOutputLayer> clear;
        const Polygons far_away { Polygon{ { Point::new_scale(20., 20.), Point::new_scale(21., 20.),
                                            Point::new_scale(21., 21.), Point::new_scale(20., 21.) } } };
        const OrganicSlabInstallResult installed = check_and_install_top_local_stack(
            clear, plan, { material, 6 }, material, slab, far_away, Polygons(), true);
        REQUIRE(installed.install == TopLocalOutputLayerResult::Added);
        CHECK(installed.verdict == OrganicSlabVerdict::Safe);
        CHECK_THAT(installed.removed_fraction, Catch::Matchers::WithinAbs(0., 1e-12));
        CHECK_THAT(area(installed.material), Catch::Matchers::WithinAbs(area(material), 1e-6));
        REQUIRE(clear.size() == 1);
        CHECK_THAT(clear.begin()->second.print_z, Catch::Matchers::WithinAbs(1.65, 1e-9));
        CHECK_THAT(clear.begin()->second.height, Catch::Matchers::WithinAbs(0.25, 1e-9));
    }
}

// Installing a top-local stack is an ownership decision, not a Z bookkeeping one. The material a stack
// prints is the part of its contact area that the source support layer really holds, the install is
// all-or-nothing, and an install that cannot be justified is refused instead of producing a stack half
// material and half placeholder. These cases drive the production entry points - the planner, the
// material rule and the installer - rather than a copy of their arithmetic.
TEST_CASE("A top-local stack claims only its source layer's material and installs atomically",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapInstall]")
{
    using namespace Slic3r::TreeSupport3D;

    // Six 0.3 mm layers: entry 2 is the layer [0.6, 0.9], a 0.1 mm gap asks for 1.1.
    TreeSupportLayerGrid grid;
    for (int i = 0; i < 6; ++ i) {
        TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = 0.3 * double(i);
        entry.obj_bottom_z  = entry.bottom_z;
        entry.print_z       = 0.3 * double(i + 1);
        entry.height        = 0.3;
        entry.obj_layer_idx = LayerIndex(i);
        grid.entries.emplace_back(entry);
    }
    // The plan splits the 0.2 mm the slab leaves into two 0.1 mm layers: P0 [0.9, 1.0], P1 [1.0, 1.1].
    const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 2, 1.1, 0.08, 0.15);
    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 2);

    // The roof really grew past the layer it belongs to: 0..10 mm against the layer's 0..5 mm.
    const Polygons roof { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(10., 0.),
                                     Point::new_scale(10., 10.), Point::new_scale(0., 10.) } } };
    const Polygons source_layer { Polygon{ { Point::new_scale(0., 0.), Point::new_scale(5., 0.),
                                            Point::new_scale(5., 5.), Point::new_scale(0., 5.) } } };
    const Polygons other_area { Polygon{ { Point::new_scale(6., 0.), Point::new_scale(9., 0.),
                                          Point::new_scale(9., 3.), Point::new_scale(6., 3.) } } };
    // The roof is 10x10 mm against the source layer's 5x5 mm; area() is in scaled units, so compare the
    // ratio rather than a millimetre value.
    REQUIRE_THAT(area(roof) / area(source_layer), Catch::Matchers::WithinAbs(4., 1e-9));

    SECTION("The material is clipped to the source layer before any layer is installed") {
        const Polygons material = top_local_output_material(roof, source_layer);
        // Only the part the source layer holds survives: the stack may not print air beside it.
        REQUIRE(! material.empty());
        CHECK_THAT(area(material), Catch::Matchers::WithinAbs(area(source_layer), 1e-6));
        CHECK(area(diff(material, source_layer)) < 1e-6);

        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, plan, { material, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 2);
        size_t index = 0;
        for (const auto &entry : layers) {
            INFO("output layer " << index);
            // Every layer is real material and only the source layer's own area.
            CHECK(! entry.second.polygons.empty());
            CHECK(area(entry.second.polygons) > 0.);
            CHECK(area(diff(entry.second.polygons, source_layer)) < 1e-6);
            CHECK_THAT(area(entry.second.polygons), Catch::Matchers::WithinAbs(area(source_layer), 1e-6));
            // The G/O/P mapping reaches the installed entry untouched, per layer.
            CHECK(entry.second.mapping.source_layer_below == 2);
            CHECK(entry.second.mapping.source_layer_above == 3);
            CHECK(entry.second.mapping.object_layer_below == 2);
            CHECK(entry.second.mapping.object_layer_above == 3);
            CHECK(entry.second.mapping.plan_index == index);
            CHECK(entry.second.mapping.plan_size == 2);
            CHECK_THAT(entry.second.bottom_z, Catch::Matchers::WithinAbs(plan.layers[index].bottom_z, 1e-12));
            CHECK_THAT(entry.second.print_z, Catch::Matchers::WithinAbs(plan.layers[index].print_z, 1e-12));
            ++ index;
        }
    }

    SECTION("An empty intersection installs no layer at all") {
        // The roof and the source layer do not overlap: there is no material this stack may print.
        const Polygons disjoint_roof { Polygon{ { Point::new_scale(6., 0.), Point::new_scale(10., 0.),
                                                 Point::new_scale(10., 5.), Point::new_scale(6., 5.) } } };
        const Polygons material = top_local_output_material(disjoint_roof, source_layer);
        CHECK(material.empty());

        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, plan, { material, 2 }) ==
                TopLocalOutputLayerResult::NoMaterial);
        CHECK(layers.empty());
    }

    SECTION("Material named from another source slab is refused") {
        std::map<double, OrganicSupportOutputLayer> layers;
        // The polygons are fine, but they are not this plan's slab: accepting them would break the
        // G-to-material trace the mapping exists for.
        REQUIRE(add_top_local_output_layers(layers, plan, { source_layer, 1 }) ==
                TopLocalOutputLayerResult::NoMaterial);
        CHECK(layers.empty());
    }

    SECTION("A layer at the same Z with another bottom or height refuses the whole stack") {
        // Another slab happened to land on P1's print_z with a different thickness. Unioning them would
        // print one bottom_z with two materials, and the downstream grouping would keep only one.
        std::map<double, OrganicSupportOutputLayer> layers;
        OrganicSupportOutputLayer installed;
        installed.bottom_z = 1.05;
        installed.print_z  = 1.1;
        installed.height   = 0.05;
        installed.polygons = other_area;
        layers.emplace(installed.print_z, installed);

        REQUIRE(add_top_local_output_layers(layers, plan, { source_layer, 2 }) ==
                TopLocalOutputLayerResult::Conflicted);
        // Atomic: P0 [0.9, 1.0] was valid but is not installed either.
        REQUIRE(layers.size() == 1);
        CHECK(layers.find(1.0) == layers.end());
        const OrganicSupportOutputLayer &untouched = layers.at(1.1);
        CHECK_THAT(untouched.bottom_z, Catch::Matchers::WithinAbs(1.05, 1e-12));
        CHECK_THAT(untouched.height, Catch::Matchers::WithinAbs(0.05, 1e-12));
        CHECK_THAT(area(untouched.polygons), Catch::Matchers::WithinAbs(area(other_area), 1e-6));
    }

    SECTION("A layer within the downstream grouping tolerance is refused instead of merged") {
        // generate_support_layers() groups print_z values within EPSILON and prints the group at their
        // average Z, which would lift the lower layer and narrow the gap.
        std::map<double, OrganicSupportOutputLayer> layers;
        OrganicSupportOutputLayer installed;
        installed.bottom_z = 1.0 + 0.5 * EPSILON - 0.05;
        installed.print_z  = 1.0 + 0.5 * EPSILON;
        installed.height   = 0.05;
        installed.polygons = other_area;
        layers.emplace(installed.print_z, installed);

        REQUIRE(add_top_local_output_layers(layers, plan, { source_layer, 2 }) ==
                TopLocalOutputLayerResult::Conflicted);
        REQUIRE(layers.size() == 1);
        CHECK(layers.find(1.0) == layers.end());
        CHECK(layers.find(1.1) == layers.end());
    }

    SECTION("A plan that is not self-consistent is refused, never repaired") {
        OrganicTopLocalPlan broken = plan;
        // print_z no longer equals bottom_z + height.
        broken.layers[1].height += 0.01;
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, broken, { source_layer, 2 }) ==
                TopLocalOutputLayerResult::Refused);
        CHECK(layers.empty());
    }

    SECTION("Layers that the downstream grouping would merge are refused") {
        // min_height <= EPSILON disables the minimum (documented), so a plan may legally ask for two
        // layers 0.05 micron apart. They would be grouped downstream and printed as one zavg; the
        // installer has to reject that plan instead of relying on the grouping.
        OrganicTopLocalPlan tiny;
        tiny.result = TopLocalOutputLayerResult::Added;
        for (size_t i = 0; i < 2; ++ i) {
            OrganicSupportOutputLayer layer;
            layer.bottom_z = 0.9 + 5e-5 * double(i);
            layer.print_z  = layer.bottom_z + 5e-5;
            layer.height   = 5e-5;
            layer.mapping.source_layer_below = 2;
            layer.mapping.source_layer_above = 3;
            layer.mapping.object_layer_below = 2;
            layer.mapping.object_layer_above = 3;
            layer.mapping.source_bottom_z    = 0.9;
            layer.mapping.source_next_top_z  = 1.2;
            layer.mapping.plan_index         = i;
            layer.mapping.plan_size          = 2;
            tiny.layers.emplace_back(layer);
        }
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, tiny, { source_layer, 2 }) ==
                TopLocalOutputLayerResult::Refused);
        CHECK(layers.empty());
    }

    SECTION("Two contact areas of the same slab merge into one stack") {
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, plan, { source_layer, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(add_top_local_output_layers(layers, plan, { other_area, 2 }) ==
                TopLocalOutputLayerResult::Added);
        // Same bottom_z and height, so this is the one legal merge: the slab's material is the union.
        REQUIRE(layers.size() == 2);
        for (const auto &entry : layers) {
            INFO("output layer " << entry.first);
            CHECK_THAT(area(entry.second.polygons),
                       Catch::Matchers::WithinAbs(area(source_layer) + area(other_area), 1e-6));
        }
    }
}

// Material thicker than the support profile's maximum layer height is printed as more than one support
// layer, never as a single too-thick one. 0.3 mm object layers with the support limited to 0.15 mm leave
// 0.2 mm of material under a 0.1 mm gap, so the contact is two 0.1 mm layers standing on the contact layer
// of the object grid - and the air gap is still the requested one.
TEST_CASE("A thick object layer finishes its air gap in two support layers of their own",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapPlanner]")
{
    constexpr double layer_height = 0.3;
    constexpr double gap          = 0.1;
    constexpr double max_support  = 0.15;

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(15.6f), print, "organic", 30, 0, 0, {
        { "layer_height",                 layer_height },
        // A uniform 0.3 mm stack, first layer included, so the plate underside is a layer boundary.
        { "initial_layer_print_height",   layer_height },
        { "max_layer_height",             max_support },
        { "min_layer_height",             0.08 },
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();
    // The profile really limits the support to 0.15 mm while the object prints 0.3 mm layers: that
    // mismatch is what forces the split, so the test requires it instead of assuming it.
    REQUIRE_THAT(po.slicing_parameters().max_suport_layer_height, Catch::Matchers::WithinAbs(max_support, 1e-9));
    REQUIRE_THAT(po.slicing_parameters().min_layer_height, Catch::Matchers::WithinAbs(0.08, 1e-9));
    // The object's own stack is untouched: the same layers as without support.
    for (const Layer *layer : po.layers()) {
        INFO("object layer " << layer->print_z);
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer_height, 1e-9));
    }

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(15.6, 1e-6));
    const double target   = std::floor((layer_bottom - gap) * 1e6) / 1e6;
    const double grid_top = std::floor((layer_bottom - gap) / layer_height) * layer_height;

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    REQUIRE(printed_layers.size() > 1);
    const SupportLayer &top_layer = *printed_layers.back();
    const SupportLayer &lower     = *printed_layers[printed_layers.size() - 2];
    INFO("top support layer " << top_layer.print_z << " height " << top_layer.height);
    INFO("layer below it     " << lower.print_z << " height " << lower.height);

    // The gap is finished by two layers of 0.1 mm, not by one layer of the whole 0.2 mm: the second one is
    // what keeps every layer inside the support profile's maximum layer height.
    CHECK_THAT(top_layer.print_z, Catch::Matchers::WithinAbs(target, 1e-6));
    CHECK_THAT(top_layer.height, Catch::Matchers::WithinAbs(0.1, 1e-6));
    CHECK_THAT(lower.print_z, Catch::Matchers::WithinAbs(grid_top + 0.1, 1e-6));
    CHECK_THAT(lower.height, Catch::Matchers::WithinAbs(0.1, 1e-6));
    // Both are support layers of their own: no object layer is printed at either Z.
    CHECK(object_layer_at(po, top_layer.print_z) == nullptr);
    CHECK(object_layer_at(po, lower.print_z) == nullptr);
    // The stack is contiguous and its bottom stands on the contact layer of the object grid.
    CHECK_THAT(top_layer.print_z - lower.print_z, Catch::Matchers::WithinAbs(0.1, 1e-6));
    CHECK_THAT(lower.bottom_z(), Catch::Matchers::WithinAbs(grid_top, 1e-6));
    // Real material in both, printed at the height the layer reports.
    CHECK(! support_covered_area(top_layer).empty());
    CHECK(! support_covered_area(lower).empty());
    CHECK(check_layer_paths_thickness(top_layer, po) > 0);
    CHECK(check_layer_paths_thickness(lower, po) > 0);
    // The finishing stack claims only the material of the layer it stands on: the source contact layer
    // at grid_top is a real support layer, and both output layers are contained in it (one line width
    // allowed for the pattern difference). This is the installation-time ownership rule observed end to
    // end, not just the planner's Z bookkeeping.
    const SupportLayer *source_contact = nullptr;
    for (const SupportLayer *layer : printed_layers)
        if (std::abs(layer->print_z - grid_top) < 1e-6)
            source_contact = layer;
    REQUIRE(source_contact != nullptr);
    check_supported_from_below(lower, *source_contact);
    check_supported_from_below(top_layer, lower);
    // The printed air gap is the requested one up to the micron floor, never narrower.
    check_exact_gap(layer_bottom - top_layer.print_z, gap);
}

// The user's own profile: a fixed 0.2 mm object grid, a 0.15 mm top gap and a 0.08 mm support minimum.
// The gap leaves 0.05 mm above the contact layer - below the minimum, so no layer can finish the gap
// there. With two top interface layers the graded band replaces both of their slabs: it stands on the
// grid top two layers below the contact layer and prints two falling layers (0.235 / 0.215 mm) ending at
// the requested Z. The object's own stack and extrusions are untouched - checked against the same slice
// with the feature off.
TEST_CASE("A 0.15 mm gap on a 0.2 mm profile is finished by replacing the top interface band",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact][TreeSupportOrganicGapReplace]")
{
    constexpr double layer_height = 0.2;
    constexpr double gap          = 0.15;
    constexpr double min_support  = 0.08;

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "independent_support_layer_height", 1 },
        { "support_top_z_distance",          gap },
        { "support_interface_top_layers",    2 },
        { "min_layer_height",                min_support },
        // The absolute object-layer expectations below are this profile: no zaa, a 0.2 mm first layer.
        { "initial_layer_print_height",      layer_height },
        { "zaa_enabled",                     0 },
    });
    const PrintObject &po = *print.objects().front();
    REQUIRE_THAT(po.slicing_parameters().min_layer_height, Catch::Matchers::WithinAbs(min_support, 1e-9));

    // The object's own stack is untouched by the support profile.
    REQUIRE(po.layer_count() == 95);
    for (const Layer *layer : po.layers())
        CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(layer_height, 1e-9));

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    const double target      = layer_bottom - gap;
    const double grid_top    = std::floor((target + 1e-9) / layer_height) * layer_height;
    const double wanted_top  = std::floor(target * 1e6) / 1e6;
    // The remainder the contact layer's own top would leave is exactly the part below the minimum.
    REQUIRE_THAT(target - grid_top, Catch::Matchers::WithinAbs(0.05, 1e-6));
    CHECK(0.05 < min_support);
    // The graded band replaces the top two interface slabs: it starts on grid.z(contact_layer - 2) and
    // ends at the requested Z.
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);
    const double band_bottom = expected.band_bottom;
    REQUIRE_THAT(band_bottom, Catch::Matchers::WithinAbs(grid_top - 2. * layer_height, 1e-6));

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    const SupportLayer &top = *printed_layers.back();

    // The support ends at the requested Z, not on the contact layer's own top: 0.05 mm of air more than
    // the contact layer could give, printed as real material of its own.
    INFO("top support layer " << top.print_z << " height " << top.height << " target " << wanted_top);
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-9));
    CHECK(object_layer_at(po, top.print_z) == nullptr);
    check_exact_gap(layer_bottom - top.print_z, gap);
    // The top band layer is the thin end of the graded pair (0.215 mm, not the old 0.25 mm replacement slab),
    // so it gets no slab invariant - only its own Flow: every path, the full-height base paths included,
    // carries the Flow its width and height imply. check_layer_paths_thickness() checks only a positive
    // mm3_per_mm for those.
    CHECK_THAT(top.height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
    const size_t top_flow_checked = check_support_path_flow(top);
    REQUIRE(top_flow_checked > 0);

    // The finishing stack is contiguous from the band's grid fence to the requested Z, and every layer of
    // it is inside the support profile's size bounds.
    size_t first = printed_layers.size();
    while (first > 0 && printed_layers[first - 1]->print_z > band_bottom + EPSILON)
        -- first;
    REQUIRE(first < printed_layers.size());
    CHECK(printed_layers.size() - first == expected.band_layers);
    CHECK_THAT(printed_layers[first]->bottom_z(), Catch::Matchers::WithinAbs(band_bottom, 1e-6));
    // It stands on a real support layer at that grid top - the material it replaces is above it, the material
    // that carries it is below - so the stack is not printed over air.
    const SupportLayer *below_stack = nullptr;
    for (const SupportLayer *layer : printed_layers)
        if (std::abs(layer->print_z - band_bottom) < 1e-6)
            below_stack = layer;
    REQUIRE(below_stack != nullptr);
    // The band bottom is interface material, like the interface layer it replaces: it spans the branch top
    // below it and is not held to being covered by it. Its existence at the fence is what the carrier proof
    // needs, and its bottom is the band's grid fence.
    CHECK(below_stack->has_extrusions());
    CHECK_THAT(printed_layers[first]->bottom_z(), Catch::Matchers::WithinAbs(below_stack->print_z, 1e-6));
    for (size_t i = first; i < printed_layers.size(); ++ i) {
        const SupportLayer &layer = *printed_layers[i];
        INFO("stack layer " << i << " print_z " << layer.print_z << " height " << layer.height);
        CHECK(layer.height >= min_support - EPSILON);
        CHECK(layer.height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(expected.band_heights[i - first], 1e-6));
        if (i > first)
            CHECK(layer.height <= printed_layers[i - 1]->height + TreeSupport3D::kGradedGuard);
        CHECK(object_layer_at(po, layer.print_z) == nullptr);
        if (i > first)
            CHECK_THAT(layer.bottom_z(), Catch::Matchers::WithinAbs(printed_layers[i - 1]->print_z, 1e-6));
        CHECK(! support_covered_area(layer).empty());
        CHECK(check_layer_paths_thickness(layer, po) > 0);
    }

    // The replaced material is printed by the stack, not twice: nothing of the old contact layer's top is
    // printed inside the footprint the stack now covers, and the stack itself really extrudes.
    const std::string gcode_text = Slic3r::Test::gcode(print);
    const GcodeMotion motion     = support_gcode_motion(gcode_text);
    REQUIRE(! motion.support_moves.empty());
    CHECK(motion.extrusion_at(top.print_z) > 0.);
    // ... and it is this layer's own material, not just some extrusion at its Z: the paths' lengths times
    // their Flow, scaled by the flow ratios GCode.cpp applies and divided by the same filament cross-section
    // it uses. The per-role flow ratios are off in this fixture, asserted before the sum means anything.
    REQUIRE(po.num_printing_regions() == 1);
    REQUIRE_FALSE(po.config().set_other_flow_ratios.value);
    const PrintConfig &replacement_config = po.print()->config();
    const double replacement_diameter = replacement_config.filament_diameter.get_at(0);
    REQUIRE(replacement_diameter > 0.);
    const double replacement_flow_ratio = po.printing_region(0).config().print_flow_ratio.value *
                                          replacement_config.filament_flow_ratio.get_at(0);
    const double replacement_filament = expected_support_filament(
        top, 0.25 * PI * replacement_diameter * replacement_diameter, replacement_flow_ratio);
    REQUIRE(replacement_filament > 0.);
    INFO("replacement layer model filament " << replacement_filament << " gcode "
                                             << motion.extrusion_at(top.print_z));
    CHECK_THAT(motion.extrusion_at(top.print_z), Catch::Matchers::WithinRel(replacement_filament, 0.02));
    CHECK(motion.extrusion_at(grid_top) < 1e-3);
    const SupportLayer *old_top = nullptr;
    for (const SupportLayer *layer : printed_layers)
        if (std::abs(layer->print_z - grid_top) < 1e-6)
            old_top = layer;
    if (old_top != nullptr) {
        const Polygons still_printed = intersection(support_covered_area(*old_top), support_covered_area(top));
        INFO("area still printed at the old contact Z " << area(still_printed));
        CHECK(area(still_printed) < 0.01 * area(support_covered_area(top)));
    }

    // The object is not part of this trade: the same profile with the feature off slices the object's
    // layer stack and its extruding moves to the same hash.
    Slic3r::Print reference;
    slice_with_tree_support(two_tier_mesh(), reference, "organic", 30, 0, 0, {
        { "independent_support_layer_height", 0 },
        { "support_top_z_distance",          gap },
        { "support_interface_top_layers",    2 },
        { "min_layer_height",                min_support },
        { "initial_layer_print_height",      layer_height },
        { "zaa_enabled",                     0 },
    });
    const PrintObject &reference_po = *reference.objects().front();
    REQUIRE(reference_po.layer_count() == po.layer_count());
    const std::string reference_gcode = Slic3r::Test::gcode(reference);
    CHECK(object_stack_and_extrusion_hash(po, gcode_text) ==
          object_stack_and_extrusion_hash(reference_po, reference_gcode));
    // The same thing field by field: every object layer keeps the print_z / height / slice_z of the print
    // without the feature, and that is the uniform 0.2 mm profile with its slice plane in the middle.
    CHECK(check_object_layer_fields(po, reference_po, layer_height) == po.layer_count());
    // The organic support stack, read from its own layers: off-grid finishing layers included, it keeps the
    // convention add_support_layer() gives it - a real print_z and height, and no slice plane (slice_z = -1).
    CHECK(check_organic_support_layer_fields(po) > 0);
    // ... and so does the object's material: the same filament is laid down per object layer. The E values are
    // read from the machine moves (relative extrusion mode), not from a layer-height comment.
    const std::map<double, double> supported_filament = object_filament_by_layer(gcode_text);
    const std::map<double, double> reference_filament = object_filament_by_layer(reference_gcode);
    REQUIRE(supported_filament.size() == reference_filament.size());
    double max_filament_delta = 0.;
    for (const auto &entry : supported_filament) {
        const auto it = reference_filament.find(entry.first);
        REQUIRE(it != reference_filament.end());
        max_filament_delta = std::max(max_filament_delta, std::abs(entry.second - it->second));
    }
    INFO("max object filament delta per layer " << max_filament_delta);
    CHECK(max_filament_delta < 1e-6);
}

// A configured support_object_xy_distance far above the clearance the slab query applies must not make
// the query clip the replacement stack's material. The material sits at min_radius + xy_min_distance from
// the object (the contact roof's own collision rule), the query offsets raw outlines by xy_min_distance
// (the organic min_xy_dist flag), and 0.8 mm exceeds both that sum and the default configured clearance.
// A query that demanded the full configured clearance would clip the material, refuse the replacement as
// ReplacementTrimmed and leave the gap at 0.2 mm instead of the requested 0.15 mm.
TEST_CASE("A large configured xy clearance does not refuse the exact-gap stack",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapReplace]")
{
    constexpr double layer_height = 0.2;
    constexpr double gap          = 0.15;
    constexpr double min_support  = 0.08;
    constexpr double xy_distance  = 0.8;

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "independent_support_layer_height", 1 },
        { "support_top_z_distance",          gap },
        { "support_interface_top_layers",    2 },
        { "min_layer_height",                min_support },
        { "initial_layer_print_height",      layer_height },
        { "zaa_enabled",                     0 },
        { "support_object_xy_distance",      xy_distance },
    });
    const PrintObject &po = *print.objects().front();
    REQUIRE_THAT(po.slicing_parameters().min_layer_height, Catch::Matchers::WithinAbs(min_support, 1e-9));

    // The fixture really separates the two clearances: the configured one exceeds both the minimum the
    // query applies and the min_radius the contact roof adds to it.
    const TreeSupport3D::TreeSupportSettings settings{
        TreeSupport3D::TreeSupportMeshGroupSettings(po), po.slicing_parameters() };
    INFO("xy_distance " << unscale<double>(settings.xy_distance)
                        << " xy_min_distance " << unscale<double>(settings.xy_min_distance)
                        << " min_radius " << unscale<double>(settings.min_radius));
    REQUIRE_THAT(unscale<double>(settings.xy_distance), Catch::Matchers::WithinAbs(xy_distance, 1e-6));
    REQUIRE(settings.xy_distance > settings.xy_min_distance);
    REQUIRE(settings.xy_distance > settings.min_radius + settings.xy_min_distance);

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    const double target      = layer_bottom - gap;
    const double grid_top    = std::floor((target + 1e-9) / layer_height) * layer_height;
    const double wanted_top  = std::floor(target * 1e6) / 1e6;
    // The same 0.15 mm fixture as the default-clearance replacement test: 0.05 above the contact layer,
    // and a two-layer graded band replacing the top two interface slabs.
    REQUIRE_THAT(target - grid_top, Catch::Matchers::WithinAbs(0.05, 1e-6));
    CHECK(0.05 < min_support);
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    const SupportLayer &top = *printed_layers.back();

    // The support still ends at the requested Z, so the band was installed and not refused.
    INFO("top support layer " << top.print_z << " height " << top.height << " target " << wanted_top);
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-9));
    CHECK(object_layer_at(po, top.print_z) == nullptr);
    check_exact_gap(layer_bottom - top.print_z, gap);
    // Two graded layers replacing the top two interface slabs: the top one prints the thinner height of
    // the pair, and the stack starts at grid.z(contact_layer - 2).
    CHECK_THAT(top.height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
    size_t first = printed_layers.size();
    while (first > 0 && printed_layers[first - 1]->print_z > expected.band_bottom + EPSILON)
        -- first;
    REQUIRE(first < printed_layers.size());
    CHECK_THAT(printed_layers[first]->bottom_z(), Catch::Matchers::WithinAbs(expected.band_bottom, 1e-6));
    CHECK(first + expected.band_layers == printed_layers.size());
    for (size_t i = 0; i < expected.band_layers; ++ i) {
        const SupportLayer &layer = *printed_layers[first + i];
        INFO("band layer " << i << " print_z " << layer.print_z << " height " << layer.height);
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(expected.band_heights[i], 1e-6));
        if (i > 0)
            CHECK(layer.height <= printed_layers[first + i - 1]->height + TreeSupport3D::kGradedGuard);
    }
}

// The exact-gap replacement stands on the support material of the layer below the contact layer, which
// is a whole top interface layer only when support_interface_top_layers >= 2 (generate_interface_layers()
// prints that many minus one). With one interface layer the carrier is only the branch section, the
// stack's material is clipped by its own carry proof, and the post-trim account withdraws the whole stack
// and hands its claim back: the contact layer prints its whole top again and the gap widens.
TEST_CASE("With one support interface top layer a replacement stack is withdrawn and the contact layer keeps its whole top",
          "[TreeSupportOrganicGap][TreeSupportOrganicPostTrim]")
{
    constexpr double layer_height = 0.2;
    constexpr double gap          = 0.15;
    constexpr double min_support  = 0.08;
    const int        interface_top_layers = GENERATE(2, 1);
    INFO("support_interface_top_layers " << interface_top_layers);

    Slic3r::Print print;
    std::string    text;
    {
        ScopedStdoutCapture capture;
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", 1 },
            { "support_top_z_distance",          gap },
            { "support_interface_top_layers",    interface_top_layers },
            { "min_layer_height",                min_support },
            { "initial_layer_print_height",      layer_height },
            { "zaa_enabled",                     0 },
        });
        text = capture.finish();
    }
    const PrintObject &po           = *print.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    const double grid_top = std::floor((layer_bottom - gap + 1e-9) / layer_height) * layer_height;

    const auto printed_layers_of = [](const PrintObject &object) {
        std::vector<const SupportLayer *> layers;
        for (const SupportLayer *layer : object.support_layers())
            if (layer->has_extrusions())
                layers.emplace_back(layer);
        std::sort(layers.begin(), layers.end(),
                  [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
        return layers;
    };
    const std::vector<const SupportLayer *> printed = printed_layers_of(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    size_t off_grid_layers = 0;
    for (const SupportLayer *layer : printed)
        off_grid_layers += object_layer_at(po, layer->print_z) == nullptr ? 1 : 0;
    INFO("top support layer " << top.print_z << " height " << top.height << " off-grid layers "
                              << off_grid_layers << " warnings " << warning_count(text));

    if (interface_top_layers == 2) {
        // Positive control: the fixture really produces the replacement stack the case withdraws below.
        REQUIRE(off_grid_layers >= 1);
        CHECK(text.find("were withdrawn") == std::string::npos);
        CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(std::floor((layer_bottom - gap) * 1e6) / 1e6, 1e-9));
    } else {
        // The withdrawal is reported and the stack prints nothing: every printed layer is back on the
        // object grid and the contact layer ends on the grid top, its whole top intact.
        CHECK(warning_count(text) >= 1);
        CHECK(text.find("were withdrawn") != std::string::npos);
        CHECK(off_grid_layers == 0);
        CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-9));
        CHECK(layer_bottom - top.print_z >= gap - 1e-9);

        // The feature-off print lays down the same support layer Zs: the contact layer kept its whole top.
        Slic3r::Print plain;
        slice_with_tree_support(two_tier_mesh(), plain, "organic", 30, 0, 0, {
            { "independent_support_layer_height", 0 },
            { "support_top_z_distance",          gap },
            { "support_interface_top_layers",    interface_top_layers },
            { "min_layer_height",                min_support },
            { "initial_layer_print_height",      layer_height },
            { "zaa_enabled",                     0 },
        });
        const PrintObject &plain_po = *plain.objects().front();
        const std::vector<const SupportLayer *> plain_printed = printed_layers_of(plain_po);
        REQUIRE(plain_printed.size() == printed.size());
        for (size_t i = 0; i < printed.size(); ++ i)
            CHECK_THAT(printed[i]->print_z, Catch::Matchers::WithinAbs(plain_printed[i]->print_z, 1e-9));
    }
}

// ---------------------------------------------------------------------------------------------------
// The post-trim account of a top-local stack.
//
// The exclusion volumes, the bed area and the belt floor trim every layer from its own Z range or its own
// print_z, so the layer a stack prints and the contact layer it stands on or replaces can be cut in
// different places. For a replacement that is not only a narrower layer: the contact layer gave its
// footprint up when the stack was installed, so whatever the stack does not print is printed by nobody.
// These cases pin the resulting contract on the production path - from the printed support layers and the
// real G-code, not from the generator's own bookkeeping.
namespace {

// A square in the object's own XY frame, which is the frame the support polygons live in.
Polygons square(const double x0, const double y0, const double x1, const double y1)
{
    return Polygons{ Polygon{ { Point::new_scale(x0, y0), Point::new_scale(x1, y0),
                               Point::new_scale(x1, y1), Point::new_scale(x0, y1) } } };
}

// Every support layer that really prints, ascending in Z.
std::vector<const SupportLayer *> printed_support_layers(const PrintObject &po)
{
    std::vector<const SupportLayer *> printed;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed.emplace_back(layer);
    std::sort(printed.begin(), printed.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    return printed;
}

// The area every printing support layer in [lo, hi] covers, as one polygon set.
Polygons support_area_between(const std::vector<const SupportLayer *> &layers, const double lo, const double hi)
{
    Polygons combined;
    for (const SupportLayer *layer : layers)
        if (layer->print_z >= lo - 1e-6 && layer->print_z <= hi + 1e-6)
            append(combined, support_covered_area(*layer));
    return combined.empty() ? combined : union_(combined);
}

// The share of `region` that lies inside `window`, as a fraction of `region`'s own area.
double inside_fraction(const Polygons &region, const Polygons &window)
{
    const double total = area(region);
    return total > 0. ? area(intersection(region, window)) / total : 0.;
}

// The support material a print really lays down, from the machine moves of its support sections.
double total_support_extrusion(const GcodeMotion &motion)
{
    double total = 0.;
    for (const SupportMotionSample &move : motion.support_moves)
        total += move.e_length;
    return total;
}

} // namespace

// The account itself: a stack's claim is material the contact layer gave up when the stack was installed, so
// whatever the stack no longer prints has to go back to that layer - the whole claim, not only the loss.
// Otherwise the part the stack already printed and the trims then cut from it is printed by nobody, which
// is missing support under the overhang and not a wider air gap.
TEST_CASE("The post-trim account hands a withdrawn stack's whole claim back to the contact layer it replaced",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons bed      = square(-50., -50., 50., 50.);
    const Polygons claimed  = square(0., 0., 10., 10.);
    // The trims cut this from the stack only: the contact layer keeps it, so it is material at risk.
    const Polygons cut      = square(0., 0., 4., 10.);
    // The contact layer's own trims remove this side of the claim, so it is never handed back.
    const Polygons excluded = square(6., 0., 10., 10.);

    const auto stack = [](const Polygons &claim, const Polygons &printed, const Polygons &excluded,
                          const size_t group, const bool replaces) {
        OrganicPostTrimStack stack;
        stack.claimed          = claim;
        stack.printed          = printed;
        stack.contact_excluded = excluded;
        stack.layer_group      = group;
        stack.replaces         = replaces;
        return stack;
    };

    SECTION("A stack that prints its whole claim keeps printing and hands nothing back") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, claimed, Polygons(), 0, true) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    SECTION("A cut the contact layer's own trims make as well keeps the stack") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, diff(claimed, cut), cut, 0, true) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    // The conservation rule of C-1: the printable part of the claim belongs to the stack's layers or to the
    // contact layer's restore, and the restore is the whole printable claim - handing back only the part the
    // stack lost would leave the part it printed in two layers, handing back less would lose it.
    SECTION("A stack cut where its contact layer was not hands its whole printable claim back") {
        const Polygons printed = diff(claimed, cut);
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, printed, excluded, 0, true) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        REQUIRE(! accounts[0].contact_restore.empty());
        const Polygons printable = diff(claimed, excluded);
        INFO("restore " << area(accounts[0].contact_restore) << " printable " << area(printable)
                        << " printed in printable " << area(diff(printed, excluded)));
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(printable), 2e-2));
        // It covers the material the stack lost ...
        CHECK(diff(cut, accounts[0].contact_restore).empty());
        // ... and the material the stack still printed inside the printable area, which it stops printing
        // when it is withdrawn. Handing back only the loss would leave that part to nobody.
        CHECK_THAT(area(intersection(accounts[0].contact_restore, printed)),
                   Catch::Matchers::WithinRel(area(diff(printed, excluded)), 2e-2));
        // Nothing of the printable claim escapes both: the conservation assertion of C-1.
        CHECK(area(diff(printable, union_(printed, accounts[0].contact_restore))) < 0.5);
        // And nothing the contact layer's own trims removed is handed back.
        CHECK(area(intersection(accounts[0].contact_restore, excluded)) < 1e-3);
    }

    SECTION("A stack the trims emptied hands the whole claim back") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, Polygons(), Polygons(), 0, true) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(claimed), 5e-3));
    }

    SECTION("Material outside the printable area is not lost by anybody") {
        const Polygons half_bed = square(0., 0., 10., 5.);
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, intersection(claimed, half_bed), Polygons(), 0, true) }, half_bed);
        REQUIRE(accounts.size() == 1);
        CHECK(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    // "Cannot prove the layer below carries it" is not "nothing to clip": a stack whose carrier could not be
    // found is withdrawn and its whole claim goes back, so the overhang keeps the layer it had before.
    SECTION("A stack whose carrier could not be found is withdrawn, never assumed safe") {
        OrganicPostTrimStack unproven = stack(claimed, claimed, Polygons(), 0, true);
        unproven.carried = false;
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim({ unproven }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(claimed), 5e-3));
    }
}

// The bed area is the printable area: an empty one means "nothing can be printed", never "no limit".
// Every stack fails closed - keeps == false and nothing handed back - because nothing of its claim is
// printable, so there is no claim to restore and no reason to keep printing material the trims just cut.
TEST_CASE("An empty bed area makes a replacement stack print nothing and hand nothing back",
          "[TreeSupportOrganicPostTrim]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons bed     = square(-50., -50., 50., 50.);
    const Polygons claimed = square(0., 0., 10., 10.);
    const Polygons cut     = square(0., 0., 4., 10.);

    const auto stack = [](const Polygons &claim, const Polygons &printed, const bool replaces) {
        OrganicPostTrimStack stack;
        stack.claimed  = claim;
        stack.printed  = printed;
        stack.replaces = replaces;
        return stack;
    };

    SECTION("An empty bed area withdraws the replacement and restores nothing") {
        const Polygons printed = diff(claimed, cut);
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, printed, true) }, Polygons());
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    SECTION("An empty bed area withdraws an additive stack and restores nothing") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(Polygons(), claimed, false) }, Polygons());
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    SECTION("A non-empty bed still settles the same stack by the usual rule") {
        // Same stack and the same trims with a real bed: the cut still withdraws it and hands the whole
        // claim back, so the empty-bed branch is not an always-false path that would hide the rule.
        const Polygons printed = diff(claimed, cut);
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(claimed, printed, true) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        REQUIRE(! accounts[0].contact_restore.empty());
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(claimed), 5e-3));

        // And the intact stack on that bed keeps printing, which pins the non-empty branch both ways.
        const std::vector<OrganicPostTrimAccount> intact = check_top_local_post_trim(
            { stack(claimed, claimed, true) }, bed);
        REQUIRE(intact.size() == 1);
        CHECK(intact[0].keeps);
        CHECK(intact[0].contact_restore.empty());
    }
}

// Two roof islands that stand on the same slab are planned as two stacks and share one merged output layer,
// because the merge only compares print_z, layer height and the source layer. Clearing that layer for one of
// them clears what the other prints in it too, so the account has to withdraw the group and settle each
// stack against its own claim - the case where reusing one stack's account loses the other's material.
TEST_CASE("Two replacement stacks that share a merged layer are withdrawn together and each hands its own claim back",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons bed      = square(-50., -50., 50., 50.);
    const Polygons island_a = square(0., 0., 10., 10.);
    const Polygons island_b = square(20., 0., 30., 10.);
    const Polygons cut      = square(0., 0., 4., 10.);

    const auto stack = [](const Polygons &claim, const Polygons &printed, const size_t group,
                          const bool replaces) {
        OrganicPostTrimStack stack;
        stack.claimed     = claim;
        stack.printed     = printed;
        stack.layer_group = group;
        stack.replaces    = replaces;
        return stack;
    };

    SECTION("The safe stack of the merged pair is withdrawn and takes its own claim back") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(island_a, diff(island_a, cut), 0, true),   // cut where its contact layer was not
              stack(island_b, island_b, 0, true) },            // intact, but it shares the merged layer
            bed);
        REQUIRE(accounts.size() == 2);
        CHECK_FALSE(accounts[0].keeps);
        CHECK_FALSE(accounts[1].keeps);
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(island_a), 5e-3));
        // The intact stack's material is not lost with the shared layer: its own claim comes back whole.
        CHECK_THAT(area(accounts[1].contact_restore), Catch::Matchers::WithinRel(area(island_b), 5e-3));
        CHECK(area(intersection(accounts[0].contact_restore, island_b)) < 1e-3);
        CHECK(area(intersection(accounts[1].contact_restore, island_a)) < 1e-3);
    }

    SECTION("An additive stack in the merged group is withdrawn but hands nothing back") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(island_a, diff(island_a, cut), 0, true),
              stack(Polygons(), island_b, 0, false) },       // adds material, borrows nothing
            bed);
        REQUIRE(accounts.size() == 2);
        CHECK_FALSE(accounts[0].keeps);
        CHECK_FALSE(accounts[1].keeps);
        CHECK(accounts[1].contact_restore.empty());
    }

    SECTION("Stacks that do not share a layer are settled one by one") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { stack(island_a, diff(island_a, cut), 0, true),
              stack(island_b, island_b, 1, true) },          // a group of its own
            bed);
        REQUIRE(accounts.size() == 2);
        CHECK_FALSE(accounts[0].keeps);
        CHECK(accounts[1].keeps);
        CHECK(accounts[1].contact_restore.empty());
    }
}

// An additive stack takes nothing over from the contact layer, so withdrawing it must never book a restore.
// It is still held to the same two safety proofs a replacement is: every layer has to be carried by the
// material below it, and no other installed stack may print into the same space. The second one is what the
// install-time check cannot answer - it only saw the support material that existed before this round - so an
// additive stack that overlaps another one has to be withdrawn here or it extrudes into material already
// printed.
TEST_CASE("An additive stack is withdrawn by either safety proof and hands nothing back",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons bed    = square(-50., -50., 50., 50.);
    const Polygons island = square(0., 0., 10., 10.);

    const auto additive = [](const Polygons &printed, const size_t group) {
        OrganicPostTrimStack stack;
        stack.printed     = printed;
        stack.layer_group = group;
        stack.replaces    = false;
        return stack;
    };

    SECTION("A stack whose carrier is proven keeps printing its own material") {
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim({ additive(island, 0) }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    SECTION("A stack that cannot prove what carries it is withdrawn and hands nothing back") {
        OrganicPostTrimStack stack = additive(island, 0);
        stack.carried = false;
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim({ stack }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }

    SECTION("A stack another stack prints into is withdrawn and hands nothing back") {
        OrganicPostTrimStack stack = additive(island, 0);
        stack.clear_of_others = false;
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim({ stack }, bed);
        REQUIRE(accounts.size() == 1);
        CHECK_FALSE(accounts[0].keeps);
        CHECK(accounts[0].contact_restore.empty());
    }
}

// Two additive stacks that planned one merged output layer are withdrawn together, and neither can hand
// anything back: the contact layer they stand on never gave its top up. When one of the pair is a
// replacement instead, its claim is settled on its own - the group going must not cost it the material its
// contact layer gave up - and only the additive stack leaves nothing behind.
TEST_CASE("An additive stack in a withdrawn group never costs the replacement stack its claim",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons bed      = square(-50., -50., 50., 50.);
    const Polygons island_a = square(0., 0., 10., 10.);
    const Polygons island_b = square(20., 0., 30., 10.);

    SECTION("Two additive stacks in one merged layer leave the contact layer alone") {
        OrganicPostTrimStack left  = OrganicPostTrimStack{};
        left.printed = island_a;
        OrganicPostTrimStack right = OrganicPostTrimStack{};
        right.printed     = island_b;
        right.carried     = false;   // no carrier under its lowest layer
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim({ left, right }, bed);
        REQUIRE(accounts.size() == 2);
        // The intact stack goes with the merged layer it shares, not on a proof of its own.
        CHECK_FALSE(accounts[0].keeps);
        CHECK_FALSE(accounts[1].keeps);
        CHECK(accounts[0].contact_restore.empty());
        CHECK(accounts[1].contact_restore.empty());
    }

    SECTION("A failing additive stack takes the replacement it shares a layer with, which still gets its whole claim back") {
        OrganicPostTrimStack replacement;
        replacement.claimed     = island_a;
        replacement.printed     = island_a;   // intact on its own: it would keep
        replacement.layer_group = 0;
        replacement.replaces    = true;
        OrganicPostTrimStack additive;
        additive.printed        = island_b;
        additive.layer_group    = 0;
        additive.replaces       = false;
        additive.carried        = false;      // the member that fails the proof
        const std::vector<OrganicPostTrimAccount> accounts = check_top_local_post_trim(
            { replacement, additive }, bed);
        REQUIRE(accounts.size() == 2);
        CHECK_FALSE(accounts[0].keeps);
        CHECK_FALSE(accounts[1].keeps);
        // The contact layer keeps the whole top the replacement gave up, and nothing of the additive stack's
        // own material is booked into it.
        CHECK_THAT(area(accounts[0].contact_restore), Catch::Matchers::WithinRel(area(island_a), 5e-3));
        CHECK(area(intersection(accounts[0].contact_restore, island_b)) < 1e-3);
        CHECK(accounts[1].contact_restore.empty());
    }
}

// A collision volume that starts above the contact layer's own top cuts the stack and leaves the contact
// layer alone. The install-time check already refuses that stack (its Z band reaches the volume), so the
// contact keeps its whole top and the air gap is wider than asked: the print is exactly the feature-off
// print, with no material lost under the overhang and nothing printed at the refused stack's Z.
TEST_CASE("A collision volume that cuts a replacement stack but not its contact leaves the contact whole",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact][TreeSupportOrganicGapReplace][ExclusionVolume]")
{
    constexpr double gap         = 0.15;
    constexpr double min_support = 0.08;
    // The stack replaces the contact layer's slab and prints 15.6 .. 15.85. This volume starts at 15.81:
    // inside the stack, above the contact layer's own top (15.8), and under the overhanging plate outside
    // the column, so it cuts support and nothing else.
    const std::string volumes = "15.81..15.9;16x16,24x16,24x24,16x24";

    const auto slice = [&volumes](Slic3r::Print &print, const int independent) {
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", independent },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
            { "min_layer_height",                 min_support },
            { "bed_exclude_volumes",              volumes },
        });
    };
    Slic3r::Print supported;
    Slic3r::Print unsupported;
    slice(supported, 1);
    slice(unsupported, 0);

    const PrintObject &po           = *supported.objects().front();
    const PrintObject &plain        = *unsupported.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    const double       grid_top     = std::floor((layer_bottom - gap + 1e-9) / 0.2) * 0.2;
    REQUIRE(po.layer_count() == 95);

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    INFO("top support layer " << top.print_z << " height " << top.height);
    // The support ends on the contact layer's own top, i.e. the air gap really is wider than requested.
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    CHECK(layer_bottom - top.print_z > gap + 1e-9);
    // Nothing is printed at the Z the refused stack would have ended at.
    for (const SupportLayer *layer : printed)
        CHECK(std::abs(layer->print_z - (grid_top + 0.05)) > 1e-3);

    // The contact layer keeps its whole top: the same material the feature-off print lays down. This is the
    // material ledger on the printed layers, in both directions.
    const std::vector<const SupportLayer *> plain_printed = printed_support_layers(plain);
    REQUIRE(! plain_printed.empty());
    CHECK_THAT(plain_printed.back()->print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    const Polygons restored   = support_covered_area(top);
    const Polygons plain_area = support_covered_area(*plain_printed.back());
    INFO("restored area " << area(restored) << " plain area " << area(plain_area));
    CHECK(inside_fraction(diff(restored, offset(plain_area, scale_(0.05))), restored) < 0.01);
    CHECK(inside_fraction(diff(plain_area, offset(restored, scale_(0.05))), plain_area) < 0.01);

    // And the machine really extrudes it: material at the contact layer's own top, nothing above it.
    const GcodeMotion motion       = support_gcode_motion(Slic3r::Test::gcode(supported));
    const GcodeMotion plain_motion = support_gcode_motion(Slic3r::Test::gcode(unsupported));
    REQUIRE(! motion.support_moves.empty());
    REQUIRE(! plain_motion.support_moves.empty());
    CHECK(motion.extrusion_at(grid_top) > 0.);
    CHECK(motion.extrusion_at(grid_top + 0.05) < 1e-3);
    INFO("total support extrusion " << total_support_extrusion(motion)
                                    << " vs plain " << total_support_extrusion(plain_motion));
    CHECK_THAT(total_support_extrusion(motion),
               Catch::Matchers::WithinRel(total_support_extrusion(plain_motion), 1e-6));
}

// The other side of the rule: a volume that reaches both the stack and the contact layer cuts the same
// footprint from both, so the contact gives up nothing it would have printed and the exact gap survives.
// This is what separates the conservation check from a blunt "no clipping at all" refusal.
TEST_CASE("A collision volume that trims a replacement stack and its contact alike keeps the exact gap",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact][TreeSupportOrganicGapReplace][ExclusionVolume]")
{
    constexpr double gap         = 0.15;
    constexpr double min_support = 0.08;
    const std::string volumes    = "15.0..15.9;16x16,24x16,24x24,16x24";
    const Polygons    cut        = square(16., 16., 24., 24.);
    const Polygons    inner      = offset(cut, -scale_(0.05));

    const auto slice = [&volumes](Slic3r::Print &print, const bool with_volumes) {
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", 1 },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
            { "min_layer_height",                 min_support },
            { "bed_exclude_volumes",              with_volumes ? volumes : std::string() },
        });
    };
    Slic3r::Print trimmed;
    Slic3r::Print reference;
    slice(trimmed, true);
    slice(reference, false);

    const PrintObject &po           = *trimmed.objects().front();
    const PrintObject &ref          = *reference.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    const double       grid_top     = std::floor((layer_bottom - gap + 1e-9) / 0.2) * 0.2;
    const double       wanted_top   = std::floor((layer_bottom - gap) * 1e6) / 1e6;

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    INFO("top support layer " << top.print_z << " height " << top.height);
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-6));
    check_exact_gap(layer_bottom - top.print_z, gap);

    // Nothing prints inside the cut: not the stack, and not the contact layer below it.
    for (const SupportLayer *layer : printed)
        if (layer->print_z > grid_top - 0.25 && layer->print_z <= top.print_z + 1e-6) {
            const double share = inside_fraction(support_covered_area(*layer), inner);
            INFO("layer " << layer->print_z << " share inside the cut " << share);
            CHECK(share < 0.02);
        }

    // The material account, in areas: the trimmed print lays down the untrimmed band minus the cut, and
    // never more than it. `cut` is the part of the volume's footprint the reference band really covers.
    const std::vector<const SupportLayer *> ref_printed = printed_support_layers(ref);
    const Polygons ref_band = support_area_between(ref_printed, grid_top - 0.21, wanted_top + 1e-6);
    const Polygons band     = support_area_between(printed,     grid_top - 0.21, wanted_top + 1e-6);
    REQUIRE(! ref_band.empty());
    REQUIRE(! band.empty());
    const double removed  = area(intersection(ref_band, cut));
    const double lost     = area(ref_band) - area(band);
    INFO("band area " << area(band) << " reference band " << area(ref_band)
                      << " inside the cut " << removed << " not printed " << lost);
    REQUIRE(removed > 0.);
    CHECK_THAT(lost, Catch::Matchers::WithinRel(removed, 5e-2));
    CHECK(area(band) < area(ref_band) * 1.02);
}

// A band layer stands on the band layer below it. A volume that cuts a lower layer but not the stack
// above leaves the stack printing over a hole - air under an exact layer. The generated roof already avoids
// the volume, so the stack stays over material; the case pins that the exact gap is not paid for with
// support printed over nothing.
TEST_CASE("An exact contact layer never prints over a hole a collision volume cut in the layer it stands on",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact][ExclusionVolume]")
{
    constexpr double gap      = 0.25;
    // A 0.25 mm gap on a 0.2 mm grid leaves 0.15 mm above the contact layer. With two top interface layers
    // the graded band replaces both interface slabs and prints two layers (15.485 .. 15.75). This volume sits
    // inside the band's Z range, cutting the lower source material below the top layer; the generated roof
    // already avoids its footprint, so the band's top layer has nothing inside the cut.
    const std::string volumes = "15.45..15.55;16x16,24x16,24x24,16x24";
    const Polygons    cut     = square(16., 16., 24., 24.);
    const Polygons    inner   = offset(cut, -scale_(0.05));

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
        { "independent_support_layer_height", 1 },
        { "support_top_z_distance",           gap },
        { "support_interface_top_layers",     2 },
        { "bed_exclude_volumes",              volumes },
    });
    const PrintObject &po           = *print.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    const double       wanted_top   = std::floor((layer_bottom - gap) * 1e6) / 1e6;
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    INFO("top support layer " << top.print_z << " height " << top.height);
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-6));
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(expected.top, 1e-6));
    check_exact_gap(layer_bottom - top.print_z, gap);
    REQUIRE(! support_covered_area(top).empty());

    // The finishing layer does not print over the cut, and the band layer it stands on does not either.
    const double share_top = inside_fraction(support_covered_area(top), inner);
    INFO("finishing layer share inside the cut " << share_top);
    CHECK(share_top < 0.02);
    const SupportLayer *below = nullptr;
    for (const SupportLayer *layer : printed)
        if (std::abs(layer->print_z - expected.band_print_zs.front()) < 1e-6)
            below = layer;
    REQUIRE(below != nullptr);
    CHECK_THAT(below->height, Catch::Matchers::WithinAbs(expected.band_heights.front(), 1e-6));
    const double share_below = inside_fraction(support_covered_area(*below), inner);
    INFO("lower band layer share inside the cut " << share_below);
    CHECK(share_below < 0.02);
    // ... and the finishing layer stays over the band layer that carries it.
    const Polygons floating = diff(support_covered_area(top),
        offset(support_covered_area(*below), scale_(0.5)));
    INFO("finishing area outside the lower band layer " << area(floating));
    CHECK(inside_fraction(floating, support_covered_area(top)) < 0.05);
}

// The belt floor is the second per-Z trim and its cut moves with the layer's own print_z, so a belt print
// that replaces a contact slab is the case where a stack and its contact can be cut differently. Whatever
// the belt does, the exact contact may add material above the contact layer but never take any away.
TEST_CASE("A belt print's exact contact never prints less material than the plain belt print",
          "[TreeSupportOrganicGap][belt]")
{
    constexpr double gap = 0.15;

    Slic3r::Print supported;
    Slic3r::Print plain;
    slice_belt_two_tier(supported, two_tier_mesh(), true, gap,
                        { { "independent_support_layer_height", 1 } });
    slice_belt_two_tier(plain, two_tier_mesh(), true, gap,
                        { { "independent_support_layer_height", 0 } });

    const PrintObject &po           = *supported.objects().front();
    const PrintObject &plain_po     = *plain.objects().front();
    const double       layer_bottom = plate_underside_z(po);

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    const std::vector<const SupportLayer *> plain_printed = printed_support_layers(plain_po);
    REQUIRE(! printed.empty());
    REQUIRE(! plain_printed.empty());

    const Polygons band       = support_area_between(printed,       layer_bottom - 0.5, layer_bottom + 0.3);
    const Polygons plain_band = support_area_between(plain_printed, layer_bottom - 0.5, layer_bottom + 0.3);
    REQUIRE(! plain_band.empty());
    INFO("top support layer " << printed.back()->print_z << " band area " << area(band)
                              << " plain band " << area(plain_band));
    CHECK(inside_fraction(diff(plain_band, band), plain_band) < 0.02);
}

// The withdrawal path, end to end and on real geometry. A collision volume inside the slab of the support
// layer a replacement stack stands on cuts that layer out from under the stack, while touching neither the
// stack's own band (it starts at 15.6) nor the contact layer above it (its range is 15.6 .. 15.8). The
// stack then stops printing, and the contact layer it replaced has to print its whole top again: the
// material the machine lays down must be the feature-off print, not a print with the overhang left in the
// air because the layer that gave its footprint up never got a support layer back.
//
// The fixture forces the withdrawal by geometry alone - no switch, no test hook - and the control slice
// proves the same configuration really installs the stack without the volume, so "nothing printed at the
// stack's Z" cannot be a print that never had a stack. The run log carries the account's own
// "... were withdrawn ..." line; the control is what makes the property checkable from the test itself.
TEST_CASE("A support layer cut out from under a replacement stack gives the contact layer its whole top back",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap][TreeSupportOrganicGapReplace][ExclusionVolume]")
{
    constexpr double gap         = 0.15;
    constexpr double min_support = 0.08;
    // Under the plate, the support layer the stack stands on prints at 15.6 with the Z range [15.4, 15.6].
    // This volume is inside that range and covers the column's footprint, but it starts above 15.4 (the
    // layer below is untouched) and ends below 15.6 (the stack and its contact both start there).
    const std::string volumes = "15.45..15.55;16x16,24x16,24x24,16x24";
    const Polygons    cut     = square(16., 16., 24., 24.);
    const Polygons    inner   = offset(cut, -scale_(0.05));

    const auto slice = [](Slic3r::Print &print, const int independent, const std::string &volumes) {
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", independent },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
            { "min_layer_height",                 min_support },
            { "bed_exclude_volumes",              volumes },
            { "initial_layer_print_height",       0.2 },
            { "zaa_enabled",                      0 },
        });
    };
    // The control: the same profile and the same fixture without the volume, so the stack installs.
    Slic3r::Print installed;
    // The case: the same slice, with one support layer cut out from under the stack.
    Slic3r::Print withdrawn;
    // The yardstick: the same slice with the feature off, i.e. the print the withdrawal has to match.
    Slic3r::Print feature_off;
    slice(installed,  1, std::string());
    slice(withdrawn,  1, volumes);
    slice(feature_off, 0, volumes);

    const PrintObject &po        = *withdrawn.objects().front();
    const PrintObject &control   = *installed.objects().front();
    const PrintObject &plain     = *feature_off.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    REQUIRE(po.layer_count() == 95);
    REQUIRE(control.layer_count() == po.layer_count());
    REQUIRE(plain.layer_count() == po.layer_count());
    const double grid_top   = std::floor((layer_bottom - gap + 1e-9) / 0.2) * 0.2;
    const double wanted_top = std::floor((layer_bottom - gap) * 1e6) / 1e6;

    // The control prints the stack the planner asked for: material at the exact Z.
    const GcodeMotion control_motion = support_gcode_motion(Slic3r::Test::gcode(installed));
    REQUIRE(! control_motion.support_moves.empty());
    INFO("control extrusion at " << wanted_top << " = " << control_motion.extrusion_at(wanted_top));
    REQUIRE(control_motion.extrusion_at(wanted_top) > 0.);

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    INFO("top support layer " << top.print_z << " height " << top.height);
    // The stack is withdrawn: nothing is printed at the Z it would have finished on ...
    const std::string withdrawn_gcode = Slic3r::Test::gcode(withdrawn);
    const GcodeMotion motion = support_gcode_motion(withdrawn_gcode);
    REQUIRE(! motion.support_moves.empty());
    CHECK(motion.extrusion_at(wanted_top) < 1e-3);
    // ... and the contact layer prints its top again, at the object Z it always had. A wider gap is the
    // documented outcome of a withdrawal; a layer printed by nobody is not.
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    CHECK(layer_bottom - top.print_z > gap + 1e-9);
    CHECK(motion.extrusion_at(grid_top) > 0.);
    // The layer's own fields and Flow: its height is a real printed thickness, and every path that extrudes
    // carries the flow that height and width imply - the base paths at the layer's full height included, which
    // check_layer_paths_thickness() only checks for a positive value.
    REQUIRE(top.height > 0.);
    const size_t flow_checked = check_support_path_flow(top);
    REQUIRE(flow_checked > 0);
    // And the machine really lays that material down: the extrusion at this Z is the paths' lengths times their
    // Flow, scaled by the flow ratios GCode.cpp applies and converted with the bare filament cross-section it
    // divides by. Comparing it only with the feature-off print would say the two prints agree, not that these
    // paths are what got printed.
    REQUIRE(po.num_printing_regions() == 1);
    const PrintConfig       &print_config  = po.print()->config();
    const PrintObjectConfig &object_config = po.config();
    // With the per-role flow ratios off, GCode.cpp scales a path's mm3_per_mm only by these two.
    REQUIRE_FALSE(object_config.set_other_flow_ratios.value);
    const double flow_ratio        = po.printing_region(0).config().print_flow_ratio.value *
                                     print_config.filament_flow_ratio.get_at(0);
    const double filament_diameter = print_config.filament_diameter.get_at(0);
    REQUIRE(filament_diameter > 0.);
    const double cross_section     = 0.25 * PI * filament_diameter * filament_diameter;
    const double model_filament    = expected_support_filament(top, cross_section, flow_ratio);
    REQUIRE(model_filament > 0.);
    INFO("contact layer model filament " << model_filament << " gcode " << motion.extrusion_at(grid_top));
    CHECK_THAT(motion.extrusion_at(grid_top), Catch::Matchers::WithinRel(model_filament, 0.02));

    // The same material as the print without the feature: the contact layer's whole top, not a part of it
    // and not more. This is what makes the withdrawal safe rather than a hole under the overhang.
    const std::vector<const SupportLayer *> plain_printed = printed_support_layers(plain);
    REQUIRE(! plain_printed.empty());
    CHECK_THAT(plain_printed.back()->print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    const Polygons restored_area = support_covered_area(top);
    const Polygons plain_area    = support_covered_area(*plain_printed.back());
    INFO("restored area " << area(restored_area) << " feature-off area " << area(plain_area));
    CHECK(inside_fraction(diff(restored_area, offset(plain_area, scale_(0.05))), restored_area) < 0.01);
    CHECK(inside_fraction(diff(plain_area, offset(restored_area, scale_(0.05))), plain_area) < 0.01);
    const GcodeMotion plain_motion = support_gcode_motion(Slic3r::Test::gcode(feature_off));
    REQUIRE(! plain_motion.support_moves.empty());
    INFO("support extrusion " << total_support_extrusion(motion) << " vs feature-off "
                              << total_support_extrusion(plain_motion));
    CHECK_THAT(total_support_extrusion(motion),
               Catch::Matchers::WithinRel(total_support_extrusion(plain_motion), 1e-2));
    CHECK_THAT(motion.extrusion_at(grid_top),
               Catch::Matchers::WithinRel(plain_motion.extrusion_at(grid_top), 1e-2));

    // Neither print enters the collision volume: the support layer whose Z range the volume sits in leaves
    // the volume's footprint free, in the withdrawal and in the feature-off print alike.
    for (const SupportLayer *layer : printed)
        if (layer->print_z > 15.4 - 1e-6 && layer->print_z < 15.6 + 1e-6) {
            const double share = inside_fraction(support_covered_area(*layer), inner);
            INFO("layer " << layer->print_z << " share inside the volume " << share);
            CHECK(share < 0.02);
        }

    // The object is not part of the trade: the same layer stack and the same object extrusion as the
    // feature-off print, and the same filament per object layer.
    const std::string plain_gcode = Slic3r::Test::gcode(feature_off);
    CHECK(object_stack_and_extrusion_hash(po, withdrawn_gcode) ==
          object_stack_and_extrusion_hash(plain, plain_gcode));
    // The same, field by field and against the uniform profile: the support stack that was cut and withdrawn
    // did not move a single object layer's print_z, height or slice_z - the hash says "equal", this says
    // which field and what it had to be - and the organic support stack keeps the convention its layers are
    // created with (a real print_z and height, no slice plane).
    CHECK(check_object_layer_fields(po, plain, 0.2) == po.layer_count());
    CHECK(check_organic_support_layer_fields(po) > 0);
    const std::map<double, double> withdrawn_filament = object_filament_by_layer(withdrawn_gcode);
    const std::map<double, double> plain_filament     = object_filament_by_layer(plain_gcode);
    REQUIRE(withdrawn_filament.size() == plain_filament.size());
    double max_filament_delta = 0.;
    for (const auto &entry : withdrawn_filament) {
        const auto it = plain_filament.find(entry.first);
        REQUIRE(it != plain_filament.end());
        max_filament_delta = std::max(max_filament_delta, std::abs(entry.second - it->second));
    }
    INFO("max object filament delta per layer " << max_filament_delta);
    CHECK(max_filament_delta < 1e-6);
}

// Two overhang roofs at the same Z are planned over the same slab and merged into one output layer: the
// layer is a single polygon set, so clearing it for one stack clears what the other prints in it too. The
// account therefore withdraws the whole merged group, and each stack hands its own claim back to the
// contact layer it took the material from - reusing one stack's account would leave the other's footprint
// out of the layer that has to print it again.
//
// The fixture forces this with geometry alone: two identical free-standing tables, and one collision
// volume inside the source interface slab at 15.6 under one table only. With two top interface layers
// each stack is a graded band starting at 15.4 and printing at 15.635 and 15.85; both bands merge into
// the same two output layers, which the volume cuts in the slab below the band's top.
TEST_CASE("Withdrawing one of two stacks that share a merged layer takes the other with it and each contact layer prints its own top",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap][ExclusionVolume]")
{
    constexpr double gap         = 0.15;
    constexpr double min_support = 0.08;
    // Inside the source interface slab at 15.6 (Z range [15.4, 15.6]) and inside one table's footprint:
    // it cuts that slab under that table, below the band's top layer and inside the Z span of its bottom
    // layer (the band stands on 15.4 and prints 15.635 / 15.85).
    const std::string volumes = "15.45..15.55;16x1,44x1,44x14,16x14";

    const auto slice = [](Slic3r::Print &print, const int independent, const std::string &volumes) {
        slice_with_tree_support(two_table_mesh(), print, "organic", 30, 0, 0, {
            { "independent_support_layer_height", independent },
            { "support_top_z_distance",           gap },
            { "support_interface_top_layers",     2 },
            { "min_layer_height",                 min_support },
            { "bed_exclude_volumes",              volumes },
            { "initial_layer_print_height",       0.2 },
            { "zaa_enabled",                      0 },
        }, /*arrange=*/false);
    };
    // The control: both bands install, so the merged layers cover both tables.
    Slic3r::Print installed;
    // The case: the source slab both bands stand on is cut under one table only.
    Slic3r::Print withdrawn;
    // The yardstick: the same slice with the feature off.
    Slic3r::Print feature_off;
    // The uncut grid stack for the source slab, to measure what the volume removes.
    Slic3r::Print grid_reference;
    std::string    withdrawn_text;
    slice(installed,      1, std::string());
    {
        ScopedStdoutCapture capture;
        slice(withdrawn,  1, volumes);
        withdrawn_text = capture.finish();
    }
    slice(feature_off,    0, volumes);
    slice(grid_reference, 0, std::string());

    const PrintObject &po      = *withdrawn.objects().front();
    const PrintObject &control = *installed.objects().front();
    const PrintObject &plain   = *feature_off.objects().front();
    const PrintObject &grid_ref = *grid_reference.objects().front();
    const double       layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(upper_plate_underside_z, 1e-9));
    REQUIRE(po.layer_count() == 95);
    REQUIRE(control.layer_count() == po.layer_count());
    REQUIRE(plain.layer_count() == po.layer_count());
    const double grid_top   = std::floor((layer_bottom - gap + 1e-9) / 0.2) * 0.2;
    const double wanted_top = std::floor((layer_bottom - gap) * 1e6) / 1e6;
    const ContactExpectation expected = expected_contact(control, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);
    REQUIRE_THAT(expected.band_bottom, Catch::Matchers::WithinAbs(grid_top - 0.4, 1e-6));

    // The two plate footprints as the object was really sliced, left to right. Taking them from the sliced
    // object keeps the windows independent of where the print ended up on the bed.
    const auto table_footprints = [](const PrintObject &object, const double bottom) {
        std::vector<Polygons> tables;
        for (const Layer *layer : object.layers())
            if (std::abs(layer->print_z - layer->height - bottom) <= 1e-9) {
                for (const ExPolygon &part : layer->lslices)
                    tables.emplace_back(Polygons{ part.contour });
                break;
            }
        std::sort(tables.begin(), tables.end(), [](const Polygons &a, const Polygons &b) {
            return get_extents(a).min.x() < get_extents(b).min.x();
        });
        return tables;
    };
    const std::vector<Polygons> tables = table_footprints(po, layer_bottom);
    REQUIRE(tables.size() == 2);
    const Polygons &left  = tables.front();
    const Polygons &right = tables.back();
    const auto table_area = [](const Polygons &area, const Polygons &table) {
        return ::area(intersection(area, table));
    };

    // The support printed at one Z, over every layer printed there.
    const auto support_area_at = [](const PrintObject &object, const double z) {
        Polygons combined;
        for (const SupportLayer *layer : printed_support_layers(object))
            if (std::abs(layer->print_z - z) <= 1e-6)
                append(combined, support_covered_area(*layer));
        return combined.empty() ? combined : union_(combined);
    };

    // Both tables' stacks install in the control and print into ONE layer at the exact Z: material under
    // both tables, at the Z the requested gap ends on. A fixture whose roofs were not merged would leave
    // one of the two footprints empty here (its stack refused as a conflict or planned at another Z).
    const std::vector<const SupportLayer *> control_printed = printed_support_layers(control);
    REQUIRE(! control_printed.empty());
    const SupportLayer &control_top = *control_printed.back();
    INFO("control top support layer " << control_top.print_z << " height " << control_top.height);
    REQUIRE_THAT(control_top.print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-6));
    const Polygons control_area = support_covered_area(control_top);
    REQUIRE(! control_area.empty());
    const double control_total = ::area(control_area);
    const double control_share_left  = table_area(control_area, left) / control_total;
    const double control_share_right = table_area(control_area, right) / control_total;
    INFO("control share under the left table " << control_share_left << " under the right table "
                                               << control_share_right);
    CHECK(control_share_left > 0.3);
    CHECK(control_share_right > 0.3);

    // The volume really cuts the source slab both bands stand on, and only under one of the two tables:
    // the uncut grid reference keeps that slab's material under both, and the withdrawn print loses it
    // under the cut table only. In the control the merged band bottom layer covers both tables.
    const Polygons control_carrier = support_area_at(control, expected.band_print_zs.front());
    REQUIRE(! control_carrier.empty());
    const double control_carrier_total = ::area(control_carrier);
    CHECK(table_area(control_carrier, left) / control_carrier_total > 0.3);
    CHECK(table_area(control_carrier, right) / control_carrier_total > 0.3);
    const Polygons uncut_carrier = support_area_at(grid_ref, grid_top - 0.2);
    const Polygons carrier       = support_area_at(po, grid_top - 0.2);
    REQUIRE(! uncut_carrier.empty());
    REQUIRE(! carrier.empty());
    const double left_loss  = 1. - table_area(carrier, left) / table_area(uncut_carrier, left);
    const double right_loss = 1. - table_area(carrier, right) / table_area(uncut_carrier, right);
    INFO("carrier loss under the left table " << left_loss << " under the right table " << right_loss);
    CHECK(std::min(left_loss, right_loss) < 0.02);
    CHECK(std::max(left_loss, right_loss) > 0.1);

    // With the layer under one table cut, both bands are withdrawn: nothing prints at the exact Z, under
    // either table. The other table's band is intact on its own - it goes with the shared layers, and this
    // is the assertion that proves the two stacks really print one merged band.
    const std::string withdrawn_gcode = Slic3r::Test::gcode(withdrawn);
    const GcodeMotion motion = support_gcode_motion(withdrawn_gcode);
    REQUIRE(! motion.support_moves.empty());
    INFO("withdrawn diagnostics: " << withdrawn_text);
    CHECK(withdrawn_text.find("graded top-interface band") != std::string::npos);
    CHECK(withdrawn_text.find("withdrawn as a whole") != std::string::npos);
    CHECK(withdrawn_text.find("first at Z 15.4") != std::string::npos);
    INFO("withdrawn extrusion at " << wanted_top << " = " << motion.extrusion_at(wanted_top));
    CHECK(motion.extrusion_at(wanted_top) < 1e-3);
    CHECK(motion.extrusion_at(expected.band_print_zs.front()) < 1e-3);

    // Each contact layer prints its own top again: the whole ring under each table, because each stack
    // hands back exactly its own claim. The left-hand restore is the one a per-stack account is needed
    // for - withdrawing the group without settling it would leave its ring unprinted.
    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    const SupportLayer &top = *printed.back();
    INFO("top support layer " << top.print_z << " height " << top.height);
    CHECK_THAT(top.print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    CHECK(motion.extrusion_at(grid_top) > 0.);

    const std::vector<const SupportLayer *> plain_printed = printed_support_layers(plain);
    REQUIRE(! plain_printed.empty());
    REQUIRE_THAT(plain_printed.back()->print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
    const Polygons restored_area = support_covered_area(top);
    const Polygons plain_area    = support_covered_area(*plain_printed.back());
    for (const auto &[name, footprint] : { std::pair<const char *, Polygons>{ "left table", left },
                                           std::pair<const char *, Polygons>{ "right table", right } }) {
        const Polygons restored = intersection(restored_area, footprint);
        const Polygons expected = intersection(plain_area, footprint);
        INFO(name << " restored area " << area(restored) << " feature-off area " << area(expected));
        REQUIRE(! expected.empty());
        CHECK(inside_fraction(diff(restored, offset(expected, scale_(0.05))), restored) < 0.02);
        CHECK(inside_fraction(diff(expected, offset(restored, scale_(0.05))), expected) < 0.02);
    }

    // The object is not part of the trade either. Every object layer keeps the print_z / height / slice_z of
    // the feature-off print, field by field, and the organic support stack keeps the convention its layers are
    // created with - both stacks sharing one merged layer or not.
    CHECK(check_object_layer_fields(po, plain, 0.2) == po.layer_count());
    CHECK(check_organic_support_layer_fields(po) > 0);
}

// Two overhangs can end their gap above the same contact layer at two different print_z when the layer
// stack under them is not uniform. ring_shelf_mesh() puts a frame's underside at 1.0 and the plate closing
// its hole at 1.1; under a profile of 0.2 mm layers up to 1.0 and 0.1 mm above it, the frame leaves 0.06 mm
// above the contact layer at 0.8 and the plate 0.16 mm. Both are additive stacks standing on that one grid
// top, with Z bands that overlap, and the install-time check could not see either of them: it ran against
// the support material that existed before the first one was installed.
//
// They still do not collide, and the reason is worth pinning here: an overhang area is the part of a layer
// that the layer below does not hold - `diff(current.lslices, offset(lower.lslices, h / tan(angle)))` - so
// two overhang areas of different layers are disjoint in XY by construction, whatever the layer heights are.
// The frame's roof stops at the hole and the plate's roof starts inside it, and both stacks print.
TEST_CASE("Two additive stacks over one contact layer print when their footprints do not overlap",
          "[TreeSupportOrganicPostTrim][TreeSupportOrganicGap]")
{
    constexpr double gap         = 0.14;
    constexpr double min_support = 0.05;
    // 0.2 mm layers up to z = 1.0, then 0.1 mm. The 0.01 mm wide step is never entered by a layer: the layer
    // starting at 0.8 reads its height from the flat 0.2 mm segment and the one starting at 1.0 the 0.1 mm
    // segment above it.
    const std::vector<double> profile { 0., 0.2, 0.85, 0.2, 0.86, 0.1, 4.1, 0.1 };

    Slic3r::Print     supported;
    const TriangleMesh mesh = ring_shelf_mesh();
    slice_with_layer_height_profile(supported, profile, gap, true, &mesh, {
        { "min_layer_height", min_support },
    });

    const PrintObject &po = *supported.objects().front();

    // The premise the fixture is built for: the sliced object really has the layer boundaries, and therefore
    // the two remainders, that put both overhangs on one contact layer. If the profile stopped producing
    // them, fail here rather than pass on a print that never had two additive stacks.
    const auto layer_with_bottom = [](const PrintObject &object, const double bottom) -> const Layer * {
        for (const Layer *layer : object.layers())
            if (std::abs(layer->print_z - layer->height - bottom) <= 1e-6)
                return layer;
        return nullptr;
    };
    const Layer *frame_layer = layer_with_bottom(po, 1.0);
    REQUIRE(frame_layer != nullptr);
    REQUIRE_THAT(frame_layer->height, Catch::Matchers::WithinAbs(0.1, 1e-6));
    const Layer *plate_layer = layer_above(po, *frame_layer);
    REQUIRE(plate_layer != nullptr);
    REQUIRE_THAT(plate_layer->height, Catch::Matchers::WithinAbs(0.1, 1e-6));

    const auto contact_top = [&po](const Layer &overhang) {
        const double reference = overhang.print_z - overhang.height;
        double       top       = 0.;
        for (const Layer *layer : po.layers())
            if (layer->print_z <= reference - gap + TreeSupport3D::TreeSupportLayerGrid::z_roundoff)
                top = layer->print_z;
        return top;
    };
    const double contact    = contact_top(*frame_layer);
    const double contact_hi = contact_top(*plate_layer);
    INFO("contact layers " << contact << " and " << contact_hi);
    REQUIRE_THAT(contact_hi, Catch::Matchers::WithinAbs(contact, 1e-9));
    REQUIRE_THAT(contact, Catch::Matchers::WithinAbs(0.8, 1e-9));
    const double frame_top = std::floor((1.0 - gap) * 1e6) / 1e6;
    const double plate_top = std::floor((1.1 - gap) * 1e6) / 1e6;
    INFO("frame would finish at " << frame_top << ", plate at " << plate_top);
    REQUIRE(frame_top - contact >= min_support - EPSILON);
    REQUIRE(plate_top - contact >= min_support - EPSILON);
    REQUIRE(plate_top - frame_top > EPSILON);
    REQUIRE(plate_top + TreeSupport3D::TreeSupportLayerGrid::z_roundoff < contact + 0.2);

    const Polygons frame = to_polygons(frame_layer->lslices);
    const Polygons plate = to_polygons(plate_layer->lslices);
    const Polygons hole  = diff(plate, frame);
    REQUIRE(! hole.empty());

    const auto support_area_at = [](const PrintObject &object, const double z) {
        Polygons combined;
        for (const SupportLayer *layer : printed_support_layers(object))
            if (std::abs(layer->print_z - z) <= 1e-6)
                append(combined, support_covered_area(*layer));
        return combined.empty() ? combined : union_(combined);
    };

    // Both stacks were installed and print: material at the two Zs the two remainders ask for, each over the
    // footprint its own overhang covers. A fixture that only installed one of them would leave one area empty.
    const Polygons at_frame_top = support_area_at(po, frame_top);
    const Polygons at_plate_top = support_area_at(po, plate_top);
    INFO("material at " << frame_top << " = " << area(at_frame_top) << ", at " << plate_top << " = "
                        << area(at_plate_top));
    REQUIRE(! at_frame_top.empty());
    REQUIRE(! at_plate_top.empty());
    CHECK(inside_fraction(at_frame_top, frame) > 0.5);
    CHECK(inside_fraction(at_plate_top, hole) > 0.5);

    // Their bands really overlap in Z - that is what makes this the configuration the post-trim account has
    // to judge - and their footprints do not, which is why both stay.
    REQUIRE(frame_top > contact + EPSILON);
    REQUIRE(plate_top - frame_top > EPSILON);
    const double footprint_overlap = area(intersection(at_frame_top, at_plate_top));
    INFO("the two stacks' printed material overlaps by " << footprint_overlap);
    CHECK(footprint_overlap < 1e-3);

    // The invariant, measured on everything the machine prints: two support layers that overlap in Z must not
    // overlap in XY. Keeping both stacks is only correct because their material does not meet.
    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(! printed.empty());
    for (size_t a = 0; a < printed.size(); ++ a)
        for (size_t b = a + 1; b < printed.size(); ++ b) {
            const SupportLayer &first  = *printed[a];
            const SupportLayer &second = *printed[b];
            if (first.print_z - first.height >= second.print_z - EPSILON ||
                second.print_z - second.height >= first.print_z - EPSILON)
                continue;
            const double overlap = area(intersection(support_covered_area(first), support_covered_area(second)));
            INFO("support layers at " << first.print_z << " and " << second.print_z
                                      << " overlap by " << overlap);
            CHECK(overlap < 1e-3);
        }

    // The contact layer both stacks stand on keeps printing, and both remainders really reach the machine.
    const GcodeMotion motion = support_gcode_motion(Slic3r::Test::gcode(supported));
    REQUIRE(! motion.support_moves.empty());
    CHECK(motion.extrusion_at(contact) > 0.);
    CHECK(motion.extrusion_at(frame_top) > 0.);
    CHECK(motion.extrusion_at(plate_top) > 0.);
}

// The overhang face of a real slice need not sit on a layer boundary.
// 16.05 lands inside the object layer [16.0, 16.2], whose material starts at 16.0; the gap is measured
// from that boundary, so a requested 0.1 must end the support at 15.9. Measuring it from the mesh face
// instead put the top at 15.95, i.e. 0.05 of air - narrower than requested, with no warning and without
// moving a single object layer.
TEST_CASE("An off-grid overhang face keeps the full top gap above the object layer's bottom",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact]")
{
    constexpr double   gap    = 0.1;
    const TriangleMesh mesh   = two_tier_mesh(16.05f);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();

    // The object stack is the 0.2 mm profile, unchanged: the plate's underside at 16.05 does not move a
    // layer Z or height, and the layer that carries it starts at 16.0.
    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(16.0, 1e-9));
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);
    const Layer *overhang_layer = object_layer_at(po, 16.2);
    REQUIRE(overhang_layer != nullptr);
    CHECK_THAT(overhang_layer->height, Catch::Matchers::WithinAbs(0.2, 1e-9));
    CHECK_THAT(overhang_layer->slice_z, Catch::Matchers::WithinAbs(16.1, 1e-9));

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(! printed_layers.empty());
    const SupportLayer &contact = **std::max_element(printed_layers.begin(), printed_layers.end(),
        [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    INFO("contact print_z " << contact.print_z << " height " << contact.height
                            << " layer bottom " << layer_bottom);
    // 16.0 - 0.1 = 15.9: the whole requested air gap above the layer bottom, not the 15.95 the face asks
    // for. The top band layer prints the thin end of the graded pair (0.24 mm, not the object's 0.2), and
    // its paths are built with that height, so the Flow matches the material it lays down.
    CHECK_THAT(contact.print_z, Catch::Matchers::WithinAbs(layer_bottom - gap, 1e-6));
    CHECK(layer_bottom - contact.print_z >= gap - 1e-6);
    CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-6));
    CHECK(std::abs(contact.height - 0.08) > 1e-3);
    const SupportLayer *lower_band = support_layer_at(po, expected.band_print_zs.front());
    REQUIRE(lower_band != nullptr);
    CHECK_THAT(lower_band->height, Catch::Matchers::WithinAbs(expected.band_heights.front(), 1e-6));
    CHECK(contact.height <= lower_band->height + TreeSupport3D::kGradedGuard);
    CHECK(check_layer_paths_thickness(contact, po) > 0);

    // The Z is not only in the layer model: the machine moves there and extrudes support.
    const GcodeMotion motion = support_gcode_motion(Slic3r::Test::gcode(print));
    REQUIRE(! motion.support_moves.empty());
    INFO("contact z " << contact.print_z << " extrusion " << motion.extrusion_at(contact.print_z));
    CHECK(motion.extrusion_at(contact.print_z) > 0.);
}

// An exact contact may never end inside the object layer that owns the overhang: that would print the
// support into the object's own slab. The plate's underside at 16.0999 is still owned by [16.0, 16.2],
// and a 0.01 gap asks for a support top at 15.99. Measuring the gap from the face instead asked for
// 16.0899 - 0.0899 mm inside the object layer - and the placement also raised the layer's collision
// start to the face, so the collision check could not see the material below it.
TEST_CASE("An exact top contact never ends inside the object layer that owns the overhang",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact]")
{
    constexpr double   gap    = 0.01;
    const TriangleMesh mesh   = two_tier_mesh(16.0999f);

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();

    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(16.0, 1e-9));
    const ContactExpectation expected = expected_contact(po, layer_bottom, gap, 2);
    REQUIRE(expected.band_layers == 2);

    double support_top = 0.;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            support_top = std::max(support_top, layer->print_z);
    INFO("support top " << support_top << " object layer bottom " << layer_bottom);
    // The support ends below the object layer's material, with the requested gap in between and not a
    // micron of it inside the layer (the exact Z is floored to the micron, so the gap may grow by that) ...
    CHECK(support_top < layer_bottom);
    CHECK(layer_bottom - support_top >= gap - 1e-6);
    CHECK(layer_bottom - support_top < gap + 1e-4);
    // ... and it is the top layer of the graded band, not the object layer top it used to intrude into,
    // printed with paths of that height and reached by the machine.
    const SupportLayer *contact = support_layer_at(po, support_top);
    REQUIRE(contact != nullptr);
    // The band stands on grid.z(contact_layer - 2) = 15.4 and ends at 15.99 as two ~0.3 mm layers: the top
    // one is the thinner of the pair (0.290001 mm), not a 0.2 object layer and not a layer reaching into
    // the object's slab.
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.band_heights.back(), 1e-5));
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(0.290001, 1e-5));
    CHECK(contact->height >= po.slicing_parameters().min_layer_height - EPSILON);
    CHECK(contact->height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
    const SupportLayer *lower_band = support_layer_at(po, expected.band_print_zs.front());
    REQUIRE(lower_band != nullptr);
    CHECK(contact->height <= lower_band->height + TreeSupport3D::kGradedGuard);
    CHECK(check_layer_paths_thickness(*contact, po) > 0);
    const GcodeMotion motion = support_gcode_motion(Slic3r::Test::gcode(print));
    REQUIRE(! motion.support_moves.empty());
    INFO("contact z " << contact->print_z << " extrusion " << motion.extrusion_at(contact->print_z));
    CHECK(motion.extrusion_at(contact->print_z) > 0.);
}

// generate_support_layers() groups the support layers whose print_z are within the geometric EPSILON and
// prints the whole group at their average Z (SupportCommon.cpp). An exact contact Z that lands just below
// the next object layer top therefore shares a group with the layer printed at that top: it is lifted by up
// to EPSILON / 2, and the air gap it was placed to finish comes out narrower than requested. That is the
// one remaining way the exact-gap feature can narrow the gap instead of widening it, so such a remainder
// has to be refused and left on the whole layer below.
//
// The Z window is what decides the fixture. Refusing it is only observable when the exact contact really
// lands inside it, i.e. when the requested gap is up to EPSILON narrower than the layer height under the
// plate. Over the 0.2 mm layers the rest of these cases use, a gap that close to the layer height cannot
// reach the generator at all: Print::apply only copies the options whose values differ, and
// ConfigOptionFloat compares them with is_approx(), a 1e-4 mm tolerance (Config.hpp / libslic3r.h), so a
// 0.20005 arrives as the config's default 0.2 and the contact sits on the layer top. A flat 0.1 mm section
// under the plate makes the window reachable: the layer under it is 0.1 mm high, and 0.10005 differs from
// the 0.2 mm default by far more than that tolerance, so it survives the apply. The section is flat from
// z = 12 up (the profile ramps between consecutive control points), so the stack under the plate is a clean
// 0.1 mm grid instead of the graded one a transition near the plate would leave. The profile has to end at
// the object's top: PrintObject::update_layer_height_profile() throws away one that does not, and the slice
// then falls back to a uniform 0.2 mm stack - hence 27.0, the top of the 24 mm plate. That extra 70 mm plate
// also keeps a support tree running through every grid layer under the 16 mm plate, including the grid top
// one layer above the contact - the layer the exact contact would be merged into - so the merge this case is
// about really happens.
TEST_CASE("An exact top contact is not lifted onto the object layer above it by the EPSILON layer grouping",
          "[TreeSupportOrganicGap][TreeSupportOrganicGapExact]")
{
    // 0.1 mm from z = 12 upwards: the 16 mm plate's underside is the bottom of a 0.1 mm layer.
    const std::vector<double> profile { 0., 0.2, 12.0, 0.1, 14.0, 0.1, 27.0, 0.1 };
    constexpr double          gap     = 0.10005;
    const TriangleMesh        mesh    = two_tier_mesh_with_support_above();

    Slic3r::Print print;
    slice_with_layer_height_profile(print, profile, gap, true, &mesh);
    const PrintObject &po = *print.objects().front();
    REQUIRE_THAT(po.config().support_top_z_distance.value, Catch::Matchers::WithinAbs(gap, 0.));

    const double layer_bottom = plate_underside_z(po);
    // The grid is the variable profile's, so the plate's underside need not land exactly on a grid
    // boundary; the layer that carries it starts within a tenth of a millimetre of the mesh face, and that
    // bottom - not the face - is the plane the gap is measured from.
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(16.0, 0.01));
    const double target = layer_bottom - gap;

    // The case under test: the exact Z is inside the layer above the contact layer, but only just - less
    // than EPSILON below its top, which is exactly the distance generate_support_layers() averages away.
    const Layer *contact_layer = top_contact_layer(po, layer_bottom, gap);
    REQUIRE(contact_layer != nullptr);
    const Layer *next_layer = layer_above(po, *contact_layer);
    REQUIRE(next_layer != nullptr);
    INFO("gap " << gap << " target " << target << " contact layer top " << contact_layer->print_z
                << " next layer top " << next_layer->print_z);
    // The remainder is printable on this profile, so the old code does add the thin layer: the refusal
    // below is the grouping rule's, not the minimum layer height's.
    REQUIRE(target > contact_layer->print_z + po.slicing_parameters().min_layer_height);
    REQUIRE(next_layer->print_z - target > 0.);
    REQUIRE(next_layer->print_z - target <= EPSILON);

    // No support layer may sit inside that window. Every support layer is either an object layer at that
    // layer's height, or an exact contact that stands at least EPSILON below the next object layer top.
    for (const SupportLayer *layer : po.support_layers()) {
        INFO("support layer print_z " << layer->print_z << " height " << layer->height
                                      << " bottom " << layer->bottom_z());
        if (const Layer *object_layer = object_layer_at(po, layer->print_z)) {
            CHECK_THAT(layer->height, Catch::Matchers::WithinAbs(object_layer->height, 1e-6));
            continue;
        }
        const Layer *above = object_layer_above(po, layer->print_z);
        REQUIRE(above != nullptr);
        CHECK(above->print_z - layer->print_z >= EPSILON);
    }

    // The merge partner is really there and really prints: the grid layer at the next top is still printed
    // at its own top instead of being pulled down to the average with the exact contact.
    const SupportLayer *next_layer_support = support_layer_at(po, next_layer->print_z);
    REQUIRE(next_layer_support != nullptr);
    REQUIRE(next_layer_support->has_extrusions());

    // The exact layer was refused, so the contact stays on the whole layer below: the air gap under the
    // plate is one 0.1 mm layer wider than requested instead of a sub-micron lift that narrows it.
    const SupportLayer *contact_support = support_layer_at(po, contact_layer->print_z);
    REQUIRE(contact_support != nullptr);
    CHECK(contact_support->has_extrusions());
    CHECK(layer_bottom - contact_support->print_z >= gap - 1e-9);
}

// A raft moves the object's whole stack up, and with it the bottom of the layer that carries the overhang;
// the gap is measured from that bottom and still ends exactly. The tree starts on the raft contact layer,
// not on the bed and not above it.
TEST_CASE("An organic top gap is exact above a raft and the tree starts on the raft contact", "[TreeSupportOrganicGapExact]")
{
    constexpr double   gap  = 0.1;
    const TriangleMesh mesh = two_tier_mesh();

    Slic3r::Print print;
    slice_with_tree_support(mesh, print, "organic", 30, 0, 2, {
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();
    const double       face = plate_underside_z(po);
    INFO("raft top " << po.slicing_parameters().raft_contact_top_z << " face " << face);
    REQUIRE(face > 16.0);

    std::vector<const SupportLayer *> printed_layers;
    for (const SupportLayer *layer : po.support_layers())
        if (layer->has_extrusions())
            printed_layers.emplace_back(layer);
    REQUIRE(printed_layers.size() > 3);
    std::sort(printed_layers.begin(), printed_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    const SupportLayer &contact = *printed_layers.back();
    INFO("contact print_z " << contact.print_z);
    CHECK_THAT(face - contact.print_z, Catch::Matchers::WithinAbs(gap, 1e-6));
    CHECK_THAT(contact.height, Catch::Matchers::WithinAbs(contact.print_z - contact.bottom_z(), 1e-6));
    check_supported_from_below(contact, *printed_layers[printed_layers.size() - 2]);

    // The raft contact layer is the floor of the tree: the first layer above it starts exactly on its top.
    const double raft_top = po.slicing_parameters().raft_contact_top_z;
    const auto   tree_first = std::find_if(printed_layers.begin(), printed_layers.end(),
        [raft_top](const SupportLayer *layer) { return layer->print_z > raft_top + 1e-6; });
    REQUIRE(tree_first != printed_layers.end());
    INFO("first tree layer bottom " << (*tree_first)->bottom_z() << " raft top " << raft_top);
    CHECK_THAT((*tree_first)->bottom_z(), Catch::Matchers::WithinAbs(raft_top, 1e-6));
}

// The pipeline state F1 is about: a thin exact contact layer can end inside the slab of the support layer
// above it (the belt tilt gives every layer its own overhang, so support stacks over support). That list is
// what the mitigation now walks: with the old all-or-nothing guard the toolpath stage crashed on it.
// In this fixture the contact area and the material of that layer do not intersect in XY - the layer above a
// contact stands next to the object, not over it - so a correct modulation leaves every run at the layer's
// full thickness. Inventing a thinner run here would be a wrong material thickness, not a fix.
TEST_CASE("An exact contact layer inside another support layer's slab does not thin material that does not overlap",
          "[TreeSupportOrganicGap][belt]")
{
    const TriangleMesh mesh = two_tier_mesh();
    Slic3r::Print     print;
    slice_belt_two_tier(print, mesh, true, 0.25);
    const PrintObject &po = *print.objects().front();

    size_t interleaved_layers = 0, paths_checked = 0, reduced_total = 0;
    for (const SupportLayer *layer : po.support_layers()) {
        const bool interleaved = std::any_of(po.support_layers().begin(), po.support_layers().end(),
            [layer](const SupportLayer *other) {
                return other->print_z > layer->bottom_z() + 1e-6 && other->print_z < layer->print_z - 1e-6;
            });
        if (! interleaved)
            continue;
        const OverlapThinning thinning = overlap_thinning(*layer);
        INFO("interleaved support layer print_z " << layer->print_z << " height " << layer->height
                                                  << " bottom " << layer->bottom_z()
                                                  << " reduced " << thinning.reduced.size()
                                                  << " full " << thinning.full.size());
        ++ interleaved_layers;
        reduced_total += thinning.reduced.size();
        for (const ModulatedPathSample &path : thinning.full) {
            INFO("path height " << path.height << " width " << path.width << " mm3_per_mm " << path.mm3_per_mm);
            CHECK_THAT(path.height, Catch::Matchers::WithinAbs(layer->height, 1e-6));
            CHECK(path.width > 0.f);
            CHECK(path.mm3_per_mm > 0.);
            ++ paths_checked;
        }
    }
    INFO("interleaved layers " << interleaved_layers << ", checked paths " << paths_checked
                               << ", reduced runs " << reduced_total);
    // The Z-interleaving exists in a real print ...
    REQUIRE(interleaved_layers > 0);
    REQUIRE(paths_checked > 0);
    // ... and it is a Z-only overlap here: no material may be thinned where nothing shares the slab in XY.
    CHECK(reduced_total == 0);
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

// The top-local report goes through tree_supports_show_warning(), which prints a stable "Warning: <message>"
// line to stdout so a test can assert on it through ScopedStdoutCapture instead of parsing the Boost log.
// The prefix keeps the record out of the diagnostic count, which only counts tree_supports_show_error()'s
// "Error: " records: a warning is not an error and must not look like one to the test harness.
TEST_CASE("The top-local warning channel is visible to tests and separate from the error count",
          "[TreeSupport]")
{
    std::string text;
    {
        ScopedStdoutCapture capture;
        Slic3r::TreeSupport3D::tree_supports_show_warning("probe");
        text = capture.finish();
    }
    REQUIRE(! text.empty());
    CHECK(warning_count(text) == 1);
    CHECK(diagnostic_count(text) == 0);
    CHECK(text.find("Warning: probe") != std::string::npos);
}

// -----------------------------------------------------------------------------------------------------
// The support layers that finish an air gap print between two object layers, so their material shares a Z
// band with object material that no G layer owns. These cases drive the conservative checks that decide
// whether such a layer may be printed at all: the physical slab (never the nominal bottom), the raw
// outlines of every object layer in the band with the xy clearance the query applies, the coverage by the
// layer the stack stands on, and the support material already printed in the same band.
// -----------------------------------------------------------------------------------------------------
namespace {

Slic3r::TreeSupport3D::TreeSupportLayerGrid slab_test_grid(const std::vector<double> &heights,
                                                          const size_t raft = 0)
{
    Slic3r::TreeSupport3D::TreeSupportLayerGrid grid;
    double z = 0.;
    for (size_t i = 0; i < heights.size(); ++ i) {
        Slic3r::TreeSupport3D::TreeSupportLayerGrid::Entry entry;
        entry.bottom_z      = z;
        entry.print_z       = z + heights[i];
        entry.obj_bottom_z  = z;
        entry.height        = heights[i];
        entry.obj_layer_idx = i < raft ? -1 : Slic3r::TreeSupport3D::LayerIndex(i - raft);
        grid.entries.emplace_back(entry);
        z = entry.print_z;
    }
    grid.raft_layers = raft;
    return grid;
}

Polygons slab_rect(const double x0, const double y0, const double x1, const double y1)
{
    return Polygons{ Polygon{ { Point::new_scale(x0, y0), Point::new_scale(x1, y0),
                               Point::new_scale(x1, y1), Point::new_scale(x0, y1) } } };
}

} // namespace

TEST_CASE("A material slab is resolved from the grid's physical Z range, never from the nominal bottom",
          "[TreeSupportOrganicSlab]")
{
    using namespace Slic3r::TreeSupport3D;

    // Twelve 0.2 mm layers: entry 6 is [1.2, 1.4], the owning layer starts at 1.6.
    const TreeSupportLayerGrid grid = slab_test_grid(std::vector<double>(12, 0.2));

    // A 0.12 mm gap ends at 1.48, so the stack sits inside the slab of entry 7 ([1.4, 1.6]).
    const OrganicTopLocalPlan plan = plan_top_local_layers(grid, 6, 1.48, 0.08, 0.2);
    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 1);
    const OrganicSupportMaterialSlab slab = resolve_material_slab(grid,
        OrganicSlabRequest{ 6, plan.layers.front().bottom_z, plan.layers.front().print_z,
                            plan.layers.front().height, 0.12, 0.08 });
    REQUIRE(slab.complete());
    CHECK_THAT(slab.physical_bottom, Catch::Matchers::WithinAbs(1.4, 1e-9));
    CHECK_THAT(slab.top, Catch::Matchers::WithinAbs(1.48, 1e-9));
    CHECK_THAT(slab.owning_bottom, Catch::Matchers::WithinAbs(1.6, 1e-9));
    CHECK(slab.first_object_layer == 7);
    // Only the layer the stack physically sits inside, not the owning layer at 1.6.
    CHECK(slab.last_object_layer == 7);
    CHECK(slab.owning_layer == 8);

    // A 0.5 mm gap leaves 0.1 mm at entry 4 and reaches 1.1, three entries below the owning layer. The band
    // has to be all three: the old `[c+1, idx_floor(print_z)]` range would be empty here.
    const OrganicTopLocalPlan wide = plan_top_local_layers(grid, 4, 1.1, 0.08, 0.2);
    REQUIRE(wide.result == TopLocalOutputLayerResult::Added);
    const OrganicSupportMaterialSlab wide_slab = resolve_material_slab(grid,
        OrganicSlabRequest{ 4, wide.layers.front().bottom_z, wide.layers.front().print_z,
                            wide.layers.front().height, 0.5, 0.08 });
    REQUIRE(wide_slab.complete());
    CHECK(wide_slab.first_object_layer == 5);
    CHECK(wide_slab.last_object_layer == 7);
    CHECK(wide_slab.owning_layer == 8);

    // Lowering the nominal bottom does not move the physical bottom: [1.37, 1.48] is 0.08 nominally but
    // only 0.08 of it is new material above the source layer's top... while [1.37, 1.45] is 0.08 nominally
    // and 0.05 physically. Both are refused.
    const OrganicSupportMaterialSlab below_top = resolve_material_slab(grid,
        OrganicSlabRequest{ 6, 1.37, 1.48, 0.08, 0.12, 0.08 });
    CHECK(! below_top.complete());
    CHECK(below_top.refusal == OrganicSlabRefusal::BottomBelowSourceTop);

    const OrganicSupportMaterialSlab below_slab = resolve_material_slab(grid,
        OrganicSlabRequest{ 6, 1.19, 1.48, 0.08, 0.12, 0.08 });
    CHECK(! below_slab.complete());
    CHECK(below_slab.refusal == OrganicSlabRefusal::BottomBelowSourceSlab);

    // A physical height under the profile minimum is refused even when the plan's nominal height is legal.
    const OrganicSupportMaterialSlab thin = resolve_material_slab(grid,
        OrganicSlabRequest{ 6, 1.4, 1.45, 0.05, 0.05, 0.08 });
    CHECK(! thin.complete());
    CHECK(thin.refusal == OrganicSlabRefusal::PhysicalBelowMin);

    // Outside the grid, on a raft layer, with an empty grid or with a non-finite boundary: refused rather
    // than resolved into a range nobody can query.
    CHECK(resolve_material_slab(grid, OrganicSlabRequest{ 11, 2.2, 2.3, 0.1, 0.1, 0.08 }).refusal ==
          OrganicSlabRefusal::OutsideGrid);
    CHECK(resolve_material_slab(grid, OrganicSlabRequest{ 12, 2.4, 2.5, 0.1, 0.1, 0.08 }).refusal ==
          OrganicSlabRefusal::OutsideGrid);
    const TreeSupportLayerGrid raft_grid = slab_test_grid(std::vector<double>(12, 0.2), 2);
    CHECK(resolve_material_slab(raft_grid, OrganicSlabRequest{ 1, 0.1, 0.2, 0.1, 0.1, 0.08 }).refusal ==
          OrganicSlabRefusal::NotAnObjectLayer);
    CHECK(resolve_material_slab(TreeSupportLayerGrid{}, OrganicSlabRequest{ 6, 1.4, 1.48, 0.08, 0.12, 0.08 })
              .refusal == OrganicSlabRefusal::EmptyGrid);
    CHECK(resolve_material_slab(grid, OrganicSlabRequest{ 6, 1.4, std::numeric_limits<double>::quiet_NaN(),
                                                         0.08, 0.12, 0.08 })
              .refusal == OrganicSlabRefusal::NonFinite);
    // A top at or below the source layer's top has no material to print as a layer of its own.
    CHECK(resolve_material_slab(grid, OrganicSlabRequest{ 6, 1.4, 1.4, 0.08, 0.12, 0.08 }).refusal ==
          OrganicSlabRefusal::EmptySlab);
}

TEST_CASE("The slab collision offsets the raw outlines of the whole band by the clearance it is given",
          "[TreeSupportOrganicSlab]")
{
    using namespace Slic3r::TreeSupport3D;

    const coord_t  xy       = scaled<coord_t>(1.);
    const Polygons material = slab_rect(5.5, 0.5, 8.5, 4.5);

    std::vector<Polygons> outlines(12);
    outlines[7] = slab_rect(0., 0., 5., 5.);
    const OrganicSlabOutlines raw{ &outlines, nullptr, nullptr };

    // The material sits in the middle of the band with a 0.5 mm gap to the object: inside the 1 mm
    // clearance the query is given, which is what it has to apply. The graded 0.5 x xy above-clearance of
    // getCollision() would leave it untouched.
    const std::optional<Polygons> collision = collision_for_material_slab(raw, 7, 7, 0, xy);
    REQUIRE(collision.has_value());
    CHECK(! intersection(*collision, material).empty());
    // The offset really reaches x = 6 (the 1 mm clearance it is given), and not further.
    CHECK(! intersection(*collision, slab_rect(5.9, 0.5, 5.99, 4.5)).empty());
    CHECK(intersection(*collision, slab_rect(6.01, 0.5, 8.5, 4.5)).empty());

    // An empty band over empty outlines is an answer - proven clear - not a missing one.
    const std::optional<Polygons> clear = collision_for_material_slab(raw, 8, 8, 0, xy);
    REQUIRE(clear.has_value());
    CHECK(clear->empty());
    // Every layer of the band counts: the material of entry 7 is in the answer of the band [7, 9].
    const std::optional<Polygons> band = collision_for_material_slab(raw, 6, 9, 0, xy);
    REQUIRE(band.has_value());
    CHECK(! intersection(*band, material).empty());

    // A band that cannot be answered returns nullopt, never an empty polygon set: a caller reads an empty
    // set as "clear", so the two must not be confused.
    CHECK(! collision_for_material_slab(raw, 7, 12, 0, xy).has_value());
    CHECK(! collision_for_material_slab(raw, 20, 24, 0, xy).has_value());
    CHECK(! collision_for_material_slab(raw, 9, 7, 0, xy).has_value());
    CHECK(! collision_for_material_slab(OrganicSlabOutlines{}, 7, 7, 0, xy).has_value());
    std::vector<Polygons> empty_outlines;
    CHECK(! collision_for_material_slab(OrganicSlabOutlines{ &empty_outlines, nullptr, nullptr }, 0, 0, 0, xy)
               .has_value());

    // The machine border is part of the forbidden area, like calculateCollision() treats it.
    std::vector<Polygons> clear_layers(12);
    const Polygons        border = slab_rect(0., 0., 4.8, 4.8);
    const std::optional<Polygons> bordered = collision_for_material_slab(
        OrganicSlabOutlines{ &clear_layers, &border, nullptr }, 8, 8, 0, xy);
    REQUIRE(bordered.has_value());
    CHECK(! intersection(*bordered, slab_rect(5.0, 0.5, 6.0, 4.5)).empty());
    // Support blockers are forbidden as they are, offset by the radius only.
    std::vector<Polygons> blockers(12);
    blockers[8] = slab_rect(5.5, 0.5, 8.5, 4.5);
    const std::optional<Polygons> blocked = collision_for_material_slab(
        OrganicSlabOutlines{ &clear_layers, nullptr, &blockers }, 8, 8, 0, xy);
    REQUIRE(blocked.has_value());
    CHECK(! intersection(*blocked, material).empty());
    // ... while the same band without the blocker is clear.
    CHECK(collision_for_material_slab(OrganicSlabOutlines{ &clear_layers, nullptr, nullptr }, 8, 8, 0, xy)
              ->empty());
}

// The downstream merge of an output layer compares only print_z, height and the source slab; this
// installer refuses to merge on that alone. Two plans whose layers share a print_z and thickness but not
// their whole mapping - source slab, material layer or P order - must be refused, because one unioned
// layer would carry two G-to-material traces and the downstream grouping would keep only one.
TEST_CASE("Two stacks that share print_z and thickness but not their mapping are refused",
          "[TreeSupportOrganicSlab]")
{
    using namespace Slic3r::TreeSupport3D;

    const Polygons area_a = slab_rect(0., 0., 10., 10.);
    const Polygons area_b = slab_rect(5., 0., 15., 10.);
    REQUIRE(! intersection(area_a, area_b).empty());

    // A one-layer plan covering [1.0, 1.1] of source slab 2. Every mapping field is filled so the plan
    // passes the self-consistency checks add_top_local_output_layers() makes.
    const auto one_layer_plan = [](const LayerIndex material_layer) {
        OrganicTopLocalPlan plan;
        plan.result    = TopLocalOutputLayerResult::Added;
        plan.placement = OrganicTopLocalPlacement::FinishGap;
        OrganicSupportOutputLayer layer;
        layer.bottom_z = 1.0;
        layer.height   = 0.1;
        layer.print_z  = 1.1;
        layer.mapping.source_layer_below = 2;
        layer.mapping.source_layer_above = 3;
        layer.mapping.object_layer_below = 2;
        layer.mapping.object_layer_above = 3;
        layer.mapping.source_bottom_z    = 1.0;
        layer.mapping.source_next_top_z  = 1.2;
        layer.mapping.material_layer     = material_layer;
        layer.mapping.plan_index         = 0;
        layer.mapping.plan_size          = 1;
        plan.layers.emplace_back(layer);
        return plan;
    };
    // A two-layer plan whose first layer prints at the same Z and thickness as the one-layer plan above,
    // but is the first of two.
    OrganicTopLocalPlan two_layer_plan = one_layer_plan(2);
    two_layer_plan.layers[0].mapping.plan_size = 2;
    OrganicSupportOutputLayer second = two_layer_plan.layers[0];
    second.bottom_z = 1.1;
    second.print_z  = 1.2;
    second.mapping.plan_index        = 1;
    second.mapping.source_next_top_z = 1.4;
    two_layer_plan.layers.emplace_back(second);

    SECTION("A plan whose layer is the first of two is refused rather than merged") {
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, one_layer_plan(2), { area_a, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 1);

        REQUIRE(add_top_local_output_layers(layers, two_layer_plan, { area_b, 2 }) ==
                TopLocalOutputLayerResult::Conflicted);
        // Atomic: nothing of the conflicting plan is installed and the installed layer is untouched.
        REQUIRE(layers.size() == 1);
        CHECK(layers.find(1.2) == layers.end());
        const OrganicSupportOutputLayer &untouched = layers.at(1.1);
        CHECK(area(diff(untouched.polygons, area_a)) < 1e-6);
        CHECK(area(diff(area_a, untouched.polygons)) < 1e-6);
        CHECK(untouched.mapping.plan_size == 1);
    }

    SECTION("A plan whose material layer differs is refused rather than merged") {
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, one_layer_plan(2), { area_a, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 1);

        REQUIRE(add_top_local_output_layers(layers, one_layer_plan(3), { area_b, 2 }) ==
                TopLocalOutputLayerResult::Conflicted);
        REQUIRE(layers.size() == 1);
        const OrganicSupportOutputLayer &untouched = layers.at(1.1);
        CHECK(area(diff(untouched.polygons, area_a)) < 1e-6);
        CHECK(untouched.mapping.material_layer == 2);
    }

    SECTION("Two plans that agree on the whole mapping merge their polygons") {
        std::map<double, OrganicSupportOutputLayer> layers;
        REQUIRE(add_top_local_output_layers(layers, one_layer_plan(2), { area_a, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(add_top_local_output_layers(layers, one_layer_plan(2), { area_b, 2 }) ==
                TopLocalOutputLayerResult::Added);
        REQUIRE(layers.size() == 1);
        const Polygons  expected = union_(area_a, area_b);
        const Polygons &merged   = layers.at(1.1).polygons;
        INFO("merged area " << area(merged) << " expected " << area(expected));
        CHECK_THAT(area(merged), Catch::Matchers::WithinAbs(area(expected), 1e-6));
        CHECK(area(diff(merged, expected)) < 1e-6);
        CHECK(area(diff(expected, merged)) < 1e-6);
        CHECK(layers.at(1.1).mapping.plan_size == 1);
    }
}

TEST_CASE("A stack is only installed when its Z band is proven clear and its material is covered",
          "[TreeSupportOrganicSlab]")
{
    using namespace Slic3r::TreeSupport3D;

    const TreeSupportLayerGrid grid = slab_test_grid(std::vector<double>(12, 0.2));
    const OrganicTopLocalPlan  plan = plan_top_local_layers(grid, 6, 1.48, 0.08, 0.2);
    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    const OrganicSupportMaterialSlab slab = resolve_material_slab(grid,
        OrganicSlabRequest{ 6, plan.layers.front().bottom_z, plan.layers.front().print_z,
                            plan.layers.front().height, 0.12, 0.08 });
    REQUIRE(slab.complete());

    const Polygons source = slab_rect(0., 0., 5., 5.);

    SECTION("A material that the whole band leaves free installs unchanged") {
        std::map<double, OrganicSupportOutputLayer> layers;
        const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
            { source, 6 }, source, slab, Polygons{}, Polygons{});
        CHECK(result.install == TopLocalOutputLayerResult::Added);
        CHECK(result.verdict == OrganicSlabVerdict::Safe);
        CHECK(result.removed_fraction == 0.);
        REQUIRE(layers.size() == 1);
        CHECK(layers.begin()->second.polygons.size() == source.size());
        CHECK(area(diff(layers.begin()->second.polygons, source)) == 0.);
    }

    SECTION("Material the band cannot be proven free of is clipped, and the coverage survives") {
        std::map<double, OrganicSupportOutputLayer> layers;
        const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
            { source, 6 }, source, slab, slab_rect(0., 0., 2.5, 5.), Polygons{});
        CHECK(result.install == TopLocalOutputLayerResult::Added);
        CHECK(result.verdict == OrganicSlabVerdict::Safe);
        CHECK_THAT(result.removed_fraction, Catch::Matchers::WithinAbs(0.5, 1e-6));
        REQUIRE(layers.size() == 1);
        CHECK(diff(layers.begin()->second.polygons, source).empty());
        CHECK_THAT(area(layers.begin()->second.polygons) / area(source),
                   Catch::Matchers::WithinAbs(0.5, 1e-6));
    }

    SECTION("Every unprovable or blocked stack is refused as a whole") {
        // The band could not be queried: no answer is not a clearance.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { source, 6 }, source, slab, std::nullopt, Polygons{});
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::Unprovable);
            CHECK(layers.empty());
        }
        // The whole material lies in the object's material.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { source, 6 }, source, slab, source, Polygons{});
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::ObjectCollision);
            CHECK(layers.empty());
        }
        // Other support material prints in the same band: the downstream thinning only covers top contacts.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { source, 6 }, source, slab, Polygons{}, source);
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::SupportOverlap);
            CHECK(layers.empty());
        }
        // A material that overhangs the layer it stands on prints into air.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { slab_rect(0., 0., 6., 5.), 6 }, source, slab, Polygons{}, Polygons{});
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::NotCoveredBySource);
            CHECK(layers.empty());
        }
        // A slab that belongs to another source layer says nothing about this stack.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            OrganicSupportMaterialSlab other = slab;
            other.source_layer_below = 5;
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { source, 6 }, source, other, Polygons{}, Polygons{});
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::Unprovable);
            CHECK(layers.empty());
        }
        // An incomplete slab - the plan lowered its nominal bottom into the source layer's material -
        // refuses even when the material and the collision area would be fine.
        {
            std::map<double, OrganicSupportOutputLayer> layers;
            const OrganicSupportMaterialSlab below = resolve_material_slab(grid,
                OrganicSlabRequest{ 6, 1.37, 1.48, 0.08, 0.12, 0.08 });
            REQUIRE(! below.complete());
            const OrganicSlabInstallResult result = check_and_install_top_local_stack(layers, plan,
                { source, 6 }, source, below, Polygons{}, Polygons{});
            CHECK(result.install == TopLocalOutputLayerResult::Refused);
            CHECK(result.verdict == OrganicSlabVerdict::Unprovable);
            CHECK(layers.empty());
        }
    }
}

TEST_CASE("Support layers that finish a thick layer's gap keep the minimum xy clearance from the object",
          "[TreeSupportOrganicSlab]")
{
    // The same fixture as the two-layer exact gap test: 0.3 mm object layers, a 0.1 mm gap and a 0.15 mm
    // support maximum, so two 0.1 mm output layers finish the gap.
    constexpr double layer_height = 0.3;
    constexpr double gap          = 0.1;

    Slic3r::Print print;
    slice_with_tree_support(two_tier_mesh(15.6f), print, "organic", 30, 0, 0, {
        { "layer_height",                 layer_height },
        { "initial_layer_print_height",   layer_height },
        { "max_layer_height",             0.15 },
        { "min_layer_height",             0.08 },
        { "support_top_z_distance",       gap },
        { "support_interface_top_layers", 2 },
    });
    const PrintObject &po = *print.objects().front();
    const double layer_bottom = plate_underside_z(po);
    REQUIRE_THAT(layer_bottom, Catch::Matchers::WithinAbs(15.6, 1e-6));
    const double grid_top = std::floor((layer_bottom - gap) / layer_height) * layer_height;

    // The minimum (overhang) xy clearance: the same value every organic getCollision(..., min_xy_dist=true)
    // offsets raw outlines by, and therefore the value the output layer is held to. It is deliberately not
    // the configured support_object_xy_distance.
    const TreeSupport3D::TreeSupportSettings settings{
        TreeSupport3D::TreeSupportMeshGroupSettings(po), po.slicing_parameters() };
    INFO("xy_distance " << unscale<double>(settings.xy_distance)
                        << " xy_min_distance " << unscale<double>(settings.xy_min_distance));
    const coord_t clearance = settings.xy_min_distance;
    REQUIRE(clearance > 0);

    // The object layer the output stack sits inside: the one whose slab starts at the contact layer's top.
    const Layer *band_layer = nullptr;
    for (const Layer *layer : po.layers())
        if (std::abs(layer->print_z - (grid_top + layer_height)) < 1e-6)
            band_layer = layer;
    REQUIRE(band_layer != nullptr);
    const Polygons obstacle = offset(union_ex(to_polygons(band_layer->lslices)),
        // A little slack for the simplification of the raw outlines the generator queried.
        clearance - scaled<coord_t>(0.02), jtMiter, 1.2);

    std::vector<const SupportLayer *> output_layers;
    for (const SupportLayer *layer : po.support_layers()) {
        if (! layer->has_extrusions() || layer->print_z <= grid_top + 1e-6)
            continue;
        // Only the layers that finish the gap: they have no object layer at their own Z.
        if (object_layer_at(po, layer->print_z) != nullptr)
            continue;
        output_layers.emplace_back(layer);
    }
    std::sort(output_layers.begin(), output_layers.end(),
              [](const SupportLayer *a, const SupportLayer *b) { return a->print_z < b->print_z; });
    REQUIRE(output_layers.size() == 2);
    // The stack stands on the contact layer's top and is contiguous.
    CHECK_THAT(output_layers.front()->bottom_z(), Catch::Matchers::WithinAbs(grid_top, 1e-6));
    CHECK_THAT(output_layers.back()->bottom_z(), Catch::Matchers::WithinAbs(output_layers.front()->print_z, 1e-6));
    for (const SupportLayer *layer : output_layers) {
        const Polygons printed = support_covered_area(*layer);
        REQUIRE(! printed.empty());
        INFO("output layer print_z " << layer->print_z << " height " << layer->height);
        const double overlap = area(intersection(printed, obstacle));
        INFO("area inside the clearance " << overlap << " of " << area(printed));
        CHECK(overlap <= 1e-4 * area(printed));
    }
}

// The graded top-interface band on its own, without a slice: a band of source slabs is re-split into N
// output layers on the planner's Z arithmetic. The default rule (A2) is arithmetic from the bottom up
// with the step capped at kGradedStepCap, the internal boundaries floored to the micron and the top
// boundary the floored request itself. Every layer maps back to the band and to the source slabs its Z
// range overlaps; the grid is only read.
TEST_CASE("A graded top-interface band falls from its bottom layer to its top layer by the step cap",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // Entries 0..9 of a fixed 0.2 mm grid: entry 3 is [0.6, 0.8]. A band of three source slabs
    // (entries 1..3) stands on grid.z(0) = 0.2 and finishes a 0.12 mm gap under a 1.0 mm overhang
    // bottom: A = 0.2, T = 0.88, D = 0.68.
    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    const OrganicInterfaceBandPlan plan =
        plan_top_interface_band(grid, 3, 3, 3, 0.88, 0.08, 0.28, OrganicBandHeightMode::Graded);

    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    CHECK(plan.refusal == TopLocalRefusalReason::None);
    REQUIRE(plan.layers.size() == 3);
    CHECK(plan.contact_layer == 3);
    CHECK(plan.band_slabs == 3);
    CHECK(plan.out_layers == 3);
    CHECK_THAT(plan.band_bottom_z, WithinAbs(0.2, 1e-9));
    CHECK_THAT(plan.band_top_z, WithinAbs(0.88, 1e-9));
    CHECK_THAT(plan.step, WithinAbs(kGradedStepCap, 1e-12));

    // The A2 sequence of the 0.2 mm / gap 0.12 / N=3 case: 0.246666 / 0.226667 / 0.206667.
    const double expected_heights[3] = { 0.246666, 0.226667, 0.206667 };
    const double expected_tops[3]    = { 0.446666, 0.673333, 0.88 };
    double       height_sum = 0.;
    for (size_t i = 0; i < 3; ++ i) {
        const OrganicSupportOutputLayer &layer = plan.layers[i];
        INFO("layer " << i);
        CHECK_THAT(layer.height, WithinAbs(expected_heights[i], 2e-6));
        CHECK_THAT(layer.print_z, WithinAbs(expected_tops[i], i == 2 ? 1e-9 : 2e-6));
        CHECK_THAT(layer.bottom_z, WithinAbs(i == 0 ? 0.2 : expected_tops[i - 1], 2e-6));
        CHECK_THAT(layer.print_z - layer.bottom_z, WithinAbs(layer.height, 1e-9));
        // The single 0.08 mm layer of the old plan is gone: even the top layer is over 0.2 mm high.
        CHECK(std::abs(layer.height - 0.08) > 1e-3);
        height_sum += layer.height;
        // G and O: the band fence below and above, and the band fields on every layer.
        CHECK(layer.mapping.source_layer_below == 0);
        CHECK(layer.mapping.source_layer_above == 4);
        CHECK(layer.mapping.object_layer_below == 0);
        CHECK(layer.mapping.object_layer_above == 4);
        CHECK_THAT(layer.mapping.source_bottom_z, WithinAbs(0.2, 1e-9));
        CHECK_THAT(layer.mapping.source_next_top_z, WithinAbs(1.0, 1e-9));
        CHECK(layer.mapping.material_layer == -1);
        CHECK(layer.mapping.plan_index == i);
        CHECK(layer.mapping.band_index == i);
        CHECK(layer.mapping.plan_size == 3);
        CHECK(layer.mapping.band_size == 3);
        CHECK(layer.mapping.band_slabs == 3);
    }
    // Sum of the heights is the band depth exactly, and the top is the floored request.
    CHECK_THAT(height_sum, WithinAbs(plan.band_top_z - plan.band_bottom_z, 1e-9));
    CHECK_THAT(height_sum, WithinAbs(0.68, 1e-9));
    CHECK_THAT(plan.layers.back().print_z, WithinAbs(plan.band_top_z, 1e-12));
    CHECK_THAT(plan.layers.front().bottom_z, WithinAbs(plan.band_bottom_z, 1e-12));

    // Each layer names the source slabs its Z range overlaps: layer 0 straddles slabs 1 and 2, layer 1
    // straddles 2 and 3, the top layer lies inside slab 3.
    CHECK(plan.layers[0].mapping.material_first == 1);
    CHECK(plan.layers[0].mapping.material_last == 2);
    CHECK(plan.layers[1].mapping.material_first == 2);
    CHECK(plan.layers[1].mapping.material_last == 3);
    CHECK(plan.layers[2].mapping.material_first == 3);
    CHECK(plan.layers[2].mapping.material_last == 3);

    // The heights fall from the bottom up (A2) and stay within the profile's bounds.
    for (size_t i = 0; i < 3; ++ i) {
        INFO("layer " << i);
        CHECK(plan.layers[i].height >= 0.08 - 1e-9);
        CHECK(plan.layers[i].height <= 0.28 + 1e-9);
        if (i > 0)
            CHECK(plan.layers[i].height <= plan.layers[i - 1].height + kGradedGuard);
    }
    // The grid itself is untouched: 10 entries, same tops.
    REQUIRE(grid.size() == 10);
    CHECK_THAT(grid.z(3), WithinAbs(0.8, 1e-12));
}

// A1 (Saturate): the arithmetic rule with the widest step the bounds allow, instead of the cap. The
// guard keeps the bottom strictly under max_layer_height and the top strictly over min_layer_height.
TEST_CASE("A saturated top-interface band uses the widest step its height bounds allow",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    const OrganicInterfaceBandPlan plan =
        plan_top_interface_band(grid, 3, 3, 3, 0.88, 0.08, 0.28, OrganicBandHeightMode::Saturate);

    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 3);
    // Full range: 0.279999 / 0.226666 / 0.173335.
    const double expected[3] = { 0.279999, 0.226666, 0.173335 };
    for (size_t i = 0; i < 3; ++ i) {
        INFO("layer " << i);
        CHECK_THAT(plan.layers[i].height, WithinAbs(expected[i], 2e-6));
        // No tolerance in the bounds assertions: the guard already moved the ideal heights inside.
        CHECK(plan.layers[i].height < 0.28);
        CHECK(plan.layers[i].height > 0.08);
    }
    // Saturate is not capped: its step is the range limit, above kGradedStepCap.
    CHECK(plan.step > kGradedStepCap);
    double height_sum = 0.;
    for (const OrganicSupportOutputLayer &layer : plan.layers)
        height_sum += layer.height;
    CHECK_THAT(height_sum, WithinAbs(plan.band_top_z - plan.band_bottom_z, 1e-9));
}

// Degenerate case of the graded rule: the mean sits on a height bound, so the widest legal gradient is
// empty and the plan is the equal split.
TEST_CASE("A top-interface band degenerates to an equal split when its mean sits on a height bound",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // 0.1 mm grid: entry 7 is [0.7, 0.8]. Three source slabs (5..7) stand on 0.5 and end at 0.86, so
    // D = 0.36 = 3 * 0.12 on both a 0.12 maximum and a 0.12 minimum.
    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.1));
    REQUIRE(grid.size() == 10);
    CHECK_THAT(grid.z(7), WithinAbs(0.8, 1e-12));

    SECTION("D = N * max_height") {
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 0.86, 0.08, 0.12, OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 3);
        CHECK_THAT(plan.band_top_z - plan.band_bottom_z, WithinAbs(3. * 0.12, 1e-9));
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        for (const OrganicSupportOutputLayer &layer : plan.layers)
            CHECK_THAT(layer.height, WithinAbs(0.12, 1e-9));
    }
    SECTION("D = N * min_height") {
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 0.86, 0.12, 0.15, OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 3);
        CHECK_THAT(plan.band_top_z - plan.band_bottom_z, WithinAbs(3. * 0.12, 1e-9));
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        for (const OrganicSupportOutputLayer &layer : plan.layers)
            CHECK_THAT(layer.height, WithinAbs(0.12, 1e-9));
    }
}

// The feasibility domain is the same for every shape: a split exists exactly when N * min <= D <=
// N * max. Below the minimum the mean is already too thin; above the maximum it is too thick.
TEST_CASE("A top-interface band refuses a band that no split of its layers can fill",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // 0.1 mm grid, entries 5..7 are the band on 0.5, the requested top 0.89 leaves D = 0.39.
    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.1));
    REQUIRE_THAT(grid.z(7) - grid.z(4), WithinAbs(0.3, 1e-12));

    SECTION("a band thinner than N * min_layer_height is refused") {
        // 3 * 0.14 = 0.42 > 0.39: splitting only makes pieces thinner.
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 0.89, 0.14, 0.28, OrganicBandHeightMode::Graded);
        CHECK(3. * 0.14 > 0.39);
        CHECK(plan.result == TopLocalOutputLayerResult::Refused);
        CHECK(plan.refusal == TopLocalRefusalReason::BelowMinHeight);
        CHECK(plan.layers.empty());
    }
    SECTION("a band thicker than N * max_layer_height is refused") {
        // 3 * 0.12 = 0.36 < 0.39.
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 0.89, 0.08, 0.12, OrganicBandHeightMode::Graded);
        CHECK(3. * 0.12 < 0.39);
        CHECK(plan.result == TopLocalOutputLayerResult::Refused);
        CHECK(plan.refusal == TopLocalRefusalReason::InfeasibleSplit);
        CHECK(plan.layers.empty());
    }
}

// Micron flooring applies to the internal boundaries only: the equal split of 0.68 mm into three
// layers lands on 0.226666 / 0.226667 / 0.226667. The last layer is one micron taller than the first,
// which is why the monotonicity rule carries kGradedGuard instead of demanding a strict fall.
TEST_CASE("A top-interface band floors its internal boundaries to the micron and keeps the top exact",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    const OrganicInterfaceBandPlan plan =
        plan_top_interface_band(grid, 3, 3, 3, 0.88, 0.08, 0.28, OrganicBandHeightMode::Equal);

    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 3);
    CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
    const double expected[3] = { 0.226666, 0.226667, 0.226667 };
    for (size_t i = 0; i < 3; ++ i) {
        INFO("layer " << i);
        CHECK_THAT(plan.layers[i].height, WithinAbs(expected[i], 1e-9));
    }
    // Strict monotonicity does not hold, but the guard does: the rise is one micron.
    CHECK(plan.layers[1].height > plan.layers[0].height);
    CHECK(plan.layers[1].height - plan.layers[0].height <= kGradedGuard);
    CHECK(plan.layers[0].height >= plan.layers[1].height - kGradedGuard);
    // The two internal boundaries are floored; the top is the floored request itself, bit for bit.
    CHECK_THAT(plan.layers[0].print_z, WithinAbs(0.426666, 1e-9));
    CHECK_THAT(plan.layers[1].print_z, WithinAbs(0.653333, 1e-9));
    CHECK_THAT(plan.layers[2].print_z, WithinAbs(plan.band_top_z, 1e-12));
    double height_sum = 0.;
    for (const OrganicSupportOutputLayer &layer : plan.layers)
        height_sum += layer.height;
    CHECK_THAT(height_sum, WithinAbs(0.68, 1e-9));
}

// A boundary that lands on a grid layer top would be folded into the layer printed there by the
// downstream support layer grouping, moving the boundary and breaking the planned heights. The plan is
// refused and never nudged off the top.
TEST_CASE("A top-interface band refuses a boundary that lands on a grid layer top",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // A 0.2 mm grid whose seventh entry is only 0.1 mm thick and whose eighth is 0.3 mm: the band covers
    // entries 5..7 (1.0 .. 1.5) and a top at 1.6 leaves D = 0.6. An equal split puts the internal
    // boundaries at 1.2 and 1.4, both grid layer tops (entries 5 and 6).
    const TreeSupportLayerGrid grid = make_top_band_grid({ 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.1, 0.3 });
    REQUIRE(grid.size() == 9);
    CHECK_THAT(grid.z(4), WithinAbs(1.0, 1e-12));
    CHECK_THAT(grid.z(5), WithinAbs(1.2, 1e-12));
    CHECK_THAT(grid.z(7), WithinAbs(1.5, 1e-12));

    const OrganicInterfaceBandPlan refused =
        plan_top_interface_band(grid, 7, 3, 3, 1.6, 0.08, 0.28, OrganicBandHeightMode::Equal);
    CHECK(refused.result == TopLocalOutputLayerResult::Refused);
    CHECK(refused.refusal == TopLocalRefusalReason::BoundaryOnGridTop);
    CHECK(refused.layers.empty());

    // The same grid with a top at 1.65 puts the boundaries at 1.216666 and 1.433333, clear of every
    // grid top: accepted, so the refusal is about the boundary and not the grid shape.
    const OrganicInterfaceBandPlan plan =
        plan_top_interface_band(grid, 7, 3, 3, 1.65, 0.08, 0.28, OrganicBandHeightMode::Equal);
    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 3);
    for (const OrganicSupportOutputLayer &layer : plan.layers) {
        CHECK_THAT(layer.height, WithinAbs(0.65 / 3., kGradedGuard));
        CHECK(layer.height > 0.08);
        CHECK(layer.height < 0.28);
    }
}

// No maximum height means the whole band is split equally; the minimum is still enforced.
TEST_CASE("A top-interface band with no maximum height falls back to an equal split",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // Entries 5..7 of a 0.2 mm grid stand on 1.0; a top at 1.75 leaves D = 0.75, an equal 0.25 each.
    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    for (const double no_max : { 0., -1. }) {
        INFO("max_height " << no_max);
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.08, no_max, OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 3);
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        for (const OrganicSupportOutputLayer &layer : plan.layers)
            CHECK_THAT(layer.height, WithinAbs(0.25, 1e-9));
    }
    // No maximum does not switch the minimum off: 3 * 0.3 = 0.9 > 0.75.
    const OrganicInterfaceBandPlan too_thin =
        plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.3, 0., OrganicBandHeightMode::Graded);
    CHECK(too_thin.result == TopLocalOutputLayerResult::Refused);
    CHECK(too_thin.refusal == TopLocalRefusalReason::BelowMinHeight);
    CHECK(too_thin.layers.empty());
}

// A variable layer height grid: the band fences and grid tops come from the real grid, not from a
// nominal layer height, and the internal boundaries must still clear every unequal grid top.
TEST_CASE("A top-interface band plans a variable layer height grid on its own grid tops",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    // 0.20 / 0.24 alternating grid. Entry 7 is a 0.24 mm slab [1.52, 1.76]; the band covers entries
    // 5..7 and stands on grid.z(4) = 1.08. The next grid top is 1.96, so a 0.12 gap asks for 1.84.
    const TreeSupportLayerGrid grid = make_top_band_grid({ 0.2, 0.24, 0.2, 0.24, 0.2, 0.24, 0.2, 0.24, 0.2, 0.24 });
    REQUIRE(grid.size() == 10);
    REQUIRE_THAT(grid.h(7), WithinAbs(0.24, 1e-12));
    const OrganicInterfaceBandPlan plan =
        plan_top_interface_band(grid, 7, 3, 3, 1.84, 0.08, 0.28, OrganicBandHeightMode::Graded);

    REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 3);
    // The fences and the top come from the grid and the floored request.
    CHECK_THAT(plan.band_bottom_z, WithinAbs(grid.z(7 - 3), 1e-12));
    CHECK_THAT(plan.band_bottom_z, WithinAbs(1.08, 1e-9));
    CHECK_THAT(plan.band_top_z, WithinAbs(std::floor(1.84 * 1e6) / 1e6, 1e-12));
    CHECK_THAT(plan.band_top_z, WithinAbs(1.84, 1e-9));
    CHECK_THAT(plan.band_top_z - plan.band_bottom_z, WithinAbs(0.76, 1e-9));
    for (size_t i = 0; i < plan.layers.size(); ++ i) {
        const OrganicSupportOutputLayer &layer = plan.layers[i];
        INFO("layer " << i << " bottom " << layer.bottom_z << " top " << layer.print_z
                      << " height " << layer.height);
        CHECK(layer.height >= 0.08 - 1e-9);
        CHECK(layer.height <= 0.28 + 1e-9);
        if (i > 0)
            CHECK(layer.height <= plan.layers[i - 1].height + kGradedGuard);
        // No internal boundary lands within EPSILON of any grid top.
        if (i + 1 < plan.layers.size())
            for (size_t g = 0; g < grid.size(); ++ g)
                CHECK(std::abs(layer.print_z - grid.z(LayerIndex(g))) > EPSILON);
    }
    CHECK_THAT(plan.layers[0].height, WithinAbs(0.273333, 2e-6));
    CHECK_THAT(plan.layers[1].height, WithinAbs(0.253333, 2e-6));
    CHECK_THAT(plan.layers[2].height, WithinAbs(0.233334, 2e-6));
    CHECK(plan.step > 0.);
}

// The A2 column of the rule table (§2.2): 0.2 mm uniform grid with A = 1.0 (grid.z(4)), min 0.08,
// max 0.28, D = 0.2 * (N + 1) - gap, step cap kGradedStepCap. The table heights are exact-decimal
// values; the planner floors its internal boundaries to the micron, so a height may differ from the
// table by one micron - inside kGradedGuard and the 2e-6 comparison tolerance of the A2 sequence.
TEST_CASE("Every row of the graded top-interface band table lands on the documented heights",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    struct Row
    {
        double              gap;
        size_t              layers;
        std::vector<double> heights;
    };
    const std::vector<Row> rows = {
        { 0.12, 2, { 0.25, 0.23 } },
        { 0.12, 3, { 0.246666, 0.226667, 0.206667 } },
        { 0.12, 4, { 0.25, 0.23, 0.21, 0.19 } },
        { 0.12, 5, { 0.256, 0.236, 0.216, 0.196, 0.176 } },
        { 0.15, 2, { 0.235, 0.215 } },
        { 0.15, 3, { 0.236666, 0.216667, 0.196667 } },
        { 0.15, 4, { 0.2425, 0.222499, 0.202501, 0.1825 } },
        { 0.15, 5, { 0.25, 0.23, 0.21, 0.19, 0.17 } },
        { 0.10, 2, { 0.26, 0.24 } },
        { 0.10, 3, { 0.253333, 0.233333, 0.213334 } },
        { 0.10, 4, { 0.255, 0.235, 0.215, 0.195 } },
        { 0.10, 5, { 0.26, 0.24, 0.22, 0.20, 0.18 } },
        { 0.05, 2, { 0.279999, 0.270001 } },
        { 0.05, 3, { 0.27, 0.25, 0.23 } },
        { 0.05, 4, { 0.2675, 0.2475, 0.2275, 0.2075 } },
        { 0.05, 5, { 0.27, 0.25, 0.23, 0.21, 0.19 } },
    };

    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(12, 0.2));
    for (const Row &row : rows) {
        INFO("gap " << row.gap << " N " << row.layers);
        REQUIRE(row.heights.size() == row.layers);
        // A = grid.z(4) = 1.0 and the owning layer is the grid top above it, so contact_top_z is that
        // top minus the gap: the band depth D is 0.2 * (N + 1) - gap.
        const LayerIndex c = LayerIndex(4 + row.layers);
        const double contact_top_z = 1.0 + 0.2 * double(row.layers + 1) - row.gap;
        REQUIRE(contact_top_z + EPSILON < grid.z(c + 1));
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, c, row.layers, row.layers, contact_top_z, 0.08, 0.28,
                                    OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == row.layers);
        CHECK_THAT(plan.band_bottom_z, WithinAbs(1.0, 1e-9));
        CHECK_THAT(plan.band_top_z, WithinAbs(contact_top_z, 1e-6));
        double height_sum = 0.;
        for (size_t i = 0; i < row.layers; ++ i) {
            const OrganicSupportOutputLayer &layer = plan.layers[i];
            INFO("layer " << i << " height " << layer.height);
            CHECK_THAT(layer.height, WithinAbs(row.heights[i], 2e-6));
            // The guard keeps every height strictly inside the bounds.
            CHECK(layer.height > 0.08);
            CHECK(layer.height < 0.28);
            // Non-increasing within the guard, and contiguous.
            if (i > 0) {
                CHECK(layer.height <= plan.layers[i - 1].height + kGradedGuard);
                CHECK_THAT(layer.bottom_z, WithinAbs(plan.layers[i - 1].print_z, 1e-12));
            }
            height_sum += layer.height;
        }
        // The heights telescope to D and the top boundary is T itself.
        CHECK_THAT(height_sum, WithinAbs(plan.band_top_z - plan.band_bottom_z, 1e-9));
        CHECK_THAT(height_sum, WithinAbs(0.2 * double(row.layers + 1) - row.gap, 2e-6));
        CHECK_THAT(plan.layers.back().print_z, WithinAbs(plan.band_top_z, 1e-12));
        CHECK_THAT(plan.layers.front().bottom_z, WithinAbs(plan.band_bottom_z, 1e-12));
        // A2 is capped. The gap 0.05, N=2 row is the one range-limited case (mean too close to max).
        CHECK(plan.step > 0.);
        CHECK(plan.step <= kGradedStepCap + 1e-12);
    }
}

// The five degenerate cases of the graded rule all end on the same equal split (`step == 0`). They are
// the contract that keeps the graded sequence from inventing a gradient where none can be told apart
// from the micron floor or from a bound.
TEST_CASE("A top-interface band degenerates to an equal split in all five documented cases",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    SECTION("mode Equal") {
        const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.08, 0.28, OrganicBandHeightMode::Equal);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 3);
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        for (const OrganicSupportOutputLayer &layer : plan.layers)
            CHECK_THAT(layer.height, WithinAbs(0.25, 1e-9));
    }
    SECTION("N == 1") {
        // A maximum larger than the depth leaves the range free, so only the single layer (which has
        // no neighbour to differ from) degenerates the rule.
        const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 3, 1, 1.7, 0.08, 0.8, OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 1);
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        CHECK_THAT(plan.layers.front().height, WithinAbs(0.7, 1e-9));
        CHECK_THAT(plan.layers.front().bottom_z, WithinAbs(1.0, 1e-9));
        CHECK_THAT(plan.layers.front().print_z, WithinAbs(1.7, 1e-9));
    }
    SECTION("the mean sits on min_height or max_height") {
        // 0.1 mm grid, D = 0.36 with N = 3: the mean 0.12 is max (max = 0.12) or min (min = 0.12).
        const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.1));
        const double bounds[2][2] = { { 0.08, 0.12 }, { 0.12, 0.15 } };
        for (const auto &bound : bounds) {
            INFO("min " << bound[0] << " max " << bound[1]);
            const OrganicInterfaceBandPlan plan =
                plan_top_interface_band(grid, 7, 3, 3, 0.86, bound[0], bound[1], OrganicBandHeightMode::Graded);
            REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
            REQUIRE(plan.layers.size() == 3);
            CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
            for (const OrganicSupportOutputLayer &layer : plan.layers)
                CHECK_THAT(layer.height, WithinAbs(0.12, 1e-9));
        }
    }
    SECTION("max_height is not positive") {
        const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
        for (const double max_height : { 0., -0.1, 0.5 * EPSILON }) {
            INFO("max_height " << max_height);
            const OrganicInterfaceBandPlan plan =
                plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.08, max_height, OrganicBandHeightMode::Graded);
            REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
            REQUIRE(plan.layers.size() == 3);
            CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
            for (const OrganicSupportOutputLayer &layer : plan.layers)
                CHECK_THAT(layer.height, WithinAbs(0.25, 1e-9));
        }
    }
    SECTION("the gradient is finer than the guard") {
        // N = 2 with a mean 1.5 micron below max_height: s_max = 2 * 1.5e-6 - 2e-6 = 1e-6, which is
        // positive but below kGradedGuard, so the rule drops it and splits equally.
        const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
        const OrganicInterfaceBandPlan plan =
            plan_top_interface_band(grid, 7, 2, 2, 1.759997, 0.08, 0.28, OrganicBandHeightMode::Graded);
        REQUIRE(plan.result == TopLocalOutputLayerResult::Added);
        REQUIRE(plan.layers.size() == 2);
        const double mean = (plan.band_top_z - plan.band_bottom_z) / 2.;
        CHECK(0.28 - mean > 0.);
        CHECK(2. * (0.28 - mean) - kGradedGuard < kGradedGuard);
        CHECK_THAT(plan.step, WithinAbs(0., 1e-12));
        CHECK_THAT(plan.layers[0].height, WithinAbs(0.279998, 1e-9));
        CHECK_THAT(plan.layers[1].height, WithinAbs(0.279999, 1e-9));
    }
}

// A refused (or unneeded) band never installs half a stack: the planner emits no layer at all, and
// every refusal carries its own reason.
TEST_CASE("A refused top-interface band plan yields no layers", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r::TreeSupport3D;

    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    const auto check_refused = [](const OrganicInterfaceBandPlan &plan, const TopLocalRefusalReason reason) {
        CHECK(plan.result == TopLocalOutputLayerResult::Refused);
        CHECK(plan.refusal == reason);
        CHECK(plan.layers.empty());
    };

    SECTION("an index outside the grid") {
        check_refused(plan_top_interface_band(grid, -1, 2, 2, 0.9, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::OutsideGrid);
        // The topmost entry has no entry above it to bound the band top and name in the mapping.
        check_refused(plan_top_interface_band(grid, 9, 2, 2, 2.1, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::OutsideGrid);
        // The band would reach below the grid.
        check_refused(plan_top_interface_band(grid, 1, 2, 2, 0.5, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::OutsideGrid);
        // An empty band covers no source slab.
        check_refused(plan_top_interface_band(grid, 7, 0, 3, 1.75, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::OutsideGrid);
    }
    SECTION("a raft layer inside the band") {
        // The first two entries are raft layers; a band reaching the raft fence is refused.
        const TreeSupportLayerGrid raft_grid = make_top_band_grid(std::vector<double>(10, 0.2), 2);
        check_refused(plan_top_interface_band(raft_grid, 4, 3, 3, 1.0, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::NotAnObjectLayer);
    }
    SECTION("the requested top already ends on the contact layer or crosses the next grid top") {
        // Contact layer 3 spans [0.6, 0.8]; a top within EPSILON of 0.8 needs no band layer.
        const OrganicInterfaceBandPlan on_top =
            plan_top_interface_band(grid, 3, 3, 3, 0.8 + 0.5 * EPSILON, 0.08, 0.28, OrganicBandHeightMode::Graded);
        CHECK(on_top.result == TopLocalOutputLayerResult::None);
        CHECK(on_top.refusal == TopLocalRefusalReason::OnGridTop);
        CHECK(on_top.layers.empty());
        // A top at or within EPSILON of the next grid top 1.0 would be grouped there and lifted.
        check_refused(plan_top_interface_band(grid, 3, 3, 3, 1.0 - 0.5 * EPSILON, 0.08, 0.28,
                                               OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::CrossesNextGridTop);
        check_refused(plan_top_interface_band(grid, 3, 3, 3, 1.05, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::CrossesNextGridTop);
    }
    SECTION("a non-finite input") {
        const double nan  = std::numeric_limits<double>::quiet_NaN();
        const double inf  = std::numeric_limits<double>::infinity();
        check_refused(plan_top_interface_band(grid, 7, 3, 3, nan, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::NonFinite);
        check_refused(plan_top_interface_band(grid, 7, 3, 3, 1.75, inf, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::NonFinite);
        check_refused(plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.08, nan, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::NonFinite);
        // Unlike the single-layer planner, +infinity is not read as "no maximum": it is non-finite.
        check_refused(plan_top_interface_band(grid, 7, 3, 3, 1.75, 0.08, inf, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::NonFinite);
    }
    SECTION("no output layers requested") {
        check_refused(plan_top_interface_band(grid, 7, 3, 0, 1.75, 0.08, 0.28, OrganicBandHeightMode::Graded),
                      TopLocalRefusalReason::InfeasibleSplit);
    }
}

// End-to-end regression for the reported project shape: two_tier_mesh, a 0.2 mm object grid, a 0.12 mm
// top gap and three top interface layers. The graded band replaces the top three interface slabs (0.68 mm
// deep, from grid.z(contact_layer - 3) = 15.2 to the floored request 15.88) and prints three falling layers
// 0.246666 / 0.226667 / 0.206667 mm. The old single-layer plan's 0.08 mm layer does not exist any more, the
// object layers are untouched (compared with the same slice at independent_support_layer_height 0) and a
// clean band install prints no band warning.
TEST_CASE("A graded top-interface band finishes the reported gap in three falling layers without a thin layer",
          "[TreeSupportOrganicBand]")
{
    const TriangleMesh mesh = two_tier_mesh();

    Slic3r::Print band_print;
    std::string    band_text;
    {
        ScopedStdoutCapture capture;
        slice_with_tree_support(mesh, band_print, "organic", 30, 0, 0, {
            { "support_top_z_distance",       0.12 },
            { "support_interface_top_layers", 3 },
        });
        band_text = capture.finish();
    }
    // The same profile with the independent-layer switch off: no band, every support layer on the grid.
    Slic3r::Print reference;
    slice_with_tree_support(mesh, reference, "organic", 30, 0, 0, {
        { "support_top_z_distance",            0.12 },
        { "support_interface_top_layers",      3 },
        { "independent_support_layer_height",  0 },
    });

    INFO("band diagnostics: " << band_text);
    CHECK(band_text.find("graded top-interface band") == std::string::npos);

    const PrintObject &po     = *band_print.objects().front();
    const PrintObject &ref_po = *reference.objects().front();
    REQUIRE(po.layer_count() == ref_po.layer_count());
    REQUIRE(po.layer_count() == 95);
    for (size_t i = 0; i < po.layer_count(); ++ i) {
        const Layer &layer = *po.get_layer(i);
        const Layer &plain = *ref_po.get_layer(i);
        INFO("object layer " << i << " print_z " << layer.print_z << " height " << layer.height);
        // The object stack is slicing's own and is identical with and without the band.
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(plain.print_z, 1e-12));
        CHECK_THAT(layer.height,  Catch::Matchers::WithinAbs(plain.height,  1e-12));
        CHECK_THAT(layer.slice_z, Catch::Matchers::WithinAbs(plain.slice_z, 1e-12));
        CHECK_THAT(layer.height,  Catch::Matchers::WithinAbs(0.2, 1e-9));
        CHECK_THAT(layer.print_z, Catch::Matchers::WithinAbs(0.2 * double(i + 1), 1e-9));
    }

    const double layer_bottom = plate_underside_z(po);
    const double owning_bottom = layer_bottom;
    const ContactExpectation expected = expected_contact(po, layer_bottom, 0.12, 3);
    INFO("expected band layers " << expected.band_layers << " bottom " << expected.band_bottom
                                 << " top " << expected.top);
    REQUIRE(expected.band_layers == 3);
    const double expected_heights[3] = { 0.246666, 0.226667, 0.206667 };
    for (size_t i = 0; i < 3; ++ i)
        CHECK_THAT(expected.band_heights[i], Catch::Matchers::WithinAbs(expected_heights[i], 2e-6));

    // grid.z(c - 3): the grid top three layers below the contact layer c.
    size_t contact_index = 0;
    for (size_t i = 0; i < po.layer_count(); ++ i)
        if (po.get_layer(i)->print_z <= layer_bottom - 0.12 + 1e-9)
            contact_index = i;
    REQUIRE(contact_index >= 3);
    const double grid_band_bottom = po.get_layer(contact_index - 3)->print_z;
    CHECK_THAT(grid_band_bottom, Catch::Matchers::WithinAbs(15.2, 1e-6));
    CHECK_THAT(expected.band_bottom, Catch::Matchers::WithinAbs(grid_band_bottom, 1e-9));

    const std::vector<const SupportLayer *> printed = printed_support_layers(po);
    REQUIRE(printed.size() >= 3);
    const std::vector<const SupportLayer *> band_layers(printed.end() - 3, printed.end());
    const double wanted_top = floor_to_micron(owning_bottom - 0.12);
    INFO("band top print_z " << band_layers.back()->print_z << " wanted " << wanted_top);
    CHECK_THAT(band_layers.back()->print_z, Catch::Matchers::WithinAbs(wanted_top, 1e-9));
    CHECK_THAT(band_layers.back()->print_z, Catch::Matchers::WithinAbs(15.88, 2e-6));
    CHECK_THAT(band_layers.front()->bottom_z(), Catch::Matchers::WithinAbs(grid_band_bottom, 1e-6));
    check_exact_gap(owning_bottom - band_layers.back()->print_z, 0.12);

    for (size_t i = 0; i < 3; ++ i) {
        const SupportLayer &layer = *band_layers[i];
        INFO("band layer " << i << " print_z " << layer.print_z << " height " << layer.height
                           << " bottom " << layer.bottom_z());
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(expected_heights[i], 2e-6));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(expected.band_heights[i], 2e-6));
        CHECK_THAT(layer.height, Catch::Matchers::WithinAbs(layer.print_z - layer.bottom_z(), 1e-6));
        CHECK(object_layer_at(po, layer.print_z) == nullptr);
        CHECK(layer.height >= po.slicing_parameters().min_layer_height - EPSILON);
        CHECK(layer.height <= po.slicing_parameters().max_suport_layer_height + EPSILON);
        CHECK(std::abs(layer.height - 0.08) > 1e-3);
        CHECK(! support_covered_area(layer).empty());
        CHECK(check_layer_paths_thickness(layer, po) > 0);
        for (const SupportPathRole &path : support_path_roles(layer))
            CHECK_THAT(path.height, Catch::Matchers::WithinAbs(micron_rounded(layer.height), 1e-6));
        if (i > 0) {
            CHECK(layer.height <= band_layers[i - 1]->height + TreeSupport3D::kGradedGuard);
            CHECK_THAT(layer.bottom_z(), Catch::Matchers::WithinAbs(band_layers[i - 1]->print_z, 1e-6));
        }
    }
    // Falling by the cap, bottom to top, and no 0.08 mm single layer anywhere in the print.
    CHECK(band_layers.front()->height > band_layers.back()->height + 1e-3);
    for (const SupportLayer *layer : printed)
        CHECK(std::abs(layer->height - 0.08) > 1e-3);

    // The off-grid layers form exactly this one three-layer stack, starting on the grid fence.
    const auto stacks = off_grid_band_stacks(po);
    REQUIRE(stacks.size() == 1);
    CHECK(stacks.front().size() == 3);

    // The reference slice with independent support layer heights off has no band: every printed support
    // layer sits on an object layer and the contact stops at the grid top 15.8, widening the gap to 0.2 mm.
    const std::vector<const SupportLayer *> ref_printed = printed_support_layers(ref_po);
    REQUIRE(! ref_printed.empty());
    for (const SupportLayer *layer : ref_printed) {
        INFO("reference support layer print_z " << layer->print_z << " height " << layer->height);
        CHECK(object_layer_at(ref_po, layer->print_z) != nullptr);
    }
    CHECK_THAT(ref_printed.back()->print_z, Catch::Matchers::WithinAbs(15.8, 1e-6));
    CHECK(plate_underside_z(ref_po) - ref_printed.back()->print_z >= 0.12 - 1e-9);
}

// The fallback cases of the band: with one top interface layer there is no band to plan (the old single
// exact layer finishes the gap) and with independent_support_layer_height off the whole top-local path is
// skipped (the contact stays on the grid, the gap widens, and the existing warning says why).
TEST_CASE("A graded top-interface band stays off for one interface layer or with independent support layer heights off",
          "[TreeSupportOrganicBand]")
{
    const TriangleMesh mesh = two_tier_mesh();

    SECTION("one top interface layer keeps the single exact contact layer") {
        Slic3r::Print print;
        std::string    text;
        {
            ScopedStdoutCapture capture;
            slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
                { "support_top_z_distance",       0.12 },
                { "support_interface_top_layers", 1 },
            });
            text = capture.finish();
        }
        const PrintObject &po = *print.objects().front();
        const double layer_bottom = plate_underside_z(po);
        const ContactExpectation expected = expected_contact(po, layer_bottom, 0.12, 1);
        REQUIRE(expected.exact);
        CHECK(expected.band_layers == 0);
        CHECK_FALSE(expected.replacement);
        CHECK_THAT(expected.top, Catch::Matchers::WithinAbs(floor_to_micron(layer_bottom - 0.12), 1e-9));
        CHECK_THAT(expected.top, Catch::Matchers::WithinAbs(15.88, 2e-6));

        const SupportLayer *contact = support_layer_at(po, expected.top);
        REQUIRE(contact != nullptr);
        REQUIRE(contact->has_extrusions());
        CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
        CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(0.08, 2e-6));
        CHECK(object_layer_at(po, contact->print_z) == nullptr);
        size_t off_grid_layers = 0;
        for (const SupportLayer *layer : printed_support_layers(po))
            off_grid_layers += object_layer_at(po, layer->print_z) == nullptr ? 1 : 0;
        CHECK(off_grid_layers == 1);
        CHECK(text.find("graded top-interface band") == std::string::npos);
    }

    SECTION("independent support layer heights off keeps every support layer on the object grid") {
        Slic3r::Print print;
        std::string    text;
        {
            ScopedStdoutCapture capture;
            slice_with_tree_support(mesh, print, "organic", 30, 0, 0, {
                { "support_top_z_distance",           0.12 },
                { "support_interface_top_layers",     3 },
                { "independent_support_layer_height", 0 },
            });
            text = capture.finish();
        }
        const PrintObject &po = *print.objects().front();
        const double layer_bottom = plate_underside_z(po);
        const double grid_top = std::floor((layer_bottom - 0.12 + 1e-9) / 0.2) * 0.2;
        const std::vector<const SupportLayer *> printed = printed_support_layers(po);
        REQUIRE(! printed.empty());
        for (const SupportLayer *layer : printed) {
            INFO("support layer print_z " << layer->print_z << " height " << layer->height);
            CHECK(object_layer_at(po, layer->print_z) != nullptr);
        }
        CHECK_THAT(printed.back()->print_z, Catch::Matchers::WithinAbs(grid_top, 1e-6));
        CHECK_THAT(printed.back()->height, Catch::Matchers::WithinAbs(0.2, 1e-6));
        CHECK(layer_bottom - printed.back()->print_z >= 0.12 - 1e-9);
        CHECK_THAT(layer_bottom - printed.back()->print_z, Catch::Matchers::WithinAbs(0.2, 1e-6));
        CHECK(text.find("independent support layer height is off") != std::string::npos);
        CHECK(text.find("graded top-interface band") == std::string::npos);
    }
}

// The band's refusal is reported through the existing warning summary, with the "band" wording and the
// first refused Z; a normal installed band prints no such warning. Here the configured maximum layer height
// (0.24) is below the 0.25 mean of the two-layer band (D = 0.5), so the planner refuses the band and falls
// back to the single exact 0.1 mm contact layer at 15.9.
TEST_CASE("A refused graded top-interface band reports its first Z in the warning summary",
          "[TreeSupportOrganicBand]")
{
    Slic3r::Print print;
    std::string    text;
    {
        ScopedStdoutCapture capture;
        slice_with_tree_support(two_tier_mesh(), print, "organic", 30, 0, 0, {
            { "support_top_z_distance",       0.1 },
            { "support_interface_top_layers", 2 },
            { "max_layer_height",             0.24 },
            { "min_layer_height",             0.07 },
        });
        text = capture.finish();
    }
    INFO("diagnostics: " << text);
    CHECK(warning_count(text) >= 1);
    CHECK(text.find("graded top-interface band") != std::string::npos);
    CHECK(text.find("first at Z 15.9") != std::string::npos);

    const PrintObject &po = *print.objects().front();
    REQUIRE_THAT(po.slicing_parameters().max_suport_layer_height, Catch::Matchers::WithinAbs(0.24, 1e-9));
    const double layer_bottom = plate_underside_z(po);
    const ContactExpectation expected = expected_contact(po, layer_bottom, 0.1, 2);
    REQUIRE(expected.exact);
    CHECK(expected.band_layers == 0); // the configured max refuses the two-layer band
    CHECK_THAT(expected.top, Catch::Matchers::WithinAbs(floor_to_micron(layer_bottom - 0.1), 1e-9));
    CHECK_THAT(expected.top, Catch::Matchers::WithinAbs(15.9, 2e-6));

    const SupportLayer *contact = support_layer_at(po, expected.top);
    REQUIRE(contact != nullptr);
    REQUIRE(contact->has_extrusions());
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(expected.top - expected.grid_top, 1e-6));
    CHECK_THAT(contact->height, Catch::Matchers::WithinAbs(0.1, 2e-6));
    CHECK(object_layer_at(po, contact->print_z) == nullptr);
    const auto stacks = off_grid_band_stacks(po);
    REQUIRE(stacks.size() == 1);
    CHECK(stacks.front().size() == 1); // single-layer fallback, no band installed
}

// -----------------------------------------------------------------------------------------------------
// The installation side of a graded top-interface band: the self-consistency checks, the per-layer
// clipping, the claims booked on each source slab and the conflict/merge rules of the shared output
// layer map. These cases build the grid, the plan, the source slabs and the collision answer by hand:
// no slice is needed to pin what the installer accepts and refuses.
// -----------------------------------------------------------------------------------------------------
namespace {

using Slic3r::TreeSupport3D::LayerIndex;
using Slic3r::TreeSupport3D::OrganicBandSourceSlab;
using Slic3r::TreeSupport3D::OrganicSlabCollisionQuery;
using Slic3r::TreeSupport3D::TreeSupportLayerGrid;

// The ten-entry 0.2 mm grid the band installer tests share: entries 1..3 are the three source slabs of
// the band whose contact layer is 3 (top 0.8) and whose requested top is 0.88 (a 0.12 mm gap under a
// 1.0 mm overhang bottom). A = grid.z(0) = 0.2, D = 0.68, N = 3 -> heights 0.246666 / 0.226667 /
// 0.206667.
TreeSupportLayerGrid band_install_grid() { return make_top_band_grid(std::vector<double>(10, 0.2)); }

Slic3r::TreeSupport3D::OrganicInterfaceBandPlan band_install_plan(const TreeSupportLayerGrid &grid)
{
    return Slic3r::TreeSupport3D::plan_top_interface_band(grid, 3, 3, 3, 0.88, 0.08, 0.28,
                                                          Slic3r::TreeSupport3D::OrganicBandHeightMode::Graded);
}

// One source entry per band slab, ascending from `first_layer`, each carrying its own unclaimed material.
// `layer_polygons` stays null so `other_support` ranges pass through untouched.
std::vector<OrganicBandSourceSlab> band_install_sources(const LayerIndex first_layer,
                                                        const std::vector<Slic3r::Polygons> &unclaimed)
{
    std::vector<OrganicBandSourceSlab> sources;
    for (size_t k = 0; k < unclaimed.size(); ++ k) {
        OrganicBandSourceSlab source;
        source.grid_layer = first_layer + LayerIndex(k);
        source.unclaimed  = unclaimed[k];
        sources.push_back(std::move(source));
    }
    return sources;
}

// A collision query that proves every object-layer band clear unless the test clips it.
std::optional<Slic3r::Polygons> band_install_clear_collision(const LayerIndex, const LayerIndex)
{
    return Slic3r::Polygons();
}

} // namespace

// B1: the top layer is the contact face. Any clipping of it would leave part of the face printing at
// another Z under the same overhang, so the whole band is refused and no claim is booked.
TEST_CASE("A clipped top band layer refuses the whole band and books no claim", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid     grid = band_install_grid();
    const TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full = slab_rect(0., 0., 10., 10.);
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(1), { full, full, full });

    // Only the top layer's object-layer band [3, 4] is clipped, by a 1 % strip of the contact face.
    const OrganicSlabCollisionQuery query = [](const LayerIndex, const LayerIndex last)
        -> std::optional<Polygons> { return last >= 4 ? slab_rect(0., 0., 0.1, 10.) : Polygons(); };

    std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
    const TreeSupport3D::OrganicBandInstallResult result =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, full, sources, 0.12, query, {});
    CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::Refused);
    CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::ReplacementTrimmed);
    CHECK(layers.empty());
    CHECK(result.layers_polygons.empty());
    CHECK(result.claims.empty());
    REQUIRE(result.verdicts.size() == 3);
    CHECK(result.verdicts[0] == TreeSupport3D::OrganicSlabVerdict::Safe);
    CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::Safe);
    CHECK(result.verdicts[2] == TreeSupport3D::OrganicSlabVerdict::Safe);
    REQUIRE(result.removed_fraction.size() == 3);
    CHECK_THAT(result.removed_fraction[0], WithinAbs(0., 1e-12));
    CHECK_THAT(result.removed_fraction[1], WithinAbs(0., 1e-12));
    CHECK(result.removed_fraction[2] > 0.);
    CHECK_THAT(result.removed_fraction[2], WithinAbs(0.01, 1e-6));
}

// B2: clipping a lower band layer only removes material from that layer. The top face is not clipped,
// so the band installs, and each claim follows what the layers really print from its source slab.
TEST_CASE("A clipped lower band layer is only shrunk and the top layer is left whole", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid     grid = band_install_grid();
    const TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full = slab_rect(0., 0., 10., 10.);
    const double   full_area = area(full);
    const auto     ratio = [full_area](const Polygons &polygons) { return area(polygons) / full_area; };
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(1), { full, full, full });

    // Only the bottom layer's object-layer band [1, 2] is clipped: a 10 % strip of the contact face.
    const OrganicSlabCollisionQuery query = [](const LayerIndex, const LayerIndex last)
        -> std::optional<Polygons> { return last == 2 ? slab_rect(0., 0., 1., 10.) : Polygons(); };

    std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
    const TreeSupport3D::OrganicBandInstallResult result =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, full, sources, 0.12, query, {});
    REQUIRE(result.install == TreeSupport3D::TopLocalOutputLayerResult::Added);
    CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::Safe);
    REQUIRE(result.layers_polygons.size() == 3);
    REQUIRE(result.claims.size() == 3);
    REQUIRE(layers.size() == 3);
    REQUIRE(result.verdicts.size() == 3);
    CHECK(result.verdicts[0] == TreeSupport3D::OrganicSlabVerdict::Safe);
    CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::Safe);
    CHECK(result.verdicts[2] == TreeSupport3D::OrganicSlabVerdict::Safe);
    CHECK_THAT(result.removed_fraction[0], WithinAbs(0.1, 1e-6));
    CHECK_THAT(result.removed_fraction[1], WithinAbs(0., 1e-12));
    CHECK_THAT(result.removed_fraction[2], WithinAbs(0., 1e-12));

    // The clipped layer only shrinks; the other two keep the whole contact face.
    CHECK_THAT(ratio(result.layers_polygons[0]), WithinAbs(0.9, 1e-6));
    CHECK_THAT(ratio(result.layers_polygons[1]), WithinAbs(1.0, 1e-6));
    CHECK_THAT(ratio(result.layers_polygons[2]), WithinAbs(1.0, 1e-6));
    for (const Polygons &layer_polygons : result.layers_polygons)
        CHECK(diff(layer_polygons, full).empty());
    for (size_t i = 0; i < 3; ++ i)
        CHECK_THAT(ratio(layers.at(plan.layers[i].print_z).polygons),
                   WithinAbs(ratio(result.layers_polygons[i]), 1e-12));

    // Claims: slab 1 is printed only by the clipped layer; slabs 2 and 3 are also printed whole by an
    // unclipped layer, so the clipping does not reduce them. Every claim stays inside its own source
    // slab's unclaimed material.
    CHECK(result.claims[0].grid_layer == 1);
    CHECK(result.claims[1].grid_layer == 2);
    CHECK(result.claims[2].grid_layer == 3);
    CHECK_THAT(ratio(result.claims[0].material), WithinAbs(0.9, 1e-6));
    CHECK_THAT(ratio(result.claims[1].material), WithinAbs(1.0, 1e-6));
    CHECK_THAT(ratio(result.claims[2].material), WithinAbs(1.0, 1e-6));
    for (size_t k = 0; k < 3; ++ k)
        CHECK(diff(result.claims[k].material, sources[k].unclaimed).empty());
}

// B3: committed support material in a band layer's own Z band is an obstacle: the layer has nothing
// left to print, so the whole band is refused with SupportOverlap and nothing is installed or claimed.
TEST_CASE("Support material printed in a band layer's Z band refuses the whole band", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid     grid = band_install_grid();
    const TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full = slab_rect(0., 0., 10., 10.);
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(1), { full, full, full });
    // An already committed support layer prints over the bottom band layer's Z range [0.2, 0.446666].
    const Polygons blocker = full;
    const std::vector<TreeSupport3D::OrganicSupportLayerRange> other_support = { { 0.2, 0.5, &blocker } };

    std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
    const TreeSupport3D::OrganicBandInstallResult result =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, other_support);
    CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::Refused);
    CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::SupportOverlap);
    CHECK(layers.empty());
    CHECK(result.layers_polygons.empty());
    CHECK(result.claims.empty());
    REQUIRE(result.verdicts.size() == 3);
    CHECK(result.verdicts[0] == TreeSupport3D::OrganicSlabVerdict::SupportOverlap);
    CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::Unprovable);
    CHECK(result.verdicts[2] == TreeSupport3D::OrganicSlabVerdict::Unprovable);
}

// B4: two overhangs share the same source slabs. The caller books the first band's claims and hands the
// next band only the unclaimed remainder; even when the two contact faces overlap, the second band can
// only print and claim what the first left, so no material is claimed twice.
TEST_CASE("Two bands sharing source slabs chain their claims through the unclaimed ledger", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid     grid = band_install_grid();
    const TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full       = slab_rect(0., 0., 10., 10.);
    const Polygons first_face = slab_rect(0., 0., 4., 10.);

    std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
    const TreeSupport3D::OrganicBandInstallResult first =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, first_face, band_install_sources(LayerIndex(1), { full, full, full }),
            0.12, &band_install_clear_collision, {});
    REQUIRE(first.install == TreeSupport3D::TopLocalOutputLayerResult::Added);
    REQUIRE(first.claims.size() == 3);
    for (size_t k = 0; k < 3; ++ k) {
        CHECK(first.claims[k].grid_layer == LayerIndex(1 + int(k)));
        CHECK_THAT(area(first.claims[k].material), WithinAbs(area(first_face), 1e-6));
    }
    REQUIRE(layers.size() == 3);

    // What the caller still holds per source slab after booking the first band's claims.
    std::vector<Polygons> unclaimed;
    for (size_t k = 0; k < 3; ++ k)
        unclaimed.push_back(diff(full, first.claims[k].material));

    // The second overhang's contact face overlaps the first one's [0, 4]: [2, 8] ∩ [0, 4] = [2, 4].
    const Polygons second_face = slab_rect(2., 0., 8., 10.);
    const TreeSupport3D::OrganicBandInstallResult second =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, second_face, band_install_sources(LayerIndex(1), unclaimed),
            0.12, &band_install_clear_collision, {});
    REQUIRE(second.install == TreeSupport3D::TopLocalOutputLayerResult::Added);
    REQUIRE(second.claims.size() == 3);
    // The same plan merges into the same three output layers; the material is the union.
    REQUIRE(layers.size() == 3);
    const Polygons expected_second = slab_rect(4., 0., 8., 10.);
    for (size_t k = 0; k < 3; ++ k) {
        INFO("source slab index " << k);
        CHECK(second.claims[k].grid_layer == LayerIndex(1 + int(k)));
        CHECK_THAT(area(second.claims[k].material), WithinAbs(area(expected_second), 1e-6));
        CHECK(diff(second.claims[k].material, unclaimed[k]).empty());
        CHECK(intersection(second.claims[k].material, first.claims[k].material).empty());
        CHECK_THAT(area(union_(first.claims[k].material, second.claims[k].material)),
                   WithinAbs(area(first_face) + area(expected_second), 1e-6));
    }
    for (size_t i = 0; i < 3; ++ i) {
        const TreeSupport3D::OrganicSupportOutputLayer &installed = layers.at(plan.layers[i].print_z);
        CHECK_THAT(area(installed.polygons), WithinAbs(area(slab_rect(0., 0., 8., 10.)), 1e-6));
        CHECK(diff(installed.polygons, slab_rect(0., 0., 8., 10.)).empty());
    }
}

// B5: the band shares the output-layer map with every other stack. A print_z already installed with
// another plan - an exact key or one within the downstream grouping tolerance - refuses the whole band
// as Conflicted and leaves the map untouched.
TEST_CASE("A band layer that conflicts with an installed layer at its print_z installs nothing", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid     grid = band_install_grid();
    const TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full = slab_rect(0., 0., 10., 10.);
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(1), { full, full, full });

    TreeSupport3D::OrganicSupportOutputLayer existing;
    existing.polygons = slab_rect(0., 0., 5., 5.);
    existing.bottom_z = 0.3;
    existing.print_z  = plan.layers[0].print_z; // same print_z as the band's bottom layer
    existing.height   = existing.print_z - existing.bottom_z;

    SECTION("an installed layer at the exact same print_z with another plan") {
        std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
        layers.emplace(existing.print_z, existing);
        const TreeSupport3D::OrganicBandInstallResult result =
            TreeSupport3D::check_and_install_top_interface_band(
                layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
        CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::Conflicted);
        CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::Safe);
        CHECK(result.layers_polygons.empty());
        CHECK(result.claims.empty());
        REQUIRE(layers.size() == 1);
        CHECK(layers.find(plan.layers[1].print_z) == layers.end());
        CHECK(layers.find(plan.layers[2].print_z) == layers.end());
        CHECK_THAT(area(layers.at(existing.print_z).polygons), WithinAbs(area(existing.polygons), 1e-9));
    }
    SECTION("an installed layer within EPSILON of a planned print_z") {
        TreeSupport3D::OrganicSupportOutputLayer near = existing;
        near.print_z += 0.5 * EPSILON;
        near.bottom_z += 0.5 * EPSILON;
        std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
        layers.emplace(near.print_z, near);
        const TreeSupport3D::OrganicBandInstallResult result =
            TreeSupport3D::check_and_install_top_interface_band(
                layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
        CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::Conflicted);
        CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::Safe);
        CHECK(result.claims.empty());
        REQUIRE(layers.size() == 1);
        CHECK(layers.find(plan.layers[1].print_z) == layers.end());
        CHECK(layers.find(plan.layers[2].print_z) == layers.end());
    }
}

// B9: when the output layer count differs from the source slab count, a layer boundary can cut a source
// slab in two. Both layers name that slab in `material_first .. material_last`, but the claim of the slab
// is the union of their parts, never double their area.
TEST_CASE("A band layer boundary that cuts a source slab claims that slab once", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    // M = 2 source slabs (entries 2 and 3), N = 3 output layers: the first boundary lands at 0.58 inside
    // slab 2 [0.4, 0.6], the second at 0.74 inside slab 3 [0.6, 0.8].
    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));
    const TreeSupport3D::OrganicInterfaceBandPlan plan =
        TreeSupport3D::plan_top_interface_band(grid, 3, 2, 3, 0.88, 0.08, 0.28,
                                               TreeSupport3D::OrganicBandHeightMode::Graded);
    REQUIRE(plan.result == TreeSupport3D::TopLocalOutputLayerResult::Added);
    REQUIRE(plan.layers.size() == 3);
    CHECK_THAT(plan.layers[0].print_z, WithinAbs(0.58, 1e-6));
    CHECK_THAT(plan.layers[1].print_z, WithinAbs(0.74, 1e-6));
    CHECK(grid.bottom_z(2) < plan.layers[0].print_z);
    CHECK(plan.layers[0].print_z < grid.z(2));
    CHECK(grid.bottom_z(3) < plan.layers[1].print_z);
    CHECK(plan.layers[1].print_z < grid.z(3));
    // Every layer names the source slabs its Z range overlaps; the cut slab belongs to two layers.
    CHECK(plan.layers[0].mapping.material_first == 2);
    CHECK(plan.layers[0].mapping.material_last == 2);
    CHECK(plan.layers[1].mapping.material_first == 2);
    CHECK(plan.layers[1].mapping.material_last == 3);
    CHECK(plan.layers[2].mapping.material_first == 3);
    CHECK(plan.layers[2].mapping.material_last == 3);

    // The two source slabs hold overlapping footprints, so each layer's candidate is bounded by the slabs
    // it names, not by the whole band.
    const Polygons full   = slab_rect(0., 0., 10., 10.);
    const Polygons slab_2 = slab_rect(0., 0., 7., 10.);
    const Polygons slab_3 = slab_rect(3., 0., 10., 10.);
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(2), { slab_2, slab_3 });

    std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
    const TreeSupport3D::OrganicBandInstallResult result =
        TreeSupport3D::check_and_install_top_interface_band(
            layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
    REQUIRE(result.install == TreeSupport3D::TopLocalOutputLayerResult::Added);
    REQUIRE(result.layers_polygons.size() == 3);
    REQUIRE(result.claims.size() == 2);
    CHECK(result.claims[0].grid_layer == 2);
    CHECK(result.claims[1].grid_layer == 3);

    // Layer 0 (inside slab 2 alone) prints slab 2 ∩ face = [3, 7]; layers 1 and 2 print the face [3, 10].
    CHECK_THAT(area(result.layers_polygons[0]), WithinAbs(area(slab_rect(3., 0., 7., 10.)), 1e-6));
    CHECK_THAT(area(result.layers_polygons[1]), WithinAbs(area(slab_rect(3., 0., 10., 10.)), 1e-6));
    CHECK_THAT(area(result.layers_polygons[2]), WithinAbs(area(slab_rect(3., 0., 10., 10.)), 1e-6));

    // claim_2 is the union of what layers 0 and 1 take from slab 2 - both [3, 7] - so the slab is claimed
    // once: [3, 7] equals the area of one such part, not twice it.
    CHECK_THAT(area(result.claims[0].material), WithinAbs(area(slab_rect(3., 0., 7., 10.)), 1e-6));
    CHECK(diff(result.claims[0].material, slab_2).empty());
    // claim_3 is what layers 1 and 2 take from slab 3: [3, 10], inside slab 3.
    CHECK_THAT(area(result.claims[1].material), WithinAbs(area(slab_rect(3., 0., 10., 10.)), 1e-6));
    CHECK(diff(result.claims[1].material, slab_3).empty());
    // Neither claim exceeds the unclaimed material of its own source slab.
    CHECK(diff(result.claims[0].material, sources[0].unclaimed).empty());
    CHECK(diff(result.claims[1].material, sources[1].unclaimed).empty());
}

// The planner may legally emit a layer whose Z range lies above every source slab (`material_first =
// material_last = -1`). The installer refuses the whole band as NoMaterial for it: an installed band
// layer always names a source slab, so a plan that asks to print material out of nowhere is rejected
// instead of being repaired.
TEST_CASE("A band layer that covers no source slab is refused as no material", "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid grid = band_install_grid();
    TreeSupport3D::OrganicInterfaceBandPlan plan = band_install_plan(grid);
    REQUIRE(plan.layers.size() == 3);

    const Polygons full = slab_rect(0., 0., 10., 10.);
    const std::vector<OrganicBandSourceSlab> sources =
        band_install_sources(LayerIndex(1), { full, full, full });

    SECTION("the top layer names no source slab") {
        plan.layers[2].mapping.material_first = -1;
        plan.layers[2].mapping.material_last  = -1;
        std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
        const TreeSupport3D::OrganicBandInstallResult result =
            TreeSupport3D::check_and_install_top_interface_band(
                layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
        CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::NoMaterial);
        CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
        CHECK(layers.empty());
        CHECK(result.layers_polygons.empty());
        CHECK(result.claims.empty());
        REQUIRE(result.verdicts.size() == 3);
        CHECK(result.verdicts[0] == TreeSupport3D::OrganicSlabVerdict::Safe);
        CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::Safe);
        CHECK(result.verdicts[2] == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
    }
    SECTION("a lower layer names no source slab") {
        plan.layers[0].mapping.material_first = -1;
        plan.layers[0].mapping.material_last  = -1;
        std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
        const TreeSupport3D::OrganicBandInstallResult result =
            TreeSupport3D::check_and_install_top_interface_band(
                layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
        CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::NoMaterial);
        CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
        CHECK(layers.empty());
        CHECK(result.claims.empty());
        REQUIRE(result.verdicts.size() == 3);
        CHECK(result.verdicts[0] == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
        CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::Unprovable);
    }
    SECTION("material_last points past the contact layer") {
        plan.layers[1].mapping.material_last = plan.contact_layer + 1;
        std::map<double, TreeSupport3D::OrganicSupportOutputLayer> layers;
        const TreeSupport3D::OrganicBandInstallResult result =
            TreeSupport3D::check_and_install_top_interface_band(
                layers, plan, grid, full, sources, 0.12, &band_install_clear_collision, {});
        CHECK(result.install == TreeSupport3D::TopLocalOutputLayerResult::NoMaterial);
        CHECK(result.verdict == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
        CHECK(layers.empty());
        CHECK(result.claims.empty());
        REQUIRE(result.verdicts.size() == 3);
        CHECK(result.verdicts[1] == TreeSupport3D::OrganicSlabVerdict::NotCoveredBySource);
    }
}

// The object-layer band of one output layer, scanned directly: leading candidates that end at or below
// the layer's movable bottom are skipped, every entry whose material starts below the upper criterion is
// included with the owning tolerance, and a band that is empty, runs off the grid or cannot be closed is
// invalid rather than an empty collision answer.
TEST_CASE("An object-layer band skips entries ending at its bottom and closes above its last layer",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const TreeSupportLayerGrid grid = make_top_band_grid(std::vector<double>(10, 0.2));

    SECTION("leading candidates ending at or below the lower Z are skipped") {
        // z_bottom is exactly grid.z(1) = 0.4: entry 1 ends there and is skipped, the band starts at 2.
        const TreeSupport3D::OrganicObjectBand band =
            TreeSupport3D::resolve_object_band(grid, LayerIndex(0), 0.4, 0.9);
        REQUIRE(band.valid());
        CHECK(band.first == 2);
        CHECK(band.last == 4);
        CHECK(band.closed);
        // Starting at the band's own fence gives the same band, and a slightly lower bottom pulls entry 1 in.
        const TreeSupport3D::OrganicObjectBand from_fence =
            TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4, 0.9);
        CHECK(from_fence.first == 2);
        CHECK(from_fence.last == 4);
        const TreeSupport3D::OrganicObjectBand lower =
            TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.399, 0.9);
        REQUIRE(lower.valid());
        CHECK(lower.first == 1);
        CHECK(lower.last == 4);
    }
    SECTION("the owning tolerance covers the upper Z") {
        // 0.6 + 1e-6 is within owning_tolerance (2e-6) of entry 3's bottom: entry 3 does not join.
        const TreeSupport3D::OrganicObjectBand inside =
            TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4, 0.6 + 1e-6);
        REQUIRE(inside.valid());
        CHECK(inside.first == 2);
        CHECK(inside.last == 2);
        // 0.6 + 5e-6 is beyond the tolerance, so entry 3 joins the band.
        const TreeSupport3D::OrganicObjectBand beyond =
            TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4, 0.6 + 5e-6);
        REQUIRE(beyond.valid());
        CHECK(beyond.last == 3);
    }
    SECTION("a band that is empty, off the grid or not closed is invalid") {
        // Nothing starts below a top equal to the bottom: no band.
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4, 0.4).valid());
        // A band running off the top of the grid has no entry above it to close on.
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4, 100.).valid());
        // The candidate is outside the grid or above the band's entries.
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(-1), 0.4, 0.9).valid());
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(10), 0.4, 0.9).valid());
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(5), 0.4, 0.9).valid());
        // An empty grid or a non-finite Z cannot bound a band.
        CHECK_FALSE(TreeSupport3D::resolve_object_band(TreeSupportLayerGrid{}, LayerIndex(0), 0.4, 0.9).valid());
        const double nan = std::numeric_limits<double>::quiet_NaN();
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(1), nan, 0.9).valid());
        CHECK_FALSE(TreeSupport3D::resolve_object_band(grid, LayerIndex(1), 0.4,
                                                       std::numeric_limits<double>::infinity()).valid());
    }
}

// I1: M counts the consecutive source slabs that belong to the contact roof's own overhang part. One
// placement holds the roofs of every part of that overhang layer, and parts have chains of different
// lengths; a roof of another part must not lengthen this roof's chain.
TEST_CASE("A top-interface band counts only the roofs of its contact roof's own overhang part",
          "[TreeSupportOrganicBand]")
{
    using namespace Slic3r;

    const Polygons part_a = slab_rect(0., 0., 10., 10.);
    const Polygons part_b = slab_rect(20., 0., 30., 10.);
    // Part A generates dtt 0 and 1 (layers 2 and 1); part B generates dtt 0, 1 and 2 (layers 2, 1 and 0).
    const std::vector<TreeSupport3D::OrganicBandRoof> roofs = {
        { LayerIndex(2), 0, &part_a }, { LayerIndex(1), 1, &part_a },
        { LayerIndex(2), 0, &part_b }, { LayerIndex(1), 1, &part_b }, { LayerIndex(0), 2, &part_b },
    };

    SECTION("the short part does not inherit the longer chain") {
        CHECK(TreeSupport3D::band_slabs_for_roof(roofs, { LayerIndex(2), 0, &part_a }, 3) == 2);
    }
    SECTION("the long part still counts its whole chain") {
        CHECK(TreeSupport3D::band_slabs_for_roof(roofs, { LayerIndex(2), 0, &part_b }, 3) == 3);
    }
    SECTION("the limit caps the count") {
        CHECK(TreeSupport3D::band_slabs_for_roof(roofs, { LayerIndex(2), 0, &part_b }, 2) == 2);
    }
    SECTION("a roof of another part at the next dtt does not continue the chain") {
        const std::vector<TreeSupport3D::OrganicBandRoof> mixed = {
            { LayerIndex(2), 0, &part_a }, { LayerIndex(1), 1, &part_b }, { LayerIndex(0), 2, &part_b },
        };
        CHECK(TreeSupport3D::band_slabs_for_roof(mixed, { LayerIndex(2), 0, &part_a }, 3) == 1);
    }
    SECTION("a missing layer or an empty roof breaks the chain") {
        const std::vector<TreeSupport3D::OrganicBandRoof> missing = {
            { LayerIndex(2), 0, &part_a }, { LayerIndex(0), 2, &part_a },
        };
        CHECK(TreeSupport3D::band_slabs_for_roof(missing, { LayerIndex(2), 0, &part_a }, 3) == 1);
        Polygons empty;
        const std::vector<TreeSupport3D::OrganicBandRoof> with_empty = {
            { LayerIndex(2), 0, &part_a }, { LayerIndex(1), 1, &empty },
        };
        CHECK(TreeSupport3D::band_slabs_for_roof(with_empty, { LayerIndex(2), 0, &part_a }, 3) == 1);
        CHECK(TreeSupport3D::band_slabs_for_roof(roofs, { LayerIndex(2), 0, nullptr }, 3) == 0);
    }
}

// An enforcer painted on the ceiling of a thin-walled hollow cap must keep its support inside the
// shell, not spill through the 0.5 mm wall into the air outside and grow down to the bed.
// The old code was red at both tip diameters: it ignored the configured tip diameter and always
// used the hardcoded 0.8 mm.
TEST_CASE("Organic tree support painted inside a thin shell cap stays inside the shell", "[TreeSupport][Regression]")
{
    const double tip_diameter = GENERATE(0.4, 0.8);
    CAPTURE(tip_diameter);

    // The cap's wall thickness and the tolerance on the outer footprint.
    const double wall       = 0.5;
    const double eps        = 0.05;

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "printable_area",               "0x0,120x0,120x100,0x100" },
        { "enable_support",               1 },
        { "support_type",                 "tree(manual)" },
        { "support_style",                "organic" },
        { "support_on_build_plate_only",  0 },
        { "support_object_xy_distance",   0.0 },
        { "line_width",                   0.3 },
        { "support_line_width",           0.3 },
        { "support_interface_top_layers", 2 },
        { "layer_height",                 0.2 },
        { "initial_layer_print_height",   0.2 },
        { "support_top_z_distance",       0.2 },
        { "support_bottom_z_distance",    0.2 },
        { "tree_support_tip_diameter",    tip_diameter },
    });

    Slic3r::Model model;
    Slic3r::Print print;
    ModelObject *object = model.add_object();
    // add_volume() recentres the mesh and moves the difference into the volume offset; paint the
    // facets of the recentred volume so the predicate and the sliced geometry share one frame.
    ModelVolume *volume = object->add_volume(thin_shell_cap_mesh(), ModelVolumeType::MODEL_PART);
    REQUIRE(volume->is_model_part());
    REQUIRE(paint_ceiling_enforcer(*volume));
    object->add_instance();

    object->ensure_on_bed();
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();

    REQUIRE_FALSE(print.objects().empty());
    const PrintObject *print_object = print.objects().front();

    // Guardrail: the ceiling painted inside the cavity still gets support above z=7.
    const BoundingBox footprint = get_extents(print_object->layers().front()->lslices);
    // Geometry design values: the cap is 20 x 20 mm outside.
    CHECK_THAT(unscale<double>(footprint.size().x()), WithinAbs(20., 0.01));
    CHECK_THAT(unscale<double>(footprint.size().y()), WithinAbs(20., 0.01));
    const double fx0 = unscale<double>(footprint.min.x());
    const double fx1 = unscale<double>(footprint.max.x());
    const double fy0 = unscale<double>(footprint.min.y());
    const double fy1 = unscale<double>(footprint.max.y());
    size_t inside_support_points = 0;
    for (const SupportLayer *layer : print_object->support_layers()) {
        if (layer->print_z <= 7.)
            continue;
        Points points;
        layer->support_fills.collect_points(points);
        for (const Point &point : points) {
            const double x = unscale<double>(point.x());
            const double y = unscale<double>(point.y());
            if (x > fx0 + wall && x < fx1 - wall && y > fy0 + wall && y < fy1 - wall)
                ++inside_support_points;
        }
    }
    // Measured first run: 18301 inside support points at tip 0.4 mm and 16468 at tip 0.8 mm.
    // The bound is about 1/4 of the smaller measured value.
    REQUIRE(inside_support_points > 4000);

    // No support point may leave the shell's footprint on any side.
    const Points all_points = support_points(print);
    size_t left_out = 0, right_out = 0, front_out = 0, back_out = 0;
    for (const Point &point : all_points) {
        const double x = unscale<double>(point.x());
        const double y = unscale<double>(point.y());
        if (x < fx0 - eps)
            ++left_out;
        if (x > fx1 + eps)
            ++right_out;
        if (y < fy0 - eps)
            ++front_out;
        if (y > fy1 + eps)
            ++back_out;
    }
    CHECK(left_out == 0);
    CHECK(right_out == 0);
    CHECK(front_out == 0);
    CHECK(back_out == 0);
}
