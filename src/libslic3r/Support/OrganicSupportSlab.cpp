#include "OrganicSupportSlab.hpp"

#include "TreeSupportCommon.hpp"

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace Slic3r {
namespace TreeSupport3D {

namespace {

// The stack's material starts at the source layer's top. The nominal bottom may be a hair below it because
// the planner books boundaries as sums of doubles; anything further down is a different material, not a
// thicker layer.
constexpr double boundary_roundoff = TreeSupportLayerGrid::z_roundoff;

// Tolerance of the object-layer band's upper criterion, mm: the owning bottom is `top + gap`, and `top`
// is floored to the planner's Z resolution, so it can sit up to one step below the owning layer's real
// bottom. Comparing the material starts with this tolerance covers that floor step and the Z round-off.
// Naming the owning layer uses the same tolerance.
constexpr double owning_tolerance = 2e-6;

bool finite(const double value) { return std::isfinite(value); }

} // namespace

OrganicObjectBand resolve_object_band(const TreeSupportLayerGrid &grid, const LayerIndex first_candidate,
                                      const double z_bottom, const double z_top)
{
    OrganicObjectBand band;
    if (grid.empty() || ! finite(z_bottom) || ! finite(z_top))
        return band;
    if (first_candidate < 0 || size_t(first_candidate) >= grid.size())
        return band;

    // Entries that end at or below the material's bottom print below it: they are not part of the band
    // and only skipped at the start, so the scan stays contiguous from the first entry that reaches above
    // `z_bottom`.
    LayerIndex first = first_candidate;
    while (first < LayerIndex(grid.size()) && grid.z(first) <= z_bottom)
        ++ first;
    if (first >= LayerIndex(grid.size()))
        return band;

    // Every entry whose material starts below `z_top` is printed while the material prints. The scan
    // stops on that criterion, so an entry above the band exists exactly when the grid did not end first.
    LayerIndex last = first - 1;
    for (LayerIndex layer = first; layer < LayerIndex(grid.size()); ++ layer) {
        if (grid.obj_bottom_z(layer) >= z_top - owning_tolerance)
            break;
        last = layer;
    }
    if (last < first)
        return band;
    // The band has to close inside the grid: the entry above `last` bounds it on the object side. A band
    // that ran into the end of the grid is refused rather than answered with a band that may be short.
    if (size_t(last) + 1 >= grid.size())
        return band;

    band.first  = first;
    band.last   = last;
    band.closed = true;
    return band;
}

OrganicSupportMaterialSlab resolve_material_slab(const TreeSupportLayerGrid &grid,
                                                 const OrganicSlabRequest &request)
{
    OrganicSupportMaterialSlab slab;
    slab.source_layer_below = request.source_layer_below;
    slab.top                = request.top;
    slab.owning_bottom      = request.top + std::max(0., request.gap);

    if (! finite(request.nominal_bottom) || ! finite(request.top) || ! finite(request.gap) ||
        ! finite(request.shortest_physical_height) || ! finite(request.min_layer_height)) {
        slab.refusal = OrganicSlabRefusal::NonFinite;
        return slab;
    }
    if (grid.empty()) {
        slab.refusal = OrganicSlabRefusal::EmptyGrid;
        return slab;
    }
    const LayerIndex source = request.source_layer_below;
    if (source < 0 || size_t(source) + 2 > grid.size()) {
        // The band needs an entry above the source layer to start at, so the source may not be the topmost.
        slab.refusal = OrganicSlabRefusal::OutsideGrid;
        return slab;
    }
    if (grid.entries[size_t(source)].obj_layer_idx < 0) {
        slab.refusal = OrganicSlabRefusal::NotAnObjectLayer;
        return slab;
    }

    slab.physical_bottom = grid.z(source);
    if (! (request.top > slab.physical_bottom + EPSILON)) {
        slab.refusal = OrganicSlabRefusal::EmptySlab;
        return slab;
    }
    // A nominal bottom below the physical bottom does not add material: the source layer already printed
    // [nominal_bottom, physical_bottom]. Accepting it would report a nominal height the machine never
    // prints, which is exactly how a 0.05 mm gap would masquerade as a legal 0.08 mm layer.
    if (request.nominal_bottom < grid.bottom_z(source) - EPSILON) {
        slab.refusal = OrganicSlabRefusal::BottomBelowSourceSlab;
        return slab;
    }
    if (request.nominal_bottom < slab.physical_bottom - boundary_roundoff) {
        slab.refusal = OrganicSlabRefusal::BottomBelowSourceTop;
        return slab;
    }
    // The physical height is what the machine prints; the nominal one is bookkeeping and is checked by the
    // planner. Both have to reach the profile minimum, so this repeats the check on the physical value.
    if (request.shortest_physical_height < request.min_layer_height - EPSILON) {
        slab.refusal = OrganicSlabRefusal::PhysicalBelowMin;
        return slab;
    }

    // The object layers whose material can be printed while this slab prints: the entry above the source
    // layer (its slab starts at the physical bottom) and every entry up to the last one whose material
    // starts below the owning layer's bottom. The owning layer itself starts at that bottom and stays out.
    // This is the conservative superset described on OrganicSupportMaterialSlab: entries above the support
    // top and below the owning layer are included as well.
    //
    // The owning bottom is `top + gap`, and `top` is floored to the planner's Z resolution, so it can sit up
    // to one step below the owning layer's real bottom. Deriving the band from `idx_floor(owning_bottom)`
    // alone would then drop the entry directly above the slab, whose material is printed at the same Z as
    // the lowest output layer - the exact under-selection this check exists to prevent. resolve_object_band()
    // compares the material starts instead, with the tolerance that covers that floor step and the Z
    // round-off. A band that is empty or does not close inside the grid is refused the same way: the range
    // cannot be closed, so it is not queried at all.
    const OrganicObjectBand band = resolve_object_band(grid, source + 1, slab.physical_bottom,
                                                       slab.owning_bottom);
    if (! band.valid()) {
        slab.refusal = OrganicSlabRefusal::OutsideGrid;
        return slab;
    }

    slab.first_object_layer = band.first;
    slab.last_object_layer  = band.last;
    // The band closes on the owning layer: its bottom is the owning bottom that was used as the upper
    // criterion. Only a grid that confirms that is allowed to name it, because the caller writes this index
    // into the object layer the stack supports.
    if (std::abs(grid.bottom_z(band.last + 1) - slab.owning_bottom) <= owning_tolerance)
        slab.owning_layer = band.last + 1;
    slab.refusal = OrganicSlabRefusal::None;
    return slab;
}

std::optional<Polygons> collision_for_material_slab(const OrganicSlabOutlines &outlines,
                                                    const LayerIndex first_object_layer,
                                                    const LayerIndex last_object_layer,
                                                    const coord_t radius, const coord_t xy_distance)
{
    if (outlines.outlines == nullptr || outlines.outlines->empty() ||
        first_object_layer < 0 || last_object_layer < first_object_layer ||
        size_t(last_object_layer) >= outlines.outlines->size())
        return std::nullopt;

    // Union the raw outlines of the whole band first, then offset once: the material is inside all of those
    // layers at the same Z, so the clearance is against the union of what is printed there. Offsetting a
    // union can only cover more than offsetting each layer, never less.
    Polygons obstacles;
    if (outlines.machine_border != nullptr)
        append(obstacles, *outlines.machine_border);
    for (LayerIndex layer = first_object_layer; layer <= last_object_layer; ++ layer)
        append(obstacles, (*outlines.outlines)[size_t(layer)]);

    Polygons result;
    const coord_t offset_value = radius + xy_distance;
    if (! obstacles.empty())
        result = offset_value == 0 ? union_(obstacles) : offset(union_ex(obstacles), offset_value, jtMiter, 1.2);

    // Support blockers are their own forbidden area: they are offset by the branch radius only, the same
    // way calculateCollision() treats them.
    if (outlines.anti_overhang != nullptr) {
        Polygons blockers;
        for (LayerIndex layer = first_object_layer;
             layer <= last_object_layer && size_t(layer) < outlines.anti_overhang->size(); ++ layer)
            append(blockers, (*outlines.anti_overhang)[size_t(layer)]);
        if (! blockers.empty())
            append(result, offset(union_ex(blockers), radius, jtMiter, 1.2));
    }
    return union_(result);
}

Polygons overlapping_support_material(const std::vector<OrganicSupportLayerRange> &layers,
                                     const double bottom_z, const double top_z)
{
    Polygons overlapping;
    for (const OrganicSupportLayerRange &layer : layers) {
        if (layer.polygons == nullptr || layer.polygons->empty())
            continue;
        // A layer prints its whole slab [bottom, print] at that Z; a layer that only touches the boundary
        // prints in another band and cannot be extruded twice with this one.
        if (layer.bottom_z < top_z - EPSILON && layer.print_z > bottom_z + EPSILON)
            append(overlapping, *layer.polygons);
    }
    return union_(overlapping);
}

OrganicSlabFilterResult filter_output_material(const Polygons &material, const Polygons &source_layer,
                                              const std::optional<Polygons> &object_collision,
                                              const Polygons &other_support)
{
    OrganicSlabFilterResult result;
    if (material.empty() || source_layer.empty()) {
        result.verdict = OrganicSlabVerdict::NotCoveredBySource;
        return result;
    }
    // Coverage first: a material that is not inside the layer it stands on would print into air, and it is
    // the one check that is cheap enough to always run.
    if (! diff(material, source_layer).empty()) {
        result.verdict = OrganicSlabVerdict::NotCoveredBySource;
        return result;
    }
    if (! object_collision) {
        // No answer is not a clearance: the area could not be queried, so nothing may be printed there.
        result.verdict = OrganicSlabVerdict::Unprovable;
        return result;
    }

    const Polygons clear_of_object = diff(material, *object_collision);
    if (clear_of_object.empty()) {
        result.verdict = OrganicSlabVerdict::ObjectCollision;
        return result;
    }
    const Polygons clear = other_support.empty() ? clear_of_object : diff(clear_of_object, other_support);
    if (clear.empty()) {
        result.verdict = OrganicSlabVerdict::SupportOverlap;
        return result;
    }

    const double area_in = area(material);
    if (area_in > 0.)
        result.removed_fraction = std::max(0., std::min(1., 1. - area(clear) / area_in));
    result.verdict  = OrganicSlabVerdict::Safe;
    result.material = clear;
    return result;
}

} // namespace TreeSupport3D
} // namespace Slic3r
