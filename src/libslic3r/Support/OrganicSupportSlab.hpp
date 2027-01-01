// Conservative collision and coverage checks for the support layers that finish an air gap.
//
// Such a layer ("P" in OrganicSupportOutputLayer.hpp) prints between two object layers, so its physical Z
// range is not one of the grid's slabs. The grid-based collision volumes answer "what must a branch at this
// G layer top avoid", which is the wrong question here: they fold a graded clearance of the layers above
// into the answer, they have no query for a Z interval, and a query outside the precalculated range
// silently produces an empty collision area. This unit answers the question the output layer really asks:
//
//     given the material slab [physical_bottom, top] and the owning object layer bottom, which object
//     layers can have material printed while this slab prints, and what area must the slab avoid with the
//     clearance the organic generator itself keeps (the minimum / overhang xy clearance, xy_min_distance)?
//
// Everything here is read only and takes its geometry as arguments: no TreeModelVolumes cache is read or
// written, and no G index is invented. A query that cannot be answered exactly (band outside the outlines,
// slab below its own source top, a physical height under the profile minimum, a material not covered by the
// layer it stands on) is refused - never answered with "no collision".

#ifndef slic3r_OrganicSupportSlab_hpp
#define slic3r_OrganicSupportSlab_hpp

#include "TreeSupportCommon.hpp"

#include "libslic3r/Polygon.hpp"
#include "libslic3r/libslic3r.h"

#include <optional>
#include <vector>

namespace Slic3r {
namespace TreeSupport3D {

// Why a material slab could not be resolved into a range that can be proven safe. Every value except None
// makes the stack unprintable: the caller keeps the whole contact layer below, which widens the air gap
// and never narrows it.
enum class OrganicSlabRefusal
{
    None,
    // The grid is empty: nothing to place a slab against.
    EmptyGrid,
    // The source layer, the owning layer or the top of the band lies outside the grid, or a boundary is
    // not a finite number. The range cannot be closed, so it is not queried at all.
    OutsideGrid,
    // The slab stands on a raft layer, which is not an object layer and owns no object material.
    NotAnObjectLayer,
    // `top` is not above the source layer's top: there is no material to print as a layer of its own.
    EmptySlab,
    // The nominal bottom lies below the physical bottom (the source layer's top). The material in between
    // is already printed by the source layer, so lowering the nominal bottom does not make the layer
    // thicker - it only relabels it. Refused instead of printing a thin slab as if it were a thick one.
    BottomBelowSourceTop,
    // The nominal bottom even reaches below the source layer's own bottom: the slab would overlap the
    // support material of the layer below, which the downstream overlap modulation does not thin out for
    // base / interface material.
    BottomBelowSourceSlab,
    // At least one layer of the stack is physically thinner than the profile's minimum layer height. The
    // nominal height is not what the machine prints, so it is not what is checked.
    PhysicalBelowMin,
    // A boundary is NaN or infinite.
    NonFinite,
};

// The physical Z range of one output-layer stack, resolved against the object grid.
//
// `physical_bottom` is where the printed material of the stack starts, which for the lowest layer is the
// top of the source layer `source_layer_below` - not the plan's nominal bottom, which a future
// "bottom down" scheme may place lower without adding any material above that top.
struct OrganicSupportMaterialSlab
{
    LayerIndex source_layer_below { -1 };
    // The object layers whose material can be printed while this slab prints - every grid layer whose
    // material starts below `owning_bottom`. Inclusive, first is always `source_layer_below + 1` (its slab
    // starts at the physical bottom); the owning overhang layer itself starts at `owning_bottom` and is
    // never part of the band. The band is a conservative superset of the layers printed at the same Z as
    // the slab: with a gap of more than one layer it also holds object layers that lie above the support
    // top and below the owning layer. Clipping it to `top` would change what is checked and is left for
    // later work.
    LayerIndex first_object_layer { -1 };
    LayerIndex last_object_layer  { -1 };
    double     physical_bottom { 0. };
    double     top { 0. };
    // Bottom of the object layer that owns the overhang: `top + gap`, which never exceeds that layer's
    // bottom, so the owning layer stays out of the band.
    double     owning_bottom { 0. };
    // G of the object layer that owns the overhang, i.e. the layer the stack finishes the gap under. It is
    // `last_object_layer + 1` when that entry's bottom really is `owning_bottom`, and -1 when the grid does
    // not confirm it - the field is never guessed, because it is written into a downstream object-layer
    // index.
    LayerIndex owning_layer { -1 };
    OrganicSlabRefusal refusal { OrganicSlabRefusal::EmptyGrid };

    [[nodiscard]] bool complete() const { return refusal == OrganicSlabRefusal::None; }
};

// The numbers a slab resolution needs. Kept separate from the plan so that this unit does not depend on
// the output-layer planner.
struct OrganicSlabRequest
{
    LayerIndex source_layer_below { -1 };
    // Nominal bottom of the stack's lowest layer, i.e. the Z the planner booked the material from.
    double     nominal_bottom { 0. };
    // print_z of the stack's highest layer.
    double     top { 0. };
    // The thinnest physical layer of the stack: min over its layers of (print_z - physical bottom), where
    // the physical bottom of a layer is the print_z of the layer below it, and `grid.z(source_layer_below)`
    // for the lowest one. The caller measures it because it, not this unit, owns the layer stack.
    double     shortest_physical_height { 0. };
    // support_top_z_distance in millimetres.
    double     gap { 0. };
    double     min_layer_height { 0. };
};

// The object-layer band one support layer stands against: the grid entries whose material may be printed
// at the same Z as the material of the stack, resolved by resolve_object_band().
//
// `first .. last` is inclusive. `closed` is true only when the grid holds the entry above `last`: that
// entry bounds the band from the object side and proves the scan stopped on the band's upper Z criterion
// instead of running into the end of the grid. An invalid band (`first < 0`, `last < first` or not closed)
// is never a clearance: a caller must read it as "the band cannot be proven", not as "no object material".
struct OrganicObjectBand
{
    LayerIndex first  { -1 };
    LayerIndex last   { -1 };
    bool       closed { false };

    [[nodiscard]] bool valid() const { return first >= 0 && last >= first && closed; }
};

// Scan the object-layer band that may be printed together with material in the Z range
// [z_bottom, z_top]: the same scan resolve_material_slab() has always run, without the slab's own checks,
// so a band of output layers can name one [first, last] object range per layer.
//
//   - candidates are scanned from `first_candidate` upwards; entries that end at or below `z_bottom` print
//     below the material and are skipped, so a caller may pass the band's lowest candidate for every layer
//     and let the layer's own bottom pick the first member;
//   - from the first entry that reaches above `z_bottom`, every entry is part of the band while its
//     material starts below `z_top`. The comparison keeps the 2e-6 mm tolerance resolve_material_slab()
//     uses for the owning bottom: it absorbs the micron flooring of a floored top and the Z round-off of
//     the grid;
//   - the band closes only when the grid holds the entry above its last member. An empty band or one that
//     runs off the top of the grid is invalid, never an empty collision query.
//
// The grid is only read. No entry is added, moved or rewritten.
[[nodiscard]] OrganicObjectBand resolve_object_band(
    const TreeSupportLayerGrid &grid, LayerIndex first_candidate, double z_bottom, double z_top);

// Resolve the physical slab. Never returns a "complete" slab for anything it cannot prove:
//
//   - the source layer must be a non-raft grid entry with an entry above it;
//   - `top` must be above the source layer's top;
//   - the nominal bottom must not be below the physical bottom (BottomBelowSourceTop) nor below the source
//     layer's own bottom (BottomBelowSourceSlab);
//   - the shortest physical layer height must reach the profile minimum (PhysicalBelowMin);
//   - the object-layer band must close inside the grid: every layer whose material starts below the
//     owning layer's bottom is included (resolve_object_band()), and an entry above the band has to exist
//     in the grid. `owning_layer` is named only when that entry's bottom hits the owning bottom within
//     tolerance, otherwise it stays -1.
[[nodiscard]] OrganicSupportMaterialSlab resolve_material_slab(
    const TreeSupportLayerGrid &grid, const OrganicSlabRequest &request);

// Raw object outlines of one grid, plus the two areas that are never printable. All in scaled coordinates.
struct OrganicSlabOutlines
{
    // One entry per grid layer, raw (un-offset) object outlines. May be null.
    const std::vector<Polygons> *outlines { nullptr };
    // Printable area limit, added to every layer's collision like calculateCollision() does. May be null.
    const Polygons              *machine_border { nullptr };
    // Support blockers, same index space as `outlines`. May be null.
    const std::vector<Polygons> *anti_overhang { nullptr };
};

// The area the material of [first_object_layer, last_object_layer] has to avoid, offset once by
// `radius + xy_distance` after the raw outlines of the whole band are unioned.
//
// Returns nullopt - never an empty polygon set - when the band cannot be answered: no outlines, an empty
// band, or a band reaching past the outlines. An empty result therefore always means "proven clear", which
// is the only meaning a caller may trust.
//
// `radius + xy_distance` is the clearance the caller passes, and the two parts come from different places:
//   - radius: TreeModelVolumes::collision_for_material_slab() passes ceilRadius(0, flag), the radius
//     rounding every collision query shares: 0 under the minimum flag, m_current_min_xy_dist_delta
//     (config.xy_distance minus xy_min_distance) under the configured one;
//   - xy_distance: the offset applied to the outline being processed. For the current mesh it is
//     m_current_min_xy_dist (= xy_min_distance) under either flag - the configured flag puts the delta
//     into the radius, so the two sum to config.xy_distance there. Each other mesh uses its own
//     support_xy_distance (plus that radius).
// The clearance is the one the query selects. What differs from getCollision() is the outlines, not the
// clearance: the raw outlines of every layer of the band (each offset once, by the same radius +
// xy_distance) instead of the graded clearance getCollision() folds in for the layers above a G layer top.
// Support material inside the band is at the same Z as the object, not diagonally below it.
[[nodiscard]] std::optional<Polygons> collision_for_material_slab(
    const OrganicSlabOutlines &outlines, LayerIndex first_object_layer, LayerIndex last_object_layer,
    coord_t radius, coord_t xy_distance);

// One already generated support layer that may share Z with an output stack.
struct OrganicSupportLayerRange
{
    double          bottom_z { 0. };
    double          print_z  { 0. };
    const Polygons *polygons { nullptr };
};

// The material of the support layers whose Z range really overlaps [bottom_z, top_z]. Layers that only
// touch the boundary are left out: they do not print in the same Z band, so they cannot be extruded twice.
[[nodiscard]] Polygons overlapping_support_material(
    const std::vector<OrganicSupportLayerRange> &layers, double bottom_z, double top_z);

enum class OrganicSlabVerdict
{
    // The planner produced no stack, so there was nothing to check.
    NotPlanned,
    // The material is inside the source layer it stands on, and clear of the object band with that
    // clearance, and of the other support material printed there.
    Safe,
    // The slab or the collision area could not be resolved. Nothing may be printed.
    Unprovable,
    // The material is not inside the source contact layer it claims to finish. Nothing may be printed.
    NotCoveredBySource,
    // The object material in the band leaves no material to print.
    ObjectCollision,
    // Other support material printed in the same Z band leaves no material to print.
    SupportOverlap,
    // A replacement stack would have to be clipped to print: part of the contact layer it claims to replace
    // has to stay, so the support would end at two different Zs under one overhang. The replacement is
    // refused and the contact layer stays whole, which widens the gap - never narrows it.
    ReplacementTrimmed,
};

struct OrganicSlabFilterResult
{
    OrganicSlabVerdict verdict { OrganicSlabVerdict::Unprovable };
    // Safe: the material clipped to the proven free area. Only ever smaller than the input.
    Polygons           material;
    // Fraction of the input material area that was removed, for the report. 0 when nothing was removed.
    double             removed_fraction { 0. };
};

// Check the material against the source layer, the object collision area and the other support material.
//
// `object_collision` is what collision_for_material_slab() returned: nullopt means the area could not be
// proven, which refuses the stack instead of printing it into a possibly occupied region.
//
// On Safe, `material` is the input minus both obstacles. The output is only ever a subset of the input, so
// coverage of the source layer survives, the Z plan is untouched and the air gap can only widen.
[[nodiscard]] OrganicSlabFilterResult filter_output_material(
    const Polygons &material, const Polygons &source_layer,
    const std::optional<Polygons> &object_collision, const Polygons &other_support);

} // namespace TreeSupport3D
} // namespace Slic3r

#endif // slic3r_OrganicSupportSlab_hpp
