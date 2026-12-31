// Tree supports by Thomas Rahm, losely based on Tree Supports by CuraEngine.
// Original source of Thomas Rahm's tree supports:
// https://github.com/ThomasRahm/CuraEngine
//
// Original CuraEngine copyright:
// Copyright (c) 2021 Ultimaker B.V.
// CuraEngine is released under the terms of the AGPLv3 or higher.

#ifndef slic3r_OrganicSupportOutputLayer_hpp
#define slic3r_OrganicSupportOutputLayer_hpp

#include "TreeSupportCommon.hpp"
#include "OrganicSupportSlab.hpp"

#include "libslic3r/Polygon.hpp"

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <vector>

namespace Slic3r {
namespace TreeSupport3D {

// The index spaces of an organic support print. They are distinct on purpose and are never interchanged.
//
//   G - index into TreeSupportLayerGrid::entries: the raft layers, then every object layer. Branch tips,
//       branch growth, the branch/collision volumes and TreeModelVolumes' per-layer caches all live here.
//       The grid is a verbatim copy of the object's sliced layers, so G is stable for the whole
//       generation and nothing in the output-layer code renumbers or inserts into it.
//   O - object layer index (TreeSupportLayerGrid::Entry::obj_layer_idx), -1 on a raft layer. It is the
//       identity of the object layer a G entry was built from.
//   P - index of an installed support output layer (SupportGeneratorLayer, later SupportLayer). P exists
//       only downstream of the planner: it is assigned when the output layers are installed in print_z
//       order and is never passed to TreeModelVolumes, never used as a grid lookup, and never written
//       back into SupportElementState::layer_idx.
//
// A top-local output layer is the one place where organic prints a support layer that is not an object
// layer: it finishes the air gap under an overhang. Its mapping back into G and O is carried here instead
// of being re-derived, so a consumer can tell which source slab it finishes and which grid entries bound
// that slab.
struct OrganicOutputLayerMapping
{
    // G of the grid entry whose top the lowest layer of the plan stands on. Its print_z is that layer's
    // bottom_z, so the plan is supported by that object layer instead of overhanging it. On a band layer
    // this is the band's lower fence `contact_layer - band_slabs`.
    LayerIndex source_layer_below { -1 };
    // G of the grid entry above the finished material: always `source_layer_below + 1` on a single-slab
    // plan, and the band's upper fence `contact_layer + 1` on a band layer (the band covers the source
    // slabs `source_layer_below + 1 .. source_layer_above - 1`). This is the upper bound of the material,
    // NOT necessarily the object layer that owns the overhang: when `support_top_z_distance` spans more
    // than one layer height, the overhang sits several entries further up the grid. Consumers must not
    // read this as the overhang's owning layer.
    LayerIndex source_layer_above { -1 };
    // O of the two entries above (TreeSupportLayerGrid::Entry::obj_layer_idx). Both are -1 on a raft layer;
    // a contact never stands on the raft contact as a top-local output layer, so a raft slab is never a
    // source slab in practice. `object_layer_above` inherits the caveat of `source_layer_above`: it is the
    // object layer directly above the slab, not the object layer the overhang belongs to.
    LayerIndex object_layer_below { -1 };
    LayerIndex object_layer_above { -1 };
    // The Z fence of the plan in the grid frame: [source_bottom_z, source_next_top_z] =
    // [grid.z(source_layer_below), grid.z(source_layer_above)]. On a band layer it spans the whole band
    // from its bottom fence to the grid top above the band. A finishing stack stands on that entry's top
    // (`source_next_top_z`) and reaches the requested gap Z above it: its material starts at the source
    // layer's top and ends inside the slab of the object layer above. A replacement stack stands on the
    // grid top one entry lower, which is the contact layer's own bottom (`source_next_top_z`): it spans the
    // contact layer's slab from there - that layer's material is what it prints, see `material_layer` -
    // and ends at the requested Z above the contact layer's top.
    double     source_bottom_z    { 0. };
    double     source_next_top_z  { 0. };
    // G of the grid entry that holds the material this stack prints. A finishing stack stands on that entry,
    // so it equals `source_layer_below`; a replacement stack spans the slab above it and therefore prints the
    // contact of `source_layer_below + 1`, whose own material is deducted from that layer after the exclusion
    // volumes have trimmed it and after the support layers are grouped, but before the bed area and the belt
    // floor trim it (see generate_support_areas() in TreeSupport3D.cpp). Read it instead of guessing the
    // contact layer from a print_z. A band layer spans several source slabs and leaves this -1: use
    // `material_first` / `material_last` instead.
    LayerIndex material_layer { -1 };
    // A slab may need more than one output layer: material thicker than the support profile's maximum
    // layer height has to be split. `plan_index` is this layer's position in that plan, counted up from
    // the bottom, and `plan_size` is the number of layers the plan holds. Only `plan_index == 0` stands
    // on `source_layer_below`; every other layer stands on the print_z of the layer before it, so its
    // bottom_z is an output-layer top and not a grid Z.
    size_t     plan_index { 0 };
    size_t     plan_size  { 1 };
    // Graded top-interface band (plan_top_interface_band()): a single-layer plan is not a band and
    // leaves `band_slabs` 0, `band_index` 0 and `band_size` 1. On a band layer:
    //   `band_slabs`      M, the number of source slabs the band covers
    //                     (`source_layer_below + 1 .. source_layer_above - 1`);
    //   `band_index`      the layer's position in the band, counted up from the bottom;
    //   `band_size`       N, the number of output layers of the band;
    //   `material_first`, `material_last`  the lowest and highest source slab (G) whose Z span overlaps
    //                     this layer's Z range. A band layer may straddle several source slabs; a layer
    //                     whose Z range lies entirely above the highest source slab overlaps none and
    //                     leaves both at -1, which an installer must read as "no material", not guess.
    size_t     band_slabs     { 0 };
    size_t     band_index     { 0 };
    size_t     band_size      { 1 };
    LayerIndex material_first { -1 };
    LayerIndex material_last  { -1 };
};

// A support layer that prints between two object layers. `height` is the material thickness it really
// prints over - it reaches SupportLayer::height, Flow::with_height() and ExtrusionPath::height - and
// `polygons` is the real contact area carried over from the object slot below, never an empty Z-only
// placeholder.
struct OrganicSupportOutputLayer
{
    double                   bottom_z { 0. };
    double                   print_z  { 0. };
    double                   height   { 0. };
    Polygons                 polygons;
    OrganicOutputLayerMapping mapping;
};

// What became of one top contact area whose requested gap Z does not end on a grid layer top.
enum class TopLocalOutputLayerResult
{
    None,        // the gap already ends on a grid top; no output layer is needed
    Added,       // the output layers finish the requested Z
    Refused,     // the remainder cannot be printed as a layer of its own on this profile, or the plan is
                 // not self-consistent. The contact then stays on the whole grid layer below, so the
                 // printed gap is wider than requested - never narrower. A refusal is reported, never
                 // rounded into the request.
    Conflicted,  // a planned layer would share a print_z with an installed layer of another bottom or
                 // height, or sit within EPSILON of one: the two would be grouped downstream and either be
                 // lifted (narrowing the gap) or silently lose one material. Nothing of the plan is
                 // installed.
    NoMaterial   // the material is empty or does not come from the slab the plan names. No empty Z-only
                 // layer is ever installed for it.
};

// Why a plan produced no layer (with result None) or refused to (with result Refused). A refusal always
// widens the printed gap; it never narrows it and it never moves an object layer.
enum class TopLocalRefusalReason
{
    None,
    // None: the contact layer is no grid entry, or it is the topmost one, which has no entry above it to
    // bound the slab and to name as `source_layer_above`.
    OutsideGrid,
    // None: the requested Z is not above the contact layer's top, so the gap already ends on a grid top.
    OnGridTop,
    // Refused: the requested Z is at or above the next grid top, including within EPSILON below it. Such a
    // layer would reach into the object layer above, or be grouped with the layer printed at that top and
    // lifted by the support layer grouping, which narrows the gap.
    CrossesNextGridTop,
    // Refused: the slab stands on a raft layer (`obj_layer_idx < 0`), or a graded band contains one
    // anywhere between its lower fence and its contact layer. The raft-to-object gap belongs to the raft
    // contact, and a raft layer owns no object layer to map an output layer onto.
    NotAnObjectLayer,
    // Refused: the material to print is thinner than `min_layer_height`. Splitting can only make the
    // pieces thinner, so no plan exists; ending the support higher would narrow the gap, which a refusal
    // never does.
    BelowMinHeight,
    // Refused: no count of equal layers puts every height inside [min_layer_height, max_height].
    InfeasibleSplit,
    // Refused: a replacement layer would land exactly on the object layer top it spans over. That layer is
    // printed by the object, and the support layer grouping would fold the two together, so there is no
    // self-consistent Z to print at.
    LayerOnGridTop,
    // Refused: an internal boundary of a graded band lands within EPSILON of a grid layer top. That Z is a
    // print_z of the object (or of a support layer printed on the grid), and the support layer grouping
    // would fold the two together, so the boundary's height could not be trusted. The boundary is never
    // nudged off the top: the plan is refused and the gap stays wider.
    BoundaryOnGridTop,
    // Refused: the band heights stopped being non-increasing beyond kGradedGuard. The chosen step and the
    // micron flooring make this unreachable; it is a defensive assertion, and a plan that failed it would
    // not be the graded shape it promises, so it is refused rather than re-sorted.
    NotMonotone,
    // Refused: an input (contact_top_z, min_height or max_height) is not finite. A NaN compares false
    // against every bound and would slip through the feasibility checks; infinity is not a printable
    // height. plan_top_interface_band() therefore requires finite arguments.
    NonFinite,
};

// Where the material of a top-local stack comes from.
enum class OrganicTopLocalPlacement
{
    // The stack stands on a grid top and finishes the part of the gap above it. Nothing already planned is
    // touched: this is the plain case and the shape the feature has always had.
    FinishGap,
    // The gap above the contact layer is thinner than the profile can print. The stack instead starts at
    // the contact layer's bottom - the top of the grid layer below it - and claims that layer's material:
    // the contact layer gives the footprint up and the stack prints it, plus the material it adds, at its
    // own Zs. The printed gap is the requested one and never narrower, and the same material is never
    // printed twice.
    ReplaceContactSlab,
};

// The Z plan of the support layers that finish one air gap. It decides boundaries, heights, P order and
// the G/O mapping and nothing else: the polygons are the caller's to assign, because where the material
// comes from (a source slice, a branch polygon, a copy of the slab below) is a separate decision.
//
// The plan is the coarsest legal split of the material the gap leaves: the count is
// `ceil(remainder / max_height)`, the one with the fewest and thickest layers and therefore the one that
// fits `min_height` whenever any split does. More, thinner layers would only be printable when the
// minimum allowed it, and would add Z moves for nothing.
//
// Every height bound is checked with EPSILON (0.1 micron) of tolerance: the bounds are sums of doubles,
// and at print resolution the slack has no practical effect.
//
// The plan never lowers `min_layer_height`, never raises the support top above the requested Z, never
// writes `grid` and never touches an object layer.
struct OrganicTopLocalPlan
{
    TopLocalOutputLayerResult result  { TopLocalOutputLayerResult::None };
    TopLocalRefusalReason     refusal { TopLocalRefusalReason::None };
    // Which slab the plan stands on and where its material comes from; see plan_top_local_layers() and
    // plan_top_local_layers_replacing_contact().
    OrganicTopLocalPlacement  placement { OrganicTopLocalPlacement::FinishGap };
    // P order: ascending print_z, contiguous, every height inside [min_height, max_height] (within
    // EPSILON), or only bounded below when `max_height` is not positive. `layers.front().bottom_z` is the
    // source grid top, `layers.back().print_z` the requested Z floored to the micron. Empty unless
    // `result == Added`.
    std::vector<OrganicSupportOutputLayer> layers;
};

// Plan the support layers that finish the air gap whose top is `contact_top_z` and whose material stands
// on `contact_layer`. `contact_top_z` is where the support may end - the overhang's owning object layer
// bottom minus `support_top_z_distance` - and the material spans from the contact layer's top up to it.
//
// Contract:
//   - `contact_top_z` is floored to the micron, so the printed gap may grow by less than a micron and can
//     never shrink.
//   - the material is split into `ceil(remainder / max_height)` equally high layers. Every layer is a real
//     layer with a height in [min_height, max_height]. A remainder that is thinner than `min_height`, or
//     that no equal split can fit into both bounds of, is Refused and yields no layers: the only legal
//     reactions to an unprintable remainder are to widen the gap or to report it, never to print a layer
//     the profile cannot print and never to end the support higher.
//   - a requested Z at or within EPSILON below the next grid top is Refused: the support layer grouping
//     would move it up onto that top and narrow the gap.
//   - a contact layer outside the grid or the topmost entry (no next entry above it) is a no-op, and a
//     contact layer that is a raft layer is Refused; neither yields layers.
//   - `max_height <= 0` or `+infinity` means "no maximum is known": the whole remainder becomes a single
//     layer of the support, the same shape the single-layer entry has always produced. The minimum still
//     applies, so a remainder thinner than `min_height` is Refused rather than printed as one thin layer.
//   - a NaN bound is a caller bug, not an input: a NaN compares false against everything, so that bound is
//     not enforced and the plan is produced as if it were absent. The planner does not validate it -
//     production values come from SlicingParameters, which never produce NaN. Pass a non-positive maximum
//     to say "no maximum", never NaN.
//
// The grid is read only: G and O are recorded in the mapping, no entry is added, moved or rewritten, and
// no object layer is touched.
[[nodiscard]] OrganicTopLocalPlan plan_top_local_layers(
    const TreeSupportLayerGrid &grid, LayerIndex contact_layer, double contact_top_z,
    double min_height, double max_height);

// The same Z plan, one grid entry lower: the stack stands on the grid top *below* the contact layer and
// reaches the requested Z from there, so its material starts one object layer lower than the contact
// layer's own slab. That is the only legal way to an exact gap whose remainder above the contact layer is
// thinner than `min_layer_height`: the material to print then spans a whole layer height plus that
// remainder, and a whole layer height is printable.
//
// This is a replacement, not an addition. The contact layer `contact_layer` gives up the material the stack
// prints (the caller removes exactly the installed material from that layer), so the two never print the
// same footprint. The contract of plan_top_local_layers() holds otherwise: the top is the requested Z
// floored to the micron, every layer is inside [min_layer_height, max_height], EPSILON-grouped boundaries
// are refused before the plan is made, the grid is only read, and no object layer moves.
//
// Refusals beyond those of plan_top_local_layers():
//   - OutsideGrid when there is no grid entry below the contact layer, or the entry below is a raft layer
//     (a raft top owns no object material to replace);
//   - LayerOnGridTop when a planned boundary would land on the contact layer's own top. That Z is printed by
//     the object layer the stack spans, and the support layer grouping would fold the two together, so the
//     layer's height could not be trusted.
//
// The caller must check the result against the object material of the band it now spans - one object layer
// more than a finishing plan would - before installing it; the plan alone proves nothing about collisions.
//
// Precondition on the support profile: the replacement stack's lowest layer is carried by the support
// material of the object layer below the contact layer. That material is a whole interface layer of the
// contact face only when `support_interface_top_layers >= 2`: generate_interface_layers() prints
// `support_interface_top_layers - 1` top interface layers in organic mode, so only then is the layer below
// the contact layer an interface layer. With `support_interface_top_layers <= 1` the carrier is usually
// only the branch section, the stack's material is clipped at the intersection with it and
// check_top_local_post_trim() finds diff(printable_claim, printed) non-empty: the whole stack is withdrawn
// and the gap widens. That is safe and reported as a withdrawal warning, but the exact gap is not printed
// there. The check is not relaxed for it.
[[nodiscard]] OrganicTopLocalPlan plan_top_local_layers_replacing_contact(
    const TreeSupportLayerGrid &grid, LayerIndex contact_layer, double contact_top_z,
    double min_height, double max_height);

// How plan_top_interface_band() chooses the heights of a top-interface band when more than one split of
// its material is legal.
enum class OrganicBandHeightMode
{
    // Every layer is D / N high: the equal split, the shape the single-layer planner produces.
    Equal,
    // A2: arithmetic heights, non-increasing from the bottom up, with the step capped at kGradedStepCap.
    Graded,
    // A1: arithmetic heights, non-increasing from the bottom up, using the widest step the height bounds
    // allow. The bottom layer reaches (almost) max_height and the top one (almost) min_height.
    Saturate,
};

// Largest height difference between two adjacent layers of a Graded band, mm per layer: the bottom
// layer is at most this much thicker than the one above it. The graded rule's chosen default; it keeps
// the Flow change from layer to layer gentle instead of jumping to the full range.
inline constexpr double kGradedStepCap = 0.02;

// Guard of the graded heights, mm: two micron cells, the resolution floor_micron() rounds to. It is
// subtracted from the widest legal gradient so that micron flooring cannot push a height over
// max_height or under min_height, and it is the tolerance of the monotonicity check (an equal split may
// differ by one micron between adjacent layers after flooring).
inline constexpr double kGradedGuard = 2e-6;

// One roof a top-interface band could be planned from, as the planner's caller sees it: the roof part
// sits on grid entry `layer_idx`, was generated at distance `dtt_roof` from the contact layer (0 is the
// contact roof itself), and its area is `polygons`. `band_slabs_for_roof()` derives M from a placement's
// roof list.
struct OrganicBandRoof
{
    LayerIndex      layer_idx { -1 };
    size_t          dtt_roof { 0 };
    const Polygons *polygons { nullptr };
};

// Count M, the consecutive source slabs of the graded top-interface band that belongs to
// `contact_roof`, walking dtt = 0, 1, ... while the chain is present, up to `band_slab_limit`.
//
// One Placement holds the roofs of every overhang part of one overhang layer: sample_overhang_area()
// is called once per part, and the parts' dtt chains can end at different depths. A roof continues the
// chain only when it belongs to the same part - it sits on the layer `contact_roof.layer_idx - dtt`
// and its polygons overlap the contact roof's. The parts come from union_ex() and are disjoint, while
// one part's roofs are nested subsets of its contact roof, so the overlap test identifies the part.
// Roofs of another part are ignored rather than overstating M: a band that covered a source slab its
// own part has no roof on would take material from a slab that never held this overhang (or refuse a
// band that could have been planned). A chain that breaks before `band_slab_limit` yields the shorter
// M; a non-empty contact roof with no further roof gives 1.
[[nodiscard]] size_t band_slabs_for_roof(const std::vector<OrganicBandRoof> &roofs,
                                         const OrganicBandRoof &contact_roof, size_t band_slab_limit);

// The Z plan of a top-interface band: the support layers that print the material of the source slabs
// `contact_layer - band_slabs + 1 .. contact_layer` between the grid top below them and the requested
// top Z. Like OrganicTopLocalPlan it decides boundaries, heights, the G/O mapping and the P order only;
// the polygons are the caller's.
//
// `band_slabs` (M) is the number of source slabs the band covers and `out_layers` (N) the number of
// output layers. The graded rules are designed for N == M - a band does not add interface layers - but
// the arithmetic only needs N >= 1. The band spans [band_bottom_z, band_top_z] with
// band_bottom_z = grid.z(contact_layer - M) and band_top_z = floor_micron(contact_top_z).
//
// The plan is legal exactly when N * min_height <= D <= N * max_height, D = band_top_z - band_bottom_z,
// with a non-positive maximum meaning "no maximum". Inside that domain the ideal heights are:
//   Equal    - D / N;
//   Graded   - arithmetic, non-increasing bottom to top, step min(s_max, kGradedStepCap);
//   Saturate - arithmetic, non-increasing bottom to top, step s_max;
// where s_max = max(0, (2 * min(max_height - D / N, D / N - min_height) - kGradedGuard) / (N - 1)).
// A step below kGradedGuard degenerates to 0, as do N == 1, a mean on either bound and a non-positive
// maximum: the plan is then the equal split.
//
// Only the internal boundaries are floored to the micron; the top boundary is band_top_z itself, so the
// heights sum to D exactly and the requested gap is never narrowed. The plan is accepted only if every
// height is printable, no internal boundary lands within EPSILON of any grid layer top (the downstream
// support layer grouping would fold the two together) and the heights stay non-increasing within
// kGradedGuard. A refusal yields no layers, never a repaired number: the caller falls back to the
// single-layer plans, which leave the gap wider and never narrower.
//
// The grid is read only: G and O are recorded in the mapping, no entry is added, moved or rewritten,
// and no object layer is touched.
struct OrganicInterfaceBandPlan
{
    TopLocalOutputLayerResult result  { TopLocalOutputLayerResult::None };
    TopLocalRefusalReason     refusal { TopLocalRefusalReason::None };
    // G of the contact layer: the topmost source slab of the band.
    LayerIndex                contact_layer { -1 };
    // M: number of source slabs the band covers (contact_layer - band_slabs + 1 .. contact_layer).
    size_t                    band_slabs { 0 };
    // N: number of output layers of the plan.
    size_t                    out_layers { 0 };
    // The band's Z fence: band_bottom_z = grid.z(contact_layer - band_slabs), band_top_z =
    // floor_micron(contact_top_z).
    double                    band_bottom_z { 0. };
    double                    band_top_z { 0. };
    // The ideal height decrement between adjacent layers, mm. 0. means the plan is an equal split: mode
    // Equal and every degenerate case of the graded rule end here, so `step > 0` is the "graded" flag.
    double                    step { 0. };
    // P order: ascending print_z, contiguous, bottom-up. Empty unless `result == Added`.
    std::vector<OrganicSupportOutputLayer> layers;
};

// Plan the output layers of a top-interface band: the source slabs `contact_layer - band_slabs + 1 ..
// contact_layer` (M = band_slabs slabs) are re-split into `out_layers` (N) support layers that fill the
// band from `A = grid.z(contact_layer - band_slabs)` up to `T = floor_micron(contact_top_z)`.
//
// Contract:
//   - `contact_layer` and the band fences must lie in the grid: `contact_layer - band_slabs >= 0` and
//     `contact_layer + 1 < grid.size()`, and every entry `contact_layer - band_slabs .. contact_layer`
//     must be an object layer. A raft layer anywhere in the band (the fence below it included) is
//     Refused as NotAnObjectLayer; an index outside the grid is Refused as OutsideGrid; `out_layers == 0`
//     is Refused as InfeasibleSplit.
//   - with `T = floor_micron(contact_top_z)`, `T > grid.z(contact_layer) + EPSILON` is required: otherwise
//     the requested gap already ends on the contact layer's top and the result is None (OnGridTop) with
//     no layers. A `T` at or within EPSILON below `grid.z(contact_layer + 1)` is Refused as
//     CrossesNextGridTop, exactly as plan_top_local_layers() refuses it: the grouping would lift the
//     band onto that top and narrow the gap.
//   - any non-finite input is Refused as NonFinite. Unlike plan_top_local_layers(), this planner does not
//     read +infinity as "no maximum": pass a non-positive maximum for that.
//   - `D = T - A`, `mean = D / N`. A split exists exactly when `N * min_height <= D <= N * max_height`
//     (no upper bound when `max_height <= EPSILON`). Below the minimum is Refused as BelowMinHeight, above
//     the maximum as InfeasibleSplit; gradient and equal split share the domain.
//   - the ideal heights follow `mode` and the degenerate cases documented on OrganicInterfaceBandPlan:
//     `mode == Equal`, `N == 1`, `mean` on either bound, `max_height <= EPSILON` or a step below
//     kGradedGuard all produce the equal split `D / N` and `step == 0`.
//   - internal boundaries `b[i] = floor_micron(A + sum_{j <= i} h[j])` for `i = 1 .. N-1`; `b[N] = T`
//     exactly. So `sum(height) == D` and the top layer ends on `T`, never a micron above it.
//   - every layer is accepted fail-closed in order: `height <= EPSILON` or over `max_height + EPSILON`
//     is Refused as InfeasibleSplit, `height < min_height - EPSILON` as BelowMinHeight, an internal
//     boundary within EPSILON of any grid top as BoundaryOnGridTop, and `height > previous + kGradedGuard`
//     as NotMonotone. Nothing is rounded into shape: a refused plan yields no layers.
//   - each layer's mapping names the band (`band_slabs`, `band_index`, `band_size`), keeps
//     `source_layer_below = contact_layer - band_slabs` and `source_layer_above = contact_layer + 1`,
//     carries `plan_index`/`plan_size` and the source-slab range `material_first .. material_last` its
//     Z range overlaps (both -1 for a layer entirely above the highest source slab). Such a layer is
//     still emitted when the Z arithmetic is legal: the planner decides the shape, not the material.
//     check_and_install_top_interface_band() refuses the whole band as NoMaterial for it, so an
//     installed band layer always names a source slab.
//   - the grid is only read: no entry is added, moved or rewritten and no object layer is touched.
[[nodiscard]] OrganicInterfaceBandPlan plan_top_interface_band(
    const TreeSupportLayerGrid &grid, LayerIndex contact_layer, size_t band_slabs, size_t out_layers,
    double contact_top_z, double min_height, double max_height, OrganicBandHeightMode mode);

// The real material one output-layer stack prints, traced back to the support layer it stands on.
//
// The plan decides the Z boundaries and the order; it deliberately carries no polygons, because where
// the material comes from is a separate decision. A top-local stack finishes one source slab, so its
// material is the part of the contact area that the source slab's support layer really holds: a roof
// that grew past the layer it belongs to must not print air above the layer's edge, and a source layer
// that was reduced (or that organic_draw_branches() extended with another roof) decides the result.
//
// `source_layer_below` must be the G entry whose top the stack stands on. It is checked against the
// plan's own mapping, so the traceability survives all the way to the installation instead of being a
// comment on the call site.
struct OrganicOutputLayerMaterial
{
    Polygons   polygons;
    LayerIndex source_layer_below { -1 };
};

// The material a finishing stack may claim: `contact_area` clipped to the source layer's final
// polygons. Returns empty when either side is empty, which the installer turns into NoMaterial rather
// than an empty output layer.
Polygons top_local_output_material(const Polygons &contact_area, const Polygons &source_layer);

// Install every layer of `plan` into `layers`, keyed by print_z so that iterating the map is the P
// order. `layers` may already hold output layers of other contact areas.
//
// The installation is all-or-nothing: the plan and the material are validated first, and only when every
// layer passes is anything inserted.
//
//   Added      - every layer of the plan is installed. Its mapping (G, O, the slab Zs and P order) is
//                kept verbatim on the installed entry, so a consumer can still tell which slab the
//                layer finishes. Two plans that agree on bottom_z and height merge their polygons into
//                one layer, which is the only legal merge: same slab, same thickness.
//   None / Refused - the plan produced nothing. No layer is installed.
//   NoMaterial - `material.polygons` is empty or `material.source_layer_below` is not the plan's slab.
//                No layer is installed, and no empty Z-only placeholder ever is.
//   Conflicted - a planned layer shares its print_z with an installed layer of a different bottom_z or
//                height, or lies within EPSILON (the downstream layer-grouping tolerance) of an
//                installed one, or disagrees with the installed layer's mapping. Nothing of this plan
//                is installed, so the stack never ends up half built.
//
// A plan that is not self-consistent (print_z != bottom_z + height, non-contiguous layers, wrong
// plan_index / plan_size, layers within EPSILON of each other) is refused instead of being repaired:
// the downstream grouping would otherwise lift one of them and narrow the gap.
[[nodiscard]] TopLocalOutputLayerResult add_top_local_output_layers(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material);

// What checking and installing one planned stack produced. `install` is what add_top_local_output_layers()
// returned (or Refused when the check itself rejected the stack); `verdict` says why the check rejected it
// and `removed_fraction` how much of the candidate material the conservative clearance removed on the way.
struct OrganicSlabInstallResult
{
    TopLocalOutputLayerResult install { TopLocalOutputLayerResult::Refused };
    OrganicSlabVerdict        verdict { OrganicSlabVerdict::Unprovable };
    double                    removed_fraction { 0. };
    // Added: the material this stack claimed. A replacement stack's caller removes exactly this from the
    // contact layer it takes over, so the ledger stays exact instead of "roughly the same footprint".
    Polygons                  material;
};

// One installed stack, as the post-trim account sees it.
//
// The trims run after the installation and are per layer: the exclusion volumes take the layer's own Z
// range, the bed area and the belt floor take its print_z. So the layers a stack prints and the contact
// layer it replaced can be cut in different places. Whatever the stack claimed but no longer prints is
// material nobody prints, because the contact layer gave the claim up - unless that layer takes it back.
struct OrganicPostTrimStack
{
    // The material the stack took over from its contact layer. Empty for a stack that only adds material
    // above the contact layer: such a stack borrows nothing, so withdrawing it can only widen the air gap.
    Polygons claimed;
    // What the stack's layers still print after every trim.
    Polygons printed;
    // What the contact layer's own trims remove - the exclusion volumes of its Z range and the belt floor at
    // its print_z. The contact layer cannot print this material, so it is never handed back.
    Polygons contact_excluded;
    // Stacks that print one merged output layer carry the same id: their polygons are one set, so one of
    // them cannot be withdrawn without the others. The caller numbers the groups; two stacks only share a
    // group when they really share a layer.
    size_t   layer_group { 0 };
    // Every layer of the stack is carried by material printed directly below it and clipped to it. The
    // lowest layer of a top-interface band is only proved to exist (it is the same kind of material as the
    // interface layer it replaces, which spans the branch tips below it and is never held to being covered
    // by them). False when that material could not be found: "cannot prove" then counts as "not carried",
    // never as "nothing to clip".
    bool     carried { true };
    // No other installed stack prints into the same space: the same Z band with an overlapping footprint, or
    // a merged output layer one of them clears. The install-time check could only see the support material
    // that existed before this round, so two layers planned over different slabs - each self-consistent on
    // its own - can still overlap. Read as "the stack was proved alone", never as "the stack is alone".
    bool     clear_of_others { true };
    // The stack replaces its contact layer's material, so that layer gave the claim up.
    bool     replaces { false };

    // A top-interface band (check_and_install_top_interface_band()) is accounted for as one stack per
    // source slab: `claimed` is that slab's claim_k, `printed` the band material its claim is compared
    // against, `contact_excluded` the source layer's own trim mask, `replaces` true, and every slab of
    // the band carries the band's `layer_group`. The band's layers stand on each other, so sharing the
    // group withdraws the whole band at once, and each source layer still takes back only its own claim.
};

// What the post-trim account decided for one installed stack.
struct OrganicPostTrimAccount
{
    // The stack keeps printing: every part of its claim that the contact layer could still print is printed
    // by the stack itself, so the two layers together print the claim exactly once.
    bool     keeps { true };
    // !keeps: the whole claim the contact layer can print - not only the part the stack lost - so that the
    // layer prints its top again. It is already inside the bed area and outside `contact_excluded`, so the
    // caller only unions it into that layer: restoring more would print inside a trim, restoring less would
    // lose material, and restoring `printed` as well as the rest would print it twice.
    Polygons contact_restore;
};

// Check the installed stacks against the trims. `bed_area` is the printable area - material outside it is
// printed by no layer, so it is neither lost nor duplicated.
//
// `bed_area` contract: an empty bed_area means "no printable area", not "no limit", and fails closed -
// every stack is reported with keeps == false and an empty contact_restore, replacement or additive,
// whatever its proof flags say. Nothing of a claim is printable, so nothing is handed back either.
//
// A stack is withdrawn when it cannot prove the layer below carries it, when another installed stack prints
// into the same space, or when a replacement prints less than the contact layer could - whether or not it
// replaces anything. With it goes every stack that shares an output layer, because clearing one merged layer
// clears what the others print in it. Each withdrawn stack still settles its own claim: a replacement hands
// the whole printable claim back to its contact layer, an additive stack hands back nothing (it borrowed
// nothing) and only leaves a wider gap. A replacement stack also depends on the profile's
// `support_interface_top_layers >= 2` (see plan_top_local_layers_replacing_contact()): with fewer interface
// layers its carrier under the contact layer is usually only the branch section, so this check withdraws
// it.
[[nodiscard]] std::vector<OrganicPostTrimAccount> check_top_local_post_trim(
    const std::vector<OrganicPostTrimStack> &stacks, const Polygons &bed_area);

// Gate one planned stack behind the conservative slab check, then install it:
//
//   1. the slab has to be complete (see resolve_material_slab()) - a nominal bottom below the physical
//      bottom, a physical layer under the profile minimum or a band that leaves the grid refuses the stack;
//   2. the material has to lie inside `source_material`, the final polygons of the contact layer it claims;
//   3. the material is clipped to the area the object's material in the band leaves free, and to the area
//      the support material printed in the same Z band leaves free. `object_collision` must be the answer of
//      collision_for_material_slab(); nullopt means the band could not be queried and refuses the stack.
//
// The installed material is only ever a subset of the candidate material: coverage of the source layer is
// preserved, the Z plan is untouched, and the air gap can only widen. A stack that leaves nothing to print
// is refused as a whole - never installed half, and never installed as an empty Z-only layer.
//
// `replaces_source_material` marks a plan that takes its contact layer over (plan_top_local_layers_replacing
// _contact()). Such a stack is fail-closed: any clipping at all refuses it, because the part that would have
// to stay behind keeps printing at the contact layer's own top and the support would end at two Zs under one
// overhang. `other_support` must already exclude the material the stack claims, so the contact layer it
// replaces is not counted as a conflict with itself.
[[nodiscard]] OrganicSlabInstallResult check_and_install_top_local_stack(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material, const Polygons &source_material,
    const OrganicSupportMaterialSlab &slab, const std::optional<Polygons> &object_collision,
    const Polygons &other_support, bool replaces_source_material = false);

// One source layer of a top-interface band: the grid entry the band prints its material from, and what
// that layer still holds for this band. The band installer takes the source layers explicitly for the
// same reason the single-slab installer takes `source_material` explicitly: the ledger, not this unit,
// decides what is still unclaimed. The caller lists the band's source slabs in ascending G,
// `source_layer_below + 1 .. contact_layer`, one entry per slab.
struct OrganicBandSourceSlab
{
    // G of the source slab: the band's k-th source slab, `source_layer_below + 1 + k`. A layer that is not
    // one (or a raft entry) makes the band unprovable.
    LayerIndex      grid_layer { -1 };
    // The source layer's own polygon set, as the caller's `other_support` entries point at it, or null.
    // When it is set, the installer drops the matching entries from `other_support`: a band's own source
    // layers are what the band prints from, never a conflict with itself. A caller that already leaves
    // them out of `other_support` passes null.
    const Polygons *layer_polygons { nullptr };
    // What the source layer still holds: `unclaimed(source_k)`, its final polygons minus everything
    // earlier stacks claimed from it. Empty when nothing is left for this band.
    Polygons        unclaimed;
};

// The material a top-interface band claims from one source layer. `material` is inside
// `unclaimed(source_k)` and therefore inside `source_k`; the caller removes exactly this from the source
// layer, the same way it removes a replacement stack's claim. Claims of different source slabs name
// different layers and are booked separately; a layer's printed material is split over the source slabs
// its Z range overlaps, so no part of it is claimed twice.
struct OrganicBandClaim
{
    LayerIndex grid_layer { -1 }; // G of the source slab the claim is booked on
    Polygons   material;          // claim_k
};

// Answers the object collision area of the object-layer band [first_object_layer, last_object_layer],
// exactly as TreeModelVolumes::collision_for_material_slab() does: nullopt when the band cannot be
// answered (no outlines, band outside the outlines...), an empty result only when the band is proven
// clear. The band installer asks once per band layer, for that layer's own object-layer band.
using OrganicSlabCollisionQuery =
    std::function<std::optional<Polygons>(LayerIndex first_object_layer, LayerIndex last_object_layer)>;

// What checking and installing one planned top-interface band produced.
//
// The band is installed all or nothing: it is one overhang held by one contact face, so a band that
// cannot print every one of its layers whole would hold the overhang at two different tops. Nothing is
// inserted into the output-layer map unless `install == Added`; `layers_polygons` and `claims` are only
// filled then.
struct OrganicBandInstallResult
{
    // Added: every layer of the band is installed. None: the plan asked for no layers (the gap already
    // ends on a grid top). Refused: a layer failed its conservative check, or the plan's band mapping is
    // not self-consistent. NoMaterial: a layer has no material to print - its mapping names no source
    // slab, the contact face is empty, or nothing is left of the source slabs it overlaps. Conflicted: a
    // layer would share its print_z with an installed layer that prints a different plan (bottom_z,
    // height or mapping), or lies within EPSILON of one. The last two come from the same validation the
    // single-slab installer uses, so a band and a single-slab stack see the same rules.
    TopLocalOutputLayerResult install { TopLocalOutputLayerResult::Refused };
    // Why the band as a whole was refused: NotPlanned when the plan was not Added, Safe when every layer
    // passed its check (`install` then says Added, Conflicted, or Refused for an inconsistent plan),
    // otherwise the verdict of the first layer that failed. ReplacementTrimmed marks the band's top
    // layer - its contact face - being clipped: like a replacement stack the band is fail-closed at the
    // face, because the clipped part would keep printing at another Z under the same overhang.
    OrganicSlabVerdict verdict { OrganicSlabVerdict::Unprovable };
    // Per layer, in the plan's order (ascending print_z): what that layer's check decided. Layers the
    // check never reached stay Unprovable: nothing was proven for them. Empty only when the plan was
    // not Added or its band mapping was not self-consistent.
    std::vector<OrganicSlabVerdict> verdicts;
    // Per layer: the fraction of that layer's candidate material the conservative clearance removed.
    std::vector<double> removed_fraction;
    // Added only: the material each layer prints (P_i), in the plan's order.
    std::vector<Polygons> layers_polygons;
    // Added only: the material claimed from each source slab, in the order of `sources` (ascending G).
    std::vector<OrganicBandClaim> claims;
};

// Gate one planned top-interface band behind the conservative checks and install all of its layers:
//
//   1. the plan must be a self-consistent band: `plan.layers` holds `plan.out_layers` layers whose
//      mapping names the same band (source_layer_below = contact_layer - band_slabs, source_layer_above =
//      contact_layer + 1, band_slabs, band_index = i, band_size = N), `sources` lists exactly the band's
//      source slabs in ascending G and every one of them is an object layer of the grid;
//   2. the base material is the contact face: `contact_area` clipped to what the topmost source slab
//      still holds (top_local_output_material()). An empty face is NoMaterial - never an empty layer;
//   3. per layer i, bottom up:
//        - its mapping names the source slabs it prints from (`material_first .. material_last`). Both
//          -1 means its Z range lies above every source slab: no material, NoMaterial, whole band refused;
//        - the candidate is the contact face clipped to the union of those slabs' unclaimed material;
//        - the object band is resolve_object_band(grid, source_layer_below + 1, layer.bottom_z,
//          layer.print_z + gap): the same scan and tolerance a slab uses, with the owning-bottom
//          criterion at this layer's top. A band that is empty or does not close, and a collision area
//          that cannot be answered, is Unprovable and refuses the whole band;
//        - the other support material is `other_support` restricted to the layer's Z range. The band's
//          own source layers are not obstacles: the material they still hold is what the band prints
//          from, and the part the band claims is deducted from them once the band is installed. An entry
//          of `other_support` that is one of the source layers (matched by `layer_polygons`) is dropped
//          here; a caller that already leaves them out passes null there. The source layers' unclaimed
//          remainder is not added as an obstacle either: it is `unclaimed(source_k) - claim_k`, and
//          every claim already contains `P_i ∩ unclaimed(source_k)`, so it is disjoint from every
//          layer's printed material by construction. Adding the unclaimed material itself would clip
//          each candidate to nothing, because the candidate is inside it.
//        - filter_output_material() clips the candidate to the proven free area. A layer that is not
//          Safe refuses the whole band. The top layer is the contact face: any clipping of it
//          (`removed_fraction > 0`) refuses the whole band as ReplacementTrimmed, because the part left
//          behind would keep printing at another Z. Below it clipping only ever removes material;
//   4. claims: for every source slab k, `claim_k` is the union over the layers whose Z range overlaps k
//      of `P_i ∩ unclaimed(source_k)`. Each claim is inside its source slab and inside the unclaimed
//      remainder, and together the layers print each claimed part once;
//   5. installation goes through the same validation and merge rules as a single-slab stack
//      (add_top_local_output_layers()): a print_z already installed is legal only for the same plan
//      (boundaries, thickness, mapping including the band fields), which merges the polygons; a print_z
//      within EPSILON of an installed one, or an installed layer of a different plan, is Conflicted and
//      nothing is installed.
//
// Everything is read only until step 5. The grid is never written and no object layer is touched.
[[nodiscard]] OrganicBandInstallResult check_and_install_top_interface_band(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicInterfaceBandPlan &plan,
    const TreeSupportLayerGrid &grid, const Polygons &contact_area,
    const std::vector<OrganicBandSourceSlab> &sources, double gap,
    const OrganicSlabCollisionQuery &collision_query,
    const std::vector<OrganicSupportLayerRange> &other_support);

} // namespace TreeSupport3D
} // namespace Slic3r

#endif // slic3r_OrganicSupportOutputLayer_hpp
