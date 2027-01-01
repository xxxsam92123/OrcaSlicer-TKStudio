#include "OrganicSupportOutputLayer.hpp"

#include "TreeSupportCommon.hpp"
#include "OrganicSupportSlab.hpp"

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace Slic3r {
namespace TreeSupport3D {

namespace {

// A layer boundary floored to the micron the machine's Z axis resolves. Flooring only lowers a boundary,
// so it can only widen the air gap: a value that needs a fraction of a micron more than the request is
// not rounded up onto it.
double floor_micron(const double z)
{
    return std::floor(z * 1e6) / 1e6;
}

// The common Z arithmetic of both placements. `contact_layer` is the grid entry whose material the plan
// prints: `source_layer` when the stack stands on it, `source_layer + 1` when it replaces that entry's slab.
// Only the starting grid top and that index differ, so the two placements share one implementation instead
// of drifting apart on the bounds, the EPSILON handling or the mapping.
OrganicTopLocalPlan plan_stack(const TreeSupportLayerGrid &grid, const LayerIndex source_layer,
                               const double contact_top_z, const double min_height, const double max_height,
                               const OrganicTopLocalPlacement placement)
{
    OrganicTopLocalPlan plan;
    plan.placement = placement;
    const bool       replaces      = placement == OrganicTopLocalPlacement::ReplaceContactSlab;
    const LayerIndex contact_layer = replaces ? source_layer + 1 : source_layer;
    // The next grid entry is read below, so the topmost entry is out of range too: there is no entry above
    // it to name as `source_layer_above` nor to bound the slab. `grid.z()` would extrapolate past the last
    // entry, but `grid.entries[]` may not be indexed that far.
    if (source_layer < 0 || contact_layer < 0 || size_t(contact_layer) + 1 >= grid.size()) {
        // A replacement is only asked for after a finishing plan refused, so not finding the slab below is a
        // refusal of that scheme rather than "no output layer is needed".
        plan.result  = replaces ? TopLocalOutputLayerResult::Refused : TopLocalOutputLayerResult::None;
        plan.refusal = TopLocalRefusalReason::OutsideGrid;
        return plan;
    }
    // A raft layer stands for no object layer: the raft-to-object gap is the raft contact's, and there is
    // no O to map an output layer onto. A replacement also needs object material in the layer below.
    if (grid.entries[size_t(contact_layer)].obj_layer_idx < 0 ||
        (replaces && grid.entries[size_t(source_layer)].obj_layer_idx < 0)) {
        plan.result  = TopLocalOutputLayerResult::Refused;
        plan.refusal = TopLocalRefusalReason::NotAnObjectLayer;
        return plan;
    }

    // The source slab the material starts in: its bottom is where the stack stands, the top of the contact
    // layer above is where the finishing stack must not reach (it is the owning layer for a replacement).
    // G is read, never renumbered or extended.
    const double bottom_z   = grid.z(source_layer);
    const double next_top_z = grid.z(contact_layer + 1);
    if (contact_top_z <= bottom_z + EPSILON) {
        plan.refusal = TopLocalRefusalReason::OnGridTop;
        return plan;
    }
    const double print_z = floor_micron(contact_top_z);
    if (print_z <= bottom_z + EPSILON) {
        plan.refusal = TopLocalRefusalReason::OnGridTop;
        return plan;
    }
    // generate_support_layers() groups support layers whose print_z are within EPSILON of the group's
    // first one and prints the whole group at their average Z. A layer at or within EPSILON below the next
    // grid top would join the layer printed there and be lifted by up to EPSILON / 2, which makes the
    // printed air gap narrower than requested; a layer above it would stand inside the object layer. There
    // is no exact layer to reach there: keep the contact on the whole layer below instead.
    if (print_z + EPSILON >= next_top_z) {
        plan.result  = TopLocalOutputLayerResult::Refused;
        plan.refusal = TopLocalRefusalReason::CrossesNextGridTop;
        return plan;
    }

    // Every layer of the plan prints `dist / n`, so n layers are legal exactly when
    //     n >= dist / max_height   (no layer is too thick)   and   n <= dist / min_height   (none too thin).
    // The smallest n in that range has the thickest layers, so if it breaks the minimum no n can keep it:
    // splitting the remainder further only makes the pieces thinner.
    //
    // A maximum that is not positive (and `+infinity`, which the single-layer entry passes) means "no
    // maximum is known": one layer of the whole remainder. The minimum is still enforced below, so this
    // never turns an unprintable remainder into a thin layer.
    const double dist  = print_z - bottom_z;
    const size_t n_min = max_height > EPSILON ?
        std::max<size_t>(1, size_t(std::ceil((dist - EPSILON) / max_height))) : 1;
    size_t n_max = n_min;
    if (min_height > EPSILON) {
        const double max_layers = std::floor((dist + EPSILON) / min_height);
        n_max = max_layers >= 1. ? size_t(max_layers) : 0;
    }
    if (n_min > n_max) {
        plan.result  = TopLocalOutputLayerResult::Refused;
        plan.refusal = n_min <= 1 ? TopLocalRefusalReason::BelowMinHeight : TopLocalRefusalReason::InfeasibleSplit;
        return plan;
    }

    const size_t n    = n_min;
    const double step = dist / double(n);
    plan.layers.reserve(n);
    double layer_bottom = bottom_z;
    for (size_t i = 1; i <= n; ++ i) {
        // Every boundary is floored to the micron; the last one is the floored request itself, so the plan
        // ends exactly on the Z it promises instead of a step's round-off above or below it.
        const double layer_top = i == n ? print_z : floor_micron(bottom_z + step * double(i));
        const double height    = layer_top - layer_bottom;
        // A layer the profile cannot print is not a plan. The equal split above is chosen so that this
        // cannot normally happen; refusing here keeps the promise even when the micron flooring shaves a
        // boundary by more than the round-off the split was sized for.
        if (layer_top <= layer_bottom || height < min_height - EPSILON) {
            plan.layers.clear();
            plan.result  = TopLocalOutputLayerResult::Refused;
            plan.refusal = TopLocalRefusalReason::BelowMinHeight;
            return plan;
        }
        // Only a positive maximum bounds the height: `max_height <= 0` says no maximum is known, which
        // is what the documented contract and the single-layer entry (`+infinity`) mean.
        if (max_height > EPSILON && height > max_height + EPSILON) {
            plan.layers.clear();
            plan.result  = TopLocalOutputLayerResult::Refused;
            plan.refusal = TopLocalRefusalReason::InfeasibleSplit;
            return plan;
        }
        // A replacement stack spans the contact layer's own slab, and that top is a print_z of the object
        // grid. A support layer landing there would be grouped with the object layer printed at that Z (and
        // with any support material that shares it), so its height would no longer be the height it
        // reports. Refused before the grouping sees it, never repaired by an average Z.
        if (replaces && std::abs(layer_top - grid.z(contact_layer)) <= EPSILON) {
            plan.layers.clear();
            plan.result  = TopLocalOutputLayerResult::Refused;
            plan.refusal = TopLocalRefusalReason::LayerOnGridTop;
            return plan;
        }
        OrganicSupportOutputLayer layer;
        layer.bottom_z = layer_bottom;
        layer.print_z  = layer_top;
        layer.height   = height;
        // All layers of a plan finish the same source slab, so G and O are the same for every one of them;
        // only the position inside the plan differs.
        layer.mapping.source_layer_below  = source_layer;
        layer.mapping.source_layer_above  = source_layer + 1;
        layer.mapping.object_layer_below  = grid.entries[size_t(source_layer)].obj_layer_idx;
        layer.mapping.object_layer_above  = grid.entries[size_t(source_layer) + 1].obj_layer_idx;
        layer.mapping.source_bottom_z     = bottom_z;
        layer.mapping.source_next_top_z   = grid.z(source_layer + 1);
        layer.mapping.material_layer      = contact_layer;
        layer.mapping.plan_index          = i - 1;
        layer.mapping.plan_size           = n;
        plan.layers.emplace_back(std::move(layer));
        layer_bottom = layer_top;
    }
    plan.result = TopLocalOutputLayerResult::Added;
    return plan;
}

} // namespace

OrganicTopLocalPlan plan_top_local_layers(const TreeSupportLayerGrid &grid, const LayerIndex contact_layer,
                                          const double contact_top_z, const double min_height,
                                          const double max_height)
{
    return plan_stack(grid, contact_layer, contact_top_z, min_height, max_height,
                      OrganicTopLocalPlacement::FinishGap);
}

OrganicTopLocalPlan plan_top_local_layers_replacing_contact(
    const TreeSupportLayerGrid &grid, const LayerIndex contact_layer, const double contact_top_z,
    const double min_height, const double max_height)
{
    // One entry down: the stack stands on the grid top below the contact layer and spans that layer's own
    // slab on the way to the requested Z.
    return plan_stack(grid, contact_layer - 1, contact_top_z, min_height, max_height,
                      OrganicTopLocalPlacement::ReplaceContactSlab);
}

size_t band_slabs_for_roof(const std::vector<OrganicBandRoof> &roofs,
                           const OrganicBandRoof &contact_roof, const size_t band_slab_limit)
{
    if (band_slab_limit == 0 || contact_roof.dtt_roof != 0 || contact_roof.layer_idx < 0 ||
        contact_roof.polygons == nullptr || contact_roof.polygons->empty())
        return 0;
    size_t band_slabs = 0;
    for (size_t dtt = 0; dtt < band_slab_limit; ++ dtt) {
        bool present = false;
        for (const OrganicBandRoof &other : roofs) {
            if (other.dtt_roof != dtt || other.layer_idx < 0 || other.polygons == nullptr ||
                other.polygons->empty())
                continue;
            // Same overhang part: same layer for that dtt, and an area nested inside the contact roof.
            // A roof of another part of the placement is disjoint from the contact roof (the parts come
            // from union_ex()) and must not lengthen this part's chain.
            if (size_t(other.layer_idx) + dtt != size_t(contact_roof.layer_idx))
                continue;
            if (intersection(*contact_roof.polygons, *other.polygons).empty())
                continue;
            present = true;
            break;
        }
        if (! present)
            break;
        ++ band_slabs;
    }
    return band_slabs;
}

OrganicInterfaceBandPlan plan_top_interface_band(
    const TreeSupportLayerGrid &grid, const LayerIndex contact_layer, const size_t band_slabs,
    const size_t out_layers, const double contact_top_z, const double min_height,
    const double max_height, const OrganicBandHeightMode mode)
{
    OrganicInterfaceBandPlan plan;
    plan.contact_layer = contact_layer;
    plan.band_slabs     = band_slabs;
    plan.out_layers     = out_layers;
    // The band's requested top, floored to the micron. Recorded even for a refusal (it is NaN or infinite
    // when the input is, which the non-finite check below refuses) so a caller reports the same top Z for
    // every band refusal, whatever the reason.
    const double band_top_z = floor_micron(contact_top_z);
    plan.band_top_z = band_top_z;
    // A refusal never leaves a partial plan behind: the sequence is validated completely before any
    // layer is emitted.
    const auto refuse = [&plan](const TopLocalRefusalReason reason) {
        plan.result  = TopLocalOutputLayerResult::Refused;
        plan.refusal = reason;
        return plan;
    };

    // A NaN compares false against every bound and would slip through the checks below; an infinite
    // height is not a printable height. Reject both before any arithmetic.
    if (! std::isfinite(contact_top_z) || ! std::isfinite(min_height) || ! std::isfinite(max_height))
        return refuse(TopLocalRefusalReason::NonFinite);
    // The band needs the entry above the contact layer (to bound its top and to name in the mapping) and
    // the fence below its lowest source slab, both inside the grid.
    if (contact_layer < 0 || size_t(contact_layer) + 1 >= grid.size() || band_slabs == 0 ||
        band_slabs > size_t(contact_layer))
        return refuse(TopLocalRefusalReason::OutsideGrid);
    if (out_layers == 0)
        return refuse(TopLocalRefusalReason::InfeasibleSplit);

    const LayerIndex bottom_entry = contact_layer - LayerIndex(band_slabs);
    // Every entry from the lower fence through the contact layer must be an object layer: a raft layer
    // owns no object layer to map a band layer onto, and its own top belongs to the raft contact.
    for (LayerIndex g = bottom_entry; g <= contact_layer; ++ g)
        if (size_t(g) < grid.raft_layers || grid.entries[size_t(g)].obj_layer_idx < 0)
            return refuse(TopLocalRefusalReason::NotAnObjectLayer);

    if (band_top_z <= grid.z(contact_layer) + EPSILON) {
        // The request already ends on the contact layer's top: no output layer is needed, as in
        // plan_top_local_layers().
        plan.refusal = TopLocalRefusalReason::OnGridTop;
        return plan;
    }
    if (band_top_z + EPSILON >= grid.z(contact_layer + 1))
        return refuse(TopLocalRefusalReason::CrossesNextGridTop);

    const double band_bottom_z = grid.z(bottom_entry);
    plan.band_bottom_z = band_bottom_z;
    const double depth = band_top_z - band_bottom_z;
    const double mean  = depth / double(out_layers);

    // A split of any shape exists exactly when the mean sits inside [min_height, max_height]; the graded
    // and the equal rule share that domain and differ only in the shape inside it.
    if (depth < double(out_layers) * min_height - EPSILON)
        return refuse(TopLocalRefusalReason::BelowMinHeight);
    if (max_height > EPSILON && depth > double(out_layers) * max_height + EPSILON)
        return refuse(TopLocalRefusalReason::InfeasibleSplit);

    // Ideal heights, bottom up. `step` stays 0 whenever the plan is an equal split: mode Equal, one
    // layer, no maximum, a mean sitting on either bound, or a gradient finer than the micron guard.
    std::vector<double> ideal(out_layers, mean);
    double              step = 0.;
    if (mode != OrganicBandHeightMode::Equal && out_layers > 1 && max_height > EPSILON) {
        const double s_max = std::max(0., (2. * std::min(max_height - mean, mean - min_height) -
                                           kGradedGuard) / double(out_layers - 1));
        step = mode == OrganicBandHeightMode::Saturate ? s_max : std::min(s_max, kGradedStepCap);
        if (step < kGradedGuard)
            step = 0.;
        if (step > 0.)
            for (size_t i = 0; i < out_layers; ++ i)
                ideal[i] = mean + step * (double(out_layers - 1) / 2. - double(i));
    }

    // Internal boundaries are floored to the micron; the top boundary is the floored request itself, so
    // the heights telescope to exactly `depth` and the requested gap is never narrowed. `boundaries[N]`
    // is `band_top_z`, never a floored sum that could land a micron above it.
    std::vector<double> boundaries(out_layers + 1);
    boundaries[0] = band_bottom_z;
    double accumulated = 0.;
    for (size_t i = 1; i < out_layers; ++ i) {
        accumulated += ideal[i - 1];
        boundaries[i] = floor_micron(band_bottom_z + accumulated);
    }
    boundaries[out_layers] = band_top_z;

    // Per-layer acceptance, fail-closed. A failed layer refuses the whole band; nothing is clamped or
    // nudged into shape.
    std::vector<double> heights(out_layers);
    for (size_t i = 1; i <= out_layers; ++ i) {
        const double height = boundaries[i] - boundaries[i - 1];
        heights[i - 1] = height;
        // Indistinguishable from zero: the downstream layer grouping would fold it into its neighbour.
        if (height <= EPSILON)
            return refuse(TopLocalRefusalReason::InfeasibleSplit);
        if (height < min_height - EPSILON)
            return refuse(TopLocalRefusalReason::BelowMinHeight);
        if (max_height > EPSILON && height > max_height + EPSILON)
            return refuse(TopLocalRefusalReason::InfeasibleSplit);
        // An internal boundary at a grid top would be grouped with the layer printed there and lifted
        // off the boundary this plan promised. The top boundary is already bounded by the grid checks.
        if (i < out_layers)
            for (size_t g = 0; g < grid.size(); ++ g)
                if (std::abs(boundaries[i] - grid.z(LayerIndex(g))) <= EPSILON)
                    return refuse(TopLocalRefusalReason::BoundaryOnGridTop);
        if (i > 1 && height > heights[i - 2] + kGradedGuard)
            return refuse(TopLocalRefusalReason::NotMonotone);
    }

    // Everything passed: emit the layers. Every mapping field is derived from the grid and the band
    // fence; the source-slab range is the Z overlap of this layer with the source slabs of the band.
    plan.layers.reserve(out_layers);
    for (size_t i = 1; i <= out_layers; ++ i) {
        OrganicSupportOutputLayer layer;
        layer.bottom_z = boundaries[i - 1];
        layer.print_z  = boundaries[i];
        layer.height   = heights[i - 1];
        OrganicOutputLayerMapping &mapping = layer.mapping;
        mapping.source_layer_below = bottom_entry;
        mapping.source_layer_above = contact_layer + 1;
        mapping.object_layer_below = grid.entries[size_t(bottom_entry)].obj_layer_idx;
        mapping.object_layer_above = grid.entries[size_t(contact_layer) + 1].obj_layer_idx;
        mapping.source_bottom_z    = band_bottom_z;
        mapping.source_next_top_z  = grid.z(contact_layer + 1);
        mapping.plan_index         = i - 1;
        mapping.plan_size          = out_layers;
        mapping.band_slabs         = band_slabs;
        mapping.band_index         = i - 1;
        mapping.band_size          = out_layers;
        LayerIndex material_first = -1;
        LayerIndex material_last  = -1;
        for (LayerIndex g = bottom_entry + 1; g <= contact_layer; ++ g)
            if (grid.bottom_z(g) < layer.print_z && layer.bottom_z < grid.z(g)) {
                if (material_first < 0)
                    material_first = g;
                material_last = g;
            }
        mapping.material_first = material_first;
        mapping.material_last  = material_last;
        plan.layers.emplace_back(std::move(layer));
    }
    plan.step   = step;
    plan.result = TopLocalOutputLayerResult::Added;
    return plan;
}

Polygons top_local_output_material(const Polygons &contact_area, const Polygons &source_layer)
{
    // A stack may print only material its source layer really holds. Clipping only ever shrinks the
    // candidate area, so the output layer can never overhang the layer it stands on; an empty side or an
    // empty intersection means no material to print, and the installer reports NoMaterial for it.
    if (contact_area.empty() || source_layer.empty())
        return Polygons();
    return intersection(contact_area, source_layer);
}

namespace {

// Two planned layers may share one output layer only when they print the same plan: the same Z
// boundaries, the same thickness and the same mapping. Everything that decides what the merged layer
// claims is compared, the band fields included, so a band layer never merges with a single-slab layer
// nor with a layer of another band.
bool same_planned_layer(const OrganicSupportOutputLayer &installed, const OrganicSupportOutputLayer &planned)
{
    const OrganicOutputLayerMapping &a = installed.mapping;
    const OrganicOutputLayerMapping &b = planned.mapping;
    return std::abs(installed.bottom_z - planned.bottom_z) <= TreeSupportLayerGrid::z_roundoff &&
           std::abs(installed.height - planned.height) <= TreeSupportLayerGrid::z_roundoff &&
           a.source_layer_below == b.source_layer_below && a.material_layer == b.material_layer &&
           a.plan_size == b.plan_size && a.plan_index == b.plan_index &&
           a.band_slabs == b.band_slabs && a.band_index == b.band_index &&
           a.band_size == b.band_size && a.material_first == b.material_first &&
           a.material_last == b.material_last;
}

// Validate one planned stack of output layers and install it into `layers`, one polygon set per layer.
// Shared by add_top_local_output_layers() and check_and_install_top_interface_band() so that a band
// layer and a single-slab layer are held to the same consistency, conflict and merge rules.
TopLocalOutputLayerResult install_planned_layers(
    std::map<double, OrganicSupportOutputLayer> &layers,
    const std::vector<OrganicSupportOutputLayer> &planned, const std::vector<Polygons> &polygons)
{
    if (planned.empty() || polygons.size() != planned.size())
        return TopLocalOutputLayerResult::Refused;
    for (const Polygons &material : polygons)
        if (material.empty())
            return TopLocalOutputLayerResult::NoMaterial;

    const size_t     num_layers   = planned.size();
    const LayerIndex source_below = planned.front().mapping.source_layer_below;

    // Validate the whole plan before touching the map. A stack installed half way would print material
    // without the layer it stands on, and repairing a number here would hide a planner bug instead of
    // reporting it.
    double expected_bottom = planned.front().mapping.source_bottom_z;
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &layer = planned[i];
        if (layer.mapping.source_layer_below != source_below ||
            layer.mapping.plan_size != num_layers || layer.mapping.plan_index != i)
            return TopLocalOutputLayerResult::Refused;
        if (std::abs(layer.print_z - (layer.bottom_z + layer.height)) > TreeSupportLayerGrid::z_roundoff)
            return TopLocalOutputLayerResult::Refused;
        if (std::abs(layer.bottom_z - expected_bottom) > TreeSupportLayerGrid::z_roundoff)
            return TopLocalOutputLayerResult::Refused;
        // generate_support_layers() groups print_z values within EPSILON and prints the group at their
        // average Z. Two layers closer than that would be lifted into one another, moving the lower one
        // up and narrowing the gap, so such a plan is not installable.
        if (i > 0 && layer.print_z - planned[i - 1].print_z <= EPSILON)
            return TopLocalOutputLayerResult::Refused;
        expected_bottom = layer.print_z;
    }

    // Resolve every conflict and every merge before inserting anything. Sharing a print_z is legal only
    // for the same plan printed at the same thickness - the one merge that cannot change the print.
    std::vector<Polygons> polygons_to_use;
    polygons_to_use.reserve(num_layers);
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &layer = planned[i];
        const auto exact = layers.find(layer.print_z);
        if (exact != layers.end()) {
            if (! same_planned_layer(exact->second, layer))
                return TopLocalOutputLayerResult::Conflicted;
            polygons_to_use.emplace_back(union_(exact->second.polygons, polygons[i]));
            continue;
        }
        const auto next = layers.lower_bound(layer.print_z);
        if (next != layers.end() && next->first - layer.print_z <= EPSILON)
            return TopLocalOutputLayerResult::Conflicted;
        if (next != layers.begin() && layer.print_z - std::prev(next)->first <= EPSILON)
            return TopLocalOutputLayerResult::Conflicted;
        polygons_to_use.emplace_back(polygons[i]);
    }

    // Everything passed: install all layers. The mapping travels with the planned layer and is kept
    // verbatim, so G, O and the P order are still readable after the installation.
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &planned_layer = planned[i];
        const auto exact = layers.find(planned_layer.print_z);
        if (exact != layers.end())
            exact->second.polygons = std::move(polygons_to_use[i]);
        else {
            OrganicSupportOutputLayer layer = planned_layer;
            layer.polygons = std::move(polygons_to_use[i]);
            layers.emplace(layer.print_z, std::move(layer));
        }
    }
    return TopLocalOutputLayerResult::Added;
}

} // namespace

TopLocalOutputLayerResult add_top_local_output_layers(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material)
{
    if (plan.result != TopLocalOutputLayerResult::Added)
        return plan.result;
    if (plan.layers.empty())
        return TopLocalOutputLayerResult::Refused;

    const LayerIndex source_below = plan.layers.front().mapping.source_layer_below;
    // The material must come from the slab the plan finishes. Accepting polygons from anywhere else would
    // break the one trace that ties a support layer to the object grid.
    if (material.source_layer_below != source_below)
        return TopLocalOutputLayerResult::NoMaterial;
    if (material.polygons.empty())
        return TopLocalOutputLayerResult::NoMaterial;

    // A single-slab plan prints the same material on every one of its layers.
    return install_planned_layers(layers, plan.layers,
        std::vector<Polygons>(plan.layers.size(), material.polygons));
}

std::vector<OrganicPostTrimAccount> check_top_local_post_trim(
    const std::vector<OrganicPostTrimStack> &stacks, const Polygons &bed_area)
{
    std::vector<OrganicPostTrimAccount> accounts(stacks.size());
    // An empty bed_area means "no printable area", never "no limit": nothing of a claim is printable, so
    // nothing may be handed back either. Fail closed for every stack, replacement or additive. Only
    // keeping the claim empty would let a stack survive where its caller forgot to clip to the bed.
    if (bed_area.empty()) {
        for (size_t idx = 0; idx < stacks.size(); ++ idx) {
            accounts[idx].keeps = false;
            accounts[idx].contact_restore.clear(); // printable_claim stays empty
        }
        return accounts;
    }
    // The material the contact layer of each stack can take back: the whole claim, inside the printable area
    // and outside the mask that layer's own trims apply. Handing back exactly this - and nothing the stack
    // did not claim - keeps the ledger exact in both directions: the contact layer never grows past what it
    // held before the installation, never prints inside an area its trims removed, and never prints a part
    // the stack still prints.
    std::vector<Polygons> printable_claim(stacks.size());
    for (size_t idx = 0; idx < stacks.size(); ++ idx) {
        const OrganicPostTrimStack &stack = stacks[idx];
        // Both safety proofs cover every stack, additive ones included: a layer the trims cut from under it
        // and a space another installed stack prints into are unsafe whether or not the stack replaced
        // anything. An additive stack that fails either is withdrawn like any other - it just has no claim
        // to settle, so withdrawing it hands nothing back and leaves the contact layer's own top untouched.
        if (! stack.carried || ! stack.clear_of_others)
            accounts[idx].keeps = false;
        if (! stack.replaces)
            continue;
        Polygons claim = stack.claimed;
        if (! claim.empty())
            claim = intersection(claim, bed_area);
        // The trim's own operation, so a part on the boundary of an excluded area is decided exactly as the
        // trim decided it, and never handed back into that area.
        if (! claim.empty() && ! stack.contact_excluded.empty())
            claim = diff(claim, stack.contact_excluded, ApplySafetyOffset::Yes);
        printable_claim[idx] = std::move(claim);
        // A part of the claim the contact layer could print and the stack does not print is printed by
        // nobody: withdraw the stack, so the contact layer takes the whole claim back.
        if (! diff(printable_claim[idx], stack.printed).empty())
            accounts[idx].keeps = false;
    }

    // One merged output layer is one polygon set for every stack that planned that print_z, so withdrawing
    // one of them clears what the others print in it as well: the whole group goes. Each of them is then
    // settled against its own claim, which is why the restore never reuses another stack's account.
    for (bool changed = true; changed;) {
        changed = false;
        for (size_t a = 0; a < stacks.size(); ++ a) {
            if (! accounts[a].keeps)
                continue;
            for (size_t b = 0; b < stacks.size(); ++ b)
                if (! accounts[b].keeps && stacks[a].layer_group == stacks[b].layer_group) {
                    accounts[a].keeps = false;
                    changed           = true;
                    break;
                }
        }
    }

    for (size_t idx = 0; idx < stacks.size(); ++ idx)
        if (! accounts[idx].keeps && stacks[idx].replaces)
            accounts[idx].contact_restore = std::move(printable_claim[idx]);
    return accounts;
}

OrganicSlabInstallResult check_and_install_top_local_stack(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material, const Polygons &source_material,
    const OrganicSupportMaterialSlab &slab, const std::optional<Polygons> &object_collision,
    const Polygons &other_support, const bool replaces_source_material)
{
    OrganicSlabInstallResult result;
    result.install = plan.result;
    if (plan.result != TopLocalOutputLayerResult::Added) {
        result.verdict = OrganicSlabVerdict::NotPlanned;
        return result;
    }
    result.verdict = OrganicSlabVerdict::Unprovable;
    result.install = TopLocalOutputLayerResult::Refused;
    // Neither the slab nor the material may name another source layer than the plan: a check of one slab
    // says nothing about a stack planned for another.
    if (plan.layers.empty() || material.source_layer_below != plan.layers.front().mapping.source_layer_below ||
        slab.source_layer_below != plan.layers.front().mapping.source_layer_below)
        return result;
    if (! slab.complete())
        return result;

    OrganicSlabFilterResult filtered = filter_output_material(
        material.polygons, source_material, object_collision, other_support);
    result.verdict          = filtered.verdict;
    result.removed_fraction = filtered.removed_fraction;
    if (filtered.verdict != OrganicSlabVerdict::Safe)
        return result;
    // Replacing a layer that is already planned is fail-closed: the part the clearance would clip has to
    // stay in the contact layer and keeps printing at that layer's own top, so one overhang would be held
    // at two different Zs. Refusing the whole replacement leaves the contact layer untouched, which widens
    // the gap - it never narrows it and never prints a footprint twice.
    if (replaces_source_material && filtered.removed_fraction > 0.) {
        result.verdict = OrganicSlabVerdict::ReplacementTrimmed;
        return result;
    }

    // The exact material this stack claims: the caller removes it from the contact layer it replaces, so
    // the ledger is this polygon set and not "roughly the contact area".
    result.material = filtered.material;
    result.install  = add_top_local_output_layers(layers, plan,
        OrganicOutputLayerMaterial{ std::move(filtered.material), material.source_layer_below });
    return result;
}

OrganicBandInstallResult check_and_install_top_interface_band(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicInterfaceBandPlan &plan,
    const TreeSupportLayerGrid &grid, const Polygons &contact_area,
    const std::vector<OrganicBandSourceSlab> &sources, const double gap,
    const OrganicSlabCollisionQuery &collision_query,
    const std::vector<OrganicSupportLayerRange> &other_support)
{
    OrganicBandInstallResult result;
    result.install = plan.result;
    if (plan.result != TopLocalOutputLayerResult::Added) {
        result.verdict = OrganicSlabVerdict::NotPlanned;
        return result;
    }
    result.install = TopLocalOutputLayerResult::Refused;
    result.verdict = OrganicSlabVerdict::Unprovable;

    // The plan has to describe one band completely: every layer carries the band's mapping, and the
    // sources name exactly the band's source slabs, in ascending G, each of them an object layer. A plan
    // that does not is refused whole, never installed on a guess.
    const size_t num_layers = plan.layers.size();
    if (num_layers == 0 || plan.out_layers != num_layers || plan.band_slabs == 0 ||
        sources.size() != plan.band_slabs || grid.empty() || plan.contact_layer < 0 ||
        size_t(plan.contact_layer) >= grid.size() || plan.band_slabs > size_t(plan.contact_layer))
        return result;
    const LayerIndex bottom_entry = plan.contact_layer - LayerIndex(plan.band_slabs);
    if (bottom_entry < 0)
        return result;
    for (size_t k = 0; k < sources.size(); ++ k) {
        const LayerIndex g = bottom_entry + 1 + LayerIndex(k);
        if (sources[k].grid_layer != g || size_t(g) >= grid.size() ||
            grid.entries[size_t(g)].obj_layer_idx < 0)
            return result;
    }
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicOutputLayerMapping &mapping = plan.layers[i].mapping;
        if (mapping.source_layer_below != bottom_entry ||
            mapping.source_layer_above != plan.contact_layer + 1 ||
            mapping.band_slabs != plan.band_slabs || mapping.band_size != num_layers ||
            mapping.band_index != i)
            return result;
    }

    // `verdicts` and `removed_fraction` cover every layer of the plan. Layers the check never reaches
    // keep Unprovable: nothing was proven for them, and nothing reads as "clear" that was not checked.
    result.verdicts.assign(num_layers, OrganicSlabVerdict::Unprovable);
    result.removed_fraction.assign(num_layers, 0.);

    // The base material is the contact face: the contact area the band was planned for, clipped to what
    // the topmost source slab still holds. Every band layer prints a subset of it. An empty face is no
    // material, never an empty placeholder layer.
    const Polygons face = top_local_output_material(contact_area, sources.back().unclaimed);
    if (face.empty()) {
        result.install = TopLocalOutputLayerResult::NoMaterial;
        result.verdict = OrganicSlabVerdict::NotCoveredBySource;
        return result;
    }

    std::vector<Polygons> layer_materials(num_layers);
    const double          gap_reserve = std::max(0., gap);
    // The committed support layers, minus the band's own source layers: the source layers are what the
    // band prints from, so they cannot be an obstacle for it. An entry is recognised by the polygon set
    // the caller pointed `layer_polygons` at, so a caller that already left the source layers out of
    // `other_support` passes null there and nothing is dropped.
    std::vector<OrganicSupportLayerRange> committed_support;
    bool                                  have_source_pointers = false;
    for (const OrganicBandSourceSlab &source : sources)
        if (source.layer_polygons != nullptr)
            have_source_pointers = true;
    if (have_source_pointers) {
        committed_support.reserve(other_support.size());
        for (const OrganicSupportLayerRange &range : other_support) {
            bool is_source = false;
            for (const OrganicBandSourceSlab &source : sources)
                if (source.layer_polygons != nullptr && range.polygons == source.layer_polygons) {
                    is_source = true;
                    break;
                }
            if (! is_source)
                committed_support.push_back(range);
        }
    }
    const std::vector<OrganicSupportLayerRange> &support_ranges =
        have_source_pointers ? committed_support : other_support;
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &layer      = plan.layers[i];
        const LayerIndex                 first_slab = layer.mapping.material_first;
        const LayerIndex                 last_slab  = layer.mapping.material_last;
        // The plan leaves both -1 when the layer's Z range lies above every source slab of the band: the
        // layer covers no slab, so there is no material it could print. Fail closed: no material, and no
        // guess at which slab the layer might mean.
        if (first_slab < 0 || last_slab < first_slab || first_slab <= bottom_entry ||
            last_slab > plan.contact_layer) {
            result.verdicts[i] = OrganicSlabVerdict::NotCoveredBySource;
            result.install     = TopLocalOutputLayerResult::NoMaterial;
            result.verdict     = OrganicSlabVerdict::NotCoveredBySource;
            return result;
        }

        // The candidate of this layer: the contact face clipped to what the source slabs its Z range
        // overlaps still hold. Those slabs are the only material the layer may print, so the check below
        // proves the printed material is covered by them.
        Polygons held;
        for (LayerIndex g = first_slab; g <= last_slab; ++ g)
            append(held, sources[size_t(g - bottom_entry - 1)].unclaimed);
        held = union_(held);
        const Polygons candidate = intersection(face, held);
        if (candidate.empty()) {
            result.verdicts[i] = OrganicSlabVerdict::NotCoveredBySource;
            result.install     = TopLocalOutputLayerResult::NoMaterial;
            result.verdict     = OrganicSlabVerdict::NotCoveredBySource;
            return result;
        }

        // The object layers this layer's material may share its Z with: the entries from its own bottom
        // up to the owning-bottom criterion at its top (`print_z + gap`, the same rule the single-slab
        // resolution applies at `top + gap`). A band that is empty or does not close inside the grid, and
        // a collision area that cannot be answered, refuse the whole band as unprovable.
        const OrganicObjectBand object_band = resolve_object_band(grid, bottom_entry + 1,
            layer.bottom_z, layer.print_z + gap_reserve);
        if (! object_band.valid() || ! collision_query) {
            result.verdicts[i] = OrganicSlabVerdict::Unprovable;
            result.verdict     = OrganicSlabVerdict::Unprovable;
            return result;
        }
        std::optional<Polygons> object_collision = collision_query(object_band.first, object_band.last);
        if (! object_collision) {
            result.verdicts[i] = OrganicSlabVerdict::Unprovable;
            result.verdict     = OrganicSlabVerdict::Unprovable;
            return result;
        }

        // Other material printed in the same Z band: the committed support layers that overlap it, with
        // the band's own source layers dropped. The source layers' unclaimed remainder is not added:
        // after the ledger it is `unclaimed(source_k) - claim_k`, which every claim holds disjoint from
        // the printed material (claim_k already contains `P_i ∩ unclaimed(source_k)`), and the material
        // itself contains the whole candidate.
        const Polygons blockers =
            overlapping_support_material(support_ranges, layer.bottom_z, layer.print_z);

        const OrganicSlabFilterResult filtered =
            filter_output_material(candidate, held, object_collision, blockers);
        result.verdicts[i]         = filtered.verdict;
        result.removed_fraction[i] = filtered.removed_fraction;
        if (filtered.verdict != OrganicSlabVerdict::Safe) {
            result.verdict = filtered.verdict;
            return result;
        }
        // The top layer is the contact face. Clipping it would leave part of that face to print at
        // another Z - on the source slab below or on nothing at all - and hold one overhang at two
        // different tops. Refused whole, the same fail-closed rule a replacement stack follows. Below the
        // face clipping only ever removes material: the layer stays a subset of its candidate.
        if (i + 1 == num_layers && filtered.removed_fraction > 0.) {
            result.verdict = OrganicSlabVerdict::ReplacementTrimmed;
            return result;
        }
        layer_materials[i] = filtered.material;
    }

    // Claims, per source slab: every layer whose Z range overlaps the slab contributes the part of its
    // printed material the slab still holds. So each claim is inside its own source layer and inside
    // the unclaimed remainder, and a layer that straddles two slabs splits its material over both
    // instead of taking it from either twice.
    std::vector<OrganicBandClaim> claims(sources.size());
    for (size_t k = 0; k < sources.size(); ++ k) {
        claims[k].grid_layer = sources[k].grid_layer;
        if (sources[k].unclaimed.empty())
            continue;
        Polygons claimed;
        for (size_t i = 0; i < num_layers; ++ i) {
            if (sources[k].grid_layer < plan.layers[i].mapping.material_first ||
                sources[k].grid_layer > plan.layers[i].mapping.material_last)
                continue;
            Polygons part = intersection(layer_materials[i], sources[k].unclaimed);
            if (part.empty())
                continue;
            claimed = claimed.empty() ? std::move(part) : union_(claimed, part);
        }
        claims[k].material = std::move(claimed);
    }

    // The installation is the same all-or-nothing validation a single-slab stack gets: a print_z that
    // is already installed merges only when it prints the same plan, anything closer than EPSILON or of
    // another plan is Conflicted, and a conflict leaves the map untouched and the claims unbooked.
    const TopLocalOutputLayerResult installed = install_planned_layers(layers, plan.layers, layer_materials);
    result.verdict = OrganicSlabVerdict::Safe;
    result.install = installed;
    if (installed != TopLocalOutputLayerResult::Added)
        return result;
    result.layers_polygons = std::move(layer_materials);
    result.claims          = std::move(claims);
    return result;
}

} // namespace TreeSupport3D
} // namespace Slic3r
