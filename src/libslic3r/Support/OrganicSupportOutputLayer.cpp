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

Polygons top_local_output_material(const Polygons &contact_area, const Polygons &source_layer)
{
    // A stack may print only material its source layer really holds. Clipping only ever shrinks the
    // candidate area, so the output layer can never overhang the layer it stands on; an empty side or an
    // empty intersection means no material to print, and the installer reports NoMaterial for it.
    if (contact_area.empty() || source_layer.empty())
        return Polygons();
    return intersection(contact_area, source_layer);
}

TopLocalOutputLayerResult add_top_local_output_layers(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material)
{
    if (plan.result != TopLocalOutputLayerResult::Added)
        return plan.result;
    if (plan.layers.empty())
        return TopLocalOutputLayerResult::Refused;

    const size_t     num_layers   = plan.layers.size();
    const LayerIndex source_below = plan.layers.front().mapping.source_layer_below;
    // The material must come from the slab the plan finishes. Accepting polygons from anywhere else would
    // break the one trace that ties a support layer to the object grid.
    if (material.source_layer_below != source_below)
        return TopLocalOutputLayerResult::NoMaterial;
    if (material.polygons.empty())
        return TopLocalOutputLayerResult::NoMaterial;

    // Validate the whole plan before touching the map. A stack installed half way would print material
    // without the layer it stands on, and repairing a number here would hide a planner bug instead of
    // reporting it.
    double expected_bottom = plan.layers.front().mapping.source_bottom_z;
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &layer = plan.layers[i];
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
        if (i > 0 && layer.print_z - plan.layers[i - 1].print_z <= EPSILON)
            return TopLocalOutputLayerResult::Refused;
        expected_bottom = layer.print_z;
    }

    // Resolve every conflict and every merge before inserting anything. Sharing a print_z is legal only
    // for the same slab printed at the same thickness - the one merge that cannot change the print.
    std::vector<Polygons> polygons_to_use;
    polygons_to_use.reserve(num_layers);
    for (const OrganicSupportOutputLayer &layer : plan.layers) {
        const auto exact = layers.find(layer.print_z);
        if (exact != layers.end()) {
            if (std::abs(exact->second.bottom_z - layer.bottom_z) > TreeSupportLayerGrid::z_roundoff ||
                std::abs(exact->second.height - layer.height) > TreeSupportLayerGrid::z_roundoff ||
                exact->second.mapping.source_layer_below != source_below ||
                exact->second.mapping.material_layer != layer.mapping.material_layer ||
                exact->second.mapping.plan_size != layer.mapping.plan_size ||
                exact->second.mapping.plan_index != layer.mapping.plan_index)
                return TopLocalOutputLayerResult::Conflicted;
            polygons_to_use.emplace_back(union_(exact->second.polygons, material.polygons));
            continue;
        }
        const auto next = layers.lower_bound(layer.print_z);
        if (next != layers.end() && next->first - layer.print_z <= EPSILON)
            return TopLocalOutputLayerResult::Conflicted;
        if (next != layers.begin() && layer.print_z - std::prev(next)->first <= EPSILON)
            return TopLocalOutputLayerResult::Conflicted;
        polygons_to_use.emplace_back(material.polygons);
    }

    // Everything passed: install all layers. The mapping travels with the planned layer and is kept
    // verbatim, so G, O and the P order are still readable after the installation.
    for (size_t i = 0; i < num_layers; ++ i) {
        const OrganicSupportOutputLayer &planned = plan.layers[i];
        const auto exact = layers.find(planned.print_z);
        if (exact != layers.end())
            exact->second.polygons = std::move(polygons_to_use[i]);
        else {
            OrganicSupportOutputLayer layer = planned;
            layer.polygons = std::move(polygons_to_use[i]);
            layers.emplace(layer.print_z, std::move(layer));
        }
    }
    return TopLocalOutputLayerResult::Added;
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

} // namespace TreeSupport3D
} // namespace Slic3r
