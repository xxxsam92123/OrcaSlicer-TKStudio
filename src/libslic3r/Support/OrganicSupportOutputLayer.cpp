#include "OrganicSupportOutputLayer.hpp"

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>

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

} // namespace

OrganicTopLocalPlan plan_top_local_layers(const TreeSupportLayerGrid &grid, const LayerIndex contact_layer,
                                          const double contact_top_z, const double min_height,
                                          const double max_height)
{
    OrganicTopLocalPlan plan;
    // The next grid entry is read below, so the topmost entry is out of range too: there is no entry above
    // it to name as `source_layer_above` nor to bound the slab. `grid.z()` would extrapolate past the last
    // entry, but `grid.entries[]` may not be indexed that far.
    if (contact_layer < 0 || size_t(contact_layer) + 1 >= grid.size()) {
        plan.refusal = TopLocalRefusalReason::OutsideGrid;
        return plan;
    }
    // A raft layer stands for no object layer: the raft-to-object gap is the raft contact's, and there is
    // no O to map an output layer onto.
    if (grid.entries[size_t(contact_layer)].obj_layer_idx < 0) {
        plan.result  = TopLocalOutputLayerResult::Refused;
        plan.refusal = TopLocalRefusalReason::NotAnObjectLayer;
        return plan;
    }

    // The source slab the gap ends in: the contact layer's top is where the material stands, the next grid
    // top is where it must not reach. G is read, never renumbered or extended.
    const double bottom_z   = grid.z(contact_layer);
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
        OrganicSupportOutputLayer layer;
        layer.bottom_z = layer_bottom;
        layer.print_z  = layer_top;
        layer.height   = height;
        // All layers of a plan finish the same source slab, so G and O are the same for every one of them;
        // only the position inside the plan differs.
        layer.mapping.source_layer_below  = contact_layer;
        layer.mapping.source_layer_above  = contact_layer + 1;
        layer.mapping.object_layer_below  = grid.entries[size_t(contact_layer)].obj_layer_idx;
        layer.mapping.object_layer_above  = grid.entries[size_t(contact_layer) + 1].obj_layer_idx;
        layer.mapping.source_bottom_z     = bottom_z;
        layer.mapping.source_next_top_z   = next_top_z;
        layer.mapping.plan_index          = i - 1;
        layer.mapping.plan_size           = n;
        plan.layers.emplace_back(std::move(layer));
        layer_bottom = layer_top;
    }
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
                exact->second.mapping.source_layer_below != source_below)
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

OrganicSlabInstallResult check_and_install_top_local_stack(
    std::map<double, OrganicSupportOutputLayer> &layers, const OrganicTopLocalPlan &plan,
    OrganicOutputLayerMaterial material, const Polygons &source_material,
    const OrganicSupportMaterialSlab &slab, const std::optional<Polygons> &object_collision,
    const Polygons &other_support)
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

    result.install = add_top_local_output_layers(layers, plan,
        OrganicOutputLayerMaterial{ std::move(filtered.material), material.source_layer_below });
    return result;
}

} // namespace TreeSupport3D
} // namespace Slic3r
