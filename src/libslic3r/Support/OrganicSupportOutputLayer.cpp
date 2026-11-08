#include "OrganicSupportOutputLayer.hpp"

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <cmath>
#include <limits>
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

TopLocalOutputLayerResult add_top_local_output_layers(
    std::map<double, OrganicSupportOutputLayer> &layers, const TreeSupportLayerGrid &grid,
    const LayerIndex contact_layer, const double contact_top_z, const double min_height,
    const double max_height, const Polygons &polygons)
{
    // Nothing to print: an output layer would be an empty Z-only placeholder.
    if (polygons.empty())
        return TopLocalOutputLayerResult::None;
    const OrganicTopLocalPlan plan = plan_top_local_layers(grid, contact_layer, contact_top_z, min_height, max_height);
    if (plan.result != TopLocalOutputLayerResult::Added)
        return plan.result;
    // Every layer of the plan carries the real contact area of the slab it finishes. Layers from different
    // contacts that end at the same Z are merged, so one overhang never turns into several layers a few
    // microns apart.
    for (const OrganicSupportOutputLayer &planned : plan.layers) {
        auto it = layers.find(planned.print_z);
        if (it == layers.end()) {
            OrganicSupportOutputLayer layer = planned;
            layer.polygons = polygons;
            layers.emplace(layer.print_z, std::move(layer));
        } else
            it->second.polygons = union_(it->second.polygons, polygons);
    }
    return TopLocalOutputLayerResult::Added;
}

TopLocalOutputLayerResult add_top_local_output_layer(
    std::map<double, OrganicSupportOutputLayer> &layers, const TreeSupportLayerGrid &grid,
    const LayerIndex contact_layer, const double contact_top_z, const double min_height,
    const Polygons &polygons)
{
    return add_top_local_output_layers(layers, grid, contact_layer, contact_top_z, min_height,
                                       std::numeric_limits<double>::infinity(), polygons);
}

} // namespace TreeSupport3D
} // namespace Slic3r
