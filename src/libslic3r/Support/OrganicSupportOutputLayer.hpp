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

#include "libslic3r/Polygon.hpp"

#include <map>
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
    // G of the grid entry whose top the output layer stands on. Its print_z is the output layer's
    // bottom_z, so the layer is supported by that object layer instead of overhanging it.
    LayerIndex source_layer_below { -1 };
    // G of the grid entry directly above the finished slab - always `source_layer_below + 1`. This is the
    // upper bound of the slab, NOT necessarily the object layer that owns the overhang: when
    // `support_top_z_distance` spans more than one layer height, the overhang sits several entries further
    // up the grid. Consumers must not read this as the overhang's owning layer.
    LayerIndex source_layer_above { -1 };
    // O of the two entries above (TreeSupportLayerGrid::Entry::obj_layer_idx). Both are -1 on a raft layer;
    // a contact never stands on the raft contact as a top-local output layer, so a raft slab is never a
    // source slab in practice. `object_layer_above` inherits the caveat of `source_layer_above`: it is the
    // object layer directly above the slab, not the object layer the overhang belongs to.
    LayerIndex object_layer_below { -1 };
    LayerIndex object_layer_above { -1 };
    // The source slab the output layer finishes: [source_bottom_z, source_next_top_z] in the grid frame.
    // The requested gap Z lies strictly inside it, which is why an output layer is needed at all.
    double     source_bottom_z    { 0. };
    double     source_next_top_z  { 0. };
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
    None,    // the gap already ends on a grid top; no output layer is needed
    Added,   // one output layer finishes the requested Z
    Refused  // the remainder cannot be a layer of its own on this profile: thinner than min_height, or
             // within EPSILON below the next grid top, where the support layer grouping would lift it.
             // The contact then stays on the whole grid layer below, so the printed gap is wider than
             // requested - never narrower. A refusal is reported, never rounded into the request.
};

// Add the top contact `polygons` of `contact_layer` as an output layer at `contact_top_z`.
//
// Exact / refuse / widen contract:
//   - `contact_top_z` is floored to the micron, so the printed gap may grow by less than a micron and
//     can never shrink. A value at or below the contact layer's top needs no layer (None).
//   - a remainder that is thinner than `min_height`, or that ends within EPSILON below the next grid top
//     (generate_support_layers() would group it with the layer printed there and average its Z upwards),
//     is Refused and adds nothing: the caller widens the gap instead of forcing an illegal layer.
//   - areas that ask for the same Z are merged into one output layer (same slab, same height, polygons
//     unioned), so one overhang never turns into several layers a few microns apart.
//   - a `contact_layer` outside the grid, or the topmost entry (no next entry above it, so no slab to
//     finish and no entry to name as `source_layer_above`), is a no-op: nothing is added.
//
// The grid is read only: G and O are recorded in the mapping, no entry is added, moved or rewritten, and
// no object layer is touched.
[[nodiscard]] TopLocalOutputLayerResult add_top_local_output_layer(
    std::map<double, OrganicSupportOutputLayer> &layers, const TreeSupportLayerGrid &grid,
    LayerIndex contact_layer, double contact_top_z, double min_height, const Polygons &polygons);

} // namespace TreeSupport3D
} // namespace Slic3r

#endif // slic3r_OrganicSupportOutputLayer_hpp
