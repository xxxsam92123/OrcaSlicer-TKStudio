#include "Flow.hpp"
#include "Config.hpp"
#include "ExPolygon.hpp"
#include "ExtrusionEntity.hpp"
#include "Exception.hpp"
#include "Layer.hpp"

#include "BridgeDetector.hpp"
#include "ClipperUtils.hpp"
#include "Geometry.hpp"
#include "Line.hpp"
#include "PerimeterGenerator.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "Surface.hpp"
#include "BoundingBox.hpp"
#include "ExternalBridgeGrid.hpp"
#include "ExternalBridgeProvenance.hpp"
#include "ExternalBridgeSourceKey.hpp"
#include "SVG.hpp"
#include "Algorithm/RegionExpansion.hpp"
#include "Fill/Fill.hpp"
#include "libslic3r.h"
#include "Utils.hpp"

#include <cmath>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <algorithm>
#include <cstdint>
#include <optional>
#include <iterator>
#include <stdexcept>
#include <math.h>
#include <cassert>
#include <string>
#include <map>

#include <boost/log/trivial.hpp>
#include <boost/algorithm/clamp.hpp>
#include <utility>
#include <vector>
#include "ExtrusionEntityCollection.hpp"
#include "MultiMaterialSegmentation.hpp"
#include "SurfaceCollection.hpp"

namespace Slic3r {

Flow LayerRegion::flow(FlowRole role) const
{
    return this->flow(role, m_layer->height);
}

Flow LayerRegion::flow(FlowRole role, double layer_height) const
{
    return m_region->flow(*m_layer->object(), role, layer_height, m_layer->id() == 0);
}

Flow LayerRegion::bridging_flow(FlowRole role, bool thick_bridge) const
{
    const PrintRegion       &region         = this->region();
    const PrintRegionConfig &region_config  = region.config();
    const PrintObject       &print_object   = *this->layer()->object();
    Flow bridge_flow;
    // Here this->extruder(role) - 1 may underflow to MAX_INT, but then the get_at() will fall back to zero'th element, so everything is all right.
    auto nozzle_diameter = float(nozzle_diameter_for_filament(print_object.print()->config(), region.extruder(role), print_object.print()->filament_map_assigns_tools()));
    const ConfigOptionFloatOrPercent& bridge_width_opt = region_config.bridge_line_width;
    const double                      bridge_width      = bridge_width_opt.get_abs_value(nozzle_diameter);
    const bool                        has_bridge_width  = bridge_width > 0.;
    const double                      bridge_flow_ratio = region_config.bridge_flow;

    if (thick_bridge) {
        // The old Slic3r way (different from all other slicers): Use rounded extrusions.
        // Get the configured nozzle_diameter for the extruder associated to the flow role requested.
        float thread_diameter = has_bridge_width ? float(bridge_width) : nozzle_diameter;
        if (bridge_flow_ratio > 0.)
            thread_diameter *= float(sqrt(bridge_flow_ratio));
        bridge_flow = Flow::bridging_flow(thread_diameter, nozzle_diameter);
    } else {
        // The same way as other slicers: Use normal extrusions. Apply bridge_flow while maintaining the original spacing.
        Flow base_flow = this->flow(role);
        if (has_bridge_width)
            base_flow = Flow(float(bridge_width), base_flow.height(), nozzle_diameter);
        bridge_flow = base_flow.with_flow_ratio(bridge_flow_ratio);
    }
    return bridge_flow;

}

// Fill in layerm->fill_surfaces by trimming the layerm->slices by the cummulative layerm->fill_surfaces.
void LayerRegion::slices_to_fill_surfaces_clipped()
{
    // Note: this method should be idempotent, but fill_surfaces gets modified 
    // in place. However we're now only using its boundaries (which are invariant)
    // so we're safe. This guarantees idempotence of prepare_infill() also in case
    // that combine_infill() turns some fill_surface into VOID surfaces.
    // Collect polygons per surface type.
    std::array<SurfacesPtr, size_t(stCount)> by_surface;
    for (Surface &surface : this->slices.surfaces)
        by_surface[size_t(surface.surface_type)].emplace_back(&surface);
    // Trim surfaces by the fill_boundaries.
    this->fill_surfaces.surfaces.clear();
    const Polygons fill_boundaries = to_polygons(this->fill_expolygons);
    for (size_t surface_type = 0; surface_type < size_t(stCount); ++ surface_type) {
        const SurfacesPtr &this_surfaces = by_surface[surface_type];
        if (! this_surfaces.empty()) {
            // Select the bridge boundary before clipping away the original slice.
            // ORCA: the external bridge boundary is further limited to the fill area of this region.
            // An overhang handed to extra perimeters is diffed out of fill_surfaces (and with it out of
            // fill_expolygons) by PerimeterGenerator, while external_bridge_fill_expolygons keeps the full
            // overhang: intersecting the two is what keeps that overhang out of the bottom bridge surfaces.
            const ExPolygons boundary = surface_type == size_t(stBottomBridge) ?
                intersection_ex(this->external_bridge_fill_expolygons, this->fill_expolygons) : this->fill_expolygons;
            this->fill_surfaces.append(intersection_ex_by_piece(to_expolygons(this_surfaces), to_polygons(boundary)), SurfaceType(surface_type));
        }
    }
}

void LayerRegion::make_perimeters(const SurfaceCollection &slices, const LayerRegionPtrs &compatible_regions, SurfaceCollection* fill_surfaces, ExPolygons* fill_no_overlap, ExPolygons* fill_internal_bridge, ExPolygons* external_bridge_fill, Polylines* external_bridge_wall_boundary)
{
    this->perimeters.clear();
    this->thin_fills.clear();
    fill_no_overlap->clear();
    fill_internal_bridge->clear();
    external_bridge_fill->clear();
    external_bridge_wall_boundary->clear();

    const PrintConfig       &print_config  = this->layer()->object()->print()->config();
    const PrintRegionConfig &region_config = this->region().config();
    const PrintObjectConfig& object_config = this->layer()->object()->config();
    // This needs to be in sync with PrintObject::_slice() slicing_mode_normal_below_layer!
    bool spiral_mode = this->is_spiral_vase_active();

    double model_rotation_rad = 0.0;
    if (region_config.align_infill_direction_to_model) {
        auto m = this->layer()->object()->trafo().matrix();
        model_rotation_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
    }
    PerimeterGenerator g(
        // input:
        &slices,
        &compatible_regions,
        this->layer()->height,
        this->layer()->slice_z,
        this->flow(frPerimeter),
        &region_config,
        &this->layer()->object()->config(),
        &print_config,
        spiral_mode,
        model_rotation_rad,
        
        // output:
        &this->perimeters,
        &this->thin_fills,
        fill_surfaces,
        //BBS
        fill_no_overlap,
        fill_internal_bridge,
        external_bridge_fill,
        external_bridge_wall_boundary
    );
    
    if (this->layer()->upper_layer != NULL)
        g.upper_slices = &this->layer()->upper_layer->lslices;

    int region_id = this->region().print_object_region_id();
    if (this->layer()->upper_layer != NULL)
        g.upper_slices_same_region = &this->layer()->upper_layer->get_region(region_id)->slices;

    g.layer_id              = (int)this->layer()->id();
    // ORCA: observational external bridge seam provenance target (metadata only). The walls of a
    // merged group are emitted by this region, so this is the region the G-code consumer sees; the
    // id recorded here is the very same PrintRegion::print_region_id() the emitter passes to
    // ExternalBridgeSeams::contains(), and the consumer rejects a record whose id differs.
    g.seam_layer            = this->layer();
    g.seam_region_id        = this->region().print_region_id();
    g.ext_perimeter_flow    = this->flow(frExternalPerimeter);
    g.overhang_flow         = this->bridging_flow(frPerimeter, object_config.thick_bridges);
    g.solid_infill_flow     = this->flow(frSolidInfill);

    // Cumulative sum of polygons over all the regions, less what the lower layer could not print.
    ExPolygons lower_slices;
    if (this->layer()->lower_layer != nullptr) {
        lower_slices   = g.printable_slices(this->layer()->lower_layer->lslices);
        g.lower_slices = &lower_slices;
    }

    if (this->layer()->object()->config().wall_generator.value == PerimeterGeneratorType::Arachne && !spiral_mode)
        g.process_arachne();
    else
        g.process_classic();
}

#if 1

// Extract surfaces of given type from surfaces, extract fill (layer) thickness of one of the surfaces.
static ExPolygons fill_surfaces_extract_expolygons(Surfaces &surfaces, std::initializer_list<SurfaceType> surface_types, double &thickness)
{
    size_t cnt = 0;
    for (const Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end()) {
            ++cnt;
            thickness = surface.thickness;
        }
    if (cnt == 0)
        return {};

    ExPolygons out;
    out.reserve(cnt);
    for (Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end())
            out.emplace_back(std::move(surface.expolygon));
    return out;
}

// ORCA: generation-time external bridge provenance.
//
// A bridge surface and its provenance always travel together: the label of an input polygon is
// produced by the very same pass that moves that polygon, so a label can never be re-attached to a
// different polygon afterwards, and no label is ever derived from a vector position in an *output*.
struct LabelledSurfaces
{
    Surfaces                             surfaces;
    std::vector<ExternalBridgeSourceRef> refs;

    bool has_provenance() const
    {
        for (const ExternalBridgeSourceRef &ref : this->refs)
            if (ref.key != 0)
                return true;
        return false;
    }
};

// Labelled twin of fill_surfaces_extract_expolygons(): identical predicate, identical iteration
// order, identical thickness rule; it only also carries the per-surface label along.
struct LabelledExpolygons
{
    ExPolygons                           expolygons;
    std::vector<ExternalBridgeSourceRef> refs;
    double                               thickness = -1.;

    bool has_provenance() const
    {
        for (const ExternalBridgeSourceRef &ref : this->refs)
            if (ref.key != 0)
                return true;
        return false;
    }
};

static LabelledExpolygons fill_surfaces_extract_labelled(
    Surfaces &surfaces, std::initializer_list<SurfaceType> surface_types)
{
    LabelledExpolygons out;
    size_t cnt = 0;
    for (const Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end()) {
            ++cnt;
            out.thickness = surface.thickness;
        }
    if (cnt == 0)
        return out;

    out.expolygons.reserve(cnt);
    out.refs.reserve(cnt);
    for (Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end()) {
            out.expolygons.emplace_back(std::move(surface.expolygon));
            out.refs.emplace_back(surface.external_bridge_source_ref());
        }
    return out;
}

// Publishes one record for a bridge surface that was just produced and returns the reference the
// surface must carry. The state is decided from labelled inputs only (see
// ExternalBridgeProvenance.hpp): the polygon sets handed in here were built from this stage's own
// labelled inputs, so no output position, output count, area comparison or distance ever takes part.
static ExternalBridgeSourceRef publish_bridge_record(
    LayerRegion &owner, const ExternalBridgeSourceStage stage, const ExPolygon &geometry,
    const std::vector<external_bridge_provenance::LabelledReach> &reach,
    const ExternalBridgeSourceRef &lineage, const bool grid_member = false,
    const unsigned short cell_x = 0xffffu, const unsigned short cell_y = 0xffffu)
{
    ExternalBridgeSourceRecord record;
    record.stage       = stage;
    record.grid_member = grid_member;
    record.grid_cell_x = cell_x;
    record.grid_cell_y = cell_y;
    if (!reach.empty()) {
        const ExternalBridgeClassification classification =
            external_bridge_provenance::classify_output(geometry, reach);
        record.state                = classification.state;
        record.contributing_sources = classification.distinct_sources;
        record.contributing_area    = classification.contributing_area;
        record.unattributed_area    = classification.unattributed_area;
        record.parent_key           = classification.single_key;
    } else {
        // No labelled contribution set to compare against: this is the native stage, which inherits
        // the verdict of the record it descends from. The inheritance is never an upgrade -- a parent
        // that is itself a refusal stays a refusal -- and a surface without a parent (an unlabelled
        // input) becomes Unknown rather than None.
        record.parent_key = lineage.key;
        record.state      = lineage.key != 0 && lineage.state != ExternalBridgeSourceState::None
            ? lineage.state
            : ExternalBridgeSourceState::Unknown;
        record.contributing_sources = lineage.key != 0 ? 1u : 0u;
    }
    // Only the seed and the native stage carry a footprint: the intermediate expanded/grid records
    // would only duplicate the geometry the native stage records, and the consumer's attachment test
    // is defined on the native footprint.
    if (stage == ExternalBridgeSourceStage::Seed || stage == ExternalBridgeSourceStage::Native)
        record.footprint = geometry;

    const ExternalBridgeSourceState state = record.state;
    const uint64_t key = owner.add_external_bridge_source(std::move(record));
    ExternalBridgeSourceStats &stats = owner.external_bridge_source_stats();
    switch (stage) {
    case ExternalBridgeSourceStage::Seed:     ++stats.seeds;      break;
    case ExternalBridgeSourceStage::Expanded: ++stats.expanded;   break;
    case ExternalBridgeSourceStage::GridCell: ++stats.grid_cells; break;
    case ExternalBridgeSourceStage::Native:   ++stats.natives;    break;
    default: break;
    }
    if (state == ExternalBridgeSourceState::Ambiguous)
        ++stats.ambiguous;
    else if (state == ExternalBridgeSourceState::Unknown)
        ++stats.unknown;
    // The state travels even when the publication itself was refused: a surface whose source could
    // not be published must read as a refusal (key 0, Unknown), never as "no provenance at all" and
    // never as Single.
    return key != 0 ? ExternalBridgeSourceRef{ key, state }
                    : ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown };
}

// Builds the labelled reach of every source of a labelled boolean: the source polygon itself plus
// every expansion the expansion algorithm itself attributed to that source (`src_id`). The result is
// indexed by the algorithm's own source id, never by an output order.
static std::vector<ExPolygons> build_source_reach(const ExPolygons &sources)
{
    std::vector<ExPolygons> reach(sources.size());
    for (size_t i = 0; i < sources.size(); ++i)
        reach[i] = ExPolygons{ sources[i] };
    return reach;
}

static std::vector<external_bridge_provenance::LabelledReach> make_reach(
    const std::vector<ExternalBridgeSourceRef> &refs, std::vector<ExPolygons> &reach, bool &certification_valid)
{
    std::vector<external_bridge_provenance::LabelledReach> labelled;
    certification_valid = refs.size() == reach.size();
    if (!certification_valid)
        return labelled;
    labelled.reserve(refs.size());
    // Every input takes part, including the ones without a key. Dropping the unlabelled inputs here
    // would make the "an unlabelled input contributed -> Unknown" rule unreachable and would certify
    // a mixed group as Single; a key==0 entry stays in the set and refuses every output it touches.
    for (size_t i = 0; i < refs.size(); ++i)
        labelled.push_back({ refs[i], std::move(reach[i]) });
    return labelled;
}

struct ExpansionZone
{
    ExPolygons                           expolygons;
    Algorithm::RegionExpansionParameters parameters;
    bool                                 expanded_into = false;
};

// Cache for detecting bridge orientation and merging regions with overlapping expansions.
struct Bridge {
    ExPolygon expolygon;
    uint32_t group_id;
    std::vector<Algorithm::RegionExpansionEx>::const_iterator bridge_expansion_begin;
    std::optional<double> angle{std::nullopt};
};

// Group the bridge surfaces by overlaps.
uint32_t group_id(std::vector<Bridge> &bridges, uint32_t src_id) {
    uint32_t group_id = bridges[src_id].group_id;
    while (group_id != src_id) {
        src_id = group_id;
        group_id = bridges[src_id].group_id;
    }
    bridges[src_id].group_id = group_id;
    return group_id;
};

std::vector<Bridge> get_grouped_bridges(
    ExPolygons&& bridge_expolygons,
    const std::vector<Algorithm::RegionExpansionEx>& bridge_expansions
) {
    using namespace Algorithm;

    std::vector<Bridge> result;
    {
        result.reserve(bridge_expansions.size());
        uint32_t group_id = 0;
        for (ExPolygon& expolygon : bridge_expolygons)
            result.push_back({ std::move(expolygon), group_id ++, bridge_expansions.end() });
    }


    // Detect overlaps of bridge anchors inside their respective shell regions.
    // bridge_expansions are sorted by boundary id and source id.
    for (auto expansion_iterator = bridge_expansions.begin(); expansion_iterator != bridge_expansions.end();) {
        auto boundary_region_begin = expansion_iterator;
        auto boundary_region_end = std::find_if(
            next(expansion_iterator),
            bridge_expansions.end(),
            [&](const RegionExpansionEx& expansion){
                return expansion.boundary_id != expansion_iterator->boundary_id;
            }
        );

        // Cache of bboxes per expansion boundary.
        std::vector<BoundingBox> bounding_boxes;
        bounding_boxes.reserve(std::distance(boundary_region_begin, boundary_region_end));
        std::transform(
            boundary_region_begin,
            boundary_region_end,
            std::back_inserter(bounding_boxes),
            [](const RegionExpansionEx& expansion){
                return get_extents(expansion.expolygon.contour);
            }
        );

        // For each bridge anchor of the current source:
        for (;expansion_iterator != boundary_region_end; ++expansion_iterator) {
            auto candidate_iterator = std::next(expansion_iterator);
            for (;candidate_iterator != boundary_region_end; ++candidate_iterator) {
                const BoundingBox& current_bounding_box{
                    bounding_boxes[expansion_iterator - boundary_region_begin]
                };
                const BoundingBox& candidate_bounding_box{
                    bounding_boxes[candidate_iterator - boundary_region_begin]
                };
                if (
                    expansion_iterator->src_id != candidate_iterator->src_id
                    && current_bounding_box.overlap(candidate_bounding_box)
                    // One may ignore holes, they are irrelevant for intersection test.
                    && !intersection(expansion_iterator->expolygon.contour, candidate_iterator->expolygon.contour).empty()
                ) {
                    // The two bridge regions intersect. Give them the same (lower) group id.
                    uint32_t id  = group_id(result, expansion_iterator->src_id);
                    uint32_t id2 = group_id(result, candidate_iterator->src_id);
                    if (id < id2)
                        result[id2].group_id = id;
                    else
                        result[id].group_id = id2;
                }
            }
        }
    }
    return result;
}

void detect_bridge_directions(
    const Algorithm::WaveSeeds& bridge_anchors,
    std::vector<Bridge>& bridges,
    const std::vector<ExpansionZone>& expansion_zones,
    const Polygons& other_regions_anchors
) {
    if (expansion_zones.empty()) {
        throw std::runtime_error("At least one expansion zone must exist!");
    }
    auto it_bridge_anchor = bridge_anchors.begin();
    for (uint32_t bridge_id = 0; bridge_id < uint32_t(bridges.size()); ++ bridge_id) {
        Bridge &bridge = bridges[bridge_id];
        Polygons anchor_areas = ClipperUtils::clip_clipper_polygons_with_subject_bbox(
            other_regions_anchors, get_extents(bridge.expolygon).inflated(SCALED_EPSILON * 2));
        int32_t last_anchor_id = -1;
        for (; it_bridge_anchor != bridge_anchors.end() && it_bridge_anchor->src == bridge_id; ++ it_bridge_anchor) {
            if (last_anchor_id != int(it_bridge_anchor->boundary)) {
                last_anchor_id = int(it_bridge_anchor->boundary);

                unsigned start_index{};
                unsigned end_index{};
                for (const ExpansionZone& expansion_zone: expansion_zones) {
                    end_index += expansion_zone.expolygons.size();
                    if (last_anchor_id < static_cast<int64_t>(end_index)) {
                        append(anchor_areas, to_polygons(expansion_zone.expolygons[last_anchor_id - start_index]));
                        break;
                    }
                    start_index += expansion_zone.expolygons.size();
                }
            }
        }
        Lines lines{to_lines(diff_pl(to_polylines(bridge.expolygon), expand(anchor_areas, float(SCALED_EPSILON))))};
        auto [bridging_dir, unsupported_dist] = detect_bridging_direction(lines, to_polygons(bridge.expolygon));
        bridge.angle = M_PI + std::atan2(bridging_dir.y(), bridging_dir.x());

        if constexpr (false) {
            coordf_t    stroke_width = scale_(0.06);
            BoundingBox bbox         = get_extents(anchor_areas);
            bbox.merge(get_extents(bridge.expolygon));
            bbox.offset(scale_(1.));
            ::Slic3r::SVG
                svg(debug_out_path(("bridge" + std::to_string(*bridge.angle) + "_" /* + std::to_string(this->layer()->bottom_z())*/).c_str()),
                bbox);
            svg.draw(bridge.expolygon, "cyan");
            svg.draw(lines, "green", stroke_width);
            svg.draw(anchor_areas, "red");
        }
    }
}

LabelledSurfaces merge_bridges(
    std::vector<Bridge>& bridges,
    const std::vector<Algorithm::RegionExpansionEx>& bridge_expansions,
    const float closing_radius,
    const std::vector<ExternalBridgeSourceRef>& bridge_refs,
    const std::vector<ExPolygons>& bridge_reach,
    LayerRegion *provenance_owner
) {
    for (auto it = bridge_expansions.begin(); it != bridge_expansions.end(); ) {
        bridges[it->src_id].bridge_expansion_begin = it;
        uint32_t src_id = it->src_id;
        for (++ it; it != bridge_expansions.end() && it->src_id == src_id; ++ it) ;
    }

    // ORCA: the contribution set of the merge stage is *every* labelled seed/reach of this
    // layer/region (unlabelled inputs included), not just the union-find group an output came from.
    // A neighbouring source whose reach survived the closing step may cover part of this output: that
    // has to be seen as a second contribution (Ambiguous) instead of being claimed by the group's own
    // source. The set is built once per merge, from labelled inputs only -- never from outputs.
    std::vector<external_bridge_provenance::LabelledReach> source_reach_set;
    const bool provenance_lockstep = bridge_refs.size() == bridge_reach.size();
    if (provenance_owner != nullptr && provenance_lockstep)
        for (size_t source = 0; source < bridge_refs.size(); ++source)
            source_reach_set.push_back({ bridge_refs[source], bridge_reach[source] });

    LabelledSurfaces result;
    for (uint32_t bridge_id = 0; bridge_id < uint32_t(bridges.size()); ++ bridge_id) {
        if (group_id(bridges, bridge_id) == bridge_id) {
            // Head of the group.
            Polygons acc;
            for (uint32_t bridge_id2 = bridge_id; bridge_id2 < uint32_t(bridges.size()); ++ bridge_id2)
                if (group_id(bridges, bridge_id2) == bridge_id) {
                    append(acc, to_polygons(std::move(bridges[bridge_id2].expolygon)));
                    auto it_bridge_expansion = bridges[bridge_id2].bridge_expansion_begin;
                    assert(it_bridge_expansion == bridge_expansions.end() || it_bridge_expansion->src_id == bridge_id2);
                    for (; it_bridge_expansion != bridge_expansions.end() && it_bridge_expansion->src_id == bridge_id2; ++ it_bridge_expansion)
                        append(acc, to_polygons(it_bridge_expansion->expolygon));
                }
            //FIXME try to be smart and pick the best bridging angle for all?
            if (!bridges[bridge_id].angle) {
                assert(false && "Bridge angle must be pre-calculated!");
            }
            Surface templ{ stBottomBridge, {} };
            templ.bridge_angle = bridges[bridge_id].angle ? *bridges[bridge_id].angle : -1;
            //NOTE: The current regularization of the shells can create small unasigned regions in the object (E.G. benchy)
            // without the following closing operation, those regions will stay unfilled and cause small holes in the expanded surface.
            // look for narrow_ensure_vertical_wall_thickness_region_radius filter.
            ExPolygons final = closing_ex(acc, closing_radius);
            // without safety offset, artifacts are generated (GH #2494)
            // union_safety_offset_ex(acc)
            for (ExPolygon &ex : final) {
                ExternalBridgeSourceRef ref;
                if (provenance_owner != nullptr) {
                    if (provenance_lockstep && !source_reach_set.empty())
                        ref = publish_bridge_record(*provenance_owner, ExternalBridgeSourceStage::Expanded, ex,
                                                    source_reach_set, ExternalBridgeSourceRef{});
                    else
                        ref = ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown };
                }
                Surface surface(templ, std::move(ex));
                surface.set_external_bridge_source(ref);
                result.refs.emplace_back(ref);
                result.surfaces.emplace_back(std::move(surface));
            }
        }
    }
    return result;
}

struct ExpansionResult {
    Algorithm::WaveSeeds anchors;
    std::vector<Algorithm::RegionExpansionEx> expansions;
};

ExpansionResult expand_expolygons(
    const ExPolygons& expolygons,
    std::vector<ExpansionZone>& expansion_zones
) {
    using namespace Algorithm;
    WaveSeeds bridge_anchors;
    std::vector<RegionExpansionEx> bridge_expansions;

    unsigned processed_bridges_count = 0;
    for (ExpansionZone& expansion_zone : expansion_zones) {
        WaveSeeds seeds{wave_seeds(
            expolygons,
            expansion_zone.expolygons,
            expansion_zone.parameters.tiny_expansion,
            true
        )};
        std::vector<RegionExpansionEx> expansions{propagate_waves_ex(
            seeds,
            expansion_zone.expolygons,
            expansion_zone.parameters
        )};

        for (WaveSeed &seed : seeds)
            seed.boundary += processed_bridges_count;
        for (RegionExpansionEx &expansion : expansions)
            expansion.boundary_id += processed_bridges_count;

        expansion_zone.expanded_into = ! expansions.empty();

        append(bridge_anchors, std::move(seeds));
        append(bridge_expansions, std::move(expansions));

        processed_bridges_count += expansion_zone.expolygons.size();
    }
    return {bridge_anchors, bridge_expansions};
}

// Extract bridging surfaces from "surfaces", expand them into "shells" using expansion_params,
// detect bridges.
// Trim "shells" by the expanded bridges.
LabelledSurfaces expand_bridges_detect_orientations(
    Surfaces &surfaces,
    std::vector<ExpansionZone>& expansion_zones,
    const float closing_radius,
    const Polygons& other_regions_anchors,
    LayerRegion *provenance_owner = nullptr
)
{
    LabelledSurfaces result;

    LabelledExpolygons labelled = fill_surfaces_extract_labelled(surfaces, {stBottomBridge});
    ExPolygons bridge_expolygons = std::move(labelled.expolygons);
    if (bridge_expolygons.empty())
        return result;

    // Calculate bridge anchors and their expansions in their respective shell region.
    ExpansionResult expansion_result{expand_expolygons(
        bridge_expolygons,
        expansion_zones
    )};

    // ORCA: the reach of every source is built BEFORE the seeds are moved into the detector, out of
    // labelled inputs only: the seed itself plus the expansions the algorithm attributed to it.
    std::vector<ExPolygons> source_reach;
    // Built whenever a provenance owner exists -- also when *no* input carries a key, because the
    // unlabelled inputs are contributions too and their presence has to reach the classifier instead
    // of being dropped here.
    if (provenance_owner != nullptr) {
        source_reach = build_source_reach(bridge_expolygons);
        for (const Algorithm::RegionExpansionEx &expansion : expansion_result.expansions)
            if (expansion.src_id < source_reach.size())
                source_reach[expansion.src_id].emplace_back(expansion.expolygon);
        for (ExPolygons &reach : source_reach)
            reach = union_ex(reach);
    }

    std::vector<Bridge> bridges{get_grouped_bridges(
        std::move(bridge_expolygons),
        expansion_result.expansions
    )};
    bridge_expolygons.clear();

    std::sort(expansion_result.anchors.begin(), expansion_result.anchors.end(), Algorithm::lower_by_src_and_boundary);
    detect_bridge_directions(expansion_result.anchors, bridges, expansion_zones, other_regions_anchors);

    // Merge the groups with the same group id, produce surfaces by merging source overhangs with their newly expanded anchors.
    std::sort(expansion_result.expansions.begin(), expansion_result.expansions.end(), [](auto &l, auto &r) {
        return l.src_id < r.src_id || (l.src_id == r.src_id && l.boundary_id < r.boundary_id);
    });
    result = merge_bridges(bridges, expansion_result.expansions, closing_radius, labelled.refs,
                           source_reach, provenance_owner);

    // Clip by the expanded bridges. Geometry only: the label of this diff is never regenerated.
    for (ExpansionZone& expansion_zone : expansion_zones)
        if (expansion_zone.expanded_into)
            expansion_zone.expolygons = diff_ex(expansion_zone.expolygons, result.surfaces);
    return result;
}

LabelledSurfaces expand_merge_surfaces(
    Surfaces &surfaces,
    SurfaceType surface_type,
    std::vector<ExpansionZone>& expansion_zones,
    const float closing_radius,
    const ExPolygons& fill_boundaries,
    const double bridge_angle = -1,
    LayerRegion *provenance_owner = nullptr
)
{
    using namespace Slic3r::Algorithm;

    LabelledSurfaces out;
    LabelledExpolygons labelled = fill_surfaces_extract_labelled(surfaces, {surface_type});
    // ORCA: an unlabelled input is a contribution as well (it makes the result Unknown), so tracking
    // cannot be gated on "at least one input happens to carry a key".
    const bool track_provenance = provenance_owner != nullptr;

    ExPolygons src = std::move(labelled.expolygons);
    if (src.empty())
        return out;

    // ORCA: reaches are built from labelled inputs only, before the sources are moved into the merge.
    std::vector<ExPolygons> source_reach;
    if (track_provenance)
        source_reach = build_source_reach(src);

    unsigned processed_expolygons_count = 0;
    std::vector<RegionExpansion> expansions;
    for (ExpansionZone& expansion_zone : expansion_zones) {
        std::vector<RegionExpansion> zone_expansions = propagate_waves(src, expansion_zone.expolygons, expansion_zone.parameters);

        for (RegionExpansion &expansion : zone_expansions)
            expansion.boundary_id += processed_expolygons_count;

        // ORCA: every expansion carries the source id the algorithm itself assigned to it.
        if (track_provenance)
            for (const RegionExpansion &expansion : zone_expansions)
                if (expansion.src_id < source_reach.size())
                    source_reach[expansion.src_id].emplace_back(expansion.polygon);

        processed_expolygons_count += expansion_zone.expolygons.size();
        append(expansions, std::move(zone_expansions));
    }

    std::vector<ExPolygon> expanded = merge_expansions_into_expolygons(ExPolygons(src), std::move(expansions));
    //NOTE: The current regularization of the shells can create small unasigned regions in the object (E.G. benchy)
    // without the following closing operation, those regions will stay unfilled and cause small holes in the expanded surface.
    // look for narrow_ensure_vertical_wall_thickness_region_radius filter.
    // ORCA: the closing must not fuse the fills on both sides of a wall.
    const ExPolygons closed = closing_ex(expanded, closing_radius);
    // Closing regularizes the expansion and must not remove its classified
    // source surfaces through offset rounding. Only added coverage is clipped
    // to the fill boundary; the sources were already clipped when classified.
    expanded = union_ex(src, intersection_ex(closed, fill_boundaries));
    // ORCA: geometry only. The fork's provenance refs are published from the reach computed below,
    // never from the position of a polygon in this output.
    // Trim the zones by the expanded expolygons. ORCA: all of them, the closing reaches into zones not expanded into.
    for (ExpansionZone& expansion_zone : expansion_zones)
        expansion_zone.expolygons = diff_ex(expansion_zone.expolygons, expanded);

    Surface templ{ surface_type, {} };
    templ.bridge_angle = bridge_angle;
    out.surfaces.reserve(expanded.size());
    out.refs.reserve(expanded.size());

    std::vector<external_bridge_provenance::LabelledReach> reach;
    bool reach_certification_valid = true;
    if (track_provenance) {
        for (ExPolygons &source : source_reach)
            source = union_ex(source);
        reach = make_reach(labelled.refs, source_reach, reach_certification_valid);
    }

    for (auto &expoly : expanded) {
        ExternalBridgeSourceRef ref;
        if (track_provenance) {
            if (!reach_certification_valid)
                ref = ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown };
            else if (!reach.empty())
                ref = publish_bridge_record(*provenance_owner, ExternalBridgeSourceStage::Expanded, expoly,
                                            reach, ExternalBridgeSourceRef{});
            else
                ref = ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown };
        }
        Surface surface(templ, std::move(expoly));
        surface.set_external_bridge_source(ref);
        out.refs.emplace_back(ref);
        out.surfaces.emplace_back(std::move(surface));
    }
    return out;
}

static void apply_external_bridge_wall_overlap(Surfaces &bridges, const Polylines &perimeter_boundaries,
                                                  const PrintRegionConfig &region_config, const Flow &bridge_flow,
                                                  const Flow &wall_flow,
                                                  LayerRegion *provenance_owner = nullptr)
{
    // Match the internal bridge / inner-wall overlap semantics: the percentage
    // reduces the wall-center to infill-center inset once. Do not apply the
    // overlap independently to both the bridge boundary and the wall band.
    const double overlap_base = wall_flow.spacing() + 0.5 * bridge_flow.spacing();
    const double external_overlap = region_config.external_bridge_infill_wall_overlap.get_abs_value(overlap_base);
    const double grid_overlap = region_config.external_bridge_grid_infill_wall_overlap.get_abs_value(overlap_base);
    // ORCA: the early return of the overlap stage stays an early *decision* -- but per bridge instead
    // of for the whole function, so that the native record of every bridge exists even with 0%
    // overlap. Nothing geometric happens in either form.
    const bool overlap_disabled = external_overlap <= 0. && grid_overlap <= 0.;

    const float external_overlap_scaled = float(scale_(external_overlap));
    const float grid_overlap_scaled = float(scale_(grid_overlap));
    const float wall_radius = float(scale_(0.5 * wall_flow.width())) + external_overlap_scaled;
    const float grid_wall_radius = float(scale_(0.5 * wall_flow.width()));
    for (Surface &bridge : bridges) {
        // ORCA: the native stage publishes a record of its own instead of overwriting the stage of
        // the seed / expanded / grid cell record. The lineage therefore stays observable (Seed ->
        // Expanded / GridCell -> Native) and `stats.natives` is a real count. The verdict is inherited
        // from the parent and is never upgraded here: a surface that entered the stage without a
        // parent (an unlabelled input) is published as Unknown, which is exactly the "an unlabelled
        // input contributed" refusal. No wall is claimed -- `wall_span_key` stays 0 on purpose.
        ExternalBridgeSourceRecord *record = nullptr;
        if (provenance_owner != nullptr) {
            const ExternalBridgeSourceRef parent = bridge.external_bridge_source_ref();
            const ExternalBridgeSourceRef native_ref = publish_bridge_record(
                *provenance_owner, ExternalBridgeSourceStage::Native, bridge.expolygon,
                std::vector<external_bridge_provenance::LabelledReach>{}, parent,
                bridge.external_bridge_grid_cell_x != 0xffffu,
                bridge.external_bridge_grid_cell_x, bridge.external_bridge_grid_cell_y);
            // The surface now points at its native record: that is the record that carries the
            // footprint the fill generator receives and the overlap outcome.
            bridge.set_external_bridge_source(native_ref);
            if (native_ref.key != 0)
                record = provenance_owner->layer()->mutable_external_bridge_source(
                    provenance_owner->layer()->id(), native_ref.key);
            if (record != nullptr) {
                record->overlap_stage_entered = true;
                record->native_area           = bridge.expolygon.area();
                record->footprint_is_grown    = false;
            }
        }
        // Every outcome below is recorded as data. None of them changes geometry, role, flow or order.
        const auto stamp_outcome = [&](const ExternalBridgeOverlapOutcome outcome) {
            if (record != nullptr)
                record->overlap = outcome;
            if (provenance_owner == nullptr)
                return;
            ExternalBridgeSourceStats &stats = provenance_owner->external_bridge_source_stats();
            switch (outcome) {
            case ExternalBridgeOverlapOutcome::NativeOnly:              ++stats.overlap_native_only; break;
            case ExternalBridgeOverlapOutcome::GrowthAccepted:           ++stats.growth_accepted; break;
            case ExternalBridgeOverlapOutcome::GrowthAbsent:             ++stats.growth_absent; break;
            case ExternalBridgeOverlapOutcome::GrowthRejectedAmbiguous:  ++stats.growth_rejected_ambiguous; break;
            case ExternalBridgeOverlapOutcome::WallBandMissing:          ++stats.wall_band_missing; break;
            case ExternalBridgeOverlapOutcome::GridAreaMissing:          ++stats.grid_area_missing; break;
            default: break;
            }
        };

        if (overlap_disabled) {
            stamp_outcome(ExternalBridgeOverlapOutcome::NativeOnly);
            continue;
        }

        const bool is_grid_bridge = bool(bridge.external_bridge_grid_walls);
        if (is_grid_bridge && !bridge.external_bridge_grid_area) {
            stamp_outcome(ExternalBridgeOverlapOutcome::GridAreaMissing);
            continue;
        }

        // Keep the ordinary overhang-wall seam for grid cells too, but limit it
        // to this cell. Grid walls are an additional, separate seam target.
        ExPolygons wall_band;
        if (!perimeter_boundaries.empty()) {
            wall_band = union_ex(offset(perimeter_boundaries, wall_radius));
        }
        if (is_grid_bridge && !bridge.external_bridge_grid_walls->empty()) {
            append(wall_band, union_ex(offset(*bridge.external_bridge_grid_walls,
                grid_wall_radius)));
            wall_band = union_ex(wall_band);
        }
        if (wall_band.empty()) {
            stamp_outcome(ExternalBridgeOverlapOutcome::WallBandMissing);
            continue;
        }

        // Expand only the part of the bridge surface that is adjacent to an
        // overhang-wall center line. The fill generator therefore receives the
        // seam overlap as its input boundary; no generated bridge path is
        // clipped after the fact.
        const float bridge_overlap_scaled = is_grid_bridge ? grid_overlap_scaled : external_overlap_scaled;
        const ExPolygons grown = offset_ex(ExPolygons{ bridge.expolygon }, bridge_overlap_scaled);
        // Grid wall polylines are already emitted as the wall center line.  Do
        // not add the requested overlap to their wall band a second time: the
        // bridge-side growth above is the complete seam overlap.
        const ExPolygons seam = intersection_ex(grown, wall_band);
        if (seam.empty()) {
            stamp_outcome(ExternalBridgeOverlapOutcome::GrowthAbsent);
            continue;
        }
        ExPolygons merged = union_ex(ExPolygons{ bridge.expolygon });
        append(merged, seam);
        merged = union_ex(merged);
        if (record != nullptr) {
            record->seam_area   = external_bridge_provenance::expolygons_area(seam);
            record->merged_count = uint32_t(merged.size());
            record->merged_area  = external_bridge_provenance::expolygons_area(merged);
        }
        if (merged.size() == 1) {
            bridge.expolygon = std::move(merged.front());
            // Ordinary growth inherits the bridge's existing source only where the producer's
            // seam accounts for the added material. Grid growth needs its own source proof.
            if (record != nullptr) {
                const ExPolygons growth = diff_ex(ExPolygons{ bridge.expolygon },
                                                   ExPolygons{ record->footprint }, ApplySafetyOffset::No);
                const double unproven_growth = external_bridge_provenance::expolygons_area(
                    is_grid_bridge ? growth : diff_ex(growth, seam, ApplySafetyOffset::No));
                record->footprint          = bridge.expolygon;
                record->footprint_is_grown = true;
                if (record->state == ExternalBridgeSourceState::Single &&
                    (!std::isfinite(unproven_growth) || unproven_growth < 0.0 || unproven_growth > 0.0)) {
                    record->state = ExternalBridgeSourceState::Unknown;
                    bridge.set_external_bridge_source(
                        ExternalBridgeSourceRef{ bridge.external_bridge_source_key,
                                                 ExternalBridgeSourceState::Unknown });
                    ++ provenance_owner->external_bridge_source_stats().unknown;
                }
            }
            stamp_outcome(ExternalBridgeOverlapOutcome::GrowthAccepted);
        } else {
            // Geometry is left exactly as it was; no growth is certified and no wall key is granted.
            stamp_outcome(ExternalBridgeOverlapOutcome::GrowthRejectedAmbiguous);
        }
    }
}

void LayerRegion::process_external_surfaces(const Layer *lower_layer, const Polygons *lower_layer_covered)
{
    using namespace Slic3r::Algorithm;

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("4_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Width of the perimeters.
    float shell_width = 0;
    float expansion_min = 0;
    if (int num_perimeters = this->region().config().wall_loops; num_perimeters > 0) {
        Flow external_perimeter_flow = this->flow(frExternalPerimeter);
        Flow perimeter_flow          = this->flow(frPerimeter);
        shell_width  = 0.5f * external_perimeter_flow.scaled_width() + external_perimeter_flow.scaled_spacing();
        shell_width += perimeter_flow.scaled_spacing() * (num_perimeters - 1);
        expansion_min = perimeter_flow.scaled_spacing();
    } else {
        // TODO: Maybe there is better solution when printing with zero perimeters, but this works reasonably well, given the situation
        shell_width   = float(SCALED_EPSILON);
        expansion_min = float(SCALED_EPSILON);;
    }

    // Scaled expansions of the respective external surfaces.
    float                           expansion_top           = shell_width * sqrt(2.);
    float                           expansion_bottom        = expansion_top;
    float                           expansion_bottom_bridge = expansion_top;
    // Expand by waves of expansion_step size (expansion_step is scaled), but with no more steps than max_nr_expansion_steps.
    const float                     expansion_step          = scaled<float>(0.1);
    // Don't take more than max_nr_steps for small expansion_step.
    static constexpr const size_t   max_nr_expansion_steps  = 5;
    // Radius (with added epsilon) to absorb empty regions emering from regularization of ensuring, viz  const float narrow_ensure_vertical_wall_thickness_region_radius = 0.5f * 0.65f * min_perimeter_infill_spacing;
    const float closing_radius = 0.55f * 0.65f * 1.05f * this->flow(frSolidInfill).scaled_spacing();

    // Expand the top / bottom / bridge surfaces into the shell thickness solid infills.
    double     layer_thickness;
    ExPolygons shells = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, { stInternalSolid }, layer_thickness));
        ExPolygons sparse = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, {stInternal}, layer_thickness));
        ExPolygons top_expolygons = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, {stTop}, layer_thickness));
    const auto expansion_params_into_sparse_infill = RegionExpansionParameters::build(expansion_min, expansion_step, max_nr_expansion_steps);
    const auto expansion_params_into_solid_infill  = RegionExpansionParameters::build(expansion_bottom_bridge, expansion_step, max_nr_expansion_steps);

    std::vector<ExpansionZone> expansion_zones{
        ExpansionZone{std::move(shells), expansion_params_into_solid_infill},
        ExpansionZone{std::move(sparse), expansion_params_into_sparse_infill},
        ExpansionZone{std::move(top_expolygons), expansion_params_into_solid_infill},
    };

    SurfaceCollection bridges;
    {
        BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges. layer" << this->layer()->print_z;
        const auto  &region_config    = this->region().config();
        const double custom_angle_deg = region_config.bridge_angle.value;
        const bool   relative_angle   = region_config.relative_bridge_angle.value;
        const double custom_angle_rad = Geometry::deg2rad(custom_angle_deg);

        double align_offset_rad = 0.0;
        if (region_config.align_infill_direction_to_model) {
            auto m = this->layer()->object()->trafo().matrix();
            align_offset_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
        }

        // Orca: The external bridge fill (EBG) bounds where a bridge is detected at all: the seed
        // overhangs and the areas they may expand their anchors into are both limited to it, so
        // that no bridge is grown outside the external bridge boundary.
        // ORCA: that bound is additionally limited to this region's fill area (fill_expolygons):
        // external_bridge_fill_expolygons comes from the slices and does not shrink when extra
        // perimeters take an overhang, while fill_surfaces (hence fill_expolygons) does. Without
        // this intersection an overhang already covered by extra perimeters would seed a bridge
        // again, duplicating extrusion over those walls.
        const ExPolygons bridge_boundary = intersection_ex(this->external_bridge_fill_expolygons, this->fill_expolygons);
        SurfaceCollection bridge_input;
        if (region_config.bottom_shell_layers.value > 0)
            for (const Surface &surface : this->slices.surfaces)
                if (surface.surface_type == stBottomBridge) {
                    // ORCA: the clip is evaluated first, so a seed that the external bridge boundary
                    // removes entirely publishes no record at all (no orphan seed, no inflated
                    // `seeds` count). Same call, same order, same geometry as before.
                    ExPolygons clipped = intersection_ex(ExPolygons{ surface.expolygon },
                                                          bridge_boundary);
                    if (clipped.empty())
                        continue;
                    // The seed record describes the original stBottomBridge slice, before the clip.
                    // Every piece the clip produces inherits the key through Surface's own copy
                    // constructor (Surface(other, expolygon)); no piece is ever matched back to its
                    // parent by position in the output vector.
                    ExternalBridgeSourceRecord seed;
                    seed.stage     = ExternalBridgeSourceStage::Seed;
                    seed.state     = ExternalBridgeSourceState::Single;
                    seed.footprint = surface.expolygon;
                    const uint64_t seed_key = this->add_external_bridge_source(std::move(seed));
                    Surface templ = surface;
                    if (seed_key != 0) {
                        ++ this->external_bridge_source_stats().seeds;
                        templ.set_external_bridge_source(
                            ExternalBridgeSourceRef{ seed_key, ExternalBridgeSourceState::Single });
                    } else {
                        // Publication refused (exhausted id space): geometry is unchanged and no
                        // provenance is claimed.
                        templ.clear_external_bridge_source();
                    }
                    bridge_input.append(std::move(clipped), templ);
                }
        std::vector<ExpansionZone> bridge_expansion_zones = expansion_zones;
        const ExPolygons bridge_seeds = to_expolygons(bridge_input.surfaces);
        for (ExpansionZone &zone : bridge_expansion_zones)
            zone.expolygons = diff_ex(intersection_ex(zone.expolygons, bridge_boundary), bridge_seeds);

        // Orca: The supported parts of the other regions anchor a bridge as well, as one segmented into a region of its own.
        Polygons other_regions_anchors;
        if (lower_layer != nullptr && this->fill_surfaces.has(stBottomBridge))
            for (const LayerRegion *other : this->layer()->regions())
                if (other != this)
                    polygons_append(other_regions_anchors, intersection(other->slices.surfaces, lower_layer->lslices));

        // ORCA: the seeds and their expansion zones are clipped to the external bridge boundary, so the
        // closing is trimmed by that same boundary: growing past it would place a bridge outside the area
        // the external bridge fill is allowed to occupy.
        bridges.surfaces = ((custom_angle_deg > 0.0 && !relative_angle) ?
            expand_merge_surfaces(bridge_input.surfaces, stBottomBridge, bridge_expansion_zones, closing_radius,
                                  bridge_boundary, custom_angle_rad + align_offset_rad, this) :
            expand_bridges_detect_orientations(bridge_input.surfaces, bridge_expansion_zones, closing_radius, other_regions_anchors, this)).surfaces;
        if (custom_angle_deg > 0.0 && relative_angle) {
            for (Surface &bridge_surface : bridges.surfaces) {
                if (bridge_surface.bridge_angle >= 0)
                    bridge_surface.bridge_angle += custom_angle_rad;
            }
        }

        if (region_config.external_bridge_grid_enable) {
            Surfaces split_bridges;
            split_bridges.reserve(bridges.surfaces.size());
            ExternalBridgeGridSettings grid_settings;
            grid_settings.enabled = true;
            grid_settings.cells_x = region_config.external_bridge_grid_cells_x;
            grid_settings.cells_y = region_config.external_bridge_grid_cells_y;
            grid_settings.angle_step_deg = region_config.external_bridge_grid_angle_step;
            for (const Surface &bridge_surface : bridges.surfaces) {
                Surfaces cells = split_external_bridge_surface(bridge_surface, grid_settings);
                for (Surface &cell : cells) {
                    // ORCA: the cell identity is the explicit (x, y) the grid generator used for this
                    // cell, never the position of the cell in the split output. The parent key is
                    // carried as lineage only: it is the surface this cell was cut from.
                    if (cell.external_bridge_grid_cell_x == 0xffff ||
                        cell.external_bridge_grid_cell_y == 0xffff) {
                        // A split result without the generator's real cell identity cannot carry
                        // the parent's certification. Keep the cell geometry, but refuse metadata.
                        cell.set_external_bridge_source(
                            ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown });
                        continue;
                    }
                    const double child_outside_parent = external_bridge_provenance::expolygons_area(
                        diff_ex(ExPolygons{ cell.expolygon }, ExPolygons{ bridge_surface.expolygon },
                                ApplySafetyOffset::No));
                    ExternalBridgeSourceRecord record;
                    record.stage        = ExternalBridgeSourceStage::GridCell;
                    record.grid_member  = true;
                    record.grid_cell_x  = cell.external_bridge_grid_cell_x;
                    record.grid_cell_y  = cell.external_bridge_grid_cell_y;
                    record.parent_key   = cell.external_bridge_source_key;
                    // The cell can only inherit the parent's verdict, and only a parent that exists:
                    // an unlabelled parent makes the cell Unknown, never certifiable.
                    record.state        = record.parent_key == 0 || !std::isfinite(child_outside_parent) ||
                                           child_outside_parent > 0.0
                        ? ExternalBridgeSourceState::Unknown
                        : (cell.external_bridge_source_state == ExternalBridgeSourceState::None
                               ? ExternalBridgeSourceState::Unknown
                               : cell.external_bridge_source_state);
                    record.contributing_sources = record.parent_key != 0 ? 1u : 0u;
                    const ExternalBridgeSourceState state = record.state;
                    const uint64_t key = this->add_external_bridge_source(std::move(record));
                    if (key == 0) {
                        // Refused: the cell keeps its real geometry and identity, but it cannot carry
                        // the parent certification or fall back to a certifiable Single.
                        cell.set_external_bridge_source(
                            ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown });
                        continue;
                    }
                    ExternalBridgeSourceStats &stats = this->external_bridge_source_stats();
                    ++ stats.grid_cells;
                    if (state == ExternalBridgeSourceState::Ambiguous)
                        ++ stats.ambiguous;
                    else if (state == ExternalBridgeSourceState::Unknown)
                        ++ stats.unknown;
                    cell.set_external_bridge_source(ExternalBridgeSourceRef{ key, state });
                }
                surfaces_append(split_bridges, std::move(cells));
            }
            bridges.surfaces = std::move(split_bridges);
        }
        apply_external_bridge_wall_overlap(
            bridges.surfaces,
            this->external_bridge_wall_boundary,
            region_config,
            this->bridging_flow(frInfill, this->layer()->object()->config().thick_bridges),
            this->bridging_flow(frPerimeter, this->layer()->object()->config().thick_bridges),
            this);
        // Preserve the expansion algorithm's ownership transfer: areas assigned
        // to bridges must not remain in the ordinary top/solid/sparse zones.
        for (ExpansionZone &zone : expansion_zones)
            zone.expolygons = diff_ex(zone.expolygons, to_expolygons(bridges.surfaces));
        BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges - done";
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        {
            static int iRun = 0;
            bridges.export_to_svg(debug_out_path("bridges-after-grouping-%d.svg", iRun++).c_str(), true);
        }
#endif
    }

    this->fill_surfaces.remove_types({stTop});
    {
        Surface top_templ(stTop, {});
        top_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones.back().expolygons), top_templ);
    }

    expansion_zones.pop_back();

    expansion_zones.at(0).parameters = RegionExpansionParameters::build(expansion_bottom, expansion_step, max_nr_expansion_steps);
    Surfaces bottoms = expand_merge_surfaces(this->fill_surfaces.surfaces, stBottom, expansion_zones, closing_radius, this->fill_expolygons).surfaces;

    expansion_zones.at(0).parameters = RegionExpansionParameters::build(expansion_top, expansion_step, max_nr_expansion_steps);
    Surfaces tops = expand_merge_surfaces(this->fill_surfaces.surfaces, stTop, expansion_zones, closing_radius, this->fill_expolygons).surfaces;

    // turn too small internal regions into solid regions according to the user setting
    if (!this->layer()->object()->print()->config().spiral_mode && !this->is_spiral_vase_active() && this->region().config().sparse_infill_density.value > 0) {
        // scaling an area requires two calls!
        double min_area = scale_(scale_(this->region().config().minimum_sparse_infill_area.value));
        ExPolygons small_regions{};
        expansion_zones[1].expolygons.erase(std::remove_if(expansion_zones[1].expolygons.begin(), expansion_zones[1].expolygons.end(), [min_area, &small_regions](ExPolygon& ex_polygon) {
            if (ex_polygon.area() <= min_area) {
                small_regions.push_back(ex_polygon);
                return true;
            }
            return false;
        }), expansion_zones[1].expolygons.end());

        if (!small_regions.empty()) {
            expansion_zones[0].expolygons = union_ex(expansion_zones[0].expolygons, small_regions);
        }
    }

//    this->fill_surfaces.remove_types({ stBottomBridge, stBottom, stTop, stInternal, stInternalSolid });
    this->fill_surfaces.clear();
    unsigned zones_expolygons_count = 0;
    for (const ExpansionZone& zone : expansion_zones)
        zones_expolygons_count += zone.expolygons.size();
    reserve_more(this->fill_surfaces.surfaces, zones_expolygons_count + bridges.size() + bottoms.size() + tops.size());
    {
        Surface solid_templ(stInternalSolid, {});
        solid_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones[0].expolygons), solid_templ);
    }
    {
        Surface sparse_templ(stInternal, {});
        sparse_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones[1].expolygons), sparse_templ);
    }
    this->fill_surfaces.append(std::move(bridges.surfaces));
    this->fill_surfaces.append(std::move(bottoms));
    this->fill_surfaces.append(std::move(tops));

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("4_process_external_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}
#else

//#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtMiter, 3.
//#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtMiter, 1.5
#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtSquare, 0.

void LayerRegion::process_external_surfaces(const Layer *lower_layer, const Polygons *lower_layer_covered)
{
    const bool      has_infill = this->region().config().sparse_infill_density.value > 0.;
    //BBS
    auto nozzle_diameter = this->region().nozzle_dmr_avg(this->layer()->object()->print()->config());
    const float margin = float(scale_(EXTERNAL_INFILL_MARGIN));
    const float bridge_margin = std::min(float(scale_(BRIDGE_INFILL_MARGIN)), float(scale_(nozzle_diameter * BRIDGE_INFILL_MARGIN / 0.4)));

    // BBS
    const PrintObjectConfig& object_config = this->layer()->object()->config();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // 1) Collect bottom and bridge surfaces, each of them grown by a fixed 3mm offset
    // for better anchoring.
    // Bottom surfaces, grown.
    Surfaces                    bottom;
    // Bridge surfaces, initialy not grown.
    Surfaces                    bridges;
    // Top surfaces, grown.
    Surfaces                    top;
    // Internal surfaces, not grown.
    Surfaces                    internal;
    // Areas, where an infill of various types (top, bottom, bottom bride, sparse, void) could be placed.
    Polygons                    fill_boundaries = to_polygons(this->fill_expolygons);
    Polygons  					lower_layer_covered_tmp;

    // Collect top surfaces and internal surfaces.
    // Collect fill_boundaries: If we're slicing with no infill, we can't extend external surfaces over non-existent infill.
    // This loop destroys the surfaces (aliasing this->fill_surfaces.surfaces) by moving into top/internal/fill_boundaries!

    {
        // Voids are sparse infills if infill rate is zero.
        Polygons voids;

        double max_grid_area = -1;
        if (this->layer()->lower_layer != nullptr)
            max_grid_area = this->layer()->lower_layer->get_sparse_infill_max_void_area();
        for (const Surface &surface : this->fill_surfaces.surfaces) {
            if (surface.is_top()) {
                // Collect the top surfaces, inflate them and trim them by the bottom surfaces.
                // This gives the priority to bottom surfaces.
                if (max_grid_area < 0 || surface.expolygon.area() < max_grid_area)
                    surfaces_append(top, offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS), surface);
                else
                    //BBS: Don't need to expand too much in this situation. Expand 3mm to eliminate hole and 1mm for contour
                    surfaces_append(top, intersection_ex(offset(surface.expolygon.contour, margin / 3.0, EXTERNAL_SURFACES_OFFSET_PARAMETERS),
                                                         offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS)), surface);
            } else if (surface.surface_type == stBottom || (surface.surface_type == stBottomBridge && lower_layer == nullptr)) {
                // Grown by 3mm.
                surfaces_append(bottom, offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS), surface);
            } else if (surface.surface_type == stBottomBridge) {
                if (! surface.empty())
                    bridges.emplace_back(surface);
            }
            if (surface.is_internal()) {
            	assert(surface.surface_type == stInternal || surface.surface_type == stInternalSolid);
            	if (! has_infill && lower_layer != nullptr)
            		polygons_append(voids, surface.expolygon);
            	internal.emplace_back(std::move(surface));
            }
        }
        if (! has_infill && lower_layer != nullptr && ! voids.empty()) {
        	// Remove voids from fill_boundaries, that are not supported by the layer below.
            if (lower_layer_covered == nullptr) {
            	lower_layer_covered = &lower_layer_covered_tmp;
            	lower_layer_covered_tmp = to_polygons(lower_layer->lslices);
            }
            if (! lower_layer_covered->empty())
            	voids = diff(voids, *lower_layer_covered);
            fill_boundaries = diff(fill_boundaries, voids);
        }
    }

#if 0
    {
        static int iRun = 0;
        bridges.export_to_svg(debug_out_path("bridges-before-grouping-%d.svg", iRun ++), true);
    }
#endif

    if (bridges.empty())
    {
        fill_boundaries = union_safety_offset(fill_boundaries);
    } else
    {
        // 1) Calculate the inflated bridge regions, each constrained to its island.
        ExPolygons               fill_boundaries_ex = union_safety_offset_ex(fill_boundaries);
        std::vector<Polygons>    bridges_grown;
        std::vector<BoundingBox> bridge_bboxes;

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        {
            static int iRun = 0;
            SVG svg(debug_out_path("3_process_external_surfaces-fill_regions-%d.svg", iRun ++).c_str(), get_extents(fill_boundaries_ex));
            svg.draw(fill_boundaries_ex);
            svg.draw_outline(fill_boundaries_ex, "black", "blue", scale_(0.05)); 
            svg.Close();
        }

//        export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
 
        {
            // Bridge expolygons, grown, to be tested for intersection with other bridge regions.
            std::vector<BoundingBox> fill_boundaries_ex_bboxes = get_extents_vector(fill_boundaries_ex);
            bridges_grown.reserve(bridges.size());
            bridge_bboxes.reserve(bridges.size());
            for (size_t i = 0; i < bridges.size(); ++ i) {
                // Find the island of this bridge.
                const Point pt = bridges[i].expolygon.contour.points.front();
                int idx_island = -1;
                for (int j = 0; j < int(fill_boundaries_ex.size()); ++ j)
                    if (fill_boundaries_ex_bboxes[j].contains(pt) && 
                        fill_boundaries_ex[j].contains(pt)) {
                        idx_island = j;
                        break;
                    }
                // Grown by 3mm.
                //BBS: eliminate too narrow area to avoid generating bridge on top layer when wall loop is 1
                //Polygons polys = offset(bridges[i].expolygon, bridge_margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS);
                Polygons polys = offset2({ bridges[i].expolygon }, -scale_(nozzle_diameter * 0.1), bridge_margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS);
                if (idx_island == -1) {
				    BOOST_LOG_TRIVIAL(trace) << "Bridge did not fall into the source region!";
                } else {
                    // Found an island, to which this bridge region belongs. Trim it,
                    polys = intersection(polys, fill_boundaries_ex[idx_island]);
                }
                bridge_bboxes.push_back(get_extents(polys));
                bridges_grown.push_back(std::move(polys));
            }
        }

        // 2) Group the bridge surfaces by overlaps.
        std::vector<size_t> bridge_group(bridges.size(), (size_t)-1);
        size_t n_groups = 0; 
        for (size_t i = 0; i < bridges.size(); ++ i) {
            // A grup id for this bridge.
            size_t group_id = (bridge_group[i] == size_t(-1)) ? (n_groups ++) : bridge_group[i];
            bridge_group[i] = group_id;
            // For all possibly overlaping bridges:
            for (size_t j = i + 1; j < bridges.size(); ++ j) {
                if (! bridge_bboxes[i].overlap(bridge_bboxes[j]))
                    continue;
                if (intersection(bridges_grown[i], bridges_grown[j]).empty())
                    continue;
                // The two bridge regions intersect. Give them the same group id.
                if (bridge_group[j] != size_t(-1)) {
                    // The j'th bridge has been merged with some other bridge before.
                    size_t group_id_new = bridge_group[j];
                    for (size_t k = 0; k < j; ++ k)
                        if (bridge_group[k] == group_id)
                            bridge_group[k] = group_id_new;
                    group_id = group_id_new;
                }
                bridge_group[j] = group_id;
            }
        }

        // 3) Merge the groups with the same group id, detect bridges.
        {
			BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges. layer" << this->layer()->print_z << ", bridge groups: " << n_groups;
            for (size_t group_id = 0; group_id < n_groups; ++ group_id) {
                size_t n_bridges_merged = 0;
                size_t idx_last = (size_t)-1;
                for (size_t i = 0; i < bridges.size(); ++ i) {
                    if (bridge_group[i] == group_id) {
                        ++ n_bridges_merged;
                        idx_last = i;
                    }
                }
                if (n_bridges_merged == 0)
                    // This group has no regions assigned as these were moved into another group.
                    continue;
                // Collect the initial ungrown regions and the grown polygons.
                ExPolygons  initial;
                Polygons    grown;
                for (size_t i = 0; i < bridges.size(); ++ i) {
                    if (bridge_group[i] != group_id)
                        continue;
                    initial.push_back(std::move(bridges[i].expolygon));
                    polygons_append(grown, bridges_grown[i]);
                }
                // detect bridge direction before merging grown surfaces otherwise adjacent bridges
                // would get merged into a single one while they need different directions
                // also, supply the original expolygon instead of the grown one, because in case
                // of very thin (but still working) anchors, the grown expolygon would go beyond them
                // ORCA: Relative/Align Bridge Angle
                const auto &region_config   = this->region().config();
                const double custom_angle_deg = region_config.bridge_angle.value;
                const bool   relative_angle   = region_config.relative_bridge_angle.value;
                const double custom_angle_rad = Geometry::deg2rad(custom_angle_deg);

                double align_offset_rad = 0.0;
                if (region_config.align_infill_direction_to_model) {
                    auto m = this->layer()->object()->trafo().matrix();
                    align_offset_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
                }

                if (custom_angle_deg > 0.0 && !relative_angle) {
                    bridges[idx_last].bridge_angle = custom_angle_rad + align_offset_rad;
                } else {
                    auto [bridging_dir, unsupported_dist] = detect_bridging_direction(to_polygons(initial), to_polygons(lower_layer->lslices));
                    bridges[idx_last].bridge_angle = PI + std::atan2(bridging_dir.y(), bridging_dir.x());
                    if (custom_angle_deg > 0.0 && relative_angle)
                        bridges[idx_last].bridge_angle += custom_angle_rad;
                }

                /*
                BridgeDetector bd(initial, lower_layer->lslices, this->bridging_flow(frInfill, object_config.thick_bridges).scaled_width());
                #ifdef SLIC3R_DEBUG
                printf("Processing bridge at layer %zu:\n", this->layer()->id());
                #endif
                //BBS: use 0 as custom angle to enable auto detection all the time
                double custom_angle = Geometry::deg2rad(this->region().config().bridge_angle.value);
                if(custom_angle > 0)
                        bridges[idx_last].bridge_angle = custom_angle;
				else if (bd.detect_angle(custom_angle)) {
                    bridges[idx_last].bridge_angle = bd.angle;
                    if (this->layer()->object()->has_support()) {
//                        polygons_append(this->bridged, bd.coverage());
                        append(this->unsupported_bridge_edges, bd.unsupported_edges());
                    }
				} else if (custom_angle > 0) {
					// Bridge was not detected (likely it is only supported at one side). Still it is a surface filled in
					// using a bridging flow, therefore it makes sense to respect the custom bridging direction.
					bridges[idx_last].bridge_angle = custom_angle;
                }
                */
                // without safety offset, artifacts are generated (GH #2494)
                ExternalBridgeGridSettings grid_settings;
                grid_settings.enabled = region_config.external_bridge_grid_enable;
                grid_settings.cells_x = region_config.external_bridge_grid_cells_x;
                grid_settings.cells_y = region_config.external_bridge_grid_cells_y;
                grid_settings.angle_step_deg = region_config.external_bridge_grid_angle_step;
                for (ExPolygon &bridge_expolygon : union_safety_offset_ex(grown)) {
                    Surface bridge_surface(bridges[idx_last], std::move(bridge_expolygon));
                    surfaces_append(bottom, split_external_bridge_surface(bridge_surface, grid_settings));
                }
            }

            fill_boundaries = to_polygons(fill_boundaries_ex);
			BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges - done";
		}

    #if 0
        {
            static int iRun = 0;
            bridges.export_to_svg(debug_out_path("bridges-after-grouping-%d.svg", iRun ++), true);
        }
    #endif
    }

    Surfaces new_surfaces;
    {
        // Merge top and bottom in a single collection.
        surfaces_append(top, std::move(bottom));
        // Intersect the grown surfaces with the actual fill boundaries.
        Polygons bottom_polygons = to_polygons(bottom);
        for (size_t i = 0; i < top.size(); ++ i) {
            Surface &s1 = top[i];
            if (s1.empty())
                continue;
            Polygons polys;
            polygons_append(polys, to_polygons(std::move(s1)));
            for (size_t j = i + 1; j < top.size(); ++ j) {
                Surface &s2 = top[j];
                if (! s2.empty() && surfaces_could_merge(s1, s2)) {
                    polygons_append(polys, to_polygons(std::move(s2)));
                    s2.clear();
                }
            }
            if (s1.is_top())
                // Trim the top surfaces by the bottom surfaces. This gives the priority to the bottom surfaces.
                polys = diff(polys, bottom_polygons);
            surfaces_append(
                new_surfaces,
                // Don't use a safety offset as fill_boundaries were already united using the safety offset.
                intersection_ex(polys, fill_boundaries),
                s1);
        }
    }
    
    // Subtract the new top surfaces from the other non-top surfaces and re-add them.
    Polygons new_polygons = to_polygons(new_surfaces);
    for (size_t i = 0; i < internal.size(); ++ i) {
        Surface &s1 = internal[i];
        if (s1.empty())
            continue;
        Polygons polys;
        polygons_append(polys, to_polygons(std::move(s1)));
        for (size_t j = i + 1; j < internal.size(); ++ j) {
            Surface &s2 = internal[j];
            if (! s2.empty() && surfaces_could_merge(s1, s2)) {
                polygons_append(polys, to_polygons(std::move(s2)));
                s2.clear();
            }
        }
        ExPolygons new_expolys = diff_ex(polys, new_polygons);
        polygons_append(new_polygons, to_polygons(new_expolys));
        surfaces_append(new_surfaces, std::move(new_expolys), s1);
    }
    
    this->fill_surfaces.surfaces = std::move(new_surfaces);

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}
#endif

void LayerRegion::prepare_fill_surfaces()
{
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_slices_to_svg_debug("2_prepare_fill_surfaces-initial");
    export_region_fill_surfaces_to_svg_debug("2_prepare_fill_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */ 

    /*  Note: in order to make the psPrepareInfill step idempotent, we should never
        alter fill_surfaces boundaries on which our idempotency relies since that's
        the only meaningful information returned by psPerimeters. */
    
    // Global spiral vase mode applies to every layer here, including the bottom layers.
    const bool spiral_mode = this->layer()->object()->print()->config().spiral_mode || this->is_spiral_vase_active();

    // if no solid layers are requested, turn top/bottom surfaces to internal
    if (!spiral_mode && this->region().config().top_shell_layers == 0) {
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.is_top())
                //BBS
                //surface.surface_type = this->layer()->object()->config().infill_only_where_needed ? stInternalVoid : stInternal;
                surface.surface_type = PrintObject::infill_only_where_needed ? stInternalVoid : stInternal;
    }
    if (this->region().config().bottom_shell_layers == 0) {
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.is_bottom()) // (surface.surface_type == stBottom)
                surface.surface_type = stInternal;
    }

    if (!spiral_mode && sparse_infill_prints_solid(this->region().config())) {
        // Turn all internal sparse infill into solid infill, if sparse_infill_density is 100%
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.surface_type == stInternal)
                surface.surface_type = stInternalSolid;
    }

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_slices_to_svg_debug("2_prepare_fill_surfaces-final");
    export_region_fill_surfaces_to_svg_debug("2_prepare_fill_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}

double LayerRegion::infill_area_threshold() const
{
    double ss = this->flow(frSolidInfill).scaled_spacing();
    return ss*ss;
}

void LayerRegion::trim_surfaces(const Polygons &trimming_polygons)
{
#ifndef NDEBUG
    for (const Surface &surface : this->slices.surfaces)
        assert(surface.surface_type == stInternal);
#endif /* NDEBUG */
	this->slices.set(intersection_ex(this->slices.surfaces, trimming_polygons), stInternal);
}

void LayerRegion::elephant_foot_compensation_step(const float elephant_foot_compensation_perimeter_step, const Polygons &trimming_polygons)
{
#ifndef NDEBUG
    for (const Surface &surface : this->slices.surfaces)
        assert(surface.surface_type == stInternal);
#endif /* NDEBUG */
    Polygons tmp = intersection(this->slices.surfaces, trimming_polygons);
    append(tmp, diff(this->slices.surfaces, opening(this->slices.surfaces, elephant_foot_compensation_perimeter_step)));
    this->slices.set(union_ex(tmp), stInternal);
}

void LayerRegion::export_region_slices_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (Surfaces::const_iterator surface = this->slices.surfaces.begin(); surface != this->slices.surfaces.end(); ++surface)
        bbox.merge(get_extents(surface->expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (Surfaces::const_iterator surface = this->slices.surfaces.begin(); surface != this->slices.surfaces.end(); ++surface)
        svg.draw(surface->expolygon, surface_type_to_color_name(surface->surface_type), transparency);
    for (Surfaces::const_iterator surface = this->fill_surfaces.surfaces.begin(); surface != this->fill_surfaces.surfaces.end(); ++surface)
        svg.draw(surface->expolygon.lines(), surface_type_to_color_name(surface->surface_type));
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void LayerRegion::export_region_slices_to_svg_debug(const char *name) const
{
    static std::map<std::string, size_t> idx_map;
    size_t &idx = idx_map[name];
    this->export_region_slices_to_svg(debug_out_path("LayerRegion-slices-%s-%d.svg", name, idx ++).c_str());
}

void LayerRegion::export_region_fill_surfaces_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (Surfaces::const_iterator surface = this->fill_surfaces.surfaces.begin(); surface != this->fill_surfaces.surfaces.end(); ++surface)
        bbox.merge(get_extents(surface->expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (const Surface &surface : this->fill_surfaces.surfaces) {
        svg.draw(surface.expolygon, surface_type_to_color_name(surface.surface_type), transparency);
        svg.draw_outline(surface.expolygon, "black", "blue", scale_(0.05)); 
    }
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void LayerRegion::export_region_fill_surfaces_to_svg_debug(const char *name) const
{
    static std::map<std::string, size_t> idx_map;
    size_t &idx = idx_map[name];
    this->export_region_fill_surfaces_to_svg(debug_out_path("LayerRegion-fill_surfaces-%s-%d.svg", name, idx ++).c_str());
}

void LayerRegion::simplify_entity_collection(ExtrusionEntityCollection* entity_collection)
{
    for (size_t i = 0; i < entity_collection->entities.size(); i++) {
        if (ExtrusionEntityCollection* collection = dynamic_cast<ExtrusionEntityCollection*>(entity_collection->entities[i]))
            this->simplify_entity_collection(collection);
        else if (ExtrusionPath* path = dynamic_cast<ExtrusionPath*>(entity_collection->entities[i]))
            this->simplify_path(path);
        else if (ExtrusionMultiPath* multipath = dynamic_cast<ExtrusionMultiPath*>(entity_collection->entities[i]))
            this->simplify_multi_path(multipath);
        else if (ExtrusionLoop* loop = dynamic_cast<ExtrusionLoop*>(entity_collection->entities[i]))
            this->simplify_loop(loop);
        else
            throw Slic3r::InvalidArgument("Invalid extrusion entity supplied to simplify_entity_collection()");
    }
}

void LayerRegion::simplify_path(ExtrusionPath* path)
{
    const auto &print_config = this->layer()->object()->print()->config();
    const ArcFittingMode arc_fitting = print_config.enable_arc_fitting.value;
    const bool is_sparse_infill = path->role() == erInternalInfill;
    const auto scaled_resolution = scaled<double>(print_config.resolution.value);

    if (!print_config.spiral_mode && !this->is_spiral_vase_active() &&
        (arc_fitting == ArcFittingMode::Enabled || (arc_fitting == ArcFittingMode::SparseInfill && is_sparse_infill))) {
        path->simplify_by_fitting_arc(is_sparse_infill ? SCALED_SPARSE_INFILL_RESOLUTION : scaled_resolution);
    } else {
        path->simplify(scaled_resolution);
    }
}

void LayerRegion::simplify_multi_path(ExtrusionMultiPath* multipath)
{
    for (ExtrusionPath &path : multipath->paths)
        this->simplify_path(&path);
}

void LayerRegion::simplify_loop(ExtrusionLoop* loop)
{
    for (ExtrusionPath &path : loop->paths)
        this->simplify_path(&path);
}

}
 
