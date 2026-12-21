#ifndef slic3r_Layer_hpp_
#define slic3r_Layer_hpp_

#include "Polyline.hpp"
#include "Polygon.hpp"
#include "Line.hpp"
#include "libslic3r.h"
#include "BoundingBox.hpp"
#include "Flow.hpp"
#include "SurfaceCollection.hpp"
#include "ExtrusionEntityCollection.hpp"
#include <vector>
#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <string>
#include <functional>
#include "ExPolygon.hpp"
#include "ExternalBridgeSourceKey.hpp"

namespace Slic3r { class ExtrusionLoop; }
namespace Slic3r { class ExtrusionMultiPath; }
namespace Slic3r { class ExtrusionPath; }
namespace Slic3r {

class ExPolygon;
using ExPolygons = std::vector<ExPolygon>;
class Layer;
using LayerPtrs = std::vector<Layer*>;
class LayerRegion;
using LayerRegionPtrs = std::vector<LayerRegion*>;
class PrintRegion;
class PrintRegionConfig;
class PrintObject;
class Print;

namespace FillAdaptive {
    struct RegionOctrees;
};

namespace FillLightning {
    class Generator;
};

namespace sla {
    class IndexedMesh;
};

// ORCA: generation-time external bridge provenance (observational only).
//
// One record per bridge surface, published by the code that actually produced that surface and
// mutated along the pipeline of the very same generation. It is never read by a geometric decision:
// it exists so that a consumer can certify a bridge deposit from *recorded* facts (which source
// contributed, which stage, which grid cell, what the native footprint was, which overlap outcome
// the wall stage took) instead of reconstructing a source from the final geometry, an output count,
// a distance or an emission order.
//
// A record never claims a wall: `wall_span_key` is only set when a wall span association already
// exists at generation time. For external bridges no such association exists at this point, so it
// stays 0 and the wall identity has to come from the wall path itself (see the handoff document).
struct ExternalBridgeSourceRecord
{
    // Slot number inside (layer generation, print region). 1-based, never 0 in a published record.
    uint32_t                  id = 0;
    // Owning Layer's external-bridge generation. Together with id and the region it forms
    // ExternalBridgeSourceKey, so a key of a previous pass of the same layer cannot alias.
    uint32_t                  generation = 0;
    int                       layer_id = -1;
    // PrintRegion::print_region_id() of the single region that published this record.
    int                       print_region_id = -1;
    ExternalBridgeSourceState state = ExternalBridgeSourceState::None;
    ExternalBridgeSourceStage stage = ExternalBridgeSourceStage::None;

    // Lineage: seed -> expanded -> grid cell -> native -> (growth). 0 for a seed.
    ExternalBridgeSourceKey   parent_key = 0;
    // Set only for a grid cell, from the explicit (x, y) the grid generator used. 0xffff = not a cell.
    bool                      grid_member = false;
    unsigned short            grid_cell_x = 0xffff;
    unsigned short            grid_cell_y = 0xffff;

    // External bridge wall overlap stage, as decided by the existing geometric code.
    ExternalBridgeOverlapOutcome overlap = ExternalBridgeOverlapOutcome::NotEvaluated;
    bool                      overlap_stage_entered = false;
    double                    native_area = 0.0;
    double                    seam_area   = 0.0;
    double                    merged_area = 0.0;
    uint32_t                  merged_count = 0;
    // Only ever set from an association that already existed at generation time. Never derived from
    // a nearest-wall search, from an intersection with a generated deposit or from an output order.
    uint64_t                  wall_span_key = 0;

    // Labelled-input contribution audit: computed by intersecting the produced geometry with
    // polygon sets built from labelled inputs only.
    uint32_t                  contributing_sources = 0;
    double                    contributing_area = 0.0;
    double                    unattributed_area = 0.0;

    // The geometry of the stage this record describes:
    //   Seed      -- the original stBottomBridge slice, before it was clipped to the bridge boundary;
    //   GridCell  -- empty (the cell geometry is the one the native stage records);
    //   Native    -- the native footprint handed to the wall overlap stage, i.e. the shape the fill
    //                generator actually received;
    //   and, when the overlap stage wrote a grown extent back, the merged footprint with
    //   `footprint_is_grown` set. It is a copy of the geometry the algorithms produced, never a
    //   re-derivation of it.
    ExPolygon                 footprint;
    bool                      footprint_is_grown = false;
};

// ORCA: auditable counters for the external bridge provenance of one generation. Every one of them
// is a *miss* on the positive side: nothing here can widen a match.
struct ExternalBridgeSourceStats
{
    uint32_t records_published = 0;
    uint32_t records_rejected  = 0;   // overflow / unusable id space
    uint32_t seeds             = 0;
    uint32_t expanded          = 0;
    uint32_t grid_cells        = 0;
    uint32_t natives           = 0;
    uint32_t ambiguous         = 0;   // surfaces published as Ambiguous
    uint32_t unknown           = 0;   // surfaces published as Unknown
    uint32_t overlap_native_only = 0;
    uint32_t growth_accepted = 0;
    uint32_t growth_absent   = 0;
    uint32_t growth_rejected_ambiguous = 0;
    uint32_t wall_band_missing = 0;
    uint32_t grid_area_missing = 0;
    uint32_t paths_tagged   = 0;      // bridge paths that received a certifiable source key
    uint32_t paths_rejected = 0;      // bridge paths deliberately left at key 0
};

class LayerRegion
{
public:
    Layer*                      layer()         { return m_layer; }
    const Layer*                layer() const   { return m_layer; }
    const PrintRegion&          region() const  { return *m_region; }

    const SurfaceCollection& get_slices() const { return slices; }

    // collection of surfaces generated by slicing the original geometry
    // divided by type top/bottom/internal
    SurfaceCollection           slices;
    // Backed up slices before they are split into top/bottom/internal.
    // Only backed up for multi-region layers or layers with elephant foot compensation.
    //FIXME Review whether not to simplify the code by keeping the raw_slices all the time.
    ExPolygons                  raw_slices;

    // collection of extrusion paths/loops filling gaps
    // These fills are generated by the perimeter generator.
    // They are not printed on their own, but they are copied to this->fills during infill generation.
    ExtrusionEntityCollection   thin_fills;

    // Unspecified fill polygons, used for overhang detection ("ensure vertical wall thickness feature")
    // and for re-starting of infills.
    ExPolygons                  fill_expolygons;
    // collection of surfaces for infill generation
    SurfaceCollection           fill_surfaces;
    // BBS: Unspecified fill polygons, used for interecting when we don't want the infill/perimeter overlap
    ExPolygons                  fill_no_overlap_expolygons;
    // Fill boundary using the internal-bridge overlap value, generated by the
    // same PerimeterGenerator offset chain as ordinary infill.
    ExPolygons                  fill_internal_bridge_expolygons;
    // Clean perimeter-derived boundary reserved for external bridge detection.
    ExPolygons                  external_bridge_fill_expolygons;
    // Center lines of the innermost overhang perimeters, used to localize
    // external bridge/infill overlap to the bridge-wall seam.
    Polylines                   external_bridge_wall_boundary;

    // ORCA: external bridge generation-time provenance (observational only).
    // One table per (layer, region): the regions of one layer are processed in parallel, so a shared
    // layer-wide vector would need a lock and a slot allocator. The key carries the region id, so a
    // record can only ever be resolved inside the table of the region that published it.
    uint64_t                        add_external_bridge_source(ExternalBridgeSourceRecord record);
    void                            clear_external_bridge_sources();
    const std::vector<ExternalBridgeSourceRecord>& external_bridge_sources() const
        { return m_external_bridge_sources; }
    // Producer-side access, same generation only: the pipeline stages of this region stamp the
    // record they just published (native / growth), they never touch another region's table.
    std::vector<ExternalBridgeSourceRecord>& mutable_external_bridge_sources()
        { return m_external_bridge_sources; }
    ExternalBridgeSourceStats&       external_bridge_source_stats()       { return m_external_bridge_stats; }
    const ExternalBridgeSourceStats& external_bridge_source_stats() const { return m_external_bridge_stats; }

    // collection of expolygons representing the bridged areas (thus not
    // needing support material)
//    Polygons                    bridged;

    // collection of polylines representing the unsupported bridge edges
    Polylines          			unsupported_bridge_edges;

    // ordered collection of extrusion paths/loops to build all perimeters
    // (this collection contains only ExtrusionEntityCollection objects)
    ExtrusionEntityCollection   perimeters;

    // ordered collection of extrusion paths to fill surfaces
    // (this collection contains only ExtrusionEntityCollection objects)
    ExtrusionEntityCollection   fills;

    Flow    flow(FlowRole role) const;
    Flow    flow(FlowRole role, double layer_height) const;
    Flow    bridging_flow(FlowRole role, bool thick_bridge = false) const;

    void    slices_to_fill_surfaces_clipped();
    void    prepare_fill_surfaces();
    //BBS
    void    make_perimeters(const SurfaceCollection &slices, const LayerRegionPtrs &compatible_regions, SurfaceCollection* fill_surfaces, ExPolygons* fill_no_overlap, ExPolygons* fill_internal_bridge, ExPolygons* external_bridge_fill, Polylines* external_bridge_wall_boundary);
    void    process_external_surfaces(const Layer *lower_layer, const Polygons *lower_layer_covered);
    double  infill_area_threshold() const;
    // Trim surfaces by trimming polygons. Used by the elephant foot compensation at the 1st layer.
    void    trim_surfaces(const Polygons &trimming_polygons);
    // Single elephant foot compensation step, used by the elephant foor compensation at the 1st layer.
    // Trim surfaces by trimming polygons (shrunk by an elephant foot compensation step), but don't shrink narrow parts so much that no perimeter would fit.
    void    elephant_foot_compensation_step(const float elephant_foot_compensation_perimeter_step, const Polygons &trimming_polygons);

    void    export_region_slices_to_svg(const char *path) const;
    void    export_region_fill_surfaces_to_svg(const char *path) const;
    // Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
    void    export_region_slices_to_svg_debug(const char *name) const;
    void    export_region_fill_surfaces_to_svg_debug(const char *name) const;

    // Is there any valid extrusion assigned to this LayerRegion?
    bool    has_extrusions() const { return ! this->perimeters.entities.empty() || ! this->fills.entities.empty(); }

    // True when this region/layer should use spiral vase slicing (global spiral_mode or per-height-range range_spiral_mode).
    // Global spiral respects bottom_shell_layers below the spiral; per-range spiral does not inside the band.
    bool    is_spiral_vase_active() const;
    //BBS
    void    simplify_infill_extrusion_entity() { simplify_entity_collection(&fills); }
    void    simplify_wall_extrusion_entity() { simplify_entity_collection(&perimeters); }
private:
    void    simplify_entity_collection(ExtrusionEntityCollection* entity_collection);
    void    simplify_path(ExtrusionPath* path);
    void    simplify_multi_path(ExtrusionMultiPath* multipath);
    void    simplify_loop(ExtrusionLoop* loop);

protected:
    friend class Layer;
    friend class PrintObject;

    LayerRegion(Layer *layer, const PrintRegion *region) : m_layer(layer), m_region(region) {}
    ~LayerRegion() {}

private:
    Layer             *m_layer;
    const PrintRegion *m_region;
    // ORCA: observational external bridge provenance of this region, rebuilt with the layer's
    // perimeter pass. Exclusively written by this region's own process_external_surfaces run.
    std::vector<ExternalBridgeSourceRecord> m_external_bridge_sources;
    ExternalBridgeSourceStats               m_external_bridge_stats;
    uint32_t                                m_next_external_bridge_source_id = 1;
};

// ORCA: Observational external-bridge-seam provenance.
//
// An ordinary overhang wall span is registered here by the perimeter generator at the moment the
// contour/hole orientation is still known, so the local material side is a *recorded* fact rather
// than something guessed later from bridge geometry. Records are read-only once the perimeter pass
// is done, are addressed by value (never by pointer, vector position or emission order) and are
// rebuilt with the layer. They carry nothing that is printed: the G-code consumer only uses them to
// decide whether an already emitted wall move may take the existing inline seam fan marker.
enum class SeamWallSide : int8_t
{
    Unknown = 0,
    Left    = 1,   // material lies left of the canonical directed centreline
    Right   = -1,  // material lies right of the canonical directed centreline
};

struct SeamWallSpan
{
    // Slot number inside (layer, generation). 1-based, never 0 in a published record, unique for
    // the whole generation because ids are handed out across all regions of one pass.
    uint32_t     id = 0;
    // The external-bridge generation of the owning Layer that published this record. Together with
    // `id` and the region it forms ExternalBridgeSourceKey (it has nothing to do with
    // ExtrusionPath::wall_span_key), so a key from a previous pass of the same layer cannot alias a
    // freshly published record even though ids restart at 1.
    uint32_t     generation = 0;
    // Owning Layer::id(). It is the other half of the lookup contract: a key is only meaningful
    // together with the layer that published it, because the same (generation, region, slot) triple
    // exists on many layers at once. A resolver must be handed both halves and must miss on a
    // mismatch; a bare key proves nothing on its own.
    int          layer_id = -1;
    // PrintRegion::print_region_id() of the region that published this record. It identifies the
    // record table the key resolves in -- NOT the region that later emits the paths: `group_fills`
    // merges the same fill parameters across regions, so a tagged path can be emitted by a region
    // other than this one. A consumer must not require key.region == its own emission region.
    int          print_region_id = -1;
    int          inset_idx = -1;
    // `(loop.loop_role() & elrHole) == 0` of the source ring.
    bool         is_contour = true;
    // The canonical line returns to its own start point, i.e. its end parameter *is* its start
    // parameter and its total arc length. Consumers must treat its parameterisation as circular.
    bool         closed = false;
    SeamWallSide side = SeamWallSide::Unknown;
    // Half width of the narrowest / widest extrusion path carrying this key, in scaled units.
    double       min_half_width = 0.0;
    double       max_half_width = 0.0;
    // Canonical directed centreline in object-local scaled XY, as generated. Reversing, clipping,
    // splitting or re-ordering an extrusion path never rewrites it: consumers project the emitted
    // move onto it, so a reversed copy only swaps the parameter order, not the material side.
    Polyline     line;
    // Diagnostic only: identifies the source ring whose runs share it. It is never a key, never
    // looked up and never compared for ownership (several spans of one ring share the value).
    uint32_t     diagnostic_wall_id = 0;
};

// ORCA: auditable counters for the observational seam provenance of one layer generation. They
// exist so that "why did this wall get no key" can be answered from data instead of guessed:
// every counter is a *miss* on the positive side, never a widened match.
struct SeamProvenanceStats
{
    uint32_t spans_published = 0;        // span records successfully published
    uint32_t spans_rejected  = 0;        // runs rejected (degenerate line, unknown side, overflow)
    uint32_t runs_split      = 0;        // overhang run cut because two paths were not adjacent
    uint32_t degenerate_paths = 0;       // overhang paths skipped: no width or fewer than 2 points
    uint32_t unkeyed_overhang_paths = 0; // erOverhangPerimeter paths left without a key (all causes)
    uint32_t open_fragment_paths = 0;    // overhang paths outside any ExtrusionLoop (open Arachne)
    uint32_t inset_fallback  = 0;        // 1 when the innermost-inset lookup failed: nothing published
};

class Layer
{
public:
    // Sequential index of this layer in PrintObject::m_layers, offsetted by the number of raft layers.
    size_t              id() const          { return m_id; }
    void                set_id(size_t id)   { m_id = id; }
    PrintObject*        object()            { return m_object; }
    const PrintObject*  object() const      { return m_object; }

    Layer              *upper_layer;
    Layer              *lower_layer;
    bool                slicing_errors;
    coordf_t            slice_z;       // Z used for slicing in unscaled coordinates
    coordf_t            print_z;       // Z used for printing in unscaled coordinates
    coordf_t            height;        // layer height in unscaled coordinates
    coordf_t            bottom_z() const { return this->print_z - this->height; }
    // True if Z anti-aliasing (ZAA) slices this layer at zaa_min_z above its bottom instead of at
    // its mid height, i.e. this is one of the layers ZAA resamples (see compute_slice_z()). Raft
    // and support layers are never such a layer, and neither is the first object layer, which ZAA
    // keeps sampling at its mid height.
    bool                zaa_sampling_layer() const { return m_zaa_sampling_layer; }

    //Extrusions estimated to be seriously malformed, estimated during "Estimating curled extrusions" step. These lines should be avoided during fast travels.
    CurledLines         curled_lines;

    // BBS
    mutable ExPolygons          sharp_tails;
    mutable ExPolygons          cantilevers;
    mutable std::vector<float>  sharp_tails_height;

    // Collection of expolygons generated by slicing the possibly multiple meshes of the source geometry
    // (with possibly differing extruder ID and slicing parameters) and merged.
    // For the first layer, if the Elephant foot compensation is applied, this lslice is uncompensated, therefore
    // it includes the Elephant foot effect, thus it corresponds to the shape of the printed 1st layer.
    // These lslices aka islands are chained by the shortest traverse distance and this traversal
    // order will be applied by the G-code generator to the extrusions fitting into these lslices.
    // These lslices are also used to detect overhangs and overlaps between successive layers, therefore it is important
    // that the 1st lslice is not compensated by the Elephant foot compensation algorithm.
    ExPolygons 				 lslices;
    ExPolygons 				 lslices_extrudable;  // BBS: the extrudable part of lslices used for tree support
    std::vector<BoundingBox> lslices_bboxes;
    // Orca: for separated infills / per-model centering / octree infills. Aligned with lslices: for each
    // island, the 3D connected body (across all layers) it belongs to, indexing
    // PrintObject::separated_body_bboxes(). Populated by PrintObject::prepare_infill() only when needed.
    std::vector<size_t>      lslices_separated_component_ids;

    // BBS
    ExPolygons              loverhangs;
    BoundingBox             loverhangs_bbox;
    size_t                  region_count() const { return m_regions.size(); }
    const LayerRegion*      get_region(int idx) const { return m_regions[idx]; }
    LayerRegion*            get_region(int idx) { return m_regions[idx]; }
    LayerRegion*            add_region(const PrintRegion *print_region);
    const LayerRegionPtrs&  regions() const { return m_regions; }

    // ORCA: external-bridge-seam provenance (observational only, no printing effect).
    // Cleared and rebuilt with the perimeter pass. A key is `(generation << 32) | id`, so it is
    // unique for the whole print, not just inside one table.
    void                    clear_seam_wall_spans();
    uint32_t                seam_wall_generation() const { return m_seam_wall_generation; }
    static uint64_t         seam_wall_key(uint32_t generation, uint32_t id)
        { return (uint64_t(generation) << 32) | uint64_t(id); }
    // Diagnostic ring identity, shared by the runs of one generated loop. Never a lookup key.
    uint32_t                next_seam_diagnostic_wall_id() { return m_next_seam_wall_id ++; }
    // Publishes `span` (taking ownership of its canonical line), stamps the current generation and
    // the owning layer id, and returns the composite key, or 0 when the record is unusable.
    uint64_t                add_seam_wall_span(SeamWallSpan span);
    // Null for 0, for a record of a previous generation, for a stale slot and for a foreign layer.
    const SeamWallSpan*     seam_wall_span(uint64_t key) const;
    const std::vector<SeamWallSpan>& seam_wall_spans() const { return m_seam_wall_spans; }
    SeamProvenanceStats&       seam_provenance_stats() { return m_seam_stats; }
    const SeamProvenanceStats& seam_provenance_stats() const { return m_seam_stats; }

    // ORCA: external bridge generation-time provenance (observational only).
    // Cleared and rebuilt with the perimeter pass; the generation bump invalidates every key of the
    // previous pass. Records live in the LayerRegion that published them (the regions of a layer run
    // in parallel), so a lookup validates generation, layer, region and slot before it returns.
    void                            clear_external_bridge_sources();
    uint32_t                        external_bridge_generation() const { return m_external_bridge_generation; }
    // The lookup contract is the pair (layer_id, source_key). A key does not identify a layer (the
    // same generation/region/slot triple exists on many layers), so a resolver that is not
    // layer-qualified could hit a same-numbered slot of another layer; `layer_id` must be this
    // Layer's id() and any other value is a miss (see ExternalBridgeSourceLookup in
    // ExternalBridgeSourceKey.hpp).
    // Null also for key 0, for a record of a previous generation, for a foreign region and for a
    // stale slot. The returned pointer is valid until the next clear.
    const ExternalBridgeSourceRecord *external_bridge_source(int layer_id, ExternalBridgeSourceKey key) const;
    // Producer-side access: same pair contract, same generation.
    ExternalBridgeSourceRecord       *mutable_external_bridge_source(int layer_id, ExternalBridgeSourceKey key);
    // Sum of the per-region counters.
    ExternalBridgeSourceStats         external_bridge_source_stats() const;
    // Test whether whether there are any slices assigned to this layer.
    bool                    empty() const;
    void                    make_slices();
    // Backup and restore raw sliced regions if needed.
    //FIXME Review whether not to simplify the code by keeping the raw_slices all the time.
    void                    backup_untyped_slices();
    void                    restore_untyped_slices();
    // To improve robustness of detect_surfaces_type() when reslicing (working with typed slices), see GH issue #7442.
    void                    restore_untyped_slices_no_extra_perimeters();
    // Slices merged into islands, to be used by the elephant foot compensation to trim the individual surfaces with the shrunk merged slices.
    ExPolygons              merged(float offset) const;
    template <class T> bool any_internal_region_slice_contains(const T &item) const {
        for (const LayerRegion *layerm : m_regions) if (layerm->slices.any_internal_contains(item)) return true;
        return false;
    }
    template <class T> bool any_bottom_region_slice_contains(const T &item) const {
        for (const LayerRegion *layerm : m_regions) if (layerm->slices.any_bottom_contains(item)) return true;
        return false;
    }

    // Whether two regions can be printed in a continues perimeter
    static bool             is_perimeter_compatible(const Print& print, const PrintRegion& a, const PrintRegion& b);
    // Moves a strip of the regions supported next to a bridge of another region to the bridge to anchor on.
    void                    anchor_bridges_in_neighbours();

    // True if any region on this layer is in spiral vase mode (global or per-height-range).
    bool                    any_spiral_vase_active() const;
    void                    make_perimeters();
    // Phony version of make_fills() without parameters for Perl integration only.
    void                    make_fills() { this->make_fills(nullptr); }
    void                    make_fills(const FillAdaptive::RegionOctrees* fill_octrees, FillLightning::Generator* lightning_generator = nullptr);
    // Whether the infill of region `region_config` shall keep one direction on this layer instead
    // of alternating with the layer id. The region's zaa_dont_alternate_fill_direction only applies
    // to the layers ZAA resamples: on every other layer the infill alternates as before.
    bool                    suppress_infill_alternation(const PrintRegionConfig &region_config) const;
    Polylines               generate_sparse_infill_polylines_for_anchoring(const FillAdaptive::RegionOctrees *fill_octrees,
                                                                           FillLightning::Generator* lightning_generator) const;
    void 					make_ironing();
    // Returns the filament id (1-based) the region is ironed with, or -1 when the
    // region is not ironed.
    static int              choose_ironing_extruder(const PrintRegionConfig &cfg,
                                                    bool spiral_mode,
                                                    bool is_topmost_layer);
    void                    make_contour_z(const sla::IndexedMesh &mesh);

    void                    export_region_slices_to_svg(const char *path) const;
    void                    export_region_fill_surfaces_to_svg(const char *path) const;
    // Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
    void                    export_region_slices_to_svg_debug(const char *name) const;
    void                    export_region_fill_surfaces_to_svg_debug(const char *name) const;

    // Is there any valid extrusion assigned to this LayerRegion?
    virtual bool            has_extrusions() const { for (auto layerm : m_regions) if (layerm->has_extrusions()) return true; return false; }

    //BBS
    void simplify_wall_extrusion_path() { for (auto layerm : m_regions) layerm->simplify_wall_extrusion_entity();}
    void simplify_infill_extrusion_path() { for (auto layerm : m_regions) layerm->simplify_infill_extrusion_entity(); }
    //BBS: this function calculate the maximum void grid area of sparse infill of this layer. Just estimated value
    coordf_t get_sparse_infill_max_void_area();

    // FN_HIGHER_EQUAL: the provided object pointer has a Z value >= of an internal threshold.
    // Find the first item with Z value >= of an internal threshold of fn_higher_equal.
    // If no vec item with Z value >= of an internal threshold of fn_higher_equal is found, return vec.size()
    // If the initial idx is size_t(-1), then use binary search.
    // Otherwise search linearly upwards.
    template<typename IteratorType, typename IndexType, typename FN_HIGHER_EQUAL>
    static IndexType idx_higher_or_equal(IteratorType begin, IteratorType end, IndexType idx, FN_HIGHER_EQUAL fn_higher_equal)
    {
        auto size = int(end - begin);
        if (size == 0) {
            idx = 0;
            }
        else if (idx == IndexType(-1)) {
            // First of the batch of layers per thread pool invocation. Use binary search.
            int idx_low = 0;
            int idx_high = std::max(0, size - 1);
            while (idx_low + 1 < idx_high) {
                int idx_mid = (idx_low + idx_high) / 2;
                if (fn_higher_equal(begin[idx_mid]))
                    idx_high = idx_mid;
                else
                    idx_low = idx_mid;
                }
            idx = fn_higher_equal(begin[idx_low]) ? idx_low :
                (fn_higher_equal(begin[idx_high]) ? idx_high : size);
            }
        else {
            // For the other layers of this batch of layers, search incrementally, which is cheaper than the binary search.
            while (int(idx) < size && !fn_higher_equal(begin[idx]))
                ++idx;
            }
        return idx;
    }

    size_t get_extruder_id(unsigned int filament_id) const;

protected:
    friend class PrintObject;
    friend std::vector<Layer*> new_layers(PrintObject*, const std::vector<coordf_t>&);
    friend std::string fix_slicing_errors(PrintObject* object, LayerPtrs&, const std::function<void()>&, int &);

    Layer(size_t id, PrintObject *object, coordf_t height, coordf_t print_z, coordf_t slice_z, bool zaa_sampling_layer = false) :
        upper_layer(nullptr), lower_layer(nullptr), slicing_errors(false),
        slice_z(slice_z), print_z(print_z), height(height),
        m_id(id), m_object(object), m_zaa_sampling_layer(zaa_sampling_layer) {}
    virtual ~Layer();

//BBS: method to simplify support path
    void    simplify_support_entity_collection(ExtrusionEntityCollection* entity_collection);
    void    simplify_support_path(ExtrusionPath* path);
    void    simplify_support_multi_path(ExtrusionMultiPath* multipath);
    void    simplify_support_loop(ExtrusionLoop* loop);

private:
    // Sequential index of layer, 0-based, offsetted by number of raft layers.
    size_t              m_id;
    PrintObject        *m_object;
    LayerRegionPtrs     m_regions;
    // See zaa_sampling_layer().
    bool                m_zaa_sampling_layer;
    // ORCA: observational external-bridge-seam provenance for this layer generation.
    std::vector<SeamWallSpan>   m_seam_wall_spans;
    SeamProvenanceStats         m_seam_stats;
    uint32_t                    m_seam_wall_generation  = 0;
    uint32_t                    m_next_seam_wall_span_id = 1;
    uint32_t                    m_next_seam_wall_id      = 1;
    // ORCA: external bridge provenance generation of this layer.
    uint32_t                    m_external_bridge_generation = 0;
};

enum SupportInnerType {
    stInnerNormal,
    stInnerTree
};

class SupportLayer : public Layer
{
public:
    // Polygons covered by the supports: base, interface and contact areas.
    // Used to suppress retraction if moving for a support extrusion over these support_islands.
    ExPolygons                  support_islands;
    // Extrusion paths for the support base and for the support interface and contacts.
    ExtrusionEntityCollection   support_fills;
    SupportInnerType            support_type = stInnerNormal;

    // for tree supports
    ExPolygons base_areas;


    // Is there any valid extrusion assigned to this LayerRegion?
    virtual bool                has_extrusions() const { return ! support_fills.empty(); }

    // Zero based index of an interface layer, used for alternating direction of interface / contact layers.
    size_t                      interface_id() const { return m_interface_id; }

    void simplify_support_extrusion_path() { this->simplify_support_entity_collection(&support_fills); }

protected:
    friend class PrintObject;
    friend class TreeSupport;

    // The constructor has been made public to be able to insert additional support layers for the skirt or a wipe tower
    // between the raft and the object first layer.
    SupportLayer(size_t id, size_t interface_id, PrintObject *object, coordf_t height, coordf_t print_z, coordf_t slice_z) :
        Layer(id, object, height, print_z, slice_z), m_interface_id(interface_id), support_type(stInnerNormal) {}
    virtual ~SupportLayer() = default;

    size_t m_interface_id;

    // for tree support
    ExPolygons                                roof_areas;
    ExPolygons                                roof_1st_layer; // the layer just below roof. When working with PolySupport, this layer should be printed with regular material
    ExPolygons                                floor_areas;
    ExPolygons                                roof_gap_areas; // the areas in the gap between support roof and overhang
    enum AreaType { BaseType = 0, RoofType = 1, FloorType = 2, Roof1stLayer = 3 };
    struct AreaGroup
    {
        ExPolygon *area;
        int        type;
        int interface_id = 0;
        bool interface_as_base = false;
        coordf_t   dist_to_top; // mm dist to top
        bool need_infill = false;
        bool need_extra_wall = false;
        AreaGroup(ExPolygon *a, int t, coordf_t d) : area(a), type(t), dist_to_top(d) {}
    };
    std::vector<AreaGroup>                    area_groups;
};

template<typename LayerContainer>
inline std::vector<float> zs_from_layers(const LayerContainer &layers)
{
    std::vector<float> zs;
    zs.reserve(layers.size());
    for (const Layer *l : layers)
        zs.emplace_back((float)l->slice_z);
    return zs;
}

extern BoundingBox get_extents(const LayerRegion &layer_region);
extern BoundingBox get_extents(const LayerRegionPtrs &layer_regions);

}

#endif
