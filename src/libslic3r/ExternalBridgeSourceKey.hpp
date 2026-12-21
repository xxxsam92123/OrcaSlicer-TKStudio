#ifndef slic3r_ExternalBridgeSourceKey_hpp_
#define slic3r_ExternalBridgeSourceKey_hpp_

// ORCA: generation-time provenance keys for external bridge fill
// -------------------------------------------------------------------------
// This header is deliberately dependency free (no geometry, no libslic3r types) so that the pure
// label algebra below can be compiled and unit tested on its own. The geometry aware half lives in
// ExternalBridgeProvenance.hpp.
//
// Nothing in here is printed. These are observability structures only: they never take part in a
// geometric decision, they never reorder anything and they never change a role, a flow or an E
// value. They exist so that a downstream consumer can *certify* a bridge deposit from facts that
// were recorded while the geometry was generated, instead of reconstructing a source from the
// final geometry, from an output count, from a distance or from an emission order.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace Slic3r {

// 0 means "no provenance". A non-zero value is
//     (generation << 32) | (print_region_id << 20) | local_id
// where `generation` is the external-bridge generation of the owning Layer, `print_region_id` is
// PrintRegion::print_region_id() of the single region that published the record, and `local_id` is
// that region's own 1-based record slot.
//
// A key does NOT identify a layer. The same (generation, region, slot) triple exists on many layers
// at the same time, so a key is only meaningful together with the Layer::id() that published it: the
// formal lookup contract is the pair (layer_id, source_key), see ExternalBridgeSourceLookup below.
// Resolving a key against any other layer must miss, even when a same-numbered slot exists there.
//
// It is an independent namespace from ExtrusionPath::wall_span_key: a wall span key and a bridge
// source key can never be substituted for each other, and neither ever overwrites the other.
using ExternalBridgeSourceKey = uint64_t;

// Where a record sits in the generation pipeline. The stage is recorded by the code that produced
// the record, never inferred later from the geometry.
enum class ExternalBridgeSourceStage : uint8_t
{
    None     = 0,
    Seed     = 1,   // the stBottomBridge slice, before it was clipped to the bridge boundary
    Expanded = 2,   // output of expand_merge_surfaces / expand_bridges_detect_orientations
    GridCell = 3,   // one cell of the external bridge grid, with its explicit grid (x, y)
    Native   = 4,   // the bridge surface as handed to the wall overlap stage (pre-growth)
};

// Can a consumer use this source to certify a deposit? Only `Single` with a non-zero key may be
// used. `Ambiguous` (more than one labelled input contributed), `Unknown` (no labelled input
// contributed, or an unlabelled input did) and `None` are all refusals, never a widened match.
enum class ExternalBridgeSourceState : uint8_t
{
    None      = 0,
    Single    = 1,
    Ambiguous = 2,
    Unknown   = 3,
};

// Outcome of the external bridge wall overlap stage for one bridge surface. Recorded at the very
// place the geometric decision is taken, so that "why is there no growth record for this bridge"
// is answerable from data.
enum class ExternalBridgeOverlapOutcome : uint8_t
{
    NotEvaluated            = 0,
    NativeOnly              = 1,  // overlap <= 0: the early return at the top of the overlap stage
    GrowthAccepted          = 2,  // seam non-empty and the union collapsed to a single expolygon
    GrowthAbsent            = 3,  // seam empty: nothing to grow into, native geometry kept
    GrowthRejectedAmbiguous = 4,  // the union did not collapse: geometry kept, no growth certified
    WallBandMissing         = 5,  // no ordinary/grid wall band touched this bridge
    GridAreaMissing         = 6,  // a grid cell without its grid area: skipped, as before
};

struct ExternalBridgeSourceRef
{
    ExternalBridgeSourceKey   key   = 0;
    ExternalBridgeSourceState state = ExternalBridgeSourceState::None;

    // The single predicate a consumer is allowed to gate on.
    bool certifiable() const
    { return key != 0 && state == ExternalBridgeSourceState::Single; }

    bool operator==(const ExternalBridgeSourceRef &rhs) const
    { return key == rhs.key && state == rhs.state; }
    bool operator!=(const ExternalBridgeSourceRef &rhs) const { return !(*this == rhs); }
};

// One labelled input of a boolean operation: which source it belongs to and how much area it
// contributed to the *output* surface under test. Both are produced by intersecting the output
// with a polygon set that was built from labelled inputs only (see ExternalBridgeProvenance.hpp),
// never by looking at where an output happens to sit in a vector.
struct ExternalBridgeContribution
{
    ExternalBridgeSourceKey   key   = 0;
    ExternalBridgeSourceState state = ExternalBridgeSourceState::None;
    double                    area  = 0.0;
};

struct ExternalBridgeClassification
{
    ExternalBridgeSourceState state            = ExternalBridgeSourceState::None;
    uint32_t                  distinct_sources  = 0;
    double                    contributing_area = 0.0;
    double                    total_area        = 0.0;
    // > 0 when part of the output is not covered by any labelled input (the regularisation /
    // closing step is the usual cause). Reported, never used to widen or narrow a match.
    double                    unattributed_area = 0.0;
    // The one and only contributing key when the classification is Single, 0 otherwise. This is the
    // lineage link of the record, taken from the contribution set and never from an output order.
    ExternalBridgeSourceKey   single_key = 0;
};

// Pure label algebra. Coverage must be supplied explicitly from the real set-difference
// measurement by production callers. The sum of per-candidate intersections is never used
// as a coverage proxy because overlapping reaches double-count area.
inline ExternalBridgeClassification classify_contributions(
    const std::vector<ExternalBridgeContribution> &contributions, const double total_area,
    const double uncovered_area)
{
    ExternalBridgeClassification result;
    result.total_area = total_area;
    result.unattributed_area = uncovered_area;

    bool has_unlabelled = false;
    bool invalid_evidence = !std::isfinite(total_area) || total_area <= 0.0 ||
                            !std::isfinite(uncovered_area) || uncovered_area < 0.0;
    std::vector<std::pair<ExternalBridgeSourceKey, ExternalBridgeSourceState>> sources;
    for (const ExternalBridgeContribution &contribution : contributions) {
        if (!std::isfinite(contribution.area) || contribution.area < 0.0) {
            invalid_evidence = true;
            continue;
        }
        if (!(contribution.area > 0.0))
            continue;
        if (contribution.key == 0) {
            has_unlabelled = true;
            continue;
        }
        auto found = std::find_if(sources.begin(), sources.end(), [&](const auto &source) {
            return source.first == contribution.key;
        });
        if (found == sources.end())
            sources.emplace_back(contribution.key, contribution.state);
        else if (found->second != contribution.state)
            found->second = ExternalBridgeSourceState::Unknown;
    }
    result.distinct_sources = uint32_t(sources.size());

    if (uncovered_area > total_area)
        invalid_evidence = true;
    result.contributing_area = invalid_evidence ? 0.0 : total_area - uncovered_area;
    const bool complete_coverage = uncovered_area == 0.0;
    const bool valid_output = !invalid_evidence && std::isfinite(result.contributing_area);
    if (sources.size() > 1)
        result.state = ExternalBridgeSourceState::Ambiguous;
    else if (has_unlabelled || sources.empty() || !valid_output)
        result.state = ExternalBridgeSourceState::Unknown;
    else {
        const ExternalBridgeSourceState state = sources.front().second;
        if (state == ExternalBridgeSourceState::Ambiguous)
            result.state = ExternalBridgeSourceState::Ambiguous;
        else if (state != ExternalBridgeSourceState::Single || !complete_coverage)
            result.state = ExternalBridgeSourceState::Unknown;
        else {
            result.state = ExternalBridgeSourceState::Single;
            result.single_key = sources.front().first;
        }
    }
    return result;
}

// Key packing / unpacking. The three fields are validated independently by the resolver, which in
// addition requires the caller's layer id to be the publishing layer: a key of another generation of
// the same layer, of another region, or one resolved against another layer never resolves.
inline ExternalBridgeSourceKey external_bridge_source_key(
    uint32_t generation, uint32_t print_region_id, uint32_t local_id)
{
    return (ExternalBridgeSourceKey(generation) << 32) |
           (ExternalBridgeSourceKey(print_region_id & 0x7ffu) << 20) |
           ExternalBridgeSourceKey(local_id & 0xfffffu);
}

inline uint32_t external_bridge_source_generation(ExternalBridgeSourceKey key)
{ return uint32_t(key >> 32); }

inline uint32_t external_bridge_source_region(ExternalBridgeSourceKey key)
{ return uint32_t((key >> 20) & 0x7ffu); }

inline uint32_t external_bridge_source_local_id(ExternalBridgeSourceKey key)
{ return uint32_t(key & 0xfffffu); }

// Layout limits, published so that a publisher can refuse instead of wrapping onto an existing slot.
constexpr uint32_t EXTERNAL_BRIDGE_MAX_REGION_ID = 0x7ffu;
constexpr uint32_t EXTERNAL_BRIDGE_MAX_LOCAL_ID  = 0xfffffu;

// The formal lookup contract: a key is only meaningful on the layer that published it, so every
// resolver takes the pair (layer_id, source_key). Carrying the two together is what turns a
// cross-layer resolution into a miss instead of a silent hit on a same-numbered slot elsewhere.
struct ExternalBridgeSourceLookup
{
    int                     layer_id = -1;   // Layer::id() of the publishing layer
    ExternalBridgeSourceKey key      = 0;

    bool valid() const { return layer_id >= 0 && key != 0; }
    bool operator==(const ExternalBridgeSourceLookup &rhs) const
    { return layer_id == rhs.layer_id && key == rhs.key; }
    bool operator!=(const ExternalBridgeSourceLookup &rhs) const { return !(*this == rhs); }
};

// The single acceptance predicate of a resolver: both halves of the pair must match the record.
inline bool external_bridge_source_lookup_hits(const ExternalBridgeSourceLookup &lookup,
                                              int record_layer_id, ExternalBridgeSourceKey record_key)
{
    return lookup.valid() && lookup.layer_id == record_layer_id && lookup.key == record_key;
}

} // namespace Slic3r

#endif // slic3r_ExternalBridgeSourceKey_hpp_
