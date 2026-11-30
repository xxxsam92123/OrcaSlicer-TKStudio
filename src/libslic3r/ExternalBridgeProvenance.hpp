#ifndef slic3r_ExternalBridgeProvenance_hpp_
#define slic3r_ExternalBridgeProvenance_hpp_

// ORCA: geometry aware half of the external bridge generation-time provenance.
//
// Every function here is pure observability:
//   * it reads the geometry that the existing algorithms already produced,
//   * it writes only metadata (Surface::external_bridge_source_*, ExtrusionPath::bridge_source_key,
//     LayerRegion / Layer diagnostic counters),
//   * it never edits a polygon, never reorders an entity, never touches a role, a flow or an E
//     value, and never clips an already generated deposit.
//
// Source attribution always comes from *labelled inputs*: a polygon set is built for every candidate
// source out of that source's own seed and its own expansions, and the output is intersected with
// those sets. Output vector position, output count, output order, point counts, areas used as a
// proxy for "closeness" and nearest-source search are all forbidden and are not used anywhere in
// this file. Whatever cannot be attributed that way is reported as Ambiguous/Unknown, which the
// consumers treat as a refusal.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "BoundingBox.hpp"
#include "ExPolygon.hpp"
#include "ExternalBridgeSourceKey.hpp"
#include "ClipperUtils.hpp"
#include "Layer.hpp"
#include "Surface.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"

namespace Slic3r {
namespace external_bridge_provenance {

// One candidate source of a boolean result, with the region that source can possibly contribute to
// the output. `area` is built from labelled inputs only: for the seed stage it is the seed itself,
// for the expanded stage it is the seed plus every RegionExpansion that the algorithm itself
// attributed to that seed via `RegionExpansion::src_id`.
struct LabelledReach
{
    ExternalBridgeSourceRef ref;
    ExPolygons              area;
};

inline double expolygons_area(const ExPolygons &expolygons)
{
    double total = 0.0;
    for (const ExPolygon &expolygon : expolygons) {
        const double area = expolygon.area();
        if (!std::isfinite(area))
            return std::numeric_limits<double>::quiet_NaN();
        total += area;
    }
    return std::isfinite(total) ? total : std::numeric_limits<double>::quiet_NaN();
}



// Intersects each output expolygon with each labelled reach. The result per output is the set of
// sources that actually contributed to it, with the contributed area measured on the output side.
// A bounding box pre-test only skips intersections that would return nothing anyway.
inline std::vector<ExternalBridgeContribution> contributions_of(
    const ExPolygon &output, const std::vector<LabelledReach> &reach)
{
    std::vector<ExternalBridgeContribution> contributions;
    contributions.reserve(reach.size());
    const BoundingBox output_bbox = get_extents(output);
    for (const LabelledReach &candidate : reach) {
        ExternalBridgeContribution contribution;
        contribution.key   = candidate.ref.key;
        contribution.state = candidate.ref.state;
        if (!candidate.area.empty() && get_extents(candidate.area).overlap(output_bbox))
            contribution.area = expolygons_area(intersection_ex(output, candidate.area));
        contributions.emplace_back(contribution);
    }
    return contributions;
}

// Classify one output expolygon from labelled inputs only.
inline ExternalBridgeClassification classify_output(
    const ExPolygon &output, const std::vector<LabelledReach> &reach,
    std::vector<ExternalBridgeContribution> *contributions_out = nullptr)
{
    std::vector<ExternalBridgeContribution> contributions = contributions_of(output, reach);
    // Keep every candidate as an independent vote above. Coverage is a separate set
    // operation over all nonzero-key reaches (including diagnostic negative states); key 0
    // never supplies coverage. One NonZero diff computes output minus the reach union.
    ExPolygons labelled_reaches;
    for (const LabelledReach &candidate : reach)
        if (candidate.ref.key != 0)
            for (const ExPolygon &polygon : candidate.area)
                if (!polygon.empty() && get_extents(polygon).overlap(get_extents(output)))
                    labelled_reaches.emplace_back(polygon);
    const ExPolygons uncovered = diff_ex(output, labelled_reaches, ApplySafetyOffset::No);
    const double uncovered_area = expolygons_area(uncovered);
    ExternalBridgeClassification classification = classify_contributions(
        contributions, output.area(), uncovered_area);
    if (contributions_out != nullptr)
        *contributions_out = std::move(contributions);
    return classification;
}

// Classify every output of a merge/closing stage. Returns one classification per output expolygon,
// in the same order as the inputs so that the caller can stamp its own surfaces; the classification
// itself never depends on that order.
inline std::vector<ExternalBridgeClassification> classify_outputs(
    const ExPolygons &outputs, const std::vector<LabelledReach> &reach)
{
    std::vector<ExternalBridgeClassification> result;
    result.reserve(outputs.size());
    for (const ExPolygon &output : outputs)
        result.emplace_back(classify_output(output, reach));
    return result;
}

// ---------------------------------------------------------------------------------------------
// Path tagging. Only paths that this very fill call created, that carry the call's role, that have
// a positive flow and valid geometry, and whose surface carries a certifiable single source are
// tagged. Everything else (gap fill, non-bridge role, zero/invalid flow, ambiguous, unknown) is left
// at key 0, i.e. a refusal. Polygons are never touched here.
// ---------------------------------------------------------------------------------------------

inline bool is_external_bridge_role(const ExtrusionRole role)
{ return role == erBridgeInfill || role == erInternalBridgeInfill; }

// Re-labels the outputs of a boolean operation from its labelled inputs only. The fill-side stages
// (group_fills union/diff) do not own a record table, so this can only *keep* a key that a single
// input already carried; anything that mixes inputs becomes a refusal (key 0, state Ambiguous or
// Unknown) instead of a guess.
inline std::vector<ExternalBridgeSourceRef> relabel_outputs(
    const ExPolygons &outputs, const ExPolygons &inputs,
    const std::vector<ExternalBridgeSourceRef> &input_refs)
{
    std::vector<ExternalBridgeSourceRef> result;
    result.reserve(outputs.size());
    if (inputs.size() != input_refs.size()) {
        // A caller that lost the lock-step between polygons and labels gets refusals, not a guess.
        result.assign(outputs.size(), ExternalBridgeSourceRef{ 0, ExternalBridgeSourceState::Unknown });
        return result;
    }
    std::vector<LabelledReach> reach;
    reach.reserve(inputs.size());
    for (size_t i = 0; i < inputs.size(); ++i)
        reach.push_back({ input_refs[i], ExPolygons{ inputs[i] } });
    for (const ExPolygon &output : outputs) {
        const ExternalBridgeClassification classification = classify_output(output, reach);
        if (classification.state == ExternalBridgeSourceState::Single && classification.single_key != 0)
            result.push_back({ classification.single_key, ExternalBridgeSourceState::Single });
        else if (classification.state == ExternalBridgeSourceState::Ambiguous)
            result.push_back({ 0, ExternalBridgeSourceState::Ambiguous });
        else
            result.push_back({ 0, ExternalBridgeSourceState::Unknown });
    }
    return result;
}

inline bool path_is_taggeable(const ExtrusionPath &path, const ExtrusionRole role)
{
    return path.role() == role && path.width > 0.f && path.mm3_per_mm > 0.0 &&
           path.polyline.size() >= 2;
}

// Recursive, so a later refactoring that nests the generated entities cannot silently drop the tag.
inline void tag_entities(ExtrusionEntitiesPtr &entities, const size_t first, const ExtrusionRole role,
                         const ExternalBridgeSourceKey key)
{
    for (size_t i = first; i < entities.size(); ++i) {
        ExtrusionEntity *entity = entities[i];
        if (entity == nullptr)
            continue;
        if (auto *path = dynamic_cast<ExtrusionPath *>(entity)) {
            if (path_is_taggeable(*path, role))
                path->bridge_source_key = key;
            continue;
        }
        if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(entity)) {
            for (ExtrusionPath &path : multipath->paths)
                if (path_is_taggeable(path, role))
                    path.bridge_source_key = key;
            continue;
        }
        if (auto *loop = dynamic_cast<ExtrusionLoop *>(entity)) {
            for (ExtrusionPath &path : loop->paths)
                if (path_is_taggeable(path, role))
                    path.bridge_source_key = key;
            continue;
        }
        if (auto *nested = dynamic_cast<ExtrusionEntityCollection *>(entity))
            tag_entities(nested->entities, 0, role, key);
    }
}

// Tags the entities a fill call appended, starting at `first`. Returns the number of tagged paths,
// so "the fill ran but nothing was certified" is visible as data instead of being assumed.
inline uint32_t tag_generated_paths(ExtrusionEntitiesPtr &entities, const size_t first,
                                    const ExtrusionRole role, const ExternalBridgeSourceRef &source)
{
    if (!is_external_bridge_role(role) || !source.certifiable() || first >= entities.size())
        return 0;
    tag_entities(entities, first, role, source.key);

    uint32_t tagged = 0;
    // Counts only what this call appended (from `first`), never the whole region: the caller asks
    // "did the entities I just generated get tagged", and a full-table count would also answer for
    // paths of a previous fill call.
    const auto count = [&tagged, role, &source](auto &&self, const ExtrusionEntitiesPtr &list,
                                                const size_t from) -> void {
        for (size_t i = from; i < list.size(); ++i) {
            ExtrusionEntity *entity = list[i];
            if (entity == nullptr)
                continue;
            if (auto *path = dynamic_cast<ExtrusionPath *>(entity)) {
                if (path->bridge_source_key == source.key && path_is_taggeable(*path, role))
                    ++tagged;
            } else if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(entity)) {
                for (const ExtrusionPath &path : multipath->paths)
                    if (path.bridge_source_key == source.key && path_is_taggeable(path, role))
                        ++tagged;
            } else if (auto *loop = dynamic_cast<ExtrusionLoop *>(entity)) {
                for (const ExtrusionPath &path : loop->paths)
                    if (path.bridge_source_key == source.key && path_is_taggeable(path, role))
                        ++tagged;
            } else if (auto *nested = dynamic_cast<ExtrusionEntityCollection *>(entity))
                self(self, nested->entities, 0);
        }
    };
    count(count, entities, first);
    return tagged;
}

// Counts bridge paths that carry a key, without changing anything. Used to record "the fill ran but
// nothing was certified" as data on the region that generated it.
inline uint32_t count_bridge_tagged_paths(const ExtrusionEntitiesPtr &entities, const size_t first = 0)
{
    uint32_t tagged = 0;
    const auto count = [&tagged](auto &&self, const ExtrusionEntitiesPtr &list, const size_t from) -> void {
        for (size_t i = from; i < list.size(); ++i) {
            const ExtrusionEntity *entity = list[i];
            if (entity == nullptr)
                continue;
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                if (path->bridge_source_key != 0 && is_external_bridge_role(path->role()))
                    ++tagged;
            } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity)) {
                for (const ExtrusionPath &path : multipath->paths)
                    if (path.bridge_source_key != 0 && is_external_bridge_role(path.role()))
                        ++tagged;
            } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity)) {
                for (const ExtrusionPath &path : loop->paths)
                    if (path.bridge_source_key != 0 && is_external_bridge_role(path.role()))
                        ++tagged;
            } else if (const auto *nested = dynamic_cast<const ExtrusionEntityCollection *>(entity))
                self(self, nested->entities, 0);
        }
    };
    count(count, entities, first);
    return tagged;
}

} // namespace external_bridge_provenance
} // namespace Slic3r

#endif // slic3r_ExternalBridgeProvenance_hpp_
