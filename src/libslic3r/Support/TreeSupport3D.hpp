// Tree supports by Thomas Rahm, losely based on Tree Supports by CuraEngine.
// Original source of Thomas Rahm's tree supports:
// https://github.com/ThomasRahm/CuraEngine
//
// Original CuraEngine copyright:
// Copyright (c) 2021 Ultimaker B.V.
// CuraEngine is released under the terms of the AGPLv3 or higher.

#ifndef slic3r_TreeSupport_hpp
#define slic3r_TreeSupport_hpp

#include "libslic3r/Polygon.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "SupportLayer.hpp"
#include "TreeModelVolumes.hpp"
#include "TreeSupportCommon.hpp"

#include "../Point.hpp"
#include "libslic3r/libslic3r.h"

#include <boost/container/small_vector.hpp>
#include <cstdint>
#include <limits>
#include <cstddef>
#include <utility>
#include <deque>
#include <optional>
#include <string_view>
#include <vector>
#include <functional>

namespace Slic3r { class TreeSupport; }


// #define TREE_SUPPORT_SHOW_ERRORS

#ifdef SLIC3R_TREESUPPORTS_PROGRESS
    // The various stages of the process can be weighted differently in the progress bar.
    // These weights are obtained experimentally using a small sample size. Sensible weights can differ drastically based on the assumed default settings and model.
    #define TREE_PROGRESS_TOTAL 10000
    #define TREE_PROGRESS_PRECALC_COLL TREE_PROGRESS_TOTAL * 0.1
    #define TREE_PROGRESS_PRECALC_AVO TREE_PROGRESS_TOTAL * 0.4
    #define TREE_PROGRESS_GENERATE_NODES TREE_PROGRESS_TOTAL * 0.1
    #define TREE_PROGRESS_AREA_CALC TREE_PROGRESS_TOTAL * 0.3
    #define TREE_PROGRESS_DRAW_AREAS TREE_PROGRESS_TOTAL * 0.1
    #define TREE_PROGRESS_GENERATE_BRANCH_AREAS TREE_PROGRESS_DRAW_AREAS / 3
    #define TREE_PROGRESS_SMOOTH_BRANCH_AREAS TREE_PROGRESS_DRAW_AREAS / 3
    #define TREE_PROGRESS_FINALIZE_BRANCH_AREAS TREE_PROGRESS_DRAW_AREAS / 3
#endif // SLIC3R_TREESUPPORTS_PROGRESS

namespace Slic3r
{

// Forward declarations
class Print;
class PrintObject;
class TriangleMesh;
struct SlicingParameters;

namespace TreeSupport3D
{


struct AreaIncreaseSettings
{
    AreaIncreaseSettings(
        TreeModelVolumes::AvoidanceType type = TreeModelVolumes::AvoidanceType::Fast, coord_t increase_speed = 0, 
        bool increase_radius = false, bool no_error = false, bool use_min_distance = false, bool move = false) :
        increase_speed{ increase_speed }, type{ type }, increase_radius{ increase_radius }, no_error{ no_error }, use_min_distance{ use_min_distance }, move{ move } {}

    coord_t         increase_speed;
    // Packing for smaller memory footprint of SupportElementState && SupportElementMerging
    TreeModelVolumes::AvoidanceType type;
    bool            increase_radius  : 1;
    bool            no_error         : 1;
    bool            use_min_distance : 1;
    bool            move             : 1;
    bool operator==(const AreaIncreaseSettings& other) const
    {
        return type             == other.type               &&
               increase_speed   == other.increase_speed     &&
               increase_radius  == other.increase_radius    &&
               no_error         == other.no_error           &&
               use_min_distance == other.use_min_distance   &&
               move             == other.move;
    }
};

#define TREE_SUPPORTS_TRACK_LOST

// C++17 does not support in place initializers of bit values, thus a constructor zeroing the bits is provided.
struct SupportElementStateBits {
    SupportElementStateBits() :
        to_buildplate(false),
        to_model_gracious(false),
        use_min_xy_dist(false),
        supports_roof(false),
        can_use_safe_radius(false),
        skip_ovalisation(false),
#ifdef TREE_SUPPORTS_TRACK_LOST
        lost(false),
        verylost(false),
#endif // TREE_SUPPORTS_TRACK_LOST
        deleted(false),
        marked(false)
        {}

    /*!
     * \brief The element trys to reach the buildplate
     */
    bool to_buildplate : 1;

    /*!
     * \brief Will the branch be able to rest completely on a flat surface, be it buildplate or model ?
     */
    bool to_model_gracious : 1;

    /*!
     * \brief Whether the min_xy_distance can be used to get avoidance or similar. Will only be true if support_xy_overrides_z=Z overrides X/Y.
     */
    bool use_min_xy_dist : 1;

    /*!
     * \brief True if this Element or any parent (element above) provides support to a support roof.
     */
    bool supports_roof : 1;

    /*!
     * \brief An influence area is considered safe when it can use the holefree avoidance <=> It will not have to encounter holes on its way downward.
     */
    bool can_use_safe_radius : 1;

    /*!
     * \brief Skip the ovalisation to parent and children when generating the final circles.
     */
    bool skip_ovalisation : 1;

#ifdef TREE_SUPPORTS_TRACK_LOST
    // Likely a lost branch, debugging information.
    bool lost : 1;
    bool verylost : 1;
#endif // TREE_SUPPORTS_TRACK_LOST

    // Not valid anymore, to be deleted.
    bool deleted : 1;

    // General purpose flag marking a visited element.
    bool marked : 1;
};

struct SupportElementState : public SupportElementStateBits
{
    int type = 0;
    coordf_t radius = 0;
    float print_z = 0;

    /*!
     * \brief The layer this support elements wants reach
     */
    LayerIndex  target_height;

    /*!
     * \brief The position this support elements wants to support on layer=target_height
     */
    Point       target_position;

    /*!
     * \brief The next position this support elements wants to reach. NOTE: This is mainly a suggestion regarding direction inside the influence area.
     */
    Point       next_position;

    /*!
     * \brief The next height this support elements wants to reach
     */
    LayerIndex  layer_idx;

    /*!
     * \brief The Effective distance to top of this element regarding radius increases and collision calculations.
     */
    uint32_t    effective_radius_height;

    /*!
     * \brief The amount of layers this element is below the topmost layer of this branch.
     */
    uint32_t    distance_to_top;

    /*!
     * \brief The resulting center point around which a circle will be drawn later.
     * Will be set by setPointsOnAreas
     */
    Point result_on_layer { std::numeric_limits<coord_t>::max(), std::numeric_limits<coord_t>::max() };
    bool  result_on_layer_is_set() const { return this->result_on_layer != Point{ std::numeric_limits<coord_t>::max(), std::numeric_limits<coord_t>::max() }; }
    void  result_on_layer_reset() { this->result_on_layer = Point{ std::numeric_limits<coord_t>::max(), std::numeric_limits<coord_t>::max() }; }
    /*!
     * \brief The amount of extra radius we got from merging branches that could have reached the buildplate, but merged with ones that can not.
     */
    coord_t     increased_to_model_radius; // how much to model we increased only relevant for merging

    /*!
     * \brief Counter about the times the elephant foot was increased. Can be fractions for merge reasons.
     */
    double      elephant_foot_increases;

    /*!
     * \brief The element tries to not move until this dtt is reached, is set to 0 if the element had to move.
     */
    uint32_t    dont_move_until;

    /*!
     * \brief Settings used to increase the influence area to its current state.
     */
    AreaIncreaseSettings last_area_increase;

    /*!
     * \brief Number of pending roof/contact recovery slices from this node downward, including this node.
     */
    uint32_t    missing_roof_layers = 0;

    /*!
     * \brief Contact/interface depth that this node should recover when missing_roof_layers > 0.
     */
    uint32_t    roof_recovery_dtt = 0;

    void set_pending_roof_recovery(uint32_t pending_layers, uint32_t recovery_depth)
    {
        this->missing_roof_layers = pending_layers;
        this->roof_recovery_dtt = pending_layers > 0 ? recovery_depth : 0;
    }

    // called by increase_single_area() and increaseAreas()
    [[nodiscard]] static SupportElementState propagate_down(const SupportElementState &src)
    {
        SupportElementState dst{ src };
        ++ dst.distance_to_top;
        -- dst.layer_idx;
        if (dst.has_pending_roof_recovery()) {
            -- dst.missing_roof_layers;
            ++ dst.roof_recovery_dtt;
        }
        // set to invalid as we are a new node on a new layer
        dst.result_on_layer_reset();
        dst.skip_ovalisation = false;
        return dst;
    }

    [[nodiscard]] bool locked() const { return this->distance_to_top < this->dont_move_until; }
    [[nodiscard]] bool has_pending_roof_recovery() const { return this->missing_roof_layers > 0; }
};

/*!
 * \brief Get the Distance to top regarding the real radius this part will have. This is different from distance_to_top, which is can be used to calculate the top most layer of the branch.
 * \param elem[in] The SupportElement one wants to know the effectiveDTT
 * \return The Effective DTT.
 */
[[nodiscard]] inline size_t getEffectiveDTT(const TreeSupportSettings &settings, const SupportElementState &elem)
{
    return elem.effective_radius_height < settings.increase_radius_until_layer ? 
        (elem.distance_to_top < settings.increase_radius_until_layer ? elem.distance_to_top : settings.increase_radius_until_layer) : 
        elem.effective_radius_height;
}

/*!
 * \brief Get the Radius, that this element will have.
 * \param elem[in] The Element.
 * \return The radius the element has.
 */
[[nodiscard]] inline coord_t support_element_radius(const TreeSupportSettings &settings, const SupportElementState &elem)
{ 
    // The tip is `distance_to_top` layers *above* this element (propagate_down() decrements the layer
    // index and increments the distance), so the Z the branch grew over is the span between this layer
    // and that tip - not the span below the element, which is a different number of microns on a
    // variable layer height (contract §4.1/§4.4).
    return settings.getRadius_at(elem.layer_idx + LayerIndex(elem.distance_to_top), getEffectiveDTT(settings, elem),
                                 elem.elephant_foot_increases);
}

/*!
 * \brief Get the collision Radius of this Element. This can be smaller then the actual radius, as the drawAreas will cut off areas that may collide with the model.
 * \param elem[in] The Element.
 * \return The collision radius the element has.
 */
[[nodiscard]] inline coord_t support_element_collision_radius(const TreeSupportSettings &settings, const SupportElementState &elem)
{
    return settings.getRadius_at(elem.layer_idx + LayerIndex(elem.distance_to_top), elem.effective_radius_height,
                                 elem.elephant_foot_increases);
}

struct SupportElement
{
    using ParentIndices =
#ifdef NDEBUG
        // To reduce memory allocation in release mode.
        boost::container::small_vector<int32_t, 4>;
#else // NDEBUG
        // To ease debugging.
        std::vector<int32_t>;
#endif // NDEBUG

//    SupportElement(const SupportElementState &state) : SupportElementState(state) {}
    SupportElement(const SupportElementState &state, Polygons &&influence_area) : state(state), influence_area(std::move(influence_area)) {}
    SupportElement(const SupportElementState &state, ParentIndices &&parents, Polygons &&influence_area) :
        state(state), parents(std::move(parents)), influence_area(std::move(influence_area)) {}

    SupportElementState         state;

    /*!
     * \brief All elements in the layer above the current one that are supported by this element
     */
    ParentIndices               parents;

    /*!
     * \brief The resulting influence area.
     * Will only be set in the results of createLayerPathing, and will be nullptr inside!
     */
    Polygons                    influence_area;
};

using SupportElements = std::deque<SupportElement>;

[[nodiscard]] inline coord_t support_element_radius(const TreeSupportSettings &settings, const SupportElement &elem)
{
    return support_element_radius(settings, elem.state);
}

[[nodiscard]] inline coord_t support_element_collision_radius(const TreeSupportSettings &settings, const SupportElement &elem)
{
    return support_element_collision_radius(settings, elem.state);
}

/// @brief Split polygons into connected components and keep only the components that contain axis_pos.
/// @param polygons Polygons in scaled coordinates, e.g. a clipped branch slice (contours and holes).
/// @param axis_pos Branch axis position in the same scaled coordinates.
/// @return The kept components, or polygons unchanged when no component contains axis_pos (fallback:
///         the axis may fall outside the slice, e.g. on thin branches whose mid-layer section is offset
///         from the node on top of the layer) or when all components contain it.
Polygons keep_components_containing_point(const Polygons &polygons, const Point &axis_pos);

/// @brief Offset a polygon set in steps, clipping the result against @param collision after every
///        step so that a step can never jump across a thin obstacle (e.g. a thin shell wall) and
///        keep growing on the far side.
/// @param me                         Polygons to offset, scaled coordinates.
/// @param distance                   Total offset distance, scaled coordinates, >= 0.
/// @param collision                  Obstacle polygons removed after each step, scaled coordinates.
/// @param safe_step_size             Maximum offset per step, scaled coordinates. Must not exceed the
///                                   thickness of an obstacle that has to stop the expansion.
/// @param last_step_offset_without_check  Distance that may be offset in the last step without a
///                                   collision check; 0 makes the final step checked as well.
/// @param min_amount_offset          Minimum number of steps; forces smaller steps for tiny inputs.
/// @return The offset polygons with the obstacle removed, scaled coordinates.
/// @note Collision is subtracted after every step except the final remainder step; the final
///       remainder is offset in one go and is clipped by the trailing diff against the collision.
/// @note The no-jump guarantee requires last_step_offset_without_check < safe_step_size and
///       safe_step_size not to exceed the thickness of the obstacle that has to stop the growth.
[[nodiscard]] Polygons safe_offset_inc(const Polygons &me, coord_t distance, const Polygons &collision, coord_t safe_step_size,
                                       coord_t last_step_offset_without_check, size_t min_amount_offset);

/// @brief Merge the slope limited growth with the layer sections, drop growth disconnected from
///        any section and fill voids that the growth itself bridges, but only where the void is
///        inside the 45 degree allowance of the previous layer's printed support.
/// @param total        Union of @param base and @param growth (may contain enclosed voids).
/// @param base         Layer sections; one vertex per component probes the components to keep.
/// @param growth       Added growth candidates that survived the slope limit.
/// @param free_space   Free space of the layer; a void reaching outside of it is a model obstacle.
/// @param non_fillable Protected interface regions / contacts where voids must stay open.
/// @param allowed      Offset(previous layer's printed support, max_step) clipped to this layer's
///                     growth neighborhood; a void is filled only when it lies completely inside.
/// @param added_out    Added geometry that is printed and that the next layer may ramp from.
/// @return The merged sections. Never drops a component of @param base.
ExPolygons merge_added_growth(const ExPolygons &total,
                              const ExPolygons &base,
                              const ExPolygons &growth,
                              const Polygons   &free_space,
                              const Polygons   &non_fillable,
                              const Polygons   &allowed,
                              ExPolygons       &added_out);

/// @brief Close narrow bays of a layer that actually grew, without changing the protected regions.
/// @param base              Smoothed layer sections of a grown layer (before subtracting contacts).
/// @param non_fillable      Protected regions and contact polygons where closing must not add area.
/// @param allowed           Optional 45 degree allowance from the previous layer's printed support;
///                          when not empty the closing additions are clipped to it.
/// @param closing_distance  Closing radius (0.5 * support line width), scaled coordinates.
/// @return base plus the part of closing(base) that lies outside @param non_fillable (and inside
///         @param allowed when given). The baseline is always kept (never smaller than base).
Polygons close_grown_sections(const Polygons &base,
                              const Polygons &non_fillable,
                              const Polygons &allowed,
                              float           closing_distance);

/// @brief Expand branch sections inside the free space of their layer, capped by max_extra.
/// @param slices Branch sections of one layer in scaled coordinates (already clipped to the clearance).
/// @param free_space Areas the support may occupy on this layer (model + clearance already removed),
///                   scaled coordinates. Disconnected components are treated in isolation.
/// @param wall_band The part of free_space within max_extra of a forbidden boundary; growth is only
///                  kept where it touches a wall so an open cavity is not filled with a halo.
/// @param max_extra Maximum distance a new point may be from the original sections, scaled coordinates.
/// @return Slices plus the allowed growth. Never smaller than the input slices; if nothing grows, the
///         input sections are returned unchanged.
Polygons expand_slices_in_free_space(const Polygons &slices,
                                     const Polygons &free_space,
                                     const Polygons &wall_band,
                                     coord_t        max_extra);

/// @brief Limit the growth of a layer to one printable slope step above the previous support layer.
/// @param current_slices   This layer's baseline sections without any growth.
/// @param expanded         Desired sections (current_slices plus growth) from expand_slices_in_free_space().
/// @param previous_support Previous layer's effective support geometry (contacts removed).
/// @param max_step         Maximum horizontal growth per layer, scaled coordinates (e.g. layer_height
///                         at 45 degrees).
/// @return current_slices plus the part of the added growth within max_step of previous_support. The
///         baseline sections are kept as-is; if nothing may be added, current_slices is returned unchanged.
Polygons limit_added_growth(const Polygons &current_slices,
                            const Polygons &expanded,
                            const Polygons &previous_support,
                            coord_t        max_step);

// Organic specific: Smooth branches and produce one cummulative mesh to be sliced.
void organic_draw_branches(
    PrintObject                     &print_object,
    TreeModelVolumes                &volumes, 
    const TreeSupportSettings       &config,
    std::vector<SupportElements>    &move_bounds,

    // I/O:
    SupportGeneratorLayersPtr       &bottom_contacts,
    SupportGeneratorLayersPtr       &top_contacts,
    InterfacePlacer                 &interface_placer,

    // Output:
    SupportGeneratorLayersPtr       &intermediate_layers,
    SupportGeneratorLayerStorage    &layer_storage,

    // Top / bottom interface protection halos for channel expansion, scaled coordinates.
    // Growth is kept out of offset(contact, halo) so interface layers stay identical when the
    // expansion is enabled.
    coord_t                          interface_halo_top,
    coord_t                          interface_halo_bottom,

    std::function<void()> throw_on_cancel);

// The warning channel of the top-local report. The message goes to the production log through
// BOOST_LOG_TRIVIAL(warning), and to stdout as "Warning: <message>" so tests can capture it. The
// "Warning: " prefix keeps it apart from tree_supports_show_error(), whose "Error: " lines are the ones
// the diagnostic count sees.
void tree_supports_show_warning(std::string_view message);

} // namespace TreeSupport3D

void generate_tree_support_3D(PrintObject &print_object, TreeSupport* tree_support, std::function<void()> throw_on_cancel = []{});

} // namespace Slic3r

#endif /* slic3r_TreeSupport_hpp */
