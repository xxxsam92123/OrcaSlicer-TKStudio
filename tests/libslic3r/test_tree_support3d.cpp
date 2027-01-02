#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Support/TreeSupport3D.hpp"
#include "libslic3r/libslic3r.h"

#include <cmath>
#include <utility>

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {

// Axis-aligned square in scaled coordinates, counter-clockwise.
Polygon square(double x0, double y0, double x1, double y1)
{
    Polygon polygon;
    polygon.points = { Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1) };
    return polygon;
}

// One square millimetre in scaled squared units.
double scaled_mm2() { return sqr(double(scale_(1.))); }

// A 20 mm ring wall with an 8 mm square hole (6 mm wall, 336 mm^2) and a separate 4 mm island
// sitting inside that hole: the layout a clipped branch slice has when the tube is cut by a pillar.
// The island is a disconnected component that does not belong to the branch.
Polygons ring_with_island_in_hole()
{
    ExPolygon ring;
    ring.contour = square(0., 0., 20., 20.);
    Polygon hole = square(6., 6., 14., 14.);
    hole.reverse(); // holes run clockwise
    ring.holes.emplace_back(std::move(hole));

    ExPolygon island;
    island.contour = square(8., 8., 12., 12.);

    return to_polygons(ExPolygons{ std::move(ring), std::move(island) });
}

// Polygon approximating a circle with vertices on the radius, so its extents equal the diameter.
Polygon circle(double cx, double cy, double r, int segments = 64)
{
    constexpr double two_pi = 6.283185307179586476925286766559;
    Polygon polygon;
    polygon.points.reserve(segments);
    for (int i = 0; i < segments; ++i) {
        const double angle = two_pi * double(i) / double(segments);
        polygon.points.emplace_back(Point::new_scale(cx + r * std::cos(angle), cy + r * std::sin(angle)));
    }
    return polygon;
}

double area_mm2(const Polygons &polygons) { return area(polygons) / scaled_mm2(); }
double area_mm2(const ExPolygons &expolygons) { return area(expolygons) / scaled_mm2(); }

double extent_x_mm(const Polygons &polygons)
{
    const BoundingBox box = get_extents(polygons);
    return unscale<double>(box.max.x() - box.min.x());
}

double extent_y_mm(const Polygons &polygons)
{
    const BoundingBox box = get_extents(polygons);
    return unscale<double>(box.max.y() - box.min.y());
}

} // namespace

TEST_CASE("A clipped slice keeps only the component that contains the branch axis", "[TreeSupport3D]")
{
    const Polygons input = ring_with_island_in_hole();
    const Point    axis  = Point::new_scale(3., 10.); // in the ring wall

    const Polygons result = TreeSupport3D::keep_components_containing_point(input, axis);

    const ExPolygons components = union_ex(result);
    REQUIRE(components.size() == 1);
    CHECK(components.front().contains(axis));
    // The island inside the hole is far from the axis and is dropped.
    CHECK_FALSE(components.front().contains(Point::new_scale(10., 10.)));
    // Ring area: 20*20 - 8*8 = 336 mm^2.
    CHECK_THAT(area(result), WithinAbs(336. * scaled_mm2(), 1.0));
}

TEST_CASE("An axis outside every component leaves the polygons unchanged", "[TreeSupport3D]")
{
    const Polygons input = ring_with_island_in_hole();
    const Point    axis  = Point::new_scale(30., 30.); // no component contains it

    const Polygons result = TreeSupport3D::keep_components_containing_point(input, axis);

    CHECK(result == input);
    CHECK_THAT(area(result), WithinAbs((336. + 16.) * scaled_mm2(), 1.0));
}

TEST_CASE("A hole of a component does not count as inside the component", "[TreeSupport3D]")
{
    const Polygons input = ring_with_island_in_hole();
    // In the ring's hole, between the hole wall and the island: not inside the ring's material and
    // not inside the island, so no component contains it and the input is kept as the fallback.
    const Point axis = Point::new_scale(7., 7.);

    const Polygons result = TreeSupport3D::keep_components_containing_point(input, axis);

    CHECK(result == input);
    CHECK(union_ex(result).size() == 2);
}

TEST_CASE("A single connected component containing the axis is returned unchanged", "[TreeSupport3D]")
{
    const Polygons input = { square(0., 0., 10., 10.) };
    const Point    axis  = Point::new_scale(5., 5.);

    const Polygons result = TreeSupport3D::keep_components_containing_point(input, axis);

    CHECK(result == input);
    CHECK_THAT(area(result), WithinAbs(100. * scaled_mm2(), 1.0));
}

TEST_CASE("A single component not containing the axis is returned unchanged", "[TreeSupport3D]")
{
    const Polygons input = { square(0., 0., 10., 10.) };
    const Point    axis  = Point::new_scale(20., 20.);

    const Polygons result = TreeSupport3D::keep_components_containing_point(input, axis);

    CHECK(result == input);
}

TEST_CASE("A narrow channel fills the gap while keeping the original circle", "[TreeSupport3D]")
{
    // A 6.4 mm wide free channel and a 5 mm branch circle centred in it: the far walls are within
    // the 2 mm expansion cap, so the section widens across the channel and along it.
    const Polygons free_space = { square(0., 0., 6.4, 20.) };
    const Polygons wall_band  = { square(0., 0., 2., 20.), square(4.4, 0., 6.4, 20.) };
    const Polygons slices     = { circle(3.2, 10., 2.5) };

    const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, wall_band, scaled<coord_t>(2.0));

    CHECK_THAT(area_mm2(diff_ex(slices, result)), WithinAbs(0., 0.01));     // original circle kept
    CHECK_THAT(area_mm2(diff_ex(result, free_space)), WithinAbs(0., 0.01)); // never crosses clearance
    CHECK(extent_x_mm(result) >= 6.2);
    CHECK(extent_x_mm(result) <= 6.45);
    // The wall band starts 1.2 mm from the circle centre, so the widest chord through the band is
    // 2*sqrt((2.5 + 2)^2 - 1.2^2) = 8.67 mm, well above the original 5 mm circle.
    CHECK(extent_y_mm(result) >= 8.5);
    CHECK(area_mm2(result) / area_mm2(slices) > 1.5);
}

TEST_CASE("An open cavity far from walls is left untouched", "[TreeSupport3D]")
{
    const Polygons free_space = { square(0., 0., 30., 30.) };
    const Polygons wall_band  = { square(0., 0., 30., 2.), square(0., 28., 30., 30.),
                                  square(0., 0., 2., 30.), square(28., 0., 30., 30.) };
    const Polygons centred    = { circle(15., 15., 2.5) };

    const Polygons result_centred = TreeSupport3D::expand_slices_in_free_space(centred, free_space, wall_band, scaled<coord_t>(2.0));

    CHECK(result_centred == centred);

    SECTION("A branch close to one wall only grows towards that wall") {
        const Polygons near_wall = { circle(3., 15., 2.5) };
        const Polygons result    = TreeSupport3D::expand_slices_in_free_space(near_wall, free_space, wall_band, scaled<coord_t>(2.0));

        CHECK_THAT(area_mm2(diff_ex(result, free_space)), WithinAbs(0., 0.01));
        CHECK(extent_x_mm(result) > extent_x_mm(near_wall) + 0.2);
        CHECK(extent_x_mm(result) <= extent_x_mm(near_wall) + 2. * 2.0 + 0.05);
        // Growth sticks to the wall it was near; the opposite side does not grow.
        CHECK(unscale<double>(get_extents(result).max.x()) <= unscale<double>(get_extents(near_wall).max.x()) + 0.05);
    }
}

TEST_CASE("Wall thickness smaller than the cap does not leak into the neighbouring cavity", "[TreeSupport3D]")
{
    // Two free cavities separated by a 0.1 mm wall; the cap is 2 mm, far thicker than the wall.
    const Polygons left       = { square(0., 0., 5., 10.) };
    const Polygons right      = { square(5.1, 0., 10., 10.) };
    const Polygons free_space = { left.front(), right.front() };
    const Polygons slices     = { circle(3.5, 5., 1.5) };

    const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));

    CHECK_THAT(area_mm2(intersection_ex(result, right)), WithinAbs(0., 0.01));
    CHECK_THAT(area_mm2(diff_ex(result, left)), WithinAbs(0., 0.01));
    CHECK_THAT(area_mm2(diff_ex(result, free_space)), WithinAbs(0., 0.01));
    CHECK(area_mm2(result) > area_mm2(slices) + 1.0);
}

TEST_CASE("Expansion is bounded by max_extra and disabled at zero", "[TreeSupport3D]")
{
    const Polygons free_space = { square(0., 0., 40., 40.) };
    const Polygons slices     = { square(10., 10., 20., 20.) };

    SECTION("A zero cap is an exact identity") {
        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, 0);
        CHECK(result == slices);
    }
    SECTION("Growth stays within the cap around the original outline") {
        constexpr double cap = 1.5;
        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(cap));
        const BoundingBox box = get_extents(result);
        CHECK(unscale<double>(box.min.x()) >= 10. - cap - 0.05);
        CHECK(unscale<double>(box.min.y()) >= 10. - cap - 0.05);
        CHECK(unscale<double>(box.max.x()) <= 20. + cap + 0.05);
        CHECK(unscale<double>(box.max.y()) <= 20. + cap + 0.05);
        // Upper bound: original area + perimeter*cap + pi*cap^2.
        CHECK(area_mm2(result) < 100. + 40. * cap + 3.1416 * cap * cap + 0.5);
    }
}

TEST_CASE("Layer growth is limited to previous support plus one slope step", "[TreeSupport3D]")
{
    const Polygons current  = { square(10., 10., 15., 15.) };
    const Polygons expanded = { square(8., 8., 17., 17.) };
    const coord_t  step     = scaled<coord_t>(0.2);

    SECTION("No previous support means no growth") {
        const Polygons result = TreeSupport3D::limit_added_growth(current, expanded, Polygons{}, step);
        CHECK(result == current);
    }
    SECTION("One step adds at most one step around the previous layer") {
        const Polygons result = TreeSupport3D::limit_added_growth(current, expanded, current, step);
        const BoundingBox box = get_extents(result);
        CHECK(unscale<double>(box.min.x()) >= 10. - 0.2 - 0.02);
        CHECK(unscale<double>(box.max.x()) <= 15. + 0.2 + 0.02);
        CHECK_THAT(area_mm2(diff_ex(current, result)), WithinAbs(0., 0.01));
        CHECK(area_mm2(result) > 25.5);
    }
    SECTION("Five steps grow monotonically by at most a step per layer") {
        Polygons previous = current;
        double   width    = extent_x_mm(previous);
        for (int layer = 0; layer < 5; ++layer) {
            const Polygons result = TreeSupport3D::limit_added_growth(current, expanded, previous, step);
            const double   next   = extent_x_mm(result);
            CHECK(next >= width - 0.001);
            CHECK(next <= width + 2. * 0.2 + 0.02);
            previous = result;
            width    = next;
        }
        CHECK(width > 5.5);
        CHECK(width <= 5. + 2. * 5. * 0.2 + 0.05);
    }
}

TEST_CASE("Expansion keeps only components connected to the original slice", "[TreeSupport3D]")
{
    SECTION("Growth does not cross a thin wall into a neighbouring cavity") {
        const Polygons main_cavity   = { square(0., 0., 6., 10.) };
        const Polygons remote_cavity = { square(6.1, 0., 10., 10.) };
        const Polygons free_space    = { main_cavity.front(), remote_cavity.front() };
        const Polygons slices        = { square(4., 4., 5., 6.) };

        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));

        CHECK_THAT(area_mm2(intersection_ex(result, remote_cavity)), WithinAbs(0., 0.01));
        CHECK_THAT(area_mm2(diff_ex(result, main_cavity)), WithinAbs(0., 0.01));
        CHECK(union_ex(result).size() == 1);
    }
    SECTION("A wall band patch disconnected from the slice is dropped") {
        const Polygons free_space = { square(0., 0., 20., 10.) };
        // The grown circle reaches this patch, but only through free space outside the wall band,
        // so keeping the intersection with the band would leave a detached island.
        const Polygons wall_band  = { square(8.5, 4.5, 9.5, 5.5) };
        const Polygons slices     = { circle(5., 5., 1.) };

        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, wall_band, scaled<coord_t>(3.0));

        CHECK(union_ex(result).size() == 1);
        CHECK_THAT(area_mm2(diff_ex(result, slices)), WithinAbs(0., 0.01));
    }
}

TEST_CASE("Two branches in the same pocket do not create a detached third component", "[TreeSupport3D]")
{
    const Polygons free_space = { square(0., 0., 20., 20.) };

    SECTION("Branches farther apart than twice the cap stay separate") {
        const Polygons slices = { circle(4., 10., 2.5), circle(16., 10., 2.5) };
        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));

        CHECK(union_ex(result).size() == 2);
        CHECK(area_mm2(result) >= area_mm2(slices) - 0.01);
        CHECK_THAT(area_mm2(diff_ex(slices, result)), WithinAbs(0., 0.01));
    }
    SECTION("Branches that merge do not leave a third component behind") {
        const Polygons slices = { circle(7., 10., 2.5), circle(13., 10., 2.5) };
        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));
        const ExPolygons components = union_ex(result);

        REQUIRE(!components.empty());
        CHECK(components.size() <= 2);
        CHECK_THAT(area_mm2(diff_ex(slices, result)), WithinAbs(0., 0.01));
        for (const ExPolygon &component : components)
            CHECK(!intersection_ex(ExPolygons{ component }, slices).empty());
    }
}

TEST_CASE("Expansion is deterministic and order independent", "[TreeSupport3D]")
{
    const Polygons free_space = { square(0., 0., 20., 20.) };
    const Polygons slices     = { circle(5., 10., 2.), square(12., 5., 16., 9.) };

    const Polygons first  = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));
    const Polygons second = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, scaled<coord_t>(2.0));
    CHECK(first == second);

    const Polygons reversed = { slices.back(), slices.front() };
    const Polygons other     = TreeSupport3D::expand_slices_in_free_space(reversed, free_space, free_space, scaled<coord_t>(2.0));
    CHECK_THAT(area_mm2(other), WithinAbs(area_mm2(first), 1.0));
    CHECK(union_ex(other).size() == union_ex(first).size());
}

TEST_CASE("Expansion handles empty inputs and leaves holes unfilled", "[TreeSupport3D]")
{
    const Polygons free_space = { square(0., 0., 20., 20.) };
    const Polygons slices     = { circle(5., 10., 1.) };

    SECTION("Empty slices stay empty") {
        CHECK(TreeSupport3D::expand_slices_in_free_space(Polygons{}, free_space, free_space, scaled<coord_t>(2.0)).empty());
    }
    SECTION("Empty free space returns the slices unchanged") {
        CHECK(TreeSupport3D::expand_slices_in_free_space(slices, Polygons{}, Polygons{}, scaled<coord_t>(2.0)) == slices);
    }
    SECTION("A tiny cap does not change the sections") {
        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, free_space, free_space, 1);
        CHECK_THAT(area_mm2(diff_ex(slices, result)), WithinAbs(0., 0.01));
        CHECK_THAT(area_mm2(diff_ex(result, free_space)), WithinAbs(0., 0.01));
    }
    SECTION("A hole in the free space is not filled") {
        ExPolygon ring;
        ring.contour = square(0., 0., 20., 20.);
        Polygon hole = square(8., 8., 12., 12.);
        hole.reverse(); // holes run clockwise
        ring.holes.emplace_back(std::move(hole));
        const Polygons holed_free = to_polygons(ExPolygons{ ring });
        const Polygons hole_area  = { square(8., 8., 12., 12.) };

        const Polygons result = TreeSupport3D::expand_slices_in_free_space(slices, holed_free, holed_free, scaled<coord_t>(4.0));

        CHECK_THAT(area_mm2(intersection_ex(result, hole_area)), WithinAbs(0., 0.01));
        CHECK_THAT(area_mm2(diff_ex(result, holed_free)), WithinAbs(0., 0.01));
    }
}

TEST_CASE("Closing a grown layer keeps the baseline and never enters protected regions", "[TreeSupport3D]")
{
    // Two 4 mm wide bars separated by a 0.3 mm gap: a 0.21 mm closing bridges the gap.
    const Polygons base = { square(0., 0., 4., 10.), square(4.3, 0., 8.3, 10.) };
    const Polygons bridge_zone = { square(3.8, 0., 4.5, 10.) };

    SECTION("Without protection the narrow gap is closed and the baseline is kept") {
        const Polygons result = TreeSupport3D::close_grown_sections(base, Polygons{}, Polygons{}, float(scale_(0.21)));
        CHECK_THAT(area_mm2(diff_ex(base, result)), WithinAbs(0., 0.01));
        CHECK(area_mm2(result) > area_mm2(base) + 1.0);
        CHECK(area_mm2(intersection(result, bridge_zone)) > area_mm2(intersection(base, bridge_zone)) + 1.0);
    }
    SECTION("Protected regions are not modified by closing") {
        const Polygons result = TreeSupport3D::close_grown_sections(base, bridge_zone, Polygons{}, float(scale_(0.21)));
        CHECK_THAT(area_mm2(diff_ex(base, result)), WithinAbs(0., 0.01));
        CHECK_THAT(area_mm2(intersection(result, bridge_zone)), WithinAbs(area_mm2(intersection(base, bridge_zone)), 0.01));
        // Area outside the protected bridge zone may still be closed.
        CHECK(area_mm2(result) >= area_mm2(base) - 0.01);
    }
    SECTION("Closing additions stay inside the slope allowance") {
        const Polygons allowed = { square(0., 0., 2., 10.) }; // does not cover the gap at x 4..4.3
        const Polygons result = TreeSupport3D::close_grown_sections(base, Polygons{}, allowed, float(scale_(0.21)));
        CHECK_THAT(area_mm2(diff_ex(base, result)), WithinAbs(0., 0.01));
        const Polygons added = diff(result, base);
        CHECK_THAT(area_mm2(diff_ex(added, allowed)), WithinAbs(0., 0.01));
    }
}

namespace {

// A base strip and a U shaped growth together enclose a 5 x 6 mm void (x 3..8, y 2..8).
ExPolygons enclosed_void_layer(ExPolygons &base_out, ExPolygons &growth_out)
{
    ExPolygon base;
    base.contour = square(0., 0., 3., 10.);
    base_out = { base };

    Polygon growth;
    growth.points = {
        Point::new_scale(3., 0.),  Point::new_scale(10., 0.), Point::new_scale(10., 10.),
        Point::new_scale(3., 10.), Point::new_scale(3., 8.),  Point::new_scale(8., 8.),
        Point::new_scale(8., 2.),  Point::new_scale(3., 2.)
    };
    ExPolygon growth_ex;
    growth_ex.contour = growth;
    growth_out = { growth_ex };

    ExPolygon total;
    total.contour = square(0., 0., 10., 10.);
    Polygon hole = square(3., 2., 8., 8.);
    hole.reverse();
    total.holes.emplace_back(std::move(hole));
    return { total };
}

} // namespace

TEST_CASE("A void bridged by growth is only filled inside the 45 degree allowance", "[TreeSupport3D]")
{
    ExPolygons base, growth;
    const ExPolygons total = enclosed_void_layer(base, growth);
    const Polygons free_space = { square(0., 0., 10., 10.) };

    SECTION("A void inside the allowance is filled") {
        const Polygons allowed = { square(0., 0., 10., 10.) };
        ExPolygons added;
        const ExPolygons result = union_ex(TreeSupport3D::merge_added_growth(total, base, growth, free_space, Polygons{}, allowed, added));
        REQUIRE(result.size() == 1);
        CHECK(result.front().holes.empty());
        CHECK_THAT(area_mm2(result), WithinAbs(100., 0.1));
    }
    SECTION("A void extending outside the allowance is kept") {
        const Polygons allowed = { square(0., 0., 5., 10.) }; // void reaches x = 8, outside allowed
        ExPolygons added;
        const ExPolygons result = union_ex(TreeSupport3D::merge_added_growth(total, base, growth, free_space, Polygons{}, allowed, added));
        REQUIRE(result.size() == 1);
        CHECK(result.front().holes.size() == 1);
        CHECK_THAT(area_mm2(result), WithinAbs(70., 0.1)); // 100 - 5*6 void
    }
    SECTION("No allowance keeps the void open") {
        ExPolygons added;
        const ExPolygons result = union_ex(TreeSupport3D::merge_added_growth(total, base, growth, free_space, Polygons{}, Polygons{}, added));
        REQUIRE(result.size() == 1);
        CHECK(result.front().holes.size() == 1);
        CHECK_THAT(area_mm2(result), WithinAbs(70., 0.1));
    }
    SECTION("Without growth a baseline void is kept open") {
        // A layer that did not grow emits no growth and must not fill baseline voids (the caller
        // skips merge entirely, but the merge helper itself also refuses to fill without growth).
        ExPolygons added;
        const ExPolygons result = union_ex(TreeSupport3D::merge_added_growth(total, base, ExPolygons{}, free_space, Polygons{}, Polygons{ square(0., 0., 10., 10.) }, added));
        REQUIRE(result.size() == 1);
        CHECK(result.front().holes.size() == 1);
        CHECK_THAT(area_mm2(result), WithinAbs(70., 0.1));
    }
}

TEST_CASE("Every base component is kept even when the vertex probe misses one", "[TreeSupport3D]")
{
    ExPolygons base, growth;
    const ExPolygons total = enclosed_void_layer(base, growth);
    // Simulate a probe miss: add a base component that is not covered by total.
    ExPolygon extra;
    extra.contour = square(20., 0., 23., 10.);
    base.emplace_back(extra);
    const Polygons allowed = { square(0., 0., 30., 10.) };
    const Polygons free_space = { square(0., 0., 30., 10.) };
    ExPolygons added;
    const ExPolygons result = TreeSupport3D::merge_added_growth(total, base, growth, free_space, Polygons{}, allowed, added);

    // The baseline geometry is never dropped: the extra component is preserved.
    const ExPolygons missing = diff_ex(base, result);
    CHECK_THAT(area_mm2(missing), WithinAbs(0., 0.01));
}

TEST_CASE("A stepped offset stops at a thin wall while a one-shot offset jumps across it", "[TreeSupport3D]")
{
    // A 1 x 6 mm overhang strip inside the cavity of a 0.42 mm ring wall, with a probe outside the
    // ring opposite the strip. The ring is closed, so the expansion cannot wrap around wall ends.
    ExPolygon ring;
    ring.contour = square(0., 0., 10., 10.);
    Polygon hole = square(0.42, 0.42, 9.58, 9.58);
    hole.reverse(); // holes run clockwise
    ring.holes.emplace_back(std::move(hole));
    const Polygons wall     = to_polygons(ExPolygons{ ring });
    const Polygons overhang = { square(0.42, 2., 1.42, 8.) }; // inner face of the left wall
    const Polygons outside  = { square(-0.4, 2.5, 0., 7.5) }; // just outside the left wall
    const coord_t  distance = scaled<coord_t>(0.8);
    const coord_t  step     = scaled<coord_t>(0.105);

    SECTION("Stepped expansion clipped by the wall after each step stays on its side") {
        const Polygons result = TreeSupport3D::safe_offset_inc(overhang, distance, wall, step, 0, 1);

        REQUIRE(!result.empty());
        // Nothing crosses the wall, and the wall itself is never covered.
        CHECK_THAT(area_mm2(intersection_ex(result, outside)), WithinAbs(0., 0.01));
        CHECK_THAT(area_mm2(intersection_ex(result, wall)), WithinAbs(0., 0.01));
        const BoundingBox box = get_extents(result);
        CHECK(unscale<double>(box.min.x()) >= 0.42 - 0.02);
        // The free side (towards the cavity) still grows by the full offset distance.
        CHECK_THAT(unscale<double>(box.max.x()), WithinAbs(1.42 + 0.8, 0.02));
    }
    SECTION("One-shot offset without intermediate clipping does cross the wall") {
        const Polygons one_shot = diff(offset(overhang, distance), wall);

        CHECK(area_mm2(intersection_ex(one_shot, outside)) > 1.0);
    }
}
