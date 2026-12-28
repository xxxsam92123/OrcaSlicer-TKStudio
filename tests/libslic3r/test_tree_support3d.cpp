#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Support/TreeSupport3D.hpp"
#include "libslic3r/libslic3r.h"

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
