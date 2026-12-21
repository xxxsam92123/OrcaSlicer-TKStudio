#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace Slic3r::seam_coverage {

struct Point {
    double x, y;
};
inline Point operator-(Point a, Point b) { return {a.x - b.x, a.y - b.y}; }
inline Point operator/(Point a, double s) { return {a.x / s, a.y / s}; }
inline double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }

struct Interval {
    double start = 0., end = 1.;
    bool includes_start = true, includes_end = true;

    // Intersect with the t domain where slope*t + intercept >= 0 (or > 0).
    bool clip(double slope, double intercept, bool strict)
    {
        if (slope == 0.)
            return strict ? intercept > 0. : intercept >= 0.;
        const double bound = -intercept / slope;
        if (slope > 0.) {
            if (bound > start) {
                start = bound;
                includes_start = !strict;
            } else if (bound == start) {
                includes_start = includes_start && !strict;
            }
        } else {
            if (bound < end) {
                end = bound;
                includes_end = !strict;
            } else if (bound == end) {
                includes_end = includes_end && !strict;
            }
        }
        return start < end || (start == end && includes_start && includes_end);
    }
};

struct Line {
    Point start, end;
    double half_width;
};

// Project the intersection of a finite bead and the material-side half of a wall onto
// the wall's motion parameter t. The caller supplies the recorded material-side normal.
// Each inequality gives either an interval in t, or an affine bound on the depth q.
// A cross section intersects in positive length iff every lower q bound lies strictly
// below every upper q bound. This also checks the original endpoints without padding.
inline std::optional<Interval> project_contact(const Line &wall, Point normal, const Line &bead)
{
    const Point wall_delta = wall.end - wall.start;
    const Point bead_delta = bead.end - bead.start;
    const double length = std::hypot(bead_delta.x, bead_delta.y);
    if (!(length > 0.) || !(wall.half_width > 0.) || !(bead.half_width > 0.))
        return std::nullopt;
    const Point axis = bead_delta / length;
    const Point side{-axis.y, axis.x};
    const Point origin = wall.start - bead.start;
    const double u0 = dot(origin, axis), ut = dot(wall_delta, axis), uq = dot(normal, axis);
    const double v0 = dot(origin, side), vt = dot(wall_delta, side), vq = dot(normal, side);
    struct Inequality { double t, q, constant; };
    const std::array<Inequality, 4> edges{{
        {ut, uq, u0}, {-ut, -uq, length - u0},
        {vt, vq, bead.half_width + v0}, {-vt, -vq, bead.half_width - v0},
    }};
    struct Affine { double slope, intercept; };
    std::array<Affine, 5> lower{}, upper{};
    lower[0] = {0., 0.};
    upper[0] = {0., wall.half_width};
    std::size_t lower_count = 1, upper_count = 1;
    Interval result;
    for (const auto &edge : edges) {
        if (edge.q == 0.) {
            if (!result.clip(edge.t, edge.constant, false))
                return std::nullopt;
        } else if (edge.q > 0.) {
            lower[lower_count++] = {-edge.t / edge.q, -edge.constant / edge.q};
        } else {
            upper[upper_count++] = {-edge.t / edge.q, -edge.constant / edge.q};
        }
    }
    for (std::size_t i = 0; i < lower_count; ++i)
        for (std::size_t j = 0; j < upper_count; ++j)
            if (!result.clip(upper[j].slope - lower[i].slope,
                             upper[j].intercept - lower[i].intercept, true))
                return std::nullopt;
    return result;
}

inline bool fully_covered(std::vector<Interval> intervals)
{
    std::sort(intervals.begin(), intervals.end(), [](const Interval &a, const Interval &b) {
        if (a.start != b.start)
            return a.start < b.start;
        return a.includes_start && !b.includes_start;
    });
    double end = 0.;
    bool covered_at_end = false;
    for (const Interval &i : intervals) {
        if (i.start > end || (i.start == end && !covered_at_end && !i.includes_start))
            return false;
        if (i.end > end) {
            end = i.end;
            covered_at_end = i.includes_end;
        } else if (i.end == end) {
            covered_at_end = covered_at_end || i.includes_end;
        }
        if (end == 1. && covered_at_end)
            return true;
    }
    return false;
}

} // namespace Slic3r::seam_coverage
