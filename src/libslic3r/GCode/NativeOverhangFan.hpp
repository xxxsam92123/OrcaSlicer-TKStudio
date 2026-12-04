#pragma once

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace Slic3r::NativeOverhangFan {

// Distances and coordinates are object-local, unscaled XY. t is normalized arc length,
// including for a directed arc; neither speed/curl estimation nor Writer state lives here.
struct Move
{
    Vec2d start, end, center;
    double sweep = 0.;

    static Move line(const Vec2d &a, const Vec2d &b) { return {a, b, Vec2d::Zero(), 0.}; }
    static Move arc(const Vec2d &a, const Vec2d &b, const Vec2d &c, bool ccw)
    {
        double angle = std::atan2(b.y()-c.y(), b.x()-c.x()) - std::atan2(a.y()-c.y(), a.x()-c.x());
        if (ccw) { while (angle <= 0.) angle += 2.*PI; }
        else     { while (angle >= 0.) angle -= 2.*PI; }
        return {a, b, c, angle};
    }
    Vec2d at(double t) const
    {
        if (t == 0.) return start;
        if (t == 1.) return end;
        if (sweep == 0.) return start + t*(end-start);
        const double a = std::atan2(start.y()-center.y(), start.x()-center.x()) + t*sweep;
        return center + (start-center).norm()*Vec2d(std::cos(a),std::sin(a));
    }
    double parameter(const Vec2d &p) const
    {
        double angle = std::atan2(p.y()-center.y(),p.x()-center.x()) -
                       std::atan2(start.y()-center.y(),start.x()-center.x());
        if (sweep > 0.) { while (angle < 0.) angle += 2.*PI; }
        else           { while (angle > 0.) angle -= 2.*PI; }
        return angle/sweep;
    }
};

struct Interval { double t0, t1; int tier; };
using Boundaries = AABBTreeLines::LinesDistancer<Linef3>;

inline std::vector<Interval> split(const Boundaries &boundaries, const Move &move, double width,
                                   const std::array<int,6> &requests)
{
    // Round once to the slicer's actual internal grid. Use this same physical threshold
    // for roots and classification, not a float reciprocal or a G-code-scale epsilon.
    std::array<double,5> thresholds;
    constexpr std::array<double,5> fractions {.05,.25,.50,.75,.95};
    for (size_t i=0; i<thresholds.size(); ++i)
        thresholds[i] = std::round((fractions[i]-.5)*width/SCALING_FACTOR)*SCALING_FACTOR;

    const double scale = std::max({1.,width,move.start.cwiseAbs().maxCoeff(),move.end.cwiseAbs().maxCoeff(),
                                   move.sweep == 0. ? 0. : move.center.cwiseAbs().maxCoeff()});
    const double eps = 64.*std::numeric_limits<double>::epsilon()*scale;
    const double t_eps = 32.*std::numeric_limits<double>::epsilon();
    auto classify = [&](double t) {
        const Vec2d p = move.at(t);
        const Vec3d point(p.x(),p.y(),0.);
        auto [distance, nearest, foot] = boundaries.distance_from_lines_extra<false>(point);
        if (nearest != size_t(-1)) {
            int outside = boundaries.outside(point);
            if (outside == 0 && distance > eps) {
                // The tree's axis-aligned ray can coincide with a vertex/edge. A half-open
                // XY crossing resolves only this uncertain case; holes/islands use parity.
                bool inside = false;
                for (const auto &edge : boundaries.get_lines()) {
                    const auto &a = edge.a; const auto &b = edge.b;
                    if ((a.y()>p.y()) != (b.y()>p.y()) &&
                        p.x() < a.x()+(p.y()-a.y())*(b.x()-a.x())/(b.y()-a.y()))
                        inside = !inside;
                }
                outside = inside ? -1 : 1;
            }
            distance *= outside;
        }
        int tier = 0;
        for (double threshold : thresholds)
            if (distance >= threshold-eps) ++tier;
        return tier;
    };

    std::vector<double> roots {0.,1.};
    auto add = [&](double t) {
        if (std::isfinite(t) && t > t_eps && t < 1.-t_eps) roots.push_back(t);
    };
    // Intersection with an infinite line normal.dot(p) == offset. Extra roots
    // outside an edge's projection are harmless: full-tree classification merges them.
    auto line_roots = [&](const Vec2d &normal, double offset) {
        if (move.sweep == 0.) {
            const double denom = normal.dot(move.end-move.start);
            if (std::abs(denom) > eps) add((offset-normal.dot(move.start))/denom);
        } else {
            const double r = (move.start-move.center).norm();
            const double n = normal.norm();
            if (r <= eps || n <= eps) return;
            const double q = (offset-normal.dot(move.center))/(n*r);
            if (q < -1.-eps/r || q > 1.+eps/r) return;
            const double theta = std::atan2(normal.y(),normal.x());
            const double a = std::acos(std::clamp(q,-1.,1.));
            for (double angle : {theta-a,theta+a})
                add(move.parameter(move.center+r*Vec2d(std::cos(angle),std::sin(angle))));
        }
    };
    auto circle_roots = [&](const Vec2d &center, double radius) {
        if (move.sweep == 0.) {
            const Vec2d delta = move.end-move.start;
            const Vec2d rel = move.start-center;
            const double a = delta.squaredNorm();
            if (a <= eps*eps) return;
            const double b = rel.dot(delta);
            // Closest point form avoids cancellation between b*b and a*c on long lines.
            const double t = -b/a;
            const double h2 = radius*radius-(rel+t*delta).squaredNorm();
            if (h2 < -eps*std::max(radius,eps)) return;
            const double dt = std::sqrt(std::max(0.,h2)/a);
            add(t-dt); add(t+dt);
        } else {
            const double r = (move.start-move.center).norm();
            const Vec2d d = center-move.center;
            const double length = d.norm();
            // Concentric coincident caps have no isolated roots. Projection-switch
            // planes below delimit their valid angular parts instead.
            if (length <= eps || length > r+radius+eps || length < std::abs(r-radius)-eps) return;
            const double along = (r*r-radius*radius+length*length)/(2.*length);
            const double h2 = r*r-along*along;
            if (h2 < -eps*std::max(r,eps)) return;
            const Vec2d axis = d/length;
            const Vec2d foot = move.center+along*axis;
            const Vec2d side = std::sqrt(std::max(0.,h2))*Vec2d(-axis.y(),axis.x());
            add(move.parameter(foot-side)); add(move.parameter(foot+side));
        }
    };

    Vec2d low = move.start.cwiseMin(move.end), high = move.start.cwiseMax(move.end);
    if (move.sweep != 0.) {
        const double r = (move.start-move.center).norm();
        for (const Vec2d &axis : std::array<Vec2d,4>{Vec2d(1,0),Vec2d(0,1),Vec2d(-1,0),Vec2d(0,-1)}) {
            const Vec2d p = move.center+r*axis;
            const double t = move.parameter(p);
            if (t >= 0. && t <= 1.) { low=low.cwiseMin(p); high=high.cwiseMax(p); }
        }
    }
    const Vec2d middle = .5*(low+high);
    const double reach = .5*(high-low).norm()+std::max(std::abs(thresholds.front()),std::abs(thresholds.back()))+eps;
    const auto candidates = boundaries.all_lines_in_radius(Vec3d(middle.x(),middle.y(),0.),reach);
    for (size_t index : candidates) {
        const auto &edge = boundaries.get_line(index);
        const Vec2d a = edge.a.head<2>(), b = edge.b.head<2>();
        const Vec2d d = b-a;
        const double length = d.norm();
        for (size_t i=0; i<thresholds.size(); ++i) {
            if (requests[i] == requests[i+1]) continue;
            const double radius = std::abs(thresholds[i]);
            if (length > eps) {
                const Vec2d normal(-d.y()/length,d.x()/length);
                line_roots(normal,normal.dot(a)+radius);
                if (radius != 0.) line_roots(normal,normal.dot(a)-radius);
                // Also covers offset-edge overlap and coincident circular-cap sectors.
                const Vec2d axis = d/length;
                line_roots(axis,axis.dot(a)); line_roots(axis,axis.dot(b));
            }
            circle_roots(a,radius); circle_roots(b,radius);
        }
    }
    std::sort(roots.begin(),roots.end());
    roots.erase(std::unique(roots.begin(),roots.end(),[&](double a,double b) {return b-a <= t_eps;}),roots.end());
    std::vector<Interval> result;
    for (size_t i=1; i<roots.size(); ++i) {
        const int tier = classify(.5*(roots[i-1]+roots[i]));
        if (!result.empty() && requests[result.back().tier] == requests[tier]) result.back().t1=roots[i];
        else result.push_back({roots[i-1],roots[i],tier});
    }
    return result;
}

} // namespace Slic3r::NativeOverhangFan
