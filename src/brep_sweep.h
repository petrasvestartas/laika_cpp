#pragma once

#include "brep.h"
#include "xform.h"
#include <functional>
#include <vector>

namespace laika_cpp::brep_sweep {

// ═══════════════════════════════════════════════════════════════════════════
// Curves
// ═══════════════════════════════════════════════════════════════════════════

/// Return the arc through three points, its parameter the angle from the first.
Curve arc(const Point& start, const Point& through, const Point& end);

/// Return the segments of a closed polygon through points.
std::vector<Curve> polygon(const std::vector<Point>& points);

/// Return a point as a curve of no length, the corner a loft fans out from.
Curve point(const Point& p);

/// Return a right-handed helix, or a spiral that moves out by `radial` per turn.
Curve spiral(
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    const Point& start,
    double radial = 0.0
);

// ═══════════════════════════════════════════════════════════════════════════
// Sheets
// ═══════════════════════════════════════════════════════════════════════════

/// Return the planar face bounded by curves joined end to start; throws where a loop is not simple.
BRep face(
    const std::vector<Curve>& outline,
    const std::vector<std::vector<Curve>>& holes = {},
    double tolerance = 1e-7
);

/// Return the bilinearly blended Coons patch within four curves that close a loop.
BRep fill(const std::vector<Curve>& sides, double tolerance = 1e-7);

// ═══════════════════════════════════════════════════════════════════════════
// Solids from sheets
// ═══════════════════════════════════════════════════════════════════════════

/// Return the solid a sheet sweeps along a vector.
BRep extrude(const BRep& profile, const Vector& direction, double tolerance = 1e-7);

/// Return the solid a sheet sweeps about an axis; throws where the sheet crosses the axis.
BRep revolve(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    double angle = 2.0 * Tolerance::PI,
    double tolerance = 1e-7
);

/// Return the solid of ruled faces between two planar sections of as many curves each.
BRep loft(
    const std::vector<Curve>& lower,
    const std::vector<Curve>& upper,
    double tolerance = 1e-7
);

/// Return the solid of ruled faces within a ring of rails between two planar ends.
BRep skin(const std::vector<Curve>& rails, double tolerance = 1e-7);

/// Return the solid within a ring of rails and around the rings of its holes.
BRep skin(
    const std::vector<Curve>& rails,
    const std::vector<std::vector<Curve>>& holes,
    double tolerance = 1e-7
);

/// Return the solid a sheet sweeps along a path; `round` closes a circular pipe with hemispheres.
BRep along(
    const BRep& profile,
    const std::vector<Curve>& path,
    double tolerance = 1e-7,
    bool round = false,
    bool round_corners = false
);

/// Return the solid a sheet sweeps until it meets a face of a target, the nearest where `face < 0`.
BRep extrude_to(
    const BRep& profile,
    const Vector& direction,
    const BRep& target,
    int face = -1,
    double tolerance = 1e-7
);

/// Return the solid a sheet turns through until it meets a face of a target.
BRep revolve_to(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    const BRep& target,
    int face = -1,
    double tolerance = 1e-7
);

// ═══════════════════════════════════════════════════════════════════════════
// Room solids pass through
// ═══════════════════════════════════════════════════════════════════════════

/// Return the room a solid passes through slid along a vector.
BRep slide(const BRep& solid, const Vector& direction, double tolerance = 1e-7);

/// Return the room a solid passes through turned about an axis by at most a whole turn.
BRep turn(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance = 1e-7
);

/// Return the room a solid passes through turned while it advances `pitch` per whole turn.
BRep screw(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double tolerance = 1e-7
);

/// Return the room a solid passes through along a path of lines and arcs, a ball along any path.
BRep along_solid(const BRep& solid, const std::vector<Curve>& path, double tolerance = 1e-7);

/// Return the room a solid passes through turned steadily while it slides steadily.
BRep turn_slide(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    const Vector& translation,
    double tolerance = 1e-7
);

/// Return the room a prism, bar or cone passes through under a motion of one parameter.
BRep generate(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance = 1e-7
);

/// Return the room `generate` makes between two distances of a centre the motion holds fixed.
BRep generate_within(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    const Point& center,
    double inner_reach,
    double outer_reach,
    double tolerance = 1e-7
);

/// Return the room a solid passes through in the frame that rides a planar path with normal `up`.
BRep carry(
    const BRep& solid,
    const Curve& path,
    const Vector& up,
    double tolerance = 1e-7
);

/// Return the room a convex solid with flat faces passes through under a motion.
BRep drive(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance = 1e-7
);

/// Return the room a ring torus passes through under turns about two lines at once.
BRep tumble(
    const BRep& solid,
    const Point& origin_a,
    const Vector& axis_a,
    double rate_a,
    const Point& origin_b,
    const Vector& axis_b,
    double rate_b,
    double from,
    double to,
    double tolerance = 1e-7
);

/// Return what a worm with a trapezoid thread leaves of a blank while both turn in gear.
BRep hob(
    const BRep& blank,
    const Point& origin,
    const Vector& axis,
    int teeth,
    const Point& worm_origin,
    const Vector& worm_axis,
    double worm_from,
    double worm_to,
    double lead,
    double pitch,
    double width,
    double addendum,
    double dedendum,
    double pressure,
    double taper = 0.0,
    double tolerance = 1e-7
);

}
