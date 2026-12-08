#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_sweep {

/// Arc of the circle through three points, from the first through the second to the third, its parameter the angle from the first.
Curve arc(const Point& start, const Point& through, const Point& end);

/// The segments of a polygon through the points, closing back on the first.
std::vector<Curve> polygon(const std::vector<Point>& points);

/// One planar face bounded by curves joined end to start (lines, arcs, conics, NURBS, or one closed curve), with a loop of the same kind per hole: a sheet, the profile of extrude and revolve. Throws where a loop is open, off the plane or crosses itself.
BRep face(const std::vector<Curve>& outline, const std::vector<std::vector<Curve>>& holes = {}, double tolerance = 1e-7);

/// The solid a sheet passes through moved along a vector (BRepPrimAPI_MakePrism): a plane from a line, a cylinder from a circle square to the direction, a surface of extrusion from any other curve.
BRep extrude(const BRep& profile, const Vector& direction, double tolerance = 1e-7);

/// The solid a sheet passes through turned about an axis by an angle, a whole turn by default (BRepPrimAPI_MakeRevol): a plane, cylinder or cone from a line, a sphere or torus from a circle in a plane through the axis, a surface of revolution from any other curve; a vertex on the axis is a pole. Throws where the profile crosses the axis.
BRep revolve(const BRep& profile, const Point& origin, const Vector& axis, double angle = 2.0 * 3.14159265358979323846, double tolerance = 1e-7);

/// A point as a curve of no length: the corner of a section that a loft fans out from.
Curve point(const Point& p);

/// The solid between two planar sections of as many curves each, each curve joined to its partner by a ruled face (BRepOffsetAPI_ThruSections, ruled): a planar face where the two lie in one plane, a NURBS surface elsewhere. A curve given as a point makes a fan, with a pole where its partner is curved.
BRep loft(const std::vector<Curve>& lower, const std::vector<Curve>& upper, double tolerance = 1e-7);

/// The bilinearly blended Coons patch sheet filling four boundary curves that close a loop.
BRep fill(const std::vector<Curve>& sides, double tolerance = 1e-7);

/// The solid within a ring of rails (and optional hole rail rings) that all run from one planar end to the other: a ruled face between each rail and the next, a polygon through the rails' ends at either end, none where they all meet in one point.
BRep skin(const std::vector<Curve>& rails, double tolerance = 1e-7);
BRep skin(const std::vector<Curve>& rails, const std::vector<std::vector<Curve>>& holes, double tolerance = 1e-7);

/// The helix or conical spiral from `start` turning right-handed about `axis` through `origin` by `angle`, advancing `pitch` along the unit `axis` and `radial` out from `axis` per whole turn.
Curve spiral(const Point& origin, const Vector& axis, double pitch, double angle, const Point& start, double radial = 0.0);

/// The solid a sheet passes through carried along a path that begins where the sheet stands (BRepOffsetAPI_MakePipe): slid along a line, turned about an arc's axis, mitered (or revolved when `round_corners` is true) between runs, or carried square to a helix or spline in a rotation-minimizing frame; `round` closes a circular pipe's ends with hemispheres.
BRep along(const BRep& profile, const std::vector<Curve>& path, double tolerance = 1e-7, bool round = false, bool round_corners = false);

/// Everything a solid passes through slid along a vector: the solid, united with what each of its faces that leads the slide sweeps (extrude). A sphere, cylinder or cone that leads on one part and trails on another is first cut along its contact with the slide, a plane. Throws where a face of another kind leads in part, and where a cut or a union fails.
BRep slide(const BRep& solid, const Vector& direction, double tolerance = 1e-7);

/// Everything a solid passes through turned about an axis by an angle of at most a whole turn: the solid, united with what each of its faces that leads the turn sweeps (revolve, half a turn at a time). A plane, a sphere, or a cylinder whose axis lies along the turn's or meets it, that leads in part is first cut along its contact with the turn, a plane. Throws where a face of another kind leads in part, and where a cut or a union fails.
BRep turn(const BRep& solid, const Point& origin, const Vector& axis, double angle, double tolerance = 1e-7);

/// Everything a solid passes through turned right-handed about `axis` through `origin` by `angle` while advancing `pitch` along the unit `axis` per whole turn.
BRep screw(const BRep& solid, const Point& origin, const Vector& axis, double pitch, double angle, double tolerance = 1e-7);

/// The solid a planar sheet sweeps along `direction` until it meets `face` of `target` (the nearest face met when `face < 0`).
BRep extrude_to(const BRep& profile, const Vector& direction, const BRep& target, int face = -1, double tolerance = 1e-7);

/// The solid a planar sheet sweeps turning right-handed about `axis` through `origin` until it meets `face` of `target` (the nearest face met when `face < 0`).
BRep revolve_to(const BRep& profile, const Point& origin, const Vector& axis, const BRep& target, int face = -1, double tolerance = 1e-7);

}
