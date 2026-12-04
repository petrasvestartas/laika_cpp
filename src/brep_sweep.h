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

}
