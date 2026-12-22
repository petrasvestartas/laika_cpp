#pragma once

#include "brep.h"
#include "xform.h"
#include <functional>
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

/// Everything a solid passes through carried without turning along `path` (or turned along circular arcs of `path`).
BRep along_solid(const BRep& solid, const std::vector<Curve>& path, double tolerance = 1e-7);

/// Everything a solid passes through turned steadily about `axis` through `origin` by `angle` while slid steadily by `translation`.
BRep turn_slide(const BRep& solid, const Point& origin, const Vector& axis, double angle, const Vector& translation, double tolerance = 1e-7);

/// Everything a solid passes through carried by `motion` as its parameter runs from `from` to `to`: a motion of one parameter that no slide, turn or screw need make, given a little past both ends too. Three kinds are built, their walls quintics to 1e-10 of the solid's size. A prism moved in the planes square to its length: the region its section sweeps, bounded by the envelopes of its sides and the paths of its corners, extruded. A bar of one section, flat-sided or round about the axis, turned about an axis along its length while it moves along it at any lead, where each circle about the axis meets the section in one arc: ruled surfaces from its leading and trailing sides between the cylinders its nearest and farthest points sweep. A solid between two spheres about a point, its sides planes through the point, turned about the point: the cone over the region its section sweeps on the sphere. Throws for any other solid or motion, and where the boundary cannot be told apart.
BRep generate(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance = 1e-7);

/// What `brep_sweep::generate` sweeps between `inner_reach` and `outer_reach` of `center`, for a motion that holds `center` fixed (and so preserves every point's distance from `center`).
BRep generate_within(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, const Point& center, double inner_reach, double outer_reach, double tolerance = 1e-7);

/// Everything a solid passes through carried by the frame that rides a path lying in a plane: the frame's origin the path's point, its x the path's tangent, its z `up`, the plane's normal; the solid is drawn in the frame where the path starts. Swept are a convex prism standing on the plane (the prism on what its outline sweeps there), a solid of revolution about an axis along `up` whose meridian only rises (at each height the region within its radius of the axis's path, peaks left inside a loop of the path included), a bull-nose mill leaning the way it goes, and a ring standing across the path like a wheel, along a path whose bend is even or only grows or only lessens. Their curved faces are splines within the tolerance of what is swept. Throws for a solid of another kind, and where the solid passes back over what it swept.
BRep carry(const BRep& solid, const Curve& path, const Vector& up, double tolerance = 1e-7);

/// Everything a convex solid with flat faces passes through as `motion` places it from `from` to `to`: the tube swept by the line along which its leading and trailing parts meet (whole edges, parts of edges and straight lines across faces, each sweeping a ruled surface), closed by its trailing parts where the motion starts and its leading parts where it ends. The motion must not bring the solid back through what it swept. Throws for a solid of another kind.
BRep drive(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance = 1e-7);

/// Everything a whole ring torus passes through carried by two turns at once: at roll t it is turned by `rate_a` t about the first line and then by `rate_b` t about the second, t running from `from` to `to`. The solid is every point within the tube radius of the surface the tube's centers sweep: the two offsets of that surface, fitted within a hundredth of the tolerance, and the half of the torus behind the motion at each end. Where an offset folds on its way out through an end it is cut along its crease and by the end torus, and parted along the line of the crease's start so that neither part meets itself. Throws where the offsets fold otherwise or pass through one another.
BRep tumble(const BRep& solid, const Point& origin_a, const Vector& axis_a, double rate_a, const Point& origin_b, const Vector& axis_b, double rate_b, double from, double to, double tolerance = 1e-7);

/// What is left of `blank` hobbed by a worm: the worm's thread turns right-handed about `worm_axis` through `worm_origin` while the blank turns a whole turn about `axis` through `origin` in `teeth` turns of the worm, the worm's angle measured from the line from the blank's axis to its own. The thread, of one start and `lead`, between `worm_from` and `worm_to` along its axis, is a rack of trapezoids in each plane through its axis, `width` wide on its pitch cylinder or cone of radius `pitch` at `worm_origin` widening along `worm_axis` at `taper`, from `dedendum` inside it to `addendum` outside, its sides leaning `pressure` from square to the axis, centred where the angle times lead / 2 pi is a whole number of leads. Built for a worm square to the blank's axis whose ends and core never reach the blank, either cylindrical beside the blank's rim or cylindrical or conical over a ring blank's face: the tooth spaces are bounded by the flank envelopes, tip-corner paths and root surface, splines within a twentieth of the tolerance, certified against the finite thread at points on every face.
BRep hob(const BRep& blank, const Point& origin, const Vector& axis, int teeth, const Point& worm_origin, const Vector& worm_axis, double worm_from, double worm_to, double lead, double pitch, double width, double addendum, double dedendum, double pressure, double taper = 0.0, double tolerance = 1e-7);

/// The solid a planar sheet sweeps along `direction` until it meets `face` of `target` (the nearest face met when `face < 0`).
BRep extrude_to(const BRep& profile, const Vector& direction, const BRep& target, int face = -1, double tolerance = 1e-7);

/// The solid a planar sheet sweeps turning right-handed about `axis` through `origin` until it meets `face` of `target` (the nearest face met when `face < 0`).
BRep revolve_to(const BRep& profile, const Point& origin, const Vector& axis, const BRep& target, int face = -1, double tolerance = 1e-7);

}
