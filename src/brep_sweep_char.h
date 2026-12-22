#pragma once

#include "brep.h"
#include <functional>
#include <vector>

namespace laika_cpp::brep_sweep {

/// The solid with every face that leads a motion in part split along its contact with the motion: the curve on the face where its normal is square to the velocity, found on the surface numerically (a root of the normal's part along the velocity on each boundary edge, marched between them across the face, a closed contact from a seed inside) and kept as a quintic curve with its pcurve, in spans halved until the two lie together and jointed where the contact crosses a knot line of the surface, across which its curvature jumps. `leading` takes the faces that lead the motion, `sinks` whether the velocity somewhere crosses a contact from the side that leads to the side that trails: there what the contact sweeps sinks into the solid. Throws where a contact cannot be followed or the split solid is not valid.
BRep split_along_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity, std::vector<int>& leading, double tolerance = 1e-7, bool* sinks = nullptr);

/// Whether some face of the solid leads a motion in part along a contact that lies in no plane.
bool curved_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity);

/// Everything a solid passes through under a motion of one velocity field kept up for `extent` (a length for a slide, an angle for a turn or a screw): the faces first split along their contact with the motion, then one closed shell of the faces that do not lead, where the solid starts, and of what each connected sheet of leading faces sweeps (`sweep`, the solid a sheet sweeps over a part of the motion; the motion is swept in as many equal parts, `spans` at most, as keep each swept face light). Nothing is united along a contact, where the solid and what it sweeps are tangent. Throws where that shell would pass through itself: where what a contact or a concave edge sweeps sinks into the solid, and where the leading faces sweep a place twice.
BRep through_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<BRep(const BRep&, double)>& sweep, double extent, double tolerance = 1e-7, int spans = 1);

/// What `brep_sweep::screw` sweeps, within `reach` of the screw's axis. A screw keeps every point's distance from its axis, so this is what the solid's part within that distance sweeps: the solid is first cut by the cylinder of that radius about the axis. For a tool that reaches out past what it cuts, where its far end sweeps the same room on every turn.
BRep screw_within(const BRep& solid, const Point& origin, const Vector& axis, double pitch, double angle, double reach, double tolerance = 1e-7);

/// What `brep_sweep::turn` sweeps between the distances `least` and `most` from the turn's axis. A turn keeps every point's distance from its axis, so this is what the solid's part between those distances sweeps: the solid is first cut by the cylinders of those radii about the axis. For a tool that reaches in or out past what it cuts, where its other side folds what it sweeps.
BRep turn_within(const BRep& solid, const Point& origin, const Vector& axis, double angle, double least, double most, double tolerance = 1e-7);

/// What `brep_sweep::slide` sweeps between two planes across its way, at `from` and at `to` along `normal` from `origin`. A solid that starts wholly before the planes and ends wholly past them sweeps between them the room over what it casts on them along the slide, however often it passes a place: the edges between its faces that lead and the rest (each face first split along its contact) cast along the slide onto the first plane, crossed with one another, and of them the parts with nothing cast just outside joined into the outline that is extruded to the second plane. No part of the solid is united with another. Any other solid is swept whole and cut to the planes. For a tool pushed wholly through what it cuts, a coil spring through a plate.
BRep slide_within(const BRep& solid, const Vector& direction, const Point& origin, const Vector& normal, double from, double to, double tolerance = 1e-7);

}
