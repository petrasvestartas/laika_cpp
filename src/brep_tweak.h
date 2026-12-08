#pragma once

#include "brep.h"
#include <map>
#include <vector>

namespace laika_cpp::brep_tweak {

/// The solid with the surfaces of some of its faces replaced and its topology kept (BRepTools_Modifier under Draft_Modification): every face keeps its loops, every vertex moves to where its faces now meet, every edge to where its two faces now cross. A vertex of an edge named in `curves`, and of a seam, is where that curve leaves the faces beside it, so faces tangent along an edge need its new curve given. An edge becomes the old curve where that still lies on both faces, a line between its vertices, or the circle or ellipse a plane cuts from a cylinder, a sphere or (square to its axis) a cone. Throws where a vertex finds no point on all its faces, an edge no such curve, or the result is not valid: the topology would have to change.
BRep replace(const BRep& solid, const std::map<int, Surface>& surfaces, const std::map<int, Curve>& curves = {}, double tolerance = 1e-7);

/// The solid with each face of `distances` moved that far along its outward normal, the faces beside it extended or trimmed to meet it (BRepOffset_MakeOffset with an offset on a face): a plane moved, a cylinder or sphere of another radius.
BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance = 1e-7);

/// The solid with each face of `faces` carried by the rigid motion `motion`, the faces beside it extended or trimmed to meet it.
BRep transform(const BRep& solid, const std::vector<int>& faces, const Xform& motion, double tolerance = 1e-7);

/// The solid with `faces` taken out and the gap they leave closed by the faces across their edges, each run on along its own surface until they meet.
BRep delete_faces(const BRep& solid, const std::vector<int>& faces, double tolerance = 1e-7);

}
