#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_chamfer {

/// One edge to chamfer: `first` the distance on `face` (the first face found on the edge when -1) and `second` the distance on the other, each a straight line from the edge in the plane square to it; with `angle`, `second` is the angle the chamfer makes with `face` at its start instead, and the chamfer runs on to where it first meets the other. A `first_end` or `second_end` that is not negative makes that distance run linearly in the edge's parameter from its start to its end.
struct Edge {
    int edge = -1;
    double first = 0.0, second = 0.0;
    int face = -1;
    bool angle = false;
    double first_end = -1.0, second_end = -1.0;
};

/// What closes a vertex whose edges, three or more, are all chamfered: nothing, each chamfer running on until it meets the others, or the plane through the corners its faces are left with.
enum class Corner { Mitered, Cut };

/// The solid with the edges chamfered (BRepFilletAPI_MakeChamfer): what lies between an edge and its chamfer is cut away at a convex edge and filled in at a concave one, by a boolean with the wedge the chamfer bounds. The chamfer is a plane along a line between planes, a cone, plane or cylinder along a circle about the axis its faces turn about, a ruled NURBS surface elsewhere (a hyperbolic paraboloid where a distance runs along a line). An open edge's chamfer ends on the faces at its ends, or square to the edge where the solid goes on past it. Throws where the faces are tangent along the edge, a distance finds no point of its face or one off it (at the edge's middle), a chamfer ends where its faces go on and no other takes it on with the same section, a corner's points lie in no plane, a boolean fails or takes nothing, or the result is not valid.
BRep chamfer(const BRep& solid, const std::vector<Edge>& edges, Corner corner = Corner::Cut, double tolerance = 1e-7);

}
