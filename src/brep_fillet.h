#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_fillet {

/// One edge to round: `radius` of the rolling ball, running linearly in the edge's parameter to `radius_end` at its end where that is not negative (the section square to the edge stays a circle's arc tangent to both faces).
struct Edge {
    int edge = -1;
    double radius = 0.0;
    double radius_end = -1.0;
};

/// The solid with the edges rounded by a rolling ball (BRepFilletAPI_MakeFillet): what lies between an edge and the ball's surface is cut away at a convex edge and filled in at a concave one, by a boolean with the wedge the round bounds. The round is a cylinder along a line between planes, a torus or sphere along a circle about the axis its faces turn about, a rational NURBS surface of circular sections elsewhere. Each edge has its own wedge: edges that run on into one another tangentially make one round where each ends with the section the next begins with. Rounds of one radius that meet at a vertex whose edges, three or more between planes, are all rounded and all convex or all concave are closed by the ball that touches every face there; elsewhere each round runs on until it meets the faces and rounds at its ends. Throws where the faces are tangent along an edge, no ball of the radius touches both faces, the ball leaves a face of its edge (at the edge's middle), a round ends where its faces go on and no other takes it on with the same section (sections that lean across the seam of a chain, an edge on a NURBS curve that ends on a face not square to it), no ball touches all faces at such a vertex or one of them is curved, a boolean fails or changes nothing, or the result is not valid.
BRep fillet(const BRep& solid, const std::vector<Edge>& edges, double tolerance = 1e-7);

/// The same with a section that is a conic in place of the ball's arc (a conic blend): tangent to the first face (`face`, or the first found on the edge when -1) `first` from the edge and to the other `second` from it, each a straight line in the plane square to the edge, its middle control point where the two tangents cross and its fullness `rho` in (0, 1): 0.5 a parabola, less an ellipse (a quarter of one at sqrt(2) - 1), more a hyperbola.
BRep conic(const BRep& solid, int edge, double first, double second, double rho, int face = -1, double tolerance = 1e-7);

}
