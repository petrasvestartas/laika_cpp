#pragma once

#include "brep_edge_frame.h"
#include <functional>
#include <utility>
#include <vector>

namespace laika_cpp::brep_classify {
struct Solid;
}

namespace laika_cpp::brep_blend {

/// A blend's section at a point of its edge, in the plane square to it: from p on the first face to q on the second, straight where the weight is zero, else the conic with the middle control point w of that weight (a circular arc where it is the cosine of half its turn).
struct Cross {
    Point e, p, q, w;
    double weight = 0.0;
};

/// The wedge between an edge and its blend, which the blend cuts away at a convex edge and fills in at a concave one.
struct Tool {
    BRep solid;
    bool convex;
    std::array<Cross, 2> ends; // The sections at the edge's start and end.
    std::array<bool, 2> open{false, false}; // Where it ends square to the edge although a face of the edge goes on past that section.
    bool turned = false; // Whether it is turned about an axis: its sides are then cones.
};

/// The wedge a blend bounds, from its section at each edge parameter (it is asked past the ends of an open edge on a line, circle or conic). It reaches past the blend wherever that changes nothing: beyond the edge on its far side, along a straight section past both faces so that it crosses them, and past an end of the edge off the solid where it cuts or into it where it fills; elsewhere it ends square to the edge, `open` unless both faces end there. Turned about the axis where the edge is a circle and the section stays as it is about it, pushed along the edge where that is a line and the section does not change, else sewn of ruled and conic NURBS faces over rails through as many stations as the tolerance asks.
Tool wedge(const BRep& b, const brep_edge_frame::Spine& s, int edge, const std::function<Cross(double)>& cross, double tolerance, const brep_classify::Solid* classified = nullptr);

/// The solid after each wedge in turn is cut from it or joined to it, a turned one before the others of a run that all cut or all join, then each closing piece (true: cut). Throws where a wedge is open at an end and no other begins there with the same section, a boolean fails or changes nothing, or the result is not valid.
BRep applied(const BRep& solid, const std::vector<Tool>& tools, const std::vector<std::pair<BRep, bool>>& closing, const std::string& what, double tolerance);

}
