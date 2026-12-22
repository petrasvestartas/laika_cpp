#pragma once

#include "brep_edge_frame.h"
#include <array>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_classify {
struct Solid;
}

namespace laika_cpp::brep_blend {

/// Section of a blend at a point of its edge, straight or a conic, in the plane square to it.
struct Cross {
    Point e; // Point of the edge.
    Point p; // End on the first face.
    Point q; // End on the second face.
    Point w; // Middle control point of a conic section.
    double weight = 0.0; // Weight of w, zero for a straight section.
};

/// Wedge between an edge and its blend, cut away at a convex edge and filled in at a concave one.
struct Tool {
    BRep solid; // Solid of the wedge.
    bool convex; // Whether the wedge is cut away.
    std::array<Cross, 2> ends; // Sections at the edge's start and end.
    std::array<bool, 2> open{false, false}; // Whether a face of the edge goes on past each end.
    bool turned = false; // Whether it is turned about an axis, with cones as sides.
};

/// Return the wedge a blend bounds, given its section at each edge parameter.
Tool wedge(
    const BRep& b,
    const brep_edge_frame::Spine& s,
    int edge,
    const std::function<Cross(double)>& cross,
    double tolerance,
    const brep_classify::Solid* classified = nullptr
);

/// Return the solid after each wedge and closing piece is cut from it or joined to it.
BRep applied(
    const BRep& solid,
    const std::vector<Tool>& tools,
    const std::vector<std::pair<BRep, bool>>& closing,
    const std::string& what,
    double tolerance
);

}
