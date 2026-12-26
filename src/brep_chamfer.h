#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_chamfer {

/// Edge to chamfer by two distances, or by a distance and an angle.
struct Edge {
    int edge = -1; // Edge index.
    double first = 0.0; // Distance on the first face.
    double second = 0.0; // Distance on the other face, or the angle.
    int face = -1; // First face, -1 for the first found on the edge.
    bool angle = false; // Whether second is the angle made with the first face.
    double first_end = -1.0; // First distance at the edge's end, negative to keep it.
    double second_end = -1.0; // Second distance at the edge's end, negative to keep it.
};

/// Closing of a vertex whose edges, three or more, are all chamfered.
enum class Corner {
    Mitered, // Each chamfer runs on until it meets the others.
    Cut, // A plane cuts through the corners the faces are left with.
};

/// Return the solid with the edges chamfered, throwing where no valid solid remains.
BRep chamfer(
    const BRep& solid,
    const std::vector<Edge>& edges,
    Corner corner = Corner::Cut,
    double tolerance = 1e-7
);

}
