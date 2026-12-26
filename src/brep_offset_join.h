#pragma once

#include "brep.h"
#include <map>

namespace laika_cpp::brep_offset {

/// One displaced face with the ancestry of its edges.
struct OffsetFace {
    BRep brep; // Displaced face.
    int source; // Original face, -1 for a tube.
    std::map<int, int> edges; // Displaced edge of each original one.
};

/// Displace one face, keeping the original face and edge of each part.
OffsetFace displaced_face(
    const BRep& source,
    int face,
    double distance,
    double tolerance
);

/// Displace a certified extension of a face in the same original parameters.
OffsetFace displaced_working_face(
    const BRep& original,
    int face,
    const OffsetFace& working,
    double distance,
    double tolerance
);

/// Construct the inward tube support between the displaced images of one concave edge.
OffsetFace inward_tube(
    const BRep& source,
    const std::vector<OffsetFace>& faces,
    int edge,
    int first,
    int second,
    double tolerance
);

/// Join displaced faces by shared smooth boundaries, tubes along edges and spheres at vertices.
BRep join(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance
);

}
