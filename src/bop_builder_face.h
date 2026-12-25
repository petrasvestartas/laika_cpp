#pragma once

#include "bop_ds.h"
#include <array>
#include <string>
#include <vector>

namespace laika_cpp::bop {

/// One traversal of an edge image across a face being split.
struct EdgeUse {
    int image = -1; // Edge image traversed.
    int start = -1; // Real vertex the traversal starts at.
    int end = -1; // Real vertex the traversal ends at.
    Span pcurve; // Curve in uv along the traversal.
    bool reversed = false; // Whether it runs against the image's own direction.
    bool internal = false; // Whether it is an In or Sc edge, offered once each way.
    std::array<std::array<double, 2>, 2> gap{}; // Reach of the vertex of each end in u and v.
};

/// Split a face into faces, each a list of loops of use indices, outer first.
std::vector<std::vector<std::vector<int>>> build_faces(
    std::vector<EdgeUse>& uses,
    const Region& region,
    std::vector<std::string>& log
);

/// Return the sampled uv polygon of a loop, each use moved by whole periods onto the one before.
std::vector<xyz> loop_polygon(
    const std::vector<EdgeUse>& uses,
    const std::vector<int>& loop,
    const std::array<double, 2>& period = {0.0, 0.0},
    xyz* end = nullptr,
    std::vector<std::array<double, 2>>* turns = nullptr,
    std::vector<Region::Arc>* pieces = nullptr
);

}
