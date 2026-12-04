#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_draft {

/// The solid with faces drafted (BRepOffsetAPI_DraftAngle): each leans by `angle` from the pull direction, inward as it rises along the pull (outward with a negative angle), turning about the curve where it meets the neutral plane, the plane through `neutral` square to the pull. A plane becomes the plane turned about its line in the neutral plane; a cylinder along the pull the cone through its circle there. The faces beside them are extended or trimmed to meet them and the topology is kept (brep_tweak::replace); an edge two drafted faces are tangent along leans with them. Throws on a face of another kind, a plane square to the pull, and where the topology would have to change.
BRep draft(const BRep& solid, const std::vector<int>& faces, const Vector& pull, const Point& neutral, double angle, double tolerance = 1e-7);

}
