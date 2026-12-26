#pragma once

#include "brep.h"
#include <map>
#include <vector>

namespace laika_cpp::brep_tweak {

/// The solid with surfaces of faces and curves of edges replaced and its topology kept.
BRep replace(
    const BRep& solid,
    const std::map<int, Surface>& surfaces,
    const std::map<int, Curve>& curves = {},
    double tolerance = 1e-7
);

/// The solid with faces moved along their outward normals and the faces beside them following.
BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance = 1e-7);

/// The solid with faces carried by a rigid motion and the faces beside them following.
BRep transform(
    const BRep& solid,
    const std::vector<int>& faces,
    const Xform& motion,
    double tolerance = 1e-7
);

/// The solid with faces taken out and the gap closed by the faces across their edges.
BRep delete_faces(const BRep& solid, const std::vector<int>& faces, double tolerance = 1e-7);

}
