#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_near {

bool face_interior_sample(const BRep& brep, int face, Point& point, Vector& outward);

BRep slab(const BRep& brep, int face, double by, double tolerance = 1e-7);

BRep tube(const BRep& brep, int edge, double radius, double tolerance = 1e-7);

BRep offset_solid(const BRep& source, double distance, double tolerance = 1e-7, bool sharp = false);

BRep grown_convex_polyhedron(const BRep& source, double distance, double tolerance = 1e-7);

BRep hollow_solid(const BRep& source, const std::vector<int>& openings, double thickness, double tolerance = 1e-7, bool sharp = false);

BRep thicken_sheet(const BRep& sheet, double front, double back = 0.0, bool sharp = true, double tolerance = 1e-7);

}
