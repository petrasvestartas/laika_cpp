#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_area {

/// The area of one trimmed face, integrated on its surface to a relative tolerance.
double face(const BRep& brep, int face_index, double tolerance = 1e-10);

/// The area of every face.
double area(const BRep& brep, double tolerance = 1e-10);

}
