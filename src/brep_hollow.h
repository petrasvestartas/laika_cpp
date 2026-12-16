#pragma once
#include "brep.h"
namespace laika_cpp::brep_hollow {
BRep shape(const BRep& source, const std::vector<int>& openings, double thickness, double tolerance, bool sharp = false);
}
