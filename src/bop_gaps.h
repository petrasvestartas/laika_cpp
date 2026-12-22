#pragma once

#include "brep.h"
#include <optional>

namespace laika_cpp::bop {

/// The body without plane walls that lie back to back, or nothing where none can go.
std::optional<BRep> without_gaps(const BRep& body);

}
