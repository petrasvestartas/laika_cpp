#pragma once

#include "bop_ds.h"
#include "brep.h"
#include <optional>

namespace laika_cpp::bop {

/// The body without plane walls that lie back to back, or nothing where none can go.
std::optional<BRep> without_gaps(const BRep& body);

/// The body with patches that end short of their edges by a length carried on, or nothing.
std::optional<BRep> with_patches_reaching(const BRep& body, double length);

/// The most two faces of one surface lie apart by.
double tight_gap(const DS& ds, const Face& fa, const Face& fb);

}
