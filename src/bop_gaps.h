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

/// Draw the cuts missing where two faces cross, read roughly if asked, false for none.
bool draw_missing_cuts(DS& ds, bool rough);

/// Draw those that end at the nearest place that is as good as on them, false for none.
bool draw_loose_cuts(DS& ds, bool rough);

/// Make the blocks of the faces one that are as good as one, false where none are.
bool join_cuts(DS& ds, bool rough);

}
