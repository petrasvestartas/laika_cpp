#pragma once

#include "brep.h"
#include <utility>
#include <vector>

namespace laika_cpp::brep_sew {

// ═══════════════════════════════════════════════════════════════════════════
// Sewing
// ═══════════════════════════════════════════════════════════════════════════

/// Build a single-face BRep over the full domain of surface with pole and seam detection.
BRep face(const NurbsSurface& surface, double tolerance = 1e-7);

/// Build a single-face BRep trimmed to UV rectangle [us.first, us.second] x [vs.first, vs.second].
BRep face(
    const NurbsSurface& surface,
    std::pair<double, double> us,
    std::pair<double, double> vs,
    double tolerance = 1e-7
);

/// Extract the chosen face indices of brep into a standalone open sheet BRep.
BRep faces(const BRep& brep, const std::vector<int>& chosen);

/// Sew open sheet BReps into an outward-oriented closed manifold solid within tolerance.
BRep solid(const std::vector<BRep>& sheets, double tolerance = 1e-7);

} // namespace laika_cpp::brep_sew
