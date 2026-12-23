#pragma once

#include "brep.h"
#include <array>
#include <optional>
#include <vector>

namespace laika_cpp::brep_measure {

// ═══════════════════════════════════════════════════════════════════════════
// Types
// ═══════════════════════════════════════════════════════════════════════════

/// Signed enclosed volume paired with an upper bound on open-boundary closure error.
struct Volume {
    double value; // Signed enclosed volume with ruled gap closure applied.
    double closure_error; // Volume uncertainty bound from open trim and ribbon gaps.
};

// ═══════════════════════════════════════════════════════════════════════════
// Volume and closure
// ═══════════════════════════════════════════════════════════════════════════

/// Integrate signed trimmed NURBS solid volume to relative tolerance without tessellation.
double volume(const BRep& brep, double tolerance = 1e-7);

/// Compute signed volume and boundary closure error bound, excluding pre-open edges in given.
Volume volume_closure(
    const BRep& brep,
    double tolerance = 1e-7,
    const std::vector<bool>& given = {}
);

/// Compute the boundary closure error bound of volume_closure without integrating face volume.
double closure(const BRep& brep, const std::vector<bool>& given = {});

/// Compute signed volume and closure error of a single solid in brep without brep_check.
Volume solid_volume_closure(
    const BRep& brep,
    int solid_index,
    double tolerance = 1e-3
);

/// Compute signed volume of one solid, returning early on a clear coarse pass when rough is set.
double solid_volume(
    const BRep& brep,
    int solid_index,
    double tolerance = 1e-3,
    bool* rough = nullptr
);

/// Compute per-vertex gap polygon area magnitudes spanned by incident 3D edge endpoints.
std::vector<double> vertex_gaps(const BRep& brep);

/// Flip closed solids with negative enclosed volume outward, or return nullopt if none flip.
std::optional<BRep> outward(const BRep& brep, double* volume = nullptr);

/// Compute per-face tessellated surface area and signed volume contribution pairs.
std::vector<std::array<double, 2>> faces(const BRep& brep, double tolerance = 1e-7);

/// Compute the signed area a pcurve sweeps about a point, halved until two estimates agree.
double swept(
    const Curve& pcurve,
    const xyz& about,
    double t0,
    double t1,
    double slack,
    int depth = 40
);

} // namespace laika_cpp::brep_measure
