#pragma once

#include "nurbscurve.h"
#include "nurbssurface.h"

namespace laika_cpp::nurbs_offset {

/// Approximate a signed curve offset, keeping its parameters and checking residuals adaptively.
NurbsCurve curve(
    const NurbsCurve& source,
    double distance,
    const Vector& normal,
    double tolerance
);

/// Approximate a signed surface offset, rejecting ambiguous normals and unresolved residuals.
NurbsSurface surface(const NurbsSurface& source, double distance, double tolerance);

/// BRep sweep path: reject crossed analytic radii; generic fitting retains its sampled contract.
NurbsSurface surface_sweep(const NurbsSurface& source, double distance, double tolerance);

}
