#pragma once

#include "brep.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "nurbssurface_trimmed.h"
#include "point.h"
#include <map>
#include <string>
#include <vector>

namespace laika_cpp {
namespace file_step {

// ═══════════════════════════════════════════════════════════════════════════
// STEP readers
// ═══════════════════════════════════════════════════════════════════════════

/// Read every CARTESIAN_POINT entity of a STEP file in entity-id order.
std::vector<Point> read_file_step_points(const std::string& filepath);

/// Read every valid B-spline curve entity from a STEP file.
std::vector<NurbsCurve> read_file_step_nurbscurves(const std::string& filepath);

/// Read every valid B-spline surface entity from a STEP file.
std::vector<NurbsSurface> read_file_step_nurbssurfaces(const std::string& filepath);

/// Read B-spline ADVANCED_FACE entities with sampled outer trim loops.
std::vector<NurbsSurfaceTrimmed> read_file_step_nurbssurfaces_trimmed(
    const std::string& filepath
);

/// Provenance entity ids linking imported BRep faces and edges back to STEP entities.
struct StepIds {
    std::vector<int> faces; // STEP face entity id per BRep face.
    std::vector<int> edges; // STEP EDGE_CURVE id per BRep edge, negated when split, 0 if synthetic.
};

/// Read placed solid, shell, and curve-set BReps with optional assembly provenance.
std::vector<BRep> read_file_step_breps(
    const std::string& filepath,
    double tolerance = 1e-7,
    std::vector<StepIds>* ids = nullptr,
    std::vector<BRep>* parts = nullptr,
    std::vector<std::pair<int, Xform>>* instances = nullptr
);

/// Count STEP entity instances by type name, joining complex types with '+'.
std::map<std::string, int> read_file_step_entity_counts(const std::string& filepath);

// ═══════════════════════════════════════════════════════════════════════════
// STEP writers
// ═══════════════════════════════════════════════════════════════════════════

/// Write standalone NURBS curves to a STEP file and return true on success.
bool write_file_step_nurbscurves(
    const std::vector<NurbsCurve>& curves,
    const std::string& filepath
);

/// Write standalone NURBS surfaces to a STEP file and return true on success.
bool write_file_step_nurbssurfaces(
    const std::vector<NurbsSurface>& surfaces,
    const std::string& filepath
);

/// Write trimmed NURBS surfaces as an open shell STEP surface model.
bool write_file_step_nurbssurfaces_trimmed(
    const std::vector<NurbsSurfaceTrimmed>& trimmed,
    const std::string& filepath
);

/// Write a single BRep solid or shell model to an AP214 STEP file.
bool write_file_step_brep(const BRep& brep, const std::string& filepath);

/// Write multiple colored BReps side by side into one AP214 STEP file.
bool write_file_step_breps(
    const std::vector<const BRep*>& breps,
    const std::string& name,
    const std::string& filepath
);

/// Write unique BRep parts and placed occurrences as an AP214 STEP assembly.
bool write_file_step_assembly(
    const std::vector<BRep>& parts,
    const std::vector<std::pair<int, Xform>>& instances,
    const std::string& name,
    const std::string& filepath
);

}
}
