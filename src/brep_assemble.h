#pragma once

#include "brep.h"
#include "brep_classify.h"
#include "curve_surface_intersection.h"
#include <stdexcept>
#include <string>
#include <vector>

namespace laika_cpp::split {
struct EdgePiece;
} // namespace laika_cpp::split

namespace laika_cpp::brep_assemble {

// ═══════════════════════════════════════════════════════════════════════════
// Types
// ═══════════════════════════════════════════════════════════════════════════

/// Input face selection with orientation flag, split-edge provenance, and operand tag.
struct FaceUse {
    const BRep* brep = nullptr; // Owning source BRep model.
    int face = -1; // Selected face index inside brep.
    bool reversed = false; // True when material orientation flips the source face.
    const std::vector<split::EdgePiece>* pieces = nullptr; // Optional split-edge lineage table.
    int operand = -1; // Boolean operand identifier for diagnostics and provenance.
};

/// Exception retaining exact 3D curve, UV pcurve, and surface on same-parameter failure.
struct ParameterError : std::runtime_error {
    NurbsCurve curve; // Failing 3D world edge curve.
    NurbsCurve pcurve; // Failing 2D parameter-space trim curve.
    NurbsSurface surface; // Supporting NURBS surface.
    double tolerance; // Requested or grown edge-pcurve agreement tolerance.
    curve_surface_intersection::ParameterMatch match; // Same-parameter match status.

    /// Construct a parameter correspondence error with full geometric witnesses.
    ParameterError(
        const std::string& reason,
        const NurbsCurve& world,
        const NurbsCurve& uv,
        const NurbsSurface& support,
        double distance,
        curve_surface_intersection::ParameterMatch status
    );
};

/// Edge mapping record linking an input edge piece to its canonical assembled output edge.
struct TopologyImage {
    int input = -1; // Input FaceUse index owning the source BRep.
    int local_edge = -1; // Edge index inside the source BRep.
    int original_edge = -1; // Pre-split operand edge index, or -1 for section cuts.
    int section = -1; // Surface-surface intersection section index, or -1.
    int output_edge = -1; // Canonical edge index in the assembled BRep.
    double first = 0.0; // Start parameter of this piece on the source edge curve.
    double last = 0.0; // End parameter of this piece on the source edge curve.
    bool reversed = false; // True when canonical output edge runs opposite to source piece.
};

/// Diagnostic record for one exterior ray-shooting shell-orientation probe.
struct OrientationAttempt {
    int shell = -1; // Tested shell index.
    int face = -1; // Probed face index inside shell.
    int axis = -1; // Candidate ray direction index in [0, 2].
    int side = 0; // Ray direction sign (-1 or +1).
    Point uv; // Interior UV sample point on face.
    Point origin; // Exterior ray origin outside shell bounding box.
    Point target; // 3D surface point at uv targeted by the ray.
    brep_classify::RayResult ray; // Full ray-solid intersection result.
    int crossing = 0; // Certified first crossing sign, or 0 when rejected.
    std::string reason; // Acceptance or rejection reason tag.
};

/// Diagnostic record for one point-in-shell containment probe during shell nesting.
struct ContainmentAttempt {
    int shell = -1; // Candidate inner shell index.
    int reference_shell = -1; // Candidate enclosing shell index.
    int face = -1; // Sampled face index on shell.
    Point uv; // Interior UV sample on face.
    Point point; // Lifted 3D world point classified against reference_shell.
    brep_classify::State state = brep_classify::State::Unknown; // Resulting point state.
};

/// Exception preserving partial BRep topology, ancestry images, and probe history on failure.
struct TopologyError : std::runtime_error {
    BRep partial; // Partially assembled BRep at failure time.
    std::vector<BRepOrientation> face_orientations; // Assembled face orientation vector.
    std::vector<TopologyImage> images; // Source-to-canonical edge mapping records.
    std::string stage; // Assembly pipeline stage name where failure occurred.
    std::vector<OrientationAttempt> orientation_attempts; // Recorded shell ray probes.
    std::vector<ContainmentAttempt> containment_attempts; // Recorded containment probes.

    /// Construct a topology assembly error with message reason.
    explicit TopologyError(const std::string& reason)
        : std::runtime_error(reason) {
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Sew selected faces into nested closed solids while synchronizing coincident edge partitions.
BRep assemble(const std::vector<FaceUse>& faces, double tolerance = 1e-7);

} // namespace laika_cpp::brep_assemble
