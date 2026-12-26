#pragma once

#include "brep_offset_join.h"
#include "brep_section.h"
#include "split.h"
#include <stdexcept>
#include <string>

namespace laika_cpp::brep_offset {

/// An inward join that failed, with the exact inputs of the stage it failed in.
struct InwardError : std::runtime_error {
    std::string stage; // Stage that failed.
    int source_edge = -1; // Original edge at work.
    int source_vertex = -1; // Original vertex at work.
    int source_face = -1; // Original face at work.
    std::vector<int> source_faces; // Original face of each displaced surface.
    std::vector<int> section_edges; // Edge of each section found.
    std::vector<NurbsSurface> surfaces; // Displaced surfaces.
    std::vector<NurbsCurve> curves; // Sections in space.
    std::vector<NurbsCurve> first_pcurves; // Sections in parameters of their first face.
    std::vector<NurbsCurve> second_pcurves; // Sections in parameters of their second face.
    BRep first_support; // First face of a failed section.
    BRep second_support; // Second face of a failed section.
    brep_section::FaceResult section_result; // Result of a failed section.
    int support_index = -1; // Displaced face of a failed arrangement.
    double arrangement_tolerance = 0; // Tolerance of that arrangement.
    BRep arrangement_support; // The displaced face itself.
    std::vector<split::FaceCut> arrangement_cuts; // Its cuts.
    std::vector<split::FaceSplit> assembly_parts; // Split faces of a failed assembly.
    std::vector<int> assembly_faces; // Face kept of each.
    BRep partition; // Split face of a failed selection.
    std::vector<int> candidate_faces; // Its regions.
    std::vector<split::EdgePiece> pieces; // Its edges.

    /// Hold the reason of the failure.
    explicit InwardError(const std::string& message) : std::runtime_error(message) {}
};

/// An inward shell with the original face of each of its faces.
struct InwardResult {
    BRep brep; // Joined shell.
    std::vector<int> source_faces; // Original face of each face, -1 for a tube.
};

/// Join displaced faces inward around faces that stay in place.
InwardResult inward_with_ancestry(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance,
    const std::vector<int>& stationary_faces
);

/// Join faces displaced inward where three meet at every vertex and concave edges are isolated.
BRep inward(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance
);

}
