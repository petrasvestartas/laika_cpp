#pragma once

#include "brep.h"
#include <array>
#include <vector>

namespace laika_cpp::bop {

// ═══════════════════════════════════════════════════════════════════════════
// Solid assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Oriented use of an edge by one face of a shell.
struct FaceUse {
    BRepRef face; // Oriented face reference in shell.
    BRepOrientation use = BRepOrientation::Forward; // Wire traversal orientation along edge.
};

/// Pair face uses around an edge that enclose solid material between them.
std::vector<std::array<int, 2>> face_pairs(
    const BRep& brep,
    int edge,
    const std::vector<FaceUse>& uses
);

/// Group oriented faces into closed shells and assemble outer solids with cavities.
void build_solids(
    BRep& result,
    const std::vector<BRepRef>& faces,
    const std::vector<int>& sides = {}
);

/// Extract a standalone single-solid BRep containing only the given oriented faces.
BRep subset(const BRep& brep, const std::vector<BRepRef>& faces);

// ═══════════════════════════════════════════════════════════════════════════
// Winding queries
// ═══════════════════════════════════════════════════════════════════════════

/// Extract unwelded boundary triangles of a BRep for generalized winding queries.
std::vector<std::array<Point, 3>> winding_triangles(const BRep& brep);

/// Compute generalized winding number of a triangle soup around point p.
double winding(const std::vector<std::array<Point, 3>>& triangles, const Point& p);

/// Compute generalized winding number of a mesh around point p.
double winding(const Mesh& mesh, const Point& p);

}
