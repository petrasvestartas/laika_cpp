#pragma once

#include "brep.h"
#include <array>
#include <vector>

namespace laika_cpp::bop {

/// One use of an edge by a face of a shell
struct FaceUse {
    BRepRef face; // The face, oriented in the shell.
    BRepOrientation use = BRepOrientation::Forward; // How its wire runs along the edge.
};

/// BOPTools_AlgoTools::GetFaceOff: the uses around an edge in pairs that have the material between them, two uses being one
std::vector<std::array<int, 2>> face_pairs(const BRep& brep, int edge, const std::vector<FaceUse>& uses);

/// BOPAlgo_BuilderSolid with BOPAlgo_ShellSplitter: oriented faces of a result grouped by shared edges into shells, split at an edge of more than two faces by the cut each bounds (sides, of a symmetric difference) and the angle between them, each hole shell put into the solid around it
void build_solids(BRep& result, const std::vector<BRepRef>& faces, const std::vector<int>& sides = {});

/// A copy holding only the given oriented faces as one closed shell of one solid
BRep subset(const BRep& brep, const std::vector<BRepRef>& faces);

/// Unwelded boundary triangles of a solid or shell for generalized winding queries
std::vector<std::array<Point, 3>> winding_triangles(const BRep& brep);

/// The generalized winding number of a closed triangulated boundary around a point
double winding(const std::vector<std::array<Point, 3>>& triangles, const Point& p);
double winding(const Mesh& mesh, const Point& p);

}
