#pragma once

#include "brep.h"
#include <utility>
#include <vector>

namespace laika_cpp::brep_sew {

/// One face on the whole of a NURBS surface (BRepBuilderAPI_MakeFace): its four sides the edges, a side that is one point a pole, two opposite sides that coincide one seam.
BRep face(const NurbsSurface& surface, double tolerance = 1e-7);

/// The same on the part of the surface between two parameters each way: the surface stays whole, the face is trimmed to the part.
BRep face(const NurbsSurface& surface, std::pair<double, double> us, std::pair<double, double> vs, double tolerance = 1e-7);

/// The chosen faces of a BRep as a sheet.
BRep faces(const BRep& brep, const std::vector<int>& chosen);

/// Sheets sewn into one solid (BRepBuilderAPI_Sewing, BRepLib::OrientClosedSolid): vertices within the tolerance become one, and so do edges between the same vertices that coincide; the faces are turned to agree and to look outward. An edge kept under another's parameter takes a new pcurve on the faces it joins: exact on a plane and where the two run alike, true_pcurve elsewhere. Throws where an edge is left open or shared by more than two faces.
BRep solid(const std::vector<BRep>& sheets, double tolerance = 1e-7);

}
