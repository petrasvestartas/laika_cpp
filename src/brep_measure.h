#pragma once

#include "brep.h"
#include <array>
#include <optional>
#include <vector>

namespace laika_cpp::brep_measure {

/// Integrate signed trimmed NURBS volume without tessellation; tolerance is relative. Where faces stand off their edges, ruled surfaces
/// from their trims to the edges and vertices close it, so that a loose solid is the sum of its parts too.
double volume(const BRep& brep, double tolerance = 1e-7);

struct Volume {
    double value;
    double closure_error;
};

/// volume() and how far it can move where the faces do not close: (|A| + a) R / 3 for their net vector area A, the area a of the
/// ribbons between the lifts of each edge's pcurves, and R the largest distance of a control point from their mean. The ribbons of the
/// edges in `given` are none of it, nor what they leave of the net area, whichever way the faces beside them are turned.
Volume volume_closure(const BRep& brep, double tolerance = 1e-7, const std::vector<bool>& given = {});

/// The closure error of volume_closure, to the bit, without the volume: it throws where the faces cannot be followed around their loops, not where only the volume cannot be summed.
double closure(const BRep& brep, const std::vector<bool>& given = {});

/// Signed volume and closure error of one solid without re-running brep_check.
Volume solid_volume_closure(const BRep& brep, int solid_index, double tolerance = 1e-3);

/// The value of solid_volume_closure alone, to the bit, without the ribbons that only its closure error takes. Given `rough`, the first,
/// coarse pass is the answer where it stands ten of its tolerances from zero, within a tenth of the volume, and `rough` tells so.
double solid_volume(const BRep& brep, int solid_index, double tolerance = 1e-3, bool* rough = nullptr);

/// The area each vertex covers: that of the polygon the curves of its edges end in, around it. A face swallowed by a vertex leaves its own there, which volume() closes and volume_closure() may lose among loose edges.
std::vector<double> vertex_gaps(const BRep& brep);

/// The shape with each closed solid that encloses a negative volume, as a mirror leaves one, turned over; none where there is no such solid. volume takes the fast volume of the shape as it came.
std::optional<BRep> outward(const BRep& brep, double* volume = nullptr);

/// Per face, to find where a solid's measure goes wrong: the area of its tessellation and its signed share of volume(), which add up to the volume.
std::vector<std::array<double, 2>> faces(const BRep& brep, double tolerance = 1e-7);

}
