#pragma once

#include "brep.h"
#include <string>
#include <vector>

namespace laika_cpp::bop {

enum class Operation { Intersection, Union, Difference, ReverseDifference, Xor };

/// What the boolean noticed but did not refuse for: interferences it could not compute, faces it could not split or classify, whether the result passed BRep::is_solid, and in failure why the result is not to be trusted (empty when nothing says so)
struct Report {
    std::vector<std::string> log;
    bool solid = false;
    std::string failure;
};

/// BOPAlgo_BOP on two solids: interferences within the operands' own tolerances plus fuzzy, tolerances grown where the data needs it; a check that fails is recorded in the report, never a refusal
BRep apply(const BRep& a, const BRep& b, Operation operation, double fuzzy = 0.0, Report* report = nullptr);

/// BOPTools_AlgoTools::CorrectWires: a vertex covers where the pcurves of two of its edges cross on a face, no farther off than 0.3 of the shorter edge
void cover_crossings(BRep& brep);

/// The projection of PutPaveOnCurve, done again for straight section edges between plane faces whose vertex moved when it was merged: an end farther from its vertex than the tolerance, the operands' own, goes to the foot of the vertex on the line, on the edge and all its pcurves alike
void settle_ends(BRep& brep, const std::vector<int>& sections, double tolerance);

}
