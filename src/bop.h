#pragma once

#include "brep.h"
#include <string>
#include <vector>

namespace laika_cpp::bop {

/// Boolean operation on two solids a and b.
enum class Operation {
    Intersection, // In a and in b.
    Union, // In a or in b.
    Difference, // In a but not in b.
    ReverseDifference, // In b but not in a.
    Xor, // In one of the two only.
};

/// What a boolean noticed without refusing; a caller that passes none learns none of it.
struct Report {
    std::vector<std::string> log; // Interferences not computed and faces not split or classified.
    bool solid = false; // Whether the result is a valid closed solid.
    std::string failure; // Why the result is not to be trusted, or empty.
    int checked = 0; // Pieces looked at for lying on both sides of the other operand.
    std::vector<std::string> attempts; // Further attempts an accepted result came from, in order.
    int recalled = 0; // Points whose side an earlier reading of the same operands had told.
};

/// Return the boolean of two solids, with every failed check recorded in the report.
BRep apply(
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy = 0.0,
    Report* report = nullptr
);

/// Grow each vertex over the place where the pcurves of two of its edges cross on a face.
void cover_crossings(BRep& brep);

/// Move straight section ends farther than tolerance from their vertex to its foot on the line.
void settle_ends(BRep& brep, const std::vector<int>& sections, double tolerance);

}
