#pragma once

#include "curve_intersection.h"
#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace laika_cpp::curve_self_intersection {

/// Limits of the search.
struct Options {
    std::size_t max_cells = 200000; // Most parameter pairs to examine.
    int max_depth = 96; // Most subdivisions of one pair.
};

/// All self contacts of a curve.
struct Result {
    std::vector<curve_intersection::Hit> points; // Isolated contacts, the smaller parameter first.
    std::vector<curve_intersection::Hit> endpoints; // Contacts of the two ends of the domain.
    std::vector<curve_intersection::Overlap> overlaps; // Ranges the curve runs over twice.
    bool complete = true; // Every contact was found.
    std::string failure; // Why the result is incomplete.
    std::size_t cells = 0; // Parameter pairs examined.
    bool has_failure_pair = false; // failure_pair and failure_depth are set.
    std::array<double, 4> failure_pair{}; // Two parameter ranges left unresolved: a0, a1, b0, b1.
    int failure_depth = -1; // Subdivisions of the unresolved pair.
};

/// Find parameter-distinct self contacts, reporting closure endpoints and unresolved regions.
Result intersect(const NurbsCurve& curve, double tolerance = 1e-7, const Options& options = {});

}
