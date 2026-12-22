#pragma once

#include "brep.h"
#include <stdexcept>
#include <vector>

namespace laika_cpp::brep_boolean {

/// Boolean operation of two solids.
enum class Operation {
    Union, // Points in either.
    Intersection, // Points in both.
    Difference, // Points of the first outside the second.
    Xor // Points in one of the two.
};

/// Thrown where a face lies on no known side of the other operand, with what reproduces it.
struct ClassificationError : std::runtime_error {
    BRep shape; // Operand the point was classified against.
    Point query; // Point of the face.
    int source_face; // Face of the operand it lies on.
    bool second_operand; // Whether that is the second operand.
    double tolerance; // Tolerance of the operation.

    /// Record the operand, the point and the face it lies on.
    ClassificationError(
        const BRep& other,
        const Point& point,
        int face,
        bool second,
        double tol
    )
        : std::runtime_error("Native Boolean face classification is unresolved"),
        shape(other),
        query(point),
        source_face(face),
        second_operand(second),
        tolerance(tol) {}
};

/// Return a BRep with two edges joined at each vertex no other edge meets, unless it is kept.
BRep joined_edges(BRep b, double tolerance, const std::vector<bool>& keep = {});

/// Return the boolean of two closed solids through their NURBS forms.
BRep apply(
    const BRep& first,
    const BRep& second,
    Operation operation,
    double tolerance
);

}
