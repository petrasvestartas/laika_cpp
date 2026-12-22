#pragma once

#include "brep.h"
#include <functional>
#include <vector>

namespace laika_cpp::brep_sweep {

/// Return a solid split where its normals are square to a velocity, with the faces that lead it.
BRep split_along_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<int>& leading,
    double tolerance = 1e-7,
    bool* sinks = nullptr
);

/// Return whether some face leads a motion in part along a contact that lies in no plane.
bool curved_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity);

/// Return the room a solid passes through as one shell, never uniting along a contact.
BRep through_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<BRep(const BRep&, double)>& sweep,
    double extent,
    double tolerance = 1e-7,
    int spans = 1
);

/// Return the room `screw` makes within a distance of the axis.
BRep screw_within(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double reach,
    double tolerance = 1e-7
);

/// Return the room `turn` makes between two distances from the axis.
BRep turn_within(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    double least,
    double most,
    double tolerance = 1e-7
);

/// Return the room `slide` makes between two planes across its way.
BRep slide_within(
    const BRep& solid,
    const Vector& direction,
    const Point& origin,
    const Vector& normal,
    double from,
    double to,
    double tolerance = 1e-7
);

}
