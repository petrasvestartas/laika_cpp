#pragma once

#include "brep.h"
#include <array>
#include <memory>
#include <vector>

namespace laika_cpp::bop_ff {

struct FaceCache;
std::shared_ptr<FaceCache> make_cache(const BRep& a, const BRep& b);

/// IntTools_Curve: a section curve and its pcurves on both faces over one parameter range, a pcurve in the true parameters of its surface; tolerance bounds its distance to both surfaces. Two analytic surfaces with a closed-form section give the line or conic it is and pcurves as the closed form has them.
struct Curve {
    laika_cpp::Curve curve;
    Curve2d pcurve_a;
    Curve2d pcurve_b;
    double tolerance = 0.0;
    bool closed = false;
    std::array<bool, 2> bound{}; // its start, its end: a vertex of the section whatever else meets there (the origin of an ellipse two cylinders share)
    double tangential = 0.0; // how far along the faces the section of two planes at a shallow angle may lie (IntTools_Curve::TangentialTolerance), 0 elsewhere
};

/// IntTools_PntOn2Faces: an isolated tangent point, its (u, v, 0) on both faces and the gap between the surfaces there.
struct Point {
    laika_cpp::Point point;
    laika_cpp::Point uv_a;
    laika_cpp::Point uv_b;
    double tolerance = 0.0;
};

/// IntTools_FaceFace: same_domain (TangentFaces) leaves curves and points empty; certified where the curves are exact by construction (two planes).
struct Result {
    bool same_domain = false;
    bool alike = false; // freeform faces that run along each other and may cross in ripples: no section of them is drawn
    bool unwalked = false; // a point where the surfaces meet lies on no section: they touch there, or cross along a section neither a closed form nor the walk drew
    bool certified = false;
    std::vector<Curve> curves;
    std::vector<Point> points;
};

/// IntTools_FaceFace::Perform: sections of the two supporting surfaces over the boxes of the faces' pcurves, within the face tolerances plus fuzzy: coincident faces are same_domain, tangent ones give points or curves, every curve carries the tolerance that bounds its distance to both surfaces. `through` are points a section is known to pass (where an edge of one face crosses the other): the walk starts from each as well, and a section through one is kept however short. Never throws.
Result intersect(const BRep& a, int face_a, const BRep& b, int face_b, double fuzzy, const std::vector<laika_cpp::Point>& through = {}, FaceCache* cache = nullptr);

}
