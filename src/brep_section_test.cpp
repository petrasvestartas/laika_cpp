#include "brep_section.h"
#include "brep_interference_internal.h"
#include "closest.h"
#include "nurbs_bounds.h"
#include <numeric>
#include "intersection.h"
#include "brep_classify.h"
#include "nurbs_coincidence.h"
#include "curve_surface_intersection.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

/// The first when the condition holds, else the second.
static const BRep& pick(bool condition, const BRep& first, const BRep& second) {
    if (condition)
        return first;

    return second;
}

/// The first when the condition holds, else the second.
static const NurbsSurface& pick(
    bool condition,
    const NurbsSurface& first,
    const NurbsSurface& second
) {
    if (condition)
        return first;

    return second;
}

/// The end of a curve a section names first or second.
static Point section_end(const NurbsCurve& curve, int end) {
    if (end)
        return curve.point_at_end();

    return curve.point_at_start();
}

MINI_TEST("BRep Native Section", "Curve Through Trimmed Bore") {
    const BRep bore = BRep::create_block_with_hole(
        4,
        4,
        2,
        1
    );
    const NurbsCurve axis = NurbsCurve::create(false, 1, {{0, 0, -3}, {0, 0, 3}});
    const brep_section::CurveResult hole = brep_section::curve(axis, bore, 1e-7);

    if (!hole.complete)
        throw std::runtime_error(hole.failure);

    MINI_CHECK(hole.points.empty());
    MINI_CHECK(hole.overlaps.empty());

    const NurbsCurve crossing = NurbsCurve::create(false, 1, {{-3, 0.2, 0}, {3, 0.2, 0}});
    const brep_section::CurveResult wall = brep_section::curve(crossing, bore, 1e-7);

    if (!wall.complete)
        throw std::runtime_error(wall.failure);

    MINI_CHECK(wall.points.size() == 4);
    MINI_CHECK(wall.overlaps.empty());

    for (const brep_section::CurveHit& hit : wall.points) {
        const NurbsSurface& surface = bore.m_surfaces[bore.m_faces[hit.face].surface_index].nurbs();

        MINI_CHECK(hit.point.distance(crossing.point_at(hit.t)) < 1e-7);
        MINI_CHECK(hit.point.distance(surface.point_at(hit.u, hit.v)) < 1e-7);
    }
}

MINI_TEST("BRep Native Section", "Coplanar Curve Across Hole") {
    const BRep bore = BRep::create_block_with_hole(
        4,
        4,
        2,
        1
    );
    const NurbsCurve crossing = NurbsCurve::create(false, 1, {{-3, 0, 1}, {3, 0, 1}});
    const brep_section::CurveResult result = brep_section::curve(crossing, bore, 1e-7);

    if (!result.complete)
        throw std::runtime_error(result.failure);

    double length = 0.0;

    for (const brep_section::CurveSpan& span : result.overlaps) {
        const Point a = crossing.point_at(span.first);
        const Point b = crossing.point_at(span.last);
        length += a.distance(b);

        MINI_CHECK(std::abs((a[0] + b[0]) * 0.5) >= 1.0);
        MINI_CHECK(span.pcurve.domain_start() == span.first);
        MINI_CHECK(span.pcurve.domain_end() == span.last);
    }

    MINI_CHECK(result.overlaps.size() == 2);
    MINI_CHECK(std::abs(length - 2.0) < 1e-6);
}

MINI_TEST("BRep Native Section", "Transverse Boxes Paired Pcurves") {
    const BRep first = BRep::create_box(2, 2, 2);
    const BRep second = first.transformed(Xform::translation(0.5, 0.7, 0.9));
    const brep_section::FaceResult result = brep_section::faces(first, second, 1e-7);

    if (!result.complete)
        throw std::runtime_error(result.failure);

    MINI_CHECK(result.curves.size() == 6);

    for (const brep_section::FaceCurve& section : result.curves)
        for (int i = 0; i <= 8; ++i) {
            const double t = section.world.domain_start() +
                (section.world.domain_end() - section.world.domain_start()) * i / 8.0;
            const Point p = section.world.point_at(t);
            const Point ua = section.first_pcurve.point_at(t);
            const Point ub = section.second_pcurve.point_at(t);
            const NurbsSurface& a =
                first.m_surfaces[first.m_faces[section.first_face].surface_index].nurbs();
            const NurbsSurface& b =
                second.m_surfaces[second.m_faces[section.second_face].surface_index].nurbs();
            MINI_CHECK(p.distance(a.point_at(ua[0], ua[1])) < 1e-7);
            MINI_CHECK(p.distance(b.point_at(ub[0], ub[1])) < 1e-7);
            MINI_CHECK(
                brep_classify::face_uv(
                    first,
                    section.first_face,
                    ua,
                    1e-7
                ) != brep_classify::State::Outside
            );
            MINI_CHECK(
                brep_classify::face_uv(
                    second,
                    section.second_face,
                    ub,
                    1e-7
                ) != brep_classify::State::Outside
            );
        }
}

MINI_TEST("BRep Native Section", "Coincident Support Is Explicit") {
    const BRep sphere = BRep::create_sphere(1.0).as_nurbs();
    const brep_section::FaceResult result = brep_section::faces(sphere, sphere, 1e-7);

    MINI_CHECK(result.complete);
    MINI_CHECK(result.curves.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(result.overlaps[0].first_face == 0);
    MINI_CHECK(result.overlaps[0].second_face == 0);

    BRep remapped = sphere;

    MINI_CHECK(edit(remapped.m_surfaces[0])->set_domain(0, 10.0, 14.0));

    for (Curve2d& pcurve_ : remapped.m_curves_2d) {
        NurbsCurve pcurve = pcurve_.nurbs();

        for (int i = 0; i < pcurve.cv_count(); ++i)
            pcurve.cv(i)[0] += 10.0 * pcurve.weight(i);

        pcurve_ = pcurve;
    }

    MINI_CHECK(remapped.is_solid());

    nurbs_coincidence::ParameterMap forward;
    nurbs_coincidence::ParameterMap inverse;

    MINI_CHECK(
        nurbs_coincidence::parameter_mapping(
            sphere.m_surfaces[0].nurbs(),
            remapped.m_surfaces[0].nurbs(),
            1e-7,
            forward
        )
    );
    MINI_CHECK(
        nurbs_coincidence::parameter_mapping(
            remapped.m_surfaces[0].nurbs(),
            sphere.m_surfaces[0].nurbs(),
            1e-7,
            inverse
        )
    );
    MINI_CHECK(forward.axis[0] == 0);
    MINI_CHECK(forward.axis[1] == 1);
    MINI_CHECK(forward.scale[0] == 1);
    MINI_CHECK(forward.scale[1] == 1);
    MINI_CHECK(forward.offset[0] == 10);
    MINI_CHECK(forward.offset[1] == 0);
    MINI_CHECK(inverse.axis[0] == 0);
    MINI_CHECK(inverse.axis[1] == 1);
    MINI_CHECK(inverse.scale[0] == 1);
    MINI_CHECK(inverse.scale[1] == 1);
    MINI_CHECK(inverse.offset[0] == -10);
    MINI_CHECK(inverse.offset[1] == 0);

    for (const BRepEdge& edge : remapped.m_edges)
        if (!edge.degenerated)
            for (const BRepCurveOnSurface& relation : edge.pcurves)
                for (int index : {relation.curve_2d_index, relation.curve_2d_index_2})
                    if (index >= 0)
                        MINI_CHECK(
                            curve_surface_intersection::same_parameter(
                                remapped.m_curves_3d[edge.curve_3d_index].nurbs(),
                                remapped.m_curves_2d[index].nurbs(),
                                remapped.m_surfaces[relation.surface_index].nurbs(),
                                1e-7
                            ) == curve_surface_intersection::ParameterMatch::Matched
                        );

    const brep_section::FaceResult mapped = brep_section::faces(sphere, remapped, 1e-7);

    MINI_CHECK(mapped.complete);
    MINI_CHECK(mapped.failure.empty());
    MINI_CHECK(mapped.curves.empty());
    MINI_CHECK(mapped.overlaps.size() == 1);
    MINI_CHECK(mapped.overlaps[0].first_face == 0);
    MINI_CHECK(mapped.overlaps[0].second_face == 0);
}

/// An expected end of the section of a fixture.
static Point endpoint(const nlohmann::json& fixture, int index) {
    const nlohmann::json& p = fixture.at("expected_endpoints").at(index);

    return Point(p.at(0).get<double>(), p.at(1).get<double>(), p.at(2).get<double>());
}

MINI_TEST("BRep Native Section", "Consecutive Retained Endpoint Intervals") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_section_retained_endpoint_runs.json");

    MINI_CHECK(input.good());

    const nlohmann::json fixture = nlohmann::json::parse(input);
    const BRep first = BRep::jsonload(fixture.at("first_support"));
    const BRep second = BRep::jsonload(fixture.at("second_support"));
    const double tolerance = fixture.at("tolerance").get<double>();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, second, first);
        const BRep& b = pick(swap, first, second);
        const brep_section::FaceResult result = brep_section::faces(a, b, tolerance);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        MINI_CHECK(result.curves.size() == 1);
        MINI_CHECK(result.overlaps.empty());

        const brep_section::FaceCurve& section = result.curves[0];
        const Point start = section.world.point_at_start();
        const Point end = section.world.point_at_end();

        MINI_CHECK(
            std::min(
                start.distance(endpoint(fixture, 0)) + end.distance(endpoint(fixture, 1)),
                start.distance(endpoint(fixture, 1)) + end.distance(endpoint(fixture, 0))
            ) < tolerance * 2
        );
        MINI_CHECK(section.world.domain() == section.first_pcurve.domain());
        MINI_CHECK(section.world.domain() == section.second_pcurve.domain());
        MINI_CHECK(
            curve_surface_intersection::same_parameter(
                section.world,
                section.first_pcurve,
                a.m_surfaces[a.m_faces[section.first_face].surface_index].nurbs(),
                tolerance
            ) == curve_surface_intersection::ParameterMatch::Matched
        );
        MINI_CHECK(
            curve_surface_intersection::same_parameter(
                section.world,
                section.second_pcurve,
                b.m_surfaces[b.m_faces[section.second_face].surface_index].nurbs(),
                tolerance
            ) == curve_surface_intersection::ParameterMatch::Matched
        );
    }
}

MINI_TEST("BRep Native Section", "Rejected Hole Separates Retained Runs") {
    const NurbsCurve outer = NurbsCurve::create(
        false,
        1,
        {{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {0, 4, 0}, {0, 0, 0}}
    );
    const NurbsCurve inner = NurbsCurve::create(
        false,
        1,
        {{1, 1, 0}, {3, 1, 0}, {3, 3, 0}, {1, 3, 0}, {1, 1, 0}}
    );
    const BRep first = BRep::from_nurbscurves({outer}, {{inner}});
    const BRep second = BRep::from_nurbscurves({NurbsCurve::create(
        false,
        1,
        {{-1, 2, -1}, {5, 2, -1}, {5, 2, 1}, {-1, 2, 1}, {-1, 2, -1}}
    )});
    const double tolerance = 1e-7;

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, second, first);
        const BRep& b = pick(swap, first, second);
        const brep_section::FaceResult result = brep_section::faces(a, b, tolerance);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        MINI_CHECK(result.curves.size() == 2);
        MINI_CHECK(result.overlaps.empty());

        double length = 0;

        for (const brep_section::FaceCurve& section : result.curves) {
            const Point start = section.world.point_at_start();
            const Point end = section.world.point_at_end();
            length += start.distance(end);

            MINI_CHECK(
                std::max(start[0], end[0]) <= 1 + tolerance ||
                    std::min(start[0], end[0]) >= 3 - tolerance
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.first_pcurve,
                    a.m_surfaces[a.m_faces[section.first_face].surface_index].nurbs(),
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.second_pcurve,
                    b.m_surfaces[b.m_faces[section.second_face].surface_index].nurbs(),
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
        }

        MINI_CHECK(std::abs(length - 2) < tolerance);
    }
}

/// The chart of the source survives in the result.
MINI_TEST("BRep Native Section", "Exact Local Trim Chart Preserves Physical Crossing") {
    const NurbsCurve horizontal = NurbsCurve::create(
        false,
        1,
        {{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}, {-1, -1, 0}}
    );
    const NurbsCurve vertical = NurbsCurve::create(
        false,
        1,
        {{-2, 0, -1}, {2, 0, -1}, {2, 0, 1}, {-2, 0, 1}, {-2, 0, -1}}
    );
    BRep first = BRep::from_nurbscurves({horizontal});
    BRep second = BRep::from_nurbscurves({vertical});
    const double shift[2] = {0x1p20, -0x1p19};

    for (BRep* shape : {&first, &second}) {
        for (Surface& surface_ : shape->m_surfaces) {
            NurbsSurface surface = surface_.nurbs();

            for (int d = 0; d < 2; ++d) {
                const std::pair<double, double> domain = surface.domain(d);

                MINI_CHECK(
                    surface.set_domain(d, domain.first + shift[d], domain.second + shift[d])
                );
            }

            surface_ = surface;
        }

        for (Curve2d& pc_ : shape->m_curves_2d) {
            NurbsCurve pc = pc_.nurbs();

            MINI_CHECK(pc.to_rational());

            for (int i = 0; i < pc.cv_count(); ++i) {
                const Point point = pc.get_cv(i);

                MINI_CHECK(pc.set_cv_4d(
                    i,
                    2 * (point[0] + shift[0]),
                    2 * (point[1] + shift[1]),
                    0,
                    2
                ));
            }

            pc_ = pc;
        }

        MINI_CHECK(shape->is_valid());
    }

    const nlohmann::ordered_json first_before = first.jsondump();
    const nlohmann::ordered_json second_before = second.jsondump();
    const double tolerance = 1e-7;

    for (bool swapped : {false, true}) {
        const BRep& a = pick(swapped, second, first);
        const BRep& b = pick(swapped, first, second);
        const brep_section::FaceResult result = brep_section::faces(a, b, tolerance);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        MINI_CHECK(result.curves.size() == 1);
        MINI_CHECK(result.overlaps.empty());

        for (const brep_section::FaceCurve& section : result.curves) {
            const Point start = section.world.point_at_start();
            const Point end = section.world.point_at_end();
            const Point low(-1, 0, 0);
            const Point high(1, 0, 0);

            MINI_CHECK(
                std::min(
                    start.distance(low) + end.distance(high),
                    start.distance(high) + end.distance(low)
                ) <= 2 * tolerance
            );
            MINI_CHECK(section.world.domain() == section.first_pcurve.domain());
            MINI_CHECK(section.world.domain() == section.second_pcurve.domain());
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.first_pcurve,
                    a.m_surfaces[a.m_faces[section.first_face].surface_index].nurbs(),
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.second_pcurve,
                    b.m_surfaces[b.m_faces[section.second_face].surface_index].nurbs(),
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );

            for (int i = 0; i <= 8; ++i) {
                const double t = section.world.domain_start() +
                    (section.world.domain_end() - section.world.domain_start()) * i / 8;
                const Point world = section.world.point_at(t);
                const Point ua = section.first_pcurve.point_at(t);
                const Point ub = section.second_pcurve.point_at(t);

                MINI_CHECK(ua[0] > shift[0] - 16);
                MINI_CHECK(ub[0] > shift[0] - 16);
                MINI_CHECK(
                    world.distance(a.m_surfaces[a.m_faces[section.first_face].surface_index]
                    .nurbs()
                    .point_at(ua[0], ua[1])) <= tolerance
                );
                MINI_CHECK(
                    world.distance(b.m_surfaces[b.m_faces[section.second_face].surface_index]
                    .nurbs()
                    .point_at(ub[0], ub[1])) <= tolerance
                );
            }
        }
    }

    MINI_CHECK(first.jsondump() == first_before);
    MINI_CHECK(second.jsondump() == second_before);
}

/// Two boxes that share the corner (1, 1, 1) alone touch at a vertex.
MINI_TEST("BRep Native Section", "Public Corner Contact Preserves Isolated Point") {
    const double tolerance = 1e-7;
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = a.transformed(Xform::translation(2, 2, 2));
    const nlohmann::ordered_json before_a = a.jsondump();
    const nlohmann::ordered_json before_b = b.jsondump();

    for (bool swap : {false, true}) {
        SectionResult result;

        if (swap)
            result = Intersection::brep_brep(b, a, tolerance);
        else
            result = Intersection::brep_brep(a, b, tolerance);

        MINI_CHECK(result.curves.empty());
        MINI_CHECK(result.points.size() == 1);

        if (result.points.size() == 1)
            MINI_CHECK(result.points[0].distance({1, 1, 1}) <= tolerance);
    }

    const BRep separated = a.transformed(Xform::translation(2.001, 2, 2));
    const SectionResult empty = Intersection::brep_brep(a, separated, tolerance);

    MINI_CHECK(empty.points.empty());
    MINI_CHECK(empty.curves.empty());
    MINI_CHECK(a.jsondump() == before_a);
    MINI_CHECK(b.jsondump() == before_b);
}

/// Fixing the ends alone keeps a wrong parameter law; both halves of the circle are covered.
MINI_TEST("BRep Native Section", "Preserved Analytic Pullback Raw Parameters And Wrap") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(
        root / "tests/fixtures/native_analytic_sphere_pullback_raw_parameters.json"
    );

    MINI_CHECK(input.good());

    const nlohmann::ordered_json fixture = nlohmann::ordered_json::parse(input);
    const nlohmann::ordered_json& records = fixture.at("records");

    MINI_CHECK(records.size() == 2);

    const NurbsSurface first = NurbsSurface::jsonload(records[0].at("first_support"));
    const NurbsSurface second = NurbsSurface::jsonload(records[0].at("second_support"));
    const nlohmann::ordered_json before_a = first.jsondump();
    const nlohmann::ordered_json before_b = second.jsondump();
    const double tolerance = 1e-7;

    for (const nlohmann::ordered_json& record : records) {
        const NurbsCurve world = NurbsCurve::jsonload(record.at("world"));
        NurbsCurve incorrect = NurbsCurve::jsonload(record.at("first_pcurve"));

        MINI_CHECK(incorrect.set_domain(world.domain_start(), world.domain_end()));
        MINI_CHECK(
            curve_surface_intersection::same_parameter(
                world,
                incorrect,
                first,
                tolerance
            ) != curve_surface_intersection::ParameterMatch::Matched
        );
    }

    for (bool swap : {false, true}) {
        const NurbsSurface& a = pick(swap, second, first);
        const NurbsSurface& b = pick(swap, first, second);
        const std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> triples =
            Intersection::surface_surface(a, b, tolerance);
        MINI_CHECK(triples.size() == 2);

        bool ordinary = false;
        bool wrapped = false;
        int positive_half = 0;
        int negative_half = 0;
        const double radius = std::sqrt(.75);
        const Point upper(.5, 0, radius);
        const Point lower(.5, 0, -radius);

        for (const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple : triples) {
            const NurbsCurve& world = std::get<0>(triple);
            const NurbsCurve& pa = std::get<1>(triple);
            const NurbsCurve& pb = std::get<2>(triple);

            MINI_CHECK(world.domain() == pa.domain());
            MINI_CHECK(world.domain() == pb.domain());
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    world,
                    pa,
                    a,
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    world,
                    pb,
                    b,
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched
            );

            const Point start = world.point_at_start();
            const Point end = world.point_at_end();

            MINI_CHECK(
                std::min(
                    std::max(start.distance(upper), end.distance(lower)),
                    std::max(start.distance(lower), end.distance(upper))
                ) <= tolerance
            );

            const Point middle = world.point_at(world.domain_middle());

            MINI_CHECK(std::abs(middle[0] - .5) <= tolerance);
            MINI_CHECK(std::abs(middle[2]) <= tolerance);
            MINI_CHECK(std::abs(std::abs(middle[1]) - radius) <= tolerance);

            if (middle[1] > 0)
                ++positive_half;
            else
                ++negative_half;

            ordinary = ordinary || world.domain() == std::pair<double, double>(.25, .75);
            wrapped = wrapped || world.domain() == std::pair<double, double>(.75, 1.25);
        }

        MINI_CHECK(positive_half == 1);
        MINI_CHECK(negative_half == 1);

        if (!swap) {
            MINI_CHECK(ordinary);
            MINI_CHECK(wrapped);
        }
    }

    MINI_CHECK(first.jsondump() == before_a);
    MINI_CHECK(second.jsondump() == before_b);
}

namespace {
BRep inventory_uv_rectangle(
    const NurbsSurface& support,
    double u0,
    double u1,
    double v0,
    double v1
);
BRep inventory_compound(BRep a, const BRep& b);

/// A planar face with the given corners, counterclockwise.
BRep inventory_exact_face(const std::array<Point, 4>& corners) {
    NurbsSurface support(
        3,
        false,
        2,
        2,
        2,
        2
    );
    support.m_nurbsknot[0] = support.m_nurbsknot[1] = {0, 1};

    MINI_CHECK(support.set_cv(0, 0, corners[0]));
    MINI_CHECK(support.set_cv(1, 0, corners[1]));
    MINI_CHECK(support.set_cv(1, 1, corners[2]));
    MINI_CHECK(support.set_cv(0, 1, corners[3]));

    return inventory_uv_rectangle(
        support,
        0,
        1,
        0,
        1
    );
}
}

/// One certified line does not claim every branch of the supports.
MINI_TEST("BRep Native Section", "Shared Inventory Keeps Mixed Curve And Point Ownership") {
    const BRep first = inventory_compound(
        inventory_exact_face({{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}}}),
        inventory_exact_face({{{4, 4, 0}, {5, 4, 0}, {5, 5, 0}, {4, 5, 0}}})
    );
    const BRep second = inventory_compound(
        inventory_exact_face({{{-2, 0, -1}, {2, 0, -1}, {2, 0, 1}, {-2, 0, 1}}}),
        inventory_exact_face({{{5, 5, 0}, {6, 5, 0}, {6, 6, 0}, {5, 6, 0}}})
    );

    MINI_CHECK(first.is_valid());
    MINI_CHECK(second.is_valid());

    const nlohmann::ordered_json frozen_a = first.jsondump();
    const nlohmann::ordered_json frozen_b = second.jsondump();
    const double tolerance = 1e-7;

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, second, first);
        const BRep& b = pick(swap, first, second);
        const brep_section::FaceResult inventory = brep_section::interferences(a, b, tolerance);

        if (!inventory.complete)
            throw std::runtime_error(inventory.failure);

        MINI_CHECK(inventory.expected_pairs == 4);
        MINI_CHECK(inventory.coverage.size() == 4);
        MINI_CHECK(!inventory.coverage_complete());
        MINI_CHECK(inventory.curve_representatives.size() == 1);
        MINI_CHECK(inventory.support_points.size() == 1);

        size_t isolated = 0;
        size_t owned = 0;

        for (const brep_section::PointNode& node : inventory.nodes) {
            if (node.isolated) {
                ++isolated;

                MINI_CHECK(node.point.distance({5, 5, 0}) <= tolerance);
                MINI_CHECK(!node.support_points.empty());
            } else {
                ++owned;

                MINI_CHECK(std::abs(std::abs(node.point[0]) - 1) <= tolerance);
                MINI_CHECK(std::abs(node.point[1]) <= tolerance);
                MINI_CHECK(std::abs(node.point[2]) <= tolerance);
                MINI_CHECK(!node.boundary_events.empty());
            }
        }

        MINI_CHECK(isolated == 1);
        MINI_CHECK(owned == 2);
        MINI_CHECK(!inventory.boundary_events.empty());

        for (const brep_section::BoundaryEvent& event : inventory.boundary_events) {
            const BRep& owner = pick(event.operand, b, a);
            const BRepEdge& edge = owner.m_edges[event.edge];
            const NurbsCurve& world = owner.m_curves_3d[edge.curve_3d_index].nurbs();

            MINI_CHECK(event.hit.t >= world.domain_start());
            MINI_CHECK(event.hit.t <= world.domain_end());
            MINI_CHECK(!event.uses.empty());
            MINI_CHECK(world.point_at(event.hit.t).distance(event.hit.point) <= tolerance);
        }

        const SectionResult section = Intersection::brep_brep(a, b, tolerance);

        MINI_CHECK(section.curves.size() == 1);
        MINI_CHECK(section.points.size() == 1);
        MINI_CHECK(section.coverage == SectionCoverage::LegacyLocusUnqualified);

        if (!section.curves.empty()) {
            const NurbsCurve& line = section.curves.front();
            const Point lo(-1, 0, 0);
            const Point hi(1, 0, 0);

            MINI_CHECK(
                std::min(
                    std::max(line.point_at_start().distance(lo), line.point_at_end().distance(hi)),
                    std::max(line.point_at_start().distance(hi), line.point_at_end().distance(lo))
                ) <= tolerance
            );
        }
    }

    MINI_CHECK(first.jsondump() == frozen_a);
    MINI_CHECK(second.jsondump() == frozen_b);
}

MINI_TEST("BRep Native Section", "Shared Inventory Qualifies Original Corner And Exclusion") {
    const BRep first = BRep::create_box(2, 2, 2);
    const BRep contact = first.transformed(Xform::translation(2, 2, 2));
    const BRep separated = first.transformed(Xform::translation(2.01, 2, 2));
    const nlohmann::ordered_json frozen_a = first.jsondump();
    const nlohmann::ordered_json frozen_b = contact.jsondump();
    const nlohmann::ordered_json frozen_c = separated.jsondump();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, contact, first);
        const BRep& b = pick(swap, first, contact);
        const brep_section::FaceResult inventory = brep_section::interferences(a, b, 1e-7);

        if (!inventory.complete)
            throw std::runtime_error(inventory.failure);

        MINI_CHECK(inventory.coverage_complete());
        MINI_CHECK(inventory.expected_pairs == 36);
        MINI_CHECK(inventory.coverage.size() == 36);
        MINI_CHECK(inventory.curves.empty());
        MINI_CHECK(inventory.nodes.size() == 1);
        MINI_CHECK(!inventory.boundary_events.empty());

        for (const brep_section::SupportPoint& point : inventory.support_points) {
            MINI_CHECK(point.event.first_preimages.complete);
            MINI_CHECK(point.event.second_preimages.complete);
            MINI_CHECK(point.event.point.distance({1, 1, 1}) <= 1e-7);
        }

        const SectionResult section = Intersection::brep_brep(a, b, 1e-7);

        MINI_CHECK(section.coverage == SectionCoverage::OriginalDomainQualified);
        MINI_CHECK(section.curves.empty());
        MINI_CHECK(section.points.size() == 1);

        brep_section::FaceResult empty;

        if (swap)
            empty = brep_section::interferences(separated, first, 1e-7);
        else
            empty = brep_section::interferences(first, separated, 1e-7);

        if (!empty.complete)
            throw std::runtime_error(empty.failure);

        MINI_CHECK(empty.coverage_complete());
        MINI_CHECK(empty.nodes.empty());
        MINI_CHECK(empty.curves.empty());
    }

    MINI_CHECK(first.jsondump() == frozen_a);
    MINI_CHECK(contact.jsondump() == frozen_b);
    MINI_CHECK(separated.jsondump() == frozen_c);
}

namespace {

/// The vertices of the corners, one where corners coincide.
std::array<int, 4> inventory_vertices(
    BRep& result,
    const NurbsSurface& support,
    const std::array<Point, 4>& uv
) {
    std::array<int, 4> vertices;

    for (int i = 0; i < 4; ++i) {
        const Point world = support.point_at(uv[i][0], uv[i][1]);
        vertices[i] = -1;

        for (int j = 0; j < i; ++j)
            if (world.distance(result.m_vertices[vertices[j]].point) == 0)
                vertices[i] = vertices[j];

        if (vertices[i] < 0)
            vertices[i] = result.add_vertex(world, 1e-7);
    }

    return vertices;
}

/// The edge from corner `i` to the next, without a 3D curve where it collapses.
int inventory_uv_edge(
    BRep& result,
    const NurbsSurface& support,
    const std::array<Point, 4>& uv,
    const std::array<int, 4>& vertices,
    int i
) {
    const int next = (i + 1) % 4;
    const int direction = i % 2;
    const double lo = uv[0][direction];
    const double hi = uv[2][direction];
    NurbsCurve world = support.iso_curve(direction, uv[i][1 - direction]);

    MINI_CHECK(world.trim(lo, hi));

    if (i >= 2)
        world.reverse();

    bool constant = true;

    for (int cv = 1; cv < world.cv_count(); ++cv)
        constant = constant && world.get_cv(cv).distance(world.get_cv(0)) == 0;

    int curve = -1;

    if (!constant)
        curve = result.add_curve_3d(world);

    const int edge = result.add_edge(
        curve,
        vertices[i],
        vertices[next],
        1e-7
    );
    NurbsCurve pc(
        3,
        false,
        2,
        2
    );
    pc.m_nurbsknot = {lo, hi};

    MINI_CHECK(pc.set_cv(0, uv[i]));
    MINI_CHECK(pc.set_cv(1, uv[next]));

    result.add_pcurve(edge, 0, result.add_curve_2d(pc));

    if (!constant)
        MINI_CHECK(
            curve_surface_intersection::same_parameter(
                world,
                pc,
                support,
                1e-7
            ) == curve_surface_intersection::ParameterMatch::Matched
        );

    return edge;
}

/// A face over a rectangle of the parameter plane of a surface.
BRep inventory_uv_rectangle(
    const NurbsSurface& support,
    double u0,
    double u1,
    double v0,
    double v1
) {
    BRep result;
    result.add_surface(support);
    const std::array<Point, 4> uv =
        {Point(u0, v0, 0), Point(u1, v0, 0), Point(u1, v1, 0), Point(u0, v1, 0)};
    const std::array<int, 4> vertices = inventory_vertices(result, support, uv);
    std::vector<BRepRef> wire;

    for (int i = 0; i < 4; ++i) {
        const int edge = inventory_uv_edge(
            result,
            support,
            uv,
            vertices,
            i
        );
        wire.push_back({edge, BRepOrientation::Forward});
    }

    result.add_face(0, {{result.add_wire(wire), BRepOrientation::Forward}}, 1e-7);

    MINI_CHECK(result.is_valid());

    return result;
}
}

MINI_TEST("BRep Native Section", "Shared Inventory Retains Excluded Contact Incidence") {
    NurbsSurface sa(
        3,
        false,
        2,
        2,
        2,
        2
    );
    NurbsSurface sb(
        3,
        false,
        2,
        2,
        2,
        2
    );
    sa.m_nurbsknot[0] = sa.m_nurbsknot[1] = {0, 1};
    sb.m_nurbsknot[0] = sb.m_nurbsknot[1] = {0, 1};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            MINI_CHECK(sa.set_cv(i, j, {2. * i, 2. * j, 0}));
            MINI_CHECK(sb.set_cv(i, j, {2. + 2. * i, 2. + 2. * j, 0}));
        }

    const BRep first = inventory_uv_rectangle(
        sa,
        0,
        .5,
        0,
        .5
    );
    const BRep second = inventory_uv_rectangle(
        sb,
        0,
        1,
        0,
        1
    );
    const nlohmann::ordered_json frozen_a = first.jsondump();
    const nlohmann::ordered_json frozen_b = second.jsondump();

    for (bool swap : {false, true}) {
        brep_section::FaceResult result;

        if (swap)
            result = brep_section::interferences(second, first, 1e-7);
        else
            result = brep_section::interferences(first, second, 1e-7);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        MINI_CHECK(result.coverage_complete());
        MINI_CHECK(result.curves.empty());
        MINI_CHECK(result.nodes.empty());
        MINI_CHECK(result.support_points.size() == 1);

        if (!result.support_points.empty()) {
            const brep_section::SupportPoint& incidence = result.support_points.front();
            surface_point_preimages::Membership inner = incidence.first_membership;
            surface_point_preimages::Membership outer = incidence.second_membership;

            if (swap)
                std::swap(inner, outer);

            MINI_CHECK(!incidence.retained);
            MINI_CHECK(incidence.event.point.distance({2, 2, 0}) <= 1e-7);
            MINI_CHECK(incidence.event.first_preimages.complete);
            MINI_CHECK(incidence.event.second_preimages.complete);
            MINI_CHECK(inner == surface_point_preimages::Membership::Excluded);
            MINI_CHECK(outer == surface_point_preimages::Membership::Included);
        }
    }

    MINI_CHECK(first.jsondump() == frozen_a);
    MINI_CHECK(second.jsondump() == frozen_b);
}

namespace {

/// Move the indices of an edge by the sizes of the tables in front.
void inventory_shift(
    BRepEdge& edge,
    int nv,
    int nc,
    int ns,
    int np
) {
    edge.start_vertex += nv;
    edge.end_vertex += nv;

    if (edge.curve_3d_index >= 0)
        edge.curve_3d_index += nc;

    for (BRepCurveOnSurface& image : edge.pcurves) {
        image.surface_index += ns;

        if (image.curve_2d_index >= 0)
            image.curve_2d_index += np;

        if (image.curve_2d_index_2 >= 0)
            image.curve_2d_index_2 += np;
    }
}

/// Two models in one, index for index: vertices that coincide stay distinct.
BRep inventory_compound(BRep a, const BRep& b) {
    const int nv = a.vertex_count();
    const int ne = a.edge_count();
    const int nf = a.face_count();
    const int nw = static_cast<int>(a.m_wires.size());
    const int ns = static_cast<int>(a.m_surfaces.size());
    const int nc = static_cast<int>(a.m_curves_3d.size());
    const int np = static_cast<int>(a.m_curves_2d.size());
    const int nh = static_cast<int>(a.m_shells.size());
    a.m_vertices.insert(a.m_vertices.end(), b.m_vertices.begin(), b.m_vertices.end());
    a.m_curves_3d.insert(a.m_curves_3d.end(), b.m_curves_3d.begin(), b.m_curves_3d.end());
    a.m_curves_2d.insert(a.m_curves_2d.end(), b.m_curves_2d.begin(), b.m_curves_2d.end());
    a.m_surfaces.insert(a.m_surfaces.end(), b.m_surfaces.begin(), b.m_surfaces.end());

    for (BRepEdge edge : b.m_edges) {
        inventory_shift(
            edge,
            nv,
            nc,
            ns,
            np
        );
        a.m_edges.push_back(std::move(edge));
    }

    for (BRepWire wire : b.m_wires) {
        for (BRepRef& edge : wire.edges)
            edge.index += ne;

        a.m_wires.push_back(std::move(wire));
    }

    for (BRepFace face : b.m_faces) {
        face.surface_index += ns;

        for (BRepRef& wire : face.wires)
            wire.index += nw;

        a.m_faces.push_back(std::move(face));
    }

    for (BRepShell shell : b.m_shells) {
        for (BRepRef& face : shell.faces)
            face.index += nf;

        a.m_shells.push_back(std::move(shell));
    }

    for (BRepSolid solid : b.m_solids) {
        for (BRepRef& shell : solid.shells)
            shell.index += nh;

        a.m_solids.push_back(std::move(solid));
    }

    return a;
}
}

/// The sheared box has x > 0 and y < 0 but at 0, so both boxes meet it there.
MINI_TEST("BRep Native Section", "Shared Inventory Ignores Unused Component Bridge") {
    const BRep box = BRep::create_box(2, 2, 2);
    const BRep owner = inventory_compound(
        box.transformed(Xform::translation(-1, -1, -1)),
        box.transformed(Xform::translation(1, 1, 1))
    );

    MINI_CHECK(owner.is_valid());
    MINI_CHECK(owner.is_solid());
    MINI_CHECK(owner.solid_count() == 2);

    std::vector<int> faces(owner.face_count());
    std::iota(faces.begin(), faces.end(), 0);
    const std::vector<int> before = brep_section::detail::active_components(owner, faces);
    std::vector<int> origins;

    for (int i = 0; i < owner.vertex_count(); ++i)
        if (owner.m_vertices[i].point.distance({0, 0, 0}) == 0)
            origins.push_back(i);

    MINI_CHECK(origins.size() == 2);

    if (origins.size() != 2)
        return;

    MINI_CHECK(before[origins[0]] != before[origins[1]]);

    BRep bridged = owner;
    const int bridge = bridged.add_edge(
        bridged.add_curve_3d(NurbsCurve::create(false, 1, {{0, 0, 0}, {0, 0, 0}})),
        origins[0],
        origins[1],
        1e-7
    );

    MINI_CHECK(bridged.is_valid());
    MINI_CHECK(bridged.is_solid());

    for (int face : faces) {
        const brep_face_boundary::Result boundary = brep_face_boundary::extract(bridged, face);

        MINI_CHECK(boundary.complete);

        for (const brep_face_boundary::Wire& wire : boundary.wires)
            for (const brep_face_boundary::Use& use : wire.uses)
                MINI_CHECK(use.edge.index != bridge);
    }

    MINI_CHECK(brep_section::detail::active_components(bridged, faces) == before);

    const Xform shear(std::array<double, 16>{1, -1, 0, 0, 2, -1, 1, 0, 1, -2, 1, 0, 0, 0, 0, 1});
    const BRep other =
        BRep::create_box(1, 1, 1).transformed(Xform::translation(.5, .5, .5)).transformed(shear);
    const nlohmann::ordered_json frozen = bridged.jsondump();
    const nlohmann::ordered_json frozen_other = other.jsondump();
    const nlohmann::ordered_json frozen_owner = owner.jsondump();

    for (bool swap : {false, true}) {
        BRep clean;

        if (swap)
            clean = other.boolean_union(owner, 1e-7);
        else
            clean = owner.boolean_union(other, 1e-7);

        BRep result;

        if (swap)
            result = other.boolean_union(bridged, 1e-7);
        else
            result = bridged.boolean_union(other, 1e-7);

        MINI_CHECK(clean.is_valid());
        MINI_CHECK(clean.is_solid());
        MINI_CHECK(clean.solid_count() == 3);
        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.solid_count() == 3);
        MINI_CHECK(std::abs(clean.volume_exact(1e-7) - 18) <= 1e-7);
        MINI_CHECK(std::abs(result.volume_exact(1e-7) - 18) <= 1e-7);
    }

    MINI_CHECK(bridged.jsondump() == frozen);
    MINI_CHECK(other.jsondump() == frozen_other);
    MINI_CHECK(owner.jsondump() == frozen_owner);
}

MINI_TEST("BRep Native Section", "Shared Inventory Declares Inactive Missing Pcurve Unsupported") {
    const BRep original = BRep::create_box(2, 2, 2);

    for (BRepOrientation orientation : {BRepOrientation::Internal, BRepOrientation::External}) {
        BRep source = original;
        const NurbsSurface& surface = source.m_surfaces[source.m_faces[0].surface_index].nurbs();
        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);
        const Point a = surface.point_at(
            std::lerp(u.first, u.second, .25),
            std::midpoint(v.first, v.second)
        );
        const Point b = surface.point_at(
            std::lerp(u.first, u.second, .75),
            std::midpoint(v.first, v.second)
        );
        const int va = source.add_vertex(a, 1e-7);
        const int vb = source.add_vertex(b, 1e-7);
        const int edge = source.add_edge(
            source.add_curve_3d(NurbsCurve::create(false, 1, {a, b})),
            va,
            vb,
            1e-7
        );
        const int wire = source.add_wire({{edge, orientation}});
        source.m_faces[0].wires.push_back({wire, BRepOrientation::Forward});

        MINI_CHECK(source.is_valid());
        MINI_CHECK(source.is_solid());

        const brep_face_boundary::Result boundary = brep_face_boundary::extract(source, 0);

        MINI_CHECK(boundary.complete);
        MINI_CHECK(boundary.wires.back().uses.front().pcurve == -1);

        const nlohmann::ordered_json frozen = source.jsondump();

        for (bool swap : {false, true}) {
            brep_section::FaceResult events;

            if (swap)
                events = brep_section::interferences(original, source, 1e-7);
            else
                events = brep_section::interferences(source, original, 1e-7);

            MINI_CHECK(!events.complete);
            MINI_CHECK(!events.coverage_complete());
            MINI_CHECK(!events.unresolved_incidences.empty());

            if (!events.unresolved_incidences.empty()) {
                const brep_section::UnresolvedIncidence& failure = events.unresolved_incidences
                    .front();
                MINI_CHECK(failure.kind == brep_section::FailureKind::InactiveBoundaryUse);
                MINI_CHECK(failure.edge == edge);
                MINI_CHECK(failure.use.pcurve == -1);
                MINI_CHECK(failure.use.orientation == orientation);
            }
        }

        MINI_CHECK(source.jsondump() == frozen);
    }
}

MINI_TEST("BRep Native Section", "Shared Pole Contact Keeps Mixed Degenerate UV Ownership") {
    const BRep sphere = BRep::create_sphere(2).as_nurbs();
    const BRep plane = inventory_exact_face({{{0, 0, 2}, {2, 0, 2}, {2, 2, 2}, {0, 2, 2}}});
    const nlohmann::ordered_json frozen_s = sphere.jsondump();
    const nlohmann::ordered_json frozen_p = plane.jsondump();
    int degenerate = -1;
    bool ordinary_endpoint = false;
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(sphere, 0);

    MINI_CHECK(boundary.complete);

    for (const brep_face_boundary::Wire& wire : boundary.wires)
        for (const brep_face_boundary::Use& use : wire.uses) {
            const BRepEdge& edge = sphere.m_edges[use.edge.index];

            if (sphere.m_vertices[edge.start_vertex].point.distance({0, 0, 2}) == 0 &&
                use.degenerated)
                degenerate = use.edge.index;

            if (!use.degenerated)
                ordinary_endpoint = ordinary_endpoint ||
                    sphere.m_vertices[edge.start_vertex].point.distance({0, 0, 2}) == 0 ||
                    sphere.m_vertices[edge.end_vertex].point.distance({0, 0, 2}) == 0;
        }

    MINI_CHECK(degenerate >= 0);
    MINI_CHECK(ordinary_endpoint);

    for (bool swap : {false, true}) {
        brep_section::FaceResult events;

        if (swap)
            events = brep_section::interferences(plane, sphere, 1e-7);
        else
            events = brep_section::interferences(sphere, plane, 1e-7);

        if (!events.complete)
            throw std::runtime_error(events.failure);

        MINI_CHECK(events.coverage_complete());
        MINI_CHECK(events.nodes.size() == 1);
        MINI_CHECK(events.curves.empty());

        bool retained = false;
        bool collapsed = false;
        bool represented = false;
        bool ordinary = false;

        for (const brep_section::SupportPoint& incidence : events.support_points) {
            retained = retained || incidence.retained;
            surface_point_preimages::Result preimages = incidence.event.first_preimages;

            if (swap)
                preimages = incidence.event.second_preimages;

            for (const surface_point_preimages::Domain& domain : preimages.domains)
                collapsed = collapsed ||
                    (domain.uv[0] < domain.uv[1] && domain.uv[2] == 2 && domain.uv[3] == 2);
        }

        for (const brep_section::UVOnlyIncidence& use : events.uv_only_incidences)
            if (use.operand == static_cast<int>(swap) && use.edge == degenerate) {
                represented = true;

                MINI_CHECK(use.vertex == sphere.m_edges[degenerate].start_vertex);
                MINI_CHECK(!use.uses.empty());
                MINI_CHECK(use.uses.size() == use.pcurves.size());

                for (size_t i = 0; i < use.uses.size(); ++i) {
                    const NurbsCurve& original = sphere.m_curves_2d[use.uses[i].pcurve].nurbs();

                    MINI_CHECK(use.pcurves[i].domain() == original.domain());

                    const NurbsCurve& retained_pc = use.pcurves[i];

                    MINI_CHECK(retained_pc.dimension() == original.dimension());
                    MINI_CHECK(retained_pc.is_rational() == original.is_rational());
                    MINI_CHECK(retained_pc.degree() == original.degree());
                    MINI_CHECK(retained_pc.cv_count() == original.cv_count());
                    MINI_CHECK(retained_pc.m_nurbsknot == original.m_nurbsknot);

                    for (int cv = 0; cv < original.cv_count(); ++cv)
                        for (int d = 0;
                            d < original.dimension() + static_cast<int>(original.is_rational());
                            ++d)
                            MINI_CHECK(retained_pc.cv(cv)[d] == original.cv(cv)[d]);
                }
            }

        if (!events.nodes.empty()) {
            const brep_section::PointNode& node = events.nodes.front();

            MINI_CHECK(node.isolated);
            MINI_CHECK(node.point.distance({0, 0, 2}) <= 1e-7);
            MINI_CHECK(!node.uv_only_incidences.empty());

            for (size_t index : node.boundary_events) {
                const brep_section::BoundaryEvent& event = events.boundary_events[index];

                if (event.operand == static_cast<int>(swap)) {
                    ordinary = true;

                    MINI_CHECK(event.vertex == sphere.m_edges[degenerate].start_vertex);
                }
            }
        }

        MINI_CHECK(retained);
        MINI_CHECK(collapsed);
        MINI_CHECK(represented);
        MINI_CHECK(ordinary);

        SectionResult section;

        if (swap)
            section = Intersection::brep_brep(plane, sphere, 1e-7);
        else
            section = Intersection::brep_brep(sphere, plane, 1e-7);

        MINI_CHECK(section.points.size() == 1);
        MINI_CHECK(section.curves.empty());
        MINI_CHECK(section.coverage == SectionCoverage::OriginalDomainQualified);
    }

    MINI_CHECK(sphere.jsondump() == frozen_s);
    MINI_CHECK(plane.jsondump() == frozen_p);
}

/// The curves' hit is 0.9 tolerances off, but the point is 1.1 from its supposed owner.
MINI_TEST("BRep Native Section", "Point Ownership Does Not Add CC And Source Residuals") {
    const double tolerance = 1e-4;
    const NurbsCurve source = NurbsCurve::create(false, 1, {{-1, 0, 0}, {1, 0, 0}});
    NurbsCurve raw_source = source;

    MINI_CHECK(raw_source.set_domain(-1, 1));

    const NurbsCurve target = NurbsCurve::create(
        false,
        1,
        {{.9 * tolerance, 0, 0}, {.9 * tolerance, 1, 0}}
    );
    const Point candidate(-.2 * tolerance, 0, 0);

    MINI_CHECK(raw_source.point_at(0).distance(target.point_at(0)) < tolerance);
    MINI_CHECK(
        nurbs_interval::curve_within_ball(
            raw_source,
            {-.2 * tolerance, 0},
            {candidate[0], candidate[1], candidate[2]},
            tolerance * .25
        )
    );
    MINI_CHECK(candidate.distance(target.point_at(0)) > tolerance);
    MINI_CHECK(!brep_section::detail::owns_point(
        target,
        0,
        candidate,
        tolerance
    ));

    const Point included(-.05 * tolerance, 0, 0);

    MINI_CHECK(included.distance(target.point_at(0)) < tolerance);
    MINI_CHECK(
        brep_section::detail::owns_point(
            target,
            0,
            included,
            tolerance
        )
    );
}

/// The edge of (u, v (1 - v), 0) ends at the point twice but reaches 0.25 from it.
MINI_TEST("BRep Native Section", "UV Only Ownership Certifies Interior Not Only Endpoints") {
    NurbsSurface surface(
        3,
        false,
        2,
        3,
        2,
        3
    );
    surface.m_nurbsknot[0] = {0, 1};
    surface.m_nurbsknot[1] = {0, 0, 1, 1};

    const std::array<double, 3> heights = {0, .5, 0};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            MINI_CHECK(surface.set_cv(i, j, {static_cast<double>(i), heights[j], 0}));

    BRep source = inventory_uv_rectangle(
        surface,
        0,
        1,
        0,
        1
    );
    const BRepRef& last = source.m_wires[source.m_faces[0].wires.front().index].edges.back();
    BRepEdge& declared = source.m_edges[last.index];

    MINI_CHECK(declared.start_vertex == declared.end_vertex);

    declared.degenerated = true;
    declared.curve_3d_index = -1;

    MINI_CHECK(source.is_valid());

    const BRep other = inventory_exact_face({{{-1, -1, 0}, {0, -1, 0}, {0, 0, 0}, {-1, 0, 0}}});
    nurbs_interval::SurfaceBounds actual;

    MINI_CHECK(
        nurbs_interval::surface_bounds(
            surface,
            {0, 0, .5, .5},
            {0, 0, 0},
            actual,
            false
        )
    );
    MINI_CHECK(actual.point[1].lo > .2);

    const nlohmann::ordered_json frozen = source.jsondump();
    const nlohmann::ordered_json frozen_other = other.jsondump();

    for (bool swap : {false, true}) {
        brep_section::FaceResult events;

        if (swap)
            events = brep_section::interferences(other, source, 1e-7);
        else
            events = brep_section::interferences(source, other, 1e-7);

        MINI_CHECK(!events.complete);
        MINI_CHECK(!events.coverage_complete());

        bool unresolved = false;

        for (const brep_section::UnresolvedIncidence& failure : events.unresolved_incidences)
            unresolved = unresolved ||
                (failure.kind == brep_section::FailureKind::UnrepresentedDegenerateUse &&
                failure.edge == last.index && failure.operand == static_cast<int>(swap));

        MINI_CHECK(unresolved);
    }

    MINI_CHECK(source.jsondump() == frozen);
    MINI_CHECK(other.jsondump() == frozen_other);
}

namespace {

/// A rectangle in the plane of the given x, from y = lower to 1.
NurbsCurve ownership_yz(double x, double lower) {
    return NurbsCurve::create(
        false,
        1,
        {{x, lower, -1}, {x, 1, -1}, {x, 1, 1}, {x, lower, 1}, {x, lower, -1}}
    );
}

/// Whether every span is proved farther from the point than the tolerance, without samples.
bool ownership_curve_excludes(const NurbsCurve& curve, const Point& point, double tolerance) {
    const std::vector<double> spans = curve.get_span_vector();
    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    if (spans.size() < 2 || !nurbs_interval::finite(allowed))
        return false;

    for (size_t i = 1; i < spans.size(); ++i) {
        nurbs_interval::CurveBounds bound;

        if (!nurbs_interval::curve_bounds(
            curve,
            {spans[i - 1], spans[i]},
            {point[0], point[1], point[2]},
            bound
        ))
            return false;

        nurbs_interval::Interval squared;

        for (const nurbs_interval::Interval coordinate : bound.point) {
            if (!nurbs_interval::finite(coordinate))
                return false;

            double lower;

            if (coordinate.lo > 0)
                lower = coordinate.lo;
            else if (coordinate.hi < 0)
                lower = -coordinate.hi;
            else
                lower = 0;

            const nurbs_interval::Interval nearest(lower);
            squared = squared + nearest * nearest;
        }

        if (!nurbs_interval::finite(squared) || !(squared.lo > allowed.hi))
            return false;
    }

    return true;
}
}

/// p < tol / 4 and q < tol, but p^2 + q^2 > tol^2.
MINI_TEST("BRep Native Section", "Trimmed Point Contact Does Not Manufacture Positive Curve") {
    const double tolerance = std::ldexp(1., -10);
    const double p = 15 * tolerance / 64;
    const double q = 63 * tolerance / 64;
    const Point point(p, 0, 0);

    MINI_CHECK(p < tolerance * .25);
    MINI_CHECK(q < tolerance);
    MINI_CHECK(p * p + q * q > tolerance * tolerance);

    const NurbsCurve xy = NurbsCurve::create(
        false,
        1,
        {{-1, -1, 0}, {1, -1, 0}, {1, 0, 0}, {-1, 0, 0}, {-1, -1, 0}}
    );
    const BRep first = BRep::from_nurbscurves({xy, ownership_yz(0, q)});
    const BRep second = BRep::from_nurbscurves({ownership_yz(p, 0)});

    MINI_CHECK(first.is_valid());
    MINI_CHECK(second.is_valid());
    MINI_CHECK(first.face_count() == 2);
    MINI_CHECK(second.face_count() == 1);

    const NurbsSurface& support = first.m_surfaces.at(first.m_faces.at(1).surface_index).nurbs();
    const std::tuple<double, double, double> closest = Closest::surface_point(
        support,
        Point(0, 0, 0)
    );
    const double u = std::get<0>(closest);
    const double v = std::get<1>(closest);
    const double gap = std::get<2>(closest);

    MINI_CHECK(std::isfinite(gap));
    MINI_CHECK(support.point_at(u, v).distance(Point(0, 0, 0)) < 1e-12);
    MINI_CHECK(
        brep_classify::face_uv(
            first,
            1,
            Point(u, v, 0),
            tolerance / nurbs_bounds::surface_metric(support)
        ) == brep_classify::State::Outside
    );

    const nlohmann::ordered_json before_a = first.jsondump();
    const nlohmann::ordered_json before_b = second.jsondump();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, second, first);
        const BRep& b = pick(swap, first, second);
        const brep_section::FaceResult inventory = brep_section::interferences(a, b, tolerance);

        if (!inventory.complete)
            throw std::runtime_error(inventory.failure);

        MINI_CHECK(inventory.curves.empty());

        size_t isolated = 0;

        for (const brep_section::PointNode& node : inventory.nodes)
            if (node.isolated && node.point.distance(point) < tolerance / 1000)
                ++isolated;

        MINI_CHECK(isolated == 1);

        const SectionResult section = Intersection::brep_brep(a, b, tolerance);
        size_t public_isolated = 0;

        for (const Point& candidate : section.points)
            if (candidate.distance(point) < tolerance / 1000)
                ++public_isolated;

        MINI_CHECK(public_isolated == 1);
    }

    MINI_CHECK(first.jsondump() == before_a);
    MINI_CHECK(second.jsondump() == before_b);
}

/// Every incidence is checked, not only the public representative.
MINI_TEST("BRep Native Section", "Curve Ownership Cannot Spend Source Cap Plus Full Hit Tolerance") {
    const double tolerance = std::ldexp(1., -10);
    const double p = 15 * tolerance / 64;
    const double q = 63 * tolerance / 64;
    const Point point(p, 0, 0);

    MINI_CHECK(p < tolerance * .25);
    MINI_CHECK(q < tolerance);
    MINI_CHECK(p * p + q * q > tolerance * tolerance);

    const NurbsCurve xy = NurbsCurve::create(
        false,
        1,
        {{-1, -1, 0}, {1, -1, 0}, {1, 0, 0}, {-1, 0, 0}, {-1, -1, 0}}
    );
    const BRep first = BRep::from_nurbscurves({xy, ownership_yz(0, q)});
    const NurbsCurve xz = NurbsCurve::create(
        false,
        1,
        {{-1, q, -1}, {0, q, -1}, {0, q, 1}, {-1, q, 1}, {-1, q, -1}}
    );
    const BRep second = BRep::from_nurbscurves({ownership_yz(p, 0), xz});

    MINI_CHECK(first.is_valid());
    MINI_CHECK(second.is_valid());
    MINI_CHECK(first.face_count() == 2);
    MINI_CHECK(second.face_count() == 2);

    const NurbsSurface& support = first.m_surfaces.at(first.m_faces.at(1).surface_index).nurbs();
    const std::tuple<double, double, double> closest = Closest::surface_point(
        support,
        Point(0, 0, 0)
    );
    const double u = std::get<0>(closest);
    const double v = std::get<1>(closest);
    const double gap = std::get<2>(closest);

    MINI_CHECK(std::isfinite(gap));
    MINI_CHECK(support.point_at(u, v).distance(Point(0, 0, 0)) < 1e-12);
    MINI_CHECK(
        brep_classify::face_uv(
            first,
            1,
            Point(u, v, 0),
            tolerance / nurbs_bounds::surface_metric(support)
        ) == brep_classify::State::Outside
    );

    const nlohmann::ordered_json before_a = first.jsondump();
    const nlohmann::ordered_json before_b = second.jsondump();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, second, first);
        const BRep& b = pick(swap, first, second);
        const brep_section::FaceResult inventory = brep_section::interferences(a, b, tolerance);

        if (!inventory.complete)
            throw std::runtime_error(inventory.failure);

        MINI_CHECK(!inventory.curves.empty());

        for (const brep_section::FaceCurve& curve : inventory.curves)
            MINI_CHECK(ownership_curve_excludes(curve.world, point, tolerance));

        size_t isolated = 0;

        for (const brep_section::PointNode& node : inventory.nodes)
            if (node.isolated && node.point.distance(point) < tolerance / 1000)
                ++isolated;

        MINI_CHECK(isolated == 1);

        const SectionResult section = Intersection::brep_brep(a, b, tolerance);
        size_t public_isolated = 0;

        for (const Point& candidate : section.points)
            if (candidate.distance(point) < tolerance / 1000)
                ++public_isolated;

        MINI_CHECK(public_isolated == 1);
    }

    MINI_CHECK(first.jsondump() == before_a);
    MINI_CHECK(second.jsondump() == before_b);
}

/// The meridian is covered by probes, not proved over its whole domain.
MINI_TEST("BRep Native Section", "Regular Meridian Retains Unrepresented Pole UV Uses") {
    const BRep sphere = BRep::create_sphere(2).as_nurbs();
    const BRep plane = inventory_exact_face({{{0, -3, -3}, {0, 3, -3}, {0, 3, 3}, {0, -3, 3}}});
    const nlohmann::ordered_json frozen_s = sphere.jsondump();
    const nlohmann::ordered_json frozen_p = plane.jsondump();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, plane, sphere);
        const BRep& b = pick(swap, sphere, plane);
        const brep_section::FaceResult events = brep_section::interferences(a, b, 1e-7);

        if (!events.complete)
            throw std::runtime_error(events.failure);

        MINI_CHECK(!events.curves.empty());
        MINI_CHECK(!events.curve_representatives.empty());
        MINI_CHECK(!events.boundary_ownership_complete);
        MINI_CHECK(!events.coverage_complete());
        MINI_CHECK(events.support_points.empty());
        MINI_CHECK(events.uv_only_incidences.empty());

        bool north = false;
        bool south = false;

        for (const brep_section::FaceCurve& curve : events.curves) {
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    curve.world,
                    curve.first_pcurve,
                    a.m_surfaces[a.m_faces[curve.first_face].surface_index].nurbs(),
                    1e-7
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    curve.world,
                    curve.second_pcurve,
                    b.m_surfaces[b.m_faces[curve.second_face].surface_index].nurbs(),
                    1e-7
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
        }

        for (const brep_section::UnrepresentedUVIncidence& missing :
            events.unrepresented_uv_incidences) {
            MINI_CHECK(missing.operand == static_cast<int>(swap));
            MINI_CHECK(missing.node < events.nodes.size());

            const BRepEdge& edge = sphere.m_edges[missing.edge];

            MINI_CHECK(edge.degenerated);
            MINI_CHECK(missing.vertex == edge.start_vertex);
            MINI_CHECK(missing.use.face == 0);
            MINI_CHECK(missing.use.pcurve >= 0);
            MINI_CHECK(
                missing.pcurve_domain == sphere.m_curves_2d[missing.use.pcurve].nurbs().domain()
            );

            if (missing.node >= events.nodes.size())
                continue;

            const brep_section::PointNode& node = events.nodes[missing.node];

            MINI_CHECK(!node.isolated);
            MINI_CHECK(node.support_points.empty());
            MINI_CHECK(!node.unrepresented_uv_incidences.empty());

            bool original_endpoint = false;

            for (size_t index : node.boundary_events) {
                const brep_section::BoundaryEvent& event = events.boundary_events[index];
                original_endpoint = original_endpoint ||
                    (event.operand == missing.operand && event.vertex == missing.vertex);
            }

            MINI_CHECK(original_endpoint);

            north = north || node.point.distance({0, 0, 2}) <= 1e-7;
            south = south || node.point.distance({0, 0, -2}) <= 1e-7;
        }

        MINI_CHECK(north);
        MINI_CHECK(south);

        for (const Point& target :
            {Point(0, 2, 0), Point(0, -2, 0), Point(0, 0, 2), Point(0, 0, -2)}) {
            bool represented = false;

            for (size_t index : events.curve_representatives) {
                const NurbsCurve& curve = events.curves[index].world;
                const std::pair<double, double> closest = Closest::curve_point(curve, target);
                const double parameter = closest.first;
                const double gap = closest.second;
                represented = represented ||
                    (std::isfinite(parameter) && std::isfinite(gap) &&
                    curve.point_at(parameter).distance(target) <= 1e-7);
            }

            MINI_CHECK(represented);
        }

        const SectionResult section = Intersection::brep_brep(a, b, 1e-7);

        MINI_CHECK(!section.curves.empty());
        MINI_CHECK(section.points.empty());
        MINI_CHECK(section.coverage == SectionCoverage::LegacyLocusUnqualified);
    }

    MINI_CHECK(sphere.jsondump() == frozen_s);
    MINI_CHECK(plane.jsondump() == frozen_p);
}

/// The second point lies on the image, so even a loose hull must keep it.
MINI_TEST("BRep Native Section", "Whole Target Euclidean Hull Excludes Only Proved Images") {
    const double tolerance = std::ldexp(1., -10);
    const double p = 15 * tolerance / 64;
    const double q = 63 * tolerance / 64;
    const Point point(p, 0, 0);

    MINI_CHECK(p < tolerance);
    MINI_CHECK(q < tolerance);
    MINI_CHECK(p * p + q * q > tolerance * tolerance);

    for (bool rational : {false, true})
        for (bool reverse : {false, true}) {
            NurbsCurve target = NurbsCurve::create(false, 1, {{0, q, -1}, {0, q, 1}});

            MINI_CHECK(target.set_domain(-7, 13));

            if (rational) {
                MINI_CHECK(target.set_cv_4d(
                    0,
                    0,
                    2 * q,
                    -2,
                    2
                ));
                MINI_CHECK(target.set_cv_4d(
                    1,
                    0,
                    3 * q,
                    3,
                    3
                ));
            }

            if (reverse)
                MINI_CHECK(target.reverse());

            const nlohmann::ordered_json before = target.jsondump();

            MINI_CHECK(brep_section::detail::curve_excludes_point(target, point, tolerance));
            MINI_CHECK(!brep_section::detail::curve_excludes_point(target, {0, q, 0}, tolerance));
            MINI_CHECK(target.jsondump() == before);
        }

    NurbsCurve unsupported = NurbsCurve::create(false, 1, {{0, q, -1}, {0, q, 1}});

    MINI_CHECK(unsupported.set_cv_4d(
        0,
        0,
        2 * q,
        -2,
        2
    ));
    MINI_CHECK(unsupported.set_cv_4d(
        1,
        0,
        -q,
        -1,
        -1
    ));
    MINI_CHECK(!brep_section::detail::curve_excludes_point(unsupported, point, tolerance));
}

namespace {

/// The edge use a trim event names on a face, or nothing when it can not be found.
std::optional<BRepRef> trim_use(
    const BRep& owner,
    int face,
    const brep_section::OriginalTrimEvent& event
) {
    const std::vector<BRepRef>& wires = owner.m_faces[face].wires;
    std::vector<BRepRef>::const_iterator found = wires.begin();

    while (found != wires.end() && found->index != event.wire)
        ++found;

    MINI_CHECK(found != wires.end());

    if (found == wires.end())
        return std::nullopt;

    const std::vector<BRepRef> uses = owner.wire_edges(*found);

    MINI_CHECK(event.occurrence < static_cast<int>(uses.size()));

    if (event.occurrence >= static_cast<int>(uses.size()))
        return std::nullopt;

    return uses[event.occurrence];
}

/// Check a trim event against its owner's boundary; false when its use can not be found.
bool check_trim_event(
    const BRep& owner,
    const brep_section::FaceCurve& original,
    const brep_section::OriginalTrimEvent& event,
    double tolerance
) {
    int face = original.first_face;
    NurbsCurve pc = original.first_pcurve;

    if (event.operand != 0) {
        face = original.second_face;
        pc = original.second_pcurve;
    }

    MINI_CHECK(event.face == face);
    MINI_CHECK(event.wire >= 0);
    MINI_CHECK(event.occurrence >= 0);

    const std::optional<BRepRef> named = trim_use(owner, face, event);

    if (!named)
        return false;

    const BRepRef& use = *named;

    MINI_CHECK(use.index == event.edge);
    MINI_CHECK(use.orientation == event.orientation);
    MINI_CHECK(owner.pcurve_index(use.index, face, use.orientation) == event.pcurve);

    const NurbsCurve& boundary = owner.m_curves_2d[event.pcurve].nurbs();

    MINI_CHECK(event.section_parameter >= pc.domain_start());
    MINI_CHECK(event.section_parameter <= pc.domain_end());
    MINI_CHECK(event.boundary_parameter >= boundary.domain_start());
    MINI_CHECK(event.boundary_parameter <= boundary.domain_end());

    const NurbsSurface& support = owner.m_surfaces[owner.m_faces[face].surface_index].nurbs();
    const double uv_tol = tolerance / nurbs_bounds::surface_metric(support);

    MINI_CHECK(
        pc.point_at(event.section_parameter)
            .distance(boundary.point_at(event.boundary_parameter)) <= uv_tol
    );
    MINI_CHECK(
        curve_surface_intersection::same_parameter(
            original.world,
            pc,
            support,
            tolerance
        ) == curve_surface_intersection::ParameterMatch::Matched
    );

    return true;
}

/// Check that every original section has the receipts of its trims on both operands.
void check_original_trim_receipts(
    const BRep& a,
    const BRep& b,
    double tolerance,
    bool require_overlap
) {
    const nlohmann::ordered_json before_a = a.jsondump();
    const nlohmann::ordered_json before_b = b.jsondump();
    const brep_section::FaceResult inventory = brep_section::interferences(a, b, tolerance);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    MINI_CHECK(!inventory.original_trim_laws.empty());

    bool side[2] = {false, false};
    bool overlap = false;

    for (const brep_section::OriginalTrimLaw& law : inventory.original_trim_laws) {
        const brep_section::FaceCurve& original = law.original;

        MINI_CHECK(original.world.domain() == original.first_pcurve.domain());
        MINI_CHECK(original.world.domain() == original.second_pcurve.domain());

        for (const brep_section::OriginalTrimEvent& event : law.events) {
            MINI_CHECK(event.operand == 0 || event.operand == 1);

            if (!check_trim_event(
                pick(event.operand == 0, a, b),
                original,
                event,
                tolerance
            ))
                continue;

            side[event.operand] = true;
            overlap = overlap || event.overlap_endpoint;
        }
    }

    MINI_CHECK(side[0]);
    MINI_CHECK(side[1]);

    if (require_overlap)
        MINI_CHECK(overlap);

    MINI_CHECK(a.jsondump() == before_a);
    MINI_CHECK(b.jsondump() == before_b);
}
}

MINI_TEST("BRep Native Section", "Original Trim Receipts Preserve Both Raw Parameters And Uses") {
    const BRep first = inventory_exact_face({{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}}});

    for (bool boundary : {false, true}) {
        double x;

        if (boundary)
            x = 1;
        else
            x = 0;

        BRep second = inventory_exact_face({{{x, -1, -1}, {x, 1, -1}, {x, 1, 1}, {x, -1, 1}}});

        for (Curve2d& pc_ : second.m_curves_2d) {
            NurbsCurve pc = pc_.nurbs();

            MINI_CHECK(pc.set_domain(-7, 13));

            pc_ = pc;
        }

        for (Curve& world_ : second.m_curves_3d) {
            NurbsCurve world = world_.nurbs();

            MINI_CHECK(world.set_domain(32, 35));

            world_ = world;
        }

        check_original_trim_receipts(
            first,
            second,
            1e-7,
            boundary
        );
        check_original_trim_receipts(
            second,
            first,
            1e-7,
            boundary
        );
    }
}

/// Where cap and cylinder meet, the edge's other surface has to be read too.
MINI_TEST("BRep Native Section", "Adjacent Original Supports Preserve Refined Boundary Aliases") {
    const BRep original = BRep::create_cylinder(1, 2).as_nurbs();
    BRep refined = original;

    for (Curve& world_ : refined.m_curves_3d) {
        NurbsCurve world = world_.nurbs();

        MINI_CHECK(world.increase_degree(world.degree() + 1));
        MINI_CHECK(world.insert_nurbsknot(
            world.domain_start() + .375 * (world.domain_end() - world.domain_start())
        ));

        world_ = world;
    }

    for (Curve2d& pc_ : refined.m_curves_2d) {
        NurbsCurve pc = pc_.nurbs();

        MINI_CHECK(pc.increase_degree(pc.degree() + 2));
        MINI_CHECK(
            pc.insert_nurbsknot(pc.domain_start() + .625 * (pc.domain_end() - pc.domain_start()))
        );

        pc_ = pc;
    }

    const nlohmann::ordered_json frozen_original = original.jsondump();
    const nlohmann::ordered_json frozen_refined = refined.jsondump();

    for (bool swap : {false, true}) {
        const BRep& a = pick(swap, refined, original);
        const BRep& b = pick(swap, original, refined);
        const brep_section::FaceResult result = brep_section::interferences(a, b, 1e-7);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        MINI_CHECK(!result.curves.empty());
        MINI_CHECK(!result.boundary_events.empty());

        bool adjacent = false;

        for (const brep_section::FaceCurve& curve : result.curves) {
            adjacent = adjacent || curve.first_face != curve.second_face;

            MINI_CHECK(curve.world.domain() == curve.first_pcurve.domain());
            MINI_CHECK(curve.world.domain() == curve.second_pcurve.domain());
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    curve.world,
                    curve.first_pcurve,
                    a.m_surfaces[a.m_faces[curve.first_face].surface_index].nurbs(),
                    1e-7
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    curve.world,
                    curve.second_pcurve,
                    b.m_surfaces[b.m_faces[curve.second_face].surface_index].nurbs(),
                    1e-7
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
        }

        MINI_CHECK(adjacent);
    }

    MINI_CHECK(original.jsondump() == frozen_original);
    MINI_CHECK(refined.jsondump() == frozen_refined);
}

MINI_TEST("BRep Native Section", "Positive Short Section Is Not An Isolated Contact") {
    const double tol = std::ldexp(1., -10);
    const double h = tol / 8;
    const BRep a = inventory_exact_face({{{-1, -h, 0}, {1, -h, 0}, {1, h, 0}, {-1, h, 0}}});
    const BRep b = inventory_exact_face({{{0, -1, -1}, {0, 1, -1}, {0, 1, 1}, {0, -1, 1}}});
    const nlohmann::ordered_json before_a = a.jsondump();
    const nlohmann::ordered_json before_b = b.jsondump();

    for (bool swap : {false, true}) {
        const BRep& first = pick(swap, b, a);
        const BRep& second = pick(swap, a, b);
        const brep_section::FaceResult result = brep_section::interferences(first, second, tol);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        bool positive = false;

        for (const brep_section::FaceCurve& section : result.curves) {
            MINI_CHECK(section.world.domain() == section.first_pcurve.domain());
            MINI_CHECK(section.world.domain() == section.second_pcurve.domain());
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.first_pcurve,
                    first.m_surfaces[first.m_faces[section.first_face].surface_index].nurbs(),
                    tol
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.second_pcurve,
                    second.m_surfaces[second.m_faces[section.second_face].surface_index]
                        .nurbs(),
                    tol
                ) == curve_surface_intersection::ParameterMatch::Matched
            );

            const Point p = section.world.point_at_start();
            const Point q = section.world.point_at_end();
            positive = positive || (std::abs(p[1] - q[1]) >= h && std::abs(p[1] - q[1]) <= 4 * h);
        }

        MINI_CHECK(positive);
    }

    MINI_CHECK(a.jsondump() == before_a);
    MINI_CHECK(b.jsondump() == before_b);
}

/// z = x^2 and z = 0 touch along a line: no boundary of material, but a section.
MINI_TEST("BRep Native Section", "Tangential Line Remains In Shared Inventory") {
    const double tol = 1e-7;
    NurbsSurface curved(
        3,
        false,
        3,
        2,
        3,
        2
    );
    curved.m_nurbsknot[0] = {0, 0, 1, 1};
    curved.m_nurbsknot[1] = {0, 1};

    const std::array<double, 3> heights = {1., -1., 1.};

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(curved.set_cv(i, j, {double(i - 1), double(2 * j - 1), heights[i]}));

    const BRep a = inventory_uv_rectangle(
        curved,
        0,
        1,
        0,
        1
    );
    const BRep b = inventory_exact_face({{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}}});
    const nlohmann::ordered_json before_a = a.jsondump();
    const nlohmann::ordered_json before_b = b.jsondump();

    for (bool swap : {false, true}) {
        const BRep& first = pick(swap, b, a);
        const BRep& second = pick(swap, a, b);
        const brep_section::FaceResult result = brep_section::interferences(first, second, 1e-7);

        if (!result.complete)
            throw std::runtime_error(result.failure);

        bool line = false;

        for (const brep_section::FaceCurve& section : result.curves) {
            MINI_CHECK(section.world.domain() == section.first_pcurve.domain());
            MINI_CHECK(section.world.domain() == section.second_pcurve.domain());
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.first_pcurve,
                    first.m_surfaces[first.m_faces[section.first_face].surface_index].nurbs(),
                    tol
                ) == curve_surface_intersection::ParameterMatch::Matched
            );
            MINI_CHECK(
                curve_surface_intersection::same_parameter(
                    section.world,
                    section.second_pcurve,
                    second.m_surfaces[second.m_faces[section.second_face].surface_index]
                        .nurbs(),
                    tol
                ) == curve_surface_intersection::ParameterMatch::Matched
            );

            const Point p = section.world.point_at_start();
            const Point q = section.world.point_at_end();
            line = line ||
                (std::abs(p[1] - q[1]) > 1 && std::abs(p[0]) < 1e-7 && std::abs(q[0]) < 1e-7 &&
                std::abs(p[2]) < 1e-7 && std::abs(q[2]) < 1e-7);
        }

        MINI_CHECK(line);
    }

    MINI_CHECK(a.jsondump() == before_a);
    MINI_CHECK(b.jsondump() == before_b);
}

namespace {

/// How many section curve ends name each node or joint.
std::vector<int> interference_end_counts(const brep_section::FaceResult& inventory) {
    std::vector<int> counts(inventory.nodes.size() + inventory.joints.size(), 0);

    for (const brep_section::FaceCurve& curve : inventory.curves)
        for (int node : curve.nodes)
            if (node >= 0)
                ++counts[node];

    return counts;
}
}

/// An edge pierces a face: the curves of the edge's two faces end on one node.
MINI_TEST("BRep Native Section", "Section Curves Name The Node Two Faces Share") {
    const BRep first = BRep::create_box(2, 2, 2);
    const BRep second = first.transformed(
        Xform::translation(0.6, 0.5, 0.4) * Xform::rotation(Vector(1, 2, 3), 0.4)
    );
    const brep_section::FaceResult inventory = brep_section::interferences(first, second, 1e-7);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    MINI_CHECK(!inventory.curves.empty());
    MINI_CHECK(inventory.joints.empty());
    MINI_CHECK(inventory.overlapping_edges[0].empty());
    MINI_CHECK(inventory.overlapping_edges[1].empty());

    for (const brep_section::FaceCurve& curve : inventory.curves) {
        MINI_CHECK(curve.interior);
        MINI_CHECK(!curve.touching);

        for (int end = 0; end < 2; ++end) {
            MINI_CHECK(curve.nodes[end] >= 0);
            MINI_CHECK(curve.nodes[end] < static_cast<int>(inventory.nodes.size()));

            const Point at = section_end(curve.world, end);

            MINI_CHECK(at.distance(inventory.nodes[curve.nodes[end]].point) <= 1e-7);

            bool shared = false;

            for (const brep_section::FaceCurve& other : inventory.curves)
                for (int node : other.nodes)
                    shared = shared ||
                        (node == curve.nodes[end] &&
                        (other.first_face != curve.first_face) !=
                        (other.second_face != curve.second_face));

            MINI_CHECK(shared);
        }
    }

    for (int count : interference_end_counts(inventory))
        MINI_CHECK(count == 0 || count == 2);

    const double common = first.boolean_intersection(second).volume_exact();
    const double rest = first.boolean_difference(second).volume_exact();

    MINI_CHECK(common > 0.1);
    MINI_CHECK(std::abs(common + rest - 8.0) < 1e-7);
}

/// The plane z = x + y cuts three face diagonals of the box between three corners.
MINI_TEST("BRep Native Section", "Section Through Original Vertices Ends On Their Nodes") {
    const BRep first = BRep::create_box(2, 2, 2).as_nurbs().transformed(
        Xform::translation(1, 1, 1)
    );
    const double third = 1.0 / std::sqrt(3.0);
    const BRep second = BRep::create_box(8, 8, 8).as_nurbs().transformed(
        Xform::translation(-4 * third, -4 * third, 4 * third) *
            Xform::rotation(Vector(1, -1, 0), std::acos(third))
    );
    const brep_section::FaceResult inventory = brep_section::interferences(first, second, 1e-7);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    size_t diagonals = 0;

    for (const brep_section::FaceCurve& curve : inventory.curves) {
        if (curve.touching ||
            curve.world.point_at_start().distance(curve.world.point_at_end()) < 1.0)
            continue;

        ++diagonals;

        for (int node : curve.nodes) {
            MINI_CHECK(node >= 0);
            MINI_CHECK(node < static_cast<int>(inventory.nodes.size()));

            if (node < 0 || node >= static_cast<int>(inventory.nodes.size()))
                continue;

            bool corner = false;

            for (size_t index : inventory.nodes[node].boundary_events)
                corner = corner ||
                    (inventory.boundary_events[index].operand == 0 &&
                    inventory.boundary_events[index].vertex >= 0);

            MINI_CHECK(corner);
        }
    }

    MINI_CHECK(diagonals >= 3);
    MINI_CHECK(std::abs(first.boolean_intersection(second).volume_exact() - 4.0 / 3.0) < 1e-7);
    MINI_CHECK(std::abs(first.boolean_difference(second).volume_exact() - 20.0 / 3.0) < 1e-7);
}

/// The plane x = y holds two upright edges of the box: no cut can be placed there.
MINI_TEST("BRep Native Section", "Section Along An Edge Is Not Interior") {
    const BRep first = BRep::create_box(2, 2, 2);
    const double half = std::sqrt(0.5);
    const BRep second = BRep::create_box(4, 4, 4).transformed(
        Xform::translation(2 * half, -2 * half, 0) * Xform::rotation_z(std::acos(-1.0) * 0.25)
    );
    const brep_section::FaceResult inventory = brep_section::interferences(first, second, 1e-7);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    MINI_CHECK(inventory.overlapping_edges[0].size() == 2);

    size_t along = 0;
    size_t across = 0;

    for (const brep_section::FaceCurve& curve : inventory.curves) {
        const Point a = curve.world.point_at_start();
        const Point b = curve.world.point_at_end();
        const bool upright = std::abs(a[0] - b[0]) < 1e-7 && std::abs(a[1] - b[1]) < 1e-7;

        MINI_CHECK(curve.interior == !upright);

        if (upright)
            ++along;
        else
            ++across;
    }

    MINI_CHECK(along >= 2);
    MINI_CHECK(across == 2);
    MINI_CHECK(std::abs(first.boolean_intersection(second).volume_exact() - 4.0) < 1e-7);
    MINI_CHECK(std::abs(first.boolean_difference(second).volume_exact() - 4.0) < 1e-7);
}

/// A sphere through the top of a box: the circle's node joins its two ends.
MINI_TEST("BRep Native Section", "Closed Section Away From Every Edge Closes On Its Node") {
    const BRep first = BRep::create_box(2, 2, 2);
    const BRep second = BRep::create_sphere(0.5).transformed(Xform::translation(0.1, 0.05, 1.2));
    const brep_section::FaceResult inventory = brep_section::interferences(first, second, 1e-7);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    MINI_CHECK(!inventory.curves.empty());
    MINI_CHECK(inventory.overlapping_edges[0].empty());

    for (const brep_section::FaceCurve& curve : inventory.curves) {
        MINI_CHECK(curve.interior);
        MINI_CHECK(curve.nodes[0] >= 0);
        MINI_CHECK(curve.nodes[1] >= 0);
    }

    for (int count : interference_end_counts(inventory))
        MINI_CHECK(count == 0 || count == 2);

    for (const brep_section::PointNode& node : inventory.nodes)
        for (size_t index : node.boundary_events)
            MINI_CHECK(inventory.boundary_events[index].operand == 1);

    const double cap = std::acos(-1.0) * 0.7 * 0.7 * (1.5 - 0.7) / 3.0;

    MINI_CHECK(std::abs(first.boolean_union(second).volume_exact() - (8.0 + cap)) < 1e-6);
}

/// A sphere through the side of a cylinder gives pieces that meet away from every edge.
MINI_TEST("BRep Native Section", "Marched Section Pieces Meet On Joints") {
    const BRep first = BRep::create_cylinder(0.4, 2);
    const BRep second = BRep::create_sphere(0.7).transformed(Xform::translation(0.5, 0.1, 1.0));
    const brep_section::FaceResult inventory = brep_section::interferences(first, second, 1e-7);

    if (!inventory.complete)
        throw std::runtime_error(inventory.failure);

    MINI_CHECK(!inventory.joints.empty());

    for (const brep_section::FaceCurve& curve : inventory.curves) {
        MINI_CHECK(curve.interior);

        for (int end = 0; end < 2; ++end) {
            MINI_CHECK(curve.nodes[end] >= 0);

            const int joint = curve.nodes[end] - static_cast<int>(inventory.nodes.size());

            if (joint >= 0 && joint < static_cast<int>(inventory.joints.size()))
                MINI_CHECK(section_end(curve.world, end).distance(inventory.joints[joint]) <= 1e-7);
        }
    }

    for (int count : interference_end_counts(inventory))
        MINI_CHECK(count == 0 || count == 2);

    const double sum = first.boolean_union(second).volume_exact() +
        first.boolean_intersection(second).volume_exact();
    MINI_CHECK(std::abs(sum - first.volume_exact() - second.volume_exact()) < 1e-6);
}
