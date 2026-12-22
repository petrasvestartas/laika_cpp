#include "brep_hollow.h"
#include "brep_hollow_affine.h"
#include "brep_hollow_source_extension.h"
#include "brep_near.h"
#include "brep_offset_inward.h"
#include "brep_offset.h"
#include "brep_assemble.h"
#include "brep_classify.h"
#include "curve_intersection.h"
#include "nurbs_coincidence.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <set>
#include <stdexcept>
#include <string_view>

namespace laika_cpp::brep_hollow {

namespace {

/// Throw a message where a condition fails.
void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::runtime_error(std::string(message));
}

/// The surface of a face.
const NurbsSurface& support(const BRep& source, int face) {
    return source.m_surfaces[source.m_faces[face].surface_index].nurbs();
}

// ═══════════════════════════════════════════════════════════════════════════
// Input
// ═══════════════════════════════════════════════════════════════════════════

/// Refuse arguments no hollowing can use.
void check_arguments(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance
) {

    if (!std::isfinite(tolerance) || tolerance <= 0 || !std::isfinite(thickness) ||
        thickness == 0 || !source.is_valid() || !source.is_solid())
        throw std::invalid_argument(
            "Hollowing requires a valid solid, finite nonzero thickness and positive tolerance"
        );

    for (int face : openings)
        if (face < 0 || face >= source.face_count())
            throw std::out_of_range("Hollowing face index is out of range");
}

/// The faces to open, required to be apart on one shell.
std::set<int> validate(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance
) {

    check_arguments(
        source,
        openings,
        thickness,
        tolerance
    );
    const std::set<int> removed(openings.begin(), openings.end());

    if (removed.empty())
        return removed;

    require(thickness < 0, "Native hollowing outward arc joins at openings are not implemented");
    require(
        source.solid_count() == 1 && source.m_solids[0].shells.size() == 1,
        "Native hollowing currently requires one source shell"
    );
    const BRepShell& shell = source.m_shells[source.m_solids[0].shells[0].index];
    std::set<int> active;

    for (const BRepRef& face : shell.faces)
        active.insert(face.index);

    require(
        active.size() == source.m_faces.size() && removed.size() < active.size(),
        "Native hollowing requires active source faces and at least one retained wall"
    );
    std::map<int, int> mouths;

    for (int face : removed) {
        require(
            source.m_faces[face].wires.size() == 1,
            "Native hollow openings currently require one outer wire"
        );

        for (const BRepRef& edge : source.wire_edges(source.m_faces[face].wires[0]))
            require(
                ++mouths[edge.index] == 1,
                "Native hollowing adjacent openings require a combined rim arrangement"
            );
    }

    return removed;
}

// ═══════════════════════════════════════════════════════════════════════════
// Rim
// ═══════════════════════════════════════════════════════════════════════════

/// Require a curve and a parameter curve to agree at every parameter.
void certify(
    const NurbsCurve& world,
    const NurbsCurve& pc,
    const NurbsSurface& surface,
    double tolerance
) {

    const curve_surface_intersection::ParameterMatch proof =
        curve_surface_intersection::same_parameter(
            world,
            pc,
            surface,
            tolerance
        );

    if (proof != curve_surface_intersection::ParameterMatch::Matched)
        throw brep_assemble::ParameterError(
            "Native hollow rim lacks a same-parameter certificate",
            world,
            pc,
            surface,
            tolerance,
            proof
        );
}

/// Whether a parameter range is finite and not empty.
bool is_range(const std::pair<double, double>& range) {
    return std::isfinite(range.second - range.first) && range.second > range.first;
}

/// A parameter curve over the unit square instead of the domain of its surface.
NurbsCurve normalized_uv(NurbsCurve curve, const NurbsSurface& surface) {

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    require(is_range(u) && is_range(v), "Native hollow rim has an invalid parameter chart");

    for (int i = 0; i < curve.cv_count(); ++i) {
        double* cv = curve.cv(i);
        cv[0] = (cv[0] - u.first * curve.weight(i)) / (u.second - u.first);
        cv[1] = (cv[1] - v.first * curve.weight(i)) / (v.second - v.first);

        if (curve.dimension() > 2)
            cv[2] = 0;
    }

    return curve;
}

/// A tolerance over the unit square of a surface.
double chart_tolerance(const NurbsSurface& surface, double tolerance) {

    Point low = surface.get_cv(0, 0);
    Point high = low;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point pole = surface.get_cv(i, j);

            for (int d = 0; d < 3; ++d) {
                low[d] = std::min(low[d], pole[d]);
                high[d] = std::max(high[d], pole[d]);
            }
        }

    const double diameter = low.distance(high);
    require(
        std::isfinite(diameter) && diameter > 0,
        "Native hollow mouth has a collapsed control hull"
    );
    const double result = tolerance * 0.0625 / diameter;
    const bool is_resolved = std::isfinite(result) &&
        result > 64 * std::numeric_limits<double>::epsilon();
    require(is_resolved, "Native hollow rim separation is below chart resolution");

    return result;
}

/// A solid with the parameter curves of one face, and all others, over that face's unit square.
BRep normalized_mouth(const BRep& source, const NurbsSurface& surface) {

    BRep result = source;

    for (Curve2d& curve : result.m_curves_2d)
        curve = normalized_uv(curve.nurbs(), surface);

    return result;
}

/// Require a curve inside an opening to stay clear of its boundary.
void require_apart(
    const BRep& source,
    int opening,
    const NurbsCurve& inside,
    double tolerance
) {

    const NurbsSurface& surface = support(source, opening);

    for (const BRepRef& boundary : source.wire_edges(source.m_faces[opening].wires[0])) {
        const int index = source.pcurve_index(boundary.index, opening, boundary.orientation);
        require(index >= 0, "Native hollow source opening lacks its pcurve");
        const NurbsCurve outer = normalized_uv(source.m_curves_2d[index].nurbs(), surface);
        const curve_intersection::Result crossings = curve_intersection::intersect(
            outer,
            inside,
            tolerance
        );
        const bool is_apart = crossings.complete && crossings.points.empty() &&
            crossings.overlaps.empty();
        require(
            is_apart,
            "Native hollow rim boundaries intersect or their separation is unresolved"
        );
    }
}

/// Require the offset image of an opening to lie strictly inside it.
void nested_rim(
    const BRep& source,
    int opening,
    const BRep& inner,
    int image,
    double tolerance
) {

    const NurbsSurface& surface = support(source, opening);
    require(
        inner.m_faces[image].wires.size() == 1,
        "Native hollow opening image requires one outer wire"
    );
    require(
        nurbs_coincidence::same_parameters(surface, support(inner, image), tolerance),
        "Native hollow opening image changed its parameter chart"
    );
    require(
        source.face_orientation(opening) == inner.face_orientation(image),
        "Native hollow opening image changed its oriented support"
    );
    const std::vector<BRepRef> outer = source.wire_edges(source.m_faces[opening].wires[0]);
    const std::vector<BRepRef> inside = inner.wire_edges(inner.m_faces[image].wires[0]);
    require(!outer.empty() && !inside.empty(), "Native hollow rim has an empty wire");
    const double uv_tolerance = chart_tolerance(surface, tolerance);
    const BRep mouth = normalized_mouth(source, surface);

    for (const BRepRef& use : inside) {
        const int index = inner.pcurve_index(use.index, image, use.orientation);
        require(index >= 0, "Native hollow opening image lacks its pcurve");
        const NurbsCurve curve = normalized_uv(inner.m_curves_2d[index].nurbs(), surface);
        const brep_classify::State state = brep_classify::face_uv(
            mouth,
            opening,
            curve.point_at_start(),
            uv_tolerance
        );
        require(
            state == brep_classify::State::Inside,
            "Native hollow opening image is not strictly inside the source mouth"
        );
        require_apart(
            source,
            opening,
            curve,
            uv_tolerance
        );
    }
}

/// The face between an opening and its offset image.
struct Rim {
    BRep brep; // Face.
    std::vector<split::EdgePiece> pieces; // Identities of its edges.
};

/// Add the boundary of a face to a rim as a wire.
int append_loop(
    Rim& rim,
    const BRep& source,
    int face,
    int identity_base,
    double tolerance
) {

    std::map<int, int> vertices;
    std::vector<BRepRef> wire;
    const NurbsSurface& surface = rim.brep.m_surfaces[0].nurbs();

    for (const BRepRef& use : source.wire_edges(source.m_faces[face].wires[0])) {
        const BRepEdge& original = source.m_edges[use.index];

        for (int vertex : {original.start_vertex, original.end_vertex})
            if (!vertices.count(vertex))
                vertices[vertex] = rim.brep.add_vertex(source.m_vertices[vertex].point);

        const int index = source.pcurve_index(use.index, face, use.orientation);
        require(index >= 0, "Native hollow rim edge lacks a pcurve");
        const NurbsCurve& pc = source.m_curves_2d[index].nurbs();
        NurbsCurve world = source.m_curves_3d[original.curve_3d_index].nurbs();
        require(
            world.set_domain(pc.domain_start(), pc.domain_end()),
            "Native hollow rim could not synchronize parameters"
        );
        certify(
            world,
            pc,
            surface,
            tolerance
        );
        const int curve = rim.brep.add_curve_3d(world);
        const int start = vertices[original.start_vertex];
        const int edge = rim.brep.add_edge(curve, start, vertices[original.end_vertex]);
        rim.brep.add_pcurve(edge, 0, rim.brep.add_curve_2d(pc));
        const std::pair<double, double> range = world.domain();
        rim.pieces.push_back({-1, identity_base + use.index, edge, range.first, range.second});
        wire.push_back({edge, use.orientation});
    }

    return rim.brep.add_wire(wire);
}

/// The rim between an opening and its offset image.
Rim opening_rim(
    const BRep& source,
    int opening,
    const BRep& inner,
    int image,
    double tolerance
) {

    nested_rim(
        source,
        opening,
        inner,
        image,
        tolerance
    );
    Rim result;
    result.brep.add_surface(support(source, opening));
    const int outer = append_loop(
        result,
        source,
        opening,
        0,
        tolerance
    );
    const int inside = append_loop(
        result,
        inner,
        image,
        source.edge_count(),
        tolerance
    );
    const std::vector<BRepRef> wires = {
        {outer, BRepOrientation::Forward},
        {inside, BRepOrientation::Reversed}
    };
    result.brep.add_face(0, wires, tolerance);
    result.brep.add_shell({{0, source.face_orientation(opening)}});
    require(result.brep.is_valid(), "Native hollow rim construction has invalid topology");

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Inner shell
// ═══════════════════════════════════════════════════════════════════════════

/// The original edges around the openings.
std::set<int> mouth_edges(const BRep& source, const std::set<int>& removed) {

    std::set<int> result;

    for (int face : removed)
        for (const BRepRef& edge : source.wire_edges(source.m_faces[face].wires[0]))
            result.insert(edge.index);

    return result;
}

/// Whether a displaced face has one of the listed original edges.
bool has_edge(const brep_offset::OffsetFace& face, const std::set<int>& edges) {

    for (const std::pair<const int, int>& edge : face.edges)
        if (edges.count(edge.first))
            return true;

    return false;
}

/// Displace a wall, first extended past the solid where it meets an opening and its form allows.
brep_offset::OffsetFace displaced_wall(
    const BRep& source,
    int face,
    const std::set<int>& mouths,
    double thickness,
    double tolerance
) {

    brep_offset::OffsetFace working = brep_offset::displaced_face(
        source,
        face,
        0,
        tolerance
    );
    double signed_distance = thickness;

    if (source.face_orientation(face) == BRepOrientation::Reversed)
        signed_distance = -thickness;

    if (has_edge(working, mouths) &&
        source_working::prepare(
            source,
            working,
            signed_distance,
            tolerance
        ))
        return brep_offset::displaced_working_face(
            source,
            face,
            working,
            thickness,
            tolerance
        );

    return brep_offset::displaced_face(
        source,
        face,
        thickness,
        tolerance
    );
}

/// The openings in place and the walls displaced, those beside an opening grown to reach it.
std::vector<brep_offset::OffsetFace> inner_faces(
    const BRep& source,
    const std::set<int>& removed,
    double thickness,
    double tolerance
) {

    const std::set<int> mouths = mouth_edges(source, removed);
    std::vector<brep_offset::OffsetFace> result;

    for (int face = 0; face < source.face_count(); ++face) {
        if (removed.count(face))
            result.push_back(
                brep_offset::displaced_face(
                    source,
                    face,
                    0,
                    tolerance
                )
            );
        else
            result.push_back(displaced_wall(
                source,
                face,
                mouths,
                thickness,
                tolerance
            ));
    }

    for (brep_offset::OffsetFace& face : result)
        if (!removed.count(face.source) && has_edge(face, mouths))
            affine_working::enlarge(
                source,
                face,
                thickness,
                tolerance
            );

    return result;
}

/// Join the displaced walls around the openings in place.
brep_offset::InwardResult inner_shell(
    const BRep& source,
    const std::set<int>& removed,
    double thickness,
    double tolerance
) {

    const std::vector<int> stationary(removed.begin(), removed.end());
    std::vector<brep_offset::OffsetFace> faces = inner_faces(
        source,
        removed,
        thickness,
        tolerance * 0.125
    );

    return brep_offset::inward_with_ancestry(
        source,
        std::move(faces),
        thickness,
        tolerance,
        stationary
    );
}

/// The face of the inner shell that is the image of each opening.
std::map<int, int> opening_images(
    const brep_offset::InwardResult& inner,
    const std::set<int>& removed
) {

    require(
        inner.source_faces.size() == inner.brep.m_faces.size(),
        "Native hollow lost displaced face ancestry"
    );
    std::map<int, int> images;

    for (int face = 0; face < inner.brep.face_count(); ++face) {
        const int original = inner.source_faces[face];

        if (removed.count(original))
            require(
                images.emplace(original, face).second,
                "Native hollow opening has multiple offset images"
            );
    }

    require(images.size() == removed.size(), "Native hollow lost an opening image");

    return images;
}

/// The rim of every opening.
std::vector<Rim> opening_rims(
    const BRep& source,
    const brep_offset::InwardResult& inner,
    const std::set<int>& removed,
    double tolerance
) {

    const std::map<int, int> images = opening_images(inner, removed);
    std::vector<Rim> result;

    for (int face : removed)
        result.push_back(opening_rim(
            source,
            face,
            inner.brep,
            images.at(face),
            tolerance
        ));

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Every edge of a solid as a piece with a number of its own.
std::vector<split::EdgePiece> identities(const BRep& brep, int base) {

    std::vector<split::EdgePiece> result;

    for (int edge = 0; edge < brep.edge_count(); ++edge) {
        const NurbsCurve& curve = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
        result.push_back({edge, base + edge, edge, curve.domain_start(), curve.domain_end()});
    }

    return result;
}

/// Sew the walls, the inner shell turned over and the rims.
BRep assemble_shell(
    const BRep& source,
    const brep_offset::InwardResult& displaced,
    const std::set<int>& removed,
    const std::vector<Rim>& rims,
    double tolerance
) {

    const BRep& inner = displaced.brep;
    const std::vector<split::EdgePiece> source_edges = identities(source, 0);
    const std::vector<split::EdgePiece> inner_edges = identities(inner, source.edge_count());
    std::vector<brep_assemble::FaceUse> selected;

    for (int face = 0; face < source.face_count(); ++face)
        if (!removed.count(face))
            selected.push_back({&source, face, false, &source_edges, 0});

    for (int face = 0; face < inner.face_count(); ++face)
        if (!removed.count(displaced.source_faces[face]))
            selected.push_back({&inner, face, true, &inner_edges, 1});

    for (const Rim& rim : rims)
        selected.push_back({&rim.brep, 0, false, &rim.pieces, 2});

    return brep_assemble::assemble(selected, tolerance);
}

}

BRep shape(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance,
    bool sharp
) {

    if (sharp || thickness > 0.0)
        return brep_near::hollow_solid(
            source,
            openings,
            thickness,
            tolerance,
            sharp
        );

    const std::set<int> removed = validate(
        source,
        openings,
        thickness,
        tolerance
    );

    if (removed.empty())
        return source.offset(thickness, tolerance, false);

    const brep_offset::InwardResult displaced = inner_shell(
        source,
        removed,
        thickness,
        tolerance
    );
    const std::vector<Rim> rims = opening_rims(
        source,
        displaced,
        removed,
        tolerance
    );
    BRep result = assemble_shell(
        source,
        displaced,
        removed,
        rims,
        tolerance
    );
    require(
        result.is_valid() && result.is_solid() && result.solid_count() == 1,
        "Native hollowing did not reconstruct one closed solid"
    );
    require(result.shell_count() == 1, "Native hollowing changed expected shell ownership");
    result.name = source.name;
    result.surfacecolor = source.surfacecolor;
    result.is_visible = source.is_visible;
    result.is_locked = source.is_locked;
    result.width = source.width;

    return result;
}

}

namespace laika_cpp {

BRep BRep::hollow(
    const std::vector<int>& openings,
    double thickness,
    double tolerance,
    bool sharp
) const {

    brep_hollow::check_arguments(
        *this,
        openings,
        thickness,
        tolerance
    );

    if (!sharp && thickness < 0.0) {
        try {
            if (is_nurbs())
                return brep_hollow::shape(
                    *this,
                    openings,
                    thickness,
                    tolerance,
                    false
                );

            return brep_hollow::shape(
                as_nurbs(),
                openings,
                thickness,
                tolerance,
                false
            );
        } catch (const std::invalid_argument&) {
            throw;
        } catch (const std::out_of_range&) {
            throw;
        } catch (const std::exception&) {
        }
    }

    return brep_near::hollow_solid(
        *this,
        openings,
        thickness,
        tolerance,
        sharp
    );
}

}
