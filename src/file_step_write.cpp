#include "file_step_internal.h"
#include "fmt/core.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace laika_cpp::file_step {

// ═══════════════════════════════════════════════════════════════════════════
// Knot compression and STEP text formatting
// ═══════════════════════════════════════════════════════════════════════════

/// Collapse flat knot vector into distinct adjacent values and multiplicities.
static std::pair<std::vector<double>, std::vector<int>> compress_knots(
    const std::vector<double>& flat
) {
    std::vector<double> vals;
    std::vector<int> mults;

    for (double v : flat) {
        if (vals.empty() || v > std::nextafter(vals.back(), INFINITY)) {
            vals.push_back(v);
            mults.push_back(1);
        } else {
            mults.back()++;
        }
    }

    return {vals, mults};
}

/// Prepend and append clamped end knots to an internal knot vector.
static std::vector<double> full_from_internal(const std::vector<double>& internal) {
    if (internal.empty())
        return {};

    std::vector<double> full;
    full.push_back(internal.front());
    full.insert(full.end(), internal.begin(), internal.end());
    full.push_back(internal.back());
    return full;
}

/// Format double v as an ISO 10303-21 REAL literal with decimal point.
static std::string fmt_real(double v) {
    std::string s;
    if (std::abs(v) < 1e15 && v == static_cast<double>(static_cast<long long>(v)))
        s = fmt::format("{}.", static_cast<long long>(v));
    else
        s = fmt::format("{}", v);

    const size_t e = s.find('e');
    if (e != std::string::npos) {
        s[e] = 'E';
        if (s.substr(0, e).find('.') == std::string::npos)
            s.insert(e, ".");
    } else if (s.find('.') == std::string::npos) {
        s += ".";
    }

    return s;
}

/// Format integer list as parenthesized STEP parameter text.
static std::string fmt_int_list(const std::vector<int>& items) {
    std::string s = "(";
    for (size_t i = 0; i < items.size(); i++) {
        if (i > 0)
            s += ",";
        s += std::to_string(items[i]);
    }

    return s + ")";
}

/// Format double list as parenthesized STEP REAL parameter text.
static std::string fmt_dbl_list(const std::vector<double>& items) {
    std::string s = "(";
    for (size_t i = 0; i < items.size(); i++) {
        if (i > 0)
            s += ",";
        s += fmt_real(items[i]);
    }

    return s + ")";
}

/// Format entity id list as parenthesized STEP `#id` references.
static std::string fmt_ref_list(const std::vector<int>& ids) {
    std::string s = "(";
    for (size_t i = 0; i < ids.size(); i++) {
        if (i > 0)
            s += ",#";
        else
            s += "#";
        s += std::to_string(ids[i]);
    }

    return s + ")";
}

/// Format 2D grid of entity ids as nested STEP reference lists.
static std::string fmt_ref_grid(const std::vector<std::vector<int>>& rows) {
    std::string s = "(";
    for (size_t i = 0; i < rows.size(); i++) {
        if (i > 0)
            s += ",";
        s += fmt_ref_list(rows[i]);
    }

    return s + ")";
}

/// Format 2D grid of doubles as nested STEP REAL lists.
static std::string fmt_dbl_grid(const std::vector<std::vector<double>>& rows) {
    std::string s = "(";
    for (size_t i = 0; i < rows.size(); i++) {
        if (i > 0)
            s += ",";
        s += fmt_dbl_list(rows[i]);
    }

    return s + ")";
}

// ═══════════════════════════════════════════════════════════════════════════
// StepWriter
// ═══════════════════════════════════════════════════════════════════════════

/// Sequential ISO 10303-21 DATA entity emitter.
class StepWriter {
    int next_id = 1; // Next unassigned STEP entity id.
    std::vector<std::string> lines; // Emitted DATA section entity lines.

public:

    /// Allocate and return next sequential entity id.
    int new_id() {
        return next_id++;
    }

    /// Emit `#id=body;` line with a fresh entity id and return that id.
    int write_raw(const std::string& body) {
        const int id = new_id();
        lines.push_back("#" + std::to_string(id) + "=" + body + ";");
        return id;
    }

    /// Emit 3D CARTESIAN_POINT entity and return its id.
    int write_point(double x, double y, double z) {
        const std::string coords_str = fmt_real(x) + "," + fmt_real(y) + "," + fmt_real(z);
        return write_raw("CARTESIAN_POINT('',(" + coords_str + "))");
    }

    /// Emit 2D CARTESIAN_POINT entity and return its id.
    int write_point_2d(double x, double y) {
        return write_raw("CARTESIAN_POINT('',(" + fmt_real(x) + "," + fmt_real(y) + "))");
    }

    /// Emit non-rational or rational B-spline curve entity, or return -1 if invalid.
    int write_nurbs_curve(const NurbsCurve& nc, bool planar = false) {
        if (!nc.is_valid())
            return -1;

        std::vector<int> pt_ids;
        std::vector<double> weights;
        for (int i = 0; i < nc.cv_count(); i++) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            std::tie(x, y, z, w) = nc.get_cv_4d(i);
            if (std::abs(w) < 1e-14)
                w = 1.0;

            if (planar)
                pt_ids.push_back(write_point_2d(x / w, y / w));
            else
                pt_ids.push_back(write_point(x / w, y / w, z / w));
            weights.push_back(w);
        }

        std::vector<double> kvals;
        std::vector<int> kmults;
        std::tie(kvals, kmults) = compress_knots(full_from_internal(nc.m_nurbsknot));
        const std::string degree = std::to_string(nc.m_order - 1);
        const std::string pts_str = fmt_ref_list(pt_ids);
        const std::string knots_str = fmt_int_list(kmults) + "," + fmt_dbl_list(kvals);

        if (!nc.is_rational()) {
            return write_raw(
                "B_SPLINE_CURVE_WITH_KNOTS(''," + degree + "," + pts_str +
                ",.UNSPECIFIED.,.F.,.U.," + knots_str + ",.UNSPECIFIED.)"
            );
        }

        return write_raw(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(" + degree + "," + pts_str + ",.UNSPECIFIED.,.F.,.U.)" +
            "B_SPLINE_CURVE_WITH_KNOTS(" + knots_str + ",.UNSPECIFIED.)" +
            "CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(" +
            fmt_dbl_list(weights) + ")REPRESENTATION_ITEM(''))"
        );
    }

    /// Emit non-rational or rational B-spline surface entity, or return -1 if invalid.
    int write_nurbs_surface(const NurbsSurface& srf) {
        if (!srf.is_valid())
            return -1;

        const int cv_u = srf.m_cv_count[0];
        const int cv_v = srf.m_cv_count[1];
        std::vector<std::vector<int>> pt_ids(cv_u, std::vector<int>(cv_v));
        std::vector<std::vector<double>> weight_grid(cv_u, std::vector<double>(cv_v, 1.0));

        for (int u = 0; u < cv_u; u++) {
            for (int v = 0; v < cv_v; v++) {
                double x = 0.0;
                double y = 0.0;
                double z = 0.0;
                double w = 1.0;
                if (!srf.get_cv_4d(
                        u,
                        v,
                        x,
                        y,
                        z,
                        w
                    )) {
                    return -1;
                }
                if (std::abs(w) < 1e-14)
                    w = 1.0;

                pt_ids[u][v] = write_point(x / w, y / w, z / w);
                weight_grid[u][v] = w;
            }
        }

        std::vector<double> ku_vals;
        std::vector<int> ku_mults;
        std::vector<double> kv_vals;
        std::vector<int> kv_mults;
        std::tie(ku_vals, ku_mults) = compress_knots(full_from_internal(srf.m_nurbsknot[0]));
        std::tie(kv_vals, kv_mults) = compress_knots(full_from_internal(srf.m_nurbsknot[1]));

        const std::string deg_u = std::to_string(srf.m_order[0] - 1);
        const std::string deg_v = std::to_string(srf.m_order[1] - 1);
        const std::string degrees = deg_u + "," + deg_v;
        const std::string knots = fmt_int_list(ku_mults) + "," + fmt_int_list(kv_mults) +
            "," + fmt_dbl_list(ku_vals) + "," + fmt_dbl_list(kv_vals);

        if (!srf.is_rational()) {
            return write_raw(
                "B_SPLINE_SURFACE_WITH_KNOTS(''," + degrees + "," + fmt_ref_grid(pt_ids) +
                ",.UNSPECIFIED.,.F.,.F.,.U.," + knots + ",.UNSPECIFIED.)"
            );
        }

        return write_raw(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(" + degrees + "," + fmt_ref_grid(pt_ids) +
            ",.UNSPECIFIED.,.F.,.F.,.U.)B_SPLINE_SURFACE_WITH_KNOTS(" + knots +
            ",.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(" +
            fmt_dbl_grid(weight_grid) + ")REPRESENTATION_ITEM('')SURFACE())"
        );
    }

    /// Emit closed 2D trim loop on trimmed surface as FACE_OUTER_BOUND or FACE_BOUND.
    int write_loop_as_face_bound(
        const NurbsSurfaceTrimmed& trimmed,
        const NurbsCurve& loop_2d,
        bool is_outer
    ) {
        if (!loop_2d.is_valid())
            return -1;

        std::vector<Point> pts3d;
        const int sample_count = std::max(2, loop_2d.cv_count() * 2);
        for (const Point& uv : sample_nurbs(loop_2d, sample_count))
            pts3d.push_back(trimmed.m_surface.point_at(uv[0], uv[1]));

        const int p0 = write_point(pts3d[0][0], pts3d[0][1], pts3d[0][2]);
        const int v0 = write_raw("VERTEX_POINT('',#" + std::to_string(p0) + ")");
        const int crv3d = write_nurbs_curve(polyline_nurbs(pts3d, 3));
        if (crv3d < 0)
            return -1;
        if (write_nurbs_curve(loop_2d) < 0)
            return -1;

        const std::string v0_ref = "#" + std::to_string(v0);
        const int ec = write_raw(
            "EDGE_CURVE(''," + v0_ref + "," + v0_ref + ",#" + std::to_string(crv3d) + ",.T.)"
        );
        const int oe = write_raw("ORIENTED_EDGE('',*,*,#" + std::to_string(ec) + ",.T.)");
        const int el = write_raw("EDGE_LOOP('',(#" + std::to_string(oe) + "))");

        std::string bound_kind = "FACE_BOUND";
        if (is_outer)
            bound_kind = "FACE_OUTER_BOUND";

        return write_raw(bound_kind + "('',#" + std::to_string(el) + ",.T.)");
    }

    /// Emit ADVANCED_FACE for a trimmed NURBS surface, or return -1 on failure.
    int write_trimmed_face(const NurbsSurfaceTrimmed& trimmed) {
        const int srf_id = write_nurbs_surface(trimmed.m_surface);
        if (srf_id < 0)
            return -1;

        std::vector<int> bounds;
        bounds.push_back(write_loop_as_face_bound(trimmed, trimmed.m_outer_loop, true));
        if (bounds[0] < 0)
            return -1;

        for (const NurbsCurve& inner : trimmed.m_inner_loops) {
            const int ib = write_loop_as_face_bound(trimmed, inner, false);
            if (ib >= 0)
                bounds.push_back(ib);
        }

        const std::string b_str = fmt_ref_list(bounds);
        return write_raw("ADVANCED_FACE(''," + b_str + ",#" + std::to_string(srf_id) + ",.T.)");
    }

    /// Emit AP214 RGB surface presentation style chain and return style assignment id.
    int color_style(double r, double g, double b) {
        const std::string rgb = fmt_real(r) + "," + fmt_real(g) + "," + fmt_real(b);
        const int c = write_raw("COLOUR_RGB(''," + rgb + ")");
        const int fc = write_raw("FILL_AREA_STYLE_COLOUR('',#" + std::to_string(c) + ")");
        const int fa = write_raw("FILL_AREA_STYLE('',(#" + std::to_string(fc) + "))");
        const int sf = write_raw("SURFACE_STYLE_FILL_AREA(#" + std::to_string(fa) + ")");
        const int ss = write_raw("SURFACE_SIDE_STYLE('',(#" + std::to_string(sf) + "))");
        const int su = write_raw("SURFACE_STYLE_USAGE(.BOTH.,#" + std::to_string(ss) + ")");
        return write_raw("PRESENTATION_STYLE_ASSIGNMENT((#" + std::to_string(su) + "))");
    }

    /// Emit solid, voided solid, or open shell surface model from face ids.
    int write_body(
        const std::vector<int>& faces,
        bool closed,
        const std::vector<std::vector<int>>& voids = {}
    ) {
        if (faces.empty())
            return -1;

        std::string shell_kind = "OPEN_SHELL";
        if (closed)
            shell_kind = "CLOSED_SHELL";

        const int shell = write_raw(shell_kind + "(''," + fmt_ref_list(faces) + ")");
        if (!closed)
            return write_raw("SHELL_BASED_SURFACE_MODEL('',(#" + std::to_string(shell) + "))");
        if (voids.empty())
            return write_raw("MANIFOLD_SOLID_BREP('',#" + std::to_string(shell) + ")");

        std::vector<int> oriented_voids;
        for (const std::vector<int>& vf : voids) {
            const int vs = write_raw("CLOSED_SHELL(''," + fmt_ref_list(vf) + ")");
            const int ov = write_raw("ORIENTED_CLOSED_SHELL('',*,#" + std::to_string(vs) + ",.F.)");
            oriented_voids.push_back(ov);
        }

        const std::string v_str = fmt_ref_list(oriented_voids);
        return write_raw("BREP_WITH_VOIDS('',#" + std::to_string(shell) + "," + v_str + ")");
    }

    /// Emit 3D DIRECTION entity and return its id.
    int write_direction(const Vector& d) {
        const std::string dir_str = fmt_real(d[0]) + "," + fmt_real(d[1]) + "," + fmt_real(d[2]);
        return write_raw("DIRECTION('',(" + dir_str + "))");
    }

    /// Emit AXIS2_PLACEMENT_3D at origin with axis z and reference direction x.
    int write_axis(const Point& origin, const Vector& z, const Vector& x) {
        const int o = write_point(origin[0], origin[1], origin[2]);
        const int dz = write_direction(z);
        const int dx = write_direction(x);
        const std::string refs = "#" + std::to_string(o) + ",#" + std::to_string(dz) +
            ",#" + std::to_string(dx);
        return write_raw("AXIS2_PLACEMENT_3D(''," + refs + ")");
    }

    /// Emit AXIS2_PLACEMENT_3D extracted from rigid transformation matrix x.
    int write_axis(const Xform& x) {
        const int o = write_point(x.m[12], x.m[13], x.m[14]);
        const std::string z_str =
            fmt_real(x.m[8]) + "," + fmt_real(x.m[9]) + "," + fmt_real(x.m[10]);
        const std::string x_str =
            fmt_real(x.m[0]) + "," + fmt_real(x.m[1]) + "," + fmt_real(x.m[2]);
        const int dz = write_raw("DIRECTION('',(" + z_str + "))");
        const int dx = write_raw("DIRECTION('',(" + x_str + "))");
        const std::string refs = "#" + std::to_string(o) + ",#" + std::to_string(dz) +
            ",#" + std::to_string(dx);
        return write_raw("AXIS2_PLACEMENT_3D(''," + refs + ")");
    }

    /// Emit AP214 units, geometric uncertainty context, and product contexts.
    std::array<int, 4> write_context(double uncertainty) {
        const int lu = write_raw("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        const int au = write_raw("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        const int su = write_raw("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");

        if (!std::isfinite(uncertainty) || uncertainty <= 0.0)
            uncertainty = 1e-6;

        const int un = write_raw(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(" + fmt_real(uncertainty) + "),#" +
            std::to_string(lu) + ",'distance_accuracy_value','')"
        );
        const int gc = write_raw(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#" +
            std::to_string(un) + "))GLOBAL_UNIT_ASSIGNED_CONTEXT((#" + std::to_string(lu) +
            ",#" + std::to_string(au) + ",#" + std::to_string(su) +
            "))REPRESENTATION_CONTEXT('',''))"
        );

        const int ac = write_raw(
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')"
        );
        (void)write_raw(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#" +
            std::to_string(ac) + ")"
        );

        const int pc = write_raw("PRODUCT_CONTEXT('',#" + std::to_string(ac) + ",'mechanical')");
        const int dc = write_raw(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#" + std::to_string(ac) + ",'design')"
        );
        return {gc, ac, pc, dc};
    }

    /// Emit PRODUCT definition and shape representation, returning (definition, representation).
    std::pair<int, int> write_product(
        const std::string& name,
        const std::string& type,
        const std::vector<int>& items,
        const std::array<int, 4>& c
    ) {
        const int pr = write_raw(
            "PRODUCT('" + name + "','" + name + "','',(#" + std::to_string(c[2]) + "))"
        );
        const int pf = write_raw("PRODUCT_DEFINITION_FORMATION('','',#" + std::to_string(pr) + ")");
        const int pd = write_raw(
            "PRODUCT_DEFINITION('design','',#" + std::to_string(pf) + ",#" +
            std::to_string(c[3]) + ")"
        );
        const int ps = write_raw("PRODUCT_DEFINITION_SHAPE('','',#" + std::to_string(pd) + ")");
        const int rp = write_raw(
            type + "('" + name + "'," + fmt_ref_list(items) + ",#" + std::to_string(c[0]) + ")"
        );
        (void)write_raw(
            "SHAPE_DEFINITION_REPRESENTATION(#" + std::to_string(ps) + ",#" +
            std::to_string(rp) + ")"
        );
        return {pd, rp};
    }

    /// Return STEP shape representation entity name for body list and closedness.
    static std::string representation_type(const std::vector<int>& bodies, bool closed) {
        if (bodies.empty())
            return "SHAPE_REPRESENTATION";
        if (closed)
            return "ADVANCED_BREP_SHAPE_REPRESENTATION";
        return "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
    }

    /// Emit root AP214 product skeleton and optional styled presentation items.
    void finish_product(
        const std::vector<int>& bodies,
        bool closed,
        const std::string& name,
        double uncertainty = 1e-6,
        const std::vector<int>& styled_items = {}
    ) {
        std::vector<int> items = {write_axis(Xform::identity())};
        const std::array<int, 4> c = write_context(uncertainty);
        items.insert(items.end(), bodies.begin(), bodies.end());
        (void)write_product(
            name,
            representation_type(bodies, closed),
            items,
            c
        );

        if (!styled_items.empty()) {
            (void)write_raw(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(''," +
                fmt_ref_list(styled_items) + ",#" + std::to_string(c[0]) + ")"
            );
        }
    }

    /// Assemble full ISO-10303-21 file text with HEADER and DATA sections.
    std::string emit() const {
        std::string out = "ISO-10303-21;\nHEADER;\n";
        out += "FILE_DESCRIPTION((''),'2;1');\n";
        out += "FILE_NAME('','',(''),(''),'','','');\n";
        out += "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n";
        out += "ENDSEC;\nDATA;\n";

        for (const std::string& l : lines)
            out += l + "\n";

        out += "ENDSEC;\nEND-ISO-10303-21;\n";
        return out;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// BRep STEP topology emitter
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Build right-handed reference Surface matching the written STEP elementary surface.
Surface make_written_elementary_surface(
    Surface::Kind kind,
    const Surface& s,
    const Vector& z,
    double angle
) {
    const std::array<double, 4> any = {0.0, 1.0, 0.0, 1.0};
    if (kind == Surface::Kind::Plane) {
        return Surface::plane(
            s.origin(),
            z,
            s.x(),
            any
        );
    }
    if (kind == Surface::Kind::Cylinder) {
        return Surface::cylinder(
            s.origin(),
            z,
            s.x(),
            s.radius(),
            any
        );
    }
    if (kind == Surface::Kind::Cone) {
        return Surface::cone(
            s.origin(),
            z,
            s.x(),
            s.radius(),
            angle,
            any
        );
    }
    if (kind == Surface::Kind::Sphere) {
        return Surface::sphere(
            s.origin(),
            z,
            s.x(),
            s.radius(),
            any
        );
    }

    return Surface::torus(
        s.origin(),
        z,
        s.x(),
        s.radius(),
        s.minor(),
        any
    );
}

/// Return true when every edge in uses has net signed traversal count zero.
bool all_edge_uses_balanced(const std::map<int, int>& uses) {
    for (const std::pair<const int, int>& kv : uses) {
        if (kv.second != 0)
            return false;
    }

    return true;
}

/// Return bounding-box diagonal of BRep vertices, or 1.0 when empty.
double vertex_diagonal(const BRep& brep) {
    if (brep.m_vertices.empty())
        return 1.0;

    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : brep.m_vertices) {
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], v.point[k]);
            hi[k] = std::max(hi[k], v.point[k]);
        }
    }

    return lo.distance(hi);
}

/// Append a straight span over step from the clamped curve end (0 start, 1 end) to target.
bool append_line_span(
    NurbsCurve& curve,
    int end,
    const Point& target,
    double step
) {
    if (!(step > 0.0) || !curve.is_clamped(end))
        return false;

    const int degree = curve.degree();
    const size_t stride = static_cast<size_t>(curve.m_cv_stride);
    const size_t used = static_cast<size_t>(curve.m_cv_count) * stride;
    size_t last = 0;
    if (end == 1)
        last = used - stride;

    double w = 1.0;
    if (curve.is_rational())
        w = curve.m_cv[last + static_cast<size_t>(curve.m_dim)];

    std::vector<double> cvs;
    for (int k = 1; k <= degree; ++k) {
        int row = k;
        if (end == 0)
            row = degree + 1 - k;

        const double f = static_cast<double>(row) / degree;
        for (size_t d = 0; d < stride; ++d) {
            const double from = curve.m_cv[last + d];
            double to = from;
            if (d < static_cast<size_t>(std::min(curve.m_dim, 3)))
                to = target[static_cast<int>(d)] * w;
            cvs.push_back(from + (to - from) * f);
        }
    }

    const size_t count = static_cast<size_t>(degree);
    if (end == 1) {
        const double knot = curve.domain_end() + step;
        curve.m_cv.insert(curve.m_cv.begin() + static_cast<long>(used), cvs.begin(), cvs.end());
        curve.m_nurbsknot.insert(curve.m_nurbsknot.end(), count, knot);
    } else {
        const double knot = curve.domain_start() - step;
        curve.m_cv.insert(curve.m_cv.begin(), cvs.begin(), cvs.end());
        curve.m_nurbsknot.insert(curve.m_nurbsknot.begin(), count, knot);
    }

    curve.m_cv_count += degree;
    return true;
}

/// Return the squared sine of the angle between two surface rates, or 1.0 where one vanishes.
double compute_square_sine(const Vector& su, const Vector& sv) {
    const double size = su.dot(su) * sv.dot(sv);
    if (!(size > 1e-24))
        return 1.0;

    const Vector normal = su.cross(sv);
    return normal.dot(normal) / size;
}

/// Return uv moved by one projection step towards target, kept within the surface domain.
Point compute_uv_towards(const Surface& s, const Point& uv, const Point& target) {
    const std::vector<Vector> jet = s.evaluate(uv[0], uv[1], 1);
    if (jet.size() < 3)
        return uv;

    const Vector& sv = jet[1];
    const Vector& su = jet[2];
    if (compute_square_sine(su, sv) < 1e-6)
        return uv;

    const Vector gap = target - s.point_at(uv[0], uv[1]);
    const double e = su.dot(su);
    const double f = su.dot(sv);
    const double g = sv.dot(sv);
    const double a = su.dot(gap);
    const double b = sv.dot(gap);
    const double det = e * g - f * f;
    if (!(det > 0.0))
        return uv;

    const std::pair<double, double> du = s.domain(0);
    const std::pair<double, double> dv = s.domain(1);
    const double u = uv[0] + (g * a - f * b) / det;
    const double v = uv[1] + (e * b - f * a) / det;
    return Point(
        std::clamp(u, du.first, du.second),
        std::clamp(v, dv.first, dv.second),
        0.0
    );
}

/// Parameter lengths added to a written curve so that it reaches the vertices of its edge.
struct EdgeReach {
    std::array<double, 2> step = {0.0, 0.0}; // Added length at the start and the end, 0 for none.
    std::array<Point, 2> target; // Vertex point reached at the start and the end.
};

}

/// Deduplicated BRep vertex, edge, surface, wire, and face emitter over StepWriter.
class BRepEmitter {
    StepWriter& w; // Target STEP entity writer.
    const BRep& brep; // Source native BRep.
    std::map<int, int> vid; // Emitted VERTEX_POINT id by BRep vertex index.
    std::map<int, int> eid; // Emitted EDGE_CURVE id by BRep edge index.
    std::map<int, int> sid; // Emitted surface entity id by BRep surface index.
    std::map<int, bool> flipped; // True when written STEP surface normal opposes BRep normal.
    int context_2d = -1; // Shared 2D parametric representation context id.
    double reach_gap = 0.0; // Gap between a curve end and its vertex above which it is closed.

    /// Extend freeform curve of edge e by straight spans to the vertices its ends stop short of.
    EdgeReach extend_to_vertices(const BRepEdge& e, NurbsCurve& curve) const {
        EdgeReach reach;
        for (int end = 0; end < 2; ++end) {
            int vertex = e.start_vertex;
            double t = curve.domain_start();
            if (end == 1) {
                vertex = e.end_vertex;
                t = curve.domain_end();
            }
            if (vertex < 0)
                continue;

            const Point& target = brep.m_vertices[vertex].point;
            const double gap = curve.point_at(t).distance(target);
            if (!(gap > reach_gap))
                continue;

            const double length = curve.length();
            if (!(length > 0.0))
                continue;

            const double span = curve.domain_end() - curve.domain_start();
            const double step = span * gap / length;
            const bool extended = append_line_span(
                curve,
                end,
                target,
                step
            );
            if (extended) {
                reach.step[end] = step;
                reach.target[end] = target;
            }
        }

        return reach;
    }

    /// Extend pcurve on surface s over the parameter lengths its edge curve was extended by.
    static bool extend_pcurve(const Surface& s, const EdgeReach& reach, NurbsCurve& pcurve) {
        for (int end = 0; end < 2; ++end) {
            if (!(reach.step[end] > 0.0))
                continue;

            double t = pcurve.domain_start();
            if (end == 1)
                t = pcurve.domain_end();

            const Point target = compute_uv_towards(s, pcurve.point_at(t), reach.target[end]);
            const bool extended = append_line_span(
                pcurve,
                end,
                target,
                reach.step[end]
            );
            if (!extended)
                return false;
        }

        return true;
    }

    /// Negate the U coordinate of every control point in 2D pcurve c2d.
    static bool negate_pcurve_u(NurbsCurve& c2d) {
        for (int i = 0; i < c2d.cv_count(); ++i) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double wt = 1.0;
            std::tie(
                x,
                y,
                z,
                wt
            ) = c2d.get_cv_4d(i);
            const bool set_ok = c2d.set_cv_4d(
                i,
                -x,
                y,
                z,
                wt
            );
            if (!set_ok)
                return false;
        }

        return true;
    }

    /// Emit PCURVE entities for edge e across NURBS, swept, and spherical surfaces.
    std::vector<int> emit_edge_pcurves(
        const BRepEdge& e,
        const std::pair<double, double>& domain,
        const EdgeReach& reach,
        bool analytic,
        bool& seam
    ) {
        std::vector<int> pcurves;
        for (const BRepCurveOnSurface& pc : e.pcurves) {
            const Surface& s = brep.m_surfaces[pc.surface_index];
            const Surface::Kind sk = s.kind();
            const bool emit_pcurve = sk == Surface::Kind::Nurbs ||
                sk == Surface::Kind::Revolution || sk == Surface::Kind::Extrusion ||
                sk == Surface::Kind::Sphere;
            if (!emit_pcurve)
                continue;

            for (int k = 0; k < 2; k++) {
                int ci = pc.curve_2d_index;
                if (k != 0)
                    ci = pc.curve_2d_index_2;

                const bool skip_nurbs = sk == Surface::Kind::Nurbs &&
                    (analytic || (ci >= 0 && brep.m_curves_2d[ci].kind() != Curve::Kind::Nurbs));
                if (ci < 0 || skip_nurbs)
                    continue;

                NurbsCurve c2d = brep.pcurve_nurbs(pc, k == 1);
                const bool skip_analytic =
                    analytic && sk != Surface::Kind::Sphere && c2d.degree() != 1;
                if (!c2d.is_valid() || skip_analytic)
                    continue;
                if (sk == Surface::Kind::Sphere && !s.right_handed() && !negate_pcurve_u(c2d))
                    continue;

                const int srf = surface_id(pc.surface_index);
                int pcc = -1;
                if (srf >= 0 && c2d.set_domain(domain.first, domain.second) &&
                    extend_pcurve(s, reach, c2d)) {
                    pcc = w.write_nurbs_curve(c2d, true);
                }
                if (pcc < 0)
                    continue;

                if (context_2d < 0) {
                    context_2d = w.write_raw(
                        "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()"
                        "REPRESENTATION_CONTEXT('2D SPACE',''))"
                    );
                }

                const int rep = w.write_raw(
                    "DEFINITIONAL_REPRESENTATION('',(#" + std::to_string(pcc) + "),#" +
                    std::to_string(context_2d) + ")"
                );
                const std::string pc_refs =
                    "#" + std::to_string(srf) + ",#" + std::to_string(rep);
                pcurves.push_back(w.write_raw("PCURVE(''," + pc_refs + ")"));
                seam = seam || k == 1;
            }
        }

        return pcurves;
    }

    /// Emit SURFACE_OF_LINEAR_EXTRUSION or SURFACE_OF_REVOLUTION for surface si.
    int emit_swept_surface(int si, const Surface& s, Surface::Kind kind) {
        const Curve prof = s.profile();
        const Curve::Kind pk = prof.kind();
        const bool supported = pk == Curve::Kind::Line || pk == Curve::Kind::Circle ||
            pk == Curve::Kind::Ellipse || pk == Curve::Kind::Nurbs;
        int pid = -1;
        if (prof.is_valid() && supported)
            pid = curve_id(prof);
        if (pid < 0) {
            sid[si] = w.write_nurbs_surface(s.nurbs());
            return sid[si];
        }

        const double u = 0.5 * (s.domain(0).first + s.domain(0).second) + 1e-3;
        const double v = 0.5 * (s.domain(1).first + s.domain(1).second) + 1e-3;
        if (kind == Surface::Kind::Extrusion) {
            const Surface written = Surface::extrusion(prof, s.z());
            flipped[si] = written.normal_at(u, v).dot(s.normal_at(u, v)) < 0.0;
            const int dir_id = w.write_direction(s.z());
            const int vec = w.write_raw("VECTOR('',#" + std::to_string(dir_id) + ",1.)");
            sid[si] = w.write_raw(
                "SURFACE_OF_LINEAR_EXTRUSION('',#" + std::to_string(pid) + ",#" +
                std::to_string(vec) + ")"
            );
            return sid[si];
        }

        Vector z = s.z();
        if (!s.right_handed())
            z = s.z() * -1.0;

        const Surface written = Surface::revolution(s.origin(), z, prof);
        flipped[si] = written.normal_at(u, v).dot(s.normal_at(u, v)) < 0.0;
        const int orig_id = w.write_point(s.origin()[0], s.origin()[1], s.origin()[2]);
        const int dir_id = w.write_direction(z);
        const int ax = w.write_raw(
            "AXIS1_PLACEMENT('',#" + std::to_string(orig_id) + ",#" + std::to_string(dir_id) + ")"
        );
        sid[si] = w.write_raw(
            "SURFACE_OF_REVOLUTION('',#" + std::to_string(pid) + ",#" + std::to_string(ax) + ")"
        );
        return sid[si];
    }

    /// Return the squared sine between the surface rates where edge use er starts in its loop.
    double compute_start_square_sine(const BRepRef& er, int surface) const {
        const BRepCurveOnSurface* use = brep.find_pcurve(er.index, surface);
        if (use == nullptr)
            return 1.0;

        const Curve2d pcurve = brep.pcurve(*use, use->use_second(er.orientation));
        if (!pcurve.is_valid())
            return 1.0;

        double t = pcurve.domain().first;
        if (er.orientation == BRepOrientation::Reversed)
            t = pcurve.domain().second;

        const Point uv = pcurve.point_at(t);
        const std::vector<Vector> jet = brep.m_surfaces[surface].evaluate(uv[0], uv[1], 1);
        if (jet.size() < 3)
            return 1.0;

        return compute_square_sine(jet[2], jet[1]);
    }

    /// Rotate edges to start at the use that leaves a freeform surface's fold, if one does.
    void start_loop_at_fold(std::vector<BRepRef>& edges, int surface) const {
        double least = 1e-6;
        size_t first = 0;
        for (size_t k = 0; k < edges.size(); ++k) {
            const bool boundary = edges[k].orientation == BRepOrientation::Forward ||
                edges[k].orientation == BRepOrientation::Reversed;
            if (!boundary || brep.m_edges[edges[k].index].degenerated)
                continue;

            const double here = compute_start_square_sine(edges[k], surface);
            if (here < least) {
                least = here;
                first = k;
            }
        }

        std::rotate(edges.begin(), edges.begin() + static_cast<long>(first), edges.end());
    }

    /// Return the edge uses of wire in written order, from a fold of a freeform surface if any.
    std::vector<BRepRef> compute_loop_edges(const BRepRef& wire, int surface, bool reverse) const {
        std::vector<BRepRef> edges = brep.wire_edges(wire);
        if (reverse) {
            std::reverse(edges.begin(), edges.end());
            for (BRepRef& er : edges) {
                const bool boundary = er.orientation == BRepOrientation::Forward ||
                    er.orientation == BRepOrientation::Reversed;
                if (boundary)
                    er.orientation = brep_reverse(er.orientation);
            }
        }

        if (brep.m_surfaces[surface].kind() == Surface::Kind::Nurbs)
            start_loop_at_fold(edges, surface);

        return edges;
    }

public:

    /// Bind emitter to STEP writer and source BRep.
    BRepEmitter(StepWriter& writer, const BRep& b) :
        w(writer),
        brep(b),
        reach_gap(vertex_diagonal(b) * 1e-6) {
    }

    /// Emit VERTEX_POINT once for BRep vertex vi and return its entity id.
    int vertex_id(int vi) {
        const auto it = vid.find(vi);
        if (it != vid.end())
            return it->second;

        const Point& p = brep.m_vertices[vi].point;
        const int pt = w.write_point(p[0], p[1], p[2]);
        vid[vi] = w.write_raw("VERTEX_POINT('',#" + std::to_string(pt) + ")");
        return vid[vi];
    }

    /// Emit STEP 3D curve entity (LINE, CIRCLE, ELLIPSE, or B-spline) and return id.
    int curve_id(const Curve& curve) {
        if (curve.kind() == Curve::Kind::Line) {
            const Point orig = curve.origin();
            const int pt = w.write_point(orig[0], orig[1], orig[2]);
            const int dir = w.write_direction(curve.x());
            const int vec = w.write_raw("VECTOR('',#" + std::to_string(dir) + ",1.)");
            return w.write_raw("LINE('',#" + std::to_string(pt) + ",#" + std::to_string(vec) + ")");
        }

        if (curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse) {
            const int ax = w.write_axis(curve.origin(), curve.z(), curve.x());
            if (curve.kind() == Curve::Kind::Circle) {
                return w.write_raw(
                    "CIRCLE('',#" + std::to_string(ax) + "," + fmt_real(curve.radius()) + ")"
                );
            }
            return w.write_raw(
                "ELLIPSE('',#" + std::to_string(ax) + "," + fmt_real(curve.radius()) + "," +
                fmt_real(curve.minor()) + ")"
            );
        }

        return w.write_nurbs_curve(curve.nurbs());
    }

    /// Emit EDGE_CURVE once for BRep edge ei and return its entity id.
    int edge_id(int ei) {
        const auto it = eid.find(ei);
        if (it != eid.end())
            return it->second;

        const BRepEdge& e = brep.m_edges[ei];
        const Curve curve = brep.edge_curve(ei);
        const bool analytic = curve.kind() == Curve::Kind::Line ||
            curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse;
        std::pair<double, double> domain = curve.domain();
        EdgeReach reach;
        int c = -1;
        if (analytic) {
            c = curve_id(curve);
        } else {
            NurbsCurve world = curve.nurbs();
            domain = {world.domain_start(), world.domain_end()};
            reach = extend_to_vertices(e, world);
            c = w.write_nurbs_curve(world);
        }
        if (c < 0) {
            eid[ei] = -1;
            return -1;
        }

        bool seam = false;
        const std::vector<int> pcurves = emit_edge_pcurves(
            e,
            domain,
            reach,
            analytic,
            seam
        );

        int geometry = c;
        if (!pcurves.empty()) {
            std::string sc_kind = "SURFACE_CURVE";
            if (seam)
                sc_kind = "SEAM_CURVE";
            geometry = w.write_raw(
                sc_kind + "('',#" + std::to_string(c) + "," +
                fmt_ref_list(pcurves) + ",.PCURVE_S1.)"
            );
        }

        const int sv = vertex_id(e.start_vertex);
        const int ev = vertex_id(e.end_vertex);
        eid[ei] = w.write_raw(
            "EDGE_CURVE('',#" + std::to_string(sv) + ",#" + std::to_string(ev) + ",#" +
            std::to_string(geometry) + ",.T.)"
        );
        return eid[ei];
    }

    /// Emit surface entity once for BRep surface si and return its entity id.
    int surface_id(int si) {
        const auto it = sid.find(si);
        if (it != sid.end())
            return it->second;

        const Surface& s = brep.m_surfaces[si];
        const Surface::Kind kind = s.kind();
        if (kind == Surface::Kind::Nurbs) {
            sid[si] = w.write_nurbs_surface(s.nurbs());
            return sid[si];
        }
        if (kind == Surface::Kind::Revolution || kind == Surface::Kind::Extrusion)
            return emit_swept_surface(si, s, kind);

        Vector z = s.z();
        if (kind == Surface::Kind::Cone && s.minor() < 0.0)
            z = s.z() * -1.0;

        const double angle = std::abs(s.minor());
        const Surface written = make_written_elementary_surface(
            kind,
            s,
            z,
            angle
        );
        const double u = 0.5 * (s.domain(0).first + s.domain(0).second) + 1e-3;
        const double v = 0.5 * (s.domain(1).first + s.domain(1).second) + 1e-3;
        const std::pair<double, double> uv = written.closest_parameters(s.point_at(u, v));
        flipped[si] = written.normal_at(uv.first, uv.second).dot(s.normal_at(u, v)) < 0.0;
        const std::string axis = "('',#" + std::to_string(w.write_axis(s.origin(), z, s.x()));

        switch (kind) {
        case Surface::Kind::Plane:
            sid[si] = w.write_raw("PLANE" + axis + ")");
            return sid[si];
        case Surface::Kind::Cylinder:
            sid[si] = w.write_raw("CYLINDRICAL_SURFACE" + axis + "," + fmt_real(s.radius()) + ")");
            return sid[si];
        case Surface::Kind::Cone:
            sid[si] = w.write_raw(
                "CONICAL_SURFACE" + axis + "," + fmt_real(s.radius()) + "," + fmt_real(angle) + ")"
            );
            return sid[si];
        case Surface::Kind::Sphere:
            sid[si] = w.write_raw("SPHERICAL_SURFACE" + axis + "," + fmt_real(s.radius()) + ")");
            return sid[si];
        default: {
            const std::string radii = fmt_real(s.radius()) + "," + fmt_real(s.minor());
            sid[si] = w.write_raw("TOROIDAL_SURFACE" + axis + "," + radii + ")");
            return sid[si];
        }
        }
    }

    /// Emit EDGE_LOOP or VERTEX_LOOP for wire on surface with optional reversal.
    int wire_id(const BRepRef& wire, int surface, bool reverse) {
        std::vector<int> oes;
        int any_vertex = -1;
        const Surface::Kind kind = brep.m_surfaces[surface].kind();
        std::map<int, int> uses;
        const std::vector<BRepRef> edges = compute_loop_edges(wire, surface, reverse);

        for (const BRepRef& er : edges) {
            const bool non_boundary = er.orientation == BRepOrientation::Internal ||
                er.orientation == BRepOrientation::External;
            if (!brep.m_edges[er.index].degenerated && !non_boundary) {
                if (er.orientation == BRepOrientation::Forward)
                    uses[er.index] += 1;
                else
                    uses[er.index] -= 1;
            }
        }

        const bool round = kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus;
        const bool whole = round && all_edge_uses_balanced(uses);

        for (const BRepRef& er : edges) {
            const bool non_boundary = er.orientation == BRepOrientation::Internal ||
                er.orientation == BRepOrientation::External;
            if (non_boundary)
                continue;

            const BRepEdge& e = brep.m_edges[er.index];
            if (any_vertex < 0) {
                if (er.orientation == BRepOrientation::Reversed)
                    any_vertex = e.end_vertex;
                else
                    any_vertex = e.start_vertex;
            }

            if (e.degenerated || whole)
                continue;

            const int ec = edge_id(er.index);
            if (ec < 0)
                continue;

            std::string sense = "F";
            if (er.orientation == BRepOrientation::Forward)
                sense = "T";

            oes.push_back(
                w.write_raw("ORIENTED_EDGE('',*,*,#" + std::to_string(ec) + ",." + sense + ".)")
            );
        }

        if (!oes.empty())
            return w.write_raw("EDGE_LOOP(''," + fmt_ref_list(oes) + ")");
        if (any_vertex >= 0)
            return w.write_raw("VERTEX_LOOP('',#" + std::to_string(vertex_id(any_vertex)) + ")");

        return -1;
    }

    /// Emit ADVANCED_FACE for face fi with forward bounds and oriented loop traversal.
    int face_id(int fi, BRepOrientation fo) {
        const BRepFace& f = brep.m_faces[fi];
        const int srf = surface_id(f.surface_index);
        if (srf < 0)
            return -1;

        std::vector<int> bounds;
        const bool forward = fo == BRepOrientation::Forward;
        for (size_t wi = 0; wi < f.wires.size(); wi++) {
            const int loop = wire_id(f.wires[wi], f.surface_index, !forward);
            if (loop < 0)
                continue;

            std::string bound_kind = "FACE_BOUND";
            if (wi == 0)
                bound_kind = "FACE_OUTER_BOUND";

            bounds.push_back(
                w.write_raw(bound_kind + "('',#" + std::to_string(loop) + ",.T.)")
            );
        }

        if (bounds.empty())
            return -1;

        std::string same_sense = "F";
        if (forward != flipped[f.surface_index])
            same_sense = "T";

        return w.write_raw(
            "ADVANCED_FACE(''," + fmt_ref_list(bounds) + ",#" + std::to_string(srf) +
            ",." + same_sense + ".)"
        );
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Solid, shell, and assembly export
// ═══════════════════════════════════════════════════════════════════════════

/// Emitted face ids and optional void shells for one STEP body.
struct EmittedBody {
    std::vector<int> faces; // Outer or standalone shell ADVANCED_FACE ids.
    bool closed = false; // True when outer shell is closed.
    std::vector<std::vector<int>> voids; // Inner void shell ADVANCED_FACE id lists.
};

/// Emit all faces of shell si with composed shell orientation.
static std::vector<int> emit_shell_faces(
    const BRep& brep,
    BRepEmitter& em,
    int si,
    BRepOrientation shell_ori,
    std::vector<bool>& in_shell
) {
    std::vector<int> ids;
    for (const BRepRef& fr : brep.m_shells[si].faces) {
        in_shell[fr.index] = true;
        const int id = em.face_id(fr.index, brep_compose(shell_ori, fr.orientation));
        if (id >= 0)
            ids.push_back(id);
    }

    return ids;
}

/// Compute 3D bounding-box diagonal of shell si to distinguish outer shell from voids.
static double compute_shell_diagonal(const BRep& brep, int si) {
    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);

    for (const BRepRef& fr : brep.m_shells[si].faces) {
        const Surface& s = brep.m_surfaces[brep.m_faces[fr.index].surface_index];
        if (s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus) {
            double r = s.radius();
            if (s.kind() == Surface::Kind::Torus)
                r += s.minor();

            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], s.origin()[k] - r);
                hi[k] = std::max(hi[k], s.origin()[k] + r);
            }
        }

        for (const BRepRef& wr : brep.m_faces[fr.index].wires) {
            for (const BRepRef& er : brep.wire_edges(wr)) {
                const BRepEdge& edge = brep.m_edges[er.index];
                for (int vi : {edge.start_vertex, edge.end_vertex}) {
                    for (int k = 0; k < 3; ++k) {
                        lo[k] = std::min(lo[k], brep.m_vertices[vi].point[k]);
                        hi[k] = std::max(hi[k], brep.m_vertices[vi].point[k]);
                    }
                }
            }
        }
    }

    if (lo[0] <= hi[0])
        return lo.distance(hi);
    return 0.0;
}

/// Emit solids, standalone shells, and free faces of brep into EmittedBody groups.
static std::vector<EmittedBody> emit_brep_shells(StepWriter& w, const BRep& brep) {
    BRepEmitter em(w, brep);
    std::vector<EmittedBody> groups;
    std::vector<bool> in_shell(brep.m_faces.size(), false);
    std::vector<bool> used_shell(brep.m_shells.size(), false);

    for (const BRepSolid& solid : brep.m_solids) {
        std::vector<BRepRef> srefs;
        for (const BRepRef& sr : solid.shells) {
            if (sr.index >= 0 && sr.index < brep.shell_count()) {
                used_shell[sr.index] = true;
                srefs.push_back(sr);
            }
        }
        if (srefs.empty())
            continue;

        size_t outer_k = 0;
        if (srefs.size() > 1) {
            double best = -1.0;
            for (size_t k = 0; k < srefs.size(); ++k) {
                const double d = compute_shell_diagonal(brep, srefs[k].index);
                if (d > best) {
                    best = d;
                    outer_k = k;
                }
            }
        }

        const BRepRef& out_sr = srefs[outer_k];
        std::vector<int> outer_ids = emit_shell_faces(
            brep,
            em,
            out_sr.index,
            out_sr.orientation,
            in_shell
        );
        const bool outer_closed = brep.is_closed(out_sr.index);
        std::vector<std::vector<int>> voids;

        for (size_t k = 0; k < srefs.size(); ++k) {
            if (k == outer_k)
                continue;

            const BRepRef& vsr = srefs[k];
            if (outer_closed && brep.is_closed(vsr.index)) {
                std::vector<int> vids = emit_shell_faces(
                    brep,
                    em,
                    vsr.index,
                    brep_reverse(vsr.orientation),
                    in_shell
                );
                if (!vids.empty())
                    voids.push_back(std::move(vids));
            } else {
                std::vector<int> vids = emit_shell_faces(
                    brep,
                    em,
                    vsr.index,
                    vsr.orientation,
                    in_shell
                );
                if (!vids.empty())
                    groups.push_back({std::move(vids), brep.is_closed(vsr.index), {}});
            }
        }

        if (!outer_ids.empty())
            groups.push_back({std::move(outer_ids), outer_closed, std::move(voids)});
    }

    for (int si = 0; si < brep.shell_count(); si++) {
        if (used_shell[si])
            continue;

        std::vector<int> ids = emit_shell_faces(
            brep,
            em,
            si,
            BRepOrientation::Forward,
            in_shell
        );
        if (!ids.empty())
            groups.push_back({std::move(ids), brep.is_closed(si), {}});
    }

    std::vector<int> free_ids;
    for (int fi = 0; fi < brep.face_count(); fi++) {
        if (in_shell[fi])
            continue;

        const int id = em.face_id(fi, BRepOrientation::Forward);
        if (id >= 0)
            free_ids.push_back(id);
    }

    if (!free_ids.empty())
        groups.push_back({std::move(free_ids), false, {}});

    return groups;
}

/// Write STEP text string content to filepath and return true on success.
static bool write_step_string(const std::string& content, const std::string& filepath) {
    std::ofstream out(filepath);
    out << content;
    out.close();
    return !out.fail();
}

/// Write standalone NURBS curves to a STEP file.
bool write_file_step_nurbscurves(
    const std::vector<NurbsCurve>& curves,
    const std::string& filepath
) {
    StepWriter w;
    for (const NurbsCurve& nc : curves)
        (void)w.write_nurbs_curve(nc);

    return write_step_string(w.emit(), filepath);
}

/// Write standalone untrimmed NURBS surfaces to a STEP file.
bool write_file_step_nurbssurfaces(
    const std::vector<NurbsSurface>& surfaces,
    const std::string& filepath
) {
    StepWriter w;
    for (const NurbsSurface& srf : surfaces)
        (void)w.write_nurbs_surface(srf);

    return write_step_string(w.emit(), filepath);
}

/// Write trimmed NURBS surfaces as an open shell STEP surface model.
bool write_file_step_nurbssurfaces_trimmed(
    const std::vector<NurbsSurfaceTrimmed>& trimmed,
    const std::string& filepath
) {
    StepWriter w;
    std::vector<int> face_ids;
    for (const NurbsSurfaceTrimmed& t : trimmed) {
        const int fid = w.write_trimmed_face(t);
        if (fid >= 0)
            face_ids.push_back(fid);
    }

    std::vector<int> bodies;
    const int body = w.write_body(face_ids, false);
    if (body >= 0)
        bodies.push_back(body);

    w.finish_product(bodies, false, "trimmed");
    return write_step_string(w.emit(), filepath);
}

/// Write single BRep solid, shell, or face set to an AP214 STEP file.
bool write_file_step_brep(const BRep& brep, const std::string& filepath) {
    StepWriter w;
    std::vector<int> bodies;
    bool any_closed = false;

    for (const EmittedBody& group : emit_brep_shells(w, brep)) {
        const int body = w.write_body(group.faces, group.closed, group.voids);
        if (body >= 0)
            bodies.push_back(body);

        any_closed = any_closed || group.closed;
    }

    std::string prod_name = "brep";
    if (!brep.name.empty())
        prod_name = brep.name;

    w.finish_product(
        bodies,
        any_closed,
        prod_name,
        vertex_diagonal(brep) * 1e-4
    );
    return write_step_string(w.emit(), filepath);
}

/// Write multiple colored BReps into one AP214 STEP product with STYLED_ITEMs.
bool write_file_step_breps(
    const std::vector<const BRep*>& breps,
    const std::string& name,
    const std::string& filepath
) {
    StepWriter w;
    std::vector<int> bodies;
    std::vector<int> styled;
    bool any_closed = false;
    double diag = 1.0;

    for (const BRep* b : breps) {
        if (b == nullptr)
            continue;

        const std::vector<EmittedBody> groups = emit_brep_shells(w, *b);
        diag = std::max(diag, vertex_diagonal(*b));
        const int psa = w.color_style(b->surfacecolor.r, b->surfacecolor.g, b->surfacecolor.b);
        const std::string psa_ref = "(#" + std::to_string(psa) + "),#";

        for (const EmittedBody& group : groups) {
            const int body = w.write_body(group.faces, group.closed, group.voids);
            if (body >= 0)
                bodies.push_back(body);

            any_closed = any_closed || group.closed;
            for (int fid : group.faces) {
                const std::string item = "STYLED_ITEM(''," + psa_ref + std::to_string(fid) + ")";
                styled.push_back(w.write_raw(item));
            }

            for (const std::vector<int>& vf : group.voids) {
                for (int fid : vf) {
                    const std::string body_str =
                        "STYLED_ITEM(''," + psa_ref + std::to_string(fid) + ")";
                    styled.push_back(w.write_raw(body_str));
                }
            }
        }
    }

    w.finish_product(
        bodies,
        any_closed,
        name,
        diag * 1e-4,
        styled
    );
    return write_step_string(w.emit(), filepath);
}

/// Write AP214 assembly of unique BRep parts placed by rigid instance transforms.
bool write_file_step_assembly(
    const std::vector<BRep>& parts,
    const std::vector<std::pair<int, Xform>>& instances,
    const std::string& name,
    const std::string& filepath
) {
    for (const std::pair<int, Xform>& inst : instances) {
        if (inst.first < 0 || inst.first >= static_cast<int>(parts.size()))
            return false;
    }

    StepWriter w;
    double diag = 1.0;
    for (const BRep& part : parts)
        diag = std::max(diag, vertex_diagonal(part));

    const int origin = w.write_axis(Xform::identity());
    const std::array<int, 4> c = w.write_context(diag * 1e-4);
    std::vector<std::pair<int, int>> made;

    for (const BRep& part : parts) {
        std::vector<int> bodies;
        bool closed = false;
        for (const EmittedBody& group : emit_brep_shells(w, part)) {
            const int body = w.write_body(group.faces, group.closed, group.voids);
            if (body >= 0)
                bodies.push_back(body);
            closed = closed || group.closed;
        }

        std::vector<int> items = {origin};
        items.insert(items.end(), bodies.begin(), bodies.end());
        std::string part_name = "part";
        if (!part.name.empty())
            part_name = part.name;

        made.push_back(w.write_product(
            part_name,
            StepWriter::representation_type(bodies, closed),
            items,
            c
        ));
    }

    std::vector<int> axes = {origin};
    for (const std::pair<int, Xform>& instance : instances)
        axes.push_back(w.write_axis(instance.second));

    const std::pair<int, int> root_pair = w.write_product(
        name,
        "SHAPE_REPRESENTATION",
        axes,
        c
    );

    for (size_t k = 0; k < instances.size(); k++) {
        const std::pair<int, int>& part_prod = made[instances[k].first];
        const int use = w.write_raw(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('" + std::to_string(k + 1) + "','','',#" +
            std::to_string(root_pair.first) + ",#" + std::to_string(part_prod.first) + ",$)"
        );
        const int shape = w.write_raw(
            "PRODUCT_DEFINITION_SHAPE('','',#" + std::to_string(use) + ")"
        );
        const int transform = w.write_raw(
            "ITEM_DEFINED_TRANSFORMATION('','',#" + std::to_string(origin) + ",#" +
            std::to_string(axes[k + 1]) + ")"
        );
        const int relation = w.write_raw(
            "(REPRESENTATION_RELATIONSHIP('','',#" + std::to_string(part_prod.second) + ",#" +
            std::to_string(root_pair.second) +
            ")REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#" +
            std::to_string(transform) + ")SHAPE_REPRESENTATION_RELATIONSHIP())"
        );
        (void)w.write_raw(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#" + std::to_string(relation) + ",#" +
            std::to_string(shape) + ")"
        );
    }

    return write_step_string(w.emit(), filepath);
}

}
