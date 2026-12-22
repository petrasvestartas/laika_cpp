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

/// Collapse a flat knot vector into values and multiplicities, only knots next to each other being one, as StepToGeom takes them: the short span beside a cut keeps its two ends.
static std::pair<std::vector<double>, std::vector<int>> compress_knots(const std::vector<double>& flat) {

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

/// Add the two clamped end knots to an internal knot vector.
static std::vector<double> full_from_internal(const std::vector<double>& internal) {

    if (internal.empty())
        return {};

    std::vector<double> full;
    full.push_back(internal.front());
    full.insert(full.end(), internal.begin(), internal.end());
    full.push_back(internal.back());

    return full;
}


// ═══════════════════════════════════════════════════════════════════════════
// StepWriter
// ═══════════════════════════════════════════════════════════════════════════
/// ISO 10303-21 REAL: a decimal point in the mantissa and an uppercase E.
static std::string fmt(double v) {

    std::string s;

    if (std::abs(v) < 1e15 && v == (double)(long long)v)
        s = fmt::format("{}.", (long long)v);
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

/// Format integers as a STEP list.
static std::string fmt_int_list(const std::vector<int>& items) {

    std::string s = "(";

    for (size_t i = 0; i < items.size(); i++)
        s += (i ? "," : "") + std::to_string(items[i]);

    return s + ")";
}

/// Format doubles as a STEP list.
static std::string fmt_dbl_list(const std::vector<double>& items) {

    std::string s = "(";

    for (size_t i = 0; i < items.size(); i++)
        s += (i ? "," : "") + fmt(items[i]);

    return s + ")";
}

/// Format ids as a STEP reference list.
static std::string fmt_ref_list(const std::vector<int>& ids) {

    std::string s = "(";

    for (size_t i = 0; i < ids.size(); i++)
        s += (i ? ",#" : "#") + std::to_string(ids[i]);

    return s + ")";
}

/// Format id rows as a STEP list of reference lists.
static std::string fmt_ref_grid(const std::vector<std::vector<int>>& rows) {

    std::string s = "(";

    for (size_t i = 0; i < rows.size(); i++)
        s += (i ? "," : "") + fmt_ref_list(rows[i]);

    return s + ")";
}

/// Format double rows as a STEP list of lists.
static std::string fmt_dbl_grid(const std::vector<std::vector<double>>& rows) {

    std::string s = "(";

    for (size_t i = 0; i < rows.size(); i++)
        s += (i ? "," : "") + fmt_dbl_list(rows[i]);

    return s + ")";
}

/// Entity lines of a STEP file under construction.
class StepWriter {
    int next_id = 1; // Next free entity id.
    std::vector<std::string> lines; // Emitted entity lines.

public:

    /// Return the next free entity id.
    int new_id() {
        return next_id++;
    }

    /// Emit "#id=body;" with a fresh id and return the id.
    int write_raw(const std::string& body) {

        const int id = new_id();
        lines.push_back("#" + std::to_string(id) + "=" + body + ";");

        return id;
    }

    /// Emit a CARTESIAN_POINT and return its id.
    int write_point(double x, double y, double z) {
        return write_raw("CARTESIAN_POINT('',(" + fmt(x) + "," + fmt(y) + "," + fmt(z) + "))");
    }

    /// B_SPLINE_CURVE_WITH_KNOTS, as a complete complex instance when rational, on 2D points for a pcurve; -1 for an invalid curve.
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

            pt_ids.push_back(planar ? write_raw("CARTESIAN_POINT('',(" + fmt(x / w) + "," + fmt(y / w) + "))") : write_point(x / w, y / w, z / w));
            weights.push_back(w);
        }

        std::vector<double> kvals;
        std::vector<int> kmults;
        std::tie(kvals, kmults) = compress_knots(full_from_internal(nc.m_nurbsknot));

        const std::string degree = std::to_string(nc.m_order - 1);

        if (!nc.is_rational())
            return write_raw(
                "B_SPLINE_CURVE_WITH_KNOTS(''," + degree + "," + fmt_ref_list(pt_ids) + ",.UNSPECIFIED.,.F.,.U.," +
                fmt_int_list(kmults) + "," + fmt_dbl_list(kvals) + ",.UNSPECIFIED.)"
            );

        return write_raw(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(" + degree + "," + fmt_ref_list(pt_ids) + ",.UNSPECIFIED.,.F.,.U.)" +
            "B_SPLINE_CURVE_WITH_KNOTS(" + fmt_int_list(kmults) + "," + fmt_dbl_list(kvals) + ",.UNSPECIFIED.)" +
            "CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(" + fmt_dbl_list(weights) +
            ")REPRESENTATION_ITEM(''))"
        );
    }

    /// B_SPLINE_SURFACE_WITH_KNOTS, as a complete complex instance when rational; -1 for an invalid surface.
    int write_nurbs_surface(const NurbsSurface& srf) {

        if (!srf.is_valid())
            return -1;

        const int cv_u = srf.m_cv_count[0];
        const int cv_v = srf.m_cv_count[1];
        std::vector<std::vector<int>> pt_ids(cv_u, std::vector<int>(cv_v));
        std::vector<std::vector<double>> weight_grid(cv_u, std::vector<double>(cv_v, 1.0));

        for (int u = 0; u < cv_u; u++)
            for (int v = 0; v < cv_v; v++) {
                double x = 0.0;
                double y = 0.0;
                double z = 0.0;
                double w = 1.0;

                if (!srf.get_cv_4d(u, v, x, y, z, w))
                    return -1;

                if (std::abs(w) < 1e-14)
                    w = 1.0;

                pt_ids[u][v] = write_point(x / w, y / w, z / w);
                weight_grid[u][v] = w;
            }

        std::vector<double> ku_vals;
        std::vector<int> ku_mults;
        std::vector<double> kv_vals;
        std::vector<int> kv_mults;
        std::tie(ku_vals, ku_mults) = compress_knots(full_from_internal(srf.m_nurbsknot[0]));
        std::tie(kv_vals, kv_mults) = compress_knots(full_from_internal(srf.m_nurbsknot[1]));

        const std::string degrees = std::to_string(srf.m_order[0] - 1) + "," + std::to_string(srf.m_order[1] - 1);
        const std::string knots = fmt_int_list(ku_mults) + "," + fmt_int_list(kv_mults) + "," + fmt_dbl_list(ku_vals) +
            "," + fmt_dbl_list(kv_vals);

        if (!srf.is_rational())
            return write_raw(
                "B_SPLINE_SURFACE_WITH_KNOTS(''," + degrees + "," + fmt_ref_grid(pt_ids) +
                ",.UNSPECIFIED.,.F.,.F.,.U.," + knots + ",.UNSPECIFIED.)"
            );

        return write_raw(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(" + degrees + "," + fmt_ref_grid(pt_ids) +
            ",.UNSPECIFIED.,.F.,.F.,.U.)" + "B_SPLINE_SURFACE_WITH_KNOTS(" + knots +
            ",.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()" + "RATIONAL_B_SPLINE_SURFACE(" +
            fmt_dbl_grid(weight_grid) + ")REPRESENTATION_ITEM('')SURFACE())"
        );
    }

    /// FACE_OUTER_BOUND or FACE_BOUND of one closed trim loop: its 3D image sampled as a polyline edge on one vertex.
    int write_loop_as_face_bound(const NurbsSurfaceTrimmed& trimmed, const NurbsCurve& loop_2d, bool is_outer) {

        if (!loop_2d.is_valid())
            return -1;

        std::vector<Point> pts3d;

        for (const Point& uv : sample_nurbs(loop_2d, std::max(2, loop_2d.cv_count() * 2)))
            pts3d.push_back(trimmed.m_surface.point_at(uv[0], uv[1]));

        const int v0 =
            write_raw("VERTEX_POINT('',#" + std::to_string(write_point(pts3d[0][0], pts3d[0][1], pts3d[0][2])) + ")");

        const int crv3d = write_nurbs_curve(polyline_nurbs(pts3d, 3));

        if (crv3d < 0)
            return -1;

        if (write_nurbs_curve(loop_2d) < 0)
            return -1;

        const int ec = write_raw(
            "EDGE_CURVE('',#" + std::to_string(v0) + ",#" + std::to_string(v0) + ",#" + std::to_string(crv3d) + ",.T.)"
        );

        const int oe = write_raw("ORIENTED_EDGE('',*,*,#" + std::to_string(ec) + ",.T.)");
        const int el = write_raw("EDGE_LOOP('',(#" + std::to_string(oe) + "))");

        return write_raw(
            std::string(is_outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "('',#" + std::to_string(el) + ",.T.)"
        );
    }

    /// ADVANCED_FACE of a trimmed surface; -1 when the surface or the outer loop cannot be written.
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

        return write_raw("ADVANCED_FACE(''," + fmt_ref_list(bounds) + ",#" + std::to_string(srf_id) + ",.T.)");
    }

    /// AP214 surface-color chain; returns the PRESENTATION_STYLE_ASSIGNMENT for STYLED_ITEMs.
    int color_style(double r, double g, double b) {

        const int c = write_raw("COLOUR_RGB(''," + fmt(r) + "," + fmt(g) + "," + fmt(b) + ")");
        const int fc = write_raw("FILL_AREA_STYLE_COLOUR('',#" + std::to_string(c) + ")");
        const int fa = write_raw("FILL_AREA_STYLE('',(#" + std::to_string(fc) + "))");
        const int sf = write_raw("SURFACE_STYLE_FILL_AREA(#" + std::to_string(fa) + ")");
        const int ss = write_raw("SURFACE_SIDE_STYLE('',(#" + std::to_string(sf) + "))");
        const int su = write_raw("SURFACE_STYLE_USAGE(.BOTH.,#" + std::to_string(ss) + ")");

        return write_raw("PRESENTATION_STYLE_ASSIGNMENT((#" + std::to_string(su) + "))");
    }

    /// CLOSED_SHELL + MANIFOLD_SOLID_BREP (or BREP_WITH_VOIDS when voids are given) or OPEN_SHELL + SHELL_BASED_SURFACE_MODEL; -1 when empty.
    int write_body(const std::vector<int>& faces, bool closed, const std::vector<std::vector<int>>& voids = {}) {

        if (faces.empty())
            return -1;

        const int shell =
            write_raw(std::string(closed ? "CLOSED_SHELL" : "OPEN_SHELL") + "(''," + fmt_ref_list(faces) + ")");

        if (!closed)
            return write_raw("SHELL_BASED_SURFACE_MODEL('',(#" + std::to_string(shell) + "))");

        if (voids.empty())
            return write_raw("MANIFOLD_SOLID_BREP('',#" + std::to_string(shell) + ")");

        std::vector<int> oriented_voids;
        for (const std::vector<int>& vf : voids) {
            const int vs = write_raw("CLOSED_SHELL(''," + fmt_ref_list(vf) + ")");
            oriented_voids.push_back(write_raw("ORIENTED_CLOSED_SHELL('',*,#" + std::to_string(vs) + ",.F.)"));
        }

        return write_raw("BREP_WITH_VOIDS('',#" + std::to_string(shell) + "," + fmt_ref_list(oriented_voids) + ")");
    }

    /// Emit a DIRECTION and return its id.
    int write_direction(const Vector& d) {
        return write_raw("DIRECTION('',(" + fmt(d[0]) + "," + fmt(d[1]) + "," + fmt(d[2]) + "))");
    }

    /// AXIS2_PLACEMENT_3D at an origin with its axis and reference direction.
    int write_axis(const Point& origin, const Vector& z, const Vector& x) {
        const int o = write_point(origin[0], origin[1], origin[2]);
        const int dz = write_direction(z);
        return write_raw("AXIS2_PLACEMENT_3D('',#" + std::to_string(o) + ",#" + std::to_string(dz) + ",#" + std::to_string(write_direction(x)) + ")");
    }

    /// AXIS2_PLACEMENT_3D of a placement's frame: its translation, its z and x columns.
    int write_axis(const Xform& x) {

        const int o = write_point(x.m[12], x.m[13], x.m[14]);
        const int dz = write_raw("DIRECTION('',(" + fmt(x.m[8]) + "," + fmt(x.m[9]) + "," + fmt(x.m[10]) + "))");
        const int dx = write_raw("DIRECTION('',(" + fmt(x.m[0]) + "," + fmt(x.m[1]) + "," + fmt(x.m[2]) + "))");

        return write_raw("AXIS2_PLACEMENT_3D('',#" + std::to_string(o) + ",#" + std::to_string(dz) + ",#" + std::to_string(dx) + ")");
    }

    /// Representation context (millimetres, radians, uncertainty the sewing tolerance) and AP214 application context; returns the
    /// representation, application, product and product definition contexts.
    std::array<int, 4> write_context(double uncertainty) {

        const int lu = write_raw("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        const int au = write_raw("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        const int su = write_raw("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");

        if (!std::isfinite(uncertainty) || uncertainty <= 0.0)
            uncertainty = 1e-6;

        const int un = write_raw(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(" + fmt(uncertainty) + "),#" + std::to_string(lu) +
            ",'distance_accuracy_value','')"
        );

        const int gc = write_raw(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#" + std::to_string(un) +
            "))GLOBAL_UNIT_ASSIGNED_CONTEXT((#" + std::to_string(lu) + ",#" + std::to_string(au) + ",#" +
            std::to_string(su) + "))REPRESENTATION_CONTEXT('',''))"
        );

        const int ac = write_raw("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
        write_raw(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#" + std::to_string(ac) +
            ")"
        );

        const int pc = write_raw("PRODUCT_CONTEXT('',#" + std::to_string(ac) + ",'mechanical')");
        const int dc = write_raw("PRODUCT_DEFINITION_CONTEXT('part definition',#" + std::to_string(ac) + ",'design')");

        return {gc, ac, pc, dc};
    }

    /// PRODUCT with its definition, its representation of the items and the SHAPE_DEFINITION_REPRESENTATION joining them; returns the
    /// product definition and the representation.
    std::pair<int, int> write_product(const std::string& name, const std::string& type, const std::vector<int>& items, const std::array<int, 4>& c) {

        const int pr = write_raw("PRODUCT('" + name + "','" + name + "','',(#" + std::to_string(c[2]) + "))");
        const int pf = write_raw("PRODUCT_DEFINITION_FORMATION('','',#" + std::to_string(pr) + ")");
        const int pd = write_raw("PRODUCT_DEFINITION('design','',#" + std::to_string(pf) + ",#" + std::to_string(c[3]) + ")");
        const int ps = write_raw("PRODUCT_DEFINITION_SHAPE('','',#" + std::to_string(pd) + ")");
        const int rp = write_raw(type + "('" + name + "'," + fmt_ref_list(items) + ",#" + std::to_string(c[0]) + ")");
        write_raw("SHAPE_DEFINITION_REPRESENTATION(#" + std::to_string(ps) + ",#" + std::to_string(rp) + ")");

        return {pd, rp};
    }

    /// Representation type of bodies: advanced B-rep when one is closed, manifold surface otherwise, plain shape without any.
    static std::string representation_type(const std::vector<int>& bodies, bool closed) {
        return bodies.empty() ? "SHAPE_REPRESENTATION" : closed ? "ADVANCED_BREP_SHAPE_REPRESENTATION" : "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
    }

    /// AP214 PRODUCT and SHAPE_DEFINITION_REPRESENTATION skeleton importers need to find the bodies; uncertainty is the sewing tolerance.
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
        write_product(name, representation_type(bodies, closed), items, c);

        if (!styled_items.empty())
            write_raw(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(''," + fmt_ref_list(styled_items) + ",#" +
                std::to_string(c[0]) + ")"
            );
    }

    /// Return the complete STEP text with header and data sections.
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

/// Write one BRep into a StepWriter: vertices, edges and surfaces once each, degenerated edges omitted, a wire of only degenerated edges as a VERTEX_LOOP.
class BRepEmitter {
    StepWriter& w; // Entity writer.
    const BRep& brep; // Brep being emitted.
    std::map<int, int> vid; // VERTEX_POINT id by vertex.
    std::map<int, int> eid; // EDGE_CURVE id by edge.
    std::map<int, int> sid; // Surface id by surface.
    std::map<int, bool> flipped; // Whether the written surface's normal runs against the brep surface's.
    int context_2d = -1; // Parameter-space context of every PCURVE.

public:

    /// Construct over a writer and the brep to emit.
    BRepEmitter(StepWriter& writer, const BRep& b) : w(writer), brep(b) {}

    /// Return the VERTEX_POINT id of a brep vertex, emitting it once.
    int vertex_id(int vi) {

        const auto it = vid.find(vi);

        if (it != vid.end())
            return it->second;

        const Point& p = brep.m_vertices[vi].point;

        return vid[vi] = w.write_raw("VERTEX_POINT('',#" + std::to_string(w.write_point(p[0], p[1], p[2])) + ")");
    }

    /// Return the curve entity id for a 3D curve (LINE, CIRCLE, ELLIPSE, or B-spline).
    int curve_id(const Curve& curve) {
        if (curve.kind() == Curve::Kind::Line)
            return w.write_raw("LINE('',#" + std::to_string(w.write_point(curve.origin()[0], curve.origin()[1], curve.origin()[2])) + ",#" +
                std::to_string(w.write_raw("VECTOR('',#" + std::to_string(w.write_direction(curve.x())) + ",1.)")) + ")");
        if (curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse)
            return w.write_raw(std::string(curve.kind() == Curve::Kind::Circle ? "CIRCLE" : "ELLIPSE") + "('',#" +
                std::to_string(w.write_axis(curve.origin(), curve.z(), curve.x())) + "," + fmt(curve.radius()) +
                (curve.kind() == Curve::Kind::Circle ? "" : "," + fmt(curve.minor())) + ")");
        return w.write_nurbs_curve(curve.nurbs());
    }

    /// Return the EDGE_CURVE id of a brep edge, emitting it once.
    int edge_id(int ei) {

        const auto it = eid.find(ei);

        if (it != eid.end())
            return it->second;

        const BRepEdge& e = brep.m_edges[ei];
        const Curve curve = brep.edge_curve(ei);
        const NurbsCurve& world = curve.nurbs();
        const bool analytic = curve.kind() == Curve::Kind::Line || curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse;
        const int c = curve_id(curve);

        if (c < 0)
            return eid[ei] = -1;

        std::vector<int> pcurves;
        bool seam = false;

        for (const BRepCurveOnSurface& pc : e.pcurves) {
            const Surface::Kind sk = brep.m_surfaces[pc.surface_index].kind();
            if (sk != Surface::Kind::Nurbs && sk != Surface::Kind::Revolution && sk != Surface::Kind::Extrusion)
                continue;
            for (int k = 0; k < 2; k++) {
                const int ci = k == 0 ? pc.curve_2d_index : pc.curve_2d_index_2;
                if (ci < 0 || (sk == Surface::Kind::Nurbs && (analytic || brep.m_curves_2d[ci].kind() != Curve::Kind::Nurbs)))
                    continue;
                NurbsCurve c2d = brep.pcurve_nurbs(pc, k == 1);
                if (!c2d.is_valid() || (analytic && c2d.degree() != 1))
                    continue;
                const double t0 = analytic ? curve.domain().first : world.domain_start();
                const double t1 = analytic ? curve.domain().second : world.domain_end();
                const int srf = surface_id(pc.surface_index);
                const int pcc = srf >= 0 && c2d.set_domain(t0, t1) ? w.write_nurbs_curve(c2d, true) : -1;

                if (pcc < 0)
                    continue;

                if (context_2d < 0)
                    context_2d = w.write_raw("(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''))");

                const int rep = w.write_raw("DEFINITIONAL_REPRESENTATION('',(#" + std::to_string(pcc) + "),#" + std::to_string(context_2d) + ")");
                pcurves.push_back(w.write_raw("PCURVE('',#" + std::to_string(srf) + ",#" + std::to_string(rep) + ")"));
                seam = seam || k == 1;
            }
        }

        const int geometry = pcurves.empty() ? c : w.write_raw(std::string(seam ? "SEAM_CURVE" : "SURFACE_CURVE") + "('',#" + std::to_string(c) + "," + fmt_ref_list(pcurves) + ",.PCURVE_S1.)");
        const int sv = vertex_id(e.start_vertex);
        const int ev = vertex_id(e.end_vertex);

        return eid[ei] = w.write_raw(
                   "EDGE_CURVE('',#" + std::to_string(sv) + ",#" + std::to_string(ev) + ",#" + std::to_string(geometry) +
                   ",.T.)"
               );
    }

    /// Return the surface id of a brep surface, emitting it once.
    int surface_id(int si) {

        const auto it = sid.find(si);

        if (it != sid.end())
            return it->second;

        const Surface& s = brep.m_surfaces[si];
        const Surface::Kind kind = s.kind();

        if (kind == Surface::Kind::Nurbs)
            return sid[si] = w.write_nurbs_surface(s.nurbs());

        if (kind == Surface::Kind::Revolution || kind == Surface::Kind::Extrusion) {
            const Curve prof = s.profile();
            const bool supported = prof.kind() == Curve::Kind::Line || prof.kind() == Curve::Kind::Circle ||
                prof.kind() == Curve::Kind::Ellipse || prof.kind() == Curve::Kind::Nurbs;
            const int pid = prof.is_valid() && supported ? curve_id(prof) : -1;
            if (pid < 0)
                return sid[si] = w.write_nurbs_surface(s.nurbs());
            const double u = 0.5 * (s.domain(0).first + s.domain(0).second) + 1e-3, v = 0.5 * (s.domain(1).first + s.domain(1).second) + 1e-3;
            if (kind == Surface::Kind::Extrusion) {
                const Surface written = Surface::extrusion(prof, s.z());
                flipped[si] = written.normal_at(u, v).dot(s.normal_at(u, v)) < 0.0;
                const int vec = w.write_raw("VECTOR('',#" + std::to_string(w.write_direction(s.z())) + ",1.)");
                return sid[si] = w.write_raw("SURFACE_OF_LINEAR_EXTRUSION('',#" + std::to_string(pid) + ",#" + std::to_string(vec) + ")");
            }
            const Vector z = s.right_handed() ? s.z() : s.z() * -1.0;
            const Surface written = Surface::revolution(s.origin(), z, prof);
            flipped[si] = written.normal_at(u, v).dot(s.normal_at(u, v)) < 0.0;
            const int ax = w.write_raw("AXIS1_PLACEMENT('',#" + std::to_string(w.write_point(s.origin()[0], s.origin()[1], s.origin()[2])) + ",#" + std::to_string(w.write_direction(z)) + ")");
            return sid[si] = w.write_raw("SURFACE_OF_REVOLUTION('',#" + std::to_string(pid) + ",#" + std::to_string(ax) + ")");
        }

        // The same surface on a right-handed placement, a cone widening along its axis; the face's sense follows the normal of what is written.
        const Vector z = kind == Surface::Kind::Cone && s.minor() < 0.0 ? s.z() * -1.0 : s.z();
        const double angle = std::abs(s.minor());
        const std::array<double, 4> any = {0.0, 1.0, 0.0, 1.0};
        const Surface written = kind == Surface::Kind::Plane ? Surface::plane(s.origin(), z, s.x(), any) : kind == Surface::Kind::Cylinder ? Surface::cylinder(s.origin(), z, s.x(), s.radius(), any)
            : kind == Surface::Kind::Cone ? Surface::cone(s.origin(), z, s.x(), s.radius(), angle, any) : kind == Surface::Kind::Sphere ? Surface::sphere(s.origin(), z, s.x(), s.radius(), any)
            : Surface::torus(s.origin(), z, s.x(), s.radius(), s.minor(), any);
        const double u = 0.5 * (s.domain(0).first + s.domain(0).second) + 1e-3, v = 0.5 * (s.domain(1).first + s.domain(1).second) + 1e-3;
        const std::pair<double, double> uv = written.closest_parameters(s.point_at(u, v));
        flipped[si] = written.normal_at(uv.first, uv.second).dot(s.normal_at(u, v)) < 0.0;
        const std::string axis = "('',#" + std::to_string(w.write_axis(s.origin(), z, s.x()));

        switch (kind) {
        case Surface::Kind::Plane: return sid[si] = w.write_raw("PLANE" + axis + ")");
        case Surface::Kind::Cylinder: return sid[si] = w.write_raw("CYLINDRICAL_SURFACE" + axis + "," + fmt(s.radius()) + ")");
        case Surface::Kind::Cone: return sid[si] = w.write_raw("CONICAL_SURFACE" + axis + "," + fmt(s.radius()) + "," + fmt(angle) + ")");
        case Surface::Kind::Sphere: return sid[si] = w.write_raw("SPHERICAL_SURFACE" + axis + "," + fmt(s.radius()) + ")");
        default: return sid[si] = w.write_raw("TOROIDAL_SURFACE" + axis + "," + fmt(s.radius()) + "," + fmt(s.minor()) + ")");
        }
    }

    /// EDGE_LOOP of the non-degenerated edges in the face's traversal order, a VERTEX_LOOP when there are none, -1 for an empty wire.
    int wire_id(const BRepRef& wire, int surface, bool reverse) {

        std::vector<int> oes;
        int any_vertex = -1;
        // The whole of a sphere or torus is bounded by seams and poles alone, each seam there and back: a VERTEX_LOOP, as its natural bounds are written.
        const Surface::Kind kind = brep.m_surfaces[surface].kind();
        std::map<int, int> uses;
        std::vector<BRepRef> edges = brep.wire_edges(wire);

        if (reverse) {
            std::reverse(edges.begin(), edges.end());
            for (BRepRef& er : edges)
                if (er.orientation == BRepOrientation::Forward || er.orientation == BRepOrientation::Reversed)
                    er.orientation = brep_reverse(er.orientation);
        }

        for (const BRepRef& er : edges)
            if (!brep.m_edges[er.index].degenerated && er.orientation != BRepOrientation::Internal && er.orientation != BRepOrientation::External)
                uses[er.index] += er.orientation == BRepOrientation::Forward ? 1 : -1;

        const bool whole = (kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus) && std::all_of(uses.begin(), uses.end(), [](const auto& use) { return use.second == 0; });

        for (const BRepRef& er : edges) {
            if (er.orientation == BRepOrientation::Internal || er.orientation == BRepOrientation::External)
                continue;

            const BRepEdge& e = brep.m_edges[er.index];

            if (any_vertex < 0)
                any_vertex = er.orientation == BRepOrientation::Reversed ? e.end_vertex : e.start_vertex;

            if (e.degenerated || whole)
                continue;

            const int ec = edge_id(er.index);

            if (ec < 0)
                continue;

            const std::string sense = er.orientation == BRepOrientation::Forward ? "T" : "F";
            oes.push_back(w.write_raw("ORIENTED_EDGE('',*,*,#" + std::to_string(ec) + ",." + sense + ".)"));
        }

        if (!oes.empty())
            return w.write_raw("EDGE_LOOP(''," + fmt_ref_list(oes) + ")");

        if (any_vertex >= 0)
            return w.write_raw("VERTEX_LOOP('',#" + std::to_string(vertex_id(any_vertex)) + ")");

        return -1;
    }

    /// Return the ADVANCED_FACE id of a brep face, emitting its bounds forward (.T.) with reversed faces' edge loops reversed in place.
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

            bounds.push_back(w.write_raw(
                std::string(wi == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "('',#" + std::to_string(loop) + ",.T.)"
            ));
        }

        if (bounds.empty())
            return -1;

        return w.write_raw(
            "ADVANCED_FACE(''," + fmt_ref_list(bounds) + ",#" + std::to_string(srf) + ",." + (forward != flipped[f.surface_index] ? "T" : "F") + ".)"
        );
    }
};

struct EmittedBody {
    std::vector<int> faces;
    bool closed = false;
    std::vector<std::vector<int>> voids;
};

/// Emitted bodies of a brep written into w: one per solid (with any void cavity shells), then standalone shells, then free faces.
static std::vector<EmittedBody> emit_brep_shells(StepWriter& w, const BRep& brep) {

    BRepEmitter em(w, brep);
    std::vector<EmittedBody> groups;
    std::vector<bool> in_shell(brep.m_faces.size(), false);
    std::vector<bool> used_shell(brep.m_shells.size(), false);

    const auto shell_faces = [&](int si, BRepOrientation shell_ori) {
        std::vector<int> ids;
        for (const BRepRef& fr : brep.m_shells[si].faces) {
            in_shell[fr.index] = true;
            const int id = em.face_id(fr.index, brep_compose(shell_ori, fr.orientation));
            if (id >= 0)
                ids.push_back(id);
        }
        return ids;
    };

    const auto shell_diag = [&](int si) {
        Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
        for (const BRepRef& fr : brep.m_shells[si].faces) {
            const Surface& s = brep.m_surfaces[brep.m_faces[fr.index].surface_index];
            if (s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus) {
                const double r = s.radius() + (s.kind() == Surface::Kind::Torus ? s.minor() : 0.0);
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], s.origin()[k] - r);
                    hi[k] = std::max(hi[k], s.origin()[k] + r);
                }
            }
            for (const BRepRef& wr : brep.m_faces[fr.index].wires)
                for (const BRepRef& er : brep.wire_edges(wr))
                    for (int vi : {brep.m_edges[er.index].start_vertex, brep.m_edges[er.index].end_vertex})
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], brep.m_vertices[vi].point[k]);
                            hi[k] = std::max(hi[k], brep.m_vertices[vi].point[k]);
                        }
        }
        return lo[0] <= hi[0] ? lo.distance(hi) : 0.0;
    };

    for (const BRepSolid& solid : brep.m_solids) {
        std::vector<BRepRef> srefs;
        for (const BRepRef& sr : solid.shells)
            if (sr.index >= 0 && sr.index < brep.shell_count()) {
                used_shell[sr.index] = true;
                srefs.push_back(sr);
            }
        if (srefs.empty())
            continue;

        size_t outer_k = 0;
        if (srefs.size() > 1) {
            double best = -1.0;
            for (size_t k = 0; k < srefs.size(); ++k) {
                const double d = shell_diag(srefs[k].index);
                if (d > best) {
                    best = d;
                    outer_k = k;
                }
            }
        }

        const BRepRef& out_sr = srefs[outer_k];
        std::vector<int> outer_ids = shell_faces(out_sr.index, out_sr.orientation);
        const bool outer_closed = brep.is_closed(out_sr.index);
        std::vector<std::vector<int>> voids;

        for (size_t k = 0; k < srefs.size(); ++k) {
            if (k == outer_k)
                continue;
            const BRepRef& vsr = srefs[k];
            if (outer_closed && brep.is_closed(vsr.index)) {
                std::vector<int> vids = shell_faces(vsr.index, brep_reverse(vsr.orientation));
                if (!vids.empty())
                    voids.push_back(std::move(vids));
            } else {
                std::vector<int> vids = shell_faces(vsr.index, vsr.orientation);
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
        std::vector<int> ids = shell_faces(si, BRepOrientation::Forward);
        if (!ids.empty())
            groups.push_back({std::move(ids), brep.is_closed(si), {}});
    }

    std::vector<int> free_ids;

    for (int fi = 0; fi < brep.face_count(); fi++) {
        const int id = in_shell[fi] ? -1 : em.face_id(fi, BRepOrientation::Forward);

        if (id >= 0)
            free_ids.push_back(id);
    }

    if (!free_ids.empty())
        groups.push_back({std::move(free_ids), false, {}});

    return groups;
}

/// Bounding-box diagonal of the vertices, 1 when there are none.
static double vertex_diagonal(const BRep& brep) {

    if (brep.m_vertices.empty())
        return 1.0;

    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);

    for (const BRepVertex& v : brep.m_vertices)
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], v.point[k]);
            hi[k] = std::max(hi[k], v.point[k]);
        }

    return lo.distance(hi);
}

/// Write the STEP text to a file; false when it cannot be written.
static bool write_step_string(const std::string& content, const std::string& filepath) {

    std::ofstream out(filepath);
    out << content;
    out.close();

    return !out.fail();
}


bool write_file_step_nurbscurves(const std::vector<NurbsCurve>& curves, const std::string& filepath) {

    StepWriter w;

    for (const NurbsCurve& nc : curves)
        w.write_nurbs_curve(nc);

    return write_step_string(w.emit(), filepath);
}

bool write_file_step_nurbssurfaces(const std::vector<NurbsSurface>& surfaces, const std::string& filepath) {

    StepWriter w;

    for (const NurbsSurface& srf : surfaces)
        w.write_nurbs_surface(srf);

    return write_step_string(w.emit(), filepath);
}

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

    w.finish_product(bodies, any_closed, brep.name.empty() ? "brep" : brep.name, vertex_diagonal(brep) * 1e-4);
    return write_step_string(w.emit(), filepath);
}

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
        if (!b)
            continue;

        const std::vector<EmittedBody> groups = emit_brep_shells(w, *b);
        diag = std::max(diag, vertex_diagonal(*b));

        const int psa = w.color_style(b->surfacecolor.r, b->surfacecolor.g, b->surfacecolor.b);

        for (const EmittedBody& group : groups) {
            const int body = w.write_body(group.faces, group.closed, group.voids);

            if (body >= 0)
                bodies.push_back(body);

            any_closed = any_closed || group.closed;

            for (int fid : group.faces)
                styled.push_back(
                    w.write_raw("STYLED_ITEM('',(#" + std::to_string(psa) + "),#" + std::to_string(fid) + ")")
                );
            for (const std::vector<int>& vf : group.voids)
                for (int fid : vf)
                    styled.push_back(
                        w.write_raw("STYLED_ITEM('',(#" + std::to_string(psa) + "),#" + std::to_string(fid) + ")")
                    );
        }
    }

    w.finish_product(bodies, any_closed, name, diag * 1e-4, styled);
    return write_step_string(w.emit(), filepath);
}

bool write_file_step_assembly(
    const std::vector<BRep>& parts,
    const std::vector<std::pair<int, Xform>>& instances,
    const std::string& name,
    const std::string& filepath
) {

    if (std::any_of(instances.begin(), instances.end(), [&](const std::pair<int, Xform>& i) { return i.first < 0 || i.first >= (int)parts.size(); }))
        return false;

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
        made.push_back(w.write_product(part.name.empty() ? "part" : part.name, StepWriter::representation_type(bodies, closed), items, c));
    }

    std::vector<int> axes = {origin};

    for (const std::pair<int, Xform>& instance : instances)
        axes.push_back(w.write_axis(instance.second));

    const auto [root, assembly] = w.write_product(name, "SHAPE_REPRESENTATION", axes, c);

    // Each instance: the part's representation related to the assembly's by the transformation from the part's origin to the
    // instance's axis, in the context of the occurrence.
    for (size_t k = 0; k < instances.size(); k++) {
        const auto [definition, representation] = made[instances[k].first];
        const int use = w.write_raw("NEXT_ASSEMBLY_USAGE_OCCURRENCE('" + std::to_string(k + 1) + "','','',#" + std::to_string(root) + ",#" +
                                    std::to_string(definition) + ",$)");
        const int shape = w.write_raw("PRODUCT_DEFINITION_SHAPE('','',#" + std::to_string(use) + ")");
        const int transform = w.write_raw("ITEM_DEFINED_TRANSFORMATION('','',#" + std::to_string(origin) + ",#" + std::to_string(axes[k + 1]) + ")");
        const int relation = w.write_raw("(REPRESENTATION_RELATIONSHIP('','',#" + std::to_string(representation) + ",#" + std::to_string(assembly) +
                                         ")REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#" + std::to_string(transform) +
                                         ")SHAPE_REPRESENTATION_RELATIONSHIP())");
        w.write_raw("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#" + std::to_string(relation) + ",#" + std::to_string(shape) + ")");
    }

    return write_step_string(w.emit(), filepath);
}

}
