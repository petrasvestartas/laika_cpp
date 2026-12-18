#include "file_step.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "closest.h"
#include "nurbs_coincidence.h"
#include "nurbs_offset.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include "fmt/core.h"
#include <fstream>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace laika_cpp {
namespace file_step {

// ═══════════════════════════════════════════════════════════════════════════
// ISO 10303-21 parser
// ═══════════════════════════════════════════════════════════════════════════
/// Kind of value a StepParam holds.
enum class StepTag {
    Ref, // Entity reference.
    Num, // Real or integer.
    Str, // Quoted string.
    Enum, // Enum literal or bare identifier; a typed value TYPE(x) keeps x in list.
    List, // Parenthesised list.
    Null, // Unset or derived value.
};

/// One parameter of an entity instance.
struct StepParam {
    StepTag tag = StepTag::Null; // Which member is set.
    int ref_id = 0; // Entity id for Ref.
    double num = 0.0; // Value for Num.
    std::string str; // Text for Str and Enum.
    std::vector<StepParam> list; // Items for List.
};

/// One TYPE(params) part of an entity instance.
struct StepSubEntity {
    std::string type; // Entity type name.
    std::vector<StepParam> params; // Parameters in file order.
};

/// One entity: a single part for a simple instance, several for a complex one.
struct StepEntity {
    std::vector<StepSubEntity> parts; // Sub-entities of the instance.

    /// Return whether any sub-entity carries type t.
    bool has(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return true;

        return false;
    }

    /// Return the first sub-entity of type t, or null.
    const StepSubEntity* find(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return &p;

        return nullptr;
    }
};

/// Entities of a parsed file by id.
struct StepFile {
    std::unordered_map<int, StepEntity> entities; // Entities by id.

    /// Return the sorted ids of every entity carrying type t.
    std::vector<int> ids_of_type(const std::string& t) const {

        std::vector<int> out;

        for (const std::pair<const int, StepEntity>& kv : entities)
            if (kv.second.has(t))
                out.push_back(kv.first);

        std::sort(out.begin(), out.end());

        return out;
    }
};

const double PI = 3.14159265358979323846; // Circle constant.
const double PI_2 = 1.5707963267948966; // Quarter turn.
const int MAX_DEPTH = 8; // Deepest list nesting parsed recursively.
const int NS = 17; // Samples per side of a surface grid.

/// Read position in a STEP text.
struct Cursor {
    std::string_view s; // Text being parsed.
    size_t p; // Current position.
    size_t end; // End of text.
};

/// Advance the cursor past whitespace.
static void skip_ws(Cursor& c) {

    while (c.p < c.end && std::isspace((unsigned char)c.s[c.p]))
        c.p++;
}

/// Advance past ch when it is next, skipping whitespace first.
static bool consume(Cursor& c, char ch) {

    skip_ws(c);

    if (c.p < c.end && c.s[c.p] == ch) {
        c.p++;

        return true;
    }

    return false;
}

/// Return whether ch can start or continue an identifier.
static bool isident(char ch) {
    return std::isupper((unsigned char)ch) || std::isdigit((unsigned char)ch) || ch == '_';
}

/// Read an optionally signed integer.
static int parse_int(Cursor& c) {

    int id = 0;

    while (c.p < c.end && std::isdigit((unsigned char)c.s[c.p]))
        id = id * 10 + (c.s[c.p++] - '0');

    return id;
}

/// Read a real, an integer or an enum literal as a double.
static double parse_number(Cursor& c) {

    const size_t start = c.p;

    if (c.p < c.end && (c.s[c.p] == '+' || c.s[c.p] == '-'))
        c.p++;

    while (c.p < c.end && (std::isdigit((unsigned char)c.s[c.p]) || c.s[c.p] == '.'))
        c.p++;

    if (c.p < c.end && (c.s[c.p] == 'e' || c.s[c.p] == 'E')) {
        size_t q = c.p + 1;

        if (q < c.end && (c.s[q] == '+' || c.s[q] == '-'))
            q++;

        if (q < c.end && std::isdigit((unsigned char)c.s[q])) {
            c.p = q;

            while (c.p < c.end && std::isdigit((unsigned char)c.s[c.p]))
                c.p++;
        }
    }

    return std::strtod(std::string(c.s.substr(start, c.p - start)).c_str(), nullptr);
}

/// Read an identifier.
static std::string parse_ident(Cursor& c) {

    const size_t start = c.p;

    while (c.p < c.end && isident(c.s[c.p]))
        c.p++;

    return std::string(c.s.substr(start, c.p - start));
}

/// Read a quoted string, unescaping doubled quotes.
static std::string parse_string(Cursor& c) {

    std::string out;
    c.p++;

    while (c.p < c.end) {
        if (c.s[c.p] != '\'') {
            out += c.s[c.p++];
            continue;
        }

        c.p++;

        if (c.p >= c.end || c.s[c.p] != '\'')
            break;

        out += '\'';
        c.p++;
    }

    return out;
}

/// Read one parameter: reference, number, string, enum, list or sub-entity.
static StepParam parse_param(Cursor& c, int depth);

/// Read a parenthesised parameter list, recursing one level deeper.
static std::vector<StepParam> parse_params(Cursor& c, int depth) {

    std::vector<StepParam> out;

    if (!consume(c, '('))
        return out;

    while (c.p < c.end) {
        skip_ws(c);

        if (c.p >= c.end || c.s[c.p] == ')')
            break;

        out.push_back(parse_param(c, depth));
        skip_ws(c);

        if (c.p < c.end && c.s[c.p] == ',')
            c.p++;
    }

    if (c.p < c.end)
        c.p++;

    return out;
}

/// Skip a parenthesised group without recursing, for lists nested deeper than MAX_DEPTH.
static void skip_list(Cursor& c) {

    int open = 0;

    while (c.p < c.end) {
        if (c.s[c.p] == '(')
            open++;

        if (c.s[c.p] == ')')
            open--;

        c.p++;

        if (open == 0)
            return;
    }
}

/// Read one parameter: reference, number, string, enum, list or sub-entity.
static StepParam parse_param(Cursor& c, int depth) {

    skip_ws(c);

    StepParam r;

    if (c.p >= c.end)
        return r;

    const char ch = c.s[c.p];

    if (ch == '#') {
        c.p++;
        r.tag = StepTag::Ref;
        r.ref_id = parse_int(c);
    } else if (ch == '$' || ch == '*') {
        c.p++;
    } else if (ch == '(') {
        r.tag = StepTag::List;

        if (depth < MAX_DEPTH)
            r.list = parse_params(c, depth + 1);
        else
            skip_list(c);
    } else if (ch == '\'') {
        r.tag = StepTag::Str;
        r.str = parse_string(c);
    } else if (ch == '.') {
        c.p++;

        const size_t start = c.p;

        while (c.p < c.end && c.s[c.p] != '.')
            c.p++;

        r.tag = StepTag::Enum;
        r.str = std::string(c.s.substr(start, c.p - start));

        if (c.p < c.end)
            c.p++;
    } else if (std::isdigit((unsigned char)ch) || ch == '-' || ch == '+') {
        r.tag = StepTag::Num;
        r.num = parse_number(c);
    } else if (std::isupper((unsigned char)ch)) {
        r.tag = StepTag::Enum;
        r.str = parse_ident(c);
        skip_ws(c);

        if (c.p < c.end && c.s[c.p] == '(')
            r.list = parse_params(c, depth + 1);
    } else {
        c.p++;
    }

    return r;
}

/// Read one TYPE(params) instance.
static StepSubEntity parse_sub_entity(Cursor& c) {

    StepSubEntity sub;
    sub.type = parse_ident(c);
    skip_ws(c);

    if (c.p < c.end && c.s[c.p] == '(')
        sub.params = parse_params(c, 0);

    return sub;
}

/// Advance past the next semicolon.
static void skip_statement(Cursor& c) {

    bool in_str = false;

    while (c.p < c.end) {
        const char ch = c.s[c.p++];

        if (ch == '\'')
            in_str = !in_str;

        if (ch == ';' && !in_str)
            return;
    }
}

/// Fill sf from the DATA sections of a STEP text: entity instances between DATA; and ENDSEC; only.
static void parse_step_string(const std::string& content, StepFile& sf) {

    Cursor c{content, 0, content.size()};
    bool data = false;

    while (c.p < c.end) {
        skip_ws(c);

        if (c.p >= c.end)
            break;

        if (c.s[c.p] != '#' || !data) {
            const std::string keyword = parse_ident(c);

            if (keyword == "DATA" || keyword == "ENDSEC")
                data = keyword == "DATA";

            skip_statement(c);
            continue;
        }

        c.p++;

        const int id = parse_int(c);

        if (!consume(c, '='))
            continue;

        skip_ws(c);

        if (c.p >= c.end)
            break;

        StepEntity ent;

        if (c.s[c.p] == '(') {
            c.p++;

            while (c.p < c.end) {
                skip_ws(c);

                if (c.p >= c.end || !std::isupper((unsigned char)c.s[c.p]))
                    break;

                ent.parts.push_back(parse_sub_entity(c));
            }

            if (!consume(c, ')')) {
                skip_statement(c);
                continue;
            }
        } else {
            ent.parts.push_back(parse_sub_entity(c));
        }

        sf.entities.emplace(id, std::move(ent));
        skip_statement(c);
    }
}

/// Remove /* */ comments outside strings from the raw text.
static std::string strip_comments(const std::string& raw) {

    std::string text;
    text.reserve(raw.size());

    size_t i = 0;
    bool in_str = false;

    while (i < raw.size()) {
        if (raw[i] == '\'')
            in_str = !in_str;

        if (!in_str && i + 1 < raw.size() && raw[i] == '/' && raw[i + 1] == '*') {
            i += 2;

            while (i + 1 < raw.size() && !(raw[i] == '*' && raw[i + 1] == '/'))
                i++;

            i += 2;
        } else {
            text += raw[i++];
        }
    }

    return text;
}

/// Read and parse a STEP file.
static StepFile parse_step_file(const std::string& filepath) {

    StepFile sf;
    std::ifstream in(filepath);

    if (!in)
        return sf;

    std::stringstream buf;
    buf << in.rdbuf();

    parse_step_string(strip_comments(buf.str()), sf);

    return sf;
}

// ═══════════════════════════════════════════════════════════════════════════
// Parameter access
// ═══════════════════════════════════════════════════════════════════════════
/// Return the first reference parameter, or -1.
static int first_ref(const std::vector<StepParam>& params) {

    for (const StepParam& p : params)
        if (p.tag == StepTag::Ref)
            return p.ref_id;

    return -1;
}

/// Return every reference parameter in order.
static std::vector<int> all_refs(const std::vector<StepParam>& params) {

    std::vector<int> out;

    for (const StepParam& p : params)
        if (p.tag == StepTag::Ref)
            out.push_back(p.ref_id);

    return out;
}

/// Return every reference inside the list parameters.
static std::vector<int> list_refs(const std::vector<StepParam>& params) {

    std::vector<int> out;

    for (const StepParam& p : params)
        for (int ref : all_refs(p.list))
            out.push_back(ref);

    return out;
}

/// Return every numeric parameter in order.
static std::vector<double> nums(const std::vector<StepParam>& params) {

    std::vector<double> out;

    for (const StepParam& p : params)
        if (p.tag == StepTag::Num)
            out.push_back(p.num);

    return out;
}

/// Return the numbers of a list parameter as integers.
static std::vector<int> int_list(const StepParam& p) {

    std::vector<int> out;

    for (double v : nums(p.list))
        out.push_back((int)v);

    return out;
}

/// Return the numbers of a list parameter.
static std::vector<double> dbl_list(const StepParam& p) {
    return nums(p.list);
}

/// Return the numbers of a list-of-lists parameter.
static std::vector<std::vector<double>> dbl_list_list(const StepParam& p) {

    std::vector<std::vector<double>> out;

    for (const StepParam& row : p.list)
        out.push_back(dbl_list(row));

    return out;
}

/// Return the references of a list-of-lists parameter.
static std::vector<std::vector<int>> ref_list_list(const StepParam& p) {

    std::vector<std::vector<int>> out;

    for (const StepParam& row : p.list)
        out.push_back(all_refs(row.list));

    return out;
}

/// Numbers of the first list parameter that holds any.
static std::vector<double> coords(const std::vector<StepParam>& params) {

    for (const StepParam& p : params) {
        const std::vector<double> out = dbl_list(p);

        if (!out.empty())
            return out;
    }

    return {};
}

/// Last enum parameter as a flag (.T. is true), fallback when there is none.
static bool last_flag(const std::vector<StepParam>& params, bool fallback) {

    bool out = fallback;

    for (const StepParam& p : params)
        if (p.tag == StepTag::Enum)
            out = p.str == "T";

    return out;
}

/// Degree, control point ids and knots of a B-spline curve entity.
struct CurveParams {
    int degree = 0; // Polynomial degree.
    std::vector<int> pt_refs; // CARTESIAN_POINT ids.
    std::vector<int> mults; // Knot multiplicities.
    std::vector<double> knots; // Distinct knot values.
};

/// Degrees, control point id grid and knots of a B-spline surface entity.
struct SurfaceParams {
    int u_deg = 0; // Degree in u.
    int v_deg = 0; // Degree in v.
    std::vector<std::vector<int>> ctrl_pts; // CARTESIAN_POINT ids, rows along u.
    std::vector<int> u_mults; // Knot multiplicities in u.
    std::vector<int> v_mults; // Knot multiplicities in v.
    std::vector<double> u_knots; // Distinct knot values in u.
    std::vector<double> v_knots; // Distinct knot values in v.
};

/// Multiplicities and values of the knots a B-spline subtype implies for n control points: clamped uniform, Bezier or uniform.
static std::pair<std::vector<int>, std::vector<double>> implicit_knots(const StepEntity& e, const std::string& kind, int degree, int n) {

    std::vector<int> mults;
    std::vector<double> knots;

    if (e.has("UNIFORM_" + kind)) {
        for (int i = 0; i < n + degree + 1; i++) {
            mults.push_back(1);
            knots.push_back(i - degree);
        }
    } else if (e.has("QUASI_UNIFORM_" + kind) || e.has("BEZIER_" + kind)) {
        const int spans = e.has("BEZIER_" + kind) ? 1 : n - degree;

        for (int i = 0; i <= spans; i++) {
            mults.push_back(i == 0 || i == spans ? degree + 1 : 1);
            knots.push_back(i);
        }
    }

    return {mults, knots};
}

/// B_SPLINE_CURVE_WITH_KNOTS parameters, simple or split across a complex instance, knots implied by a uniform, quasi-uniform or Bezier subtype; none when missing, short or empty.
static std::optional<CurveParams> curve_params(const StepEntity& e) {

    const StepSubEntity* bsc = e.find("B_SPLINE_CURVE_WITH_KNOTS");
    const StepSubEntity* base = e.find("B_SPLINE_CURVE");
    CurveParams cp;

    if (!bsc) {
        const StepSubEntity* simple = base ? base : e.find("QUASI_UNIFORM_CURVE");

        if (!simple)
            simple = e.find("BEZIER_CURVE");

        if (!simple)
            simple = e.find("UNIFORM_CURVE");

        const size_t at = base ? 0 : 1;

        if (!simple || simple->params.size() < at + 2)
            return std::nullopt;

        cp.degree = (int)simple->params[at].num;
        cp.pt_refs = all_refs(simple->params[at + 1].list);
        std::tie(cp.mults, cp.knots) = implicit_knots(e, "CURVE", cp.degree, (int)cp.pt_refs.size());
    } else if (!base) {
        const std::vector<StepParam>& pp = bsc->params;

        if (pp.size() < 8)
            return std::nullopt;

        cp.degree = (int)pp[1].num;
        cp.pt_refs = all_refs(pp[2].list);
        cp.mults = int_list(pp[6]);
        cp.knots = dbl_list(pp[7]);
    } else {
        const std::vector<StepParam>& bp = base->params;
        const std::vector<StepParam>& kp = bsc->params;

        if (bp.size() < 2 || kp.size() < 2)
            return std::nullopt;

        cp.degree = (int)bp[0].num;
        cp.pt_refs = all_refs(bp[1].list);
        cp.mults = int_list(kp[0]);
        cp.knots = dbl_list(kp[1]);
    }

    if (cp.pt_refs.empty() || cp.mults.empty() || cp.knots.empty())
        return std::nullopt;

    return cp;
}

/// B_SPLINE_SURFACE_WITH_KNOTS parameters, simple or split across a complex instance, knots implied by a uniform, quasi-uniform or Bezier subtype; none when missing, short or empty.
static std::optional<SurfaceParams> surface_params(const StepEntity& e) {

    const StepSubEntity* bss = e.find("B_SPLINE_SURFACE_WITH_KNOTS");
    const StepSubEntity* base = e.find("B_SPLINE_SURFACE");
    SurfaceParams sp;

    if (!bss) {
        const StepSubEntity* simple = base ? base : e.find("QUASI_UNIFORM_SURFACE");

        if (!simple)
            simple = e.find("BEZIER_SURFACE");

        if (!simple)
            simple = e.find("UNIFORM_SURFACE");

        const size_t at = base ? 0 : 1;

        if (!simple || simple->params.size() < at + 3)
            return std::nullopt;

        sp.u_deg = (int)simple->params[at].num;
        sp.v_deg = (int)simple->params[at + 1].num;
        sp.ctrl_pts = ref_list_list(simple->params[at + 2]);

        if (sp.ctrl_pts.empty())
            return std::nullopt;

        std::tie(sp.u_mults, sp.u_knots) = implicit_knots(e, "SURFACE", sp.u_deg, (int)sp.ctrl_pts.size());
        std::tie(sp.v_mults, sp.v_knots) = implicit_knots(e, "SURFACE", sp.v_deg, (int)sp.ctrl_pts[0].size());
    } else if (!base) {
        const std::vector<StepParam>& pp = bss->params;

        if (pp.size() < 12)
            return std::nullopt;

        sp.u_deg = (int)pp[1].num;
        sp.v_deg = (int)pp[2].num;
        sp.ctrl_pts = ref_list_list(pp[3]);
        sp.u_mults = int_list(pp[8]);
        sp.v_mults = int_list(pp[9]);
        sp.u_knots = dbl_list(pp[10]);
        sp.v_knots = dbl_list(pp[11]);
    } else {
        const std::vector<StepParam>& bp = base->params;
        const std::vector<StepParam>& kp = bss->params;

        if (bp.size() < 3 || kp.size() < 4)
            return std::nullopt;

        sp.u_deg = (int)bp[0].num;
        sp.v_deg = (int)bp[1].num;
        sp.ctrl_pts = ref_list_list(bp[2]);
        sp.u_mults = int_list(kp[0]);
        sp.v_mults = int_list(kp[1]);
        sp.u_knots = dbl_list(kp[2]);
        sp.v_knots = dbl_list(kp[3]);
    }

    if (sp.ctrl_pts.empty() || sp.ctrl_pts[0].empty() || sp.u_mults.empty() || sp.v_mults.empty())
        return std::nullopt;

    return sp;
}

// ═══════════════════════════════════════════════════════════════════════════
// Knot utilities
// ═══════════════════════════════════════════════════════════════════════════
/// Repeat each knot value by its multiplicity.
static std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults) {

    std::vector<double> flat;

    for (size_t i = 0; i < vals.size() && i < mults.size(); i++)
        for (int j = 0; j < mults[i]; j++)
            flat.push_back(vals[i]);

    return flat;
}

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

/// Drop the two clamped end knots of a full knot vector.
static std::vector<double> internal_from_full(const std::vector<double>& full) {

    if (full.size() < 2)
        return full;

    return std::vector<double>(full.begin() + 1, full.end() - 1);
}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic geometry
// ═══════════════════════════════════════════════════════════════════════════
/// Orthonormal frame of an AXIS2_PLACEMENT_3D.
struct Axis2 {
    Point origin = Point(0, 0, 0); // Frame origin.
    Vector ax = Vector(1, 0, 0); // Frame x axis.
    Vector ay = Vector(0, 1, 0); // Frame y axis.
    Vector az = Vector(0, 0, 1); // Frame z axis.
    bool ok = false; // Whether the frame was read.
};

/// Affine parameter projector of a plane or a bilinear patch.
struct Proj {
    int kind = 0; // 0 none, 1 affine.
    Axis2 a; // Surface frame.
    double u0 = 0.0;
    double v0 = 0.0;
};

/// Analytic surface of a face.
struct AnFace {
    int kind = 0; // 2 cylinder, 3 cone, 4 sphere, 5 torus.
    Axis2 a; // Surface frame.
    double radius = 0.0; // Main radius.
    double r2 = 0.0; // Cone semi-angle or torus minor radius.
};

/// Return the point at local coordinates in the axis frame.
static Point axis_point(const Axis2& a, double lx, double ly, double lz) {
    return a.origin + a.ax * lx + a.ay * ly + a.az * lz;
}

/// Return the angle of pt around the axis in radians.
static double angle_of(const Axis2& a, const Point& pt) {

    const Vector d = pt - a.origin;

    return std::atan2(d.dot(a.ay), d.dot(a.ax));
}

/// Parameter within one quarter-arc rational span (w = sqrt(2)/2) whose angle is theta.
static double arc_param_of_angle(double theta) {

    if (theta <= 0)
        return 0.0;

    if (theta >= PI_2)
        return 1.0;

    const double w = std::sqrt(2.0) / 2.0;
    double tau = theta / PI_2;

    for (int it = 0; it < 8; it++) {
        const double o = 1.0 - tau;
        const double x = o * o + 2 * w * tau * o;
        const double y = 2 * w * tau * o + tau * tau;
        const double dx = -2 * o + 2 * w * (1 - 2 * tau);
        const double dy = 2 * w * (1 - 2 * tau) + 2 * tau;
        const double f = std::atan2(y, x) - theta;
        const double df = (x * dy - y * dx) / std::max(x * x + y * y, 1e-30);

        if (std::abs(df) < 1e-30)
            break;

        const double step = f / df;
        tau = std::clamp(tau - step, 0.0, 1.0);

        if (std::abs(step) < 1e-15)
            break;
    }

    return tau;
}

/// Chart coordinate of an angle: quarter-arc spans counted from quarter q0, corrected for the projective span parameterization.
static double chart_u_of_angle(double ang, int q0) {

    const double q = ang / PI_2 - q0;
    const double spanf = std::floor(q + 1e-12);

    return spanf + arc_param_of_angle((q - spanf) * PI_2);
}

/// Angle of a chart coordinate, the inverse of chart_u_of_angle.
static double angle_of_chart_u(double u, int q0) {

    const double spanf = std::floor(u);
    const double t = u - spanf;
    const double side = std::sqrt(2.0) * t * (1.0 - t);

    return (q0 + spanf) * PI_2 + std::atan2(t * t + side, (1.0 - t) * (1.0 - t) + side);
}

/// Cos, sin and weight of the quarter-arc chart nodes from quarter q0: even nodes on the arc, odd nodes at the tangent corners.
static std::tuple<std::vector<double>, std::vector<double>, std::vector<double>> arc_nodes(double q0, int nspans) {

    const int n = 2 * nspans + 1;
    std::vector<double> ca(n);
    std::vector<double> sa(n);
    std::vector<double> cw(n);

    for (int i = 0; i < n; i++) {
        const bool mid = i % 2 == 1;
        const double a0 = (q0 + i / 2) * PI_2;
        const double a1 = (q0 + i / 2 + 1) * PI_2;
        ca[i] = mid ? std::cos(a0) + std::cos(a1) : std::cos(a0);
        sa[i] = mid ? std::sin(a0) + std::sin(a1) : std::sin(a0);
        cw[i] = mid ? std::sqrt(2.0) / 2.0 : 1.0;
    }

    return {ca, sa, cw};
}

/// Integer knots of nspans quarter arcs: 0, 0, 1, 1, ..., nspans, nspans.
static std::vector<double> quarter_knots(int nspans) {

    std::vector<double> knots = {0.0, 0.0};

    for (int s = 1; s < nspans; s++) {
        knots.push_back(s);
        knots.push_back(s);
    }

    knots.push_back(nspans);
    knots.push_back(nspans);

    return knots;
}

/// Canonical (s, t) of a 3D point; radial_ok is false at a pole or apex and within 1e-7 of it, where the angle means nothing.
static std::tuple<double, double, bool> an_st_of(const AnFace& an, const Point& p) {

    const Vector d = p - an.a.origin;
    const double x = d.dot(an.a.ax);
    const double y = d.dot(an.a.ay);
    const double z = d.dot(an.a.az);
    const double rho = std::sqrt(x * x + y * y);
    const double s = std::atan2(y, x);
    const bool radial_ok = rho > 1e-7;

    if (an.kind == 2)
        return {s, z, radial_ok};

    // The foot on the generator through the point (ElSLib::ConeParameters), so a point off the cone keeps its distance; past the apex the generator runs on the opposite side.
    if (an.kind == 3) {
        const double sa = std::sin(an.r2);
        const double ca = std::cos(an.r2);
        const bool beyond = std::abs((-rho - an.radius) * ca - z * sa) < std::abs((rho - an.radius) * ca - z * sa);

        return {beyond ? s + PI : s, ((beyond ? -rho : rho) - an.radius) * sa + z * ca, radial_ok};
    }

    if (an.kind == 4)
        return {s, std::atan2(z, rho), radial_ok};

    // A spindle torus (minor radius beyond the major one) also reaches a point from the opposite side of the axis.
    const double outer = std::abs((rho - an.radius) * (rho - an.radius) + z * z - an.r2 * an.r2);
    const double inner = std::abs((rho + an.radius) * (rho + an.radius) + z * z - an.r2 * an.r2);

    if (inner < outer)
        return {s + PI, std::atan2(z, -rho - an.radius), radial_ok};

    return {s, std::atan2(z, rho - an.radius), radial_ok};
}

/// Evaluate the analytic surface at chart parameters s, t.
static Point an_eval(const AnFace& an, double s, double t) {

    const double cs = std::cos(s);
    const double sn = std::sin(s);

    if (an.kind == 2)
        return axis_point(an.a, an.radius * cs, an.radius * sn, t);

    if (an.kind == 3) {
        const double r = an.radius + t * std::sin(an.r2);

        return axis_point(an.a, r * cs, r * sn, t * std::cos(an.r2));
    }

    const double ct = std::cos(t);
    const double st = std::sin(t);

    if (an.kind == 4)
        return axis_point(an.a, an.radius * ct * cs, an.radius * ct * sn, an.radius * st);

    const double r = an.radius + an.r2 * ct;

    return axis_point(an.a, r * cs, r * sn, an.r2 * st);
}

/// ShapeAnalysis_Surface::IsDegenerated(P3d, preci): the apex of a cone, a pole of a sphere or a point where a torus meets its axis lies within preci of p.
static bool an_pole_near(const AnFace& an, const Point& p, double preci) {

    std::vector<double> ts;

    if (an.kind == 3 && std::sin(an.r2) != 0.0)
        ts = {-an.radius / std::sin(an.r2)};
    else if (an.kind == 4)
        ts = {-PI_2, PI_2};
    else if (an.kind == 5 && std::abs(an.radius) <= std::abs(an.r2))
        ts = {-std::acos(-an.radius / an.r2), std::acos(-an.radius / an.r2)};

    return std::any_of(ts.begin(), ts.end(), [&](double t) { return an_eval(an, 0.0, t).distance(p) <= preci; });
}

/// Kernel NURBS window of an analytic surface: nsu quarter arcs from quarter su0 in u; v is linear on [t0, t1] for cylinder and cone, nsv quarter arcs from sv0 for sphere and torus.
static NurbsSurface build_analytic_nurbs(const AnFace& an, int su0, int nsu, double t0, double t1, int sv0, int nsv) {

    std::vector<double> ca;
    std::vector<double> sa;
    std::vector<double> cw;
    std::tie(ca, sa, cw) = arc_nodes(su0, nsu);

    const int nu = 2 * nsu + 1;

    if (an.kind == 2 || an.kind == 3) {
        NurbsSurface srf(3, true, 3, 2, nu, 2);
        srf.m_nurbsknot[0] = quarter_knots(nsu);
        srf.m_nurbsknot[1] = {t0, t1};

        for (int j = 0; j < 2; j++) {
            const double t = j == 0 ? t0 : t1;
            const double r = an.kind == 2 ? an.radius : an.radius + t * std::sin(an.r2);
            const double z = an.kind == 2 ? t : t * std::cos(an.r2);

            for (int i = 0; i < nu; i++) {
                const Point p = axis_point(an.a, r * ca[i], r * sa[i], z);

                if (!srf.set_cv_4d(i, j, cw[i] * p[0], cw[i] * p[1], cw[i] * p[2], cw[i]))
                    return NurbsSurface();
            }
        }

        return srf;
    }

    std::vector<double> cb;
    std::vector<double> sb;
    std::vector<double> vw;
    std::tie(cb, sb, vw) = arc_nodes(sv0, nsv);

    const int nv = 2 * nsv + 1;
    NurbsSurface srf(3, true, 3, 3, nu, nv);
    srf.m_nurbsknot[0] = quarter_knots(nsu);
    srf.m_nurbsknot[1] = quarter_knots(nsv);

    for (int j = 0; j < nv; j++) {
        const double r = an.kind == 4 ? an.radius * cb[j] : an.radius + an.r2 * cb[j];
        const double z = an.kind == 4 ? an.radius * sb[j] : an.r2 * sb[j];

        for (int i = 0; i < nu; i++) {
            const Point p = axis_point(an.a, r * ca[i], r * sa[i], z);
            const double wij = cw[i] * vw[j];

            if (!srf.set_cv_4d(i, j, wij * p[0], wij * p[1], wij * p[2], wij))
                return NurbsSurface();
        }
    }

    return srf;
}

/// Bilinear patch of the plane with axis a over [u0, u1] x [v0, v1].
static NurbsSurface plane_surface(const Axis2& a, double u0, double u1, double v0, double v1) {

    NurbsSurface out(3, false, 2, 2, 2, 2);
    out.m_nurbsknot[0] = {u0, u1};
    out.m_nurbsknot[1] = {v0, v1};

    const bool ok = out.set_cv(0, 0, axis_point(a, u0, v0, 0.0)) && out.set_cv(0, 1, axis_point(a, u0, v1, 0.0)) &&
        out.set_cv(1, 0, axis_point(a, u1, v0, 0.0)) && out.set_cv(1, 1, axis_point(a, u1, v1, 0.0));

    return ok ? out : NurbsSurface();
}

/// Parameter-space image of a 3D point under an affine projector.
static std::pair<double, double> project(const Proj& pr, const Point& pt) {

    const Vector d = pt - pr.a.origin;

    return {pr.u0 + d.dot(pr.a.ax), pr.v0 + d.dot(pr.a.ay)};
}

/// Require an exact Cartesian parallelogram before proposing an affine inverse.
static bool affine_patch_frame(const NurbsSurface& srf, Point& origin, Vector& eu, Vector& ev) {
    if (!srf.is_valid() || srf.dimension() != 3 || srf.degree(0) != 1 || srf.degree(1) != 1 ||
        srf.cv_count(0) != 2 || srf.cv_count(1) != 2)
        return false;
    const double weight = srf.weight(0, 0);
    if (!(weight > 0.0) || !std::isfinite(weight))
        return false;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            double x, y, z, w;
            if (!srf.get_cv_4d(i, j, x, y, z, w) || w != weight)
                return false;
            const Point point = srf.get_cv(i, j);
            const double homogeneous[3] = {x, y, z};
            for (int d = 0; d < 3; ++d)
                if (!nurbs_coincidence::exact_products_equal(point[d], w, homogeneous[d], 1.0))
                    return false;
        }
    origin = srf.get_cv(0, 0);
    const Point pu = srf.get_cv(1, 0), pv = srf.get_cv(0, 1), opposite = srf.get_cv(1, 1);
    for (int d = 0; d < 3; ++d) {
        double upper;
        if (!nurbs_coincidence::exact_difference(pu[d], origin[d], eu[d]) ||
            !nurbs_coincidence::exact_difference(pv[d], origin[d], ev[d]) ||
            !nurbs_coincidence::exact_difference(opposite[d], pu[d], upper) || upper != ev[d])
            return false;
    }
    return true;
}

/// Raw-chart Gram dual; the rounded inverse remains a proposal checked on each edge.
static Proj bilinear_projector(const NurbsSurface& srf) {
    Proj pr;
    Vector eu, ev;
    if (!affine_patch_frame(srf, pr.a.origin, eu, ev))
        return pr;
    const auto u = srf.domain(0), v = srf.domain(1);
    const double du = u.second - u.first, dv = v.second - v.first;
    if (!std::isfinite(u.first) || !std::isfinite(v.first) || !std::isfinite(du) ||
        !std::isfinite(dv) || !(du > 0.0) || !(dv > 0.0))
        return pr;
    nurbs_interval::Interval uu, vv, uv;
    for (int d = 0; d < 3; ++d) {
        uu = uu + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(eu[d]);
        vv = vv + nurbs_interval::Interval(ev[d]) * nurbs_interval::Interval(ev[d]);
        uv = uv + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(ev[d]);
    }
    const auto determinant = uu * vv - uv * uv;
    const double eu2 = eu.dot(eu), ev2 = ev.dot(ev), cross = eu.dot(ev);
    const double det = std::fma(eu2, ev2, -cross * cross);
    if (!nurbs_interval::finite(determinant) || !(determinant.lo > 0.0) ||
        !std::isfinite(det) || !(det > 0.0))
        return pr;
    pr.a.ax = (eu * ev2 - ev * cross) * (du / det);
    pr.a.ay = (ev * eu2 - eu * cross) * (dv / det);
    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(pr.a.ax[d]) || !std::isfinite(pr.a.ay[d]))
            return Proj();
    pr.u0 = u.first;
    pr.v0 = v.first;
    pr.kind = 1;
    pr.a.ok = true;
    return pr;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curve helpers
// ═══════════════════════════════════════════════════════════════════════════
/// n points evenly spaced in parameter over the curve domain.
static std::vector<Point> sample_nurbs(const NurbsCurve& nc, int n) {

    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(tmin, tmax) = nc.domain();

    std::vector<Point> pts;

    for (int i = 0; i < n; i++)
        pts.push_back(nc.point_at(n > 1 ? tmin + (tmax - tmin) * i / (n - 1) : tmin));

    return pts;
}

/// Degree-1 curve through the points with integer knots, dim 2 or 3; invalid for fewer than two points.
static NurbsCurve polyline_nurbs(const std::vector<Point>& pts, int dim) {

    const int n = (int)pts.size();

    if (n < 2)
        return NurbsCurve();

    NurbsCurve nc(dim, false, 2, n);

    for (int i = 0; i < n; i++) {
        nc.m_nurbsknot[i] = (double)i;

        if (!nc.set_cv(i, pts[i]))
            return NurbsCurve();
    }

    return nc;
}

/// Exact rational arc on the circle (axis a, radius rad) or the ellipse (radii rad, rad2) from vs to ve, the full curve when they coincide.
static NurbsCurve circle_nurbs(const Axis2& a, double rad, const Point& vs, const Point& ve,
                               int requested_spans = 0, bool force_open = false, double rad2 = 0.0) {

    const double ry = rad2 > 0.0 ? rad2 : rad;
    const auto angle = [&](const Point& p) { return std::atan2((p - a.origin).dot(a.ay) / ry, (p - a.origin).dot(a.ax) / rad); };
    const double sa = angle(vs);
    double ea = angle(ve);

    if (force_open && ea == sa)
        return NurbsCurve(); // Distinct Cartesian trims with unresolved angular extent.

    if (!force_open && vs.distance(ve) < 1e-10)
        ea = sa + 2.0 * PI;
    else if (ea <= sa)
        ea += 2.0 * PI;

    const double span = ea - sa;
    const int ns = requested_spans > 0 ? requested_spans : std::max(1, (int)std::ceil(std::abs(span) / PI_2));
    if (ns < 1 || !(span > 0) || !(span / ns < PI))
        return NurbsCurve();
    const int n_cp = 2 * ns + 1;
    const double wm = std::cos(span / (2.0 * ns));
    NurbsCurve crv(3, true, 3, n_cp);
    crv.m_nurbsknot[0] = sa;
    crv.m_nurbsknot[1] = sa;

    for (int s = 1; s < ns; s++) {
        crv.m_nurbsknot[2 * s] = sa + s * span / ns;
        crv.m_nurbsknot[2 * s + 1] = sa + s * span / ns;
    }

    crv.m_nurbsknot[2 * ns] = ea;
    crv.m_nurbsknot[2 * ns + 1] = ea;

    for (int i = 0; i < n_cp; i++) {
        const bool mid = i % 2 == 1;
        const double ang = sa + (i / 2 + (mid ? 0.5 : 0.0)) * span / ns;
        const double w = mid ? wm : 1.0;
        const Point p = a.origin + (a.ax * (rad * std::cos(ang)) + a.ay * (ry * std::sin(ang))) * (1.0 / (mid ? wm : 1.0));

        if (!crv.set_cv_4d(i, w * p[0], w * p[1], w * p[2], w))
            return NurbsCurve();
    }

    return crv;
}

/// Exact polynomial arc of the parabola (axis a, focal distance focal) from vs to ve.
static NurbsCurve parabola_nurbs(const Axis2& a, double focal, const Point& vs, const Point& ve) {

    Curve p = Curve::parabola(a.origin, a.ax, a.ay, focal, -1.0, 1.0);
    double t0 = p.closest_parameter(vs), t1 = p.closest_parameter(ve);

    if (!std::isfinite(t0 + t1) || t0 == t1)
        return NurbsCurve();

    if (t0 > t1) {
        p.reverse();
        t0 = -t0;
        t1 = -t1;
    }

    return p.set_domain(t0, t1) ? p.nurbs() : NurbsCurve();
}

/// Exact rational arc of the hyperbola (axis a, semi-axes ra, rb) from vs to ve: one conic span, weight cosh of half the parameter span.
static NurbsCurve hyperbola_nurbs(const Axis2& a, double ra, double rb, const Point& vs, const Point& ve) {

    const double t0 = std::asinh((vs - a.origin).dot(a.ay) / rb);
    const double t1 = std::asinh((ve - a.origin).dot(a.ay) / rb);
    const double h = 0.5 * (t1 - t0);
    const double w = std::cosh(h);
    const Point m = a.origin + (a.ax * (ra * std::cosh(t0 + h)) + a.ay * (rb * std::sinh(t0 + h))) * (1.0 / w);
    NurbsCurve crv(3, true, 3, 3);
    crv.m_nurbsknot = {0, 0, 1, 1};

    if (!(h != 0.0) || !crv.set_cv_4d(0, vs[0], vs[1], vs[2], 1.0) || !crv.set_cv_4d(1, w * m[0], w * m[1], w * m[2], w) ||
        !crv.set_cv_4d(2, ve[0], ve[1], ve[2], 1.0))
        return NurbsCurve();

    return crv;
}

/// Degree-1 pcurve from (u0, v0) to (u1, v1).
static NurbsCurve uv_line(double u0, double v0, double u1, double v1) {
    return NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)});
}

/// Exact pcurve of a 3D curve under an affine projector: control points map one to one, weights unchanged.
static NurbsCurve exact_pcurve(const Proj& proj, const NurbsCurve& c3) {

    if (proj.kind != 1 || !c3.is_valid() || c3.cv_count() < 2)
        return NurbsCurve();

    NurbsCurve p2(3, c3.is_rational(), c3.order(), c3.cv_count());
    p2.m_nurbsknot = c3.m_nurbsknot;

    for (int ci = 0; ci < c3.cv_count(); ci++) {
        double wx = 0.0;
        double wy = 0.0;
        double wz = 0.0;
        double w = 0.0;
        std::tie(wx, wy, wz, w) = c3.get_cv_4d(ci);

        if (std::abs(w) < 1e-300)
            return NurbsCurve();

        double u = 0.0;
        double v = 0.0;
        std::tie(u, v) = project(proj, Point(wx / w, wy / w, wz / w));

        if (!p2.set_cv_4d(ci, u * w, v * w, 0.0, w))
            return NurbsCurve();
    }

    return p2.is_valid() ? p2 : NurbsCurve();
}

// ═══════════════════════════════════════════════════════════════════════════
// Surface grid
// ═══════════════════════════════════════════════════════════════════════════
/// ns x ns surface points over the domain, row-major with u slowest.
static std::vector<Point> surface_grid(const NurbsSurface& srf, int ns) {

    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = srf.domain(0);
    std::tie(v0, v1) = srf.domain(1);

    std::vector<Point> grid;

    for (int i = 0; i < ns; i++)
        for (int j = 0; j < ns; j++)
            grid.push_back(Point(srf.point(u0 + (u1 - u0) * i / (ns - 1), v0 + (v1 - v0) * j / (ns - 1))));

    return grid;
}

/// Return the largest distance from the first grid point.
static double grid_scale(const std::vector<Point>& grid) {

    double scale = 0.0;

    for (const Point& p : grid)
        scale = std::max(scale, p.distance(grid[0]));

    return scale;
}

/// True when the first and last row (along_u) or column coincide within tol.
static bool grid_closed(const std::vector<Point>& grid, int ns, double tol, bool along_u) {

    for (int k = 0; k < ns; k++) {
        const Point& a = along_u ? grid[k] : grid[k * ns];
        const Point& b = along_u ? grid[(ns - 1) * ns + k] : grid[k * ns + ns - 1];

        if (a.distance(b) > tol)
            return false;
    }

    return true;
}

/// True when column j collapses to one point (a pole or apex).
static bool grid_degenerate(const std::vector<Point>& grid, int ns, double tol, int j) {

    for (int k = 1; k < ns; k++)
        if (grid[k * ns + j].distance(grid[j]) > tol)
            return false;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// StepReader
// ═══════════════════════════════════════════════════════════════════════════
/// Entity access over a parsed file with points, directions and frames cached by id.
class StepReader {
    const StepFile& sf; // Parsed file.
    std::unordered_map<int, Point> pt_cache; // Points by id.
    std::unordered_map<int, Vector> dir_cache; // Directions by id.
    std::unordered_map<int, Axis2> ax_cache; // Frames by id.
    std::unordered_map<int, NurbsSurface> offset_srf_cache; // Offset B-spline surfaces by id.
    mutable std::optional<double> file_uncertainty; // uncertainty(), found once.

public:

    /// Construct over a parsed file.
    explicit StepReader(const StepFile& s) : sf(s) {}

    /// Numeric value of a *_MEASURE_WITH_UNIT parameter, typed or bare.
    static std::vector<double> measure_nums(const StepSubEntity* sub) {

        if (!sub || sub->params.empty())
            return {};

        const std::vector<double> direct = nums(sub->params);

        return direct.empty() ? nums(sub->params[0].list) : direct;
    }

    /// Radians per plane angle unit of the first GLOBAL_UNIT_ASSIGNED_CONTEXT (or standalone PLANE_ANGLE_UNIT, or degree cones in unitless pre-standard files).
    double angle_unit() const {

        const auto unit_factor = [&](int unit) -> std::optional<double> {
            const StepEntity* u = get(unit);

            if (!u || !u->has("PLANE_ANGLE_UNIT"))
                return std::nullopt;

            const StepSubEntity* conversion = u->find("CONVERSION_BASED_UNIT");
            const StepEntity* measure = conversion ? get(first_ref(conversion->params)) : nullptr;
            const StepSubEntity* with_unit = measure ? measure->find("PLANE_ANGLE_MEASURE_WITH_UNIT") : nullptr;
            const std::vector<double> factor = measure_nums(with_unit);

            return factor.empty() ? 1.0 : factor[0];
        };

        for (int id : sf.ids_of_type("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
            for (int unit : list_refs(get(id)->find("GLOBAL_UNIT_ASSIGNED_CONTEXT")->params))
                if (const auto f = unit_factor(unit))
                    return *f;

        for (int unit : sf.ids_of_type("PLANE_ANGLE_UNIT"))
            if (const auto f = unit_factor(unit))
                return *f;

        for (int id : sf.ids_of_type("CONICAL_SURFACE")) {
            const StepSubEntity* cone = get(id)->find("CONICAL_SURFACE");
            const std::vector<double> rr = cone ? nums(cone->params) : std::vector<double>();

            if (rr.size() > 1 && std::abs(rr[1]) >= PI_2 && std::abs(rr[1]) < 90.0)
                return PI / 180.0;
        }

        return 1.0;
    }

    /// Length of the first UNCERTAINTY_MEASURE_WITH_UNIT, else 0.
    double uncertainty() const {

        if (file_uncertainty)
            return *file_uncertainty;

        file_uncertainty = 0.0;

        for (int id : sf.ids_of_type("UNCERTAINTY_MEASURE_WITH_UNIT")) {
            const std::vector<double> value = measure_nums(get(id)->find("UNCERTAINTY_MEASURE_WITH_UNIT"));

            if (!value.empty())
                return *(file_uncertainty = value[0]);
        }

        return 0.0;
    }

    /// Return the entity with this id, or null.
    const StepEntity* get(int id) const {

        const auto it = sf.entities.find(id);

        return it == sf.entities.end() ? nullptr : &it->second;
    }

    /// Read a CARTESIAN_POINT, caching by id.
    Point get_point(int id) {

        const auto it = pt_cache.find(id);

        if (it != pt_cache.end())
            return it->second;

        Point pt(0, 0, 0);
        const StepEntity* e = get(id);
        const StepSubEntity* sub = e ? e->find("CARTESIAN_POINT") : nullptr;
        const std::vector<double> c = sub ? coords(sub->params) : std::vector<double>();

        if (c.size() >= 3)
            pt = Point(c[0], c[1], c[2]);
        else if (c.size() == 2)
            pt = Point(c[0], c[1], 0.0);

        return pt_cache[id] = pt;
    }

    /// Read the CARTESIAN_POINT of a VERTEX_POINT, none when missing.
    std::optional<Point> get_vertex_point(int id) {

        const StepEntity* e = get(id);
        const StepSubEntity* sub = e ? e->find("VERTEX_POINT") : nullptr;
        const int ref = sub ? first_ref(sub->params) : -1;

        if (ref < 0)
            return std::nullopt;

        return get_point(ref);
    }

    /// Read a DIRECTION as a unit vector, caching by id.
    Vector get_direction(int id) {

        const auto it = dir_cache.find(id);

        if (it != dir_cache.end())
            return it->second;

        Vector v(0, 0, 1);
        const StepEntity* e = get(id);
        const StepSubEntity* sub = e ? e->find("DIRECTION") : nullptr;
        const std::vector<double> c = sub ? coords(sub->params) : std::vector<double>();

        if (c.size() >= 3)
            v = Vector(c[0], c[1], c[2]);

        return dir_cache[id] = v;
    }

    /// AXIS2_PLACEMENT_3D as an orthonormal frame: az normalized, ax made orthogonal to it, ay = az x ax.
    Axis2 get_axis2(int id) {

        const auto it = ax_cache.find(id);

        if (it != ax_cache.end())
            return it->second;

        Axis2 a;
        const StepEntity* e = get(id);
        const StepSubEntity* sub = e ? e->find("AXIS2_PLACEMENT_3D") : nullptr;
        const std::vector<int> refs = sub ? all_refs(sub->params) : std::vector<int>();

        if (refs.empty())
            return ax_cache[id] = a;

        a.origin = get_point(refs[0]);
        a.az = refs.size() > 1 ? get_direction(refs[1]) : Vector(0, 0, 1);

        const double ln = a.az.magnitude();

        if (ln > 1e-12)
            a.az = a.az * (1.0 / ln);

        if (refs.size() > 2)
            a.ax = get_direction(refs[2]);
        else {
            // No reference direction: the X gp_Ax2(P, V) takes, so angles start where OCCT's do.
            const double x = a.az[0], y = a.az[1], z = a.az[2], ax = std::abs(x), ay = std::abs(y), az = std::abs(z);
            a.ax = ay <= ax && ay <= az ? (ax > az ? Vector(-z, 0, x) : Vector(z, 0, -x)) : ax <= ay && ax <= az ? (ay > az ? Vector(0, -z, y) : Vector(0, z, -y)) : ax > ay ? Vector(-y, x, 0) : Vector(y, -x, 0);
        }

        a.ax = a.ax - a.az * a.ax.dot(a.az);

        const double xn = a.ax.magnitude();

        if (xn > 1e-12)
            a.ax = a.ax * (1.0 / xn);

        a.ay = a.az.cross(a.ax);
        a.ok = true;

        return ax_cache[id] = a;
    }

    /// B_SPLINE_CURVE_WITH_KNOTS, simple or complex with RATIONAL_B_SPLINE_CURVE; invalid when malformed.
    NurbsCurve get_nurbs_curve(int id) {

        const StepEntity* e = get(id);
        const std::optional<CurveParams> cp = e ? curve_params(*e) : std::nullopt;

        if (!cp)
            return NurbsCurve();

        const int order = cp->degree + 1;
        std::vector<double> full = expand_knots(cp->knots, cp->mults);

        if (full.size() != cp->pt_refs.size() + order)
            return NurbsCurve();

        // StepToGeom::MakeBSplineCurve: an end knot's multiplicity above the order is dropped with the poles it holds.
        const int head = std::max(0, (int)std::count(full.begin(), full.end(), full.front()) - order);
        const int tail = std::max(0, (int)std::count(full.begin(), full.end(), full.back()) - order);
        const int cv_count = (int)cp->pt_refs.size() - head - tail;

        if (cv_count < order)
            return NurbsCurve();

        full = std::vector<double>(full.begin() + head, full.end() - tail);

        const std::vector<double> internal = internal_from_full(full);
        const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_CURVE");
        const bool is_rat = rat != nullptr;
        const std::vector<double> weights =
            is_rat && !rat->params.empty() ? dbl_list(rat->params[0]) : std::vector<double>();

        NurbsCurve nc(3, is_rat, order, cv_count);

        if (nc.m_nurbsknot.size() != internal.size())
            return NurbsCurve();

        nc.m_nurbsknot = internal;

        for (int i = 0; i < cv_count; i++) {
            const Point pt = get_point(cp->pt_refs[head + i]);
            const double w = is_rat && head + i < (int)weights.size() ? weights[head + i] : 1.0;

            if (!nc.set_cv_4d(i, w * pt[0], w * pt[1], w * pt[2], w))
                return NurbsCurve();
        }

        return nc;
    }

    /// Unwind nested OFFSET_SURFACE entities to (basis_surface_id, total_offset_distance).
    std::pair<int, double> resolve_offset(int id) const {

        double distance = 0.0;

        for (int depth = 0; depth < MAX_DEPTH; ++depth) {
            const StepEntity* e = get(id);
            const StepSubEntity* off = e ? e->find("OFFSET_SURFACE") : nullptr;

            if (!off)
                return {id, distance};

            const int basis = first_ref(off->params);
            const std::vector<double> dd = nums(off->params);

            if (basis < 0 || dd.empty() || !std::isfinite(dd[0]))
                return {-1, 0.0};

            distance += dd[0];
            id = basis;
        }

        return {-1, 0.0};
    }

    /// Fallback offset NURBS surface preserving (u, v) domain when strict C1/singularity checks reject CAD surfaces.
    static NurbsSurface fit_offset_nurbs_surface(const NurbsSurface& basis, double distance, double tol) {

        const auto [u0, u1] = basis.domain(0);
        const auto [v0, v1] = basis.domain(1);

        const auto init_params = [](const std::vector<double>& spans) {
            std::vector<double> p;

            for (size_t i = 0; i + 1 < spans.size(); ++i) {
                const int sub = spans.size() == 2 ? 8 : 4;

                for (int j = 0; j < sub; ++j)
                    p.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / sub);
            }

            if (!spans.empty())
                p.push_back(spans.back());

            return p;
        };

        const auto raw_normal = [&](double u, double v, Vector& out) {
            const std::vector<Vector> d = basis.evaluate(u, v, 1);
            const Vector area = d[2].cross(d[1]);
            const double lu = d[2].magnitude(), lv = d[1].magnitude(), la = area.magnitude();

            if (std::isfinite(la) && la > 1e-12 * lu * lv) {
                out = area / la;
                return true;
            }

            return false;
        };

        const auto safe_normal = [&](double u, double v) {
            Vector n(0, 0, 1);

            if (raw_normal(u, v, n))
                return n;

            const double um = 0.5 * (u0 + u1), vm = 0.5 * (v0 + v1);
            const double du = (u1 - u0) * 1e-6, dv = (v1 - v0) * 1e-6;

            for (const auto& [su, sv] : {std::pair<double, double>{1, 0}, {0, 1}, {1, 1}, {10, 10}}) {
                const double uu = u + (u <= um ? su * du : -su * du);
                const double vv = v + (v <= vm ? sv * dv : -sv * dv);

                if (raw_normal(std::clamp(uu, u0, u1), std::clamp(vv, v0, v1), n))
                    return n;
            }

            return n;
        };

        const auto eval_off = [&](double u, double v) { return basis.point_at(u, v) + safe_normal(u, v) * distance; };

        std::vector<double> u = init_params(basis.get_span_vector(0));
        std::vector<double> v = init_params(basis.get_span_vector(1));
        NurbsSurface best;

        for (int iter = 0; iter < 8; ++iter) {
            std::vector<NurbsCurve> rows;

            for (double a : u) {
                std::vector<Point> pts;

                for (double b : v)
                    pts.push_back(eval_off(a, b));

                rows.push_back(NurbsCurve::create_interpolated(pts, v));

                if (!rows.back().is_valid())
                    return best;
            }

            std::vector<NurbsCurve> cols;

            for (int j = 0; j < rows[0].cv_count(); ++j) {
                std::vector<Point> pts;

                for (const NurbsCurve& row : rows)
                    pts.push_back(row.get_cv(j));

                cols.push_back(NurbsCurve::create_interpolated(pts, u));

                if (!cols.back().is_valid())
                    return best;
            }

            NurbsSurface srf(3, false, 4, 4, cols[0].cv_count(), rows[0].cv_count());
            srf.m_nurbsknot[0] = cols[0].m_nurbsknot;
            srf.m_nurbsknot[1] = rows[0].m_nurbsknot;

            for (int i = 0; i < srf.cv_count(0); ++i)
                for (int j = 0; j < srf.cv_count(1); ++j)
                    srf.set_cv(i, j, cols[j].get_cv(i));

            best = srf;
            std::vector<bool> split_u(u.size() - 1, false), split_v(v.size() - 1, false);
            bool ok = true;

            for (size_t i = 0; i + 1 < u.size(); ++i)
                for (size_t j = 0; j + 1 < v.size(); ++j)
                    for (int a = 1; a < 4; ++a)
                        for (int b = 1; b < 4; ++b) {
                            const double uu = u[i] + (u[i + 1] - u[i]) * a / 4.0;
                            const double vv = v[j] + (v[j + 1] - v[j]) * b / 4.0;

                            if (eval_off(uu, vv).distance(srf.point_at(uu, vv)) > tol * 0.25) {
                                split_u[i] = true;
                                split_v[j] = true;
                                ok = false;
                            }
                        }

            if (ok || u.size() > 129 || v.size() > 129)
                return best;

            const auto refine = [](std::vector<double>& p, const std::vector<bool>& sp) {
                std::vector<double> next;

                for (size_t i = 0; i + 1 < p.size(); ++i) {
                    next.push_back(p[i]);

                    if (sp[i])
                        next.push_back(0.5 * (p[i] + p[i + 1]));
                }

                next.push_back(p.back());
                p = std::move(next);
            };

            refine(u, split_u);
            refine(v, split_v);
        }

        return best;
    }

    /// B_SPLINE_SURFACE_WITH_KNOTS, simple or complex with RATIONAL_B_SPLINE_SURFACE, or OFFSET_SURFACE over one; invalid when malformed.
    NurbsSurface get_nurbs_surface(int id) {

        const auto [basis_id, offset] = resolve_offset(id);

        if (basis_id < 0)
            return NurbsSurface();

        if (basis_id != id && offset != 0.0) {
            if (const auto it = offset_srf_cache.find(id); it != offset_srf_cache.end())
                return it->second;

            const NurbsSurface basis = get_nurbs_surface(basis_id);

            if (!basis.is_valid())
                return NurbsSurface();

            const double tol = std::max(1e-7, uncertainty());
            NurbsSurface off;

            try {
                off = nurbs_offset::surface(basis, offset, tol);
            } catch (...) {
                off = fit_offset_nurbs_surface(basis, offset, tol);
            }

            return off.is_valid() ? (offset_srf_cache[id] = off) : NurbsSurface();
        }

        const StepEntity* e = get(basis_id);
        const std::optional<SurfaceParams> sp = e ? surface_params(*e) : std::nullopt;

        if (!sp)
            return NurbsSurface();

        const int cv_u = (int)sp->ctrl_pts.size();
        const int cv_v = (int)sp->ctrl_pts[0].size();
        const std::vector<double> full_u = expand_knots(sp->u_knots, sp->u_mults);
        const std::vector<double> full_v = expand_knots(sp->v_knots, sp->v_mults);

        if ((int)full_u.size() != cv_u + sp->u_deg + 1 || (int)full_v.size() != cv_v + sp->v_deg + 1)
            return NurbsSurface();

        const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_SURFACE");
        const bool is_rat = rat != nullptr;
        const std::vector<std::vector<double>> weights =
            is_rat && !rat->params.empty() ? dbl_list_list(rat->params[0]) : std::vector<std::vector<double>>();

        NurbsSurface srf(3, is_rat, sp->u_deg + 1, sp->v_deg + 1, cv_u, cv_v);
        srf.m_nurbsknot[0] = internal_from_full(full_u);
        srf.m_nurbsknot[1] = internal_from_full(full_v);

        for (int u = 0; u < cv_u; u++)
            for (int v = 0; v < cv_v && v < (int)sp->ctrl_pts[u].size(); v++) {
                const Point pt = get_point(sp->ctrl_pts[u][v]);
                const double w = is_rat && u < (int)weights.size() && v < (int)weights[u].size() ? weights[u][v] : 1.0;

                if (!srf.set_cv_4d(u, v, w * pt[0], w * pt[1], w * pt[2], w))
                    return NurbsSurface();
            }

        return srf.is_valid() ? srf : NurbsSurface();
    }

    /// The SURFACE_CURVE, SEAM_CURVE or INTERSECTION_CURVE part of a curve entity, or null.
    const StepSubEntity* surface_curve(int curve_id) const {

        const StepEntity* e = get(curve_id);

        for (const char* type : {"SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE"})
            if (const StepSubEntity* sc = e ? e->find(type) : nullptr)
                return sc;

        return nullptr;
    }

    /// The 3D basis curve behind a SURFACE_CURVE, SEAM_CURVE or INTERSECTION_CURVE, the id itself otherwise.
    int basis_curve_of(int curve_id) const {

        const StepSubEntity* sc = surface_curve(curve_id);

        const int ref = sc ? first_ref(sc->params) : -1;

        return ref >= 0 ? ref : curve_id;
    }

    /// n points along a curve entity: a B-spline or a circle arc between the vertices, else the two vertices.
    std::vector<Point> sample_curve(int curve_id, const Point& v_start, const Point& v_end, int n) {

        const std::vector<Point> ends = {v_start, v_end};
        int id = basis_curve_of(curve_id);

        for (int depth = 0; depth < MAX_DEPTH; depth++) {
            const StepEntity* e = get(id);
            const StepSubEntity* tc = e ? e->find("TRIMMED_CURVE") : nullptr;

            if (!tc)
                break;

            id = basis_curve_of(first_ref(tc->params));
        }

        const StepEntity* e = get(id);

        if (!e)
            return ends;

        if (e->has("B_SPLINE_CURVE_WITH_KNOTS")) {
            const NurbsCurve nc = get_nurbs_curve(id);

            return nc.is_valid() ? sample_nurbs(nc, n) : ends;
        }

        const StepSubEntity* circle = e->find("CIRCLE");

        if (!circle)
            return ends;

        const int ax_ref = first_ref(circle->params);
        const std::vector<double> rr = nums(circle->params);
        const double rad = rr.empty() ? 0.0 : rr[0];
        const Axis2 a = get_axis2(ax_ref);

        if (ax_ref < 0 || rad == 0 || !a.ok)
            return ends;

        const double sa = angle_of(a, v_start);
        double ea = angle_of(a, v_end);

        if (ea <= sa)
            ea += 2.0 * PI;

        std::vector<Point> pts;

        for (int i = 0; i < n; i++) {
            const double ang = n > 1 ? sa + (ea - sa) * i / (n - 1) : sa;
            pts.push_back(a.origin + (a.ax * std::cos(ang) + a.ay * std::sin(ang)) * rad);
        }

        return pts;
    }

    /// Return the parameter projector of a surface (including offset planes).
    Proj get_projector(int surface_id) {

        Proj pr;
        const auto [basis_id, offset] = resolve_offset(surface_id);
        const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;
        const StepSubEntity* plane = e ? e->find("PLANE") : nullptr;
        const int ref = plane ? first_ref(plane->params) : -1;

        if (ref < 0)
            return pr;

        pr.a = get_axis2(ref);
        pr.a.origin = pr.a.origin + pr.a.az * offset;
        pr.kind = 1;

        return pr;
    }

    /// Kernel surface of a surface entity: the B-spline itself, an offset B-spline, or a (possibly offset) plane patch over the padded uv window.
    NurbsSurface fill_surface(int id, double u0, double u1, double v0, double v1) {

        const auto [basis_id, offset] = resolve_offset(id);
        const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;

        if (e && surface_params(*e))
            return get_nurbs_surface(id);

        const StepSubEntity* plane = e ? e->find("PLANE") : nullptr;
        const int ax_ref = plane ? first_ref(plane->params) : -1;
        Axis2 a = get_axis2(ax_ref);

        if (ax_ref < 0 || !a.ok)
            return NurbsSurface();

        a.origin = a.origin + a.az * offset;
        const double pad_u = std::max(1e-6, 0.01 * (u1 - u0));
        const double pad_v = std::max(1e-6, 0.01 * (v1 - v0));

        return plane_surface(a, u0 - pad_u, u1 + pad_u, v0 - pad_v, v1 + pad_v);
    }

    /// The file's LINE, CIRCLE, ELLIPSE, PARABOLA or HYPERBOLA behind a curve entity; none otherwise.
    std::optional<Curve> curve_of(int curve_id, int depth = 0) {

        const StepEntity* e = get(curve_id);

        if (!e || depth > MAX_DEPTH)
            return std::nullopt;

        if (const StepSubEntity* trim = e->find("TRIMMED_CURVE"))
            return curve_of(basis_curve_of(first_ref(trim->params)), depth + 1);

        if (const auto line = line_of(curve_id))
            return line->second.magnitude() > 0.0 ? std::optional<Curve>(Curve::line(line->first, line->second, 0.0, 1.0)) : std::nullopt;

        for (const char* type : {"CIRCLE", "ELLIPSE", "PARABOLA", "HYPERBOLA"})
            if (const StepSubEntity* conic = e->find(type)) {
                const Axis2 a = get_axis2(first_ref(conic->params));
                const std::vector<double> rr = nums(conic->params);
                const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");

                if (!a.ok || rr.empty() || !(rr[0] > 0.0) || (two && (rr.size() < 2 || !(rr[1] > 0.0))))
                    return std::nullopt;

                if (e->has("PARABOLA"))
                    return Curve::parabola(a.origin, a.ax, a.ay, rr[0], -1.0, 1.0);

                if (e->has("HYPERBOLA"))
                    return Curve::hyperbola(a.origin, a.ax, a.ay, rr[0], rr[1], -1.0, 1.0);

                return two ? Curve::ellipse(a.origin, a.ax, a.ay, rr[0], rr[1]) : Curve::circle(a.origin, a.ax, a.ay, rr[0]);
            }

        return std::nullopt;
    }

    /// Profile curve of a swept surface: B-spline, analytic curve or trimmed curve.
    std::optional<Curve> swept_curve_of(int curve_id, int depth = 0) {

        const StepEntity* e = get(curve_id);

        if (!e || depth > MAX_DEPTH)
            return std::nullopt;

        if (const StepSubEntity* trim = e->find("TRIMMED_CURVE")) {
            const int basis = basis_curve_of(first_ref(trim->params));
            std::optional<Curve> c = swept_curve_of(basis, depth + 1);

            if (!c || trim->params.size() < 4)
                return c;

            double t[2] = {NAN, NAN};

            for (int k = 0; k < 2; ++k)
                for (const StepParam& item : trim->params[2 + k].list)
                    if (item.str == "PARAMETER_VALUE" && !item.list.empty())
                        t[k] = item.list[0].num;

            const auto line3 = line_of(basis);
            const double scale = c->period() > 0.0 ? angle_unit() : line3 ? line3->second.magnitude() : 1.0;

            if (std::isfinite(t[0] + t[1]) && t[0] != t[1] && scale > 0.0)
                c->set_domain(std::min(t[0] * scale, t[1] * scale), std::max(t[0] * scale, t[1] * scale));

            return c;
        }

        if (curve_params(*e)) {
            const NurbsCurve nc = get_nurbs_curve(curve_id);

            return nc.is_valid() ? std::optional<Curve>(Curve(nc)) : std::nullopt;
        }

        return curve_of(curve_id, depth);
    }

    /// Offset a swept Surface preserving its (u, v) parameterization along the profile.
    static Surface offset_swept(const Surface& s, double distance, double tol, std::optional<double> p_hint = std::nullopt) {

        if (distance == 0.0)
            return s;

        const bool turned = s.kind() == Surface::Kind::Revolution;
        const Curve prof = s.profile();
        const auto [t0, t1] = prof.domain();
        const double dt = (t1 - t0) * 1e-6;

        const auto normal_at = [&](double t) {
            const auto eval = [&](double at) {
                const std::vector<Vector> c = prof.evaluate(at, 1);
                const Point pos(c[0][0], c[0][1], c[0][2]);
                const Vector n = turned ? (s.z().cross(pos - s.origin())).cross(c[1]) : c[1].cross(s.z());
                const double m = n.magnitude();
                return std::make_pair(m > 1e-12 * (1.0 + c[1].magnitude()) ? n / m : Vector(0, 0, 0), m > 1e-12 * (1.0 + c[1].magnitude()));
            };

            if (const auto [n, ok] = eval(t); ok)
                return n;

            const double shifted = t <= 0.5 * (t0 + t1) ? std::min(t1, t + dt) : std::max(t0, t - dt);
            return eval(shifted).first;
        };

        if (!turned && prof.kind() == Curve::Kind::Line) {
            const Vector n = normal_at(0.5 * (t0 + t1));

            if (!(n.magnitude() > 0.5))
                return Surface();

            return Surface::extrusion(Curve::line(prof.origin() + n * distance, prof.x(), t0, t1), s.z(), 0.0, 1.0);
        }

        if (prof.kind() == Curve::Kind::Circle) {
            const bool aligned = turned
                ? std::abs(prof.z().dot(s.z())) <= 1e-12 && std::abs((prof.origin() - s.origin()).dot(prof.z())) <= 1e-12 * (1.0 + prof.origin().distance(s.origin()))
                : prof.z().cross(s.z()).magnitude() <= 1e-12;

            if (aligned) {
                const double tm = p_hint ? *p_hint : t0 + 0.37 * (t1 - t0);
                const Vector n = normal_at(tm);
                const Vector rad = (prof.point_at(tm) - prof.origin()).normalized();
                const double r_off = prof.radius() + n.dot(rad) * distance;

                if (r_off > 1e-12 && std::abs(std::abs(n.dot(rad)) - 1.0) <= 1e-9) {
                    Curve c = Curve::circle(prof.origin(), prof.x(), prof.y(), r_off);
                    c.set_domain(t0, t1);
                    return turned ? Surface::revolution(s.origin(), s.z(), c, 0.0, 2.0 * PI) : Surface::extrusion(c, s.z(), 0.0, 1.0);
                }
            }
        }

        const auto point_off = [&](double t) { return prof.point_at(t) + normal_at(t) * distance; };
        const bool periodic = prof.period() > 0.0;
        const double h = (t1 - t0) * 1e-5;
        const Vector d0 = periodic
            ? (point_off(t0 + h) - point_off(t1 - h)) * (0.5 / h)
            : Vector();
        std::vector<double> ts;

        if (prof.kind() == Curve::Kind::Nurbs) {
            const std::vector<double> spans = prof.nurbs().get_span_vector();

            for (size_t i = 0; i + 1 < spans.size(); ++i)
                for (int j = 0; j < 4; ++j)
                    ts.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / 4.0);

            if (!spans.empty())
                ts.push_back(spans.back());
        } else {
            for (int i = 0; i <= 32; ++i)
                ts.push_back(t0 + (t1 - t0) * i / 32.0);
        }

        NurbsCurve best;

        for (int iter = 0; iter < 8; ++iter) {
            std::vector<Point> pts;
            pts.reserve(ts.size());

            for (double t : ts)
                pts.push_back(point_off(t));

            if (periodic && !pts.empty())
                pts.back() = pts.front();

            const NurbsCurve c = periodic
                ? NurbsCurve::create_interpolated_with_end_derivatives(pts, ts, d0, d0)
                : NurbsCurve::create_interpolated(pts, ts);

            if (!c.is_valid())
                break;

            best = c;
            std::vector<bool> split(ts.size() - 1, false);
            bool ok = true;

            for (size_t i = 0; i + 1 < ts.size(); ++i)
                for (int k = 1; k < 4; ++k) {
                    const double t = ts[i] + (ts[i + 1] - ts[i]) * k / 4.0;

                    if (point_off(t).distance(c.point_at(t)) > tol * 0.05) {
                        split[i] = true;
                        ok = false;
                        break;
                    }
                }

            if (ok || ts.size() > 513)
                break;

            std::vector<double> next;

            for (size_t i = 0; i + 1 < ts.size(); ++i) {
                next.push_back(ts[i]);

                if (split[i])
                    next.push_back(0.5 * (ts[i] + ts[i + 1]));
            }

            next.push_back(ts.back());
            ts = std::move(next);
        }

        if (!best.is_valid())
            return Surface();

        return turned ? Surface::revolution(s.origin(), s.z(), Curve(best), 0.0, 2.0 * PI) : Surface::extrusion(Curve(best), s.z(), 0.0, 1.0);
    }

    /// SURFACE_OF_REVOLUTION or SURFACE_OF_LINEAR_EXTRUSION (including OFFSET_SURFACE over one) with its STEP pcurve parameter scales (u_scale, v_scale); none otherwise.
    std::optional<std::tuple<Surface, double, double>> swept_surface(int id, const Point* hint_pt = nullptr) {

        const auto [basis_id, offset] = resolve_offset(id);
        const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;
        std::optional<std::tuple<Surface, double, double>> res;

        if (const StepSubEntity* rev = e ? e->find("SURFACE_OF_REVOLUTION") : nullptr) {
            const std::vector<int> refs = all_refs(rev->params);
            const StepSubEntity* axis = refs.size() > 1 && get(refs[1]) ? get(refs[1])->find("AXIS1_PLACEMENT") : nullptr;
            const std::vector<int> ax_refs = axis ? all_refs(axis->params) : std::vector<int>();
            const std::optional<Curve> profile = !ax_refs.empty() ? swept_curve_of(basis_curve_of(refs[0])) : std::nullopt;
            const Vector z = ax_refs.size() > 1 ? get_direction(ax_refs[1]) : Vector(0, 0, 1);

            if (!profile || !profile->is_valid() || !(z.magnitude() > 1e-12))
                return std::nullopt;

            const auto line3 = line_of(basis_curve_of(refs[0]));
            const double vs = profile->period() > 0.0 ? angle_unit() : line3 && line3->second.magnitude() > 0.0 ? line3->second.magnitude() : 1.0;

            res = std::make_tuple(Surface::revolution(get_point(ax_refs[0]), z, *profile, 0.0, 2.0 * PI), angle_unit(), vs);
        } else if (const StepSubEntity* ext = e ? e->find("SURFACE_OF_LINEAR_EXTRUSION") : nullptr) {
            const std::vector<int> refs = all_refs(ext->params);
            const std::optional<Curve> profile = refs.size() > 1 ? swept_curve_of(basis_curve_of(refs[0])) : std::nullopt;
            const StepEntity* ve = refs.size() > 1 ? get(refs[1]) : nullptr;
            const StepSubEntity* vec = ve ? ve->find("VECTOR") : nullptr;
            const std::vector<double> mag = vec ? nums(vec->params) : std::vector<double>();
            const Vector dir = vec ? get_direction(first_ref(vec->params)) : Vector(0, 0, 0);

            if (!profile || !profile->is_valid() || mag.empty() || !(std::abs(mag[0]) > 0.0) || !(dir.magnitude() > 1e-12))
                return std::nullopt;

            const Vector axis = dir.normalized() * mag[0];

            if (profile->kind() == Curve::Kind::Line && profile->x().cross(axis.normalized()).magnitude() <= 1e-12)
                return std::nullopt;

            const auto line3 = line_of(basis_curve_of(refs[0]));
            const double us = profile->period() > 0.0 ? angle_unit() : line3 && line3->second.magnitude() > 0.0 ? line3->second.magnitude() : 1.0;

            res = std::make_tuple(Surface::extrusion(*profile, axis, 0.0, 1.0), us, std::abs(mag[0]));
        }

        if (res && offset != 0.0) {
            const Surface& base = std::get<0>(*res);
            std::optional<double> p_hint;
            if (hint_pt) {
                const auto uv = base.closest_parameters(*hint_pt);
                p_hint = base.kind() == Surface::Kind::Revolution ? uv.second : uv.first;
            }
            Surface off = offset_swept(base, offset, std::max(1e-7, uncertainty()), p_hint);

            if (!off.is_valid())
                return std::nullopt;

            std::get<0>(*res) = std::move(off);
        }

        return res;
    }

    /// CYLINDRICAL, CONICAL, SPHERICAL or TOROIDAL_SURFACE (including OFFSET_SURFACE over one) as an analytic face; kind 0 otherwise.
    AnFace get_analytic_srf(int id, bool* flip_sense = nullptr) {

        AnFace an;
        const auto [basis_id, offset] = resolve_offset(id);
        const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;

        if (!e)
            return an;

        const std::vector<std::string> kinds =
            {"CYLINDRICAL_SURFACE", "CONICAL_SURFACE", "SPHERICAL_SURFACE", "TOROIDAL_SURFACE"};

        for (size_t i = 0; i < kinds.size(); i++) {
            const StepSubEntity* sub = e->find(kinds[i]);

            if (!sub)
                continue;

            const int ax_ref = first_ref(sub->params);

            if (ax_ref < 0)
                return an;

            an.a = get_axis2(ax_ref);

            if (!an.a.ok)
                return an;

            const std::vector<double> rr = nums(sub->params);
            int kind = (int)i + 2;
            double radius = rr.empty() ? 0.0 : rr[0];
            double r2 = rr.size() > 1 ? rr[1] * (kind == 3 ? angle_unit() : 1.0) : 0.0;

            if (kind == 5 && radius == 0.0 && r2 > 0.0) {
                kind = 4;
                radius = r2;
                r2 = 0.0;
            }

            if (!std::isfinite(radius) || !std::isfinite(r2) || (kind == 3 ? radius < 0.0 : radius <= 0.0) || (kind == 5 && r2 <= 0.0))
                return AnFace();

            if (offset != 0.0) {
                if (kind == 2) {
                    radius += offset;

                    if (radius < 0.0) {
                        radius = -radius;
                        an.a.ax = an.a.ax * -1.0;
                        an.a.ay = an.a.ay * -1.0;

                        if (flip_sense)
                            *flip_sense = !*flip_sense;
                    }
                } else if (kind == 3) {
                    an.a.origin = an.a.origin - an.a.az * (offset * std::sin(r2));
                    radius += offset * std::cos(r2);

                    if (radius < 0.0 && std::abs(std::sin(r2)) > 1e-12) {
                        const double t0 = -radius / std::sin(r2);
                        an.a.origin = an.a.origin + an.a.az * (t0 * std::cos(r2));
                        radius = 0.0;
                    }
                } else if (kind == 4) {
                    radius += offset;

                    if (radius < 0.0) {
                        radius = -radius;
                        an.a.ax = an.a.ax * -1.0;
                        an.a.az = an.a.az * -1.0;

                        if (flip_sense)
                            *flip_sense = !*flip_sense;
                    }
                } else {
                    r2 += offset;

                    if (r2 < 0.0) {
                        r2 = -r2;

                        if (flip_sense)
                            *flip_sense = !*flip_sense;
                    }
                }

                if ((kind == 3 ? radius < 0.0 : radius <= 0.0) || (kind == 5 && r2 <= 0.0))
                    return AnFace();
            }

            an.kind = kind;
            an.radius = radius;
            an.r2 = r2;

            return an;
        }

        return an;
    }

    /// Source 2D analytic frame; do not interpret a 2D direction as a 3D default axis.
    Axis2 pcurve_circle_axis(int id) {
        const StepEntity* entity = get(id);
        const StepSubEntity* placement = entity ? entity->find("AXIS2_PLACEMENT_2D") : nullptr;
        if (!placement) return get_axis2(id);
        const auto references = all_refs(placement->params);
        Axis2 axis;
        if (references.empty()) return axis;
        const StepEntity* origin = get(references[0]);
        const StepSubEntity* point = origin ? origin->find("CARTESIAN_POINT") : nullptr;
        const auto xy = point ? coords(point->params) : std::vector<double>();
        if (xy.size() != 2 || !std::isfinite(xy[0]) || !std::isfinite(xy[1])) return axis;
        axis.origin = Point(xy[0], xy[1], 0);
        if (references.size() > 1) {
            const StepEntity* direction = get(references[1]);
            const StepSubEntity* item = direction ? direction->find("DIRECTION") : nullptr;
            const auto values = item ? coords(item->params) : std::vector<double>();
            if (values.size() != 2 || !std::isfinite(values[0]) || !std::isfinite(values[1])) return axis;
            const double norm = std::hypot(values[0], values[1]);
            if (!(norm > 0) || !std::isfinite(norm)) return axis;
            axis.ax = Vector(values[0] / norm, values[1] / norm, 0);
        }
        axis.ay = Vector(-axis.ax[1], axis.ax[0], 0);
        axis.ok = true;
        return axis;
    }

    /// Transfer the original rational cos/sin law, not equal-angle samples, to its source UV circle.
    NurbsCurve source_circle_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world) {
        const StepEntity* source = get(basis_curve_of(geometry_id));
        const StepSubEntity* circle = source ? source->find("CIRCLE") : nullptr;
        const StepEntity* image = get(pcurve_id);
        const StepSubEntity* pcircle = image ? image->find("CIRCLE") : nullptr;
        if (!circle || !pcircle || !world.is_valid() || world.dimension() != 3) return NurbsCurve();
        const Axis2 from = get_axis2(first_ref(circle->params));
        const Axis2 to = pcurve_circle_axis(first_ref(pcircle->params));
        const auto radii = nums(circle->params), pradii = nums(pcircle->params);
        if (!from.ok || !to.ok || radii.empty() || pradii.empty() || !(radii[0] > 0) ||
            !(pradii[0] > 0) || !std::isfinite(radii[0]) || !std::isfinite(pradii[0]) ||
            to.origin[2] != 0 || to.ax[2] != 0 || to.ay[2] != 0) return NurbsCurve();
        const double ratio = pradii[0] / radii[0];
        if (!std::isfinite(ratio)) return NurbsCurve();
        NurbsCurve result(3, world.is_rational(), world.order(), world.cv_count());
        result.m_nurbsknot = world.m_nurbsknot;
        for (int i = 0; i < world.cv_count(); ++i) {
            const double weight = world.weight(i);
            if (!(weight > 0) || !std::isfinite(weight)) return NurbsCurve();
            const Vector radial = world.get_cv(i) - from.origin;
            const Point uv = to.origin + to.ax * (ratio * radial.dot(from.ax)) +
                to.ay * (ratio * radial.dot(from.ay));
            if (!std::isfinite(uv[0]) || !std::isfinite(uv[1]) ||
                !result.set_cv_4d(i, uv[0] * weight, uv[1] * weight, 0, weight)) return NurbsCurve();
        }
        return result.is_valid() ? result : NurbsCurve();
    }

    /// Point and scaled direction of a LINE (its VECTOR's unit orientation times magnitude); none otherwise.
    std::optional<std::pair<Point, Vector>> line_of(int id) {
        const StepEntity* e = get(id);
        const StepSubEntity* line = e ? e->find("LINE") : nullptr;
        const std::vector<int> refs = line ? all_refs(line->params) : std::vector<int>();
        const StepEntity* v = refs.size() > 1 ? get(refs[1]) : nullptr;
        const StepSubEntity* vector = v ? v->find("VECTOR") : nullptr;
        const std::vector<double> magnitude = vector ? nums(vector->params) : std::vector<double>();
        if (!vector || magnitude.empty()) return std::nullopt;
        const StepEntity* d = get(first_ref(vector->params));
        const std::vector<double> xyz = d && d->find("DIRECTION") ? coords(d->find("DIRECTION")->params) : std::vector<double>();
        if (xyz.size() < 2) return std::nullopt;
        const Vector dir(xyz[0], xyz[1], xyz.size() > 2 ? xyz[2] : 0.0);
        if (!(dir.magnitude() > 0.0)) return std::nullopt;
        return std::make_pair(get_point(refs[0]), dir.normalized() * magnitude[0]);
    }

    /// A 2D LINE pcurve over the parameters its edge's 3D basis takes at the world curve's ends (a SURFACE_CURVE shares one parameter).
    NurbsCurve source_line_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world) {
        const int basis = basis_curve_of(geometry_id);
        const auto image = line_of(pcurve_id);
        if (!image || !world.is_valid()) return NurbsCurve();
        double t0 = NAN, t1 = NAN;
        const auto unwrap = [&](double& a, double& b, double origin, double period, double tm_raw, bool fwd_tan, bool closed_world, bool snap_end) {
            if (!(period > 0.0)) return;
            if (snap_end && std::abs(a - (origin + period)) <= 1e-7)
                a = origin;
            if (closed_world)
                b = a + (fwd_tan ? period : -period);
            else {
                const double tm = Curve::wrapped(tm_raw, a, period);
                const double fwd = Curve::wrapped(b, a, period);
                b = a < tm && tm < fwd ? fwd : fwd - period;
            }
        };
        const bool closed_world = world.point_at_start().distance(world.point_at_end()) <= 1e-7 && world.is_closed();
        const Vector wtan = world.tangent_at(world.domain_start());
        if (const auto line3 = line_of(basis); line3 && line3->second.dot(line3->second) > 0.0) {
            t0 = (world.point_at_start() - line3->first).dot(line3->second) / line3->second.dot(line3->second);
            t1 = (world.point_at_end() - line3->first).dot(line3->second) / line3->second.dot(line3->second);
        } else if (const NurbsCurve nc = get_nurbs_curve(basis); nc.is_valid()) {
            t0 = nc.closest_parameter(world.point_at_start());
            t1 = nc.closest_parameter(world.point_at_end());
            if (nc.is_closed()) {
                const double period = nc.domain_end() - nc.domain_start();
                const double tm_raw = nc.closest_parameter(world.point_at(world.domain_middle()));
                const bool snap = closed_world || tm_raw - nc.domain_start() < 0.5 * period;
                unwrap(t0, t1, nc.domain_start(), period, tm_raw, nc.tangent_at(t0).dot(wtan) >= 0.0, closed_world, snap);
            }
        } else if (const auto c = curve_of(basis)) {
            t0 = c->closest_parameter(world.point_at_start());
            t1 = c->closest_parameter(world.point_at_end());
            if (c->period() > 0.0) {
                unwrap(t0, t1, 0.0, c->period(), c->closest_parameter(world.point_at(world.domain_middle())),
                       c->tangent_at(std::abs(t0 - c->period()) <= 1e-7 ? 0.0 : t0).dot(wtan) >= 0.0, closed_world, true);
                if (angle_unit() > 0.0) {
                    t0 /= angle_unit();
                    t1 /= angle_unit();
                }
            }
        }
        if (!std::isfinite(t0) || !std::isfinite(t1) || t0 == t1) return NurbsCurve();
        return NurbsCurve::create(false, 1, {image->first + image->second * t0, image->first + image->second * t1});
    }

    /// A 2D TRIMMED_CURVE of a B-spline or LINE between PARAMETER_VALUE trims; invalid otherwise.
    NurbsCurve trimmed_pcurve(int id) {
        const StepEntity* e = get(id);
        const StepSubEntity* trim = e ? e->find("TRIMMED_CURVE") : nullptr;
        if (!trim || trim->params.size() < 4) return NurbsCurve();
        double t[2] = {NAN, NAN};
        for (int k = 0; k < 2; ++k)
            for (const StepParam& item : trim->params[2 + k].list)
                if (item.str == "PARAMETER_VALUE" && !item.list.empty()) t[k] = item.list[0].num;
        const int basis = first_ref(trim->params);
        NurbsCurve c = get_nurbs_curve(basis);
        if (const auto line = line_of(basis)) c = NurbsCurve::create(false, 1, {line->first + line->second * t[0], line->first + line->second * t[1]});
        else if (!c.is_valid() || !std::isfinite(t[0] + t[1]) || !c.trim(std::min(t[0], t[1]), std::max(t[0], t[1])) || (t[0] > t[1] && !c.reverse())) return NurbsCurve();
        return c;
    }

    /// All original NURBS pcurves on this exact support, including like-seams.
    std::vector<NurbsCurve> original_pcurves(int geometry_id, int surface_id, const NurbsCurve& world) {
        const StepSubEntity* source = surface_curve(geometry_id);
        std::vector<NurbsCurve> curves;
        if (!source) return curves;
        for (int associated : list_refs(source->params)) {
            const StepEntity* item = get(associated);
            const StepSubEntity* pc = item ? item->find("PCURVE") : nullptr;
            const auto references = pc ? all_refs(pc->params) : std::vector<int>();
            if (references.size() < 2 || references[0] != surface_id) continue;
            const StepEntity* representation = get(references[1]);
            const StepSubEntity* definition = representation ? representation->find("DEFINITIONAL_REPRESENTATION") : nullptr;
            if (definition && definition->params.empty()) definition = representation->find("REPRESENTATION");
            const auto items = definition ? list_refs(definition->params) : std::vector<int>();
            if (items.empty()) continue;
            NurbsCurve curve = get_nurbs_curve(items.front());
            if (!curve.is_valid()) curve = trimmed_pcurve(items.front());
            if (!curve.is_valid()) curve = source_circle_pcurve(geometry_id, items.front(), world);
            if (!curve.is_valid()) curve = source_line_pcurve(geometry_id, items.front(), world);
            if (curve.is_valid()) curves.push_back(std::move(curve));
        }
        return curves;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Topology access
// ═══════════════════════════════════════════════════════════════════════════
/// One face bound: outer flag, orientation and the ORIENTED_EDGE ids of its EDGE_LOOP.
struct Bound {
    bool is_outer = false; // Whether the bound is FACE_OUTER_BOUND.
    bool orient = true; // Bound orientation flag.
    std::vector<int> oe_refs; // ORIENTED_EDGE ids.
};

/// Read a FACE_BOUND or FACE_OUTER_BOUND with its EDGE_LOOP.
static std::optional<Bound> bound_loop(const StepReader& r, int bid) {

    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

    if (bent && !bsub)
        bsub = bent->find("FACE_BOUND");

    if (!bsub)
        return std::nullopt;

    const StepEntity* lent = r.get(first_ref(bsub->params));
    const StepSubEntity* loop = lent ? lent->find("EDGE_LOOP") : nullptr;

    if (!loop)
        return std::nullopt;

    Bound b;
    b.is_outer = bent->has("FACE_OUTER_BOUND");
    b.orient = last_flag(bsub->params, true);
    b.oe_refs = list_refs(loop->params);

    return b;
}

/// VERTEX_POINT id of a FACE_BOUND / FACE_OUTER_BOUND over a VERTEX_LOOP, -1 otherwise.
static int vertex_loop_ref(const StepReader& r, int bid) {

    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

    if (bent && !bsub)
        bsub = bent->find("FACE_BOUND");

    const StepEntity* lent = bsub ? r.get(first_ref(bsub->params)) : nullptr;
    const StepSubEntity* vl = lent ? lent->find("VERTEX_LOOP") : nullptr;

    return vl ? std::max(0, first_ref(vl->params)) : -1;
}

/// EDGE_CURVE id (-1 when missing) and orientation of an ORIENTED_EDGE.
static std::pair<int, bool> oriented_edge(const StepReader& r, int oe_id) {

    const StepEntity* oent = r.get(oe_id);
    const StepSubEntity* oe = oent ? oent->find("ORIENTED_EDGE") : nullptr;

    if (!oe)
        return {-1, true};

    const std::vector<int> refs = all_refs(oe->params);

    return {refs.empty() ? -1 : refs.back(), last_flag(oe->params, true)};
}

/// Start vertex, end vertex and geometry ids of an EDGE_CURVE; empty when missing.
static std::vector<int> edge_refs(const StepReader& r, int ec_ref) {

    const StepEntity* ecent = r.get(ec_ref);
    const StepSubEntity* ec = ecent ? ecent->find("EDGE_CURVE") : nullptr;

    return ec ? all_refs(ec->params) : std::vector<int>();
}

/// Return the geometry id of an EDGE_CURVE, or -1.
static int edge_geom_id(const StepReader& r, int ec_ref) {

    const std::vector<int> refs = edge_refs(r, ec_ref);

    return refs.size() >= 3 ? refs[2] : -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// BRep assembly from STEP
// ═══════════════════════════════════════════════════════════════════════════
/// One edge use in loop-traversal order; c2d is flipped into the edge direction when stored.
struct PendingEdge {
    int edge = -1; // Brep edge index.
    bool reversed = false; // Whether the edge runs against the loop.
    NurbsCurve c2d; // Parameter-space curve.
    NurbsCurve along = {}; // The curve in the edge's direction when it came so, stored without reversing it twice (not exact in floating point).
};

/// One edge use with its parameter-space samples in curve order; pc2d is an exact pcurve when exact.
struct LoopEdge {
    int edge_idx = -1; // Brep edge index.
    bool reversed = false; // Whether the edge runs against the loop.
    std::vector<Point> uv; // Sampled uv points.
    NurbsCurve pc2d; // Parameter-space curve.
    bool exact = false; // Whether pc2d is exact rather than sampled.
    bool source_pcurve = false; // Original chart; never shift only its UV samples.
    double error = INFINITY; // Deviation of a file pcurve that is not certified, the fit's fallback.
};

/// One face loop with its edge uses in traversal order.
struct Loop {
    bool is_outer = false; // Whether the loop is the outer boundary.
    bool projected = false; // Whether the uv came from projection.
    std::vector<LoopEdge> edges; // Edges in traversal order.
};

/// Chart window of an analytic face: quarter arcs from su0 in u, from sv0 in v for sphere and torus, [t0, t1] otherwise.
struct Window {
    int su0 = 0; // First quarter arc in u.
    int nsu = 0; // Quarter arcs in u.
    int sv0 = 0; // First quarter arc in v.
    int nsv = 0; // Quarter arcs in v.
    double t0 = 0.0; // Start of the linear domain.
    double t1 = 0.0; // End of the linear domain.
};

/// (umin, umax, vmin, vmax) over the samples of one loop; umin > umax when there are none.
static std::tuple<double, double, double, double> loop_bounds(const Loop& lp) {

    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;

    for (const LoopEdge& le : lp.edges)
        for (const Point& p : le.uv) {
            umin = std::min(umin, p[0]);
            umax = std::max(umax, p[0]);
            vmin = std::min(vmin, p[1]);
            vmax = std::max(vmax, p[1]);
        }

    return {umin, umax, vmin, vmax};
}

/// Return the uv bounds over every loop.
static std::tuple<double, double, double, double> loops_bounds(const std::vector<Loop>& loops) {

    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;

    for (const Loop& lp : loops) {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1, v0, v1) = loop_bounds(lp);
        umin = std::min(umin, u0);
        umax = std::max(umax, u1);
        vmin = std::min(vmin, v0);
        vmax = std::max(vmax, v1);
    }

    return {umin, umax, vmin, vmax};
}

/// Mark the loop with the largest uv extent as outer when none is marked (OCCT and FreeCAD write FACE_BOUND for the outer boundary).
static void pick_outer_loop(std::vector<Loop>& loops) {

    for (const Loop& l : loops)
        if (l.is_outer)
            return;

    if (loops.empty())
        return;

    size_t best = 0;
    double best_a = -1.0;

    for (size_t i = 0; i < loops.size(); i++) {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1, v0, v1) = loop_bounds(loops[i]);

        const double a = u1 > u0 && v1 > v0 ? (u1 - u0) * (v1 - v0) : 0.0;

        if (a > best_a) {
            best_a = a;
            best = i;
        }
    }

    loops[best].is_outer = true;
}

/// Reorder so outer loops come before inner ones.
static void outer_first(std::vector<Loop>& loops) {

    std::vector<Loop> ordered;

    for (const Loop& l : loops)
        if (l.is_outer)
            ordered.push_back(l);

    for (const Loop& l : loops)
        if (!l.is_outer)
            ordered.push_back(l);

    loops = ordered;
}

/// Mean u of the samples of a loop, none when it has no samples.
static std::optional<double> loop_ucenter(const Loop& lp) {

    double sum = 0.0;
    int cnt = 0;

    for (const LoopEdge& le : lp.edges)
        for (const Point& p : le.uv) {
            sum += p[0];
            cnt++;
        }

    if (cnt == 0)
        return std::nullopt;

    return sum / cnt;
}

/// Periods of a B-spline surface: the domain span of each closed direction, 0 when open.
static std::pair<double, double> surface_periods(const NurbsSurface& proj_srf) {

    if (!proj_srf.is_valid())
        return {0.0, 0.0};

    double du0 = 0.0;
    double du1 = 0.0;
    double dv0 = 0.0;
    double dv1 = 0.0;
    std::tie(du0, du1) = proj_srf.domain(0);
    std::tie(dv0, dv1) = proj_srf.domain(1);

    const double scale = proj_srf.point_at(du0, dv0).distance(proj_srf.point_at(du1, dv1)) + 1e-9;
    bool closed_u = true;
    bool closed_v = true;

    for (int k = 0; k <= 4; k++) {
        const double fu = du0 + (du1 - du0) * k / 4.0;
        const double fv = dv0 + (dv1 - dv0) * k / 4.0;

        if (proj_srf.point_at(du0, fv).distance(proj_srf.point_at(du1, fv)) > scale * 1e-6)
            closed_u = false;

        if (proj_srf.point_at(fu, dv0).distance(proj_srf.point_at(fu, dv1)) > scale * 1e-6)
            closed_v = false;
    }

    return {closed_u ? du1 - du0 : 0.0, closed_v ? dv1 - dv0 : 0.0};
}

/// Uniform view over a NurbsSurface or analytic/swept Surface for pcurve fitting.
struct SupportView {
    const NurbsSurface* nurbs = nullptr;
    const Surface* surface = nullptr;
    SupportView(const NurbsSurface& s) : nurbs(&s) {}
    SupportView(const Surface& s) : surface(&s) {}
    bool is_valid() const { return nurbs ? nurbs->is_valid() : surface != nullptr; }
    Point point(double u, double v) const { return nurbs ? Point(nurbs->point(u, v)) : surface->point_at(u, v); }
    std::pair<double, double> domain(int d) const { return nurbs ? nurbs->domain(d) : surface->domain(d); }
    std::pair<double, double> periods() const { return nurbs ? surface_periods(*nurbs) : std::make_pair(surface->period(0), surface->period(1)); }
    std::vector<Vector> evaluate(double u, double v, int n) const { return nurbs ? nurbs->evaluate(u, v, n) : surface->evaluate(u, v, n); }
    bool jet(double u, double v, int, std::array<xyz, 6>& out) const {
        if (nurbs) return nurbs->jet(u, v, 2, out);
        const std::vector<Vector> d = surface->evaluate(u, v, 2);
        if (d.size() < 6) return false;
        for (int k = 0; k < 6; ++k) out[k] = xyz(d[k][0], d[k][1], d[k][2]);
        return true;
    }
    std::vector<double> get_span_vector(int d) const {
        if (nurbs) return nurbs->get_span_vector(d);
        if (surface->profile().is_valid() && surface->profile().kind() == Curve::Kind::Nurbs && d == (surface->kind() == Surface::Kind::Extrusion ? 0 : 1))
            return surface->profile().nurbs().get_span_vector();
        return {surface->domain(d).first, surface->domain(d).second};
    }
};

/// Whether coordinate dir is collapsed at uv on srf: at a pole, or so near one that the circle around it there is no wider than 1e-7 (ShapeAnalysis_Surface::ProjectDegenerated).
static bool collapsed_dir(const SupportView& srf, const Point& uv, int dir) {

    if (!srf.is_valid())
        return false;

    const std::vector<Vector> d = srf.evaluate(uv[0], uv[1], 1);

    return d.size() == 3 && d[2 - dir].magnitude() <= std::max(1e-9 * d[1 + dir].magnitude(), 2e-7 * PI / (srf.domain(dir).second - srf.domain(dir).first));
}

/// Shift a loop edge's sampled polyline and exact pcurve control points in (u, v).
static void shift_loop_edge(LoopEdge& le, double su, double sv) {

    if (su == 0.0 && sv == 0.0)
        return;

    for (Point& p : le.uv) {
        p[0] += su;
        p[1] += sv;
    }

    if (le.pc2d.is_valid())
        for (int i = 0; i < le.pc2d.cv_count(); ++i) {
            const auto [x, y, z, w] = le.pc2d.get_cv_4d(i);
            le.pc2d.set_cv_4d(i, x + su * w, y + sv * w, z, w);
        }
}

/// Shift each edge by whole periods so its traversal start meets the previous edge's end, except across a pole where the collapsed coordinate is free.
static void chain_loops(std::vector<Loop>& loops, const SupportView& srf, double tau_u, double tau_v) {

    if (tau_u <= 0.0 && tau_v <= 0.0)
        return;

    for (Loop& lp : loops) {
        Point prev_end(0, 0, 0);
        bool have_prev = false;

        for (LoopEdge& le : lp.edges) {
            if (le.uv.empty())
                continue;

            // Samples of one edge stay on one branch where the edge reaches the seam line.
            if (!le.source_pcurve) {
                for (size_t k = 1; k < le.uv.size(); k++)
                    for (int d = 0; d < 2; d++) {
                        const double tau = d == 0 ? tau_u : tau_v;

                        if (collapsed_dir(srf, le.uv[k], d))
                            le.uv[k][d] = le.uv[k - 1][d];
                        else if (tau > 0.0)
                            le.uv[k][d] += tau * std::round((le.uv[k - 1][d] - le.uv[k][d]) / tau);
                    }

                if (le.uv.size() > 1)
                    for (int d = 0; d < 2; d++)
                        if (collapsed_dir(srf, le.uv[0], d))
                            le.uv[0][d] = le.uv[1][d];
            }

            const Point st = le.reversed ? le.uv.back() : le.uv.front();
            double shift[2] = {0.0, 0.0};

            for (int d = 0; d < 2; d++) {
                const double tau = d == 0 ? tau_u : tau_v;

                if (!have_prev || !(tau > 0.0) || collapsed_dir(srf, prev_end, d) || collapsed_dir(srf, st, d))
                    continue;

                const double gap = prev_end[d] - st[d];
                const int n = (int)std::round(gap / tau);

                if (n == 0)
                    continue;

                if (le.source_pcurve) {
                    if (std::abs(n) != 1 || std::abs(gap - n * tau) > 0.1 * tau)
                        continue;

                    if (srf.nurbs) {
                        const double mid = le.pc2d.point_at(le.pc2d.domain_middle())[d] + n * tau;
                        const auto [d0, d1] = srf.domain(d);

                        if (mid < d0 - 1e-6 * tau || mid > d1 + 1e-6 * tau)
                            continue;
                    }
                }

                shift[d] = n * tau;
            }

            shift_loop_edge(le, shift[0], shift[1]);
            prev_end = le.reversed ? le.uv.front() : le.uv.back();
            have_prev = true;
        }
    }
}

/// Seam aliases on a closed chart: when both uses of an edge in one loop lie on one branch, one moves by a period, the use whose other neighbour then meets it, else the use running in +v (+u) to the larger u (smaller v).
static void split_seams(std::vector<Loop>& loops, double tau_u, double tau_v, const SupportView* support = nullptr) {

    const auto first = [](const LoopEdge& le) { return le.reversed ? le.uv.back() : le.uv.front(); };
    const auto last = [](const LoopEdge& le) { return le.reversed ? le.uv.front() : le.uv.back(); };
    const auto at_pole = [&](const Point& p, int dir) { return support && collapsed_dir(*support, p, dir); };

    for (Loop& lp : loops) {
        const size_t n = lp.edges.size();

        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                LoopEdge& a = lp.edges[i];
                LoopEdge& b = lp.edges[j];

                if (a.edge_idx != b.edge_idx || a.uv.size() < 2 || b.uv.size() < 2 || a.source_pcurve || b.source_pcurve)
                    continue;

                const Vector run = last(a) - first(a);
                const int fixed = std::abs(run[0]) <= std::abs(run[1]) ? 0 : 1;
                const double tau = fixed == 0 ? tau_u : tau_v;

                if (!(tau > 0.0) || std::abs(a.uv[a.uv.size() / 2][fixed] - b.uv[b.uv.size() / 2][fixed]) > 0.5 * tau)
                    continue;

                int shift = 0;
                LoopEdge* moved = nullptr;

                for (const auto& [k, other] : {std::make_pair(i, j), std::make_pair(j, i)}) {
                    const LoopEdge& next = lp.edges[(k + 1) % n];
                    const LoopEdge& prev = lp.edges[(k + n - 1) % n];
                    const int to_next = (k + 1) % n == other || at_pole(last(lp.edges[k]), fixed) || at_pole(first(next), fixed)
                        ? 0 : (int)std::round((first(next)[fixed] - last(lp.edges[k])[fixed]) / tau);
                    const int to_prev = (k + n - 1) % n == other || at_pole(first(lp.edges[k]), fixed) || at_pole(last(prev), fixed)
                        ? 0 : (int)std::round((last(prev)[fixed] - first(lp.edges[k])[fixed]) / tau);

                    if (!moved && (to_next != 0 || to_prev != 0)) {
                        moved = &lp.edges[k];
                        shift = to_next != 0 ? to_next : to_prev;
                    }
                }

                if (!moved) {
                    moved = (fixed == 0) == (run[1 - fixed] > 0.0) ? &a : &b;
                    shift = 1;
                }

                shift_loop_edge(*moved, fixed == 0 ? shift * tau : 0.0, fixed == 1 ? shift * tau : 0.0);
            }
    }
}

/// Loops on a closed surface moved together by whole periods so their middle lies in its domain: chaining starts wherever the first edge does, a seam line included.
static void domain_loops(std::vector<Loop>& loops, const NurbsSurface& srf, double tau_u, double tau_v) {

    if (!srf.is_valid())
        return;

    double box[4] = {0.0, 0.0, 0.0, 0.0};
    std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

    for (int d = 0; d < 2; d++) {
        const double tau = d == 0 ? tau_u : tau_v;
        const double n = tau > 0.0 ? std::floor((0.5 * (box[2 * d] + box[2 * d + 1]) - srf.domain(d).first) / tau) : 0.0;

        for (Loop& lp : loops)
            for (LoopEdge& le : lp.edges)
                shift_loop_edge(le, d == 0 ? -n * tau : 0.0, d == 1 ? -n * tau : 0.0);
    }
}

/// A clamped surface closed in d over the period tau, split at m and joined the other way round: the same surface over [m, m + tau]; invalid where the rows that meet differ in weight.
static NurbsSurface seam_moved(const NurbsSurface& srf, int d, double m, double tau) {

    const auto [left, right] = srf.split(d, m);

    if (!left.is_valid() || !right.is_valid())
        return NurbsSurface();

    const int nr = right.cv_count(d);
    const int n = nr + left.cv_count(d) - 1;
    const int across = srf.cv_count(1 - d);
    NurbsSurface out(3, srf.is_rational(), srf.order(0), srf.order(1), d == 0 ? n : across, d == 0 ? across : n);
    out.m_nurbsknot[1 - d] = srf.m_nurbsknot[1 - d];
    out.m_nurbsknot[d] = right.m_nurbsknot[d];

    for (size_t i = srf.order(d) - 1; i < left.m_nurbsknot[d].size(); i++)
        out.m_nurbsknot[d].push_back(left.m_nurbsknot[d][i] + tau);

    for (int i = 0; i < n; i++)
        for (int j = 0; j < across; j++) {
            const NurbsSurface& from = i < nr ? right : left;
            const int k = i < nr ? i : i - nr + 1;
            double c[4] = {0.0, 0.0, 0.0, 0.0};
            double e[4] = {0.0, 0.0, 0.0, 0.0};
            from.get_cv_4d(d == 0 ? k : j, d == 0 ? j : k, c[0], c[1], c[2], c[3]);

            if (i == nr - 1) {
                left.get_cv_4d(d == 0 ? 0 : j, d == 0 ? j : 0, e[0], e[1], e[2], e[3]);

                if (std::abs(c[3] - e[3]) > 1e-9 * std::abs(c[3]))
                    return NurbsSurface();

                for (int q = 0; q < 3; q++)
                    c[q] = 0.5 * (c[q] + e[q]);
            }

            out.set_cv_4d(d == 0 ? i : j, d == 0 ? j : i, c[0], c[1], c[2], c[3]);
        }

    return out.is_valid() ? out : NurbsSurface();
}

/// Shift each inner loop by whole u periods onto the outer loop's u window.
static void center_inner_loops(std::vector<Loop>& loops, double tau_u) {

    if (tau_u <= 0.0)
        return;

    // The middle of the outer loop's span: a hole anywhere in a full turn then stays within half a turn of it.
    std::optional<double> outer;

    for (const Loop& lp : loops)
        if (lp.is_outer) {
            double lo = 1e300, hi = -1e300;

            for (const LoopEdge& le : lp.edges)
                for (const Point& p : le.uv)
                    lo = std::min(lo, p[0]), hi = std::max(hi, p[0]);

            if (lo <= hi)
                outer = 0.5 * (lo + hi);

            break;
        }

    if (!outer)
        return;

    for (Loop& lp : loops) {
        const std::optional<double> center = lp.is_outer ? std::nullopt : loop_ucenter(lp);

        if (!center)
            continue;

        const int n = (int)std::round((*outer - *center) / tau_u);

        for (LoopEdge& le : lp.edges)
            shift_loop_edge(le, n * tau_u, 0.0);
    }
}

/// Pending edges of a loop in traversal order: the exact pcurve when there is one, else the sampled polyline.
static std::vector<PendingEdge> pending_of(const Loop& lp) {

    std::vector<PendingEdge> pl;

    for (const LoopEdge& le : lp.edges) {
        NurbsCurve crv2d = le.pc2d;

        if (le.reversed && !crv2d.reverse())
            throw std::runtime_error("STEP pcurve could not be reversed");

        pl.push_back({le.edge_idx, le.reversed, crv2d, le.pc2d});
    }

    return pl;
}

/// Parameter-space images of 3D samples: the analytic projection, or a warm-started closest-point search on proj_srf.
static std::vector<Point> uv_of_samples(
    const Proj& proj,
    const NurbsSurface& proj_srf,
    const std::vector<Point>& samples
) {

    std::vector<Point> uv;

    if (proj.kind != 0) {
        for (const Point& s : samples) {
            double u = 0.0;
            double v = 0.0;
            std::tie(u, v) = project(proj, s);
            uv.emplace_back(u, v, 0.0);
        }

        return uv;
    }

    if (!proj_srf.is_valid() || samples.empty())
        return {Point(0, 0, 0), Point(1, 0, 0)};

    double du0 = 0.0;
    double du1 = 0.0;
    double dv0 = 0.0;
    double dv1 = 0.0;
    std::tie(du0, du1) = proj_srf.domain(0);
    std::tie(dv0, dv1) = proj_srf.domain(1);

    const double wu = (du1 - du0) * 0.1;
    const double wv = (dv1 - dv0) * 0.1;
    double d_ref = 0.0;
    double pu = 0.0;
    double pv = 0.0;

    const SupportView sv(proj_srf);

    for (size_t k = 0; k < samples.size(); k++) {
        double u = 0.0;
        double v = 0.0;
        double d = 0.0;

        if (k == 0) {
            std::tie(u, v, d) = Closest::surface_point(proj_srf, samples[k]);
            d_ref = d;
        } else {
            const bool pole_u = k == 1 && collapsed_dir(sv, uv[0], 0);
            const bool pole_v = k == 1 && collapsed_dir(sv, uv[0], 1);
            std::tie(u, v, d) = Closest::surface_point(proj_srf, samples[k],
                pole_u ? du0 : pu - wu, pole_u ? du1 : pu + wu,
                pole_v ? dv0 : pv - wv, pole_v ? dv1 : pv + wv);

            if (d > 10 * d_ref + 1e-9) {
                const auto [ug, vg, dg] = Closest::surface_point(proj_srf, samples[k]);
                if (dg < 0.5 * d) {
                    u = ug;
                    v = vg;
                    d = dg;
                }
            }
        }

        uv.emplace_back(u, v, 0.0);
        pu = u;
        pv = v;
    }

    if (uv.size() > 1)
        for (int dir = 0; dir < 2; dir++) {
            if (collapsed_dir(sv, uv.front(), dir))
                uv.front()[dir] = uv[1][dir];
            if (collapsed_dir(sv, uv.back(), dir))
                uv.back()[dir] = uv[uv.size() - 2][dir];
        }

    return uv;
}

/// Map a surface parameter point into the window chart.
static Point chart_point(const AnFace& an, const Window& w, const Point& p) {

    const bool angular = an.kind == 4 || an.kind == 5;

    return Point(chart_u_of_angle(p[0], w.su0), angular ? chart_u_of_angle(p[1], w.sv0) : p[1], 0.0);
}

/// Evaluate the analytic surface at a window chart point.
static Point chart_eval(const AnFace& an, const Window& w, const Point& q) {

    const bool angular = an.kind == 4 || an.kind == 5;

    return an_eval(an, angle_of_chart_u(q[0], w.su0), angular ? angle_of_chart_u(q[1], w.sv0) : q[1]);
}

/// Twice the area the samples of a loop enclose, positive where it runs counterclockwise.
static double loop_area(const Loop& lp) {

    double a = 0.0;
    Point before = lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back();

    for (const LoopEdge& le : lp.edges)
        for (size_t m = 0; m < le.uv.size(); m++) {
            const Point& p = le.uv[le.reversed ? le.uv.size() - 1 - m : m];
            a += before[0] * p[1] - p[0] * before[1];
            before = p;
        }

    return a;
}

/// Whether a loop runs along one edge there and back: it has its seam already.
static bool seamed(const Loop& lp) {
    return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) {
        return std::count_if(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& other) { return other.edge_idx == le.edge_idx; }) > 1;
    });
}

/// Edges of a loop shifted by whole turns so each meets the one before, from an edge leaving a pole or apex on: the angle is free there, so the loop closes through it.
/// An outer loop runs counterclockwise; a use leaves a pole where its vertex lies at one (ShapeFix_Wire::FixShifted) or its samples start there.
static void align_at_poles(Loop& lp, const AnFace& an, bool outer, bool fallback_lune, const std::function<bool(const LoopEdge&)>& leaves_pole) {

    const size_t count = lp.edges.size();
    const auto start = [&](size_t k) { return lp.edges[k].reversed ? lp.edges[k].uv.back() : lp.edges[k].uv.front(); };
    const auto at_pole = [&](size_t k) { return leaves_pole(lp.edges[k]) || !std::get<2>(an_st_of(an, an_eval(an, start(k)[0], start(k)[1]))); };
    size_t first = 0;

    while (first < count && !at_pole(first))
        first++;

    for (size_t i = 1; first < count && i < count; i++) {
        const size_t k = (first + i) % count;
        const LoopEdge& prev = lp.edges[(k + count - 1) % count];
        const double n = at_pole(k) ? 0.0 : std::round(((prev.reversed ? prev.uv.front() : prev.uv.back())[0] - start(k)[0]) / (2.0 * PI));

        for (Point& p : lp.edges[k].uv)
            p[0] += n * 2.0 * PI;
    }

    // An outer loop through two poles (a lune) bounds the side on its left: the stretch from its last pole moves by a turn while the loop runs clockwise.
    size_t last = first;

    for (size_t i = 1; first < count && i < count; i++)
        last = at_pole((first + i) % count) ? (first + i) % count : last;

    const bool lune = last != first && (outer || (fallback_lune && std::abs(start(last)[1] - start(first)[1]) > 0.5 * PI));

    for (double turn : {2.0 * PI, -4.0 * PI})
        if (lune && loop_area(lp) < 0.0)
            for (size_t k = last; k != first; k = (k + 1) % count)
                for (Point& p : lp.edges[k].uv)
                    p[0] += turn;
}

/// Chart polyline of every edge of a loop, shifted by whole periods so consecutive edges of a projected loop meet, except at a pole or apex where u is free.
static std::vector<std::vector<Point>> analytic_chains(const Loop& lp, const AnFace& an, const Window& w, const std::function<bool(const LoopEdge&)>& leaves_pole) {

    const double period = 4.0;
    std::vector<std::vector<Point>> chains;

    for (const LoopEdge& le : lp.edges) {
        std::vector<Point> uv;

        for (const Point& p : le.uv)
            uv.push_back(chart_point(an, w, p));

        if (le.reversed)
            std::reverse(uv.begin(), uv.end());

        chains.push_back(uv);
    }

    for (size_t k = 1; lp.projected && k < chains.size(); k++) {
        const Point& st = lp.edges[k].reversed ? lp.edges[k].uv.back() : lp.edges[k].uv.front();

        if (chains[k].empty() || chains[k - 1].empty() || leaves_pole(lp.edges[k]) || !std::get<2>(an_st_of(an, an_eval(an, st[0], st[1]))))
            continue;

        const int n = (int)std::round((chains[k - 1].back()[0] - chains[k].front()[0]) / period);
        const int m = an.kind == 5 ? (int)std::round((chains[k - 1].back()[1] - chains[k].front()[1]) / period) : 0;

        for (Point& p : chains[k]) {
            p[0] += n * period;
            p[1] += m * period;
        }
    }

    return chains;
}

/// Chart window of the loops; none when they are empty or wider than 16 quarter arcs.
static std::optional<Window> analytic_window(const std::vector<Loop>& loops, const AnFace& an) {

    double smin = 0.0;
    double smax = 0.0;
    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(smin, smax, tmin, tmax) = loops_bounds(loops);

    if (smin > smax)
        return std::nullopt;

    Window w;
    w.su0 = (int)std::floor(smin / PI_2 + 1e-9);
    w.nsu = std::max(1, (int)std::ceil(smax / PI_2 - 1e-9) - w.su0);
    w.t0 = tmin;
    w.t1 = tmax;

    if (w.nsu > 16)
        return std::nullopt;

    if (an.kind == 4 || an.kind == 5) {
        w.sv0 = (int)std::floor(tmin / PI_2 + 1e-9);

        int sv1 = (int)std::ceil(tmax / PI_2 - 1e-9);

        if (an.kind == 4) {
            w.sv0 = std::max(w.sv0, -1);
            sv1 = std::min(sv1, 1);
        }

        w.nsv = std::max(1, sv1 - w.sv0);

        if (w.nsv > 16)
            return std::nullopt;
    } else if (tmax - tmin < 1e-12) {
        return std::nullopt;
    } else {
        bool interior = false;

        for (const Loop& lp : loops)
            for (const LoopEdge& le : lp.edges)
                for (const Point& p : le.uv)
                    interior = interior || p[1] > std::max(le.uv.front()[1], le.uv.back()[1]) + 1e-12 * (tmax - tmin) ||
                        p[1] < std::min(le.uv.front()[1], le.uv.back()[1]) - 1e-12 * (tmax - tmin);

        const double pad = interior ? 0.01 * (tmax - tmin) : 0.0;
        const double apex = an.kind == 3 && std::sin(an.r2) != 0.0 ? -an.radius / std::sin(an.r2) : NAN;
        w.t0 = apex <= tmin && apex > tmin - pad ? apex : tmin - pad;
        w.t1 = apex >= tmax && apex < tmax + pad ? apex : tmax + pad;
    }

    return w;
}

/// Canonical (s, t) where the loop left off: the end of its last edge, else the first sample that projects; false when neither exists.
static std::tuple<double, double, bool> st_start(const AnFace& an, const Loop& lp, const std::vector<Point>& ordered) {

    if (!lp.edges.empty() && !lp.edges.back().uv.empty()) {
        const LoopEdge& pe = lp.edges.back();
        const Point q = pe.reversed ? pe.uv.front() : pe.uv.back();

        return {q[0], q[1], true};
    }

    for (size_t k = 0; k < ordered.size(); k++) {
        double s = 0.0;
        double t = 0.0;
        bool ok = false;
        std::tie(s, t, ok) = an_st_of(an, ordered[k]);

        if (ok)
            return {s, t, true};
    }

    return {0.0, 0.0, false};
}

/// Canonical (s, t) of 3D samples, s (and t on a torus) shifted by whole turns next to the sample before, the first next to (ps, pt).
static std::vector<Point> st_unwrapped(
    const AnFace& an,
    const std::vector<Point>& ordered,
    double ps,
    double pt,
    bool have_prev
) {

    std::vector<Point> st;

    for (size_t k = 0; k < ordered.size(); k++) {
        double s = 0.0;
        double t = 0.0;
        bool ok = false;
        std::tie(s, t, ok) = an_st_of(an, ordered[k]);

        if (!ok && (k > 0 || have_prev))
            s = k > 0 ? st.back()[0] : ps;

        const double rs = k > 0 ? st.back()[0] : (have_prev ? ps : s);
        s -= 2 * PI * std::round((s - rs) / (2 * PI));

        if (an.kind == 5) {
            const double rt = k > 0 ? st.back()[1] : (have_prev ? pt : t);
            t -= 2 * PI * std::round((t - rt) / (2 * PI));
        }

        st.emplace_back(s, t, 0.0);
    }

    return st;
}

/// (EDGE_CURVE id, reversed) of each edge of a bound in wire order on the surface: the loop runs backwards when its orientation differs from the face's same_sense, the face then carrying the sense (StepToTopoDS_TranslateFace).
static std::vector<std::pair<int, bool>> bound_uses(const StepReader& r, const Bound& b, bool same_sense) {

    const bool flip = b.orient != same_sense;
    std::vector<std::pair<int, bool>> uses;

    for (int oe_id : b.oe_refs) {
        const std::pair<int, bool> oe = oriented_edge(r, oe_id);
        uses.push_back({oe.first, oe.second == flip});
    }

    if (flip)
        std::reverse(uses.begin(), uses.end());

    return uses;
}

/// Uv on a surface chart of a world point, on the branch next to a guess.
using Preimage = std::function<Point(const Point&, const Point&)>;

/// First and second derivatives of the preimage of a world curve at t: the surface jets solved in least squares; false where the chart is singular.
static bool uv_jets(const NurbsCurve& world, const SupportView& srf, double t, const Point& uv, Vector& d1, Vector& d2) {

    std::array<xyz, 3> c;
    std::array<xyz, 6> s;

    if (!world.jet(t, 2, c) || !srf.jet(uv[0], uv[1], 2, s))
        return false;

    const double a = s[3].dot(s[3]);
    const double b = s[3].dot(s[1]);
    const double d = s[1].dot(s[1]);
    const double det = a * d - b * b;

    if (!(det > 1e-20 * a * d))
        return false;

    const auto solve = [&](const xyz& r) {
        return Vector((d * s[3].dot(r) - b * s[1].dot(r)) / det, (a * s[1].dot(r) - b * s[3].dot(r)) / det, 0.0);
    };
    d1 = solve(c[1]);
    d2 = solve(c[2] - s[5] * (d1[0] * d1[0]) - s[4] * (2.0 * d1[0] * d1[1]) - s[2] * (d1[1] * d1[1]));

    return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
}

/// Point of a quintic Hermite piece at fraction f.
static Point quintic_at(const nurbs_hermite::QuinticSpan& s, double f) {

    const double h = s.last - s.first;
    std::array<Point, 6> c = {s.start, s.start + s.start_derivative * (h / 5), s.start + s.start_derivative * (2 * h / 5) + s.start_second * (h * h / 20),
        s.end - s.end_derivative * (2 * h / 5) + s.end_second * (h * h / 20), s.end - s.end_derivative * (h / 5), s.end};

    for (int level = 5; level > 0; level--)
        for (int k = 0; k < level; k++)
            c[k] = c[k] + (c[k + 1] - c[k]) * f;

    return c[0];
}

/// Two clamped curves of one degree joined where the first ends and the second starts, the second's weights scaled to meet the first's; invalid otherwise.
static NurbsCurve joined(const NurbsCurve& a, const NurbsCurve& b) {

    const int p = a.degree();
    const int na = a.cv_count();
    const int nb = b.cv_count();
    NurbsCurve c(3, a.is_rational() || b.is_rational(), p + 1, na + nb - 1);

    if (b.degree() != p || !(b.weight(0) > 0.0))
        return NurbsCurve();

    c.m_nurbsknot = a.m_nurbsknot;

    for (size_t k = p; k < b.m_nurbsknot.size(); k++)
        c.m_nurbsknot.push_back(b.m_nurbsknot[k] - b.domain_start() + a.domain_end());

    const double scale = a.weight(na - 1) / b.weight(0);

    for (int i = 0; i < na + nb - 1; i++) {
        const bool first = i < na;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        std::tie(x, y, z, w) = first ? a.get_cv_4d(i) : b.get_cv_4d(i - na + 1);
        const double f = first ? 1.0 : scale;

        if (!c.set_cv_4d(i, x * f, y * f, z * f, w * f))
            return NurbsCurve();
    }

    return c.is_valid() ? c : NurbsCurve();
}

/// A B-spline curve crossing itself on a plane, with the loop cut out and a segment across (ShapeFix_Wire::FixSelfIntersectingEdge, RemoveLoop): cut at the crossing's two parameters, each moved outwards by a tenth of the step BSplCLib::Resolution gives the crossing's distance from the nearer vertex.
static bool remove_loop(NurbsCurve& c, const Proj& proj, const Point& vs, const Point& ve, double tol) {

    if (c.is_rational() || c.cv_count() < 4)
        return false;

    const int p = c.degree();
    double slope = 0.0;

    for (int i = 1; i < c.cv_count(); i++) {
        const Point a = c.get_cv(i - 1), b = c.get_cv(i);
        slope = std::max(slope, (std::abs(b[0] - a[0]) + std::abs(b[1] - a[1]) + std::abs(b[2] - a[2])) / (c.m_nurbsknot[i + p - 1] - c.m_nurbsknot[i - 1]));
    }

    // The crossing farthest from the vertices first: Geom2dInt_GInter, which OCCT asks, leaves out one beside a vertex where the curve folds back onto its start.
    double reach = tol, a = 0.0, b = 0.0;

    for (const curve_intersection::Hit& hit : curve_self_intersection::intersect(exact_pcurve(proj, c), 1e-10).points) {
        const Point x = c.point_at(hit.a);
        const double d = std::min(x.distance(vs), x.distance(ve));

        if (d > reach)
            reach = d, a = std::min(hit.a, hit.b), b = std::max(hit.a, hit.b);
    }

    const double dt = 0.1 * std::min(1.0, 1.001 * reach) / (p * slope);
    const double t1 = a - dt, t2 = b + dt;

    if (!(a < b && t1 > c.domain_start() && t2 < c.domain_end()))
        return false;

    NurbsCurve first = c, last = c, bridge = NurbsCurve::create(false, 1, {c.point_at(t1), c.point_at(t2)});

    if (!first.trim(c.domain_start(), t1) || !last.trim(t2, c.domain_end()) || !bridge.increase_degree(p) || !bridge.set_domain(t1, t2))
        return false;

    const NurbsCurve cut = joined(joined(first, bridge), last);

    if (cut.is_valid())
        c = cut;

    return cut.is_valid();
}

/// ShapeAnalysis_Edge::CheckSameParameter: how far a pcurve lifted to its surface runs from the curve at 23 equal parameters, enlarged as BRepLib_ValidateEdge::UpdateTolerance does; the tolerance ShapeFix_Edge::FixSameParameter leaves the edge.
template <typename World, typename Pcurve, typename Lift>
static double control_deviation(const World& world, const Pcurve& pc, const Lift& lift, int samples = 22) {

    const std::pair<double, double> t = world.domain(), s = pc.domain();
    double worst = 0.0;

    for (int k = 0; k <= samples; k++) {
        const Point q = pc.point_at(s.first + (s.second - s.first) * k / samples);
        worst = std::max(worst, Point(lift(q[0], q[1])).distance(world.point_at(t.first + (t.second - t.first) * k / samples)));
    }

    return 1.00001 * worst;
}

/// Pcurve of a world curve on a surface in the world's own parameter, its ends at the preimages of first and last: rational linear pieces where the preimage keeps one coordinate (an iso line or circle, exact), else quintic Hermite pieces of the preimage and its jets; both split at the world's knots and at the surface knot lines crossed, the quintic ones halved until within tolerance / 64 of the preimage, or a quarter of the curve's distance from the surface where that is larger (ShapeFix_Edge::FixSameParameter: the tolerance carries the rest). Seeds are uv guesses at equal world parameter steps; error is the deviation from the world curve reached, its distance from the surface included. Invalid, without fitting, when that distance at the breaks already reaches budget.
static NurbsCurve fit_pcurve(const NurbsCurve& world, const SupportView& srf, const Preimage& pre, const std::vector<Point>& seeds,
                             const Point& first, const Point& last, double tol, double& error, double budget = INFINITY) {

    const double a = world.domain_start();
    const double b = world.domain_end();
    const auto near = [&](const Point& p, const std::vector<Point>& guesses, double t) {
        const double f = std::clamp((t - a) / (b - a), 0.0, 1.0) * (guesses.size() - 1);
        const size_t i = std::min((size_t)f, guesses.size() - 2);

        return pre(p, guesses[i] + (guesses[i + 1] - guesses[i]) * (f - i));
    };
    // The seeds swept by continuation (ShapeAnalysis_Surface::NextValueOfUV): each preimage from the previous one, unless it lands farther than the tolerance plus twice the previous gap and the seed's lands closer.
    std::vector<Point> track(2 * seeds.size() - 1);
    std::vector<double> gaps(track.size());
    const auto target = [&](size_t k) { return k == 0 ? first : k + 1 == track.size() ? last : world.point_at(a + (b - a) * k / (track.size() - 1)); };

    for (size_t k = 0; k < track.size(); k++) {
        const double t = a + (b - a) * k / (track.size() - 1);
        const Point p = target(k);
        const auto gap = [&](const Point& uv) { return Point(srf.point(uv[0], uv[1])).distance(p); };
        track[k] = k == 0 ? near(p, seeds, t) : pre(p, track[k - 1]);
        gaps[k] = gap(track[k]);

        if (k > 0 && gaps[k] > tol + 2.0 * gaps[k - 1]) {
            const Point other = near(p, seeds, t);
            const double h = gap(other);

            if (h < gaps[k]) {
                track[k] = other;
                gaps[k] = h;
            }
        }
    }

    // Swept back the same way from the last seed: a preimage that stayed behind where the surface idles or folds under the curve is taken from the one after it.
    for (size_t k = track.size(); k-- > 0;)
        if (k + 1 == track.size() || gaps[k] > tol + 2.0 * gaps[k + 1]) {
            const Point p = target(k), other = k + 1 == track.size() ? near(p, seeds, b) : pre(p, track[k + 1]);
            const double h = Point(srf.point(other[0], other[1])).distance(p);

            if (h < gaps[k]) {
                track[k] = other;
                gaps[k] = h;
            }
        }

    const auto value = [&](double t) { return near(t == a ? first : t == b ? last : world.point_at(t), track, t); };
    std::vector<double> breaks = world.get_span_vector();
    const std::vector<double> lines[2] = {srf.get_span_vector(0), srf.get_span_vector(1)};

    const int samples = std::clamp(256 / (int)breaks.size(), 2, 16);

    for (size_t i = 1, n = breaks.size(); i < n; i++) {
        double t0 = breaks[i - 1];
        Point p0 = value(t0);

        for (int k = 1; k <= samples; k++) {
            const double t1 = breaks[i - 1] + (breaks[i] - breaks[i - 1]) * k / samples;
            const Point p1 = value(t1);

            for (int dir = 0; dir < 2; dir++)
                for (double knot : lines[dir]) {
                    double lo = t0;
                    double hi = t1;
                    double flo = p0[dir] - knot;
                    double fhi = p1[dir] - knot;
                    double m = lo;
                    int side = 0;

                    if (!(flo * fhi < 0))
                        continue;

                    // Regula falsi, Illinois variant: the end kept twice has its value halved.
                    for (int it = 0; it < 60 && hi - lo > (b - a) * 1e-14; it++) {
                        m = lo + (hi - lo) * flo / (flo - fhi);
                        const double fm = value(m)[dir] - knot;

                        if (std::abs(fm) <= 1e-14 * (1.0 + std::abs(knot)))
                            break;

                        if (fm * flo > 0) {
                            lo = m;
                            flo = fm;
                            fhi *= side == -1 ? 0.5 : 1.0;
                            side = -1;
                        } else {
                            hi = m;
                            fhi = fm;
                            flo *= side == 1 ? 0.5 : 1.0;
                            side = 1;
                        }
                    }

                    breaks.push_back(m);
                }

            t0 = t1;
            p0 = p1;
        }
    }

    std::sort(breaks.begin(), breaks.end());
    breaks.erase(std::unique(breaks.begin(), breaks.end(), [&](double x, double y) { return y - x <= (b - a) * 1e-5; }), breaks.end());
    breaks.back() = b;

    std::vector<Point> at;
    std::vector<Point> mid;
    error = 0.0;

    for (size_t i = 0; i < breaks.size(); i++) {
        at.push_back(value(breaks[i]));

        if (i > 0) {
            const double t = 0.5 * (breaks[i - 1] + breaks[i]);
            mid.push_back(value(t));
            error = std::max(error, Point(srf.point(mid.back()[0], mid.back()[1])).distance(world.point_at(t)));
        }
    }

    const double off = error;

    if (off >= budget)
        return NurbsCurve();

    // At a pole the collapsed coordinate of an end follows the curve leaving it: just after it where the end is on the pole, else from far enough for the angle an end beside it has to mean nothing.
    for (Point* end : {&at.front(), &at.back()}) {
        const bool front = end == &at.front();
        const double beside = Point(srf.point((*end)[0], (*end)[1])).distance(front ? first : last);
        const double step = std::min(beside * 1e7, 0.375) * (front ? breaks[1] - a : b - breaks[breaks.size() - 2]), least = (b - a) * 1e-7;
        const auto past = [&](double h) { return value(front ? a + h : b - h); };

        for (int dir = 0; dir < 2; dir++)
            if (collapsed_dir(srf, *end, dir))
                (*end)[dir] = step <= least ? past(least)[dir] : 2.0 * past(step)[dir] - past(2.0 * step)[dir];
    }

    const auto deviation = [&](const NurbsCurve& pc, double t0, double t1) {
        double e = 0.0;

        for (int k = 1; k < 8; k++) {
            const Point q = pc.point_at(t0 + (t1 - t0) * k / 8.0);
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(world.point_at(t0 + (t1 - t0) * k / 8.0)));
        }

        return e;
    };

    for (int fixed = 0; fixed < 2; fixed++) {
        const int moving = 1 - fixed;
        const double c = at[0][fixed];
        bool iso = true;

        for (const std::vector<Point>* points : {&at, &mid})
            for (const Point& p : *points)
                iso = iso && std::abs(p[fixed] - c) <= 1e-13 * (1.0 + std::abs(c));

        NurbsCurve pc(3, true, 2, (int)breaks.size());
        pc.m_nurbsknot = breaks;
        double w = 1.0;

        for (size_t i = 0; iso && i < breaks.size(); i++) {
            if (i > 0)
                w *= (mid[i - 1][moving] - at[i - 1][moving]) / (at[i][moving] - mid[i - 1][moving]);

            Point q = at[i];
            q[fixed] = c;
            iso = w > 0.0 && std::isfinite(w) && pc.set_cv_4d((int)i, q[0] * w, q[1] * w, 0.0, w);
        }

        error = 0.0;

        for (size_t i = 1; iso && i < breaks.size(); i++)
            error = std::max(error, deviation(pc, breaks[i - 1], breaks[i]));

        if (iso && pc.is_valid() && error <= off + tol / 64)
            return pc;
    }

    // One-sided jets inside the span toward t + h: the surface jets solved where the world curve is on the surface, else fourth-order differences of the preimage.
    const auto jets = [&](double t, double h, Vector& d1, Vector& d2) {
        const double inside = t + h * 1e-9;
        const Point p = value(inside);

        if (Point(srf.point(p[0], p[1])).distance(world.point_at(inside)) <= tol * 1e-3 && uv_jets(world, srf, inside, p, d1, d2))
            return true;

        std::array<Point, 5> f;

        for (int k = 0; k < 5; k++)
            f[k] = value(t + h * 0.01 * k);

        const double step = h * 0.01;
        d1 = ((f[1] - f[0]) * 48.0 - (f[2] - f[0]) * 36.0 + (f[3] - f[0]) * 16.0 - (f[4] - f[0]) * 3.0) * (1.0 / (12.0 * step));
        d2 = ((f[1] - f[0]) * -104.0 + (f[2] - f[0]) * 114.0 - (f[3] - f[0]) * 56.0 + (f[4] - f[0]) * 11.0) * (1.0 / (12.0 * step * step));

        return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
    };
    std::vector<nurbs_hermite::QuinticSpan> spans;
    double far = 0.0;
    error = 0.0;
    std::function<bool(double, double, const Point&, const Point&, int, double)> fill = [&](double t0, double t1, const Point& p0, const Point& p1, int depth, double above) {
        nurbs_hermite::QuinticSpan s{t0, t1, p0, p1, Vector(), Vector(), Vector(), Vector()};

        if (!jets(t0, t1 - t0, s.start_derivative, s.start_second) || !jets(t1, t0 - t1, s.end_derivative, s.end_second))
            return false;

        double e = 0.0;
        double gap = 0.0;

        for (int k = 1; k < 8; k++) {
            const Point q = quintic_at(s, k / 8.0);
            const Point p = value(t0 + (t1 - t0) * k / 8.0);
            const Point on = Point(srf.point(p[0], p[1]));
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(on));
            gap = std::max(gap, on.distance(world.point_at(t0 + (t1 - t0) * k / 8.0)));
        }

        // Halving stops where it no longer halves the deviation: the preimage is not smooth there (a loose curve near a fold or a stall).
        if (e > std::max(tol / 64, gap / 4) && depth < 30 && spans.size() < 4000 && (depth < 4 || e < 0.5 * above)) {
            const double tm = 0.5 * (t0 + t1);
            const Point pm = value(tm);

            return fill(t0, tm, p0, pm, depth + 1, e) && fill(tm, t1, pm, p1, depth + 1, e);
        }

        error = std::max(error, e + gap);
        far = std::max(far, gap);
        spans.push_back(s);

        return true;
    };

    bool filled = true;

    for (size_t i = 1; filled && i < breaks.size(); i++)
        filled = fill(breaks[i - 1], breaks[i], at[i - 1], at[i], 0, INFINITY);

    const NurbsCurve quintic = filled ? nurbs_hermite::quintic(spans) : NurbsCurve();

    if (quintic.is_valid() && error <= std::max(1e3 * tol, 2.0 * far))
        return quintic;

    // Where the preimage does not settle (a curve far off its surface, or stalling over a collapsed stretch of it) the polyline of the swept seeds in the world's parameter bounds the error instead.
    track.front() = at.front();
    track.back() = at.back();
    NurbsCurve line = NurbsCurve::create(false, 1, track);
    double line_error = 0.0;

    for (size_t k = 0; k < track.size(); k++)
        line.m_nurbsknot[k] = a + (b - a) * k / (track.size() - 1);

    for (size_t k = 1; k < track.size() && line.is_valid(); k++)
        line_error = std::max(line_error, deviation(line, line.m_nurbsknot[k - 1], line.m_nurbsknot[k]));

    if (quintic.is_valid() && error <= line_error)
        return quintic;

    error = line_error;

    return line;
}

/// Bounds of a surface's partial derivatives as BSplSLib::Resolution takes them: its degree times the largest step between control points, in the sum of its
/// coordinates, over the knot span it covers; where the weights vary across that direction, the step of the weighted differences to every control point near it
/// over the smallest weight; both by the square root of 2.
static std::array<double, 2> partial_bounds(const NurbsSurface& s) {

    std::array<double, 2> bound = {0.0, 0.0};
    double low = INFINITY;

    for (int i = 0; i < s.cv_count(0); i++)
        for (int j = 0; j < s.cv_count(1); j++)
            low = std::min(low, s.weight(i, j));

    for (int dir = 0; dir < 2; dir++) {
        const int along = s.cv_count(dir), across = s.cv_count(1 - dir), degree = s.degree(dir), other = s.degree(1 - dir);
        const auto pole = [&](int i, int j) { return dir == 0 ? s.get_cv(i, j) : s.get_cv(j, i); };
        const auto weight = [&](int i, int j) { return dir == 0 ? s.weight(i, j) : s.weight(j, i); };
        bool rational = false;

        for (int i = 0; i < along && !rational; i++)
            for (int j = 1; j < across && !rational; j++)
                rational = std::abs(weight(i, j) - weight(i, j - 1)) > std::abs(weight(i, j - 1)) * std::numeric_limits<double>::epsilon();

        for (int i = 1; i < along; i++) {
            const double span = s.nurbsknot(dir, i - 1 + degree) - s.nurbsknot(dir, i - 1);

            if (!(span > 0.0))
                continue;

            for (int j = 0; j < across; j++) {
                const Point p = pole(i, j), q = pole(i - 1, j);
                const double wp = weight(i, j), wq = weight(i - 1, j);

                if (!rational) {
                    bound[dir] = std::max(bound[dir], degree * (std::abs(p[0] - q[0]) + std::abs(p[1] - q[1]) + std::abs(p[2] - q[2])) / span);
                    continue;
                }

                for (int k = std::max(0, i - degree - 1); k <= std::min(along - 1, i + 2 * degree + 1); k++)
                    for (int l = std::max(0, j - other - 1); l <= std::min(across - 1, j + 2 * other + 1); l++) {
                        const Point c = pole(k, l);
                        double step = 0.0;

                        for (int d = 0; d < 3; d++)
                            step += std::abs((c[d] - p[d]) * wp - (c[d] - q[d]) * wq);

                        bound[dir] = std::max(bound[dir], degree * step / span / low);
                    }
            }
        }

        bound[dir] *= std::sqrt(2.0);
    }

    return bound;
}

/// Closest uv of p on a surface by Newton from a guess, on the guess's branch of the periods tau_u, tau_v (0 when open).
static Point newton_uv(const NurbsSurface& srf, const Point& p, const Point& guess, double tau_u, double tau_v) {

    const std::pair<double, double> du = {srf.m_nurbsknot[0][srf.degree(0) - 1], srf.m_nurbsknot[0][srf.cv_count(0) - 1]};
    const std::pair<double, double> dv = {srf.m_nurbsknot[1][srf.degree(1) - 1], srf.m_nurbsknot[1][srf.cv_count(1) - 1]};
    const double su = tau_u > 0.0 ? tau_u * std::floor((guess[0] - du.first) / tau_u) : 0.0;
    const double sv = tau_v > 0.0 ? tau_v * std::floor((guess[1] - dv.first) / tau_v) : 0.0;
    double u = std::clamp(guess[0] - su, du.first, du.second);
    double v = std::clamp(guess[1] - sv, dv.first, dv.second);

    const double span_u = du.second - du.first, span_v = dv.second - dv.first;

    for (int it = 0; it < 50; it++) {
        std::array<xyz, 6> s;

        if (!srf.jet(u, v, 2, s))
            break;

        // Gauss-Newton for four steps, then Newton on the squared distance (its Hessian takes the second partials, so a point off the
        // surface converges quadratically where Gauss-Newton crawls), Gauss-Newton again where that Hessian is not positive.
        const xyz r = s[0] - xyz(p);
        const double rem = std::sqrt(r.dot(r));
        if (rem <= 1e-14)
            break;
        const xyz& pu = s[3];
        const xyz& pv = s[1];
        double a = pu.dot(pu);
        double b = pu.dot(pv);
        double d = pv.dot(pv);
        const double na = a + s[5].dot(r), nb = b + s[4].dot(r), nd = d + s[2].dot(r);

        if (it >= 4 && na > 0.0 && nd > 0.0 && na * nd - nb * nb > 1e-12 * na * nd) {
            a = na;
            b = nb;
            d = nd;
        }

        const double det = a * d - b * b;

        if (!(a > 0.0 || d > 0.0))
            break;

        // Where one partial vanishes (a collapsed boundary) the step runs along the other.
        const bool singular = !(det > 1e-24 * a * d) || !(std::min(a, d) > 0.0);
        double nu = singular ? (a > 0.0 ? u - pu.dot(r) / a : u) : u - (d * pu.dot(r) - b * pv.dot(r)) / det;
        double nv = singular ? (a > 0.0 ? v : v - pv.dot(r) / d) : v - (a * pv.dot(r) - b * pu.dot(r)) / det;

        // A step leaving the domain stops on its boundary, the other coordinate then minimised along it.
        const bool out_u = nu < du.first || nu > du.second;

        if (out_u && d > 0.0)
            nv = v - pv.dot(r) / d;

        if ((nv < dv.first || nv > dv.second) && !out_u && a > 0.0)
            nu = u - pu.dot(r) / a;

        nu = std::clamp(nu, du.first, du.second);
        nv = std::clamp(nv, dv.first, dv.second);
        double step_u = nu - u, step_v = nv - v;
        if (const double scale = std::max(span_u > 0.0 ? std::abs(step_u) / (0.5 * span_u) : 0.0, span_v > 0.0 ? std::abs(step_v) / (0.5 * span_v) : 0.0); scale > 1.0) {
            step_u /= scale;
            step_v /= scale;
        }
        double alpha = 1.0;
        while (alpha > 1.0 / 32.0) {
            const double cu = std::clamp(u + alpha * step_u, du.first, du.second);
            const double cv = std::clamp(v + alpha * step_v, dv.first, dv.second);
            if (Point(srf.point(cu, cv)).distance(p) < rem)
                break;
            alpha *= 0.5;
        }
        nu = std::clamp(u + alpha * step_u, du.first, du.second);
        nv = std::clamp(v + alpha * step_v, dv.first, dv.second);
        if (Point(srf.point(nu, nv)).distance(p) >= rem)
            break;
        const bool done = std::abs(nu - u) <= 1e-12 * span_u && std::abs(nv - v) <= 1e-12 * span_v;
        u = nu;
        v = nv;

        if (done)
            break;
    }

    // On the seam of a closed direction both ends are the point: the one next to the guess.
    u += su + (tau_u > 0.0 ? tau_u * std::round((guess[0] - u - su) / tau_u) : 0.0);
    v += sv + (tau_v > 0.0 ? tau_v * std::round((guess[1] - v - sv) / tau_v) : 0.0);

    return Point(u, v, 0.0);
}

/// Chart uv of p on an analytic window, on the turn next to the guess; at a pole or apex the guess's u.
static Point analytic_uv(const AnFace& an, const Window& w, const Point& p, const Point& guess) {

    double s = 0.0;
    double t = 0.0;
    bool radial = false;
    std::tie(s, t, radial) = an_st_of(an, p);
    Point q = chart_point(an, w, Point(s, t, 0.0));
    q[0] = radial ? q[0] + 4.0 * std::round((guess[0] - q[0]) / 4.0) : guess[0];

    if (an.kind == 5)
        q[1] += 4.0 * std::round((guess[1] - q[1]) / 4.0);

    return q;
}

/// Face ids of a CLOSED_SHELL in sets joined by shared edges, one solid each (as OCCT splits a shell of disjoint parts), or of an OPEN_SHELL in one set; none for anything else.
static std::vector<std::vector<int>> shell_parts(const StepReader& r, int shell_id) {

    const StepEntity* sent = r.get(shell_id);
    const StepSubEntity* shell = sent ? sent->find("CLOSED_SHELL") : nullptr;
    const std::vector<int> faces = shell ? list_refs(shell->params) : sent && sent->find("OPEN_SHELL") ? list_refs(sent->find("OPEN_SHELL")->params) : std::vector<int>();

    if (!shell || faces.empty())
        return faces.empty() ? std::vector<std::vector<int>>() : std::vector<std::vector<int>>{faces};

    std::vector<int> part(faces.size());
    std::unordered_map<int, int> edge_part;

    for (size_t i = 0; i < faces.size(); i++)
        part[i] = (int)i;

    const auto root = [&](int i) {
        while (part[i] != i)
            i = part[i] = part[part[i]];

        return i;
    };

    for (size_t i = 0; i < faces.size(); i++) {
        const StepEntity* face = r.get(faces[i]);
        const StepSubEntity* sub = face ? face->find("ADVANCED_FACE") : nullptr;

        if (face && !sub)
            sub = face->find("FACE_SURFACE");

        for (int bid : sub ? list_refs(sub->params) : std::vector<int>())
            if (const std::optional<Bound> b = bound_loop(r, bid))
                for (int oe : b->oe_refs) {
                    const int ec = oriented_edge(r, oe).first;
                    const auto it = edge_part.emplace(ec, (int)i).first;
                    part[root((int)i)] = root(it->second);
                }
    }

    std::map<int, std::vector<int>> sets;

    for (size_t i = 0; i < faces.size(); i++)
        sets[root((int)i)].push_back(faces[i]);

    std::vector<std::vector<int>> out;

    for (const auto& kv : sets)
        out.push_back(kv.second);

    return out;
}

/// Faces of a closed shell oriented consistently (ShapeFix_Shell): within each set of faces joined by edges used twice, the faces whose uses repeat a neighbour's direction are flipped, the larger part keeping the file's orientation.
static void orient_shell(const BRep& brep, std::vector<BRepRef>& faces) {

    std::vector<std::vector<std::pair<int, int>>> uses(brep.m_edges.size());

    for (int k = 0; k < (int)faces.size(); k++)
        for (const BRepRef& wr : brep.m_faces[faces[k].index].wires)
            for (const BRepRef& er : brep.wire_edges(wr))
                if (!brep.m_edges[er.index].degenerated)
                    uses[er.index].push_back({k, brep_compose(faces[k].orientation, er.orientation) == BRepOrientation::Forward ? 1 : -1});

    std::vector<std::vector<std::pair<int, int>>> adjacent(faces.size());

    for (const std::vector<std::pair<int, int>>& u : uses)
        if (u.size() == 2 && u[0].first != u[1].first) {
            adjacent[u[0].first].push_back({u[1].first, u[0].second == u[1].second});
            adjacent[u[1].first].push_back({u[0].first, u[0].second == u[1].second});
        }

    std::vector<int> flip(faces.size(), -1);

    for (int seed = 0; seed < (int)faces.size(); seed++) {
        if (flip[seed] >= 0)
            continue;

        std::vector<int> part{seed};
        flip[seed] = 0;

        for (size_t i = 0; i < part.size(); i++)
            for (const std::pair<int, int>& next : adjacent[part[i]])
                if (flip[next.first] < 0) {
                    flip[next.first] = flip[part[i]] ^ next.second;
                    part.push_back(next.first);
                }

        const size_t flipped = std::count_if(part.begin(), part.end(), [&](int k) { return flip[k] == 1; });

        for (int k : part)
            if (flip[k] == (2 * flipped > part.size() ? 0 : 1))
                faces[k].orientation = brep_reverse(faces[k].orientation);
    }
}

/// BRep of one STEP shell, built face by face.
class BRepBuilder {
    StepReader& r; // Entity reader.
    double tolerance;
    BRep brep; // Brep under construction.
    std::unordered_map<int, int> vmap; // Brep vertex by VERTEX_POINT id.
    std::unordered_map<int, int> emap; // Brep edge by EDGE_CURVE id.
    std::vector<BRepRef> face_refs; // Face references in file order.
    std::map<int, std::tuple<int, int, double>> splits; // Edge split for a missing seam: its pieces and the normalized parameter of the cut.
    std::map<int, Surface> forms; // The file's analytic surface of a brep surface, over the window its face was read in.
    std::map<int, double> vertex_reach; // The farthest end of an edge's curve from a vertex, over an earlier read.
    std::map<int, double> held_tolerance; // Tolerance the faces read so far gave a vertex.
    std::vector<std::pair<int, double>> lacking; // Degenerated edge on a B-spline face: its vertex and the reach under which its gap is none.

public:

    std::map<int, double> reach; // The farthest end of an edge's curve from a vertex.
    std::map<int, double> line_gaps; // What OCCT's straight pcurve misses the curve of an EDGE_CURVE by.

    /// Construct over an entity reader, with the vertex reach of an earlier read.
    BRepBuilder(StepReader& reader, double precision, std::map<int, double> known = {}) : r(reader), tolerance(precision), vertex_reach(std::move(known)) {}

    /// Whether a degenerated edge was made across a gap that the curves of later edges would close: read again with the reach they give its vertex.
    bool reread() const {
        for (const auto& [vertex, under] : lacking)
            if (reach.at(vertex) > under)
                return true;
        return false;
    }

    /// The second use of an edge on the same surface is a seam: the forward use keeps curve_2d_index, the reversed one curve_2d_index_2.
    void attach_pcurve(int edge, int si, int c2, bool reversed_use) {

        for (BRepCurveOnSurface& pc : brep.m_edges[edge].pcurves) {
            if (pc.surface_index != si)
                continue;

            if (reversed_use) {
                pc.curve_2d_index_2 = c2;
            } else {
                pc.curve_2d_index_2 = pc.curve_2d_index;
                pc.curve_2d_index = c2;
            }

            return;
        }

        brep.add_pcurve(edge, si, c2);
    }

    /// ShapeFix_Wire::FixGaps2d: close a tiny non-collapsed UV gap where adjacent curves cross. One they do not cross at stays open, as OCCT's reader leaves it: the vertex covers it.
    /// Of two edges that share both their vertices, a crossing nearer the other vertex is not at this one (ShapeAnalysis_Wire::CheckIntersectingEdges).
    bool close_uv_gap_pair(const Surface& srf, int e1_idx, bool r1, NurbsCurve& c1, bool c1_at_start, int e2_idx, bool r2, NurbsCurve& c2, bool c2_at_start) {

        if (e1_idx == e2_idx || !c1.is_valid() || !c2.is_valid())
            return false;

        BRepEdge& e1 = brep.m_edges[e1_idx];
        BRepEdge& e2 = brep.m_edges[e2_idx];

        if (e1.degenerated || e2.degenerated)
            return false;

        const int v1 = r1 ? e1.start_vertex : e1.end_vertex;
        const int v2 = r2 ? e2.end_vertex : e2.start_vertex;

        if (v1 != v2)
            return false;

        const Point a = c1_at_start ? c1.point_at_start() : c1.point_at_end();
        const Point b = c2_at_start ? c2.point_at_start() : c2.point_at_end();

        if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
            return false;

        const int far1 = r1 ? e1.end_vertex : e1.start_vertex, far2 = r2 ? e2.start_vertex : e2.end_vertex;
        const auto here = [&](double u, double v) {
            const Point p = srf.point_at(u, v);
            return far1 != far2 || p.distance(brep.m_vertices[v1].point) < p.distance(brep.m_vertices[far1].point);
        };
        const auto crosses_uv = [&](const NurbsCurve& p, const NurbsCurve& q) {
            constexpr int N = 32;
            const auto sample = [](const NurbsCurve& c) {
                std::vector<Point> pts(N + 1);
                const double t0 = c.domain_start(), t1 = c.domain_end();
                for (int k = 0; k <= N; ++k)
                    pts[k] = c.point_at(t0 + (t1 - t0) * k / N);
                return pts;
            };
            const auto orient = [](const Point& o, const Point& u, const Point& v) {
                return (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
            };
            const std::vector<Point> sp = sample(p), sq = sample(q);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const double d1 = orient(sp[i], sp[i + 1], sq[j]), d2 = orient(sp[i], sp[i + 1], sq[j + 1]);
                    const double d3 = orient(sq[j], sq[j + 1], sp[i]), d4 = orient(sq[j], sq[j + 1], sp[i + 1]);
                    if (((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
                        && here(sq[j][0] + d1 / (d1 - d2) * (sq[j + 1][0] - sq[j][0]), sq[j][1] + d1 / (d1 - d2) * (sq[j + 1][1] - sq[j][1])))
                        return true;
                }
            return false;
        };

        if (!crosses_uv(c1, c2))
            return false;

        const Point pa = srf.point_at(a[0], a[1]), pb = srf.point_at(b[0], b[1]);
        const Point mpnt(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.0), pm = srf.point_at(mpnt[0], mpnt[1]);
        const double span3 = pa.distance(pb), half = std::max(pa.distance(pm), pb.distance(pm));
        const double lim = 2.0 * std::max({vertex_tolerance(v1), e1.tolerance, e2.tolerance, r.uncertainty()});

        if (!(span3 > 1e-9) || span3 > lim || half > 0.75 * span3 + 1e-12)
            return false;

        const auto edge_chord = [&](int e_idx) {
            const BRepEdge& e = brep.m_edges[e_idx];
            if (e.curve_3d_index < 0)
                return 0.0;
            const Curve c3 = brep.edge_curve(e_idx);
            const auto [t0, t1] = c3.domain();
            const Point p0 = c3.point_at(t0), p1 = c3.point_at(0.5 * (t0 + t1)), p2 = c3.point_at(t1);
            return std::max({p0.distance(p2), p0.distance(p1), p1.distance(p2)});
        };

        if (half > 0.1 * edge_chord(e1_idx) || half > 0.1 * edge_chord(e2_idx))
            return false;

        const auto set_end = [](NurbsCurve& c, bool at_start, const Point& target) {
            if (c.degree() == 1)
                c.increase_degree(2);
            const int idx = at_start ? 0 : c.cv_count() - 1;
            const auto [x, y, z, w] = c.get_cv_4d(idx);
            c.set_cv_4d(idx, target[0] * w, target[1] * w, z, w);
        };

        set_end(c1, c1_at_start, mpnt);
        set_end(c2, c2_at_start, mpnt);
        const auto world_end = [&](int e_idx, bool at_end) {
            const Curve c3 = brep.edge_curve(e_idx);
            return c3.point_at(at_end ? c3.domain().second : c3.domain().first);
        };

        if (e1.curve_3d_index >= 0)
            e1.tolerance = std::max(e1.tolerance, pm.distance(world_end(e1_idx, !r1)));

        if (e2.curve_3d_index >= 0)
            e2.tolerance = std::max(e2.tolerance, pm.distance(world_end(e2_idx, r2)));

        reach[v1] = std::max(reach[v1], pm.distance(brep.m_vertices[v1].point));
        return true;
    }

    /// ShapeAnalysis_Wire::CheckIntersectingEdges and ShapeFix_Wire::FixIntersectingEdges out of TopoMode, for an edge and the next on a surface whose pcurves cross beside their vertex:
    /// each edge takes half the gap of the crossing plus how far it runs off the chord from there to the vertex (ComputeLocalDeviation), and the vertex the crossing where that is no less.
    void fix_intersecting_edges(int si, const BRepRef& er1, const BRepRef& er2, bool& current) {
        const bool r1 = er1.orientation == BRepOrientation::Reversed, r2 = er2.orientation == BRepOrientation::Reversed;
        BRepEdge& e1 = brep.m_edges[er1.index];
        BRepEdge& e2 = brep.m_edges[er2.index];
        const auto pcurve = [&](const BRepEdge& e, bool rev, std::pair<double, double>& range) -> std::optional<Curve2d> {
            for (const BRepCurveOnSurface& use : e.pcurves)
                if (const int index = rev && use.curve_2d_index_2 >= 0 ? use.curve_2d_index_2 : use.curve_2d_index; use.surface_index == si && index >= 0) {
                    range = brep.pcurve_range(use, index == use.curve_2d_index_2);
                    Curve2d c = brep.m_curves_2d[index];
                    c.set_domain(range.first, range.second);
                    return c;
                }
            return std::nullopt;
        };
        std::pair<double, double> d1, d2;
        const std::optional<Curve2d> c1 = pcurve(e1, r1, d1), c2 = pcurve(e2, r2, d2);
        const int v = r1 ? e1.start_vertex : e1.end_vertex;
        if (!c1 || !c2 || v != (r2 ? e2.end_vertex : e2.start_vertex) || e1.curve_3d_index < 0 || e2.curve_3d_index < 0 || !(d1.second - d1.first > 1e-9) || !(d2.second - d2.first > 1e-9))
            return;
        const double end1 = r1 ? d1.first : d1.second, end2 = r2 ? d2.second : d2.first;
        if (const Point a = c1->point_at(end1), b = c2->point_at(end2); a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
            return;
        if (!current) {
            brep.update_tolerances();
            current = true;
        }
        const Curve w1 = brep.edge_curve(er1.index), w2 = brep.edge_curve(er2.index);
        const auto on1 = [&, e = brep.edge_range(er1.index)](double t) { return e.first + (e.second - e.first) * (t - d1.first) / (d1.second - d1.first); };
        const auto on2 = [&, e = brep.edge_range(er2.index)](double t) { return e.first + (e.second - e.first) * (t - d2.first) / (d2.second - d2.first); };
        const Point pnt = brep.m_vertices[v].point, before = brep.m_vertices[r1 ? e1.end_vertex : e1.start_vertex].point;
        const bool closed = (r1 ? e1.end_vertex : e1.start_vertex) == (r2 ? e2.start_vertex : e2.end_vertex);
        const double max_tolerance = std::max(1.0, r.uncertainty());
        // The vertex as ShapeAnalysis_Edge::CheckVertexTolerance leaves it: 1.0000001 times the gap that sets it.
        const double held = 1.0000001 * brep.m_vertices[v].tolerance;
        double tol = held, range1 = INFINITY, range2 = INFINITY;
        const double tolt = std::min(tol, std::max({e1.tolerance, e2.tolerance, r.uncertainty()}));
        const auto middle = [](const Curve2d& c, const std::pair<double, double>& d, const Point& p) { return std::min(c.point_at(d.first).distance(p), c.point_at(d.second).distance(p)) > 1e-10; };
        const auto off = [&](const Curve& c, const Point& pint, double f, double l) {
            const Vector chord = pnt - pint;
            double dev = 0.0;
            for (int i = 1; i < 10; ++i)
                dev = std::max(dev, (c.point_at(f + i * (l - f) / 10) - pint).cross(chord).magnitude() / chord.magnitude());
            return dev;
        };
        for (const curve_intersection::Hit& hit : curve_intersection::intersect(c1->nurbs(), c2->nurbs(), 1e-10).points) {
            const double t1 = c1->kind() == Curve::Kind::Nurbs ? hit.a : c1->closest_parameter(hit.point), t2 = c2->kind() == Curve::Kind::Nurbs ? hit.b : c2->closest_parameter(hit.point);
            if ((!middle(*c1, d1, hit.point) && !middle(*c2, d2, hit.point)) || t1 < d1.first - 1e-9 || t1 > d1.second + 1e-9 || t2 < d2.first - 1e-9 || t2 > d2.second + 1e-9)
                continue;
            const Point pi1 = w1.point_at(on1(t1)), pi2 = w2.point_at(on2(t2)), pint((pi1[0] + pi2[0]) / 2, (pi1[1] + pi2[1]) / 2, (pi1[2] + pi2[2]) / 2);
            const double dist = std::max(pi1.distance(pnt), pi2.distance(pnt)), near1 = std::abs(end1 - t1), near2 = std::abs(end2 - t2);
            if (dist <= tolt || (closed && dist >= pint.distance(before)) || (near1 > range1 && near2 > range2))
                continue;
            const double rad = 0.5 * pi1.distance(pi2);
            double newtol = 1.0001 * (pnt.distance(pint) + rad);
            if (const double te1 = rad + off(w1, pint, on1(t1), on1(end1)), te2 = rad + off(w2, pint, on2(end2), on2(t2)); newtol > tol && std::max(te1, te2) < std::min(max_tolerance, newtol)) {
                if (e1.tolerance < te1 || e2.tolerance < te2)
                    for (const auto& [e, te] : {std::pair{&e1, te1}, std::pair{&e2, te2}}) {
                        e->tolerance = std::max(e->tolerance, 1.000001 * te);
                        for (const int u : {e->start_vertex, e->end_vertex})
                            brep.m_vertices[u].tolerance = std::max(brep.m_vertices[u].tolerance, 1.000001 * te);
                    }
                newtol = 1.000001 * std::max(te1, te2);
            }
            if (newtol <= max_tolerance) {
                range1 = near1;
                range2 = near2;
                tol = std::max(tol, newtol);
            }
        }
        if (tol > held)
            brep.m_vertices[v].tolerance = std::max(brep.m_vertices[v].tolerance, tol);
    }

    /// Close non-collapsed UV gaps in pending loops before face orientation and splitting.
    void close_uv_gaps(int si, std::vector<std::vector<PendingEdge>>& loops) {

        const Surface& srf = brep.m_surfaces[si];

        for (std::vector<PendingEdge>& lp : loops)
            for (size_t i = 0; i < lp.size(); ++i) {
                PendingEdge& cur = lp[i];
                PendingEdge& nxt = lp[(i + 1) % lp.size()];

                if (close_uv_gap_pair(srf, cur.edge, cur.reversed, cur.c2d, false, nxt.edge, nxt.reversed, nxt.c2d, true))
                    cur.along = nxt.along = NurbsCurve();
            }
    }

    /// Face from its surface and loops (outer first), oriented in the shell by reversed_face; when the closed outer loop runs clockwise on the surface (an inconsistent file) every loop is turned around (ShapeFix_Face::FixOrientation).
    void finish_face(int si, bool reversed_face, std::vector<std::vector<PendingEdge>> loops) {

        if (loops.empty() || loops.front().empty())
            throw std::runtime_error("face has no edge loop");

        close_uv_gaps(si, loops);

        double area = 0.0;
        double size = 0.0;

        Point a = loops.front().back().c2d.point_at_end();
        for (const PendingEdge& pe : loops.front())
            for (int k = 0; k <= 16; k++) {
                const double t0 = pe.c2d.domain_start();
                const double t1 = pe.c2d.domain_end();
                const Point b = pe.c2d.point_at(t0 + (t1 - t0) * k / 16.0);
                area += a[0] * b[1] - b[0] * a[1];
                size = std::max(size, b.distance(loops.front().front().c2d.point_at_start()));
                a = b;
            }

        // Whether a loop comes back to where it began: what its vertex covers is no gap; ends at one point of the surface that lie apart here are a turn or a pole apart.
        const auto comes_back = [&](const std::vector<PendingEdge>& lp, double extent) {
            const Point p = lp.back().c2d.point_at_end(), q = lp.front().c2d.point_at_start();
            if (p.distance(q) <= 1e-6 * extent)
                return true;
            const auto lift = [&](double t) { return brep.m_surfaces[si].point_at(p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t); };
            const double gap = lift(0.0).distance(lift(1.0));
            return gap > 1e-7 && lift(0.5).distance(lift(0.0)) <= gap && lift(0.5).distance(lift(1.0)) <= gap;
        };

        const auto reverse_loop = [](std::vector<PendingEdge>& lp) {
            std::reverse(lp.begin(), lp.end());
            for (PendingEdge& pe : lp) {
                pe.reversed = !pe.reversed;
                if (!pe.c2d.reverse())
                    throw std::runtime_error("pcurve could not be reversed");
            }
        };

        if (area < 0.0 && comes_back(loops.front(), size))
            reverse_loop(loops.front());

        // A loop that comes back to one of its vertices at the same point of the surface is two loops, split there
        // (ShapeFix_Face::FixLoopWire); at a seam or across a pole the points differ, and a degenerated edge makes no loop (ShapeAnalysis_Wire::CheckLoop).
        const auto start = [&](const PendingEdge& pe) { return pe.reversed ? brep.m_edges[pe.edge].end_vertex : brep.m_edges[pe.edge].start_vertex; };
        bool split = false;
        for (size_t k = 0; k < loops.size(); k++)
            for (size_t a = 0; a < loops[k].size(); a++)
                for (size_t b = a + 2; b < loops[k].size() && b - a < loops[k].size() - 1; b++) {
                    const Point p = loops[k][a].c2d.point_at_start(), q = loops[k][b].c2d.point_at_start();
                    if (start(loops[k][a]) != start(loops[k][b]) || brep.m_edges[loops[k][a].edge].degenerated || brep.m_edges[loops[k][b].edge].degenerated ||
                        p.distance(q) > 1e-9 * (1.0 + std::abs(p[0]) + std::abs(p[1])))
                        continue;
                    std::vector<PendingEdge> piece(loops[k].begin() + a, loops[k].begin() + b);
                    loops[k].erase(loops[k].begin() + a, loops[k].begin() + b);
                    loops.push_back(std::move(piece));
                    split = true;
                    b = a + 1;
                }

        // Loops running counterclockwise each bound a face of their own with the clockwise loops inside them (ShapeFix_Face::FixSplitFace).
        std::vector<std::vector<Point>> polygons;
        std::vector<double> areas;
        std::vector<uint8_t> closed;

        for (const std::vector<PendingEdge>& lp : loops) {
            polygons.emplace_back();
            areas.push_back(0.0);
            double poly_size = 0.0;

            for (const PendingEdge& pe : lp)
                for (int k = 0; k < 16; k++) {
                    polygons.back().push_back(pe.c2d.point_at(pe.c2d.domain_start() + (pe.c2d.domain_end() - pe.c2d.domain_start()) * k / 16.0));
                    poly_size = std::max(poly_size, polygons.back().back().distance(lp.front().c2d.point_at_start()));
                }

            for (size_t k = 0; k < polygons.back().size(); k++) {
                const Point& a = polygons.back()[k];
                const Point& b = polygons.back()[(k + 1) % polygons.back().size()];
                areas.back() += a[0] * b[1] - b[0] * a[1];
            }

            closed.push_back(comes_back(lp, poly_size));
        }

        // The outer loop runs counterclockwise: a clockwise first loop a split left first gives way to the largest that does.
        const size_t largest = std::max_element(areas.begin(), areas.end()) - areas.begin();
        if (split && areas[0] < 0.0 && areas[largest] > 0.0) {
            std::swap(loops[0], loops[largest]);
            std::swap(polygons[0], polygons[largest]);
            std::swap(areas[0], areas[largest]);
            std::swap(closed[0], closed[largest]);
        }

        const auto inside = [](const std::vector<Point>& polygon, const Point& p) {
            bool in = false;

            for (size_t k = 0, j = polygon.size() - 1; k < polygon.size(); j = k++)
                if ((polygon[k][1] > p[1]) != (polygon[j][1] > p[1]) &&
                    p[0] < polygon[j][0] + (polygon[k][0] - polygon[j][0]) * (p[1] - polygon[j][1]) / (polygon[k][1] - polygon[j][1]))
                    in = !in;

            return in;
        };

        // Whether a loop lies in no other, nor would a turn away (ShapeFix_Face::FixOrientation); the others are drawn finely, as a hole may lie close to their edge.
        const auto apart = [&](size_t k) {
            const auto form = forms.find(si);
            const std::pair<double, double> span = surface_periods(brep.m_surfaces[si].nurbs());
            // The chart of a round surface runs in quarter arcs, that of a swept one in its own parameters.
            const auto turn = [&](int d) { return form == forms.end() ? (d == 0 ? span.first : span.second) : form->second.period(d) / (form->second.kind() < Surface::Kind::Revolution ? PI_2 : 1.0); };
            for (size_t j = 0; j < loops.size(); j++) {
                if (j == k)
                    continue;
                std::vector<Point> fine;
                for (const PendingEdge& pe : loops[j])
                    for (int i = 0; i < 256; i++)
                        fine.push_back(pe.c2d.point_at(pe.c2d.domain_start() + (pe.c2d.domain_end() - pe.c2d.domain_start()) * i / 256.0));
                for (const Point& p : polygons[k])
                    for (int t = 0; t < 9; t++)
                        if (inside(fine, Point(p[0] + (t % 3 - 1) * turn(0), p[1] + (t / 3 - 1) * turn(1), 0.0)))
                            return false;
            }
            return std::find(closed.begin(), closed.end(), 0) == closed.end();
        };
        // A counterclockwise loop inside another is turned around into its hole, a clockwise one apart from all others into a boundary.
        for (size_t k = 1; k < loops.size(); k++) {
            if (!closed[k] || areas[k] == 0.0)
                continue;
            int depth = 0;
            for (size_t j = 0; j < loops.size(); j++)
                if (j != k && closed[j] && inside(polygons[j], polygons[k][0]))
                    depth++;
            if (areas[k] > 0.0 ? depth % 2 == 1 : depth == 0 && apart(k)) {
                reverse_loop(loops[k]);
                std::reverse(polygons[k].begin(), polygons[k].end());
                areas[k] = -areas[k];
            }
        }
        std::vector<size_t> outers = {0};

        for (size_t k = 1; k < loops.size(); k++)
            if (areas[k] > 0.0 && !inside(polygons[0], polygons[k][0]))
                outers.push_back(k);

        // Each loop's face: its own when it bounds one, else the first that holds it, else the first.
        std::vector<size_t> owner(loops.size(), 0);

        for (size_t k = 0; k < loops.size(); k++)
            for (size_t o : outers)
                if (o == k || (outers.size() > 1 && std::find(outers.begin(), outers.end(), k) == outers.end() && inside(polygons[o], polygons[k][0]))) {
                    owner[k] = o;
                    break;
                }

        for (size_t o : outers) {
            std::vector<BRepRef> wires;

            for (size_t k = 0; k < loops.size(); k++) {
                if (owner[k] != o)
                    continue;

                std::vector<BRepRef> refs;

                for (const PendingEdge& pe : loops[k]) {
                    NurbsCurve c = pe.reversed && pe.along.is_valid() ? pe.along : pe.c2d;

                    if (!pe.reversed || pe.along.is_valid() || c.reverse())
                        attach_pcurve(pe.edge, si, brep.add_curve_2d(c), pe.reversed);

                    refs.push_back({pe.edge, pe.reversed ? BRepOrientation::Reversed : BRepOrientation::Forward});
                }

                if (!refs.empty())
                    wires.insert(k == o ? wires.begin() : wires.end(), {brep.add_wire(refs), BRepOrientation::Forward});
            }

            const int fi = brep.add_face(si, wires);
            face_refs.push_back({fi, reversed_face ? BRepOrientation::Reversed : BRepOrientation::Forward});
        }
    }

    /// Return the brep vertex of a VERTEX_POINT, creating it once.
    int get_vertex(int vp_id) {

        const auto it = vmap.find(vp_id);

        if (it != vmap.end())
            return it->second;

        const std::optional<Point> p = r.get_vertex_point(vp_id);

        if (!p)
            throw std::runtime_error("vertex #" + std::to_string(vp_id) + " is not a VERTEX_POINT");

        return vmap[vp_id] = brep.add_vertex(*p);
    }

    /// Cartesian trim selectors of a circle are physical bounds, not disposable wrappers.
    std::optional<Point> cartesian_trim(const StepParam& selector) {
        for (int id : all_refs(selector.list)) {
            const StepEntity* point = r.get(id);
            if (point && point->has("CARTESIAN_POINT")) return r.get_point(id);
        }
        return std::nullopt;
    }

    /// Partition is a proposal; preserve the actual trim angles and circular locus.
    int trimmed_circle_quarter_count(const Axis2& axis, double radius, const Point& start, const Point& end) const {
        const double first = angle_of(axis, start);
        double last = angle_of(axis, end);
        if (last == first) return 0;
        if (last < first) last += 2 * PI;
        const double span = last - first;
        const int quarters = static_cast<int>(std::floor(span / PI_2 + .5));
        if (quarters < 1 || quarters > 4 || !(span / quarters < PI)) return 0;
        const double endpoint_gap = 2 * radius * std::abs(std::sin((span - quarters * PI_2) * .5));
        return std::isfinite(endpoint_gap) && endpoint_gap <= tolerance ? quarters : 0;
    }

    NurbsCurve trimmed_circle(const StepSubEntity& trim, const Point& start, const Point& end,
                              bool edge_sense) {
        if (trim.params.size() < 6 || trim.params[4].tag != StepTag::Enum ||
            (trim.params[4].str != "T" && trim.params[4].str != "F") ||
            trim.params[5].tag != StepTag::Enum || trim.params[5].str != "CARTESIAN")
            return NurbsCurve();
        const int basis_id = first_ref(trim.params);
        const StepEntity* basis = r.get(basis_id);
        const StepSubEntity* circle = basis ? basis->find("CIRCLE") : nullptr;
        const auto first = cartesian_trim(trim.params[2]), last = cartesian_trim(trim.params[3]);
        if (!circle || !first || !last || first->distance(*last) == 0) return NurbsCurve();
        const Point expected_start = edge_sense ? *first : *last;
        const Point expected_end = edge_sense ? *last : *first;
        if (!(start.distance(expected_start) <= tolerance) || !(end.distance(expected_end) <= tolerance))
            return NurbsCurve();
        const int axis_id = first_ref(circle->params);
        const auto radii = nums(circle->params);
        const Axis2 axis = r.get_axis2(axis_id);
        if (!axis.ok || radii.empty() || !std::isfinite(radii[0]) || !(radii[0] > 0)) return NurbsCurve();
        for (const Point& endpoint : {start, end}) {
            const double angle = angle_of(axis, endpoint);
            const Point on_circle = axis.origin + (axis.ax * std::cos(angle) + axis.ay * std::sin(angle)) * radii[0];
            if (!(on_circle.distance(endpoint) <= tolerance)) return NurbsCurve();
        }
        const bool forward = (trim.params[4].str == "T") == edge_sense;
        const Point& arc_start = forward ? start : end;
        const Point& arc_end = forward ? end : start;
        const int quarters = trimmed_circle_quarter_count(axis, radii[0], arc_start, arc_end);
        NurbsCurve result = circle_nurbs(axis, radii[0], arc_start, arc_end, quarters, true);
        if (!forward && !result.reverse()) return NurbsCurve();
        return result;
    }

    /// The part of a basis B-spline between the edge vertices, the whole curve when its ends are already there.
    NurbsCurve trimmed_to(NurbsCurve c, const Point& vs, const Point& ve) const {

        const double tol = std::max(tolerance, r.uncertainty());
        const double t0 = c.closest_parameter(vs);
        const double t1 = c.closest_parameter(ve);
        const double span = c.domain_end() - c.domain_start();
        double extent = 0.0;

        for (int k = 1; k <= 8; ++k)
            extent = std::max(extent, c.point_at(c.domain_start() + span * k / 8.0).distance(c.point_at_start()));

        const double loop_tol = extent > 0.0 ? std::max(tol, 1e-2 * extent) : tol;

        if (vs.distance(ve) <= tol && c.point_at_start().distance(c.point_at_end()) <= loop_tol) {
            if (t0 > c.domain_start() + 1e-9 * span && t0 < c.domain_end() - 1e-9 * span &&
                c.point_at(t0).distance(vs) + tol < std::min(c.point_at_start().distance(vs), c.point_at_end().distance(vs))) {
                NurbsCurve head = c, tail = c;

                if (head.trim(t0, c.domain_end()) && tail.trim(c.domain_start(), t0)) {
                    const NurbsCurve reamed = joined(head, tail);

                    if (reamed.is_valid())
                        return reamed;
                }
            }

            return c;
        }

        if (std::abs(t0 - c.domain_start()) <= 1e-9 * span && std::abs(t1 - c.domain_end()) <= 1e-9 * span)
            return c;

        const double first = !(t0 < t1) && c.point_at_start().distance(vs) <= tol ? c.domain_start() : t0;
        const double last = !(first < t1) && c.point_at_end().distance(ve) <= tol ? c.domain_end() : t1;
        NurbsCurve head = c;
        NurbsCurve tail = c;

        if (!(first < last) && c.point_at_start().distance(c.point_at_end()) <= loop_tol && head.trim(t0, c.domain_end()) &&
            tail.trim(c.domain_start(), t1)) {
            const NurbsCurve wrapped = joined(head, tail);

            if (wrapped.is_valid())
                return wrapped;
        }

        if (first > last + 1e-12 * span) {
            NurbsCurve rev = c;

            if (rev.trim(last, first) && rev.reverse())
                return rev;
        }

        if (std::abs(first - last) <= 1e-12 * span) {
            if (c.point_at_end().distance(vs) + c.point_at_start().distance(ve) < c.point_at_start().distance(vs) + c.point_at_end().distance(ve))
                c.reverse();

            return c;
        }

        if (!(first < last) || !c.trim(first, last))
            throw std::runtime_error("edge vertices do not bound a part of its B-spline curve");

        return c;
    }

    /// Exact 3D curve of an edge from vs to ve on its basis: line, polyline, circle, ellipse, hyperbola or B-spline, trimmed to the vertices; throws for any other curve.
    NurbsCurve edge_curve(int curve_id, const Point& vs, const Point& ve, bool edge_sense, int depth = 0) {

        const StepEntity* e = r.get(curve_id);

        if (!e || depth > MAX_DEPTH)
            throw std::runtime_error("edge curve #" + std::to_string(curve_id) + " is missing");

        if (const StepSubEntity* trim = e->find("TRIMMED_CURVE")) {
            const NurbsCurve arc = trimmed_circle(*trim, vs, ve, edge_sense);

            return arc.is_valid() ? arc : edge_curve(r.basis_curve_of(first_ref(trim->params)), vs, ve, edge_sense, depth + 1);
        }

        // A vertex beside the file's line stays there and its tolerance reaches the edge; a line as far from both is shifted onto them.
        if (e->has("LINE")) {
            const std::optional<Curve> line = r.curve_of(curve_id);
            const double precision = std::max(tolerance, r.uncertainty());
            Point a = line ? line->closest_point(vs) : vs, b = line ? line->closest_point(ve) : ve;
            const double off_a = a.distance(vs), off_b = b.distance(ve);

            if (std::max(off_a, off_b) > precision && std::abs(off_a - off_b) < precision && std::abs(a.distance(b) - vs.distance(ve)) < tolerance)
                b = vs + (b - a), a = vs;

            return NurbsCurve::create(false, 1, {a.distance(vs) > tolerance ? a : vs, b.distance(ve) > tolerance ? b : ve});
        }

        if (const StepSubEntity* polyline = e->find("POLYLINE")) {
            std::vector<Point> pts;

            for (int id : list_refs(polyline->params))
                pts.push_back(r.get_point(id));

            if (!edge_sense)
                std::reverse(pts.begin(), pts.end());

            return NurbsCurve::create(false, 1, pts);
        }

        if (curve_params(*e)) {
            NurbsCurve c = r.get_nurbs_curve(curve_id);

            if (!c.is_valid() || (!edge_sense && !c.reverse()))
                throw std::runtime_error("B-spline curve #" + std::to_string(curve_id) + " is invalid");

            return trimmed_to(c, vs, ve);
        }

        for (const char* type : {"CIRCLE", "ELLIPSE", "PARABOLA", "HYPERBOLA"}) {
            const StepSubEntity* conic = e->find(type);

            if (!conic)
                continue;

            const Axis2 a = r.get_axis2(first_ref(conic->params));
            const std::vector<double> rr = nums(conic->params);
            const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");

            if (!a.ok || rr.empty() || !(rr[0] > 0.0) || (two && (rr.size() < 2 || !(rr[1] > 0.0))))
                throw std::runtime_error(std::string(type) + " #" + std::to_string(curve_id) + " is invalid");

            if (e->has("PARABOLA"))
                return parabola_nurbs(a, rr[0], vs, ve);

            if (e->has("HYPERBOLA"))
                return hyperbola_nurbs(a, rr[0], rr[1], vs, ve);

            const double r2 = e->has("ELLIPSE") ? rr[1] : 0.0;
            NurbsCurve arc = edge_sense ? circle_nurbs(a, rr[0], vs, ve, 0, false, r2) : circle_nurbs(a, rr[0], ve, vs, 0, false, r2);

            if (!edge_sense && !arc.reverse())
                return NurbsCurve();

            return arc;
        }

        throw std::runtime_error("curve #" + std::to_string(curve_id) + " " + (e->parts.empty() ? "" : e->parts[0].type) + " is not supported");
    }

    /// BRep edge of an EDGE_CURVE with its exact curve, made once.
    int get_edge(int ec_id) {

        const auto it = emap.find(ec_id);

        if (it != emap.end())
            return it->second;

        const std::vector<int> refs = edge_refs(r, ec_id);

        if (refs.size() < 3)
            throw std::runtime_error("edge #" + std::to_string(ec_id) + " is not an EDGE_CURVE");

        const int sv = get_vertex(refs[0]);
        const int ev = get_vertex(refs[1]);
        const bool edge_sense = last_flag(r.get(ec_id)->find("EDGE_CURVE")->params, true);
        const NurbsCurve crv3d = edge_curve(r.basis_curve_of(refs[2]), brep.m_vertices[sv].point, brep.m_vertices[ev].point, edge_sense);

        if (!crv3d.is_valid())
            throw std::runtime_error("edge #" + std::to_string(ec_id) + " has no valid curve");

        reach[sv] = std::max(reach[sv], crv3d.point_at_start().distance(brep.m_vertices[sv].point));
        reach[ev] = std::max(reach[ev], crv3d.point_at_end().distance(brep.m_vertices[ev].point));

        return emap[ec_id] = brep.add_edge(brep.add_curve_3d(crv3d), sv, ev);
    }

    /// Pcurve of an edge use on srf, fitted from uv seeds in the edge direction (its ends at the vertices where the curve reaches them within tolerance), or the file's pcurve with deviation file_error where that is closer; returned in the traversal direction, the edge tolerance carrying the deviation at the control points.
    NurbsCurve use_pcurve(int edge, bool reversed, const SupportView& srf, const Preimage& pre, const std::vector<Point>& seeds,
                          const NurbsCurve& file = NurbsCurve(), double file_error = INFINITY) {

        const BRepEdge& be = brep.m_edges[edge];

        if (be.curve_3d_index < 0 || brep.m_curves_3d[be.curve_3d_index].nurbs().get_span_vector().empty())
            throw std::runtime_error("edge " + std::to_string(edge) + " has no curve to fit a pcurve along (degenerated " + std::to_string(be.degenerated) + ")");

        const NurbsCurve& world = brep.m_curves_3d[be.curve_3d_index].nurbs();
        const Point& vs = brep.m_vertices[be.start_vertex].point;
        const Point& ve = brep.m_vertices[be.end_vertex].point;
        double error = 0.0;
        NurbsCurve pc = fit_pcurve(world, srf, pre, seeds, world.point_at_start().distance(vs) <= tolerance ? vs : world.point_at_start(),
                                   world.point_at_end().distance(ve) <= tolerance ? ve : world.point_at_end(), tolerance, error, file_error);
        const double fitted = pc.is_valid() ? control_deviation(world, pc, [&](double u, double v) { return srf.point(u, v); }) : INFINITY;

        // XSAlgo_ShapeProcessor::CheckPCurve: the file's pcurve stays unless the fit is closer; a fit farther off than the file's between the control points, and twice as far as at them, has left its branch.
        if (file_error < fitted || error > std::max(2.0 * fitted, file_error)) {
            pc = file;
            error = file_error;
        } else {
            error = fitted;
        }

        if (!pc.is_valid() || (reversed && !pc.reverse()))
            throw std::runtime_error("edge pcurve could not be fitted");

        // Control points kept in the domain of an open direction, so a pcurve along a boundary does not leave it by rounding.
        const std::pair<double, double> periods = srf.periods();

        for (int i = 0; i < pc.cv_count(); i++) {
            auto [x, y, z, w] = pc.get_cv_4d(i);

            for (int d = 0; d < 2; d++)
                if ((d == 0 ? periods.first : periods.second) == 0.0)
                    (d == 0 ? x : y) = w * std::clamp((d == 0 ? x : y) / w, srf.domain(d).first, srf.domain(d).second);

            pc.set_cv_4d(i, x, y, z, w);
        }

        brep.m_edges[edge].tolerance = std::max(be.tolerance, error);

        if (std::isfinite(file_error))
            for (const int vertex : {be.start_vertex, be.end_vertex})
                reach[vertex] = std::max(reach[vertex], error);

        return pc;
    }

    /// Canonical (s, t) samples of an edge use in curve order, unwrapped along the traversal after the uses already in lp.
    std::vector<Point> use_st(const AnFace& an, const Loop& lp, int edge, bool reversed) {

        std::vector<Point> ordered = sample_nurbs(brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs(), 48);

        if (reversed)
            std::reverse(ordered.begin(), ordered.end());

        double ps = 0.0;
        double pt = 0.0;
        bool have_prev = false;
        std::tie(ps, pt, have_prev) = st_start(an, lp, ordered);
        std::vector<Point> st = st_unwrapped(an, ordered, ps, pt, have_prev);

        if (!std::get<2>(an_st_of(an, ordered[0])))
            st[0][0] = st[1][0];

        if (reversed)
            std::reverse(st.begin(), st.end());

        return st;
    }

    /// Seam at angle s of a turned surface from the feet of a to b on it (the iso line ShapeFix_Face::FixMissingSeam inserts): the generator of a cylinder or cone, the meridian arc of a sphere, or of a torus up or down from a, its whole circle where a is b.
    static NurbsCurve seam_curve(const AnFace& an, double s, const Point& a, const Point& b, bool up = true) {

        const Point pa = an_eval(an, s, std::get<1>(an_st_of(an, a)));
        const Point pb = an_eval(an, s, std::get<1>(an_st_of(an, b)));

        if (an.kind == 2 || an.kind == 3)
            return NurbsCurve::create(false, 1, {pa, pb});

        Axis2 meridian;
        meridian.ax = an.a.ax * std::cos(s) + an.a.ay * std::sin(s);
        meridian.origin = an.kind == 4 ? an.a.origin : an.a.origin + meridian.ax * an.radius;
        meridian.ay = an.a.az * ((an.kind == 4 ? std::get<1>(an_st_of(an, pb)) >= std::get<1>(an_st_of(an, pa)) : up) ? 1.0 : -1.0);
        meridian.az = meridian.ax.cross(meridian.ay);
        meridian.ok = true;

        return circle_nurbs(meridian, an.kind == 4 ? an.radius : an.r2, pa, pb, 0, a.distance(b) > 0.0);
    }

    /// Split an edge at t of its curve, through splits for every use.
    bool split_edge(int edge, double t) {

        const NurbsCurve world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
        NurbsCurve head = world;
        NurbsCurve tail = world;

        if (!(t > world.domain_start()) || !(t < world.domain_end()) || !head.trim(world.domain_start(), t) || !tail.trim(t, world.domain_end()))
            return false;

        const BRepEdge e = brep.m_edges[edge];
        const int p = brep.add_vertex(world.point_at(t));
        const int e1 = brep.add_edge(brep.add_curve_3d(head), e.start_vertex, p);
        const int e2 = brep.add_edge(brep.add_curve_3d(tail), p, e.end_vertex);
        splits[edge] = {e1, e2, (t - world.domain_start()) / (world.domain_end() - world.domain_start())};

        return true;
    }

    /// Split an edge that runs through a pole of a sphere with no vertex there, as ShapeFix_Wire::FixEdgeCurves does: its angle jumps there.
    void split_at_poles(int edge, const AnFace& an) {

        for (const double t : {-PI_2, PI_2})
            for (const int piece : pieces(edge, false)) {
                const NurbsCurve world = brep.m_curves_3d[brep.m_edges[piece].curve_3d_index].nurbs();
                const double at = world.closest_parameter(an_eval(an, 0.0, t));
                const Point p = world.point_at(at);

                if (p.distance(an_eval(an, 0.0, t)) <= 1e-7 && std::min(p.distance(world.point_at_start()), p.distance(world.point_at_end())) > 1e-7 && split_edge(piece, at))
                    break;
            }
    }

    /// Split the edge of a loop that crosses angle s (about the axis of an) there, for this loop and, through splits, for every other use.
    void split_at_angle(Loop& lp, const AnFace& an, double s) {

        for (size_t k = 0; k < lp.edges.size(); k++) {
            const LoopEdge le = lp.edges[k];
            const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
            const auto off = [&](double t) { return std::remainder(std::get<0>(an_st_of(an, world.point_at(t))) - s, 2.0 * PI); };
            const int n = (int)le.uv.size() - 1;

            for (int i = 0; i < n; i++) {
                double lo = world.domain_start() + (world.domain_end() - world.domain_start()) * i / n;
                double hi = world.domain_start() + (world.domain_end() - world.domain_start()) * (i + 1) / n;

                // A vertex on the angle, off it by rounding, is no crossing.
                if (!(off(lo) * off(hi) < 0.0) || std::abs(off(lo) - off(hi)) > PI || std::min(std::abs(off(lo)), std::abs(off(hi))) <= 1e-12)
                    continue;

                for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; it++)
                    (off(0.5 * (lo + hi)) * off(lo) > 0.0 ? lo : hi) = 0.5 * (lo + hi);

                if (!split_edge(le.edge_idx, 0.5 * (lo + hi)))
                    return;

                const std::vector<int> two = pieces(le.edge_idx, le.reversed);
                LoopEdge a = le;
                LoopEdge b = le;
                a.edge_idx = two[0];
                b.edge_idx = two[1];
                lp.edges[k] = a;
                lp.edges.insert(lp.edges.begin() + k + 1, b);

                return;
            }
        }
    }

    /// The edge, or its pieces in the traversal order of the use once it has been split.
    std::vector<int> pieces(int edge, bool reversed) const {

        const auto it = splits.find(edge);

        if (it == splits.end())
            return {edge};

        std::vector<int> all = pieces(reversed ? std::get<1>(it->second) : std::get<0>(it->second), reversed);
        const std::vector<int> rest = pieces(reversed ? std::get<0>(it->second) : std::get<1>(it->second), reversed);
        all.insert(all.end(), rest.begin(), rest.end());

        return all;
    }

    /// Every other use of a split edge replaced by its pieces, its pcurves cut at the same normalized parameter.
    void apply_splits() {

        for (BRepWire& w : brep.m_wires) {
            std::vector<BRepRef> uses;

            for (const BRepRef& use : w.edges)
                for (const int piece : pieces(use.index, use.orientation == BRepOrientation::Reversed))
                    uses.push_back({piece, use.orientation});

            w.edges = std::move(uses);
        }

        for (const auto& [edge, pieces] : splits)
            for (const BRepCurveOnSurface& pc : std::vector<BRepCurveOnSurface>(brep.m_edges[edge].pcurves)) {
                int images[2][2] = {{-1, -1}, {-1, -1}};

                for (int side = 0; side < 2; side++) {
                    const int c = side == 0 ? pc.curve_2d_index : pc.curve_2d_index_2;

                    if (c < 0)
                        continue;

                    const NurbsCurve whole = brep.m_curves_2d[c].nurbs();
                    const double t = whole.domain_start() + (whole.domain_end() - whole.domain_start()) * std::get<2>(pieces);
                    NurbsCurve head = whole;
                    NurbsCurve tail = whole;

                    if (head.trim(whole.domain_start(), t) && tail.trim(t, whole.domain_end())) {
                        images[0][side] = brep.add_curve_2d(head);
                        images[1][side] = brep.add_curve_2d(tail);
                    }
                }

                for (int piece = 0; piece < 2; piece++)
                    if (images[piece][0] >= 0)
                        brep.add_pcurve(piece == 0 ? std::get<0>(pieces) : std::get<1>(pieces), pc.surface_index, images[piece][0], images[piece][1]);
            }
    }

    /// Vertex at p: that of a VERTEX_LOOP bound within the file's uncertainty of it, else a new one.
    int bound_vertex(const std::vector<int>& bound_refs, const Point& p) {

        for (int bid : bound_refs) {
            const int vref = vertex_loop_ref(r, bid);
            const auto vpt = vref > 0 ? r.get_vertex_point(vref) : std::nullopt;

            if (vpt && vpt->distance(p) <= std::max(tolerance, r.uncertainty())) {
                const int vertex = get_vertex(vref);
                reach[vertex] = std::max(reach[vertex], brep.m_vertices[vertex].point.distance(p));
                return vertex;
            }
        }

        return brep.add_vertex(p);
    }

    /// The split edges that no wire holds any more taken out, the others renumbered.
    void drop_split_edges(StepIds& ids) {

        std::vector<int> index(brep.m_edges.size(), 0);

        for (const auto& [edge, pieces] : splits)
            index[edge] = -1;

        for (const BRepWire& w : brep.m_wires)
            for (const BRepRef& e : w.edges)
                index[e.index] = 0;

        int count = 0;

        for (size_t e = 0; e < index.size(); e++)
            if (index[e] == 0) {
                index[e] = count;
                std::swap(brep.m_edges[count], brep.m_edges[e]);
                std::swap(ids.edges[count++], ids.edges[e]);
            }

        brep.m_edges.resize(count);
        ids.edges.resize(count);

        for (BRepWire& w : brep.m_wires)
            for (BRepRef& e : w.edges)
                e.index = index[e.index];
    }

    /// Loops of a face on a turned surface that close around the axis with no seam (as some exporters write them; other loops stay holes) joined through a seam (generator or meridian) used both ways, as ShapeFix_Face::FixMissingSeam does:
    /// two such loops at a vertex both have, else at the vertex whose angle lies nearest 0 (the other loop split there), the nearest 0 first; one such loop on a sphere to the pole it turns around, a degenerated edge there; unchanged otherwise.
    void join_seamless(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs = {}) {

        const auto start = [&](const LoopEdge& le) { return le.reversed ? brep.m_edges[le.edge_idx].end_vertex : brep.m_edges[le.edge_idx].start_vertex; };
        const auto angle = [&](int v) { return std::remainder(std::get<0>(an_st_of(an, brep.m_vertices[v].point)), 2.0 * PI); };
        const auto rho_at = [&](int v) {
            const Vector d = brep.m_vertices[v].point - an.a.origin;
            return std::max(an.radius, std::hypot(d.dot(an.a.ax), d.dot(an.a.ay)));
        };
        const auto foot = [&](const LoopEdge& le) {
            const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
            return le.reversed ? w.point_at_end() : w.point_at_start();
        };
        const auto loop_turn = [](const Loop& lp) {
            return (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
                (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
        };
        std::vector<size_t> around;

        // A loop of loose edges turns by a whole turn up to its gaps, a closed one by none.

        for (size_t k = 0; k < loops.size(); k++)
            if (std::abs(std::abs(loop_turn(loops[k])) - 2.0 * PI) <= 1e-2 && !seamed(loops[k]))
                around.push_back(k);

        const bool cone_cap = around.size() == 1 && an.kind == 3 && std::abs(std::sin(an.r2)) > 1e-12;

        if (around.size() != 2 && !(around.size() == 1 && an.kind == 4) && !cone_cap)
            return;

        Loop a = loops[around[0]];
        Loop b = around.size() == 2 ? loops[around[1]] : Loop();
        // The material lies left of a loop on the surface: up from one that turns up in s.
        const bool up = loop_turn(a) > 0.0;

        if (!b.edges.empty() && up == (loop_turn(b) > 0.0)) {
            std::reverse(b.edges.begin(), b.edges.end());
            for (LoopEdge& le : b.edges)
                le.reversed = !le.reversed;
        }

        const auto at = [&](const Loop& lp, double s) {
            return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) { return std::abs(std::remainder(angle(start(le)) - s, 2.0 * PI)) * rho_at(start(le)) <= tolerance; });
        };
        double best = INFINITY;
        bool shared = false;
        bool in_b = false;

        // A vertex both loops have comes first, then the nearest to 0.
        for (const Loop* lp : {&a, &b})
            for (const LoopEdge& le : lp->edges) {
                const double s = angle(start(le));
                const bool both = at(lp == &a ? b : a, s);

                if (both > shared || (both == shared && std::abs(s) < std::abs(best))) {
                    best = s;
                    shared = both;
                    in_b = lp == &b;
                }
            }

        if (!shared && !b.edges.empty())
            split_at_angle(in_b ? a : b, an, best);

        const auto on_seam = [&](const LoopEdge& le) { return std::abs(std::remainder(angle(start(le)) - best, 2.0 * PI)) * rho_at(start(le)) <= tolerance; };
        size_t i = std::find_if(a.edges.begin(), a.edges.end(), on_seam) - a.edges.begin();
        const Point pole = an_eval(an, best, cone_cap ? -an.radius / std::sin(an.r2) : (up ? PI_2 : -PI_2));
        size_t j = std::find_if(b.edges.begin(), b.edges.end(), on_seam) - b.edges.begin();

        if (i == a.edges.size() || (!b.edges.empty() && j == b.edges.size()))
            return;

        // Of several vertices on the seam line the two nearest: the seam never runs over an edge that lies on it.
        for (size_t ia = 0; ia < a.edges.size(); ia++)
            for (size_t jb = 0; jb < b.edges.size(); jb++)
                if (on_seam(a.edges[ia]) && on_seam(b.edges[jb]) && foot(a.edges[ia]).distance(foot(b.edges[jb])) < foot(a.edges[i]).distance(foot(b.edges[j]))) {
                    i = ia;
                    j = jb;
                }

        // The other loops are split where they cross the seam, as ShapeFix_ComposeShell cuts every wire at it; a hole met there twice
        // between the joined loops is cut in two halves the seam runs to and on from, its stretch inside the hole dropped.
        const Point pa = foot(a.edges[i]);
        const auto height = [&](const Point& p) {
            const double t = std::get<1>(an_st_of(an, p)), t0 = std::get<1>(an_st_of(an, pa));
            return an.kind == 5 ? std::fmod((up ? t - t0 : t0 - t) + 4.0 * PI, 2.0 * PI) : t;
        };
        const Point pb = b.edges.empty() ? pole : foot(b.edges[j]);
        const int pole_vertex = b.edges.empty() ? bound_vertex(bound_refs, pole) : -1;
        std::vector<LoopEdge> halves[2];
        std::vector<Point> cuts = {pa, pb};
        std::vector<int> ends = {start(a.edges[i]), b.edges.empty() ? pole_vertex : start(b.edges[j])};

        for (size_t k = 0; k < loops.size(); k++) {
            if (std::find(around.begin(), around.end(), k) != around.end())
                continue;

            Loop& lp = loops[k];

            for (size_t count = 0; count != lp.edges.size();) {
                count = lp.edges.size();
                split_at_angle(lp, an, best);
            }

            std::vector<size_t> at_seam;

            for (size_t e = 0; e < lp.edges.size(); e++)
                if (on_seam(lp.edges[e]))
                    at_seam.push_back(e);

            if (b.edges.empty() || cuts.size() > 2 || at_seam.size() != 2)
                continue;

            const Point p0 = brep.m_vertices[start(lp.edges[at_seam[0]])].point;
            const Point p1 = brep.m_vertices[start(lp.edges[at_seam[1]])].point;

            if (!((height(p0) - height(pa)) * (height(p0) - height(pb)) < 0.0 && (height(p1) - height(pa)) * (height(p1) - height(pb)) < 0.0))
                continue;

            const bool flip = std::abs(height(p1) - height(pa)) < std::abs(height(p0) - height(pa));
            const size_t near = at_seam[flip], far = at_seam[!flip];
            std::rotate(lp.edges.begin(), lp.edges.begin() + near, lp.edges.end());
            const size_t split = (far + lp.edges.size() - near) % lp.edges.size();
            halves[0].assign(lp.edges.begin(), lp.edges.begin() + split);
            halves[1].assign(lp.edges.begin() + split, lp.edges.end());
            cuts.insert(cuts.begin() + 1, {flip ? p1 : p0, flip ? p0 : p1});
            ends.insert(ends.begin() + 1, {start(lp.edges[0]), start(lp.edges[split])});
            lp.edges.clear();
        }

        std::vector<LoopEdge> seams;

        for (size_t k = 0; k < cuts.size(); k += 2) {
            LoopEdge seam;
            seam.edge_idx = brep.add_edge(brep.add_curve_3d(seam_curve(an, best, cuts[k], cuts[k + 1], up)), ends[k], ends[k + 1]);
            seams.push_back(seam);
        }

        std::vector<LoopEdge> uses(a.edges.begin() + i, a.edges.end());
        uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + i);

        for (size_t k = 0; k < seams.size(); k++) {
            uses.push_back(seams[k]);

            if (k == 0)
                uses.insert(uses.end(), halves[0].begin(), halves[0].end());
        }

        uses.insert(uses.end(), b.edges.begin() + j, b.edges.end());
        uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + j);

        for (size_t k = seams.size(); k-- > 0;) {
            seams[k].reversed = true;

            // A cap starts down the seam from the pole, so its two uses lie a turn apart and the degenerated edge closes them.
            if (b.edges.empty())
                uses.insert(uses.begin(), seams[k]);
            else
                uses.push_back(seams[k]);

            if (k == 1)
                uses.insert(uses.end(), halves[1].begin(), halves[1].end());
        }

        Loop joined;
        joined.is_outer = joined.projected = true;

        for (LoopEdge le : uses) {
            le.uv = use_st(an, joined, le.edge_idx, le.reversed);
            joined.edges.push_back(le);
        }

        if (!b.edges.empty())
            loops[around[1]].edges.clear();

        loops[around[0]] = joined;

        for (Loop& lp : loops)
            lp.is_outer = &lp == &loops[around[0]];

        loops.erase(std::remove_if(loops.begin(), loops.end(), [](const Loop& lp) { return lp.edges.empty(); }), loops.end());
    }

    /// ShapeFix_Face::FixAddNaturalBound: loops on a sphere or torus that all run clockwise, none along a seam or through a pole, are holes of the whole surface. Its outer loop is the
    /// natural bound, the seam from pole to pole and back, on a torus the two seams, at angle 0 where no hole is, else in the middle of the widest gap between them.
    void add_natural_bound(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs) {

        const double turn = 2.0 * PI;

        if (an.kind < 4 || loops.empty())
            return;

        for (const Loop& lp : loops) {
            const LoopEdge &first = lp.edges.front(), &last = lp.edges.back();
            const Vector open = (last.reversed ? last.uv.front() : last.uv.back()) - (first.reversed ? first.uv.back() : first.uv.front());
            const auto [s0, s1, t0, t1] = loop_bounds(lp);

            if (std::max(std::abs(open[0]), std::abs(open[1])) > PI || !(loop_area(lp) < 0.0) || seamed(lp) || (an.kind == 4 && std::max(-t0, t1) > PI_2 - 1e-9))
                return;
        }

        // The angle of the seam across direction d; NAN where the holes cover the whole turn.
        const auto free_angle = [&](int d) {
            std::vector<std::pair<double, double>> spans;

            for (const Loop& lp : loops) {
                const auto [s0, s1, t0, t1] = loop_bounds(lp);
                const double lo = d == 0 ? s0 : t0, from = lo - turn * std::floor(lo / turn);
                spans.push_back({from, from + (d == 0 ? s1 : t1) - lo});
            }

            std::sort(spans.begin(), spans.end());
            const size_t n = spans.size();
            double end = -INFINITY, width = 0.0, best = NAN;

            // Gaps of the second turn: the spans that reach over the first are known there.
            for (size_t k = 0; k <= 2 * n; k++) {
                const double next = spans[k % n].first + turn * (k / n), zero = turn * std::ceil(end / turn);

                if (k > n && end + 1e-6 < zero && zero < next - 1e-6)
                    return 0.0;

                if (k > n && next - end > width) {
                    width = next - end;
                    best = end + 0.5 * width;
                }

                end = std::max(end, spans[k % n].second + turn * (k / n));
            }

            return best;
        };
        const double s = free_angle(0), t = an.kind == 5 ? free_angle(1) : 0.0;

        if (std::isnan(s) || std::isnan(t))
            throw std::runtime_error("the holes of a whole sphere or torus leave no angle free for its seam");

        Loop whole;
        whole.is_outer = whole.projected = true;
        const auto run = [&](int edge, bool reversed, double shift) {
            LoopEdge le;
            le.edge_idx = edge;
            le.reversed = reversed;
            le.uv = use_st(an, whole, edge, reversed);
            shift_loop_edge(le, shift, 0.0);
            whole.edges.push_back(le);
        };

        if (an.kind == 4) {
            const Point south = an_eval(an, s, -PI_2), north = an_eval(an, s, PI_2);
            const int lower = bound_vertex(bound_refs, south), upper = bound_vertex(bound_refs, north);
            const int seam = brep.add_edge(brep.add_curve_3d(seam_curve(an, s, south, north)), lower, upper);
            run(seam, true, 0.0);
            run(seam, false, turn);
        } else {
            const Point corner = an_eval(an, s, t);
            const int vertex = bound_vertex(bound_refs, corner);
            Axis2 ring = an.a;
            ring.origin = ring.origin + ring.az * (an.r2 * std::sin(t));
            const int around = brep.add_edge(brep.add_curve_3d(circle_nurbs(ring, an.radius + an.r2 * std::cos(t), corner, corner)), vertex, vertex);
            const int tube = brep.add_edge(brep.add_curve_3d(seam_curve(an, s, corner, corner)), vertex, vertex);

            for (const bool reversed : {false, true}) {
                run(around, reversed, 0.0);
                run(tube, reversed, 0.0);
            }
        }

        const auto from = loop_bounds(whole);

        for (Loop& lp : loops) {
            const auto at = loop_bounds(lp);
            lp.is_outer = false;

            for (LoopEdge& le : lp.edges)
                shift_loop_edge(le, -turn * std::floor((std::get<0>(at) - std::get<0>(from)) / turn),
                    an.kind == 5 ? -turn * std::floor((std::get<2>(at) - std::get<2>(from)) / turn) : 0.0);
        }

        loops.insert(loops.begin(), whole);
    }

    /// ShapeFix_Wire::FixShifted: whether a use leaves a vertex that lies within the precision or its tolerance of a pole or apex (ShapeAnalysis_Surface::DegeneratedValues).
    bool leaves_pole(const AnFace& an, const LoopEdge& le, double precision) const {
        const BRepEdge& e = brep.m_edges[le.edge_idx];
        const int vertex = le.reversed ? e.end_vertex : e.start_vertex;
        return an_pole_near(an, brep.m_vertices[vertex].point, std::max(precision, vertex_tolerance(vertex)));
    }

    /// Loops of an analytic face, each edge use with canonical (s, t) samples of its curve unwrapped along the traversal; inner loops shifted by whole turns onto the outer one; precision is ShapeFix's on the face.
    std::vector<Loop> analytic_loops(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an, double& precision) {

        std::vector<Loop> loops;

        for (int bid : bound_refs) {
            if (vertex_loop_ref(r, bid) >= 0)
                continue;

            const std::optional<Bound> b = bound_loop(r, bid);

            if (!b)
                throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

            Loop lp;
            lp.is_outer = b->is_outer;
            lp.projected = true;

            for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                if (an.kind == 4)
                    split_at_poles(get_edge(use.first), an);

                for (int edge : pieces(get_edge(use.first), use.second)) {
                    LoopEdge le;
                    le.edge_idx = edge;
                    le.reversed = use.second;
                    le.uv = use_st(an, lp, le.edge_idx, le.reversed);
                    lp.edges.push_back(le);
                }
            }

            loops.push_back(lp);
        }

        const bool none_outer = std::none_of(loops.begin(), loops.end(), [](const Loop& lp) { return lp.is_outer; });
        precision = face_precision(loops);
        for (Loop& lp : loops)
            align_at_poles(lp, an, lp.is_outer || bound_refs.size() == 1, none_outer, [&](const LoopEdge& le) { return leaves_pole(an, le, precision); });

        join_seamless(loops, an, bound_refs);
        add_natural_bound(loops, an, bound_refs);
        pick_outer_loop(loops);
        split_seams(loops, 2.0 * PI, an.kind == 5 ? 2.0 * PI : 0.0);
        center_inner_loops(loops, 2.0 * PI);

        return loops;
    }

    /// Fitted pcurves of one loop in the chart, plus a degenerated edge across each pole or apex gap between consecutive edges.
    std::vector<PendingEdge> analytic_pending(const Loop& lp, const AnFace& an, const Window& w, const NurbsSurface& srf, double precision) {

        const std::vector<std::vector<Point>> chains = analytic_chains(lp, an, w, [&](const LoopEdge& le) { return leaves_pole(an, le, precision); });
        const Preimage pre = [&](const Point& p, const Point& guess) { return analytic_uv(an, w, p, guess); };
        std::vector<PendingEdge> pl;

        for (size_t k = 0; k < lp.edges.size(); k++) {
            std::vector<Point> seeds = chains[k];

            if (lp.edges[k].reversed)
                std::reverse(seeds.begin(), seeds.end());

            pl.push_back({lp.edges[k].edge_idx, lp.edges[k].reversed, use_pcurve(lp.edges[k].edge_idx, lp.edges[k].reversed, srf, pre, seeds)});
        }

        std::vector<PendingEdge> out;

        for (size_t k = 0; k < pl.size(); k++) {
            out.push_back(pl[k]);

            const PendingEdge& next = pl[(k + 1) % pl.size()];
            const Point a2 = pl[k].c2d.point_at_end();
            const Point b2 = next.c2d.point_at_start();
            const BRepEdge& be = brep.m_edges[pl[k].edge];
            const int vertex = pl[k].reversed ? be.start_vertex : be.end_vertex;

            const Point pa = chart_eval(an, w, a2);
            const Point pb = chart_eval(an, w, b2);
            const Point pm = chart_eval(an, w, Point(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]), 0.0));
            const double held = vertex_tolerance(vertex), reach = precision < held ? 2.0 * held : precision;

            // ShapeFix_Wire::FixDegenerated (ShapeAnalysis_Wire::CheckDegenerated): a degenerated edge only where the vertex lies within its reach of a pole or an apex
            // and the gap's ends and middle within it of each other (ShapeAnalysis_Surface::IsDegenerated).
            if (std::abs(a2[0] - b2[0]) + std::abs(a2[1] - b2[1]) <= 1e-12 * (1.0 + std::abs(a2[0]) + std::abs(a2[1])) ||
                std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)}) > reach || !an_pole_near(an, brep.m_vertices[vertex].point, reach))
                continue;

            // With no curve of its own the edge is its vertex: where the pcurve strays beyond the vertex's tolerance, at the 23 points our check holds it at, its tolerance reaches it.
            double off = 0.0;
            for (int k = 0; k <= 22; ++k)
                off = std::max(off, chart_eval(an, w, Point(a2[0] + (b2[0] - a2[0]) * k / 22, a2[1] + (b2[1] - a2[1]) * k / 22, 0.0)).distance(brep.m_vertices[vertex].point));

            out.push_back({brep.add_edge(-1, vertex, vertex, off > held ? off : 0.0), false, polyline_nurbs({a2, b2}, 2)});
        }

        return out;
    }

    /// Face on a cylinder, cone, sphere or torus: the exact kernel window of its loops with pcurves fitted in it.
    void add_face_analytic(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an) {

        double precision = 0.0;
        std::vector<Loop> loops = analytic_loops(bound_refs, same_sense, an, precision);
        const std::optional<Window> w = analytic_window(loops, an);

        if (!w)
            throw std::runtime_error("analytic face has no chart window");

        const NurbsSurface srf = build_analytic_nurbs(an, w->su0, w->nsu, w->t0, w->t1, w->sv0, w->nsv);

        if (!srf.is_valid())
            throw std::runtime_error("analytic surface is invalid");

        const int srf_idx = brep.add_surface(srf);
        forms[srf_idx] = form_of(an, w->su0, w->nsu, w->t0, w->t1, w->sv0, w->nsv);
        outer_first(loops);

        std::vector<std::vector<PendingEdge>> pending;

        for (const Loop& lp : loops) {
            pending.push_back(analytic_pending(lp, an, *w, srf, precision));
            for (const PendingEdge& use : pending.back())
                hold(use, srf);
        }

        finish_face(srf_idx, !same_sense, pending);
    }

    /// Point of a VERTEX_POINT, far away when missing.
    Point step_point_of(int vp_id) {
        return r.get_vertex_point(vp_id).value_or(Point(1e300, 1e300, 1e300));
    }

    /// The file vertex at q when one of the given VERTEX_POINTs sits there, else a new vertex.
    int topo_vertex_at(const std::vector<int>& vl_vertex_ids, const Point& q, double tol) {

        for (int vid : vl_vertex_ids)
            if (step_point_of(vid).distance(q) <= tol)
                return get_vertex(vid);

        return brep.add_vertex(q);
    }

    /// Kernel surface of a VERTEX_LOOP face: the whole sphere or torus, the B-spline itself, invalid otherwise.
    NurbsSurface vertex_loop_surface(int surface_ref) {

        const AnFace an = r.get_analytic_srf(surface_ref);

        if (an.kind == 4)
            return build_analytic_nurbs(an, 0, 4, 0, 0, -1, 2);

        if (an.kind == 5)
            return build_analytic_nurbs(an, 0, 4, 0, 0, 0, 4);

        if (an.kind == 0) {
            const NurbsSurface ns = r.get_nurbs_surface(surface_ref);
            if (ns.is_valid())
                return ns;
            if (const auto sw = r.swept_surface(surface_ref))
                return std::get<0>(*sw).nurbs();
        }

        return NurbsSurface();
    }

    /// Wire of a sphere-like surface: a degenerated edge at each pole and the seam used both ways; empty when the seam is invalid.
    std::vector<PendingEdge> pole_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    ) {

        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1) = srf.domain(0);
        std::tie(v0, v1) = srf.domain(1);

        const int v_lo = topo_vertex_at(vl_vertex_ids, grid[0], tol);
        const int v_hi = topo_vertex_at(vl_vertex_ids, grid[NS - 1], tol);
        const NurbsCurve seam = srf.iso_curve(1, u0);

        if (!seam.is_valid())
            return {};

        const int ei_seam = brep.add_edge(brep.add_curve_3d(seam), v_lo, v_hi);
        const int ei_lo = brep.add_edge(-1, v_lo, v_lo);
        const int ei_hi = brep.add_edge(-1, v_hi, v_hi);

        return {
            {ei_lo, false, uv_line(u0, v0, u1, v0)},
            {ei_seam, false, uv_line(u1, v0, u1, v1)},
            {ei_hi, false, uv_line(u1, v1, u0, v1)},
            {ei_seam, true, uv_line(u0, v1, u0, v0)},
        };
    }

    /// Wire of a torus-like surface: the u seam and the v seam each used both ways; empty when a seam is invalid.
    std::vector<PendingEdge> seam_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    ) {

        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1) = srf.domain(0);
        std::tie(v0, v1) = srf.domain(1);

        const int vtx = topo_vertex_at(vl_vertex_ids, grid[0], tol);
        const NurbsCurve c_u = srf.iso_curve(1, u0);
        const NurbsCurve c_v = srf.iso_curve(0, v0);

        if (!c_u.is_valid() || !c_v.is_valid())
            return {};

        const int ei_u = brep.add_edge(brep.add_curve_3d(c_u), vtx, vtx);
        const int ei_v = brep.add_edge(brep.add_curve_3d(c_v), vtx, vtx);

        return {
            {ei_v, false, uv_line(u0, v0, u1, v0)},
            {ei_u, false, uv_line(u1, v0, u1, v1)},
            {ei_v, true, uv_line(u1, v1, u0, v1)},
            {ei_u, true, uv_line(u0, v1, u0, v0)},
        };
    }

    /// Face bounded only by VERTEX_LOOPs: the whole surface, with seam and pole edges read off the surface (sphere-like or torus-like).
    bool add_face_vertex_loop(const std::vector<int>& vl_vertex_ids, int surface_ref, bool same_sense) {

        const NurbsSurface srf = vertex_loop_surface(surface_ref);

        if (!srf.is_valid())
            return false;

        const std::vector<Point> grid = surface_grid(srf, NS);
        const double tol = grid_scale(grid) * 1e-7;

        if (!(tol > 0))
            return false;

        const bool closed_u = grid_closed(grid, NS, tol, true);
        const bool closed_v = grid_closed(grid, NS, tol, false);
        const bool degen_v0 = grid_degenerate(grid, NS, tol, 0);
        const bool degen_v1 = grid_degenerate(grid, NS, tol, NS - 1);

        if (!closed_u || !((degen_v0 && degen_v1) || closed_v))
            return false;

        const int si = brep.add_surface(srf);
        bool flip = false;
        const AnFace whole = r.get_analytic_srf(surface_ref, &flip);

        if (whole.kind == 4 || whole.kind == 5)
            forms[si] = form_of(whole, 0, 4, 0.0, 0.0, whole.kind == 4 ? -1 : 0, whole.kind == 4 ? 2 : 4);

        const std::vector<PendingEdge> wire =
            degen_v0 && degen_v1 ? pole_wire(srf, grid, vl_vertex_ids, tol) : seam_wire(srf, grid, vl_vertex_ids, tol);

        if (wire.empty())
            return false;

        finish_face(si, !(same_sense ^ (whole.kind >= 2 && flip)), {wire});

        return true;
    }

    /// VERTEX_POINT ids of the VERTEX_LOOP bounds; empty when any bound is an EDGE_LOOP.
    std::vector<int> vertex_loop_ids(const std::vector<int>& bound_refs) const {

        std::vector<int> ids;

        for (int bid : bound_refs) {
            const StepEntity* bent = r.get(bid);
            const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

            if (bent && !bsub)
                bsub = bent->find("FACE_BOUND");

            const StepEntity* lent = bsub ? r.get(first_ref(bsub->params)) : nullptr;

            if (!lent)
                continue;

            if (lent->has("EDGE_LOOP"))
                return {};

            const StepSubEntity* vl = lent->find("VERTEX_LOOP");
            const int ref = vl ? first_ref(vl->params) : -1;

            if (ref >= 0)
                ids.push_back(ref);
        }

        return ids;
    }

    /// The forward one of two seam aliases: for +v the boundary of larger u, for +u that of smaller v.
    static int forward_seam(const std::vector<NurbsCurve>& curves) {
        const Point a = curves[0].point_at_start(), b = curves[0].point_at_end();
        const Point m0 = curves[0].point_at(curves[0].domain_middle()), m1 = curves[1].point_at(curves[1].domain_middle());
        const int varying = std::abs(b[1] - a[1]) > std::abs(b[0] - a[0]) ? 1 : 0;
        const bool maximum = (varying == 1) == (b[varying] > a[varying]);
        return (m0[1 - varying] > m1[1 - varying]) == maximum ? 0 : 1;
    }

    /// ShapeFix_EdgeProjAux: the parameter at which a pcurve lifted to its surface is nearest to p.
    static double nearest_parameter(const NurbsCurve& pc, const SupportView& support, const Point& p) {
        const auto [first, last] = pc.domain();
        const auto gap = [&](double t) { const Point q = pc.point_at(t); return Point(support.point(q[0], q[1])).distance(p); };
        const int span_count = int(support.get_span_vector(0).size() + support.get_span_vector(1).size());
        const int count = std::max(32 * std::max<int>(1, pc.cv_count()), 16 * span_count);
        int best = 0;
        double least = INFINITY;
        for (int i = 0; i <= count; ++i)
            if (const double d = gap(std::lerp(first, last, double(i) / count)); d < least) {
                least = d;
                best = i;
            }
        const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
        double a = std::lerp(first, last, std::max(0, best - 1) / double(count)), b = std::lerp(first, last, std::min(count, best + 1) / double(count));
        for (int i = 0; i < 48; ++i) {
            const double step = golden * (b - a);
            (gap(b - step) < gap(a + step) ? b : a) = gap(b - step) < gap(a + step) ? a + step : b - step;
        }
        const double t = 0.5 * (a + b);
        return gap(t) < least ? t : std::lerp(first, last, double(best) / count);
    }

    /// Local (u, v) preimage on a swept Surface starting from guess (staying on the guess's spindle branch; keeping u at guess[0] on a revolution axis).
    static Point local_swept_uv(const Surface& s, const Point& p, const Point& guess, bool axial_p) {
        double u = guess[0], v = guess[1];
        for (int it = 0; it < 10; ++it) {
            const std::vector<Vector> d = s.evaluate(u, v, 1);
            const Vector err(p[0] - d[0][0], p[1] - d[0][1], p[2] - d[0][2]);
            const double rem = err.magnitude();
            if (rem <= 1e-14)
                break;
            const Vector su = axial_p ? Vector(0, 0, 0) : d[2], sv = d[1];
            const double guu = su.dot(su), guv = su.dot(sv), gvv = sv.dot(sv);
            const double ru = su.dot(err), rv = sv.dot(err), det = guu * gvv - guv * guv;
            double du = 0.0, dv = 0.0;
            if (std::abs(det) > 1e-24 * (guu * gvv + 1e-30)) {
                du = (gvv * ru - guv * rv) / det;
                dv = (guu * rv - guv * ru) / det;
            } else if (gvv > 1e-24) {
                dv = rv / gvv;
            } else if (guu > 1e-24) {
                du = ru / guu;
            } else {
                break;
            }
            if (const double step = std::hypot(du, dv); step > 0.5) {
                du *= 0.5 / step;
                dv *= 0.5 / step;
            }
            double alpha = 1.0;
            while (alpha > 1.0 / 32.0 && s.point_at(u + alpha * du, v + alpha * dv).distance(p) >= rem)
                alpha *= 0.5;
            if (s.point_at(u + alpha * du, v + alpha * dv).distance(p) >= rem)
                break;
            u += alpha * du;
            v += alpha * dv;
            if (std::hypot(alpha * du, alpha * dv) <= 1e-14)
                break;
        }
        if (s.point_at(u, v).distance(p) > 1e-2 * (1.0 + p.distance(Point(0, 0, 0)))) {
            auto uv = s.closest_parameters(p);
            uv = s.adjusted(axial_p ? guess[0] : uv.first, uv.second, {guess[0], guess[0], guess[1], guess[1]});
            return Point(uv.first, uv.second, 0.0);
        }
        return Point(u, v, 0.0);
    }

    /// Cut an untrimmed file pcurve to the parameter span nearest the world edge's start and end when every loop edge carries one; of a pcurve that closes in space
    /// to the span across its closing point where that keeps closer to the edge.
    NurbsCurve trim_loose_pcurve(const NurbsCurve& pc, const NurbsCurve& world, const SupportView& support, bool whole_loop, int edge) const {
        const BRepEdge& be = brep.m_edges[edge];
        if (!whole_loop || be.start_vertex == be.end_vertex || !support.is_valid() || !pc.is_valid())
            return pc;
        const auto lift = [&](double u, double v) { return Point(support.point(u, v)); };
        const auto [a, b] = pc.domain();
        const Point first = pc.point_at(a), last = pc.point_at(b);
        const double t0 = nearest_parameter(pc, support, world.point_at_start()), t1 = nearest_parameter(pc, support, world.point_at_end());
        const double lo = std::min(t0, t1), hi = std::max(t0, t1);
        NurbsCurve cut = pc;
        if (!(hi - lo > 1e-9 && cut.trim(lo, hi) && (t0 < t1 || cut.reverse())))
            cut = pc;
        if (lift(first[0], first[1]).distance(lift(last[0], last[1])) > tolerance)
            return cut;
        NurbsCurve across = pc, head = pc;
        const bool after = b - hi > 1e-9 && across.trim(hi, b), before = lo - a > 1e-9 && head.trim(a, lo);
        for (int i = 0; after && before && i < head.cv_count(); ++i) {
            const auto [x, y, z, w] = head.get_cv_4d(i);
            head.set_cv_4d(i, x + (last[0] - first[0]) * w, y + (last[1] - first[1]) * w, z, w);
        }
        across = after && before ? joined(across, head) : after ? across : before ? head : NurbsCurve();
        if (across.is_valid() && (t1 < t0 || across.reverse()) && control_deviation(world, across, lift) < control_deviation(world, cut, lift))
            return across;
        return cut;
    }

    /// The file's pcurve of an edge on a B-spline surface: one certified against the world curve at the tolerance (error 0), else the one of least deviation (error); the forward or reversed seam alias by the use, a seam the face uses twice on one pcurve given its second alias.
    std::optional<NurbsCurve> source_pcurve(int edge, int geometry_id, int surface_id, const NurbsSurface& support, bool forward, bool seam, bool whole_loop, double& error) {
        const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
        const int basis_srf = r.resolve_offset(surface_id).first;
        const StepEntity* source = basis_srf >= 0 ? r.get(basis_srf) : nullptr;
        if (!support.is_valid() || !source || !surface_params(*source)) return std::nullopt;
        const auto deviation = [&](const NurbsCurve& pc) { return control_deviation(world, pc, [&](double u, double v) { return support.point(u, v); }); };
        std::vector<NurbsCurve> accepted, loose;
        const std::pair<double, double> periods = surface_periods(support);
        for (NurbsCurve pc : r.original_pcurves(geometry_id, surface_id, world)) {
            const Point middle = pc.point_at(pc.domain_middle());
            double shift[2] = {0.0, 0.0};
            for (int d = 0; d < 2; ++d) {
                const double period = d == 0 ? periods.first : periods.second;
                const auto domain = support.domain(d);
                if (period > 0.0 && (middle[d] < domain.first - 1e-9 * period || middle[d] > domain.second + 1e-9 * period))
                    shift[d] = -period * std::floor((middle[d] - domain.first) / period);
            }
            for (int i = 0; i < pc.cv_count() && (shift[0] != 0.0 || shift[1] != 0.0); ++i) {
                const auto [x, y, z, w] = pc.get_cv_4d(i);
                pc.set_cv_4d(i, x + shift[0] * w, y + shift[1] * w, z, w);
            }
            // A pcurve of the whole curve an edge takes a stretch of shares the curve's parameter (SURFACE_CURVE): the edge's stretch of it is the edge's pcurve.
            if (NurbsCurve part = pc; pc.domain_start() <= world.domain_start() && world.domain_end() <= pc.domain_end() && world.domain_end() - world.domain_start() < pc.domain_end() - pc.domain_start() &&
                part.trim(world.domain_start(), world.domain_end()) && deviation(part) < deviation(pc))
                pc = std::move(part);
            NurbsCurve flipped = pc;
            if (!flipped.reverse()) continue;
            const auto matched = [&](const NurbsCurve& item) {
                return curve_surface_intersection::same_parameter(world, item, support, tolerance) == curve_surface_intersection::ParameterMatch::Matched;
            };
            bool is_accepted = false;
            if (matched(pc)) {
                is_accepted = true;
            } else if (matched(flipped)) {
                pc = std::move(flipped);
                is_accepted = true;
            } else {
                const NurbsCurve cut_pc = trim_loose_pcurve(pc, world, support, whole_loop, edge);
                const NurbsCurve cut_flip = trim_loose_pcurve(flipped, world, support, whole_loop, edge);
                NurbsCurve cut = deviation(cut_flip) < deviation(cut_pc) ? cut_flip : cut_pc;
                if (matched(cut)) {
                    pc = std::move(cut);
                    is_accepted = true;
                } else {
                    pc = std::move(cut);
                }
            }
            const bool duplicate = std::any_of(accepted.begin(), accepted.end(), [&](const NurbsCurve& item) { return item.jsondump() == pc.jsondump(); });
            if (duplicate) continue;
            if (is_accepted) accepted.push_back(std::move(pc));
            else loose.push_back(std::move(pc));
        }
        std::vector<NurbsCurve>& pick = accepted.empty() ? loose : accepted;
        if (pick.empty()) return std::nullopt;
        if (seam && pick.size() == 1) pick.push_back(pick[0]);
        // A seam the file gives one boundary line for twice has its second alias a period across.
        for (int d = 0; d < 2 && pick.size() == 2; ++d) {
            const double period = d == 0 ? periods.first : periods.second;
            const auto along = [&](const NurbsCurve& pc, double bound) {
                for (double f : {0.0, 0.5, 1.0})
                    if (std::abs(pc.point_at(pc.domain_start() + f * (pc.domain_end() - pc.domain_start()))[d] - bound) > 1e-9 * period) return false;
                return true;
            };
            const auto domain = support.domain(d);
            const bool low = along(pick[0], domain.first) && along(pick[1], domain.first);
            if (!(period > 0.0) || !(low || (along(pick[0], domain.second) && along(pick[1], domain.second)))) continue;
            for (int i = 0; i < pick[1].cv_count(); ++i) {
                const auto [x, y, z, w] = pick[1].get_cv_4d(i);
                const double shift = (low ? period : -period) * w;
                pick[1].set_cv_4d(i, x + (d == 0 ? shift : 0.0), y + (d == 1 ? shift : 0.0), z, w);
            }
        }
        if (pick.size() > 1 && deviation(pick[1]) < deviation(pick[0])) std::swap(pick[0], pick[1]);
        const int selected = pick.size() == 2 && deviation(pick[1]) <= 2.0 * deviation(pick[0]) + tolerance ? forward_seam(pick) : -1;
        NurbsCurve pc = selected < 0 ? pick.front() : pick[forward ? selected : 1 - selected];
        error = 0.0;
        if (!accepted.empty()) return pc;
        // XSAlgo_ShapeProcessor::CheckPCurve: the file's pcurve stays where its ends lie within the file's uncertainty of the curve's and its deviation is under
        // twice that, the edge and its vertices taking the deviation; cut first to the points nearest to the curve's ends where every edge of the loop has one.
        BRepEdge& be = brep.m_edges[edge];
        const double precision = r.uncertainty();
        const auto off = [&](const Point& uv, const Point& p) { return Point(support.point(uv[0], uv[1])).distance(p); };
        error = deviation(pc);
        if (off(pc.point_at_start(), world.point_at_start()) <= precision && off(pc.point_at_end(), world.point_at_end()) <= precision && error <= std::min(1.0, 2.0 * precision)) {
            be.tolerance = std::max(be.tolerance, error);
            for (const int vertex : {be.start_vertex, be.end_vertex})
                reach[vertex] = std::max(reach[vertex], error);
            error = 0.0;
        }
        return pc;
    }

    /// A clamped B-spline surface closed in a direction where a pcurve of the face runs on past where it closes: OCCT reads it periodic (StepToTopoDS_TranslateFace,
    /// ShapeCustom_Surface::ConvertToPeriodic), so its seam moves to the middle of the widest strip the face's pcurves leave, where it crosses none.
    NurbsSurface seam_off_pcurves(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const NurbsSurface& srf) {
        NurbsSurface out = srf;
        const auto [tau_u, tau_v] = surface_periods(srf);
        for (int d = 0; d < 2; d++) {
            const double tau = d == 0 ? tau_u : tau_v;
            const double s0 = srf.domain(d).first;
            if (!(tau > 0.0) || !srf.is_clamped(d, 2)) continue;
            std::vector<std::pair<double, double>> spans;
            bool past = false;
            for (int bid : bound_refs)
                if (const std::optional<Bound> b = bound_loop(r, bid))
                    for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense))
                        for (const NurbsCurve& pc : r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs())) {
                            double lo = 1e300;
                            double hi = -1e300;
                            for (const Point& p : sample_nurbs(pc, 48))
                                lo = std::min(lo, p[d]), hi = std::max(hi, p[d]);
                            const double shift = tau * std::floor((0.5 * (lo + hi) - s0) / tau);
                            lo -= shift;
                            hi -= shift;
                            past = past || lo < s0 - 1e-9 * tau || hi > s0 + tau + 1e-9 * tau;
                            for (const double k : {-tau, 0.0, tau})
                                spans.push_back({lo + k, hi + k});
                        }
            if (!past) continue;
            std::sort(spans.begin(), spans.end());
            double reach = spans[0].second;
            double widest = 0.0;
            double mid = 0.0;
            for (const auto& [lo, hi] : spans) {
                if (lo - reach > widest) widest = lo - reach, mid = 0.5 * (lo + reach);
                reach = std::max(reach, hi);
            }
            if (widest > 0.0)
                if (const NurbsSurface moved = seam_moved(out, d, mid - tau * std::floor((mid - s0) / tau), tau); moved.is_valid())
                    out = moved;
        }
        return out;
    }

    /// Loops of a face on a plane or B-spline surface: uv seeds of each edge use in curve order, exact pcurves under an affine projector or certified from the file.
    void projected_loops(
        const std::vector<int>& bound_refs,
        const Proj& proj,
        const NurbsSurface& proj_srf,
        int surface_ref,
        bool same_sense,
        std::vector<Loop>& loops
    ) {

        const Proj exact = proj.kind == 1 ? proj : bilinear_projector(proj_srf);
        std::map<int, int> uses;
        for (int bid : bound_refs)
            if (const std::optional<Bound> b = bound_loop(r, bid))
                for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense))
                    ++uses[use.first];

        for (int bid : bound_refs) {
            if (vertex_loop_ref(r, bid) >= 0)
                continue;

            const std::optional<Bound> b = bound_loop(r, bid);

            if (!b)
                throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

            Loop lp;
            lp.is_outer = b->is_outer;

            const std::vector<std::pair<int, bool>> chain = bound_uses(r, *b, same_sense);
            const bool whole_loop = proj.kind == 0 && std::all_of(chain.begin(), chain.end(), [&](const std::pair<int, bool>& use) {
                return !r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs()).empty();
            });

            for (const std::pair<int, bool>& use : chain) {
                LoopEdge le;
                le.edge_idx = get_edge(use.first);
                le.reversed = use.second;
                const BRepEdge& edge = brep.m_edges[le.edge_idx];

                if (proj.kind == 1 && edge.pcurves.empty() && brep.m_curves_3d[edge.curve_3d_index].kind() == Curve::Kind::Nurbs) {
                    NurbsCurve c = brep.m_curves_3d[edge.curve_3d_index].nurbs();
                    bool cut = false;

                    for (int k = 0; k < 30 && remove_loop(c, proj, brep.m_vertices[edge.start_vertex].point, brep.m_vertices[edge.end_vertex].point, tolerance); k++)
                        cut = true;

                    if (cut)
                        brep.m_curves_3d[edge.curve_3d_index] = Curve(c);
                }

                const NurbsCurve& world = brep.m_curves_3d[edge.curve_3d_index].nurbs();
                const std::optional<NurbsCurve> pc = source_pcurve(le.edge_idx, edge_geom_id(r, use.first), surface_ref, proj_srf, !le.reversed, uses[use.first] == 2, whole_loop, le.error);

                if (pc) {
                    le.pc2d = *pc;
                    le.exact = le.error == 0.0;
                    le.source_pcurve = true;
                    le.uv = sample_nurbs(le.pc2d, 48);
                    if (!le.exact && le.error > std::max(tolerance, r.uncertainty()) && proj_srf.is_valid()) {
                        const std::vector<Point> pts = sample_nurbs(world, 48);
                        const std::vector<Point> alt = uv_of_samples(proj, proj_srf, pts);
                        double alt_err = 0.0;
                        for (size_t k = 0; k < pts.size() && k < alt.size(); ++k)
                            alt_err = std::max(alt_err, Point(proj_srf.point(alt[k][0], alt[k][1])).distance(pts[k]));
                        if (alt_err < 0.25 * le.error) {
                            le.uv = alt;
                            le.source_pcurve = false;
                        }
                    }
                    lp.edges.push_back(std::move(le));
                    continue;
                }

                le.uv = uv_of_samples(proj, proj_srf, sample_nurbs(world, 48));
                le.pc2d = exact_pcurve(exact, world);
                le.exact = le.pc2d.is_valid() && (proj.kind == 1 || curve_surface_intersection::same_parameter(world, le.pc2d, proj_srf, tolerance) ==
                    curve_surface_intersection::ParameterMatch::Matched);
                lp.edges.push_back(le);
            }

            loops.push_back(lp);
        }

        pick_outer_loop(loops);
    }

    /// Tolerance a vertex has reached: the largest distance of its edges' ends from it, over all faces for the curves and over those read so far for their pcurves.
    double vertex_tolerance(int vertex) const {
        double value = tolerance;
        for (const std::map<int, double>* from : {&held_tolerance, &reach, &vertex_reach})
            if (const auto it = from->find(vertex); it != from->end())
                value = std::max(value, it->second);
        return value;
    }

    /// ShapeFix_Edge::FixVertexTolerance: the vertices of an edge take the distances of its pcurve's ends on a face; the reader leaves the edge's own tolerance to the end (FixEdgeSameParameterMode is off).
    void hold(const PendingEdge& use, const SupportView& support) {
        const BRepEdge& e = brep.m_edges[use.edge];
        const Point ends[2] = {use.c2d.point_at_start(), use.c2d.point_at_end()};
        for (int k = 0; k < 2; ++k) {
            const int vertex = (k == 0) == use.reversed ? e.end_vertex : e.start_vertex;
            held_tolerance[vertex] = std::max(held_tolerance[vertex], Point(support.point(ends[k][0], ends[k][1])).distance(brep.m_vertices[vertex].point));
        }
    }

    /// ShapeAnalysis_Surface::ComputeSingularities: whether a side of the surface shrinks to a point within reach of p, its ends and middle within reach of each other.
    static bool at_pole(const NurbsSurface& s, const Point& p, double reach) {
        for (int d = 0; d < 2; ++d)
            for (const double side : {s.domain(d).first, s.domain(d).second}) {
                const auto [lo, hi] = s.domain(1 - d);
                const auto at = [&](double t) { return d == 0 ? Point(s.point(side, t)) : Point(s.point(t, side)); };
                const Point first = at(lo), middle = at(0.5 * (lo + hi)), last = at(hi);
                if (std::max({first.distance(last), middle.distance(first), middle.distance(last)}) <= reach && middle.distance(p) <= reach)
                    return true;
            }
        return false;
    }

    /// ShapeFix_Face's precision on a face: the file's uncertainty, at most half of its smallest edge (ShapeFix::LeastEdgeSize).
    double face_precision(const std::vector<Loop>& loops) const {
        double size = INFINITY;
        for (const Loop& loop : loops)
            for (const LoopEdge& use : loop.edges) {
                const NurbsCurve& c = brep.m_curves_3d[brep.m_edges[use.edge_idx].curve_3d_index].nurbs();
                const Point p[3] = {c.point_at_start(), c.point_at(c.domain_middle()), c.point_at_end()};
                double square = 0.0;
                for (int d = 0; d < 3; ++d) {
                    const auto [lo, hi] = std::minmax({p[0][d], p[1][d], p[2][d]});
                    square += (hi - lo) * (hi - lo);
                }
                size = std::min(size, std::sqrt(square));
            }
        const double least = 0.5 * 1.00001 * size, uncertainty = r.uncertainty();
        return uncertainty > least && least > 1e-7 ? least : uncertainty;
    }

    /// Pending edges of a loop, with a degenerated edge across each uv gap at one vertex whose image stays within its reach.
    std::vector<PendingEdge> projected_pending(const Loop& loop, const NurbsSurface& support, double precision) {
        const auto original = pending_of(loop);
        const std::array<double, 2> bound = partial_bounds(support);
        const double inverse = std::max(bound[0] > 0 ? 1.0 / bound[0] : 0.0, bound[1] > 0 ? 1.0 / bound[1] : 0.0);
        const double max_tolerance = std::max(1.0, r.uncertainty());
        std::vector<PendingEdge> result;
        for (size_t i = 0; i < original.size(); ++i) {
            const auto& current = original[i];
            const auto& next = original[(i + 1) % original.size()];
            result.push_back(current);
            if (!support.is_valid() || !current.c2d.is_valid() || !next.c2d.is_valid())
                continue;
            const auto& first_edge = brep.m_edges.at(current.edge);
            const auto& second_edge = brep.m_edges.at(next.edge);
            const int vertex = current.reversed ? first_edge.start_vertex : first_edge.end_vertex;
            const int next_vertex = next.reversed ? second_edge.end_vertex : second_edge.start_vertex;
            if (vertex != next_vertex)
                continue;
            const Point a = current.c2d.point_at_end(), b = next.c2d.point_at_start();
            if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
                continue;
            // ShapeFix_Wire::FixDegenerated, then FixLacking: with the tolerance the vertex has after the faces before, a degenerated edge where the image of the
            // gap spans under a tenth of the length the surface's partial bounds give it (ShapeAnalysis_Surface::IsDegenerated), on a side of the surface that
            // shrinks to the vertex or where the gap asks more than the precision; else the vertex's tolerance covers it.
            const Point& point = brep.m_vertices.at(vertex).point;
            const Point pa = Point(support.point(a[0], a[1])), pb = Point(support.point(b[0], b[1]));
            const Point pm = Point(support.point(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])));
            const double held = vertex_tolerance(vertex), reach = precision < held ? 2.0 * held : precision;
            const double span = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
            const bool collapsed = std::hypot((b[0] - a[0]) * bound[0], (b[1] - a[1]) * bound[1]) > 10.0 * span;
            const double needed = a.distance(b) / (2.0 * inverse);
            const bool pole = collapsed && span <= reach && 2.0 * needed > precision && at_pole(support, point, reach);

            if (!pole && needed < held)
                continue;
            if (pole || (needed >= precision && (needed >= max_tolerance || (collapsed && span <= 2.0 * held)) && point.distance(pm) <= held)) {
                result.push_back({brep.add_edge(-1, vertex, vertex), false, polyline_nurbs({a, b}, 2)});
                if (!pole)
                    lacking.push_back({vertex, needed});
            } else if (needed < max_tolerance)
                held_tolerance[vertex] = std::max(held, 1.001 * needed);
        }
        return result;
    }

    /// Certified or closest original pcurve of an edge on a swept Surface, in the surface's true (u, v) parameters.
    std::optional<NurbsCurve> swept_source_pcurve(int edge, int geometry_id, int surface_id, const Surface& support, double tau_u, double tau_v, double us, double vs, bool forward, bool seam, bool whole_loop, double& error) {

        const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
        const auto deviation = [&](const NurbsCurve& pc) { return control_deviation(world, pc, [&](double u, double v) { return support.point_at(u, v); }); };
        std::vector<NurbsCurve> accepted, loose;
        const std::array<std::pair<double, double>, 4> scales = {{{us, vs}, {us, 1.0}, {1.0, vs}, {1.0, 1.0}}};

        for (const NurbsCurve& raw : r.original_pcurves(geometry_id, surface_id, world)) {
            NurbsCurve best;
            double best_dev = INFINITY;

            for (const auto& [su, sv] : scales) {
                NurbsCurve pc = raw;

                for (int i = 0; i < pc.cv_count(); ++i) {
                    const auto [x, y, z, w] = pc.get_cv_4d(i);
                    pc.set_cv_4d(i, x * su, y * sv, z, w);
                }

                NurbsCurve flipped = pc;

                if (flipped.reverse() && deviation(flipped) < deviation(pc))
                    std::swap(pc, flipped);

                if (const double d = deviation(pc); d < best_dev) {
                    best_dev = d;
                    best = std::move(pc);
                }
            }

            if (!best.is_valid())
                continue;

            const auto same = [&](const NurbsCurve& item) { return item.jsondump() == best.jsondump(); };

            if (std::any_of(accepted.begin(), accepted.end(), same) || std::any_of(loose.begin(), loose.end(), same))
                continue;

            if (best_dev <= tolerance)
                accepted.push_back(std::move(best));
            else
                loose.push_back(trim_loose_pcurve(std::move(best), world, support, whole_loop, edge));
        }

        std::vector<NurbsCurve>& pick = accepted.empty() ? loose : accepted;

        if (pick.empty())
            return std::nullopt;

        if (seam && pick.size() == 1)
            pick.push_back(pick[0]);

        if (pick.size() == 2 && pick[0].point_at(pick[0].domain_middle()).distance(pick[1].point_at(pick[1].domain_middle())) <= 1e-7)
            for (int d = 0; d < 2; ++d) {
                const double period = d == 0 ? tau_u : tau_v;

                if (!(period > 0.0) || std::abs(pick[0].point_at_end()[d] - pick[0].point_at_start()[d]) > 1e-7 * period)
                    continue;

                const double m = pick[0].point_at(pick[0].domain_middle())[d];
                const double shift = m <= 0.5 * period ? period : -period;

                for (int i = 0; i < pick[1].cv_count(); ++i) {
                    const auto [x, y, z, w] = pick[1].get_cv_4d(i);
                    pick[1].set_cv_4d(i, x + (d == 0 ? shift * w : 0.0), y + (d == 1 ? shift * w : 0.0), z, w);
                }

                break;
            }

        if (pick.size() > 1 && deviation(pick[1]) < deviation(pick[0]))
            std::swap(pick[0], pick[1]);

        const int selected = pick.size() == 2 && deviation(pick[1]) <= 2.0 * deviation(pick[0]) + tolerance ? forward_seam(pick) : -1;
        NurbsCurve pc = selected < 0 ? pick.front() : pick[forward ? selected : 1 - selected];
        error = 0.0;

        if (!accepted.empty())
            return pc;

        BRepEdge& be = brep.m_edges[edge];
        const double precision = r.uncertainty();

        const auto off = [&](const Point& uv, const Point& p) { return support.point_at(uv[0], uv[1]).distance(p); };
        error = deviation(pc);

        if (off(pc.point_at_start(), world.point_at_start()) <= precision && off(pc.point_at_end(), world.point_at_end()) <= precision && error <= std::min(1.0, 2.0 * precision)) {
            be.tolerance = std::max(be.tolerance, error);
            for (const int vertex : {be.start_vertex, be.end_vertex})
                reach[vertex] = std::max(reach[vertex], error);
            error = 0.0;
        }

        return pc;
    }

    /// Join two seamless loops turning around the periodic u direction of a swept surface with a generator or meridian seam.
    void join_seamless_swept(std::vector<Loop>& loops, const Surface& s) {

        if (!(s.period(0) > 0.0))
            return;

        for (const Loop& lp : loops)
            if (std::any_of(lp.edges.begin(), lp.edges.end(), [](const LoopEdge& e) { return e.source_pcurve; }))
                return;

        const auto start = [&](const LoopEdge& le) { return le.reversed ? brep.m_edges[le.edge_idx].end_vertex : brep.m_edges[le.edge_idx].start_vertex; };
        const auto angle = [&](int v) { return std::remainder(s.closest_parameters(brep.m_vertices[v].point).first, 2.0 * PI); };
        const auto foot = [&](const LoopEdge& le) {
            const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
            return le.reversed ? w.point_at_end() : w.point_at_start();
        };
        std::vector<size_t> around;

        for (size_t k = 0; k < loops.size(); ++k) {
            const Loop& lp = loops[k];
            if (lp.edges.empty() || lp.edges.front().uv.empty() || lp.edges.back().uv.empty())
                continue;
            const double t = (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
                (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
            const bool seamed = std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) {
                return std::count_if(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& other) { return other.edge_idx == le.edge_idx; }) > 1;
            });

            if (std::abs(std::abs(t) - 2.0 * PI) <= 1e-2 && !seamed)
                around.push_back(k);
        }

        if (around.size() != 2)
            return;

        Loop a = loops[around[0]], b = loops[around[1]];
        const auto loop_turn = [](const Loop& lp) {
            return (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
                (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
        };

        if (loop_turn(a) * loop_turn(b) > 0.0) {
            std::reverse(b.edges.begin(), b.edges.end());
            for (LoopEdge& le : b.edges)
                le.reversed = !le.reversed;
        }

        const double scale = std::max(1.0, s.profile().radius());
        const auto on_angle = [&](int v, double target) { return std::abs(std::remainder(angle(v) - target, 2.0 * PI)) * scale <= std::max(tolerance, r.uncertainty()); };
        const auto has_angle = [&](const Loop& lp, double target) {
            return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) { return on_angle(start(le), target); });
        };
        double best = INFINITY;
        bool shared = false, in_b = false;

        for (const Loop* lp : {&a, &b})
            for (const LoopEdge& le : lp->edges) {
                const double ang = angle(start(le));
                const bool both = has_angle(lp == &a ? b : a, ang);
                if (both > shared || (both == shared && std::abs(ang) < std::abs(best))) {
                    best = ang;
                    shared = both;
                    in_b = lp == &b;
                }
            }

        const auto split_loop = [&](Loop& lp) {
            for (size_t k = 0; k < lp.edges.size(); ++k) {
                const LoopEdge le = lp.edges[k];
                const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
                const auto off = [&](double t) { return std::remainder(s.closest_parameters(world.point_at(t)).first - best, 2.0 * PI); };
                const int n = std::max(1, (int)le.uv.size() - 1);

                for (int m = 0; m < n; ++m) {
                    double lo = world.domain_start() + (world.domain_end() - world.domain_start()) * m / n;
                    double hi = world.domain_start() + (world.domain_end() - world.domain_start()) * (m + 1) / n;

                    if (!(off(lo) * off(hi) < 0.0) || std::abs(off(lo) - off(hi)) > PI || std::min(std::abs(off(lo)), std::abs(off(hi))) <= 1e-12)
                        continue;

                    for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; ++it)
                        (off(0.5 * (lo + hi)) * off(lo) > 0.0 ? lo : hi) = 0.5 * (lo + hi);

                    if (!split_edge(le.edge_idx, 0.5 * (lo + hi)))
                        return;

                    const std::vector<int> two = pieces(le.edge_idx, le.reversed);
                    LoopEdge ea = le, eb = le;
                    ea.edge_idx = two[0];
                    eb.edge_idx = two[1];
                    lp.edges[k] = ea;
                    lp.edges.insert(lp.edges.begin() + k + 1, eb);
                    return;
                }
            }
        };

        if (!shared)
            split_loop(in_b ? a : b);

        const auto on_seam = [&](const LoopEdge& le) { return on_angle(start(le), best); };
        size_t i = std::find_if(a.edges.begin(), a.edges.end(), on_seam) - a.edges.begin();
        size_t j = std::find_if(b.edges.begin(), b.edges.end(), on_seam) - b.edges.begin();

        if (i == a.edges.size() || j == b.edges.size())
            return;

        for (size_t ia = 0; ia < a.edges.size(); ++ia)
            for (size_t jb = 0; jb < b.edges.size(); ++jb)
                if (on_seam(a.edges[ia]) && on_seam(b.edges[jb]) && foot(a.edges[ia]).distance(foot(b.edges[jb])) < foot(a.edges[i]).distance(foot(b.edges[j]))) {
                    i = ia;
                    j = jb;
                }

        const double va = s.closest_parameters(foot(a.edges[i])).second, turn_v = s.period(1) * (loop_turn(a) > 0.0 ? 1.0 : -1.0);
        double vb = s.closest_parameters(foot(b.edges[j])).second;
        NurbsCurve sc;

        // The material lies left of a loop on the surface: up from one that turns up in u.
        if (vb != va && turn_v != 0.0)
            vb -= turn_v * std::floor((vb - va) / turn_v);

        if (s.kind() == Surface::Kind::Extrusion || va == vb) {
            sc = NurbsCurve::create(false, 1, {s.point_at(best, va), s.point_at(best, vb)});
        } else {
            Curve mc = s.profile();
            mc.set_domain(std::min(va, vb), std::max(va, vb));
            mc.transform(Xform::translation(s.origin()[0], s.origin()[1], s.origin()[2]) * Xform::rotation(s.z(), best, false) * Xform::translation(-s.origin()[0], -s.origin()[1], -s.origin()[2]));
            sc = mc.nurbs();
            if (vb < va)
                sc.reverse();
        }

        if (!sc.is_valid())
            return;

        LoopEdge seam;
        seam.edge_idx = brep.add_edge(brep.add_curve_3d(sc), start(a.edges[i]), start(b.edges[j]));

        std::vector<LoopEdge> uses(a.edges.begin() + i, a.edges.end());
        uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + i);
        uses.push_back(seam);
        uses.insert(uses.end(), b.edges.begin() + j, b.edges.end());
        uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + j);
        seam.reversed = true;
        uses.push_back(seam);

        Loop joined;
        joined.is_outer = joined.projected = true;
        const double tu = s.period(0), tv = s.period(1);
        Point prev(0, 0, 0);
        bool have_prev = false;

        for (LoopEdge le : uses) {
            std::vector<Point> pts = sample_nurbs(brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs(), 48);
            if (le.reversed)
                std::reverse(pts.begin(), pts.end());
            le.uv.clear();

            for (size_t k = 0; k < pts.size(); ++k) {
                auto [u, v] = s.closest_parameters(pts[k]);
                const double ru = k > 0 ? le.uv.back()[0] : (have_prev ? prev[0] : u);
                const double rv = k > 0 ? le.uv.back()[1] : (have_prev ? prev[1] : v);
                if (tu > 0.0) u -= tu * std::round((u - ru) / tu);
                if (tv > 0.0) v -= tv * std::round((v - rv) / tv);
                le.uv.emplace_back(u, v, 0.0);
            }

            prev = le.uv.back();
            have_prev = true;
            if (le.reversed)
                std::reverse(le.uv.begin(), le.uv.end());
            joined.edges.push_back(std::move(le));
        }

        loops[around[1]].edges.clear();
        loops[around[0]] = std::move(joined);
        for (Loop& lp : loops)
            lp.is_outer = &lp == &loops[around[0]];
        loops.erase(std::remove_if(loops.begin(), loops.end(), [](const Loop& lp) { return lp.edges.empty(); }), loops.end());
    }

    /// Face on a SURFACE_OF_REVOLUTION or SURFACE_OF_LINEAR_EXTRUSION in the surface's true (u, v) parameters.
    void add_face_swept(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, Surface s, double u_scale, double v_scale) {

        const bool turned = s.kind() == Surface::Kind::Revolution;
        const int pdir = turned ? 1 : 0;
        const Curve prof = s.profile();
        double reach_3d = 1.0;
        std::map<int, int> uses;

        for (int bid : bound_refs)
            if (const std::optional<Bound> b = bound_loop(r, bid))
                for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                    ++uses[use.first];
                    const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs();
                    for (double f : {0.0, 0.5, 1.0})
                        reach_3d = std::max(reach_3d, w.point_at(w.domain_start() + f * (w.domain_end() - w.domain_start())).distance(prof.origin()));
                }

        reach_3d += turned ? s.origin().distance(prof.origin()) : 0.0;

        if (prof.kind() == Curve::Kind::Line || prof.kind() == Curve::Kind::Parabola || prof.kind() == Curve::Kind::Hyperbola) {
            double bound = prof.kind() == Curve::Kind::Line
                ? reach_3d / std::max(1e-3, turned ? 1.0 : prof.x().cross(s.z()).magnitude()) + 10.0
                : reach_3d * 4.0 + 10.0;

            if (prof.kind() == Curve::Kind::Hyperbola)
                bound = std::asinh(bound / prof.minor()) + 2.0;

            s.set_domain(pdir, -bound, bound);
        } else if (turned && (prof.kind() == Curve::Kind::Circle || prof.kind() == Curve::Kind::Ellipse) &&
                   (prof.origin() - s.origin()).cross(s.z()).magnitude() <= tolerance && std::abs(prof.z().dot(s.z())) <= 1e-7) {
            const double v0 = prof.closest_parameter(prof.origin() - s.z() * prof.radius());
            s.set_domain(1, v0, v0 + PI);
        }

        const auto axial = [&](const Point& p) {
            return turned && (p - s.origin()).cross(s.z()).magnitude() <= 1e-9 * (1.0 + (p - s.origin()).magnitude());
        };
        const auto swept_period = [&](int d) {
            if (s.period(d) > 0.0)
                return s.period(d);
            return d == pdir && s.profile().kind() == Curve::Kind::Nurbs && s.profile().nurbs().is_closed()
                ? s.profile().domain().second - s.profile().domain().first
                : 0.0;
        };
        const double tau_u = swept_period(0), tau_v = swept_period(1);
        std::vector<Loop> loops;

        for (int bid : bound_refs) {
            if (vertex_loop_ref(r, bid) >= 0)
                continue;

            const std::optional<Bound> b = bound_loop(r, bid);

            if (!b)
                throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

            Loop lp;
            lp.is_outer = b->is_outer;
            const std::vector<std::pair<int, bool>> chain = bound_uses(r, *b, same_sense);
            const bool whole_loop = std::all_of(chain.begin(), chain.end(), [&](const std::pair<int, bool>& use) {
                return !r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs()).empty();
            });

            for (const std::pair<int, bool>& use : chain)
                for (int edge_idx : pieces(get_edge(use.first), use.second)) {
                    LoopEdge le;
                    le.edge_idx = edge_idx;
                    le.reversed = use.second;
                    const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
                    const std::optional<NurbsCurve> pc =
                        swept_source_pcurve(le.edge_idx, edge_geom_id(r, use.first), surface_ref, s, tau_u, tau_v, u_scale, v_scale, !le.reversed, uses[use.first] == 2, whole_loop, le.error);

                    if (pc) {
                        le.pc2d = *pc;
                        le.exact = le.error == 0.0;
                        le.source_pcurve = true;
                        le.uv = sample_nurbs(le.pc2d, 48);
                        lp.edges.push_back(std::move(le));
                        continue;
                    }

                    const std::vector<Point> pts = sample_nurbs(world, 48);

                    for (size_t k = 0; k < pts.size(); ++k) {
                        auto [u, v] = s.closest_parameters(pts[k]);
                        if (axial(pts[k]) && k > 0)
                            u = le.uv.back()[0];
                        if (k > 0 && tau_u > 0.0)
                            u += tau_u * std::round((le.uv.back()[0] - u) / tau_u);
                        if (k > 0 && tau_v > 0.0)
                            v += tau_v * std::round((le.uv.back()[1] - v) / tau_v);
                        le.uv.emplace_back(u, v, 0.0);
                    }

                    if (le.uv.size() > 1 && axial(pts[0]))
                        le.uv[0][0] = le.uv[1][0];

                    lp.edges.push_back(std::move(le));
                }

            loops.push_back(std::move(lp));
        }

        const SupportView sv(s);
        chain_loops(loops, sv, tau_u, tau_v);
        join_seamless_swept(loops, s);
        pick_outer_loop(loops);
        split_seams(loops, tau_u, tau_v, &sv);
        center_inner_loops(loops, tau_u);

        double box[4] = {1e300, -1e300, 1e300, -1e300};
        std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

        for (const Loop& lp : loops)
            for (const LoopEdge& le : lp.edges)
                if (le.pc2d.is_valid())
                    for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                        const Point q = le.pc2d.get_cv(i);
                        box[0] = std::min(box[0], q[0]);
                        box[1] = std::max(box[1], q[0]);
                        box[2] = std::min(box[2], q[1]);
                        box[3] = std::max(box[3], q[1]);
                    }

        for (int d = 0; d < 2; ++d) {
            double lo = box[2 * d], hi = box[2 * d + 1];

            if (!(lo <= hi))
                throw std::runtime_error("swept face has empty loop bounds");

            if (s.profile().kind() == Curve::Kind::Nurbs && d == pdir) {
                std::tie(lo, hi) = s.profile().domain();
            } else if (s.period(d) > 0.0 && hi - lo >= 2.0 * PI - 1e-6) {
                const int q0 = (int)std::floor(lo / PI_2 + 1e-9);
                const int nq = std::max(4, (int)std::ceil(hi / PI_2 - 1e-9) - q0);
                lo = q0 * PI_2;
                hi = (q0 + nq) * PI_2;
            } else {
                const double pad = std::max(1e-6, 0.01 * std::max(1e-3, hi - lo));
                lo -= pad;
                hi += pad;
            }

            if (d == pdir && (s.profile().kind() == Curve::Kind::Parabola || s.profile().kind() == Curve::Kind::Hyperbola)) {
                Curve cp = s.profile();
                cp.set_domain(lo, hi);
                s = turned ? Surface::revolution(s.origin(), s.z(), Curve(cp.nurbs()), s.domain(0).first, s.domain(0).second)
                           : Surface::extrusion(Curve(cp.nurbs()), s.z(), s.domain(1).first, s.domain(1).second);
            } else {
                s.set_domain(d, lo, hi);
            }
        }

        const Preimage pre = [&](const Point& p, const Point& guess) {
            return local_swept_uv(s, p, guess, axial(p));
        };
        outer_first(loops);

        for (Loop& lp : loops) {
            for (LoopEdge& le : lp.edges) {
                if (!le.exact)
                    le.pc2d = use_pcurve(le.edge_idx, false, s, pre, le.uv, le.pc2d, le.error);

                for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                    const Point q = le.pc2d.get_cv(i);
                    for (int d = 0; d < 2; ++d)
                        if (q[d] < s.domain(d).first || q[d] > s.domain(d).second)
                            s.set_domain(d, std::min(s.domain(d).first, q[d] - 1e-9), std::max(s.domain(d).second, q[d] + 1e-9));
                }
            }

            for (const PendingEdge& use : pending_of(lp))
                hold(use, s);
        }

        const double precision = face_precision(loops);
        const NurbsSurface ns = s.nurbs();
        const std::array<double, 2> bound = partial_bounds(ns);
        std::vector<std::vector<PendingEdge>> pending;

        for (const Loop& lp : loops) {
            const auto original = pending_of(lp);
            std::vector<PendingEdge> out;

            for (size_t i = 0; i < original.size(); ++i) {
                const auto& cur = original[i];
                const auto& nxt = original[(i + 1) % original.size()];
                out.push_back(cur);
                const BRepEdge& e1 = brep.m_edges.at(cur.edge);
                const BRepEdge& e2 = brep.m_edges.at(nxt.edge);
                const int v1 = cur.reversed ? e1.start_vertex : e1.end_vertex;
                const int v2 = nxt.reversed ? e2.end_vertex : e2.start_vertex;

                if (v1 != v2 || !cur.c2d.is_valid() || !nxt.c2d.is_valid())
                    continue;

                const Point a2 = cur.c2d.point_at_end(), b2 = nxt.c2d.point_at_start();

                if (a2.distance(b2) <= 1e-9 * (1.0 + std::abs(a2[0]) + std::abs(a2[1])))
                    continue;

                // ShapeFix_Wire::FixDegenerated with the tolerance the vertex takes to cover the gap (FixLacking): a degenerated edge where the gap lies at a pole
                // and its image spans under a tenth of the length the surface's partial bounds give it (ShapeAnalysis_Surface::IsDegenerated).
                const Point pa = s.point_at(a2[0], a2[1]), pb = s.point_at(b2[0], b2[1]), pm = s.point_at(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]));
                const double gap = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
                const double held = vertex_tolerance(v1), covered = gap > held && gap < std::max(1.0, r.uncertainty()) ? 1.001 * gap : held, lim = std::max(precision, 2.0 * covered);
                const bool pole = turned && s.point_at(a2[0] + 1.0, a2[1]).distance(pa) <= lim;

                if (pole && gap <= lim && std::hypot((b2[0] - a2[0]) * bound[0], (b2[1] - a2[1]) * bound[1]) > 10.0 * gap) {
                    double off = 0.0;
                    for (int k = 0; k <= 22; ++k)
                        off = std::max(off, s.point_at(a2[0] + (b2[0] - a2[0]) * k / 22, a2[1] + (b2[1] - a2[1]) * k / 22).distance(brep.m_vertices[v1].point));
                    if (off > held)
                        brep.m_vertices[v1].tolerance = std::max(brep.m_vertices[v1].tolerance, off);
                    out.push_back({brep.add_edge(-1, v1, v1), false, polyline_nurbs({a2, b2}, 2)});
                } else if (covered > held)
                    held_tolerance[v1] = covered;
            }

            pending.push_back(std::move(out));
        }

        if (!ns.is_valid())
            throw std::runtime_error("swept surface is invalid");

        const int srf_idx = brep.add_surface(ns);
        if (turned || !(s.profile().kind() == Curve::Kind::Nurbs && s.profile().nurbs().is_closed()))
            forms[srf_idx] = s;
        finish_face(srf_idx, !same_sense, pending);
    }

    /// Face on a plane, with a padded patch over its loops, on a B-spline surface or on a swept surface; pcurves exact, certified from the file or fitted.
    void add_face_projected(const std::vector<int>& bound_refs, int surface_ref, bool same_sense) {

        Point hint_pt;
        bool has_hint = false;
        for (int bid : bound_refs)
            if (const std::optional<Bound> b = bound_loop(r, bid); b && !b->oe_refs.empty())
                if (const auto refs = edge_refs(r, oriented_edge(r, b->oe_refs[0]).first); !refs.empty())
                    if (const auto pt = r.get_vertex_point(refs[0])) {
                        hint_pt = *pt;
                        has_hint = true;
                        break;
                    }

        if (const auto sw = r.swept_surface(surface_ref, has_hint ? &hint_pt : nullptr)) {
            add_face_swept(bound_refs, surface_ref, same_sense, std::get<0>(*sw), std::get<1>(*sw), std::get<2>(*sw));
            return;
        }

        const Proj proj = r.get_projector(surface_ref);
        const NurbsSurface proj_srf = proj.kind == 0 ? seam_off_pcurves(bound_refs, surface_ref, same_sense, r.fill_surface(surface_ref, 0, 1, 0, 1)) : NurbsSurface();

        if (proj.kind == 0 && !proj_srf.is_valid()) {
            const StepEntity* e = r.get(surface_ref);
            throw std::runtime_error("surface #" + std::to_string(surface_ref) + " " + (e && !e->parts.empty() ? e->parts[0].type : "") + " is not supported");
        }

        std::vector<Loop> loops;
        projected_loops(bound_refs, proj, proj_srf, surface_ref, same_sense, loops);

        double tau_u = 0.0;
        double tau_v = 0.0;
        std::tie(tau_u, tau_v) = surface_periods(proj_srf);
        const SupportView sv(proj_srf);
        chain_loops(loops, sv, tau_u, tau_v);
        split_seams(loops, tau_u, tau_v, &sv);
        center_inner_loops(loops, tau_u);
        domain_loops(loops, proj_srf, tau_u, tau_v);

        NurbsSurface srf = proj_srf;

        if (!srf.is_valid()) {
            double umin = 0.0;
            double umax = 0.0;
            double vmin = 0.0;
            double vmax = 0.0;
            std::tie(umin, umax, vmin, vmax) = loops_bounds(loops);
            srf = r.fill_surface(surface_ref, umin, umax, vmin, vmax);
        }

        const int srf_idx = brep.add_surface(srf);

        if (proj.kind == 1 && !proj_srf.is_valid())
            forms[srf_idx] = Surface::plane(proj.a.origin, proj.a.az, proj.a.ax, {srf.domain(0).first, srf.domain(0).second, srf.domain(1).first, srf.domain(1).second});

        const Preimage pre = [&](const Point& p, const Point& guess) { return newton_uv(srf, p, guess, tau_u, tau_v); };
        outer_first(loops);

        std::vector<std::vector<PendingEdge>> pending;

        for (Loop& lp : loops) {
            for (LoopEdge& le : lp.edges)
                if (!le.exact)
                    le.pc2d = use_pcurve(le.edge_idx, false, srf, pre, le.uv, le.pc2d, le.error);

            for (const PendingEdge& use : pending_of(lp))
                hold(use, srf);
        }

        const double precision = face_precision(loops);

        for (const Loop& lp : loops)
            pending.push_back(projected_pending(lp, srf, precision));

        finish_face(srf_idx, !same_sense, pending);
    }

    /// The file's cylinder, cone, sphere or torus with its own placement, over the window a face was read in: the angle runs from the file's reference direction.
    static Surface form_of(const AnFace& an, int su0, int nsu, double t0, double t1, int sv0, int nsv) {

        const bool round = an.kind == 4 || an.kind == 5;
        const std::array<double, 4> window = {su0 * PI_2, (su0 + nsu) * PI_2, round ? sv0 * PI_2 : t0, round ? (sv0 + nsv) * PI_2 : t1};

        switch (an.kind) {
        case 2: return Surface::cylinder(an.a.origin, an.a.az, an.a.ax, an.radius, window);
        case 3: return Surface::cone(an.a.origin, an.a.az, an.a.ax, an.radius, an.r2, window);
        case 4: return Surface::sphere(an.a.origin, an.a.az, an.a.ax, an.radius, window);
        default: return Surface::torus(an.a.origin, an.a.az, an.a.ax, an.radius, an.r2, window);
        }
    }

    std::optional<Curve> curve_of(int curve_id) {
        return r.curve_of(curve_id);
    }

    /// Geometry as the file has it, after the faces are built on NURBS: each edge on a line, circle or ellipse of the file runs over a range of that curve in its own parameter (the angle from the file's reference direction), any other line or circle is recognised; each face on a plane, cylinder, cone, sphere or torus of the file gets that surface and pcurves in its true parameters.
    void to_analytic(const StepIds& ids) {

        std::map<std::pair<int, bool>, int> pool;
        std::vector<NurbsCurve> orig_3d(brep.m_edges.size());

        for (size_t i = 0; i < brep.m_edges.size(); i++)
            if (brep.m_edges[i].curve_3d_index >= 0)
                orig_3d[i] = brep.m_curves_3d[brep.m_edges[i].curve_3d_index].nurbs();

        for (size_t i = 0; i < brep.m_edges.size(); i++) {
            BRepEdge& e = brep.m_edges[i];

            // A pcurve on a freeform surface runs over the parameter of the edge's B-spline: such an edge keeps it.
            if (e.curve_3d_index < 0 || !std::all_of(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& use) { return forms.count(use.surface_index) > 0; }))
                continue;

            const NurbsCurve n = brep.m_curves_3d[e.curve_3d_index].nurbs();
            const int ec = std::abs(ids.edges[i]);
            const std::vector<int> refs = ec > 0 ? edge_refs(r, ec) : std::vector<int>();
            std::optional<Curve> c = refs.size() > 2 ? curve_of(r.basis_curve_of(refs[2])) : std::nullopt;

            // An edge the reader made (a seam) is a line or circle of its surface; a B-spline of the file stays one.
            if (!c) {
                const Curve found = ec == 0 ? Curve::recognized(n) : Curve(n);

                if (found.kind() != Curve::Kind::Nurbs)
                    e.curve_3d_index = brep.add_curve_3d(found);

                continue;
            }

            // The side of the curve the edge runs along: its middle lies between its ends.
            const Point p0 = n.point_at_start(), p1 = n.point_at_end(), pm = n.point_at(0.5 * (n.domain_start() + n.domain_end()));
            const double turn = c->period();
            double t0 = 0.0, t1 = 0.0;
            bool ok = false, reversed = false;

            for (int side = 0; side < 2 && !ok; side++) {
                if (side == 1)
                    c->reverse();

                reversed = side == 1;
                t0 = c->closest_parameter(p0);
                t1 = c->closest_parameter(p1);
                const double tm = c->closest_parameter(pm);

                if (turn > 0.0)
                    t1 = p0.distance(p1) <= tolerance && n.is_closed() ? t0 + turn : Curve::wrapped(t1, t0, turn);

                const double at = Curve::wrapped(tm, t0, turn);
                ok = t0 < at && at < t1 && c->tangent_at(at).dot(n.tangent_at(0.5 * (n.domain_start() + n.domain_end()))) > 0.0;
            }

            double off = 0.0;

            for (int k = 0; k <= 8 && ok; k++) {
                const Point q = n.point_at(n.domain_start() + (n.domain_end() - n.domain_start()) * k / 8.0);
                off = std::max(off, c->closest_point(q).distance(q));
            }

            if (!ok || off > std::max(tolerance, 1e-9 * (1.0 + c->radius())))
                continue;

            const auto found = pool.find({refs[2], reversed});
            e.curve_3d_index = found != pool.end() ? found->second : (pool[{refs[2], reversed}] = brep.add_curve_3d(*c));
            e.range = {t0, t1};
        }

        for (const auto& [si, form] : forms)
            brep.m_surfaces[si] = form;

        for (size_t i = 0; i < brep.m_edges.size(); i++) {
            BRepEdge& e = brep.m_edges[i];
            const std::optional<Curve> world = e.curve_3d_index >= 0 ? std::optional<Curve>(brep.edge_curve((int)i)) : std::nullopt;

            for (BRepCurveOnSurface& use : e.pcurves) {
                const auto form = forms.find(use.surface_index);

                if (form == forms.end())
                    continue;

                const Surface& s = form->second;
                const bool plane = s.kind() == Surface::Kind::Plane;
                const bool swept = s.kind() == Surface::Kind::Revolution || s.kind() == Surface::Kind::Extrusion;

                // On a plane or swept surface the pcurve of a freeform edge is already in the surface's true parameters.
                if ((plane || swept) && world && world->kind() == Curve::Kind::Nurbs)
                    continue;

                for (int* index : {&use.curve_2d_index, &use.curve_2d_index_2}) {
                    if (*index < 0)
                        continue;

                    // The pcurve the face was read with, in quarter turns from the window's start, as true parameters: exact at its ends, a guide between them.
                    const NurbsCurve chart = brep.m_curves_2d[*index].nurbs();
                    const auto truth = [&](const Point& q) {
                        if (plane || swept)
                            return q;

                        const double u = Curve::angle(s.domain(0).first + q[0] * PI_2, s.domain(0).first, s.domain(0).second);
                        const bool round = s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus;

                        return Point(u, round ? Curve::angle(s.domain(1).first + q[1] * PI_2, s.domain(1).first, s.domain(1).second) : q[1], 0.0);
                    };

                    if (!world) {
                        const Point a = truth(chart.point_at_start()), b = truth(chart.point_at_end());

                        if (a.distance(b) > 0.0)
                            *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));

                        continue;
                    }

                    const std::pair<double, double> t = world->domain();
                    if (swept) {
                        const Point a = chart.point_at_start(), b = chart.point_at_end();
                        double line_err = 0.0;
                        for (double f : {0.0, 0.071, 0.137, 0.29, 0.41, 0.5, 0.553, 0.683, 0.79, 0.93, 1.0}) {
                            const Point q = a + (b - a) * f;
                            line_err = std::max(line_err, s.point_at(q[0], q[1]).distance(world->point_at(t.first + (t.second - t.first) * f)));
                        }
                        if (a.distance(b) > 0.0 && line_err <= std::max(tolerance, 1e-8 * (1.0 + world->radius()))) {
                            *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));
                            e.tolerance = std::max(e.tolerance, line_err > 1e-9 ? line_err : e.tolerance);
                            continue;
                        }
                        const auto axial_p = [&](const Point& p) {
                            return s.kind() == Surface::Kind::Revolution && (p - s.origin()).cross(s.z()).magnitude() <= 1e-9 * (1.0 + (p - s.origin()).magnitude());
                        };
                        const NurbsCurve& n0 = orig_3d[i];
                        // The chart at a parameter of the original curve, carried by its share where the two run over different spans (a period apart).
                        const auto on_chart = [&](double x, double x0, double x1) { return chart.domain_start() + (x - x0) / (x1 - x0) * (chart.domain_end() - chart.domain_start()); };
                        const auto value = [&](double at) {
                            const Point p = world->point_at(at);
                            const Point guess = at <= t.first ? a : at >= t.second ? b
                                : chart.point_at(n0.is_valid() ? on_chart(n0.closest_parameter(p), n0.domain_start(), n0.domain_end()) : on_chart(at, t.first, t.second));
                            return local_swept_uv(s, p, guess, axial_p(p));
                        };
                        std::vector<Point> pts(33);
                        pts.front() = a;
                        pts.back() = b;
                        for (int k = 1; k < 32; ++k)
                            pts[k] = value(t.first + (t.second - t.first) * k / 32.0);
                        std::vector<nurbs_hermite::QuinticSpan> spans;
                        // Eight pieces, each halved as fit_pcurve's are, but on while the angle turns: beside a pole it does within a hair of the range.
                        const std::function<void(double, double, const Point&, const Point&, int, double)> fill = [&](double s0, double s1, const Point& p0, const Point& p1, int depth, double above) {
                            const auto jets = [&](double base, double dir, Vector& d1, Vector& d2) {
                                std::array<Point, 5> f;
                                for (int m = 0; m < 5; ++m)
                                    f[m] = value(base + dir * 0.01 * m);
                                const double step = dir * 0.01;
                                d1 = ((f[1] - f[0]) * 48.0 - (f[2] - f[0]) * 36.0 + (f[3] - f[0]) * 16.0 - (f[4] - f[0]) * 3.0) * (1.0 / (12.0 * step));
                                d2 = ((f[1] - f[0]) * -104.0 + (f[2] - f[0]) * 114.0 - (f[3] - f[0]) * 56.0 + (f[4] - f[0]) * 11.0) * (1.0 / (12.0 * step * step));
                            };
                            nurbs_hermite::QuinticSpan sp{s0, s1, p0, p1, Vector(), Vector(), Vector(), Vector()};
                            jets(s0, s1 - s0, sp.start_derivative, sp.start_second);
                            jets(s1, s0 - s1, sp.end_derivative, sp.end_second);
                            double off = 0.0, gap = 0.0;
                            for (int k = 1; k < 8; ++k) {
                                const double at = s0 + (s1 - s0) * k / 8.0;
                                const Point p = quintic_at(sp, k / 8.0), q = value(at), on = s.point_at(q[0], q[1]);
                                off = std::max(off, s.point_at(p[0], p[1]).distance(on));
                                gap = std::max(gap, on.distance(world->point_at(at)));
                            }
                            if (off > std::max(tolerance / 64, gap / 4) && depth < 40 && (off < 0.5 * above || std::abs(p1[0] - p0[0]) > 0.01)) {
                                const double mid = 0.5 * (s0 + s1);
                                const Point pm = value(mid);
                                fill(s0, mid, p0, pm, depth + 1, off);
                                fill(mid, s1, pm, p1, depth + 1, off);
                            } else
                                spans.push_back(sp);
                        };
                        for (int k = 0; k < 8; ++k) {
                            const double s0 = t.first + (t.second - t.first) * k / 8.0, s1 = t.first + (t.second - t.first) * (k + 1) / 8.0;
                            fill(s0, s1, k == 0 ? a : value(s0), k == 7 ? b : value(s1), 0, INFINITY);
                        }
                        NurbsCurve qpc = nurbs_hermite::quintic(spans);
                        if (!qpc.is_valid())
                            qpc = NurbsCurve::create(false, 3, pts);
                        *index = brep.add_curve_2d(Curve2d(qpc));
                        const double qdev = control_deviation(*world, Curve2d(qpc), [&](double u, double v) { return s.point_at(u, v); }, spans.size() > 8 ? 4096 : 22);
                        e.tolerance = std::max(e.tolerance, qdev > 1e-9 ? qdev : e.tolerance);
                        continue;
                    }
                    double deviation = 0.0;
                    const Curve2d pc = true_pcurve(s, *world, [&](double at) {
                        return truth(chart.point_at(chart.domain_start() + (at - t.first) / (t.second - t.first) * (chart.domain_end() - chart.domain_start())));
                    }, deviation);
                    *index = brep.add_curve_2d(pc);
                    e.tolerance = std::max(e.tolerance, deviation > 1e-9 ? control_deviation(*world, pc, [&](double u, double v) { return s.point_at(u, v); }) : e.tolerance);
                }
            }
        }

        const auto pcurve_ref = [&](int edge_idx, int si, bool rev) -> int* {
            for (BRepCurveOnSurface& use : brep.m_edges[edge_idx].pcurves)
                if (use.surface_index == si)
                    return rev && use.curve_2d_index_2 >= 0 ? &use.curve_2d_index_2 : &use.curve_2d_index;
            return nullptr;
        };

        std::vector<std::array<int, 3>> exact;
        for (const BRepFace& f : brep.m_faces) {
            if (!forms.count(f.surface_index))
                continue;
            const Surface& srf = brep.m_surfaces[f.surface_index];

            for (const BRepRef& wr : f.wires) {
                const std::vector<BRepRef>& edges = brep.m_wires[wr.index].edges;

                for (size_t i = 0; i < edges.size(); ++i) {
                    const BRepRef& er1 = edges[i];
                    const BRepRef& er2 = edges[(i + 1) % edges.size()];
                    const bool r1 = er1.orientation == BRepOrientation::Reversed;
                    const bool r2 = er2.orientation == BRepOrientation::Reversed;
                    int* idx1 = pcurve_ref(er1.index, f.surface_index, r1);
                    int* idx2 = pcurve_ref(er2.index, f.surface_index, r2);

                    if (!idx1 || !idx2 || *idx1 < 0 || *idx2 < 0)
                        continue;

                    // Exact pcurves keep their form and parameter (ShapeFix_Wire::FixIntersectingEdges, below) where neither is a fit, or where one is a conic,
                    // whose NURBS form runs in another parameter than its own: bent, it would miss its edge by the parameter, not by the gap.
                    const auto kind = [&](int c) { return brep.m_curves_2d[c].kind(); };
                    const auto conic = [&](int c) { return kind(c) != Curve::Kind::Nurbs && kind(c) != Curve::Kind::Line; };
                    if ((kind(*idx1) != Curve::Kind::Nurbs && kind(*idx2) != Curve::Kind::Nurbs) || conic(*idx1) || conic(*idx2)) {
                        if (edges.size() > 1)
                            exact.push_back({f.surface_index, wr.index, (int)i});
                        continue;
                    }

                    NurbsCurve c1 = brep.m_curves_2d[*idx1].nurbs();
                    NurbsCurve c2 = brep.m_curves_2d[*idx2].nurbs();

                    if (close_uv_gap_pair(srf, er1.index, r1, c1, r1, er2.index, r2, c2, !r2)) {
                        *idx1 = brep.add_curve_2d(Curve2d(c1));
                        *idx2 = brep.add_curve_2d(Curve2d(c2));
                    }
                }
            }
        }

        // A tolerance from a fit the edge no longer has: what its pcurves miss it by now, between the samples too.
        for (size_t i = 0; i < brep.m_edges.size(); ++i)
            if (BRepEdge& e = brep.m_edges[i]; !e.degenerated && e.tolerance > 1.001 * brep_check::deviation(brep, (int)i) + 1e-7)
                e.tolerance = std::max(line_gaps[std::abs(ids.edges[i])], brep_check::deviation(brep, (int)i, 4096));

        bool current = false;
        for (const auto& [si, wire, i] : exact) {
            const std::vector<BRepRef>& edges = brep.m_wires[wire].edges;
            fix_intersecting_edges(si, edges[i], edges[(i + 1) % edges.size()], current);
        }
    }

    /// A cone its face's boundary misses out of all proportion (a semi-angle in another unit): every edge on a circle about the axis, at two stations along it,
    /// one of them farther off the cone than half the way between the circles, as brep_check holds a tolerance against half the size of what carries it.
    /// The face is read on the cone through the circles, which its neighbours share; on a cylinder where they are equal.
    /// A circle may stand off the axis by a file's scatter, a hundredth of what the circles miss the cone by or of their span where less; one farther off is not about this axis.
    void cone_through_bounds(const std::vector<int>& bound_refs, AnFace& an) {

        std::vector<std::array<double, 2>> rings;
        const double limit = std::max(tolerance, r.uncertainty());
        double side = 0.0;

        for (int bid : bound_refs) {
            if (vertex_loop_ref(r, bid) >= 0)
                continue;

            const std::optional<Bound> b = bound_loop(r, bid);

            if (!b)
                return;

            for (int oe : b->oe_refs) {
                const int geometry = edge_geom_id(r, oriented_edge(r, oe).first);
                const std::optional<Curve> c = geometry < 0 ? std::nullopt : curve_of(r.basis_curve_of(geometry));

                if (!c || c->kind() != Curve::Kind::Circle)
                    return;

                const Vector d = c->origin() - an.a.origin;
                const double z = d.dot(an.a.az);

                if (c->z().cross(an.a.az).magnitude() > 1e-9)
                    return;

                side = std::max(side, (d - an.a.az * z).magnitude());

                if (std::none_of(rings.begin(), rings.end(), [&](const std::array<double, 2>& ring) { return std::abs(ring[0] - z) <= limit && std::abs(ring[1] - c->radius()) <= limit; }))
                    rings.push_back({z, c->radius()});
            }
        }

        if (rings.size() != 2)
            return;

        const double along = rings[1][0] - rings[0][0], out = rings[1][1] - rings[0][1];
        double off = INFINITY;

        if (std::abs(an.r2) < PI_2) {
            off = 0.0;

            for (const std::array<double, 2>& ring : rings)
                off = std::max(off, std::abs(ring[1] - an.radius - ring[0] * std::tan(an.r2)) * std::cos(an.r2));
        }

        const double span = std::hypot(along, out);

        if (std::abs(along) <= limit || off <= 0.5 * span || side > std::max(limit, 1e-2 * std::min(off, span)))
            return;

        an.a.origin = an.a.origin + an.a.az * rings[0][0];
        an.radius = rings[0][1];
        an.r2 = std::atan(out / along);
        an.kind = std::abs(out) <= limit ? 2 : 3;
    }

    /// ADVANCED_FACE or FACE_SURFACE: vertex-loop face, analytic face, or face on a plane or B-spline surface.
    void add_face(int face_id) {

        const StepEntity* fent = r.get(face_id);
        const StepSubEntity* face = fent ? fent->find("ADVANCED_FACE") : nullptr;

        if (fent && !face)
            face = fent->find("FACE_SURFACE");

        if (!face)
            throw std::runtime_error("not an ADVANCED_FACE or FACE_SURFACE");

        const std::vector<int> bound_refs = list_refs(face->params);
        const int surface_ref = first_ref(face->params);
        const bool same_sense = last_flag(face->params, true);
        const std::vector<int> vl_ids = vertex_loop_ids(bound_refs);

        if (!vl_ids.empty()) {
            if (!add_face_vertex_loop(vl_ids, surface_ref, same_sense))
                throw std::runtime_error("vertex-loop face is not a closed sphere- or torus-like surface");

            return;
        }

        bool flip = false;
        AnFace an = r.get_analytic_srf(surface_ref, &flip);
        const bool face_sense = same_sense ^ (an.kind >= 2 && flip);

        if (an.kind == 3)
            cone_through_bounds(bound_refs, an);

        if (an.kind == 3 && (an.radius < 0.0 || !(std::abs(an.r2) < PI_2) || std::abs(an.r2) <= 1e-12))
            throw std::runtime_error("conical surface #" + std::to_string(surface_ref) + " is invalid");

        if (an.kind >= 2)
            add_face_analytic(bound_refs, face_sense, an);
        else
            add_face_projected(bound_refs, surface_ref, same_sense);

        same_parameter(bound_refs, surface_ref, face_sense, an);
    }

    /// An edge on a B-spline curve without a pcurve in the file, on a plane, cylinder, sphere or torus: OCCT projects it as a straight pcurve when every sample
    /// lies within the file's uncertainty of the surface normal at the uv taken linearly in the parameter (ShapeConstruct_ProjectCurveOnSurface::getLine),
    /// and ShapeFix_Edge::FixSameParameter leaves the edge the distance of that pcurve from the curve at the same parameter.
    void same_parameter(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const AnFace& an) {

        const Proj plane = r.get_projector(surface_ref);

        if (an.kind == 3 || (an.kind < 2 && plane.kind != 1))
            return;

        const double limit = r.uncertainty();
        const auto at = [&](const Point& uv) { return an.kind >= 2 ? an_eval(an, uv[0], uv[1]) : plane.a.origin + plane.a.ax * uv[0] + plane.a.ay * uv[1]; };
        const auto uv_of = [&](const Point& p) {
            if (an.kind < 2)
                return Point((p - plane.a.origin).dot(plane.a.ax), (p - plane.a.origin).dot(plane.a.ay), 0.0);
            const auto [u, v, ok] = an_st_of(an, p);
            return Point(u, v, 0.0);
        };

        for (int bid : bound_refs)
            if (const std::optional<Bound> b = bound_loop(r, bid))
                for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                    const int geometry = edge_geom_id(r, use.first);
                    const int basis = r.basis_curve_of(geometry);
                    const StepEntity* e = r.get(basis);
                    const NurbsCurve c = e && curve_params(*e) && !r.surface_curve(geometry) ? r.get_nurbs_curve(basis) : NurbsCurve();
                    BRepEdge& edge = brep.m_edges[get_edge(use.first)];

                    if (!c.is_valid() || edge.start_vertex == edge.end_vertex)
                        continue;

                    const double t0 = std::min(c.closest_parameter(brep.m_vertices[edge.start_vertex].point), c.closest_parameter(brep.m_vertices[edge.end_vertex].point));
                    const double t1 = std::max(c.closest_parameter(brep.m_vertices[edge.start_vertex].point), c.closest_parameter(brep.m_vertices[edge.end_vertex].point));
                    int knots = 0;
                    int n = 23;

                    for (int i = 0; i + 1 < (int)c.get_span_vector().size(); ++i)
                        knots += c.get_span_vector()[i + 1] > t0 && c.get_span_vector()[i] < t1;

                    while (n < knots * (c.degree() + 1))
                        n += 22;

                    std::vector<Point> uv(n);

                    for (int i = 0; i < n; ++i) {
                        uv[i] = uv_of(c.point_at(t0 + (t1 - t0) * i / (n - 1)));
                        if (i > 0 && an.kind >= 2)
                            uv[i][0] += 2.0 * PI * std::round((uv[i - 1][0] - uv[i][0]) / (2.0 * PI));
                    }

                    double gap = 0.0;
                    bool straight = t1 > t0;

                    for (int i = 0; i < n && straight; ++i) {
                        const Point q = uv[0] + (uv[n - 1] - uv[0]) * (double(i) / (n - 1));
                        const Point s = at(q);
                        const Vector normal = (at(Point(q[0] + 1e-6, q[1], 0.0)) - s).cross(at(Point(q[0], q[1] + 1e-6, 0.0)) - s);
                        const Vector d = c.point_at(t0 + (t1 - t0) * i / (n - 1)) - s;
                        straight = normal.magnitude() > 0.0 && (d - normal * (d.dot(normal) / normal.dot(normal))).magnitude() <= limit;
                        gap = std::max(gap, d.magnitude());
                    }

                    if (straight)
                        edge.tolerance = std::max(edge.tolerance, line_gaps[use.first] = std::max(line_gaps[use.first], gap));
                }
    }

    /// BRep of faces of a CLOSED_SHELL (one solid, its faces oriented consistently) or OPEN_SHELL (one shell) with tolerances raised to the gaps between its curves and vertices; throws naming the first face that cannot be built.
    BRep build_from_shell(int shell_id, const std::vector<int>& faces, StepIds& ids) {

        const StepEntity* sent = r.get(shell_id);
        brep.name = "step_brep";

        for (int f : faces) {
            try {
                add_face(f);
            } catch (const std::exception& e) {
                throw std::runtime_error("STEP face #" + std::to_string(f) + ": " + e.what());
            }

            ids.faces.resize(brep.m_faces.size(), f);
        }

        apply_splits();
        ids.edges.assign(brep.m_edges.size(), 0);

        for (const auto& [ec, edge] : emap)
            ids.edges[edge] = ec;

        for (const auto& [edge, cut] : splits)
            ids.edges[std::get<0>(cut)] = ids.edges[std::get<1>(cut)] = -std::abs(ids.edges[edge]);

        drop_split_edges(ids);

        if (sent->has("CLOSED_SHELL"))
            orient_shell(brep, face_refs);

        if (!face_refs.empty()) {
            const int sh = brep.add_shell(face_refs);

            if (sent->has("CLOSED_SHELL"))
                brep.add_solid({{sh, BRepOrientation::Forward}});
        }

        to_analytic(ids);
        brep.update_tolerances();

        // ShapeFix_Solid: a closed shell whose faces point into what it bounds is turned over.
        if (std::optional<BRep> turned = brep_measure::outward(brep))
            return std::move(*turned);

        return std::move(brep);
    }
};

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

    /// Return the EDGE_CURVE id of a brep edge, emitting it once.
    int edge_id(int ei) {

        const auto it = eid.find(ei);

        if (it != eid.end())
            return it->second;

        const BRepEdge& e = brep.m_edges[ei];
        const Curve curve = brep.edge_curve(ei);
        const NurbsCurve& world = curve.nurbs();
        const bool analytic = curve.kind() == Curve::Kind::Line || curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse;
        // A line, circle or ellipse as itself, trimmed by the edge's vertices and running with its parameter; pcurves only where edge, pcurve and surface are all B-splines in one parameter.
        const int c = !analytic ? w.write_nurbs_curve(world)
            : curve.kind() == Curve::Kind::Line ? w.write_raw("LINE('',#" + std::to_string(w.write_point(curve.origin()[0], curve.origin()[1], curve.origin()[2])) + ",#" +
                std::to_string(w.write_raw("VECTOR('',#" + std::to_string(w.write_direction(curve.x())) + ",1.)")) + ")")
            : w.write_raw(std::string(curve.kind() == Curve::Kind::Circle ? "CIRCLE" : "ELLIPSE") + "('',#" + std::to_string(w.write_axis(curve.origin(), curve.z(), curve.x())) + "," + fmt(curve.radius()) +
                (curve.kind() == Curve::Kind::Circle ? "" : "," + fmt(curve.minor())) + ")");

        if (c < 0)
            return eid[ei] = -1;

        std::vector<int> pcurves;
        bool seam = false;

        for (const BRepCurveOnSurface& pc : e.pcurves)
            for (int k = 0; k < 2 && !analytic && brep.m_surfaces[pc.surface_index].kind() == Surface::Kind::Nurbs; k++) {
                const int ci = k == 0 ? pc.curve_2d_index : pc.curve_2d_index_2;
                NurbsCurve c2d = ci >= 0 && brep.m_curves_2d[ci].kind() == Curve::Kind::Nurbs ? brep.pcurve_nurbs(pc, k == 1) : NurbsCurve();
                const int srf = c2d.is_valid() ? surface_id(pc.surface_index) : -1;
                const int curve = srf >= 0 && c2d.set_domain(world.domain_start(), world.domain_end()) ? w.write_nurbs_curve(c2d, true) : -1;

                if (curve < 0)
                    continue;

                if (context_2d < 0)
                    context_2d = w.write_raw("(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''))");

                const int rep = w.write_raw("DEFINITIONAL_REPRESENTATION('',(#" + std::to_string(curve) + "),#" + std::to_string(context_2d) + ")");
                pcurves.push_back(w.write_raw("PCURVE('',#" + std::to_string(srf) + ",#" + std::to_string(rep) + ")"));
                seam = seam || k == 1;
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

        if (kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder && kind != Surface::Kind::Cone && kind != Surface::Kind::Sphere && kind != Surface::Kind::Torus)
            return sid[si] = w.write_nurbs_surface(s.nurbs());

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

    /// EDGE_LOOP of the non-degenerated edges, a VERTEX_LOOP when there are none, -1 for an empty wire.
    int wire_id(const BRepRef& wire, int surface) {

        std::vector<int> oes;
        int any_vertex = -1;
        // The whole of a sphere or torus is bounded by seams and poles alone, each seam there and back: a VERTEX_LOOP, as its natural bounds are written.
        const Surface::Kind kind = brep.m_surfaces[surface].kind();
        std::map<int, int> uses;

        for (const BRepRef& er : brep.wire_edges(wire))
            if (!brep.m_edges[er.index].degenerated && er.orientation != BRepOrientation::Internal && er.orientation != BRepOrientation::External)
                uses[er.index] += er.orientation == BRepOrientation::Forward ? 1 : -1;

        const bool whole = (kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus) && std::all_of(uses.begin(), uses.end(), [](const auto& use) { return use.second == 0; });

        for (const BRepRef& er : brep.wire_edges(wire)) {
            if (er.orientation == BRepOrientation::Internal || er.orientation == BRepOrientation::External)
                continue;

            const BRepEdge& e = brep.m_edges[er.index];

            if (any_vertex < 0)
                any_vertex = e.start_vertex;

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

    /// Return the ADVANCED_FACE id of a brep face, emitting it once: the loops run on the surface, so a reversed face's bounds carry .F. as its same_sense does.
    int face_id(int fi, BRepOrientation fo) {

        const BRepFace& f = brep.m_faces[fi];
        const int srf = surface_id(f.surface_index);

        if (srf < 0)
            return -1;

        std::vector<int> bounds;
        const std::string sense = fo == BRepOrientation::Forward ? "T" : "F";

        for (size_t wi = 0; wi < f.wires.size(); wi++) {
            const int loop = wire_id(f.wires[wi], f.surface_index);

            if (loop < 0)
                continue;

            bounds.push_back(w.write_raw(
                std::string(wi == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "('',#" + std::to_string(loop) + ",." + sense + ".)"
            ));
        }

        if (bounds.empty())
            return -1;

        return w.write_raw(
            "ADVANCED_FACE(''," + fmt_ref_list(bounds) + ",#" + std::to_string(srf) + ",." + ((sense == "T") != flipped[f.surface_index] ? "T" : "F") + ".)"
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

// ═══════════════════════════════════════════════════════════════════════════
// Public API
// ═══════════════════════════════════════════════════════════════════════════
std::vector<Point> read_file_step_points(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<Point> out;

    for (int id : sf.ids_of_type("CARTESIAN_POINT"))
        out.push_back(r.get_point(id));

    return out;
}

std::vector<NurbsCurve> read_file_step_nurbscurves(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsCurve> out;

    for (int id : sf.ids_of_type("B_SPLINE_CURVE_WITH_KNOTS")) {
        const NurbsCurve nc = r.get_nurbs_curve(id);

        if (nc.is_valid())
            out.push_back(nc);
    }

    return out;
}

std::vector<NurbsSurface> read_file_step_nurbssurfaces(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsSurface> out;

    for (int id : sf.ids_of_type("B_SPLINE_SURFACE_WITH_KNOTS")) {
        const NurbsSurface srf = r.get_nurbs_surface(id);

        if (srf.is_valid())
            out.push_back(srf);
    }

    return out;
}

/// Outer trim of a face as a dim-2 polyline of sampled 3D edge points (x, y), from the first bound with an EDGE_LOOP.
static NurbsCurve trimmed_outer_loop(StepReader& r, const std::vector<int>& bound_refs) {

    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);

        if (!b)
            continue;

        std::vector<Point> uv_pts;

        for (int oe_id : b->oe_refs) {
            const std::vector<int> ecr = edge_refs(r, oriented_edge(r, oe_id).first);

            if (ecr.size() < 3)
                continue;

            const Point vs = r.get_vertex_point(ecr[0]).value_or(Point(0, 0, 0));
            const Point ve = r.get_vertex_point(ecr[1]).value_or(Point(0, 0, 0));

            for (const Point& s : r.sample_curve(ecr[2], vs, ve, 8))
                uv_pts.emplace_back(s[0], s[1], 0.0);
        }

        return polyline_nurbs(uv_pts, 2);
    }

    return NurbsCurve();
}

std::vector<NurbsSurfaceTrimmed> read_file_step_nurbssurfaces_trimmed(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsSurfaceTrimmed> out;

    for (int face_id : sf.ids_of_type("ADVANCED_FACE")) {
        const StepEntity* fent = r.get(face_id);
        const StepSubEntity* face = fent ? fent->find("ADVANCED_FACE") : nullptr;

        if (!face)
            continue;

        const int surface_ref = first_ref(face->params);
        const StepEntity* surf = r.get(surface_ref);

        if (!surf || !surf->has("B_SPLINE_SURFACE_WITH_KNOTS"))
            continue;

        NurbsSurfaceTrimmed nst;
        nst.m_surface = r.get_nurbs_surface(surface_ref);
        nst.m_outer_loop = trimmed_outer_loop(r, list_refs(face->params));

        if (nst.m_surface.is_valid() && nst.m_outer_loop.is_valid())
            out.push_back(nst);
    }

    return out;
}

/// The solid model of an entity: MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS or SHELL_BASED_SURFACE_MODEL; none otherwise.
static const StepSubEntity* model_of(const StepReader& r, int id) {

    const StepEntity* e = r.get(id);

    for (const char* type : {"MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "SHELL_BASED_SURFACE_MODEL"})
        if (const StepSubEntity* sub = e ? e->find(type) : nullptr)
            return sub;

    return nullptr;
}

/// Solid models with their placements, as STEPControl_ActorRead transfers them: from each product no
/// NEXT_ASSEMBLY_USAGE_OCCURRENCE uses down its tree, the models of its shape representations (and of those a
/// SHAPE_REPRESENTATION_RELATIONSHIP joins them to, and of those their MAPPED_ITEMs map into them), each child moved by the
/// ITEM_DEFINED_TRANSFORMATION of its CONTEXT_DEPENDENT_SHAPE_REPRESENTATION, from the axis in the child's representation to the axis
/// in the parent's, a root's own representation by the AXIS2_PLACEMENT_3D in it that no ITEM_DEFINED_TRANSFORMATION takes.
/// Without an assembly every model once per place, in file order, those no product reaches unmoved.
static std::vector<std::pair<int, std::optional<Xform>>> placed_models(StepReader& r, const std::vector<int>& order) {

    std::vector<std::pair<int, std::optional<Xform>>> out;
    std::map<int, int> shape_of; // PRODUCT_DEFINITION_SHAPE by the product definition or occurrence it defines.
    std::map<int, std::vector<int>> reps; // Representations by PRODUCT_DEFINITION_SHAPE.
    std::map<int, std::vector<int>> joined; // Representations a relationship without transformation joins.
    std::map<int, int> placement_of; // Representation relationship by the PRODUCT_DEFINITION_SHAPE of an occurrence.
    std::vector<std::array<int, 3>> uses; // Occurrence, parent and child product definitions.
    std::set<int> taken; // Axes of the ITEM_DEFINED_TRANSFORMATIONs.

    for (int id : order) {
        const StepEntity* e = r.get(id);
        const std::vector<int> refs = all_refs(e->parts.front().params);

        if (model_of(r, id))
            out.push_back({id, std::nullopt});
        else if (e->has("PRODUCT_DEFINITION_SHAPE") && !refs.empty())
            shape_of[refs[0]] = id;
        else if (e->has("SHAPE_DEFINITION_REPRESENTATION") && refs.size() >= 2)
            reps[refs[0]].push_back(refs[1]);
        else if (e->has("NEXT_ASSEMBLY_USAGE_OCCURRENCE") && refs.size() >= 2)
            uses.push_back({id, refs[0], refs[1]});
        else if (e->has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") && refs.size() >= 2)
            placement_of[refs[1]] = refs[0];
        else if (e->has("ITEM_DEFINED_TRANSFORMATION"))
            taken.insert(refs.begin(), refs.end());
        else if (e->has("SHAPE_REPRESENTATION_RELATIONSHIP") && !e->has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") && refs.size() >= 2) {
            joined[refs[0]].push_back(refs[1]);
            joined[refs[1]].push_back(refs[0]);
        }
    }

    // The representations of a product definition, closed under the joining relationships.
    const auto closure = [&](int pd) {
        std::vector<int> found = shape_of.count(pd) ? reps[shape_of[pd]] : std::vector<int>();

        for (size_t k = 0; k < found.size(); k++)
            for (int next : joined[found[k]])
                if (std::find(found.begin(), found.end(), next) == found.end())
                    found.push_back(next);

        return found;
    };
    const auto frame = [&](int axis) {
        const Axis2 a = r.get_axis2(axis);
        return std::pair<Xform, Xform>{Xform::frame_to_world(a.origin, a.ax, a.ay, a.az), Xform::world_to_frame(a.origin, a.ax, a.ay, a.az)};
    };
    const auto refs_of = [&](int id) { return r.get(id) ? all_refs(r.get(id)->parts.front().params) : std::vector<int>(); };
    const auto items = [&](int rep) { return r.get(rep) ? list_refs(r.get(rep)->parts.front().params) : std::vector<int>(); };

    // Where a MAPPED_ITEM puts what it maps: the origin axis onto the target axis, or as a CARTESIAN_TRANSFORMATION_OPERATOR_3D moves it.
    const auto mapping = [&](int origin, int target) {
        const StepSubEntity* to = r.get(target) ? r.get(target)->find("CARTESIAN_TRANSFORMATION_OPERATOR_3D") : nullptr;

        if (!to || to->params.size() < 8)
            return frame(target).first * frame(origin).second;

        const auto axis = [&](int k, const Vector& otherwise) { return to->params[k].tag == StepTag::Ref ? r.get_direction(to->params[k].ref_id) : otherwise; };
        const Vector x = axis(3, Vector(1, 0, 0)), z = axis(7, x.cross(axis(4, Vector(0, 1, 0)))), y = z.cross(x);
        const double scale = to->params[6].tag == StepTag::Num ? to->params[6].num : 1.0;
        return Xform::frame_to_world(r.get_point(to->params[5].ref_id), y.cross(z), y, z) * Xform::scale_xyz(scale, scale, scale);
    };
    std::function<void(int, const Xform&, int)> place = [&](int rep, const Xform& placement, int depth) {
        for (int item : depth < 64 ? items(rep) : std::vector<int>()) {
            const std::vector<int> ends = r.get(item) && r.get(item)->has("MAPPED_ITEM") ? refs_of(item) : std::vector<int>();
            const std::vector<int> source = ends.size() < 2 ? std::vector<int>() : refs_of(ends[0]);

            if (model_of(r, item))
                out.push_back({item, placement.is_identity() ? std::nullopt : std::optional(placement)});
            else if (source.size() >= 2)
                place(source[1], placement * mapping(source[0], ends[1]), depth + 1);
        }
    };
    const auto own_axis = [&](int rep) {
        Xform own = Xform::identity();

        for (int item : items(rep))
            if (r.get(item) && r.get(item)->has("AXIS2_PLACEMENT_3D") && !taken.count(item) && !frame(item).first.is_identity())
                own = frame(item).first;

        return own;
    };
    const std::vector<std::pair<int, std::optional<Xform>>> unplaced = out;
    out.clear();
    std::function<void(int, const Xform&, int)> visit = [&](int pd, const Xform& placement, int depth) {
        for (int rep : closure(pd))
            place(rep, depth == 0 ? own_axis(rep) : placement, 0);

        for (const auto& [occurrence, parent, child] : uses) {
            const auto relation = parent == pd && depth < 64 && shape_of.count(occurrence) ? placement_of.find(shape_of[occurrence]) : placement_of.end();
            const StepEntity* rel = relation != placement_of.end() ? r.get(relation->second) : nullptr;
            const StepSubEntity* related = rel ? rel->find("REPRESENTATION_RELATIONSHIP") : nullptr;
            const StepSubEntity* with = rel ? rel->find("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") : nullptr;
            const StepEntity* transform = with ? r.get(first_ref(with->params)) : nullptr;
            const std::vector<int> sides = related ? all_refs(related->params) : std::vector<int>();
            const std::vector<int> axes = transform && transform->has("ITEM_DEFINED_TRANSFORMATION") ? all_refs(transform->parts.front().params) : std::vector<int>();

            if (sides.size() < 2 || axes.size() < 2)
                continue;

            const std::vector<int> mine = closure(child);
            const bool first_is_child = std::find(mine.begin(), mine.end(), sides[0]) != mine.end();
            const int from = first_is_child ? axes[0] : axes[1];
            const int to = first_is_child ? axes[1] : axes[0];
            visit(child, placement * frame(to).first * frame(from).second, depth + 1);
        }
    };

    for (const auto& [pd, shape] : shape_of)
        if (std::none_of(uses.begin(), uses.end(), [&](const std::array<int, 3>& use) { return use[2] == pd; }) &&
            (reps.count(shape) || std::any_of(uses.begin(), uses.end(), [&](const std::array<int, 3>& use) { return use[1] == pd; })))
            visit(pd, Xform::identity(), 0);

    if (uses.empty()) {
        for (const auto& [model, placement] : unplaced)
            if (std::none_of(out.begin(), out.end(), [&](const auto& placed) { return placed.first == model; }))
                out.push_back({model, placement});

        std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        out.erase(std::unique(out.begin(), out.end()), out.end());
    }

    return out.empty() ? unplaced : out;
}

std::vector<BRep> read_file_step_breps(
    const std::string& filepath,
    double tolerance,
    std::vector<StepIds>* ids,
    std::vector<BRep>* parts,
    std::vector<std::pair<int, Xform>>* instances
) {

    if (!std::isfinite(tolerance) || tolerance <= 0)
        throw std::invalid_argument("STEP BRep tolerance must be finite and positive");

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<int> order;

    for (const std::pair<const int, StepEntity>& kv : sf.entities)
        order.push_back(kv.first);

    std::sort(order.begin(), order.end());

    std::map<int, std::vector<std::pair<BRep, StepIds>>> built;
    std::map<int, int> first_part; // Index in parts of a model's first BRep.
    int part_count = 0;
    std::vector<BRep> out;
    const auto record = [&](const BRep& part, int index, const Xform& placement) {
        if (parts && index == (int)parts->size())
            parts->push_back(part);

        if (instances)
            instances->push_back({index, placement});
    };

    for (const auto& [model, placement] : placed_models(r, order)) {
        if (!built.count(model)) {
            const StepSubEntity* root = model_of(r, model);
            const auto build_shells = [&](int shell_ref) {
                std::vector<std::pair<BRep, StepIds>> parts_out;
                const StepEntity* sh = r.get(shell_ref);
                const StepSubEntity* os = sh ? sh->find("ORIENTED_CLOSED_SHELL") : nullptr;
                const int inner = os ? first_ref(os->params) : -1;
                const int target = inner >= 0 ? inner : shell_ref;

                for (const std::vector<int>& faces : shell_parts(r, target)) {
                    BRepBuilder builder(r, tolerance);
                    StepIds part;
                    BRep b = builder.build_from_shell(target, faces, part);

                    if (builder.reread()) {
                        BRepBuilder again(r, tolerance, builder.reach);
                        part = {};
                        b = again.build_from_shell(target, faces, part);
                    }

                    if (!b.m_faces.empty())
                        parts_out.push_back({std::move(b), std::move(part)});
                }

                return parts_out;
            };

            if (root->type == "BREP_WITH_VOIDS") {
                for (int oref : all_refs(root->params))
                    for (auto& p : build_shells(oref))
                        built[model].push_back(std::move(p));

                for (int vref : list_refs(root->params))
                    for (auto& [vb, vids] : build_shells(vref)) {
                        if (built[model].empty() || built[model][0].first.m_solids.empty()) {
                            built[model].push_back({std::move(vb), std::move(vids)});
                            continue;
                        }
                        BRep& dst = built[model][0].first;
                        StepIds& dst_ids = built[model][0].second;
                        const int s_off = (int)dst.m_surfaces.size();
                        const int c3_off = (int)dst.m_curves_3d.size();
                        const int c2_off = (int)dst.m_curves_2d.size();
                        const int v_off = (int)dst.m_vertices.size();
                        const int e_off = (int)dst.m_edges.size();
                        const int w_off = (int)dst.m_wires.size();
                        const int f_off = (int)dst.m_faces.size();
                        dst.m_surfaces.insert(dst.m_surfaces.end(), vb.m_surfaces.begin(), vb.m_surfaces.end());
                        dst.m_curves_3d.insert(dst.m_curves_3d.end(), vb.m_curves_3d.begin(), vb.m_curves_3d.end());
                        dst.m_curves_2d.insert(dst.m_curves_2d.end(), vb.m_curves_2d.begin(), vb.m_curves_2d.end());
                        dst.m_vertices.insert(dst.m_vertices.end(), vb.m_vertices.begin(), vb.m_vertices.end());
                        for (BRepEdge e : vb.m_edges) {
                            if (e.curve_3d_index >= 0)
                                e.curve_3d_index += c3_off;
                            e.start_vertex += v_off;
                            e.end_vertex += v_off;
                            for (BRepCurveOnSurface& pc : e.pcurves) {
                                pc.surface_index += s_off;
                                if (pc.curve_2d_index >= 0)
                                    pc.curve_2d_index += c2_off;
                                if (pc.curve_2d_index_2 >= 0)
                                    pc.curve_2d_index_2 += c2_off;
                            }
                            dst.m_edges.push_back(std::move(e));
                        }
                        for (BRepWire w : vb.m_wires) {
                            for (BRepRef& er : w.edges)
                                er.index += e_off;
                            dst.m_wires.push_back(std::move(w));
                        }
                        for (BRepFace f : vb.m_faces) {
                            f.surface_index += s_off;
                            for (BRepRef& wr : f.wires)
                                wr.index += w_off;
                            dst.m_faces.push_back(std::move(f));
                        }
                        for (const BRepShell& sh : vb.m_shells) {
                            std::vector<BRepRef> void_faces = sh.faces;
                            for (BRepRef& fr : void_faces) {
                                fr.index += f_off;
                                fr.orientation = brep_reverse(fr.orientation);
                            }
                            dst.m_solids[0].shells.push_back({dst.add_shell(void_faces), BRepOrientation::Forward});
                        }
                        dst_ids.faces.insert(dst_ids.faces.end(), vids.faces.begin(), vids.faces.end());
                        dst_ids.edges.insert(dst_ids.edges.end(), vids.edges.begin(), vids.edges.end());
                    }
            } else {
                std::vector<int> shell_refs = all_refs(root->params);

                for (int sh : list_refs(root->params))
                    shell_refs.push_back(sh);

                for (int shell_ref : shell_refs)
                    for (auto& p : build_shells(shell_ref))
                        built[model].push_back(std::move(p));
            }

            first_part[model] = part_count;
            part_count += (int)built[model].size();
        }

        for (size_t k = 0; k < built[model].size(); k++) {
            const auto& [b, part] = built[model][k];
            out.push_back(placement ? b.transformed(*placement) : b);
            record(b, first_part[model] + (int)k, placement.value_or(Xform::identity()));

            if (ids)
                ids->push_back(part);
        }
    }

    // A GEOMETRIC_CURVE_SET or GEOMETRIC_SET as a BRep without faces: its points as vertices, its B-spline curves as edges (as
    // STEPControl_ActorRead transfers it to a compound of vertices and edges).
    for (int id : order) {
        const StepEntity* e = r.get(id);
        const StepSubEntity* set = e->find("GEOMETRIC_CURVE_SET");

        if (!set)
            set = e->find("GEOMETRIC_SET");

        if (!set)
            continue;

        BRep b;
        b.name = "step_curves";

        for (int element : list_refs(set->params)) {
            const StepEntity* item = r.get(element);
            const NurbsCurve curve = item && !item->has("CARTESIAN_POINT") ? r.get_nurbs_curve(element) : NurbsCurve();

            if (item && item->has("CARTESIAN_POINT"))
                b.add_vertex(r.get_point(element));
            else if (curve.is_valid())
                b.add_edge(b.add_curve_3d(curve), b.add_vertex(curve.point_at_start()), b.add_vertex(curve.point_at_end()));
        }

        record(b, part_count++, Xform::identity());
        out.push_back(std::move(b));

        if (ids)
            ids->push_back({});
    }

    return out;
}

std::map<std::string, int> read_file_step_entity_counts(const std::string& filepath) {

    std::map<std::string, int> counts;

    for (const auto& [id, e] : parse_step_file(filepath).entities) {
        std::string type;

        for (const StepSubEntity& part : e.parts)
            type += (type.empty() ? "" : "+") + part.type;

        counts[type]++;
    }

    return counts;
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

} // namespace file_step
} // namespace laika_cpp
