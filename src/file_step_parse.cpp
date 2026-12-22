#include "file_step_internal.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace laika_cpp::file_step {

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
StepFile parse_step_file(const std::string& filepath) {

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
int first_ref(const std::vector<StepParam>& params) {

    for (const StepParam& p : params)
        if (p.tag == StepTag::Ref)
            return p.ref_id;

    return -1;
}

/// Return every reference parameter in order.
std::vector<int> all_refs(const std::vector<StepParam>& params) {

    std::vector<int> out;

    for (const StepParam& p : params)
        if (p.tag == StepTag::Ref)
            out.push_back(p.ref_id);

    return out;
}

/// Return every reference inside the list parameters.
std::vector<int> list_refs(const std::vector<StepParam>& params) {

    std::vector<int> out;

    for (const StepParam& p : params)
        for (int ref : all_refs(p.list))
            out.push_back(ref);

    return out;
}

/// Return every numeric parameter in order.
std::vector<double> nums(const std::vector<StepParam>& params) {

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
std::vector<double> dbl_list(const StepParam& p) {
    return nums(p.list);
}

/// Return the numbers of a list-of-lists parameter.
std::vector<std::vector<double>> dbl_list_list(const StepParam& p) {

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
std::vector<double> coords(const std::vector<StepParam>& params) {

    for (const StepParam& p : params) {
        const std::vector<double> out = dbl_list(p);

        if (!out.empty())
            return out;
    }

    return {};
}

/// Last enum parameter as a flag (.T. is true), fallback when there is none.
bool last_flag(const std::vector<StepParam>& params, bool fallback) {

    bool out = fallback;

    for (const StepParam& p : params)
        if (p.tag == StepTag::Enum)
            out = p.str == "T";

    return out;
}

/// Degree, control point ids and knots of a B-spline curve entity.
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
std::optional<CurveParams> curve_params(const StepEntity& e) {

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
std::optional<SurfaceParams> surface_params(const StepEntity& e) {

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
std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults) {

    std::vector<double> flat;

    for (size_t i = 0; i < vals.size() && i < mults.size(); i++)
        for (int j = 0; j < mults[i]; j++)
            flat.push_back(vals[i]);

    return flat;
}

/// Drop the two clamped end knots of a full knot vector.
std::vector<double> internal_from_full(const std::vector<double>& full) {

    if (full.size() < 2)
        return full;

    return std::vector<double>(full.begin() + 1, full.end() - 1);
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

}
