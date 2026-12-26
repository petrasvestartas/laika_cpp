#include "file_step_internal.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace laika_cpp::file_step {

// ═══════════════════════════════════════════════════════════════════════════
// Lexical cursor and STEP DATA parser
// ═══════════════════════════════════════════════════════════════════════════

/// Read cursor scanning a STEP source buffer.
struct Cursor {
    std::string_view s; // Source STEP text buffer.
    size_t p = 0; // Current byte offset.
    size_t end = 0; // End byte offset.
};

/// Advance cursor past ASCII whitespace characters.
static void skip_ws(Cursor& c) {
    while (c.p < c.end && std::isspace(static_cast<unsigned char>(c.s[c.p])))
        c.p++;
}

/// Skip whitespace and consume ch when next, returning true on match.
static bool consume(Cursor& c, char ch) {
    skip_ws(c);
    if (c.p < c.end && c.s[c.p] == ch) {
        c.p++;
        return true;
    }

    return false;
}

/// Return true when ch can appear in an uppercase STEP identifier.
static bool isident(char ch) {
    const unsigned char u = static_cast<unsigned char>(ch);
    return std::isupper(u) || std::isdigit(u) || ch == '_';
}

/// Parse unsigned decimal entity id at cursor.
static int parse_int(Cursor& c) {
    int id = 0;
    while (c.p < c.end && std::isdigit(static_cast<unsigned char>(c.s[c.p])))
        id = id * 10 + (c.s[c.p++] - '0');

    return id;
}

/// Parse signed integer or floating-point literal at cursor as double.
static double parse_number(Cursor& c) {
    const size_t start = c.p;
    if (c.p < c.end && (c.s[c.p] == '+' || c.s[c.p] == '-'))
        c.p++;

    while (c.p < c.end && (std::isdigit(static_cast<unsigned char>(c.s[c.p])) || c.s[c.p] == '.'))
        c.p++;

    if (c.p < c.end && (c.s[c.p] == 'e' || c.s[c.p] == 'E')) {
        size_t q = c.p + 1;
        if (q < c.end && (c.s[q] == '+' || c.s[q] == '-'))
            q++;

        if (q < c.end && std::isdigit(static_cast<unsigned char>(c.s[q]))) {
            c.p = q;
            while (c.p < c.end && std::isdigit(static_cast<unsigned char>(c.s[c.p])))
                c.p++;
        }
    }

    const std::string token(c.s.substr(start, c.p - start));
    return std::strtod(token.c_str(), nullptr);
}

/// Parse uppercase STEP identifier at cursor.
static std::string parse_ident(Cursor& c) {
    const size_t start = c.p;
    while (c.p < c.end && isident(c.s[c.p]))
        c.p++;

    return std::string(c.s.substr(start, c.p - start));
}

/// Parse single-quoted STEP string, unescaping doubled single quotes.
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

static StepParam parse_param(Cursor& c, int depth);

/// Parse parenthesized comma-separated STEP parameter list at nesting depth.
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

/// Iteratively skip balanced parenthesized list exceeding MAX_DEPTH.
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

/// Parse one STEP parameter value at nesting depth.
static StepParam parse_param(Cursor& c, int depth) {
    skip_ws(c);
    StepParam r;
    if (c.p >= c.end)
        return r;

    const char ch = c.s[c.p];
    const unsigned char uch = static_cast<unsigned char>(ch);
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
    } else if (std::isdigit(uch) || ch == '-' || ch == '+') {
        r.tag = StepTag::Num;
        r.num = parse_number(c);
    } else if (std::isupper(uch)) {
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

/// Parse one TYPE(params) sub-entity record.
static StepSubEntity parse_sub_entity(Cursor& c) {
    StepSubEntity sub;
    sub.type = parse_ident(c);
    skip_ws(c);
    if (c.p < c.end && c.s[c.p] == '(')
        sub.params = parse_params(c, 0);

    return sub;
}

/// Advance cursor past next semicolon outside quoted strings.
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

/// Populate StepFile sf from entity instances inside STEP DATA sections.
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
                if (c.p >= c.end || !std::isupper(static_cast<unsigned char>(c.s[c.p])))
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

/// Strip slash-star block comments outside single-quoted STEP strings.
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

int first_ref(const std::vector<StepParam>& params) {
    for (const StepParam& p : params) {
        if (p.tag == StepTag::Ref)
            return p.ref_id;
    }

    return -1;
}

std::vector<int> all_refs(const std::vector<StepParam>& params) {
    std::vector<int> out;
    for (const StepParam& p : params) {
        if (p.tag == StepTag::Ref)
            out.push_back(p.ref_id);
    }

    return out;
}

std::vector<int> list_refs(const std::vector<StepParam>& params) {
    std::vector<int> out;
    for (const StepParam& p : params) {
        for (int ref : all_refs(p.list))
            out.push_back(ref);
    }

    return out;
}

std::vector<double> nums(const std::vector<StepParam>& params) {
    std::vector<double> out;
    for (const StepParam& p : params) {
        if (p.tag == StepTag::Num)
            out.push_back(p.num);
    }

    return out;
}

/// Extract numeric elements of list parameter p rounded toward zero as ints.
static std::vector<int> int_list(const StepParam& p) {
    std::vector<int> out;
    for (double v : nums(p.list))
        out.push_back(static_cast<int>(v));

    return out;
}

std::vector<double> dbl_list(const StepParam& p) {
    return nums(p.list);
}

std::vector<std::vector<double>> dbl_list_list(const StepParam& p) {
    std::vector<std::vector<double>> out;
    for (const StepParam& row : p.list)
        out.push_back(dbl_list(row));

    return out;
}

/// Extract entity reference rows from a list-of-lists parameter p.
static std::vector<std::vector<int>> ref_list_list(const StepParam& p) {
    std::vector<std::vector<int>> out;
    for (const StepParam& row : p.list)
        out.push_back(all_refs(row.list));

    return out;
}

std::vector<double> coords(const std::vector<StepParam>& params) {
    for (const StepParam& p : params) {
        const std::vector<double> out = dbl_list(p);
        if (!out.empty())
            return out;
    }

    return {};
}

bool last_flag(const std::vector<StepParam>& params, bool fallback) {
    bool out = fallback;
    for (const StepParam& p : params) {
        if (p.tag == StepTag::Enum)
            out = p.str == "T";
    }

    return out;
}

/// Synthesize knot multiplicities and values implied by uniform or Bezier subtypes.
static std::pair<std::vector<int>, std::vector<double>> implicit_knots(
    const StepEntity& e,
    const std::string& kind,
    int degree,
    int n
) {
    std::vector<int> mults;
    std::vector<double> knots;

    if (e.has("UNIFORM_" + kind)) {
        for (int i = 0; i < n + degree + 1; i++) {
            mults.push_back(1);
            knots.push_back(static_cast<double>(i - degree));
        }
    } else if (e.has("QUASI_UNIFORM_" + kind) || e.has("BEZIER_" + kind)) {
        int spans = n - degree;
        if (e.has("BEZIER_" + kind))
            spans = 1;

        for (int i = 0; i <= spans; i++) {
            int mult = 1;
            if (i == 0 || i == spans)
                mult = degree + 1;
            mults.push_back(mult);
            knots.push_back(static_cast<double>(i));
        }
    }

    return {mults, knots};
}

std::optional<CurveParams> curve_params(const StepEntity& e) {
    const StepSubEntity* bsc = e.find("B_SPLINE_CURVE_WITH_KNOTS");
    const StepSubEntity* base = e.find("B_SPLINE_CURVE");
    CurveParams cp;

    if (bsc == nullptr) {
        const StepSubEntity* simple = base;
        if (simple == nullptr)
            simple = e.find("QUASI_UNIFORM_CURVE");
        if (simple == nullptr)
            simple = e.find("BEZIER_CURVE");
        if (simple == nullptr)
            simple = e.find("UNIFORM_CURVE");

        size_t at = 1;
        if (base != nullptr)
            at = 0;
        if (simple == nullptr || simple->params.size() < at + 2)
            return std::nullopt;

        cp.degree = static_cast<int>(simple->params[at].num);
        cp.pt_refs = all_refs(simple->params[at + 1].list);
        std::tie(cp.mults, cp.knots) = implicit_knots(
            e,
            "CURVE",
            cp.degree,
            static_cast<int>(cp.pt_refs.size())
        );
    } else if (base == nullptr) {
        const std::vector<StepParam>& pp = bsc->params;
        if (pp.size() < 8)
            return std::nullopt;

        cp.degree = static_cast<int>(pp[1].num);
        cp.pt_refs = all_refs(pp[2].list);
        cp.mults = int_list(pp[6]);
        cp.knots = dbl_list(pp[7]);
    } else {
        const std::vector<StepParam>& bp = base->params;
        const std::vector<StepParam>& kp = bsc->params;
        if (bp.size() < 2 || kp.size() < 2)
            return std::nullopt;

        cp.degree = static_cast<int>(bp[0].num);
        cp.pt_refs = all_refs(bp[1].list);
        cp.mults = int_list(kp[0]);
        cp.knots = dbl_list(kp[1]);
    }

    if (cp.pt_refs.empty() || cp.mults.empty() || cp.knots.empty())
        return std::nullopt;

    return cp;
}

/// Populate SurfaceParams sp from an implicit-knot B-spline surface entity e.
static bool fill_implicit_surface_params(
    const StepEntity& e,
    const StepSubEntity* base,
    SurfaceParams& sp
) {
    const StepSubEntity* simple = base;
    if (simple == nullptr)
        simple = e.find("QUASI_UNIFORM_SURFACE");
    if (simple == nullptr)
        simple = e.find("BEZIER_SURFACE");
    if (simple == nullptr)
        simple = e.find("UNIFORM_SURFACE");

    size_t at = 1;
    if (base != nullptr)
        at = 0;
    if (simple == nullptr || simple->params.size() < at + 3)
        return false;

    sp.u_deg = static_cast<int>(simple->params[at].num);
    sp.v_deg = static_cast<int>(simple->params[at + 1].num);
    sp.ctrl_pts = ref_list_list(simple->params[at + 2]);
    if (sp.ctrl_pts.empty())
        return false;

    std::tie(sp.u_mults, sp.u_knots) = implicit_knots(
        e,
        "SURFACE",
        sp.u_deg,
        static_cast<int>(sp.ctrl_pts.size())
    );
    std::tie(sp.v_mults, sp.v_knots) = implicit_knots(
        e,
        "SURFACE",
        sp.v_deg,
        static_cast<int>(sp.ctrl_pts[0].size())
    );
    return true;
}

std::optional<SurfaceParams> surface_params(const StepEntity& e) {
    const StepSubEntity* bss = e.find("B_SPLINE_SURFACE_WITH_KNOTS");
    const StepSubEntity* base = e.find("B_SPLINE_SURFACE");
    SurfaceParams sp;

    if (bss == nullptr) {
        if (!fill_implicit_surface_params(e, base, sp))
            return std::nullopt;
    } else if (base == nullptr) {
        const std::vector<StepParam>& pp = bss->params;
        if (pp.size() < 12)
            return std::nullopt;

        sp.u_deg = static_cast<int>(pp[1].num);
        sp.v_deg = static_cast<int>(pp[2].num);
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

        sp.u_deg = static_cast<int>(bp[0].num);
        sp.v_deg = static_cast<int>(bp[1].num);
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
// Knot utilities and entity census
// ═══════════════════════════════════════════════════════════════════════════

std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults) {
    std::vector<double> flat;
    for (size_t i = 0; i < vals.size() && i < mults.size(); i++) {
        for (int j = 0; j < mults[i]; j++)
            flat.push_back(vals[i]);
    }

    return flat;
}

std::vector<double> internal_from_full(const std::vector<double>& full) {
    if (full.size() < 2)
        return full;

    return std::vector<double>(full.begin() + 1, full.end() - 1);
}

std::map<std::string, int> read_file_step_entity_counts(const std::string& filepath) {
    std::map<std::string, int> counts;
    const StepFile sf = parse_step_file(filepath);

    for (const std::pair<const int, StepEntity>& kv : sf.entities) {
        std::string type;
        for (const StepSubEntity& part : kv.second.parts) {
            if (!type.empty())
                type += "+";
            type += part.type;
        }
        counts[type]++;
    }

    return counts;
}

}
