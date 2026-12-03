#include "bop.h"
#include "brep.h"
#include "brep_measure.h"

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct BbsOp {
    laika_cpp::BRep a, b, r;
    int o;
};
static std::vector<BbsOp> g_bbs_ops;
static bool g_bbs_skip_offset = false;
static void bbs_record(const laika_cpp::BRep& a, const laika_cpp::BRep& b, int o, const laika_cpp::BRep& r) {
    g_bbs_ops.push_back({a, b, r, o});
}

#include "bb_laika_hooked.cpp"

static bool same_shape(const BRep& x, const BRep& y) {
    if (x.face_count() != y.face_count() || x.edge_count() != y.edge_count()) return false;
    auto p = x.vertex_points(), q = y.vertex_points();
    if (p.size() != q.size()) return false;
    for (size_t i = 0; i < p.size(); ++i)
        if (p[i].distance(q[i]) > 1e-12 * (1.0 + std::abs(p[i][0]) + std::abs(p[i][1]) + std::abs(p[i][2]))) return false;
    return true;
}

static void num(std::ostream& o, double v) {
    if (!std::isfinite(v)) v = 0.0;
    o << v;
}

static void pts(std::ostream& o, const std::vector<Point>& p) {
    o << "[";
    for (size_t i = 0; i < p.size(); ++i) {
        if (i) o << ",";
        num(o, p[i][0]), o << ",", num(o, p[i][1]), o << ",", num(o, p[i][2]);
    }
    o << "]";
}

static std::vector<Point> edge_polyline(const BRep& b, int e) {
    std::vector<Point> out;
    const auto& ed = b.m_edges[e];
    if (ed.degenerated || ed.curve_3d_index < 0) return out;
    auto [t0, t1] = b.edge_range(e);
    const int n = 64;
    for (int i = 0; i <= n; ++i) out.push_back(b.m_curves_3d[ed.curve_3d_index].point_at(t0 + (t1 - t0) * i / n));
    return out;
}

static void mesh_json(std::ostream& o, const Mesh& m) {
    auto [p, f] = m.to_vertices_and_faces();
    o << "{\"pos\":";
    pts(o, p);
    o << ",\"idx\":[";
    bool first = true;
    for (const auto& t : f)
        for (size_t k = 2; k < t.size(); ++k) {
            o << (first ? "" : ",") << t[0] << "," << t[k - 1] << "," << t[k];
            first = false;
        }
    o << "]}";
}

// One shape: its faces (mesh or bad), edges, vertices, and whether it is a closed solid with its measures.
static void shape_json(std::ostream& o, const BRep& b) {
    std::vector<Mesh> meshes;
    std::vector<int> bad(b.m_faces.size(), 0);
    std::string why;
    try {
        meshes = b.face_meshes();
    } catch (const std::exception& e) {
        why = e.what();
        meshes.assign(b.m_faces.size(), Mesh());
        for (size_t fi = 0; fi < b.m_faces.size(); ++fi) {
            BRep one = b;
            one.m_faces = {b.m_faces[fi]};
            BRepShell sh;
            sh.faces = {BRepRef{0, b.face_orientation(int(fi))}};
            one.m_shells = {sh};
            one.m_solids.clear();
            try {
                auto fm = one.face_meshes();
                if (!fm.empty() && !fm[0].is_empty()) meshes[fi] = fm[0];
                else bad[fi] = 1;
            } catch (const std::exception&) {
                bad[fi] = 1;
            }
        }
    }
    for (size_t fi = 0; fi < meshes.size() && fi < bad.size(); ++fi)
        if (meshes[fi].is_empty()) bad[fi] = 1;
    o << "{\"faces\":[";
    for (size_t fi = 0; fi < b.m_faces.size(); ++fi) {
        if (fi) o << ",";
        if (bad[fi]) {
            // a face that does not mesh: its wire edges, drawn red
            o << "{\"bad\":1,\"edges\":[";
            bool first = true;
            for (const auto& w : b.m_faces[fi].wires)
                for (const auto& er : b.m_wires[w.index].edges) {
                    auto pl = edge_polyline(b, er.index);
                    if (pl.empty()) continue;
                    o << (first ? "" : ",");
                    pts(o, pl);
                    first = false;
                }
            o << "]}";
        } else
            mesh_json(o, meshes[fi]);
    }
    o << "],\"edges\":[";
    bool first = true;
    for (int e = 0; e < int(b.m_edges.size()); ++e) {
        auto pl = edge_polyline(b, e);
        if (pl.empty()) continue;
        o << (first ? "" : ",");
        pts(o, pl);
        first = false;
    }
    o << "],\"verts\":";
    pts(o, b.vertex_points());
    bool closed = b.face_count() > 0 && b.is_solid();
    o << ",\"counts\":[" << b.face_count() << "," << b.edge_count() << "," << b.vertex_count() << "],\"closed\":" << (closed ? "true" : "false");
    // brep_measure::faces aborts (an exception through a parallel region) when a face does not mesh: not measured then
    if (closed && why.empty()) {
        double area = 0.0;
        for (const auto& fa : brep_measure::faces(b)) area += fa[0];
        o << ",\"volume\":";
        num(o, std::abs(b.volume_exact()));
        o << ",\"area\":";
        num(o, area);
    }
    o << ",\"mesh_error\":" << jstr(why) << "}";
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: bb_shots CASE OUT.json [--skip-offset]" << std::endl;
        return 2;
    }
    std::string id = argv[1];
    g_bbs_skip_offset = argc > 3 && std::string(argv[3]) == "--skip-offset";
    cases_boolean(), cases_primitives(), cases_tangent(), cases_scale_singular_parts(), cases_offset_shell_thicken(), cases_nurbs();
    auto it = CASES.find(id);
    if (it == CASES.end()) {
        std::cerr << "no implementation of " << id << std::endl;
        return 3;
    }
    BRep r;
    std::string error;
    try {
        r = it->second();
    } catch (const std::exception& e) {
        error = e.what();
    }
    std::vector<BRep> inputs;
    std::vector<std::string> labels;
    if (!g_bbs_ops.empty()) {
        // the last operation's operands; an A that is the previous result of the same operation unfolds to its operands
        int k = int(g_bbs_ops.size()) - 1;
        std::vector<BRep> bs;
        bs.push_back(g_bbs_ops[k].b);
        while (k > 0 && g_bbs_ops[k - 1].o == g_bbs_ops[k].o && same_shape(g_bbs_ops[k - 1].r, g_bbs_ops[k].a)) {
            --k;
            bs.push_back(g_bbs_ops[k].b);
        }
        inputs.push_back(g_bbs_ops[k].a);
        for (auto i = bs.rbegin(); i != bs.rend(); ++i)
            if (i->face_count() > 0) inputs.push_back(*i);
    }
    const char* ops[] = {"intersection", "union", "difference", "reverse difference", "xor", "offset"};
    std::ostringstream o;
    o.precision(12);
    o << "{\"case\":" << jstr(id) << ",\"operation\":" << jstr(g_bbs_ops.empty() ? "" : ops[g_bbs_ops.back().o])
      << ",\"failure\":" << jstr(g_failure) << ",\"declined\":" << jstr(g_declined) << ",\"error\":" << jstr(error)
      << ",\"skipped\":" << (g_bbs_skip_offset ? "true" : "false") << ",\"inputs\":[";
    for (size_t i = 0; i < inputs.size(); ++i) {
        if (i) o << ",";
        shape_json(o, inputs[i]);
    }
    o << "],\"result\":";
    if (g_bbs_skip_offset || r.face_count() == 0) o << "null";
    else shape_json(o, r);
    o << "}";
    std::ofstream(argv[2]) << o.str() << "\n";
    return 0;
}
