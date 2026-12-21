// dsd <specA> <specB> [fuzzy]: the filled data structure, comparable with tools/occt_ds.py
#define main drv_main
#include "../score/score_drv.cpp"
#undef main
#include "bop_ds.h"
#include "bop_ff.h"
#include <map>
static const bop::DS* D;
static std::string vs(int v) {
    v = D->real(v);
    const bop::Vertex& x = D->vertices[v];
    std::ostringstream o;
    o.precision(7);
    o << "v" << v << (x.operand < 0 ? "n" : x.operand ? "B" : "A") << "(" << x.point[0] << "," << x.point[1] << "," << x.point[2] << " tol " << x.tolerance;
    if (x.reach > 0) o << " reach " << x.reach;
    if (x.joint) o << " joint";
    o << ")";
    return o.str();
}
static std::string bs(int b) {
    const bop::PaveBlock& x = D->blocks[b];
    std::ostringstream o;
    o << "[b" << b << " ";
    if (x.edge >= 0) o << "AB"[D->edges[x.edge].operand] << "E" << D->edges[x.edge].local; else o << "c" << x.curve;
    o << " " << vs(x.first.vertex) << "->" << vs(x.last.vertex) << " t " << x.first.t << ".." << x.last.t;
    if (x.common >= 0) o << " CB" << x.common;
    o << "]";
    return o.str();
}
int main(int argc, char** argv) {
    std::cout.precision(9);
    const BRep a = build(argv[1]), b = build(argv[2]);
    const double fuzzy = argc > 3 ? atof(argv[3]) : 1e-7;
    const bop::DS ds = bop::fill(a, b, fuzzy);
    D = &ds;
    const auto sd = ds.same_domain_pairs();
    std::cout << "vertices " << ds.vertices.size() << " edges " << ds.edges.size() << " faces " << ds.faces.size() << " blocks " << ds.blocks.size() << " commons " << ds.commons.size() << " curves " << ds.curves.size() << " sd " << sd.size() << "\n";
    for (size_t i = 0; i < ds.faces.size(); ++i) {
        const bop::Face& f = ds.faces[i];
        const Surface& s = ds.face_surface(f);
        int on = 0;
        for (int e : f.edges) on += (int)ds.edges[e].blocks.size();
        std::cout << "FACE " << "AB"[f.operand] << "F" << f.local << " kind " << (int)s.kind() << " tol " << f.tolerance << " box (" << f.box.lo[0] << "," << f.box.lo[1] << "," << f.box.lo[2] << ") (" << f.box.hi[0] << "," << f.box.hi[1] << "," << f.box.hi[2] << ") on " << on << " in " << f.in_blocks.size() << " sc " << f.sc_blocks.size() << " vin " << f.in_vertices.size() << "\n";
    }
    std::map<std::pair<int, int>, std::vector<int>> by;
    for (size_t i = 0; i < ds.curves.size(); ++i) by[{ds.curves[i].face_a, ds.curves[i].face_b}].push_back(i);
    for (const auto& [x, y] : sd) std::cout << "FF AF" << ds.faces[x].local << " BF" << ds.faces[y].local << " tangent\n";
    for (const auto& [k, list] : by) {
        std::cout << "FF AF" << ds.faces[k.first].local << " BF" << ds.faces[k.second].local << " curves " << list.size() << "\n";
        for (int i : list) {
            const bop::Section& c = ds.curves[i];
            const NurbsCurve& w = c.world->nurbs();
            std::cout << "  CURVE c" << i << " deg " << w.degree() << " cv " << w.cv_count() << " len " << w.length() << " tol " << c.tolerance << " range " << w.domain_start() << " " << w.domain_end() << " paves";
            for (const bop::Pave& p : c.paves) std::cout << " " << vs(p.vertex) << "@" << p.t;
            std::cout << " blocks";
            for (size_t b = 0; b < ds.blocks.size(); ++b) if (ds.blocks[b].curve == i) std::cout << " " << bs(b);
            std::cout << "\n";
        }
    }
    for (const bop::Edge& e : ds.edges)
        if (e.blocks.size() > 1 || (e.blocks.size() == 1 && ds.blocks[e.blocks[0]].common >= 0)) {
            std::cout << "SPLIT " << "AB"[e.operand] << "E" << e.local << " " << e.blocks.size();
            for (int b : e.blocks) std::cout << " " << bs(b);
            std::cout << "\n";
        }
    for (const bop::Face& f : ds.faces) {
        if (!f.in_blocks.empty()) { std::cout << "IN " << "AB"[f.operand] << "F" << f.local; for (int b : f.in_blocks) std::cout << " " << bs(b); std::cout << "\n"; }
        if (!f.sc_blocks.empty()) { std::cout << "SC " << "AB"[f.operand] << "F" << f.local; for (int b : f.sc_blocks) std::cout << " " << bs(b); std::cout << "\n"; }
        if (!f.in_vertices.empty()) { std::cout << "VIN " << "AB"[f.operand] << "F" << f.local; for (int v : f.in_vertices) std::cout << " " << vs(v); std::cout << "\n"; }
    }
    std::map<std::string, int> log;
    for (const std::string& l : ds.log) ++log[l.substr(0, 150)];
    for (const auto& [l, n] : log) std::cout << n << " LOG " << l << "\n";
    if (std::getenv("FF"))
        for (int fa = 0; fa < a.face_count(); ++fa)
            for (int fb = 0; fb < b.face_count(); ++fb) {
                if (!ds.faces[ds.face_offset[0] + fa].box.overlaps(ds.faces[ds.face_offset[1] + fb].box)) continue;
                const auto t0 = std::chrono::steady_clock::now();
                const bop_ff::Result r = bop_ff::intersect(a, fa, b, fb, fuzzy);
                std::cout << "ff AF" << fa << " BF" << fb << " sd " << r.same_domain << " curves " << r.curves.size() << " points " << r.points.size() << " s " << since(t0);
                for (const auto& c : r.curves) std::cout << " {" << c.curve.nurbs().point_at_start() << " -> " << c.curve.nurbs().point_at_end() << " tol " << c.tolerance << "}";
                std::cout << "\n";
            }
}
