// one <specA> <specB> <op> <tol> [out.step]: the boolean with its whole report
#define main drv_main
#include "../score/score_drv.cpp"
#undef main
#include "bop.h"
#include "bop_ds.h"
#include <map>
int main(int argc, char** argv) {
    std::cout.precision(12);
    const BRep a0 = build(argv[1]), b0 = build(argv[2]);
    const std::string op = argv[3];
    const double tol = std::stod(argv[4]);
    const bool nurbs = std::getenv("NURBS");
    const BRep a = nurbs ? a0.as_nurbs(false) : a0, b = nurbs ? b0.as_nurbs(false) : b0;
    using O = bop::Operation;
    const O o = op == "intersection" ? O::Intersection : op == "union" ? O::Union : op == "xor" ? O::Xor : O::Difference;
    bop::Report rep;
    const auto t0 = std::chrono::steady_clock::now();
    const BRep r = bop::apply(op == "b-a" ? b : a, op == "b-a" ? a : b, o, tol, &rep);
    std::cout << "time " << since(t0) << " s\n";
    std::map<std::string, int> log;
    std::vector<std::string> order;
    for (const std::string& l : rep.log) if (!log[l]++) order.push_back(l);
    for (const std::string& l : order) std::cout << log[l] << " LOG " << l << "\n";
    std::cout << "FAILURE " << rep.failure << "\nSOLID " << rep.solid << " faces " << r.face_count() << " edges " << r.edge_count() << " vertices " << r.vertex_count() << "\n";
    std::cout << "CHECK " << brep_check::check(r).summary() << "\n";
    for (int n : {64, 256}) if (std::getenv("SAMPLES")) { brep_check::Options o; o.samples = n; std::cout << "CHECK@" << n << " " << brep_check::check(r, o).summary() << "\n"; }
    double closure = 0;
    try { std::cout << "VOLUME " << volume_text(r, closure) << " closure " << closure << "\n"; } catch (const std::exception& e) { std::cout << "VOLUME throws " << e.what() << "\n"; }
    if (const char* lim = std::getenv("EDGES")) {
        const double limit = atof(lim);
        for (int ei = 0; ei < r.edge_count(); ++ei) {
            const BRepEdge& e = r.m_edges[ei];
            if (e.tolerance < limit || e.curve_3d_index < 0) continue;
            const bop::Span c = bop::edge_span(r, ei);
            std::cout << "EDGE " << ei << " tol " << e.tolerance << " kind " << (int)c.curve->kind() << " range " << c.t0 << " " << c.t1 << " v " << r.m_vertices[e.start_vertex].point << " -> " << r.m_vertices[e.end_vertex].point << " vtol " << r.m_vertices[e.start_vertex].tolerance << " " << r.m_vertices[e.end_vertex].tolerance;
            if (c.curve->kind() == Curve::Kind::Nurbs) std::cout << " deg " << c.curve->nurbs().degree() << " cv " << c.curve->nurbs().cv_count();
            std::cout << "\n";
            for (const BRepCurveOnSurface& pc : e.pcurves) {
                const Surface& s = r.m_surfaces[pc.surface_index];
                const auto [t0, t1] = r.pcurve_range(pc, false);
                const Curve2d& p = r.m_curves_2d[pc.curve_2d_index];
                double worst = 0, at = 0;
                for (int i = 0; i <= 64; ++i) {
                    const double f = i / 64.0;
                    const Point q = p.point_at(t0 + f * (t1 - t0));
                    const double g = s.point_at(q[0], q[1]).distance(c.at(f));
                    if (g > worst) worst = g, at = f;
                }
                std::cout << "   on surface " << pc.surface_index << " kind " << (int)s.kind() << " pc kind " << (int)p.kind() << " range " << t0 << " " << t1 << " worst gap " << worst << " at " << at << " surface-distance there " << s.closest_point(c.at(at)).distance(c.at(at)) << "\n";
            }
        }
    }
    if (argc > 5) file_step::write_file_step_brep(r, argv[5]);
}
