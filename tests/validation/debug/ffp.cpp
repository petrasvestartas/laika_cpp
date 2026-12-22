// ffp <specA> <specB> <fuzzy> <fa> <fb>: bop_ff::intersect of one face pair
#define main drv_main
#include "../score/score_drv.cpp"
#undef main
#include "bop_ff.h"
int main(int argc, char** argv) {
    std::cout.precision(9);
    const BRep a = build(argv[1]), b = build(argv[2]);
    const int fa = atoi(argv[4]), fb = atoi(argv[5]);
    std::cout << "A" << fa << " kind " << (int)a.m_surfaces[a.m_faces[fa].surface_index].kind() << " B" << fb << " kind " << (int)b.m_surfaces[b.m_faces[fb].surface_index].kind() << "\n";
    const auto t0 = std::chrono::steady_clock::now();
    const bop_ff::Result r = bop_ff::intersect(a, fa, b, fb, atof(argv[3]));
    std::cout << "sd " << r.same_domain << " certified " << r.certified << " curves " << r.curves.size() << " points " << r.points.size() << " s " << since(t0) << "\n";
    for (const auto& c : r.curves) {
        const auto [d0, d1] = c.curve.domain();
        std::cout << "  curve kind " << (int)c.curve.kind() << " range " << d0 << " " << d1 << " len~ " << c.curve.point_at(d0).distance(c.curve.point_at(0.5 * (d0 + d1))) + c.curve.point_at(d1).distance(c.curve.point_at(0.5 * (d0 + d1))) << " tol " << c.tolerance << " closed " << c.closed << " bound " << c.bound[0] << c.bound[1] << "  " << c.curve.point_at(d0) << " -> " << c.curve.point_at(0.5 * (d0 + d1)) << " -> " << c.curve.point_at(d1) << "\n";
    }
    for (const auto& p : r.points) std::cout << "  point " << p.point << " tol " << p.tolerance << "\n";
}
