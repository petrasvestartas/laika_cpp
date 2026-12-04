// chk <spec>: the operand's check, counts, volume
#define main drv_main
#include "../score/score_drv.cpp"
#undef main
#include "brep_classify.h"
int main(int argc, char** argv) {
    std::cout.precision(12);
    const BRep a = build(argv[1]);
    std::cout << "faces " << a.face_count() << " edges " << a.edge_count() << " vertices " << a.vertex_count() << " shells " << a.m_shells.size() << " solids " << a.m_solids.size() << " is_solid " << a.is_solid() << " is_valid " << a.is_valid() << "\n";
    std::cout << "CHECK " << brep_check::check(a).summary() << "\n";
    std::map<int,int> kinds; for (const auto& f : a.m_faces) ++kinds[(int)a.m_surfaces[f.surface_index].kind()];
    for (auto [k, n] : kinds) std::cout << "kind " << k << ": " << n << "  ";
    std::cout << "\n";
    try { brep_classify::Solid s(a.is_nurbs() ? a : a.as_nurbs()); std::cout << "classifier ok\n"; } catch (const std::exception& e) { std::cout << "classifier: " << e.what() << "\n"; }
    double closure = 0;
    try { std::cout << "VOLUME " << volume_text(a, closure) << " closure " << closure << "\n"; } catch (const std::exception& e) { std::cout << "VOLUME throws " << e.what() << "\n"; }
    try { auto t0 = std::chrono::steady_clock::now(); auto m = a.mesh(); std::cout << "mesh ok " << since(t0) << " s\n"; } catch (const std::exception& e) { std::cout << "mesh: " << e.what() << "\n"; }
}
