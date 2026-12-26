#include "brep.h"
#include "brep_area.h"
#include "brep_measure.h"
#include "file_step.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>
#ifdef SCORE_BOP
#include "bop.h"
#endif
#if __has_include("brep_check.h")
#include "brep_check.h"
#endif
#ifndef SCORE_OP
#include "brep_boolean.h"
#define SCORE_OP laika_cpp::brep_boolean::Operation
#endif

using namespace laika_cpp;

static std::string cached_path;
static std::vector<BRep> cached_breps;

static double since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

static std::string clean(std::string m) {
    for (char& c : m) if (c == '\n' || c == '\r' || c == '\t') c = ' ';
    if (m.size() > 300) m.resize(300);
    return m;
}

static BRep largest(const std::vector<BRep>& breps) {
    if (breps.empty()) throw std::runtime_error("STEP file holds no BRep");
    if (breps.size() == 1) return breps[0];
    bool has_solid = false;
    for (const BRep& x : breps) if (!x.m_solids.empty()) { has_solid = true; break; }
    std::size_t best = 0;
    double best_volume = -1.0;
    for (std::size_t i = 0; i < breps.size(); ++i) {
        if (has_solid && breps[i].m_solids.empty()) continue;
        double v = std::nan("");
        try { v = std::abs(breps[i].volume()); } catch (...) {}
        if (!std::isfinite(v)) {
            double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
            for (const BRepVertex& p : breps[i].m_vertices)
                for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p.point[k]); hi[k] = std::max(hi[k], p.point[k]); }
            v = breps[i].m_vertices.empty() ? 0.0 : (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]);
        }
        if (v > best_volume) { best_volume = v; best = i; }
    }
    return breps[best];
}

static BRep load_step(const std::string& path, int index) {
    if (path != cached_path) {
        cached_breps = file_step::read_file_step_breps(path);
        cached_path = path;
    }
    if (index < 0) return largest(cached_breps);
    if (static_cast<std::size_t>(index) >= cached_breps.size())
        throw std::runtime_error("STEP index out of range");
    return cached_breps[static_cast<std::size_t>(index)];
}

static std::string surface_kinds(const BRep& b) {
    int counts[8] = {};
    for (const auto& f : b.m_faces) {
        int k = static_cast<int>(b.m_surfaces[static_cast<std::size_t>(f.surface_index)].kind());
        if (k >= 0 && k < 8) ++counts[k];
    }
    std::string r;
    const char* names[] = {"N", "P", "Cy", "Co", "S", "T", "Rev", "Ext"};
    for (int i = 0; i < 8; ++i)
        if (counts[i] > 0) {
            if (!r.empty()) r += ",";
            r += names[i];
            r += std::to_string(counts[i]);
        }
    return r;
}

static double max_tolerance(const BRep& b) {
    double t = 0.0;
    for (const auto& v : b.m_vertices) t = std::max(t, v.tolerance);
    for (const auto& e : b.m_edges) t = std::max(t, e.tolerance);
    for (const auto& f : b.m_faces) t = std::max(t, f.tolerance);
    return t;
}

static void bbox(const BRep& b, double lo[3], double hi[3]) {
    lo[0] = lo[1] = lo[2] = 1e300;
    hi[0] = hi[1] = hi[2] = -1e300;
    for (const auto& v : b.m_vertices)
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], v.point[d]);
            hi[d] = std::max(hi[d], v.point[d]);
        }
}

static double mesh_area(const BRep& b, const double lo[3], const double hi[3]) {
    try {
        double a = b.mesh().area();
        if (std::isfinite(a) && a > 0.0) return a;
    } catch (...) {}
    double dx = hi[0] - lo[0], dy = hi[1] - lo[1], dz = hi[2] - lo[2];
    return 2.0 * (dx * dy + dy * dz + dz * dx);
}

#if __has_include("brep_check.h")
static std::pair<bool, bool> valid_and_solid(const BRep& r, const brep_check::Report& chk) {
    using S = brep_check::Status;
    const auto solid_ok = [](const brep_check::Issue& i) {
        return i.status == S::SolidInsideOut || i.status == S::LoopOrientation || i.status == S::SameParameter
            || i.status == S::EdgeOffPCurve || i.status == S::VertexOffEdge || i.status == S::EdgeWithoutPCurve;
    };
    const bool valid = !r.m_faces.empty() && std::all_of(chk.issues.begin(), chk.issues.end(), [&](const brep_check::Issue& i) {
        return solid_ok(i) || i.status == S::EdgeUses || i.status == S::ShellOpen || i.status == S::ShellNotOrientable;
    });
    const bool solid = !r.m_solids.empty() && !r.m_faces.empty() && std::all_of(chk.issues.begin(), chk.issues.end(), solid_ok);
    return {valid, solid};
}
#endif

static Xform parse_xform(const std::string& s) {
    if (s == "none") return Xform::identity();
    Xform x = Xform::identity();
    std::istringstream ss(s);
    std::string token;
    while (std::getline(ss, token, '|')) {
        if (token.empty()) continue;
        char k = token[0];
        std::string args = token.substr(2);
        std::vector<double> v;
        std::istringstream as(args);
        std::string num;
        while (std::getline(as, num, ',')) v.push_back(std::stod(num));
        if (k == 't') x = Xform::translation(v[0], v[1], v[2]) * x;
        else if (k == 's') x = Xform::scale_uniform(Point(0, 0, 0), v[0]) * x;
        else if (k == 'r') {
            Xform rot = Xform::rotation(Vector(v[0], v[1], v[2]), v[3], true);
            if (v.size() >= 7)
                rot = Xform::translation(v[4], v[5], v[6]) * rot * Xform::translation(-v[4], -v[5], -v[6]);
            x = rot * x;
        } else if (k == 'm' && v.size() >= 12) {
            Xform xm = Xform::identity();
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 4; ++c) xm(r, c) = v[static_cast<std::size_t>(r * 4 + c)];
            x = xm * x;
        }
    }
    return x;
}

static std::pair<double, double> measure_volume(const BRep& r) {
    if (r.face_count() == 0) return {0.0, 0.0};
#ifdef SCORE_CLOSURE
    bool use_per_solid = r.m_solids.size() > 1;
#if __has_include("brep_check.h")
    if (!use_per_solid && !r.m_solids.empty()) {
        const double sv = brep_check::solid_volume(r);
        double lo[3], hi[3];
        bbox(r, lo, hi);
        const double bv = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]);
        if (std::isfinite(sv) && bv > 0.0 && std::abs(sv) < 1e-3 * bv)
            use_per_solid = true;
    }
#endif
    if (!use_per_solid) {
        try {
            auto vc = brep_measure::volume_closure(r, 1e-5);
            return {vc.value, vc.closure_error};
        } catch (...) {}
    }
    if (!r.m_solids.empty()) {
        try {
            double v = 0.0, c = 0.0;
            for (std::size_t i = 0; i < r.m_solids.size(); ++i) {
                auto vc = brep_measure::solid_volume_closure(r, static_cast<int>(i), 1e-3);
                v += vc.value;
                c += vc.closure_error;
            }
            if (std::isfinite(v)) return {v, c};
        } catch (...) {}
    }
    try {
        auto vc = brep_measure::volume_closure(r, 1e-3);
        return {vc.value, vc.closure_error};
    } catch (...) {}
#else
    try { return {r.volume_exact(), 0.0}; } catch (...) {}
#endif
    return {std::nan(""), std::nan("")};
}

static void run_query(const std::string& line) {
    std::istringstream in(line);
    std::string cmd;
    in >> cmd;

    if (cmd == "INFO") {
        std::string path;
        int index = -1;
        in >> path >> index;
        try {
            BRep b = load_step(path, index);
            auto [vol, closure] = measure_volume(b);
            double lo[3], hi[3];
            bbox(b, lo, hi);
            double diag = std::sqrt((hi[0]-lo[0])*(hi[0]-lo[0]) + (hi[1]-lo[1])*(hi[1]-lo[1]) + (hi[2]-lo[2])*(hi[2]-lo[2]));
            double cx = 0.5 * (lo[0] + hi[0]), cy = 0.5 * (lo[1] + hi[1]), cz = 0.5 * (lo[2] + hi[2]);
            double mt = max_tolerance(b);
            double area = mesh_area(b, lo, hi);
            std::string kinds = surface_kinds(b);
            bool valid = false, solid = false;
#if __has_include("brep_check.h")
            std::tie(valid, solid) = valid_and_solid(b, brep_check::check(b));
#else
            try { valid = b.is_valid(); } catch (...) {}
            try { solid = b.is_solid(); } catch (...) {}
#endif
            std::cout << "INFO\tok\t" << b.face_count() << "\t" << b.edge_count() << "\t" << b.vertex_count()
                      << "\t" << vol << "\t" << closure << "\t" << mt << "\t" << area << "\t" << diag
                      << "\t" << cx << "\t" << cy << "\t" << cz << "\t" << valid << "\t" << solid
                      << "\t" << kinds << "\n" << std::flush;
        } catch (const std::exception& e) {
            std::cout << "INFO\tFAIL\t" << clean(e.what()) << "\n" << std::flush;
        }
        return;
    }

    if (cmd == "SHADOW") {
        // SHADOW <path> <index> <sx> <sy> <sz> <fuzzy>: for a copy of the part moved by s, from our own mesh of the part, face by face:
        // J, the integral of |n.e| over its boundary for e = s/|s| (twice its shadow along e, more where a line along e crosses the
        // boundary more than twice); the slab, the integral of |n.s|, twice the part a-b and b-a each leave to first order in |s|; and the
        // slab lost, that integral over the facets that stand less than twice their face's tolerance and the fuzzy value off their copy,
        // each at least 1e-7 as the boolean takes them, which it may take for one face. Then the mesh's area and the largest tolerance of
        // the faces, edges and vertices.
        //
        // |n.s| over a facet is the mean of it at the facet's corners, from the normals of the surface the mesh holds there, where each
        // of them stands within 30 degrees of the facet's own normal, either way; else it is the facet's own. A facet of a coarse mesh leans off its
        // surface: over a face that runs along s its own normal gives a slab the face does not leave (NC_TURN, a cylinder 635 long:
        // 0.0499 where the face leaves 6e-6). A corner where the surface has no normal holds any (dcae13ba, the apex of a cone fanned
        // from it: 0.0265 where the face leaves 0.0153). Where the mesh of a face covers more than the face's own area, the face's slab
        // is taken down in proportion (00228305_chamfer_10: a torus face of 95.2 meshed over 6607). Against OCCT's fine mesh this reads
        // 0.988 to 0.9994 of the first order on the parts above and fillet_8, c1ec52b0, 1de4b2a4 and screw.
        std::string path;
        int index = -1;
        double s[3] = {0.0, 0.0, 0.0}, fuzzy = 0.0;
        in >> path >> index >> s[0] >> s[1] >> s[2] >> fuzzy;
        try {
            const BRep b = load_step(path, index);
            const double d = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
            if (!(d > 0.0) || !(fuzzy >= 0.0)) throw std::runtime_error("SHADOW needs a shift and a fuzzy value");
            const std::vector<Mesh> meshes = b.face_meshes();
            if (meshes.size() != b.m_faces.size()) throw std::runtime_error("SHADOW needs a mesh of each face");
            // The area of each face, integrated on its surface, once a part (-1 where it cannot be).
            static std::string exact_of;
            static std::vector<double> exact;
            if (exact_of != path + "#" + std::to_string(index) || exact.size() != b.m_faces.size()) {
                exact.assign(b.m_faces.size(), -1.0);
                for (size_t fi = 0; fi < b.m_faces.size(); ++fi) {
                    try {
                        exact[fi] = brep_area::face(b, static_cast<int>(fi), 1e-6);
                    } catch (const std::exception&) {
                    }
                }
                exact_of = path + "#" + std::to_string(index);
            }
            const double agree = std::cos(30.0 * 3.14159265358979323846 / 180.0);
            double J = 0.0, slab = 0.0, lost = 0.0, area = 0.0;
            for (size_t fi = 0; fi < meshes.size(); ++fi) {
                const double band = 2.0 * std::max(b.m_faces[fi].tolerance, 1e-7) + std::max(fuzzy, 1e-7);
                double face_slab = 0.0, face_lost = 0.0, face_area = 0.0;
                for (const size_t f : meshes[fi].faces()) {
                    const std::optional<std::vector<size_t>> v = meshes[fi].face_vertices(f);
                    if (!v || v->size() < 3) continue;
                    // Newell's sum: twice the vector area of the polygon.
                    double w[3] = {0.0, 0.0, 0.0};
                    for (size_t i = 0; i < v->size(); ++i) {
                        const std::optional<Point> p = meshes[fi].vertex_point((*v)[i]), q = meshes[fi].vertex_point((*v)[(i + 1) % v->size()]);
                        if (!p || !q) continue;
                        w[0] += ((*p)[1] - (*q)[1]) * ((*p)[2] + (*q)[2]);
                        w[1] += ((*p)[2] - (*q)[2]) * ((*p)[0] + (*q)[0]);
                        w[2] += ((*p)[0] - (*q)[0]) * ((*p)[1] + (*q)[1]);
                    }
                    const double n = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
                    if (!(n > 0.0)) continue;
                    double ns = 0.0;
                    bool corners = true;
                    for (const size_t key : *v) {
                        const std::optional<std::array<double, 3>> nv = meshes[fi].vertex.at(key).normal();
                        const double l = nv ? std::sqrt((*nv)[0] * (*nv)[0] + (*nv)[1] * (*nv)[1] + (*nv)[2] * (*nv)[2]) : 0.0;
                        if (!(l > 0.0) || std::abs((*nv)[0] * w[0] + (*nv)[1] * w[1] + (*nv)[2] * w[2]) < agree * l * n) {
                            corners = false;
                            break;
                        }
                        ns += std::abs((*nv)[0] * s[0] + (*nv)[1] * s[1] + (*nv)[2] * s[2]) / l;
                    }
                    ns = corners ? ns / static_cast<double>(v->size()) : std::abs(w[0] * s[0] + w[1] * s[1] + w[2] * s[2]) / n;
                    face_slab += 0.5 * ns * n;
                    if (ns <= band) face_lost += 0.5 * ns * n;
                    face_area += 0.5 * n;
                }
                const double down = exact[fi] > 0.0 && face_area > exact[fi] ? exact[fi] / face_area : 1.0;
                J += down * face_slab / d;
                slab += down * face_slab;
                lost += down * face_lost;
                area += face_area;
            }
            double tol[3] = {0.0, 0.0, 0.0};
            for (const auto& f : b.m_faces) tol[0] = std::max(tol[0], f.tolerance);
            for (const auto& x : b.m_edges) tol[1] = std::max(tol[1], x.tolerance);
            for (const auto& x : b.m_vertices) tol[2] = std::max(tol[2], x.tolerance);
            std::cout << "SHADOW\tok\t" << J << "\t" << slab << "\t" << lost << "\t" << area << "\t" << tol[0] << "\t" << tol[1] << "\t" << tol[2] << "\n" << std::flush;
        } catch (const std::exception& e) {
            std::cout << "SHADOW\tFAIL\t" << clean(e.what()) << "\n" << std::flush;
        }
        return;
    }

    if (cmd == "BOOL") {
        std::string path;
        int index = -1;
        std::string xform_a, xform_b, op;
        double fuzzy = 0.0;
        in >> path >> index >> xform_a >> xform_b >> op >> fuzzy;

        auto t0 = std::chrono::steady_clock::now();
        try {
            BRep a = load_step(path, index);
            BRep b = a;
            a.transform(parse_xform(xform_a));
            b.transform(parse_xform(xform_b));

            using O = SCORE_OP;
            const O o = op == "intersection" ? O::Intersection : op == "union" ? O::Union : op == "xor" ? O::Xor : O::Difference;
            const BRep& first = op == "b-a" ? b : a;
            const BRep& second = op == "b-a" ? a : b;

            t0 = std::chrono::steady_clock::now();
#ifdef SCORE_BOP
            bop::Report report;
            BRep r = bop::apply(first, second, o, fuzzy, &report);
            double secs = since(t0);

            std::string notes;
            std::vector<std::string> seen;
            for (const std::string& note : report.log)
                if (std::find(seen.begin(), seen.end(), note) == seen.end()) { seen.push_back(note); notes += (notes.empty() ? "" : "; ") + note; }
            // the further attempts an accepted result came from close the free text: "attempts: cuts mended"
            if constexpr (requires { report.attempts; })
                for (std::size_t i = 0; i < report.attempts.size(); ++i) notes += (i ? ", " : (notes.empty() ? "attempts: " : "; attempts: ")) + report.attempts[i];

            bool valid = false, solid = false;
#if __has_include("brep_check.h")
            brep_check::Report chk = brep_check::check(r);
            std::tie(valid, solid) = valid_and_solid(r, chk);
            notes = "check: " + chk.summary() + (notes.empty() ? "" : "; " + notes);
#else
            try { valid = r.is_valid(); } catch (...) {}
            try { solid = r.is_solid(); } catch (...) {}
#endif
            if constexpr (requires { report.failure; })
                if (!report.failure.empty()) {
                    std::cout << "BOOL\tFAIL\t" << secs << "\t" << r.face_count() << "\t" << r.edge_count() << "\t" << r.vertex_count()
                              << "\t" << valid << "\t" << solid << "\tnan\tnan\t0\tbop: " << clean(report.failure)
                              << (notes.empty() ? "" : "; " + clean(notes)) << "\n" << std::flush;
                    return;
                }

            auto [vol, closure] = measure_volume(r);
            double mt = max_tolerance(r);
            std::cout << "BOOL\tok\t" << secs << "\t" << r.face_count() << "\t" << r.edge_count() << "\t" << r.vertex_count()
                      << "\t" << valid << "\t" << solid << "\t" << vol << "\t" << closure << "\t" << mt << "\t" << clean(notes) << "\n" << std::flush;
#else
            BRep r = brep_boolean::apply(first, second, o, fuzzy);
            double secs = since(t0);
            bool valid = false, solid = false;
#if __has_include("brep_check.h")
            brep_check::Report chk = brep_check::check(r);
            std::tie(valid, solid) = valid_and_solid(r, chk);
            std::string notes = "check: " + chk.summary();
#else
            try { valid = r.is_valid(); } catch (...) {}
            try { solid = r.is_solid(); } catch (...) {}
            std::string notes;
#endif
            auto [vol, closure] = measure_volume(r);
            std::cout << "BOOL\tok\t" << secs << "\t" << r.face_count() << "\t" << r.edge_count() << "\t" << r.vertex_count()
                      << "\t" << valid << "\t" << solid << "\t" << vol << "\t" << closure << "\t" << max_tolerance(r) << "\t" << clean(notes) << "\n" << std::flush;
#endif
        } catch (const std::exception& e) {
            std::cout << "BOOL\tFAIL\t" << since(t0) << "\t0\t0\t0\t0\t0\tnan\tnan\t0\t" << clean(e.what()) << "\n" << std::flush;
        } catch (...) {
            std::cout << "BOOL\tFAIL\t" << since(t0) << "\t0\t0\t0\t0\t0\tnan\tnan\t0\tunknown_exception\n" << std::flush;
        }
        return;
    }

    std::cout << "ERROR\tunknown command: " << cmd << "\n" << std::flush;
}

int main(int argc, char** argv) {
    std::cout.precision(17);
    if (argc == 2 && std::string(argv[1]) == "batch") {
        std::string line;
        while (std::getline(std::cin, line)) {
            if (line.empty()) continue;
            try {
                run_query(line);
            } catch (const std::exception& e) {
                std::cout << "ERROR\t" << clean(e.what()) << "\n" << std::flush;
            }
            std::cout << "BATCH_DONE\n" << std::flush;
        }
        return 0;
    }
    std::cerr << "usage: robust_drv batch\n";
    return 2;
}
