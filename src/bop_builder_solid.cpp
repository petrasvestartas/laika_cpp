#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_measure.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <tuple>

namespace laika_cpp::bop {

// ═══════════════════════════════════════════════════════════════════════════
// Face subset extraction
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Incremental index remapper copying referenced topology and geometry into a subset BRep.
struct SubsetRemapper {
    const BRep& src; // Source BRep being subsetted.
    BRep dst; // Destination single-shell BRep.
    std::map<int, int> surf_map; // Surface index map.
    std::map<int, int> c3_map; // 3D curve index map.
    std::map<int, int> c2_map; // 2D pcurve index map.
    std::map<int, int> v_map; // Vertex index map.
    std::map<int, int> e_map; // Edge index map.
    std::map<int, int> f_map; // Face index map.

    /// Construct remapper bound to source BRep.
    explicit SubsetRemapper(const BRep& brep) : src(brep) {
    }

    /// Copy or reuse vertex index v in destination BRep.
    int map_vertex(int v) {
        if (v < 0)
            return -1;

        const std::pair<std::map<int, int>::iterator, bool> ins = v_map.emplace(
            v,
            static_cast<int>(dst.m_vertices.size())
        );
        if (ins.second)
            dst.m_vertices.push_back(src.m_vertices[v]);

        return ins.first->second;
    }

    /// Copy or reuse surface index s in destination BRep.
    int map_surface(int s) {
        const std::pair<std::map<int, int>::iterator, bool> ins = surf_map.emplace(
            s,
            static_cast<int>(dst.m_surfaces.size())
        );
        if (ins.second)
            dst.m_surfaces.push_back(src.m_surfaces[s]);

        return ins.first->second;
    }

    /// Copy or reuse 2D curve index c in destination BRep.
    int map_curve_2d(int c) {
        if (c < 0)
            return -1;

        const std::pair<std::map<int, int>::iterator, bool> ins = c2_map.emplace(
            c,
            static_cast<int>(dst.m_curves_2d.size())
        );
        if (ins.second)
            dst.m_curves_2d.push_back(src.m_curves_2d[c]);

        return ins.first->second;
    }

    /// Copy or reuse edge index edge_idx and its active pcurves in destination BRep.
    int map_edge(int edge_idx) {
        const std::pair<std::map<int, int>::iterator, bool> ins = e_map.emplace(
            edge_idx,
            static_cast<int>(dst.m_edges.size())
        );
        if (!ins.second)
            return ins.first->second;

        BRepEdge e = src.m_edges[edge_idx];
        if (e.curve_3d_index >= 0) {
            const std::pair<std::map<int, int>::iterator, bool> cins = c3_map.emplace(
                e.curve_3d_index,
                static_cast<int>(dst.m_curves_3d.size())
            );
            if (cins.second)
                dst.m_curves_3d.push_back(src.m_curves_3d[e.curve_3d_index]);

            e.curve_3d_index = cins.first->second;
        }

        e.start_vertex = map_vertex(e.start_vertex);
        e.end_vertex = map_vertex(e.end_vertex);

        std::vector<BRepCurveOnSurface> pcs;
        for (BRepCurveOnSurface pc : e.pcurves) {
            const std::map<int, int>::const_iterator sit = surf_map.find(pc.surface_index);
            if (sit != surf_map.end()) {
                pc.surface_index = sit->second;
                pc.curve_2d_index = map_curve_2d(pc.curve_2d_index);
                pc.curve_2d_index_2 = map_curve_2d(pc.curve_2d_index_2);
                pcs.push_back(pc);
            }
        }

        e.pcurves = std::move(pcs);
        dst.m_edges.push_back(std::move(e));
        return ins.first->second;
    }
};

/// Append fan triangles from a mesh into out.
void append_mesh_triangles(const Mesh& fm, std::vector<std::array<Point, 3>>& out) {
    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
        fm.to_vertices_and_faces();
    const std::vector<Point>& points = vf.first;
    const std::vector<std::vector<size_t>>& faces = vf.second;
    for (const std::vector<size_t>& face : faces) {
        for (size_t k = 1; k + 1 < face.size(); ++k)
            out.push_back({points[face[0]], points[face[k]], points[face[k + 1]]});
    }
}

}

BRep subset(const BRep& brep, const std::vector<BRepRef>& faces) {
    SubsetRemapper remap(brep);
    for (const BRepRef& face : faces)
        remap.map_surface(brep.m_faces[face.index].surface_index);

    std::vector<BRepRef> refs;
    for (const BRepRef& face : faces) {
        const std::pair<std::map<int, int>::iterator, bool> fins = remap.f_map.emplace(
            face.index,
            remap.dst.face_count()
        );
        if (fins.second) {
            BRepFace f = brep.m_faces[face.index];
            f.surface_index = remap.map_surface(f.surface_index);
            for (BRepRef& wire : f.wires) {
                BRepWire w = brep.m_wires[wire.index];
                for (BRepRef& use : w.edges)
                    use.index = remap.map_edge(use.index);

                wire.index = static_cast<int>(remap.dst.m_wires.size());
                remap.dst.m_wires.push_back(std::move(w));
            }
            remap.dst.m_faces.push_back(std::move(f));
        }
        refs.push_back({fins.first->second, face.orientation});
    }

    const int shell_idx = remap.dst.add_shell(refs);
    remap.dst.add_solid({{shell_idx, BRepOrientation::Forward}});
    return remap.dst;
}

// ═══════════════════════════════════════════════════════════════════════════
// Winding queries
// ═══════════════════════════════════════════════════════════════════════════

std::vector<std::array<Point, 3>> winding_triangles(const BRep& brep) {
    std::vector<std::array<Point, 3>> out;
    if (brep.has_mesh()) {
        append_mesh_triangles(brep.mesh(), out);
    } else {
        for (const Mesh& fm : brep.face_meshes_q(true, 35.0, 0.05))
            append_mesh_triangles(fm, out);
    }

    return out;
}

double winding(const std::vector<std::array<Point, 3>>& triangles, const Point& p) {
    double sum = 0.0;
    for (const std::array<Point, 3>& tri : triangles) {
        const Point& a = tri[0];
        const Point& b = tri[1];
        const Point& c = tri[2];
        const Vector x(a[0] - p[0], a[1] - p[1], a[2] - p[2]);
        const Vector y(b[0] - p[0], b[1] - p[1], b[2] - p[2]);
        const Vector z(c[0] - p[0], c[1] - p[1], c[2] - p[2]);
        const double lx = x.magnitude();
        const double ly = y.magnitude();
        const double lz = z.magnitude();
        const double numerator = x.dot(y.cross(z));
        const double denominator = lx * ly * lz + x.dot(y) * lz + y.dot(z) * lx + z.dot(x) * ly;
        sum += 2.0 * std::atan2(numerator, denominator);
    }

    return sum / (4.0 * std::numbers::pi);
}

double winding(const Mesh& mesh, const Point& p) {
    std::vector<std::array<Point, 3>> triangles;
    append_mesh_triangles(mesh, triangles);
    return winding(triangles, p);
}

// ═══════════════════════════════════════════════════════════════════════════
// Edge radial pairing and shell splitting
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Return true when face use runs reversed relative to the edge direction.
bool use_runs_against(const FaceUse& fu) {
    return brep_compose(fu.face.orientation, fu.use) == BRepOrientation::Reversed;
}

/// Sampled edge-midpoint geometry and inward tangent frame of one face use.
struct EdgeFaceSample {
    Point uv; // Surface UV coordinates at edge midpoint.
    Point on; // 3D surface point at uv.
    Vector su; // First partial derivative dS/du at uv.
    Vector sv; // First partial derivative dS/dv at uv.
    Vector inward; // Unit first-order inward tangent vector perpendicular to axis.
    double angle = 0.0; // Signed angle in (-pi, pi] around axis.
    double height = 0.0; // Transverse offset used to order co-tangent clusters.
    bool against = false; // True when composed face-edge orientation is Reversed.
    int index = 0; // Original index into uses.
};

/// Order edge face samples by increasing primary radial angle around the edge.
struct EdgeAngleOrder {

    /// Return true when sample a precedes sample b in primary radial angle.
    bool operator()(const EdgeFaceSample& a, const EdgeFaceSample& b) const {
        if (a.angle != b.angle)
            return a.angle < b.angle;
        return a.index < b.index;
    }
};

/// Order co-tangent edge face samples by increasing counter-clockwise transverse height.
struct EdgeHeightOrder {

    /// Return true when sample a precedes sample b along transverse direction.
    bool operator()(const EdgeFaceSample& a, const EdgeFaceSample& b) const {
        if (a.height != b.height)
            return a.height < b.height;
        return a.index < b.index;
    }
};

/// Sample exact first-order inward tangent and surface derivatives of fu at edge midpoint.
EdgeFaceSample sample_face_on_edge(
    const BRep& brep,
    int edge,
    const Point& p,
    const Vector& axis,
    const FaceUse& fu,
    int index
) {
    const BRepFace& face = brep.m_faces[fu.face.index];
    const Span pc = pcurve_span(
        brep,
        edge,
        fu.face.index,
        fu.use
    );
    const Surface& s = brep.m_surfaces[face.surface_index];
    EdgeFaceSample sample;
    sample.index = index;
    sample.against = use_runs_against(fu);

    if (pc.curve) {
        sample.uv = pc.at(0.5);
    } else {
        const std::pair<double, double> cp = s.closest_parameters(p);
        sample.uv = Point(cp.first, cp.second, 0.0);
    }

    sample.on = s.point_at(sample.uv[0], sample.uv[1]);
    const std::vector<Vector> d = s.evaluate(sample.uv[0], sample.uv[1], 1);
    if (d.size() >= 3) {
        sample.sv = d[1];
        sample.su = d[2];
    }

    Vector normal = s.normal_at(sample.uv[0], sample.uv[1]);
    if (!normal.normalize_self())
        normal = Vector(0, 0, 0);
    if (fu.face.orientation == BRepOrientation::Reversed)
        normal *= -1.0;

    double sense = 1.0;
    if (sample.against)
        sense = -1.0;

    sample.inward = normal.cross(axis * sense);
    if (!sample.inward.normalize_self())
        sample.inward = Vector(0, 0, 0);

    return sample;
}

/// Evaluate surface point stepped from sample.uv along 3D tangent dir by distance step.
Point step_point_on_surface(
    const Surface& s,
    const EdgeFaceSample& sample,
    const Vector& dir,
    double step
) {
    const double ee = sample.su.dot(sample.su);
    const double ff = sample.su.dot(sample.sv);
    const double gg = sample.sv.dot(sample.sv);
    const double trace = ee + gg;
    const double det = ee * gg - ff * ff;
    if (det > 1e-24 * trace * trace) {
        const Vector delta = dir * step;
        const double bu = delta.dot(sample.su);
        const double bv = delta.dot(sample.sv);
        const double du = (gg * bu - ff * bv) / det;
        const double dv = (ee * bv - ff * bu) / det;
        return s.point_at(sample.uv[0] + du, sample.uv[1] + dv);
    }

    return s.closest_point(sample.on + dir * step);
}

/// Sort samples radially around axis and rotate cyclic order past the widest angular gap.
void sort_and_rotate_samples(std::vector<EdgeFaceSample>& samples, const Vector& axis) {
    const Vector reference = samples[0].inward;
    for (EdgeFaceSample& s : samples) {
        const double y = reference.cross(s.inward).dot(axis);
        const double x = reference.dot(s.inward);
        s.angle = std::atan2(y, x);
    }

    std::sort(samples.begin(), samples.end(), EdgeAngleOrder{});

    const size_t n = samples.size();
    double widest_gap = -1.0;
    size_t start = 0;
    for (size_t i = 0; i < n; ++i) {
        const EdgeFaceSample& cur = samples[i];
        const EdgeFaceSample& nxt = samples[(i + 1) % n];
        double gap = nxt.angle - cur.angle;
        if (i + 1 == n)
            gap += 2.0 * std::numbers::pi;
        if (gap > widest_gap) {
            widest_gap = gap;
            start = (i + 1) % n;
        }
    }

    if (start > 0) {
        const std::ptrdiff_t offset = static_cast<std::ptrdiff_t>(start);
        std::rotate(samples.begin(), samples.begin() + offset, samples.end());
    }
}

/// Return true when two adjacent inward vectors belong to one co-tangent cluster.
bool cotangent_pair(const EdgeFaceSample& a, const EdgeFaceSample& b, const Vector& axis) {
    if (a.inward.dot(b.inward) < 1.0 - 5e-9)
        return false;

    return std::abs(a.inward.cross(b.inward).dot(axis)) <= 1e-4;
}

/// Order co-tangent clusters by exact stepped surface offset along axis x inward.
void refine_cotangent_clusters(
    const BRep& brep,
    const Point& p,
    const Vector& axis,
    double step,
    const std::vector<FaceUse>& uses,
    std::vector<EdgeFaceSample>& samples
) {
    const size_t n = samples.size();
    size_t start = 0;
    while (start < n) {
        size_t end = start + 1;
        while (end < n && cotangent_pair(samples[start], samples[end], axis))
            ++end;

        if (end - start >= 2) {
            Vector dir(0, 0, 0);
            for (size_t k = start; k < end; ++k)
                dir += samples[k].inward;

            if (dir.normalize_self()) {
                const Vector transverse = axis.cross(dir);
                for (size_t k = start; k < end; ++k) {
                    const int fi = uses[samples[k].index].face.index;
                    const Surface& s = brep.m_surfaces[brep.m_faces[fi].surface_index];
                    const Point q = step_point_on_surface(
                        s,
                        samples[k],
                        dir,
                        step
                    );
                    samples[k].height = (q - p).dot(transverse);
                }
                std::sort(
                    samples.begin() + static_cast<ptrdiff_t>(start),
                    samples.begin() + static_cast<ptrdiff_t>(end),
                    EdgeHeightOrder{}
                );
            }
        }
        start = end;
    }
}

/// Return true when oriented edge uses in cut have equal forward and reversed counts.
bool cut_balanced(
    const std::vector<BRepRef>& faces,
    const std::vector<std::pair<int, BRepOrientation>>& cut
) {
    int balance = 0;
    for (const std::pair<int, BRepOrientation>& entry : cut) {
        const BRepOrientation composed = brep_compose(
            faces[entry.first].orientation,
            entry.second
        );
        if (composed == BRepOrientation::Reversed)
            --balance;
        else
            ++balance;
    }

    return balance == 0;
}

/// Follow union-find parent pointers with path halving.
int find_root(std::vector<int>& parent, int k) {
    while (parent[k] != k) {
        parent[k] = parent[parent[k]];
        k = parent[k];
    }

    return k;
}

/// Partition oriented faces into connected shell components split at multi-face edges.
std::vector<std::vector<BRepRef>> split_into_shells(
    const BRep& result,
    const std::vector<BRepRef>& faces,
    const std::vector<int>& sides
) {
    const size_t n = faces.size();
    std::vector<int> parent(n);
    std::iota(parent.begin(), parent.end(), 0);

    std::map<int, std::array<std::vector<std::pair<int, BRepOrientation>>, 2>> by_edge;
    for (size_t k = 0; k < n; ++k) {
        for (const BRepRef& wire : result.m_faces[faces[k].index].wires) {
            for (const BRepRef& use : result.wire_edges(wire)) {
                const bool non_boundary = use.orientation == BRepOrientation::Internal ||
                    use.orientation == BRepOrientation::External;
                if (!result.m_edges[use.index].degenerated && !non_boundary) {
                    int side = 0;
                    if (!sides.empty())
                        side = sides[k];
                    by_edge[use.index][side].push_back({static_cast<int>(k), use.orientation});
                }
            }
        }
    }

    for (std::pair<const int, std::array<std::vector<std::pair<int, BRepOrientation>>, 2>>& kv :
         by_edge) {
        const int edge = kv.first;
        std::array<std::vector<std::pair<int, BRepOrientation>>, 2>& cuts = kv.second;
        if (!cut_balanced(faces, cuts[0]) || !cut_balanced(faces, cuts[1])) {
            cuts[0].insert(cuts[0].end(), cuts[1].begin(), cuts[1].end());
            cuts[1].clear();
        }

        for (const std::vector<std::pair<int, BRepOrientation>>& cut : cuts) {
            std::vector<FaceUse> uses;
            for (const std::pair<int, BRepOrientation>& entry : cut)
                uses.push_back({faces[entry.first], entry.second});

            for (const std::array<int, 2>& pair : face_pairs(result, edge, uses)) {
                const int ra = find_root(parent, cut[pair[0]].first);
                const int rb = find_root(parent, cut[pair[1]].first);
                parent[ra] = rb;
            }
        }
    }

    std::map<int, std::vector<BRepRef>> grouped;
    for (size_t k = 0; k < n; ++k)
        grouped[find_root(parent, static_cast<int>(k))].push_back(faces[k]);

    std::vector<std::vector<BRepRef>> list;
    for (const std::pair<const int, std::vector<BRepRef>>& kv : grouped)
        list.push_back(kv.second);

    return list;
}

/// Build conservative 3D bounding box for a shell when multiple shells exist.
Box compute_shell_box(const BRep& result, const std::vector<BRepRef>& shell, bool single_shell) {
    Box box;
    if (single_shell)
        return box;

    for (const BRepRef& face : shell) {
        for (const BRepRef& wire : result.m_faces[face.index].wires) {
            for (const BRepRef& use : result.m_wires[wire.index].edges) {
                const BRepEdge& edge = result.m_edges[use.index];
                box.add(result.m_vertices[edge.start_vertex].point);
                box.add(result.m_vertices[edge.end_vertex].point);
            }
        }

        const Surface& s = result.m_surfaces[result.m_faces[face.index].surface_index];
        if (s.kind() == Surface::Kind::Plane)
            continue;
        if (s.kind() == Surface::Kind::Nurbs) {
            const NurbsSurface& ns = s.nurbs();
            for (int i = 0; i < ns.cv_count(0); ++i) {
                for (int j = 0; j < ns.cv_count(1); ++j)
                    box.add(ns.get_cv(i, j));
            }
            continue;
        }

        const Region region = face_region(result, face.index, 1e-7);
        for (int i = 0; i <= 8 && !region.loops.empty(); ++i) {
            for (int j = 0; j <= 8; ++j) {
                const double u = region.lo[0] + (region.hi[0] - region.lo[0]) * i / 8;
                const double v = region.lo[1] + (region.hi[1] - region.lo[1]) * j / 8;
                box.add(s.point_at(u, v));
            }
        }
    }

    return box;
}

/// Return true when every non-degenerate boundary edge of shell has even multiplicity.
bool is_shell_closed(const BRep& result, const std::vector<BRepRef>& shell) {
    std::map<int, int> count;
    for (const BRepRef& face : shell) {
        for (const BRepRef& wire : result.m_faces[face.index].wires) {
            for (const BRepRef& use : result.wire_edges(wire)) {
                const bool non_boundary = use.orientation == BRepOrientation::Internal ||
                    use.orientation == BRepOrientation::External;
                if (!result.m_edges[use.index].degenerated && !non_boundary)
                    ++count[use.index];
            }
        }
    }

    for (const std::pair<const int, int>& kv : count) {
        if (kv.second % 2 != 0)
            return false;
    }

    return true;
}

/// Return volume of box b.
double box_volume(const Box& b) {
    return (b.hi[0] - b.lo[0]) * (b.hi[1] - b.lo[1]) * (b.hi[2] - b.lo[2]);
}

/// Return true when point p lies inside box out padded by pad.
bool box_contains_point(const Box& out, const Point& p, double pad) {
    for (int d = 0; d < 3; ++d) {
        if (p[d] < out.lo[d] - pad || p[d] > out.hi[d] + pad)
            return false;
    }

    return true;
}

/// Sample up to four interior surface points on a candidate cavity shell.
std::vector<Point> sample_shell_points(const BRep& result, const std::vector<BRepRef>& shell) {
    std::vector<Point> samples;
    const std::array<std::pair<double, double>, 3> probes{{
        {0.37, 0.63},
        {0.63, 0.31},
        {0.23, 0.77}
    }};

    for (size_t i = 0; i < shell.size() && samples.size() < 4; ++i) {
        Point uv;
        const int face_idx = shell[i].index;
        const Region region = face_region(result, face_idx, 1e-7);
        const Surface& s = result.m_surfaces[result.m_faces[face_idx].surface_index];
        if (region.interior(uv))
            samples.push_back(s.point_at(uv[0], uv[1]));

        for (const std::pair<double, double>& frac : probes) {
            const double qu = region.lo[0] + frac.first * (region.hi[0] - region.lo[0]);
            const double qv = region.lo[1] + frac.second * (region.hi[1] - region.lo[1]);
            const Point q(qu, qv, 0);
            if (samples.size() < 4 && shell.size() < 4 && region.state(q) == 1)
                samples.push_back(s.point_at(q[0], q[1]));
        }
    }

    return samples;
}

/// Lazy volume, classifier, and enclosure state across candidate shells.
struct ShellHierarchy {
    const BRep& result; // Full BRep holding faces.
    const std::vector<std::vector<BRepRef>>& list; // Partitioned face shells.
    const std::vector<Box>& boxes; // Bounding boxes per shell.
    const std::vector<bool>& closed; // Closed flags per shell.
    std::vector<double> vol; // Signed shell volumes.
    std::vector<double> err; // Certified upper bounds on absolute volume errors.
    std::vector<bool> hole; // True when shell has negative signed volume.
    std::vector<int> measured; // Measurement stage (0 none, 1 coarse, 2 exact).
    std::vector<std::optional<BRep>> parts; // Cached single-shell subset BReps.
    std::vector<std::optional<std::vector<std::array<Point, 3>>>> meshes; // Cached triangle soups.
    std::vector<std::optional<brep_classify::Solid>> solids; // Cached ray classifiers.
    std::vector<int> around; // Enclosing outer shell index per hole shell.

    /// Initialize hierarchy tables for list.size() shells.
    ShellHierarchy(
        const BRep& brep,
        const std::vector<std::vector<BRepRef>>& shells,
        const std::vector<Box>& shell_boxes,
        const std::vector<bool>& shell_closed
    )
        : result(brep),
          list(shells),
          boxes(shell_boxes),
          closed(shell_closed),
          vol(shells.size(), 0.0),
          err(shells.size(), 0.0),
          hole(shells.size(), false),
          measured(shells.size(), 0),
          parts(shells.size()),
          meshes(shells.size()),
          solids(shells.size()),
          around(shells.size(), -1) {
    }

    /// Measure coarse or exact signed volume and error bound of shell k.
    void measure(size_t k, bool exact) {
        int target_level = 0;
        if (exact) {
            target_level = 1;
        }
        if (measured[k] > target_level) {
            return;
        }

        if (!parts[k]) {
            parts[k] = subset(result, list[k]);
        }
        const BRep& part = *parts[k];

        double gross = 0.0;
        double fast = std::nan("");
        if (!exact) {
            fast = brep_check::solid_volume(part, &gross);
        }

        if (std::abs(fast) > 0.1 * gross) {
            measured[k] = 1;
            vol[k] = fast;
            err[k] = 0.05 * gross;
        } else {
            measured[k] = 2;
            vol[k] = 0.0;
            err[k] = 0.0;
        }

        try {
            if (measured[k] == 2) {
                bool rough = false;
                bool* rough_ptr = &rough;
                if (exact) {
                    rough_ptr = nullptr;
                }

                vol[k] = brep_measure::solid_volume(
                    part,
                    0,
                    1e-2,
                    rough_ptr
                );
                if (rough) {
                    measured[k] = 1;
                    err[k] = 0.1 * std::abs(vol[k]);
                } else {
                    measured[k] = 2;
                    err[k] = 0.01 * std::abs(vol[k]);
                }
            }
        } catch (const std::exception&) {
        }

        hole[k] = std::isfinite(vol[k]) && vol[k] < 0.0;
    }

    /// Upgrade shells a and b to exact volume measurement when their error intervals overlap.
    void compare_pair(size_t a, size_t b) {
        const double va = std::abs(vol[a]);
        const double vb = std::abs(vol[b]);
        if (std::abs(va - vb) <= err[a] + err[b]) {
            measure(a, true);
            measure(b, true);
        }
    }

    /// Return positive volume or bounding-box volume used to pick smallest enclosing shell.
    double enclose_metric(size_t o) const {
        if (std::isfinite(vol[o]) && vol[o] > 0.0)
            return vol[o];
        return box_volume(boxes[o]);
    }

    /// Classify whether sample points of hole shell lie inside outer candidate shell o.
    brep_classify::State classify_in_shell(size_t o, const std::vector<Point>& samples) {
        if (!parts[o])
            parts[o] = subset(result, list[o]);
        const BRep& part = *parts[o];

        brep_classify::State state = brep_classify::State::Unknown;
        for (size_t i = 0; i < samples.size(); ++i) {
            if (state == brep_classify::State::Inside || state == brep_classify::State::Outside)
                break;

            try {
                if (!solids[o])
                    solids[o].emplace(part, 1e-7, true);
                state = brep_classify::point(*solids[o], samples[i], 1e-7);
            } catch (const std::exception&) {
            }
        }

        if (state == brep_classify::State::Unknown) {
            try {
                if (!meshes[o])
                    meshes[o] = winding_triangles(part);
                if (std::abs(winding(*meshes[o], samples[0])) > 0.5)
                    state = brep_classify::State::Inside;
                else
                    state = brep_classify::State::Outside;
            } catch (const std::exception&) {
            }
        }

        return state;
    }

    /// Find tightest enclosing outer shell for each negative-volume cavity shell.
    void resolve_enclosures() {
        if (list.size() <= 1)
            return;

        for (size_t h = 0; h < list.size(); ++h) {
            if (!closed[h])
                continue;

            const std::vector<Point> samples = sample_shell_points(result, list[h]);
            for (size_t o = 0; o < list.size() && !samples.empty(); ++o) {
                if (o == h || !closed[o] || !box_contains_point(boxes[o], samples[0], 1e-4))
                    continue;

                measure(h, false);
                if (!hole[h])
                    break;

                measure(o, false);
                compare_pair(o, h);
                if (!hole[h])
                    break;
                if (hole[o])
                    continue;
                const bool both_finite = std::isfinite(vol[o]) && std::isfinite(vol[h]);
                if (both_finite && vol[o] < (1.0 - 1e-6) * std::abs(vol[h]))
                    continue;

                if (around[h] >= 0) {
                    const size_t cur = static_cast<size_t>(around[h]);
                    compare_pair(o, cur);
                    if (enclose_metric(o) >= enclose_metric(cur))
                        continue;
                }

                if (classify_in_shell(o, samples) == brep_classify::State::Inside)
                    around[h] = static_cast<int>(o);
            }
        }
    }
};

}

std::vector<std::array<int, 2>> face_pairs(
    const BRep& brep,
    int edge,
    const std::vector<FaceUse>& uses
) {
    const int n = static_cast<int>(uses.size());
    if (n < 2)
        return {};
    if (n == 2)
        return {{0, 1}};

    const Span c = edge_span(brep, edge);
    const Point p = c.at(0.5);
    Vector axis = c.curve->tangent_at(0.5 * (c.t0 + c.t1));
    if (!axis.normalize_self())
        axis = Vector(0, 0, 0);

    std::vector<EdgeFaceSample> samples;
    samples.reserve(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        samples.push_back(sample_face_on_edge(
            brep,
            edge,
            p,
            axis,
            uses[i],
            i
        ));
    }

    sort_and_rotate_samples(samples, axis);

    const double chord = std::max({
        c.at(0.0).distance(p),
        c.at(0.25).distance(p),
        c.at(1.0).distance(p),
        1e-6
    });
    refine_cotangent_clusters(
        brep,
        p,
        axis,
        1e-4 * chord,
        uses,
        samples
    );

    std::vector<std::array<int, 2>> pairs;
    std::vector<bool> closed(static_cast<size_t>(n), false);
    for (int i = 0; i < n; ++i) {
        if (!samples[static_cast<size_t>(i)].against)
            continue;

        for (int k = 1; k < n; ++k) {
            const size_t next = static_cast<size_t>((i + k) % n);
            if (!samples[next].against && !closed[next]) {
                closed[next] = true;
                pairs.push_back({samples[static_cast<size_t>(i)].index, samples[next].index});
                break;
            }
        }
    }

    return pairs;
}

void build_solids(
    BRep& result,
    const std::vector<BRepRef>& faces,
    const std::vector<int>& sides
) {
    const std::vector<std::vector<BRepRef>> list = split_into_shells(result, faces, sides);
    std::vector<Box> boxes;
    std::vector<bool> closed;
    for (const std::vector<BRepRef>& shell : list) {
        boxes.push_back(compute_shell_box(result, shell, list.size() == 1));
        closed.push_back(is_shell_closed(result, shell));
    }

    ShellHierarchy hierarchy(
        result,
        list,
        boxes,
        closed
    );
    hierarchy.resolve_enclosures();

    std::vector<std::vector<BRepRef>> outer;
    std::vector<std::vector<int>> inner;
    std::vector<int> slot(list.size(), -1);
    for (size_t k = 0; k < list.size(); ++k) {
        if (!hierarchy.hole[k] || hierarchy.around[k] < 0) {
            slot[k] = static_cast<int>(outer.size());
            outer.push_back(list[k]);
            inner.push_back({});
        }
    }

    std::vector<std::vector<BRepRef>> holes;
    for (size_t k = 0; k < list.size(); ++k) {
        if (slot[k] < 0) {
            inner[slot[hierarchy.around[k]]].push_back(static_cast<int>(holes.size()));
            holes.push_back(list[k]);
        }
    }

    for (size_t o = 0; o < outer.size(); ++o) {
        std::vector<BRepRef> solid{{result.add_shell(outer[o]), BRepOrientation::Forward}};
        for (int h : inner[o])
            solid.push_back({result.add_shell(holes[h]), BRepOrientation::Forward});

        result.add_solid(solid);
    }
}

}
