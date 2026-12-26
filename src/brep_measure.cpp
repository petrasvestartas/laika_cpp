#include "brep_measure.h"
#include "brep_check.h"
#include "brep_measure_plane.h"
#include "brep_measure_polynomial.h"
#include "brep_measure_ruled.h"
#include "nurbs_memo.h"
#include "nurbsknot.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_cpp::brep_measure {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Quadrature tables and adaptive integrators
// ═══════════════════════════════════════════════════════════════════════════

constexpr std::array<double, 8> NODES = {
    0.09501250983763744,
    0.2816035507792589,
    0.4580167776572274,
    0.6178762444026438,
    0.7554044083550030,
    0.8656312023878318,
    0.9445750230732326,
    0.9894009349916499,
};

constexpr std::array<double, 8> WEIGHTS = {
    0.1894506104550685,
    0.1826034150449236,
    0.1691565193950025,
    0.1495959888165767,
    0.1246289712555339,
    0.0951585116824928,
    0.06225352393864789,
    0.02715245941175409,
};

constexpr std::array<double, 4> COARSE_NODES = {
    0.1834346424956498,
    0.5255324099163290,
    0.7966664774136267,
    0.9602898564975363,
};

constexpr std::array<double, 4> COARSE_WEIGHTS = {
    0.3626837833783620,
    0.3137066458778873,
    0.2223810344533745,
    0.1012285362903763,
};

constexpr std::array<double, 8> K15_NODES = {
    0.0,
    0.20778495500789847,
    0.40584515137739717,
    0.58608723546769113,
    0.74153118559939444,
    0.86486442335976907,
    0.94910791234275852,
    0.99145537112081264,
};

constexpr std::array<double, 8> K15_WEIGHTS = {
    0.20948214108472783,
    0.20443294007529889,
    0.19035057806478541,
    0.16900472663926790,
    0.14065325971552592,
    0.10479001032225018,
    0.063092092629978553,
    0.022935322010529225,
};

constexpr std::array<double, 8> G7_WEIGHTS = {
    0.41795918367346939,
    0.0,
    0.38183005050511894,
    0.0,
    0.27970539148927667,
    0.0,
    0.12948496616886969,
    0.0,
};

constexpr std::array<double, 11> K21_NODES = {
    0.0,
    0.14887433898163121,
    0.29439286270146020,
    0.43339539412924719,
    0.56275713466860468,
    0.67940956829902441,
    0.78081772658641690,
    0.86506336668898451,
    0.93015749135570823,
    0.97390652851717172,
    0.99565716302580808,
};

constexpr std::array<double, 11> K21_WEIGHTS = {
    0.14944555400291691,
    0.14773910490133849,
    0.14277593857706008,
    0.13470921731147333,
    0.12349197626206585,
    0.10938715880229764,
    0.093125454583697606,
    0.075039674810919953,
    0.054755896574351996,
    0.032558162307964727,
    0.011694638867371874,
};

constexpr std::array<double, 11> G10_WEIGHTS = {
    0.0,
    0.29552422471475287,
    0.0,
    0.26926671930999636,
    0.0,
    0.21908636251598204,
    0.0,
    0.14945134915058059,
    0.0,
    0.066671344308688138,
    0.0,
};

constexpr std::array<double, 16> HIGHER_NODES = {
    0.04830766568773831,
    0.14447196158279649,
    0.23928736225213706,
    0.33186860228212767,
    0.42135127613063533,
    0.50689990893222936,
    0.5877157572407623,
    0.66304426693021523,
    0.73218211874028971,
    0.79448379596794239,
    0.84936761373256997,
    0.89632115576605209,
    0.93490607593773967,
    0.96476225558750639,
    0.98561151154526838,
    0.99726386184948157,
};

constexpr std::array<double, 16> HIGHER_WEIGHTS = {
    0.096540088514727854,
    0.095638720079274847,
    0.093844399080804539,
    0.091173878695763905,
    0.087652093004403742,
    0.083311924226946721,
    0.078193895787070436,
    0.072345794108848616,
    0.065822222776361947,
    0.058684093478535579,
    0.050998059262376154,
    0.042835898022226704,
    0.034273862913021411,
    0.025392065309262139,
    0.016274394730905709,
    0.0070186100094701363,
};

constexpr size_t BUDGET = 5000000;
constexpr int PATCH_ORDER = 16;

/// Evaluate symmetric Gauss-Legendre quadrature rule of half-length N over [first, last].
template <typename Function, size_t N>
double gauss(
    const Function& function,
    double first,
    double last,
    const std::array<double, N>& points,
    const std::array<double, N>& coefficients
) {
    const double middle = (first + last) * 0.5;
    const double half = (last - first) * 0.5;
    double sum = 0.0;
    for (size_t i = 0; i < N; ++i) {
        const double below = function(middle - half * points[i]);
        const double above = function(middle + half * points[i]);
        sum += coefficients[i] * (below + above);
    }

    return half * sum;
}

/// Evaluate paired Gauss-Kronrod and embedded Gauss sums over [first, last].
template <typename Function, size_t N>
std::array<double, 2> kronrod(
    const Function& function,
    double first,
    double last,
    const std::array<double, N>& points,
    const std::array<double, N>& coefficients,
    const std::array<double, N>& embedded
) {
    const double middle = (first + last) * 0.5;
    const double half = (last - first) * 0.5;
    const double centre = function(middle);
    std::array<double, 2> sum = {coefficients[0] * centre, embedded[0] * centre};
    for (size_t i = 1; i < N; ++i) {
        const double pair =
            function(middle - half * points[i]) + function(middle + half * points[i]);
        sum[0] += coefficients[i] * pair;
        sum[1] += embedded[i] * pair;
    }

    return {half * sum[0], half * sum[1]};
}

/// Quadrature and polynomial coefficient workload counters for one volume integration pass.
struct Work {
    size_t limit = BUDGET; // Maximum total work operations permitted.
    size_t total = 0; // Total quadrature and polynomial operations charged.
    size_t inner = 0; // Inner u-line quadrature evaluations charged.
    size_t outer = 0; // Outer boundary quadrature evaluations charged.
    size_t polynomial_coefficients = 0; // Bernstein coefficient operations charged.
    size_t inner_subdivisions = 0; // Adaptive bisections along inner u-integrals.
    size_t outer_subdivisions = 0; // Adaptive bisections along outer boundary curves.
    int inner_depth = 0; // Maximum recursion depth reached on inner integrals.
    int outer_depth = 0; // Maximum recursion depth reached on outer integrals.
};

/// One inner integral's quadrature sums keyed by support, v, and interval endpoints.
struct Sum {
    std::array<std::uint64_t, 4> key{}; // Support, v, and interval endpoint bits.
    std::array<double, 3> value{}; // Kronrod, Gauss, and optional higher Gauss sums.
};

struct FaceEvaluator;

/// Ordered inner quadrature sums replayed across successive volume passes.
struct Sums {
    std::vector<Sum> found; // Sums recorded in the previous pass.
    std::vector<Sum> asked; // Sums recorded in the current pass when another pass follows.
    std::size_t cursor = 0; // Replay cursor into found.
    bool record = true; // True when a finer pass may follow this pass.
    std::array<std::uint64_t, 2> line{}; // Active support index and bit-cast v coordinate.
    std::map<int, std::pair<std::shared_ptr<const plane::Primitive>, double>> primitives; // Caches.
    std::map<int, std::shared_ptr<ruled::Primitive>> ruled; // Ruled linear-v antiderivatives.
    ruled::Primitive* active_ruled = nullptr; // Active face linear-v antiderivative pointer.
    std::map<std::pair<int, int>, std::vector<double>> pieces; // Knot pieces by (pcurve, support).
    std::map<int, std::shared_ptr<FaceEvaluator>> evaluators; // Normalized surfaces by face.

    /// Swap the sums recorded so far into found and reset the replay cursor.
    void begin_pass() {
        found.swap(asked);
        asked.clear();
        cursor = 0;
    }

    /// Look up a matching sum near the replay cursor and advance past it.
    const Sum* replay(const std::array<std::uint64_t, 4>& key) {
        const std::size_t end = std::min(found.size(), cursor + 64);

        for (std::size_t i = cursor; i < end; ++i)
            if (found[i].key == key) {
                cursor = i + 1;
                return &found[i];
            }

        return nullptr;
    }
};

/// Evaluate or replay paired Kronrod and embedded Gauss sums over [first, last].
template <typename Function>
std::array<double, 2> evaluate_kronrod_pair(
    const Function& function,
    double first,
    double last,
    bool inner,
    const Sum* known
) {
    if (known != nullptr) {
        return {known->value[0], known->value[1]};
    }
    if (inner) {
        return kronrod(
            function,
            first,
            last,
            K21_NODES,
            K21_WEIGHTS,
            G10_WEIGHTS
        );
    }
    return kronrod(
        function,
        first,
        last,
        K15_NODES,
        K15_WEIGHTS,
        G7_WEIGHTS
    );
}

/// Evaluate or replay 32-point Gauss-Legendre inner refinement over [first, last].
template <typename Function>
double evaluate_higher_inner(
    const Function& function,
    double first,
    double last,
    Work& work,
    const Sum* known,
    Sums* sums,
    std::size_t asked
) {
    ++work.inner;
    ++work.total;
    if (work.total > work.limit) {
        throw std::runtime_error("Native BRep volume exceeded its quadrature budget");
    }

    double higher = 0.0;
    if (known != nullptr && !std::isnan(known->value[2])) {
        higher = known->value[2];
    } else {
        higher = gauss(
            function,
            first,
            last,
            HIGHER_NODES,
            HIGHER_WEIGHTS
        );
    }
    if (asked != std::numeric_limits<std::size_t>::max()) {
        sums->asked[asked].value[2] = higher;
    }
    if (!std::isfinite(higher)) {
        throw std::runtime_error("Native BRep volume encountered a nonfinite integrand");
    }
    return higher;
}

/// Charge one quadrature evaluation to work and return replayed sum when available.
const Sum* charge_and_replay(
    double first,
    double last,
    int depth,
    bool inner,
    Work& work,
    Sums* sums,
    std::array<std::uint64_t, 4>& sum_key
) {
    if (inner) {
        ++work.inner;
        work.inner_depth = std::max(work.inner_depth, depth);
    } else {
        ++work.outer;
        work.outer_depth = std::max(work.outer_depth, depth);
    }
    if (++work.total > work.limit) {
        throw std::runtime_error("Native BRep volume exceeded its quadrature budget");
    }
    sum_key = {
        0,
        0,
        std::bit_cast<std::uint64_t>(first),
        std::bit_cast<std::uint64_t>(last),
    };
    if (sums == nullptr) {
        return nullptr;
    }
    sum_key[0] = sums->line[0];
    sum_key[1] = sums->line[1];
    return sums->replay(sum_key);
}

/// Subdivide [first, last] at its midpoint and sum recursive Gauss-Kronrod integrals.
template <typename Function>
double bisect_integral(
    const Function& function,
    double first,
    double last,
    double tolerance,
    Work& work,
    int depth,
    bool inner,
    Sums* sums
) {
    const double middle = (first + last) * 0.5;
    if (depth >= 22 || middle == first || middle == last) {
        throw std::runtime_error("Native BRep volume did not converge at the requested tolerance");
    }
    const double left = integrate(
        function,
        first,
        middle,
        tolerance * 0.5,
        work,
        depth + 1,
        inner,
        sums
    );
    const double right = integrate(
        function,
        middle,
        last,
        tolerance * 0.5,
        work,
        depth + 1,
        inner,
        sums
    );
    return left + right;
}

/// Record newly evaluated Kronrod pair in sums->asked when cross-pass recording is active.
std::size_t record_sum_pair(
    Sums* sums,
    const std::array<std::uint64_t, 4>& sum_key,
    const std::array<double, 2>& pair,
    const Sum* known
) {
    if (sums == nullptr || !sums->record) {
        return std::numeric_limits<std::size_t>::max();
    }
    const std::size_t asked = sums->asked.size();
    sums->asked.push_back({sum_key, {pair[0], pair[1], NAN}});
    if (known != nullptr) {
        sums->asked.back().value[2] = known->value[2];
    }
    return asked;
}

/// Context bundling inner quadrature state for 32-point Gauss-Legendre refinement.
struct InnerRefine {
    Work& work; // Mutable workload tracker.
    const Sum* known = nullptr; // Replayed sum from prior pass.
    Sums* sums = nullptr; // Cross-pass sum cache.
    std::size_t asked = 0; // Recorded sum index in sums->asked.
};

/// Refine inner quadrature panel with 32-point Gauss-Legendre rule before subdividing.
template <typename Function>
bool resolved_by_higher_inner(
    const Function& function,
    const std::array<double, 4>& span_pair_tol,
    const InnerRefine& ctx,
    double& out
) {
    out = evaluate_higher_inner(
        function,
        span_pair_tol[0],
        span_pair_tol[1],
        ctx.work,
        ctx.known,
        ctx.sums,
        ctx.asked
    );
    return std::abs(out - span_pair_tol[2]) <= span_pair_tol[3];
}

/// Adaptively integrate function over [first, last] using Gauss-Kronrod rules and ordered replay.
template <typename Function>
double integrate(
    const Function& function,
    double first,
    double last,
    double tolerance,
    Work& work,
    int depth = 0,
    bool inner = false,
    Sums* sums = nullptr
) {
    if (first == last) {
        return 0.0;
    }
    std::array<std::uint64_t, 4> sum_key{};
    const Sum* known = charge_and_replay(
        first,
        last,
        depth,
        inner,
        work,
        sums,
        sum_key
    );
    const std::array<double, 2> pair = evaluate_kronrod_pair(
        function,
        first,
        last,
        inner,
        known
    );
    const std::size_t asked = record_sum_pair(
        sums,
        sum_key,
        pair,
        known
    );
    if (!std::isfinite(pair[0]) || !std::isfinite(pair[1])) {
        throw std::runtime_error("Native BRep volume encountered a nonfinite integrand");
    }
    if (std::abs(pair[0] - pair[1]) <= tolerance) {
        return pair[0];
    }
    double higher = 0.0;
    const std::array<double, 4> spt{first, last, pair[0], tolerance};
    const InnerRefine ctx{work, known, sums, asked};
    if (inner && resolved_by_higher_inner(
            function,
            spt,
            ctx,
            higher
        )) {
        return higher;
    }
    if (inner) {
        ++work.inner_subdivisions;
    } else {
        ++work.outer_subdivisions;
    }
    return bisect_integral(
        function,
        first,
        last,
        tolerance,
        work,
        depth,
        inner,
        sums
    );
}

/// Evaluate symmetric interval-enclosed Gauss-Legendre rule of half-length N over [first, last].
template <typename Function, size_t N>
nurbs_interval::Interval enclosed_gauss(
    const Function& function,
    double first,
    double last,
    const std::array<double, N>& points,
    const std::array<double, N>& coefficients
) {
    const double middle = (first + last) * 0.5;
    const double half = (last - first) * 0.5;
    nurbs_interval::Interval sum;
    for (size_t i = 0; i < N; ++i) {
        const nurbs_interval::Interval above = function(middle + half * points[i]);
        const nurbs_interval::Interval below = function(middle - half * points[i]);
        sum = sum + nurbs_interval::Interval(coefficients[i]) * (below + above);
    }

    return nurbs_interval::Interval(half) * sum;
}

/// Adaptively integrate interval-enclosed polynomial integrand over [first, last].
template <typename Function>
double integrate_polynomial(
    const Function& function,
    double first,
    double last,
    double tolerance,
    Work& work,
    int depth = 0
) {
    if (first == last)
        return 0.0;

    ++work.outer;
    work.outer_depth = std::max(work.outer_depth, depth);
    ++work.total;
    if (work.total > work.limit)
        throw std::runtime_error("Native BRep volume exceeded its quadrature budget");

    const nurbs_interval::Interval fine_box = enclosed_gauss(
        function,
        first,
        last,
        NODES,
        WEIGHTS
    );
    const nurbs_interval::Interval coarse_box = enclosed_gauss(
        function,
        first,
        last,
        COARSE_NODES,
        COARSE_WEIGHTS
    );
    if (!nurbs_interval::finite(fine_box) || !nurbs_interval::finite(coarse_box))
        throw std::runtime_error("Native BRep volume encountered a nonfinite integrand");

    const double fine = std::midpoint(fine_box.lo, fine_box.hi);
    if (polynomial::resolved(fine_box, coarse_box, tolerance))
        return fine;

    ++work.outer_subdivisions;
    const double middle = (first + last) * 0.5;
    if (depth >= 22 || middle == first || middle == last)
        throw std::runtime_error("Native BRep volume did not converge at the requested tolerance");

    const double left = integrate_polynomial(
        function,
        first,
        middle,
        tolerance * 0.5,
        work,
        depth + 1
    );
    const double right = integrate_polynomial(
        function,
        middle,
        last,
        tolerance * 0.5,
        work,
        depth + 1
    );
    return left + right;
}

// ═══════════════════════════════════════════════════════════════════════════
// Normalization frame and Bezier patch flux evaluator
// ═══════════════════════════════════════════════════════════════════════════

/// Control-point normalization frame centering and scaling solid coordinates to unit order.
struct Frame {
    Point origin; // Control-point bounding-box center.
    double scale; // Control-point bounding-box diagonal length.
    double reach; // Maximum control-point distance from the control-point mean.
};

/// Compute control-point normalization frame across all solid faces of brep.
Frame frame(const BRep& brep) {
    const double inf = std::numeric_limits<double>::infinity();
    Point lo(inf, inf, inf);
    Point hi(-inf, -inf, -inf);
    std::vector<Point> points;

    for (const BRepSolid& solid : brep.m_solids) {
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const NurbsSurface& surface =
                    brep.m_surfaces[brep.m_faces[face.index].surface_index].nurbs();
                for (int i = 0; i < surface.cv_count(0); ++i) {
                    for (int j = 0; j < surface.cv_count(1); ++j) {
                        if (!(surface.weight(i, j) > 0.0)) {
                            throw std::invalid_argument(
                                "Native BRep volume requires positive rational weights"
                            );
                        }
                        points.push_back(surface.get_cv(i, j));
                        for (int d = 0; d < 3; ++d) {
                            lo[d] = std::min(lo[d], points.back()[d]);
                            hi[d] = std::max(hi[d], points.back()[d]);
                        }
                    }
                }
            }
        }
    }

    const double scale = lo.distance(hi);
    if (!std::isfinite(scale) || scale <= 0.0)
        throw std::runtime_error("Native BRep volume has degenerate bounds");

    Point mean(0.0, 0.0, 0.0);
    for (const Point& point : points) {
        for (int d = 0; d < 3; ++d)
            mean[d] += point[d] / static_cast<double>(points.size());
    }

    double reach = 0.0;
    for (const Point& point : points)
        reach = std::max(reach, mean.distance(point));

    return {lo + (hi - lo) * 0.5, scale, reach};
}

/// Transform surface homogeneous control points into normalized local frame coordinates.
NurbsSurface local_surface(const NurbsSurface& surface, const Frame& bounds) {
    NurbsSurface result = surface;
    for (int i = 0; i < surface.cv_count(0); ++i) {
        for (int j = 0; j < surface.cv_count(1); ++j) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            const bool got = surface.get_cv_4d(
                i,
                j,
                x,
                y,
                z,
                w
            );
            const bool set =
                got &&
                result.set_cv_4d(
                    i,
                    j,
                    std::fma(-bounds.origin[0], w, x) / bounds.scale,
                    std::fma(-bounds.origin[1], w, y) / bounds.scale,
                    std::fma(-bounds.origin[2], w, z) / bounds.scale,
                    w
                );
            if (!set)
                throw std::runtime_error("Native BRep volume could not transform surface control");
        }
    }

    return result;
}

/// Evaluate Bernstein basis polynomials and first derivatives of degree at s in [0, 1].
inline void bernstein(
    int degree,
    double s,
    double* value,
    double* derivative
) {
    double lower[PATCH_ORDER] = {};
    lower[0] = 1.0;
    for (int k = 1; k < degree; ++k) {
        lower[k] = s * lower[k - 1];
        for (int i = k - 1; i > 0; --i)
            lower[i] = (1.0 - s) * lower[i] + s * lower[i - 1];
        lower[0] = (1.0 - s) * lower[0];
    }

    for (int i = 0; i <= degree; ++i) {
        double before = 0.0;
        if (i > 0)
            before = lower[i - 1];
        double here = 0.0;
        if (i < degree)
            here = lower[i];
        value[i] = (1.0 - s) * here + s * before;
        derivative[i] = degree * (before - here);
    }
}

/// Contract homogeneous Bezier patch controls along v to produce u-curve rows and v-slopes.
template <int Q>
inline void patch_rows(
    const double* control,
    int degree_u,
    int degree_v,
    const std::array<double, 4>& cell,
    double v,
    double* rows,
    double* slopes
) {
    int q = degree_v;
    if constexpr (Q != 0)
        q = Q;

    double bv[PATCH_ORDER] = {};
    double gv[PATCH_ORDER] = {};
    bernstein(
        q,
        (v - cell[2]) / (cell[3] - cell[2]),
        bv,
        gv
    );
    for (int i = 0; i <= degree_u; ++i, rows += 4, slopes += 4) {
        double row[4] = {0.0, 0.0, 0.0, 0.0};
        double slope[4] = {0.0, 0.0, 0.0, 0.0};
        for (int j = 0; j <= q; ++j, control += 4) {
            for (int d = 0; d < 4; ++d)
                row[d] += bv[j] * control[d];
            for (int d = 0; d < 4; ++d)
                slope[d] += gv[j] * control[d];
        }
        std::copy_n(row, 4, rows);
        std::copy_n(slope, 4, slopes);
    }
}

/// Evaluate radial flux dot(r, r_u x r_v) / 3 at u from pre-contracted v-rows and v-slopes.
template <int P>
inline bool patch_flux(
    const double* rows,
    const double* slopes,
    int degree_u,
    bool rational,
    const std::array<double, 4>& cell,
    double u,
    double& flux
) {
    int p = degree_u;
    if constexpr (P != 0)
        p = P;

    const double du = cell[1] - cell[0];
    const double dv = cell[3] - cell[2];
    double bu[PATCH_ORDER] = {};
    double gu[PATCH_ORDER] = {};
    bernstein(
        p,
        (u - cell[0]) / du,
        bu,
        gu
    );

    double point[4] = {0.0, 0.0, 0.0, 0.0};
    double along_u[4] = {0.0, 0.0, 0.0, 0.0};
    double along_v[4] = {0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i <= p; ++i, rows += 4, slopes += 4) {
        for (int d = 0; d < 4; ++d) {
            point[d] += bu[i] * rows[d];
            along_u[d] += gu[i] * rows[d];
            along_v[d] += bu[i] * slopes[d];
        }
    }

    if (!rational) {
        point[3] = 1.0;
        along_u[3] = 0.0;
        along_v[3] = 0.0;
    }

    const double w = point[3];
    if (w == 0.0)
        return false;

    double r[3] = {};
    double ru[3] = {};
    double rv[3] = {};
    for (int d = 0; d < 3; ++d) {
        r[d] = point[d] / w;
        ru[d] = (along_u[d] - r[d] * along_u[3]) / w;
        rv[d] = (along_v[d] - r[d] * along_v[3]) / w;
    }

    const double triple =
        r[0] * (ru[1] * rv[2] - ru[2] * rv[1]) +
        r[1] * (ru[2] * rv[0] - ru[0] * rv[2]) +
        r[2] * (ru[0] * rv[1] - ru[1] * rv[0]);
    flux = triple / (3.0 * du * dv);
    return true;
}

/// Cached Bezier control patch and domain sides for one surface knot cell.
struct SurfaceCell {
    bool entered = false; // True once span validity and bounds have been inspected.
    bool usable = false; // True when local span NURBS surface is valid.
    std::array<double, 4> sides{}; // Cell parameter rectangle {u0, u1, v0, v1}.
    std::vector<double> patch; // Flattened homogeneous Bezier controls (x, y, z, w).
};

/// Fast span-cached radial flux evaluator over a 3D NURBS surface.
struct SurfaceEvaluator {
    const NurbsSurface& surface; // Source normalized NURBS surface.
    NurbsSurface local; // Single-span scratch surface for fallback jet evaluation.
    std::array<int, 2> active{-1, -1}; // Currently loaded knot-span index pair.
    std::array<std::vector<double>, 2> knots; // Distinct span knot vectors along u and v.
    std::vector<SurfaceCell> cells; // Per-span Bezier patch cache table.
    const SurfaceCell* cell = nullptr; // Pointer to currently active span cell.
    const SurfaceCell* rows_cell = nullptr; // Cell corresponding to cached v-contracted rows.
    double rows_v = 0.0; // Parameter v at which rows and slopes were contracted.
    std::array<double, 4 * PATCH_ORDER> rows{}; // Cached v-contracted homogeneous row points.
    std::array<double, 4 * PATCH_ORDER> slopes{}; // Cached v-contracted homogeneous v-derivatives.

    /// Construct span-cached surface evaluator for 3D NURBS surface source.
    explicit SurfaceEvaluator(const NurbsSurface& source)
        : surface(source),
          local(
              3,
              source.is_rational(),
              source.order(0),
              source.order(1),
              source.order(0),
              source.order(1)
          ),
          knots{source.get_span_vector(0), source.get_span_vector(1)} {
        if (!source.is_valid() || source.dimension() != 3)
            throw std::runtime_error(
                "Native BRep volume requires a valid three-dimensional support"
            );
        const int spans_u = source.cv_count(0) - source.order(0) + 1;
        const int spans_v = source.cv_count(1) - source.order(1) + 1;
        cells.resize(static_cast<size_t>(spans_u * spans_v));
    }

    /// Copy active span knots and control points from surface into local scratch surface.
    void load() {
        for (int dir = 0; dir < 2; ++dir) {
            std::copy_n(
                surface.m_nurbsknot[dir].begin() + active[static_cast<size_t>(dir)],
                local.m_nurbsknot[dir].size(),
                local.m_nurbsknot[dir].begin()
            );
        }
        for (int i = 0; i < local.cv_count(0); ++i) {
            for (int j = 0; j < local.cv_count(1); ++j) {
                std::copy_n(
                    surface.cv(active[0] + i, active[1] + j),
                    surface.cv_size(),
                    local.cv(i, j)
                );
            }
        }
    }

    /// Activate knot span and populate its Bezier control patch on first visit.
    void enter(const std::array<int, 2>& span) {
        active = span;
        const int stride_v = surface.cv_count(1) - surface.order(1) + 1;
        SurfaceCell& entered = cells[static_cast<size_t>(span[0] * stride_v + span[1])];
        cell = &entered;
        if (!entered.patch.empty())
            return;

        load();
        if (entered.entered)
            return;

        entered.entered = true;
        entered.usable = local.is_valid();
        if (!entered.usable)
            return;

        for (int dir = 0; dir < 2; ++dir) {
            const size_t base = static_cast<size_t>(2 * dir);
            entered.sides[base] =
                local.m_nurbsknot[dir][static_cast<size_t>(local.order(dir) - 2)];
            entered.sides[base + 1] =
                local.m_nurbsknot[dir][static_cast<size_t>(local.order(dir) - 1)];
        }
        if (local.order(0) > PATCH_ORDER || local.order(1) > PATCH_ORDER)
            return;

        const std::vector<nurbs_interval::Homogeneous> controls =
            nurbs_interval::surface_controls(local, entered.sides, {0.0, 0.0, 0.0});
        for (const nurbs_interval::Homogeneous& control : controls) {
            for (const nurbs_interval::Interval& value : control)
                entered.patch.push_back(std::midpoint(value.lo, value.hi));
        }
    }

    /// Update cached v-contracted row points and slopes when cell or v changes.
    void update_rows(int p, int q, double v) {
        if (cell == rows_cell &&
            std::bit_cast<std::uint64_t>(v) == std::bit_cast<std::uint64_t>(rows_v)) {
            return;
        }
        if (q == 2) {
            patch_rows<2>(
                cell->patch.data(),
                p,
                q,
                cell->sides,
                v,
                rows.data(),
                slopes.data()
            );
        } else if (q == 1) {
            patch_rows<1>(
                cell->patch.data(),
                p,
                q,
                cell->sides,
                v,
                rows.data(),
                slopes.data()
            );
        } else {
            patch_rows<0>(
                cell->patch.data(),
                p,
                q,
                cell->sides,
                v,
                rows.data(),
                slopes.data()
            );
        }
        rows_cell = cell;
        rows_v = v;
    }

    /// Evaluate cached Bezier patch radial flux at u using pre-contracted v-rows.
    bool evaluate_patch(int p, double u, double& flux) const {
        if (p == 2) {
            return patch_flux<2>(
                rows.data(),
                slopes.data(),
                p,
                surface.m_is_rat,
                cell->sides,
                u,
                flux
            );
        }
        if (p == 1) {
            return patch_flux<1>(
                rows.data(),
                slopes.data(),
                p,
                surface.m_is_rat,
                cell->sides,
                u,
                flux
            );
        }
        return patch_flux<0>(
            rows.data(),
            slopes.data(),
            p,
            surface.m_is_rat,
            cell->sides,
            u,
            flux
        );
    }

    /// Evaluate radial flux integrand dot(r, r_u x r_v) / 3 at surface parameters (u, v).
    double integrand(double u, double v) {
        const bool inside_active =
            cell != nullptr &&
            cell->usable &&
            u > cell->sides[0] &&
            u < cell->sides[1] &&
            v > cell->sides[2] &&
            v < cell->sides[3];
        if (!inside_active) {
            const std::array<int, 2> span = {
                nurbsknot::find_span(
                    surface.order(0),
                    surface.cv_count(0),
                    surface.m_nurbsknot[0],
                    u
                ),
                nurbsknot::find_span(
                    surface.order(1),
                    surface.cv_count(1),
                    surface.m_nurbsknot[1],
                    v
                ),
            };
            if (span != active) {
                enter(span);
            }
        }

        if (!cell->patch.empty()) {
            const int p = surface.m_order[0] - 1;
            const int q = surface.m_order[1] - 1;
            update_rows(p, q, v);
            double flux = 0.0;
            if (evaluate_patch(p, u, flux)) {
                return flux;
            }
            load();
        }

        std::array<xyz, 6> derivatives{};
        if (!cell->usable || !local.jet(
                u,
                v,
                1,
                derivatives
            )) {
            throw std::runtime_error("Native BRep volume could not evaluate a local surface span");
        }

        return derivatives[0].dot(derivatives[2].cross(derivatives[1])) / 3.0;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Face volume integration
// ═══════════════════════════════════════════════════════════════════════════

/// Functor evaluating SurfaceEvaluator::integrand along u at fixed parameter v.
struct InnerSurfaceIntegrand {
    SurfaceEvaluator* surface = nullptr; // Active span-cached surface evaluator.
    double v = 0.0; // Fixed v coordinate of the inner integral.

    /// Evaluate surface radial flux at (parameter, v).
    double operator()(double parameter) const {
        return surface->integrand(parameter, v);
    }
};

/// Adapter connecting SurfaceEvaluator and Work budget accounting to ruled::Primitive.
struct RuledFluxEval {
    SurfaceEvaluator* evaluator = nullptr; // Active span-cached surface flux evaluator.
    Work* work = nullptr; // Mutable workload tracker.

    /// Charge one inner quadrature unit and return false when budget is exhausted.
    bool charge() const {
        ++work->inner;
        ++work->total;
        return work->total <= work->limit;
    }

    /// Evaluate radial flux integrand at (u, v).
    double flux(double u, double v) const {
        return evaluator->integrand(u, v);
    }
};

/// Integrate surface radial flux along u from anchor first to u at fixed v.
double primitive(
    SurfaceEvaluator& surface,
    double u,
    double v,
    double tolerance,
    Work& work,
    int support,
    double first,
    Sums& sums
) {
    if (sums.active_ruled != nullptr) {
        RuledFluxEval ruled_eval{&surface, &work};
        double fast_value = 0.0;
        const bool ok = sums.active_ruled->evaluate(
            ruled_eval,
            u,
            first,
            v,
            fast_value
        );
        if (ok) {
            return fast_value;
        }
    }

    const bool cacheable =
        support >= 0 &&
        std::isfinite(u) &&
        std::isfinite(v) &&
        std::isfinite(tolerance) &&
        tolerance > 0.0;
    const std::vector<double>& knots = surface.knots[0];
    sums.line = {static_cast<std::uint64_t>(support), std::bit_cast<std::uint64_t>(v)};
    const double lo = std::min(first, u);
    const double hi = std::max(first, u);
    double value = 0.0;
    Sums* sums_ptr = nullptr;
    if (cacheable)
        sums_ptr = &sums;

    const InnerSurfaceIntegrand inner_fn{&surface, v};
    for (size_t i = 1; i < knots.size() && knots[i - 1] < hi; ++i) {
        if (knots[i] > lo) {
            value += integrate(
                inner_fn,
                std::max(lo, knots[i - 1]),
                std::min(hi, knots[i]),
                tolerance / static_cast<double>(knots.size()),
                work,
                0,
                true,
                sums_ptr
            );
        }
    }

    if (u < first)
        return -value;

    return value;
}

/// Collect pcurve span knots and surface knot crossings along a nonlinear 2D pcurve.
std::vector<double> nonlinear_boundary_parameters(
    const NurbsCurve& curve,
    const std::array<std::vector<double>, 2>& surface_knots,
    std::vector<double> parameters
) {
    const std::vector<double> spans = parameters;
    for (size_t i = 1; i < spans.size(); ++i) {
        for (int k = 0; k < 16; ++k) {
            const double a = spans[i - 1] + (spans[i] - spans[i - 1]) * k / 16.0;
            double b = spans[i - 1] + (spans[i] - spans[i - 1]) * (k + 1) / 16.0;
            if (k == 15) {
                b = spans[i];
            }
            const Point pa = curve.point_at(a);
            const Point pb = curve.point_at(b);
            const Point before =
                curve.point_at(spans[i - 1] + (spans[i] - spans[i - 1]) * (k - 1) / 16.0);
            for (int d = 0; d < 2; ++d) {
                const std::vector<double>& sknots = surface_knots[static_cast<size_t>(d)];
                if (k > 0 &&
                    (before[d] - pa[d]) * (pb[d] - pa[d]) < 0.0 &&
                    std::binary_search(sknots.begin(), sknots.end(), pa[d])) {
                    parameters.push_back(a);
                }
                for (std::vector<double>::const_iterator knot_at = std::upper_bound(
                         sknots.begin(),
                         sknots.end(),
                         std::min(pa[d], pb[d])
                     );
                     knot_at != sknots.end() && *knot_at < std::max(pa[d], pb[d]);
                     ++knot_at) {
                    const double knot = *knot_at;
                    double lo = a;
                    double hi = b;
                    for (int step = 0; step < 128; ++step) {
                        const double middle = 0.5 * (lo + hi);
                        if (!(middle > lo && middle < hi)) {
                            break;
                        }
                        if ((curve.point_at(middle)[d] - knot) * (pa[d] - knot) > 0.0) {
                            lo = middle;
                        } else {
                            hi = middle;
                        }
                    }
                    parameters.push_back(hi);
                }
            }
        }
    }
    std::sort(parameters.begin(), parameters.end());
    parameters.erase(std::unique(parameters.begin(), parameters.end()), parameters.end());
    return parameters;
}

/// Collect pcurve span knots and parameter crossings with surface knot lines.
std::vector<double> boundary_parameters(
    const NurbsCurve& curve,
    const std::array<std::vector<double>, 2>& surface_knots,
    bool across_u = false
) {
    std::vector<double> parameters = curve.get_span_vector();
    if (curve.degree() != 1 || curve.cv_count() != 2) {
        return nonlinear_boundary_parameters(curve, surface_knots, std::move(parameters));
    }

    const double scale = std::max(curve.weight(0), curve.weight(1));
    const double first_weight = curve.weight(0) / scale;
    const double last_weight = curve.weight(1) / scale;
    if (!(first_weight > 0.0) || !(last_weight > 0.0) || !std::isfinite(scale))
        throw std::invalid_argument("Native BRep volume requires positive finite pcurve weights");

    int first_axis = 1;
    if (across_u)
        first_axis = 0;
    for (int d = first_axis; d < 2; ++d) {
        const double first = curve.get_cv(0)[d];
        const double last = curve.get_cv(1)[d];
        for (double knot : surface_knots[static_cast<size_t>(d)]) {
            if (knot <= std::min(first, last) || knot >= std::max(first, last))
                continue;

            const double a = first_weight * (first - knot);
            const double b = last_weight * (last - knot);
            const double fraction = -a / (b - a);
            const double parameter =
                curve.domain_start() + fraction * (curve.domain_end() - curve.domain_start());
            if (parameter > curve.domain_start() && parameter < curve.domain_end())
                parameters.push_back(parameter);
        }
    }

    std::sort(parameters.begin(), parameters.end());
    parameters.erase(std::unique(parameters.begin(), parameters.end()), parameters.end());
    return parameters;
}

/// Return corner index in [0, 3] when UV point coincides with a surface domain corner, else -1.
int rectangle_corner(const Point& point, const NurbsSurface& surface) {
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    if (point[0] == u.first && point[1] == v.first)
        return 0;
    if (point[0] == u.second && point[1] == v.first)
        return 1;
    if (point[0] == u.second && point[1] == v.second)
        return 2;
    if (point[0] == u.first && point[1] == v.second)
        return 3;

    return -1;
}

/// Return +1 or -1 when face is bounded by the exact UV rectangle of surface, else 0.
int rectangle_orientation(const BRep& brep, int face, const NurbsSurface& surface) {
    const BRepFace& boundary = brep.m_faces[face];
    if (boundary.wires.size() != 1)
        return 0;

    const std::vector<BRepRef> edges = brep.wire_edges(boundary.wires[0]);
    if (edges.size() != 4)
        return 0;

    int orientation = 0;
    unsigned int corners = 0;
    for (const BRepRef& edge : edges) {
        if (edge.orientation != BRepOrientation::Forward &&
            edge.orientation != BRepOrientation::Reversed)
            return 0;

        const int index = brep.pcurve_index(edge.index, face, edge.orientation);
        if (index < 0)
            return 0;

        const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
        if (curve.degree() != 1 ||
            curve.cv_count() != 2 ||
            !(curve.weight(0) > 0.0) ||
            !(curve.weight(1) > 0.0))
            return 0;

        int cv_start = 0;
        int cv_end = 1;
        if (edge.orientation == BRepOrientation::Reversed) {
            cv_start = 1;
            cv_end = 0;
        }
        const int first = rectangle_corner(curve.get_cv(cv_start), surface);
        const int last = rectangle_corner(curve.get_cv(cv_end), surface);
        if (first < 0 || last < 0 || (corners & (1u << first)) != 0)
            return 0;

        int sign = 0;
        if (last == (first + 1) % 4)
            sign = 1;
        else if (last == (first + 3) % 4)
            sign = -1;
        if (sign == 0 || (orientation != 0 && sign != orientation))
            return 0;

        orientation = sign;
        corners |= 1u << first;
    }

    if (corners == 15u)
        return orientation;

    return 0;
}

/// Evaluate Legendre polynomial P_degree(parameter) and its derivative.
std::pair<double, double> legendre(int degree, double parameter) {
    double previous = 1.0;
    double value = parameter;
    for (int i = 2; i <= degree; ++i) {
        const double next = ((2 * i - 1) * parameter * value - (i - 1) * previous) / i;
        previous = value;
        value = next;
    }

    return {value, degree * (parameter * value - previous) / (parameter * parameter - 1.0)};
}

/// Build exact Gauss-Legendre rule of order ceil((3 * degree + 1) / 2) for polynomial volume.
std::vector<std::pair<double, double>> polynomial_rule(int degree) {
    const int count = (3 * degree + 1) / 2;
    std::vector<std::pair<double, double>> result(static_cast<size_t>(count));
    for (int i = 0; i < (count + 1) / 2; ++i) {
        double point = std::cos(std::numbers::pi * (i + 0.75) / (count + 0.5));
        bool converged = false;
        for (int step = 0; step < 24; ++step) {
            const std::pair<double, double> value = legendre(count, point);
            const double change = value.first / value.second;
            point -= change;
            if (std::abs(change) <= 4.0 * std::numeric_limits<double>::epsilon()) {
                converged = true;
                break;
            }
        }
        if (!converged)
            throw std::runtime_error("Native BRep polynomial quadrature rule did not converge");

        const double derivative = legendre(count, point).second;
        const double weight = 2.0 / ((1.0 - point * point) * derivative * derivative);
        result[static_cast<size_t>(i)] = {-point, weight};
        result[static_cast<size_t>(count - 1 - i)] = {point, weight};
    }

    return result;
}

/// Integrate untrimmed polynomial surface volume exactly across all knot cells with Kahan sum.
double polynomial_volume(SurfaceEvaluator& surface, int orientation, Work& work) {
    const std::vector<std::pair<double, double>> u_rule =
        polynomial_rule(surface.surface.degree(0));
    const std::vector<std::pair<double, double>> v_rule =
        polynomial_rule(surface.surface.degree(1));
    const std::vector<double>& u = surface.knots[0];
    const std::vector<double>& v = surface.knots[1];
    double value = 0.0;
    double compensation = 0.0;

    for (size_t i = 1; i < u.size(); ++i) {
        for (size_t j = 1; j < v.size(); ++j) {
            ++work.total;
            if (work.total > work.limit)
                throw std::runtime_error("Native BRep volume exceeded its quadrature budget");

            const double du = (u[i] - u[i - 1]) * 0.5;
            const double dv = (v[j] - v[j - 1]) * 0.5;
            const double um = u[i - 1] + du;
            const double vm = v[j - 1] + dv;
            double cell = 0.0;
            for (const std::pair<double, double>& a : u_rule) {
                for (const std::pair<double, double>& b : v_rule) {
                    const double f_val =
                        surface.integrand(um + du * a.first, vm + dv * b.first);
                    cell += a.second * b.second * f_val;
                }
            }
            const double contribution = du * dv * cell - compensation;
            const double next = value + contribution;
            compensation = (next - value) - contribution;
            value = next;
        }
    }

    return orientation * value;
}

/// Return wire edge uses excluding non-bounding Internal and External embedded edges.
std::vector<BRepRef> bounding_edges(const BRep& brep, const BRepRef& wire) {
    std::vector<BRepRef> result;
    for (const BRepRef& edge : brep.wire_edges(wire)) {
        if (edge.orientation != BRepOrientation::Internal &&
            edge.orientation != BRepOrientation::External)
            result.push_back(edge);
    }

    return result;
}

/// Accumulate interval flux bound across [original, anchor] x [lo, hi] for one open trim gap.
bool accumulate_gauge_cells(
    const NurbsSurface& surface,
    const std::vector<double>& u,
    const std::vector<double>& v,
    Work& work,
    nurbs_interval::Interval& error
) {
    const std::vector<double> full_v = surface.get_span_vector(1);
    for (size_t x = 1; x < u.size(); ++x) {
        for (size_t y = 1; y < v.size(); ++y) {
            ++work.inner;
            if (++work.total > work.limit) {
                throw std::runtime_error("Native BRep volume exceeded its quadrature budget");
            }
            const size_t upper = static_cast<size_t>(
                std::upper_bound(full_v.begin(), full_v.end(), v[y - 1]) - full_v.begin()
            );
            const size_t row = std::min(upper, full_v.size() - 1) - 1;
            nurbs_interval::SurfaceBounds bounds{};
            const bool ok = nurbs_interval::bezier_bounds(
                surface,
                {u[x - 1], u[x], full_v[row], full_v[row + 1]},
                {0.0, 0.0, 0.0},
                bounds,
                true,
                false
            );
            if (!ok) {
                return false;
            }

            nurbs_interval::Interval flux;
            for (int d = 0; d < 3; ++d) {
                const int c1 = (d + 1) % 3;
                const int c2 = (d + 2) % 3;
                const nurbs_interval::Interval cross =
                    bounds.derivative[0][c1] * bounds.derivative[1][c2] -
                    bounds.derivative[0][c2] * bounds.derivative[1][c1];
                flux = flux + bounds.point[d] * cross / nurbs_interval::Interval(3);
            }
            const nurbs_interval::Interval du_iv =
                nurbs_interval::Interval(u[x]) - nurbs_interval::Interval(u[x - 1]);
            const nurbs_interval::Interval dv_iv =
                nurbs_interval::Interval(v[y]) - nurbs_interval::Interval(v[y - 1]);
            const nurbs_interval::Interval box = flux * du_iv * dv_iv;
            if (!nurbs_interval::finite(box)) {
                return false;
            }
            error = error + nurbs_interval::Interval(nurbs_interval::magnitude(box));
        }
    }
    return true;
}

/// Enclose v-interval spanned by open trim junction between consecutive wire edges.
bool junction_v_bounds(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    const BRepRef& previous,
    const BRepRef& next,
    double& lo,
    double& hi
) {
    const int pi = brep.pcurve_index(previous.index, face, previous.orientation);
    const int ni = brep.pcurve_index(next.index, face, next.orientation);
    if (pi < 0 || ni < 0) {
        return false;
    }
    const NurbsCurve& pc = brep.m_curves_2d[pi].nurbs();
    const NurbsCurve& nc = brep.m_curves_2d[ni].nurbs();
    double pt = pc.domain_end();
    if (previous.orientation == BRepOrientation::Reversed) {
        pt = pc.domain_start();
    }
    double nt = nc.domain_start();
    if (next.orientation == BRepOrientation::Reversed) {
        nt = nc.domain_end();
    }

    nurbs_interval::CurveBounds a{};
    nurbs_interval::CurveBounds b{};
    const bool has_a = nurbs_interval::curve_bounds(
        pc,
        {pt, pt},
        {0.0, 0.0, 0.0},
        a
    );
    const bool has_b = nurbs_interval::curve_bounds(
        nc,
        {nt, nt},
        {0.0, 0.0, 0.0},
        b
    );
    if (!has_a || !has_b) {
        return false;
    }
    lo = std::min(a.point[1].lo, b.point[1].lo);
    hi = std::max(a.point[1].hi, b.point[1].hi);
    const std::pair<double, double> vd = surface.domain(1);
    return std::isfinite(lo) && std::isfinite(hi) && lo >= vd.first && hi <= vd.second;
}

/// Bound double-integral volume drift from shifting u-primitive anchor across open trim gaps.
double gauge_error(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    double anchor,
    Work& work
) {
    const double original = surface.domain(0).first;
    if (anchor == original) {
        return 0.0;
    }

    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> u = {original};
    for (double knot : surface.get_span_vector(0)) {
        if (knot > original && knot < anchor) {
            u.push_back(knot);
        }
    }
    u.push_back(anchor);

    nurbs_interval::Interval error;
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        const std::vector<BRepRef> edges = bounding_edges(brep, wire);
        for (size_t i = 0; i < edges.size(); ++i) {
            double lo = 0.0;
            double hi = 0.0;
            const bool ok_v = junction_v_bounds(
                brep,
                face,
                surface,
                edges[i],
                edges[(i + 1) % edges.size()],
                lo,
                hi
            );
            if (!ok_v) {
                return inf;
            }
            if (lo == hi) {
                continue;
            }
            std::vector<double> v = {lo};
            for (double knot : surface.get_span_vector(1)) {
                if (knot > lo && knot < hi) {
                    v.push_back(knot);
                }
            }
            v.push_back(hi);
            if (!accumulate_gauge_cells(
                    surface,
                    u,
                    v,
                    work,
                    error
                )) {
                return inf;
            }
        }
    }

    if (nurbs_interval::finite(error)) {
        return error.hi;
    }
    return inf;
}

/// Compute UV control-point bounding box enclosing all pcurves of face within surface domain.
std::array<double, 4> trim_hull(
    const BRep& brep,
    int face,
    const NurbsSurface& surface
) {
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const std::array<double, 4> entire = {u.first, u.second, v.first, v.second};
    const double inf = std::numeric_limits<double>::infinity();
    std::array<double, 4> result = {inf, -inf, inf, -inf};

    for (const BRepRef& wire : brep.m_faces[face].wires) {
        for (const BRepRef& edge : brep.wire_edges(wire)) {
            const int index = brep.pcurve_index(edge.index, face, edge.orientation);
            if (index < 0)
                return entire;

            const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
            for (int i = 0; i < curve.cv_count(); ++i) {
                const double w = curve.weight(i);
                if (!std::isfinite(w) || w <= 0.0)
                    return entire;

                for (int d = 0; d < 2; ++d) {
                    nurbs_interval::Interval point(curve.cv(i)[d]);
                    if (curve.is_rational())
                        point = point / nurbs_interval::Interval(w);
                    if (!nurbs_interval::finite(point))
                        return entire;

                    const size_t base = static_cast<size_t>(2 * d);
                    result[base] = std::min(result[base], point.lo);
                    result[base + 1] = std::max(result[base + 1], point.hi);
                }
            }
        }
    }

    if (result[0] < u.first || result[1] > u.second || result[2] < v.first || result[3] > v.second)
        return entire;

    return result;
}

/// Compute straight UV junction segment {u0, v0, u1, v1, u_periods} closing edge i to edge i + 1.
std::array<double, 5> junction(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    const std::vector<BRepRef>& edges,
    size_t i
) {
    std::array<double, 5> gap{};
    for (size_t k = 0; k < 2; ++k) {
        const BRepRef& edge = edges[(i + k) % edges.size()];
        const int index = brep.pcurve_index(edge.index, face, edge.orientation);
        if (index < 0)
            throw std::runtime_error("Native BRep volume requires every face pcurve");

        const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
        double param = curve.domain_start();
        if ((edge.orientation == BRepOrientation::Reversed) == (k == 1))
            param = curve.domain_end();
        const Point point = curve.point_at(param);
        gap[2 * k] = point[0];
        gap[2 * k + 1] = point[1];
    }

    for (int d = 0; d < 2; ++d) {
        const size_t axis = static_cast<size_t>(d);
        const std::pair<double, double> domain = surface.domain(d);
        const double period = domain.second - domain.first;
        double periods = 0.0;
        if (surface.is_closed(d))
            periods = std::round((gap[2 + axis] - gap[axis]) / period);
        if (periods != 0.0) {
            const double shifted = gap[2 + axis] - period * periods;
            gap[2 + axis] = std::clamp(shifted, domain.first, domain.second);
        }
        if (d == 0)
            gap[4] = periods;
    }

    return gap;
}

/// Subtract directed gauge error residual from tolerance when residual fits within tolerance / 8.
bool reserve_gauge_tolerance(double residual, double& tolerance) {
    if (!std::isfinite(residual) || residual > tolerance * 0.125)
        return false;

    const nurbs_interval::Interval remaining =
        nurbs_interval::Interval(tolerance) - nurbs_interval::Interval(residual);
    if (!nurbs_interval::finite(remaining) || remaining.lo <= 0.0)
        return false;

    tolerance = remaining.lo;
    return true;
}

/// Work-charging callback functor for plane::Primitive coefficient construction.
struct PlaneChargeCallback {
    Work* work = nullptr; // Mutable workload tracker.

    /// Charge one polynomial coefficient operation against work->limit.
    void operator()() const {
        ++work->polynomial_coefficients;
        ++work->total;
        if (work->total > work->limit)
            throw std::runtime_error("Native BRep volume exceeded its quadrature budget");
    }
};

/// Budget and gauge-residual admission callback functor for plane::Primitive construction.
struct PlanePermitCallback {
    const BRep* brep = nullptr; // Owning BRep model.
    int face = -1; // Face index being integrated.
    const NurbsSurface* surface = nullptr; // Normalized local NURBS surface.
    Work* work = nullptr; // Mutable workload tracker.
    double* residual = nullptr; // Output gauge error residual.
    double* tolerance = nullptr; // Mutable face tolerance reduced by reserved residual.

    /// Verify remaining work budget and reserve gauge error residual before building cells.
    bool operator()(double anchor, size_t required) const {
        *residual = gauge_error(
            *brep,
            face,
            *surface,
            anchor,
            *work
        );
        return work->total < work->limit &&
               required <= work->limit - work->total &&
               reserve_gauge_tolerance(*residual, *tolerance);
    }
};

/// Path functor returning {u, v, dv/dt} along a 2D NURBS pcurve.
struct PcurveBoundaryPath {
    const NurbsCurve* curve = nullptr; // 2D UV pcurve.

    /// Evaluate {u, v, dv/dt} at pcurve parameter.
    std::array<double, 3> operator()(double parameter) const {
        std::array<xyz, 3> d{};
        if (!curve->jet(parameter, 1, d))
            throw std::runtime_error("Native BRep volume could not evaluate a pcurve");
        return {d[0][0], d[0][1], d[1][1]};
    }
};

/// Path functor returning {u, v, dv/dt} along a straight UV junction gap segment.
struct JunctionBoundaryPath {
    std::array<double, 5> gap{}; // Straight UV junction {u0, v0, u1, v1, u_periods}.

    /// Evaluate {u, v, dv/dt} at segment parameter t in [0, 1].
    std::array<double, 3> operator()(double t) const {
        return {
            gap[0] + t * (gap[2] - gap[0]),
            gap[1] + t * (gap[3] - gap[1]),
            gap[3] - gap[1],
        };
    }
};

/// Interval-valued boundary flux integrand using a cached plane::Primitive.
template <typename Path>
struct CachedBoundaryIntegrand {
    const Path* path = nullptr; // Boundary UV path functor.
    const plane::Primitive* cache = nullptr; // Precomputed polynomial primitive cache.
    int face = -1; // Face index for nonfinite witness diagnostics.

    /// Evaluate enclosed primitive(u, v) * dv interval at path parameter.
    nurbs_interval::Interval operator()(double parameter) const {
        const std::array<double, 3> sample = (*path)(parameter);
        const double u = sample[0];
        const double v = sample[1];
        const double dv = sample[2];
        if (dv == 0.0)
            return nurbs_interval::Interval();

        const nurbs_interval::Interval prim = cache->at(u, v);
        const nurbs_interval::Interval integrand = prim * nurbs_interval::Interval(dv);
        if (!nurbs_interval::finite(integrand)) {
            const nlohmann::ordered_json witness = {
                {"face", face},
                {"parameter", parameter},
                {"uv", {u, v}},
                {"dv_dt", dv},
                {
                    "cache_domain",
                    {cache->u.front(), cache->u.back(), cache->v.front(), cache->v.back()},
                },
                {"primitive", {prim.lo, prim.hi}},
            };
            throw std::runtime_error(
                "Native polynomial volume has a nonfinite boundary integrand; uv_witness: " +
                witness.dump()
            );
        }

        return integrand;
    }
};

/// Adaptive double-valued boundary flux integrand evaluating inner u-primitives on demand.
template <typename Path>
struct AdaptiveBoundaryIntegrand {
    const Path* path = nullptr; // Boundary UV path functor.
    SurfaceEvaluator* evaluator = nullptr; // Span-cached surface flux evaluator.
    double inner_tolerance = 0.0; // Inner u-integral tolerance (tolerance * 0.05).
    Work* work = nullptr; // Mutable workload tracker.
    int support = -1; // Surface index key for sum replay.
    double anchor = 0.0; // Anchor u coordinate for inner integral.
    Sums* sums = nullptr; // Cross-pass quadrature sum cache.

    /// Evaluate primitive(u, v) * dv at path parameter.
    double operator()(double parameter) const {
        const std::array<double, 3> sample = (*path)(parameter);
        if (sample[2] == 0.0)
            return 0.0;

        const double prim = primitive(
            *evaluator,
            sample[0],
            sample[1],
            inner_tolerance,
            *work,
            support,
            anchor,
            *sums
        );
        return prim * sample[2];
    }
};

/// Integrate boundary flux along path over [first, last] via polynomial cache or adaptive rule.
template <typename Path>
double integrate_boundary_path(
    const Path& path,
    double first,
    double last,
    double allowed,
    int face,
    const plane::Primitive* cache,
    SurfaceEvaluator& evaluator,
    double tolerance,
    Work& work,
    int support,
    double anchor,
    Sums& sums
) {
    if (cache != nullptr) {
        const CachedBoundaryIntegrand<Path> fn{&path, cache, face};
        return integrate_polynomial(
            fn,
            first,
            last,
            allowed,
            work
        );
    }

    const AdaptiveBoundaryIntegrand<Path> fn{
        &path,
        &evaluator,
        tolerance * 0.05,
        &work,
        support,
        anchor,
        &sums,
    };
    return integrate(
        fn,
        first,
        last,
        allowed,
        work
    );
}

/// Integrand evaluating full-period u-seam inner flux at parameter v.
struct SeamCrossingIntegrand {
    SurfaceEvaluator* evaluator = nullptr; // Span-cached surface flux evaluator.
    double u_start = 0.0; // Lower u-domain boundary.
    double u_end = 0.0; // Upper u-domain boundary.
    double inner_tolerance = 0.0; // Inner u-integral tolerance (tolerance * 0.05).
    Work* work = nullptr; // Mutable workload tracker.
    int support = -1; // Surface index key for sum replay.
    Sums* sums = nullptr; // Cross-pass quadrature sum cache.

    /// Evaluate full-u inner primitive from u_start to u_end at parameter v.
    double operator()(double v) const {
        return primitive(
            *evaluator,
            u_end,
            v,
            inner_tolerance,
            *work,
            support,
            u_start,
            *sums
        );
    }
};

/// Build or reuse plane::Primitive cache for face when cached is true and gauge error fits.
std::shared_ptr<const plane::Primitive> resolve_face_primitive_cache(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    double& tolerance,
    Work& work,
    Sums& sums,
    bool cached
) {
    std::map<int, std::pair<std::shared_ptr<const plane::Primitive>, double>>::const_iterator
        stored = sums.primitives.end();
    if (cached)
        stored = sums.primitives.find(face);

    if (stored != sums.primitives.end()) {
        if (reserve_gauge_tolerance(stored->second.second, tolerance))
            return stored->second.first;
        return nullptr;
    }

    double residual = NAN;
    size_t remaining = 0;
    if (cached && work.total < work.limit)
        remaining = work.limit - work.total;

    const PlaneChargeCallback charge{&work};
    const PlanePermitCallback permit{
        &brep,
        face,
        &surface,
        &work,
        &residual,
        &tolerance,
    };
    std::shared_ptr<const plane::Primitive> built = std::make_shared<const plane::Primitive>(
        surface,
        trim_hull(brep, face, surface),
        remaining,
        charge,
        permit
    );
    if (!built->cells.empty()) {
        if (cached)
            sums.primitives[face] = {built, residual};
        return built;
    }

    return nullptr;
}

/// Build or reuse ruled::Primitive cache for order-2-in-v faces when plane cache is absent.
std::shared_ptr<ruled::Primitive> resolve_face_ruled_cache(
    const BRep& brep,
    int face,
    int support,
    const NurbsSurface& surface,
    Sums& sums,
    bool cached
) {
    if (!cached || surface.order(1) != 2) {
        return nullptr;
    }
    const bool uncropped = surface.get_span_vector(0).size() <= 17 || surface.is_closed(0);
    int key = -1 - face;
    if (uncropped && support >= 0) {
        key = support;
    }
    const std::map<int, std::shared_ptr<ruled::Primitive>>::const_iterator found =
        sums.ruled.find(key);
    if (found != sums.ruled.end()) {
        return found->second;
    }

    std::shared_ptr<ruled::Primitive> built =
        std::make_shared<ruled::Primitive>(surface, trim_hull(brep, face, surface));
    if (built->spans.empty()) {
        built = nullptr;
    }
    sums.ruled[key] = built;
    return built;
}

/// Integrate boundary flux contribution of one face wire edge and its junction gap.
double integrate_face_edge_volume(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    const std::vector<BRepRef>& edges,
    size_t e,
    const plane::Primitive* cache,
    SurfaceEvaluator& evaluator,
    double tolerance,
    Work& work,
    double anchor,
    Sums& sums,
    double& crossed
) {
    const BRepFace& boundary = brep.m_faces[face];
    const BRepRef& edge = edges[e];
    const int index = brep.pcurve_index(edge.index, face, edge.orientation);
    if (index < 0) {
        throw std::runtime_error("Native BRep volume requires every face pcurve");
    }

    const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
    std::map<std::pair<int, int>, std::vector<double>>::iterator known =
        sums.pieces.find({index, boundary.surface_index});
    if (known == sums.pieces.end()) {
        known = sums.pieces.emplace(
            std::pair<int, int>{index, boundary.surface_index},
            boundary_parameters(curve, evaluator.knots)
        ).first;
    }

    const std::vector<double>& knots = known->second;
    double sign = 1.0;
    if (edge.orientation == BRepOrientation::Reversed) {
        sign = -1.0;
    }
    const double denom = static_cast<double>((knots.size() + 1) * boundary.wires.size());
    const double allowed = tolerance / denom;
    const PcurveBoundaryPath pcurve_path{&curve};
    double value = 0.0;
    for (size_t i = 1; i < knots.size(); ++i) {
        value += sign * integrate_boundary_path(
            pcurve_path,
            knots[i - 1],
            knots[i],
            allowed,
            face,
            cache,
            evaluator,
            tolerance,
            work,
            boundary.surface_index,
            anchor,
            sums
        );
    }

    const std::array<double, 5> gap = junction(
        brep,
        face,
        surface,
        edges,
        e
    );
    if (gap[4] != 0.0 && std::isnan(crossed)) {
        crossed = gap[1];
    }
    if (gap[4] != 0.0) {
        const std::pair<double, double> u_dom = surface.domain(0);
        const SeamCrossingIntegrand seam_fn{
            &evaluator,
            u_dom.first,
            u_dom.second,
            tolerance * 0.05,
            &work,
            boundary.surface_index,
            &sums,
        };
        value += gap[4] * integrate(
            seam_fn,
            crossed,
            gap[1],
            allowed,
            work
        );
    }
    if (gap[3] != gap[1]) {
        const JunctionBoundaryPath junction_path{gap};
        value += integrate_boundary_path(
            junction_path,
            0.0,
            1.0,
            allowed,
            face,
            cache,
            evaluator,
            tolerance,
            work,
            boundary.surface_index,
            anchor,
            sums
        );
    }
    return value;
}

/// Integrate boundary flux across all wires of face using resolved caches and u-anchor.
double integrate_face_wires(
    const BRep& brep,
    int face,
    const NurbsSurface& surface,
    const plane::Primitive* cache,
    SurfaceEvaluator& evaluator,
    double tolerance,
    Work& work,
    double anchor,
    Sums& sums
) {
    double value = 0.0;
    double crossed = NAN;
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        const std::vector<BRepRef> edges = bounding_edges(brep, wire);
        for (size_t e = 0; e < edges.size(); ++e) {
            value += integrate_face_edge_volume(
                brep,
                face,
                surface,
                edges,
                e,
                cache,
                evaluator,
                tolerance,
                work,
                anchor,
                sums,
                crossed
            );
        }
    }
    return value;
}

/// A face's normalized surface with its span cache, kept over the passes of one measure.
struct FaceEvaluator {
    NurbsSurface surface; // The surface in the normalized frame.
    SurfaceEvaluator evaluator; // Span-cached evaluator over surface.
    int rectangle = 0; // Orientation of a face covering the whole rectangle, else 0.

    /// Normalize the surface of a face and prepare its evaluator.
    FaceEvaluator(const BRep& brep, int face, const Frame& bounds)
        : surface(
              local_surface(brep.m_surfaces[brep.m_faces[face].surface_index].nurbs(), bounds)
          ),
          evaluator(surface),
          rectangle(rectangle_orientation(brep, face, surface)) {
    }
};

/// The evaluator of a face, made once per measure when cached.
std::shared_ptr<FaceEvaluator> face_evaluator(
    const BRep& brep,
    int face,
    const Frame& bounds,
    Sums& sums,
    bool cached
) {
    if (!cached)
        return std::make_shared<FaceEvaluator>(brep, face, bounds);

    std::shared_ptr<FaceEvaluator>& kept = sums.evaluators[face];
    if (!kept)
        kept = std::make_shared<FaceEvaluator>(brep, face, bounds);

    return kept;
}

/// Integrate normalized signed radial volume share of one trimmed BRep face.
double face_volume(
    const BRep& brep,
    int face,
    const Frame& bounds,
    double tolerance,
    Work& work,
    Sums& sums,
    bool cached = true
) {
    sums.active_ruled = nullptr;
    const BRepFace& boundary = brep.m_faces[face];
    const std::shared_ptr<FaceEvaluator> kept = face_evaluator(
        brep,
        face,
        bounds,
        sums,
        cached
    );
    const NurbsSurface& surface = kept->surface;
    SurfaceEvaluator& evaluator = kept->evaluator;
    const int rectangle = kept->rectangle;
    if (!surface.is_rational() && rectangle != 0 &&
        surface.degree(0) <= 21 && surface.degree(1) <= 21) {
        return polynomial_volume(evaluator, rectangle, work);
    }

    const std::shared_ptr<const plane::Primitive> cache = resolve_face_primitive_cache(
        brep,
        face,
        surface,
        tolerance,
        work,
        sums,
        cached
    );
    std::shared_ptr<ruled::Primitive> ruled_cache;
    if (!cache) {
        ruled_cache = resolve_face_ruled_cache(
            brep,
            face,
            boundary.surface_index,
            surface,
            sums,
            cached
        );
    }
    sums.active_ruled = ruled_cache.get();
    const double lowest = trim_hull(brep, face, surface)[0];
    double anchor = evaluator.knots[0].front();
    if (std::isfinite(lowest)) {
        anchor = lowest;
    }

    const double value = integrate_face_wires(
        brep,
        face,
        surface,
        cache.get(),
        evaluator,
        tolerance,
        work,
        anchor,
        sums
    );
    sums.active_ruled = nullptr;
    return value;
}

/// Format diagnostic workload summary for a failed face volume integration.
std::string format_face_volume_error(
    const std::runtime_error& error,
    int face,
    const Work& before,
    const Work& work
) {
    return std::string(error.what()) + "; face=" + std::to_string(face) +
           ", total_work=" + std::to_string(work.total) +
           ", polynomial_coefficients=" + std::to_string(work.polynomial_coefficients) +
           ", face_inner=" + std::to_string(work.inner - before.inner) +
           ", face_outer=" + std::to_string(work.outer - before.outer) +
           ", inner_subdivisions=" + std::to_string(work.inner_subdivisions) +
           ", outer_subdivisions=" + std::to_string(work.outer_subdivisions) +
           ", inner_max_depth=" + std::to_string(work.inner_depth) +
           ", outer_max_depth=" + std::to_string(work.outer_depth);
}

/// Evaluate face_volume with cached primitive fallback and enriched workload error details.
double evaluate_face_volume_checked(
    const BRep& brep,
    int face_idx,
    const Frame& bounds,
    double face_tol,
    Work& work,
    Sums& sums
) {
    const Work before = work;
    try {
        try {
            return face_volume(
                brep,
                face_idx,
                bounds,
                face_tol,
                work,
                sums
            );
        } catch (const std::runtime_error&) {
            return face_volume(
                brep,
                face_idx,
                bounds,
                face_tol,
                work,
                sums,
                false
            );
        }
    } catch (const std::runtime_error& error) {
        throw std::runtime_error(
            format_face_volume_error(
                error,
                face_idx,
                before,
                work
            )
        );
    }
}

/// Sum normalized signed volume contributions across all oriented solid faces of brep.
double sum_volume(
    const BRep& brep,
    const Frame& bounds,
    double tolerance,
    Sums& sums,
    std::vector<double>* shares = nullptr
) {
    sums.begin_pass();
    Work work;
    const size_t face_scaled =
        size_t(30000) * static_cast<size_t>(std::max(0, brep.face_count()));
    work.limit = std::max(BUDGET, face_scaled);
    double total_vol = 0.0;

    for (const BRepSolid& solid : brep.m_solids) {
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation =
                    brep_compose(shell.orientation, face.orientation);
                if (orientation == BRepOrientation::Internal ||
                    orientation == BRepOrientation::External) {
                    continue;
                }

                double sign = 1.0;
                if (orientation == BRepOrientation::Reversed) {
                    sign = -1.0;
                }
                const double face_tol = tolerance / static_cast<double>(brep.face_count());
                const double delta = sign * evaluate_face_volume_checked(
                    brep,
                    face.index,
                    bounds,
                    face_tol,
                    work,
                    sums
                );
                total_vol += delta;
                if (shares != nullptr) {
                    (*shares)[static_cast<size_t>(face.index)] += delta;
                }
            }
        }
    }

    return total_vol;
}

// ═══════════════════════════════════════════════════════════════════════════
// Ruled boundary gap closure and ribbon error bounds
// ═══════════════════════════════════════════════════════════════════════════

/// Accumulated vector area, ruled gap closure volume, and pcurve ribbon areas in normalized frame.
struct Gaps {
    xyz area{0.0, 0.0, 0.0}; // Net boundary loop vector area in normalized coordinates.
    double volume = 0.0; // Ruled gap volume closing lifted trims to edges and vertices.
    double ribbon = 0.0; // Total ribbon area across unexcused edges.
    double given = 0.0; // Ribbon area across caller-excused pre-open edges.
};

/// Transform 3D point p into normalized local frame coordinates.
xyz to_local_point(const xyz& p, const Frame& bounds) {
    return xyz{
        (p[0] - bounds.origin[0]) / bounds.scale,
        (p[1] - bounds.origin[1]) / bounds.scale,
        (p[2] - bounds.origin[2]) / bounds.scale,
    };
}

/// Evaluate surface point and first partial derivatives at (u, v) or throw on jet failure.
std::array<xyz, 6> lift_surface_jet(const NurbsSurface& surface, double u, double v) {
    std::array<xyz, 6> d{};
    if (!surface.jet(
            u,
            v,
            1,
            d
        ))
        throw std::runtime_error("Native BRep vector area could not evaluate a surface");

    return d;
}

/// Evaluate normalized 3D edge curve point and pcurve-rate derivative at pcurve parameter.
std::array<xyz, 2> evaluate_shared_edge(
    const NurbsCurve* world_curve,
    const NurbsCurve& curve,
    const std::array<xyz, 2>& ends,
    const Frame& bounds,
    double parameter
) {
    if (world_curve == nullptr)
        return {ends[0], xyz{0.0, 0.0, 0.0}};

    const double rate =
        (world_curve->domain_end() - world_curve->domain_start()) /
        (curve.domain_end() - curve.domain_start());
    std::array<xyz, 3> d{};
    const double t = world_curve->domain_start() + (parameter - curve.domain_start()) * rate;
    if (!world_curve->jet(t, 1, d))
        throw std::runtime_error("Native BRep vector area could not evaluate an edge curve");

    return {to_local_point(d[0], bounds), d[1] * (rate / bounds.scale)};
}

/// Lifted boundary path sample holding UV jet {u, v, du, dv} and 3D edge {q, dq}.
struct LiftedSample {
    std::array<double, 4> uv{}; // Parameter position and velocity {u, v, du, dv}.
    xyz q{0.0, 0.0, 0.0}; // Normalized 3D target point on shared edge or vertex.
    xyz dq{0.0, 0.0, 0.0}; // Normalized 3D target derivative along parameter.
};

/// Path functor sampling a 2D pcurve paired with its 3D shared edge curve.
struct LiftedPcurvePath {
    const NurbsCurve* curve = nullptr; // 2D UV pcurve.
    const NurbsCurve* world_curve = nullptr; // Optional 3D edge curve (null if degenerated).
    const std::array<xyz, 2>* ends = nullptr; // Normalized start/end vertex positions.
    const Frame* bounds = nullptr; // Normalization frame.

    /// Sample UV jet and corresponding normalized 3D edge point and derivative at parameter.
    LiftedSample operator()(double parameter) const {
        std::array<xyz, 3> d{};
        if (!curve->jet(parameter, 1, d))
            throw std::runtime_error("Native BRep vector area could not evaluate a pcurve");
        const std::array<xyz, 2> q_dq = evaluate_shared_edge(
            world_curve,
            *curve,
            *ends,
            *bounds,
            parameter
        );
        return {{d[0][0], d[0][1], d[1][0], d[1][1]}, q_dq[0], q_dq[1]};
    }
};

/// Path functor sampling a straight UV junction segment ruled to a fixed corner vertex.
struct LiftedJunctionPath {
    std::array<double, 5> gap{}; // Straight UV junction {u0, v0, u1, v1, u_periods}.
    xyz corner{0.0, 0.0, 0.0}; // Normalized 3D corner vertex position.

    /// Sample straight UV segment jet and stationary corner target at t in [0, 1].
    LiftedSample operator()(double t) const {
        const std::array<double, 4> uv = {
            gap[0] + t * (gap[2] - gap[0]),
            gap[1] + t * (gap[3] - gap[1]),
            gap[2] - gap[0],
            gap[3] - gap[1],
        };
        return {uv, corner, xyz{0.0, 0.0, 0.0}};
    }
};

/// Integrate 16-point Gauss vector area and ruled gap closure volume along path over [first, last].
template <typename Path>
void accumulate_lifted_gap(
    const NurbsSurface& surface,
    double sign,
    const Path& path,
    double first,
    double last,
    Gaps& result
) {
    const double half = (last - first) * 0.5;
    for (size_t k = 0; k < 2 * NODES.size(); ++k) {
        double node_sign = -1.0;
        if (k % 2 != 0)
            node_sign = 1.0;
        const double t = first + half * (1.0 + node_sign * NODES[k / 2]);
        const LiftedSample sample = path(t);
        const std::array<xyz, 6> d = lift_surface_jet(
            surface,
            sample.uv[0],
            sample.uv[1]
        );
        const xyz dr = d[2] * sample.uv[2] + d[1] * sample.uv[3];
        const double weight = 0.5 * sign * half * WEIGHTS[k / 2];
        result.area += d[0].cross(dr) * weight;
        result.volume -= d[0].dot((dr + sample.dq).cross(sample.q - d[0])) * weight / 3.0;
    }
}

/// Sample 16-point Gauss ribbon gap areas across lifted pcurve uses of one shared edge.
void sample_edge_ribbon_lifts(
    const std::vector<std::tuple<const NurbsSurface*, const NurbsCurve*, double, double>>& lifts,
    bool is_given,
    Gaps& result
) {
    for (size_t k = 0; k < 2 * NODES.size() && lifts.size() > 1; ++k) {
        double node_sign = -1.0;
        if (k % 2 != 0) {
            node_sign = 1.0;
        }
        const double fraction = 0.5 * (1.0 + node_sign * NODES[k / 2]);
        std::vector<std::array<xyz, 6>> at(lifts.size());
        std::vector<std::array<xyz, 3>> pc(lifts.size());
        for (size_t i = 0; i < lifts.size(); ++i) {
            const NurbsSurface* surf = std::get<0>(lifts[i]);
            const NurbsCurve* crv = std::get<1>(lifts[i]);
            const double first = std::get<2>(lifts[i]);
            const double last = std::get<3>(lifts[i]);
            if (!crv->jet(first + fraction * (last - first), 1, pc[i])) {
                throw std::runtime_error("Native BRep vector area could not evaluate pcurve");
            }
            if (!surf->jet(
                    pc[i][0][0],
                    pc[i][0][1],
                    1,
                    at[i]
                )) {
                throw std::runtime_error("Native BRep vector area could not evaluate a surface");
            }
        }

        const double span_0 = std::get<3>(lifts[0]) - std::get<2>(lifts[0]);
        const xyz along = (at[0][2] * pc[0][1][0] + at[0][1] * pc[0][1][1]) * span_0;
        for (size_t i = 1; i < lifts.size(); ++i) {
            const xyz apart = at[i][0] - at[0][0];
            const double area_step =
                0.5 * WEIGHTS[k / 2] * std::sqrt(apart.dot(apart) * along.dot(along));
            if (is_given) {
                result.given += area_step;
            } else {
                result.ribbon += area_step;
            }
        }
    }
}

/// Accumulate pcurve-to-pcurve ribbon gap areas across all bounding multi-use edges.
void accumulate_edge_ribbons(
    const BRep& brep,
    const Frame& bounds,
    const std::vector<bool>& bounding,
    const std::vector<bool>& given,
    Gaps& result
) {
    std::map<int, NurbsSurface> surfaces;
    for (size_t e = 0; e < brep.m_edges.size(); ++e) {
        const BRepEdge& edge = brep.m_edges[e];
        std::vector<std::tuple<const NurbsSurface*, const NurbsCurve*, double, double>> lifts;
        for (const BRepCurveOnSurface& use : edge.pcurves) {
            const std::array<std::pair<int, std::array<double, 2>>, 2> slots = {
                std::pair<int, std::array<double, 2>>{use.curve_2d_index, use.range},
                std::pair<int, std::array<double, 2>>{use.curve_2d_index_2, use.range_2},
            };
            for (const std::pair<int, std::array<double, 2>>& slot : slots) {
                const int index = slot.first;
                const std::array<double, 2>& range = slot.second;
                if (index >= 0 && bounding[static_cast<size_t>(index)] && !edge.degenerated) {
                    std::map<int, NurbsSurface>::iterator found =
                        surfaces.find(use.surface_index);
                    if (found == surfaces.end()) {
                        found = surfaces.emplace(
                            use.surface_index,
                            local_surface(brep.m_surfaces[use.surface_index].nurbs(), bounds)
                        ).first;
                    }
                    const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
                    double r0 = range[0];
                    double r1 = range[1];
                    if (range[0] == range[1]) {
                        r0 = curve.domain_start();
                        r1 = curve.domain_end();
                    }
                    lifts.emplace_back(
                        &found->second,
                        &curve,
                        r0,
                        r1
                    );
                }
            }
        }
        sample_edge_ribbon_lifts(lifts, e < given.size() && given[e], result);
    }
}

/// Accumulate tetrahedral endpoint cap volumes bridging lifted pcurve ends to 3D vertices.
void accumulate_endpoint_caps(
    const NurbsSurface& surface,
    const NurbsCurve* world_curve,
    const NurbsCurve& curve,
    const std::array<xyz, 2>& ends,
    const Frame& bounds,
    double sign,
    bool rev,
    Gaps& result
) {
    for (int end = 0; end < 2; ++end) {
        double parameter = curve.domain_start();
        if (end != 0) {
            parameter = curve.domain_end();
        }
        const Point at = curve.point_at(parameter);
        const xyz r = lift_surface_jet(surface, at[0], at[1])[0];
        const xyz q = evaluate_shared_edge(
            world_curve,
            curve,
            ends,
            bounds,
            parameter
        )[0];
        double cap_sign = sign;
        if (rev == (end == 1)) {
            cap_sign = -sign;
        }
        const xyz end_pt = ends[static_cast<size_t>(end)];
        result.volume -= cap_sign * r.dot((end_pt - q).cross(q - r)) / 6.0;
    }
}

/// Accumulate boundary vector area and ruled gap closure volume for one wire edge and junction.
void accumulate_wire_edge_gaps(
    const BRep& brep,
    int face_idx,
    const NurbsSurface& surface,
    const std::array<std::vector<double>, 2>& knots,
    const std::vector<BRepRef>& edges,
    size_t e,
    double sign,
    const Frame& bounds,
    std::vector<bool>& bounding,
    Gaps& result
) {
    const BRepEdge& edge = brep.m_edges[edges[e].index];
    const bool rev = edges[e].orientation == BRepOrientation::Reversed;
    const int index = brep.pcurve_index(edges[e].index, face_idx, edges[e].orientation);
    if (index < 0) {
        throw std::runtime_error("Native BRep volume requires every face pcurve");
    }
    bounding[static_cast<size_t>(index)] = true;
    const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
    const std::array<xyz, 2> ends = {
        to_local_point(brep.m_vertices[edge.start_vertex].point, bounds),
        to_local_point(brep.m_vertices[edge.end_vertex].point, bounds),
    };
    const NurbsCurve* world_curve = nullptr;
    if (edge.curve_3d_index >= 0) {
        world_curve = &brep.m_curves_3d[edge.curve_3d_index].nurbs();
    }
    const std::vector<double> pieces = boundary_parameters(curve, knots, true);
    double edge_sign = sign;
    if (rev) {
        edge_sign = -sign;
    }
    const LiftedPcurvePath pcurve_path{&curve, world_curve, &ends, &bounds};
    for (size_t i = 1; i < pieces.size(); ++i) {
        accumulate_lifted_gap(
            surface,
            edge_sign,
            pcurve_path,
            pieces[i - 1],
            pieces[i],
            result
        );
    }
    accumulate_endpoint_caps(
        surface,
        world_curve,
        curve,
        ends,
        bounds,
        sign,
        rev,
        result
    );
    const std::array<double, 5> gap = junction(
        brep,
        face_idx,
        surface,
        edges,
        e
    );
    accumulate_lifted_gap(
        surface,
        sign,
        LiftedJunctionPath{gap, ends[static_cast<size_t>(!rev)]},
        0.0,
        1.0,
        result
    );
}

/// Accumulate boundary vector area and ruled gap closure volume for one oriented face.
void accumulate_face_gaps(
    const BRep& brep,
    int face_idx,
    double sign,
    const Frame& bounds,
    std::vector<bool>& bounding,
    Gaps& result
) {
    const NurbsSurface surface = local_surface(
        brep.m_surfaces[brep.m_faces[face_idx].surface_index].nurbs(),
        bounds
    );
    const std::array<std::vector<double>, 2> knots = {
        surface.get_span_vector(0),
        surface.get_span_vector(1),
    };
    for (const BRepRef& wire : brep.m_faces[face_idx].wires) {
        const std::vector<BRepRef> edges = bounding_edges(brep, wire);
        for (size_t e = 0; e < edges.size(); ++e) {
            accumulate_wire_edge_gaps(
                brep,
                face_idx,
                surface,
                knots,
                edges,
                e,
                sign,
                bounds,
                bounding,
                result
            );
        }
    }
}

/// Integrate boundary vector area, ruled gap closure volume, and optional edge ribbons.
Gaps gaps(
    const BRep& brep,
    const Frame& bounds,
    bool ribbons,
    const std::vector<bool>& given
) {
    Gaps result;
    std::vector<bool> bounding(brep.m_curves_2d.size(), false);

    for (const BRepSolid& solid : brep.m_solids) {
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation =
                    brep_compose(shell.orientation, face.orientation);
                if (orientation == BRepOrientation::Internal ||
                    orientation == BRepOrientation::External) {
                    continue;
                }

                double sign = 1.0;
                if (orientation == BRepOrientation::Reversed) {
                    sign = -1.0;
                }
                accumulate_face_gaps(
                    brep,
                    face.index,
                    sign,
                    bounds,
                    bounding,
                    result
                );
            }
        }
    }

    if (ribbons) {
        accumulate_edge_ribbons(
            brep,
            bounds,
            bounding,
            given,
            result
        );
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Solid isolation and volume drivers
// ═══════════════════════════════════════════════════════════════════════════

/// Convert normalized net area and ribbon gaps into world-space volume closure uncertainty.
double closure_error(const Gaps& open, const Frame& bounds) {
    const double net_area = std::max(0.0, std::sqrt(open.area.dot(open.area)) - open.given);
    return (net_area + open.ribbon) * bounds.reach / 3.0 * bounds.scale * bounds.scale;
}

/// Refine coarse normalized volume estimate until signal exceeds 100 * coarse or floor.
double estimate_coarse_volume(
    const BRep& brep,
    const Frame& bounds,
    double tolerance,
    Sums& sums,
    double& coarse
) {
    coarse = 1e-4;
    double estimate = sum_volume(
        brep,
        bounds,
        coarse,
        sums
    );
    const double floor_tol = tolerance * 0.01;
    for (int pass = 0;
         pass < 256 && std::abs(estimate) < 100.0 * coarse && coarse > floor_tol;
         ++pass) {
        coarse = std::max(floor_tol, std::min(coarse * 1e-2, std::abs(estimate) * 1e-2));
        estimate = sum_volume(
            brep,
            bounds,
            coarse,
            sums
        );
    }
    return estimate;
}

/// Measure signed volume and closure error without running solid topology validation.
Volume measure_unchecked(
    const BRep& brep,
    double tolerance,
    bool ribbons,
    const std::vector<bool>& given = {},
    bool* rough = nullptr
) {
    if (!brep.is_nurbs()) {
        return measure_unchecked(
            brep.as_nurbs(),
            tolerance,
            ribbons,
            given,
            rough
        );
    }
    if (!std::isfinite(tolerance) || tolerance <= 0.0) {
        throw std::invalid_argument("Native BRep volume requires positive relative tolerance");
    }
    if (brep.face_count() == 0) {
        return {0.0, 0.0};
    }

    const Frame bounds = frame(brep);
    Sums sums;
    double coarse = 1e-4;
    const double estimate = estimate_coarse_volume(
        brep,
        bounds,
        tolerance,
        sums,
        coarse
    );
    const double cube = bounds.scale * bounds.scale * bounds.scale;
    const Gaps open = gaps(
        brep,
        bounds,
        ribbons,
        given
    );
    if (rough != nullptr) {
        *rough = std::abs(estimate + open.volume) >= 10.0 * coarse;
        if (*rough) {
            return {(estimate + open.volume) * cube, closure_error(open, bounds)};
        }
    }

    const double requested = tolerance * std::abs(estimate) * 0.1;
    const double min_res = 64.0 * std::numeric_limits<double>::epsilon() * std::abs(estimate);
    if (estimate != 0.0 && requested < min_res) {
        throw std::runtime_error("Native BRep volume tolerance is below numerical resolution");
    }
    sums.record = false;
    double refined = 0.0;
    if (estimate != 0.0) {
        refined = sum_volume(
            brep,
            bounds,
            requested,
            sums
        );
    }
    return {(refined + open.volume) * cube, closure_error(open, bounds)};
}

/// Validate closed solid preconditions and measure signed volume and optional closure error.
Volume measure(
    const BRep& brep,
    double tolerance,
    bool ribbons,
    const std::vector<bool>& given = {}
) {
    const nurbs_memo::Scope memo;
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("Native BRep volume requires positive relative tolerance");
    if (brep.face_count() == 0)
        return {0.0, 0.0};
    if (!brep.is_solid())
        throw std::invalid_argument("Native BRep volume requires a closed oriented solid");

    if (brep.is_nurbs()) {
        return measure_unchecked(
            brep,
            tolerance,
            ribbons,
            given
        );
    }

    return measure_unchecked(
        brep.as_nurbs(),
        tolerance,
        ribbons,
        given
    );
}

/// Remapping workspace extracting one BRepSolid and its referenced geometry into a standalone BRep.
struct SingleSolidExtractor {
    const BRep& brep; // Source multi-solid BRep.
    BRep part{}; // Output single-solid BRep.
    std::map<int, int> surf_map{}; // Source-to-part surface index map.
    std::map<int, int> c3_map{}; // Source-to-part 3D curve index map.
    std::map<int, int> c2_map{}; // Source-to-part 2D pcurve index map.
    std::map<int, int> v_map{}; // Source-to-part vertex index map.
    std::map<int, int> e_map{}; // Source-to-part edge index map.
    std::map<int, int> f_map{}; // Source-to-part face index map.

    /// Construct extractor bound to source brep.
    explicit SingleSolidExtractor(const BRep& source)
        : brep(source) {
    }

    /// Map or copy vertex v into part.
    int map_v(int v) {
        if (v < 0)
            return -1;
        const std::pair<std::map<int, int>::iterator, bool> ins =
            v_map.emplace(v, static_cast<int>(part.m_vertices.size()));
        if (ins.second)
            part.m_vertices.push_back(brep.m_vertices[v]);
        return ins.first->second;
    }

    /// Map or copy surface s into part.
    int map_s(int s) {
        const std::pair<std::map<int, int>::iterator, bool> ins =
            surf_map.emplace(s, static_cast<int>(part.m_surfaces.size()));
        if (ins.second)
            part.m_surfaces.push_back(brep.m_surfaces[s]);
        return ins.first->second;
    }

    /// Map or copy 2D curve c into part.
    int map_c2(int c) {
        if (c < 0)
            return -1;
        const std::pair<std::map<int, int>::iterator, bool> ins =
            c2_map.emplace(c, static_cast<int>(part.m_curves_2d.size()));
        if (ins.second)
            part.m_curves_2d.push_back(brep.m_curves_2d[c]);
        return ins.first->second;
    }

    /// Map or copy edge edge_index and its active pcurves on mapped surfaces into part.
    int map_edge(int edge_index) {
        const std::pair<std::map<int, int>::iterator, bool> eit =
            e_map.emplace(edge_index, static_cast<int>(part.m_edges.size()));
        if (!eit.second)
            return eit.first->second;

        BRepEdge e = brep.m_edges[edge_index];
        if (e.curve_3d_index >= 0) {
            const std::pair<std::map<int, int>::iterator, bool> cit =
                c3_map.emplace(e.curve_3d_index, static_cast<int>(part.m_curves_3d.size()));
            if (cit.second)
                part.m_curves_3d.push_back(brep.m_curves_3d[e.curve_3d_index]);
            e.curve_3d_index = cit.first->second;
        }
        e.start_vertex = map_v(e.start_vertex);
        e.end_vertex = map_v(e.end_vertex);

        std::vector<BRepCurveOnSurface> pcs;
        for (BRepCurveOnSurface pc : e.pcurves) {
            const std::map<int, int>::const_iterator sit = surf_map.find(pc.surface_index);
            if (sit != surf_map.end()) {
                pc.surface_index = sit->second;
                pc.curve_2d_index = map_c2(pc.curve_2d_index);
                pc.curve_2d_index_2 = map_c2(pc.curve_2d_index_2);
                pcs.push_back(pc);
            }
        }
        e.pcurves = std::move(pcs);
        part.m_edges.push_back(std::move(e));
        return eit.first->second;
    }
};

/// Extract solid solid_index and its referenced geometry into a standalone single-solid BRep.
BRep single_solid(const BRep& brep, int solid_index) {
    if (solid_index < 0 || solid_index >= static_cast<int>(brep.m_solids.size()))
        return {};

    SingleSolidExtractor ext(brep);
    for (const BRepRef& shell : brep.m_solids[solid_index].shells) {
        for (const BRepRef& face : brep.m_shells[shell.index].faces)
            (void)ext.map_s(brep.m_faces[face.index].surface_index);
    }

    std::vector<BRepRef> shells;
    for (const BRepRef& shell : brep.m_solids[solid_index].shells) {
        std::vector<BRepRef> face_refs;
        for (const BRepRef& face : brep.m_shells[shell.index].faces) {
            const std::pair<std::map<int, int>::iterator, bool> fit =
                ext.f_map.emplace(face.index, ext.part.face_count());
            if (fit.second) {
                BRepFace copy = brep.m_faces[face.index];
                copy.surface_index = ext.map_s(copy.surface_index);
                for (BRepRef& wire : copy.wires) {
                    BRepWire w = brep.m_wires[wire.index];
                    for (BRepRef& use : w.edges)
                        use.index = ext.map_edge(use.index);
                    wire.index = static_cast<int>(ext.part.m_wires.size());
                    ext.part.m_wires.push_back(std::move(w));
                }
                ext.part.m_faces.push_back(std::move(copy));
            }
            face_refs.push_back({fit.first->second, face.orientation});
        }
        shells.push_back({ext.part.add_shell(face_refs), shell.orientation});
    }

    ext.part.add_solid(shells);
    return std::move(ext.part);
}

/// Return arriving or departing 3D curve endpoint offset from its topological BRep vertex.
std::pair<int, Vector> edge_vertex_arm(const BRep& brep, const BRepRef& use, bool arrives) {
    const BRepEdge& edge = brep.m_edges[use.index];
    const bool last = arrives == (use.orientation != BRepOrientation::Reversed);
    int vtx = edge.start_vertex;
    if (last)
        vtx = edge.end_vertex;
    if (edge.curve_3d_index < 0)
        return {vtx, Vector(0.0, 0.0, 0.0)};

    const Curve& curve = brep.m_curves_3d[edge.curve_3d_index];
    std::pair<double, double> range = {edge.range[0], edge.range[1]};
    if (edge.range[0] == edge.range[1])
        range = curve.domain();

    double t = range.first;
    if (last)
        t = range.second;
    return {vtx, curve.point_at(t) - brep.m_vertices[vtx].point};
}

/// Return true when every shell reference in shells indexes a closed shell in brep.
bool all_shells_closed(const BRep& brep, const std::vector<BRepRef>& shells) {
    for (const BRepRef& shell : shells) {
        if (!brep.is_closed(shell.index))
            return false;
    }

    return true;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public API
// ═══════════════════════════════════════════════════════════════════════════

/// Integrate signed trimmed NURBS solid volume to relative tolerance without tessellation.
double volume(const BRep& brep, double tolerance) {
    return measure(brep, tolerance, false).value;
}

/// Compute signed volume and boundary closure error bound, excluding pre-open edges in given.
Volume volume_closure(
    const BRep& brep,
    double tolerance,
    const std::vector<bool>& given
) {
    return measure(
        brep,
        tolerance,
        true,
        given
    );
}

/// Compute the boundary closure error bound of volume_closure without integrating face volume.
double closure(const BRep& brep, const std::vector<bool>& given) {
    const nurbs_memo::Scope memo;
    if (brep.face_count() == 0)
        return 0.0;
    if (!brep.is_solid())
        throw std::invalid_argument("Native BRep volume requires a closed oriented solid");

    BRep converted;
    const BRep* body = &brep;
    if (!brep.is_nurbs()) {
        converted = brep.as_nurbs();
        body = &converted;
    }

    const Frame bounds = frame(*body);
    const Gaps open = gaps(
        *body,
        bounds,
        true,
        given
    );
    return closure_error(open, bounds);
}

/// Compute signed volume and closure error of a single solid in brep without brep_check.
Volume solid_volume_closure(const BRep& brep, int solid_index, double tolerance) {
    const nurbs_memo::Scope memo;
    return measure_unchecked(single_solid(brep, solid_index), tolerance, true);
}

/// Compute signed volume of one solid, returning early on a clear coarse pass when rough is set.
double solid_volume(
    const BRep& brep,
    int solid_index,
    double tolerance,
    bool* rough
) {
    const nurbs_memo::Scope memo;
    return measure_unchecked(
        single_solid(brep, solid_index),
        tolerance,
        false,
        {},
        rough
    ).value;
}

/// Compute per-vertex gap polygon area magnitudes spanned by incident 3D edge endpoints.
std::vector<double> vertex_gaps(const BRep& brep) {
    std::vector<Vector> open(brep.m_vertices.size(), Vector(0.0, 0.0, 0.0));
    for (const BRepSolid& solid : brep.m_solids) {
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation =
                    brep_compose(shell.orientation, face.orientation);
                if (orientation == BRepOrientation::Internal ||
                    orientation == BRepOrientation::External)
                    continue;

                double half_sign = 0.5;
                if (orientation == BRepOrientation::Reversed)
                    half_sign = -0.5;
                for (const BRepRef& wire : brep.m_faces[face.index].wires) {
                    const std::vector<BRepRef> edges = bounding_edges(brep, wire);
                    for (size_t i = 0; i < edges.size(); ++i) {
                        const std::pair<int, Vector> incoming =
                            edge_vertex_arm(brep, edges[i], true);
                        const std::pair<int, Vector> outgoing =
                            edge_vertex_arm(brep, edges[(i + 1) % edges.size()], false);
                        open[static_cast<size_t>(incoming.first)] +=
                            incoming.second.cross(outgoing.second) * half_sign;
                    }
                }
            }
        }
    }

    std::vector<double> areas;
    for (const Vector& area : open)
        areas.push_back(area.magnitude());
    return areas;
}

/// Flip closed solids with negative enclosed volume outward, or return nullopt if none flip.
std::optional<BRep> outward(const BRep& brep, double* volume_out) {
    std::optional<BRep> turned;
    double total = 0.0;
    if (brep.m_solids.empty())
        total = std::nan("");

    for (int i = 0; i < brep.solid_count(); ++i) {
        const std::vector<BRepRef>& shells = brep.m_solids[i].shells;
        double gross = 0.0;
        double fast = 0.0;
        if (brep.solid_count() == 1)
            fast = brep_check::solid_volume(brep, &gross);
        else
            fast = brep_check::solid_volume(single_solid(brep, i), &gross);
        total += fast;

        if (fast > 0.02 * gross || !all_shells_closed(brep, shells))
            continue;

        try {
            bool rough = false;
            if (!(solid_volume(
                    brep,
                    i,
                    1e-2,
                    &rough
                ) < 0.0)) {
                continue;
            }
        } catch (const std::exception&) {
            continue;
        }

        if (!turned)
            turned = brep;
        for (const BRepRef& shell : shells) {
            for (BRepRef& face : turned->m_shells[shell.index].faces)
                face.orientation = brep_reverse(face.orientation);
        }
    }

    if (volume_out != nullptr)
        *volume_out = total;
    return turned;
}

/// Compute per-face tessellated surface area and signed volume contribution pairs.
std::vector<std::array<double, 2>> faces(const BRep& brep, double tolerance) {
    const nurbs_memo::Scope memo;
    if (!brep.is_nurbs())
        return faces(brep.as_nurbs(), tolerance);
    if (!brep.is_solid())
        throw std::invalid_argument("Native BRep face measures require a closed oriented solid");

    const Frame bounds = frame(brep);
    Sums sums;
    const double estimate = sum_volume(
        brep,
        bounds,
        1e-4,
        sums
    );
    std::vector<double> shares(static_cast<size_t>(brep.face_count()), 0.0);
    const double refined = sum_volume(
        brep,
        bounds,
        std::max(tolerance * std::abs(estimate) * 0.1, 1e-12),
        sums,
        &shares
    );
    (void)refined;

    const std::vector<Mesh> meshes = brep.face_meshes();
    const double cube = bounds.scale * bounds.scale * bounds.scale;
    std::vector<std::array<double, 2>> result;
    for (int i = 0; i < brep.face_count(); ++i) {
        const size_t idx = static_cast<size_t>(i);
        result.push_back({meshes[idx].area(), shares[idx] * cube});
    }

    return result;
}

/// Compute the 3-point Gauss-Legendre estimate of the area a pcurve sweeps about a point.
double swept_panel(
    const Curve& pcurve,
    const xyz& about,
    double a,
    double b
) {

    const std::array<double, 3> places{-0.5 * std::sqrt(0.6), 0.0, 0.5 * std::sqrt(0.6)};
    const std::array<double, 3> weights{5.0 / 36.0, 8.0 / 36.0, 5.0 / 36.0};
    std::array<xyz, 3> d{};
    double sum = 0.0;

    for (size_t k = 0; k < 3; ++k) {
        pcurve.jet(0.5 * (a + b) + places[k] * (b - a), 1, d);
        const double x = d[0][0] - about[0];
        const double y = d[0][1] - about[1];
        sum += weights[k] * (b - a) * (x * d[1][1] - y * d[1][0]);
    }

    return sum;
}

/// Compute the signed area a pcurve sweeps about a point, halved until two estimates agree.
double swept(
    const Curve& pcurve,
    const xyz& about,
    double t0,
    double t1,
    double slack,
    int depth
) {

    const double mid = 0.5 * (t0 + t1);
    const double low = swept_panel(
        pcurve,
        about,
        t0,
        mid
    );
    const double high = swept_panel(
        pcurve,
        about,
        mid,
        t1
    );
    const double whole = swept_panel(
        pcurve,
        about,
        t0,
        t1
    );
    const double halves = low + high;

    if (depth == 0 || std::abs(halves - whole) <= slack) {
        return halves;
    }

    const double before = swept(
        pcurve,
        about,
        t0,
        mid,
        slack,
        depth - 1
    );
    const double after = swept(
        pcurve,
        about,
        mid,
        t1,
        slack,
        depth - 1
    );

    return before + after;
}

}
