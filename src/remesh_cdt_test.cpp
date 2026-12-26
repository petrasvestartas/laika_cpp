#include "mini_test.h"
#include "mesh.h"
#include "point.h"
#include "polyline.h"
#include "remesh_cdt.h"
#include "tolerance.h"
#include "vector.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

MINI_TEST("RemeshCDT", "Triangulate") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline border({
        Point(0, 0, 0),
        Point(4, 0, 0),
        Point(4, 4, 0),
        Point(0, 4, 0),
    });
    const Polyline hole({
        Point(1, 1, 0),
        Point(1, 3, 0),
        Point(3, 3, 0),
        Point(3, 1, 0),
    });
    const std::vector<std::array<int, 3>> tris = RemeshCDT::triangulate({border, hole});
    std::vector<Point> flat;

    for (const Point& p : border.get_points())
        flat.push_back(p);

    for (const Point& p : hole.get_points())
        flat.push_back(p);

    Mesh mesh;
    std::vector<size_t> vkeys;

    for (const Point& p : flat)
        vkeys.push_back(mesh.add_vertex(p));

    for (const std::array<int, 3>& t : tris)
        mesh.add_face({vkeys[t[0]], vkeys[t[1]], vkeys[t[2]]});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Triangle") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline polyline({
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(0, 1, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Rectangle") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline polyline({
        Point(3, 0, 0),
        Point(5, 0, 0),
        Point(5, 2, 0),
        Point(3, 2, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "L Shape") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline polyline({
        Point(7, 0, 0),
        Point(10, 0, 0),
        Point(10, 1, 0),
        Point(8, 1, 0),
        Point(8, 3, 0),
        Point(7, 3, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "U Shape") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline polyline({
        Point(25, 0, 0),
        Point(31, 0, 0),
        Point(31, 4, 0),
        Point(29, 4, 0),
        Point(29, 2, 0),
        Point(27, 2, 0),
        Point(27, 4, 0),
        Point(25, 4, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Octagon") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Vector;
    // using laika_cpp::Mesh;

    Polyline polyline = Polyline::from_sides(8, 1.5);
    polyline += Vector(14, 1.5, 0);
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Rectangle With Rectangle Hole") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline border({
        Point(0, 0, 0),
        Point(4, 0, 0),
        Point(4, 4, 0),
        Point(0, 4, 0),
    });
    const Polyline hole({
        Point(1, 1, 0),
        Point(1, 3, 0),
        Point(3, 3, 0),
        Point(3, 1, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({border, hole});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Duplicate Vertices") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline polyline({
        Point(33, 0, 0),
        Point(36, 0, 0),
        Point(37, 2, 0),
        Point(35, 3, 0),
        Point(33, 2, 0),
        Point(33, 0, 0),
    });
    const Mesh mesh = RemeshCDT::from_polylines({polyline});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Tilted Rectangle With Rectangle Hole") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Polyline border({
        Point(55, 0, 0),
        Point(62, 0, 0),
        Point(62, 4, 2),
        Point(55, 4, 2),
    });
    const Polyline hole({
        Point(56, 1, 0.5),
        Point(61, 1, 0.5),
        Point(61, 3, 1.5),
        Point(56, 3, 1.5),
    });
    const Mesh mesh = RemeshCDT::from_polylines({border, hole}, false, false);

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Irregular Tilted Polyline") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const std::vector<Point> border = {
        Point(125.390575, 14.236865, -16.468853), Point(115.72382, 17.091624, -3.285212),
        Point(121.789447, 21.876306, 18.811062),  Point(151.252023, 21.746582, 18.211977),
        Point(142.916699, 15.485629, -10.701904), Point(135.657716, 19.277143, 6.807792),
        Point(142.118715, 19.142866, 6.187686),   Point(141.57586, 17.857892, 0.253509),
        Point(140.11301, 18.526023, 3.339026),    Point(141.21524, 18.751613, 4.38083),
        Point(141.292725, 18.989286, 5.478431),   Point(139.566886, 19.055145, 5.78258),
        Point(138.763256, 18.580689, 3.59148),    Point(139.310849, 18.055272, 1.165039),
        Point(140.386846, 17.829745, 0.123525),   Point(140.874682, 17.186517, -2.846986),
        Point(142.977469, 16.726916, -4.969483),  Point(144.463527, 17.732299, -0.326495),
        Point(144.003555, 19.468828, 7.693018),   Point(133.951268, 20.010289, 10.193557),
        Point(143.92422, 20.548103, 12.677251),   Point(134.28842, 20.656763, 13.179053),
        Point(141.475986, 21.027044, 14.889059),  Point(148.395425, 21.092848, 15.192952),
        Point(146.816239, 20.209864, 11.115218),  Point(140.129758, 20.039236, 10.327236),
        Point(145.879946, 19.943669, 9.885895),   Point(146.207165, 18.815694, 4.676763),
        Point(149.810987, 21.502249, 17.083618),  Point(123.62156, 21.64297, 17.733487),
        Point(143.846461, 21.388459, 16.558122),  Point(123.531701, 20.756807, 13.641072),
        Point(131.906468, 20.861163, 14.123002),  Point(134.607416, 15.741609, -9.519754),
        Point(131.232551, 20.580328, 12.826068),  Point(122.959207, 20.008058, 10.183251),
        Point(129.590699, 18.785461, 4.537144),   Point(122.199489, 18.387709, 2.700273),
        Point(127.811443, 17.061665, -3.423569),  Point(132.763864, 14.563498, -14.960425),
        Point(137.425771, 15.246311, -11.807104), Point(133.976431, 19.415144, 7.445098),
        Point(141.147246, 14.792123, -13.904602), Point(134.321155, 13.729688, -18.811062),
        Point(126.514179, 16.245401, -7.193181),  Point(122.064196, 16.141604, -7.672527),
        Point(129.662786, 15.027072, -12.81958),  Point(125.390575, 14.236865, -16.468853),
    };
    const Mesh mesh = RemeshCDT::from_polylines({Polyline(border)});

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Irregular Tilted Polyline With Holes") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const std::vector<Point> border = {
        Point(80.805571, 2.103432, 0),   Point(77.056348, 6.382318, 0),   Point(73.469325, 10.712368, 0),
        Point(76.913186, 20.429093, 0),  Point(81.089809, 22.150636, 0),  Point(80.489618, 16.428762, 0),
        Point(77.593256, 13.859214, 0),  Point(79.137808, 10.314549, 0),  Point(81.991647, 13.383871, 0),
        Point(82.6268, 17.180658, 0),    Point(83.346466, 22.810648, 0),  Point(80.646064, 27.128804, 0),
        Point(75.409533, 25.864862, 0),  Point(72.096289, 20.679753, 0),  Point(69.174993, 24.651843, 0),
        Point(73.459453, 30.365867, 0),  Point(78.285356, 32.047254, 0),  Point(84.294064, 31.313912, 0),
        Point(88.751527, 27.70307, 0),   Point(89.863118, 24.247859, 0),  Point(86.375694, 25.536811, 0),
        Point(85.671769, 28.704182, 0),  Point(83.931992, 29.140561, 0),  Point(83.87182, 26.993861, 0),
        Point(85.013894, 23.331116, 0),  Point(86.696592, 22.050319, 0),  Point(91.11007, 21.775838, 0),
        Point(93.068864, 24.22017, 0),   Point(90.710749, 28.565741, 0),  Point(91.638895, 29.907121, 0),
        Point(98.350352, 28.577586, 0),  Point(97.932933, 19.2177, 0),    Point(92.735476, 16.088655, 0),
        Point(88.933069, 18.173691, 0),  Point(87.14089, 18.175371, 0),   Point(88.303603, 12.293181, 0),
        Point(95.930447, 12.110783, 0),  Point(99.851107, 14.725665, 0),  Point(100.978975, 20.024267, 0),
        Point(102.243884, 24.855315, 0), Point(107.033349, 22.799502, 0), Point(106.609681, 11.898217, 0),
        Point(103.249112, 7.789628, 0),  Point(96.095448, 7.274641, 0),   Point(89.385773, 5.965419, 0),
        Point(96.860717, 2.216133, 0),   Point(100.861767, 4.379475, 0),  Point(101.881544, -0.42956, 0),
        Point(97.45084, -3.301412, 0),   Point(91.973637, -1.202488, 0),  Point(85.52513, 1.867323, 0),
        Point(84.223176, 6.692841, 0),   Point(89.798972, 8.864768, 0),   Point(95.492277, 9.295981, 0),
        Point(99.888391, 10.064787, 0),  Point(103.261854, 11.705226, 0), Point(103.779131, 19.764949, 0),
        Point(102.711068, 14.994661, 0), Point(99.443654, 12.155559, 0),  Point(97.732698, 11.322088, 0),
        Point(90.50953, 9.911877, 0),    Point(85.903966, 9.907526, 0),   Point(84.501578, 11.767742, 0),
        Point(85.498912, 16.396132, 0),  Point(82.205875, 10.374609, 0),  Point(79.29099, 8.223327, 0),
        Point(82.140367, 5.90496, 0),    Point(80.805571, 2.103432, 0),
    };
    const std::vector<Point> h1 = {
        Point(89.032991, 2.017152, 0),
        Point(87.733487, 4.228529, 0),
        Point(91.344022, 3.519583, 0),
        Point(94.484896, 1.422882, 0),
        Point(89.032991, 2.017152, 0),
    };
    const std::vector<Point> h2 = {
        Point(92.03771, 19.272441, 0),
        Point(93.023809, 18.394685, 0),
        Point(95.237342, 19.201565, 0),
        Point(96.523355, 23.096688, 0),
        Point(96.499215, 27.739772, 0),
        Point(93.834079, 27.897701, 0),
        Point(94.368093, 26.068002, 0),
        Point(94.196483, 22.936949, 0),
        Point(92.03771, 19.272441, 0),
    };
    const std::vector<Point> h3 = {
        Point(75.250389, 29.32022, 0),
        Point(71.879629, 25.409869, 0),
        Point(72.297014, 23.977747, 0),
        Point(74.564259, 26.656863, 0),
        Point(77.684277, 29.043429, 0),
        Point(81.250681, 29.040871, 0),
        Point(81.897777, 29.877526, 0),
        Point(80.430576, 30.631228, 0),
        Point(75.250389, 29.32022, 0),
    };
    const std::vector<Point> h4 = {
        Point(78.759389, 19.25978, 0),
        Point(79.548907, 18.00544, 0),
        Point(77.949677, 16.331313, 0),
        Point(77.272732, 16.707375, 0),
        Point(78.759389, 19.25978, 0),
    };
    const Mesh mesh = RemeshCDT::from_polylines(
        {Polyline(border), Polyline(h1), Polyline(h2), Polyline(h3), Polyline(h4)},
        false,
        false
    );

    MINI_CHECK(mesh.is_valid());
}

MINI_TEST("RemeshCDT", "Degenerate Hole Keeps Flat Indices") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;

    const Polyline border({
        Point(0, 0, 0),
        Point(4, 0, 0),
        Point(4, 4, 0),
        Point(0, 4, 0),
    });
    const Polyline degen({
        Point(1.5, 2, 0),
        Point(2.5, 2, 0),
    });
    const Polyline hole({
        Point(1, 1, 0),
        Point(1, 3, 0),
        Point(3, 3, 0),
        Point(3, 1, 0),
    });
    const std::vector<std::array<int, 3>> tris = RemeshCDT::triangulate({border, degen, hole});
    int max_index = 0;

    for (const std::array<int, 3>& t : tris)
        for (int k = 0; k < 3; ++k)
            if (t[k] > max_index)
                max_index = t[k];

    MINI_CHECK(!tris.empty() && max_index == 9);
}

MINI_TEST("RemeshCDT", "Large Coordinates") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;

    const Polyline border({
        Point(1e13, 1e13, 0),
        Point(1e13 + 4, 1e13, 0),
        Point(1e13 + 4, 1e13 + 4, 0),
        Point(1e13, 1e13 + 4, 0),
    });
    const std::vector<std::array<int, 3>> tris = RemeshCDT::triangulate({border});

    MINI_CHECK(tris.size() == 2);
}

MINI_TEST("RemeshCDT", "Collinear Boundary Vertices") {
    const std::vector<std::pair<double, double>> border = {{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {6.0, 10.0}, {3.0, 10.0}, {0.0, 10.0}};
    const std::vector<std::array<int, 3>> tris = cdt_triangulate(border, {});
    std::vector<bool> used(border.size(), false);
    double area = 0.0;

    for (const std::array<int, 3>& t : tris) {
        used[t[0]] = true;
        used[t[1]] = true;
        used[t[2]] = true;
        const std::pair<double, double>& p = border[t[0]];
        const std::pair<double, double>& q = border[t[1]];
        const std::pair<double, double>& r = border[t[2]];
        area += 0.5 * ((q.first - p.first) * (r.second - p.second) - (q.second - p.second) * (r.first - p.first));
    }

    MINI_CHECK(tris.size() == 4);
    MINI_CHECK(std::all_of(used.begin(), used.end(), [](bool u) { return u; }));
    MINI_CHECK(std::abs(area - 100.0) < 1e-9);
}

/// Points of a side from a to b with `inner` evenly spaced vertices between them, the end left to the next side
static void run_side(std::pair<double, double> a, std::pair<double, double> b, int inner, std::vector<std::pair<double, double>>& out) {

    for (int k = 0; k <= inner; ++k) {
        const double t = (double)k / (inner + 1);
        out.push_back({a.first + (b.first - a.first) * t, a.second + (b.second - a.second) * t});
    }
}

/// Twice the signed area of a closed polygon
static double run_area(const std::vector<std::pair<double, double>>& pts) {

    double area = 0.0;

    for (size_t i = 0; i < pts.size(); ++i) {
        const std::pair<double, double>& p = pts[i];
        const std::pair<double, double>& q = pts[(i + 1) % pts.size()];
        area += p.first * q.second - q.first * p.second;
    }

    return area;
}

/// True when the triangulation of border and holes uses every vertex and covers exactly their area
static bool run_covers(const std::vector<std::pair<double, double>>& border, const std::vector<std::vector<std::pair<double, double>>>& holes) {

    std::vector<std::pair<double, double>> all = border;

    for (const std::vector<std::pair<double, double>>& hole : holes)
        all.insert(all.end(), hole.begin(), hole.end());

    std::vector<bool> used(all.size(), false);
    double area = 0.0;

    for (const std::array<int, 3>& t : cdt_triangulate(border, holes)) {
        used[t[0]] = true;
        used[t[1]] = true;
        used[t[2]] = true;
        const std::pair<double, double>& p = all[t[0]];
        const std::pair<double, double>& q = all[t[1]];
        const std::pair<double, double>& r = all[t[2]];
        area += (q.first - p.first) * (r.second - p.second) - (q.second - p.second) * (r.first - p.first);
    }

    double expect = std::abs(run_area(border));

    for (const std::vector<std::pair<double, double>>& hole : holes)
        expect -= std::abs(run_area(hole));

    return std::abs(area - expect) < 1e-6 * expect && std::all_of(used.begin(), used.end(), [](bool u) { return u; });
}

MINI_TEST("RemeshCDT", "Collinear Boundary Runs") {
    int failures = 0;

    for (int inner = 3; inner <= 12; ++inner) {
        for (int which = 0; which < 5; ++which) {
            const auto ins = [&](int s) { return which == 4 || which == s ? inner : 0; };
            std::vector<std::pair<double, double>> border;
            run_side({0.0, 0.0}, {100.0, 0.0}, ins(0), border);
            run_side({100.0, 0.0}, {100.0, 10.0}, ins(1), border);
            run_side({100.0, 10.0}, {0.0, 10.0}, ins(2), border);
            run_side({0.0, 10.0}, {0.0, 0.0}, ins(3), border);
            std::vector<std::pair<double, double>> hole;
            run_side({30.0, 3.0}, {30.0, 7.0}, ins(0), hole);
            run_side({30.0, 7.0}, {70.0, 7.0}, ins(1), hole);
            run_side({70.0, 7.0}, {70.0, 3.0}, ins(2), hole);
            run_side({70.0, 3.0}, {30.0, 3.0}, ins(3), hole);
            const std::vector<std::pair<double, double>> plain = {{0.0, 0.0}, {100.0, 0.0}, {100.0, 10.0}, {0.0, 10.0}};

            if (!run_covers(border, {}) || !run_covers(plain, {hole}) || !run_covers(border, {hole}))
                ++failures;
        }
    }

    MINI_CHECK(failures == 0);
}

MINI_TEST("RemeshCDT", "Concave Hole Pocket") {
    // the triangles closing the notch of a U-shaped hole have every corner on the hole ring and still belong to the face
    const std::vector<std::pair<double, double>> border = {{-2.0, -2.0}, {2.0, -2.0}, {2.0, 2.0}, {-2.0, 2.0}};
    const std::vector<std::pair<double, double>> hole = {{-1.0, -1.0}, {-1.0, 1.0}, {-0.5, 1.0}, {-0.5, -0.5}, {0.5, -0.5},
        {0.5, 1.0}, {1.0, 1.0}, {1.0, -1.0}};
    MINI_CHECK(run_covers(border, {hole}));
}

MINI_TEST("RemeshCDT", "Hole Beside A Leaning Border") {
    const std::vector<std::pair<double, double>> border = {{-444.0, -599.0}, {-324.0, -552.0}, {323.0, -599.0}, {-303.0, 875.0}};
    const std::vector<std::pair<double, double>> hole = {{-331.0, -53.0}, {-291.0, -56.0}, {-297.0, -123.0}, {-338.0, -120.0}};

    MINI_CHECK(run_covers(border, {hole}));
}

MINI_TEST("RemeshCDT", "Plate Four Holes") {
    // using laika_cpp::RemeshCDT;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const std::vector<Point> border = {
        Point(734.392021, -1906.59468, 1101.588031),
        Point(632.396858, -1838.597905, 948.595287),
        Point(624.453132, -1769.270846, 984.70313),
        Point(113.775484, -1428.81908, 218.686657),
        Point(121.719209, -1498.146139, 182.578814),
        Point(15.607979, -1427.40532, 23.411969),
        Point(0.0, -1441.0, -18.0),
        Point(0.0, -1893.0, -357.0),
        Point(13.416408, -1917.0, -348.167184),
        Point(104.290124, -1917.0, -166.419752),
        Point(118.441096, -1964.169906, -173.495238),
        Point(664.077103, -1964.169906, 917.776777),
        Point(649.926131, -1917.0, 924.852263),
        Point(736.583592, -1917.0, 1098.167184),
        Point(734.392021, -1906.59468, 1101.588031),
    };
    const std::vector<Point> h1 = {
        Point(322.544527, -1917.0, 270.089054),
        Point(213.417326, -1917.0, 51.834651),
        Point(199.266354, -1869.830094, 58.910137),
        Point(308.393555, -1869.830094, 277.16454),
        Point(322.544527, -1917.0, 270.089054),
    };
    const std::vector<Point> h2 = {
        Point(540.79893, -1917.0, 706.59786),
        Point(431.671728, -1917.0, 488.343457),
        Point(417.520757, -1869.830094, 495.418943),
        Point(526.647958, -1869.830094, 713.673346),
        Point(540.79893, -1917.0, 706.59786),
    };
    const std::vector<Point> h3 = {
        Point(424.153936, -1667.753669, 660.242619),
        Point(526.289465, -1735.844022, 813.445914),
        Point(530.261328, -1770.507552, 795.391992),
        Point(428.125798, -1702.417199, 642.188697),
        Point(424.153936, -1667.753669, 660.242619),
    };
    const std::vector<Point> h4 = {
        Point(219.882876, -1531.572963, 353.83603),
        Point(322.018406, -1599.663316, 507.039325),
        Point(325.990269, -1634.326846, 488.985403),
        Point(223.854739, -1566.236493, 335.782108),
        Point(219.882876, -1531.572963, 353.83603),
    };
    const Mesh mesh = RemeshCDT::from_polylines(
        {Polyline(border), Polyline(h1), Polyline(h2), Polyline(h3), Polyline(h4)},
        false,
        false
    );

    MINI_CHECK(mesh.is_valid());
}

/// The area of triangles over points, holes appended after the border.
double triangles_area(
    const std::vector<std::pair<double, double>>& points,
    const std::vector<std::array<int, 3>>& triangles
) {
    double area = 0.0;

    for (const std::array<int, 3>& triangle : triangles) {
        const std::pair<double, double>& a = points[triangle[0]];
        const std::pair<double, double>& b = points[triangle[1]];
        const std::pair<double, double>& c = points[triangle[2]];
        const double one = (b.first - a.first) * (c.second - a.second);
        const double other = (c.first - a.first) * (b.second - a.second);
        area += 0.5 * std::abs(one - other);
    }

    return area;
}

/// A turn in the plane and the move after it.
struct Pose {
    double angle = 0.0; // Turn in radians.
    double dx = 0.0; // Move along x.
    double dy = 0.0; // Move along y.

    /// A point turned and moved.
    std::pair<double, double> at(double x, double y) const {
        return {
            x * std::cos(angle) - y * std::sin(angle) + dx,
            x * std::sin(angle) + y * std::cos(angle) + dy
        };
    }
};

/// Rounded predicates read the border of such a sliver as collinear and drop a part of its area.
MINI_TEST("RemeshCDT", "Parabola Sliver Keeps Its Area") {
    for (int p = 0; p < 3; ++p) {
        const Pose pose{p * 0.7, p * 3.5, -p * 2.0};
        std::vector<std::pair<double, double>> border;

        for (int i = 0; i <= 50; ++i)
            border.push_back(pose.at(i, 1e-9 * i * i));

        for (int i = 50; i >= 0; --i)
            border.push_back(pose.at(i, 1e-9 * i * i + 1e-6));

        const double area = triangles_area(border, cdt_triangulate(border, {}));

        MINI_CHECK(std::abs(area / 5e-5 - 1.0) < 1e-3);
    }
}

/// Both circles of the ring land on the same grid points, so no triangulation is better than half.
MINI_TEST("RemeshCDT", "A Ring Thinner Than The Grid Is Refused") {
    const double inner = 1.0 - 1e-9;
    const double ring = Tolerance::PI * (1.0 - inner * inner);

    for (int p = 0; p < 2; ++p) {
        const Pose pose{p * 0.3, p * 1e6, p * 7.0};
        std::vector<std::pair<double, double>> border;
        std::vector<std::pair<double, double>> hole;

        for (int i = 0; i < 200; ++i) {
            const double a = 2.0 * Tolerance::PI * i / 200;
            border.push_back(pose.at(std::cos(a), std::sin(a)));
            hole.push_back(pose.at(inner * std::cos(-a), inner * std::sin(-a)));
        }

        const std::vector<std::array<int, 3>> triangles = cdt_triangulate(border, {hole});
        std::vector<std::pair<double, double>> all = border;
        all.insert(all.end(), hole.begin(), hole.end());

        MINI_CHECK(
            triangles.empty() || std::abs(triangles_area(all, triangles) / ring - 1.0) < 0.01
        );
    }
}

/// The area of a ring by its vertices.
double ring_area(const std::vector<std::pair<double, double>>& ring) {
    double area = 0.0;

    for (size_t i = 0; i < ring.size(); ++i) {
        const std::pair<double, double>& a = ring[i];
        const std::pair<double, double>& b = ring[(i + 1) % ring.size()];
        area += 0.5 * (a.first * b.second - b.first * a.second);
    }

    return std::abs(area);
}

/// A ring turned and moved.
std::vector<std::pair<double, double>> posed(
    const Pose& pose,
    const std::vector<std::pair<double, double>>& ring
) {
    std::vector<std::pair<double, double>> out;

    for (const std::pair<double, double>& p : ring)
        out.push_back(pose.at(p.first, p.second));

    return out;
}

/// The area of the triangles of a border with holes over the area the rings enclose.
double covered(
    const std::vector<std::pair<double, double>>& border,
    const std::vector<std::vector<std::pair<double, double>>>& holes,
    double enclosed
) {
    std::vector<std::pair<double, double>> all = border;

    for (const std::vector<std::pair<double, double>>& hole : holes)
        all.insert(all.end(), hole.begin(), hole.end());

    return triangles_area(all, cdt_triangulate(border, holes)) / enclosed;
}

/// The nearest edge under the hole is the leaning one beside it, and the way to its far end
/// runs through the corner of the border above the hole.
MINI_TEST("RemeshCDT", "A Hole Is Not Joined Through A Vertex") {
    const std::vector<std::pair<double, double>> border = {
        {0, 0}, {558, 0}, {558, 525.74}, {548, 635.82}, {548, 558}, {0, 558}
    };
    const std::vector<std::pair<double, double>> hole = {
        {548, 548}, {548, 284}, {284, 284}, {284, 548}
    };
    const double enclosed = ring_area(border) - ring_area(hole);

    for (int p = 0; p < 4; ++p) {
        const Pose pose{p * 0.5 * Tolerance::PI, p * 11.0, -p * 5.0};

        MINI_CHECK(
            std::abs(covered(posed(pose, border), {posed(pose, hole)}, enclosed) - 1.0) < 1e-9
        );
    }
}

/// Three holes start on one row: the fan of one must not run through the others.
MINI_TEST("RemeshCDT", "Holes Starting On One Row") {
    const std::vector<std::pair<double, double>> border = {{0, 0}, {78, 0}, {78, 30}, {0, 30}};
    const std::vector<std::vector<std::pair<double, double>>> holes = {
        {{34.5, 12}, {29.5, 12}, {29.5, 18}, {34.5, 18}},
        {{10, 18}, {12, 20}, {14, 18}},
        {{46.5, 12}, {41.5, 12}, {41.5, 18}, {46.5, 18}}
    };
    const double enclosed = 78.0 * 30.0 - 30.0 - 4.0 - 30.0;

    for (int p = 0; p < 4; ++p) {
        const Pose pose{p * 0.5 * Tolerance::PI, p * 3.0, p * 2.0};
        std::vector<std::vector<std::pair<double, double>>> turned;

        for (const std::vector<std::pair<double, double>>& hole : holes)
            turned.push_back(posed(pose, hole));

        MINI_CHECK(std::abs(covered(posed(pose, border), turned, enclosed) - 1.0) < 1e-9);
    }
}

/// Two circles touching inside meet in a cusp whose sides, sampled apart, cross under the grid.
MINI_TEST("RemeshCDT", "A Cusp Thinner Than The Grid Is Cut Off") {
    std::vector<std::pair<double, double>> crescent;

    for (int i = 0; i <= 2170; ++i) {
        const double a = 0.5 * Tolerance::PI * i / 2170;
        crescent.push_back({35.002 * std::cos(a) - 0.002, 35.002 * std::sin(a)});
    }

    for (int i = 3000; i > 0; --i) {
        const double a = 0.5 * Tolerance::PI * i / 3000;
        crescent.push_back({35.0 * std::cos(a), 35.0 * std::sin(a)});
    }

    for (int p = 0; p < 3; ++p) {
        const Pose pose{p * 0.7, p * 3.5, -p * 2.0};
        const std::vector<std::pair<double, double>> border = posed(pose, crescent);

        MINI_CHECK(std::abs(covered(border, {}, ring_area(border)) - 1.0) < 1e-2);
    }
}

/// A hole reaching a hair over the border takes a bite out of it.
MINI_TEST("RemeshCDT", "A Hole Across The Border Is Joined To It") {
    const std::vector<std::pair<double, double>> border = {{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    const std::vector<std::pair<double, double>> hole = {
        {9, 4}, {9, 6}, {10.001, 6}, {10.001, 4}
    };

    for (int p = 0; p < 3; ++p) {
        const Pose pose{p * 0.7, p * 3.5, -p * 2.0};

        MINI_CHECK(std::abs(covered(posed(pose, border), {posed(pose, hole)}, 98.0) - 1.0) < 1e-2);
    }
}

/// A hole on the row of another keeps the vertex it shares with a third when it is nudged.
MINI_TEST("RemeshCDT", "Holes On One Row Keep A Shared Vertex") {
    const std::vector<std::pair<double, double>> border = {{0, 0}, {70, 0}, {70, 40}, {0, 40}};
    const std::vector<std::vector<std::pair<double, double>>> holes = {
        {{10, 30}, {10, 32}, {20, 32}, {20, 30}},
        {{30, 30}, {30, 32}, {37, 32}, {44, 32}, {44, 30}},
        {{37, 32}, {35, 34}, {37, 36}, {39, 34}}
    };
    const double enclosed = 70.0 * 40.0 - 20.0 - 28.0 - 8.0;

    for (int p = 0; p < 4; ++p) {
        const Pose pose{p * 0.5 * Tolerance::PI, p * 3.0, p * 2.0};
        std::vector<std::vector<std::pair<double, double>>> turned;

        for (const std::vector<std::pair<double, double>>& hole : holes)
            turned.push_back(posed(pose, hole));

        MINI_CHECK(std::abs(covered(posed(pose, border), turned, enclosed) - 1.0) < 1e-9);
    }
}

} // namespace laika_cpp
