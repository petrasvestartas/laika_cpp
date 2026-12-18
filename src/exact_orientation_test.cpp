#include "mini_test.h"
#include "exact_orientation.h"
#include "tolerance.h"

#include <array>
#include <cmath>
#include <limits>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

MINI_TEST("ExactOrientation", "Orient2d Across Coordinate Ranges") {
    const double below = 2.999999999999995;
    const std::array<std::array<double, 2>, 3> points = {{{82.0, -79.25}, {below, 0.5}, {3.0, 0.5}}};
    const double expected = (below - 3.0) * 79.75;

    MINI_CHECK(expected < 0.0);

    for (size_t first = 0; first < points.size(); first++) {
        const std::array<double, 2>& a = points[first];
        const std::array<double, 2>& b = points[(first + 1) % points.size()];
        const std::array<double, 2>& c = points[(first + 2) % points.size()];

        MINI_CHECK(exact_orientation::orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) == expected);
        MINI_CHECK(exact_orientation::orient2d(b[0], b[1], a[0], a[1], c[0], c[1]) == -expected);

        for (int exponent : {-1000, -450, 0, 450}) {
            const std::array<double, 2> x = {std::ldexp(a[0] + 1.0, exponent), std::ldexp(a[1] + 2.0, exponent)};
            const std::array<double, 2> y = {std::ldexp(b[0] + 1.0, exponent), std::ldexp(b[1] + 2.0, exponent)};
            const std::array<double, 2> z = {std::ldexp(c[0] + 1.0, exponent), std::ldexp(c[1] + 2.0, exponent)};

            MINI_CHECK(exact_orientation::orient2d(x[0], x[1], y[0], y[1], z[0], z[1]) < 0.0);
        }
    }

    const double largest = std::numeric_limits<double>::max();
    const double smallest = std::numeric_limits<double>::denorm_min();

    MINI_CHECK(exact_orientation::orient2d(-largest, -largest, 0.0, 0.0, largest, largest) == 0.0);
    MINI_CHECK(exact_orientation::orient2d(-largest, 0.0, largest, 0.0, 0.0, largest) > 0.0);
    MINI_CHECK(std::isinf(exact_orientation::orient2d(-largest, 0.0, largest, 0.0, 0.0, largest)));
    MINI_CHECK(exact_orientation::orient2d(0.0, 0.0, smallest, 0.0, 0.0, smallest) == smallest);
    MINI_CHECK(exact_orientation::orient2d(0.0, 0.0, 2.0, 0.0, 0.0, 3.0) == 6.0);
}

MINI_TEST("ExactOrientation", "Orient2d Near Degenerate") {
    const double step = std::ldexp(1.0, -53);
    int exact = 0;
    int wrong = 0;

    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 16; j++) {
            const double px = 0.5 + i * step;
            const double py = 0.5 + j * step;
            const double naive = (12.0 - px) * (24.0 - py) - (12.0 - py) * (24.0 - px);

            if (exact_orientation::orient2d(px, py, 12.0, 12.0, 24.0, 24.0) == 12.0 * (j - i) * step)
                exact++;

            if ((naive > 0.0) != (j > i) || (naive < 0.0) != (j < i))
                wrong++;
        }

    const double flipped = (-0.4 - 0.4) * (-0.3 - 0.6) - (-0.6 - 0.6) * (-0.2 - 0.4);

    MINI_CHECK(exact == 256);
    MINI_CHECK(wrong == 114);
    MINI_CHECK(flipped < 0.0);
    MINI_CHECK(exact_orientation::orient2d(-0.4, -0.6, 0.4, 0.6, -0.2, -0.3) == 0.0);
    MINI_CHECK(exact_orientation::orient2d(0.4, 0.6, -0.4, -0.6, -0.2, -0.3) == 0.0);
}

} // namespace laika_cpp
