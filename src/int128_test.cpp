#include "int128.h"
#include "mini_test.h"
#include <array>
#include <limits>
#include <random>
#include <vector>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

/// The determinant that tells whether a point lies in the circle of three others.
template <typename T>
T circle_determinant(const std::array<std::array<int64_t, 2>, 4>& p) {

    std::array<std::array<T, 3>, 3> m;

    for (int i = 0; i < 3; ++i) {
        m[i][0] = T(p[i][0]) - T(p[3][0]);
        m[i][1] = T(p[i][1]) - T(p[3][1]);
        m[i][2] = m[i][0] * m[i][0] + m[i][1] * m[i][1];
    }

    return m[0][0] * (m[1][1] * m[2][2] - m[2][1] * m[1][2]) -
        m[1][0] * (m[0][1] * m[2][2] - m[2][1] * m[0][2]) +
        m[2][0] * (m[0][1] * m[1][2] - m[1][1] * m[0][2]);
}

/// Halves, carries, borrows and signs of single operations.
MINI_TEST("Int128", "Known Values") {
    const int64_t least = std::numeric_limits<int64_t>::min();
    const int64_t most = std::numeric_limits<int64_t>::max();
    const uint64_t ones = std::numeric_limits<uint64_t>::max();

    MINI_CHECK(Int128() == 0 && Int128(-1) == Int128(ones, ones));
    MINI_CHECK(Int128(least) * least == Int128(0, 1ULL << 62));
    MINI_CHECK(Int128(most) * most == Int128(1, (1ULL << 62) - 1));
    MINI_CHECK(Int128(least) * most == Int128(1ULL << 63, 0xC000000000000000ULL));
    MINI_CHECK(Int128::product(ones, ones) == Int128(1, ones - 1));
    MINI_CHECK(Int128(ones, 0) + 1 == Int128(0, 1));
    MINI_CHECK(Int128(0, 1) - 1 == Int128(ones, 0));
    MINI_CHECK(Int128(-3) * 5 == -15 && Int128(-3) * -5 == 15);
    MINI_CHECK(Int128(-1) < 0 && Int128(0, 1) > Int128(ones, 0) && Int128(least) < most);
    MINI_CHECK(Int128(-7).sign() == -1 && Int128().sign() == 0 && Int128(0, 1).sign() == 1);
}

/// Points of one circle of integers give nothing, one step in or out the two signs.
MINI_TEST("Int128", "Circle Sign At The Largest Coordinates") {
    const int64_t a = 499999999;

    for (int64_t b : {1LL, 2LL, 12345678LL, 353553390LL, 499999998LL}) {
        const std::array<std::array<int64_t, 2>, 3> corners = {{{a, b}, {-b, a}, {-a, -b}}};

        for (int64_t step : {-1LL, 0LL, 1LL}) {
            const std::array<int64_t, 2> last = {b, -a - step};
            const Int128 determinant = circle_determinant<Int128>(
                {corners[0], corners[1], corners[2], last}
            );

            MINI_CHECK(determinant.sign() == -static_cast<int>(step));
        }
    }
}

#ifdef __SIZEOF_INT128__
__extension__ typedef __int128 Native;

/// Whether a value has the bits, and so the sign, of the compiler's own integer.
bool same(const Int128& a, Native b) {
    return a.lo == static_cast<uint64_t>(b) && a.hi == static_cast<uint64_t>(b >> 64) &&
        a.sign() == (b > 0) - (b < 0);
}

/// Random and nearly degenerate circles agree with the compiler's own integer bit by bit.
MINI_TEST("Int128", "Agrees With The Native Integer") {
    std::mt19937_64 random(7);
    bool agree = true;

    for (int64_t reach : {3LL, 1000LL, 500000000LL}) {
        std::uniform_int_distribution<int64_t> any(-reach, reach);

        for (int k = 0; k < 20000; ++k) {
            std::array<std::array<int64_t, 2>, 4> p;

            for (std::array<int64_t, 2>& q : p)
                q = {any(random), any(random)};

            if (k % 2 == 0)
                p[3] = {p[0][0] + p[2][0] - p[1][0] + k % 3 - 1, p[0][1] + p[2][1] - p[1][1]};

            agree = agree && same(circle_determinant<Int128>(p), circle_determinant<Native>(p));
            const int64_t x = static_cast<int64_t>(random());
            const int64_t y = static_cast<int64_t>(random());
            const Int128 wide = Int128(x) * y;
            const Native native = static_cast<Native>(x) * y;
            agree = agree && same(wide, native) && same(wide - x, native - x);
            agree = agree && (wide < y) == (native < y) && (wide >= x) == (native >= x);
        }
    }

    MINI_CHECK(agree);
}
#endif

}
