#pragma once
#include <compare>
#include <cstdint>

namespace laika_cpp {

/// Signed 128-bit integer in two's complement, the same on every compiler.
struct Int128 {
    uint64_t lo = 0; // Lower half.
    uint64_t hi = 0; // Upper half, its top bit the sign.

    /// Zero.
    constexpr Int128() = default;

    /// The value of a 64-bit integer.
    constexpr Int128(int64_t v)
        : lo(static_cast<uint64_t>(v)), hi(static_cast<uint64_t>(v >> 63)) {}

    /// The value of two halves.
    constexpr Int128(uint64_t low, uint64_t high) : lo(low), hi(high) {}

    /// Product of two unsigned 64-bit integers from the products of their halves.
    static constexpr Int128 product(uint64_t a, uint64_t b) {

        constexpr uint64_t mask = 0xFFFFFFFF;
        const uint64_t low = (a & mask) * (b & mask);
        const uint64_t left = (a >> 32) * (b & mask) + (low >> 32);
        const uint64_t right = (a & mask) * (b >> 32) + (left & mask);

        return {(right << 32) | (low & mask), (a >> 32) * (b >> 32) + (left >> 32) + (right >> 32)};
    }

    /// Sum, modulo 2^128.
    friend constexpr Int128 operator+(const Int128& a, const Int128& b) {

        const uint64_t low = a.lo + b.lo;

        return {low, a.hi + b.hi + static_cast<uint64_t>(low < a.lo)};
    }

    /// Difference, modulo 2^128.
    friend constexpr Int128 operator-(const Int128& a, const Int128& b) {
        return {a.lo - b.lo, a.hi - b.hi - static_cast<uint64_t>(a.lo < b.lo)};
    }

    /// Product, modulo 2^128.
    friend constexpr Int128 operator*(const Int128& a, const Int128& b) {

        const Int128 low = product(a.lo, b.lo);

        return {low.lo, low.hi + a.lo * b.hi + a.hi * b.lo};
    }

    /// Whether two values are equal.
    friend constexpr bool operator==(const Int128& a, const Int128& b) = default;

    /// Order of two values.
    friend constexpr std::strong_ordering operator<=>(const Int128& a, const Int128& b) {

        if (a.hi != b.hi)
            return static_cast<int64_t>(a.hi) <=> static_cast<int64_t>(b.hi);

        return a.lo <=> b.lo;
    }

    /// Sign: -1, 0 or 1.
    constexpr int sign() const {

        if (static_cast<int64_t>(hi) < 0)
            return -1;

        return static_cast<int>((lo | hi) != 0);
    }
};

}
