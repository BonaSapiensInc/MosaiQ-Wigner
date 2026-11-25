#pragma once

#include <cmath>
#include <compare>
#include <cstdint>
#include <stdexcept>

namespace mosaiq::wigner {

/// Exact angular-momentum quantum number backed by `2j ∈ ℤ`.
class HalfInteger {
public:
    constexpr HalfInteger() noexcept = default;

    [[nodiscard]] static constexpr HalfInteger from_twice(int two_j) noexcept
    {
        HalfInteger h;
        h.two_j_ = two_j;
        return h;
    }

    [[nodiscard]] static constexpr HalfInteger from_int(int j) noexcept
    {
        return from_twice(2 * j);
    }

    [[nodiscard]] constexpr int twice() const noexcept { return two_j_; }
    [[nodiscard]] constexpr bool is_integer() const noexcept { return (two_j_ % 2) == 0; }
    [[nodiscard]] constexpr bool is_half_odd() const noexcept { return (two_j_ % 2) != 0; }

    [[nodiscard]] constexpr double to_double() const noexcept
    {
        return 0.5 * static_cast<double>(two_j_);
    }

    [[nodiscard]] friend constexpr bool operator==(HalfInteger a, HalfInteger b) noexcept
    {
        return a.two_j_ == b.two_j_;
    }

    [[nodiscard]] friend constexpr std::strong_ordering operator<=>(
        HalfInteger a, HalfInteger b) noexcept
    {
        return a.two_j_ <=> b.two_j_;
    }

    [[nodiscard]] friend constexpr HalfInteger operator+(HalfInteger a, HalfInteger b) noexcept
    {
        return from_twice(a.two_j_ + b.two_j_);
    }

    [[nodiscard]] friend constexpr HalfInteger operator-(HalfInteger a, HalfInteger b) noexcept
    {
        return from_twice(a.two_j_ - b.two_j_);
    }

    [[nodiscard]] friend constexpr HalfInteger operator-(HalfInteger a) noexcept
    {
        return from_twice(-a.two_j_);
    }

private:
    int two_j_{0};
};

/// Triangle inequality: `|j1−j2| ≤ j3 ≤ j1+j2` and `j1+j2+j3 ∈ ℤ`.
[[nodiscard]] constexpr bool triangle_valid(
    HalfInteger j1, HalfInteger j2, HalfInteger j3) noexcept
{
    const int a = j1.twice();
    const int b = j2.twice();
    const int c = j3.twice();
    if (((a + b + c) % 2) != 0) {
        return false;
    }
    return (std::abs(a - b) <= c) && (c <= a + b);
}

inline void require_triangle(HalfInteger j1, HalfInteger j2, HalfInteger j3)
{
    if (!triangle_valid(j1, j2, j3)) {
        throw std::invalid_argument("HalfInteger: triangle inequality violated");
    }
}

}  // namespace mosaiq::wigner
