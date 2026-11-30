#pragma once

#include <cmath>
#include <compare>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace mosaiq::wigner {
namespace detail {

[[nodiscard]] constexpr std::int64_t iabs64(std::int64_t x) noexcept
{
    return x < 0 ? -x : x;
}

/// Wider multiply type for overflow-safe Rational ops.
/// `__int128` is a GNU extension; silence -Wpedantic so parent projects that
/// inherit `-Werror -Wpedantic` (e.g. MosaiQ-Keldysh) can still consume us.
#if defined(__SIZEOF_INT128__)
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#endif
using WideInt = __int128;
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#else
using WideInt = long long;
#endif

}  // namespace detail

/// Exact rational `num/den` with `den > 0` and `gcd(|num|, den) == 1`.
class Rational {
public:
    constexpr Rational() noexcept = default;

    constexpr Rational(std::int64_t numerator, std::int64_t denominator = 1)
    {
        if (denominator == 0) {
            throw std::invalid_argument("Rational: denominator must be non-zero");
        }
        normalize(numerator, denominator);
        num_ = numerator;
        den_ = denominator;
    }

    [[nodiscard]] constexpr std::int64_t num() const noexcept { return num_; }
    [[nodiscard]] constexpr std::int64_t den() const noexcept { return den_; }

    [[nodiscard]] constexpr double to_double() const noexcept
    {
        return static_cast<double>(num_) / static_cast<double>(den_);
    }

    [[nodiscard]] constexpr long double to_long_double() const noexcept
    {
        return static_cast<long double>(num_) / static_cast<long double>(den_);
    }

    [[nodiscard]] constexpr std::int64_t floor_int() const noexcept
    {
        const auto q = num_ / den_;
        if (num_ >= 0 || (num_ % den_) == 0) {
            return q;
        }
        return q - 1;
    }

    /// Returns `(r_wrapped, n_lattice)` with `r = r_wrapped + n_lattice`,
    /// `r_wrapped ∈ [0, 1)`.
    [[nodiscard]] constexpr std::pair<Rational, std::int64_t> wrap_mod_one() const
    {
        const std::int64_t n = floor_int();
        Rational wrapped{num_ - n * den_, den_};
        if (wrapped.num_ < 0) {
            wrapped = Rational{wrapped.num_ + wrapped.den_, wrapped.den_};
            return {wrapped, n - 1};
        }
        return {wrapped, n};
    }

    [[nodiscard]] friend constexpr Rational operator+(Rational a, Rational b)
    {
        // Pre-reduce: a/A + b/B = (a*(B/g) + b*(A/g)) / (A/g*B) with g=gcd(A,B)
        const std::int64_t g = std::gcd(a.den_, b.den_);
        const std::int64_t den_a = a.den_ / g;
        const std::int64_t den_b = b.den_ / g;
        using Wide = detail::WideInt;
        const Wide num = Wide{a.num_} * den_b + Wide{b.num_} * den_a;
        const Wide den = Wide{den_a} * b.den_;
        return Rational{static_cast<std::int64_t>(num), static_cast<std::int64_t>(den)};
    }

    [[nodiscard]] friend constexpr Rational operator-(Rational a, Rational b)
    {
        const std::int64_t g = std::gcd(a.den_, b.den_);
        const std::int64_t den_a = a.den_ / g;
        const std::int64_t den_b = b.den_ / g;
        using Wide = detail::WideInt;
        const Wide num = Wide{a.num_} * den_b - Wide{b.num_} * den_a;
        const Wide den = Wide{den_a} * b.den_;
        return Rational{static_cast<std::int64_t>(num), static_cast<std::int64_t>(den)};
    }

    [[nodiscard]] friend constexpr Rational operator*(Rational a, Rational b)
    {
        // Cross-cancel before multiply to reduce overflow risk.
        const auto ga = std::gcd(detail::iabs64(a.num_), b.den_);
        const auto gb = std::gcd(detail::iabs64(b.num_), a.den_);
        return Rational{
            (a.num_ / static_cast<std::int64_t>(ga)) * (b.num_ / static_cast<std::int64_t>(gb)),
            (a.den_ / static_cast<std::int64_t>(gb)) * (b.den_ / static_cast<std::int64_t>(ga))};
    }

    [[nodiscard]] friend constexpr Rational operator/(Rational a, Rational b)
    {
        if (b.num_ == 0) {
            throw std::invalid_argument("Rational: division by zero");
        }
        return a * Rational{b.den_, b.num_};
    }

    [[nodiscard]] friend constexpr Rational operator-(Rational a)
    {
        return Rational{-a.num_, a.den_};
    }

    [[nodiscard]] friend constexpr bool operator==(Rational a, Rational b) noexcept
    {
        return a.num_ == b.num_ && a.den_ == b.den_;
    }

    [[nodiscard]] friend constexpr std::strong_ordering operator<=>(
        Rational a, Rational b) noexcept
    {
        // Cross-multiply with gcd reduction to avoid overflow
        const std::int64_t g = std::gcd(a.den_, b.den_);
        using Wide = detail::WideInt;
        const Wide lhs = Wide{a.num_} * (b.den_ / g);
        const Wide rhs = Wide{b.num_} * (a.den_ / g);
        if (lhs < rhs) {
            return std::strong_ordering::less;
        }
        if (lhs > rhs) {
            return std::strong_ordering::greater;
        }
        return std::strong_ordering::equal;
    }

private:
    std::int64_t num_{0};
    std::int64_t den_{1};

    static constexpr void normalize(std::int64_t& num, std::int64_t& den) noexcept
    {
        if (den < 0) {
            num = -num;
            den = -den;
        }
        const auto g = std::gcd(num < 0 ? -num : num, den);
        num /= g;
        den /= g;
    }
};

/// Snap a floating value to a nearby exact rational with denominator ≤ `max_den`.
[[nodiscard]] inline Rational snap_to_rational(
    double x,
    std::int64_t max_den = 1440,
    double tol = 1e-9)
{
    if (!std::isfinite(x)) {
        throw std::invalid_argument("snap_to_rational: non-finite input");
    }
    if (max_den < 1) {
        throw std::invalid_argument("snap_to_rational: max_den must be >= 1");
    }

    const std::int64_t sign = (x < 0.0) ? -1 : 1;
    const double ax = std::abs(x);
    const std::int64_t integer_part = static_cast<std::int64_t>(std::floor(ax));
    double frac = ax - static_cast<double>(integer_part);

    if (frac < tol) {
        return Rational{sign * integer_part, 1};
    }
    if ((1.0 - frac) < tol) {
        return Rational{sign * (integer_part + 1), 1};
    }

    std::int64_t a = 0;
    std::int64_t b = 1;
    std::int64_t c = 1;
    std::int64_t d = 1;
    while (true) {
        const std::int64_t med_n = a + c;
        const std::int64_t med_d = b + d;
        if (med_d > max_den) {
            break;
        }
        const double med = static_cast<double>(med_n) / static_cast<double>(med_d);
        if (std::abs(frac - med) <= tol) {
            a = med_n;
            b = med_d;
            break;
        }
        if (frac > med) {
            a = med_n;
            b = med_d;
        } else {
            c = med_n;
            d = med_d;
        }
    }

    const double left = static_cast<double>(a) / static_cast<double>(b);
    const double right = static_cast<double>(c) / static_cast<double>(d);
    Rational best =
        (std::abs(frac - left) <= std::abs(frac - right)) ? Rational{a, b}
                                                          : Rational{c, d};
    if (integer_part != 0) {
        best = best + Rational{integer_part, 1};
    }
    return (sign < 0) ? -best : best;
}

}  // namespace mosaiq::wigner
