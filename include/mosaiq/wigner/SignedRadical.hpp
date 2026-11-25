#pragma once

#include "mosaiq/wigner/Rational.hpp"

#include <cmath>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mosaiq::wigner {

/// Exact algebraic number x = σ √r with σ ∈ {−1,0,+1}, r ∈ ℚ_{≥0}.
/// Canonical: r == 0 ⇔ σ == 0; r is stored as a reduced non-negative Rational.
class SignedRadical {
public:
    constexpr SignedRadical() noexcept = default;

    [[nodiscard]] static SignedRadical from_rational(Rational q)
    {
        if (q.num() == 0) {
            return SignedRadical{};
        }
        const int s = (q.num() < 0) ? -1 : +1;
        // σ √(q²) = q
        return from_signed_radicand(s, q * q);
    }

    [[nodiscard]] static SignedRadical from_signed_radicand(int sign, Rational radicand)
    {
        if (radicand < Rational{0}) {
            throw std::invalid_argument("SignedRadical: negative radicand");
        }
        if (radicand.num() == 0 || sign == 0) {
            return SignedRadical{};
        }
        SignedRadical out;
        out.sign_ = (sign < 0) ? -1 : +1;
        out.radicand_ = radicand;
        return out;
    }

    [[nodiscard]] constexpr int sign() const noexcept { return sign_; }
    [[nodiscard]] constexpr Rational radicand() const noexcept { return radicand_; }

    /// σ |r| ∈ ℚ (signed square useful for rational inner products of ±√r).
    [[nodiscard]] Rational square_signed() const
    {
        if (sign_ == 0) {
            return Rational{0};
        }
        return (sign_ < 0) ? -radicand_ : radicand_;
    }

    [[nodiscard]] Rational square() const { return radicand_; }

    [[nodiscard]] double to_double() const noexcept
    {
        if (sign_ == 0) {
            return 0.0;
        }
        return static_cast<double>(sign_) * std::sqrt(radicand_.to_double());
    }

    [[nodiscard]] long double to_long_double() const noexcept
    {
        if (sign_ == 0) {
            return 0.0L;
        }
        return static_cast<long double>(sign_)
            * std::sqrt(radicand_.to_long_double());
    }

    [[nodiscard]] friend SignedRadical operator-(SignedRadical a)
    {
        if (a.sign_ == 0) {
            return a;
        }
        a.sign_ = -a.sign_;
        return a;
    }

    [[nodiscard]] friend SignedRadical operator*(SignedRadical a, SignedRadical b)
    {
        if (a.sign_ == 0 || b.sign_ == 0) {
            return SignedRadical{};
        }
        return from_signed_radicand(a.sign_ * b.sign_, a.radicand_ * b.radicand_);
    }

    [[nodiscard]] friend SignedRadical operator/(SignedRadical a, SignedRadical b)
    {
        if (b.sign_ == 0 || b.radicand_.num() == 0) {
            throw std::invalid_argument("SignedRadical: division by zero");
        }
        if (a.sign_ == 0) {
            return SignedRadical{};
        }
        return from_signed_radicand(
            a.sign_ * b.sign_, a.radicand_ / b.radicand_);
    }

    [[nodiscard]] friend SignedRadical operator*(SignedRadical a, Rational q)
    {
        return a * from_rational(q);
    }

    [[nodiscard]] friend SignedRadical operator*(Rational q, SignedRadical a)
    {
        return from_rational(q) * a;
    }

    [[nodiscard]] friend bool operator==(SignedRadical a, SignedRadical b) noexcept
    {
        return a.sign_ == b.sign_ && a.radicand_ == b.radicand_;
    }

    [[nodiscard]] friend bool operator!=(SignedRadical a, SignedRadical b) noexcept
    {
        return !(a == b);
    }

private:
    int sign_{0};
    Rational radicand_{0};
};

namespace detail {

[[nodiscard]] inline std::int64_t isqrt_i64(std::int64_t n) noexcept
{
    if (n <= 0) {
        return 0;
    }
    std::int64_t x = n;
    std::int64_t y = (x + 1) / 2;
    while (y < x) {
        x = y;
        y = (x + n / x) / 2;
    }
    return x;
}

/// Factor n = square * square_free with square_free square-free; returns (isqrt(square), square_free).
[[nodiscard]] inline std::pair<std::int64_t, std::int64_t> split_square_free(
    std::int64_t n)
{
    if (n < 0) {
        n = -n;
    }
    std::int64_t square = 1;
    std::int64_t sf = 1;
    for (std::int64_t p = 2; p * p <= n; ++p) {
        int exp = 0;
        while (n % p == 0) {
            n /= p;
            ++exp;
        }
        for (int i = 0; i < exp / 2; ++i) {
            square *= p;
        }
        if (exp % 2 == 1) {
            sf *= p;
        }
    }
    if (n > 1) {
        sf *= n;
    }
    return {square, sf};
}

/// Decompose σ√(p/q) = (Rational coeff) * √(square_free_core).
struct RadicalTerm {
    Rational coeff{0};
    std::int64_t square_free{1};
};

[[nodiscard]] inline RadicalTerm to_coeff_core(SignedRadical x)
{
    if (x.sign() == 0) {
        return {};
    }
    const Rational r = x.radicand();
    // σ √(p/q) = σ √(p q) / q
    const std::int64_t p = r.num() < 0 ? -r.num() : r.num();
    const std::int64_t q = r.den();
#if defined(__SIZEOF_INT128__)
    const __int128 pq = __int128{p} * __int128{q};
    if (pq > __int128{std::int64_t{0x7fffffffffffffffLL}}) {
        throw std::overflow_error("to_coeff_core: radicand too large");
    }
    const auto [sq, sf] = split_square_free(static_cast<std::int64_t>(pq));
#else
    const auto [sq, sf] = split_square_free(p * q);
#endif
    // coeff = σ * sq / q
    Rational coeff{x.sign() * sq, q};
    return RadicalTerm{coeff, sf};
}

[[nodiscard]] inline RadicalTerm multiply_terms(RadicalTerm a, RadicalTerm b)
{
    if (a.coeff.num() == 0 || b.coeff.num() == 0) {
        return {};
    }
    const std::int64_t prod = a.square_free * b.square_free;
    const auto [sq, sf] = split_square_free(prod);
    return RadicalTerm{a.coeff * b.coeff * Rational{sq}, sf};
}

}  // namespace detail

/// Exact algebraic inner product Σ_i u_i v_i as a sum of Rational·√sf cores.
/// Returns true and writes the Rational result when only the sf=1 core survives
/// (including the zero vector case).
[[nodiscard]] inline bool exact_dot_is_rational(
    std::span<const SignedRadical> u,
    std::span<const SignedRadical> v,
    Rational& out)
{
    if (u.size() != v.size()) {
        throw std::invalid_argument("exact_dot_is_rational: size mismatch");
    }
    // Map square-free core → Rational coefficient
    std::vector<std::pair<std::int64_t, Rational>> acc;
    auto add_term = [&](detail::RadicalTerm t) {
        if (t.coeff.num() == 0) {
            return;
        }
        for (auto& [sf, c] : acc) {
            if (sf == t.square_free) {
                c = c + t.coeff;
                return;
            }
        }
        acc.push_back({t.square_free, t.coeff});
    };

    for (std::size_t i = 0; i < u.size(); ++i) {
        add_term(detail::multiply_terms(
            detail::to_coeff_core(u[i]), detail::to_coeff_core(v[i])));
    }

    Rational rational_part{0};
    for (const auto& [sf, c] : acc) {
        if (c.num() == 0) {
            continue;
        }
        if (sf != 1) {
            return false;
        }
        rational_part = rational_part + c;
    }
    out = rational_part;
    return true;
}

/// Exact algebraic inner product as a single SignedRadical (fails if ≥2 square-free cores).
[[nodiscard]] inline bool exact_dot_is_radical(
    std::span<const SignedRadical> u,
    std::span<const SignedRadical> v,
    SignedRadical& out)
{
    if (u.size() != v.size()) {
        throw std::invalid_argument("exact_dot_is_radical: size mismatch");
    }
    std::vector<std::pair<std::int64_t, Rational>> acc;
    auto add_term = [&](detail::RadicalTerm t) {
        if (t.coeff.num() == 0) {
            return;
        }
        for (auto& [sf, c] : acc) {
            if (sf == t.square_free) {
                c = c + t.coeff;
                return;
            }
        }
        acc.push_back({t.square_free, t.coeff});
    };
    for (std::size_t i = 0; i < u.size(); ++i) {
        add_term(detail::multiply_terms(
            detail::to_coeff_core(u[i]), detail::to_coeff_core(v[i])));
    }
    SignedRadical result{};
    int nonzero = 0;
    for (const auto& [sf, c] : acc) {
        if (c.num() == 0) {
            continue;
        }
        ++nonzero;
        if (nonzero > 1) {
            return false;
        }
        // c * √sf = sgn(c) √(c² sf)
        const int sgn = (c.num() < 0) ? -1 : +1;
        result = SignedRadical::from_signed_radicand(sgn, (c * c) * Rational{sf});
    }
    out = result;
    return true;
}

[[nodiscard]] inline bool radical_vec_orthonormal(
    const std::vector<std::vector<SignedRadical>>& basis)
{
    for (std::size_t a = 0; a < basis.size(); ++a) {
        for (std::size_t b = 0; b < basis.size(); ++b) {
            Rational dot{};
            if (!exact_dot_is_rational(basis[a], basis[b], dot)) {
                return false;
            }
            const Rational expect = (a == b) ? Rational{1} : Rational{0};
            if (dot != expect) {
                return false;
            }
        }
    }
    return true;
}

}  // namespace mosaiq::wigner
