#include "mosaiq/wigner/WignerSymbols.hpp"

#include "mosaiq/wigner/RotationMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] long double log_fact(int n)
{
    if (n < 0) {
        throw std::invalid_argument("log_fact: negative");
    }
    // libstdc++ on some hosts exposes C99 long-double math only in the
    // global namespace (::lgammal / ::expl), not under std::.
    return ::lgammal(static_cast<long double>(n) + 1.0L);
}

[[nodiscard]] int parity_int(int n) noexcept
{
    return (n % 2 == 0) ? 1 : -1;
}

/// Racah formula for 3j with twice-integers.
[[nodiscard]] double wigner_3j_impl(
    int two_j1, int two_j2, int two_j3,
    int two_m1, int two_m2, int two_m3)
{
    if ((two_m1 + two_m2 + two_m3) != 0) {
        return 0.0;
    }
    if (((two_j1 + two_j2 + two_j3) % 2) != 0) {
        return 0.0;
    }
    if (std::abs(two_m1) > two_j1 || std::abs(two_m2) > two_j2
        || std::abs(two_m3) > two_j3) {
        return 0.0;
    }
    if (!triangle_valid(
            HalfInteger::from_twice(two_j1),
            HalfInteger::from_twice(two_j2),
            HalfInteger::from_twice(two_j3))) {
        return 0.0;
    }

    // Convert to integer j,m when all integer; general half-integer via twice/2.
    const int j1 = two_j1;
    const int j2 = two_j2;
    const int j3 = two_j3;
    const int m1 = two_m1;
    const int m2 = two_m2;
    const int m3 = two_m3;

    // Use (2j) arithmetic in factorial arguments carefully:
    // factorial of (j+m) where j = two_j/2 → argument = (two_j + two_m)/2.
    auto half = [](int two) -> int {
        if ((two % 2) != 0) {
            throw std::logic_error("wigner_3j: expected even twice-sum");
        }
        return two / 2;
    };

    const int t1 = half(j1 + m1);
    const int t2 = half(j1 - m1);
    const int t3 = half(j2 + m2);
    const int t4 = half(j2 - m2);
    const int t5 = half(j3 + m3);
    const int t6 = half(j3 - m3);
    const int t7 = half(j1 + j2 - j3);
    const int t8 = half(j1 - j2 + j3);
    const int t9 = half(-j1 + j2 + j3);
    const int t10 = half(j1 + j2 + j3) + 1;

    long double log_prefactor =
        0.5L
        * (log_fact(t7) + log_fact(t8) + log_fact(t9) + log_fact(t1) + log_fact(t2)
           + log_fact(t3) + log_fact(t4) + log_fact(t5) + log_fact(t6) - log_fact(t10));

    const int z_min = std::max({0, half(j2 - j3 - m1), half(j1 - j3 + m2)});
    const int z_max = std::min({half(j1 + j2 - j3), half(j1 - m1), half(j2 + m2)});

    long double sum = 0.0L;
    for (int z = z_min; z <= z_max; ++z) {
        const long double term = parity_int(z)
            * ::expl(
                -log_fact(z) - log_fact(half(j1 + j2 - j3) - z)
                - log_fact(half(j1 - m1) - z) - log_fact(half(j2 + m2) - z)
                - log_fact(half(j3 - j2 + m1) + z) - log_fact(half(j3 - j1 - m2) + z));
        sum += term;
    }

    const int phase = parity_int(half(j1 - j2 - m3));
    return static_cast<double>(phase * ::expl(log_prefactor) * sum);
}

[[nodiscard]] long double delta_triangle(int two_a, int two_b, int two_c)
{
    const int x = (two_a + two_b - two_c) / 2;
    const int y = (two_a - two_b + two_c) / 2;
    const int z = (-two_a + two_b + two_c) / 2;
    const int w = (two_a + two_b + two_c) / 2 + 1;
    return ::expl(0.5L * (log_fact(x) + log_fact(y) + log_fact(z) - log_fact(w)));
}

[[nodiscard]] double wigner_6j_impl(
    int a, int b, int c, int d, int e, int f)  // twice-integers
{
    if (!triangle_valid(HalfInteger::from_twice(a), HalfInteger::from_twice(b),
                        HalfInteger::from_twice(c))
        || !triangle_valid(HalfInteger::from_twice(a), HalfInteger::from_twice(e),
                           HalfInteger::from_twice(f))
        || !triangle_valid(HalfInteger::from_twice(d), HalfInteger::from_twice(b),
                           HalfInteger::from_twice(f))
        || !triangle_valid(HalfInteger::from_twice(d), HalfInteger::from_twice(e),
                           HalfInteger::from_twice(c))) {
        return 0.0;
    }

    const long double pre =
        delta_triangle(a, b, c) * delta_triangle(a, e, f) * delta_triangle(d, b, f)
        * delta_triangle(d, e, c);

    const int z_min = std::max(
        {(a + b + c) / 2, (a + e + f) / 2, (d + b + f) / 2, (d + e + c) / 2});
    const int z_max = std::min(
        {(a + b + d + e) / 2, (a + c + d + f) / 2, (b + c + e + f) / 2});

    long double sum = 0.0L;
    for (int z = z_min; z <= z_max; ++z) {
        const long double term = parity_int(z)
            * ::expl(
                log_fact(z + 1) - log_fact(z - (a + b + c) / 2)
                - log_fact(z - (a + e + f) / 2) - log_fact(z - (d + b + f) / 2)
                - log_fact(z - (d + e + c) / 2) - log_fact((a + b + d + e) / 2 - z)
                - log_fact((a + c + d + f) / 2 - z) - log_fact((b + c + e + f) / 2 - z));
        sum += term;
    }
    return static_cast<double>(pre * sum);
}

}  // namespace

double wigner_3j(
    HalfInteger j1, HalfInteger j2, HalfInteger j3,
    HalfInteger m1, HalfInteger m2, HalfInteger m3)
{
    return wigner_3j_impl(
        j1.twice(), j2.twice(), j3.twice(), m1.twice(), m2.twice(), m3.twice());
}

double clebsch_gordan(
    HalfInteger j1, HalfInteger m1,
    HalfInteger j2, HalfInteger m2,
    HalfInteger J, HalfInteger M)
{
    if (m1.twice() + m2.twice() != M.twice()) {
        return 0.0;
    }
    const double threej = wigner_3j(j1, j2, J, m1, m2, -M);
    const int phase = parity_int((j1.twice() - j2.twice() + M.twice()) / 2);
    return phase * std::sqrt(static_cast<double>(J.twice() + 1)) * threej;
}

double wigner_6j(
    HalfInteger j1, HalfInteger j2, HalfInteger j3,
    HalfInteger j4, HalfInteger j5, HalfInteger j6)
{
    return wigner_6j_impl(
        j1.twice(), j2.twice(), j3.twice(), j4.twice(), j5.twice(), j6.twice());
}

double real_gaunt(int l1, int m1, int l2, int m2, int L, int M)
{
    if (l1 < 0 || l2 < 0 || L < 0 || l1 > 12 || l2 > 12 || L > 12) {
        throw std::invalid_argument("real_gaunt: l out of range");
    }
    if (std::abs(m1) > l1 || std::abs(m2) > l2 || std::abs(M) > L) {
        return 0.0;
    }

    // Exact route via complex Gaunt + unitary transform U (MosaiQ real).
    // G_real(m1,m2,M) = Σ_{μ1,μ2,Μ} U_{m1 μ1} U_{m2 μ2} U_{M Μ} G_complex(μ1,μ2,Μ)
    // Complex Gaunt = √((2l1+1)(2l2+1)(2L+1)/4π) * 3j(l1 l2 L; 0 0 0) * 3j(l1 l2 L; μ1 μ2 Μ)

    auto U_row = [](int /*l*/, int m, int mu) -> std::complex<double> {
        // Y_real_m = Σ_μ U_{mμ} Y_complex_μ
        if (m == 0) {
            return (mu == 0) ? std::complex<double>{1.0, 0.0} : std::complex<double>{0.0, 0.0};
        }
        const int am = std::abs(m);
        if (std::abs(mu) != am) {
            return {0.0, 0.0};
        }
        const double s2 = 1.0 / std::sqrt(2.0);
        const double pm = static_cast<double>(parity_int(am));
        if (m > 0) {
            if (mu == am) {
                return {pm * s2, 0.0};
            }
            return {s2, 0.0};  // mu == -am
        }
        // m < 0: 1/(i√2) * ((−1)^μ Y^{+μ} − Y^{−μ})
        // U_{-μ,+μ} = (−1)^μ /(i√2) = −i (−1)^μ /√2
        // U_{-μ,−μ} = −1/(i√2) = i/√2
        if (mu == am) {
            return {0.0, -pm * s2};
        }
        return {0.0, s2};
    };

    auto complex_gaunt = [](int la, int mua, int lb, int mub, int Lc, int Muc) -> double {
        if (mua + mub + Muc != 0) {
            return 0.0;
        }
        const double j000 = wigner_3j(
            HalfInteger::from_int(la), HalfInteger::from_int(lb), HalfInteger::from_int(Lc),
            HalfInteger::from_int(0), HalfInteger::from_int(0), HalfInteger::from_int(0));
        const double jmmm = wigner_3j(
            HalfInteger::from_int(la), HalfInteger::from_int(lb), HalfInteger::from_int(Lc),
            HalfInteger::from_int(mua), HalfInteger::from_int(mub), HalfInteger::from_int(Muc));
        const double pref = std::sqrt(
            static_cast<double>((2 * la + 1) * (2 * lb + 1) * (2 * Lc + 1))
            / (4.0 * std::numbers::pi));
        return pref * j000 * jmmm;
    };

    std::complex<double> sum{0.0, 0.0};
    for (int mu1 = -l1; mu1 <= l1; ++mu1) {
        for (int mu2 = -l2; mu2 <= l2; ++mu2) {
            for (int Mu = -L; Mu <= L; ++Mu) {
                const auto u1 = U_row(l1, m1, mu1);
                const auto u2 = U_row(l2, m2, mu2);
                const auto u3 = U_row(L, M, Mu);
                if (u1 == std::complex<double>{0.0, 0.0}
                    || u2 == std::complex<double>{0.0, 0.0}
                    || u3 == std::complex<double>{0.0, 0.0}) {
                    continue;
                }
                sum += u1 * u2 * u3 * complex_gaunt(l1, mu1, l2, mu2, L, Mu);
            }
        }
    }
    return sum.real();
}

}  // namespace mosaiq::wigner
