#include "mosaiq/wigner/Wigner9j.hpp"

#include "mosaiq/wigner/WignerSymbols.hpp"

#include <algorithm>
#include <cmath>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] int parity_int(int n) noexcept
{
    return (n % 2 == 0) ? 1 : -1;
}

}  // namespace

double wigner_9j(
    HalfInteger j1, HalfInteger j2, HalfInteger j12,
    HalfInteger j3, HalfInteger j4, HalfInteger j34,
    HalfInteger j13, HalfInteger j24, HalfInteger J)
{
    // Six triad checks (three rows + three columns).
    if (!triangle_valid(j1, j2, j12) || !triangle_valid(j3, j4, j34)
        || !triangle_valid(j13, j24, J) || !triangle_valid(j1, j3, j13)
        || !triangle_valid(j2, j4, j24) || !triangle_valid(j12, j34, J)) {
        return 0.0;
    }

    // Intersection of x ranges from the three 6j triangles.
    // x couples: (j1,j2,j12; j34,J,x), (j3,j4,j34; j2,x,j24), (j13,j24,J; x,j1,j3)
    const int two_x_lo = std::max(
        {std::abs(j12.twice() - J.twice()), std::abs(j2.twice() - j24.twice()),
         std::abs(j1.twice() - j3.twice())});
    // Also lower bounds from other triangle legs:
    const int two_x_lo2 = std::max(
        {two_x_lo, std::abs(j34.twice() - j1.twice()) /* unused */,
         0});
    (void)two_x_lo2;

    int x_min = 0;
    int x_max = j1.twice() + j2.twice() + j3.twice() + j4.twice() + j12.twice()
        + j34.twice() + j13.twice() + j24.twice() + J.twice();

    // Tight bounds: x between max of lower triangle bounds and min of upper.
    x_min = std::max(
        {std::abs(j12.twice() - J.twice()), std::abs(j34.twice() - j1.twice()),
         std::abs(j2.twice() - j24.twice()), std::abs(j13.twice() - j1.twice()),
         std::abs(j3.twice() - j13.twice()), std::abs(j4.twice() - j2.twice())});
    // Correct lower: for 6j {a b c; d e f} need |a-b|≤c≤a+b etc for each triad.
    // For {j1 j2 j12; j34 J x}: triads (j1,j2,j12), (j34,J,x), (j1,j34,x)? No —
    // 6j {j1 j2 j12; j34 J x} has columns (j1,j34,x)? Standard 6j {a b c; d e f}
    // triangles: (a,b,c), (a,e,f), (d,b,f), (d,e,c).
    // So {j1 j2 j12; j34 J x}: (j1,j2,j12), (j1,J,x), (j34,j2,x), (j34,J,j12).
    x_min = std::max(
        {std::abs(j1.twice() - J.twice()), std::abs(j34.twice() - j2.twice()),
         std::abs(j2.twice() - j24.twice()), std::abs(j3.twice() - j4.twice()),
         std::abs(j13.twice() - j24.twice()), std::abs(j1.twice() - j3.twice())});
    x_max = std::min(
        {j1.twice() + J.twice(), j34.twice() + j2.twice(), j2.twice() + j24.twice(),
         j3.twice() + j4.twice() /* not x */, j13.twice() + j24.twice(),
         j1.twice() + j3.twice()});

    // Rebuild bounds carefully from the three 6j x-legs.
    // 6j1 = {j1 j2 j12; j34 J x}: x in (j1,J,x) and (j34,j2,x)
    // 6j2 = {j3 j4 j34; j2 x j24}: x in (j3? no) — triangles (j3,j4,j34),(j3,x,j24),(j2,j4,j24),(j2,x,j34)
    // 6j3 = {j13 j24 J; x j1 j3}: triangles (j13,j24,J),(j13,j1,j3),(x,j24,j3),(x,j1,J)

    const int lo1 = std::max(std::abs(j1.twice() - J.twice()), std::abs(j34.twice() - j2.twice()));
    const int hi1 = std::min(j1.twice() + J.twice(), j34.twice() + j2.twice());
    const int lo2 = std::max(std::abs(j3.twice() - j24.twice()), std::abs(j2.twice() - j34.twice()));
    const int hi2 = std::min(j3.twice() + j24.twice(), j2.twice() + j34.twice());
    const int lo3 = std::max(std::abs(j24.twice() - j3.twice()), std::abs(j1.twice() - J.twice()));
    const int hi3 = std::min(j24.twice() + j3.twice(), j1.twice() + J.twice());

    x_min = std::max({lo1, lo2, lo3});
    x_max = std::min({hi1, hi2, hi3});
    if (x_min > x_max) {
        return 0.0;
    }
    // two_x steps by 2; ensure parity matches (j1+J) etc.
    if (((x_min + j1.twice() + J.twice()) % 2) != 0) {
        ++x_min;
    }
    if (x_min > x_max) {
        return 0.0;
    }

    long double sum = 0.0L;
    for (int two_x = x_min; two_x <= x_max; two_x += 2) {
        const auto x = HalfInteger::from_twice(two_x);
        const double s1 = wigner_6j(j1, j2, j12, j34, J, x);
        const double s2 = wigner_6j(j3, j4, j34, j2, x, j24);
        const double s3 = wigner_6j(j13, j24, J, x, j1, j3);
        const long double phase = static_cast<long double>(parity_int(two_x));
        // (-1)^{2x} = (+1) always for integer 2x; for half-integer x, 2x odd → -1.
        // two_x is always integer; (-1)^{two_x} = parity_int(two_x).
        // Convention: (-1)^{2x} with x = two_x/2 → (-1)^{two_x}.
        sum += phase * static_cast<long double>(two_x + 1) * s1 * s2 * s3;
    }
    return static_cast<double>(sum);
}

double ls_to_jj_coefficient(
    HalfInteger l1, HalfInteger s1, HalfInteger j1,
    HalfInteger l2, HalfInteger s2, HalfInteger j2,
    HalfInteger L, HalfInteger S, HalfInteger J)
{
    const double nine = wigner_9j(l1, s1, j1, l2, s2, j2, L, S, J);
    if (nine == 0.0) {
        return 0.0;
    }
    const long double pref = std::sqrt(
        static_cast<long double>(j1.twice() + 1)
        * static_cast<long double>(j2.twice() + 1)
        * static_cast<long double>(L.twice() + 1)
        * static_cast<long double>(S.twice() + 1));
    return static_cast<double>(pref * nine);
}

}  // namespace mosaiq::wigner
