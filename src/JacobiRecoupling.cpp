#include "mosaiq/wigner/JacobiRecoupling.hpp"

#include "mosaiq/wigner/RotationMatrix.hpp"
#include "mosaiq/wigner/WignerSymbols.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <map>
#include <mutex>
#include <numbers>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <array>
#include <utility>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] long double log_fact(int n)
{
    if (n < 0) {
        throw std::invalid_argument("log_fact: negative");
    }
    return ::lgammal(static_cast<long double>(n) + 1.0L);
}

[[nodiscard]] double binom(int n, int k)
{
    if (k < 0 || k > n) {
        return 0.0;
    }
    return static_cast<double>(
        ::expl(log_fact(n) - log_fact(k) - log_fact(n - k)));
}

[[nodiscard]] double factorial(int n)
{
    return static_cast<double>(::expl(log_fact(n)));
}

[[nodiscard]] Vec3d make_vec(double x, double y, double z)
{
    return {x, y, z};
}

[[nodiscard]] double dot3(const Vec3d& a, const Vec3d& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

[[nodiscard]] double norm3(const Vec3d& a)
{
    return std::sqrt(dot3(a, a));
}

[[nodiscard]] Vec3d scale3(const Vec3d& a, double s)
{
    return {a[0] * s, a[1] * s, a[2] * s};
}

[[nodiscard]] Vec3d add3(const Vec3d& a, const Vec3d& b)
{
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

/// Associated Legendre P_l^m (m≥0) without Condon–Shortley (−1)^m (we apply separately).
[[nodiscard]] double assoc_legendre_P(int l, int m, double x)
{
    if (m < 0 || m > l) {
        return 0.0;
    }
    // Ferrers function P_l^m including (−1)^m (standard numerical recipes style).
    double pmm = 1.0;
    if (m > 0) {
        const double somx2 = std::sqrt(std::max(0.0, (1.0 - x) * (1.0 + x)));
        double fact = 1.0;
        for (int i = 1; i <= m; ++i) {
            pmm *= -fact * somx2;
            fact += 2.0;
        }
    }
    if (l == m) {
        return pmm;
    }
    double pmmp1 = x * (2 * m + 1) * pmm;
    if (l == m + 1) {
        return pmmp1;
    }
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ++ll) {
        pll = ((2 * ll - 1) * x * pmmp1 - (ll + m - 1) * pmm) / (ll - m);
        pmm = pmmp1;
        pmmp1 = pll;
    }
    return pll;
}

/// Condon–Shortley complex Y_l^m(r̂).
[[nodiscard]] std::complex<double> complex_Ylm(int l, int m, const Vec3d& r)
{
    const double rr = norm3(r);
    if (rr < 1e-15) {
        return (l == 0) ? std::complex<double>{1.0 / std::sqrt(4.0 * std::numbers::pi), 0.0}
                        : std::complex<double>{0.0, 0.0};
    }
    const double ct = r[2] / rr;
    const double phi = std::atan2(r[1], r[0]);
    const int am = std::abs(m);
    const double Plm = assoc_legendre_P(l, am, ct);
    const double norm = std::sqrt(
        (2.0 * l + 1.0) / (4.0 * std::numbers::pi)
        * factorial(l - am) / factorial(l + am));
    std::complex<double> Y = norm * Plm
        * std::exp(std::complex<double>{0.0, static_cast<double>(am) * phi});
    if (m < 0) {
        // Y_l^{-m} = (−1)^m (Y_l^m)*
        const double phase = (am % 2 == 0) ? 1.0 : -1.0;
        Y = phase * std::conj(Y);
    }
    return Y;
}

[[nodiscard]] double spin_recoupling_overlap(
    const std::array<HalfInteger, 3>& spins,
    int alpha,
    int beta,
    HalfInteger s12a,
    HalfInteger s3a,
    HalfInteger Sa,
    HalfInteger s12b,
    HalfInteger s3b,
    HalfInteger Sb)
{
    if (Sa != Sb) {
        return 0.0;
    }
    (void)s3a;
    (void)s3b;
    const HalfInteger MS = Sa;

    auto channel_amp = [&](int part, HalfInteger s12, HalfInteger SS,
                           const HalfInteger m[3]) -> double {
        const auto p = JacobiKinematics::pair_spectator(part);
        const int i = p[0];
        const int j = p[1];
        const int k = p[2];
        const HalfInteger m12 = m[i] + m[j];
        const double cg1 = clebsch_gordan(
            spins[static_cast<std::size_t>(i)], m[i],
            spins[static_cast<std::size_t>(j)], m[j], s12, m12);
        const double cg2 = clebsch_gordan(
            s12, m12, spins[static_cast<std::size_t>(k)], m[k], SS, MS);
        return cg1 * cg2;
    };

    double acc = 0.0;
    const int t1 = spins[0].twice();
    const int t2 = spins[1].twice();
    const int t3 = spins[2].twice();
    for (int tm1 = -t1; tm1 <= t1; tm1 += 2) {
        for (int tm2 = -t2; tm2 <= t2; tm2 += 2) {
            for (int tm3 = -t3; tm3 <= t3; tm3 += 2) {
                const HalfInteger m[3] = {
                    HalfInteger::from_twice(tm1),
                    HalfInteger::from_twice(tm2),
                    HalfInteger::from_twice(tm3),
                };
                if (m[0] + m[1] + m[2] != MS) {
                    continue;
                }
                acc += channel_amp(alpha, s12a, Sa, m)
                    * channel_amp(beta, s12b, Sb, m);
            }
        }
    }
    return acc;
}

[[nodiscard]] std::complex<double> coupled_Y(
    int l1, int l2, int L, int M, const Vec3d& a, const Vec3d& b)
{
    std::complex<double> acc{0.0, 0.0};
    for (int m1 = -l1; m1 <= l1; ++m1) {
        const int m2 = M - m1;
        if (m2 < -l2 || m2 > l2) {
            continue;
        }
        const double cg = clebsch_gordan(
            HalfInteger::from_int(l1), HalfInteger::from_int(m1),
            HalfInteger::from_int(l2), HalfInteger::from_int(m2),
            HalfInteger::from_int(L), HalfInteger::from_int(M));
        if (std::abs(cg) < 1e-18) {
            continue;
        }
        acc += cg * complex_Ylm(l1, m1, a) * complex_Ylm(l2, m2, b);
    }
    return acc;
}

}  // namespace

std::array<double, 2> JacobiKinematics::rotation_cos_sin(int alpha, int beta) const
{
    if (alpha == beta) {
        return {1.0, 0.0};
    }
    const auto pb = pair_spectator(beta);
    const auto pa = pair_spectator(alpha);
    const int ib = pb[0];
    const int jb = pb[1];
    const int kb = pb[2];
    const int ia = pa[0];
    const int ja = pa[1];
    const int ka = pa[2];

    const double mib = mass[static_cast<std::size_t>(ib)];
    const double mjb = mass[static_cast<std::size_t>(jb)];

    auto jacobi_raw = [&](int i, int j, int k, const Vec3d& r1, const Vec3d& r2,
                          const Vec3d& r3) {
        const Vec3d rs[3] = {r1, r2, r3};
        const double mi = mass[static_cast<std::size_t>(i)];
        const double mj = mass[static_cast<std::size_t>(j)];
        Vec3d rho{
            rs[i][0] - rs[j][0],
            rs[i][1] - rs[j][1],
            rs[i][2] - rs[j][2],
        };
        Vec3d Rcm{
            (mi * rs[i][0] + mj * rs[j][0]) / (mi + mj),
            (mi * rs[i][1] + mj * rs[j][1]) / (mi + mj),
            (mi * rs[i][2] + mj * rs[j][2]) / (mi + mj),
        };
        Vec3d lambda{
            Rcm[0] - rs[k][0],
            Rcm[1] - rs[k][1],
            Rcm[2] - rs[k][2],
        };
        (void)k;
        return std::array<Vec3d, 2>{rho, lambda};
    };

    const double mu_b = mu_pair(beta);
    const double mu_a = mu_pair(alpha);
    const double nu_a = mu_spectator(alpha);

    Vec3d r[3] = {make_vec(0, 0, 0), make_vec(0, 0, 0), make_vec(0, 0, 0)};
    const double inv_sqrt_mu = 1.0 / std::sqrt(mu_b);
    r[ib] = make_vec((mjb / (mib + mjb)) * inv_sqrt_mu, 0, 0);
    r[jb] = make_vec(-(mib / (mib + mjb)) * inv_sqrt_mu, 0, 0);
    r[kb] = make_vec(0, 0, 0);

    auto [rho_a, lam_a] = jacobi_raw(ia, ja, ka, r[0], r[1], r[2]);
    Vec3d rho_hat{
        std::sqrt(mu_a) * rho_a[0], std::sqrt(mu_a) * rho_a[1],
        std::sqrt(mu_a) * rho_a[2]};
    Vec3d lam_hat{
        std::sqrt(nu_a) * lam_a[0], std::sqrt(nu_a) * lam_a[1],
        std::sqrt(nu_a) * lam_a[2]};
    const double cos_phi = rho_hat[0];
    const double sin_phi = -lam_hat[0];
    const double nrm = std::hypot(cos_phi, sin_phi);
    if (nrm < 1e-14) {
        throw std::runtime_error("JacobiKinematics: degenerate probe");
    }
    return {cos_phi / nrm, sin_phi / nrm};
}

double associated_laguerre(int n, double alpha, double x)
{
    if (n < 0) {
        return 0.0;
    }
    if (n == 0) {
        return 1.0;
    }
    double L0 = 1.0;
    double L1 = 1.0 + alpha - x;
    if (n == 1) {
        return L1;
    }
    for (int k = 2; k <= n; ++k) {
        const double Lk = ((2 * k - 1 + alpha - x) * L1 - (k - 1 + alpha) * L0) / k;
        L0 = L1;
        L1 = Lk;
    }
    return L1;
}

double ho_radial_R(int n, int l, double r, double b)
{
    if (b <= 0.0) {
        throw std::invalid_argument("ho_radial_R: b <= 0");
    }
    const double rho = r / b;
    const double alpha = l + 0.5;
    const long double logN = 0.5L
        * (std::log(2.0L) + log_fact(n)
           - ::lgammal(static_cast<long double>(n + l) + 1.5L));
    const double N = static_cast<double>(::expl(logN));
    return N * std::pow(rho, l) * std::exp(-0.5 * rho * rho)
        * associated_laguerre(n, alpha, rho * rho) / std::pow(b, 1.5);
}

double spherical_bessel_j(int l, double x)
{
    if (l < 0) {
        throw std::invalid_argument("spherical_bessel_j: l < 0");
    }
    if (std::abs(x) < 1e-12) {
        return (l == 0) ? 1.0 : 0.0;
    }
    if (std::abs(x) < 0.5 && l > 8) {
        double num = 1.0;
        double den = 1.0;
        for (int k = 1; k <= l; ++k) {
            num *= x;
            den *= (2 * k + 1);
        }
        return num / den;
    }
    double j0 = std::sin(x) / x;
    if (l == 0) {
        return j0;
    }
    double j1 = std::sin(x) / (x * x) - std::cos(x) / x;
    if (l == 1) {
        return j1;
    }
    double jm2 = j0;
    double jm1 = j1;
    for (int n = 2; n <= l; ++n) {
        const double jn = ((2 * n - 1) / x) * jm1 - jm2;
        jm2 = jm1;
        jm1 = jn;
    }
    return jm1;
}

double talmi_1d_bracket(int nx, int Nx, int nxp, int Nxp, double c, double s)
{
    if (nx + Nx != nxp + Nxp) {
        return 0.0;
    }
    if (nx < 0 || Nx < 0 || nxp < 0 || Nxp < 0) {
        return 0.0;
    }
    const double pref = std::sqrt(
        factorial(nx) * factorial(Nx) / (factorial(nxp) * factorial(Nxp)));
    double sum = 0.0;
    const int kmin = std::max(0, nx - Nxp);
    const int kmax = std::min(nx, nxp);
    for (int k = kmin; k <= kmax; ++k) {
        const int pow_c = Nxp - nx + 2 * k;
        const int pow_s = nxp - k;
        const int pow_ms = nx - k;
        sum += binom(nxp, k) * binom(Nxp, nx - k)
            * std::pow(c, pow_c) * std::pow(s, pow_s) * std::pow(-s, pow_ms);
    }
    return pref * sum;
}

namespace {

constexpr int kTMMaxPoints = 12;  // max Gauss–Hermite points per axis.

struct GHRule {
    long double x[kTMMaxPoints]{};
    long double w[kTMMaxPoints]{};
    GHRule() = default;
    explicit GHRule(int n)
    {
        const long double pim4 = 0.751125544464942482L;  // π^{-1/4}
        const long double eps = 1e-19L;
        long double z = 0.0L;
        for (int i = 0; i < (n + 1) / 2; ++i) {
            if (i == 0) {
                z = sqrtl(2.0L * n + 1.0L) - 1.85575L * powl(2.0L * n + 1.0L, -1.0L / 6.0L);
            } else if (i == 1) {
                z -= 1.14L * powl(static_cast<long double>(n), 0.426L) / z;
            } else if (i == 2) {
                z = 1.86L * z - 0.86L * x[0];
            } else if (i == 3) {
                z = 1.91L * z - 0.91L * x[1];
            } else {
                z = 2.0L * z - x[i - 2];
            }
            long double pp = 1.0L;
            for (int it = 0; it < 100; ++it) {
                long double p1 = pim4;
                long double p2 = 0.0L;
                for (int j = 0; j < n; ++j) {
                    const long double p3 = p2;
                    p2 = p1;
                    p1 = z * sqrtl(2.0L / (j + 1)) * p2 - sqrtl(static_cast<long double>(j) / (j + 1)) * p3;
                }
                pp = sqrtl(2.0L * n) * p2;
                const long double dz = p1 / pp;
                z -= dz;
                if (fabsl(dz) < eps) {
                    break;
                }
            }
            x[i] = z;
            x[n - 1 - i] = -z;
            w[i] = 2.0L / (pp * pp);
            w[n - 1 - i] = w[i];
        }
    }
};

/// n-point Gauss–Hermite rule (exact for polynomials of degree ≤ 2n−1 per axis).
[[nodiscard]] const GHRule& gh_rule(int n)
{
    static const std::vector<GHRule> rules = [] {
        std::vector<GHRule> r(kTMMaxPoints + 1);
        for (int k = 2; k <= kTMMaxPoints; ++k) {
            r[static_cast<std::size_t>(k)] = GHRule(k);
        }
        return r;
    }();
    return rules[static_cast<std::size_t>(n)];
}

/// Y_{l m}(r̂) for m = -l..l (Condon–Shortley), stored at out[m + l].
void ylm_all(int l, const double v[3], std::complex<double>* out)
{
    static const auto norms = [] {
        std::array<std::array<long double, 10>, 10> t{};
        for (int ll = 0; ll < 10; ++ll) {
            for (int m = 0; m <= ll; ++m) {
                long double ratio = 1.0L;  // (l-m)!/(l+m)!
                for (int k = ll - m + 1; k <= ll + m; ++k) {
                    ratio /= static_cast<long double>(k);
                }
                t[ll][m] = sqrtl((2.0L * ll + 1.0L) / (4.0L * std::numbers::pi_v<long double>) * ratio);
            }
        }
        return t;
    }();
    const double rxy2 = v[0] * v[0] + v[1] * v[1];
    const double rr = std::sqrt(rxy2 + v[2] * v[2]);
    if (rr < 1e-300) {
        for (int m = -l; m <= l; ++m) {
            out[m + l] = (l == 0) ? std::complex<double>{1.0 / std::sqrt(4.0 * std::numbers::pi), 0.0}
                                  : std::complex<double>{0.0, 0.0};
        }
        return;
    }
    const double rxy = std::sqrt(rxy2);
    const double ct = v[2] / rr;
    const double st = rxy / rr;
    const std::complex<double> eip = (rxy < 1e-300)
        ? std::complex<double>{1.0, 0.0}
        : std::complex<double>{v[0] / rxy, v[1] / rxy};
    double pmm = 1.0;  // P_m^m with CS phase
    std::complex<double> eimp{1.0, 0.0};
    for (int m = 0; m <= l; ++m) {
        if (m > 0) {
            pmm *= -(2.0 * m - 1.0) * st;
            eimp *= eip;
        }
        double p = pmm;
        if (l > m) {
            double pm1 = ct * (2 * m + 1) * pmm;
            double pm2 = pmm;
            p = pm1;
            for (int ll = m + 2; ll <= l; ++ll) {
                p = ((2 * ll - 1) * ct * pm1 - (ll + m - 1) * pm2) / (ll - m);
                pm2 = pm1;
                pm1 = p;
            }
        }
        const std::complex<double> y =
            static_cast<double>(norms[l][m]) * p * eimp;
        out[m + l] = y;
        if (m > 0) {
            out[-m + l] = ((m % 2 == 0) ? 1.0 : -1.0) * std::conj(y);
        }
    }
}

/// R̃_nl(r) = R_nl(r; b=1) / exp(−r²/2) = N r^l L_n^{l+1/2}(r²).
struct RadialPoly {
    int n{0};
    int l{0};
    double norm{0.0};
    RadialPoly(int n_, int l_) : n(n_), l(l_)
    {
        const long double logN = 0.5L
            * (std::log(2.0L) + log_fact(n_)
               - ::lgammal(static_cast<long double>(n_ + l_) + 1.5L));
        norm = static_cast<double>(::expl(logN));
    }
    [[nodiscard]] double operator()(double r2, double r) const
    {
        double rl = 1.0;
        for (int k = 0; k < l; ++k) {
            rl *= r;
        }
        return norm * rl * associated_laguerre(n, l + 0.5, r2);
    }
};

/// Coupled (l1,l2)L, M=0 wavefunction without gaussian.
struct CoupledPoly {
    int l1, l2;
    RadialPoly R1, R2;
    std::vector<double> cg;  // index m1 + l1; m2 = -m1
    CoupledPoly(int n1, int l1_, int n2, int l2_, int L)
        : l1(l1_), l2(l2_), R1(n1, l1_), R2(n2, l2_), cg(2 * l1_ + 1, 0.0)
    {
        for (int m1 = -l1; m1 <= l1; ++m1) {
            if (-m1 < -l2 || -m1 > l2) {
                continue;
            }
            cg[m1 + l1] = clebsch_gordan(
                HalfInteger::from_int(l1), HalfInteger::from_int(m1),
                HalfInteger::from_int(l2), HalfInteger::from_int(-m1),
                HalfInteger::from_int(L), HalfInteger::from_int(0));
        }
    }
    /// Fill a[m+l1] = R̃1 Y_{l1 m}(ρ).
    void part1(const double v[3], std::complex<double>* a) const
    {
        const double r2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        ylm_all(l1, v, a);
        const double R = R1(r2, std::sqrt(r2));
        for (int k = 0; k < 2 * l1 + 1; ++k) {
            a[k] *= R;
        }
    }
    void part2(const double v[3], std::complex<double>* b) const
    {
        const double r2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        ylm_all(l2, v, b);
        const double R = R2(r2, std::sqrt(r2));
        for (int k = 0; k < 2 * l2 + 1; ++k) {
            b[k] *= R;
        }
    }
    [[nodiscard]] std::complex<double> combine(
        const std::complex<double>* a, const std::complex<double>* b) const
    {
        std::complex<double> acc{0.0, 0.0};
        for (int m1 = -l1; m1 <= l1; ++m1) {
            const double g = cg[m1 + l1];
            if (g != 0.0) {
                acc += g * a[m1 + l1] * b[-m1 + l2];
            }
        }
        return acc;
    }
};

[[nodiscard]] double talmi_moshinsky_direct(
    int n_rho, int l_rho, int n_lambda, int l_lambda, int L,
    int np_rho, int lp_rho, int np_lambda, int lp_lambda,
    double c, double s)
{
    // Integrand is polynomial of degree ≤ 2N per axis (N = shell number), so
    // N+1 points are exact; use N+3 for margin (≥ 10 for N ≥ 7).
    const int N = 2 * n_rho + l_rho + 2 * n_lambda + l_lambda;
    const int np = std::min(kTMMaxPoints, std::max(N + 3, 4));
    const int ng = np * np * np;
    const auto& gh = gh_rule(np);
    const CoupledPoly U(n_rho, l_rho, n_lambda, l_lambda, L);
    const CoupledPoly Pr(np_rho, lp_rho, np_lambda, lp_lambda, L);

    std::vector<double> pos(static_cast<std::size_t>(ng) * 3);
    std::vector<long double> wt(static_cast<std::size_t>(ng));
    for (int ix = 0, g = 0; ix < np; ++ix) {
        for (int iy = 0; iy < np; ++iy) {
            for (int iz = 0; iz < np; ++iz, ++g) {
                pos[3 * g + 0] = static_cast<double>(gh.x[ix]);
                pos[3 * g + 1] = static_cast<double>(gh.x[iy]);
                pos[3 * g + 2] = static_cast<double>(gh.x[iz]);
                wt[g] = gh.w[ix] * gh.w[iy] * gh.w[iz];
            }
        }
    }
    const int d1 = 2 * l_rho + 1;
    const int d2 = 2 * l_lambda + 1;
    std::vector<std::complex<double>> A1(static_cast<std::size_t>(ng) * d1);
    std::vector<std::complex<double>> A2(static_cast<std::size_t>(ng) * d2);
    for (int g = 0; g < ng; ++g) {
        U.part1(&pos[3 * g], &A1[static_cast<std::size_t>(g) * d1]);
        U.part2(&pos[3 * g], &A2[static_cast<std::size_t>(g) * d2]);
    }

    std::complex<long double> acc{0.0L, 0.0L};
    std::complex<double> bp1[32];
    std::complex<double> bp2[32];
    for (int i = 0; i < ng; ++i) {
        const double* ri = &pos[3 * i];
        for (int j = 0; j < ng; ++j) {
            const double* lj = &pos[3 * j];
            const long double w = wt[i] * wt[j];
            if (w < 1e-45L) {
                continue;
            }
            const double rp[3] = {
                c * ri[0] + s * lj[0], c * ri[1] + s * lj[1], c * ri[2] + s * lj[2]};
            const double lp[3] = {
                -s * ri[0] + c * lj[0], -s * ri[1] + c * lj[1], -s * ri[2] + c * lj[2]};
            Pr.part1(rp, bp1);
            Pr.part2(lp, bp2);
            const std::complex<double> prim = Pr.combine(bp1, bp2);
            const std::complex<double> unp = U.combine(
                &A1[static_cast<std::size_t>(i) * d1], &A2[static_cast<std::size_t>(j) * d2]);
            const std::complex<double> prod = std::conj(unp) * prim;
            acc += w * std::complex<long double>(prod.real(), prod.imag());
        }
    }
    return static_cast<double>(acc.real());
}

}  // namespace

double talmi_moshinsky_bracket(
    int n_rho, int l_rho, int n_lambda, int l_lambda, int L,
    int np_rho, int lp_rho, int np_lambda, int lp_lambda,
    double cos_phi, double sin_phi)
{
    const int N = 2 * n_rho + l_rho + 2 * n_lambda + l_lambda;
    const int Np = 2 * np_rho + lp_rho + 2 * np_lambda + lp_lambda;
    if (N != Np) {
        return 0.0;
    }
    if (((l_rho + l_lambda) % 2) != ((lp_rho + lp_lambda) % 2)) {
        return 0.0;
    }
    if (L < std::abs(l_rho - l_lambda) || L > l_rho + l_lambda) {
        return 0.0;
    }
    if (L < std::abs(lp_rho - lp_lambda) || L > lp_rho + lp_lambda) {
        return 0.0;
    }
    if (n_rho < 0 || n_lambda < 0 || np_rho < 0 || np_lambda < 0) {
        return 0.0;
    }
    if (N > 8) {
        throw std::invalid_argument("talmi_moshinsky_bracket: N > 8 not supported");
    }

    // Identity shortcut.
    if (cos_phi == 1.0 && sin_phi == 0.0) {
        return (n_rho == np_rho && l_rho == lp_rho && n_lambda == np_lambda
                && l_lambda == lp_lambda)
            ? 1.0
            : 0.0;
    }

    using Key = std::tuple<int, int, int, int, int, int, int, int, int, double, double>;
    static std::mutex mu;
    static std::map<Key, double> cache;
    const Key key{n_rho, l_rho, n_lambda, l_lambda, L,
                  np_rho, lp_rho, np_lambda, lp_lambda, cos_phi, sin_phi};
    {
        std::lock_guard<std::mutex> lock(mu);
        const auto it = cache.find(key);
        if (it != cache.end()) {
            return it->second;
        }
    }
    const double val = talmi_moshinsky_direct(
        n_rho, l_rho, n_lambda, l_lambda, L,
        np_rho, lp_rho, np_lambda, lp_lambda, cos_phi, sin_phi);
    std::lock_guard<std::mutex> lock(mu);
    cache.emplace(key, val);
    return val;
}

double ho_spherical_bessel_overlap(int n, int l, double k, double b)
{
    if (b <= 0.0) {
        throw std::invalid_argument("ho_spherical_bessel_overlap: b <= 0");
    }
    const double kappa = k * b;
    const long double logN = 0.5L
        * (std::log(2.0L) + log_fact(n)
           - ::lgammal(static_cast<long double>(n + l) + 1.5L));
    const double N = static_cast<double>(::expl(logN));
    const double phase = ((n % 2) == 0) ? 1.0 : -1.0;
    return phase * std::pow(b, 1.5) * N * std::sqrt(0.5 * std::numbers::pi)
        * std::pow(kappa, l) * std::exp(-0.5 * kappa * kappa)
        * associated_laguerre(n, l + 0.5, kappa * kappa);
}

ShiftedJacobiMomenta shifted_jacobi_momenta(
    double q_alpha,
    double q_beta,
    double u,
    const JacobiKinematics& kin,
    int alpha,
    int beta)
{
    ShiftedJacobiMomenta out{};
    if (alpha == beta) {
        out.p_alpha = 0.0;
        out.p_beta = 0.0;
        out.cos_p_alpha_q_alpha = 0.0;
        out.cos_p_beta_q_alpha = 0.0;
        return out;
    }
    const auto cs = kin.rotation_cos_sin(alpha, beta);
    const double c = cs[0];
    const double s = cs[1];
    const double nu_a = kin.mu_spectator(alpha);
    const double nu_b = kin.mu_spectator(beta);
    const double mu_a = kin.mu_pair(alpha);
    const double mu_b = kin.mu_pair(beta);

    // Mass-normalized spectator momenta.
    const double Qa = std::sqrt(nu_a) * q_alpha;
    const double Qb = std::sqrt(nu_b) * q_beta;
    // Q_α = −s P_β + c Q_β  with Q_α ∥ z, Q_β in xz-plane at cosine u.
    // |c Q_β − Q_α| / |s| = |P_β|
    const Vec3d Qavec{0.0, 0.0, Qa};
    const Vec3d Qbvec{Qb * std::sqrt(std::max(0.0, 1.0 - u * u)), 0.0, Qb * u};
    Vec3d Pbvec;
    if (std::abs(s) < 1e-15) {
        Pbvec = {0.0, 0.0, 0.0};
    } else {
        Pbvec = scale3(add3(scale3(Qbvec, c), scale3(Qavec, -1.0)), 1.0 / s);
    }
    const Vec3d Pavec = add3(scale3(Pbvec, c), scale3(Qbvec, s));

    const double Pa = norm3(Pavec);
    const double Pb = norm3(Pbvec);
    out.p_alpha = Pa / std::sqrt(mu_a);
    out.p_beta = Pb / std::sqrt(mu_b);
    out.cos_p_alpha_q_alpha =
        (Pa < 1e-15 || Qa < 1e-15) ? 0.0 : dot3(Pavec, Qavec) / (Pa * Qa);
    // cos(p_β, q_α): use Q_α direction
    out.cos_p_beta_q_alpha =
        (Pb < 1e-15 || Qa < 1e-15) ? 0.0 : dot3(Pbvec, Qavec) / (Pb * Qa);
    // Clamp
    out.cos_p_alpha_q_alpha = std::clamp(out.cos_p_alpha_q_alpha, -1.0, 1.0);
    out.cos_p_beta_q_alpha = std::clamp(out.cos_p_beta_q_alpha, -1.0, 1.0);
    return out;
}

double spherical_bessel_pw_kernel(
    const JacobiChannel& ga,
    const JacobiChannel& gb,
    double q_alpha,
    double q_beta,
    double u,
    const JacobiKinematics& kin,
    int alpha,
    int beta)
{
    if (ga.J != gb.J || ga.S != gb.S) {
        return 0.0;
    }
    if (((ga.l_rho + ga.l_lambda) % 2) != ((gb.l_rho + gb.l_lambda) % 2)) {
        return 0.0;
    }
    if (alpha == beta) {
        return (ga.l_rho == gb.l_rho && ga.l_lambda == gb.l_lambda && ga.L == gb.L
                && ga.s12 == gb.s12)
            ? 1.0
            : 0.0;
    }

    const auto sh = shifted_jacobi_momenta(q_alpha, q_beta, u, kin, alpha, beta);
    const auto cs = kin.rotation_cos_sin(alpha, beta);
    const double c = cs[0];
    const double s = cs[1];
    const double nu_a = kin.mu_spectator(alpha);
    const double nu_b = kin.mu_spectator(beta);
    const double mu_a = kin.mu_pair(alpha);
    const double mu_b = kin.mu_pair(beta);
    const double Qa = std::sqrt(nu_a) * q_alpha;
    const double Qb = std::sqrt(nu_b) * q_beta;
    const Vec3d Qavec{0.0, 0.0, Qa};
    const double sinth = std::sqrt(std::max(0.0, 1.0 - u * u));
    const Vec3d Qbvec{Qb * sinth, 0.0, Qb * u};
    Vec3d Pbvec =
        (std::abs(s) < 1e-15)
        ? Vec3d{0, 0, 0}
        : scale3(add3(scale3(Qbvec, c), scale3(Qavec, -1.0)), 1.0 / s);
    const Vec3d Pavec = add3(scale3(Pbvec, c), scale3(Qbvec, s));

    // Physical directions for Y_lm (same as mass-normalized directions).
    const Vec3d pa_hat = (norm3(Pavec) < 1e-15) ? Vec3d{0, 0, 1} : scale3(Pavec, 1.0 / norm3(Pavec));
    const Vec3d qa_hat = (Qa < 1e-15) ? Vec3d{0, 0, 1} : scale3(Qavec, 1.0 / Qa);
    const Vec3d pb_hat = (norm3(Pbvec) < 1e-15) ? Vec3d{0, 0, 1} : scale3(Pbvec, 1.0 / norm3(Pbvec));
    const Vec3d qb_hat = (Qb < 1e-15) ? Vec3d{0, 0, 1} : scale3(Qbvec, 1.0 / Qb);
    (void)mu_a;
    (void)mu_b;
    (void)sh;

    // Spin overlap (exact 3-spin CG).
    const std::array<HalfInteger, 3> spins{
        HalfInteger::from_twice(1), HalfInteger::from_twice(1),
        HalfInteger::from_twice(1)};
    // Infer s3 from channel: s3 is spectator spin (=1/2).
    const double spin = spin_recoupling_overlap(
        spins, alpha, beta, ga.s12, ga.s3, ga.S, gb.s12, gb.s3, gb.S);

    // Orbital surface factor at this kinematics (M_L = 0 sector), average over
    // overall azimuthal rotation about q_α (z) for axisymmetry.
    constexpr int nphi = 24;
    std::complex<double> orb{0.0, 0.0};
    for (int ip = 0; ip < nphi; ++ip) {
        const double phi = 2.0 * std::numbers::pi * ip / nphi;
        const double cp = std::cos(phi);
        const double sp = std::sin(phi);
        auto rot_z = [&](const Vec3d& v) -> Vec3d {
            return {cp * v[0] - sp * v[1], sp * v[0] + cp * v[1], v[2]};
        };
        const Vec3d pa = rot_z(pa_hat);
        const Vec3d qa = rot_z(qa_hat);
        const Vec3d pb = rot_z(pb_hat);
        const Vec3d qb = rot_z(qb_hat);
        const auto Ya = coupled_Y(ga.l_rho, ga.l_lambda, ga.L, 0, pa, qa);
        const auto Yb = coupled_Y(gb.l_rho, gb.l_lambda, gb.L, 0, pb, qb);
        orb += std::conj(Ya) * Yb;
    }
    orb /= static_cast<double>(nphi);

    // Total angular momentum coupling weight √(2L+1) factors × spin.
    const double pref = std::sqrt((2.0 * ga.L + 1.0) * (2.0 * gb.L + 1.0));
    return pref * spin * orb.real();
}

std::vector<HOJacobiState> enumerate_ho_jacobi_shell(
    int N_shell,
    HalfInteger J,
    int parity,
    std::array<HalfInteger, 3> spins)
{
    std::vector<HOJacobiState> out;
    const HalfInteger s1 = spins[0];
    const HalfInteger s2 = spins[1];
    const HalfInteger s3 = spins[2];
    for (int n_rho = 0; 2 * n_rho <= N_shell; ++n_rho) {
        for (int l_rho = 0; 2 * n_rho + l_rho <= N_shell; ++l_rho) {
            for (int n_lam = 0; 2 * n_rho + l_rho + 2 * n_lam <= N_shell; ++n_lam) {
                const int l_lam = N_shell - 2 * n_rho - l_rho - 2 * n_lam;
                if (l_lam < 0) {
                    continue;
                }
                if (((l_rho + l_lam) % 2 == 0 ? +1 : -1) != parity) {
                    continue;
                }
                for (int L = std::abs(l_rho - l_lam); L <= l_rho + l_lam; ++L) {
                    // s12 from pair spins
                    for (int ts12 = std::abs(s1.twice() - s2.twice());
                         ts12 <= s1.twice() + s2.twice(); ts12 += 2) {
                        const auto s12 = HalfInteger::from_twice(ts12);
                        for (int tS = std::abs(s12.twice() - s3.twice());
                             tS <= s12.twice() + s3.twice(); tS += 2) {
                            const auto S = HalfInteger::from_twice(tS);
                            if (!triangle_valid(
                                    HalfInteger::from_int(L), S, J)) {
                                continue;
                            }
                            HOJacobiState st;
                            st.n_rho = n_rho;
                            st.l_rho = l_rho;
                            st.n_lambda = n_lam;
                            st.l_lambda = l_lam;
                            st.L = L;
                            st.s12 = s12;
                            st.s3 = s3;
                            st.S = S;
                            st.J = J;
                            out.push_back(st);
                        }
                    }
                }
            }
        }
    }
    return out;
}

std::vector<double> ho_faddeev_permutation_matrix(
    const std::vector<HOJacobiState>& states,
    const JacobiKinematics& kin,
    int alpha,
    int beta)
{
    // P maps β-coefficients → α-coefficients: ψ_α(ρ_α,λ_α) = Σ_β T(β,α) ψ_β(ρ_β,λ_β)
    // with (c,s) = rotation_cos_sin(alpha, beta), ρ̂_α = c ρ̂_β + s λ̂_β.
    const auto cs = kin.rotation_cos_sin(alpha, beta);
    const double c = cs[0];
    const double s = cs[1];
    const std::size_t n = states.size();
    std::vector<double> P(n * n, 0.0);
    const std::array<HalfInteger, 3> spins{
        HalfInteger::from_twice(1), HalfInteger::from_twice(1),
        HalfInteger::from_twice(1)};

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const auto& a = states[i];
            const auto& b = states[j];
            if (a.J != b.J || a.S != b.S || a.L != b.L) {
                continue;
            }
            const int Na = 2 * a.n_rho + a.l_rho + 2 * a.n_lambda + a.l_lambda;
            const int Nb = 2 * b.n_rho + b.l_rho + 2 * b.n_lambda + b.l_lambda;
            if (Na != Nb) {
                continue;
            }
            // ψ_α = Σ_β T(β,α) ψ_β  ⇒  M_{αβ} = T(unprimed=β, primed=α).
            const double tm = talmi_moshinsky_bracket(
                b.n_rho, b.l_rho, b.n_lambda, b.l_lambda, b.L,
                a.n_rho, a.l_rho, a.n_lambda, a.l_lambda, c, s);
            const double spin = spin_recoupling_overlap(
                spins, alpha, beta, a.s12, a.s3, a.S, b.s12, b.s3, b.S);
            P[i * n + j] = tm * spin;
        }
    }
    return P;
}

}  // namespace mosaiq::wigner
