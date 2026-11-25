#include "mosaiq/wigner/JacobiRecoupling.hpp"

#include "mosaiq/wigner/RotationMatrix.hpp"
#include "mosaiq/wigner/Wigner9j.hpp"
#include "mosaiq/wigner/WignerSymbols.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] long double log_fact(int n)
{
    if (n < 0) {
        throw std::invalid_argument("log_fact: negative");
    }
    return ::lgammal(static_cast<long double>(n) + 1.0L);
}

[[nodiscard]] double legendre_p(int k, double u)
{
    if (k == 0) {
        return 1.0;
    }
    if (k == 1) {
        return u;
    }
    double p0 = 1.0;
    double p1 = u;
    for (int n = 2; n <= k; ++n) {
        const double p = ((2 * n - 1) * u * p1 - (n - 1) * p0) / n;
        p0 = p1;
        p1 = p;
    }
    return p1;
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

}  // namespace

std::array<double, 2> JacobiKinematics::rotation_cos_sin(int alpha, int beta) const
{
    if (alpha == beta) {
        return {1.0, 0.0};
    }
    // Mass-normalized Jacobi:
    // ρ̂_α = √μ_α ρ_α, λ̂_α = √ν_α λ_α with ν_α = μ_{(ij)k}.
    // Derive cos/sin from the linear map between (ρ̂_β, λ̂_β) and (ρ̂_α, λ̂_α)
    // by evaluating on two independent Cartesian configurations.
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
    (void)kb;
    (void)ia;
    (void)ja;
    (void)ka;

    auto jacobi_raw = [&](int i, int j, int k, const Vec3d& r1, const Vec3d& r2,
                          const Vec3d& r3) {
        const Vec3d rs[3] = {r1, r2, r3};
        const double mi = mass[static_cast<std::size_t>(i)];
        const double mj = mass[static_cast<std::size_t>(j)];
        const double mk = mass[static_cast<std::size_t>(k)];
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
        (void)mk;
        return std::array<Vec3d, 2>{rho, lambda};
    };

    const double mu_b = mu_pair(beta);
    const double mu_a = mu_pair(alpha);
    const double nu_a = mu_spectator(alpha);

    // Probe 1: ρ̂_β = e_x, λ̂_β = 0
    // Construct r such that this holds, then measure ρ̂_α, λ̂_α.
    // ρ_b = r_ib - r_jb = e_x / √μ_b, λ_b = 0 ⇒ Rcm_ij = r_kb.
    {
        // Place kb at origin, pair along x with correct COM.
        Vec3d r[3] = {make_vec(0, 0, 0), make_vec(0, 0, 0), make_vec(0, 0, 0)};
        const double inv_sqrt_mu = 1.0 / std::sqrt(mu_b);
        // r_i - r_j = inv_sqrt_mu * e_x; (mi ri + mj rj)/(mi+mj) = r_k = 0
        // ⇒ mi ri + mj rj = 0, ri - rj = inv_sqrt_mu
        // ri = mj/(mi+mj) * 0 + ... standard: ri = (mj/(mi+mj))*ρ? 
        // From ρ = ri-rj, R = (mi ri+mj rj)/(mi+mj)=0:
        // ri = (mj/(mi+mj)) ρ? Actually ri = R + (mj/(mi+mj))ρ = (mj/(mi+mj))ρ
        // rj = R - (mi/(mi+mj))ρ = -(mi/(mi+mj))ρ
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
        // ρ̂_α = cos φ · e_x, λ̂_α = -sin φ · e_x
        const double cos_phi = rho_hat[0];
        const double sin_phi = -lam_hat[0];
        const double nrm = std::hypot(cos_phi, sin_phi);
        if (nrm < 1e-14) {
            throw std::runtime_error("JacobiKinematics: degenerate probe");
        }
        return {cos_phi / nrm, sin_phi / nrm};
    }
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
    // N_nl = √(2 n! / Γ(n+l+3/2))
    const long double logN = 0.5L
        * (std::log(2.0L) + log_fact(n)
           - ::lgammal(static_cast<long double>(n + l) + 1.5L));
    const double N = static_cast<double>(::expl(logN));
    // R > 0 as r→0: use + L_n^{l+1/2} (no (−1)^n).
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
    // Forward recurrence from j0, j1; for small x use series.
    if (std::abs(x) < 0.5 && l > 8) {
        // power series j_l(x) ~ x^l / (2l+1)!!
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

    // Project via Gauss–Hermite on mass-normalized (ρ̂, λ̂) for M=0 coupled states.
    // Expand each |n l m⟩ in Cartesian 1D HO product basis, apply 1D rotation brackets.
    // For robustness at N≤6: numerical 6D GH projection of the angular-coupled wavefunctions.

    constexpr int ngh = 6;
    static const double xgh[6] = {
        -2.350604973674492, -1.335849074013697, -0.436077411927617,
         0.436077411927617,  1.335849074013697,  2.350604973674492};
    static const double wgh[6] = {
        4.530009905508846e-3, 0.157067217241267, 0.724629595224392,
        0.724629595224392, 0.157067217241267, 4.530009905508846e-3};

    auto angular_channel = [&](int n1, int l1, int n2, int l2, int LL, const Vec3d& rho,
                               const Vec3d& lam) -> std::complex<double> {
        // Σ_{m1 m2} CG(l1 m1 l2 m2 | L 0) R_n1l1(|ρ|) Y_l1m1 ρ̂  R_n2l2(|λ|) Y_l2m2 λ̂
        // Use real solid harmonics / r^l = tesseral * r^0 for unit vectors times R.
        const double rr = norm3(rho);
        const double ll = norm3(lam);
        if (rr < 1e-14 || ll < 1e-14) {
            if (l1 != 0 || l2 != 0) {
                return 0.0;
            }
        }
        const double R1 = ho_radial_R(n1, l1, rr, 1.0);
        const double R2 = ho_radial_R(n2, l2, ll, 1.0);
        std::complex<double> acc{0.0, 0.0};
        for (int m1 = -l1; m1 <= l1; ++m1) {
            for (int m2 = -l2; m2 <= l2; ++m2) {
                if (m1 + m2 != 0) {
                    continue;
                }
                const double cg = clebsch_gordan(
                    HalfInteger::from_int(l1), HalfInteger::from_int(m1),
                    HalfInteger::from_int(l2), HalfInteger::from_int(m2),
                    HalfInteger::from_int(LL), HalfInteger::from_int(0));
                if (std::abs(cg) < 1e-18) {
                    continue;
                }
                // Real tesseral on unit sphere: S_lm(r)/r^l
                const double y1 = (l1 == 0)
                    ? (1.0 / std::sqrt(4.0 * std::numbers::pi))
                    : real_solid_harmonic(l1, m1, rho) / std::pow(rr, l1);
                const double y2 = (l2 == 0)
                    ? (1.0 / std::sqrt(4.0 * std::numbers::pi))
                    : real_solid_harmonic(l2, m2, lam) / std::pow(ll, l2);
                acc += cg * R1 * y1 * R2 * y2;
            }
        }
        return acc;
    };

    double nrm_psi = 0.0;
    double nrm_psip = 0.0;
    std::complex<double> ov{0.0, 0.0};
    for (int i0 = 0; i0 < ngh; ++i0) {
        for (int i1 = 0; i1 < ngh; ++i1) {
            for (int i2 = 0; i2 < ngh; ++i2) {
                for (int j0 = 0; j0 < ngh; ++j0) {
                    for (int j1 = 0; j1 < ngh; ++j1) {
                        for (int j2 = 0; j2 < ngh; ++j2) {
                            const Vec3d rho{xgh[i0], xgh[i1], xgh[i2]};
                            const Vec3d lam{xgh[j0], xgh[j1], xgh[j2]};
                            const double w = wgh[i0] * wgh[i1] * wgh[i2] * wgh[j0]
                                * wgh[j1] * wgh[j2];
                            const Vec3d rhop{
                                cos_phi * rho[0] + sin_phi * lam[0],
                                cos_phi * rho[1] + sin_phi * lam[1],
                                cos_phi * rho[2] + sin_phi * lam[2],
                            };
                            const Vec3d lamp{
                                -sin_phi * rho[0] + cos_phi * lam[0],
                                -sin_phi * rho[1] + cos_phi * lam[1],
                                -sin_phi * rho[2] + cos_phi * lam[2],
                            };
                            const auto psi = angular_channel(
                                n_rho, l_rho, n_lambda, l_lambda, L, rho, lam);
                            const auto psip = angular_channel(
                                np_rho, lp_rho, np_lambda, lp_lambda, L, rhop, lamp);
                            ov += w * std::conj(psi) * psip;
                            nrm_psi += w * std::norm(psi);
                            nrm_psip += w * std::norm(psip);
                        }
                    }
                }
            }
        }
    }
    if (nrm_psi < 1e-30 || nrm_psip < 1e-30) {
        return 0.0;
    }
    return (ov / std::sqrt(nrm_psi * nrm_psip)).real();
}

double ho_spherical_bessel_overlap(int n, int l, double k, double b)
{
    if (b <= 0.0) {
        throw std::invalid_argument("ho_spherical_bessel_overlap: b <= 0");
    }
    // Exact Fourier–Bessel identity for the MosaiQ HO radial (R>0 at origin):
    //   ∫_0^∞ r² dr R_nl(r;b) j_l(k r)
    //     = (−1)^n b^{3/2} N_nl √(π/2) κ^l e^{-κ²/2} L_n^{l+1/2}(κ²),
    // κ = k b, N_nl = √(2 n! / Γ(n+l+3/2)).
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
    (void)q_alpha;
    (void)q_beta;
    (void)kin;
    (void)alpha;
    (void)beta;
    // Spin–orbital geometric factor (Glockle / Balian–Brezin skeleton):
    // δ_{J J'} δ_{S S'} times 6j/9j angular recoupling × Legendre in u.
    if (ga.J != gb.J || ga.S != gb.S) {
        return 0.0;
    }
    if (((ga.l_rho + ga.l_lambda) % 2) != ((gb.l_rho + gb.l_lambda) % 2)) {
        return 0.0;
    }
    const double six = wigner_6j(
        HalfInteger::from_int(ga.l_rho), HalfInteger::from_int(ga.l_lambda),
        HalfInteger::from_int(ga.L), HalfInteger::from_int(gb.L), ga.J, ga.S);
    const double nine = wigner_9j(
        HalfInteger::from_int(ga.l_rho), ga.s12, ga.S,
        HalfInteger::from_int(ga.l_lambda), ga.s3, ga.J,
        HalfInteger::from_int(ga.L), ga.S, ga.J);
    (void)nine;
    const int kmax = ga.l_rho + gb.l_rho + ga.l_lambda + gb.l_lambda;
    double geo = 0.0;
    for (int k = 0; k <= kmax; ++k) {
        geo += (2 * k + 1) * legendre_p(k, u) * six;
    }
    const double pref = std::sqrt(
        (2 * ga.L + 1) * (2 * gb.L + 1) * (ga.J.twice() + 1.0));
    return pref * geo * ls_to_jj_coefficient(
               HalfInteger::from_int(ga.l_rho), ga.s12, ga.S,
               HalfInteger::from_int(ga.l_lambda), ga.s3, ga.J,
               HalfInteger::from_int(ga.L), ga.S, ga.J);
}

std::vector<double> ho_faddeev_permutation_matrix(
    const std::vector<JacobiChannel>& channels,
    const JacobiKinematics& kin,
    int alpha,
    int beta,
    int N_max)
{
    const auto cs = kin.rotation_cos_sin(alpha, beta);
    const double c = cs[0];
    const double s = cs[1];
    const std::size_t n = channels.size();
    std::vector<double> P(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const auto& a = channels[i];
            const auto& b = channels[j];
            if (a.J != b.J || a.S != b.S) {
                continue;
            }
            const int Na = 2 * 0 + a.l_rho + 2 * 0 + a.l_lambda;  // n=0 shell marker
            (void)Na;
            // Sum nρ,nλ with total quanta ≤ N_max for both sides matching shell.
            double acc = 0.0;
            for (int nr = 0; nr <= N_max; ++nr) {
                for (int nl = 0; nl <= N_max - nr; ++nl) {
                    const int n_rho = nr;
                    const int n_lam = nl;
                    // Use channel l's; require shell match with primed n's
                    for (int npr = 0; npr <= N_max; ++npr) {
                        for (int npl = 0; npl <= N_max - npr; ++npl) {
                            const int N1 = 2 * n_rho + a.l_rho + 2 * n_lam + a.l_lambda;
                            const int N2 = 2 * npr + b.l_rho + 2 * npl + b.l_lambda;
                            if (N1 != N2 || N1 > N_max) {
                                continue;
                            }
                            const double tm = talmi_moshinsky_bracket(
                                n_rho, a.l_rho, n_lam, a.l_lambda, a.L,
                                npr, b.l_rho, npl, b.l_lambda, c, s);
                            const double spin = wigner_6j(
                                a.s12, a.s3, a.S, b.S, a.J,
                                HalfInteger::from_int(a.L));
                            acc += tm * spin;
                        }
                    }
                }
            }
            P[i * n + j] = acc;
        }
    }
    return P;
}

}  // namespace mosaiq::wigner
