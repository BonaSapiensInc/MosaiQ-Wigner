#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

/// Cyclic spectator partition α: 0=(12)3, 1=(23)1, 2=(31)2.
struct JacobiKinematics {
    std::array<double, 3> mass{1.0, 1.0, 1.0};

    [[nodiscard]] double total_mass() const noexcept
    {
        return mass[0] + mass[1] + mass[2];
    }

    /// Pair (i,j) and spectator k for partition α.
    [[nodiscard]] static constexpr std::array<int, 3> pair_spectator(int alpha) noexcept
    {
        switch (alpha) {
        case 0:
            return {0, 1, 2};
        case 1:
            return {1, 2, 0};
        default:
            return {2, 0, 1};
        }
    }

    [[nodiscard]] double mu_pair(int alpha) const noexcept
    {
        const auto [i, j, k] = pair_spectator(alpha);
        (void)k;
        return mass[static_cast<std::size_t>(i)] * mass[static_cast<std::size_t>(j)]
            / (mass[static_cast<std::size_t>(i)] + mass[static_cast<std::size_t>(j)]);
    }

    [[nodiscard]] double mu_spectator(int alpha) const noexcept
    {
        const auto [i, j, k] = pair_spectator(alpha);
        const double mij = mass[static_cast<std::size_t>(i)] + mass[static_cast<std::size_t>(j)];
        return mij * mass[static_cast<std::size_t>(k)] / total_mass();
    }

    /// Orthogonal rotation (cos φ, sin φ) taking mass-normalized (ρ̂_β, λ̂_β) → (ρ̂_α, λ̂_α):
    ///   ρ̂_α = c ρ̂_β + s λ̂_β,  λ̂_α = −s ρ̂_β + c λ̂_β.
    [[nodiscard]] std::array<double, 2> rotation_cos_sin(int alpha, int beta) const;
};

struct JacobiChannel {
    int l_rho{0};
    int l_lambda{0};
    int L{0};
    HalfInteger s12{};
    HalfInteger s3{};
    HalfInteger S{};
    HalfInteger J{};
};

/// HO Jacobi channel including radial shell indices.
struct HOJacobiState {
    int n_rho{0};
    int l_rho{0};
    int n_lambda{0};
    int l_lambda{0};
    int L{0};
    HalfInteger s12{};
    HalfInteger s3{};
    HalfInteger S{};
    HalfInteger J{};
};

/// Shifted relative momenta at fixed (q_α, q_β, u) for continuum PW kernel.
struct ShiftedJacobiMomenta {
    double p_alpha{0.0};
    double p_beta{0.0};
    double cos_p_alpha_q_alpha{0.0};
    double cos_p_beta_q_alpha{0.0};
};

/// Associated Laguerre L_n^{α}(x) (physicists' convention).
[[nodiscard]] double associated_laguerre(int n, double alpha, double x);

/// 3D isotropic HO radial R_{nl}(r; b) > 0 as r→0⁺ (no extra (−1)^n).
[[nodiscard]] double ho_radial_R(int n, int l, double r, double b);

/// Spherical Bessel j_l(x).
[[nodiscard]] double spherical_bessel_j(int l, double x);

/// 1D HO rotation bracket T_{1D}(n_x,N_x; n'_x,N'_x; c,s).
[[nodiscard]] double talmi_1d_bracket(
    int nx, int Nx, int nxp, int Nxp, double c, double s);

/// General-mass Talmi–Moshinsky bracket (algebraic Cartesian assembly, CS Y_lm).
/// Returns 0 unless shell N and parity match. Independent of M; uses M=0 assembly.
[[nodiscard]] double talmi_moshinsky_bracket(
    int n_rho, int l_rho, int n_lambda, int l_lambda, int L,
    int np_rho, int lp_rho, int np_lambda, int lp_lambda,
    double cos_phi, double sin_phi);

/// Analytic HO ↔ spherical-Bessel radial overlap I_{nl}(k;b).
[[nodiscard]] double ho_spherical_bessel_overlap(int n, int l, double k, double b);

/// Exact shifted Jacobi momenta from mass kinematics at angle cosine u.
[[nodiscard]] ShiftedJacobiMomenta shifted_jacobi_momenta(
    double q_alpha,
    double q_beta,
    double u,
    const JacobiKinematics& kin,
    int alpha,
    int beta);

/// Continuum partial-wave geometric kernel (Glockle spin–orbital surface factor).
[[nodiscard]] double spherical_bessel_pw_kernel(
    const JacobiChannel& gamma_alpha,
    const JacobiChannel& gamma_beta,
    double q_alpha,
    double q_beta,
    double u,
    const JacobiKinematics& kin,
    int alpha,
    int beta);

/// Enumerate HO Jacobi states in shell N_shell with fixed J and spatial parity (±1).
[[nodiscard]] std::vector<HOJacobiState> enumerate_ho_jacobi_shell(
    int N_shell,
    HalfInteger J,
    int parity,
    std::array<HalfInteger, 3> spins);

/// HO Faddeev permutation matrix over HOJacobiState channels:
/// P_{α←β} with spatial Talmi–Moshinsky × exact 3-spin CG recoupling.
[[nodiscard]] std::vector<double> ho_faddeev_permutation_matrix(
    const std::vector<HOJacobiState>& states,
    const JacobiKinematics& kin,
    int alpha,
    int beta);

}  // namespace mosaiq::wigner
