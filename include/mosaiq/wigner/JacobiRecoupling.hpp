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

    /// Orthogonal rotation (cos φ, sin φ) taking mass-normalized (ρ̂_β, λ̂_β) → (ρ̂_α, λ̂_α).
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

/// Associated Laguerre L_n^{α}(x) (physicists' convention).
[[nodiscard]] double associated_laguerre(int n, double alpha, double x);

/// 3D isotropic HO radial R_{nl}(r; b) > 0 as r→0⁺ (no extra (−1)^n).
[[nodiscard]] double ho_radial_R(int n, int l, double r, double b);

/// Spherical Bessel j_l(x).
[[nodiscard]] double spherical_bessel_j(int l, double x);

/// General-mass Talmi–Moshinsky bracket for orthogonal Jacobi rotation (c,s)=(cos φ, sin φ).
/// Returns 0 unless shell N and parity match.
[[nodiscard]] double talmi_moshinsky_bracket(
    int n_rho, int l_rho, int n_lambda, int l_lambda, int L,
    int np_rho, int lp_rho, int np_lambda, int lp_lambda,
    double cos_phi, double sin_phi);

/// Analytic HO ↔ spherical-Bessel radial overlap I_{nl}(k;b).
[[nodiscard]] double ho_spherical_bessel_overlap(int n, int l, double k, double b);

/// Continuum partial-wave geometric kernel (spin–orbital) at angle cosine u.
[[nodiscard]] double spherical_bessel_pw_kernel(
    const JacobiChannel& gamma_alpha,
    const JacobiChannel& gamma_beta,
    double q_alpha,
    double q_beta,
    double u,
    const JacobiKinematics& kin,
    int alpha,
    int beta);

/// N-shell HO Faddeev cyclic permutation matrix over channels with fixed J,S and
/// total quanta ≤ N_max (equal- or unequal-mass via kinematics).
[[nodiscard]] std::vector<double> ho_faddeev_permutation_matrix(
    const std::vector<JacobiChannel>& channels,
    const JacobiKinematics& kin,
    int alpha,
    int beta,
    int N_max);

}  // namespace mosaiq::wigner
