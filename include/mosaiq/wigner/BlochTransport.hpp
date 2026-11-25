#pragma once

#include "mosaiq/wigner/BrillouinZone.hpp"
#include "mosaiq/wigner/SpaceGroup.hpp"

#include <complex>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

struct OrbitalShellSpec {
    std::size_t atom_index{0};
    int shell_id{0};
    int l{0};
    int m{0};
};

using AoBasisSymmetrySpec = std::vector<OrbitalShellSpec>;
using ComplexMatrix = std::vector<std::complex<double>>;  // row-major n×n

/// Pure spatial unitary U_spatial(g, k) with phase using +S^{-T} k only.
[[nodiscard]] ComplexMatrix build_spatial_bloch_ao_unitary(
    const SpaceGroup& sg,
    std::size_t op_idx,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec);

/// Compatibility wrapper: always returns U_spatial (sign = +1).
/// Time-reversal is applied only in the transport helpers via eff_tr.
[[nodiscard]] ComplexMatrix build_bloch_ao_unitary(
    const SpaceGroup& sg,
    std::size_t op_idx,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec,
    bool use_time_reversal = false);

[[nodiscard]] ComplexMatrix transport_one_body_hermitian(
    const ComplexMatrix& M_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec);

/// Under effective time-reversal: U_c Σ^T U_c† with U_c = conj(U).
[[nodiscard]] ComplexMatrix transport_retarded_matrix(
    const ComplexMatrix& Sigma_R_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec);

[[nodiscard]] ComplexMatrix transport_mo_coefficients(
    const ComplexMatrix& C_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec);

[[nodiscard]] ComplexMatrix symmetrize_hermitian_little_group(
    const ComplexMatrix& M_k,
    const SpaceGroup& sg,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec,
    bool include_time_reversal = true);

/// Particle–hole pair index I = μ N_AO + ν; transports N²×N² supermatrix.
[[nodiscard]] ComplexMatrix transport_two_body_supermatrix(
    const ComplexMatrix& W_q0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& q0_frac,
    const AoBasisSymmetrySpec& ao_spec);

[[nodiscard]] std::size_t matrix_dim(const ComplexMatrix& M);

}  // namespace mosaiq::wigner
