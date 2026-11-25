#pragma once

#include "mosaiq/wigner/BrillouinZone.hpp"
#include "mosaiq/wigner/HalfInteger.hpp"
#include "mosaiq/wigner/RotationMatrix.hpp"
#include "mosaiq/wigner/SpaceGroup.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

/// Double-valued irreps of the octahedral double group O_h^D (order 96).
/// Dimensions: G1± = G2± = 2, H± = 4.
enum class CubicDoubleIrrep { G1_plus, G1_minus, G2_plus, G2_minus, H_plus, H_minus };

/// Dimension d_Γ of the irrep (2 for G1/G2, 4 for H).
[[nodiscard]] constexpr int cubic_double_irrep_dim(CubicDoubleIrrep irrep) noexcept
{
    return (irrep == CubicDoubleIrrep::H_plus || irrep == CubicDoubleIrrep::H_minus) ? 4 : 2;
}

/// Spinor double-group representation D^{(j,η)}(g̃) for half-odd-integer j.
///
/// R_cart = s · R_prop with s = det R_cart = ±1 and R_prop ∈ SO(3):
///   D = D^j(R_prop)          (Phase-1 `complex_wigner_D`, fixed SU(2) lift)
///   D *= -1                  if sheet_minus  (the -E partner)
///   D *= intrinsic_parity    if s = -1.
/// Row-major (2j+1)×(2j+1), m ordered −j … +j.
/// Throws std::invalid_argument for integer j, non-orthogonal R, or η ∉ {±1}.
[[nodiscard]] std::vector<std::complex<double>> spinor_double_group_D(
    HalfInteger j, const Mat3d& R_cart, int intrinsic_parity, bool sheet_minus = false);

/// (2J+1)×(2J+1) Hermitian projector for irrep Γ acting in |J M⟩ space,
///   P = (d_Γ / 96) Σ_{g̃} χ*_Γ(g̃) D^{(J,η)}(g̃).
/// Row-major, M ordered −J … +J.
[[nodiscard]] std::vector<std::complex<double>> cubic_double_group_projector(
    CubicDoubleIrrep irrep, HalfInteger J, int intrinsic_parity);

/// Character χ_Γ(g̃) for one double-group element (R_cart, sheet).
/// R_cart must be an O_h matrix (any orthogonal matrix is accepted formally).
[[nodiscard]] std::complex<double> cubic_double_group_character(
    CubicDoubleIrrep irrep, const Mat3d& R_cart, bool sheet_minus);

/// The 48 O_h orthogonal matrices (signed permutation matrices),
/// proper rotations first, deterministic order.
[[nodiscard]] std::vector<Mat3d> enumerate_oh_rotations();

/// Little group of the centre-of-mass momentum (thin wrapper over Phase-1 `little_group`).
struct QuarkyonicLittleGroup {
    std::vector<LittleGroupElement> elements;  // from BrillouinZone.hpp
};

[[nodiscard]] QuarkyonicLittleGroup quarkyonic_com_little_group(
    const SpaceGroup& sg,
    const std::array<double, 3>& P_frac,
    const MonkhorstPackMesh& mesh,
    bool include_time_reversal = false);

/// 3-quark Jacob–Wick helicity state label.
struct HelicityThreeQuarkState {
    HalfInteger J{};
    HalfInteger M{};
    int intrinsic_parity{+1};
    std::array<HalfInteger, 3> lambdas{};  // each ±1/2

    /// Amplitudes in the 8-dim helicity basis (see jacob_wick_helicity_amplitudes).
    [[nodiscard]] std::vector<std::complex<double>> amplitudes() const;
};

/// Index of (λ1,λ2,λ3) in the lexicographic helicity basis with +1/2 → 0, −1/2 → 1
/// (index = 4 b1 + 2 b2 + b3). Throws if any λ ≠ ±1/2.
[[nodiscard]] std::size_t helicity_basis_index(
    HalfInteger l1, HalfInteger l2, HalfInteger l3);

/// Parity phase relating |J M; λ⟩ → |J M; −λ⟩:
///   P |J M; λ1λ2λ3⟩ = η (−1)^{J − 3/2} |J M; −λ1,−λ2,−λ3⟩,
/// η = total intrinsic parity of the three quarks. Returns ±1.
[[nodiscard]] int helicity_parity_phase(HalfInteger J, int intrinsic_parity);

/// Parity-definite Jacob–Wick helicity amplitude vector (8 components, unit norm):
///   |J M; η; λ⟩_P = [ |J M; λ⟩ + η(−1)^{J−3/2} |J M; −λ⟩ ] / √2,
/// which is the eigenvector of the helicity-basis parity operator with eigenvalue +1
/// (physical parity η_phys = η given in `intrinsic_parity`). M is validated
/// (|M| ≤ J, J−M integer) and labels the state; the helicity-basis coefficients are
/// M-independent because rotations act only on the (J,M) angular factor.
/// Throws for integer J, invalid M, λ ≠ ±1/2, or η ∉ {±1}.
[[nodiscard]] std::vector<std::complex<double>> jacob_wick_helicity_amplitudes(
    HalfInteger J, HalfInteger M,
    HalfInteger l1, HalfInteger l2, HalfInteger l3,  // helicities ±1/2
    int intrinsic_parity);

/// Build a HelicityThreeQuarkState (validated).
[[nodiscard]] HelicityThreeQuarkState make_helicity_three_quark_state(
    HalfInteger J, HalfInteger M,
    HalfInteger l1, HalfInteger l2, HalfInteger l3,
    int intrinsic_parity);

}  // namespace mosaiq::wigner
