#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"
#include "mosaiq/wigner/HelicityCubicIrreps.hpp"
#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/SignedRadical.hpp"
#include "mosaiq/wigner/Su3Algebra.hpp"
#include "mosaiq/wigner/SymmetricGroupCfp.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

enum class ElectroweakFermion {
    Up,
    Down,
    Charm,
    Strange,
    Top,
    Bottom,
    NeutrinoE,
    Electron
};

enum class Chirality { Left, Right };

struct ChiralWeakMultiplet {
    HalfInteger t_weak{};
    HalfInteger t3_weak{};
    Rational hypercharge_Y{};
    Rational electric_charge_Q{};
};

[[nodiscard]] ChiralWeakMultiplet chiral_weak_quantum_numbers(
    ElectroweakFermion f, Chirality chi);

/// g_V^f = T_{3L}^f − 2 Q_f sin²θ_W  (T_{3L} from the left-handed multiplet of f).
[[nodiscard]] Rational neutral_current_gV_rational(
    ElectroweakFermion f, Rational sin2_theta_W);

[[nodiscard]] double neutral_current_gV(
    ElectroweakFermion f, double sin2_theta_W);

/// g_A^f = T_{3L}^f.
[[nodiscard]] Rational neutral_current_gA_rational(ElectroweakFermion f);

struct CkmAngles {
    double theta12{0.0};
    double theta23{0.0};
    double theta13{0.0};
    double delta_cp{0.0};
};

using Mat3c = std::array<std::array<std::complex<double>, 3>, 3>;

/// PDG parameterization V = R_{23}(θ_{23}) U_{13}(θ_{13},δ) R_{12}(θ_{12}).
[[nodiscard]] Mat3c build_ckm_matrix(const CkmAngles& angles);

/// Jarlskog J = Im(V_{us} V_{cb} V_{ub}^* V_{cs}^*) = Im(V_{01} V_{12} conj(V_{02}) conj(V_{11})).
[[nodiscard]] double jarlskog_invariant(const Mat3c& V);

/// Closed formula c12 s12 c23 s23 c13² s13 sin δ_CP.
[[nodiscard]] double jarlskog_from_angles(const CkmAngles& angles);

// ---------------------------------------------------------------------------
// 3-quark Fermi & Gamow–Teller (CFS 1728)
// ---------------------------------------------------------------------------

/// Σ_a τ_a⁺ : flip d→u (flavor bit 1→0) with amplitude +1 on each quark.
[[nodiscard]] ThreeQuarkCFSState apply_three_quark_fermi_plus(
    const ThreeQuarkCFSState& st);

/// Σ_a σ_{a,z} τ_a⁺ : d→u with +1 (↑) / −1 (↓).
[[nodiscard]] ThreeQuarkCFSState apply_three_quark_gamow_teller_z_plus(
    const ThreeQuarkCFSState& st);

[[nodiscard]] double baryon_fermi_matrix_element(
    const ThreeQuarkCFSState& lhs, const ThreeQuarkCFSState& rhs);

[[nodiscard]] double baryon_gamow_teller_z_matrix_element(
    const ThreeQuarkCFSState& lhs, const ThreeQuarkCFSState& rhs);

// ---------------------------------------------------------------------------
// 6-quark solar pp → d Gamow–Teller
// ---------------------------------------------------------------------------

/// Ĝ_{+-} = Σ_{a=0}^5 σ_{a,+} τ_a⁻  (s:1→0, f:0→1).
[[nodiscard]] SixQuarkSparseState apply_six_quark_gt_spin_raise_iso_lower(
    const SixQuarkSparseState& psi);

struct SixQuarkWeakTransitionSummary {
    double direct_gt{0.0};
    double p36_exchange_gt{0.0};
    double antisymmetrized_gt{0.0};
    double normalized_rgm_gt{0.0};
};

[[nodiscard]] SixQuarkWeakTransitionSummary evaluate_pp_to_deuteron_gamow_teller();

// ---------------------------------------------------------------------------
// Chiral V−A helicity, Oh^D PV selection, color-Fierz
// ---------------------------------------------------------------------------

/// Ultra-relativistic / finite-β weight (1 − 2 λ β) for helicity λ = ±1/2.
[[nodiscard]] double v_minus_a_helicity_weight(HalfInteger lambda, double beta);

/// Max |⟨Γ'|O_PV|Γ⟩| leakage off the parity-partner pairs G1±, G2±, H±.
/// Returns the defect (0 ⇒ selection rule holds).
[[nodiscard]] double verify_cubic_pv_selection_rule(HalfInteger J);

/// Π_{3̄,36}^{color} = ½(I_5 − P_{36}^{color}) on the 5D hidden-color basis.
struct ColorAntisymmetricPairProjector {
    std::vector<std::vector<SignedRadical>> Pi_radical;  // 5×5
    std::vector<std::vector<double>> Pi_double;          // 5×5
    Rational trace{};
    Rational nn_expectation{};  // Π_{00}
};

[[nodiscard]] ColorAntisymmetricPairProjector
six_quark_color_antisymmetric_pair_projector();

}  // namespace mosaiq::wigner
