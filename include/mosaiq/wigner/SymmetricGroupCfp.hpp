#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"
#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/SignedRadical.hpp"

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace mosaiq::wigner {

// ---------------------------------------------------------------------------
// Young diagrams, standard tableaux, Young–Yamanouchi (orthogonal) irreps of S_n
// ---------------------------------------------------------------------------

struct YoungDiagram {
    std::vector<int> rows;  ///< λ1 ≥ λ2 ≥ … > 0, Σ = n, n ≤ 9

    [[nodiscard]] int n() const
    {
        int s = 0;
        for (const int r : rows) {
            s += r;
        }
        return s;
    }
};

struct StandardTableau {
    /// Row-major entries, labels 1..n (1-based).
    std::vector<std::vector<int>> rows;
};

/// Hook-length formula dim[λ] = n! / ∏ hooks.
[[nodiscard]] int irrep_dimension(const YoungDiagram& lambda);

/// All standard Young tableaux of shape λ, in Yamanouchi order: ascending lexicographic
/// order of the row-index sequence (row of 1, row of 2, …, row of n).
[[nodiscard]] std::vector<StandardTableau> enumerate_standard_tableaux(
    const YoungDiagram& lambda);

/// Axial distance d_T(i,i+1) = (c_{i+1} − r_{i+1}) − (c_i − r_i), with 0-based (r,c);
/// labels i, i+1 are 1-based, i ∈ [1, n−1].
[[nodiscard]] int axial_distance(const StandardTableau& T, int i);

/// Exact Young orthogonal form of the adjacent transposition s_i = (i i+1), i ∈ [1, n−1]
/// (1-based labels), in the basis of `enumerate_standard_tableaux(λ)`:
///   ⟨T|s_i|T⟩ = 1/d,   ⟨T'|s_i|T⟩ = √(1 − 1/d²)   (T' = s_i T, if standard).
[[nodiscard]] std::vector<std::vector<SignedRadical>> yamanouchi_adjacent_transposition(
    const YoungDiagram& lambda, int i);

/// Orthogonal representation Γ^[λ](π). `perm` is the 0-BASED IMAGE LIST: perm[k] = π(k)
/// for k ∈ {0..n−1}. Homomorphism convention (π1∘π2)(k) = π1(π2(k)):
///   Γ(π1∘π2) = Γ(π1) Γ(π2),  Γ((k k+1) 0-based) = yamanouchi_adjacent_transposition(λ, k+1).
[[nodiscard]] std::vector<std::vector<double>> yamanouchi_permutation_matrix(
    const YoungDiagram& lambda, const std::vector<int>& perm);

// ---------------------------------------------------------------------------
// Three-quark colour–spin–isospin (CFS) states, dimension 3^3 · 2^3 · 2^3 = 1728
// ---------------------------------------------------------------------------

inline constexpr int kThreeQuarkCfsDim = 1728;

/// Flattened index (colour c ∈ {0,1,2}; spin s, isospin f ∈ {0,1} with 0 ↔ +1/2, 1 ↔ −1/2):
///   idx = ((((c0*3+c1)*3+c2)*2+s0)*2+s1)*2+s2)*2+f0)*2+f1)*2+f2
///       = ((c0*3+c1)*3+c2)*64 + (s0*4+s1*2+s2)*8 + (f0*4+f1*2+f2).
[[nodiscard]] constexpr int cfs_index(
    int c0, int c1, int c2, int s0, int s1, int s2, int f0, int f1, int f2) noexcept
{
    return ((c0 * 3 + c1) * 3 + c2) * 64 + (s0 * 4 + s1 * 2 + s2) * 8
        + (f0 * 4 + f1 * 2 + f2);
}

struct ThreeQuarkCFSState {
    std::vector<double> amp;  ///< size 1728
    HalfInteger J{};
    HalfInteger T{};  ///< isospin
};

/// Nucleon (J=1/2, T=1/2): colour ε_abc/√6 ⊗ [ (χ^ρ ξ^ρ + χ^λ ξ^λ)/√2 ]  (spin-flavour [3]),
/// χ^ρ/ξ^ρ = [(q1q2)_0 q3], χ^λ/ξ^λ = [(q1q2)_1 q3] built from exact CG coefficients.
/// Requires M_J, M_T ∈ {±1/2}. Totally antisymmetric in CFS under any quark exchange.
[[nodiscard]] ThreeQuarkCFSState nucleon_cfs_state(HalfInteger M_J, HalfInteger M_T);

/// Δ (J=3/2, T=3/2): colour ε_abc/√6 ⊗ χ^S_{3/2,M_J} ξ^S_{3/2,M_T}. Requires |M| ∈ {1/2, 3/2}.
[[nodiscard]] ThreeQuarkCFSState delta_cfs_state(HalfInteger M_J, HalfInteger M_T);

/// Quark transposition P_ij (0-based quark indices ∈ {0,1,2}) on a 1728-vector
/// (acts simultaneously on colour, spin, isospin labels).
[[nodiscard]] std::vector<double> apply_quark_permutation_cfs(
    const std::vector<double>& amp, int i, int j);

// ---------------------------------------------------------------------------
// Six-quark NN (0s)^6 cluster states in CFS space (space is totally symmetric)
// ---------------------------------------------------------------------------

struct SixQuarkNNChannel {
    HalfInteger S{};
    HalfInteger I{};
};

/// Sparse six-quark CFS amplitude vector. Key = L * 1728 + R where L (R) is the
/// 1728-index of quarks (0,1,2) (quarks (3,4,5)). Quark labels 0..5 correspond to
/// the "physical" quarks 1..6.
using SixQuarkSparseState = std::unordered_map<std::uint32_t, double>;

/// |NN(S,I)⟩ = Σ ⟨½M1 ½M2|S M_S⟩⟨½T1 ½T2|I M_I⟩ |N_{M1T1}⟩_{123} ⊗ |N_{M2T2}⟩_{456},
/// with M_S = S, M_I = I. S, I ∈ {0,1}. Normalised; antisymmetric inside each cluster.
[[nodiscard]] SixQuarkSparseState build_nn_state(HalfInteger S, HalfInteger I);

/// Apply a permutation of the six quarks (0-based image list, new position of quark k is
/// perm[k]) simultaneously to colour, spin and isospin labels.
[[nodiscard]] SixQuarkSparseState apply_six_quark_permutation_cfs(
    const SixQuarkSparseState& psi, const std::vector<int>& perm);

/// Dot product ⟨a|b⟩.
[[nodiscard]] double six_quark_dot(const SixQuarkSparseState& a, const SixQuarkSparseState& b);

/// Inter-cluster antisymmetrizer on H-antisymmetric (H = S3×S3) states, using the 20
/// left-coset representatives of S6/(S3×S3):
///   A = (1/20) Σ_cosets sgn(g) g
///     = (1/20)(1 − Σ_9 P_ij + Σ_9 P_ij P_kl − P14 P25 P36).
/// Acting on a state that is already antisymmetric inside (123) and (456) this equals the
/// full six-quark antisymmetrizer (1/720) Σ_π sgn(π) π.
[[nodiscard]] SixQuarkSparseState apply_inter_cluster_antisymmetrizer(
    const SixQuarkSparseState& psi);

/// ⟨NN(S,I)|P_36^CFS|NN(S,I)⟩ computed by explicit contraction (colour × spin × isospin).
[[nodiscard]] double six_quark_P36_cfs_expectation(HalfInteger S, HalfInteger I);

/// ⟨NN(S,I)|A|NN(S,I)⟩ = (1/20)(1 − 9⟨P36⟩ + 9⟨P25 P36⟩ − ⟨P14 P25 P36⟩): CFS norm kernel.
[[nodiscard]] double six_quark_antisymmetrizer_norm(HalfInteger S, HalfInteger I);

/// Idempotency defect on the NN(S,I) state ψ with Φ = Aψ:
///   max( ‖A Φ − Φ‖, max_{k} ‖(1 + P_{k,k+1}) Φ‖, cluster-antisymmetry defect of ψ ),
/// where A is the coset-form antisymmetrizer (should be ~0).
[[nodiscard]] double six_quark_inter_antisymmetrizer_idempotency_error(
    HalfInteger S, HalfInteger I);

/// P_36^CFS on the outer product |left⟩_{123} ⊗ |right⟩_{456}: swaps quark 2 of `left` with
/// quark 2 of `right` (colour, spin, isospin). Returns the DENSE result of size 1728²,
/// index = L*1728 + R.
[[nodiscard]] std::vector<double> apply_P36_cfs_two_baryon(
    const std::vector<double>& left1728, const std::vector<double>& right1728);

}  // namespace mosaiq::wigner
