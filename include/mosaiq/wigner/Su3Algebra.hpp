#pragma once

#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/SignedRadical.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

struct Su3Irrep {
    int lambda{0};
    int mu{0};

    [[nodiscard]] constexpr int dim() const noexcept
    {
        return (lambda + 1) * (mu + 1) * (lambda + mu + 2) / 2;
    }

    [[nodiscard]] constexpr Rational casimir_c2() const
    {
        // C2 = (λ² + λμ + μ² + 3λ + 3μ) / 3
        const int num = lambda * lambda + lambda * mu + mu * mu + 3 * lambda + 3 * mu;
        return Rational{num, 3};
    }
};

/// Dimension of the color-singlet subspace of 3^{⊗ n_q} (0 if n_q ∉ 3ℤ).
[[nodiscard]] int color_singlet_dim(int n_quarks);

/// Gell-Mann λ^a (a = 1..8) as 3×3 complex matrices (row-major).
[[nodiscard]] std::array<std::array<std::complex<double>, 9>, 8> gell_mann_matrices();

/// Fundamental generators T^a = λ^a / 2.
[[nodiscard]] std::array<std::array<std::complex<double>, 9>, 8> su3_generators_T();

/// Exact 6-quark color-singlet basis in the 729-dim computational RGB tensor product.
struct SixQuarkColorBasis {
    static constexpr std::size_t n_quarks = 6;
    static constexpr std::size_t dim_comp = 729;  // 3^6
    static constexpr std::size_t n_singlets = 5;

    /// Five orthonormal SignedRadical vectors (each length 729).
    std::vector<std::vector<SignedRadical>> states;

    /// 5×5 inter-cluster quark-exchange color matrix ⟨α|P_36|β⟩ as SignedRadical.
    std::vector<std::vector<SignedRadical>> P36;

    /// Floating view of P36.
    [[nodiscard]] std::vector<double> P36_double() const;
};

[[nodiscard]] SixQuarkColorBasis build_six_quark_color_basis();

/// 3-quark color singlet |S⟩ = (1/√6) ε_abc |abc⟩ in 27-dim space.
[[nodiscard]] std::vector<SignedRadical> three_quark_color_singlet();

/// ⟨S| Σ_a T_i^a · T_j^a |S⟩ for i≠j on the 3q singlet (target −2/3).
[[nodiscard]] double three_quark_color_factor(int i, int j);

}  // namespace mosaiq::wigner
