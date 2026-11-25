#include "mosaiq/wigner/BlochTransport.hpp"

#include "mosaiq/wigner/RotationMatrix.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] bool effective_time_reversal(
    const SpaceGroup& sg, std::size_t op_idx, bool use_time_reversal)
{
    // Combine Shubnikov magnetic flag with extra TR from BZ reconstruction.
    const bool op_tr = (sg.operations[op_idx].theta == -1);
    return op_tr != use_time_reversal;
}

[[nodiscard]] std::array<double, 3> transform_k(
    const Mat3i& S_inv, int sign, const std::array<double, 3>& k)
{
    const Mat3i SmT = mat3i_transpose(S_inv);
    std::array<double, 3> kp{};
    for (int r = 0; r < 3; ++r) {
        kp[r] = static_cast<double>(sign)
            * (static_cast<double>(SmT[r][0]) * k[0]
               + static_cast<double>(SmT[r][1]) * k[1]
               + static_cast<double>(SmT[r][2]) * k[2]);
    }
    return kp;
}

[[nodiscard]] std::complex<double> phase_factor(
    const std::array<double, 3>& k_prime_frac,
    const std::array<std::int64_t, 3>& Rga)
{
    const double angle = -2.0 * std::numbers::pi
        * (k_prime_frac[0] * static_cast<double>(Rga[0])
           + k_prime_frac[1] * static_cast<double>(Rga[1])
           + k_prime_frac[2] * static_cast<double>(Rga[2]));
    return std::exp(std::complex<double>{0.0, angle});
}

[[nodiscard]] ComplexMatrix mat_mul(
    const ComplexMatrix& A, const ComplexMatrix& B, std::size_t n)
{
    ComplexMatrix C(n * n, {0.0, 0.0});
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < n; ++k) {
            for (std::size_t j = 0; j < n; ++j) {
                C[i * n + j] += A[i * n + k] * B[k * n + j];
            }
        }
    }
    return C;
}

[[nodiscard]] ComplexMatrix mat_adjoint(const ComplexMatrix& A, std::size_t n)
{
    ComplexMatrix Ad(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            Ad[i * n + j] = std::conj(A[j * n + i]);
        }
    }
    return Ad;
}

[[nodiscard]] ComplexMatrix mat_transpose(const ComplexMatrix& A, std::size_t n)
{
    ComplexMatrix T(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            T[i * n + j] = A[j * n + i];
        }
    }
    return T;
}

[[nodiscard]] ComplexMatrix mat_conjugate(const ComplexMatrix& A)
{
    ComplexMatrix C = A;
    for (auto& z : C) {
        z = std::conj(z);
    }
    return C;
}

}  // namespace

std::size_t matrix_dim(const ComplexMatrix& M)
{
    const auto n2 = M.size();
    const auto n = static_cast<std::size_t>(std::llround(std::sqrt(static_cast<double>(n2))));
    if (n * n != n2) {
        throw std::invalid_argument("matrix_dim: not square");
    }
    return n;
}

ComplexMatrix build_spatial_bloch_ao_unitary(
    const SpaceGroup& sg,
    std::size_t op_idx,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec)
{
    if (op_idx >= sg.operations.size()) {
        throw std::out_of_range("build_spatial_bloch_ao_unitary: op_idx");
    }
    const auto& op = sg.operations[op_idx];
    const std::size_t n = ao_spec.size();
    ComplexMatrix U(n * n, {0.0, 0.0});

    // ALWAYS +S^{-T} k — never fold time-reversal into the spatial phase.
    const auto k_prime = transform_k(op.S_frac_inv, +1, k_frac);

    std::vector<std::vector<double>> D_cache(16);
    auto get_D = [&](int l) -> const std::vector<double>& {
        if (D_cache[static_cast<std::size_t>(l)].empty()) {
            D_cache[static_cast<std::size_t>(l)] =
                real_spherical_harmonic_rotation(l, op.R_cart);
        }
        return D_cache[static_cast<std::size_t>(l)];
    };

    for (std::size_t mu = 0; mu < n; ++mu) {
        const auto& omu = ao_spec[mu];
        const std::size_t a = omu.atom_index;
        const std::size_t ap = op.atom_perm[a];
        const auto& Rga = op.atom_lattice_shift[a];
        const auto phase = phase_factor(k_prime, Rga);
        const auto& D = get_D(omu.l);
        const int dim = 2 * omu.l + 1;

        for (std::size_t mup = 0; mup < n; ++mup) {
            const auto& omup = ao_spec[mup];
            if (omup.atom_index != ap) {
                continue;
            }
            if (omup.shell_id != omu.shell_id || omup.l != omu.l) {
                continue;
            }
            const int i_row = lm_local_index(omup.l, omup.m);
            const int i_col = lm_local_index(omu.l, omu.m);
            const double d = D[static_cast<std::size_t>(i_row * dim + i_col)];
            U[mup * n + mu] = phase * d;
        }
    }
    return U;
}

ComplexMatrix build_bloch_ao_unitary(
    const SpaceGroup& sg,
    std::size_t op_idx,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec,
    bool use_time_reversal)
{
    (void)use_time_reversal;
    return build_spatial_bloch_ao_unitary(sg, op_idx, k_frac, ao_spec);
}

ComplexMatrix transport_one_body_hermitian(
    const ComplexMatrix& M_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec)
{
    const std::size_t n = ao_spec.size();
    if (M_k0.size() != n * n) {
        throw std::invalid_argument("transport_one_body_hermitian: size mismatch");
    }
    const bool eff_tr = effective_time_reversal(sg, op_idx, use_time_reversal);
    const auto U = build_spatial_bloch_ao_unitary(sg, op_idx, k0_frac, ao_spec);
    const auto M_rot = mat_mul(U, mat_mul(M_k0, mat_adjoint(U, n), n), n);
    return eff_tr ? mat_conjugate(M_rot) : M_rot;
}

ComplexMatrix transport_retarded_matrix(
    const ComplexMatrix& Sigma_R_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec)
{
    const std::size_t n = ao_spec.size();
    if (Sigma_R_k0.size() != n * n) {
        throw std::invalid_argument("transport_retarded_matrix: size mismatch");
    }
    const bool eff_tr = effective_time_reversal(sg, op_idx, use_time_reversal);
    const auto U = build_spatial_bloch_ao_unitary(sg, op_idx, k0_frac, ao_spec);
    if (!eff_tr) {
        return mat_mul(U, mat_mul(Sigma_R_k0, mat_adjoint(U, n), n), n);
    }
    // eff_tr: U_c = conj(U); return U_c [Σ]^T U_c†  (U_c† = U^T)
    const auto Uc = mat_conjugate(U);
    const auto ST = mat_transpose(Sigma_R_k0, n);
    return mat_mul(Uc, mat_mul(ST, mat_adjoint(Uc, n), n), n);
}

ComplexMatrix transport_mo_coefficients(
    const ComplexMatrix& C_k0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& k0_frac,
    const AoBasisSymmetrySpec& ao_spec)
{
    const std::size_t n = ao_spec.size();
    if (C_k0.size() != n * n) {
        throw std::invalid_argument("transport_mo_coefficients: size mismatch");
    }
    const bool eff_tr = effective_time_reversal(sg, op_idx, use_time_reversal);
    const auto U = build_spatial_bloch_ao_unitary(sg, op_idx, k0_frac, ao_spec);
    const auto C_rot = mat_mul(U, C_k0, n);
    return eff_tr ? mat_conjugate(C_rot) : C_rot;
}

ComplexMatrix symmetrize_hermitian_little_group(
    const ComplexMatrix& M_k,
    const SpaceGroup& sg,
    const std::array<double, 3>& k_frac,
    const AoBasisSymmetrySpec& ao_spec,
    bool include_time_reversal)
{
    const std::size_t n = ao_spec.size();
    if (M_k.size() != n * n) {
        throw std::invalid_argument("symmetrize_hermitian_little_group: size");
    }
    const auto lg = little_group(sg, k_frac, nullptr, include_time_reversal);
    if (lg.empty()) {
        throw std::runtime_error("symmetrize_hermitian_little_group: empty little group");
    }

    ComplexMatrix acc(n * n, {0.0, 0.0});
    for (const auto& h : lg) {
        const auto contrib = transport_one_body_hermitian(
            M_k, sg, h.op_idx, h.use_time_reversal, k_frac, ao_spec);
        for (std::size_t i = 0; i < n * n; ++i) {
            acc[i] += contrib[i];
        }
    }
    const double inv = 1.0 / static_cast<double>(lg.size());
    for (auto& z : acc) {
        z *= inv;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i; j < n; ++j) {
            const auto v = 0.5 * (acc[i * n + j] + std::conj(acc[j * n + i]));
            acc[i * n + j] = v;
            acc[j * n + i] = std::conj(v);
        }
    }
    return acc;
}

ComplexMatrix transport_two_body_supermatrix(
    const ComplexMatrix& W_q0,
    const SpaceGroup& sg,
    std::size_t op_idx,
    bool use_time_reversal,
    const std::array<double, 3>& q0_frac,
    const AoBasisSymmetrySpec& ao_spec)
{
    const std::size_t n = ao_spec.size();
    const std::size_t n2 = n * n;
    if (W_q0.size() != n2 * n2) {
        throw std::invalid_argument("transport_two_body_supermatrix: size mismatch");
    }
    const bool eff_tr = effective_time_reversal(sg, op_idx, use_time_reversal);
    const auto U = build_spatial_bloch_ao_unitary(sg, op_idx, q0_frac, ao_spec);

    // K = U ⊗ conj(U)
    auto kron_U_Uconj = [&](bool dagger) {
        ComplexMatrix K(n2 * n2, {0.0, 0.0});
        for (std::size_t mu = 0; mu < n; ++mu) {
            for (std::size_t nu = 0; nu < n; ++nu) {
                for (std::size_t mup = 0; mup < n; ++mup) {
                    for (std::size_t nup = 0; nup < n; ++nup) {
                        const std::size_t I = mu * n + nu;
                        const std::size_t Ip = mup * n + nup;
                        std::complex<double> val;
                        if (!dagger) {
                            val = U[mup * n + mu] * std::conj(U[nup * n + nu]);
                        } else {
                            val = std::conj(U[mu * n + mup] * std::conj(U[nu * n + nup]));
                        }
                        K[Ip * n2 + I] = val;
                    }
                }
            }
        }
        return K;
    };

    const auto K = kron_U_Uconj(false);
    const auto Kd = kron_U_Uconj(true);
    auto W_rot = mat_mul(K, mat_mul(W_q0, Kd, n2), n2);
    return eff_tr ? mat_conjugate(W_rot) : W_rot;
}

}  // namespace mosaiq::wigner
