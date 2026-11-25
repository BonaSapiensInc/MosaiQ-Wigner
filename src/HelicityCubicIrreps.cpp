#include "mosaiq/wigner/HelicityCubicIrreps.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace mosaiq::wigner {
namespace {

using cplx = std::complex<double>;

void require_parity(int eta, const char* who)
{
    if (eta != 1 && eta != -1) {
        throw std::invalid_argument(std::string(who) + ": intrinsic_parity must be ±1");
    }
}

[[nodiscard]] cplx trace_of(const std::vector<cplx>& D, int dim)
{
    cplx t{0.0, 0.0};
    for (int i = 0; i < dim; ++i) {
        t += D[static_cast<std::size_t>(i * dim + i)];
    }
    return t;
}

/// Tr D^j(g̃) with sheet sign; no intrinsic parity (η = +1).
[[nodiscard]] cplx spinor_trace(int two_j, const Mat3d& R, bool sheet_minus)
{
    const auto D = spinor_double_group_D(HalfInteger::from_twice(two_j), R, +1, sheet_minus);
    return trace_of(D, two_j + 1);
}

[[nodiscard]] bool irrep_is_odd(CubicDoubleIrrep irrep) noexcept
{
    return irrep == CubicDoubleIrrep::G1_minus || irrep == CubicDoubleIrrep::G2_minus
        || irrep == CubicDoubleIrrep::H_minus;
}

[[nodiscard]] int two_j_of(HalfInteger h, const char* who)
{
    if (!h.is_half_odd()) {
        throw std::invalid_argument(std::string(who) + ": half-odd-integer J required");
    }
    return h.twice();
}

}  // namespace

std::vector<cplx> spinor_double_group_D(
    HalfInteger j, const Mat3d& R_cart, int intrinsic_parity, bool sheet_minus)
{
    (void)two_j_of(j, "spinor_double_group_D");
    require_parity(intrinsic_parity, "spinor_double_group_D");
    if (!is_orthogonal(R_cart)) {
        throw std::invalid_argument("spinor_double_group_D: R not orthogonal");
    }
    const double det = mat3_det(R_cart);
    if (std::abs(std::abs(det) - 1.0) > 1e-8) {
        throw std::invalid_argument("spinor_double_group_D: |det R| != 1");
    }
    const bool improper = det < 0.0;

    Mat3d R_prop = R_cart;
    if (improper) {
        for (auto& row : R_prop) {
            for (auto& x : row) {
                x = -x;
            }
        }
    }

    auto D = complex_wigner_D(j, R_prop, false);
    double factor = 1.0;
    if (sheet_minus) {
        factor = -factor;
    }
    if (improper) {
        factor *= static_cast<double>(intrinsic_parity);
    }
    if (factor != 1.0) {
        for (auto& z : D) {
            z *= factor;
        }
    }
    return D;
}

std::vector<Mat3d> enumerate_oh_rotations()
{
    std::vector<Mat3d> proper;
    std::vector<Mat3d> improper;
    proper.reserve(24);
    improper.reserve(24);

    std::array<int, 3> perm{0, 1, 2};
    do {
        for (int signs = 0; signs < 8; ++signs) {
            Mat3d R{};
            for (int row = 0; row < 3; ++row) {
                R[row][perm[row]] = ((signs >> row) & 1) ? -1.0 : 1.0;
            }
            (mat3_det(R) > 0.0 ? proper : improper).push_back(R);
        }
    } while (std::next_permutation(perm.begin(), perm.end()));

    proper.insert(proper.end(), improper.begin(), improper.end());
    return proper;
}

cplx cubic_double_group_character(
    CubicDoubleIrrep irrep, const Mat3d& R_cart, bool sheet_minus)
{
    const double det = mat3_det(R_cart);
    const double sign = (irrep_is_odd(irrep) && det < 0.0) ? -1.0 : 1.0;

    switch (irrep) {
    case CubicDoubleIrrep::G1_plus:
    case CubicDoubleIrrep::G1_minus:
        return sign * spinor_trace(1, R_cart, sheet_minus);
    case CubicDoubleIrrep::H_plus:
    case CubicDoubleIrrep::H_minus:
        return sign * spinor_trace(3, R_cart, sheet_minus);
    case CubicDoubleIrrep::G2_plus:
    case CubicDoubleIrrep::G2_minus:
        return sign
            * (spinor_trace(5, R_cart, sheet_minus) - spinor_trace(3, R_cart, sheet_minus));
    }
    throw std::invalid_argument("cubic_double_group_character: unknown irrep");
}

std::vector<cplx> cubic_double_group_projector(
    CubicDoubleIrrep irrep, HalfInteger J, int intrinsic_parity)
{
    const int two_J = two_j_of(J, "cubic_double_group_projector");
    require_parity(intrinsic_parity, "cubic_double_group_projector");
    const int dim = two_J + 1;
    const std::size_t n2 = static_cast<std::size_t>(dim) * static_cast<std::size_t>(dim);

    std::vector<cplx> P(n2, cplx{0.0, 0.0});
    for (const Mat3d& R : enumerate_oh_rotations()) {
        for (int s = 0; s < 2; ++s) {
            const bool minus = (s == 1);
            const cplx chi = std::conj(cubic_double_group_character(irrep, R, minus));
            const auto D = spinor_double_group_D(J, R, intrinsic_parity, minus);
            for (std::size_t i = 0; i < n2; ++i) {
                P[i] += chi * D[i];
            }
        }
    }
    const double scale = static_cast<double>(cubic_double_irrep_dim(irrep)) / 96.0;
    for (auto& z : P) {
        z *= scale;
    }
    // Symmetrise against round-off so the projector is exactly Hermitian.
    for (int i = 0; i < dim; ++i) {
        for (int k = i; k < dim; ++k) {
            const auto a = static_cast<std::size_t>(i * dim + k);
            const auto b = static_cast<std::size_t>(k * dim + i);
            const cplx h = 0.5 * (P[a] + std::conj(P[b]));
            P[a] = h;
            P[b] = std::conj(h);
        }
    }
    return P;
}

QuarkyonicLittleGroup quarkyonic_com_little_group(
    const SpaceGroup& sg,
    const std::array<double, 3>& P_frac,
    const MonkhorstPackMesh& mesh,
    bool include_time_reversal)
{
    return QuarkyonicLittleGroup{little_group(sg, P_frac, &mesh, include_time_reversal)};
}

namespace {

[[nodiscard]] int helicity_bit(HalfInteger l, const char* who)
{
    if (l.twice() == 1) {
        return 0;
    }
    if (l.twice() == -1) {
        return 1;
    }
    throw std::invalid_argument(std::string(who) + ": helicity must be ±1/2");
}

}  // namespace

std::size_t helicity_basis_index(HalfInteger l1, HalfInteger l2, HalfInteger l3)
{
    return static_cast<std::size_t>(
        4 * helicity_bit(l1, "helicity_basis_index") + 2 * helicity_bit(l2, "helicity_basis_index")
        + helicity_bit(l3, "helicity_basis_index"));
}

int helicity_parity_phase(HalfInteger J, int intrinsic_parity)
{
    const int two_J = two_j_of(J, "helicity_parity_phase");
    require_parity(intrinsic_parity, "helicity_parity_phase");
    const int n = (two_J - 3) / 2;  // J − 3/2 ∈ ℤ (may be negative for J = 1/2)
    const int phase = (std::abs(n) % 2 == 0) ? 1 : -1;
    return intrinsic_parity * phase;
}

std::vector<cplx> jacob_wick_helicity_amplitudes(
    HalfInteger J, HalfInteger M,
    HalfInteger l1, HalfInteger l2, HalfInteger l3,
    int intrinsic_parity)
{
    const int two_J = two_j_of(J, "jacob_wick_helicity_amplitudes");
    require_parity(intrinsic_parity, "jacob_wick_helicity_amplitudes");
    if (!M.is_half_odd() || std::abs(M.twice()) > two_J) {
        throw std::invalid_argument("jacob_wick_helicity_amplitudes: invalid M");
    }

    const std::size_t idx = helicity_basis_index(l1, l2, l3);
    const std::size_t flipped = 7 - idx;  // (−λ1,−λ2,−λ3): all bits inverted
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);

    std::vector<cplx> amp(8, cplx{0.0, 0.0});
    amp[idx] = cplx{inv_sqrt2, 0.0};
    amp[flipped] = cplx{inv_sqrt2 * helicity_parity_phase(J, intrinsic_parity), 0.0};
    return amp;
}

HelicityThreeQuarkState make_helicity_three_quark_state(
    HalfInteger J, HalfInteger M,
    HalfInteger l1, HalfInteger l2, HalfInteger l3,
    int intrinsic_parity)
{
    // Validation via the amplitude builder.
    (void)jacob_wick_helicity_amplitudes(J, M, l1, l2, l3, intrinsic_parity);
    HelicityThreeQuarkState s;
    s.J = J;
    s.M = M;
    s.intrinsic_parity = intrinsic_parity;
    s.lambdas = {l1, l2, l3};
    return s;
}

std::vector<cplx> HelicityThreeQuarkState::amplitudes() const
{
    return jacob_wick_helicity_amplitudes(
        J, M, lambdas[0], lambdas[1], lambdas[2], intrinsic_parity);
}

}  // namespace mosaiq::wigner
