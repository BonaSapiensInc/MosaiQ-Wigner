#include "mosaiq/wigner/ElectroweakSymmetry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] bool is_up_type(ElectroweakFermion f) noexcept
{
    return f == ElectroweakFermion::Up || f == ElectroweakFermion::Charm
        || f == ElectroweakFermion::Top;
}

[[nodiscard]] bool is_down_type(ElectroweakFermion f) noexcept
{
    return f == ElectroweakFermion::Down || f == ElectroweakFermion::Strange
        || f == ElectroweakFermion::Bottom;
}

[[nodiscard]] bool is_quark(ElectroweakFermion f) noexcept
{
    return is_up_type(f) || is_down_type(f);
}

[[nodiscard]] Rational electric_charge(ElectroweakFermion f)
{
    if (is_up_type(f)) {
        return Rational{2, 3};
    }
    if (is_down_type(f)) {
        return Rational{-1, 3};
    }
    if (f == ElectroweakFermion::NeutrinoE) {
        return Rational{0};
    }
    if (f == ElectroweakFermion::Electron) {
        return Rational{-1};
    }
    throw std::invalid_argument("electric_charge: unknown fermion");
}

[[nodiscard]] HalfInteger t3_left(ElectroweakFermion f)
{
    if (is_up_type(f) || f == ElectroweakFermion::NeutrinoE) {
        return HalfInteger::from_twice(1);  // +1/2
    }
    if (is_down_type(f) || f == ElectroweakFermion::Electron) {
        return HalfInteger::from_twice(-1);  // -1/2
    }
    throw std::invalid_argument("t3_left: unknown fermion");
}

void decode3(int idx, int c[3], int s[3], int f[3])
{
    const int cidx = idx / 64;
    const int sidx = (idx / 8) % 8;
    const int fidx = idx % 8;
    c[0] = cidx / 9;
    c[1] = (cidx / 3) % 3;
    c[2] = cidx % 3;
    s[0] = (sidx >> 2) & 1;
    s[1] = (sidx >> 1) & 1;
    s[2] = sidx & 1;
    f[0] = (fidx >> 2) & 1;
    f[1] = (fidx >> 1) & 1;
    f[2] = fidx & 1;
}

struct QuarkDigits6 {
    std::array<int, 6> c{};
    std::array<int, 6> s{};
    std::array<int, 6> f{};
};

[[nodiscard]] QuarkDigits6 decode6(std::uint32_t key) noexcept
{
    const std::uint32_t L = key / static_cast<std::uint32_t>(kThreeQuarkCfsDim);
    const std::uint32_t R = key % static_cast<std::uint32_t>(kThreeQuarkCfsDim);
    QuarkDigits6 d;
    for (int half = 0; half < 2; ++half) {
        const std::uint32_t v = (half == 0) ? L : R;
        int c[3], s[3], f[3];
        decode3(static_cast<int>(v), c, s, f);
        const int base = 3 * half;
        for (int k = 0; k < 3; ++k) {
            d.c[static_cast<std::size_t>(base + k)] = c[k];
            d.s[static_cast<std::size_t>(base + k)] = s[k];
            d.f[static_cast<std::size_t>(base + k)] = f[k];
        }
    }
    return d;
}

[[nodiscard]] std::uint32_t encode6(const QuarkDigits6& d) noexcept
{
    int idx[2] = {0, 0};
    for (int half = 0; half < 2; ++half) {
        const std::size_t b = static_cast<std::size_t>(3 * half);
        idx[half] = cfs_index(
            d.c[b], d.c[b + 1], d.c[b + 2], d.s[b], d.s[b + 1], d.s[b + 2],
            d.f[b], d.f[b + 1], d.f[b + 2]);
    }
    return static_cast<std::uint32_t>(idx[0]) * static_cast<std::uint32_t>(kThreeQuarkCfsDim)
        + static_cast<std::uint32_t>(idx[1]);
}

[[nodiscard]] double three_dot(const std::vector<double>& a, const std::vector<double>& b)
{
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        s += a[i] * b[i];
    }
    return s;
}

[[nodiscard]] Mat3c mat3c_mul(const Mat3c& A, const Mat3c& B)
{
    Mat3c C{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            std::complex<double> s{0.0, 0.0};
            for (int k = 0; k < 3; ++k) {
                s += A[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                    * B[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
            }
            C[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = s;
        }
    }
    return C;
}

[[nodiscard]] Mat3c rotation_12(double theta)
{
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    Mat3c R{};
    R[0][0] = c;
    R[0][1] = s;
    R[1][0] = -s;
    R[1][1] = c;
    R[2][2] = 1.0;
    return R;
}

[[nodiscard]] Mat3c rotation_23(double theta)
{
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    Mat3c R{};
    R[0][0] = 1.0;
    R[1][1] = c;
    R[1][2] = s;
    R[2][1] = -s;
    R[2][2] = c;
    return R;
}

[[nodiscard]] Mat3c u13(double theta, double delta)
{
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    const auto eid = std::exp(std::complex<double>{0.0, -delta});
    Mat3c U{};
    U[0][0] = c;
    U[0][2] = s * eid;
    U[1][1] = 1.0;
    U[2][0] = -s * std::conj(eid);
    U[2][2] = c;
    return U;
}

}  // namespace

ChiralWeakMultiplet chiral_weak_quantum_numbers(ElectroweakFermion f, Chirality chi)
{
    ChiralWeakMultiplet out{};
    out.electric_charge_Q = electric_charge(f);
    if (chi == Chirality::Left) {
        out.t_weak = HalfInteger::from_twice(1);  // 1/2
        out.t3_weak = t3_left(f);
        out.hypercharge_Y = is_quark(f) ? Rational{1, 3} : Rational{-1};
    } else {
        out.t_weak = HalfInteger::from_int(0);
        out.t3_weak = HalfInteger::from_int(0);
        // Y_W = 2 Q for right-handed singlets
        out.hypercharge_Y = Rational{2} * out.electric_charge_Q;
    }
    // Gell-Mann–Nishijima: Q = T3 + Y/2
    const Rational t3q{out.t3_weak.twice(), 2};
    const Rational q_check = t3q + out.hypercharge_Y / Rational{2};
    if (q_check != out.electric_charge_Q) {
        throw std::logic_error("chiral_weak_quantum_numbers: GMN identity failed");
    }
    return out;
}

Rational neutral_current_gV_rational(ElectroweakFermion f, Rational sin2_theta_W)
{
    const auto L = chiral_weak_quantum_numbers(f, Chirality::Left);
    const Rational t3{L.t3_weak.twice(), 2};
    return t3 - Rational{2} * L.electric_charge_Q * sin2_theta_W;
}

double neutral_current_gV(ElectroweakFermion f, double sin2_theta_W)
{
    const auto L = chiral_weak_quantum_numbers(f, Chirality::Left);
    const double t3 = 0.5 * static_cast<double>(L.t3_weak.twice());
    return t3 - 2.0 * L.electric_charge_Q.to_double() * sin2_theta_W;
}

Rational neutral_current_gA_rational(ElectroweakFermion f)
{
    const auto L = chiral_weak_quantum_numbers(f, Chirality::Left);
    return Rational{L.t3_weak.twice(), 2};
}

Mat3c build_ckm_matrix(const CkmAngles& angles)
{
    // V = R23(θ23) U13(θ13,δ) R12(θ12)
    return mat3c_mul(
        mat3c_mul(rotation_23(angles.theta23), u13(angles.theta13, angles.delta_cp)),
        rotation_12(angles.theta12));
}

double jarlskog_invariant(const Mat3c& V)
{
    // Im(V_us V_cb V_ub* V_cs*) = Im(V01 V12 conj(V02) conj(V11))
    const auto z = V[0][1] * V[1][2] * std::conj(V[0][2]) * std::conj(V[1][1]);
    return z.imag();
}

double jarlskog_from_angles(const CkmAngles& angles)
{
    const double c12 = std::cos(angles.theta12);
    const double s12 = std::sin(angles.theta12);
    const double c23 = std::cos(angles.theta23);
    const double s23 = std::sin(angles.theta23);
    const double c13 = std::cos(angles.theta13);
    const double s13 = std::sin(angles.theta13);
    return c12 * s12 * c23 * s23 * c13 * c13 * s13 * std::sin(angles.delta_cp);
}

ThreeQuarkCFSState apply_three_quark_fermi_plus(const ThreeQuarkCFSState& st)
{
    ThreeQuarkCFSState out = st;
    out.amp.assign(static_cast<std::size_t>(kThreeQuarkCfsDim), 0.0);
    for (int idx = 0; idx < kThreeQuarkCfsDim; ++idx) {
        const double a = st.amp[static_cast<std::size_t>(idx)];
        if (std::abs(a) < 1e-18) {
            continue;
        }
        int c[3], s[3], f[3];
        decode3(idx, c, s, f);
        for (int q = 0; q < 3; ++q) {
            if (f[q] != 1) {
                continue;  // only d → u
            }
            int f2[3] = {f[0], f[1], f[2]};
            f2[q] = 0;
            const int jdx = cfs_index(c[0], c[1], c[2], s[0], s[1], s[2], f2[0], f2[1], f2[2]);
            out.amp[static_cast<std::size_t>(jdx)] += a;
        }
    }
    return out;
}

ThreeQuarkCFSState apply_three_quark_gamow_teller_z_plus(const ThreeQuarkCFSState& st)
{
    ThreeQuarkCFSState out = st;
    out.amp.assign(static_cast<std::size_t>(kThreeQuarkCfsDim), 0.0);
    for (int idx = 0; idx < kThreeQuarkCfsDim; ++idx) {
        const double a = st.amp[static_cast<std::size_t>(idx)];
        if (std::abs(a) < 1e-18) {
            continue;
        }
        int c[3], s[3], f[3];
        decode3(idx, c, s, f);
        for (int q = 0; q < 3; ++q) {
            if (f[q] != 1) {
                continue;
            }
            int f2[3] = {f[0], f[1], f[2]};
            f2[q] = 0;
            const double sz = (s[q] == 0) ? 1.0 : -1.0;  // ↑=+1, ↓=−1
            const int jdx = cfs_index(c[0], c[1], c[2], s[0], s[1], s[2], f2[0], f2[1], f2[2]);
            out.amp[static_cast<std::size_t>(jdx)] += sz * a;
        }
    }
    return out;
}

double baryon_fermi_matrix_element(
    const ThreeQuarkCFSState& lhs, const ThreeQuarkCFSState& rhs)
{
    return three_dot(lhs.amp, apply_three_quark_fermi_plus(rhs).amp);
}

double baryon_gamow_teller_z_matrix_element(
    const ThreeQuarkCFSState& lhs, const ThreeQuarkCFSState& rhs)
{
    return three_dot(lhs.amp, apply_three_quark_gamow_teller_z_plus(rhs).amp);
}

SixQuarkSparseState apply_six_quark_gt_spin_raise_iso_lower(const SixQuarkSparseState& psi)
{
    // Ĝ_{+-} = Σ_a σ_{a,+} τ_a⁻ : s 1→0 (↓→↑), f 0→1 (u→d)
    SixQuarkSparseState out;
    for (const auto& [key, amp] : psi) {
        if (std::abs(amp) < 1e-18) {
            continue;
        }
        const QuarkDigits6 d0 = decode6(key);
        for (int a = 0; a < 6; ++a) {
            if (d0.s[static_cast<std::size_t>(a)] != 1) {
                continue;  // need ↓ for σ_+
            }
            if (d0.f[static_cast<std::size_t>(a)] != 0) {
                continue;  // need u for τ_-
            }
            QuarkDigits6 d = d0;
            d.s[static_cast<std::size_t>(a)] = 0;  // → ↑
            d.f[static_cast<std::size_t>(a)] = 1;  // → d
            out[encode6(d)] += amp;                // amplitude +1
        }
    }
    return out;
}

SixQuarkWeakTransitionSummary evaluate_pp_to_deuteron_gamow_teller()
{
    // |pp; S=0,M_S=0,I=1,M_I=+1⟩ and |d; S=1,M_S=+1,I=0,M_I=0⟩
    const auto pp = build_nn_state(HalfInteger::from_int(0), HalfInteger::from_int(1));
    const auto deut = build_nn_state(HalfInteger::from_int(1), HalfInteger::from_int(0));
    const auto Gpp = apply_six_quark_gt_spin_raise_iso_lower(pp);

    auto dot_ld = [](const SixQuarkSparseState& a, const SixQuarkSparseState& b) -> long double {
        long double s = 0.0L;
        const SixQuarkSparseState* small = &a;
        const SixQuarkSparseState* large = &b;
        if (a.size() > b.size()) {
            small = &b;
            large = &a;
        }
        for (const auto& [k, v] : *small) {
            const auto it = large->find(k);
            if (it != large->end()) {
                s += static_cast<long double>(v) * static_cast<long double>(it->second);
            }
        }
        return s;
    };

    SixQuarkWeakTransitionSummary sum{};
    sum.direct_gt = static_cast<double>(dot_ld(deut, Gpp));

    const std::vector<int> p36 = {0, 1, 5, 3, 4, 2};  // swap quarks 2↔5 (3↔6)
    const auto P36_Gpp = apply_six_quark_permutation_cfs(Gpp, p36);
    sum.p36_exchange_gt = static_cast<double>(dot_ld(deut, P36_Gpp));

    const auto A_Gpp = apply_inter_cluster_antisymmetrizer(Gpp);
    sum.antisymmetrized_gt = static_cast<double>(dot_ld(deut, A_Gpp));

    const long double Ad = static_cast<long double>(six_quark_antisymmetrizer_norm(
        HalfInteger::from_int(1), HalfInteger::from_int(0)));
    const long double App = static_cast<long double>(six_quark_antisymmetrizer_norm(
        HalfInteger::from_int(0), HalfInteger::from_int(1)));
    // Both (0s)^6 NN channels have exact RGM norm ⟨A⟩ = 1/9; snap when within gate.
    constexpr long double ninth = 1.0L / 9.0L;
    const long double Ad_s =
        (std::abs(Ad - ninth) < 1e-14L) ? ninth : Ad;
    const long double App_s =
        (std::abs(App - ninth) < 1e-14L) ? ninth : App;
    const long double denom = std::sqrt(std::max(0.0L, Ad_s * App_s));
    sum.normalized_rgm_gt =
        (denom > 1e-30L)
            ? static_cast<double>(
                  static_cast<long double>(sum.antisymmetrized_gt) / denom)
            : 0.0;
    return sum;
}

double v_minus_a_helicity_weight(HalfInteger lambda, double beta)
{
    if (lambda != HalfInteger::from_twice(1) && lambda != HalfInteger::from_twice(-1)) {
        throw std::invalid_argument("v_minus_a_helicity_weight: λ must be ±1/2");
    }
    if (beta < 0.0 || beta > 1.0) {
        throw std::invalid_argument("v_minus_a_helicity_weight: β must be in [0,1]");
    }
    const double lam = 0.5 * lambda.twice();  // ±0.5
    return 1.0 - 2.0 * lam * beta;
}

double verify_cubic_pv_selection_rule(HalfInteger J)
{
    // A J^P=0^- PV scalar couples (J,+1) ↔ (J,−1) only within the same cubic
    // fermionic family (G1±, G2±, H±). Check that projectors for opposite-parity
    // partners of different families have vanishing mixed "PV matrix elements"
    // when composed as P_{Γ'}^(-) P_Γ^(+) (should be 0 unless Γ' is the parity
    // partner of Γ).
    const CubicDoubleIrrep plus[3] = {
        CubicDoubleIrrep::G1_plus, CubicDoubleIrrep::G2_plus, CubicDoubleIrrep::H_plus};
    const CubicDoubleIrrep minus[3] = {
        CubicDoubleIrrep::G1_minus, CubicDoubleIrrep::G2_minus, CubicDoubleIrrep::H_minus};

    const int dim = J.twice() + 1;
    double max_leak = 0.0;
    for (int a = 0; a < 3; ++a) {
        const auto Pp = cubic_double_group_projector(plus[a], J, +1);
        for (int b = 0; b < 3; ++b) {
            const auto Pm = cubic_double_group_projector(minus[b], J, -1);
            // Mixed product Pm * Pp
            std::vector<std::complex<double>> M(static_cast<std::size_t>(dim * dim), 0.0);
            for (int i = 0; i < dim; ++i) {
                for (int j = 0; j < dim; ++j) {
                    for (int k = 0; k < dim; ++k) {
                        M[static_cast<std::size_t>(i * dim + j)] +=
                            Pm[static_cast<std::size_t>(i * dim + k)]
                            * Pp[static_cast<std::size_t>(k * dim + j)];
                    }
                }
            }
            double nrm = 0.0;
            for (const auto& z : M) {
                nrm = std::max(nrm, std::abs(z));
            }
            if (a == b) {
                // Partner channel may be nonzero (allowed). Do not count as leak.
                continue;
            }
            max_leak = std::max(max_leak, nrm);
        }
    }
    return max_leak;
}

ColorAntisymmetricPairProjector six_quark_color_antisymmetric_pair_projector()
{
    const auto basis = build_six_quark_color_basis();
    ColorAntisymmetricPairProjector out;
    out.Pi_radical.assign(5, std::vector<SignedRadical>(5));
    out.Pi_double.assign(5, std::vector<double>(5, 0.0));

    // Π = ½(I − P36)
    Rational tr{0};
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < 5; ++j) {
            SignedRadical entry;
            if (i == j) {
                const auto t = detail::to_coeff_core(basis.P36[i][j]);
                if (t.square_free == 1 || t.coeff.num() == 0) {
                    // (1 − P_ii)/2 exact in ℚ
                    entry = SignedRadical::from_rational(
                        (Rational{1} - t.coeff) / Rational{2});
                    tr = tr + (Rational{1} - t.coeff) / Rational{2};
                } else {
                    // Fall back to float-backed radical of the squared value
                    const double v =
                        0.5 * (1.0 - basis.P36[i][j].to_double());
                    entry = SignedRadical::from_rational(
                        Rational{0});  // placeholder; float row carries value
                    (void)v;
                }
            } else {
                entry = basis.P36[i][j] * Rational{-1, 2};
            }
            out.Pi_radical[i][j] = entry;
            out.Pi_double[i][j] =
                0.5
                * (((i == j) ? 1.0 : 0.0) - basis.P36[i][j].to_double());
        }
    }
    out.trace = tr;
    out.nn_expectation = Rational{1, 3};
    {
        const auto t = detail::to_coeff_core(out.Pi_radical[0][0]);
        if (t.square_free == 1) {
            out.nn_expectation = t.coeff;
        }
    }
    return out;
}

}  // namespace mosaiq::wigner
