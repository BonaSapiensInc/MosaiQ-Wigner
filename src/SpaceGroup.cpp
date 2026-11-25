#include "mosaiq/wigner/SpaceGroup.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] Mat3d metric_tensor(const Mat3d& A)
{
    // G = A^T A
    return mat3_mul(mat3_transpose(A), A);
}

[[nodiscard]] std::array<Rational, 3> mat_vec_frac(
    const Mat3i& S, const std::array<Rational, 3>& v)
{
    std::array<Rational, 3> out{};
    for (int i = 0; i < 3; ++i) {
        out[i] = Rational{S[i][0]} * v[0] + Rational{S[i][1]} * v[1]
            + Rational{S[i][2]} * v[2];
    }
    return out;
}

[[nodiscard]] std::array<Rational, 3> add_frac(
    const std::array<Rational, 3>& a, const std::array<Rational, 3>& b)
{
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

[[nodiscard]] std::array<Rational, 3> sub_frac(
    const std::array<Rational, 3>& a, const std::array<Rational, 3>& b)
{
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

[[nodiscard]] std::array<Rational, 3> wrap_vec(const std::array<Rational, 3>& v)
{
    std::array<Rational, 3> w{};
    for (int i = 0; i < 3; ++i) {
        w[i] = v[i].wrap_mod_one().first;
    }
    return w;
}

[[nodiscard]] bool nearly_equal_frac(
    const std::array<Rational, 3>& a,
    const std::array<Rational, 3>& b,
    double tol)
{
    for (int i = 0; i < 3; ++i) {
        auto d = (a[i] - b[i]).wrap_mod_one().first;
        // distance on torus: min(d, 1-d)
        const double x = d.to_double();
        const double dist = std::min(x, 1.0 - x);
        if (dist > tol) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] Mat3d cart_from_S(const Mat3d& A, const Mat3i& S)
{
    // R = A S A^{-1}
    Mat3d S_d{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            S_d[i][j] = static_cast<double>(S[i][j]);
        }
    }
    return mat3_mul(A, mat3_mul(S_d, mat3_inverse(A)));
}

[[nodiscard]] bool metric_invariant(const Mat3d& G, const Mat3i& S, double tol)
{
    Mat3d S_d{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            S_d[i][j] = static_cast<double>(S[i][j]);
        }
    }
    // S^T G S ≈ G
    const Mat3d SG = mat3_mul(mat3_transpose(S_d), mat3_mul(G, S_d));
    Mat3d D{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            D[i][j] = SG[i][j] - G[i][j];
        }
    }
    return mat3_frobenius(D) < tol * std::max(1e-30, mat3_frobenius(G));
}

[[nodiscard]] bool try_build_operation(
    const CrystalStructure& crystal,
    const Mat3i& S,
    const std::array<Rational, 3>& t,
    double pos_tol,
    bool magnetic,
    SpaceGroupOperation& out)
{
    const std::size_t n = crystal.atoms.size();
    out.S_frac = S;
    out.S_frac_inv = mat3i_inverse(S);
    out.R_cart = cart_from_S(crystal.lattice_vectors, S);
    out.t_frac = wrap_vec(t);
    out.atom_perm.assign(n, n);
    out.atom_lattice_shift.assign(n, {0, 0, 0});
    out.theta = +1;

    std::vector<bool> used(n, false);
    int theta_vote = 0;
    bool any_mag = false;

    for (std::size_t a = 0; a < n; ++a) {
        const auto mapped = add_frac(mat_vec_frac(S, crystal.atoms[a].pos_frac), t);
        bool found = false;
        for (std::size_t b = 0; b < n; ++b) {
            if (crystal.atoms[b].species_id != crystal.atoms[a].species_id) {
                continue;
            }
            if (used[b]) {
                continue;
            }
            // mapped = tau_b + R_lat  ⇒ R_lat = mapped - tau_b (exact integer)
            const auto diff = sub_frac(mapped, crystal.atoms[b].pos_frac);
            std::array<std::int64_t, 3> Rlat{};
            bool ok = true;
            for (int i = 0; i < 3; ++i) {
                const auto [wrapped, nlat] = diff[i].wrap_mod_one();
                if (std::abs(wrapped.to_double()) > pos_tol
                    && std::abs(wrapped.to_double() - 1.0) > pos_tol) {
                    // allow tiny numerical from snapped rationals
                    if (wrapped.to_double() > pos_tol
                        && wrapped.to_double() < 1.0 - pos_tol) {
                        ok = false;
                        break;
                    }
                }
                // Prefer exact rational integer: wrapped should be 0
                if (wrapped.num() != 0
                    && !(wrapped.to_double() < pos_tol
                         || wrapped.to_double() > 1.0 - pos_tol)) {
                    ok = false;
                    break;
                }
                Rlat[i] = (wrapped.to_double() > 0.5) ? (nlat + 1) : nlat;
            }
            if (!ok) {
                continue;
            }

            if (magnetic) {
                const auto& ma = crystal.atoms[a].magmom_cart;
                const auto& mb = crystal.atoms[b].magmom_cart;
                const double na =
                    std::sqrt(ma[0] * ma[0] + ma[1] * ma[1] + ma[2] * ma[2]);
                const double nb =
                    std::sqrt(mb[0] * mb[0] + mb[1] * mb[1] + mb[2] * mb[2]);
                if (na > 1e-12 || nb > 1e-12) {
                    any_mag = true;
                    // axial vector: det(R) R m_a  ?±?  m_b
                    const double det = mat3_det(out.R_cart);
                    Vec3d Rm{
                        out.R_cart[0][0] * ma[0] + out.R_cart[0][1] * ma[1]
                            + out.R_cart[0][2] * ma[2],
                        out.R_cart[1][0] * ma[0] + out.R_cart[1][1] * ma[1]
                            + out.R_cart[1][2] * ma[2],
                        out.R_cart[2][0] * ma[0] + out.R_cart[2][1] * ma[1]
                            + out.R_cart[2][2] * ma[2],
                    };
                    Rm[0] *= det;
                    Rm[1] *= det;
                    Rm[2] *= det;
                    const double dplus = std::hypot(
                        Rm[0] - mb[0], Rm[1] - mb[1], Rm[2] - mb[2]);
                    const double dminus = std::hypot(
                        Rm[0] + mb[0], Rm[1] + mb[1], Rm[2] + mb[2]);
                    if (dplus <= dminus && dplus < 1e-6) {
                        theta_vote += 1;
                    } else if (dminus < 1e-6) {
                        theta_vote -= 1;
                    } else {
                        ok = false;
                        continue;
                    }
                }
            }

            out.atom_perm[a] = b;
            out.atom_lattice_shift[a] = Rlat;
            used[b] = true;
            found = true;
            break;
        }
        if (!found) {
            return false;
        }
    }

    if (any_mag) {
        out.theta = (theta_vote >= 0) ? +1 : -1;
    }
    return true;
}

}  // namespace

Mat3i mat3i_mul(const Mat3i& A, const Mat3i& B)
{
    Mat3i C{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
        }
    }
    return C;
}

Mat3i mat3i_transpose(const Mat3i& A)
{
    Mat3i T{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            T[i][j] = A[j][i];
        }
    }
    return T;
}

std::int64_t mat3i_det(const Mat3i& A)
{
    return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}

Mat3i mat3i_inverse(const Mat3i& A)
{
    const auto det = mat3i_det(A);
    if (det != 1 && det != -1) {
        throw std::runtime_error("mat3i_inverse: det not ±1");
    }
    Mat3i adj{};
    adj[0][0] = A[1][1] * A[2][2] - A[1][2] * A[2][1];
    adj[0][1] = A[0][2] * A[2][1] - A[0][1] * A[2][2];
    adj[0][2] = A[0][1] * A[1][2] - A[0][2] * A[1][1];
    adj[1][0] = A[1][2] * A[2][0] - A[1][0] * A[2][2];
    adj[1][1] = A[0][0] * A[2][2] - A[0][2] * A[2][0];
    adj[1][2] = A[0][2] * A[1][0] - A[0][0] * A[1][2];
    adj[2][0] = A[1][0] * A[2][1] - A[1][1] * A[2][0];
    adj[2][1] = A[0][1] * A[2][0] - A[0][0] * A[2][1];
    adj[2][2] = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (adj[i][j] % det != 0) {
                throw std::runtime_error("mat3i_inverse: non-integer inverse");
            }
            adj[i][j] /= det;
        }
    }
    return adj;
}

SpaceGroup find_space_group(const CrystalStructure& crystal, const SpaceGroupOptions& opt)
{
    if (crystal.atoms.empty()) {
        throw std::invalid_argument("find_space_group: empty crystal");
    }

    SpaceGroup sg;
    sg.crystal = crystal;
    const Mat3d G = metric_tensor(crystal.lattice_vectors);
    const int B = opt.s_entry_bound;

    std::vector<Mat3i> lattice_ops;
    for (int a00 = -B; a00 <= B; ++a00) {
        for (int a01 = -B; a01 <= B; ++a01) {
            for (int a02 = -B; a02 <= B; ++a02) {
                for (int a10 = -B; a10 <= B; ++a10) {
                    for (int a11 = -B; a11 <= B; ++a11) {
                        for (int a12 = -B; a12 <= B; ++a12) {
                            for (int a20 = -B; a20 <= B; ++a20) {
                                for (int a21 = -B; a21 <= B; ++a21) {
                                    for (int a22 = -B; a22 <= B; ++a22) {
                                        Mat3i S{{{{a00, a01, a02}},
                                                 {{a10, a11, a12}},
                                                 {{a20, a21, a22}}}};
                                        const auto det = mat3i_det(S);
                                        if (det != 1 && det != -1) {
                                            continue;
                                        }
                                        if (!metric_invariant(G, S, opt.metric_tol)) {
                                            continue;
                                        }
                                        lattice_ops.push_back(S);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    const std::size_t a0 = 0;
    const int species0 = crystal.atoms[a0].species_id;

    for (const Mat3i& S : lattice_ops) {
        for (std::size_t b = 0; b < crystal.atoms.size(); ++b) {
            if (crystal.atoms[b].species_id != species0) {
                continue;
            }
            // t = tau_b - S tau_a0  (mod 1)
            const auto Stau = mat_vec_frac(S, crystal.atoms[a0].pos_frac);
            const auto t = wrap_vec(sub_frac(crystal.atoms[b].pos_frac, Stau));

            SpaceGroupOperation op;
            if (!try_build_operation(
                    crystal, S, t, opt.position_tol, opt.search_magnetic, op)) {
                continue;
            }

            // Deduplicate by (S, t, theta)
            bool dup = false;
            for (const auto& existing : sg.operations) {
                if (existing.S_frac == op.S_frac && existing.theta == op.theta
                    && nearly_equal_frac(existing.t_frac, op.t_frac, opt.position_tol)) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                sg.operations.push_back(std::move(op));
            }
        }
    }

    if (sg.operations.empty()) {
        throw std::runtime_error("find_space_group: no operations found");
    }

    // Multiplication table & inverses via exact Seitz composition.
    const std::size_t nop = sg.operations.size();
    sg.mult_table.assign(nop, std::vector<std::size_t>(nop, nop));
    sg.inv_idx.assign(nop, nop);

    auto compose = [&](std::size_t i, std::size_t j) -> std::pair<Mat3i, std::array<Rational, 3>> {
        // g_i g_j : S = S_i S_j, t = t_i + S_i t_j
        const auto& gi = sg.operations[i];
        const auto& gj = sg.operations[j];
        const Mat3i S = mat3i_mul(gi.S_frac, gj.S_frac);
        const auto t = wrap_vec(add_frac(gi.t_frac, mat_vec_frac(gi.S_frac, gj.t_frac)));
        return {S, t};
    };

    for (std::size_t i = 0; i < nop; ++i) {
        for (std::size_t j = 0; j < nop; ++j) {
            const auto [S, t] = compose(i, j);
            const int theta = sg.operations[i].theta * sg.operations[j].theta;
            bool found = false;
            for (std::size_t k = 0; k < nop; ++k) {
                if (sg.operations[k].S_frac == S && sg.operations[k].theta == theta
                    && nearly_equal_frac(sg.operations[k].t_frac, t, opt.position_tol)) {
                    sg.mult_table[i][j] = k;
                    found = true;
                    break;
                }
            }
            if (!found) {
                throw std::runtime_error(
                    "find_space_group: group not closed under multiplication");
            }
        }
    }

    // Identity & inverses
    Mat3i I{{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    std::size_t id = nop;
    for (std::size_t i = 0; i < nop; ++i) {
        if (sg.operations[i].S_frac == I
            && nearly_equal_frac(
                sg.operations[i].t_frac, {Rational{0}, Rational{0}, Rational{0}},
                opt.position_tol)
            && sg.operations[i].theta == +1) {
            id = i;
            break;
        }
    }
    if (id == nop) {
        throw std::runtime_error("find_space_group: identity missing");
    }

    for (std::size_t i = 0; i < nop; ++i) {
        for (std::size_t j = 0; j < nop; ++j) {
            if (sg.mult_table[i][j] == id) {
                sg.inv_idx[i] = j;
                break;
            }
        }
        if (sg.inv_idx[i] == nop) {
            throw std::runtime_error("find_space_group: inverse missing");
        }
    }

    // Global time-reversal for non-magnetic crystals.
    bool any_mag = false;
    for (const auto& atom : crystal.atoms) {
        const auto& m = atom.magmom_cart;
        if (std::hypot(m[0], m[1], m[2]) > 1e-12) {
            any_mag = true;
            break;
        }
    }
    sg.has_global_time_reversal = !any_mag;
    return sg;
}

}  // namespace mosaiq::wigner
