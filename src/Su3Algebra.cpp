#include "mosaiq/wigner/Su3Algebra.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] int flat3(int a, int b, int c) noexcept
{
    return (a * 3 + b) * 3 + c;
}

[[nodiscard]] int flat6(const std::array<int, 6>& c) noexcept
{
    int idx = 0;
    for (int k = 0; k < 6; ++k) {
        idx = idx * 3 + c[static_cast<std::size_t>(k)];
    }
    return idx;
}

[[nodiscard]] std::array<int, 6> unflat6(int idx) noexcept
{
    std::array<int, 6> c{};
    for (int k = 5; k >= 0; --k) {
        c[static_cast<std::size_t>(k)] = idx % 3;
        idx /= 3;
    }
    return c;
}

[[nodiscard]] int eps3(int a, int b, int c) noexcept
{
    static constexpr int e[3][3][3] = {
        {{0, 0, 0}, {0, 0, 1}, {0, -1, 0}},
        {{0, 0, -1}, {0, 0, 0}, {1, 0, 0}},
        {{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}},
    };
    return e[a][b][c];
}

[[nodiscard]] Rational as_rational(const SignedRadical& x)
{
    const auto t = detail::to_coeff_core(x);
    if (t.coeff.num() != 0 && t.square_free != 1) {
        throw std::runtime_error("as_rational: non-rational SignedRadical");
    }
    return t.coeff;
}

[[nodiscard]] SignedRadical from_q(Rational q)
{
    return SignedRadical::from_rational(q);
}

[[nodiscard]] std::vector<SignedRadical> from_rational_vec(const std::vector<Rational>& q)
{
    std::vector<SignedRadical> v(q.size());
    for (std::size_t i = 0; i < q.size(); ++i) {
        v[i] = from_q(q[i]);
    }
    return v;
}

[[nodiscard]] Rational dot_q(
    const std::vector<SignedRadical>& u, const std::vector<SignedRadical>& v)
{
    Rational out{};
    if (!exact_dot_is_rational(u, v, out)) {
        throw std::runtime_error("dot_q: irrational inner product");
    }
    return out;
}

[[nodiscard]] std::vector<Rational> to_q_vec(const std::vector<SignedRadical>& v)
{
    std::vector<Rational> q(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        q[i] = as_rational(v[i]);
    }
    return q;
}

[[nodiscard]] std::vector<SignedRadical> ss_product(
    const std::array<int, 3>& A, const std::array<int, 3>& B)
{
    std::vector<Rational> acc(729, Rational{0});
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            for (int c = 0; c < 3; ++c) {
                const int ea = eps3(a, b, c);
                if (ea == 0) {
                    continue;
                }
                for (int d = 0; d < 3; ++d) {
                    for (int e = 0; e < 3; ++e) {
                        for (int f = 0; f < 3; ++f) {
                            const int eb = eps3(d, e, f);
                            if (eb == 0) {
                                continue;
                            }
                            std::array<int, 6> col{};
                            col[static_cast<std::size_t>(A[0])] = a;
                            col[static_cast<std::size_t>(A[1])] = b;
                            col[static_cast<std::size_t>(A[2])] = c;
                            col[static_cast<std::size_t>(B[0])] = d;
                            col[static_cast<std::size_t>(B[1])] = e;
                            col[static_cast<std::size_t>(B[2])] = f;
                            acc[static_cast<std::size_t>(flat6(col))] =
                                acc[static_cast<std::size_t>(flat6(col))]
                                + Rational{ea * eb, 6};
                        }
                    }
                }
            }
        }
    }
    return from_rational_vec(acc);
}

[[nodiscard]] std::vector<SignedRadical> apply_P36(
    const std::vector<SignedRadical>& v)
{
    std::vector<SignedRadical> out(729);
    for (int idx = 0; idx < 729; ++idx) {
        auto c = unflat6(idx);
        std::swap(c[2], c[5]);
        out[static_cast<std::size_t>(flat6(c))] = v[static_cast<std::size_t>(idx)];
    }
    return out;
}

[[nodiscard]] std::vector<std::vector<SignedRadical>> orthonormalize_5(
    std::vector<std::vector<SignedRadical>> raw)
{
    // Gram–Schmidt over ℚ (unnormalized), then multiply by 1/√⟨o|o⟩.
    std::vector<std::vector<Rational>> orth;
    for (auto& v : raw) {
        auto qv = to_q_vec(v);
        for (const auto& o : orth) {
            Rational oo{0};
            Rational ov{0};
            for (std::size_t i = 0; i < o.size(); ++i) {
                oo = oo + o[i] * o[i];
                ov = ov + o[i] * qv[i];
            }
            if (oo.num() == 0) {
                continue;
            }
            const Rational coeff = ov / oo;
            for (std::size_t i = 0; i < qv.size(); ++i) {
                qv[i] = qv[i] - coeff * o[i];
            }
        }
        Rational n2{0};
        for (const auto& x : qv) {
            n2 = n2 + x * x;
        }
        if (n2.num() == 0) {
            continue;
        }
        orth.push_back(std::move(qv));
        if (orth.size() == 5) {
            break;
        }
    }
    if (orth.size() != 5) {
        throw std::runtime_error("orthonormalize_5: rank < 5");
    }
    std::vector<std::vector<SignedRadical>> basis;
    basis.reserve(5);
    for (const auto& o : orth) {
        Rational n2{0};
        for (const auto& x : o) {
            n2 = n2 + x * x;
        }
        const auto scale = SignedRadical::from_signed_radicand(+1, Rational{1} / n2);
        std::vector<SignedRadical> e(o.size());
        for (std::size_t i = 0; i < o.size(); ++i) {
            e[i] = from_q(o[i]) * scale;
        }
        basis.push_back(std::move(e));
    }
    return basis;
}

}  // namespace

int color_singlet_dim(int n_quarks)
{
    if (n_quarks < 0 || (n_quarks % 3) != 0) {
        return 0;
    }
    const int k = n_quarks / 3;
    if (k == 0) {
        return 1;
    }
    // Hook-length: dim = (3k)! / ∏ hook(r,c), hook(r,c) = (k-c)+(3-r)-1
    long double log_dim = ::lgammal(static_cast<long double>(3 * k) + 1.0L);
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < k; ++c) {
            const int hook = (k - c) + (3 - r) - 1;
            log_dim -= std::log(static_cast<long double>(hook));
        }
    }
    return static_cast<int>(std::llround(::expl(log_dim)));
}

std::array<std::array<std::complex<double>, 9>, 8> gell_mann_matrices()
{
    std::array<std::array<std::complex<double>, 9>, 8> L{};
    auto set = [&](int a, int i, int j, std::complex<double> z) {
        L[static_cast<std::size_t>(a)][static_cast<std::size_t>(i * 3 + j)] = z;
    };
    set(0, 0, 1, 1.0);
    set(0, 1, 0, 1.0);
    set(1, 0, 1, {0.0, -1.0});
    set(1, 1, 0, {0.0, 1.0});
    set(2, 0, 0, 1.0);
    set(2, 1, 1, -1.0);
    set(3, 0, 2, 1.0);
    set(3, 2, 0, 1.0);
    set(4, 0, 2, {0.0, -1.0});
    set(4, 2, 0, {0.0, 1.0});
    set(5, 1, 2, 1.0);
    set(5, 2, 1, 1.0);
    set(6, 1, 2, {0.0, -1.0});
    set(6, 2, 1, {0.0, 1.0});
    set(7, 0, 0, 1.0 / std::sqrt(3.0));
    set(7, 1, 1, 1.0 / std::sqrt(3.0));
    set(7, 2, 2, -2.0 / std::sqrt(3.0));
    return L;
}

std::array<std::array<std::complex<double>, 9>, 8> su3_generators_T()
{
    auto L = gell_mann_matrices();
    for (auto& m : L) {
        for (auto& z : m) {
            z *= 0.5;
        }
    }
    return L;
}

std::vector<SignedRadical> three_quark_color_singlet()
{
    std::vector<SignedRadical> v(27);
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            for (int c = 0; c < 3; ++c) {
                const int e = eps3(a, b, c);
                if (e == 0) {
                    continue;
                }
                v[static_cast<std::size_t>(flat3(a, b, c))] =
                    SignedRadical::from_signed_radicand(e > 0 ? +1 : -1, Rational{1, 6});
            }
        }
    }
    return v;
}

double three_quark_color_factor(int i, int j)
{
    if (i == j || i < 0 || j < 0 || i > 2 || j > 2) {
        throw std::invalid_argument("three_quark_color_factor");
    }
    const auto S = three_quark_color_singlet();
    const auto T = su3_generators_T();
    double sum = 0.0;
    for (int a = 0; a < 8; ++a) {
        std::vector<std::complex<double>> w(27, 0.0);
        for (int c0 = 0; c0 < 3; ++c0) {
            for (int c1 = 0; c1 < 3; ++c1) {
                for (int c2 = 0; c2 < 3; ++c2) {
                    const int idx = flat3(c0, c1, c2);
                    const double amp = S[static_cast<std::size_t>(idx)].to_double();
                    if (std::abs(amp) < 1e-18) {
                        continue;
                    }
                    int cols[3] = {c0, c1, c2};
                    for (int cp = 0; cp < 3; ++cp) {
                        const auto Ti =
                            T[static_cast<std::size_t>(a)]
                             [static_cast<std::size_t>(cp * 3 + cols[i])];
                        if (std::abs(Ti) < 1e-18) {
                            continue;
                        }
                        int cols2[3] = {cols[0], cols[1], cols[2]};
                        cols2[i] = cp;
                        for (int cq = 0; cq < 3; ++cq) {
                            const auto Tj =
                                T[static_cast<std::size_t>(a)]
                                 [static_cast<std::size_t>(cq * 3 + cols2[j])];
                            if (std::abs(Tj) < 1e-18) {
                                continue;
                            }
                            int cols3[3] = {cols2[0], cols2[1], cols2[2]};
                            cols3[j] = cq;
                            w[static_cast<std::size_t>(
                                 flat3(cols3[0], cols3[1], cols3[2]))]
                                += Tj * Ti * amp;
                        }
                    }
                }
            }
        }
        for (std::size_t k = 0; k < 27; ++k) {
            sum += (std::complex<double>{S[k].to_double()} * std::conj(w[k])).real();
            // ⟨S|w⟩ — use conj(S)*w if S real: S*w.real
        }
    }
    // Fix: sum += S[k] * w[k] for real S
    // Recalculate cleanly:
    sum = 0.0;
    for (int a = 0; a < 8; ++a) {
        std::vector<std::complex<double>> w(27, 0.0);
        for (int c0 = 0; c0 < 3; ++c0) {
            for (int c1 = 0; c1 < 3; ++c1) {
                for (int c2 = 0; c2 < 3; ++c2) {
                    const int idx = flat3(c0, c1, c2);
                    const double amp = S[static_cast<std::size_t>(idx)].to_double();
                    if (std::abs(amp) < 1e-18) {
                        continue;
                    }
                    int cols[3] = {c0, c1, c2};
                    for (int cp = 0; cp < 3; ++cp) {
                        const auto Ti =
                            T[static_cast<std::size_t>(a)]
                             [static_cast<std::size_t>(cp * 3 + cols[i])];
                        if (std::abs(Ti) < 1e-18) {
                            continue;
                        }
                        int cols2[3] = {cols[0], cols[1], cols[2]};
                        cols2[i] = cp;
                        for (int cq = 0; cq < 3; ++cq) {
                            const auto Tj =
                                T[static_cast<std::size_t>(a)]
                                 [static_cast<std::size_t>(cq * 3 + cols2[j])];
                            if (std::abs(Tj) < 1e-18) {
                                continue;
                            }
                            int cols3[3] = {cols2[0], cols2[1], cols2[2]};
                            cols3[j] = cq;
                            w[static_cast<std::size_t>(
                                 flat3(cols3[0], cols3[1], cols3[2]))]
                                += Tj * Ti * amp;
                        }
                    }
                }
            }
        }
        for (std::size_t k = 0; k < 27; ++k) {
            sum += S[k].to_double() * w[k].real();
        }
    }
    return sum;
}

std::vector<double> SixQuarkColorBasis::P36_double() const
{
    std::vector<double> out(25);
    for (std::size_t a = 0; a < 5; ++a) {
        for (std::size_t b = 0; b < 5; ++b) {
            out[a * 5 + b] = P36[a][b].to_double();
        }
    }
    return out;
}

SixQuarkColorBasis build_six_quark_color_basis()
{
    const std::vector<std::pair<std::array<int, 3>, std::array<int, 3>>> parts = {
        {{0, 1, 2}, {3, 4, 5}},
        {{0, 1, 3}, {2, 4, 5}},
        {{0, 1, 4}, {2, 3, 5}},
        {{0, 1, 5}, {2, 3, 4}},
        {{0, 2, 3}, {1, 4, 5}},
        {{0, 2, 4}, {1, 3, 5}},
        {{0, 2, 5}, {1, 3, 4}},
        {{0, 3, 4}, {1, 2, 5}},
        {{0, 3, 5}, {1, 2, 4}},
        {{0, 4, 5}, {1, 2, 3}},
    };

    std::vector<std::vector<SignedRadical>> raw;
    for (const auto& [A, B] : parts) {
        raw.push_back(ss_product(A, B));
    }

    SixQuarkColorBasis basis;
    basis.states = orthonormalize_5(std::move(raw));

    const auto ref = ss_product({0, 1, 2}, {3, 4, 5});
    std::size_t best = 0;
    double best_ov = -1.0;
    for (std::size_t a = 0; a < 5; ++a) {
        const double ov = std::abs(dot_q(basis.states[a], ref).to_double());
        if (ov > best_ov) {
            best_ov = ov;
            best = a;
        }
    }
    std::swap(basis.states[0], basis.states[best]);
    if (dot_q(basis.states[0], ref) < Rational{0}) {
        for (auto& x : basis.states[0]) {
            x = -x;
        }
    }

    basis.P36.assign(5, std::vector<SignedRadical>(5));
    for (std::size_t a = 0; a < 5; ++a) {
        const auto Pa = apply_P36(basis.states[a]);
        for (std::size_t b = 0; b < 5; ++b) {
            SignedRadical d{};
            if (!exact_dot_is_radical(basis.states[b], Pa, d)) {
                throw std::runtime_error("P36: multi-core matrix element");
            }
            basis.P36[b][a] = d;
        }
    }
    return basis;
}

}  // namespace mosaiq::wigner
