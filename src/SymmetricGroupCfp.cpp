#include "mosaiq/wigner/SymmetricGroupCfp.hpp"

#include "mosaiq/wigner/WignerSymbols.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace mosaiq::wigner {
namespace {

using Perm6 = std::array<int, 6>;

constexpr double kPrune = 1e-15;

// --------------------------------------------------------------------------
// Young diagram helpers
// --------------------------------------------------------------------------

void validate_diagram(const YoungDiagram& lambda)
{
    if (lambda.rows.empty()) {
        throw std::invalid_argument("YoungDiagram: empty");
    }
    int prev = lambda.rows.front();
    for (const int r : lambda.rows) {
        if (r <= 0 || r > prev) {
            throw std::invalid_argument("YoungDiagram: rows must be positive and non-increasing");
        }
        prev = r;
    }
    const int n = lambda.n();
    if (n < 1 || n > 9) {
        throw std::invalid_argument("YoungDiagram: n must be in [1, 9]");
    }
}

[[nodiscard]] int factorial_int(int n) noexcept
{
    int f = 1;
    for (int k = 2; k <= n; ++k) {
        f *= k;
    }
    return f;
}

[[nodiscard]] std::pair<int, int> locate_label(const StandardTableau& T, int label)
{
    for (std::size_t r = 0; r < T.rows.size(); ++r) {
        for (std::size_t c = 0; c < T.rows[r].size(); ++c) {
            if (T.rows[r][c] == label) {
                return {static_cast<int>(r), static_cast<int>(c)};
            }
        }
    }
    throw std::invalid_argument("StandardTableau: label not found");
}

[[nodiscard]] std::vector<int> row_sequence(const StandardTableau& T, int n)
{
    std::vector<int> seq(static_cast<std::size_t>(n), 0);
    for (int label = 1; label <= n; ++label) {
        seq[static_cast<std::size_t>(label - 1)] = locate_label(T, label).first;
    }
    return seq;
}

void enumerate_rec(
    const YoungDiagram& lambda,
    std::vector<int>& filled,
    std::vector<int>& seq,
    int n,
    std::vector<std::vector<int>>& out)
{
    const int placed = static_cast<int>(seq.size());
    if (placed == n) {
        out.push_back(seq);
        return;
    }
    for (std::size_t r = 0; r < lambda.rows.size(); ++r) {
        if (filled[r] >= lambda.rows[r]) {
            continue;
        }
        if (r > 0 && filled[r - 1] <= filled[r]) {
            continue;
        }
        ++filled[r];
        seq.push_back(static_cast<int>(r));
        enumerate_rec(lambda, filled, seq, n, out);
        seq.pop_back();
        --filled[r];
    }
}

// --------------------------------------------------------------------------
// Sparse six-quark helpers
// --------------------------------------------------------------------------

struct QuarkDigits {
    std::array<int, 6> c{};
    std::array<int, 6> s{};
    std::array<int, 6> f{};
};

[[nodiscard]] QuarkDigits decode6(std::uint32_t key) noexcept
{
    const std::uint32_t L = key / static_cast<std::uint32_t>(kThreeQuarkCfsDim);
    const std::uint32_t R = key % static_cast<std::uint32_t>(kThreeQuarkCfsDim);
    QuarkDigits d;
    for (int half = 0; half < 2; ++half) {
        const std::uint32_t v = (half == 0) ? L : R;
        const int cidx = static_cast<int>(v / 64U);
        const int sidx = static_cast<int>((v / 8U) % 8U);
        const int fidx = static_cast<int>(v % 8U);
        const int base = 3 * half;
        d.c[static_cast<std::size_t>(base + 0)] = cidx / 9;
        d.c[static_cast<std::size_t>(base + 1)] = (cidx / 3) % 3;
        d.c[static_cast<std::size_t>(base + 2)] = cidx % 3;
        d.s[static_cast<std::size_t>(base + 0)] = (sidx >> 2) & 1;
        d.s[static_cast<std::size_t>(base + 1)] = (sidx >> 1) & 1;
        d.s[static_cast<std::size_t>(base + 2)] = sidx & 1;
        d.f[static_cast<std::size_t>(base + 0)] = (fidx >> 2) & 1;
        d.f[static_cast<std::size_t>(base + 1)] = (fidx >> 1) & 1;
        d.f[static_cast<std::size_t>(base + 2)] = fidx & 1;
    }
    return d;
}

[[nodiscard]] std::uint32_t encode6(const QuarkDigits& d) noexcept
{
    int idx[2] = {0, 0};
    for (int half = 0; half < 2; ++half) {
        const std::size_t b = static_cast<std::size_t>(3 * half);
        idx[half] = cfs_index(
            d.c[b], d.c[b + 1], d.c[b + 2],
            d.s[b], d.s[b + 1], d.s[b + 2],
            d.f[b], d.f[b + 1], d.f[b + 2]);
    }
    return static_cast<std::uint32_t>(idx[0]) * static_cast<std::uint32_t>(kThreeQuarkCfsDim)
        + static_cast<std::uint32_t>(idx[1]);
}

[[nodiscard]] std::uint32_t permute_key(std::uint32_t key, const Perm6& perm) noexcept
{
    const QuarkDigits old = decode6(key);
    QuarkDigits nw;
    for (std::size_t k = 0; k < 6; ++k) {
        const std::size_t t = static_cast<std::size_t>(perm[k]);
        nw.c[t] = old.c[k];
        nw.s[t] = old.s[k];
        nw.f[t] = old.f[k];
    }
    return encode6(nw);
}

[[nodiscard]] SixQuarkSparseState permute_state(const SixQuarkSparseState& psi, const Perm6& perm)
{
    SixQuarkSparseState out;
    out.reserve(psi.size());
    for (const auto& [key, v] : psi) {
        out[permute_key(key, perm)] += v;
    }
    return out;
}

[[nodiscard]] Perm6 identity6() noexcept
{
    return {0, 1, 2, 3, 4, 5};
}

[[nodiscard]] Perm6 transposition6(int i, int j) noexcept
{
    Perm6 p = identity6();
    p[static_cast<std::size_t>(i)] = j;
    p[static_cast<std::size_t>(j)] = i;
    return p;
}

[[nodiscard]] int perm_sign(const Perm6& p) noexcept
{
    int inv = 0;
    for (std::size_t a = 0; a < 6; ++a) {
        for (std::size_t b = a + 1; b < 6; ++b) {
            if (p[a] > p[b]) {
                ++inv;
            }
        }
    }
    return (inv % 2 == 0) ? +1 : -1;
}

void axpy(SixQuarkSparseState& acc, const SixQuarkSparseState& x, double a)
{
    for (const auto& [key, v] : x) {
        acc[key] += a * v;
    }
}

void prune(SixQuarkSparseState& s)
{
    for (auto it = s.begin(); it != s.end();) {
        if (std::abs(it->second) < kPrune) {
            it = s.erase(it);
        } else {
            ++it;
        }
    }
}

[[nodiscard]] double norm_of_diff(
    const SixQuarkSparseState& a, const SixQuarkSparseState& b, double sign_b)
{
    SixQuarkSparseState d = a;
    axpy(d, b, sign_b);
    double s = 0.0;
    for (const auto& [key, v] : d) {
        (void)key;
        s += v * v;
    }
    return std::sqrt(s);
}

/// 20 left-coset representatives of S6/(S3×S3), with sign.
[[nodiscard]] std::vector<std::pair<Perm6, int>> coset_representatives()
{
    std::vector<Perm6> reps;
    reps.push_back(identity6());
    // 9 single exchanges (i j), i ∈ {0,1,2}, j ∈ {3,4,5}
    for (int i = 0; i < 3; ++i) {
        for (int j = 3; j < 6; ++j) {
            reps.push_back(transposition6(i, j));
        }
    }
    // 9 double exchanges: x ∈ A stays, w ∈ B stays; the other two pairs are swapped.
    for (int x = 0; x < 3; ++x) {
        for (int w = 3; w < 6; ++w) {
            std::array<int, 2> a{};
            std::array<int, 2> b{};
            std::size_t na = 0;
            std::size_t nb = 0;
            for (int k = 0; k < 3; ++k) {
                if (k != x) {
                    a[na++] = k;
                }
            }
            for (int k = 3; k < 6; ++k) {
                if (k != w) {
                    b[nb++] = k;
                }
            }
            Perm6 p = identity6();
            p[static_cast<std::size_t>(a[0])] = b[0];
            p[static_cast<std::size_t>(b[0])] = a[0];
            p[static_cast<std::size_t>(a[1])] = b[1];
            p[static_cast<std::size_t>(b[1])] = a[1];
            reps.push_back(p);
        }
    }
    // Triple exchange (0 3)(1 4)(2 5)
    reps.push_back(Perm6{3, 4, 5, 0, 1, 2});

    std::vector<std::pair<Perm6, int>> out;
    out.reserve(reps.size());
    for (const auto& p : reps) {
        out.emplace_back(p, perm_sign(p));
    }
    return out;
}

// --------------------------------------------------------------------------
// Three-quark spin / isospin building blocks
// --------------------------------------------------------------------------

[[nodiscard]] HalfInteger half_m(int bit) noexcept
{
    return HalfInteger::from_twice(bit == 0 ? +1 : -1);
}

/// CG with explicit selection-rule guards (returns 0 instead of throwing).
[[nodiscard]] double safe_cg(
    HalfInteger j1, HalfInteger m1, HalfInteger j2, HalfInteger m2, HalfInteger J, HalfInteger M)
{
    if (m1.twice() + m2.twice() != M.twice()) {
        return 0.0;
    }
    if (std::abs(m1.twice()) > j1.twice() || std::abs(m2.twice()) > j2.twice()
        || std::abs(M.twice()) > J.twice()) {
        return 0.0;
    }
    if (((j1.twice() + m1.twice()) % 2) != 0 || ((j2.twice() + m2.twice()) % 2) != 0
        || ((J.twice() + M.twice()) % 2) != 0) {
        return 0.0;
    }
    if (!triangle_valid(j1, j2, J)) {
        return 0.0;
    }
    return clebsch_gordan(j1, m1, j2, m2, J, M);
}

/// |(s1 s2)S12, s3; J M⟩ in the 8-dim product basis idx = b0*4 + b1*2 + b2 (b=0 ↔ +1/2).
[[nodiscard]] std::array<double, 8> coupled_three_half(
    int two_S12, int two_J, int two_M)
{
    const HalfInteger half = HalfInteger::from_twice(1);
    const HalfInteger S12 = HalfInteger::from_twice(two_S12);
    const HalfInteger J = HalfInteger::from_twice(two_J);
    const HalfInteger M = HalfInteger::from_twice(two_M);
    std::array<double, 8> v{};
    for (int b0 = 0; b0 < 2; ++b0) {
        for (int b1 = 0; b1 < 2; ++b1) {
            const HalfInteger m01 =
                HalfInteger::from_twice(half_m(b0).twice() + half_m(b1).twice());
            const double c1 = safe_cg(half, half_m(b0), half, half_m(b1), S12, m01);
            if (c1 == 0.0) {
                continue;
            }
            for (int b2 = 0; b2 < 2; ++b2) {
                const double c2 = safe_cg(S12, m01, half, half_m(b2), J, M);
                v[static_cast<std::size_t>(b0 * 4 + b1 * 2 + b2)] += c1 * c2;
            }
        }
    }
    return v;
}

[[nodiscard]] int eps3(int a, int b, int c) noexcept
{
    if (a == b || b == c || a == c) {
        return 0;
    }
    // (a,b,c) is a permutation of (0,1,2): even iff cyclic.
    const int code = a * 9 + b * 3 + c;
    // cyclic: 012 (=5), 120 (=15), 201 (=19)
    return (code == 5 || code == 15 || code == 19) ? +1 : -1;
}

[[nodiscard]] ThreeQuarkCFSState build_baryon(
    const std::array<double, 8>& chi_a,
    const std::array<double, 8>& xi_a,
    const std::array<double, 8>* chi_b,
    const std::array<double, 8>* xi_b,
    double sf_norm,
    HalfInteger J,
    HalfInteger T)
{
    ThreeQuarkCFSState st;
    st.amp.assign(static_cast<std::size_t>(kThreeQuarkCfsDim), 0.0);
    st.J = J;
    st.T = T;
    const double inv_sqrt6 = 1.0 / std::sqrt(6.0);
    for (int c0 = 0; c0 < 3; ++c0) {
        for (int c1 = 0; c1 < 3; ++c1) {
            for (int c2 = 0; c2 < 3; ++c2) {
                const int e = eps3(c0, c1, c2);
                if (e == 0) {
                    continue;
                }
                for (int s = 0; s < 8; ++s) {
                    for (int f = 0; f < 8; ++f) {
                        double sf = chi_a[static_cast<std::size_t>(s)]
                            * xi_a[static_cast<std::size_t>(f)];
                        if (chi_b != nullptr && xi_b != nullptr) {
                            sf += (*chi_b)[static_cast<std::size_t>(s)]
                                * (*xi_b)[static_cast<std::size_t>(f)];
                        }
                        sf *= sf_norm;
                        if (std::abs(sf) < kPrune) {
                            continue;
                        }
                        const int idx = ((c0 * 3 + c1) * 3 + c2) * 64 + s * 8 + f;
                        st.amp[static_cast<std::size_t>(idx)] = e * inv_sqrt6 * sf;
                    }
                }
            }
        }
    }
    return st;
}

void require_half_projection(HalfInteger M, int max_two, const char* what)
{
    if (!M.is_half_odd() || std::abs(M.twice()) > max_two) {
        throw std::invalid_argument(what);
    }
}

void require_nn_channel(HalfInteger S, HalfInteger I)
{
    const bool s_ok = (S.twice() == 0 || S.twice() == 2);
    const bool i_ok = (I.twice() == 0 || I.twice() == 2);
    if (!s_ok || !i_ok) {
        throw std::invalid_argument("NN channel: S and I must be 0 or 1");
    }
}

}  // namespace

// ==========================================================================
// Symmetric group irreps
// ==========================================================================

int irrep_dimension(const YoungDiagram& lambda)
{
    validate_diagram(lambda);
    const int n = lambda.n();
    long long hooks = 1;
    for (std::size_t r = 0; r < lambda.rows.size(); ++r) {
        for (int c = 0; c < lambda.rows[r]; ++c) {
            int below = 0;
            for (std::size_t rr = r + 1; rr < lambda.rows.size(); ++rr) {
                if (lambda.rows[rr] > c) {
                    ++below;
                }
            }
            hooks *= static_cast<long long>(lambda.rows[r] - c - 1 + below + 1);
        }
    }
    return static_cast<int>(factorial_int(n) / hooks);
}

std::vector<StandardTableau> enumerate_standard_tableaux(const YoungDiagram& lambda)
{
    validate_diagram(lambda);
    const int n = lambda.n();
    std::vector<int> filled(lambda.rows.size(), 0);
    std::vector<int> seq;
    std::vector<std::vector<int>> seqs;
    enumerate_rec(lambda, filled, seq, n, seqs);
    std::sort(seqs.begin(), seqs.end());

    std::vector<StandardTableau> out;
    out.reserve(seqs.size());
    for (const auto& s : seqs) {
        StandardTableau T;
        T.rows.assign(lambda.rows.size(), {});
        for (int label = 1; label <= n; ++label) {
            T.rows[static_cast<std::size_t>(s[static_cast<std::size_t>(label - 1)])]
                .push_back(label);
        }
        out.push_back(std::move(T));
    }
    return out;
}

int axial_distance(const StandardTableau& T, int i)
{
    const auto [r0, c0] = locate_label(T, i);
    const auto [r1, c1] = locate_label(T, i + 1);
    return (c1 - r1) - (c0 - r0);
}

std::vector<std::vector<SignedRadical>> yamanouchi_adjacent_transposition(
    const YoungDiagram& lambda, int i)
{
    validate_diagram(lambda);
    const int n = lambda.n();
    if (i < 1 || i > n - 1) {
        throw std::invalid_argument("yamanouchi_adjacent_transposition: i out of range");
    }
    const auto tabs = enumerate_standard_tableaux(lambda);
    const std::size_t dim = tabs.size();

    std::vector<std::vector<int>> seqs;
    seqs.reserve(dim);
    for (const auto& T : tabs) {
        seqs.push_back(row_sequence(T, n));
    }

    std::vector<std::vector<SignedRadical>> M(dim, std::vector<SignedRadical>(dim));
    for (std::size_t a = 0; a < dim; ++a) {
        const int d = axial_distance(tabs[a], i);
        M[a][a] = SignedRadical::from_rational(Rational{1, d});
        if (d == 1 || d == -1) {
            continue;
        }
        std::vector<int> sp = seqs[a];
        std::swap(sp[static_cast<std::size_t>(i - 1)], sp[static_cast<std::size_t>(i)]);
        const auto it = std::lower_bound(seqs.begin(), seqs.end(), sp);
        if (it == seqs.end() || *it != sp) {
            throw std::logic_error("yamanouchi_adjacent_transposition: partner tableau missing");
        }
        const std::size_t b = static_cast<std::size_t>(it - seqs.begin());
        const std::int64_t d2 = static_cast<std::int64_t>(d) * d;
        M[b][a] = SignedRadical::from_signed_radicand(+1, Rational{d2 - 1, d2});
    }
    return M;
}

std::vector<std::vector<double>> yamanouchi_permutation_matrix(
    const YoungDiagram& lambda, const std::vector<int>& perm)
{
    validate_diagram(lambda);
    const int n = lambda.n();
    if (static_cast<int>(perm.size()) != n) {
        throw std::invalid_argument("yamanouchi_permutation_matrix: perm size != n");
    }
    {
        std::vector<char> seen(static_cast<std::size_t>(n), 0);
        for (const int v : perm) {
            if (v < 0 || v >= n || seen[static_cast<std::size_t>(v)] != 0) {
                throw std::invalid_argument(
                    "yamanouchi_permutation_matrix: not a 0-based permutation");
            }
            seen[static_cast<std::size_t>(v)] = 1;
        }
    }

    // π = σ_m ∘ s_{k_m} ∘ … ∘ s_{k_1}, σ_m = id, by removing descents: σ_{t} = σ_{t+1} ∘ s_{k_{t+1}}.
    std::vector<int> sigma = perm;
    std::vector<int> ks;  // 0-based positions k (swap k, k+1) in the order removed
    for (;;) {
        bool found = false;
        for (int k = 0; k + 1 < n; ++k) {
            if (sigma[static_cast<std::size_t>(k)] > sigma[static_cast<std::size_t>(k + 1)]) {
                std::swap(sigma[static_cast<std::size_t>(k)], sigma[static_cast<std::size_t>(k + 1)]);
                ks.push_back(k);
                found = true;
                break;
            }
        }
        if (!found) {
            break;
        }
    }

    const std::size_t dim = static_cast<std::size_t>(irrep_dimension(lambda));
    std::vector<std::vector<double>> G(dim, std::vector<double>(dim, 0.0));
    for (std::size_t a = 0; a < dim; ++a) {
        G[a][a] = 1.0;
    }

    // Γ(π) = Γ(s_{k_m}) … Γ(s_{k_1}); multiply from the right in order k_m … k_1.
    for (auto it = ks.rbegin(); it != ks.rend(); ++it) {
        const auto S = yamanouchi_adjacent_transposition(lambda, *it + 1);
        std::vector<std::vector<double>> Sd(dim, std::vector<double>(dim, 0.0));
        for (std::size_t a = 0; a < dim; ++a) {
            for (std::size_t b = 0; b < dim; ++b) {
                Sd[a][b] = S[a][b].to_double();
            }
        }
        std::vector<std::vector<double>> next(dim, std::vector<double>(dim, 0.0));
        for (std::size_t a = 0; a < dim; ++a) {
            for (std::size_t k = 0; k < dim; ++k) {
                const double g = G[a][k];
                if (g == 0.0) {
                    continue;
                }
                for (std::size_t b = 0; b < dim; ++b) {
                    if (Sd[k][b] != 0.0) {
                        next[a][b] += g * Sd[k][b];
                    }
                }
            }
        }
        G = std::move(next);
    }
    return G;
}

// ==========================================================================
// Three-quark states
// ==========================================================================

ThreeQuarkCFSState nucleon_cfs_state(HalfInteger M_J, HalfInteger M_T)
{
    require_half_projection(M_J, 1, "nucleon_cfs_state: M_J must be ±1/2");
    require_half_projection(M_T, 1, "nucleon_cfs_state: M_T must be ±1/2");
    const auto chi_rho = coupled_three_half(0, 1, M_J.twice());
    const auto chi_lam = coupled_three_half(2, 1, M_J.twice());
    const auto xi_rho = coupled_three_half(0, 1, M_T.twice());
    const auto xi_lam = coupled_three_half(2, 1, M_T.twice());
    return build_baryon(
        chi_rho, xi_rho, &chi_lam, &xi_lam, 1.0 / std::sqrt(2.0),
        HalfInteger::from_twice(1), HalfInteger::from_twice(1));
}

ThreeQuarkCFSState delta_cfs_state(HalfInteger M_J, HalfInteger M_T)
{
    require_half_projection(M_J, 3, "delta_cfs_state: |M_J| must be 1/2 or 3/2");
    require_half_projection(M_T, 3, "delta_cfs_state: |M_T| must be 1/2 or 3/2");
    const auto chi = coupled_three_half(2, 3, M_J.twice());
    const auto xi = coupled_three_half(2, 3, M_T.twice());
    return build_baryon(
        chi, xi, nullptr, nullptr, 1.0,
        HalfInteger::from_twice(3), HalfInteger::from_twice(3));
}

std::vector<double> apply_quark_permutation_cfs(const std::vector<double>& amp, int i, int j)
{
    if (static_cast<int>(amp.size()) != kThreeQuarkCfsDim) {
        throw std::invalid_argument("apply_quark_permutation_cfs: size must be 1728");
    }
    if (i < 0 || i > 2 || j < 0 || j > 2) {
        throw std::invalid_argument("apply_quark_permutation_cfs: quark index out of range");
    }
    if (i == j) {
        return amp;
    }
    std::vector<double> out(amp.size(), 0.0);
    for (int idx = 0; idx < kThreeQuarkCfsDim; ++idx) {
        const double v = amp[static_cast<std::size_t>(idx)];
        if (v == 0.0) {
            continue;
        }
        const int cidx = idx / 64;
        const int sidx = (idx / 8) % 8;
        const int fidx = idx % 8;
        std::array<int, 3> c = {cidx / 9, (cidx / 3) % 3, cidx % 3};
        std::array<int, 3> s = {(sidx >> 2) & 1, (sidx >> 1) & 1, sidx & 1};
        std::array<int, 3> f = {(fidx >> 2) & 1, (fidx >> 1) & 1, fidx & 1};
        std::swap(c[static_cast<std::size_t>(i)], c[static_cast<std::size_t>(j)]);
        std::swap(s[static_cast<std::size_t>(i)], s[static_cast<std::size_t>(j)]);
        std::swap(f[static_cast<std::size_t>(i)], f[static_cast<std::size_t>(j)]);
        const int nidx = cfs_index(c[0], c[1], c[2], s[0], s[1], s[2], f[0], f[1], f[2]);
        out[static_cast<std::size_t>(nidx)] += v;
    }
    return out;
}

// ==========================================================================
// Six-quark NN states
// ==========================================================================

SixQuarkSparseState build_nn_state(HalfInteger S, HalfInteger I)
{
    require_nn_channel(S, I);
    const HalfInteger half = HalfInteger::from_twice(1);

    std::array<std::array<ThreeQuarkCFSState, 2>, 2> nuc;  // [spin bit][isospin bit]
    for (int sb = 0; sb < 2; ++sb) {
        for (int fb = 0; fb < 2; ++fb) {
            nuc[static_cast<std::size_t>(sb)][static_cast<std::size_t>(fb)] =
                nucleon_cfs_state(half_m(sb), half_m(fb));
        }
    }

    SixQuarkSparseState psi;
    for (int s1 = 0; s1 < 2; ++s1) {
        for (int s2 = 0; s2 < 2; ++s2) {
            const double cs = safe_cg(half, half_m(s1), half, half_m(s2), S, S);
            if (cs == 0.0) {
                continue;
            }
            for (int f1 = 0; f1 < 2; ++f1) {
                for (int f2 = 0; f2 < 2; ++f2) {
                    const double ci = safe_cg(half, half_m(f1), half, half_m(f2), I, I);
                    if (ci == 0.0) {
                        continue;
                    }
                    const auto& left = nuc[static_cast<std::size_t>(s1)][static_cast<std::size_t>(f1)];
                    const auto& right = nuc[static_cast<std::size_t>(s2)][static_cast<std::size_t>(f2)];
                    for (int L = 0; L < kThreeQuarkCfsDim; ++L) {
                        const double a = left.amp[static_cast<std::size_t>(L)];
                        if (a == 0.0) {
                            continue;
                        }
                        for (int R = 0; R < kThreeQuarkCfsDim; ++R) {
                            const double b = right.amp[static_cast<std::size_t>(R)];
                            if (b == 0.0) {
                                continue;
                            }
                            const std::uint32_t key =
                                static_cast<std::uint32_t>(L)
                                    * static_cast<std::uint32_t>(kThreeQuarkCfsDim)
                                + static_cast<std::uint32_t>(R);
                            psi[key] += cs * ci * a * b;
                        }
                    }
                }
            }
        }
    }
    prune(psi);
    return psi;
}

SixQuarkSparseState apply_six_quark_permutation_cfs(
    const SixQuarkSparseState& psi, const std::vector<int>& perm)
{
    if (perm.size() != 6) {
        throw std::invalid_argument("apply_six_quark_permutation_cfs: perm size must be 6");
    }
    Perm6 p{};
    std::array<bool, 6> seen{};
    for (std::size_t k = 0; k < 6; ++k) {
        const int v = perm[k];
        if (v < 0 || v > 5 || seen[static_cast<std::size_t>(v)]) {
            throw std::invalid_argument("apply_six_quark_permutation_cfs: invalid permutation");
        }
        seen[static_cast<std::size_t>(v)] = true;
        p[k] = v;
    }
    return permute_state(psi, p);
}

double six_quark_dot(const SixQuarkSparseState& a, const SixQuarkSparseState& b)
{
    const SixQuarkSparseState& small = (a.size() <= b.size()) ? a : b;
    const SixQuarkSparseState& large = (a.size() <= b.size()) ? b : a;
    double s = 0.0;
    for (const auto& [key, v] : small) {
        const auto it = large.find(key);
        if (it != large.end()) {
            s += v * it->second;
        }
    }
    return s;
}

SixQuarkSparseState apply_inter_cluster_antisymmetrizer(const SixQuarkSparseState& psi)
{
    static const auto reps = coset_representatives();
    SixQuarkSparseState out;
    for (const auto& [p, sgn] : reps) {
        axpy(out, permute_state(psi, p), static_cast<double>(sgn) / 20.0);
    }
    prune(out);
    return out;
}

double six_quark_P36_cfs_expectation(HalfInteger S, HalfInteger I)
{
    const auto psi = build_nn_state(S, I);
    const auto p = permute_state(psi, transposition6(2, 5));
    return six_quark_dot(psi, p);
}

double six_quark_antisymmetrizer_norm(HalfInteger S, HalfInteger I)
{
    const auto psi = build_nn_state(S, I);
    return six_quark_dot(psi, apply_inter_cluster_antisymmetrizer(psi));
}

double six_quark_inter_antisymmetrizer_idempotency_error(HalfInteger S, HalfInteger I)
{
    const auto psi = build_nn_state(S, I);
    double err = 0.0;

    // Internal (cluster) antisymmetry of ψ: (1 + P) ψ = 0 for P ∈ S3 × S3.
    const std::array<std::pair<int, int>, 6> internal = {
        {{0, 1}, {0, 2}, {1, 2}, {3, 4}, {3, 5}, {4, 5}}};
    for (const auto& [a, b] : internal) {
        err = std::max(err, norm_of_diff(psi, permute_state(psi, transposition6(a, b)), +1.0));
    }

    const auto phi = apply_inter_cluster_antisymmetrizer(psi);

    // A² ψ = A Φ must equal Φ.
    const auto phi2 = apply_inter_cluster_antisymmetrizer(phi);
    err = std::max(err, norm_of_diff(phi2, phi, -1.0));

    // Φ lies in the totally antisymmetric subspace: (1 + P_{k,k+1}) Φ = 0.
    for (int k = 0; k < 5; ++k) {
        err = std::max(err, norm_of_diff(phi, permute_state(phi, transposition6(k, k + 1)), +1.0));
    }
    return err;
}

std::vector<double> apply_P36_cfs_two_baryon(
    const std::vector<double>& left1728, const std::vector<double>& right1728)
{
    if (static_cast<int>(left1728.size()) != kThreeQuarkCfsDim
        || static_cast<int>(right1728.size()) != kThreeQuarkCfsDim) {
        throw std::invalid_argument("apply_P36_cfs_two_baryon: both vectors must have size 1728");
    }
    const Perm6 p36 = transposition6(2, 5);
    std::vector<double> out(
        static_cast<std::size_t>(kThreeQuarkCfsDim) * static_cast<std::size_t>(kThreeQuarkCfsDim),
        0.0);
    for (int L = 0; L < kThreeQuarkCfsDim; ++L) {
        const double a = left1728[static_cast<std::size_t>(L)];
        if (a == 0.0) {
            continue;
        }
        for (int R = 0; R < kThreeQuarkCfsDim; ++R) {
            const double b = right1728[static_cast<std::size_t>(R)];
            if (b == 0.0) {
                continue;
            }
            const std::uint32_t key =
                static_cast<std::uint32_t>(L) * static_cast<std::uint32_t>(kThreeQuarkCfsDim)
                + static_cast<std::uint32_t>(R);
            out[permute_key(key, p36)] += a * b;
        }
    }
    return out;
}

}  // namespace mosaiq::wigner
