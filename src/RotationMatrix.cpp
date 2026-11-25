#include "mosaiq/wigner/RotationMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace mosaiq::wigner {
namespace {

[[nodiscard]] long double factorial_ld(int n)
{
    return std::tgammal(static_cast<long double>(n) + 1.0L);
}

[[nodiscard]] long double binomial_ld(int n, int k)
{
    return factorial_ld(n) / (factorial_ld(k) * factorial_ld(n - k));
}

[[nodiscard]] long double parity_ld(int n) noexcept
{
    return (n % 2 == 0) ? 1.0L : -1.0L;
}

[[nodiscard]] std::complex<long double> imaginary_power(int power) noexcept
{
    switch (((power % 4) + 4) % 4) {
    case 0:
        return {1.0L, 0.0L};
    case 1:
        return {0.0L, 1.0L};
    case 2:
        return {-1.0L, 0.0L};
    default:
        return {0.0L, -1.0L};
    }
}

[[nodiscard]] double wigner_small_d(int two_j, int two_mp, int two_m, double beta)
{
    // d^j_{m'm}(β) with twice-integers (Wigner formula).
    if (std::abs(two_mp) > two_j || std::abs(two_m) > two_j) {
        return 0.0;
    }
    if (((two_j + two_mp) % 2) != 0 || ((two_j + two_m) % 2) != 0) {
        return 0.0;
    }

    auto H = [](int two) -> int { return two / 2; };

    const long double cos_h = std::cos(static_cast<long double>(0.5 * beta));
    const long double sin_h = std::sin(static_cast<long double>(0.5 * beta));
    const long double norm = std::sqrt(
        factorial_ld(H(two_j + two_mp)) * factorial_ld(H(two_j - two_mp))
        * factorial_ld(H(two_j + two_m)) * factorial_ld(H(two_j - two_m)));

    long double sum = 0.0L;
    const int k_lo = std::max(0, H(two_mp - two_m));
    const int k_hi = std::min(H(two_j + two_m), H(two_j - two_mp));
    for (int k = k_lo; k <= k_hi; ++k) {
        const int a = k;
        const int b = H(two_j + two_m) - k;
        const int c = H(two_j - two_mp) - k;
        const int d = k + H(two_mp - two_m);
        if (b < 0 || c < 0 || d < 0) {
            continue;
        }
        const int cos_pow = H(two_j + two_m) + H(two_j - two_mp) - 2 * k;
        const int sin_pow = H(two_mp - two_m) + 2 * k;
        sum += parity_ld(k) * std::pow(cos_h, cos_pow) * std::pow(sin_h, sin_pow)
            / (factorial_ld(a) * factorial_ld(b) * factorial_ld(c) * factorial_ld(d));
    }
    return static_cast<double>(norm * sum);
}

}  // namespace

Mat3d mat3_identity()
{
    return {{
        {{1.0, 0.0, 0.0}},
        {{0.0, 1.0, 0.0}},
        {{0.0, 0.0, 1.0}},
    }};
}

Mat3d mat3_transpose(const Mat3d& A)
{
    Mat3d T{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            T[i][j] = A[j][i];
        }
    }
    return T;
}

Mat3d mat3_mul(const Mat3d& A, const Mat3d& B)
{
    Mat3d C{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
        }
    }
    return C;
}

double mat3_det(const Mat3d& A)
{
    return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}

Mat3d mat3_inverse(const Mat3d& A)
{
    const double det = mat3_det(A);
    if (std::abs(det) < 1e-18) {
        throw std::runtime_error("mat3_inverse: singular matrix");
    }
    Mat3d inv{};
    inv[0][0] = (A[1][1] * A[2][2] - A[1][2] * A[2][1]) / det;
    inv[0][1] = (A[0][2] * A[2][1] - A[0][1] * A[2][2]) / det;
    inv[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) / det;
    inv[1][0] = (A[1][2] * A[2][0] - A[1][0] * A[2][2]) / det;
    inv[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) / det;
    inv[1][2] = (A[0][2] * A[1][0] - A[0][0] * A[1][2]) / det;
    inv[2][0] = (A[1][0] * A[2][1] - A[1][1] * A[2][0]) / det;
    inv[2][1] = (A[0][1] * A[2][0] - A[0][0] * A[2][1]) / det;
    inv[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) / det;
    return inv;
}

double mat3_frobenius(const Mat3d& A)
{
    double s = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            s += A[i][j] * A[i][j];
        }
    }
    return std::sqrt(s);
}

bool is_orthogonal(const Mat3d& R, double tol)
{
    const Mat3d RtR = mat3_mul(mat3_transpose(R), R);
    const Mat3d I = mat3_identity();
    Mat3d D{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            D[i][j] = RtR[i][j] - I[i][j];
        }
    }
    return mat3_frobenius(D) < tol;
}

EulerZYZ so3_to_euler_zyz(const Mat3d& R)
{
    // R = Rz(α) Ry(β) Rz(γ)
    EulerZYZ e{};
    const double beta = std::atan2(
        std::sqrt(R[2][0] * R[2][0] + R[2][1] * R[2][1]), R[2][2]);
    e.beta = beta;
    constexpr double eps = 1e-12;
    if (std::abs(beta) < eps) {
        e.alpha = 0.0;
        e.gamma = std::atan2(-R[0][1], R[0][0]);
    } else if (std::abs(beta - std::numbers::pi) < eps) {
        e.alpha = 0.0;
        e.gamma = std::atan2(R[0][1], -R[0][0]);
    } else {
        e.alpha = std::atan2(R[1][2], R[0][2]);
        e.gamma = std::atan2(R[2][1], -R[2][0]);
    }
    return e;
}

std::vector<std::complex<double>> complex_wigner_D(
    HalfInteger j, const Mat3d& R_prop_cart, bool improper)
{
    if (!is_orthogonal(R_prop_cart)) {
        throw std::invalid_argument("complex_wigner_D: R not orthogonal");
    }
    Mat3d R = R_prop_cart;
    double det = mat3_det(R);
    if (std::abs(std::abs(det) - 1.0) > 1e-8) {
        throw std::invalid_argument("complex_wigner_D: |det R| != 1");
    }
    if (det < 0.0) {
        // Force proper part
        for (int i = 0; i < 3; ++i) {
            for (int jcol = 0; jcol < 3; ++jcol) {
                R[i][jcol] = -R[i][jcol];
            }
        }
        det = 1.0;
    }

    const EulerZYZ e = so3_to_euler_zyz(R);
    const int two_j = j.twice();
    const int dim = two_j + 1;
    std::vector<std::complex<double>> D(static_cast<std::size_t>(dim * dim));

    for (int two_mp = -two_j; two_mp <= two_j; two_mp += 2) {
        for (int two_m = -two_j; two_m <= two_j; two_m += 2) {
            const int ip = (two_mp + two_j) / 2;
            const int im = (two_m + two_j) / 2;
            const double d = wigner_small_d(two_j, two_mp, two_m, e.beta);
            const double mp = 0.5 * two_mp;
            const double m = 0.5 * two_m;
            D[static_cast<std::size_t>(ip * dim + im)] =
                std::exp(std::complex<double>{0.0, -mp * e.alpha})
                * d
                * std::exp(std::complex<double>{0.0, -m * e.gamma});
        }
    }

    if (improper && j.is_integer()) {
        const double parity = (j.twice() / 2) % 2 == 0 ? 1.0 : -1.0;
        for (auto& z : D) {
            z *= parity;
        }
    }
    return D;
}

std::vector<double> real_spherical_harmonic_rotation(int l, const Mat3d& R_cart)
{
    if (l < 0) {
        throw std::invalid_argument("real_spherical_harmonic_rotation: l < 0");
    }
    if (!is_orthogonal(R_cart)) {
        throw std::invalid_argument("real_spherical_harmonic_rotation: R not orthogonal");
    }

    const int dim = 2 * l + 1;
    if (l == 0) {
        return std::vector<double>{1.0};
    }

    // Solve S_lm(R^T r_p) = Σ_{m'} D_{m'm} S_{l m'}(r_p) by collocation (local m+l index).
    const Mat3d Rt = mat3_transpose(R_cart);
    const int npts = 3 * dim + 8;
    std::vector<Vec3d> pts(static_cast<std::size_t>(npts));
    for (int i = 0; i < npts; ++i) {
        const double z = 1.0 - 2.0 * (i + 0.5) / static_cast<double>(npts);
        const double rxy = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double phi = (3.0 - std::sqrt(5.0)) * std::numbers::pi * (i + 1);
        const double rad = 0.85 + 0.3 * ((i % 7) / 6.0);
        pts[static_cast<std::size_t>(i)] = {
            rad * rxy * std::cos(phi), rad * rxy * std::sin(phi), rad * z};
    }

    std::vector<double> A(static_cast<std::size_t>(npts * dim));
    for (int p = 0; p < npts; ++p) {
        for (int mp = -l; mp <= l; ++mp) {
            A[static_cast<std::size_t>(p * dim + lm_local_index(l, mp))] =
                real_solid_harmonic(l, mp, pts[static_cast<std::size_t>(p)]);
        }
    }

    std::vector<double> N(static_cast<std::size_t>(dim * dim), 0.0);
    for (int i = 0; i < dim; ++i) {
        for (int j = i; j < dim; ++j) {
            double s = 0.0;
            for (int p = 0; p < npts; ++p) {
                s += A[static_cast<std::size_t>(p * dim + i)]
                    * A[static_cast<std::size_t>(p * dim + j)];
            }
            N[static_cast<std::size_t>(i * dim + j)] = s;
            N[static_cast<std::size_t>(j * dim + i)] = s;
        }
    }

    auto solve = [dim](std::vector<double> M, std::vector<double> b) {
        for (int k = 0; k < dim; ++k) {
            int piv = k;
            double best = std::abs(M[static_cast<std::size_t>(k * dim + k)]);
            for (int i = k + 1; i < dim; ++i) {
                const double v = std::abs(M[static_cast<std::size_t>(i * dim + k)]);
                if (v > best) {
                    best = v;
                    piv = i;
                }
            }
            if (best < 1e-18) {
                throw std::runtime_error("real_spherical_harmonic_rotation: singular");
            }
            if (piv != k) {
                for (int j = 0; j < dim; ++j) {
                    std::swap(
                        M[static_cast<std::size_t>(k * dim + j)],
                        M[static_cast<std::size_t>(piv * dim + j)]);
                }
                std::swap(b[static_cast<std::size_t>(k)], b[static_cast<std::size_t>(piv)]);
            }
            const double diag = M[static_cast<std::size_t>(k * dim + k)];
            for (int i = k + 1; i < dim; ++i) {
                const double f = M[static_cast<std::size_t>(i * dim + k)] / diag;
                for (int j = k; j < dim; ++j) {
                    M[static_cast<std::size_t>(i * dim + j)] -=
                        f * M[static_cast<std::size_t>(k * dim + j)];
                }
                b[static_cast<std::size_t>(i)] -= f * b[static_cast<std::size_t>(k)];
            }
        }
        std::vector<double> x(static_cast<std::size_t>(dim));
        for (int i = dim - 1; i >= 0; --i) {
            double s = b[static_cast<std::size_t>(i)];
            for (int j = i + 1; j < dim; ++j) {
                s -= M[static_cast<std::size_t>(i * dim + j)] * x[static_cast<std::size_t>(j)];
            }
            x[static_cast<std::size_t>(i)] = s / M[static_cast<std::size_t>(i * dim + i)];
        }
        return x;
    };

    std::vector<double> D(static_cast<std::size_t>(dim * dim));
    for (int m = -l; m <= l; ++m) {
        std::vector<double> rhs(static_cast<std::size_t>(npts));
        for (int p = 0; p < npts; ++p) {
            const auto& r = pts[static_cast<std::size_t>(p)];
            const Vec3d Rt_r{
                Rt[0][0] * r[0] + Rt[0][1] * r[1] + Rt[0][2] * r[2],
                Rt[1][0] * r[0] + Rt[1][1] * r[1] + Rt[1][2] * r[2],
                Rt[2][0] * r[0] + Rt[2][1] * r[1] + Rt[2][2] * r[2],
            };
            rhs[static_cast<std::size_t>(p)] = real_solid_harmonic(l, m, Rt_r);
        }
        std::vector<double> Atb(static_cast<std::size_t>(dim), 0.0);
        for (int i = 0; i < dim; ++i) {
            double s = 0.0;
            for (int p = 0; p < npts; ++p) {
                s += A[static_cast<std::size_t>(p * dim + i)]
                    * rhs[static_cast<std::size_t>(p)];
            }
            Atb[static_cast<std::size_t>(i)] = s;
        }
        const auto col = solve(N, Atb);
        for (int mp = -l; mp <= l; ++mp) {
            D[static_cast<std::size_t>(
                lm_local_index(l, mp) * dim + lm_local_index(l, m))] =
                col[static_cast<std::size_t>(lm_local_index(l, mp))];
        }
    }
    return D;
}

namespace {

struct MonoTerm {
    int a{0};
    int b{0};
    int c{0};
    double coeff{0.0};
};

[[nodiscard]] const std::vector<MonoTerm>& solid_harmonic_terms(int l, int m)
{
    static std::vector<std::vector<MonoTerm>> cache;
    static bool ready = false;
    if (!ready) {
        cache.resize(13 * 27);  // l=0..12, m=-l..l packed by lm_index
        for (int ll = 0; ll <= 12; ++ll) {
            for (int mm = -ll; mm <= ll; ++mm) {
                const int magnetic = std::abs(mm);
                const long double normalization = std::sqrt(
                    static_cast<long double>(2 * ll + 1)
                    / (4.0L * std::numbers::pi_v<long double>)
                    * factorial_ld(ll - magnetic) / factorial_ld(ll + magnetic));

                using Key = std::array<int, 3>;
                std::map<Key, std::complex<long double>> complex_coefficients;
                for (int k = 0; k <= (ll - magnetic) / 2; ++k) {
                    const long double legendre =
                        parity_ld(magnetic + k) * factorial_ld(2 * ll - 2 * k)
                        / (std::pow(2.0L, ll) * factorial_ld(k) * factorial_ld(ll - k)
                           * factorial_ld(ll - magnetic - 2 * k));
                    const int z_base = ll - magnetic - 2 * k;
                    for (int y_power = 0; y_power <= magnetic; ++y_power) {
                        const int x_power = magnetic - y_power;
                        const auto azimuthal =
                            binomial_ld(magnetic, y_power) * imaginary_power(y_power);
                        for (int x_pairs = 0; x_pairs <= k; ++x_pairs) {
                            for (int y_pairs = 0; y_pairs <= k - x_pairs; ++y_pairs) {
                                const int z_pairs = k - x_pairs - y_pairs;
                                const long double multinomial =
                                    factorial_ld(k)
                                    / (factorial_ld(x_pairs) * factorial_ld(y_pairs)
                                       * factorial_ld(z_pairs));
                                const Key index{
                                    x_power + 2 * x_pairs,
                                    y_power + 2 * y_pairs,
                                    z_base + 2 * z_pairs,
                                };
                                complex_coefficients[index] +=
                                    normalization * legendre * multinomial * azimuthal;
                            }
                        }
                    }
                }
                const long double tesseral_phase =
                    magnetic == 0 ? 1.0L : std::sqrt(2.0L) * parity_ld(magnetic);
                auto& terms = cache[static_cast<std::size_t>(lm_index(ll, mm))];
                for (const auto& [index, coefficient] : complex_coefficients) {
                    const long double real_coefficient =
                        mm == 0 ? coefficient.real()
                                : tesseral_phase
                            * (mm > 0 ? coefficient.real() : coefficient.imag());
                    if (std::abs(real_coefficient) > 1.0e-18L) {
                        terms.push_back(MonoTerm{
                            index[0], index[1], index[2],
                            static_cast<double>(real_coefficient)});
                    }
                }
            }
        }
        ready = true;
    }
    return cache[static_cast<std::size_t>(lm_index(l, m))];
}

}  // namespace

double real_solid_harmonic(int l, int m, const Vec3d& r)
{
    // Match MosaiQ-Keldysh SphericalTransformation.cpp exactly.
    if (l < 0 || l > 12 || std::abs(m) > l) {
        throw std::invalid_argument("real_solid_harmonic: invalid (l,m)");
    }
    double value = 0.0;
    for (const auto& term : solid_harmonic_terms(l, m)) {
        double mono = term.coeff;
        for (int i = 0; i < term.a; ++i) {
            mono *= r[0];
        }
        for (int i = 0; i < term.b; ++i) {
            mono *= r[1];
        }
        for (int i = 0; i < term.c; ++i) {
            mono *= r[2];
        }
        value += mono;
    }
    return value;
}

}  // namespace mosaiq::wigner
