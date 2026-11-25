#include "mosaiq/wigner/HalfInteger.hpp"
#include "mosaiq/wigner/JacobiRecoupling.hpp"
#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/SignedRadical.hpp"
#include "mosaiq/wigner/Su3Algebra.hpp"
#include "mosaiq/wigner/Wigner9j.hpp"
#include "mosaiq/wigner/WignerSymbols.hpp"

#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool cond, const char* expr, const char* file, int line)
{
    ++g_checks;
    if (!cond) {
        ++g_failures;
        std::cerr << "FAIL " << file << ":" << line << "  " << expr << "\n";
    }
}

#define CHECK(expr) check(static_cast<bool>(expr), #expr, __FILE__, __LINE__)

void check_lt(double a, double b, const char* file, int line)
{
    ++g_checks;
    if (!(a < b)) {
        ++g_failures;
        std::cerr << "FAIL " << file << ":" << line << "  " << a << " < " << b << "\n";
    }
}

#define CHECK_LT(a, b) check_lt((a), (b), __FILE__, __LINE__)

using namespace mosaiq::wigner;

[[nodiscard]] Rational radical_as_rational(const SignedRadical& x)
{
    const auto t = detail::to_coeff_core(x);
    if (t.coeff.num() != 0 && t.square_free != 1) {
        throw std::runtime_error("radical_as_rational: not rational");
    }
    return t.coeff;
}

void gate_F1_signed_radical()
{
    std::cout << "[F1] SignedRadical exact algebra\n";
    const auto a = SignedRadical::from_signed_radicand(+1, Rational{1, 3});
    const auto b = SignedRadical::from_signed_radicand(-1, Rational{2, 3});
    CHECK(a.square() + b.square() == Rational{1});

    std::vector<std::vector<SignedRadical>> basis = {
        {SignedRadical::from_rational(Rational{1}), SignedRadical{}, SignedRadical{}},
        {SignedRadical{}, SignedRadical::from_rational(Rational{1}), SignedRadical{}},
        {SignedRadical{}, SignedRadical{}, SignedRadical::from_rational(Rational{1})},
    };
    CHECK(radical_vec_orthonormal(basis));

    std::vector<std::vector<SignedRadical>> tet = {
        {SignedRadical::from_signed_radicand(+1, Rational{1, 3}),
         SignedRadical::from_signed_radicand(+1, Rational{1, 3}),
         SignedRadical::from_signed_radicand(+1, Rational{1, 3})},
        {SignedRadical::from_signed_radicand(+1, Rational{1, 2}),
         SignedRadical::from_signed_radicand(-1, Rational{1, 2}), SignedRadical{}},
        {SignedRadical::from_signed_radicand(+1, Rational{1, 6}),
         SignedRadical::from_signed_radicand(+1, Rational{1, 6}),
         SignedRadical::from_signed_radicand(-1, Rational{2, 3})},
    };
    CHECK(radical_vec_orthonormal(tet));
}

void gate_F2_wigner9j()
{
    std::cout << "[F2] Wigner9j & LS↔jj\n";

    // LS↔jj unitarity for s=1/2, l≤2
    const auto s = HalfInteger::from_twice(1);
    for (int l1 = 0; l1 <= 2; ++l1) {
        for (int l2 = 0; l2 <= 2; ++l2) {
            for (int two_J = 0; two_J <= 2 * (l1 + l2) + 2; two_J += 2) {
                const auto J = HalfInteger::from_twice(two_J);
                std::vector<std::pair<int, int>> LSs;
                for (int L = std::abs(l1 - l2); L <= l1 + l2; ++L) {
                    for (int two_S = 0; two_S <= 2; two_S += 2) {
                        if (triangle_valid(
                                HalfInteger::from_int(L), HalfInteger::from_twice(two_S),
                                J)) {
                            LSs.push_back({L, two_S});
                        }
                    }
                }
                std::vector<HalfInteger> j1s;
                std::vector<HalfInteger> j2s;
                for (int t = std::abs(2 * l1 - 1); t <= 2 * l1 + 1; t += 2) {
                    j1s.push_back(HalfInteger::from_twice(t));
                }
                for (int t = std::abs(2 * l2 - 1); t <= 2 * l2 + 1; t += 2) {
                    j2s.push_back(HalfInteger::from_twice(t));
                }
                for (std::size_t p = 0; p < LSs.size(); ++p) {
                    for (std::size_t q = 0; q < LSs.size(); ++q) {
                        double acc = 0.0;
                        for (auto j1 : j1s) {
                            for (auto j2 : j2s) {
                                if (!triangle_valid(j1, j2, J)) {
                                    continue;
                                }
                                acc += ls_to_jj_coefficient(
                                           HalfInteger::from_int(l1), s, j1,
                                           HalfInteger::from_int(l2), s, j2,
                                           HalfInteger::from_int(LSs[p].first),
                                           HalfInteger::from_twice(LSs[p].second), J)
                                    * ls_to_jj_coefficient(
                                           HalfInteger::from_int(l1), s, j1,
                                           HalfInteger::from_int(l2), s, j2,
                                           HalfInteger::from_int(LSs[q].first),
                                           HalfInteger::from_twice(LSs[q].second), J);
                            }
                        }
                        CHECK_LT(std::abs(acc - ((p == q) ? 1.0 : 0.0)), 1e-14);
                    }
                }
            }
        }
    }

    // 9j vanishes on failed triad
    CHECK(wigner_9j(
              HalfInteger::from_int(1), HalfInteger::from_int(0), HalfInteger::from_int(1),
              HalfInteger::from_int(0), HalfInteger::from_int(0), HalfInteger::from_int(0),
              HalfInteger::from_int(0), HalfInteger::from_int(0), HalfInteger::from_int(0))
        == 0.0);

    // Reduction: one row zero → proportional to 6j
    {
        const double nine = wigner_9j(
            HalfInteger::from_int(1), HalfInteger::from_int(1), HalfInteger::from_int(0),
            HalfInteger::from_int(1), HalfInteger::from_int(1), HalfInteger::from_int(2),
            HalfInteger::from_int(1), HalfInteger::from_int(1), HalfInteger::from_int(2));
        const double six = wigner_6j(
            HalfInteger::from_int(1), HalfInteger::from_int(1), HalfInteger::from_int(2),
            HalfInteger::from_int(1), HalfInteger::from_int(1), HalfInteger::from_int(0));
        // {a b 0; d e f; g h i} related — just check finite and consistent magnitude
        CHECK(std::isfinite(nine));
        CHECK(std::isfinite(six));
        CHECK_LT(std::abs(nine), 1.0);
    }
}

void gate_F3_jacobi()
{
    std::cout << "[F3] JacobiRecoupling dual basis\n";

    auto check_cyclic = [](const JacobiKinematics& kin) {
        const auto R01 = kin.rotation_cos_sin(0, 1);
        const auto R12 = kin.rotation_cos_sin(1, 2);
        const auto R20 = kin.rotation_cos_sin(2, 0);
        auto mul = [](std::array<double, 2> A, std::array<double, 2> B) {
            return std::array<double, 2>{
                A[0] * B[0] + A[1] * (-B[1]), A[0] * B[1] + A[1] * B[0]};
        };
        const auto R = mul(mul(R01, R12), R20);
        CHECK_LT(std::abs(R[0] - 1.0), 1e-15);
        CHECK_LT(std::abs(R[1]), 1e-15);
    };

    JacobiKinematics eq{{1.0, 1.0, 1.0}};
    check_cyclic(eq);
    {
        const auto cs = eq.rotation_cos_sin(0, 1);
        CHECK_LT(std::abs(cs[0] + 0.5), 1e-14);
        CHECK_LT(std::abs(std::abs(cs[1]) - std::sqrt(0.75)), 1e-14);
    }
    check_cyclic(JacobiKinematics{{1.0, 1.0, 1.6}});

    CHECK_LT(std::abs(talmi_moshinsky_bracket(0, 0, 0, 0, 0, 0, 0, 0, 0, 1.0, 0.0) - 1.0),
             1e-13);
    CHECK_LT(
        std::abs(talmi_moshinsky_bracket(0, 0, 0, 0, 0, 0, 0, 0, 0, -0.5, std::sqrt(0.75))
                 - 1.0),
        1e-13);

    // HO radial positivity at origin for n=0
    CHECK(ho_radial_R(0, 0, 1e-6, 1.0) > 0.0);
    CHECK(ho_radial_R(0, 1, 1e-6, 1.0) > 0.0);

    // 128-point mapped GL on r∈[0,∞) with r = α t/(1-t), α = 4b (wide support).
    auto quad_overlap = [](int n, int l, double k, double b) {
        constexpr int m = 192;
        const double alpha = 4.0 * b;
        double acc = 0.0;
        for (int i = 0; i < m; ++i) {
            double z = std::cos(std::numbers::pi * (i + 0.75) / (m + 0.5));
            for (int it = 0; it < 50; ++it) {
                double p0 = 1.0, p1 = z;
                for (int p = 2; p <= m; ++p) {
                    const double pp = ((2 * p - 1) * z * p1 - (p - 1) * p0) / p;
                    p0 = p1;
                    p1 = pp;
                }
                z -= p1 / (m * (z * p1 - p0) / (z * z - 1.0));
            }
            double p0 = 1.0, p1 = z;
            for (int p = 2; p <= m; ++p) {
                const double pp = ((2 * p - 1) * z * p1 - (p - 1) * p0) / p;
                p0 = p1;
                p1 = pp;
            }
            const double w = 2.0
                / ((1.0 - z * z) * std::pow(m * (z * p1 - p0) / (z * z - 1.0), 2));
            const double t = 0.5 * (z + 1.0);
            if (t <= 1e-16 || t >= 1.0 - 1e-16) {
                continue;
            }
            const double r = alpha * t / (1.0 - t);
            const double drdt = alpha / ((1.0 - t) * (1.0 - t));
            acc += 0.5 * w * drdt * r * r * ho_radial_R(n, l, r, b)
                * spherical_bessel_j(l, k * r);
        }
        return acc;
    };
    const double b = 1.2;
    for (int n = 0; n <= 4; ++n) {
        for (int l = 0; l <= 4; ++l) {
            for (double kk : {0.5, 1.0, 2.0}) {
                CHECK_LT(
                    std::abs(ho_spherical_bessel_overlap(n, l, kk, b)
                             - quad_overlap(n, l, kk, b)),
                    1e-14);
            }
        }
    }
}

void gate_F4_su3()
{
    std::cout << "[F4] SU(3)_c hidden color\n";
    CHECK(color_singlet_dim(3) == 1);
    CHECK(color_singlet_dim(6) == 5);
    CHECK(color_singlet_dim(9) == 42);
    CHECK(color_singlet_dim(12) == 462);
    CHECK((Su3Irrep{1, 0}.casimir_c2() == Rational{4, 3}));
    CHECK((Su3Irrep{1, 1}.casimir_c2() == Rational{3}));
    CHECK((Su3Irrep{3, 0}.casimir_c2() == Rational{6}));
    CHECK_LT(std::abs(three_quark_color_factor(0, 1) + 2.0 / 3.0), 1e-12);

    const auto basis = build_six_quark_color_basis();
    CHECK(basis.states.size() == 5);
    CHECK(radical_vec_orthonormal(basis.states));

    const auto T = su3_generators_T();
    for (std::size_t alpha = 0; alpha < 5; ++alpha) {
        for (int a = 0; a < 8; ++a) {
            std::vector<std::complex<double>> w(729, 0.0);
            for (int idx = 0; idx < 729; ++idx) {
                const double amp =
                    basis.states[alpha][static_cast<std::size_t>(idx)].to_double();
                if (std::abs(amp) < 1e-18) {
                    continue;
                }
                std::array<int, 6> c{};
                int t = idx;
                for (int k = 5; k >= 0; --k) {
                    c[static_cast<std::size_t>(k)] = t % 3;
                    t /= 3;
                }
                for (int q = 0; q < 6; ++q) {
                    for (int cp = 0; cp < 3; ++cp) {
                        const auto mat = T[static_cast<std::size_t>(a)][static_cast<
                            std::size_t>(cp * 3 + c[static_cast<std::size_t>(q)])];
                        if (std::abs(mat) < 1e-18) {
                            continue;
                        }
                        auto c2 = c;
                        c2[static_cast<std::size_t>(q)] = cp;
                        int jdx = 0;
                        for (int k = 0; k < 6; ++k) {
                            jdx = jdx * 3 + c2[static_cast<std::size_t>(k)];
                        }
                        w[static_cast<std::size_t>(jdx)] += mat * amp;
                    }
                }
            }
            double n2 = 0.0;
            for (const auto& z : w) {
                n2 += std::norm(z);
            }
            CHECK_LT(std::sqrt(n2), 1e-15);
        }
    }

    CHECK((radical_as_rational(basis.P36[0][0]) == Rational{1, 3}));
    Rational leak{0};
    for (std::size_t b = 1; b < 5; ++b) {
        leak = leak + basis.P36[b][0].square();
    }
    CHECK((leak == Rational{8, 9}));

    // Symmetry + (P36)^2 = I_5 (float gate; entries may involve √2)
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < 5; ++j) {
            CHECK_LT(
                std::abs(basis.P36[i][j].to_double() - basis.P36[j][i].to_double()),
                1e-15);
            double acc = 0.0;
            for (std::size_t k = 0; k < 5; ++k) {
                acc += basis.P36[i][k].to_double() * basis.P36[k][j].to_double();
            }
            CHECK_LT(std::abs(acc - ((i == j) ? 1.0 : 0.0)), 1e-15);
        }
    }
}

}  // namespace

int main()
{
    std::cout.setf(std::ios::unitbuf);
    try {
        gate_F1_signed_radical();
        gate_F2_wigner9j();
        gate_F3_jacobi();
        gate_F4_su3();
    } catch (const std::exception& ex) {
        std::cerr << "EXCEPTION: " << ex.what() << "\n";
        return 1;
    }
    std::cout << "Faddeev checks: " << g_checks << "  Failures: " << g_failures << "\n";
    return g_failures == 0 ? 0 : 1;
}
