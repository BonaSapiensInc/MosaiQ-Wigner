#include "mosaiq/wigner/BlochTransport.hpp"
#include "mosaiq/wigner/BrillouinZone.hpp"
#include "mosaiq/wigner/HalfInteger.hpp"
#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/RotationMatrix.hpp"
#include "mosaiq/wigner/SpaceGroup.hpp"
#include "mosaiq/wigner/WignerSymbols.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <numbers>
#include <random>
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

Mat3d fcc_primitive(double a)
{
    const double h = a / 2.0;
    return {{{{0.0, h, h}}, {{h, 0.0, h}}, {{h, h, 0.0}}}};
}

Mat3d hexagonal_lattice(double a, double c)
{
    return {{{{a, -0.5 * a, 0.0}},
             {{0.0, 0.5 * std::sqrt(3.0) * a, 0.0}},
             {{0.0, 0.0, c}}}};
}

AoBasisSymmetrySpec make_spd_basis()
{
    AoBasisSymmetrySpec ao;
    for (std::size_t a = 0; a < 2; ++a) {
        ao.push_back({a, 0, 0, 0});
        for (int m = -1; m <= 1; ++m) {
            ao.push_back({a, 1, 1, m});
        }
        for (int m = -2; m <= 2; ++m) {
            ao.push_back({a, 2, 2, m});
        }
    }
    return ao;
}

// 12-point Gauss–Hermite nodes/weights for ∫_{-∞}^{∞} e^{-x²} f(x) dx
constexpr std::array<double, 12> kGhX = {
    -3.750439717725742, -2.974798756656445, -2.286231827041055,
    -1.652784048918780, -1.052925407014543, -0.470316068118711,
     0.470316068118711,  1.052925407014543,  1.652784048918780,
     2.286231827041055,  2.974798756656445,  3.750439717725742};
constexpr std::array<double, 12> kGhW = {
    4.757060835156420e-7, 6.647910730931669e-5, 2.522967490768996e-3,
    3.369767518932582e-2, 1.803807865259767e-1, 4.458975767640177e-1,
    4.458975767640177e-1, 1.803807865259767e-1, 3.369767518932582e-2,
    2.522967490768996e-3, 6.647910730931669e-5, 4.757060835156420e-7};

// 32-point Gauss–Legendre on [-1,1]
std::pair<std::vector<double>, std::vector<double>> gauss_legendre_32()
{
    constexpr int n = 32;
    std::vector<double> x(n), w(n);
    for (int i = 0; i < n; ++i) {
        double z = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));
        for (int it = 0; it < 60; ++it) {
            double p0 = 1.0, p1 = z;
            for (int k = 2; k <= n; ++k) {
                const double p = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = p;
            }
            const double dp = n * (z * p1 - p0) / (z * z - 1.0);
            const double dz = p1 / dp;
            z -= dz;
            if (std::abs(dz) < 1e-15) {
                break;
            }
        }
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= n; ++k) {
            const double p = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
            p0 = p1;
            p1 = p;
        }
        x[static_cast<std::size_t>(i)] = z;
        w[static_cast<std::size_t>(i)] =
            2.0 / ((1.0 - z * z)
                   * std::pow(n * (z * p1 - p0) / (z * z - 1.0), 2));
    }
    return {x, w};
}

void jacobi_hermitian_eigh(std::vector<std::complex<double>> A, std::size_t n,
                           std::vector<double>& evals)
{
    // Cyclic complex Jacobi: A ← J† A J until off-diagonal Frobenius vanishes.
    constexpr int max_sweeps = 200;
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                off += std::norm(A[p * n + q]);
            }
        }
        if (off < 1e-30) {
            break;
        }
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const auto apq = A[p * n + q];
                const double g = std::abs(apq);
                if (g < 1e-18) {
                    continue;
                }
                const double app = A[p * n + p].real();
                const double aqq = A[q * n + q].real();
                const auto phase = apq / g;
                const double zeta = 0.5 * (aqq - app) / g;
                const double t = 1.0
                    / (zeta
                       + std::copysign(std::sqrt(1.0 + zeta * zeta), zeta));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                const auto sigma = s * phase;

                for (std::size_t i = 0; i < n; ++i) {
                    const auto aip = A[i * n + p];
                    const auto aiq = A[i * n + q];
                    A[i * n + p] = c * aip - std::conj(sigma) * aiq;
                    A[i * n + q] = sigma * aip + c * aiq;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    const auto api = A[p * n + i];
                    const auto aqi = A[q * n + i];
                    A[p * n + i] = c * api - sigma * aqi;
                    A[q * n + i] = std::conj(sigma) * api + c * aqi;
                }
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;
                A[p * n + p] = {A[p * n + p].real(), 0.0};
                A[q * n + q] = {A[q * n + q].real(), 0.0};
            }
        }
    }
    evals.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        evals[i] = A[i * n + i].real();
    }
    std::sort(evals.begin(), evals.end());
}

void test1_symbols()
{
    std::cout << "[Test 1] Rational / HalfInteger / WignerSymbols\n";
    CHECK((snap_to_rational(0.25) == Rational{1, 4}));
    CHECK((snap_to_rational(0.125) == Rational{1, 8}));
    CHECK((snap_to_rational(1.0 / 3.0) == Rational{1, 3}));

    // 3j orthogonality half-integer j1=3/2, j2=1
    {
        const auto j1 = HalfInteger::from_twice(3);
        const auto j2 = HalfInteger::from_int(1);
        for (int two_J = 1; two_J <= 5; two_J += 2) {
            for (int two_Jp = 1; two_Jp <= 5; two_Jp += 2) {
                for (int two_M = -two_J; two_M <= two_J; two_M += 2) {
                    for (int two_Mp = -two_Jp; two_Mp <= two_Jp; two_Mp += 2) {
                        double sum = 0.0;
                        for (int two_m1 = -3; two_m1 <= 3; two_m1 += 2) {
                            for (int two_m2 = -2; two_m2 <= 2; two_m2 += 2) {
                                sum += (two_J + 1)
                                    * wigner_3j(
                                        j1, j2, HalfInteger::from_twice(two_J),
                                        HalfInteger::from_twice(two_m1),
                                        HalfInteger::from_twice(two_m2),
                                        HalfInteger::from_twice(two_M))
                                    * wigner_3j(
                                        j1, j2, HalfInteger::from_twice(two_Jp),
                                        HalfInteger::from_twice(two_m1),
                                        HalfInteger::from_twice(two_m2),
                                        HalfInteger::from_twice(two_Mp));
                            }
                        }
                        const double expect =
                            (two_J == two_Jp && two_M == two_Mp) ? 1.0 : 0.0;
                        CHECK_LT(std::abs(sum - expect), 1e-12);
                    }
                }
            }
        }
    }

    auto [zgl, wgl] = gauss_legendre_32();
    constexpr int n_phi = 64;
    auto quad_gaunt = [&](int l1, int m1, int l2, int m2, int L, int M) {
        double acc = 0.0;
        for (std::size_t it = 0; it < zgl.size(); ++it) {
            const double z = zgl[it];
            const double rxy = std::sqrt(std::max(0.0, 1.0 - z * z));
            for (int ip = 0; ip < n_phi; ++ip) {
                const double phi = 2.0 * std::numbers::pi * ip / n_phi;
                const double w = wgl[it] * (2.0 * std::numbers::pi / n_phi);
                const Vec3d r{rxy * std::cos(phi), rxy * std::sin(phi), z};
                acc += w * real_solid_harmonic(l1, m1, r)
                    * real_solid_harmonic(l2, m2, r)
                    * real_solid_harmonic(L, M, r);
            }
        }
        return acc;
    };

    for (int l1 = 0; l1 <= 5; ++l1) {
        for (int l2 = 0; l2 <= 5; ++l2) {
            for (int L = 0; L <= 5; ++L) {
                if ((l1 + l2 + L) % 2 != 0) {
                    continue;
                }
                if (L < std::abs(l1 - l2) || L > l1 + l2) {
                    continue;
                }
                for (int m1 = -l1; m1 <= l1; ++m1) {
                    for (int m2 = -l2; m2 <= l2; ++m2) {
                        for (int Mm = -L; Mm <= L; ++Mm) {
                            const double g = real_gaunt(l1, m1, l2, m2, L, Mm);
                            if (std::abs(g) < 1e-16) {
                                continue;
                            }
                            const double q = quad_gaunt(l1, m1, l2, m2, L, Mm);
                            CHECK_LT(std::abs(g - q), 1e-14);
                        }
                    }
                }
            }
        }
    }
}

void test2_rotation()
{
    std::cout << "[Test 2] RotationMatrix CS-free polynomial identity\n";

    auto check_R = [](const Mat3d& R) {
        double max_err = 0.0;
        double max_ortho = 0.0;
        for (int l = 0; l <= 8; ++l) {
            const auto D = real_spherical_harmonic_rotation(l, R);
            const int dim = 2 * l + 1;
            for (int i = 0; i < dim; ++i) {
                for (int j = 0; j < dim; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < dim; ++k) {
                        s += D[static_cast<std::size_t>(k * dim + i)]
                            * D[static_cast<std::size_t>(k * dim + j)];
                    }
                    max_ortho = std::max(
                        max_ortho, std::abs(s - (i == j ? 1.0 : 0.0)));
                }
            }
            const std::vector<Vec3d> rs = {
                {{1.0, 0.2, -0.3}}, {{0.1, 1.0, 0.4}}, {{-0.7, 0.2, 0.9}},
                {{0.3, -0.5, 0.1}}, {{0.0, 0.0, 1.0}}, {{1.0, 0.0, 0.0}},
                {{0.0, 1.0, 0.0}}, {{0.5, 0.5, 0.5}}, {{-0.2, -0.8, 0.3}},
                {{0.9, -0.1, -0.4}}, {{0.2, 0.3, -1.0}}, {{-1.0, 0.5, 0.2}},
                {{0.4, -0.7, -0.2}}, {{0.6, 0.1, 0.8}}, {{-0.3, 0.9, -0.5}},
                {{0.15, -0.25, 0.35}}, {{1.2, -0.4, 0.1}}, {{-0.6, 0.0, 0.7}},
                {{0.0, -1.1, 0.2}}, {{0.8, 0.8, -0.1}},
            };
            const Mat3d Rt = mat3_transpose(R);
            for (const auto& r : rs) {
                Vec3d Rt_r{
                    Rt[0][0] * r[0] + Rt[0][1] * r[1] + Rt[0][2] * r[2],
                    Rt[1][0] * r[0] + Rt[1][1] * r[1] + Rt[1][2] * r[2],
                    Rt[2][0] * r[0] + Rt[2][1] * r[1] + Rt[2][2] * r[2],
                };
                for (int m = -l; m <= l; ++m) {
                    double lhs = real_solid_harmonic(l, m, Rt_r);
                    double rhs = 0.0;
                    for (int mp = -l; mp <= l; ++mp) {
                        rhs += D[static_cast<std::size_t>(
                                   lm_local_index(l, mp) * dim
                                   + lm_local_index(l, m))]
                            * real_solid_harmonic(l, mp, r);
                    }
                    max_err = std::max(max_err, std::abs(lhs - rhs));
                }
            }
        }
        CHECK_LT(max_err, 1e-13);
        CHECK_LT(max_ortho, 1e-14);
    };

    check_R(mat3_identity());
    check_R({{{{0.0, -1.0, 0.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 0.0, 1.0}}}});
    check_R({{{{0.0, 0.0, 1.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}}}});
    check_R({{{{-1.0, 0.0, 0.0}}, {{0.0, -1.0, 0.0}}, {{0.0, 0.0, -1.0}}}});
    check_R({{{{0.0, 1.0, 0.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 0.0, 1.0}}}});

    const Mat3d R1{{{{0.0, -1.0, 0.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 0.0, 1.0}}}};
    const Mat3d R2{{{{0.0, 0.0, 1.0}}, {{1.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}}}};
    const Mat3d R12 = mat3_mul(R1, R2);
    for (int l = 0; l <= 8; ++l) {
        const auto D1 = real_spherical_harmonic_rotation(l, R1);
        const auto D2 = real_spherical_harmonic_rotation(l, R2);
        const auto D12 = real_spherical_harmonic_rotation(l, R12);
        const int dim = 2 * l + 1;
        double max_h = 0.0;
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                double acc = 0.0;
                for (int k = 0; k < dim; ++k) {
                    acc += D1[static_cast<std::size_t>(i * dim + k)]
                        * D2[static_cast<std::size_t>(k * dim + j)];
                }
                max_h = std::max(
                    max_h,
                    std::abs(acc - D12[static_cast<std::size_t>(i * dim + j)]));
            }
        }
        CHECK_LT(max_h, 1e-13);
    }
}

void test3_spacegroup()
{
    std::cout << "[Test 3] SpaceGroup multi-material\n";
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.43);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                   AtomSite::from_doubles(0, 0.25, 0.25, 0.25)};
        CHECK(find_space_group(c).operations.size() == 48);
    }
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.65);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                   AtomSite::from_doubles(1, 0.25, 0.25, 0.25)};
        CHECK(find_space_group(c).operations.size() == 24);
    }
    {
        CrystalStructure c;
        c.lattice_vectors = hexagonal_lattice(2.46, 6.0);
        c.atoms = {AtomSite::from_doubles(0, 1.0 / 3.0, 2.0 / 3.0, 0.0),
                   AtomSite::from_doubles(0, 2.0 / 3.0, 1.0 / 3.0, 0.0)};
        CHECK(find_space_group(c).operations.size() == 24);
    }
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.43);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0, {0, 0, 1}),
                   AtomSite::from_doubles(0, 0.25, 0.25, 0.25, {0, 0, -1})};
        const auto sg = find_space_group(c);
        bool has_tr = false;
        for (const auto& op : sg.operations) {
            if (op.theta == -1) {
                has_tr = true;
            }
        }
        CHECK(has_tr);
        CHECK(!sg.has_global_time_reversal);
    }
}

void test4_bz()
{
    std::cout << "[Test 4] BrillouinZone 61-smooth IBZ\n";
    CrystalStructure c;
    c.lattice_vectors = fcc_primitive(5.43);
    c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
               AtomSite::from_doubles(0, 0.25, 0.25, 0.25)};
    const auto sg = find_space_group(c);

    MonkhorstPackMesh mesh8{8, 8, 8, {false, false, false}};
    const auto map_T = reduce_brillouin_zone(sg, mesh8, true);
    const auto map_noT = reduce_brillouin_zone(sg, mesh8, false);
    const auto n8_T = map_T.ibz_k_frac.size();
    const auto n8_noT = map_noT.ibz_k_frac.size();
    CHECK(n8_T == 29);
    // Centrosymmetric Fd-3m (primitive): inversion ∈ G ⇒ noT == T == 29.
    CHECK(n8_noT == 29);
    // Conventional cubic diamond cell (Oh, 8-atom): same mesh → 35 IBZ points.
    {
        Mat3d cub{{{{5.43, 0.0, 0.0}}, {{0.0, 5.43, 0.0}}, {{0.0, 0.0, 5.43}}}};
        CrystalStructure conv;
        conv.lattice_vectors = cub;
        conv.atoms = {
            AtomSite::from_doubles(0, 0.00, 0.00, 0.00),
            AtomSite::from_doubles(0, 0.50, 0.50, 0.00),
            AtomSite::from_doubles(0, 0.50, 0.00, 0.50),
            AtomSite::from_doubles(0, 0.00, 0.50, 0.50),
            AtomSite::from_doubles(0, 0.25, 0.25, 0.25),
            AtomSite::from_doubles(0, 0.75, 0.75, 0.25),
            AtomSite::from_doubles(0, 0.75, 0.25, 0.75),
            AtomSite::from_doubles(0, 0.25, 0.75, 0.75),
        };
        const auto sg_conv = find_space_group(conv);
        const auto map_conv = reduce_brillouin_zone(sg_conv, mesh8, false);
        CHECK(map_conv.ibz_k_frac.size() == 35);
    }
    // Non-centrosymmetric GaAs: without T the IBZ is strictly larger than with T.
    {
        CrystalStructure gaas;
        gaas.lattice_vectors = fcc_primitive(5.65);
        gaas.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                      AtomSite::from_doubles(1, 0.25, 0.25, 0.25)};
        const auto sg_g = find_space_group(gaas);
        const auto g_T = reduce_brillouin_zone(sg_g, mesh8, true);
        const auto g_noT = reduce_brillouin_zone(sg_g, mesh8, false);
        CHECK(g_T.ibz_k_frac.size() == 29);
        CHECK(g_noT.ibz_k_frac.size() > g_T.ibz_k_frac.size());
    }
    double wsum = 0.0;
    for (double w : map_T.ibz_weights) {
        wsum += w;
    }
    CHECK_LT(std::abs(wsum - 1.0), 1e-14);

    // AFM diamond 4x4x4 with theta == -1 orbits
    {
        CrystalStructure afm;
        afm.lattice_vectors = fcc_primitive(5.43);
        afm.atoms = {AtomSite::from_doubles(0, 0, 0, 0, {0, 0, 1}),
                     AtomSite::from_doubles(0, 0.25, 0.25, 0.25, {0, 0, -1})};
        const auto sg_afm = find_space_group(afm);
        bool has_theta = false;
        for (const auto& op : sg_afm.operations) {
            if (op.theta == -1) {
                has_theta = true;
            }
        }
        CHECK(has_theta);
        MonkhorstPackMesh mesh4{4, 4, 4, {false, false, false}};
        const auto map_afm = reduce_brillouin_zone(sg_afm, mesh4, false);
        CHECK(map_afm.full_k_frac.size() == 64);
        // At least one reconstructing arm should use an op with theta=-1
        // (extra_tr false but op_tr true ⇒ total_tr).
        bool used_magnetic = false;
        for (std::size_t ik = 0; ik < map_afm.full_k_frac.size(); ++ik) {
            const auto& op = sg_afm.operations[map_afm.reconstructing_op_idx[ik]];
            if (op.theta == -1) {
                used_magnetic = true;
                break;
            }
        }
        CHECK(used_magnetic);
        double w = 0.0;
        for (double ww : map_afm.ibz_weights) {
            w += ww;
        }
        CHECK_LT(std::abs(w - 1.0), 1e-14);
    }
}

struct CrystalModel {
    CrystalStructure crystal;
    SpaceGroup sg;
    AoBasisSymmetrySpec ao;
    Mat3d A{};
    double alpha{0.45};
    double R_cut{11.5};
    // Cached real-space blocks: key = (n1+3)+7*((n2+3)+7*(n3+3))
    std::vector<std::vector<double>> S_blocks;  // each 18*18
    std::vector<std::vector<double>> H_blocks;
    std::vector<std::array<int, 3>> cells;
};

[[nodiscard]] CrystalModel build_model(
    CrystalStructure crystal, double e0_a, double e0_b, double alpha = 0.45)
{
    CrystalModel model;
    model.crystal = std::move(crystal);
    model.sg = find_space_group(model.crystal);
    model.ao = make_spd_basis();
    model.A = model.crystal.lattice_vectors;
    model.alpha = alpha;

    auto cart = [&](const std::array<double, 3>& f, const std::array<int, 3>& n) {
        Vec3d r{};
        for (int i = 0; i < 3; ++i) {
            const double ff = f[i] + static_cast<double>(n[i]);
            r[0] += model.A[0][i] * ff;
            r[1] += model.A[1][i] * ff;
            r[2] += model.A[2][i] * ff;
        }
        return r;
    };
    auto atom_f = [&](std::size_t a) {
        return std::array<double, 3>{
            model.crystal.atoms[a].pos_frac[0].to_double(),
            model.crystal.atoms[a].pos_frac[1].to_double(),
            model.crystal.atoms[a].pos_frac[2].to_double()};
    };

    const std::size_t nao = model.ao.size();
    const double scale = 1.0 / std::sqrt(2.0 * model.alpha);

    for (int n1 = -3; n1 <= 3; ++n1) {
        for (int n2 = -3; n2 <= 3; ++n2) {
            for (int n3 = -3; n3 <= 3; ++n3) {
                const std::array<int, 3> cell{n1, n2, n3};
                // Spherical pair-distance filter on reference atom pair span
                bool keep = false;
                for (std::size_t mu = 0; mu < nao && !keep; ++mu) {
                    for (std::size_t nu = 0; nu < nao; ++nu) {
                        const Vec3d ra = cart(atom_f(model.ao[mu].atom_index), {0, 0, 0});
                        const Vec3d rb = cart(atom_f(model.ao[nu].atom_index), cell);
                        const double d = std::hypot(
                            ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]);
                        if (d <= model.R_cut) {
                            keep = true;
                            break;
                        }
                    }
                }
                if (!keep) {
                    continue;
                }

                std::vector<double> S(nao * nao, 0.0);
                std::vector<double> H(nao * nao, 0.0);
                for (std::size_t mu = 0; mu < nao; ++mu) {
                    for (std::size_t nu = 0; nu < nao; ++nu) {
                        const Vec3d ra = cart(atom_f(model.ao[mu].atom_index), {0, 0, 0});
                        const Vec3d rb = cart(atom_f(model.ao[nu].atom_index), cell);
                        const double d = std::hypot(
                            ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]);
                        if (d > model.R_cut) {
                            continue;
                        }
                        const Vec3d mid{
                            0.5 * (ra[0] + rb[0]),
                            0.5 * (ra[1] + rb[1]),
                            0.5 * (ra[2] + rb[2]),
                        };
                        // ∫ S_lm(r-ra) e^{-α|r-ra|²} S_l'm'(r-rb) e^{-α|r-rb|²} d³r
                        // = e^{-α/2 |ra-rb|²} ∫ S(u/√(2α)+mid-ra) S(...-rb) e^{-|u|²}
                        //   d³u / (2α)^{3/2}
                        const double pref = std::exp(-0.5 * model.alpha * d * d)
                            / std::pow(2.0 * model.alpha, 1.5);
                        double acc = 0.0;
                        for (std::size_t ix = 0; ix < 12; ++ix) {
                            for (std::size_t iy = 0; iy < 12; ++iy) {
                                for (std::size_t iz = 0; iz < 12; ++iz) {
                                    const double w =
                                        kGhW[ix] * kGhW[iy] * kGhW[iz];
                                    const Vec3d r{
                                        mid[0] + scale * kGhX[ix],
                                        mid[1] + scale * kGhX[iy],
                                        mid[2] + scale * kGhX[iz],
                                    };
                                    const Vec3d da{
                                        r[0] - ra[0], r[1] - ra[1], r[2] - ra[2]};
                                    const Vec3d db{
                                        r[0] - rb[0], r[1] - rb[1], r[2] - rb[2]};
                                    acc += w
                                        * real_solid_harmonic(
                                            model.ao[mu].l, model.ao[mu].m, da)
                                        * real_solid_harmonic(
                                            model.ao[nu].l, model.ao[nu].m, db);
                                }
                            }
                        }
                        const double Smu = pref * acc;
                        S[mu * nao + nu] = Smu;
                        double Hmu = -0.4 * Smu;
                        if (mu == nu && n1 == 0 && n2 == 0 && n3 == 0) {
                            const double e0 =
                                (model.ao[mu].atom_index == 0) ? e0_a : e0_b;
                            Hmu += e0 - 0.15 * model.ao[mu].l;
                        }
                        H[mu * nao + nu] = Hmu;
                    }
                }
                model.cells.push_back(cell);
                model.S_blocks.push_back(std::move(S));
                model.H_blocks.push_back(std::move(H));
            }
        }
    }
    return model;
}

ComplexMatrix bloch_from_cache(
    const CrystalModel& model, const std::array<double, 3>& kfrac, bool overlap)
{
    const std::size_t n = model.ao.size();
    ComplexMatrix M(n * n, {0.0, 0.0});
    const Mat3d AinvT = mat3_transpose(mat3_inverse(model.A));
    Vec3d kcart{};
    for (int i = 0; i < 3; ++i) {
        kcart[i] = 2.0 * std::numbers::pi
            * (AinvT[i][0] * kfrac[0] + AinvT[i][1] * kfrac[1]
               + AinvT[i][2] * kfrac[2]);
    }
    for (std::size_t ic = 0; ic < model.cells.size(); ++ic) {
        const auto& cell = model.cells[ic];
        Vec3d R{
            model.A[0][0] * cell[0] + model.A[0][1] * cell[1]
                + model.A[0][2] * cell[2],
            model.A[1][0] * cell[0] + model.A[1][1] * cell[1]
                + model.A[1][2] * cell[2],
            model.A[2][0] * cell[0] + model.A[2][1] * cell[1]
                + model.A[2][2] * cell[2],
        };
        const auto phase = std::exp(std::complex<double>{
            0.0, kcart[0] * R[0] + kcart[1] * R[1] + kcart[2] * R[2]});
        const auto& block = overlap ? model.S_blocks[ic] : model.H_blocks[ic];
        for (std::size_t i = 0; i < n * n; ++i) {
            M[i] += phase * block[i];
        }
    }
    return M;
}

ComplexMatrix invert_matrix(ComplexMatrix A, std::size_t n)
{
    ComplexMatrix I(n * n, {0.0, 0.0});
    for (std::size_t i = 0; i < n; ++i) {
        I[i * n + i] = 1.0;
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        double best = std::abs(A[k * n + k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double v = std::abs(A[i * n + k]);
            if (v > best) {
                best = v;
                piv = i;
            }
        }
        for (std::size_t j = 0; j < n; ++j) {
            std::swap(A[k * n + j], A[piv * n + j]);
            std::swap(I[k * n + j], I[piv * n + j]);
        }
        const auto diag = A[k * n + k];
        for (std::size_t j = 0; j < n; ++j) {
            A[k * n + j] /= diag;
            I[k * n + j] /= diag;
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (i == k) {
                continue;
            }
            const auto f = A[i * n + k];
            for (std::size_t j = 0; j < n; ++j) {
                A[i * n + j] -= f * A[k * n + j];
                I[i * n + j] -= f * I[k * n + j];
            }
        }
    }
    return I;
}

void gate_star_transport(const CrystalModel& model, bool with_T, const char* tag)
{
    MonkhorstPackMesh mesh{8, 8, 8, {false, false, false}};
    const auto bz = reduce_brillouin_zone(model.sg, mesh, with_T);
    std::cout << "  [" << tag << "] IBZ=" << bz.ibz_k_frac.size() << "\n";

    std::vector<ComplexMatrix> S_ibz(bz.ibz_k_frac.size());
    std::vector<ComplexMatrix> H_ibz(bz.ibz_k_frac.size());
    for (std::size_t i = 0; i < bz.ibz_k_frac.size(); ++i) {
        S_ibz[i] = bloch_from_cache(model, bz.ibz_k_frac[i], true);
        H_ibz[i] = bloch_from_cache(model, bz.ibz_k_frac[i], false);
    }

    double max_dS = 0.0;
    double max_dH = 0.0;
    std::size_t tr_arms = 0;
    for (std::size_t ik = 0; ik < bz.full_k_frac.size(); ++ik) {
        if (bz.reconstructing_time_reversal[ik]
            || model.sg.operations[bz.reconstructing_op_idx[ik]].theta == -1) {
            // Count arms that effectively use TR (extra_tr or magnetic theta)
            if (bz.reconstructing_time_reversal[ik]) {
                ++tr_arms;
            }
        }
        const auto S_dir = bloch_from_cache(model, bz.full_k_frac[ik], true);
        const auto H_dir = bloch_from_cache(model, bz.full_k_frac[ik], false);
        const std::size_t p = bz.ibz_parent_idx[ik];
        const auto S_star = transport_one_body_hermitian(
            S_ibz[p], model.sg, bz.reconstructing_op_idx[ik],
            bz.reconstructing_time_reversal[ik], bz.ibz_k_frac[p], model.ao);
        const auto H_star = transport_one_body_hermitian(
            H_ibz[p], model.sg, bz.reconstructing_op_idx[ik],
            bz.reconstructing_time_reversal[ik], bz.ibz_k_frac[p], model.ao);
        for (std::size_t i = 0; i < S_dir.size(); ++i) {
            max_dS = std::max(max_dS, std::abs(S_star[i] - S_dir[i]));
            max_dH = std::max(max_dH, std::abs(H_star[i] - H_dir[i]));
        }
    }
    std::cout << "  [" << tag << "] max|ΔS|=" << max_dS << " max|ΔH|=" << max_dH
              << " TR-arms=" << tr_arms << "\n";
    CHECK_LT(max_dS, 1e-13);
    CHECK_LT(max_dH, 1e-13);
    if (with_T && tag[0] == 'G') {
        // Generic ±k pairs: half the arms use TR. The 8 TR-invariant
        // corners (k_i ∈ {0, 1/2}) need no TR, so expect ≥ 256 − 8.
        CHECK(tr_arms * 2 + 8 >= bz.full_k_frac.size());
    }
}

void test5_bloch()
{
    std::cout << "[Test 5] Full 18-AO Si + GaAs + X-point gates\n";

    // Gate 5A — Silicon
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.43);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                   AtomSite::from_doubles(0, 0.25, 0.25, 0.25)};
        const auto model = build_model(c, -1.0, -1.0);
        CHECK(model.ao.size() == 18);
        CHECK(model.sg.operations.size() == 48);
        gate_star_transport(model, true, "Si");
    }

    // Gate 5B — GaAs non-centrosymmetric + retarded transport
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.65);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                   AtomSite::from_doubles(1, 0.25, 0.25, 0.25)};
        const auto model = build_model(c, -1.2, -0.8);
        CHECK(model.sg.operations.size() == 24);
        gate_star_transport(model, true, "GaAs");

        MonkhorstPackMesh mesh{4, 4, 4, {false, false, false}};
        const auto bz = reduce_brillouin_zone(model.sg, mesh, true);
        std::size_t tr_count = 0;
        for (bool t : bz.reconstructing_time_reversal) {
            if (t) {
                ++tr_count;
            }
        }
        CHECK(tr_count * 2 + 8 >= bz.full_k_frac.size());

        double max_dG = 0.0;
        const std::size_t n = model.ao.size();
        for (std::size_t ip = 0; ip < bz.ibz_k_frac.size(); ++ip) {
            const auto S0 = bloch_from_cache(model, bz.ibz_k_frac[ip], true);
            const auto H0 = bloch_from_cache(model, bz.ibz_k_frac[ip], false);
            ComplexMatrix M0(n * n);
            for (std::size_t i = 0; i < n * n; ++i) {
                M0[i] = std::complex<double>{0.25, 0.05} * S0[i] - H0[i];
            }
            const auto G0 = invert_matrix(M0, n);

            for (std::size_t ik = 0; ik < bz.full_k_frac.size(); ++ik) {
                if (bz.ibz_parent_idx[ik] != ip) {
                    continue;
                }
                const auto Sk = bloch_from_cache(model, bz.full_k_frac[ik], true);
                const auto Hk = bloch_from_cache(model, bz.full_k_frac[ik], false);
                ComplexMatrix Mk(n * n);
                for (std::size_t i = 0; i < n * n; ++i) {
                    Mk[i] = std::complex<double>{0.25, 0.05} * Sk[i] - Hk[i];
                }
                const auto G_dir = invert_matrix(Mk, n);
                const auto G_star = transport_retarded_matrix(
                    G0, model.sg, bz.reconstructing_op_idx[ik],
                    bz.reconstructing_time_reversal[ik], bz.ibz_k_frac[ip],
                    model.ao);
                for (std::size_t i = 0; i < n * n; ++i) {
                    max_dG = std::max(max_dG, std::abs(G_star[i] - G_dir[i]));
                }
            }
        }
        std::cout << "  [GaAs] max|ΔG^R|=" << max_dG << "\n";
        CHECK_LT(max_dG, 1e-13);
    }

    // Gate 5C — X-point little-group / glide doublets on Si
    {
        CrystalStructure c;
        c.lattice_vectors = fcc_primitive(5.43);
        c.atoms = {AtomSite::from_doubles(0, 0, 0, 0),
                   AtomSite::from_doubles(0, 0.25, 0.25, 0.25)};
        const auto model = build_model(c, -1.0, -1.0);
        const std::vector<std::array<double, 3>> ks = {
            {0.0, 0.0, 0.0},
            {0.5, 0.0, 0.5},
            {0.5, 0.5, 0.5},
            {0.25, 0.0, 0.25},
        };
        for (const auto& k : ks) {
            auto H = bloch_from_cache(model, k, false);
            auto Hs = symmetrize_hermitian_little_group(
                H, model.sg, k, model.ao, true);
            double err = 0.0;
            for (std::size_t i = 0; i < H.size(); ++i) {
                err = std::max(err, std::abs(H[i] - Hs[i]));
            }
            CHECK_LT(err, 1e-13);
        }

        const std::array<double, 3> X{0.5, 0.0, 0.5};
        auto HX = bloch_from_cache(model, X, false);
        std::mt19937_64 rng(7);
        std::uniform_real_distribution<double> dist(-1e-2, 1e-2);
        const std::size_t n = model.ao.size();
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i; j < n; ++j) {
                const auto noise = std::complex<double>{dist(rng), dist(rng)};
                HX[i * n + j] += noise;
                HX[j * n + i] = std::conj(HX[i * n + j]);
            }
        }
        auto HXs = symmetrize_hermitian_little_group(
            HX, model.sg, X, model.ao, true);
        bool nonzero_off = false;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                if (std::abs(HXs[i * n + j]) > 1e-8) {
                    nonzero_off = true;
                }
            }
        }
        CHECK(nonzero_off);

        std::vector<double> evals;
        jacobi_hermitian_eigh(HXs, n, evals);
        for (int p = 0; p < 9; ++p) {
            CHECK_LT(std::abs(evals[static_cast<std::size_t>(2 * p + 1)]
                              - evals[static_cast<std::size_t>(2 * p)]),
                     1e-12);
        }
    }
}

}  // namespace

int main()
{
    std::cout.setf(std::ios::unitbuf);
    try {
        test1_symbols();
        test2_rotation();
        test3_spacegroup();
        test4_bz();
        test5_bloch();
    } catch (const std::exception& ex) {
        std::cerr << "EXCEPTION: " << ex.what() << "\n";
        return 1;
    }
    std::cout << "Checks: " << g_checks << "  Failures: " << g_failures << "\n";
    return g_failures == 0 ? 0 : 1;
}
