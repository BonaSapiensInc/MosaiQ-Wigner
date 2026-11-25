#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace mosaiq::wigner {

/// Row-major 3×3 real matrix. Lattice matrices store columns a1,a2,a3:
/// `A[row][col]` = Cartesian component `row` of basis vector `a_{col+1}`.
using Mat3d = std::array<std::array<double, 3>, 3>;
using Mat3i = std::array<std::array<std::int64_t, 3>, 3>;
using Vec3d = std::array<double, 3>;

/// Global flat index among all (l',m') with l'≤L: `l² + (m+l)`.
[[nodiscard]] constexpr int lm_index(int l, int m) noexcept
{
    return l * l + (m + l);
}

/// Local index inside a single-l block of size (2l+1), m ordered −l…+l.
[[nodiscard]] constexpr int lm_local_index(int l, int m) noexcept
{
    return m + l;
}

[[nodiscard]] Mat3d mat3_identity();
[[nodiscard]] Mat3d mat3_transpose(const Mat3d& A);
[[nodiscard]] Mat3d mat3_mul(const Mat3d& A, const Mat3d& B);
[[nodiscard]] double mat3_det(const Mat3d& A);
[[nodiscard]] Mat3d mat3_inverse(const Mat3d& A);
[[nodiscard]] double mat3_frobenius(const Mat3d& A);
[[nodiscard]] bool is_orthogonal(const Mat3d& R, double tol = 1e-10);

/// MosaiQ CS-free real solid / spherical harmonic rotation matrix D^{(l)}_real(R).
/// Size (2l+1)×(2l+1), m ordered −l … +l, matching `lm_index`.
[[nodiscard]] std::vector<double> real_spherical_harmonic_rotation(
    int l, const Mat3d& R_cart);

/// Complex Wigner D^j for proper rotation extracted from R_prop ∈ SO(3).
/// If `improper`, multiplies by (det factor) for integer j via parity (−1)^{2j?};
/// for orbital integer l use `real_spherical_harmonic_rotation` instead.
[[nodiscard]] std::vector<std::complex<double>> complex_wigner_D(
    HalfInteger j, const Mat3d& R_prop_cart, bool improper = false);

/// Evaluate MosaiQ CS-free real solid harmonic S_lm(r) = r^l Y_lm^MosaiQ(r̂)
/// via the same Cartesian expansion as MosaiQ-Keldysh SphericalTransformation.
[[nodiscard]] double real_solid_harmonic(int l, int m, const Vec3d& r);

/// ZYZ Euler angles (α,β,γ) for R ∈ SO(3).
struct EulerZYZ {
    double alpha{0.0};
    double beta{0.0};
    double gamma{0.0};
};

[[nodiscard]] EulerZYZ so3_to_euler_zyz(const Mat3d& R_prop);

}  // namespace mosaiq::wigner
