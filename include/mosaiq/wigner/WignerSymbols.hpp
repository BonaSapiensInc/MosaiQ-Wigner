#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"

namespace mosaiq::wigner {

/// Wigner 3j symbol (j,m given as HalfInteger / HalfInteger).
[[nodiscard]] double wigner_3j(
    HalfInteger j1, HalfInteger j2, HalfInteger j3,
    HalfInteger m1, HalfInteger m2, HalfInteger m3);

/// Clebsch–Gordan ⟨j1 m1, j2 m2 | J M⟩.
[[nodiscard]] double clebsch_gordan(
    HalfInteger j1, HalfInteger m1,
    HalfInteger j2, HalfInteger m2,
    HalfInteger J, HalfInteger M);

/// Wigner 6j symbol.
[[nodiscard]] double wigner_6j(
    HalfInteger j1, HalfInteger j2, HalfInteger j3,
    HalfInteger j4, HalfInteger j5, HalfInteger j6);

/// MosaiQ CS-free real Gaunt coefficient
/// G(l1,m1; l2,m2; L,M) = ∫ Y_{l1 m1} Y_{l2 m2} Y_{L M} dΩ
/// with MosaiQ real tesseral harmonics (l ≤ 12).
[[nodiscard]] double real_gaunt(
    int l1, int m1, int l2, int m2, int L, int M);

}  // namespace mosaiq::wigner
