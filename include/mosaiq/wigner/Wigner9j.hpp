#pragma once

#include "mosaiq/wigner/HalfInteger.hpp"

namespace mosaiq::wigner {

/// Wigner 9j symbol via single sum over three 6j symbols.
[[nodiscard]] double wigner_9j(
    HalfInteger j1, HalfInteger j2, HalfInteger j12,
    HalfInteger j3, HalfInteger j4, HalfInteger j34,
    HalfInteger j13, HalfInteger j24, HalfInteger J);

/// LS ↔ jj recoupling coefficient:
/// ⟨(ℓ₁ s₁)j₁, (ℓ₂ s₂)j₂; J | (ℓ₁ ℓ₂)L, (s₁ s₂)S; J⟩
/// = √[(2j₁+1)(2j₂+1)(2L+1)(2S+1)] { ℓ₁ s₁ j₁ ; ℓ₂ s₂ j₂ ; L S J }
[[nodiscard]] double ls_to_jj_coefficient(
    HalfInteger l1, HalfInteger s1, HalfInteger j1,
    HalfInteger l2, HalfInteger s2, HalfInteger j2,
    HalfInteger L, HalfInteger S, HalfInteger J);

}  // namespace mosaiq::wigner
