#pragma once

#include "mosaiq/wigner/SpaceGroup.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace mosaiq::wigner {

struct MonkhorstPackMesh {
    int N1{1};
    int N2{1};
    int N3{1};
    /// half-shift flags: k_d = (2 i_d + s_d) / (2 N_d), s_d ∈ {0,1}
    std::array<bool, 3> shift{false, false, false};
};

struct LittleGroupElement {
    std::size_t op_idx{0};
    bool use_time_reversal{false};
    std::array<std::int64_t, 3> umklapp_G{0, 0, 0};
};

struct BrillouinZoneSymmetryMap {
    MonkhorstPackMesh mesh{};
    std::vector<std::array<double, 3>> full_k_frac{};
    std::vector<std::array<double, 3>> ibz_k_frac{};
    std::vector<double> ibz_weights{};
    std::vector<Rational> ibz_weights_rational{};

    std::vector<std::size_t> ibz_parent_idx{};       // per full-mesh point
    std::vector<std::size_t> reconstructing_op_idx{};
    std::vector<bool> reconstructing_time_reversal{};
    std::vector<std::array<std::int64_t, 3>> reconstructing_umklapp{};

    /// Grid-compatible subgroup indices into SpaceGroup::operations.
    std::vector<std::size_t> grid_compatible_ops{};
    bool include_time_reversal{true};
};

[[nodiscard]] BrillouinZoneSymmetryMap reduce_brillouin_zone(
    const SpaceGroup& sg,
    const MonkhorstPackMesh& mesh,
    bool include_time_reversal = true);

[[nodiscard]] std::vector<LittleGroupElement> little_group(
    const SpaceGroup& sg,
    const std::array<double, 3>& k_frac,
    const MonkhorstPackMesh* mesh_for_exact = nullptr,
    bool include_time_reversal = true);

[[nodiscard]] std::array<int, 3> k_to_numerator(
    const std::array<double, 3>& k_frac,
    const MonkhorstPackMesh& mesh);

[[nodiscard]] std::array<double, 3> numerator_to_k(
    const std::array<int, 3>& num,
    const MonkhorstPackMesh& mesh);

}  // namespace mosaiq::wigner
