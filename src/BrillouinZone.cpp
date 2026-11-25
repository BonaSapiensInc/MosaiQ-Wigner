#include "mosaiq/wigner/BrillouinZone.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

namespace mosaiq::wigner {
namespace {

struct NumKey {
    int n1;
    int n2;
    int n3;
    bool operator==(const NumKey& o) const noexcept
    {
        return n1 == o.n1 && n2 == o.n2 && n3 == o.n3;
    }
};

struct NumKeyHash {
    std::size_t operator()(const NumKey& k) const noexcept
    {
        return (static_cast<std::size_t>(k.n1) * 73856093u)
            ^ (static_cast<std::size_t>(k.n2) * 19349663u)
            ^ (static_cast<std::size_t>(k.n3) * 83492791u);
    }
};

[[nodiscard]] int mod_positive(int a, int m)
{
    const int r = a % m;
    return r < 0 ? r + m : r;
}

[[nodiscard]] bool grid_maps_to_itself(
    const Mat3i& S_inv,
    const MonkhorstPackMesh& mesh)
{
    // Spatial S^{-T} must map the discrete mesh into itself (independent of TR).
    const Mat3i SmT = mat3i_transpose(S_inv);
    const int N[3] = {mesh.N1, mesh.N2, mesh.N3};
    const int s[3] = {mesh.shift[0] ? 1 : 0, mesh.shift[1] ? 1 : 0, mesh.shift[2] ? 1 : 0};

    for (int i1 = 0; i1 < N[0]; ++i1) {
        for (int i2 = 0; i2 < N[1]; ++i2) {
            for (int i3 = 0; i3 < N[2]; ++i3) {
                const int num[3] = {
                    2 * i1 + s[0],
                    2 * i2 + s[1],
                    2 * i3 + s[2],
                };
                Rational kf[3] = {
                    Rational{num[0], 2 * N[0]},
                    Rational{num[1], 2 * N[1]},
                    Rational{num[2], 2 * N[2]},
                };
                Rational kp[3]{};
                for (int r = 0; r < 3; ++r) {
                    kp[r] = Rational{SmT[r][0]} * kf[0] + Rational{SmT[r][1]} * kf[1]
                        + Rational{SmT[r][2]} * kf[2];
                }
                for (int r = 0; r < 3; ++r) {
                    const auto [w, nlat] = kp[r].wrap_mod_one();
                    (void)nlat;
                    const Rational q = w / Rational{1, 2 * N[r]};
                    if (q.den() != 1) {
                        return false;
                    }
                    const int nn = static_cast<int>(q.num());
                    if (((nn - s[r]) % 2) != 0) {
                        return false;
                    }
                    if (nn < 0 || nn >= 2 * N[r]) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

[[nodiscard]] std::array<int, 3> transform_k_num(
    const Mat3i& S_inv,
    int sign,
    const std::array<int, 3>& num,
    const MonkhorstPackMesh& mesh,
    std::array<std::int64_t, 3>& umklapp)
{
    const Mat3i SmT = mat3i_transpose(S_inv);
    const int N[3] = {mesh.N1, mesh.N2, mesh.N3};
    Rational kf[3] = {
        Rational{num[0], 2 * N[0]},
        Rational{num[1], 2 * N[1]},
        Rational{num[2], 2 * N[2]},
    };
    Rational kp[3]{};
    for (int r = 0; r < 3; ++r) {
        kp[r] = (Rational{SmT[r][0]} * kf[0] + Rational{SmT[r][1]} * kf[1]
                    + Rational{SmT[r][2]} * kf[2])
            * Rational{sign};
    }
    std::array<int, 3> out{};
    for (int r = 0; r < 3; ++r) {
        const auto [w, nlat] = kp[r].wrap_mod_one();
        umklapp[r] = nlat;
        const Rational q = w / Rational{1, 2 * N[r]};
        out[r] = mod_positive(static_cast<int>(q.num()), 2 * N[r]);
    }
    return out;
}

[[nodiscard]] std::size_t flat_index(const std::array<int, 3>& num, const MonkhorstPackMesh& mesh)
{
    const int s1 = mesh.shift[0] ? 1 : 0;
    const int s2 = mesh.shift[1] ? 1 : 0;
    const int s3 = mesh.shift[2] ? 1 : 0;
    const int i1 = (num[0] - s1) / 2;
    const int i2 = (num[1] - s2) / 2;
    const int i3 = (num[2] - s3) / 2;
    return static_cast<std::size_t>((i1 * mesh.N2 + i2) * mesh.N3 + i3);
}

/// Return extra_tr loop values and total reciprocal sign for one op.
[[nodiscard]] int reciprocal_sign(bool op_tr, bool extra_tr) noexcept
{
    const bool total_tr = (op_tr != extra_tr);
    return total_tr ? -1 : +1;
}

}  // namespace

std::array<int, 3> k_to_numerator(
    const std::array<double, 3>& k_frac, const MonkhorstPackMesh& mesh)
{
    const int N[3] = {mesh.N1, mesh.N2, mesh.N3};
    const int s[3] = {mesh.shift[0] ? 1 : 0, mesh.shift[1] ? 1 : 0, mesh.shift[2] ? 1 : 0};
    std::array<int, 3> num{};
    for (int d = 0; d < 3; ++d) {
        const Rational r = snap_to_rational(k_frac[d], 2 * std::max(N[d], 1) * 8);
        const auto [w, nlat] = r.wrap_mod_one();
        (void)nlat;
        const Rational q = w / Rational{1, 2 * N[d]};
        if (q.den() != 1) {
            throw std::runtime_error("k_to_numerator: k not on mesh");
        }
        num[d] = mod_positive(static_cast<int>(q.num()), 2 * N[d]);
        if (((num[d] - s[d]) % 2) != 0) {
            throw std::runtime_error("k_to_numerator: shift mismatch");
        }
    }
    return num;
}

std::array<double, 3> numerator_to_k(
    const std::array<int, 3>& num, const MonkhorstPackMesh& mesh)
{
    return {
        static_cast<double>(num[0]) / static_cast<double>(2 * mesh.N1),
        static_cast<double>(num[1]) / static_cast<double>(2 * mesh.N2),
        static_cast<double>(num[2]) / static_cast<double>(2 * mesh.N3),
    };
}

BrillouinZoneSymmetryMap reduce_brillouin_zone(
    const SpaceGroup& sg,
    const MonkhorstPackMesh& mesh,
    bool include_time_reversal)
{
    if (mesh.N1 < 1 || mesh.N2 < 1 || mesh.N3 < 1) {
        throw std::invalid_argument("reduce_brillouin_zone: invalid mesh");
    }

    BrillouinZoneSymmetryMap map;
    map.mesh = mesh;
    map.include_time_reversal = include_time_reversal && sg.has_global_time_reversal;

    for (std::size_t g = 0; g < sg.operations.size(); ++g) {
        if (grid_maps_to_itself(sg.operations[g].S_frac_inv, mesh)) {
            map.grid_compatible_ops.push_back(g);
        }
    }
    if (map.grid_compatible_ops.empty()) {
        throw std::runtime_error("reduce_brillouin_zone: no grid-compatible ops");
    }

    const int nfull = mesh.N1 * mesh.N2 * mesh.N3;
    map.full_k_frac.resize(static_cast<std::size_t>(nfull));
    map.ibz_parent_idx.assign(static_cast<std::size_t>(nfull), 0);
    map.reconstructing_op_idx.assign(static_cast<std::size_t>(nfull), 0);
    map.reconstructing_time_reversal.assign(static_cast<std::size_t>(nfull), false);
    map.reconstructing_umklapp.assign(static_cast<std::size_t>(nfull), {0, 0, 0});

    const int s1 = mesh.shift[0] ? 1 : 0;
    const int s2 = mesh.shift[1] ? 1 : 0;
    const int s3 = mesh.shift[2] ? 1 : 0;

    std::vector<std::array<int, 3>> all_num(static_cast<std::size_t>(nfull));
    for (int i1 = 0; i1 < mesh.N1; ++i1) {
        for (int i2 = 0; i2 < mesh.N2; ++i2) {
            for (int i3 = 0; i3 < mesh.N3; ++i3) {
                const std::size_t idx = static_cast<std::size_t>(
                    (i1 * mesh.N2 + i2) * mesh.N3 + i3);
                all_num[idx] = {2 * i1 + s1, 2 * i2 + s2, 2 * i3 + s3};
                map.full_k_frac[idx] = numerator_to_k(all_num[idx], mesh);
            }
        }
    }

    std::vector<char> visited(static_cast<std::size_t>(nfull), 0);
    std::vector<std::size_t> orbit_size;

    for (std::size_t seed = 0; seed < static_cast<std::size_t>(nfull); ++seed) {
        if (visited[seed]) {
            continue;
        }
        std::vector<std::size_t> orbit;
        std::unordered_map<NumKey, std::size_t, NumKeyHash> orbit_map;

        auto add_point = [&](const std::array<int, 3>& num, std::size_t op,
                             bool extra_tr, const std::array<std::int64_t, 3>& G) {
            const std::size_t f = flat_index(num, mesh);
            NumKey key{num[0], num[1], num[2]};
            if (orbit_map.find(key) == orbit_map.end()) {
                orbit_map.emplace(key, f);
                orbit.push_back(f);
                map.ibz_parent_idx[f] = map.ibz_k_frac.size();
                map.reconstructing_op_idx[f] = op;
                map.reconstructing_time_reversal[f] = extra_tr;
                map.reconstructing_umklapp[f] = G;
            }
        };

        add_point(all_num[seed], map.grid_compatible_ops.front(), false, {0, 0, 0});
        Mat3i I{{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
        for (std::size_t op : map.grid_compatible_ops) {
            if (sg.operations[op].S_frac == I && sg.operations[op].theta == +1) {
                map.reconstructing_op_idx[seed] = op;
                map.reconstructing_time_reversal[seed] = false;
                break;
            }
        }

        const int extra_tr_max = map.include_time_reversal ? 1 : 0;
        for (std::size_t op : map.grid_compatible_ops) {
            const bool op_tr = (sg.operations[op].theta == -1);
            for (int et = 0; et <= extra_tr_max; ++et) {
                const bool extra_tr = (et == 1);
                std::array<std::int64_t, 3> G{};
                const auto nump = transform_k_num(
                    sg.operations[op].S_frac_inv,
                    reciprocal_sign(op_tr, extra_tr),
                    all_num[seed], mesh, G);
                add_point(nump, op, extra_tr, G);
            }
        }

        std::size_t rep = *std::min_element(orbit.begin(), orbit.end());
        const std::size_t ibz_idx = map.ibz_k_frac.size();
        map.ibz_k_frac.push_back(map.full_k_frac[rep]);
        orbit_size.push_back(orbit.size());

        for (std::size_t f : orbit) {
            visited[f] = 1;
            map.ibz_parent_idx[f] = ibz_idx;
            bool found = false;
            for (std::size_t op : map.grid_compatible_ops) {
                const bool op_tr = (sg.operations[op].theta == -1);
                for (int et = 0; et <= extra_tr_max; ++et) {
                    const bool extra_tr = (et == 1);
                    std::array<std::int64_t, 3> G{};
                    const auto nump = transform_k_num(
                        sg.operations[op].S_frac_inv,
                        reciprocal_sign(op_tr, extra_tr),
                        all_num[rep], mesh, G);
                    if (flat_index(nump, mesh) == f) {
                        map.reconstructing_op_idx[f] = op;
                        map.reconstructing_time_reversal[f] = extra_tr;
                        map.reconstructing_umklapp[f] = G;
                        found = true;
                        break;
                    }
                }
                if (found) {
                    break;
                }
            }
        }
    }

    const double inv_n = 1.0 / static_cast<double>(nfull);
    map.ibz_weights.resize(map.ibz_k_frac.size());
    map.ibz_weights_rational.resize(map.ibz_k_frac.size());
    for (std::size_t i = 0; i < map.ibz_k_frac.size(); ++i) {
        map.ibz_weights[i] = static_cast<double>(orbit_size[i]) * inv_n;
        map.ibz_weights_rational[i] =
            Rational{static_cast<std::int64_t>(orbit_size[i]), nfull};
    }
    return map;
}

std::vector<LittleGroupElement> little_group(
    const SpaceGroup& sg,
    const std::array<double, 3>& k_frac,
    const MonkhorstPackMesh* mesh_for_exact,
    bool include_time_reversal)
{
    std::vector<LittleGroupElement> out;
    const bool allow_extra_tr = include_time_reversal && sg.has_global_time_reversal;
    const int extra_tr_max = allow_extra_tr ? 1 : 0;

    auto nearly_mod1 = [](const std::array<double, 3>& a, const std::array<double, 3>& b) {
        for (int i = 0; i < 3; ++i) {
            double d = a[i] - b[i];
            d -= std::floor(d + 1e-12);
            d = std::min(d, 1.0 - d);
            if (d > 1e-10) {
                return false;
            }
        }
        return true;
    };

    for (std::size_t g = 0; g < sg.operations.size(); ++g) {
        const bool op_tr = (sg.operations[g].theta == -1);
        for (int et = 0; et <= extra_tr_max; ++et) {
            const bool extra_tr = (et == 1);
            const int sign = reciprocal_sign(op_tr, extra_tr);
            const Mat3i SmT = mat3i_transpose(sg.operations[g].S_frac_inv);
            std::array<double, 3> kp{};
            for (int r = 0; r < 3; ++r) {
                kp[r] = static_cast<double>(sign)
                    * (SmT[r][0] * k_frac[0] + SmT[r][1] * k_frac[1]
                       + SmT[r][2] * k_frac[2]);
            }
            std::array<std::int64_t, 3> G{};
            std::array<double, 3> kpw{};
            for (int r = 0; r < 3; ++r) {
                const double nlat = std::floor(kp[r] + 1e-12);
                G[r] = static_cast<std::int64_t>(nlat);
                kpw[r] = kp[r] - nlat;
            }
            if (mesh_for_exact) {
                try {
                    std::array<std::int64_t, 3> G2{};
                    const auto num = k_to_numerator(k_frac, *mesh_for_exact);
                    const auto nump = transform_k_num(
                        sg.operations[g].S_frac_inv, sign, num, *mesh_for_exact, G2);
                    if (nump == num) {
                        out.push_back(LittleGroupElement{g, extra_tr, G2});
                    }
                    continue;
                } catch (...) {
                }
            }
            if (nearly_mod1(kpw, k_frac)) {
                out.push_back(LittleGroupElement{g, extra_tr, G});
            }
        }
    }
    return out;
}

}  // namespace mosaiq::wigner
