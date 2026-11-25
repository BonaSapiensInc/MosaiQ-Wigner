#pragma once

#include "mosaiq/wigner/Rational.hpp"
#include "mosaiq/wigner/RotationMatrix.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace mosaiq::wigner {

struct AtomSite {
    int species_id{0};
    std::array<Rational, 3> pos_frac{};
    std::array<double, 3> magmom_cart{0.0, 0.0, 0.0};

    [[nodiscard]] static AtomSite from_doubles(
        int species,
        double x, double y, double z,
        std::array<double, 3> magmom = {0.0, 0.0, 0.0},
        std::int64_t max_den = 1440)
    {
        return AtomSite{
            species,
            {snap_to_rational(x, max_den),
             snap_to_rational(y, max_den),
             snap_to_rational(z, max_den)},
            magmom,
        };
    }
};

struct CrystalStructure {
    /// Columns are Cartesian lattice vectors a1, a2, a3.
    /// r_cart = A · f,  k_cart = 2π A^{-T} · k_frac.
    Mat3d lattice_vectors{};
    std::vector<AtomSite> atoms{};
};

struct SpaceGroupOperation {
    Mat3i S_frac{};
    Mat3i S_frac_inv{};
    Mat3d R_cart{};
    std::array<Rational, 3> t_frac{};
    std::vector<std::size_t> atom_perm{};
    std::vector<std::array<std::int64_t, 3>> atom_lattice_shift{};
    /// Shubnikov flag: +1 spatial only, −1 includes time-reversal.
    int theta{+1};
};

struct SpaceGroup {
    CrystalStructure crystal{};
    std::vector<SpaceGroupOperation> operations{};
    std::vector<std::vector<std::size_t>> mult_table{};
    std::vector<std::size_t> inv_idx{};
    bool has_global_time_reversal{true};
};

struct SpaceGroupOptions {
    double metric_tol{1e-8};
    double position_tol{1e-8};
    int s_entry_bound{1};  // enumerate S entries in [−bound, +bound]
    bool search_magnetic{true};
};

[[nodiscard]] SpaceGroup find_space_group(
    const CrystalStructure& crystal,
    const SpaceGroupOptions& opt = {});

[[nodiscard]] Mat3i mat3i_mul(const Mat3i& A, const Mat3i& B);
[[nodiscard]] Mat3i mat3i_transpose(const Mat3i& A);
[[nodiscard]] std::int64_t mat3i_det(const Mat3i& A);
[[nodiscard]] Mat3i mat3i_inverse(const Mat3i& A);

}  // namespace mosaiq::wigner
