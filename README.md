# MosaiQ-Wigner

Zero-dependency C++20 library for exact crystallographic symmetry, non-symmorphic
space groups, MosaiQ CS-free real / spinor Wigner rotations, and 61-smooth
Brillouin-zone reduction — engineered for direct plug-in to `MosaiQ-Keldysh`.

## Build

```bash
cmake -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

No network fetches. Pure C++20 standard library.

### Subproject (MosaiQ-Keldysh)

When consumed via `cmake/MosaiqExternalModules.cmake`, the parent sets
`MOSAIQ_WIGNER_AS_SUBPROJECT=ON` (skips this repo’s standalone ctest binary).
Resolve order: `MOSAIQ_WIGNER_SOURCE_DIR` → `external/MosaiQ-Wigner` →
`../MosaiQ-Wigner`. Link target: `mosaiq::wigner` (Keldysh facade
`mosaiq::external_wigner`).

## Namespace

`mosaiq::wigner` (CMake target `mosaiq::wigner`).

## Documentation

Authoritative mathematical seals (do not re-derive phases downstream):

- [`docs/01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md`](docs/01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md) — MW-01/MW-02 implementation constitution (Rational / HalfInteger, CS-free \(D_{\mathrm{real}}\), Seitz / Shubnikov, IBZ, Bloch AO + retarded transport).
- [`docs/02_FADDEEV_ALL_QUARK_QUARKYONIC_EXTENSION.md`](docs/02_FADDEEV_ALL_QUARK_QUARKYONIC_EXTENSION.md) — Phase-2 roadmap for `MosaiQ-Faddeev`: \(9j\) / Jacobi PW, \(SU(3)_{c}\) hidden color, \(S_{3A}\) CFP / quark Pauli, Quarkyonic \(G_{\mathbf{P}}\) helicity bridge.

## Convention lock (critical)

Real tesseral harmonics match `MosaiQ-Keldysh` `SphericalTransformation.cpp`
(CS-free): for \(l=1\), \(m=+1 \mapsto x\), \(m=0 \mapsto z\), \(m=-1 \mapsto y\)
(up to the common \(\sqrt{3/4\pi}/r\) factor on spherical harmonics).

Lattice matrices store columns \(\mathbf{a}_1,\mathbf{a}_2,\mathbf{a}_3\):
\(\mathbf{r}_{\mathrm{cart}} = A \mathbf{f}\),
\(\mathbf{k}_{\mathrm{cart}} = 2\pi A^{-T} \mathbf{k}_{\mathrm{frac}}\).

## Dual license

AGPLv3 (`LICENSE`) + commercial terms (`LICENSE-COMMERCIAL.md`).
