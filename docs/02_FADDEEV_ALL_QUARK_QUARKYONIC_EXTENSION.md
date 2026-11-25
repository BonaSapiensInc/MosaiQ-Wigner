# MosaiQ-Faddeev Extension: All-Quark Nuclear Structure & Quarkyonic Matter

**Status:** Forward Architecture Blueprint (Phase 2 / MW-Faddeev roadmap)  
**License Holder:** BonaSapiens Inc.  
**Scope:** How `MosaiQ-Wigner` extends — without breaking the MW-01/MW-02 constitution in [`01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md`](01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md) — to power **`MosaiQ-Faddeev`** for ab-initio **\(3A\)-quark** nuclear structure and **McLerran–Pisarski Quarkyonic Matter**.  
**Invariant:** Every color / flavor / spin / permutation CG, CFP, and recoupling coefficient is an algebraic square-root of exact rationals (\(\pm\sqrt{p/q}\)) or an exact floating evaluation free of ad-hoc numerical orthogonalization drift.

---

## 1. Physical Motivation

Point-nucleon potentials (\(NN\), chiral EFT truncated at nucleon fields) hide the color, flavor, and quark-exchange structure that dominates:

| Regime | Quark content | Why Wigner machinery is mandatory |
|--------|---------------|-----------------------------------|
| Single nucleon | \(3q\) (\(uud\), \(udd\)) | Color singlet + mixed-symmetry spin–flavor + Faddeev \(T\)-matrix |
| Deuteron / dibaryon | \(6q\) | Hidden-color \((\mathbf{8}\otimes\mathbf{8})_{\mathbf{1}}\) channels; quark Pauli core |
| \(^{3}\mathrm{He}/^{3}\mathrm{H}\), \(^{4}\mathrm{He}\) | \(9q\), \(12q\) | Multi-cluster CFPs, inter-baryon quark exchange \(\mathcal{A}_{\mathrm{inter}}\) |
| Quarkyonic matter | degenerate quark Fermi sea + \(3q\) shells at \(k_{F}\) | Color-singlet Faddeev clusters coexist with a deconfined Fermi sea (McLerran–Pisarski); finite-\(\mathbf{P}\) little groups on the Fermi surface |

**Quarkyonic Matter (McLerran–Pisarski):** at large \(N_{c}\) and intermediate baryon chemical potential \(\mu_{B}\), the bulk of the Fermi ball \(|\mathbf{k}|<k_{F}\) behaves as weakly interacting quarks (color confinement relaxed in the deep interior), while a shell of thickness \(\Delta\sim\Lambda_{\mathrm{QCD}}\) near \(k_{F}\) remains populated by **color-singlet three-quark baryonic correlations**. Solving that shell microscopically is a Faddeev problem on a momentum-space lattice whose symmetries are already owned by Phase-1 `SpaceGroup` / `BrillouinZone` / `LittleGroup`.

Five coupled algebras must be exact simultaneously:

1. Continuous rotations / Dirac spinors — \(SO(3)/SU(2)_{s}\) (+ parity).
2. Flavor / isospin — \(SU(2)_{I}\) / \(SU(3)_{F}\).
3. Color gauge singlets & hidden-color — \(SU(3)_{c}\).
4. Fermion antisymmetry — \(S_{3}\subset S_{3A}\), Young–Yamanouchi, CFP.
5. Finite COM momentum patches — crystallographic / helicity little groups \(G_{\mathbf{P}}\).

```mermaid
flowchart LR
    subgraph Phase1["Phase 1 — sealed"]
      W3j["3j / 6j / Gaunt"]
      Dreal["D_real CS-free"]
      SG["SpaceGroup + θ"]
      BZ["BZ + LittleGroup"]
      BT["BlochTransport"]
    end
    subgraph Phase2["Phase 2 — MW-Faddeev"]
      W9j["Wigner9j"]
      Jac["JacobiRecoupling"]
      SU3["Su3Algebra"]
      Sn["SymmetricGroupCfp"]
      Hel["HelicityCubicIrreps"]
    end
    Phase1 --> Phase2
    Phase2 --> FD["MosaiQ-Faddeev<br/>3A-quark + Quarkyonic"]
```

---

## 2. Pillar F-1 — Higher \(SU(2)\) Recoupling & Jacobi Partial Waves

**Proposed headers:** `Wigner9j.hpp`, `JacobiRecoupling.hpp`

### 2.1 Wigner \(9j\)

\[
\begin{Bmatrix}
j_{1} & j_{2} & j_{12}\\
j_{3} & j_{4} & j_{34}\\
j_{13} & j_{24} & J
\end{Bmatrix}
=
\sum_{x}(-1)^{2x}(2x+1)
\begin{Bmatrix}j_{1}&j_{2}&j_{12}\\j_{34}&J&x\end{Bmatrix}
\begin{Bmatrix}j_{3}&j_{4}&j_{34}\\j_{2}&x&j_{24}\end{Bmatrix}
\begin{Bmatrix}j_{13}&j_{24}&J\\x&j_{1}&j_{3}\end{Bmatrix}.
\]

Interface: all arguments `HalfInteger`. Implementation reuses Phase-1 `wigner_6j` (Racah log-gamma). Applications:

- \(LS\leftrightarrow jj\) for two-quark + spectator channels.
- Spin-tensor / one-gluon-exchange hyperfine matrix elements.
- Relativistic Dirac \(\kappa\)-channel orbital–spinor recoupling.

**Verification:** Biedenharn–Elliott identity and \(9j\) orthogonality / sum rules to `< 1e-14`.

### 2.2 Faddeev Jacobi permutation kernel

Jacobi momenta (mass-aware — equal-mass \(u,d\) **and** unequal-mass hypernuclear \(s\)):

\[
\mathbf{p}_{ij}
=
\frac{m_{j}\mathbf{k}_{i}-m_{i}\mathbf{k}_{j}}{m_{i}+m_{j}},
\qquad
\mathbf{q}_{k}
=
\frac{(m_{i}+m_{j})\mathbf{k}_{k}-m_{k}(\mathbf{k}_{i}+\mathbf{k}_{j})}{M}.
\]

Cyclic Faddeev components \(\alpha\in\{(12)3,(23)1,(31)2\}\) obey

\[
T_{\alpha}
=
t_{\alpha}\,G_{0}\,
(\mathcal{P}_{12}\mathcal{P}_{23}+\mathcal{P}_{13}\mathcal{P}_{23})\,
T_{\beta}+\cdots.
\]

Partial-wave matrix elements

\[
\langle p_{\alpha},q_{\alpha};\gamma_{\alpha}|
\mathcal{P}_{12}\mathcal{P}_{23}|
p_{\beta},q_{\beta};\gamma_{\beta}\rangle
\]

are built from Balian–Brezin / Raynal–Revai geometric coefficients assembled from `wigner_6j`, `wigner_9j`, and `clebsch_gordan`. Harmonic-oscillator / Gaussian benchmarks use Talmi–Moshinsky brackets (exact rational radicals).

Channel labels \(\gamma\) package \((l_{\rho},l_{\lambda},L;\,s_{12},S;\,J^{\pi};\,T;\,\mathrm{color})\).

---

## 3. Pillar F-2 — Exact \(SU(3)_{c}\) Color & \(SU(2)_{I}/SU(3)_{F}\) Flavor

**Proposed header:** `Su3Algebra.hpp`

### 3.1 Irrep data

Dynkin labels \((\lambda,\mu)\in\mathbb{Z}_{\ge 0}^{2}\):

\[
\dim(\lambda,\mu)=\tfrac12(\lambda+1)(\mu+1)(\lambda+\mu+2),
\qquad
C_{2}(\lambda,\mu)=\tfrac13(\lambda^{2}+\lambda\mu+\mu^{2}+3\lambda+3\mu).
\]

Gelfand–Tsetlin patterns carry hypercharge–isospin \((Y,I,I_{3})\) with `HalfInteger` / `Rational` weights. Gell-Mann generators \(T^{a}=\lambda^{a}/2\) (\(a=1..8\)).

### 3.2 Single baryon (\(N_{q}=3\))

\[
\mathbf{3}\otimes\mathbf{3}\otimes\mathbf{3}
=
\mathbf{1}_{(0,0)}^{A}
\oplus
\mathbf{8}_{(1,1)}^{MS}
\oplus
\mathbf{8}_{(1,1)}^{MA}
\oplus
\mathbf{10}_{(3,0)}^{S}.
\]

Physical nucleon / \(\Delta\) live in the color **antisymmetric singlet** \(\tfrac{1}{\sqrt{6}}\varepsilon_{abc}\). Color factor in the singlet:

\[
\langle\mathbf{1}|T_{i}^{a}\cdot T_{j}^{a}|\mathbf{1}\rangle = -\tfrac23.
\]

### 3.3 Multi-baryon & hidden color (\(N_{q}=6\))

The color-singlet subspace of \(\mathbf{3}^{\otimes 6}\) has dimension

\[
\boxed{\dim\bigl((\mathbf{3}^{\otimes 6})_{\mathbf{1}}\bigr)=5}.
\]

Only **one** state is an unpolarized product of two nucleon singlets \((\mathbf{1}\otimes\mathbf{1})_{\mathbf{1}}\). The remaining **four** are genuine **hidden-color** configurations:

\[
(\mathbf{8}\otimes\mathbf{8})_{\mathbf{1}},\quad
(\bar{\mathbf{3}}\otimes\mathbf{3})_{\mathbf{1}}\text{-type embeddings},\quad
(\mathbf{6}\otimes\bar{\mathbf{6}})_{\mathbf{1}}.
\]

When two quarks swap between nucleon clusters, \(SU(3)_{c}\) **isoscalar factors** and \(SU(3)\) \(6j\)-analogue recoupling matrices map the product basis onto the hidden-color basis. These coefficients are algebraic (square roots of rationals) and must be table-driven under `Su3Algebra`, never obtained by numerical SVD of Kronecker products.

Flavor \(SU(2)_{I}\) (and \(SU(3)_{F}\) for strangeness) reuses Phase-1 `HalfInteger` CG / 6j with exact isospin projections \(T=0,1,\ldots\).

---

## 4. Pillar F-3 — Symmetric Group \(S_{3}\subset S_{3A}\), Young–Yamanouchi & Quark Pauli Exchange

**Proposed header:** `SymmetricGroupCfp.hpp`

### 4.1 Young–Yamanouchi orthogonal representations

Partitions \([\lambda]\vdash N_{q}\) label irreps of \(S_{N_{q}}\). Adjacent transposition matrices in the Young–Yamanouchi basis have entries

\[
\langle\alpha|(i\,i{+}1)|\alpha\rangle = \pm\frac{1}{d},\qquad
\langle\alpha|(i\,i{+}1)|\beta\rangle = \sqrt{1-\frac{1}{d^{2}}},
\]

where \(d\) is the axial distance on the tableau — **exact rational radicals**, zero numerical Gram–Schmidt.

### 4.2 Total Fermi antisymmetry

Quarks are fermions: the full wavefunction

\[
|\mathrm{Color}\times\mathrm{Flavor}\times\mathrm{Spin}\times\mathrm{Space}\rangle
\]

must transform as the alternating irrep \([1^{N_{q}}]\) under every \((ij)\in S_{N_{q}}\). Inner-product coupling

\[
S_{n}^{\mathrm{color}}\times S_{n}^{\mathrm{spin}}\times S_{n}^{\mathrm{flavor}}\times S_{n}^{\mathrm{space}}
\;\longrightarrow\;
[1^{n}]_{\mathrm{total}}
\]

uses \(S_{n}\) Clebsch–Gordan coefficients and **Coefficients of Fractional Parentage (CFP)**

\[
\langle q^{n}[\lambda]\mid\}q^{n-1}[\lambda'],q\rangle,
\qquad
\langle(3q)_{A}(3q)_{B}\mid\mathcal{P}_{36}\mid(3q)_{A}(3q)_{B}\rangle.
\]

Three-quark cluster projectors: \([3]_{S}\), \([21]_{MS,MA}\), \([1^{3}]_{A}\).

### 4.3 Physical impact of quark Pauli exchange

The inter-cluster exchange operator (schematic RGM / quark-cluster form)

\[
\mathcal{A}_{\mathrm{inter}} \sim 1 - 9\,\hat{P}_{36}^{\mathrm{CFSX}}
\]

generates:

1. The **repulsive short-range nuclear core** without phenomenological meson cutoffs.
2. Momentum-space **Pauli blocking** between the quark Fermi sea (\(|\mathbf{k}|<k_{F}\)) and the Faddeev baryonic shell (\(|\mathbf{k}|\sim k_{F}\)) in Quarkyonic matter.

**Verification targets:** \(\mathcal{P}_{36}^{2}=I\), antisymmetrizer idempotency \(\mathcal{A}^{2}=\mathcal{A}\), and \(\dim((\mathbf{3}^{\otimes 6})_{\mathbf{1}})=5\) color completeness, all to `< 1e-14`.

---

## 5. Pillar F-4 — Quarkyonic Fermi-Surface Patches & Lattice Symmetry Bridge

**Proposed header:** `HelicityCubicIrreps.hpp` (alias roadmap name `QuarkyonicSymmetry.hpp`)

### 5.1 Reuse of Phase-1 engines

In Quarkyonic matter, baryonic correlations condense in a shell of thickness \(\Delta\sim\Lambda_{\mathrm{QCD}}\) around a quark Fermi sphere of radius \(k_{F}\), carrying nonzero trio COM momentum \(|\mathbf{P}|\sim 3k_{F}\). This spontaneously selects:

- continuum little group \(C_{\infty v}\) (helicity) in infinite nuclear matter, or
- discrete crystallographic / cubic little groups on a periodic box,

both already implemented as `little_group(sg, P_frac, mesh, include_TR)` with exact rational umklapp.

61-smooth Monkhorst–Pack meshes + `MosaiQ-Singleton-FFT` supply the momentum lattice; `BrillouinZoneSymmetryMap` supplies IBZ weights and reconstructing Seitz ops for star transport of Faddeev amplitudes.

### 5.2 Jacob–Wick helicity basis

\[
|J,M;\lambda_{1},\lambda_{2},\lambda_{3};\mathbf{P}\rangle
\]

with quark helicities \(\lambda_{i}=\pm\tfrac12\) (extendable to Dirac negative-energy / antiparticle parity \(\eta_{\bar{q}}\)). Projection onto discrete-torus irreps uses Lüscher-type mixing matrices for cubic double-group irreps

\[
G_{1}^{\pm},\; G_{2}^{\pm},\; H^{\pm}
\]

so `MosaiQ-Faddeev` runs seamlessly in both infinite continuum and periodic 3-D SingletonFFT lattices.

Dirac spinor double group \(SU(2)_{s}\times\mathrm{Parity}\) reuses Phase-1 `complex_wigner_D` for half-integer \(j\) (already implemented) plus explicit \(\kappa\) quantum numbers for upper/lower components.

### 5.3 Chiral / Quarkyonic spirals

Density or chiral spirals that break continuous rotations to a crystallographic subgroup are ordinary Shubnikov / space-group problems: encode the spiral wavevector as a magnetic ordering vector, let `find_space_group` (or a dedicated spiral search) emit \(G_{\mathbf{P}}\), and transport Faddeev \(T\)-matrices with the same `eff_tr` XOR law sealed in Document 01.

---

## 6. Proposed Header Roadmap & Zero-Breaking Integration

```text
include/mosaiq/wigner/
├── Rational.hpp              # Phase 1 — sealed
├── HalfInteger.hpp           # Phase 1 — sealed
├── WignerSymbols.hpp         # Phase 1 — 3j, CG, 6j, Gaunt
├── RotationMatrix.hpp        # Phase 1 — D_real, D_complex, solid harmonics
├── SpaceGroup.hpp            # Phase 1 — Seitz, Shubnikov θ
├── BrillouinZone.hpp         # Phase 1 — IBZ, little group
├── BlochTransport.hpp        # Phase 1 — U_spatial, eff_tr laws
├── Wigner9j.hpp              # Phase 2 — NEW
├── JacobiRecoupling.hpp      # Phase 2 — NEW
├── Su3Algebra.hpp            # Phase 2 — NEW
├── SymmetricGroupCfp.hpp     # Phase 2 — NEW
└── HelicityCubicIrreps.hpp   # Phase 2 — NEW
```

| Header | Key types / APIs (sketch) |
|--------|---------------------------|
| `Wigner9j.hpp` | `wigner_9j(j1..J)` → `double`; sum-rule tests |
| `JacobiRecoupling.hpp` | `JacobiChannel{lρ,lλ,L,s12,S,J,T,...}`; `permutation_kernel_pw(...)` |
| `Su3Algebra.hpp` | `Su3Irrep{lambda,mu}`; `color_singlet_dim(n_quarks)`; isoscalar factors; Gell-Mann \(C_{2}\) |
| `SymmetricGroupCfp.hpp` | `YoungDiagram`; `yamanouchi_adjacent(i)`; `cfp(...)`; `quark_exchange_P36(...)` |
| `HelicityCubicIrreps.hpp` | `HelicityState`; `project_to_cubic_double_group(P, J, lambdas)` |

**Integration rules (non-negotiable):**

1. Phase-2 code **must not** alter `D_real`, `eff_tr`, Seitz rewind, or retarded transport laws.
2. All new CG / CFP tables ship with exact-rational certificates or `<1e-14` float gates mirroring MW-02.
3. `MOSAIQ_WIGNER_AS_SUBPROJECT` remains the Keldysh consumption path; Faddeev links `mosaiq::wigner` the same way.
4. Quarkyonic finite-\(\mathbf{P}\) work calls existing `little_group` / `transport_*` before inventing parallel TR logic.

### 6.1 Target verification matrix

| Identity | Bound |
|----------|-------|
| Biedenharn–Elliott / \(9j\) sum rules | `< 1e-14` |
| \(\dim((\mathbf{3}^{\otimes 6})_{\mathbf{1}})=5\) | exact integer |
| \(\mathcal{P}_{36}^{2}=I\) | `< 1e-14` |
| \(\mathcal{A}^{2}=\mathcal{A}\) (antisymmetrizer) | `< 1e-14` |
| Raynal–Revai kernel unitarity on equal-mass PW | `< 1e-13` |
| Cubic double-group projection idempotency | `< 1e-14` |

---

## 7. Ecosystem Position

| Consumer | Uses from Wigner |
|----------|------------------|
| `MosaiQ-Keldysh` | Phase-1 space groups, IBZ, Bloch AO transport, CS-free \(D_{\mathrm{real}}\) |
| `MosaiQ-Hodge` | Point/space-group reps on forms; little-group projectors |
| `MosaiQ-Faddeev` | Phase-1 + Pillars F-1…F-4; Quarkyonic \(G_{\mathbf{P}}\) bridge |
| `MosaiQ-Singleton-FFT` | Shared 61-smooth torus layout for momentum lattices |

This blueprint does **not** implement Phase-2 symbols. It freezes the interfaces and algebraic contracts so future agents cannot silently replace hidden-color bases, Young–Yamanouchi signs, or helicity↔cubic mixing with numerically drifted substitutes.

---

## 8. Revision History

| EO | Seal |
|----|------|
| MW-03 | Author this Faddeev / All-Quark Quarkyonic extension blueprint; no Phase-1 source changes |
