# MosaiQ-Faddeev Extension: All-Quark Nuclear Structure & Quarkyonic Matter

**Status:** Authoritative Architecture Specification (Implemented & Sealed by EO MW-04 / MW-05 — 21,240 F1–F6 checks; repository release **v1.0.0**, current suite **21,285** including Gate F7)  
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
      SR["SignedRadical<br/>exact σ√(p/q)"]
    end
    SR --> SU3
    SR --> Sn
    Phase1 --> Phase2
    Phase2 --> FD["MosaiQ-Faddeev<br/>3A-quark + Quarkyonic"]
```

---

## 2. Pillar F-1 — Higher \(SU(2)\) Recoupling & Jacobi Partial Waves

**Implemented headers:** `Wigner9j.hpp`, `JacobiRecoupling.hpp` (exact radicals via `SignedRadical.hpp`)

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

are built from Balian–Brezin / Raynal–Revai geometric coefficients assembled from `wigner_6j`, `wigner_9j`, and `clebsch_gordan`.

Channel labels \(\gamma\) package \((l_{\rho},l_{\lambda},L;\,s_{12},S;\,J^{\pi};\,T;\,\mathrm{color})\).

#### 2.2.1 Dual-basis architecture (MW-05)

The permutation kernel \(\mathcal{P}_{\alpha\leftarrow\beta}\) is delivered in **two** mutually consistent radial bases, selected by the physics of the shell:

| Basis | Regime | Why |
|-------|--------|-----|
| **Gaussian harmonic oscillator (HO)** | Localized \(3q\) shells near \(k_{F}\) (color-singlet baryonic correlations) | Finite-dimensional, closed under Jacobi rotation: Talmi–Moshinsky brackets are exact, so \(\mathcal{P}\) is a finite orthogonal matrix on a fixed oscillator shell \(N\) |
| **Spherical Bessel (continuum plane wave)** | Deconfined Quarkyonic Fermi sea \(\lvert\mathbf{k}\rvert<k_{F}\) | Unbounded, non-localized momenta; kernel evaluated pointwise in \((q_{\alpha},q_{\beta},u=\cos\theta)\) |

**Gaussian HO basis.** State label `HOJacobiState` \(=(n_{\rho},l_{\rho},n_{\lambda},l_{\lambda},L;\,s_{12},s_{3},S;\,J)\); the shell is \(N=2(n_{\rho}+n_{\lambda})+l_{\rho}+l_{\lambda}\) with spatial parity \((-1)^{N}\). `enumerate_ho_jacobi_shell(N_shell, J, parity, spins)` builds the complete shell basis. Radial functions `ho_radial_R(n,l,r,b)` carry the lock

\[
R_{nl}(r;b)>0\ \ (r\to0^{+}),\qquad
R_{nl}\propto r^{l}\,L_{n}^{\,l+1/2}\!\bigl(r^{2}/b^{2}\bigr)\,e^{-r^{2}/2b^{2}}\quad(\text{\(+\)Laguerre, no extra }(-1)^{n}).
\]

The 1D bracket `talmi_1d_bracket(n_x,N_x;n'_x,N'_x;c,s)` is the exact orthogonal rotation of the 1D oscillator pair \((n_x,N_x)\) by angle \(\phi\) (\(c=\cos\phi,\ s=\sin\phi\)); the 3D general-mass bracket `talmi_moshinsky_bracket(n_ρ,l_ρ,n_λ,l_λ,L; n'_ρ,l'_ρ,n'_λ,l'_λ; cosφ, sinφ)` is assembled algebraically in Cartesian form (Condon–Shortley \(Y_{lm}\); shell- and parity-diagonal; \(M\)-independent). The HO Faddeev matrix

\[
\bigl[P_{\alpha\leftarrow\beta}\bigr]_{\gamma\gamma'}
=
\underbrace{\langle n_{\rho}l_{\rho}n_{\lambda}l_{\lambda};L\mid n'_{\rho}l'_{\rho}n'_{\lambda}l'_{\lambda};L\rangle_{\phi_{\alpha\beta}}}_{\texttt{talmi\_moshinsky\_bracket}}
\times
\underbrace{\langle (s_{12}s_{3})S\mid(s'_{12}s'_{3})S\rangle_{\alpha\beta}}_{\text{exact 3-spin CG recoupling}}
\]

is returned by `ho_faddeev_permutation_matrix(states, kin, alpha, beta)` (row-major `std::vector<double>`).

**Spherical Bessel basis.** Continuum momenta are connected to the HO basis by the analytic radial overlap `ho_spherical_bessel_overlap(n,l,k,b)` \(=I_{nl}(k;b)\) between \(j_{l}(kr)\) and \(R_{nl}(r;b)\) (closed form, no quadrature). The geometric kernel `spherical_bessel_pw_kernel(γ_α, γ_β, q_α, q_β, u, kin, α, β)` (Glöckle spin–orbital surface factor) uses `JacobiChannel{l_ρ,l_λ,L,s12,s3,S,J}` and the exact shifted momenta from `shifted_jacobi_momenta(q_α,q_β,u,kin,α,β)` \(\to\) `ShiftedJacobiMomenta{p_α,p_β,cos(p_α,q_α),cos(p_β,q_α)}`.

**Kinematics.** `JacobiKinematics{mass[3]}` supports **general** masses (equal-mass \(u,d\) and hypernuclear \(s\)). Cyclic partitions are \(\alpha=0:(12)3,\ 1:(23)1,\ 2:(31)2\) via `pair_spectator(α)`; `mu_pair(α)`, `mu_spectator(α)` give the reduced masses, and `rotation_cos_sin(α,β)` returns \((\cos\phi,\sin\phi)\) of the orthogonal rotation of mass-normalized Jacobi unit vectors

\[
\hat{\rho}_{\alpha}=\cos\phi\,\hat{\rho}_{\beta}+\sin\phi\,\hat{\lambda}_{\beta},\qquad
\hat{\lambda}_{\alpha}=-\sin\phi\,\hat{\rho}_{\beta}+\cos\phi\,\hat{\lambda}_{\beta}.
\]

For **equal masses** the rotation is exactly

\[
\boxed{\cos\phi=-\tfrac12,\qquad \lvert\sin\phi\rvert=\tfrac{\sqrt3}{2}}
\]

(verified to `< 1e-14`), so \(\mathcal{P}_{\alpha\beta}\) is a rotation by \(\pm 2\pi/3\) in the \((\rho,\lambda)\) plane.

**Gate F3 bounds** (HO shells \(N\le5\), equal **and** unequal mass):

| Identity | Bound |
|----------|-------|
| 1D Talmi bracket orthogonality | `< 1e-14` |
| `ho_radial_R` sign / origin lock (\(R>0\) at \(r\to0^{+}\), +Laguerre) | `< 1e-15` |
| Equal-mass \(\cos\phi=-\tfrac12\), \(\lvert\sin\phi\rvert=\tfrac{\sqrt3}{2}\) | `< 1e-14` |
| 6D collocation: \(\Psi(\boldsymbol\rho_{\alpha},\boldsymbol\lambda_{\alpha})\) vs. bracket-rotated \(\Psi\) in \(\beta\) | `< 1e-13` |
| \(P^{T}P=I\) (HO Faddeev orthogonality) | `< 1e-13` |
| \(P^{3}=I\) (equal-mass cyclic closure) / cyclic product \(P_{\alpha\leftarrow\beta}P_{\beta\leftarrow\gamma}P_{\gamma\leftarrow\alpha}=I\) (unequal mass) | `< 1e-13` |
| Spherical-Bessel kernel \(\leftrightarrow\) HO overlap × spin × \(\sqrt{(2L_{\alpha}+1)(2L_{\beta}+1)}\) at identical kinematics | `< 1e-13` |

---

## 3. Pillar F-2 — Exact \(SU(3)_{c}\) Color & \(SU(2)_{I}/SU(3)_{F}\) Flavor

**Implemented header:** `Su3Algebra.hpp` (`Su3Irrep`, `color_singlet_dim`, `gell_mann_matrices`, `SixQuarkColorBasis`, `three_quark_color_factor`)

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

**Implemented header:** `SymmetricGroupCfp.hpp` (Young–Yamanouchi irreps, \(3q\) CFS states, \(6q\) \((0s)^{6}\) NN channels)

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

**Verified exact \((0s)^{6}\) deuteron anchors (Quark-Cluster / RGM).** In the \((0s)^{6}\) limit the spatial part is totally symmetric, so the exchange problem reduces to the color–flavor–spin (CFS) space. For the deuteron channel \(\lvert NN(S{=}1,I{=}0)\rangle=\sum\langle\tfrac12M_{1}\tfrac12M_{2}|1M_{S}\rangle\langle\tfrac12T_{1}\tfrac12T_{2}|0M_{I}\rangle\,|N_{M_{1}T_{1}}\rangle_{123}\otimes|N_{M_{2}T_{2}}\rangle_{456}\) (built by `build_nn_state`; quark labels \(0..5\) \(\leftrightarrow\) physical \(1..6\); \(s,f\) bits \(0\leftrightarrow+\tfrac12\ (\uparrow/u)\), \(1\leftrightarrow-\tfrac12\ (\downarrow/d)\)):

\[
\boxed{\langle NN(1,0)\,|\,\hat{P}_{36}^{\mathrm{CFS}}\,|\,NN(1,0)\rangle=-\frac{1}{81}},
\qquad
\boxed{\langle NN(1,0)\,|\,\mathcal{A}_{\mathrm{inter}}\,|\,NN(1,0)\rangle=\frac{1}{9}}.
\]

The inter-cluster antisymmetrizer is the 20-left-coset form over \(S_{6}/(S_{3}\times S_{3})\):

\[
\mathcal{A}_{\mathrm{inter}}
=\frac{1}{20}\sum_{g\in S_{6}/(S_{3}\times S_{3})}\mathrm{sgn}(g)\,g
=\frac{1}{20}\Bigl(1-\sum_{9}P_{ij}+\sum_{9}P_{ij}P_{kl}-P_{14}P_{25}P_{36}\Bigr),
\]

so that \(\langle\mathcal{A}_{\mathrm{inter}}\rangle=\tfrac{1}{20}\bigl(1-9\langle P_{36}\rangle+9\langle P_{25}P_{36}\rangle-\langle P_{14}P_{25}P_{36}\rangle\bigr)\) (`six_quark_antisymmetrizer_norm`). On a state already antisymmetric inside \((123)\) and \((456)\) this operator **equals** the full six-quark antisymmetrizer \(\tfrac{1}{720}\sum_{\pi}\mathrm{sgn}(\pi)\,\pi\) (`apply_inter_cluster_antisymmetrizer`), hence is idempotent: \(\mathcal{A}_{\mathrm{inter}}^{2}=\mathcal{A}_{\mathrm{inter}}\) on the 20-coset space and \((1+P_{k,k+1})\,\mathcal{A}_{\mathrm{inter}}\psi=0\) for all adjacent \(k\) (`six_quark_inter_antisymmetrizer_idempotency_error`). The value \(\tfrac19\) is the CFS norm kernel of the Pauli-allowed deuteron fraction.

**Gate F5 verification targets:** \(\mathcal{P}_{36}^{2}=I\), 20-coset \(\mathcal{A}_{\mathrm{inter}}\) idempotency \(\mathcal{A}^{2}=\mathcal{A}\), the exact anchors \(-\tfrac1{81}\) and \(\tfrac19\), Young–Yamanouchi orthogonality / homomorphism, and \(\dim((\mathbf{3}^{\otimes 6})_{\mathbf{1}})=5\) color completeness, all to `< 1e-14`.

---

## 5. Pillar F-4 — Quarkyonic Fermi-Surface Patches & Lattice Symmetry Bridge

**Implemented header:** `HelicityCubicIrreps.hpp` (alias roadmap name `QuarkyonicSymmetry.hpp`)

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

## 6. Header Roadmap & Zero-Breaking Integration

```text
include/mosaiq/wigner/
├── Rational.hpp              # Phase 1 — sealed
├── HalfInteger.hpp           # Phase 1 — sealed
├── WignerSymbols.hpp         # Phase 1 — 3j, CG, 6j, Gaunt
├── RotationMatrix.hpp        # Phase 1 — D_real, D_complex, solid harmonics
├── SpaceGroup.hpp            # Phase 1 — Seitz, Shubnikov θ
├── BrillouinZone.hpp         # Phase 1 — IBZ, little group
├── BlochTransport.hpp        # Phase 1 — U_spatial, eff_tr laws
├── SignedRadical.hpp         # Phase 2 — exact σ√(p/q) (foundation for Su3 / Sn tables)
├── Wigner9j.hpp              # Phase 2 — implemented
├── JacobiRecoupling.hpp      # Phase 2 — implemented (dual basis: HO + spherical Bessel)
├── Su3Algebra.hpp            # Phase 2 — implemented
├── SymmetricGroupCfp.hpp     # Phase 2 — implemented
└── HelicityCubicIrreps.hpp   # Phase 2 — implemented
```

| Header | Implemented types / APIs |
|--------|--------------------------|
| `SignedRadical.hpp` | `SignedRadical` \(=\sigma\sqrt{r}\), \(\sigma\in\{-1,0,+1\}\), \(r\in\mathbb{Q}_{\ge0}\) (canonical: \(r=0\Leftrightarrow\sigma=0\)); `from_rational`, `from_signed_radicand`, `sign()`, `radicand()`, `square_signed()`, `to_double()`, exact `*`, `/`, unary `-`, `==` |
| `Wigner9j.hpp` | `wigner_9j(j1,j2,j12,j3,j4,j34,j13,j24,J)` → `double`; `ls_to_jj_coefficient(l1,s1,j1,l2,s2,j2,L,S,J)` |
| `JacobiRecoupling.hpp` | **Kinematics:** `JacobiKinematics{mass[3]}` (`pair_spectator`, `mu_pair`, `mu_spectator`, `rotation_cos_sin`). **Channels:** `JacobiChannel`, `HOJacobiState`, `ShiftedJacobiMomenta`. **HO basis:** `ho_radial_R`, `associated_laguerre`, `talmi_1d_bracket`, `talmi_moshinsky_bracket`, `enumerate_ho_jacobi_shell`, `ho_faddeev_permutation_matrix`. **Continuum:** `spherical_bessel_j`, `ho_spherical_bessel_overlap`, `shifted_jacobi_momenta`, `spherical_bessel_pw_kernel` |
| `Su3Algebra.hpp` | `Su3Irrep{lambda,mu}` (`dim()`, `casimir_c2()` exact `Rational`); `color_singlet_dim(n_quarks)`; `gell_mann_matrices()`, `su3_generators_T()`; `SixQuarkColorBasis` (5 orthonormal `SignedRadical` singlets in \(3^{6}=729\), exact `P36`, `P36_double()`); `build_six_quark_color_basis()`; `three_quark_color_singlet()`; `three_quark_color_factor(i,j)` |
| `SymmetricGroupCfp.hpp` | **Young–Yamanouchi:** `YoungDiagram`, `StandardTableau`, `irrep_dimension`, `enumerate_standard_tableaux`, `axial_distance`, `yamanouchi_adjacent_transposition` (exact `SignedRadical`), `yamanouchi_permutation_matrix`. **\(3q\) CFS (dim \(1728\)):** `cfs_index`, `ThreeQuarkCFSState`, `nucleon_cfs_state`, `delta_cfs_state`, `apply_quark_permutation_cfs`. **\(6q\) \((0s)^{6}\):** `SixQuarkNNChannel`, `SixQuarkSparseState`, `build_nn_state`, `apply_six_quark_permutation_cfs`, `six_quark_dot`, `apply_inter_cluster_antisymmetrizer`, `six_quark_P36_cfs_expectation`, `six_quark_antisymmetrizer_norm`, `six_quark_inter_antisymmetrizer_idempotency_error`, `apply_P36_cfs_two_baryon` |
| `HelicityCubicIrreps.hpp` | **\(O_h^{D}\) (order 96):** `CubicDoubleIrrep{G1±,G2±,H±}`, `cubic_double_irrep_dim`, `spinor_double_group_D`, `cubic_double_group_projector(irrep,J,η)`, `cubic_double_group_character`, `enumerate_oh_rotations`. **Little group:** `QuarkyonicLittleGroup`, `quarkyonic_com_little_group`. **Helicity:** `HelicityThreeQuarkState`, `helicity_basis_index`, `helicity_parity_phase`, `jacob_wick_helicity_amplitudes`, `make_helicity_three_quark_state` |

**Integration rules (non-negotiable):**

1. Phase-2 code **must not** alter `D_real`, `eff_tr`, Seitz rewind, or retarded transport laws.
2. All new CG / CFP tables ship with exact-rational certificates or `<1e-14` float gates mirroring MW-02.
3. `MOSAIQ_WIGNER_AS_SUBPROJECT` remains the Keldysh consumption path; Faddeev links `mosaiq::wigner` the same way.
4. Quarkyonic finite-\(\mathbf{P}\) work calls existing `little_group` / `transport_*` before inventing parallel TR logic.

### 6.1 Verification matrix (`tests/test_wigner_faddeev.cpp`)

| Gate | Identity | Bound |
|------|----------|-------|
| F1 | `SignedRadical` exact algebra (closure under \(\times,\,/\), canonical form) | exact |
| F2 | Biedenharn–Elliott / \(9j\) orthogonality & sum rules; \(LS\leftrightarrow jj\) | `< 1e-14` |
| F3 | HO Faddeev \(P^{T}P=I\), \(P^{3}=I\) (equal mass) / cyclic product (unequal mass); 6D collocation \(N\le5\); \(\cos\phi=-\tfrac12\), \(\lvert\sin\phi\rvert=\tfrac{\sqrt3}{2}\); spherical-Bessel kernel \(\leftrightarrow\) HO overlap | `< 1e-13` (collocation / \(P\)), `< 1e-14` (angles, Talmi 1D) |
| F4 | \(\dim((\mathbf{3}^{\otimes 6})_{\mathbf{1}})=5\); \(\langle\mathbf{1}\vert T_{i}\!\cdot\!T_{j}\vert\mathbf{1}\rangle=-\tfrac23\) | exact integer; `< 1e-12` |
| F5 | Young–Yamanouchi orthogonality / homomorphism | `< 1e-14` |
| F5 | \(\mathcal{P}_{36}^{2}=I\) on \(6q\) \(NN(1,0)\) | `< 1e-14` |
| F5 | 20-coset \(\mathcal{A}_{\mathrm{inter}}\) idempotency (\(\mathcal{A}^{2}=\mathcal{A}\), \((1+P_{k,k+1})\Phi=0\)) | `< 1e-14` |
| F5 | RGM anchors \(\langle P_{36}^{\mathrm{CFS}}\rangle=-\tfrac1{81}\), \(\langle\mathcal{A}_{\mathrm{inter}}\rangle=\tfrac19\) on \(NN(1,0)\) | `< 1e-14` |
| F6 | \(\lvert O_h\rvert=48\); \(O_h^{D}\) character orthogonality | `< 1e-14` |
| F6 | Cubic double-group projector idempotency, \(\mathrm{tr}\,P_{\Gamma}\) multiplicity, mutual orthogonality \(P_{\Gamma}P_{\Gamma'}=0\), completeness \(\sum_{\Gamma}P_{\Gamma}=I\) | `< 1e-14` |

**Totals (MW-04 / MW-05 seal):** 21,240 `faddeev` checks (Gates F1–F6) + 3,112 Phase-1 checks, 0 failures.  
**Current suite (post MW-06 / v1.0.0):** 21,285 `faddeev` checks (Gates F1–F7) + 3,112 Phase-1 checks, 0 failures.

---

## 7. Ecosystem Position

| Consumer | Uses from Wigner |
|----------|------------------|
| `MosaiQ-Keldysh` | Phase-1 space groups, IBZ, Bloch AO transport, CS-free \(D_{\mathrm{real}}\) |
| `MosaiQ-Hodge` | Point/space-group reps on forms; little-group projectors |
| `MosaiQ-Faddeev` | Phase-1 + Pillars F-1…F-4; Quarkyonic \(G_{\mathbf{P}}\) bridge |
| `MosaiQ-Singleton-FFT` | Shared 61-smooth torus layout for momentum lattices |
| Electroweak extension ([`03_…`](03_ELECTROWEAK_CHIRAL_SYMMETRY_EXTENSION.md)) | `SignedRadical`, `SymmetricGroupCfp` CFS / \(6q\) anchors, `Su3Algebra` color Fierz, `HelicityCubicIrreps` \(O_h^{D}\) |

**MW-04 / MW-05 seal.** The Phase-2 symbols (`SignedRadical`, `Wigner9j`, `JacobiRecoupling`, `Su3Algebra`, `SymmetricGroupCfp`, `HelicityCubicIrreps`) are implemented and sealed by **21,240** `faddeev` checks plus the **3,112** Phase-1 checks. Their interfaces and algebraic contracts are frozen: hidden-color bases, Young–Yamanouchi signs, and helicity↔cubic mixing must not be replaced with numerically drifted substitutes.

---

## 8. Revision History

| EO | Seal |
|----|------|
| MW-03 | Author this Faddeev / All-Quark Quarkyonic extension blueprint; no Phase-1 source changes |
| MW-04 | Implement Phase-2 symbols: `SignedRadical`, `Wigner9j`, `Su3Algebra` (5-singlet \(6q\) color basis), `SymmetricGroupCfp` (Young–Yamanouchi, \(3q\) CFS, \(6q\) \((0s)^{6}\) RGM anchors), `HelicityCubicIrreps` (\(O_h^{D}\)); no Phase-1 source changes |
| MW-05 | Dual-basis `JacobiRecoupling` (Gaussian HO + spherical Bessel, general-mass cyclic \(\alpha\)); Gate F3 collocation / \(P^{3}=I\) / \(P^{T}P=I\); seal 21,240 `faddeev` + 3,112 Phase-1 checks |
| MW-06 | Electroweak & chiral extension authored (`03_…`); no MW-04 / MW-05 source edits |
