# MosaiQ-Wigner: Symmetry Engine Mathematical & Implementation Specification

**Status:** Authoritative Architecture Specification (Phase-1 constitution sealed by EO MW-01 / MW-02; repository release **v1.0.0**)  
**License Holder:** BonaSapiens Inc.  
**Scope:** Exact crystallographic / Shubnikov space groups, MosaiQ CS-free real & spinor Wigner rotations, 61-smooth Brillouin-zone reduction, and lattice-periodic Bloch AO transport for `MosaiQ-Keldysh`, `MosaiQ-Hodge`, and `MosaiQ-Faddeev`.  
**Invariant:** Downstream agents **must not** re-derive phases, Condon–Shortley signs, reciprocal TR signs, or retarded transport laws. This document is the algebraic constitution.

---

## 1. Bona Sapiens Determinism Contract

| Rule | Statement |
|------|-----------|
| Zero deps | Pure C++20 standard library. No network fetches, no BLAS/LAPACK, no external CG tables. |
| Exact types | Lattice fractions, IBZ weights, and torus wraps live in `Rational`. Angular momenta live in `HalfInteger` (`2j ∈ ℤ`). |
| Phase lock | MosaiQ CS-free real harmonics match `MosaiQ-Keldysh` `SphericalTransformation.cpp` byte-for-byte in polynomial coefficients. |
| TR XOR | Effective time-reversal is `eff_tr = (op.theta == -1) != extra_tr`. Never fold TR into the spatial Bloch phase **and** conjugate afterwards. |
| Verification | `tests/test_wigner.cpp`: **3112** checks, **0** failures; gates `< 1e-13` (rotations / transport), `< 1e-14` (Gaunt, orthogonality). |

```mermaid
flowchart TD
    A["CrystalStructure<br/>A, τ_a, m_a"] --> B["SpaceGroup<br/>Seitz + θ_g + R_g,a"]
    B --> C["BrillouinZone<br/>61-smooth IBZ orbits"]
    B --> D["RotationMatrix<br/>D_real via U conj(D_c) U†"]
    C --> E["BlochTransport<br/>U_spatial + eff_tr laws"]
    D --> E
    E --> F["MosaiQ-Keldysh / Hodge / Faddeev"]
```

| Module | Header / Source | Responsibility |
|--------|-----------------|----------------|
| Exact rationals | `Rational.hpp` | Canonical `ℚ`, overflow-safe arithmetic, `wrap_mod_one`, `snap_to_rational` |
| Angular momentum | `HalfInteger.hpp`, `WignerSymbols.hpp/.cpp` | `2j`, 3j / CG / 6j, real Gaunt |
| Real / complex D | `RotationMatrix.hpp/.cpp` | CS-free solid harmonics, Euler ZYZ, `D_real`, `D_complex` |
| Space groups | `SpaceGroup.hpp/.cpp` | Metric unimodular search, Seitz, Shubnikov `θ` |
| IBZ | `BrillouinZone.hpp/.cpp` | Exact numerator orbits, little group, TR reconstruction flags |
| Bloch AO | `BlochTransport.hpp/.cpp` | `U_spatial`, Hermitian / retarded / MO / two-body transport |

---

## 2. Exact Algebraic Types

### 2.1 `Rational` — torus arithmetic on `ℚ`

Canonical form: `num/den` with `den > 0` and `gcd(|num|, den) == 1`.

**Overflow hygiene (MW-02):** every `+`, `-`, `*`, `/`, `<=>` pre-reduces by `std::gcd` and widens through `__int128` (fallback `long long`) before casting back to `int64_t`.

**Torus decomposition:**

\[
\texttt{wrap\_mod\_one}(r) = (r_{\mathrm{wrapped}},\, n_{\mathrm{lattice}}),\qquad
r = r_{\mathrm{wrapped}} + n_{\mathrm{lattice}},\quad
r_{\mathrm{wrapped}}\in[0,1),\quad n_{\mathrm{lattice}}\in\mathbb{Z}.
\]

**Snap:** Stern–Brocot / Farey mediant search `snap_to_rational(x; max_den)` recovers exact crystallographic fractions (e.g. \(1/4\), \(1/3\), \(1/8\)).

### 2.2 `HalfInteger` — unified boson / fermion \(j\)

Stored as exact integer `two_j = 2j`.

| Parity of `two_j` | Species |
|-------------------|---------|
| even | orbital / integer spin (\(l\), \(s\in\mathbb{Z}\)) |
| odd | spinor / half-odd (\(j = 1/2, 3/2, \ldots\)) |

`triangle_valid(j1,j2,j3)` enforces \(|j_1-j_2|\le j_3\le j_1+j_2` and \(j_1+j_2+j_3\in\mathbb{Z}` (equivalently `(two_j1+two_j2+two_j3) % 2 == 0`).

---

## 3. Angular Momentum Coupling & CS-Free Real Harmonics

### 3.1 Racah symbols (`WignerSymbols`)

`wigner_3j`, `clebsch_gordan`, and `wigner_6j` are evaluated in `long double` via log-gamma / `::expl` arithmetic (global `::lgammal` / `::expl` for libstdc++ hosts lacking `std::expl`). Half-integer orthogonality of 3j for \((j_1,j_2)=(3/2,1)\) is gated to `< 1e-12`.

**Real Gaunt** `real_gaunt(l1,m1,l2,m2,L,M)` is the integral of three MosaiQ real solid harmonics on the unit sphere. MW-02 verifies against a 32-point Gauss–Legendre × 64-point \(\varphi\) quadrature for all \(l_1,l_2,L\le 5\) with `|g − q| < 1e-14`.

### 3.2 Critical convention lock — MosaiQ CS-free real solid harmonics

Standard Condon–Shortley (CS) complex spherical harmonics \(Y_l^\mu\) obey \(Y_l^{-\mu}=(-1)^\mu \overline{Y_l^\mu}\). MosaiQ real (tesseral) harmonics are **CS-free** in the sense that the Cartesian \(l=1\) map is

\[
m=+1 \;\leftrightarrow\; x,\qquad m=0 \;\leftrightarrow\; z,\qquad m=-1 \;\leftrightarrow\; y
\]

(up to the common \(\sqrt{3/4\pi}/r\) factor on spherical harmonics; solid harmonics absorb \(r^l\)).

**Unitary bridge** \(Y^{\mathrm{MosaiQ}}_{\mathrm{real}} = U^{(l)} Y_{\mathrm{complex}}\) (rows/cols ordered \(m=-l,\ldots,+l\)):

\[
\begin{aligned}
U^{(l)}_{0,0} &= 1,\\
U^{(l)}_{m,\,+|m|} &= \tfrac{1}{\sqrt{2}},&
U^{(l)}_{m,\,-|m|} &= \tfrac{(-1)^{|m|}}{\sqrt{2}}
&&(m>0),\\
U^{(l)}_{m,\,+|m|} &= -\tfrac{i}{\sqrt{2}},&
U^{(l)}_{m,\,-|m|} &= \tfrac{i\,(-1)^{|m|}}{\sqrt{2}}
&&(m<0).
\end{aligned}
\]

Equivalently, for \(m>0\),

\[
Y_{l,+m}^{\mathrm{MosaiQ}} \propto \cos(m\varphi),\qquad
Y_{l,-|m|}^{\mathrm{MosaiQ}} \propto \sin(|m|\varphi).
\]

Solid harmonics \(S_{lm}^{\mathrm{MosaiQ}}(\mathbf{r}) = r^l Y_{lm}^{\mathrm{MosaiQ}}(\hat{\mathbf{r}})\) are expanded as exact Cartesian monomials in `real_solid_harmonic` (same coefficients as Keldysh).

**Local indexing:** inside an \(\ell\)-block, `lm_local_index(l,m) = m + l` (never use the global `lm_index = l²+(m+l)` as a block offset — that overflowed MW-01).

### 3.3 Active vs. passive rotation law (MW-02 seal)

Complex Wigner \(D^{(l)}_{\mathrm{complex}}(R_{\mathrm{prop}})\) is built from ZYZ Euler angles of the **proper** part \(R_{\mathrm{prop}} = (\det R)\,R\) when \(\det R < 0\), with orbital parity factor \((-1)^l\) when `improper == true`.

The **passive** coordinate identity required by MosaiQ solid harmonics is

\[
(g\,\phi_{lm})(\mathbf{r})
= \phi_{lm}(R^{T}\mathbf{r})
= \sum_{m'}\phi_{lm'}(\mathbf{r})\,
\bigl[D^{(l)}_{\mathrm{real}}(R)\bigr]_{m',m}.
\]

Active Wigner \(D_{\mathrm{complex}}(R)\) satisfies \(Y^\mu(R^{-1}\hat{n}) = \sum_{\mu'} D_{\mu'\mu}(R)\,Y^{\mu'}(\hat{n})\). For orthogonal \(R\), \(R^{-1}=R^{T}\), but the MosaiQ real-basis sandwich that matches the **column** convention of the identity above is the **element-wise conjugate** of the active complex \(D\):

\[
\boxed{
D^{(l)}_{\mathrm{real}}(R)
=
\operatorname{Re}\!\Bigl(
U^{(l)}\,
\overline{D^{(l)}_{\mathrm{complex}}(R_{\mathrm{prop}},\,\det R < 0)}\,
U^{(l)\dagger}
\Bigr).
}
\]

**Proof sketch.** Write \(\mathbf{Y}_{\mathrm{real}} = U\,\mathbf{Y}_{\mathrm{c}}\). Under a proper active rotation, \(\mathbf{Y}_{\mathrm{c}}(R^{T}\hat{n}) = \overline{D_{\mathrm{c}}(R)}\,\mathbf{Y}_{\mathrm{c}}(\hat{n})\) in the Euler convention implemented by `complex_wigner_D` (verified by collocation against the solid-harmonic identity for all tested \(R\in O(3)\)). Transforming bases,

\[
\mathbf{Y}_{\mathrm{real}}(R^{T}\hat{n})
=
U\,\overline{D_{\mathrm{c}}}\,U^{\dagger}\,\mathbf{Y}_{\mathrm{real}}(\hat{n}).
\]

The left-hand side is real, so the similarity is Hermitian-real up to numerical roundoff; taking \(\operatorname{Re}(\cdot)\) yields an orthogonal real matrix \(D_{\mathrm{real}}\) obeying \(D_{\mathrm{real}}^{T}D_{\mathrm{real}}=I\). Improper isometries contribute the orbital parity \((-1)^l\) already baked into `complex_wigner_D(..., improper)`.

**MW-02 gates (Test 2 / Test 1):**

| Identity | Bound |
|----------|-------|
| \(\|D^{T}D - I\|_{\max}\) | `< 1e-14` for \(l=0..8\) |
| Polynomial \(S_{lm}(R^{T}\mathbf{r})=\sum_{m'}D_{m'm}S_{lm'}(\mathbf{r})\) | `< 1e-13` for \(l=0..8\) |
| Homomorphism \(D(R_1 R_2)=D(R_1)D(R_2)\) | `< 1e-13` |
| Gaunt vs quadrature | `< 1e-14` for \(l\le 5\) |

---

## 4. Crystallographic, Non-Symmorphic & Shubnikov Space Groups

### 4.1 Lattice convention (column basis)

\[
A = [\mathbf{a}_1\mid\mathbf{a}_2\mid\mathbf{a}_3],\qquad
\mathbf{r}_{\mathrm{cart}} = A\,\mathbf{f},\qquad
\mathbf{k}_{\mathrm{cart}} = 2\pi\,A^{-T}\,\mathbf{k}_{\mathrm{frac}}.
\]

Metric \(G = A^{T}A\). Candidate point operations are unimodular \(S\in GL(3,\mathbb{Z})\) with entries in a bounded box, retained iff \(S^{T} G S = G\) within `metric_tol`.

### 4.2 Seitz operator and integer lattice rewind

A space-group element is the affine Seitz pair \(g=\{S\mid\mathbf{t}\}\) with fractional translation \(\mathbf{t}\in(\mathbb{Q}/\mathbb{Z})^{3}\). Acting on sublattice \(a\) with fractional coordinate \(\boldsymbol{\tau}_a\),

\[
S\boldsymbol{\tau}_a + \mathbf{t}
= \boldsymbol{\tau}_{\pi_g(a)} + \mathbf{R}_{g,a},
\qquad
\boxed{\mathbf{R}_{g,a}\in\mathbb{Z}^{3}}.
\]

`SpaceGroupOperation::atom_perm` stores \(\pi_g\); `atom_lattice_shift` stores \(\mathbf{R}_{g,a}\). Non-symmorphic glides/screws are exactly those with \(\mathbf{t}\not\equiv\mathbf{0}\) (mod \(\mathbb{Z}^{3}\)) and/or nontrivial \(\mathbf{R}_{g,a}\) between sublattices — **no floating-point wrapping**.

Cartesian orthogonal part: \(R_{\mathrm{cart}} = A\,S\,A^{-1}\) (within orthogonality tol).

### 4.3 Shubnikov magnetic flag \(\theta_g\)

Axial magnetic moments transform as

\[
\det(R_{\mathrm{cart}})\,R_{\mathrm{cart}}\,\mathbf{m}_a
=
\theta_g\,\mathbf{m}_{\pi_g(a)},
\qquad
\theta_g\in\{+1,-1\}.
\]

- \(\theta_g=+1\): purely spatial (or magnetic space-group element without TR).
- \(\theta_g=-1\): element **already includes** time-reversal (type-III/IV Shubnikov).

Global Kramers TR (`SpaceGroup::has_global_time_reversal`) is distinct: it is available as an **extra** anti-unitary when no magnetic order breaks it. AFM diamond sets `has_global_time_reversal = false` while still exposing ops with `theta == -1`.

---

## 5. 61-Smooth Torus Brillouin Zone & Lattice-Periodic Bloch Transport

### 5.1 Monkhorst–Pack numerators

Mesh \((N_1,N_2,N_3)\) with optional half-shifts \(s_d\in\{0,1\}\):

\[
k_d = \frac{2 i_d + s_d}{2 N_d},\qquad i_d=0,\ldots,N_d-1.
\]

Exact integer numerators `num[d] = 2*i_d + s_d` live on a torus of period \(2N_d\). Layout is lexicographic `[i1][i2][i3]`, compatible with `MosaiQ-Singleton-FFT` strided multivariate passes.

### 5.2 Reciprocal action and TR XOR (no double negation)

For grid-compatible \(S^{-1}\),

\[
\mathbf{k}'_{\mathrm{frac}}
=
(\mathrm{sign})\,S^{-T}\mathbf{k}_{\mathrm{frac}},
\qquad
\mathrm{sign}
=
\begin{cases}
-1 & \text{if }\texttt{total\_tr},\\
+1 & \text{otherwise}.
\end{cases}
\]

Define

\[
\texttt{op\_tr} = (\texttt{op.theta} == -1),\qquad
\texttt{extra\_tr}\in\{\texttt{false},\texttt{true}\}
\]

(loop `extra_tr` only when `include_time_reversal && has_global_time_reversal`). Then

\[
\boxed{
\texttt{total\_tr} = (\texttt{op\_tr}\ \texttt{!=}\ \texttt{extra\_tr}),
\qquad
\texttt{eff\_tr} = \texttt{total\_tr}.
}
\]

`BrillouinZoneSymmetryMap::reconstructing_time_reversal` and `LittleGroupElement::use_time_reversal` store **`extra_tr` only**. `BlochTransport` recomputes `eff_tr = (op.theta==-1) != use_time_reversal`, so magnetic \(\theta=-1\) is never double-counted against an extra TR flag.

IBZ seals (8×8×8 Γ-centered FCC primitive): Silicon \(Fd\bar{3}m\) → 29 with or without TR; GaAs \(F\bar{4}3m\) → 29 with TR, strictly larger without; conventional cubic diamond Oh → 35.

### 5.3 Lattice-periodic Bloch AO unitary \(U_{\mathrm{spatial}}\)

**Exact rule (MW-02):** spatial Seitz \(g=\{R\mid\mathbf{t}\}\) always acts first with

\[
\mathbf{k}_{\mathrm{spatial}} = +\,S^{-T}\mathbf{k}_{0}
\quad(\texttt{sign}=+1\text{ always}).
\]

AO basis index \(\mu\) carries atom \(a(\mu)\), shell, \(\ell(\mu)\), \(m(\mu)\). The unitary is

\[
\boxed{
\begin{aligned}
[U_{\mathrm{spatial}}(g,\mathbf{k}_{0})]_{\mu',\mu}
&=
\delta_{a(\mu'),\,\pi_g(a(\mu))}\,
\delta_{\mathrm{shell}(\mu'),\,\mathrm{shell}(\mu)}\,\\
&\quad\times
e^{-i 2\pi\,(S^{-T}\mathbf{k}_{0})\cdot\mathbf{R}_{g,a(\mu)}}\,
\bigl[D^{(\ell(\mu))}_{\mathrm{real}}(R_{\mathrm{cart}})\bigr]_{m(\mu'),\,m(\mu)}.
\end{aligned}
}
\]

**Why Umklapp is invisible.** Reconstructing \(\mathbf{k}' = S^{-T}\mathbf{k}_{0} + \mathbf{G}_{\mathrm{umk}}\) with \(\mathbf{G}_{\mathrm{umk}}\in\mathbb{Z}^{3}\) multiplies the phase by \(e^{-i 2\pi\mathbf{G}_{\mathrm{umk}}\cdot\mathbf{R}_{g,a}}\). Because \(\mathbf{R}_{g,a}\in\mathbb{Z}^{3}\), this factor is identically \(+1\). Hence `build_spatial_bloch_ao_unitary` never needs the Umklapp vector: there are **zero branch-cut discontinuities** on the torus.

`build_bloch_ao_unitary(..., use_time_reversal)` is a compatibility wrapper that **ignores** the TR flag and returns \(U_{\mathrm{spatial}}\). All anti-unitary action lives in the transport helpers via `eff_tr`.

### 5.4 Complete transport table

Let \(U = U_{\mathrm{spatial}}(g,\mathbf{k}_{0})\) and \(U_{c}=\overline{U}\).

| Object | \(\texttt{eff\_tr}=\texttt{false}\) | \(\texttt{eff\_tr}=\texttt{true}\) |
|--------|-------------------------------------|------------------------------------|
| Hermitian 1-body \(M\) (\(S,F,H,\Sigma^{H}\)) | \(U M U^{\dagger}\) | \(\overline{U M U^{\dagger}}\) |
| MO coeffs \(C(\mathbf{k})\) | \(U C\) | \(\overline{U C}\) |
| Retarded \(G^{R}/\Sigma^{R}\) (\(\mathrm{Im}\,\Sigma^{R}\le 0\)) | \(U \Sigma^{R} U^{\dagger}\) | \(U_{c}\,[\Sigma^{R}]^{T}\,U_{c}^{\dagger}\) |
| Two-body PH supermatrix \(W\) | \(K W K^{\dagger}\), \(K=U\otimes\overline{U}\) | \(\overline{K W K^{\dagger}}\) |

**Retarded causality.** Under TR, momenta flip and matrices transpose in the Keldysh contour. With \(U_{c}^{\dagger}=U^{T}\),

\[
\Sigma' = U_{c}\,[\Sigma^{R}]^{T}\,U_{c}^{\dagger}
\]

maps lower/upper half-plane poles correctly: if \(\mathrm{Im}\,\Sigma^{R}\le 0\) (retarded), the transported object remains retarded. **Never** apply \(U \Sigma^{T} U^{\dagger}\) with the unconjugated spatial \(U\) — that was the MW-01 bug.

**Little-group projector.**

\[
\hat{P}_{G_{\mathbf{k}}}[M]
=
\frac{1}{|G_{\mathbf{k}}|}
\sum_{h\in G_{\mathbf{k}}}
\mathrm{transport\_one\_body\_hermitian}(M; h.\texttt{op\_idx},\, h.\texttt{use\_time\_reversal}).
\]

At the diamond \(X=(1/2,0,1/2)\) point, non-symmorphic little-group projective representations enforce twofold (Kramers-like) degeneracy of all bands after symmetrization — Gate 5C: nine pairs with \(|E_{2p+1}-E_{2p}|<1e-12\) on the 18-AO model.

### 5.5 Two-body domain of validity

`transport_two_body_supermatrix` builds \(K = U\otimes\overline{U}\) in the particle–hole pair index \(I=\mu N_{\mathrm{AO}}+\nu\). This Kronecker form is **exact** when the Bloch phases of the two legs coincide, i.e. on-site pairs or symmorphic operations with \(\mathbf{R}_{g,a(\mu)}=\mathbf{R}_{g,a(\nu)}\). Inter-sublattice non-symmorphic pair shifts require an additional relative phase \(e^{-i 2\pi(S^{-T}\mathbf{q})\cdot(\mathbf{R}_{g,a}-\mathbf{R}_{g,b})}\) outside the plain Kronecker ansatz — callers must not assume universality for arbitrary glide-coupled two-center kernels without that extension.

### 5.6 End-to-end transport gates (MW-02)

Analytic Gaussian crystal, full **18 AO** (\(s{+}p{+}d\) on both atoms), spherical shell cutoff \(|\mathbf{r}_{a}-\mathbf{r}_{b}|\le 11.5\), 12-point Gauss–Hermite product cached over \(\mathbf{n}\in[-3,3]^{3}\):

| Gate | Assertion |
|------|-----------|
| 5A Si \(Fd\bar{3}m\) 8×8×8 | \(\max|\Delta S|,\max|\Delta H|<1e-13\) (observed \(\sim 10^{-15}\)) |
| 5B GaAs \(F\bar{4}3m\) + TR | same + \(\max|\Delta G^{R}|<1e-13\); \(\ge\) half of non-invariant arms use `reconstructing_time_reversal` |
| 5C X-point doublets | little-group projector leaves \(H(\mathbf{k})\) invariant; noisy \(H(X)\) → nine exact twofold pairs |

---

## 6. Consumer Integration Notes

- **CMake target:** `mosaiq::wigner`. Subproject mode: `-DMOSAIQ_WIGNER_AS_SUBPROJECT=ON` (skips standalone ctest binary for `MosaiQ-Keldysh`).
- **Do not** reinterpret `reconstructing_time_reversal` as `eff_tr`; always XOR with `op.theta`.
- **Do not** replace `D_real` with active \(U D_{c} U^{\dagger}\) without the conjugate — Test 2 will fail at \(\mathcal{O}(1)\).
- **Do not** relax tolerances. Machine precision is the product contract.

---

## 7. Revision History

| EO | Seal |
|----|------|
| MW-01 | Zero-dep skeleton: Rational / HalfInteger / Wigner / SpaceGroup / BZ / BlochTransport |
| MW-02 | TR XOR + retarded \(U_{c}\Sigma^{T}U_{c}^{\dagger}\); algebraic \(D_{\mathrm{real}}\); Rational overflow; `<1e-13` 18-AO gates |
| MW-03 | This document + Faddeev / Quarkyonic extension blueprint (`02_…`) |
