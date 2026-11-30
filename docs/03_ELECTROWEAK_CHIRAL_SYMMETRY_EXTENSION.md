# MosaiQ-Electroweak Extension: Chiral V−A, Nuclear β-Decay, Quarkyonic Urca & Hypernuclear Weak Processes

**Status:** Authoritative Architecture Specification (EO MW-06 — Pillars EW-1…EW-4; Gate F7; repository release **v1.0.0**)  
**License Holder:** BonaSapiens Inc.  
**Scope:** How `MosaiQ-Wigner` supplies the exact electroweak & chiral \(V\!-\!A\) algebra for nuclear \(\beta\)-decay, **Quarkyonic Urca neutrino cooling** (\(d\leftrightarrow u+e^{-}+\bar\nu_{e}\)), parity-violating (PV) \(NN\) and \(e\)-scattering, and hypernuclear weak \(\Delta S=1\) transitions — layered on top of the sealed Phase-1 constitution ([`01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md`](01_WIGNER_SYMMETRY_ENGINE_ARCHITECTURE.md)) and the sealed Phase-2 Faddeev / Quarkyonic symbols ([`02_FADDEEV_ALL_QUARK_QUARKYONIC_EXTENSION.md`](02_FADDEEV_ALL_QUARK_QUARKYONIC_EXTENSION.md)).  
**Invariant:** Weak charges, hypercharges, \(Z^{0}\) couplings, \(3q\)/\(6q\) Fermi–Gamow–Teller matrix elements, and color-Fierz projectors are exact rationals or \(\pm\sqrt{p/q}\) (`Rational`, `SignedRadical`); only CKM phases and \(V\!-\!A\) helicity weights are floating, gated to machine precision. **No convention of `SymmetricGroupCfp` (flavor/spin bit encoding, quark labeling, color basis) is redefined here.**

---

## 1. Physical Motivation

Strong-interaction structure (Docs 01/02) fixes *which* quark configurations exist; the weak interaction probes them through **charged currents** (\(W^{\pm}\): \(d\leftrightarrow u\), \(s\leftrightarrow u\)) and **neutral currents** (\(Z^{0}\): vector and axial charges). Point-nucleon weak operators hide the quark-level factors that control:

| Regime | Process | Why Wigner machinery is mandatory |
|--------|---------|-----------------------------------|
| Single nucleon / \(\Delta\) | \(n\to p\,e^{-}\bar\nu_{e}\); \(N\to\Delta\) weak excitation | Exact \(g_{V}=1\), \(g_{A}^{N}=5/3\), \(\lvert g_{A}^{N\Delta}\rvert=2\sqrt2/3\) from the \(3q\) spin–flavor wavefunction |
| Deuteron channel | solar \(pp\to d\,e^{+}\nu_{e}\) | \(6q\) \((0s)^{6}\) Pauli exchange: direct, \(P_{36}\) exchange, \(\mathcal{A}_{\mathrm{inter}}\) normalization (RGM) |
| Quarkyonic matter | Urca \(d\leftrightarrow u+e+\bar\nu\) in the deconfined Fermi sea; \(3q\) Faddeev shell near \(k_{F}\) | Same \(\tau_{\pm},\sigma\tau_{\pm}\) algebra acts on free quarks *and* on color-singlet baryonic correlations |
| Parity violation | PV \(NN\), PV \(e\)-scattering | Parity-odd scalar connects opposite-parity partners of \(O_{h}^{D}\) irreps; weak charge \(Q_{W}\) from \(g_{V}\) |
| Hypernuclear | \(\Lambda\to N\pi\), \(s\to u\,e^{-}\bar\nu_{e}\) (\(\Delta S=1\)) | CKM \(V_{us}V_{ud}^{*}\); general-mass Jacobi kinematics with an \(s\) quark |

```mermaid
flowchart LR
    subgraph Phase1["Phase 1 — sealed (MW-01/02)"]
      W3j["3j / 6j / Gaunt"]
      Dreal["D_real, complex_wigner_D"]
      BZ["BZ + LittleGroup"]
    end
    subgraph Phase2["Phase 2 — sealed (MW-04/05)"]
      SR["SignedRadical"]
      Su3["Su3Algebra<br/>5D hidden color"]
      Sn["SymmetricGroupCfp<br/>3q CFS · 6q (0s)^6"]
      Hel["HelicityCubicIrreps<br/>O_h^D"]
      Jac["JacobiRecoupling<br/>general mass"]
    end
    subgraph EW["MW-06 — Electroweak"]
      EWS["ElectroweakSymmetry<br/>EW-1…EW-4"]
    end
    Phase1 --> Phase2
    Phase2 --> EWS
    EWS --> FW["Faddeev weak<br/>β-decay · pp→d · ΔS=1"]
    EWS --> QU["Quarkyonic Urca<br/>d ↔ u + e + ν̄"]
    EWS --> PV["PV NN / e-scattering<br/>O_h^D selection"]
```

---

## 2. Conventions Inherited from `SymmetricGroupCfp` (Frozen)

| Item | Convention |
|------|------------|
| Spin bit \(s\) | \(0\leftrightarrow+\tfrac12\ (\uparrow)\), \(1\leftrightarrow-\tfrac12\ (\downarrow)\) |
| Flavor bit \(f\) | \(0\leftrightarrow+\tfrac12\ (u)\), \(1\leftrightarrow-\tfrac12\ (d)\) |
| \(3q\) CFS index | `cfs_index(c0,c1,c2,s0,s1,s2,f0,f1,f2)` \(=((c_{0}3+c_{1})3+c_{2})\cdot64+(4s_{0}+2s_{1}+s_{2})\cdot8+(4f_{0}+2f_{1}+f_{2})\), dim \(1728\) |
| \(6q\) state | `SixQuarkSparseState`, key \(=L\cdot1728+R\); quarks \(0..5\leftrightarrow\) physical \(1..6\); clusters \((0,1,2)\), \((3,4,5)\) |
| Quark exchange | \(P_{36}\) swaps 0-based quarks \(2\leftrightarrow5\) (`perm = {0,1,5,3,4,2}`) |
| Color | \(\varepsilon_{abc}/\sqrt6\); `SixQuarkColorBasis` (5 orthonormal singlets in \(3^{6}=729\)) |
| Charged-current ladder | \(\tau^{+}\): \(d\to u\) (flavor bit \(1\to0\)); \(\tau^{-}\): \(u\to d\) (bit \(0\to1\)); \(\sigma^{+}\): spin bit \(1\to0\) |

Isospin / spin raising and lowering are the standard \(\tau^{\pm}=\tfrac12(\tau_{x}\pm i\tau_{y})\) with \(T_{3}(u)=+\tfrac12\), \(T_{3}(d)=-\tfrac12\), consistent with bit \(0\leftrightarrow\) up-type.

---

## 3. Pillar EW-1 — \(SU(2)_{L}\times U(1)_{Y}\) Chiral Multiplets & Neutral Currents

**Header:** `ElectroweakSymmetry.hpp` — `ElectroweakFermion`, `Chirality`, `ChiralWeakMultiplet`, `chiral_weak_quantum_numbers`, `neutral_current_gV(_rational)`, `neutral_current_gA_rational`.

### 3.1 Multiplets and Gell-Mann–Nishijima

Left-handed fermions form \(SU(2)_{L}\) doublets, right-handed fermions singlets. Electric charge:

\[
\boxed{Q = T_{3L}+\frac{Y_{W}}{2}}.
\]

| Field | \(T_{L}\) | \(T_{3L}\) | \(Y_{W}\) | \(Q\) |
|-------|-----------|------------|-----------|-------|
| \(u_{L}\) | \(\tfrac12\) | \(+\tfrac12\) | \(+\tfrac13\) | \(+\tfrac23\) |
| \(d_{L}\) | \(\tfrac12\) | \(-\tfrac12\) | \(+\tfrac13\) | \(-\tfrac13\) |
| \(u_{R}\) | \(0\) | \(0\) | \(+\tfrac43\) | \(+\tfrac23\) |
| \(d_{R}\) | \(0\) | \(0\) | \(-\tfrac23\) | \(-\tfrac13\) |
| \(\nu_{eL}\) | \(\tfrac12\) | \(+\tfrac12\) | \(-1\) | \(0\) |
| \(e_{L}\) | \(\tfrac12\) | \(-\tfrac12\) | \(-1\) | \(-1\) |
| \(e_{R}\) | \(0\) | \(0\) | \(-2\) | \(-1\) |

The same pattern holds for \((c,s)\), \((t,b)\) (`Charm`, `Strange`, `Top`, `Bottom`). `chiral_weak_quantum_numbers(f, chi)` returns \((T,T_{3},Y_{W},Q)\) with `HalfInteger` / exact `Rational`; the identity \(Q=T_{3L}+Y_{W}/2\) is asserted exactly for all entries.

### 3.2 \(Z^{0}\) couplings

With \(\mathcal{L}_{Z}=\frac{g}{\cos\theta_{W}}\,Z_{\mu}\,\bar f\gamma^{\mu}\tfrac12\bigl(g_{V}^{f}-g_{A}^{f}\gamma_{5}\bigr)f\):

\[
\boxed{
g_{V}^{f}=T_{3L}^{f}-2Q_{f}\sin^{2}\theta_{W},\qquad
g_{A}^{f}=T_{3L}^{f}.
}
\]

`neutral_current_gV_rational(f, sin2_theta_W)` is exact for rational \(\sin^{2}\theta_{W}\); `neutral_current_gA_rational(f)` is exact always.

| \(f\) | \(g_{V}\) | \(g_{A}\) |
|-------|-----------|-----------|
| \(u\) | \(\tfrac12-\tfrac43\sin^{2}\theta_{W}\) | \(+\tfrac12\) |
| \(d\) | \(-\tfrac12+\tfrac23\sin^{2}\theta_{W}\) | \(-\tfrac12\) |
| \(\nu_{e}\) | \(+\tfrac12\) | \(+\tfrac12\) |
| \(e\) | \(-\tfrac12+2\sin^{2}\theta_{W}\) | \(-\tfrac12\) |

**Weak charges (PV \(e\)-scattering).** With \(Q_{W}=2\sum_{q}g_{V}^{q}\) over valence content:

\[
Q_{W}^{p}=2(2g_{V}^{u}+g_{V}^{d})=1-4\sin^{2}\theta_{W},\qquad
Q_{W}^{n}=2(g_{V}^{u}+2g_{V}^{d})=-1.
\]

### 3.3 Anomaly cancellation

Per generation, over left-handed Weyl fields \(Q_{L}(\mathbf3,\mathbf2,\tfrac13)\), \(u^{c}(\bar{\mathbf3},\mathbf1,-\tfrac43)\), \(d^{c}(\bar{\mathbf3},\mathbf1,\tfrac23)\), \(L(\mathbf1,\mathbf2,-1)\), \(e^{c}(\mathbf1,\mathbf1,2)\) with \(N_{c}=3\):

| Anomaly | Sum | Value |
|---------|-----|-------|
| \(U(1)_{Y}^{3}\) | \(6(\tfrac13)^{3}+3(-\tfrac43)^{3}+3(\tfrac23)^{3}+2(-1)^{3}+2^{3}\) | \(0\) |
| \(U(1)_{Y}\)–grav\(^{2}\) | \(6(\tfrac13)+3(-\tfrac43)+3(\tfrac23)+2(-1)+2\) | \(0\) |
| \(SU(2)_{L}^{2}U(1)_{Y}\) | \(3(\tfrac13)+(-1)\) | \(0\) |
| \(SU(3)_{c}^{2}U(1)_{Y}\) | \(2(\tfrac13)-\tfrac43+\tfrac23\) | \(0\) |
| \(\sum Q\) per generation | \(3(\tfrac23-\tfrac13)-1\) | \(0\) |

All sums are evaluated in exact `Rational` arithmetic. Cancellation requires \(N_{c}=3\) together with the quark–lepton hypercharge assignment above; the quark–lepton cancellation is why the \(3q\) color-singlet baryon and the lepton sector may be treated in a single weak operator algebra.

---

## 4. Pillar EW-2 — CKM Mixing & Jarlskog Invariant

**Header:** `ElectroweakSymmetry.hpp` — `CkmAngles{theta12,theta23,theta13,delta_cp}`, `Mat3c`, `build_ckm_matrix`, `jarlskog_invariant`, `jarlskog_from_angles`.

### 4.1 PDG parameterization

\[
V=R_{23}(\theta_{23})\,U_{13}(\theta_{13},\delta_{CP})\,R_{12}(\theta_{12})
=
\begin{pmatrix}
c_{12}c_{13} & s_{12}c_{13} & s_{13}e^{-i\delta}\\
-s_{12}c_{23}-c_{12}s_{23}s_{13}e^{i\delta} & c_{12}c_{23}-s_{12}s_{23}s_{13}e^{i\delta} & s_{23}c_{13}\\
s_{12}s_{23}-c_{12}c_{23}s_{13}e^{i\delta} & -c_{12}s_{23}-s_{12}c_{23}s_{13}e^{i\delta} & c_{23}c_{13}
\end{pmatrix},
\]

rows \((u,c,t)\), columns \((d,s,b)\), \(c_{ij}=\cos\theta_{ij}\), \(s_{ij}=\sin\theta_{ij}\). Unitarity \(V^{\dagger}V=VV^{\dagger}=I\) holds for any angles.

### 4.2 Jarlskog invariant

\[
\boxed{
J_{CP}=\operatorname{Im}\bigl(V_{us}V_{cb}V_{ub}^{*}V_{cs}^{*}\bigr)
= c_{12}s_{12}\,c_{23}s_{23}\,c_{13}^{2}s_{13}\sin\delta_{CP}.
}
\]

Zero-based indexing: \(J=\operatorname{Im}(V_{01}V_{12}\overline{V_{02}}\,\overline{V_{11}})\). `jarlskog_invariant(V)` (from matrix elements) must agree with `jarlskog_from_angles` (closed form). Bound: \(\lvert J_{CP}\rvert\le 1/(6\sqrt3)\).

### 4.3 Rephasing invariance

Quark-field rephasings \(u_{\alpha}\to e^{i\phi_{\alpha}}u_{\alpha}\), \(d_{i}\to e^{i\psi_{i}}d_{i}\) act as

\[
V_{\alpha i}\;\to\;e^{i(\phi_{\alpha}-\psi_{i})}\,V_{\alpha i}.
\]

Moduli \(\lvert V_{\alpha i}\rvert\), all quartets \(V_{\alpha i}V_{\beta j}V_{\alpha j}^{*}V_{\beta i}^{*}\), and hence \(J_{CP}\), are invariant; all four phases of `build_ckm_matrix` beyond \(\delta_{CP}\) are unphysical. For \(\Delta S=1\): the \(s\to u\) amplitude carries \(V_{us}\); the \(\Lambda\to p\) weak vertex combines \(V_{ud}V_{us}^{*}\).

---

## 5. Pillar EW-3 — All-Quark Fermi / Gamow–Teller on \(3q\) and \(6q\)

**Header:** `ElectroweakSymmetry.hpp` — `apply_three_quark_fermi_plus`, `apply_three_quark_gamow_teller_z_plus`, `baryon_fermi_matrix_element`, `baryon_gamow_teller_z_matrix_element`, `apply_six_quark_gt_spin_raise_iso_lower`, `SixQuarkWeakTransitionSummary`, `evaluate_pp_to_deuteron_gamow_teller`.

### 5.1 Charged-current operators on three quarks

Allowed-approximation \(V\!-\!A\) one-body operators on the `ThreeQuarkCFSState` (dim 1728), \(\beta^{-}\) direction (\(d\to u\)):

\[
\hat O_{F}=\sum_{a=1}^{3}\tau_{a}^{+},\qquad
\hat O_{GT}=\sum_{a=1}^{3}\sigma_{a,z}\,\tau_{a}^{+},
\]

with \(\sigma_{z}=+1\) for bit \(s=0\,(\uparrow)\) and \(-1\) for \(s=1\,(\downarrow)\); \(\tau^{+}\) maps flavor bit \(1\to0\) with amplitude \(+1\). Both commute with \(SU(3)_{c}\) and with every \(P_{ij}\) of the CFS space (they are symmetric one-body sums), so the nucleon antisymmetry of `nucleon_cfs_state` is preserved.

### 5.2 Nucleon and \(N\to\Delta\)

| Matrix element | Value | Selection |
|----------------|-------|-----------|
| \(g_{V}=\langle p\uparrow\lvert\hat O_{F}\rvert n\uparrow\rangle\) | \(1\) | CVC; isospin ladder |
| \(g_{A}^{N}=\langle p\uparrow\lvert\hat O_{GT}\rvert n\uparrow\rangle\) | \(\tfrac53\) | SU(6) quark-model value |
| \(\lvert g_{A}^{N\Delta}\rvert=\lvert\langle\Delta^{+}(\tfrac12,\tfrac12)\lvert\hat O_{GT}\rvert n\uparrow\rangle\rvert\) | \(\tfrac{2\sqrt2}{3}\) | spin-\(\tfrac32\) admixture |
| \(\langle\Delta\lvert\hat O_{F}\rvert N\rangle\) | \(0\) | \(\hat O_{F}\) is isospin-ladder only: cannot change \(T\) |

Here \(\Delta^{+}(\tfrac12,\tfrac12)\) is `delta_cfs_state(M_J=1/2, M_T=1/2)`. Matrix elements are bilinear overlaps of exact CFS amplitudes (colour factor \(\langle\mathbf1\vert\mathbf1\rangle=1\) from \(\varepsilon_{abc}/\sqrt6\)), hence algebraic: \(\tfrac53\) and \(\tfrac{2\sqrt2}{3}\) are \(\sigma\sqrt{p/q}\) values.

### 5.3 Six-quark solar \(pp\to d\,e^{+}\nu_{e}\)

The \(\beta^{+}\) direction acts with \(\hat G_{+-}=\sum_{a=0}^{5}\sigma_{a,+}\tau_{a}^{-}\) (`apply_six_quark_gt_spin_raise_iso_lower`; spin bit \(1\to0\), flavor bit \(0\to1\)) between \((0s)^{6}\) channels \(\lvert NN(S{=}0,I{=}1)\rangle\to\lvert NN(1,0)\rangle\) built by `build_nn_state`. Because the space part is totally symmetric, the problem lives entirely in CFS space and inherits the Pauli anchors of Doc 02 §4.3,

\[
\langle P_{36}^{\mathrm{CFS}}\rangle_{NN(1,0)}=-\tfrac1{81},\qquad
\langle\mathcal{A}_{\mathrm{inter}}\rangle_{NN(1,0)}=\tfrac19 .
\]

`evaluate_pp_to_deuteron_gamow_teller()` returns `SixQuarkWeakTransitionSummary`:

| Field | Quantity | Exact value |
|-------|----------|-------------|
| `direct_gt` | cluster-product (no exchange) \(\langle d\lvert\hat G\rvert pp\rangle_{\mathrm{dir}}=g_{A}^{N}\) | \(\tfrac53\) |
| `p36_exchange_gt` | \(P_{36}\) exchange term \(\tfrac53\cdot(-\tfrac1{81})\) | \(-\tfrac{5}{243}\) |
| `antisymmetrized_gt` | \(\langle d\lvert\hat G\,\mathcal{A}_{\mathrm{inter}}\rvert pp\rangle=\tfrac53\cdot\tfrac19\) | \(\tfrac{5}{27}\) |
| `normalized_rgm_gt` | \(\dfrac{\langle\hat G\,\mathcal{A}_{\mathrm{inter}}\rangle}{\langle\mathcal{A}_{\mathrm{inter}}\rangle}=\dfrac{5/27}{1/9}\) | \(\tfrac53\) |

**Interpretation.** Because \(\hat G\) is a symmetric one-body sum it commutes with \(\mathcal{A}_{\mathrm{inter}}\), so the RGM-normalized amplitude is **unchanged** (\(5/3\)) while both the exchange and un-normalized antisymmetrized pieces are Pauli-suppressed by exactly the CFS kernel ratios \(-1/81\) and \(1/9\). At the \((0s)^{6}\) CFS level the quark Pauli exchange therefore leaves the normalized \(g_{A}^{N}=5/3\) intact.

### 5.4 Quarkyonic Urca

In the deconfined interior, \(d\leftrightarrow u+e^{-}+\bar\nu_{e}\) and \(u+e^{-}\to d+\nu_{e}\) are single-quark vertices governed by \(V_{ud}\) and the EW-3 \(V\!-\!A\) structure; in the baryonic shell near \(k_{F}\), the same \(\hat O_{F},\hat O_{GT}\) act on the \(3q\) Faddeev shell states of Doc 02 Pillar F-1/F-4. Momentum conservation (triangle inequality) gates the **direct** channel:

\[
k_{F}^{(d)}\le k_{F}^{(u)}+k_{F}^{(e)}.
\]

(For massless \(u,d\) plus \(e\) with charge neutrality \(2n_{u}-n_{d}=3n_{e}\), \(n_{q}=k_{q}^{3}/\pi^{2}\), and chemical equilibrium \(\mu_{d}=\mu_{u}+\mu_{e}\), one finds \(k_{e}=k_{u}/4\), \(k_{d}=\tfrac54k_{u}\): the inequality is exactly saturated — the marginal Iwamoto threshold.) For the baryonic shell the analogous nucleon bound is \(k_{n}\le k_{p}+k_{e}\).

---

## 6. Pillar EW-4 — Chiral \(V\!-\!A\) Helicity, \(O_{h}^{D}\) Parity Violation & Color Fierz

**Header:** `ElectroweakSymmetry.hpp` — `v_minus_a_helicity_weight`, `verify_cubic_pv_selection_rule`, `ColorAntisymmetricPairProjector`, `six_quark_color_antisymmetric_pair_projector`.

### 6.1 Helicity weight

For a lepton (or quark) of helicity \(\lambda=\pm\tfrac12\) and speed \(\beta=v/c\), the \(V\!-\!A\) vertex weight is

\[
\boxed{w(\lambda,\beta)=1-2\lambda\beta}.
\]

\(\lambda=-\tfrac12\): \(1+\beta\) (left-handed favored); \(\lambda=+\tfrac12\): \(1-\beta\). At \(\beta\to1\) the right-handed state is fully suppressed (\(w=0\)); at \(\beta=0\), \(w=1\) for both helicities. Normalized longitudinal polarization \(P_{L}=\dfrac{w(-\tfrac12)-w(+\tfrac12)}{w(-\tfrac12)+w(+\tfrac12)}=\beta\). `v_minus_a_helicity_weight(HalfInteger lambda, double beta)` is the implementation; \(\lambda\) is validated against \(\pm\tfrac12\).

Helicity amplitudes use the Jacob–Wick conventions of Doc 02 (`jacob_wick_helicity_amplitudes`, parity phase \(\eta(-1)^{J-3/2}\)).

### 6.2 \(O_{h}^{D}\) selection rule for parity violation

The PV weak NN Hamiltonian \(\hat O_{PV}\) is a rotational scalar that is parity-odd (\(A_{1}^{-}\) of \(O_{h}\)). Since \(\Gamma^{\pm}\otimes A_{1}^{-}=\Gamma^{\mp}\) for every double-valued \(O_{h}^{D}\) irrep,

\[
\boxed{
\langle\Gamma'|\hat O_{PV}|\Gamma\rangle\neq0
\ \Longrightarrow\
\Gamma'=\Gamma\ \text{with opposite parity:}\quad
G_{1}^{+}\!\leftrightarrow G_{1}^{-},\ \;
G_{2}^{+}\!\leftrightarrow G_{2}^{-},\ \;
H^{+}\!\leftrightarrow H^{-}.
}
\]

All other \(\Gamma\neq\Gamma'\) pairs (e.g. \(G_{1}^{\pm}\leftrightarrow G_{2}^{\mp}\), \(G_{1}^{\pm}\leftrightarrow H^{\mp}\)) vanish. `verify_cubic_pv_selection_rule(J)` builds the `cubic_double_group_projector`s \(P_{\Gamma}\) (order-96 group, \(d_{\Gamma}=2,2,4\)) at total \(J\) and returns the maximal leakage \(\max\lvert\langle\Gamma'|O_{PV}|\Gamma\rangle\rvert\) outside the parity-partner pairs; \(0\) means the rule holds. This gives box-periodic (SingletonFFT) PV matrix elements the same exact little-group bookkeeping as the parity-conserving sector.

### 6.3 Color-Fierz pair projector on the 5D hidden-color basis

Weak non-leptonic \(\Delta S=1\) and \(\Delta I=1/2\) transitions generate color-Fierz structure between quark pairs. In `SixQuarkColorBasis` (5 singlets) the \(\bar{\mathbf3}\)-pair projector for the inter-cluster pair \((3,6)\) is

\[
\boxed{\Pi_{\bar{\mathbf3},36}^{\mathrm{color}}=\tfrac12\bigl(I_{5}-P_{36}^{\mathrm{color}}\bigr)}
\]

(\(P_{36}^{\mathrm{color}}\) the exact \(5\times5\) `SignedRadical` matrix \(\langle\alpha\vert P_{36}\vert\beta\rangle\)). Properties:

- \(\Pi^{2}=\Pi\), \(\Pi=\Pi^{\dagger}\) (exact via `SignedRadical`).
- \(\mathrm{tr}\,\Pi=3\): rank equals the multiplicity of \(\mathbf3\) in \(\mathbf3^{\otimes4}\) (spectator four quarks), the complement \(\mathbf6\)-pair subspace has rank \(5-3=2\).
- **Nucleon–nucleon element** \(\Pi_{00}=\langle(\mathbf1\otimes\mathbf1)_{\mathbf1}\vert\Pi\vert(\mathbf1\otimes\mathbf1)_{\mathbf1}\rangle=\tfrac13\), i.e. \(\langle P_{36}^{\mathrm{color}}\rangle_{00}=\tfrac13\) — the color factor entering the \(-\tfrac1{81}\) RGM anchor.

`six_quark_color_antisymmetric_pair_projector()` returns `Pi_radical` (exact), `Pi_double`, `trace` and `nn_expectation` (\(=\Pi_{00}\)) as exact `Rational`.

### 6.4 Hypernuclear weak \(\Delta S=1\)

`ElectroweakFermion::Strange` enters via the CKM element \(V_{us}\) (EW-2) and the \(Z^{0}\) couplings (EW-1; \(g_{V}^{s}=g_{V}^{d}\), \(g_{A}^{s}=g_{A}^{d}\) — universality of down-type). Kinematics with an \(s\) quark use the sealed general-mass `JacobiKinematics{mass[3]}` of Doc 02 (cyclic \(\alpha=(12)3,(23)1,(31)2\)). Flavor-space CFS (1728) in `SymmetricGroupCfp` is \(u/d\) only; **strangeness-carrying \(3q\) CFS** (\(SU(3)_{F}\) flavor, \(\Lambda\), \(\Sigma\), \(\Xi\)) is a roadmap item and is **not** part of Gate F7.

---

## 7. Header Roadmap & Zero-Breaking Integration

```text
include/mosaiq/wigner/
├── Rational.hpp              # Phase 1 — sealed
├── HalfInteger.hpp           # Phase 1 — sealed
├── WignerSymbols.hpp         # Phase 1 — sealed
├── RotationMatrix.hpp        # Phase 1 — sealed
├── SpaceGroup.hpp            # Phase 1 — sealed
├── BrillouinZone.hpp         # Phase 1 — sealed
├── BlochTransport.hpp        # Phase 1 — sealed
├── SignedRadical.hpp         # Phase 2 — sealed (MW-04)
├── Wigner9j.hpp              # Phase 2 — sealed
├── JacobiRecoupling.hpp      # Phase 2 — sealed (MW-05)
├── Su3Algebra.hpp            # Phase 2 — sealed
├── SymmetricGroupCfp.hpp     # Phase 2 — sealed
├── HelicityCubicIrreps.hpp   # Phase 2 — sealed
└── ElectroweakSymmetry.hpp   # Phase 3 — NEW (MW-06)
```

| Header | Key types / APIs |
|--------|------------------|
| `ElectroweakSymmetry.hpp` (EW-1) | `ElectroweakFermion{Up,Down,Charm,Strange,Top,Bottom,NeutrinoE,Electron}`, `Chirality{Left,Right}`, `ChiralWeakMultiplet{t_weak,t3_weak,hypercharge_Y,electric_charge_Q}`, `chiral_weak_quantum_numbers`, `neutral_current_gV_rational`, `neutral_current_gV`, `neutral_current_gA_rational` |
| (EW-2) | `CkmAngles`, `Mat3c`, `build_ckm_matrix`, `jarlskog_invariant`, `jarlskog_from_angles` |
| (EW-3) | `apply_three_quark_fermi_plus`, `apply_three_quark_gamow_teller_z_plus`, `baryon_fermi_matrix_element`, `baryon_gamow_teller_z_matrix_element`, `apply_six_quark_gt_spin_raise_iso_lower`, `SixQuarkWeakTransitionSummary`, `evaluate_pp_to_deuteron_gamow_teller` |
| (EW-4) | `v_minus_a_helicity_weight`, `verify_cubic_pv_selection_rule`, `ColorAntisymmetricPairProjector`, `six_quark_color_antisymmetric_pair_projector` |

**Integration rules (non-negotiable):**

1. `ElectroweakSymmetry.hpp` **must not** modify any Phase-1 source nor any MW-04 / MW-05 header or `.cpp`; it only `#include`s `HalfInteger`, `Rational`, `SignedRadical`, `Su3Algebra`, `SymmetricGroupCfp`, `HelicityCubicIrreps`.
2. Flavor/spin bit encoding (\(0\leftrightarrow+\tfrac12\ \uparrow/u\), \(1\leftrightarrow-\tfrac12\ \downarrow/d\)), `cfs_index`, quark labeling \(0..5\), and `P36` convention are **inherited verbatim** from `SymmetricGroupCfp` / `Su3Algebra`.
3. Rational/radical quantities (hypercharges, \(g_{A}^{f}\), \(g_{V}^{f}\) at rational \(\sin^{2}\theta_{W}\), \(5/3\), \(2\sqrt2/3\), \(-1/81\), \(1/9\), \(\Pi_{00}\)) must be exact; floating gates apply only to CKM, helicity weights, and PV leakage.
4. `MOSAIQ_WIGNER_AS_SUBPROJECT` remains the consumption path for downstream weak-physics codes.
5. Do not mix \(\beta^{-}\) (\(\tau^{+}\), \(d\to u\)) and \(\beta^{+}\) (\(\tau^{-}\), \(u\to d\)) ladders; each API names its direction explicitly.

### 7.1 Gate F7 verification matrix

| Sub-gate | Identity | Bound |
|----------|----------|-------|
| F7-EW1 | \(Q=T_{3L}+Y_{W}/2\) for all `ElectroweakFermion` × `Chirality` | exact |
| F7-EW1 | \(g_{V}=T_{3L}-2Q\sin^{2}\theta_{W}\), \(g_{A}=T_{3L}\) (rational and double agree) | exact / `< 1e-15` |
| F7-EW1 | Per-generation anomaly sums \(=0\); \(Q_{W}^{p}=1-4\sin^{2}\theta_{W}\), \(Q_{W}^{n}=-1\) | exact |
| F7-EW2 | CKM unitarity \(\lVert V^{\dagger}V-I\rVert_{\max}\) | `< 1e-14` |
| F7-EW2 | \(J_{CP}\) from matrix elements vs closed form | `< 1e-15` |
| F7-EW2 | Rephasing invariance of \(\lvert V_{\alpha i}\rvert\) and \(J_{CP}\) | `< 1e-14` |
| F7-EW3 | \(g_{V}=1\), \(g_{A}^{N}=\tfrac53\), \(\lvert g_{A}^{N\Delta}\rvert=\tfrac{2\sqrt2}{3}\), \(\langle\Delta\lvert O_{F}\rvert N\rangle=0\) | `< 1e-14` |
| F7-EW3 | \(pp\to d\): direct \(\tfrac53\), \(P_{36}\) \(-\tfrac5{243}\), \(\mathcal{A}_{\mathrm{inter}}\) \(\tfrac5{27}\), normalized RGM \(\tfrac53\) | `< 1e-14` |
| F7-EW4 | \(w(\lambda,\beta)=1-2\lambda\beta\); \(P_{L}=\beta\) | `< 1e-15` |
| F7-EW4 | \(O_{h}^{D}\) PV selection leakage (\(G_{1}^{\pm},G_{2}^{\pm},H^{\pm}\)) off the partner pairs, tested over half-odd \(J\) | `< 1e-14` |
| F7-EW4 | \(\Pi_{\bar{\mathbf3},36}\): idempotent, Hermitian, \(\mathrm{tr}=3\), \(\Pi_{00}=\tfrac13\) | exact / `< 1e-14` |
| Regression | Phase-1 (3,112) and Faddeev F1–F6 (21,240) remain green; current suite F1–F7 = **21,285** | 0 failures |

---

## 8. Ecosystem Position

| Consumer | Uses from Wigner (MW-06) |
|----------|--------------------------|
| `MosaiQ-Faddeev` | EW-3 \(\hat O_{F},\hat O_{GT}\) on \(3q\)/\(6q\) shells; `JacobiKinematics` with \(s\) quark for \(\Delta S=1\) |
| Quarkyonic Urca / neutron-star cooling codes | EW-1 couplings, EW-2 \(V_{ud},V_{us}\), EW-4 helicity weights, direct-Urca triangle inequality |
| PV \(NN\) / \(e\)-scattering | EW-1 \(Q_{W}\); EW-4 \(O_{h}^{D}\) selection with Phase-2 `cubic_double_group_projector` |
| `MosaiQ-Singleton-FFT` | PV matrix elements on periodic momentum lattices via `HelicityCubicIrreps` |
| `MosaiQ-Keldysh` / `MosaiQ-Hodge` | Phase-1 only; unaffected |

---

## 9. Revision History

| EO | Seal |
|----|------|
| MW-01 | Zero-dep skeleton (Doc 01) |
| MW-02 | TR XOR, retarded transport, algebraic \(D_{\mathrm{real}}\) (Doc 01) |
| MW-03 | Faddeev / Quarkyonic blueprint (Doc 02) |
| MW-04 / MW-05 | Phase-2 symbols implemented & sealed (21,240 `faddeev` + 3,112 Phase-1 checks; Doc 02) |
| MW-06 | This document: Electroweak & Chiral \(V\!-\!A\) extension — Pillars EW-1…EW-4, `ElectroweakSymmetry.hpp`, Gate F7; no MW-04 / MW-05 source edits |
