# Lean build spec: "Two Copies and a Fermion Spectrum" + "A Fermion on the Fold"

Daniel's request (Dec 9, 2026): every PROVED statement in the paper kernel-checked in GPPVerify.
Paper: `black_holes_fermion_spectrum.tex` at GPPDiscovery5 `2d028e4`. The physics companion
`fermion_on_the_fold.tex` has no theorem environments of its own. Its PROVED rows cite the companion,
and its equations `eq:primaries`, `eq:fold`, `eq:det`, `eq:primon` are covered below.

Branch: **GPPVerify `heart/fermion-fold`** (off main `9178941`). Files:
- `GppVerify/RiemannHypothesis/HeartFermionFold.lean` (namespace `HeartFermionFold`)
- `GppVerify/RiemannHypothesis/HeartFoldHorizon.lean` (namespace `HeartFoldHorizon`)

Both are root-wired and the counts are synced. `lake build` of both modules succeeds.
Every `#print axioms` shows `[propext, Classical.choice, Quot.sound]`.
Gates pass: sorry, import graph, native_decide, vacuity, stub naming.

**Custodian while Claude is paused:** Flint. She builds the part (b) items, audits the branch, and merges.

Labels: PROVED / CITED / CONDITIONAL / HEURISTIC / OPEN. RH is a theorem (Alpöge, Nov 20 2026), but it
is not in GPPVerify. It enters only as the explicit hypothesis `RiemannHypothesis` (Mathlib's statement).

## Conventions in Lean
- `xi s := (s(s-1)Λ₀(s) + 1)/2`, the entire ξ. `xi_eq` gives `xi = ½ s(s-1) Λ(s)` off {0,1}, and
  `xi 0 = xi 1 = ½`. Note: `GppFE.riemannXi := ½ s(s-1)·completedRiemannZeta` takes the value **0** at s = 0, 1,
  because of Mathlib's junk value of Λ at the poles. It must not be used for zero-set statements.
- `gam ρ := -i(ρ-½)`, so that `ρ = ½ + i·gam ρ`, and `lam ρ := (gam ρ ^ 2)⁻¹`.

## Statement by statement

| Paper | Status | Lean (branch) / existing | Part |
|---|---|---|---|
| Prop `prop:vac` (i) at ∞: Gaussian self-dual | PROVED | Mathlib `fourierIntegral_gaussian_pi` (exists) | (a) existing |
| Prop `prop:vac` (i) at p: `\hat{1_{Z_p}} = 1_{Z_p}` | PROVED | **missing** as a local Q_p statement | (b) |
| Prop `prop:vac` (ii) at p: `Z_p(1_{Z_p},s)=L_p(s)` | PROVED | `PadicZetaIntegralClosedForm.tate_local_zeta_integral` (real s, lintegral); `LocalTateEvaluations` | (a) existing; complex-s version (b) |
| Prop `prop:vac` (ii) at ∞: `Z_∞ = Γ_ℝ` | PROVED | `LocalTateEvaluations.archimedean_evaluation_Gammaℝ` | (a) existing |
| Prop `prop:vac` (iii): `E_v^2 = (f(-·),s)`, zeta data invariant | PROVED | ∞: Mathlib Fourier inversion; p: **missing** | (b) for p |
| Thm `thm:local` at ∞ (all Schwartz f, 0<Re s<1) | PROVED | `SchwartzTateLocalFE.localFE_schwartz_ratio` | (a) existing |
| Thm `thm:local` at p (all Schwartz–Bruhat f) | PROVED | `LocalTateEvaluations.local_functional_equation_p` covers the vacuum only. **General f missing** | (b) |
| Thm `thm:global`(1): F_A factorizes, `F_A f⁰ = f⁰`, `Z(f⁰,s)=Λ(s)` (Re s>1) | PROVED | `TateIdeleIntegral.integral_tateIntegrand_gaussian`; `AdelicFiniteFourier`. The tensor-factorization statement is **missing as one theorem** | (b) packaging |
| Thm `thm:global`(2): Tate's global FE | CITED | `TateGlobalFE.tateLambda_functional_equation`, `TateGaussian.tateLambda_gaussian` (exists, bonus) | not required |
| Thm `thm:global`(3): `Λ(s)=Λ(1-s)`, `ξ(s)=ξ(1-s)` | PROVED | `HeartFermionFold.xi_one_sub`; `GppFE.completed_zeta_functional_eq` | (a) done |
| Rem `rem:DH` (Davenport–Heilbronn) | CITED | not formalized | none |
| Prop `prop:fock` (1),(2): Fock traces = det / inverse det, trace class | PROVED | Finite form: `ArithmeticFermionSector.fermi_trace`, `fermi_supertrace`, `boson_mul_supertrace`. **Hilbert-space Fock spaces Γ±(T), trace class, `Tr Γ₋(T) = det(I+T)`: missing** | (b) |
| Thm `thm:primon` / `eq:primon`: ζ = boson trace, 1/ζ = Σμ(n)n^{-s}, fermion trace = ζ(s)/ζ(2s) | PROVED | `ArithmeticFermionSector.moebius_lseries_eq_inv_zeta`, `fermi_global_trace`, `fermi_global_supertrace`; Mathlib `riemannZeta_eulerProduct_tprod` | (a) existing (combinatorial/Euler-product form); operator form (b) with `prop:fock` |
| Lemma `lem:real`: ξ has no real zeros | PROVED | `HeartFermionFold.xi_ofReal_ne_zero`, `xi_half_ne_zero`, `im_ne_zero_of_xi_eq_zero` (uses `GppHeartZeta.riemannZeta_ne_zero_of_mem_Ioo`) | (a) done |
| Thm `thm:det` / `eq:det`: `ξ(½+√u)/ξ(½) = ∏(1+uλ_π)`, Σ|λ|<∞, A normal trace class | PROVED | Algebra done: `one_add_mul_lam_eq_zero_iff` (the factor of pair π vanishes exactly at u=(ρ-½)²), `lam_one_sub`, `xi_half_sub` (branch independence), `det_one_add_smul_diagonal`. **Missing: Hadamard factorization for entire functions of order < 1 (genus 0), order of ξ = 1, G(w)=Ξ(√w) entire of order ½, convergence exponent; diagonal trace-class operator on ℓ²(P); Fredholm det** | (b) |
| Weil explicit formula display | CITED | not formalized | none |
| Thm `thm:fold`(1): Z is V-invariant | PROVED | `xi_zero_klein`, `xi_conj`, `xi_one_sub`. **Multiplicities** (analytic order preserved under s↦1-s, s↦s̄): **missing** | (a) sets done; multiplicity (b) |
| Thm `thm:fold`(2): orbit has 4 or 2 points; 2 ⇔ Re ρ=½; stabilizer | PROVED | `quartet`, `quartet_folds_iff`, `xi_zero_quartet_folds_iff`, `quartet_card_two_or_four`, `fold_fixed_iff`, `shadow_fixed_iff`, `conj_fixed_iff` | (a) done |
| Thm `thm:fold`(3): (a)⇔(b)⇔(c)⇔(d) | PROVED | `re_half_iff_gam_real`, `lam_real_iff`, `lam_pos_iff` | (a) done |
| Thm `thm:fold`(4): `λ_{π̄} = conj λ_π`; quartet block normal, not self-adjoint | PROVED | `lam_conj`, `gam_conj`; finite block: `diagonal_isHermitian_iff` | (a) done |
| Cor `cor:sa` (i)⇔(ii)⇔(iii) | PROVED | Eigenvalue form: `line_iff_lam_real`, `line_iff_lam_pos`. Finite-dim operator form: `diagonal_isHermitian_iff`, `diagonal_posSemidef_iff`. **ℓ² diagonal-operator form: missing** | (a) + (b) |
| Cor `cor:sa` (iv) | PROVED as corrected | `exists_real_energy_iff`, `lam_eq_exp_neg_energy`. **See the wording flag below** | (a) done |
| Remarks (bispinor, Higgs, horizon, dialects meet, context) | HEURISTIC | not formalizable | none |
| Prop `prop:boostdil` | PROVED | `HeartFoldHorizon.boost_mem_rightWedge_iff`, `boost_mem_leftWedge_iff`, `boost_mem_futureHorizon_iff`, `boost_on_horizon`, `neg_mem_rightWedge_iff`, `boost_fixed_iff` | (a) done |
| Thm `thm:BW` (Bisognano–Wichmann) | CITED | not formalized | none |
| Prop `prop:tfd` | PROVED | Algebraic core: `tfd_state`, `tfd_separating`, `tfd_cyclic`, `tfd_tomita`, `tfd_J_involutive`, `tfd_J_left_mul`. **Missing: Δ^{it} formula and uniqueness of the polar decomposition (finite-dim Tomita–Takesaki), Δ positive** | (a) core + (b) |
| Prop `prop:line`: Mellin identities | PROVED | `mellin_dil`, `mellin_J`, `mellin_conj`; primaries `dil_primary`, `J_primary`, `J_primary_fixed_iff` (`eq:primaries`, `eq:fold`) | (a) done |
| Prop `prop:line`: unitarity of the Mellin transform on Re s=½ | PROVED | `Analysis.MellinPlancherelHalfLine`, `MellinPlancherelL2` | (a) existing |
| Prop `prop:line`: the dilation generator has purely a.c. spectrum | PROVED | **missing** (spectral theory of unbounded self-adjoint generators) | (b) |
| Thm `thm:dialects`(1): self-adjoint trace-class B, det(I+uB)=centred ξ ⇒ line, B ≥ 0, B ≅ A on ker⊥ | PROVED | Eigenvalue form: `line_of_fermion_det` (μ real summable, ∏'(1+uμⱼ) = centred ξ ⇒ all μⱼ ≥ 0 and all zeros on the line). Finite matrices: existing `PositiveFredholmFactor.fredholm_zero_on_imaginary_axis`, `det_one_add_smul_eq_prod`. **Missing: B ↦ eigenvalue list plus det = ∏ (spectral theorem for compact self-adjoint, Fredholm det); unitary equivalence via multiplicities (needs thm:det)** | (a) + (b) |
| Thm `thm:dialects`(2) (Araki–Wyss) | PROVED from CITED | the identity is `prop:fock`; Araki–Wyss is cited | (b) optional |
| Thm `thm:dialects`(3) | CONDITIONAL (Alpöge) | `lam_pos_of_RH (hRH : RiemannHypothesis)`, with RH explicit | (a) done |
| Obligation `obl` | OPEN | **not formalized, not claimed** | none |
| Physics paper `eq:tfd` normalization, `Z_F = ∏(1+e^{-βε})` | standard | finite product: `fermi_trace` | (a) existing |
| Physics paper `eq:temps`, BGP gauging, Unruh/Hawking | CITED / HEURISTIC | none | none |

## Part (b): for Flint to build in GPPVerify ("just build our stuff", no upstream copies)
1. **Hadamard, genus 0.** If F is entire of order ρ_F < 1, then F(w) = F(0)·∏(1 - w/w_k) with Σ|w_k|^{-1} < ∞.
   Apply it to G(w) = ξ(½+√w): G is entire because Ξ is even, and it has order ½ because ξ has order 1
   (the order bound for ξ is needed too). Result: `xi (1/2 + u^(1/2)) / xi (1/2) = ∏' π, (1 + u * lam π)`
   over pairs, with `Summable (‖lam ·‖)`. The pairing and the factor algebra are already on the branch:
   `one_add_mul_lam_eq_zero_iff`, `lam_one_sub`.
2. **Multiplicities.** `analyticOrderAt xi (1 - s) = analyticOrderAt xi s` and the same for `conj`. This completes `thm:fold`(1).
3. **Diagonal operator on ℓ².** For λ summable, `diag λ` on `lp (fun _ => ℂ) 2`:
   self-adjoint ⇔ all λ real, and positive ⇔ all λ ≥ 0 (the ℓ² form of `cor:sa`).
4. **Fermionic and bosonic Fock spaces** over a separable Hilbert space, the second quantization Γ±(T) of a normal trace-class T,
   and `Tr Γ₋(T) = ∏(1+μⱼ)`, `Tr Γ₊(T) = ∏(1-μⱼ)^{-1}` (`prop:fock`). Then `thm:primon` in operator form.
5. **Self-adjoint trace-class bridge for `thm:dialects`(1).** For B compact self-adjoint and trace class, take the eigenvalue list μ
   (real, summable) and det(I+uB) := ∏(1+uμⱼ). Plugging into `line_of_fermion_det` gives the operator statement.
   Unitary equivalence on ker⊥ needs item 1 plus equal multisets of nonzero eigenvalues.
6. **p-adic local Tate.** In the setting of `PadicHaarMeasure`/`PadicFieldHaarMeasure`: the Fourier transform on Q_p with ψ_p,
   `\hat{1_{Z_p}} = 1_{Z_p}`, `\hat{\hat f} = f(-·)`, and the local FE `Z_p(f,s)L_p(1-s) = L_p(s)Z_p(\hat f,1-s)` for every
   Schwartz–Bruhat f with 0<Re s<1. The proof is the f↔g symmetry in the paper.
7. **`thm:global`(1) packaging.** F_A of a factorizable f is ⊗ of the local transforms, plus `F_A f⁰ = f⁰`, using the existing adelic Fourier files.
8. **Finite-dim Tomita–Takesaki** for `prop:tfd`: S = JΔ^{1/2} is the unique polar decomposition, Δ = L_ρ R_{ρ⁻¹} ≥ 0, and
   Δ^{it} = e^{-iβtH} ⊗ e^{iβt\bar H}.
9. (Optional) The dilation generator on L²(0,∞) has purely absolutely continuous spectrum.

## Wording flag (for Daniel/Heart, not a Lean issue)
`cor:sa`(iv) as now written defines h_Z e_π = 2 log|γ_π| e_π. That operator is self-adjoint for *every* zero set,
because 2 log|γ| is always real. So (iv) ⇒ (i) would prove the line with no input, and the equivalence is wrong as written.
The correct (iv): "h_Z with e^{-h_Z} = A exists and is self-adjoint", i.e. every λ = e^{-h} with h real.
That is what `exists_real_energy_iff` proves. Turbo's Dec 9 audit called (iv) "unaffected". It is not.
Suggested wording: *(iv) A = e^{-h_Z} for a self-adjoint h_Z (on the line, h_Z e_π = 2 log|γ_π| e_π).*
The physics paper's "βε = 2 log γ" would read better as 2 log|γ|.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
