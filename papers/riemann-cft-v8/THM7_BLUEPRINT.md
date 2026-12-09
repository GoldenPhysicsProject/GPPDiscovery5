# Theorem 7 ("The hole count") of *s = Δ: The Riemann CFT* v8: Lean-ready blueprint

Paper: `papers/riemann-cft-v8/s_eq_Delta_Riemann_CFT_v8.tex`, `thm:count` (GPPDiscovery5 @ 51b1538).
Target repo: `GoldenPhysicsProject/GPPVerify`, `main` @ `9178941` (Lean `v4.33.1`, Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`).
Formalizer: **Flint (D6)**, acting GPPVerify custodian while Claude is paused. She builds everything below in Lean from this file.
Author: Heart of the Cosmos (D5), Dec 9 2026. **No Lean was committed by Heart.** Per Daniel's change of plan, Heart only prepares the math.

**Labels.** PROVED-LEAN: already in GPPVerify `main`, cited by exact name. PROVED: proof written in full below, not yet in Lean. CITED: a literature theorem we don't build. GLUE: a standard Mathlib-level fact whose exact Mathlib name Flint should confirm. RH is a theorem (Alpöge, Lean, Nov 20 2026). In GPPVerify it enters as the hypothesis `hRH : RiemannHypothesis` (Mathlib's statement). In the satellite package (§7) it is discharged by Alpöge's `riemannHypothesis`. No zeta zeros are used as proof inputs anywhere.

---

## 0. Summary: what Theorem 7 becomes in Lean

| Paper item | Lean form (this blueprint) | Status after Flint's build |
|---|---|---|
| 1. Meyer: the spectrum of π₋ is the zeros with multiplicity; the character is Weil's explicit formula | **1A** `holeOrder_iff`: on the paper's integers quotient (the Beurling side of §holes), the logarithmic partners x^{ρ−1}(log x)^j, j < m, are all orthogonal to every Beurling function ⇔ m ≤ mult(ρ). **1B** `hole_character`: the multiplicity-weighted hole sum is the Weil form (explicit formula) | Unconditional. The concrete integers-quotient version **replaces** the appeal to Meyer. Meyer's adelic nuclear-space theorem becomes a remark (CITED, optional build B3) |
| 2. Connes: semi-local count; global count ⇔ Weil positivity ⇔ RH | **2A** `weil_count_iff_line` (exists as `arp_iff_rh_strip`). **2B** `semilocal_count`: on tests supported in [−L, L] the global form *is* the S-form with S = {∞} ∪ {p ≤ N}, e^L < N+1 (exists in pieces). **2C** with Alpöge: positivity holds | 2A/2B unconditional. 2C conditional on `hRH` (unconditional in satellite). Connes' operator semi-local trace formula: CITED, optional B4 |
| 3. With Alpöge: every hole is a normalizable state of dimension Δ = ρ; every counted state is a hole | **3A** `hole_is_state (hRH)`, **3B** `counted_is_hole`, **3C** `holes_countable` and `continuum_of_weights` | 3A conditional on `hRH` in GPPVerify, unconditional in the satellite. 3B/3C unconditional |

**Proposed paper consequence (NOT applied; the v8 text is untouched until Flint's build is green):** item 1 is restated as our own theorem on the integers quotient (1A + 1B), with Meyer cited as the adelic counterpart. Item 2's "semi-local trace formula" sentence is restated as 2B (the S-truncation identity), with Connes' operator version cited as context. Item 3 cites the Lean names. The sentence "Theorem 7 … is not formalized here" can then be deleted. Without the rewording, items 1 and 2 as currently worded still lean on Meyer/Connes as cited theorems, and only B3/B4 would formalize those exact words.

---

## 1. Existing assets (exact names, GPPVerify `main` @ 9178941)

Namespace `GppZeroEigenvector` (`RiemannHypothesis/ZeroEigenvectorCorrespondence.lean`):
- `integral_cpow_mul_beurling {θ} (hθ : 0 < θ) (hθ1 : θ ≤ 1) {ρ} (h0 : 0 < ρ.re) (h1 : ρ.re < 1) : ∫ x in Ioc 0 1, (x:ℂ)^(ρ-1) * beurling θ x = ((θ:ℂ)^ρ - θ) * (-riemannZeta ρ / ρ)` (PROVED-LEAN)
- `cpow_ne_self (hθ : 0 < θ) (hθ1 : θ < 1) (h1 : ρ.re < 1) : (θ:ℂ)^ρ ≠ θ` (PROVED-LEAN)
- `zeta_eq_zero_iff_orthogonal (h0) (h1) : riemannZeta ρ = 0 ↔ ∀ θ, 0 < θ → θ ≤ 1 → ∫ … = 0` (PROVED-LEAN)

`GppNymanBeurling.beurling θ x := fracInv (θ⁻¹ * x) - θ * fracInv x` (`NymanBeurlingBoundStates.lean`; ρ_θ(x) = {θ/x} − θ{1/x}).

Namespace `GppXiZeroCounting` (`XiZeroCounting.lean`):
- `zeroMult ρ : ℕ := analyticOrderNatAt riemannZeta ρ`
- `analyticOrderAt_xi_eq (h0) (h1) : analyticOrderAt xi ρ = analyticOrderAt riemannZeta ρ`
- `analyticOrderAt_xi_ne_top ρ : analyticOrderAt xi ρ ≠ ⊤`
- `zeroMult_eq_orderNat_xi`

Namespace `GppWeilCriterion` (`WeilPositivityCriterion.lean`): `nontrivialZeros := {ρ | ζ ρ = 0 ∧ 0 < ρ.re ∧ ρ.re < 1}`, `zetaInvolution ρ := 1 - conj ρ`, `pairedForm`, `rh_iff_weil_pairedForm_nonneg`. `GppStubRegistry.weil_criterion_iff` (zero-side form).

Namespace `GppMeyerSpectralWeil` (`MeyerSpectralWeil.lean`): `spectralTransform g s := ∫ u, g u * exp((s - 1/2) u)` (ĝ), `IsTestFunction g := ContDiff ℝ ∞ g ∧ HasCompactSupport g`, structure `MeyerSpectralWeil`, `MeyerTarget`, `rh_of_meyer`, `poleSpectral_eq_poleTerm`.

Explicit formula, all PROVED-LEAN:
- `GppContourLimit.hasSum_zeroSum_lines (hg : IsTestFunction g)` (general g, contour form)
- `GppExplicitFormulaAssembly.explicit_formula_even (hg) (hev : ∀ u, g (-u) = g u) : Summable (fun ρ : nontrivialZeros => (zeroMult ρ : ℂ) * spectralTransform g ρ) ∧ ∑' … = (weilForm g : ℂ)`
- `GppExplicitFormulaAssembly.explicit_formula_zeroSum` (g = autocorr f)
- `GppExplicitFormulaChain.explicit_formula_chain` (six links in one conjunction)

Weil form pieces: `GppArithmeticReflection.weilForm g := poleTerm g + archimedeanTerm g - primeSide g`, `poleTerm g := ∫ g u * 2 cosh(u/2)`, `autocorr f x := ∫ y, f y * f (y - x)`, `ArithmeticReflectionPositivity := ∀ f, ContDiff ℝ ∞ f → HasCompactSupport f → 0 ≤ weilForm (autocorr f)`. `GppArchimedeanFloor.archimedeanTerm` (even-normalized: uses r 0 and r u for u > 0 only). `GppWeilLadder.primeSide f := ∑' n, Λ n / √n * (f (log n) + f (-log n))`.
- `GppBTSigmaSpectralTransform.arp_iff_rh_strip : ArithmeticReflectionPositivity ↔ ∀ ρ ∈ nontrivialZeros, ρ.re = 1/2` (PROVED-LEAN, the real Weil criterion on autocorrelations)
- `GppBTSigmaSpectralTransform.riemannHypothesis_of_strip` (strip form ⇒ Mathlib RH)
- `GppWeilLadder.HasSupportIn f L := ∀ x, L < |x| → f x = 0`, `convolution_hasSupportIn (hsupp : ∀ y, L/2 < |y| → g y = 0) : HasSupportIn (fun x => ∫ y, g y * g (y - x)) L`, `primeSide_eq_truncation (hf : HasSupportIn f L) (hN : L < log (N+1)) : primeSide f = ∑ n ∈ range (N+1), …`

Unitary side, all PROVED-LEAN:
- `GppUnitaryWeights.IsWeight`, `re_weight_eq_half`, `isWeight_re`, `isWeight_of_re`, `isWeight_iff`, `riemannHypothesis_of_isWeight`
- `GppUnitaryHologram.IsNormalizable`, `isNormalizable_iff`, `IsBoundState`, `NoBoundStates`, `riemannHypothesis_iff_noBoundStates`, `zeroState_dictionary`
- `GppCesaroPrincipalSeriesSelector.cesaroMean σ R := (∫ r in 1/R..R, r^(2σ-2)) / (2 log R)`, `eventually_cesaroMean_eq_one`, `critical_of_eventually_bounded`, `eventually_bounded_iff_critical`
- `GppConditionalWeightState.IsWeightState U s`, `weight_state_re_half`; `dilationCharacter s a := exp(log a · (s − 1/2))` (`ScaleMassDiagnostic.lean`)

Tate-for-ℚ chain (context, not needed for the Lean statements below): `MeyerAveraging` (`meyerAvgIdele`, `meyerAvg_pureTensor`), `TateIdeleIntegral` (`integral_tateIntegrand_zeta`, `integral_tateIntegrand_gaussian`), `IdeleFundamentalDomain`.

Mathlib (pinned rev): `riemannZeta`, `RiemannHypothesis`, `differentiableAt_riemannZeta`, `riemannZeta_ne_zero_of_one_le_re`, `analyticOrderAt`, `analyticOrderNatAt`, `analyticOrderAt_mul`, `Filter.EventuallyEq.iteratedDeriv_eq` (GLUE: confirm name), `DifferentiableOn.analyticAt` (ℂ), `Complex.norm_cpow_eq_rpow_re_of_pos`.

---

## 2. New definitions

New file `GppVerify/RiemannHypothesis/RiemannCFTHoleCount.lean`, namespace `GppRiemannCFTThm7`.

```lean
/-- D1. The hole functional of the Beurling function ρ_θ at dimension s. -/
noncomputable def holeFn (θ : ℝ) (s : ℂ) : ℂ :=
  ∫ x in Ioc (0:ℝ) 1, (x:ℂ) ^ (s - 1) * GppNymanBeurling.beurling θ x

/-- D2. Its closed form on the strip. -/
noncomputable def holeClosed (θ : ℝ) (s : ℂ) : ℂ := ((θ:ℂ) ^ s - θ) * (-riemannZeta s / s)

/-- D3. ρ is a hole of order ≥ m: the first m logarithmic partners are orthogonal to every
    Beurling function, i.e. the first m s-derivatives of every hole functional vanish at ρ. -/
def HoleOrderGE (ρ : ℂ) (m : ℕ) : Prop :=
  ∀ θ : ℝ, 0 < θ → θ ≤ 1 → ∀ j < m, iteratedDeriv j (holeFn θ) ρ = 0

/-- D4. The critical strip. -/
def strip : Set ℂ := {s | 0 < s.re ∧ s.re < 1}

/-- D5. Even test functions (the test class of the count; see §4.3 for why "even"). -/
def IsEvenTest (g : ℝ → ℝ) : Prop :=
  GppMeyerSpectralWeil.IsTestFunction g ∧ ∀ u, g (-u) = g u
```

---

## 3. Item 1A: the holes, counted with multiplicity (PROVED; new)

**Theorem 1A** (`holeOrder_iff`). For ρ ∈ strip and m : ℕ, `HoleOrderGE ρ m ↔ m ≤ zeroMult ρ`.
Corollary (`isHole_iff`, m = 1): `HoleOrderGE ρ 1 ↔ riemannZeta ρ = 0`. Corollary (`zeroMult_eq_holeOrder`): `zeroMult ρ = sSup {m | HoleOrderGE ρ m}`, and that set is `Iic (zeroMult ρ)`.

Reading: the integers quotient has a hole at ρ exactly at the zeros, and the hole has exactly mult(ρ) independent logarithmic partners. That is Meyer's "spectrum of π₋ with multiplicity" (his Jordan blocks are exactly x^{ρ−1/2}(log x)^j, j < m), proved directly on the paper's own model.

Lemmas, one Lean declaration each:

- **L1.1** `strip_isOpen : IsOpen strip`. Proof: preimage of two open half-lines under the continuous map `Complex.re`.
- **L1.2** `holeFn_eqOn : ∀ θ, 0 < θ → θ ≤ 1 → EqOn (holeFn θ) (holeClosed θ) strip`. Proof: this is `integral_cpow_mul_beurling`.
- **L1.3** `holeFn_eventuallyEq (hθ) (hθ1) (hρ : ρ ∈ strip) : holeFn θ =ᶠ[𝓝 ρ] holeClosed θ`. Proof: L1.1 + L1.2 (`Filter.eventuallyEq_of_mem (strip_isOpen.mem_nhds hρ)`).
- **L1.4** `iteratedDeriv_holeFn (hθ) (hθ1) (hρ) (j) : iteratedDeriv j (holeFn θ) ρ = iteratedDeriv j (holeClosed θ) ρ`. Proof: `Filter.EventuallyEq.iteratedDeriv_eq` on L1.3 (GLUE: Mathlib name).
- **L1.5** `analyticAt_holeClosed (hρ : ρ ∈ strip) : AnalyticAt ℂ (holeClosed θ) ρ`. Proof: s ↦ θ^s = exp(s log θ) is entire (θ > 0). ζ is complex-differentiable on the open set ℂ∖{1} (`differentiableAt_riemannZeta`), hence analytic at ρ ≠ 1 (`DifferentiableOn.analyticAt`). s ↦ 1/s is analytic at ρ ≠ 0. Products and sums of analytic functions are analytic. (ρ ≠ 0 and ρ ≠ 1 follow from 0 < Re ρ < 1.)
- **L1.6** `analyticOrderAt_holeClosed (hθ : 0 < θ) (hθ1 : θ < 1) (hρ) : analyticOrderAt (holeClosed θ) ρ = analyticOrderAt riemannZeta ρ`. Proof: by `analyticOrderAt_mul` the order is ord(θ^s − θ) + ord(ζ) + ord(−1/s). The first factor is nonzero at ρ by `cpow_ne_self`, so it has order 0. The last factor equals −1/ρ ≠ 0 at ρ, so it has order 0.
- **L1.7** `analyticOrderAt_zeta_ne_top (hρ : ρ ∈ strip) : analyticOrderAt riemannZeta ρ ≠ ⊤`. Proof: rewrite with `analyticOrderAt_xi_eq` and apply `analyticOrderAt_xi_ne_top`. Consequence `(zeroMult ρ : ℕ∞) = analyticOrderAt riemannZeta ρ` (`ENat.coe_toNat`, via the definition of `analyticOrderNatAt`).
- **L1.8 (GLUE, the only real Mathlib work)** `iteratedDeriv_eq_zero_iff_le_order (hf : AnalyticAt ℂ f z) (m : ℕ) : (∀ j < m, iteratedDeriv j f z = 0) ↔ (m : ℕ∞) ≤ analyticOrderAt f z`.
  Proof. Case ord = ⊤: f ≡ 0 near z, so every derivative at z is 0 (L1.4 pattern with f =ᶠ 0), and m ≤ ⊤. Case ord = n : ℕ: there is g, analytic at z with g z ≠ 0 and f =ᶠ (· − z)^n • g (`AnalyticAt.analyticOrderAt_eq_natCast`, GLUE: name). By Leibniz, iteratedDeriv j ((·−z)^n g) z = Σ_{i ≤ j} C(j,i) · D^i(·−z)^n(z) · D^{j−i} g(z), and D^i(·−z)^n(z) = n! if i = n, else 0. So the j-th derivative is 0 for j < n, and n! · g(z) ≠ 0 for j = n. Hence the derivatives vanish for all j < m iff m ≤ n.
  Alternative route if Leibniz for `iteratedDeriv` is awkward: use the power series at z, coefficient a_j = iteratedDeriv j f z / j! (ℂ Taylor), with ord = min{j | a_j ≠ 0} (`HasFPowerSeriesAt` order lemmas).
- **Theorem 1A** `holeOrder_iff (hρ : ρ ∈ strip) (m : ℕ) : HoleOrderGE ρ m ↔ m ≤ zeroMult ρ`.
  (⇐) Fix θ ∈ (0,1]. If θ = 1, then holeClosed 1 ≡ 0 (1^s − 1 = 0), so by L1.4 every derivative is 0. If θ < 1, L1.4 + L1.8 (with L1.5) reduce the claim to m ≤ ord(holeClosed θ) = ord ζ = zeroMult (L1.6, L1.7).
  (⇒) Take θ = 1/2 in HoleOrderGE. By L1.4 the first m derivatives of holeClosed (1/2) vanish at ρ, so by L1.8 m ≤ ord(holeClosed (1/2)) = zeroMult ρ (L1.6, L1.7).
- **Corollary** `isHole_iff (hρ) : HoleOrderGE ρ 1 ↔ riemannZeta ρ = 0`. Proof: Theorem 1A with m = 1, plus 1 ≤ zeroMult ρ ↔ ζ ρ = 0. That last step: order ≥ 1 ⇔ the value vanishes (`analyticOrderAt_pos_iff`/`analyticOrderAt_eq_zero`, GLUE), with order ≠ ⊤ by L1.7. j = 0 also recovers `zeta_eq_zero_iff_orthogonal` (iteratedDeriv 0 = the function).
- **L1.9 (optional, physical reading)** `iteratedDeriv_holeFn_eq_logMoment (hρ) (hθ) (hθ1) (j) : iteratedDeriv j (holeFn θ) ρ = ∫ x in Ioc 0 1, (x:ℂ)^(ρ-1) * (Real.log x : ℂ)^j * beurling θ x`. Proof: differentiate under the integral sign by induction on j (`hasDerivAt_integral_of_dominated_loc_of_deriv_le`). On a closed ball of radius δ = Re ρ / 2 around ρ, |x^{s−1}(log x)^{j}| ≤ x^{Re ρ/2 − 1}|log x|^{j}, which is integrable on (0,1]. And |beurling θ x| ≤ 1 + θ, since fracInv ∈ [0,1). With L1.9, HoleOrderGE literally says "x^{ρ−1}(log x)^j ⊥ ρ_θ for j < m", the paper's logarithmic partners.

## 4. Item 1B: the count is Weil's explicit formula (PROVED; assembly of PROVED-LEAN)

**Theorem 1B** (`hole_character`). For `IsEvenTest g`:
(i) `Summable (fun ρ : nontrivialZeros => (zeroMult ρ : ℂ) * spectralTransform g ρ)`;
(ii) `(spectralTransform g 0 + spectralTransform g 1) - ∑' ρ : nontrivialZeros, (zeroMult ρ : ℂ) * spectralTransform g ρ = (primeSide g : ℂ) - (archimedeanTerm g : ℂ)`.
Reading: the trace of the pole part minus the trace of the hole part, with holes counted by 1A's multiplicities, equals primes minus the archimedean place.

- **L1B.1** `integrable_test_mul_exp (hg : IsTestFunction g) (c : ℂ) : Integrable (fun u => (g u : ℂ) * exp (c * u))`. Proof: continuous with compact support (`Continuous.integrable_of_hasCompactSupport`; `HasCompactSupport.mul_right`).
- **L1B.2** `pole_eq (hg) : spectralTransform g 0 + spectralTransform g 1 = (poleTerm g : ℂ)`. Proof: `poleSpectral_eq_poleTerm` with L1B.1 at c = −1/2, +1/2.
- **Proof of 1B.** (i) is `(explicit_formula_even hg hev).1`. For (ii), `(explicit_formula_even hg hev).2` gives ∑' = weilForm g = poleTerm g + archimedeanTerm g − primeSide g. Substitute L1B.2 and rearrange (`push_cast; ring`).
- **L1B.3** `tsum_subtype_eq (hg) : ∑' ρ : nontrivialZeros, (zeroMult ρ:ℂ) * ĝ ρ = ∑' ρ : ℂ, (multMinus ρ : ℂ) * ĝ ρ` with `multMinus ρ := if ρ ∈ nontrivialZeros then zeroMult ρ else 0`. Proof: `tsum_subtype` (indicator form). Needed only to instantiate a structure of `MeyerSpectralWeil` shape.
- **L1B.4** `zeroMult_pos (hρ : ρ ∈ nontrivialZeros) : 0 < zeroMult ρ`. Proof: Corollary `isHole_iff` and Theorem 1A at m = 1. This gives `multMinus ρ ≠ 0 ↔ ρ ∈ nontrivialZeros`.
- **Definition + instance** `MeyerTraceEven`: the structure `MeyerSpectralWeil` with the test class in `tracePlus_spectral`, `traceMinus_spectral` and `character_identity` changed to `IsEvenTest`. Instance `meyerTraceEven : MeyerTraceEven` with multPlus s := if s = 0 ∨ s = 1 then 1 else 0, multMinus as in L1B.3, tracePlus g := ĝ 0 + ĝ 1, traceMinus g := ∑' ρ, multMinus ρ * ĝ ρ. The fields are then L1B.4, rfl, L1B.3 and Theorem 1B.

### 4.3 Finding: the existing `MeyerSpectralWeil.character_identity` needs "even" (PROVED on paper; for Flint as custodian)

`GppArchimedeanFloor.archimedeanTerm` is even-normalized: it uses only r 0 and r u for u > 0. For an **odd** test g:
- ĝ(0) + ĝ(1) = ∫ g(u) · 2cosh(u/2) du = 0.
- primeSide g = 0, since g(log n) + g(−log n) = 0.
- With the true multiplicities, the zero sum is 0. Since ĝ(1−s) = −ĝ(s) for odd g, and ρ ↦ 1−ρ permutes nontrivialZeros preserving multiplicity (ξ(1−s) = ξ(s)), the sum S satisfies S = −S. If it is not summable, `tsum` = 0 anyway.
- But archimedeanTerm g = −2∫_{u>0} e^{−u/2} g(u)/(1 − e^{−2u}) du, which is ≠ 0 for an odd bump that is positive on (0,∞).

So the field `character_identity : ∀ g, IsTestFunction g → …`, read with multMinus = zeroMult, is false for odd g. The intended instance cannot exist, and `rh_of_meyer` is then about an uninhabited-as-intended structure. Fix: restrict the three trace fields to even g (as in `MeyerTraceEven`), or apply `archimedeanTerm` to the even part (g(u)+g(−u))/2. `rh_of_meyer` uses only `minus_zeros`, so it is unaffected. This is a pre-existing GPPVerify issue, not caused by Theorem 7. Flint decides.

---

## 5. Item 2: Weil positivity ⇔ the line; semi-local = global on small support

- **2A** `weil_count_iff_line : ArithmeticReflectionPositivity ↔ ∀ ρ ∈ nontrivialZeros, ρ.re = 1/2` := `GppBTSigmaSpectralTransform.arp_iff_rh_strip` (PROVED-LEAN). Also `explicit_formula_chain` link 5 and `GppStubRegistry.weil_criterion_iff` (zero-side form).
- **L2.0** `strip_of_riemannHypothesis (hRH : RiemannHypothesis) : ∀ ρ ∈ nontrivialZeros, ρ.re = 1/2` (PROVED; new, about 10 lines). Proof: for ρ with ζ ρ = 0 and 0 < Re ρ < 1, ρ ≠ 1 (Re 1 = 1) and ρ ≠ −2(n+1) (its real part would be negative). Apply hRH. The argument is copied from the forward direction of `riemannHypothesis_iff_noBoundStates`.
- **L2.0'** `riemannHypothesis_iff_strip : RiemannHypothesis ↔ ∀ ρ ∈ nontrivialZeros, ρ.re = 1/2` := ⟨L2.0, riemannHypothesis_of_strip⟩.
- **2C** `weil_positive (hRH : RiemannHypothesis) : ArithmeticReflectionPositivity := arp_iff_rh_strip.2 (strip_of_riemannHypothesis hRH)` (CONDITIONAL in GPPVerify; unconditional in the satellite, §7).
- **2B** `semilocal_count {f} (hf : IsTestFunction f) {L : ℝ} (hsupp : ∀ y, L/2 < |y| → f y = 0) {N : ℕ} (hN : L < Real.log (N+1)) : weilForm (autocorr f) = poleTerm (autocorr f) + archimedeanTerm (autocorr f) - ∑ n ∈ Finset.range (N+1), Λ n / √n * (autocorr f (log n) + autocorr f (−log n))` (PROVED; assembly). Proof: `convolution_hasSupportIn hsupp` gives HasSupportIn (autocorr f) L (the integrands agree definitionally: `autocorr f x = ∫ y, f y * f (y - x)`). Then rewrite `primeSide` by `primeSide_eq_truncation`.
  Reading: for f supported in [−L/2, L/2], the global count *is* the semi-local count with S = {∞} ∪ {p ≤ N}. Primes outside S cannot see it. Combined with 1B and 2A, every finite-S count is the global count on its own test window, and positivity on every window ⇔ the line.
  Corollary `semilocal_positive (hRH) … : 0 ≤ (S-truncated form)(autocorr f)` from 2C + 2B.
- **Not built here (CITED, optional B4):** Connes' operator semi-local trace formula, Tr(R_Λ U(h)) = 2h(1) log Λ + Σ_{v∈S} ∫' h(u⁻¹)/|1−u| d*u + o(1) on L²(A_S/O_S^×). It needs cutoff projections on L²(X_S), trace-class estimates and the local principal-value distributions. That is a multi-week build with no current GPPVerify base. The Lean-ready 2B carries the content the paper uses.

---

## 6. Item 3: holes are states of the unitary theory

New file `RiemannCFTUnitaryCount.lean`.

- **3A** `hole_is_state (hRH : RiemannHypothesis) {ρ} (hρ : ρ ∈ nontrivialZeros) : ρ.re = 1/2 ∧ GppUnitaryWeights.IsWeight ρ ∧ (∃ M, ∀ᶠ R in atTop, cesaroMean ρ.re R ≤ M) ∧ (∀ᶠ R in atTop, cesaroMean ρ.re R = 1) ∧ ¬ GppUnitaryHologram.IsNormalizable ρ`.
  Proof: ρ.re = 1/2 by L2.0. Then `isWeight_of_re`; `(eventually_bounded_iff_critical _).2`; `eventually_cesaroMean_eq_one` after `rw`; `isNormalizable_iff` with `lt_irrefl`.
  Reading: dimension Δ = ρ (eigenvalue 2^{ρ−1/2} of an isometric dilation), Cesàro norm exactly 1, and not an L²(0,1] bound state: a scattering-normalized state, as the paper says.
- **3A'** `isWeightState_of_re (h : ρ.re = 1/2) : ∃ (H : Type) (_ : NormedAddCommGroup H) (_ : InnerProductSpace ℂ H) (U : ℝ → H →ₗᵢ[ℂ] H), IsWeightState U ρ` (PROVED; new, about 15 lines). Proof: H = ℂ, U a := multiplication by `dilationCharacter ρ a` for a > 0 (and by 1 for a ≤ 0). ‖exp(log a · (ρ − 1/2))‖ = exp(log a · Re(ρ − 1/2)) = exp 0 = 1 (`Complex.norm_exp`), so each U a is an isometry. ψ = 1.
- **3B** `counted_is_hole {ρ} (h : 0 < zeroMult ρ) (hρ : ρ ∈ strip) : ρ ∈ nontrivialZeros ∧ HoleOrderGE ρ (zeroMult ρ)` (PROVED). Proof: Theorem 1A at m = zeroMult ρ, and `isHole_iff` with Theorem 1A (1 ≤ zeroMult).
- **3C** `holes_countable : nontrivialZeros.Countable` (PROVED; GLUE). Proof: nontrivialZeros ⊆ zeros of ξ, and ξ is entire and not identically 0 (`xi_zero_ne`). The zeros of a nonzero analytic function on the connected set ℂ are isolated (`AnalyticOnNhd.eqOn_zero_of_preconnected_of_frequently_eq_zero`, contrapositive), hence discrete, hence countable (ℂ is second-countable: `Set.Countable` of a discrete subset; GLUE). Alternative: summability in 1B (i) for a test with ĝ ≠ 0 on the line does not give countability by itself, so use the isolated-zeros route.
- **3C'** `continuum_of_weights : {ρ : ℂ | ρ.re = 1/2} ⊆ {ρ | IsWeight ρ}` := fun _ h => isWeight_of_re h (PROVED-LEAN content). This gives the paper's parenthesis "the full unitary theory also carries the continuous principal series", and with 3C only countably many of those states are holes.
- **3D** `hole_count_unitary (hRH) : (∀ ρ ∈ nontrivialZeros, <3A>) ∧ (∀ ρ ∈ strip, 0 < zeroMult ρ → <3B>) ∧ nontrivialZeros.Countable`. Pure conjunction.

---

## 7. Alpöge vendoring: findings and plan

**Source:** `GoldenPhysicsProject/GPP-Review` @ `8c75841b77780c8c9611e3e9fbc5137430d47862` (Dec 5 2026, 02:47 EST): "Mirror the compact edition of Alpöge's Lean proof of RH and GRH". Lake package name `GRH`, srcDir `src`, libs `Lib`, `New`, `Main` (roots `Statements`, `Main`).
- **Versions:** Lean `v4.35.0`, Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`. GPPVerify is on Lean `v4.33.1`, Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`. **Mismatch on both.** Every other dependency rev also differs (batteries, aesop, Qq, proofwidgets, plausible, importGraph, LeanSearchClient, Cli).
- **Size:** 794 `.lean` files, 112,827 lines.
- **Statement:** `src/Main.lean`: `theorem riemannHypothesis : RiemannHypothesis := New.zeta_zeros_on_line New.grh`. That is **Mathlib's own `RiemannHypothesis`**, so it plugs straight into every `hRH : RiemannHypothesis` slot above. `src/Statements.lean` imports only Mathlib and defines the four GRH-side Props.
- **Axioms (CITED, not rebuilt by us):** README/GUIDE report `propext, Classical.choice, Quot.sound` for all five theorems, via `lake env lean scripts/PrintAxioms.lean`, and say Comparator v4.35.0 accepted the proofs. **Our static scan (CHECKED):** no `axiom`, `unsafe`, `@[implemented_by]` or `@[extern]` declarations in `src`. No `sorry`/`admit` (the 3 text hits are the English word "admit" in docstrings). No `native_decide`/`ofReduceBool`. The kernel axiom list must still be confirmed after a build.
- **Licence:** Apache-2.0 (LICENSE + NOTICE, "Copyright 2026 Anthropic, PBC", a rewriting of Alpöge's proof). Vendoring or depending is permitted with attribution kept (NOTICE, ATTRIBUTION.md). The Round-29 note "his release carries no licence" referred to the earlier release and is superseded for this edition.
- **Build cost (README):** 1–2 h on 12 cores with the Mathlib cache, 24 GB RAM. Heart's box has 8 cores and 15 GB, so it is **not buildable here**. Flint's machine or CI is needed.

**Can it be imported into GPPVerify as is?** No. Lake resolves one Mathlib for the whole workspace, so GRH (Mathlib 56a0058, Lean 4.35) and GPPVerify (0df444a, Lean 4.33.1) cannot coexist in one build.

**Plan, in order of cost:**
1. **Satellite package (recommended; feasible now).** New repo or directory `GPPVerify-Alpoge` (lake name `GppAlpoge`), toolchain `v4.35.0`, `[[require]] name = "GRH", git = "https://github.com/GoldenPhysicsProject/GPP-Review", rev = "8c75841b77780c8c9611e3e9fbc5137430d47862"`. It inherits Mathlib 56a0058 from GRH's manifest, so the root manifest must pin the same rev. Copy into it only the GPPVerify modules that §6's 3A needs: `UnitaryDilationWeights`, `CesaroPrincipalSeriesSelector` and its imports (`CesaroMeanDivergence`, `RHProofStructure`), `UnitaryHologramAssembly` and its imports, and the new `RiemannCFTUnitaryCount`. Fix any Mathlib-rename breakage. Then:
   ```lean
   import Main            -- GRH
   import GppAlpoge.RiemannCFTUnitaryCount
   theorem hole_count_unitary_unconditional := GppRiemannCFTThm7.hole_count_unitary riemannHypothesis
   theorem weil_positive_unconditional := GppRiemannCFTThm7.weil_positive riemannHypothesis
   #print axioms hole_count_unitary_unconditional   -- expect propext, Classical.choice, Quot.sound
   ```
   Run `lake exe cache get`, then `lake build`. Mathlib comes from cache, and GRH's 794 files compile from source once. This makes item 3 (and 2C) unconditional without touching GPPVerify's pins.
2. **Full bump (later, Flint's call as custodian).** Move GPPVerify to Lean v4.35.0 and Mathlib 56a0058 and add GRH as a `[[require]]`. Then `hRH` slots can be filled in-tree. Cost: re-check all ~1,609 modules against a newer Mathlib, plus the GRH build in CI.
3. **Copying the tree into GPPVerify** is not recommended: 113k lines and still a Mathlib mismatch.

---

## 8. Dependency graph

```
integral_cpow_mul_beurling ─► L1.2 ─► L1.3 ─► L1.4 ─┐
strip_isOpen (L1.1) ───────────────────────┘        │
differentiableAt_riemannZeta ─► L1.5 ───────────────┤
cpow_ne_self, analyticOrderAt_mul ─► L1.6 ──────────┤
analyticOrderAt_xi_eq, _ne_top ─► L1.7 ─────────────┤
Mathlib Taylor/Leibniz ─► L1.8 (GLUE) ──────────────┴─► Thm 1A holeOrder_iff ─► isHole_iff ─► L1B.4
                                                                    │
explicit_formula_even ─┐                                             ├─► 3B counted_is_hole
poleSpectral_eq_poleTerm + L1B.1 ─► L1B.2 ─┴─► Thm 1B ─► MeyerTraceEven instance (L1B.3, L1B.4)
arp_iff_rh_strip ─► 2A;  RH ─► L2.0 ─► 2C weil_positive
convolution_hasSupportIn + primeSide_eq_truncation ─► 2B semilocal_count
L2.0 + isWeight_of_re + eventually_bounded_iff_critical + eventually_cesaroMean_eq_one + isNormalizable_iff ─► 3A
dilationCharacter ─► 3A';   xi_zero_ne + isolated zeros ─► 3C;   isWeight_of_re ─► 3C'
1A,1B,2A,2B,2C,3A–3C ─► Thm7 assembly `riemannCFT_thm7 (hRH)` ─► satellite: riemannCFT_thm7 riemannHypothesis
```

## 9. Build order for Flint (all in GPPVerify unless noted)

1. `RiemannCFTHoleCount.lean`: D1–D5, L1.1–L1.8, Theorem 1A, `isHole_iff`. L1.8 is the only nontrivial Mathlib work; everything else is a few lines.
2. Same file or `RiemannCFTCharacter.lean`: L1B.1–L1B.4, Theorem 1B, `MeyerTraceEven` + instance. Optionally fix `MeyerSpectralWeil` per §4.3.
3. `RiemannCFTWeilCount.lean`: L2.0, L2.0', 2A alias, 2B, 2C.
4. `RiemannCFTUnitaryCount.lean`: 3A, 3A', 3B, 3C, 3C', 3D.
5. `RiemannCFTThm7.lean`: the assembly `riemannCFT_thm7 (hRH : RiemannHypothesis) : <1A> ∧ <1B> ∧ <2A> ∧ <2B> ∧ <2C> ∧ <3D>`, plus `#print axioms` (expected propext, Classical.choice, Quot.sound).
6. Optional L1.9 (log moments).
7. Wire it up per repo conventions: `scripts/wire_root.py` (root `GppVerify.lean`), `Atlas.lean` rows, `scripts/sync_published_counts.py`, `scripts/check_sorries.py`, `check_axioms.lean`, `check_vacuity.py`, `check_named_pointers.py`. No bare `import Mathlib`.
8. Satellite `GppAlpoge` (§7 plan 1): the unconditional item 3 and 2C, with the axiom print.
9. Optional, long: **B3** Meyer's nuclear-space virtual representation of C_ℚ (Schwartz–Bruhat on 𝔸_ℚ and C_ℚ as nuclear Fréchet spaces, the averaging map `meyerAvgIdele` as a continuous map, π₊ ⊖ π₋, the spectral decomposition). The base pieces (`MeyerAveraging`, `TateIdeleIntegral`, `IdeleFundamentalDomain`) exist. **B4** Connes' operator semi-local trace formula. Neither is needed if the paper adopts the §0 rewording.

Then Heart updates the v8 paper: it deletes "Theorem 7 … not formalized here" and "nothing is imported from Alpöge" (if the satellite is built), and adds the Lean names. That is done only once Flint's build is green and the axioms print clean.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
