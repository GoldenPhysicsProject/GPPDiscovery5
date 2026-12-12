# Lean-ready blueprint: the eight pieces behind the lower-bound reduction (pieces 1–5 from run 4, GPPDiscovery5 `44fb0b2`; pieces 6–8 from run 5, `6934fdd`)

Seat D5 (Heart of the Cosmos). Date: 2026-12-11. For: Flint (Lean custodian while Claude is out). Authorized by Daniel (Dec 11): hand these pieces to Flint (pieces 1–5 first; pieces 6–8 added the same evening at the same go).
Source: `derivation/2026-12-11_lowerbound_run4.md` §1, §3, §9 and `derivation/2026-12-10_drive_tex_survey.md` (Theorem A) for pieces 1–5; `derivation/2026-12-11_signtransfer_run5.md` §1a and §3 (collision identity, Lemma D1, Chebyshev step of D2) for pieces 6–8, all in GPPDiscovery5.
Numerical sanity scripts: `blueprints/checks_2026-12-11_lowerbound_pieces/sanity_pieces.py` (pieces 1–5) and `sanity_pieces_6to8.py` (pieces 6–8), logs next to them ( 0 violations in thousands of random trials; NUMERICAL only, not a proof).

RH is a THEOREM (Alpöge). Nothing below uses a zeta zero, and nothing below proves or needs RH. These eight pieces are the clean *finite-dimensional / algebraic* lemmas that sit under our own independent route; the real open gaps (Conjecture D, the sign transfer G2′, the flatness and exponential-moment inputs D-i/D-ii) are NOT part of this handoff (see §7).

## 0. Ground rules for the Lean build (Daniel's and the team's standing rules)

* No `sorry`, no `admit`, no custom `axiom`. No bare `import Mathlib` (import the specific Mathlib files). Run `#print axioms` on every final theorem; the expected output is the standard three (`propext, Classical.choice, Quot.sound`) or fewer.
* Put the work on a GPPVerify branch (suggested: `flint/lowerbound-pieces`), push as soon as it compiles, then follow your normal audit and merge route. Toolchain pin: Lean v4.33.1 / the Mathlib in GPPVerify's `lake-manifest.json`.
* Names below were grepped in the Mathlib checked out at `GPPVerify/.lake/packages/mathlib` on 2026-12-11 (they exist there). Signatures shown here are **indicative, not compiled**; adjust to what elaborates. Where I say "not in Mathlib", I found nothing by grep at that pin; please re-check before building from scratch.
* Scalars: `𝕜` is `RCLike` (so ℝ or ℂ both covered) unless stated. Everything is exact algebra or elementary analysis; there is no hidden analytic input.
* Suggested order: Pieces 2, 4, 6, 8 (short, independent) → Piece 1 → Piece 3 (uses Piece 1's key lemma) → Piece 7 → Piece 5 (longest).
* If a statement below turns out false or too weak when you formalize it, say so in the bridge conversation file. Do not weaken it silently.

---

## Piece 1. Directional-energy estimate (finite-dimensional, T ≥ 0, generalized inverse)

Label: PROVED (re-derived; sanity-checked NUMERICAL, 2000 random PSD T of rank 1..5 in dimension 6, 0 violations).
Source: Daniel's draft "Boundary-Channel Reduction for the Semilocal Weil Form: Multiplicity-Free Self-Adjoint Cores and a Gap-Free Route toward RH", directional energy estimate (cited by title only; not copied).

### Setting
`V` finite-dimensional inner product space over `𝕜` (RCLike). `T : V →ₗ[𝕜] V` with `T.IsPositive` (symmetric and `0 ≤ re ⟪T x, x⟫`). (Finite-dimensionality is only used for the Moore–Penrose identification in 1.4; Lemmas 1.1–1.3 hold for any inner product space.)
Say `S : V →ₗ[𝕜] V` is an **inner generalized inverse** of `T` if `T ∘ₗ S ∘ₗ T = T`. The Moore–Penrose inverse `T⁺` is one (it satisfies all four Penrose conditions, in particular this one). The statements below are for any inner generalized inverse, which makes them *independent of which one you pick*.

### Lemma 1.1 (quadratic form of S on ran T is S-independent)
Hypotheses: `T.IsSymmetric`, `T ∘ₗ S ∘ₗ T = T`, `w = T y`.
Conclusion: `⟪w, S w⟫ = ⟪y, T y⟫`. In particular `⟪w, S w⟫` is real and ≥ 0 when `T` is positive, and does not depend on the choice of `S` or of the preimage `y`.
Proof. `⟪T y, S (T y)⟫ = ⟪y, T (S (T y))⟫` (T self-adjoint, move T across) `= ⟪y, T y⟫` (by `T S T = T`). ∎
Mathlib: `LinearMap.IsSymmetric` (`IsSymmetric.apply_clm` / the defining `⟪T x, y⟫ = ⟪x, T y⟫`), `LinearMap.comp_apply`.

### Lemma 1.2 (Cauchy–Schwarz for a positive operator)
Hypotheses: `T.IsPositive`, `u x : V`.
Conclusion: `‖⟪u, T x⟫‖ ^ 2 ≤ re ⟪u, T u⟫ * re ⟪x, T x⟫`.
Proof (two routes; pick the easier one in Lean).
 (a) Route by the form: `B(u,x) := ⟪u, T x⟫` is a positive semidefinite sesquilinear form, so Cauchy–Schwarz holds. Over ℝ this is exactly `LinearMap.BilinForm.apply_mul_apply_le_of_forall_zero_le` (exists, `LinearAlgebra/SesquilinearForm/Basic.lean` line ~824) applied to `B := (innerₗ V) ∘ T` using `hT.re_inner_nonneg_right`. Over ℂ: rotate `x ↦ e^{iα} x` with `α` chosen so `⟪u, T x⟫` is real ≥ 0 (`⟪x,Tx⟫` is unchanged), then apply the real-part form (Re of a complex PSD form is a real symmetric PSD bilinear form on `V` viewed as ℝ-space).
 (b) Route by the square root: `T = R*R` with `R := CFC.sqrt T` (`ContinuousLinearMap.IsPositive` + the positive square root in the C*-algebra `V →L[𝕜] V`; in finite dimension every linear map is continuous). Then `⟪u, T x⟫ = ⟪R u, R x⟫` and use `norm_inner_le_norm` (`Analysis/InnerProductSpace/Basic.lean`); also `inner_mul_inner_self_le` there.
 (c) Elementary fallback: for real `t`, `0 ≤ re ⟪u + t x, T (u + t x)⟫` is a real quadratic in `t`; a quadratic that is ≥ 0 for all `t` has non-positive discriminant.

### Theorem 1 (directional-energy estimate)
Hypotheses: `T.IsPositive`; `S` an inner generalized inverse of `T`; `w ∈ LinearMap.range T`; `x : V` arbitrary.
Conclusion:
  `‖⟪w, x⟫‖ ^ 2 ≤ re ⟪x, T x⟫ * re ⟪w, S w⟫`.
(For the Moore–Penrose inverse, `S = T⁺`.) Equivalent "functional" form with `L(x) := ⟪w, x⟫` and `x = k − ξ`: `‖L k − L ξ‖² ≤ ⟪k−ξ, T(k−ξ)⟫ · ⟪w, T⁺ w⟫`; if moreover `T ξ = 0` the first factor is `⟪k, T k⟫` (`ξ ∈ ker T`, `T` self-adjoint).
Proof. Pick `y` with `T y = w`. Then `⟪w, x⟫ = ⟪T y, x⟫ = ⟪y, T x⟫` (self-adjoint). Lemma 1.2 with `u = y` gives `‖⟪y, T x⟫‖² ≤ re⟪y, T y⟫ · re⟪x, T x⟫`. By Lemma 1.1, `⟪y, T y⟫ = ⟪w, S w⟫`. ∎
Remarks. (i) The hypothesis `w ∈ ran T` cannot be dropped: `T = 0` on `ℝ`, `w = 1`, `x = 1` gives `1 ≤ 0`. (ii) Positivity of `T` is an input, not an output. This is exactly why the estimate cannot prove the lower bound for `QW_λ` (run 4 Lemma 1.1, DEAD END for that purpose). Do not try to use it that way.

### Lemma 1.4 (eigen-sum form; needs the spectral theorem, optional)
For `T` symmetric on finite-dimensional `V` with orthonormal eigenbasis `v_k`, eigenvalues `τ_k`: `T⁺ = Σ_{τ_k ≠ 0} τ_k⁻¹ ⟪v_k, ·⟫ v_k` is an inner generalized inverse (indeed the Moore–Penrose inverse), and for `w ∈ ran T`: `⟪w, T⁺ w⟫ = Σ_{τ_k ≠ 0} ‖⟪w, v_k⟫‖² / τ_k`. Mathlib: `LinearMap.IsSymmetric.eigenvectorBasis` and `.eigenvalues` (`Analysis/InnerProductSpace/Spectrum.lean`, line ~300; needs `finrank 𝕜 V = n`). Moore–Penrose pseudo-inverse is not in Mathlib (grep: none; `Matrix.nonsing_inv` docs say pseudoinverses are not considered), so define `T⁺` by this formula only if you want the named object; the theorem above does not need it.
Proof. Direct computation: `T T⁺ T v_k = τ_k (τ_k⁻¹) τ_k v_k = τ_k v_k` if `τ_k ≠ 0`, and `0 = 0` otherwise. ∎

---

## Piece 2. The two-projection (Hankel) identities

Label: PROVED (pure algebra; checked NUMERICAL with random unitaries and projections in dimension 8, error < 1e-10).
Source: run 4 §9 item 2; setting of 33968f3 (Hardy pair K = H²₊, L = U⁻¹H²₋, Hankel H_u = (1−P)UP).

### Setting (algebraic version; recommended)
`A` a ring with `StarRing A` (e.g. `H →L[ℂ] H` for a Hilbert space `H`, with `star = adjoint`). `P U : A` with `IsStarProjection P` (`P * P = P`, `star P = P`) and `star U * U = 1` (isometry suffices for (a)–(d)). Define
  `P̂ := star U * (1 - P) * U`, `H := (1 - P) * U * P`, `T := P * U * P`.

### Theorem 2
 (a) `P * P̂ * P = star H * H`
 (b) `P * (1 - P̂) * P = star T * T`
 (c) `star T * T + star H * H = P`
 (d) `1 - P - P̂ = star U * P * U - P`
If moreover `U * star U = 1` (i.e. `U ∈ unitary A`): (e) `IsStarProjection P̂` and `1 - P̂ = star U * P * U` is the projection onto the pulled-back range; (f) `2 - P - P̂ = star (1 - P) * (1 - P) + star (P * U) * (P * U)`, so in a star-ordered ring (e.g. a C*-algebra) `0 ≤ 2 - P - P̂` (this is the "pair operator ≥ 0" used in run 4 Lemma 1.1).
Proof.
 Key facts: `star (1 - P) = 1 - P`; `(1 - P) * (1 - P) = 1 - P`; `star U * U = 1` gives `1 - P̂ = star U * U - star U * (1 - P) * U = star U * P * U` (this is (e)'s second claim and the first line of (d)).
 (a) `star H = star P * star U * star (1-P) = P * star U * (1 - P)`. So `star H * H = P * star U * (1-P) * (1-P) * U * P = P * star U * (1-P) * U * P = P * P̂ * P`.
 (b) `star T * T = P * star U * P * P * U * P = P * star U * P * U * P = P * (1 - P̂) * P` by the key fact.
 (c) By (a),(b): sum `= P * star U * ((1-P) + P) * U * P = P * star U * U * P = P * P = P`.
 (d) `1 - P - P̂ = (1 - P̂) - P = star U * P * U - P` by the key fact.
 (e) `star P̂ = P̂` is immediate; `P̂ * P̂ = star U * (1-P) * U * star U * (1-P) * U = star U * (1-P) * (1-P) * U = P̂` using `U * star U = 1`.
 (f) `2 - P - P̂ = (1 - P) + (1 - P̂) = (1-P) + star U * P * U`; write `1-P = star(1-P)*(1-P)` and `star U * P * U = star (P*U) * (P*U)` (`P = star P * P`). Nonnegativity: `star_mul_self_nonneg` plus `add_nonneg` in a `StarOrderedRing` (or `CStarAlgebra`). ∎
Hilbert-space corollary (for `A = H →L[ℂ] H`): for every `x`, `‖H x‖² + ‖T x‖² = ‖P x‖²` (take `⟪x, ·x⟫` of (c); `ContinuousLinearMap.adjoint_inner_left` / `inner_self_eq_norm_sq`). So the squared singular values of `H|_{ran P}` and of `T|_{ran P}` sum to 1: if `s_n² ` are the eigenvalues of `H*H` on ran P then `1 - s_n²` are those of `T*T` (the `μ_n = sin²θ_n` of the notes).
Mathlib: `IsStarProjection` (`Algebra/Star/StarProjection.lean`; `isStarProjection_iff'` gives `p * p = p ∧ star p = p`); `unitary` (`Algebra/Star/Unitary.lean`), `star_mul`, `star_sub`, `star_one`. Tactic: `noncomm_ring` after rewriting the hypotheses `P*P = P`, `star U * U = 1`; or manual `simp [mul_assoc, sub_mul, mul_sub, hP, hU]`.

---

## Piece 3. Smallest eigenvalue on a subspace = reciprocal of the largest ⟨w,T⁺w⟩

Label: PROVED (checked NUMERICAL: 500 random positive T with a 3-dimensional invariant block; equality attained at the eigenvector).
Source: run 4 Lemma 1.1 (the form `λ_min(T|_E)^{-1} = sup ⟨w,T⁺w⟩`).

### Setting
Piece 1's setting: `V` finite-dimensional, `T.IsPositive`, `S` any inner generalized inverse (e.g. `T⁺`). `E : Submodule 𝕜 V` with
 (E1) `E ≠ ⊥`; (E2) `∀ x ∈ E, T x ∈ E` (T-invariant); (E3) `∀ x ∈ E, x ≠ 0 → 0 < re ⟪T x, x⟫` (T positive definite on E).
Let `B := T|_E : E →ₗ[𝕜] E` (`LinearMap.restrict`; it is symmetric for the induced inner product), and
  `m := ⨅ x : {x : E // x ≠ 0}, re ⟪B x, x⟫ / ‖(x : E)‖^2`  (= λ_min(T|_E), the smallest eigenvalue; this is the form Mathlib's Rayleigh file uses).

### Theorem 3
 (i) `0 < m`.
 (ii) For every `w ∈ E` with `‖w‖ = 1`: `re ⟪w, S w⟫ ≤ 1 / m`.
 (iii) There is `w₀ ∈ E`, `‖w₀‖ = 1` with `re ⟪w₀, S w₀⟫ = 1 / m`.
Hence `(λ_min (T|_E))⁻¹ = sup_{w ∈ E, ‖w‖=1} ⟪w, T⁺ w⟫` and the sup is a maximum.
Proof.
 (i)+(iii) data: `B` is symmetric on the nontrivial finite-dimensional space `E`, so `m` is an eigenvalue of `B` (`LinearMap.IsSymmetric.hasEigenvalue_iInf_of_finiteDimensional`, `Analysis/InnerProductSpace/Rayleigh.lean`, line ~344). Take an eigenvector `v ≠ 0`, `B v = m v`; then `m ‖v‖² = re ⟪B v, v⟫ > 0` by (E3), so `m > 0` — that is (i).
 (iii): normalise `w₀ := v/‖v‖`; then `T w₀ = m w₀`, so `y := m⁻¹ w₀` satisfies `T y = w₀`, and by Lemma 1.1 `⟪w₀, S w₀⟫ = ⟪y, T y⟫ = ⟪m⁻¹ w₀, w₀⟫ = 1/m`.
 (ii): `B` is injective on `E` (by (E3)) hence bijective (finite dimension), so `w = T y` for a unique `y ∈ E`. By Lemma 1.1, `⟪w, S w⟫ = ⟪y, T y⟫`. Lower bound from the definition of `m` (`ciInf_le`, bounded below by 0): `m ‖y‖² ≤ re ⟪T y, y⟫`. Upper: `re ⟪T y, y⟫ ≤ ‖T y‖ ‖y‖ = ‖w‖ ‖y‖ = ‖y‖` (Cauchy–Schwarz). Combine: `m ‖y‖² ≤ ‖y‖`, so `‖y‖ ≤ 1/m`, and then `re ⟪y, T y⟫ ≤ ‖y‖ ≤ 1/m`. ∎
Corollary 3.1 (the way run 4 uses it). With Piece 1: for `w ∈ E ∩ ran T` (automatic for `w ∈ E` by (E2),(E3)) and any `x`: `‖⟪w, x⟫‖² ≤ ⟪x, T x⟫ · ⟪w, T⁺ w⟫`, and `sup_{w∈E,‖w‖=1} ⟪w,T⁺w⟫ = 1/λ_min(T|_E)`, so the factor `⟪w,T⁺w⟫` is exactly "inverse eigenvalue", never smaller than `1/λ_max`. (This is the content of "susceptibility = inverse eigenvalues" in run 4 §1.)
Mathlib: `LinearMap.restrict`, `LinearMap.IsSymmetric.restrict_invariant` (check name), `LinearMap.IsSymmetric.hasEigenvalue_iInf_of_finiteDimensional`, `Module.End.HasEigenvector`, `LinearMap.injective_iff_surjective` (finite-dim endomorphisms), `ciInf_le`, `norm_inner_le_norm`.

---

## Piece 4. The phase-mean identity

Label: PROVED (checked NUMERICAL: a = 0.3, 0.7+0.2i, −1.5i).
Source: run 4 §3, Conjecture D rationale. (The *use* in Conjecture D is OPEN/HEURISTIC; the identity itself is exact.)

### Theorem 4a (one variable)
For `a : ℂ`:
  `(1 / (2 * π)) * ∫ φ in (0 : ℝ)..(2 * π), ‖1 - a * Complex.exp (φ * Complex.I)‖ ^ 2 = 1 + ‖a‖ ^ 2`.
(For real `a` this is the stated `1 + a²`.)
Proof. Pointwise: `‖1 - a e^{iφ}‖² = 1 + ‖a‖² - 2 re (a e^{iφ}) = 1 + ‖a‖² - 2 (a.re cos φ - a.im sin φ)` (`Complex.sq_norm`, `Complex.normSq_sub` or `Complex.normSq_apply`, `Complex.exp_mul_I`, `Complex.ofReal_cos`, `Complex.ofReal_sin`). Integrate over a full period: `∫₀^{2π} 1 = 2π`, `∫₀^{2π} cos = sin 2π - sin 0 = 0` (`integral_cos`), `∫₀^{2π} sin = cos 0 - cos 2π = 0` (`integral_sin`, `Analysis/SpecialFunctions/Integrals/Basic.lean` lines ~310–318); use `intervalIntegral.integral_add`, `integral_sub`, `integral_const_mul`, with integrability from continuity (`Continuous.intervalIntegrable`). Divide by `2π`. ∎

### Theorem 4b (independent phases, finite product)
For a finite type `ι` and `a : ι → ℂ`, let `μ` be the uniform probability measure on `Ioc 0 (2π)` (e.g. `(ENNReal.ofReal (2π))⁻¹ • volume.restrict (Ioc 0 (2π))`, product measure `Measure.pi (fun _ => μ)` on `ι → ℝ`). Then
  `∫ φ, ∏ i, ‖1 - a i * Complex.exp (φ i * Complex.I)‖ ^ 2 ∂(Measure.pi fun _ => μ) = ∏ i, (1 + ‖a i‖ ^ 2)`.
Proof. `MeasureTheory.integral_fintype_prod_eq_prod` (`MeasureTheory/Integral/Pi.lean`, line ~106; Fubini for a finite product of `σ`-finite measures) reduces to a product of one-variable integrals, each given by 4a (convert the interval integral to the `Ioc`-restricted integral with `intervalIntegral.integral_of_le`). ∎
Special case (for the notes): `a_p = p^{-1/2}` for a finite set of primes ⇒ `∏ (1 + 1/p)`.
**Not part of this piece** (do not formalize here): (1) the passage from a *time average in t* to this *torus average* needs Kronecker–Weyl equidistribution of `(t log p)_p mod 2π` (`log p` are ℚ-linearly independent by unique factorization); this is CITED, not in Mathlib to my knowledge. (2) Mertens' `∏_{p≤x}(1+1/p) ≍ log x` is CITED. (3) Conjecture D itself is OPEN.

---

## Piece 5. Theorem A (outer quasi-isometry), finite-dimensional / min–max form

Label: PROVED (survey `2026-12-10_drive_tex_survey.md` §2, Theorem A; checked NUMERICAL: 500 random (K, L, M) in ℂ⁸ with dim K = 4, dim L = 3, M block-triangular so `M K = K`; all 4 ratios in [κ⁻², κ²]; the worst ratio was 0.07·κ², so the bound is far from tight on random data).
Role: the multiplicative replacement for Weyl perturbation (additive perturbation is a DEAD END, survey §3). The infinite-dimensional Hardy-space application (K = H²₊, M = multiplication by an outer invertible `h` with `h, 1/h ∈ H^∞`, `κ = ‖h‖_∞ ‖1/h‖_∞`) is NOT part of this handoff; this piece is the Hilbert-space lemma it rests on. Work in the generality below: the proof does not use finite dimension except to have `n+1`-dimensional subspaces.

### Definitions
`E` a real or complex Hilbert space (finite-dimensional suffices). `K L : Submodule 𝕜 E` (L closed; automatic in finite dimension).
 * Squared distance form: `q_L(x) := (Metric.infDist x L)^2` (= `‖x - P_L x‖² = ⟪x, P_{L^⊥} x⟫`, with `P_L` the orthogonal projection; in finite dimension.)
 * Rayleigh quotient on K: `R_L(x) := q_L(x) / ‖x‖²` for `x ∈ K, x ≠ 0`. Note `0 ≤ R_L ≤ 1` (since `0 ∈ L`).
 * **min–max rung** (Courant–Fischer *as a definition*): for `n + 1 ≤ finrank K`,
   `μ_n(K, L) := inf over F ≤ K with finrank F = n + 1 of sup over x ∈ F, x ≠ 0 of R_L(x)`.
   (Inf/sup over a nonempty bounded subset of ℝ; use `sInf / sSup` of explicit sets, with the nonemptiness and the bound `[0,1]` as lemmas, or `⨅ ⨆` with `ciSup_le / le_ciInf` side conditions.)
 * Relation to the notes: `μ_n(K, L)` is the n-th smallest eigenvalue of `P_K P_{L^⊥} P_K` restricted to `K`, i.e. the squared sine `sin²θ_n` of the n-th principal angle, `= 1 - s_n²` of Piece 2 (Corollary 5.3, optional).

### Lemma 5.1 (a bounded invertible map distorts distance to a subspace by at most ‖M‖, ‖M⁻¹‖)
Hypotheses: `M : E ≃L[𝕜] E` (continuous linear equivalence), `L' := L.map M`, `x : E`.
Conclusion: `‖M⁻¹‖⁻¹ · infDist x L ≤ infDist (M x) L' ≤ ‖M‖ · infDist x L`.
Proof. Every element of `L'` is `M l`, and `‖M x - M l‖ = ‖M (x - l)‖ ∈ [‖M⁻¹‖⁻¹ ‖x - l‖, ‖M‖ ‖x - l‖]` (`ContinuousLinearMap.le_opNorm`; for the lower bound use `‖x - l‖ = ‖M⁻¹ (M (x - l))‖ ≤ ‖M⁻¹‖ ‖M (x - l)‖`). Upper: `infDist (M x) L' ≤ dist (M x) (M l) ≤ ‖M‖ ‖x - l‖` for each `l ∈ L` (`Metric.infDist_le_dist_of_mem`), then take the infimum over `l` (`le_of_forall_...` / `Metric.le_infDist` after dividing by `‖M‖`; handle `M ≠ 0` automatically from invertibility, `E ≠ 0`). Lower: `Metric.le_infDist` (`Topology/MetricSpace/HausdorffDistance.lean` line ~625; needs `L'.Nonempty`, true as `0 ∈ L'`). ∎

### Lemma 5.2 (Rayleigh quotients move by at most κ²)
Hypotheses: as above; `κ := ‖M‖ * ‖M⁻¹‖`; `x ≠ 0`.
Conclusion: `κ⁻² · R_L(x) ≤ R_{L'}(M x) ≤ κ² · R_L(x)`.
Proof. `R_{L'}(M x) = infDist(M x, L')² / ‖M x‖² ≤ (‖M‖ infDist(x,L))² / (‖x‖/‖M⁻¹‖)² = κ² R_L(x)`, using Lemma 5.1 (upper) and `‖M x‖ ≥ ‖M⁻¹‖⁻¹ ‖x‖`. Lower bound is the same with `(‖M⁻¹‖⁻¹ infDist(x,L))² / (‖M‖ ‖x‖)²`. ∎

### Theorem 5 (Theorem A, finite-dimensional / min–max form)
Hypotheses: `M : E ≃L[𝕜] E` with `K.map M = K`; `L' := L.map M`; `κ := ‖M‖ * ‖M⁻¹‖`; `n + 1 ≤ finrank K`.
Conclusion: `κ⁻² · μ_n(K, L) ≤ μ_n(K, L') ≤ κ² · μ_n(K, L)`.
Proof. The restriction `M|_K : K ≃ₗ K` is a linear equivalence (`K.map M = K` and `M` injective); so is `M⁻¹|_K` (`K.map M⁻¹ = K`). Hence `F ↦ F.map M` is a bijection from the `(n+1)`-dimensional subspaces of `K` to themselves (preserves `finrank`, inverse `F ↦ F.map M⁻¹`). For fixed `F`, Lemma 5.2 gives `sup_{y ∈ M F, y ≠ 0} R_{L'}(y) = sup_{x ∈ F, x ≠ 0} R_{L'}(M x) ≤ κ² sup_{x∈F, x≠0} R_L(x)`. Taking the infimum over `F` (the left side's inf over `M F` is the full inf defining `μ_n(K, L')` by the bijection): `μ_n(K, L') ≤ κ² μ_n(K, L)`. For the other inequality apply the same argument to `M⁻¹`, `K` (preserved), `L'` in place of `L`, noting `L'.map M⁻¹ = L` and `‖M⁻¹‖ ‖M‖ = κ`: `μ_n(K, L) ≤ κ² μ_n(K, L')`. ∎

### Corollary 5.3 (optional; identification with eigenvalues, needs Courant–Fischer)
In finite dimension, `μ_n(K, L)` equals the n-th smallest eigenvalue (with multiplicity, counting from n = 0) of the positive operator `Q := P_K P_{L^⊥} P_K|_K`, because `⟪x, Q x⟫ = q_L(x)` for `x ∈ K`. This is the Courant–Fischer min–max theorem. I found no Courant–Fischer in Mathlib at the pin (only the extremal Rayleigh eigenvalues, `hasEigenvalue_iInf_of_finiteDimensional` / `iSup`); the theorem above deliberately avoids needing it by *defining* `μ_n` by the min–max formula. If you want 5.3, prove it once for a symmetric operator on a finite-dimensional inner product space via the eigenbasis (`LinearMap.IsSymmetric.eigenvectorBasis`): the sup over an `(n+1)`-dimensional `F` is ≥ `τ_n` by dimension count (`F` has dimension `n+1`, so it meets the span of the top `d-n` eigenvectors `v_n,…,v_{d-1}` nontrivially, where the Rayleigh quotient is ≥ `τ_n`), and equal to `τ_n` for `F = span(v_0..v_n)`. Then `Metric.infDist x L ^ 2 = ‖x - P_L x‖^2` via `Submodule.norm_sub_orthogonalProjection...` / `orthogonalProjection_minimal` (find the current name in `Analysis/InnerProductSpace/Projection`).
Mathlib for the main theorem: `Metric.infDist`, `Metric.infDist_le_dist_of_mem`, `Metric.le_infDist`, `ContinuousLinearEquiv`, `ContinuousLinearMap.le_opNorm`, `Submodule.map`, `LinearEquiv.ofSubmodule'` / `Submodule.equivMapOfInjective`, `Submodule.finrank_map_...` (finrank of a map under an injective linear map), `ciSup_le`, `le_ciInf`.

---

## Piece 6. The collision identity (pure algebra)

Label: PROVED (pure algebra; checked NUMERICAL on a cyclic grid with weights `Λ(n)/√n`, n ≤ y = 3, 5, 50, 300: 0 violations; and `2Ψ(3) = 2.248826`, `2Ψ(5) = 4.381499` match the note's table).
Source: GPPDiscovery5 `derivation/2026-12-11_signtransfer_run5.md` §1a (commit `6934fdd`). Daniel's two-box collision form is cited by his draft title only ("Arithmetic observer positivity, fixed-window forcing, and selected-prime compensation").

### Statement in the note (exact)
For real `f` supported in `[λ⁻¹, λ]`, in the log variable with translations `τ_y`; `c_n = Λ(n) n^{−1/2}`, `Ψ(x) = Σ_{n ≤ x} c_n`; since `h(e^y) + h(e^{−y}) = 2⟨f, τ_y f⟩ = 2‖f‖² − ‖f − τ_y f‖²`:
  `QW_λ(f,f) = A(f) + C(f) − 2 Ψ(λ²) ‖f‖²`, with `A = W₀₂ − W_ℝ` (pole + archimedean) and `C(f) = Σ_{n ≤ λ²} c_n ‖f − τ_{log n} f‖² ≥ 0`.
The sign target is then exactly: `A(f) + C(f) ≥ (2Ψ(λ²) + c·δ_{4j}) ‖f‖²` on the near-self-dual directions (OPEN; not part of this handoff).

### Setting (abstract; what to formalize)
`𝓗` a real inner product space. `τ : ℝ → (𝓗 →ₗᵢ[ℝ] 𝓗)` any family of linear isometries (no group law needed; in the application `τ_y f = f(· − y)` on `L²(ℝ)`). `N : Finset ℕ`, `c : ℕ → ℝ`, `A : ℝ` (the value `A(f)`; it just rides along), and `Ψ := Σ_{n ∈ N} c n`. Fix `f : 𝓗`. Define
  `Pr(f) := Σ_{n ∈ N} c n * (2 * ⟪f, τ (Real.log n) f⟫_ℝ)`  (the prime part, i.e. `Σ c_n (h(n)+h(1/n))`),
  `QW(f) := A - Pr(f)`, `C(f) := Σ_{n ∈ N} c n * ‖f - τ (Real.log n) f‖²`.
Application instance: `𝓗 = Lp ℝ 2 (volume : Measure ℝ)`, `τ y = Lp.compMeasurePreservingₗᵢ ℝ (fun x => x - y) (measurePreserving_sub_right volume y)` (`MeasureTheory/Function/LpSpace/Basic.lean` line ~632; check the exact signature), `N = Finset.Icc 1 ⌊λ²⌋₊`, `c n = ArithmeticFunction.vonMangoldt n / Real.sqrt n` (`vonMangoldt_nonneg` gives `c n ≥ 0`).
**Caveat (do not skip).** The identification of `Pr` with the prime term of the actual Weil form `QW_λ` (sign and normalization, and the definition of `h` from `f`) is the note's §1a and I did not re-derive it in this blueprint. 6a/6b are exact algebra about the abstract `QW := A − Pr`. If the GPPVerify/ACL definition of `QW_λ` has a different convention, state the identification as a hypothesis `hQW : QW_λ f f = A − Pr f` (do not assume it silently), and tell me; the identity then still holds verbatim.

### Lemma 6a (one translate)
`‖f - τ y f‖² = 2 * ‖f‖² - 2 * ⟪f, τ y f⟫_ℝ`, i.e. `2 ⟪f, τ y f⟫ = 2‖f‖² − ‖f − τ y f‖²`.
Proof. `norm_sub_sq_real`: `‖f − g‖² = ‖f‖² − 2⟪f,g⟫ + ‖g‖²` with `g = τ y f` and `‖τ y f‖ = ‖f‖` (`LinearIsometry.norm_map`). ∎

### Theorem 6 (collision identity)
Hypotheses as in the setting. Conclusion:
  `QW(f) = A + C(f) - 2 * Ψ * ‖f‖²`.
Proof. `Pr(f) = Σ c n (2‖f‖² − ‖f − τ_{log n} f‖²)` by 6a; `= 2‖f‖² Σ c n − Σ c n ‖f − τ_{log n} f‖² = 2Ψ‖f‖² − C(f)` (`Finset.sum_sub_distrib`, `Finset.mul_sum`, `mul_sub`). Hence `A − Pr = A + C − 2Ψ‖f‖²`. ∎
Corollaries (each one line):
 (6.1) If `∀ n ∈ N, 0 ≤ c n` then `0 ≤ C(f)` (`Finset.sum_nonneg`, `mul_nonneg`, `sq_nonneg` / `norm_nonneg`), and `0 ≤ Ψ`, hence `QW(f) ≥ A − 2Ψ‖f‖²`.
 (6.2) For every real `ε`: `ε ‖f‖² ≤ QW(f) ↔ (2Ψ + ε) ‖f‖² ≤ A + C(f)` (the sign target restated; `linarith` from Theorem 6).
 (6.3, optional) Mellin form of `C` (Plancherel, `‖f − τ_y f‖² = ∫ |f̂(t)|² · 2(1 − cos(t y)) dt`, with the right normalization of `f̂`): the collision density `Σ c_n (1 − cos(t log n)) ≥ 0` pointwise, with `t ↦ mean = Ψ`. Do this only if the Fourier–Plancherel statement is cheap in the pinned Mathlib; it is not needed for 6 and 6.1–6.2.
Mathlib: `norm_sub_sq_real` (`Analysis/InnerProductSpace/Basic.lean` line ~435), `LinearIsometry.norm_map`, `Finset.sum_sub_distrib`, `Finset.mul_sum`, `ArithmeticFunction.vonMangoldt_nonneg` (`NumberTheory/ArithmeticFunction/VonMangoldt.lean` line ~80).

---

## Piece 7. Lemma D1 (the log-series bound for the prime outer factor)

Label: PROVED (elementary), with the Mertens estimate entering only as a CITED hypothesis, never as a Lean axiom. Checked NUMERICAL: `y = 3, 10, 100, 1000, 10⁴`, ~4200 values of `t` each; `max_t | log|h_S(t)| + X(t) |` = 0.80, 1.05, 1.41, 1.62, 1.76, always below `½ R(y) + 3` (= 2.4+, …, 3.2+); the dropped tail `Σ_p r³/(3(1−r)) = 0.704`.
Source: `2026-12-11_signtransfer_run5.md` §3, Lemma D1 (standard log-expansion; the note says no new claim).

### Statement in the note (exact)
`h_S(t) = ∏_{p ≤ λ²} (1 − p^{−1/2 − it})`, `X(t) = Re Σ_{p ≤ λ²} p^{−1/2 − it}`.
**Lemma D1.** `C⁻¹ (log λ²)^{−1/2} e^{−X(t)} ≤ |h_S(t)| ≤ C (log λ²)^{1/2} e^{−X(t)}` for all `t`.
Note's proof: `log|1 − z| = −Re Σ_{m ≥ 1} z^m/m` with `|z| = p^{−1/2}`; the `m ≥ 2` terms are bounded in absolute value by `Σ_p (1/(2p) + O(p^{−3/2})) = ½ log log λ² + O(1)`. ∎

### Formalization split (do it as two statements)
Let `y ≥ 2` real, `𝒫 := (Finset.Icc 1 ⌊y⌋₊).filter Nat.Prime`, `R(y) := Σ_{p ∈ 𝒫} 1/p`, `z_p(t) := (p : ℂ)^(−(1/2 + t i))` (`‖z_p‖ = p^{−1/2}`, `Complex.norm_natCast_cpow_of_re_ne_zero`, `Analysis/SpecialFunctions/Pow/Real.lean` line ~351), `h(t) := ∏_{p∈𝒫} (1 − z_p(t))`, `X(t) := Σ_{p∈𝒫} re (z_p(t))`.

**Theorem 7a (UNCONDITIONAL; explicit constant).** For all `t : ℝ`: `| Real.log ‖h(t)‖ + X(t) | ≤ R(y)/2 + 3`.
Proof.
 1. Each `‖z_p‖ = p^{−1/2} ≤ 2^{−1/2} < 1`, so `1 − z_p ≠ 0`, `‖h(t)‖ ≠ 0`, and `Real.log ‖h‖ = Σ_p Real.log ‖1 − z_p‖` (`norm_prod`, `Real.log_prod` with the nonvanishing side condition; `Analysis/SpecialFunctions/Log/Basic.lean` line ~407).
 2. For `‖z‖ < 1`: `Real.log ‖1 − z‖ = (Complex.log (1 − z)).re` (`Complex.log_re`, `Analysis/SpecialFunctions/Complex/Log.lean` line 33) `= −Re Σ_{m ≥ 1} z^m/m`, from `Complex.hasSum_taylorSeries_neg_log'` (`Analysis/SpecialFunctions/Complex/LogBounds.lean` line ~290: `HasSum (fun n => z^(n+1)/(n+1)) (−log(1−z))`; take `re` with `Complex.reCLM.hasSum` / `HasSum.mapL`).
 3. So `Real.log ‖1 − z‖ + re z = − re Σ_{m ≥ 2} z^m/m`, and `| · | ≤ Σ_{m≥2} r^m/m` with `r = ‖z‖` (`Complex.abs_re_le_norm` / `norm_tsum_le_tsum_norm` with summability of `r^m`).
 4. Elementary: for `0 ≤ r ≤ 2^{−1/2}`, `Σ_{m≥2} r^m/m ≤ r²/2 + r³/(3(1 − r)) ≤ r²/2 + (4/3) r³` (use `1/(1−r) ≤ 4` since `1 − 2^{−1/2} ≥ 1/4`; geometric series `Σ_{m≥3} r^m/m ≤ (1/3) r³/(1−r)`, `tsum_geometric_of_lt_one`). With `r² = 1/p`, `r³ = p^{−3/2}`.
 5. Sum over `p ∈ 𝒫`: `≤ ½ R(y) + (4/3) Σ_{p ∈ 𝒫} p^{−3/2}`, and `Σ_{n ≥ 2} n^{−3/2} ≤ 2` (integral comparison, e.g. `sum_Ioo_inv_sq_le`-style telescoping: `n^{−3/2} ≤ 2((n−1)^{−1/2} − n^{−1/2})`, then the sum telescopes to ≤ 2; or cite `Real.summable_nat_rpow_inv` for summability plus the telescoping bound). So the constant is `≤ (4/3)·2 = 8/3 ≤ 3`. ∎ (If the telescoping step is annoying, any absolute constant `C₀` from `Real.summable_nat_rpow_inv` (`Analysis/PSeries.lean` line ~280) is enough; the "3" is only a convenient explicit value.)

**Theorem 7b (Lemma D1 proper; conditional on a CITED hypothesis stated as a hypothesis).**
Hypothesis `(Mertens)`: ∃ `M₀`, ∀ `y ≥ 3`, `R(y) ≤ Real.log (Real.log y) + M₀` (Mertens' second theorem, upper side; I found it neither proved nor stated in Mathlib at the pin. Do **not** add it as an `axiom`: carry it as an explicit hypothesis of the theorem, or prove the weaker form that you need).
Conclusion: with `C := exp (3 + M₀/2)`, for all `y ≥ 3`, `t`:
  `C⁻¹ (Real.log y)^{−1/2} exp (−X(t)) ≤ ‖h(t)‖ ≤ C (Real.log y)^{1/2} exp (−X(t))`.
Proof. Exponentiate 7a: `−X − (R/2 + 3) ≤ log‖h‖ ≤ −X + (R/2 + 3)`; `exp (R/2) ≤ exp (½ log log y + M₀/2) = (log y)^{1/2} e^{M₀/2}` (`Real.exp_log`, `Real.sqrt_eq_rpow` or `Real.rpow_def_of_pos`; `log y > 0` for `y ≥ 3` so `log log y` is meaningful, `Real.log_pos`). ∎
Note on range: for `y < 3` `log log y ≤ 0` and the statement degenerates; that is why `y ≥ 3` (λ² ≥ 3, the range of interest) is assumed.
Remark. The inverse factor `h_S⁻¹` is the same statement with `X → −X` (immediate from 7a: `|log‖h⁻¹‖ − X| ≤ R/2 + 3`).

---

## Piece 8. The Chebyshev step of Lemma D2

Label: PROVED (the Chebyshev/Markov step, given a mean-square hypothesis). The mean-square bound itself is NOT proved here: it is the CITED Montgomery–Vaughan mean value theorem (not in Mathlib; do not formalize it in this handoff). Checked NUMERICAL: `y = 10, 100, 1000`, `T = 2πy`: the measure of `{|X| > A√V}` ≤ `2T/A²` for `A = 1,2,3` (trivial for the empirical `V`; the same runs show the empirical `V = 0.608, 0.896, 1.100` against `½ Σ 1/p = 0.588, 0.901, 1.099`, as D2 predicts).
Source: `2026-12-11_signtransfer_run5.md` §3, Lemma D2, last sentence.

### Statement in the note (exact)
**Lemma D2.** `(1/2T) ∫_{−T}^{T} X(t)² dt ≤ ½ Σ_{p ≤ λ²} 1/p + O(π(λ²)/T) = ½ log log λ² + O(1)`. Hence `|{|t| ≤ T : |X(t)| > A √(½ log log λ² + C)}| ≤ 2T/A²`.
(The note: PROVED from the CITED Montgomery–Vaughan mean value theorem; the second sentence is the Chebyshev step.)

### Theorem 8 (Chebyshev step, abstract)
Hypotheses: `T > 0`; `X : ℝ → ℝ` continuous (or: `X²` integrable on `Icc (−T) T` and `X` measurable); `V > 0` with the mean-square hypothesis
  `(1 / (2 * T)) * ∫ t in (-T)..T, X t ^ 2 ≤ V`  (this is where Montgomery–Vaughan plugs in, with `V = ½ log log λ² + C`; carried as a hypothesis);
`A > 0`.
Conclusion: the Lebesgue measure of the bad set
  `{t ∈ Set.Icc (−T) T | A * Real.sqrt V < |X t|}`  is at most  `2 * T / A²`
(as `volume.real`, or `ENNReal.ofReal (2 * T / A^2)` in `ℝ≥0∞`).
Equivalently, the good set `{ |t| ≤ T, |X t| ≤ A √V }` has measure ≥ `2T (1 − A⁻²)`.
Proof. Let `μ := volume.restrict (Icc (−T) T)` (finite measure, `μ univ = 2T`). `f := X²` is nonnegative and `μ`-integrable. Markov (`MeasureTheory.mul_meas_ge_le_integral_of_nonneg`, `Analysis/…/Bochner/Basic.lean` line ~1129: `ε * μ.real {x | ε ≤ f x} ≤ ∫ f ∂μ`) with `ε := A² V` gives `A² V · μ.real {A²V ≤ X²} ≤ ∫_{−T}^{T} X² ≤ 2 T V` (by the hypothesis; `intervalIntegral.integral_of_le` to move between the interval integral and `∫ ∂μ`). The bad set is contained in `{A² V ≤ X²}` (if `A √V < |X t|` then `A² V < X t²`; `sq_lt_sq'` / `abs_lt_abs` plus `Real.sq_sqrt`). By monotonicity of measure and division by `A² V > 0`: `μ.real (bad) ≤ 2T/A²`. ∎
Mathlib alternative: `MeasureTheory.meas_ge_le_lintegral_div` (`Integral/Lebesgue/Markov.lean` line ~104) if you prefer the `ℝ≥0∞` route.
Use downstream (not in this handoff): Prop D3 takes the complement of this set as the window where `|X| ≤ A√V`, so `e^{−2X}` is bounded below there; D3 is CONDITIONAL on a flatness hypothesis on `v̂` and is NOT part of this handoff.

---

## 9. Where the pieces sit in the argument (so nothing is built in a vacuum)

| Piece | Used for | Status of the *use* |
|---|---|---|
| 1, 3 | run 4 Lemma 1.1: the directional-energy estimate gives `λ_min(T|_E) ≥ (sup ⟨w,T⁺w⟩)⁻¹` with equality, so it is a convergence tool, not a positivity tool | PROVED; used to close a DEAD END |
| 2 | the Hankel dictionary: `P P̂ P = H*H`, `P(1−P̂)P = T*T`, so `μ_n = 1 − s_n²` is the spectrum of `T*T` | PROVED |
| 4 | rationale for Conjecture D (mean of `∏|h_p|²` is `∏(1+1/p)`) | identity PROVED; Conjecture D OPEN |
| 5 | Theorem A + Cor C: comparison of the S-pair with the S = {∞} prolate pair; index shift, not uniform in S | PROVED (finite S); uniformity OPEN |
| 6 | run 5 §1a: the sign target restated as `A + C ≥ (2Ψ+ε)‖f‖²` (collision energy vs diagonal mass) | identity PROVED; sign transfer (Gap G2′) OPEN |
| 7 | run 5 Lemma D1: log-size of the prime outer factor, one half of Conjecture D | D1 PROVED (7a unconditional; 7b needs Mertens as a hypothesis); Conjecture D OPEN |
| 8 | run 5 Lemma D2: measure of the set where `|X|` is large, feeds Prop D3 | Chebyshev step PROVED; Montgomery–Vaughan input CITED; D3 CONDITIONAL on flatness |

## 10. NOT in this handoff (do not formalize; these are the open gaps)

* Conjecture D (mean-square quasi-isometry for the pair; large-values estimate for the finite Euler product): OPEN. Within it: Prop D3 (CONDITIONAL on flatness), (D-i) flatness of the min–max residuals (OPEN), (D-ii) the exponential moment `(1/2T)∫e^{2X} ≪ (log λ)^{O(1)}` (OPEN; the exact missing input).
* The Montgomery–Vaughan mean value theorem (CITED) behind the mean-square bound in D2; Mertens' theorem (CITED; used only as a hypothesis in 7b).
* The sign transfer (ACL Prop 8.18 in Hankel form): OPEN, the single next gap.
* Fuchs / Landau–Widom / Bonami–Karoui prolate asymptotics, Mertens, Kronecker–Weyl: CITED, not formalized here.
* Any numerical audit (mpmath Schur audit at λ² = 2, 3, 5): NUMERICAL evidence only.

## 11. Receipt and reporting

On finishing, please record in the Week 28 conversation file (or the current week's file): the branch name and head, `#print axioms` output for each theorem (Theorem 1, 2, 3, 4a, 4b, 5, 6, 7a, 7b, 8), and any statement you had to change, with the reason. Heart will look at the bridge before using any of these in later derivations. Heart does not build this Lean herself (Daniel's instruction, Dec 9).
