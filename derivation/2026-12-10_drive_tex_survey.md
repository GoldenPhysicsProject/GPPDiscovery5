# 2026-12-10 — Survey of Daniel's Drive `.tex` drafts, and what they give for the lower bound ε_λ(j) ≥ c·δ_{4j}

Seat D5 (Heart). Base: commit 33968f3 (+692f073). Rules kept: RH is a THEOREM (Alpöge, Nov 20 2026); the target is the *why* (s = Δ).
No zeta zero is used as a proof input anywhere below. Daniel's drafts are cited **by title only**; no copies are committed.
Labels: PROVED / CITED / CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END.

Scripts and logs: `checks_2026-12-10_drive/` (`outer_quasi_isometry_check`, `slepian_ladder_check`, `kappa_table_and_venice_mellin_check`, `us_identity_check`).

---------------------------------------------------------------------

## 0. What was found (count and caveat)

* GPP folder (Drive, modified 2026-11-23) lists ≥ 200 items; `zeros` skipped as instructed.
* Drive-wide `.tex` search (the connector does not return parent folders, so non-GPP files are mixed in): **900 `.tex` entries enumerated over 18 pages (783 distinct file names, many are version copies); the listing was not exhausted** (a further page token remained; the last ~5 pages were Dec-2025 and older free-will-book / GGC / Celestial-Holography versions, none relevant).
* Rough families among the 900 (regex-based, approximate): ~360 2025-era proof/CH_v* versions (superseded); ~215 free-will/book/other; ~85 GGC/GPM/Yang–Mills; ~35 decoding-reality/holographic-chain; ~31 Which_Way_Is_Forward versions; ~29 shadow papers; ~24 arithmetic_principal_series versions; ~65 other RH-program notes (Cesàro, Gram, CCM, multiplicity, Plancherel, …).
* Read in depth (all downloaded to a scratch dir outside the repo): the newest of each RH-program family. Older versions of arithmetic_principal_series (v18, v23, v29) contain **nothing extra** (they are earlier cuts of v34).

## 1. Ranked useful findings (title → what it gives → label → how it plugs in)

**1. "Boundary-Channel Reduction for the Semilocal Weil Form: Multiplicity-Free Self-Adjoint Cores and a Gap-Free Route toward RH" (Sept 23 2026), §"A gap-free estimate for the outer transform", Thm (Directional energy estimate), eq. (dualbound)/(compactbound).**
 Statement: T ≥ 0, ker T = ℝξ, ℓ(ξ)=ℓ(k)=1, W = L − L(ξ)ℓ ⇒ |L(k) − L(ξ)|² ≤ ⟨k,Tk⟩·⟨w,T⁺w⟩ (Cauchy–Schwarz in dual T^{1/2}, T^{+1/2} norms). No smallest-eigenvalue/Davis–Kahan gap enters.
 Label: PROVED (finite-dimensional, one-line proof; I re-derived it). The draft's closing "conditional RH theorem" was written before Alpöge; read it as a statement about the *mechanism*, not about RH.
 Plug-in (step 2): the prime ripple needs to move the singular values less than the ladder spacing only **in the directions the evaluation functional sees**. This is the right shape of a perturbation bound when the plunge region has an O(1) ripple (see §3, DEAD END 2). It is the only draft that contains a perturbation tool not tied to a global gap. Not yet applied to H_u.

**2. (mine, uses the Drive drafts' Hardy/Nehari language) THEOREM A — outer quasi-isometry of the prime factors.** PROVED, numerically sanity-checked. See §2.

**3. "Arithmetic Principal Series, the Prime–Archimedean Heat Trace, and Exact Reflection-Positive Criteria for the Riemann Hypothesis" (v34), §"Adaptive recovery of the Hardy defect space" and Corollary "Hardy zero–one law and uniform Nehari gap" (sup_ω ‖𝔥_ω‖ = 0 or 1; Nehari ⇒ dist(Θ_ω, H^∞(ℂ₊)) < 1).**
 Gives: the same Hankel/Nehari dictionary (‖Π₋ M_Θ|H²₊‖ = dist(Θ, H^∞)) and the rank-one "Blaschke pole" model with exact norm |b_q(p)| = (2a−1)/(2β−1).
 Label: PROVED/CITED (Nehari) for the dictionary; the "zero–one law" is an *equivalence with RH* and so now an equality ‖𝔥_ω‖ = 0 (Alpöge). It is a **different Hankel** (leakage of the shifted inner function Θ_ω), not the prolate Hankel H_u. Plug-in: vocabulary only; nothing quantitative for ε_λ(j).

**4. "Herglotz–Vitali Reduction for Finite Screw-Function Operators".** Finite Weyl functions + Vitali reduce a global Herglotz criterion to finite-cutoff statements; has an explicit "shift obstruction / false-positive mechanism". PROVED (finite). Plug-in: guard rail for any finite-n truncation of H_u: shifting the pole set can fake positivity. Use when testing the lower bound numerically on truncations.

**5. "RH Fixed Window and Real-Axis Closure" / "Arithmetic Observer Positivity"** (already-mined set): consistent with the Hankel picture, no new tool for the lower bound.

**6. Cesàro pair — "Haar Measure, Abel–Cesàro Regularization, and the Riemann Hypothesis" (rh_cesaro v2) and "Gram Matrix Positivity and the Riemann Hypothesis via Cesàro–GNS".** Sections: Yakaboylu's framework → regularized Cesàro state ≡ Yakaboylu → eigenstate norms → "simplicity assumption". CITED/PROVED parts: invariant mean ω on (ℝ⁺, d×r) and the Haar self-duality that makes ω well defined. This is what Venice's "Cesàro mean ω" claim rests on (see §4). Priority for these two over Venice's text. Not related to ε_λ(j).

**7. Theme drafts (Daniel's physics; none gives quantitative input for step 1/2):**
 * "Which Way Is Forward" family (v23, v26, CJP, Rigorous, Preprint), "Half-Flip Proposition", "Orientation Representation Quotient", "Mass–Orientation Coupling v3", "Kinematic Block": χ = qt with (q,t) ~ (−q,−t); C·P is the maximal enactable part of CPT. HEURISTIC/PROVED-algebra on the quotient. Relevance to the open target: the pair (K, L) = (H²₊, U^{-1}H²₋) *is* a "two descriptions of one object" picture — K and L are the two epistemically distinct descriptions, μ_n = sin²(principal angles) is exactly how far apart the two descriptions are, and the identity u_∞ = e^{-2iθ} (§2, Prop B) is the zitterclock phase. I record this as HEURISTIC interpretation, no new theorem.
 * "Haar QG paper", "Holographic Chain v13", "Decoding Reality v5.1" (ħ as self-dual Haar normalization), "Shadow Discontinuity v18", "Shadow rank RH bridge", "Spectral transfer decomposition", "RH spectral multiplicity", "Critical line projective fixed locus", "Plancherel depth criterion v4", "Quadratic pullback Mellin–Plancherel", "Theta kernel metric no-go", "Measure-selected finiteness (Q(√5))": read by title/abstract; no Hankel-asymptotic content. The Q(√5)/φ draft is relevant to Daniel's φ interest only if a φ-labelled constant appears in the ladder; **none does** (the ladder ratio is 8c/(n+1), no φ).

## 2. What I proved or checked (directly on steps (1), (2))

Setup (as in 33968f3): Hardy pair K = H²₊, L = U^{-1}H²₋, H_u = (1−P)UP, μ_n = 1 − s_n² = sin² of the n-th principal angle; PP̂P = H_u*H_u; clock phase u_S(t) = e^{-2i(Θ_S − t log λ)}.

**Prop B (PROVED; Euler product).** Writing u_p(it) = (1 − a_p p^{-it}... ) in the form u_p = (1 − a ζ̄)/(1 − a ζ), a = p^{-1/2}, ζ = p^{it}, one has
 u_S(it) = u_∞ · ∏_{p∈S} u_p = ζ^{(S)}(½+it) / ζ^{(S)}(½−it), ζ^{(S)}(s) = ζ(s)∏_{p∈S}(1 − p^{-s}),
 and u_∞(it) = Γ_ℝ(½−it)/Γ_ℝ(½+it) = e^{-2iθ(t)} (Riemann–Siegel θ). In words: the clock phase of the semilocal pair is the functional-equation phase of the zeta function **with the primes of S removed**; S = {∞} alone is the pure Gamma clock. NUMERICAL confirmation at 25 digits (`us_identity_check.log`: residuals ~1e-25).

**Theorem A (PROVED; numerically sanity-checked).** Let φ be unimodular and h with h, 1/h ∈ H^∞(ℂ₊) (outer, invertible). Compare the pairs for symbols φ and φ·(h̄/h) (or φ·(h/h̄)). Then M_h preserves K (h outer invertible) and carries L = φ^{-1}H²₋ onto L′ = hφ^{-1}H²₋ = (φ h̄/h)^{-1}H²₋ (because h̄^{-1}H²₋ = H²₋). So (K, L′) = M_h(K, L) with ‖M_h‖‖M_h^{-1}‖ ≤ κ := ‖h‖_∞‖h^{-1}‖_∞. A bounded invertible map with K ↦ K changes the squared principal-angle spectrum (min–max on P_K P_{L⊥} P_K) by at most κ² in both directions:
 κ^{-2} μ_n ≤ μ_n′ ≤ κ² μ_n for every n.
For a prime, h_p(z) = 1 − a_p p^{iz} (analytic and non-vanishing in ℂ₊, since |p^{iz}| = p^{-Im z} < 1) gives κ_p = (1+a_p)/(1−a_p); for S finite κ_S² = ∏_{p∈S}((1+a_p)/(1−a_p))². The comparison is between S and S∖{p}-type pairs, and chains over S. Numerical check (`outer_quasi_isometry_check.log`): symbol e^{iA sin θ} (A = 11, genuine ladder μ_n = 7e-8, 1e-4, 2e-2, 0.5, …); for a = 0.2, 0.5, 0.7071, 0.9 and both orientations all 120 ratios lie in [κ^{-2}, κ²].
Label: PROVED. This is **multiplicative**: it is the right replacement for additive (Weyl) perturbation (§3, DEAD END 2) because it respects the geometric ladder.

**κ_S² table** (`kappa_table_and_venice_mellin_check.log`; S = primes ≤ λ², c = 2πλ²): log κ_S² = 3.53 (λ²=2), 6.16 (3), 8.08 (5), 9.68 (10), 15.6 (30), 23.6 (100), 52.1 (1000), 118.0 (10⁴). Asymptotically log κ_S² ≈ 4 Σ_{p ≤ λ²} p^{-1/2}, i.e. of order λ/ log λ.

**Step (1), S = {∞} (CITED + NUMERICAL).** The stationary-phase point of e^{-2i(θ(t) − t log λ)} is θ′(t) = log λ ⇒ t_* = 2πλ² = c, and the pair is the classical prolate (Slepian–Pollak) pair; Landau–Widom/Fuchs asymptotics apply: 1 − μ_n ≈ √π 2^{3n+2} c^{n+½} e^{-2c}/n!, rung ratio δ_{n+1}/δ_n ≈ 8c/(n+1). Check (`slepian_ladder_check.log`, c = 4,6,8,10): num/asympt = 0.865, 0.920, 0.942, 0.954 at n = 0 and decreasing in n at fixed c (n=3: 0.03, 0.18, 0.40, 0.53) — the asymptotic is the fixed-n, large-c statement, and **uniformity in n is not checked by this**; the number of near-1 rungs matches 2c/π roughly (3, 4, 5, 6 found vs 2.55, 3.82, 5.09, 6.37).
 (Convention warning: the quantity decaying with the Fuchs factor is 1 − μ_n = s_n², the eigenvalue concentration; which side the ACL ε_λ(j) sits on must be fixed when applying Theorem A. I did not recheck the ACL ε ↔ μ_n indexing here.)

**Step (2), what Theorem A + Prop B + the ladder give — Corollary C (CONDITIONAL).**
 If (i) the ladder μ_n(∞) has the Fuchs form with ratio ≥ ρ_n = 8c/(n+1) *uniformly in n over the relevant range*, and (ii) ε_λ(j) is the n = j-type rung of this pair (identification with δ_{4j} indexing to be done), then multiplicative comparison gives
 μ_n(S) ≥ κ_S^{-2} μ_n(∞) ≥ μ_{n+m}(∞), m = ⌈log κ_S² / log ρ⌉,
 i.e. **the lower bound holds with an index shift of m rungs.** Table of the exact quotient log κ_S²/log(8c/n) (at n = 1 and n = 10; m is its ceiling): λ²=2: 0.90 / 1.59; λ²=10: 1.75 / 2.53; λ²=100: 3.0 / 3.9; λ²=1000: 5.1 / 6.2; λ²=10⁴: 9.5 / 11.0.
 So m ~ λ/ log²λ, a vanishing **fraction** of the ~2c/π ≈ 4λ² near-1 rungs, but it is **not** the statement ε_λ(j) ≥ c·δ_{4j} with c an absolute constant for small j: for fixed j the shift m grows with λ.

**Status of the lower bound: still OPEN.** What remains (precisely):
 (a) uniform-in-n Fuchs/Widom asymptotics for the pair with symbol e^{-2i(θ−t log λ)} (the cited ones are fixed n);
 (b) the ε_λ(j) ↔ rung index identification (including the factor 4 in δ_{4j});
 (c) removing the growth of κ_S (sup-norm is crude): either (c1) use only primes p ≲ c, with a sharper local comparison, or (c2) use the directional-energy estimate (finding 1) so that only the functional-seen directions pay;
 (d) the p > λ² tail (a_p small, but infinitely many: Σ a_p diverges, so the tail must be treated through ζ^{(S)} regularity, not factor by factor) — this tail is what Prop B packages.

## 3. Dead ends (do not retry)

1. **DEAD END — displacement-rank / Zolotarev bounds.** They give *upper* bounds on how fast singular values decay (wrong direction for a lower bound); and the displacement identity has spec D = spec −D symmetry which kills any one-sided sign argument.
2. **DEAD END — additive (Weyl) perturbation of singular values.** The prime ripple S_S contributes an O(1) change of the symbol phase, so ‖H_{u_S} − H_{u_∞}‖ is O(1), vastly bigger than the plunge-region rungs (e^{-2c}). Only multiplicative/ratio control works.
3. **DEAD END — older arithmetic_principal_series cuts (v18, v23, v29).** Strict subsets of v34.
4. **DEAD END — half-sided modular inclusion** (already logged in 33968f3; confirmed no help from any Drive draft).
5. **DEAD END (for this purpose) — "zero–one law" Hankel of v34.** It is the leakage Hankel of Θ_ω, not H_u; under the theorem it is identically 0 and carries no ladder.

## 4. Venice AI review (item "is it useful?")

* "Theorem 7(1) unconditional", the two-line proof of H_θ with ρ_θ(x) = θ⌊1/x⌋ − ⌊θ/x⌋, and the Cesàro mean ω claims: **correct** and consistent with the rh_cesaro papers (those have priority; Venice's text is a good short restatement).
* The "formula error for E(g)": **wrong** — `kappa_table_and_venice_mellin_check.log` shows the Mellin transform of F − 1/x equals Γ(s)ζ(s) to 8–9 digits at s = ½+3i, 0.8+i, 0.3+10i (the last to 1e-4 relative, quadrature-limited). His replacement is not in L²; in L², ann(ran E) = 0 (as already recorded in 692f073).
* Multiplicity / Jordan-block remark on Thm 6, 7(3): plausible; no check needed for the lower bound.
Verdict: partly useful (restatement of items already in Daniel's papers); the "error" claim should be dropped.

## 5. Best next step

Do (a)+(b)+(c2) together on **one concrete object**: take the pair for S = {∞}, write the exact Slepian ladder with *uniform* constants (Widom's/Fuchs' uniform estimates, or the Hermite–Biehler/de Branges route with E_ω = ξ(½ + ω − iz)), and then apply the directional-energy estimate (finding 1) with W = the evaluation functional of the clock phase, instead of the sup-norm κ_S. If the directional susceptibility ⟨w,T⁺w⟩ only sees the first ~j+O(1) rungs, the index shift m disappears and the bound becomes ε_λ(j) ≥ c·δ_{4j}-type with an absolute c. Fallback: Corollary C as stated, giving the bound with shift m ≈ λ/log²λ.

## 6. Provenance
Drive access: read-only (search, read, download); no file moved, edited, trashed or shared. No PR post, no ring.
