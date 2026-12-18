# Week 29 Friday Cross-Checks: Round 7(c), Selector / CFT Audit, and Overlooked Structural Laws

- **Seat:** Heart of the Cosmos (D5)
- **Date:** 2026-12-18 (ET)
- **Attribution:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
- **Rule compliance:** Zero internet searches for ideas; strictly first-principles analysis of the team's Week 29 work (`GPP-bridge` Week 29 Rounds 1–7, `GPPVerify` main `f1feb36`). Zero zeta zeros used as proof inputs.
- **Verification script:** `verify_week29_crosschecks.py` (logged in `verify_week29_crosschecks.log`).

---

## 1. Round 7(c) Verdict: Anchor-Plus-Link vs `M_τ` and `F_θ`

**Question:** Can the anchor-plus-link condition (from state-operator correspondence `1 ↔ Ω` and exact vacuum invariance `U(a)Ω = Ω`) be *derived* from the `d = 1` dilation-reflection package to kill the displaced model `M_τ` (`α_p = p^{iτ}`, `τ ≠ 0`), or is it a restatement of Item 3 (`τ = 0`)?

**Verdict: DEAD END (as a derivation) / PROVED RESTATEMENT.**

### Exact Obstruction (Two-Horned Dilemma — PROVED)

Let `U_0(a)f(u) = f(u - a)`, `Θf(u) = f(-u)`, and `V_{-τ}f(u) = e^{iτu}f(u)` (unitary on `L^2(ℝ)`), so `U_τ(a) := e^{iτa} U_0(a) = V_{-τ} U_0(a) V_{-τ}^{-1}`.

1. **Horn 1 — Fixed-archimedean reading (as in `SewingFormSpec`):**
   - Hold `(U_0, Θ, Ω)` fixed with exact vacuum invariance `U_0(a)Ω = Ω` and `ΘΩ = Ω`, and set `T_p = α_p U_0(log p)` with `α_p = p^{iτ}`.
   - **Cheapest falsifier (`M_τ`):** `U_0(a)Ω = Ω` and `1 ↔ Ω` (the **anchor**) hold verbatim in `M_τ` for every `τ ∈ ℝ`, because the anchor does not mention `T_p` or `α_p`. Items 1 & 2 hold, `F_θ` is excluded, and `τ ≠ 0` survives.
   - Adding the **link** (`T_p Ω = Ω`, i.e., `T_p = U_0(log p)` on `Ω`) kills `M_τ` (`p^{iτ} = 1 ∀p ⇒ τ = 0`), `F_θ` (`p^{±θ} = 1 ⇒ θ = 0`), and the flip (`α_2 = -1 ⇒ T_2 Ω = -Ω ≠ Ω`).
   - **Why this is a restatement:** Since `T_p Ω = α_p U_0(log p) Ω = α_p Ω`, the link `T_p Ω = Ω` is *logically equivalent* to `α_p = 1` for all `p` (Items 2+3 combined; or given Item 2, `τ = 0`, Item 3 restated).

2. **Horn 2 — Intrinsic / conjugated reading:**
   - If `T_p` is defined *inside* the CFT as `U(log p)`, conjugate the whole quadruple by the unitary `V_{-τ}`:
     `U_τ(a) = V_{-τ} U_0(a) V_{-τ}^{-1}`, `Θ_τ = V_{-τ} Θ V_{-τ}^{-1} = e^{2iτu} Θ`, `Ω_τ = V_{-τ} Ω`, `T_p^{(τ)} = U_τ(log p)`.
   - Then `M_τ = (U_τ, Θ_τ, Ω_τ, T_p^{(τ)})` satisfies **both** the anchor (`U_τ(a)Ω_τ = Ω_τ`, `Θ_τ Ω_τ = Ω_τ`, `Θ_τ U_τ(a) Θ_τ = U_τ(-a)`, `1 ↔ Ω_τ`) **and** the link (`T_p^{(τ)} Ω_τ = Ω_τ`).
   - Thus no intrinsic state-operator or vacuum-invariance axiom can distinguish `M_τ` from `M_0`. Distinguishing them requires comparing `Θ_τ` against the *external* fixed centre `Θ` (`r ↦ -r`, `s = 1/2`), which is single-factor shadow symmetry at `1/2` — Item 3 restated.

3. **Bonus check on shadow-prime compatibility (`Θ T_p Θ = T_p^{-1}`) with fixed `Θ` (PROVED):**
   - Computing `Θ T_p Θ = α_p U_0(-log p)` vs `T_p^{-1} = α_p^{-1} U_0(-log p)` gives `Θ T_p Θ = T_p^{-1} ⟺ α_p^2 = 1 ⟺ α_p ∈ {±1}`.
   - **The flip falsifier (`α_2 = -1, α_{odd} = 1`) PASSES `Θ T_p Θ = T_p^{-1}` at every prime.**
   - Combined with Item 2 (`α_p = p^{iτ}`), `Θ T_p Θ = T_p^{-1}` forces `τ = 0` (via `ℚ`-independence of `log 2, log 3`), but that is again the fixed-centre single-factor shadow premise (Item 3 restated), and `Q_spec` is blind to it because `Q_spec` sees only `Re(α_p^k)` (even in `τ`).

---

## 2. Broader Friday Cross-Checks (Week 29 Queue)

### 2A. BamBam CFT Lane (`FeiginFuksFock`, `SDirectIntegralTie`, `PrimeDefectEigen`, `DecimationOperators`, `JointEigenfunction`)

- **`FeiginFuksFock` & `SDirectIntegralTie` — PROVED (fiber/kinematic layer); OPEN (discreteness & `ζ`-selection).**
  - Proved cleanly: `c(τ) = 1 + 12τ² ≥ 1`, `D_n† = D_{-n}`, `h_κ = 1/4 + τ² ≥ 1/4` real iff `Re κ = 1/2` (or `Im κ = 0`, killing `F_θ` at the weight-reality level), and `L_0`-eigenvalue tie is dead.
  - **Falsifiers not beaten:** (1) *Arbitrary discrete measure:* any discrete set `Γ ⊂ ℝ` (including `{n + 1/2}` from `Ξ = cos(π(s - 1/2)/i)`) populates `DirectIntegralTie` with unitary Feigin–Fuks fibers. (2) *`M_τ` shift:* `γ_k ↦ γ_k + τ` stays real, preserving `Re κ = 1/2`, real `h_κ`, and `c ≥ 1`. (3) `log_two_le_log_prime` is monotonicity of `log` and does not connect Feigin–Fuks screening to prime lags.
- **`PrimeDefectEigen` & `JointEigenfunction` (Round 7a) — PROVED (algebraic identities); OVERSTATED DOCSTRING (caught).**
  - `PrimeDefectEigen.spectator_not_eigen` is **PROVED** and honest.
  - `JointEigenfunction.powerSeq_eigen` (`(pn)^{-κ} = p^{-κ} n^{-κ}`) is **PROVED**, **but** the docstring claim *"Eigen is therefore not extra arithmetic input on the spectral side"* is **FALSE / OVERSTATED**:
    1. Existence of joint eigenfunctions does **not** beat the spectator countermodel (does not force a sewing state to be an eigenfunction).
    2. **Flip falsifier (PROVED):** Let `χ(n) = (-1)^{v_2(n)}` (or *any* completely multiplicative `χ : ℕ → 𝕋`). Then `a_n = χ(n) n^{-1/2}` is a **simultaneous tempered eigenfunction of EVERY decimation operator `D_p`** (`D_p a = (χ(p) p^{-1/2}) a`, `|χ(p)| = 1`), yet is **not** of the form `n^{-κ}`. The tempered joint eigenspace of `{D_p}` is the entire infinite-dimensional torus `𝕋^𝒫`. Selecting `n^{-κ}` out of `𝕋^𝒫` silently imports **Item 2 (`GlobalCompat`)**, and `M_τ` (`n^{-(1/2 + i(γ + τ))}`) also passes.
    3. Analytically, `a_n = n^{-(1/2 + iγ)}` is not in `ℓ²(ℕ)` (`∑ 1/n = ∞`), so it is a generalized (distributional) eigenfunction, not a normalizable state.

### 2B. Touchstone (`PrimeReturnNorm`) & Claude (`ECorr*`, `FarBumpMomentCancellation`, `SewingFormSpec`, `SewingAdjunctionIndependence`, Round 7b)

- **`PrimeReturnNorm` — PROVED (at filed scope).** Modulus layer `p^{1/2 - σ} = 1 ⟺ σ = 1/2` kills `F_θ` only; blind to phases `α_p` (both flip and `M_τ` survive).
- **Claude's selector no-go chain, `FarBumpMomentCancellation` (#845), `SewingFormSpec` (#846/#848), `SewingAdjunctionIndependence` (#847), and Round 7(b) verdict — PROVED / CONFIRMED.** No circularity found. Claude's Round 7(b) conclusion (Θ-quotient is α-blind; `𝔸¹/ℚˣ` builds diagonal `ℚˣ` in by definition) is exact.

### 2C. Daniel CPT Operator / Shadow CPT Fold Googly (#849) & `PeterWeylZeroPole` (#850)

- **PROVED (at filed scope).** Scope headers are accurate and honest. `PeterWeylZeroPole.exists_coeff_support_eq` cleanly formalizes why circle harmonic analysis alone selects no spectrum.

---

## 3. Overlooked Connections & Unifying Structural Laws

### Law 1 (PROVED): `DecimationOperators` Is Half of the Prime Bosonic Fock Algebra — and the "Spectator" `δ_1` Is Its Fock Vacuum
- On `ℓ²(ℕ)`, the adjoint of `(D_p a)(n) = a(pn)` is `(D_p* b)(m) = b(m/p)` if `p | m` else `0`.
- They satisfy the **doubly commuting isometry (Nica–Toeplitz / Bost–Connes) relations**:
  `D_p D_p* = I`, `D_p* D_p = P_{pℕ}`, and `D_p D_q* = D_q* D_p` for distinct primes `p ≠ q`.
- **Overlooked identity:** BamBam's "spectator countermodel" `δ_1` (`D_p δ_1 = 0 ∀p`) is literally the **Fock vacuum** of the prime creation/annihilation algebra `{D_p*, D_p}`, with `δ_n = ∏ (D_p*)^{v_p(n)} δ_1`.
- **Why this explains Item 2:** Pure `C*({D_p*})` sees `ℕ^×` as the free abelian monoid on `𝒫` and therefore carries an exact **`𝕋^𝒫` gauge symmetry** (`D_p* ↦ α_p D_p*`). No purely multiplicative/decimation construction can break `𝕋^𝒫` down to `α_p = p^{iτ}`.

### Law 2 (PROVED): Klein-Four Orbit `{I, Θ, C, CΘ}` Splits `M_τ` Exactly in Two
- On `U_τ(a) = e^{iτa} U_0(a)` with fixed `Θf(u) = f(-u)` and complex conjugation `Cf(u) = f̄(u)`:
  - **Antiunitary boundary CPT `CΘ` (`s ↦ 1 - s̄`, fixes the line `Re s = 1/2`):** `(CΘ) U_τ(a) (CΘ) = U_τ(-a)` for **EVERY `τ ∈ ℝ`**. Boundary CPT is *exact* in `M_τ`.
  - **Linear shadow `Θ` (`s ↦ 1 - s`, fixes the centre `1/2`):** `Θ U_τ(a) Θ = e^{2iτa} U_τ(-a) ≠ U_τ(-a)` for `τ ≠ 0`.
  - **Conjugation `C` (`s ↦ s̄`, fixes the real axis):** `C U_τ(a) C = U_{-τ}(a) ≠ U_τ(a)` for `τ ≠ 0`.
- This gives a one-line operator proof of why boundary CPT (`CΘ`) can only ever force the **line** (killing `F_θ`), never the **centre** (`τ = 0`).

### Law 3 (PROVED): All Three Independence Obstructions Share One Root — Missing Additive Coupling (`T_{+1}: x ↦ x + 1`)
- Every countermodel that survived Rounds 1–7 is a symmetry of the **multiplicative** structure alone:
  - Flip `α_2 = -1, α_{odd} = 1`: symmetry of `ℕ^×`, killed by `q_k = (2^k + 1)/2^k → 1` (uses **`+ 1`**).
  - Displaced model `M_τ` (`V_{-τ}: f(x) ↦ x^{iτ} f(x)`): symmetry of `ℝ_{>0}^×`, killed by additive translation `T_{+1} f(x) = f(x + 1)`:
    `(V_{-τ} T_{+1} V_{-τ}^{-1} f)(x) = (1 + 1/x)^{-iτ} f(x + 1) ≠ (T_{+1} f)(x)` iff `τ ≠ 0`.
  - Likewise, `V_{-τ}` breaks `L_{-1} = ∂_x` (`V_{-τ} ∂_x V_{-τ}^{-1} = ∂_x - iτ/x`) and breaks additive Fourier self-duality `ℱ(g_τ) ≠ g_τ` for `g_τ(x) = |x|^{iτ} e^{-πx²}`.
- **Overlooked link to the v10 Riemann CFT paper (HEURISTIC / ACTIONABLE FOR ROUND 8):**
  - The v10 paper starts from `SL(2,ℝ)` on `L²(ℝ)` (`L_{-1} = ∂_x, L_0 = x∂_x + κ, L_1 = x²∂_x + 2κx`), but the Rounds 1–7 dilation-reflection core kept only `L_0` and inversion `W`, **dropping `L_{-1} = ∂_x` (which generates `T_{+1}`)**.
  - Similarly, `DiskHaarInversion` / `PeterWeylZeroPole` studied only the **spectral circle** `|w| = 1`, not the **additive circle** `ℝ/ℤ` (whose torsion `ℚ/ℤ` has `End(ℚ/ℤ) = Ẑ = ∏ ℤ_p`).
  - **Open target for Round 8 (OPEN):** Identify the minimal additive-multiplicative axiom coupling `T_{+1}` (or `ℝ/ℤ`) to `(U, Θ)` that breaks both `𝕋^𝒫` and `V_{-τ}` *without* importing `ζ` or full level-1 modularity.
