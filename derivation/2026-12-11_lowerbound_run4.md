# Run 4 — the lower bound ε_λ(j) ≥ c·δ_{4j}: what is proved, what is reduced, what is open (2026-12-11)

Seat D5 (Heart). Daniel's go (Dec 11): "close it up" — find our own path, so the *why* does not rest only on Alpöge's import.
Base: 33968f3 (Hankel form of the pair) and 29b8790 (Drive survey: Theorem A, Prop B, Cor C).
RH is a THEOREM (Alpöge). Our target is an independent route. No zeta zero is a proof input anywhere below.
Labels: PROVED / CITED / CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END. Daniel's drafts are cited by title only.
Team check before starting: GPP-bridge PR #11 and the week-028 file (latest entries: Flint/Turbo on GPPVerify #808, merged
50cd7cb9). Nobody else is working on the prolate lower bound, so there is no duplication.
Checks: `checks_2026-12-11_lowerbound/`.

## 0. Conventions and logical status (PROVED)

* Pair at scale λ, with c = 2πλ²: s_n = n-th singular value of the Hankel operator H_u with symbol e^{−2i(Θ_S − t log λ)}
  (33968f3). Then s_n = cos θ_n = |χ_n(λ)|, and **δ_n(λ) = 1 − s_n**. The survey's μ_n = 1 − s_n² = sin²θ_n, so δ_n = 1 − √(1−μ_n) ∈ [μ_n/2, μ_n].
* ε_λ(j) = j-th smallest eigenvalue of QW_λ in the even (ι-invariant) sector. It is compared with δ_{4j} (the n ≡ 0 mod 4 prolate rungs;
  δ_0 is absorbed by the pole / zero-integral constraint). This is the ACL Hyp 3.4 indexing, confirmed by the audit in §5.
* **Strength of the target.** The bound with j = 1, for every λ, gives QW_λ ≥ 0 for every λ, i.e. Weil positivity, i.e. RH.
  So a proof of it would be an independent proof of the theorem. What follows is a reduction, not a closure.

## 1. Plan item 1: Daniel's directional-energy estimate applied to the pair — DEAD END for removing the index shift (PROVED)

Daniel's draft "Boundary-Channel Reduction for the Semilocal Weil Form: Multiplicity-Free Self-Adjoint Cores and a Gap-Free
Route toward RH", Thm (Directional energy estimate):
|L(k) − L(ξ)|² ≤ ⟨k,Tk⟩·⟨w,T⁺w⟩. PROVED (re-derived: Cauchy–Schwarz in the dual T^{1/2}/T^{+1/2} norms).

**Lemma 1.1 (PROVED).** The estimate needs T ≥ 0 as an input. For T = QW_λ that input is exactly the conclusion, so it cannot
serve the lower bound. For T = the pair operator 2 − P − P̂ (≥ 0, known) it is valid, but the eigenvalue bound it yields is
λ_min(T|_{E}) ≥ (sup_{w∈E, ‖w‖=1} ⟨w,T⁺w⟩)^{−1}, and ⟨w,T⁺w⟩ = Σ_k |⟨w,v_k⟩|²/τ_k. That is the inverse eigenvalues themselves.
The estimate is a *convergence* tool (it controls how far the ground state is from the target in directions the functional sees).
It is not a *positivity* tool. ∎

**Lemma 1.2 (PROVED).** For S = {∞}, Corollary C has no index shift: κ_∞ = 1, so m = 0. The shift comes **only** from the
primes. The archimedean-only window is λ² < 2 (no prime ≤ λ²). There, Weil positivity is known (Connes–Consani, "Weil positivity
and trace formula, the archimedean place", Selecta 2021 — CITED), so the lower bound is not needed there.

## 2. Plan item 2: Widom/Landau asymptotics for the archimedean symbol e^{−2iθ} (PROVED reduction + CITED asymptotics)

**Prop 2.1 (PROVED, from ACL §8.1, (53)).** For S = {∞}, the Hankel operator of e^{−2i(θ(t) − t log λ)} on the Mellin line is unitarily
the classical even time/band pair on L²(ℝ)^{ev}, with time window [−λ, λ], band [−λ, λ] and prolate parameter c = 2πλ². So its
singular values are |χ_n(c)|. This is exactly Slepian–Pollak; no new Hankel asymptotics are needed.

* Fixed-n asymptotics: Fuchs 1964, δ_n ≈ √π 2^{3n+2} c^{n+½} e^{−2c}/(2·n!), with rung ratio ≈ 8c/(n+1). CITED.
* Plunge count: Landau–Widom 1980, 2c/π + O(log c) rungs near 1, i.e. c/π = 2λ² per even sector and λ² per Fourier-sign sector. CITED.
  The run-3 stationary-phase count (γ log λ − θ(γ))/π = λ² + 1/8 is the same leading term from θ alone: HEURISTIC, now matched to a theorem.
* Uniform-in-n, non-asymptotic bounds: Bonami–Karoui and Bonami–Jaming–Karoui (sinc-kernel spectrum, 2014–2021) and Osipov–Rokhlin–Xiao
  (2013) give explicit two-sided bounds. CITED. **The exact form of these bounds was not re-verified this run**; check it before any
  formal use.
* NUMERICAL (mpmath, ACL App. A, `schur_audit_mp.py`): at λ² = 2, δ_0 = 1.47e−10, δ_2 = 6.05e−7, δ_4 = 2.95e−4, δ_6 = 3.2e−2,
  δ_8 = 0.45. The plunge is at n ≈ 8 = 4λ², as predicted.

## 3. Plan item 3: the prime ripple, finite S

* Theorem A (survey, PROVED): κ_S^{−2} μ_n(∞) ≤ μ_n(S) ≤ κ_S² μ_n(∞), with κ_p = (1+p^{−1/2})/(1−p^{−1/2}).
  This is uniform in n, but **not uniform in S**: log κ_S² ≈ 4 Σ_{p≤λ²} p^{−1/2} → ∞.
* **DEAD END 3.1 (PROVED): telescoping in λ.** Adding primes window by window multiplies the same factors κ_p, so the total loss is
  still κ_{S(λ)}². The only explicit anchor at every scale is the S = {∞} prolate pair, so every comparison pays the full κ_S.
* **DEAD END 3.2 (PROVED): directional energy** (Lemma 1.1).
* **DEAD END 3.3 (PROVED in Survey §3): additive Weyl perturbation** (already logged; restated so it is not retried).
* **Structural remark (HEURISTIC).** Prop B says u_S = ζ^{(S)}(½+it)/ζ^{(S)}(½−it). As S grows toward all primes, the symbol formally
  tends to 1 (the Euler product of ζ^{(S)} tends to 1; this does not converge on the line), and the pair tends to P̂ = 1 − P (adelic
  Fourier = inversion). So the primes do not perturb the archimedean clock slightly; they progressively **cancel** it. A perturbation
  series around S = {∞} therefore cannot be uniform in S. If a uniform base exists, it is at the global end.
* **Conjecture D (OPEN; the shape that would remove the shift).** Mean-square quasi-isometry: for v in the near-self-dual block of the
  scale-λ pair and for the residual vectors in the min–max,
  C^{−1}(log λ)^{−A} ≤ ‖h_S v‖²/‖v‖² ≤ C(log λ)^{A}.
  Rationale (PROVED pieces + HEURISTIC). Over one period, (1/2π)∫|1 − a e^{iφ}|² dφ = 1 + a² exactly, so the mean of ∏_{p∈S}|h_p|² is
  ∏(1 + 1/p) ≍ log λ² (Mertens), not κ_S² = e^{O(λ/log λ)}. The Mellin transforms of near-self-dual vectors are spread over |t| ≲ c,
  which is much longer than every period 2π/log p. If D holds, then m = 0 for large λ, and the loss is polylog, matching ACL's
  (log λ)³ upper bound. Obstacle, named exactly: min–max needs D on the residual vectors as well, and these can concentrate where the
  finite Euler product ∏(1 − p^{−½−it})^{−1} is large. That is a **large-values estimate for the finite Euler product of length λ² on the
  Mellin band |t| ≲ 2πλ²**.

**Uniformity verdict.** What is PROVED (Theorem A + Cor C) is archimedean plus finite S, with constants depending on S, and it is
not uniform in S. The archimedean-only part covers only λ² < 2.

## 4. Plan item 4: ACL's "order λ" for the pole direction — RESOLVED (NUMERICAL + HEURISTIC); run-3 remark withdrawn

`pole_order_lambda_check.log`: QW(ρ_ev)/λ = 0.134, 0.160, 0.104, 0.142, 0.118, 0.080, 0.119, 0.094 at λ² = 10, 30, 50, 100, 250, 500, 1000, 2000.
For ρ_odd: 0.050, 0.048, 0.078, 0.054, 0.071, 0.102, 0.068, 0.091.
The values oscillate around a constant. Averaging both sectors over the 8 scales gives 0.094.
* Leading asymptotic (PROVED, elementary): Mρ_ev(it) = 2λ^{1/2} Re(e^{itL}/(½+it)) + O(λ^{−1/2}), with L = log λ.
* Phase average: |Mρ(it)|² ≈ 2λ/(¼+t²). Summed through the explicit formula with Σ_ρ 1/(ρ(1−ρ)) = 2 + γ_E − log 4π
  (Hadamard; a closed form, no zeros computed — CITED), this predicts
  **QW(ρ,ρ) ≈ 2(2+γ_E−log 4π)·λ = 0.0924·λ, Rayleigh quotient → 2 + γ_E − log 4π = 0.0462.**
  HEURISTIC: the phase average uses the zero sum as an explanation only, not as a proof input.
* So ACL are right: the net value is of order λ. The constant is small (≈ 0.09), which is why run 3 saw Rayleigh quotients of
  0.03–0.05. That was not a discrepancy, and the run-3 remark is withdrawn.

## 5. Plan item 5: high-precision Schur audit at λ² = 2, 3, 5 (NUMERICAL; tests the shape of ACL Hyp 3.4)

`schur_audit_mp.py`: exact Fourier-basis Weil matrix (closed-form W₀₂ and W_p; W_ℝ by regularized one-dimensional mpmath integrals),
prolate δ_n by ACL App. A in mpmath. Validation: the pole entry Q(ρ_ev,ρ_ev) = 0.52307 at λ² = 2 reproduces the run-3 independent code
(0.5231). Results are in `schur_audit_N30.log` (N = 30, 50 digits) and `schur_audit_N44.log` (N = 44, 60 digits); see §5a.

## 6. What the bound would give toward "zeros are states of Δ"

CONDITIONAL chain:
(i) ε_λ(j) ≥ c·δ_{4j} for all λ, uniformly in S = S(λ);
(ii) ⇒ QW_λ ≥ 0 for all λ (Weil positivity);
(iii) together with ACL Thm 7.1, which needs the ground state to be simple and even (NUMERICAL in ACL; not proved), ⇒ the Mellin
transform of the window ground state has only real zeros;
(iv) Hurwitz, with ACL's convergence to the target (1/4)ξ(s+½), which is CONDITIONAL on the Fuchs-ladder hypothesis ⇒ the zeros of ξ
are limits of those real zeros.

The modular operator Δ of the pair has spectrum Δ_n = δ_n/(2−δ_n). This is the zero-free Fuchs ladder; **the zeros are not
eigenvalues of Δ**. They appear as the zeros of the Mellin transform of the *vacuum vector* (ground state) of the window form, whose
positivity the ladder is supposed to protect. So the honest form of "zeros are states of Δ" that the bound would deliver is:
**the zeros are the limit spectrum of the vacuum of the Δ-graded window form.** Uniformity: only finite S, non-uniform, is in hand
(§3). Archimedean-only is λ² < 2.

## 7. Status table

| Item | Label |
|---|---|
| ε_λ(1) ≥ c·δ_4 for all λ is equivalent in strength to Weil positivity | PROVED (logic) |
| Directional energy estimate (Daniel's draft) | PROVED |
| It cannot remove the index shift (needs T ≥ 0; susceptibility = inverse eigenvalues) | PROVED → DEAD END |
| No shift at S = {∞}; archimedean window is λ² < 2, where positivity is known | PROVED / CITED |
| Archimedean Hankel = classical prolate pair; Fuchs, Landau–Widom, uniform bounds | PROVED reduction / CITED |
| Theorem A multiplicative comparison (finite S, not uniform in S) | PROVED (survey) |
| Telescoping in λ; additive perturbation | DEAD END |
| Mean-square quasi-isometry (Conjecture D) | OPEN (HEURISTIC rationale) |
| ACL "order λ" pole value, constant 2(2+γ−log 4π) | NUMERICAL + HEURISTIC; resolved |
| Schur audit λ² = 2, 3, 5 | NUMERICAL (§5a) |
| Sign transfer: pair ladder → lower bound for QW eigenvalues | **OPEN — the single next gap** |

**The single next gap, named exactly.** *Sign transfer on the transition-and-pole block*: show that
Tr(θ(f)·U*[P,U]·θ(f)*) ≥ c·δ_{4j}(λ)‖f‖² on the j-th near-self-dual direction (equivalently ACL Prop 8.18:
λ_min(𝔖|_{V′}) ≥ −η(λ) → 0), with a constant uniform in S = S(λ).
Even perfect control of the pair's singular values (G1: Cor C without shift, via Conjecture D) gives only |T|, not the sign of
the trace of T against θ(f)θ(f)*. The sign is the mirror-odd content (33968f3 §2). G1 is a needed sub-input for uniformity; G2,
the sign transfer, is the gap.

## 8. Novelty search (arXiv + Zenodo, 2026-12-11)

arXiv API (prolate ∧ Weil ∧ Hankel; Hankel ∧ Riemann–Siegel θ; semilocal Weil Schur): no hits. Zenodo nearest:
* "The Negative Prolate Spectrum and the Riemann–Siegel Theta Function" (D. Bhattacharjee, 2026-11-11). θ-phase analysis of the
  prolate *wave operator's* negative spectrum: a different object, related in spirit.
* "Quantitative Prolate Approximants in the Radical of the Weil Quadratic Form" (2026-09-21): the Kastoris upper-bound side.
* Several computer-assisted truncated-Weil positivity records (c = 14, 17, 19; ln 71; (log 11)/2; half-width 11/10). These are
  certificates at fixed windows, not the Hankel/sign-transfer reduction.

The Hankel-of-clock-phase reading and the Conjecture D formulation were not found → no prior record found (not a claim of novelty
beyond that search).

## 9. Lean-ready pieces (for Flint)

1. Directional energy estimate (finite-dimensional, PSD T, Moore–Penrose inverse; one Cauchy–Schwarz).
2. Two-projection Hankel identities: for an orthogonal projection P and a unitary U with P̂ := U*(1−P)U,
   P P̂ P = H*H and P(1−P̂)P = T*T, where H = (1−P)UP and T = PUP; also T*T + H*H = P, and 1 − P − P̂ = U*PU − P.
3. Lemma 1.1 in the form λ_min(T|_E)^{−1} = sup_{w∈E,‖w‖=1}⟨w,T⁺w⟩ for T > 0 on E.
4. The mean identity (1/2π)∫₀^{2π}|1 − a e^{iφ}|² dφ = 1 + a².
5. (Larger) Theorem A finite-dimensional version: an invertible M with MK = K changes the sin²-angle spectrum by at most ‖M‖²‖M⁻¹‖²
   (Courant–Fischer).

### 5a. Audit results (N = 30, 50 digits; `schur_audit_N30.log`)

Indexing note: the N = 30 log prints odd-sector ratios against δ_{4j−2}. That was a script indexing slip, fixed in the script afterwards.
The correct comparison is ε_odd(j) ↔ δ_{4j+2}, and the table below uses it (recomputed from the logged eigenvalues and δ's).

| λ² | ε_ev(1)/δ₄ | ε_ev(2)/δ₈ | ε_ev(3)/δ₁₂ | ε_odd(1)/δ₆ | ε_odd(2)/δ₁₀ | min QW on ⊥(minuscule + pole), ev / odd |
|---|---|---|---|---|---|---|
| 2 | 4.53 | 1.46 | 1.20 | 2.45 | (ε=0.93, δ₁₀=0.91: not minuscule) | 0.547 / 0.849 |
| 3 | 6.86 | 2.34 | 1.56 | 4.66 | 2.37 | 0.615 / 0.811 |
| 5 | 9.41 | 4.64 | 4.38 | 6.40 | 3.49 | 0.513 / 0.750 |

Raw values at λ² = 5: ε_ev = 1.22e−17, 6.89e−12, 5.76e−7, 2.7e−3; δ₄, δ₈, δ₁₂ = 1.30e−18, 1.49e−12, 1.31e−7;
ε_odd = 1.30e−14, 2.04e−9, 6.3e−5; δ₆, δ₁₀ = 2.03e−15, 5.84e−10.

Reading (NUMERICAL):
* At these three scales the lower-bound shape holds: every minuscule eigenvalue sits at 1.2–9.4 × its Fuchs rung (even ↔ δ_{4j},
  odd ↔ δ_{4j+2}).
* The j = 1 ratio grows slowly with λ (4.5 → 6.9 → 9.4). This is consistent with ACL's proved upper bound C_j δ_{4j}(log λ)³ and with
  a constant c ≈ 1 in Hyp 3.4.
* After the minuscule directions and the pole direction are removed, the form is ≥ 0.51. The block structure ACL describe is
  visible already at λ² = 2–5. Their "≈ 2/λ" law refers to larger λ and a different conditioning set.
* The unconditioned pole Schur complement is tiny (2.9e−17 at λ² = 5) because ρ_ev overlaps the minuscule ground direction.
  This is the reason ACL put ρ inside V′ rather than conditioning on it alone.
* Convergence: N = 10 → 30 changes ε_ev(1) at λ² = 2 from 1.385e−3 to 1.335e−3 (4%). The N = 44 run (`schur_audit_N44.log`, if
  present) checks the remaining truncation error.
This is evidence for the *shape* at three scales, not a proof, and it uses no zeros.

### 5b. Convergence check (N = 44, 60 digits; `schur_audit_N44.log`, odd labels printed with the old δ_{4j−2} index)

Galerkin (Rayleigh–Ritz) eigenvalues are **upper bounds** for the true ones and decrease as N grows. So the ratios are
upper estimates; the decrease from N = 30 to N = 44 measures what is left.

| λ² | ε_ev(1)/δ₄ | ε_ev(2)/δ₈ | ε_ev(3)/δ₁₂ | ε_odd(1)/δ₆ | ε_odd(2)/δ₁₀ |
|---|---|---|---|---|---|
| 2 | 4.52 | 1.46 | 1.20 | 2.39 | — |
| 3 | 6.56 | 2.31 | 1.56 | 4.50 | 2.26 |
| 5 | 9.14 | 4.26 | 3.64 | 5.39 | 3.35 |

N = 30 → 44 changes: ε_ev(1) by −0.2% (λ²=2), −4% (3), −3% (5); ε_ev(3) at λ²=5 by −17%; ε_odd(1) at λ²=5 by −16%.
The low rungs are converged to a few percent. The higher rungs at λ² = 5 are still moving down. The smallest ratio stays above 1.2
(ev) and 2.2 (odd). NUMERICAL: the shape of Hyp 3.4 with c ≈ 1 holds at λ² = 2, 3, 5 to this accuracy. It is not a certificate,
because the truncation error is not rigorously bounded.
