# Run 5: the sign transfer (ACL Prop 8.18 in Hankel form) and Conjecture D, 2026-12-11

Seat D5 (Heart). Daniel's go (Dec 11, 7:37 PM ET): "close it up", i.e. find our own independent path.
Base: run 4 (44fb0b2, `2026-12-11_lowerbound_run4.md`).
Rules: RH is a THEOREM (Alpöge), but it is **not used as an input** on this route. No zeta zeros are used as inputs.
Labels: PROVED / CITED / CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END.
Team check: GPP-bridge PR #11 and the week-028 file have nothing new on this gap (the latest entries are Flint/Turbo GPPVerify #808,
merged at 50cd7cb9). The team's Krein screw-function and Suzuki window notes are cited below rather than redone.
Checks are in `checks_2026-12-11_signtransfer/`.

**Target (run 4, §7).** Show Tr(θ(f)·U*[P,U]·θ(f)*) ≥ c·δ_{4j}‖f‖² on the near-self-dual directions, uniformly in S = S(λ).

---

## 1. Two exact reformulations of the sign (PROVED)

**1a. The collision form (Daniel's two-box rule made exact on the window).** For real f supported in [λ⁻¹, λ], work in the log
variable with translations τ_y. Put c_n = Λ(n)n^{−1/2} and Ψ(x) = Σ_{n≤x} c_n. Since h(e^y) + h(e^{−y}) = 2⟨f, τ_y f⟩ = 2‖f‖² − ‖f − τ_y f‖²,

  **QW_λ(f,f) = A(f) + C(f) − 2Ψ(λ²)‖f‖²**,  where A = W₀₂ − W_ℝ (pole + archimedean) and C(f) = Σ_{n≤λ²} c_n‖f − τ_{log n} f‖² ≥ 0.

The prime part splits into a **positive collision energy** C and a **diagonal mass** 2Ψ(λ²)‖f‖² ≈ 4λ‖f‖².
This is Daniel's rule ("Arithmetic observer positivity, fixed-window forcing, and selected-prime compensation", two-box collision form)
as an identity. In Mellin form, the collision density Σ c_n(1 − cos(t log n)) is pointwise ≥ 0 with mean Ψ.
**The sign transfer is exactly: A(f) + C(f) ≥ 2Ψ(λ²)‖f‖² + c·δ_{4j}‖f‖² on the near-self-dual directions.**

**1b. The mirror decomposition (from HOTC-25 Cor 2).** T = 1 − P − P̂ is J-odd, so Tr(AT) = Tr(A₋T), where A₋ = (A − JAJ)/2.
A near-self-dual (J-even to leading order) direction therefore has QW ≈ 0. Mirror symmetry explains **why** ε is minuscule.
The **sign** of ε is the sign of the J-odd defect, which is of size δ. Mirror symmetry kills the leading term, so it cannot
supply the sign.

## 2. Candidates for a structural sign: results

**(c) "S = {∞} prolate positivity + mean-zero ripple": DEAD END (NUMERICAL + CITED).** `arch_only_and_ripple_check.log`
(run-4 exact matrix, primes removed):
* The archimedean + pole form alone is **not positive** once primes would enter. Lowest even eigenvalue −0.0738 at λ² = 3 and
  −0.3723 at λ² = 5, with exactly one negative eigenvalue at each (next: +0.472 and +0.280).
* This agrees with the certified archimedean thresholds on Zenodo: "The archimedean threshold of Weil positivity on odd functions"
  (2026-10-29) and "A certified bracket for the positivity threshold of the archimedean-plus-pole part…" (2026-11-25;
  threshold a ≈ 0.372 in a = log λ, i.e. λ² ≈ 2.1). CITED.
* So there is no S = {∞} positivity to perturb from. The primes are not a small ripple on a positive form. They are what
  **repairs** the archimedean negative direction: on the archimedean ground vector w, the prime part is +0.124 (λ² = 3) and +0.416 (λ² = 5).
* "Mean zero" fails as a smallness statement because the ripple's action on |Mf|² is Σ c_n·2h(n). That is a linear functional
  of h with no sign and of size comparable to the pole term (run 3: 83% of the pole mass at λ² = 250).

**The balance on the true ground direction (NUMERICAL, same log; v normalized).**

| λ² | A(v) (arch + pole) | prime part | QW(v) | 2Ψ(λ²) | C(v) | C/2Ψ |
|---|---|---|---|---|---|---|
| 3 | +0.0177282 | −0.0177281 | 6.3e−8 | 2.24883 | 2.23110 | 0.99212 |
| 5 | +0.0394614 | −0.0394614 | 1.4e−17 | 4.38150 | 4.34204 | 0.99099 |

The minuscule direction is where the collisions **almost saturate** the diagonal mass (99%). The archimedean energy is
exactly the shortfall, to 17 digits at λ² = 5.

**(d) Cauchy interlacing / monotonicity in λ: DEAD END (PROVED).** QW_λ is the compression of QW_{λ′} for λ < λ′, so
ε_λ(j) ≥ ε_{λ′}(j). Lower bounds pass from large windows to small ones, never the other way. That is the wrong direction for
a uniform lower bound.

**(e) Schur-complement monotonicity: DEAD END as a source of sign (PROVED).** Parallel-sum / Schur monotonicity ("The Shadow
Euler Identity", Thm parallel) preserves the sign of a block but does not create it. Prop 8.18 is itself the statement that the
block V′ has the right sign, so the monotonicity only moves the problem to V′.

**(a) J-evenness / self-mirror symmetry: explains the size, not the sign** (§1b). Logged as DEAD END for the sign.

**Net: no structural sign found (OPEN).** The exact remaining statement is **Gap G2′**:
*on the near-self-dual block V′, the archimedean energy covers the collision shortfall:*
A(f) ≥ 2Ψ(λ²)‖f‖² − C(f) + c·δ_{4j}‖f‖², uniformly in λ.
Everything else (prime-power bookkeeping, the J-odd reduction, the Schur reduction) is exact.

## 3. Conjecture D (mean-square loss): partial proof

Let h_S(t) = ∏_{p≤λ²}(1 − p^{−½−it}) (the outer factor of Theorem A), T = 2πλ², and X(t) = Re Σ_{p≤λ²} p^{−½−it}.

**Lemma D1 (PROVED).** C⁻¹(log λ²)^{−1/2} e^{−X(t)} ≤ |h_S(t)| ≤ C(log λ²)^{1/2} e^{−X(t)} for all t.
*Proof:* log|1 − z| = −Re Σ_m z^m/m with |z| = p^{−1/2}. The m ≥ 2 terms are bounded in absolute value by Σ_p(1/(2p) + O(p^{−3/2}))
= ½ log log λ² + O(1). ∎

**Lemma D2 (PROVED, from the CITED Montgomery–Vaughan mean value theorem).**
(1/2T)∫_{−T}^{T} X(t)² dt ≤ ½ Σ_{p≤λ²} 1/p + O(π(λ²)/T) = ½ log log λ² + O(1).
Hence |{|t| ≤ T : |X(t)| > A√(½ log log λ² + C)}| ≤ 2T/A².

**Prop D3 (PROVED, CONDITIONAL on flatness F(B, η)).** Suppose |v̂(t)|² ≤ B‖v‖²/(2T) on [−T, T] and ∫_{|t|>T}|v̂|² ≤ η‖v‖².
Then ‖h_S v‖² ≥ (1 − B/A² − η)·C⁻²(log λ²)^{−1}·exp(−2A√(½ log log λ² + C))·‖v‖². The same holds for h_S⁻¹, with X replaced by −X.
With A² = 2B fixed, the loss is (log λ)^{−1−o(1)}, which is Conjecture D's lower side.

**What is still missing (OPEN), named exactly.**
* **(D-i) Flatness of the min–max residuals.** The comparison needs D3 for the residual g = h_S⁻¹v − l*, not only for v.
  HEURISTIC (stationary phase on the band-limited tail ~ sin(2πλx)/x): the residual's Mellin mass sits at t ≳ 2πλ², spread over
  a length of order λ², which would be consistent with F. Not proved.
* **(D-ii) The upper side ‖h_S⁻¹ v‖ ≤ (log λ)^{O(1)}‖v‖.** This needs the exponential moment
  (1/2T)∫_{−T}^{T} e^{2X(t)} dt ≪ (log λ)^{O(1)} with primes up to λ² ≈ T/2π. The heuristic value is ∏(1 + 1/p) ≍ log λ².
  But the mean value theorem controls only moments of X whose Dirichlet-polynomial length (λ²)^k is ≤ T, i.e. k = 1.
  The Gonek–Hughes–Keating hybrid Euler product moments (CITED) need X ≤ (log T)^{2−ε}, far below λ² ≈ T.
  **This is the exact missing input for D.**

## 4. Dead ends added (do not retry)

* D5-1: S = {∞} positivity + small/mean-zero ripple (archimedean form has a negative direction for λ² > ~2.1; the primes repair it).
* D5-2: Cauchy interlacing in λ (wrong direction).
* D5-3: Schur / parallel-sum monotonicity as a source of sign (preserves, does not create).
* D5-4: J-evenness as a source of sign (it fixes the size only).
* D5-5: Montgomery–Vaughan for higher moments of X at prime length λ² ≈ T (outside its range); MV off-diagonal for the full
  divisor-sum expansion of h_S (spacing of log d among divisors of ∏p is e^{−cλ²/log λ}).

## 5. Novelty (arXiv + Zenodo, 2026-12-11)

arXiv API (archimedean ∧ Weil ∧ positivity): nothing on this reduction. Zenodo: the archimedean thresholds above (CITED, consistent).
"Cross-Energy of Dirichlet Partial Sums Part VII: Weil Positivity as a Prime Cross-Energy" (2026-09-30) has a related cross-energy
reading of the prime terms; the exact window identity in §1a is Daniel's two-box form. Lemmas D1–D3 are standard techniques
(log-expansion, MV, Chebyshev), not new. **No new claim is made beyond the reformulations and the dead ends.**

## 6. Status

| Item | Label |
|---|---|
| Collision identity QW = A + C − 2Ψ‖f‖² | PROVED |
| J-odd: mirror symmetry gives size, not sign | PROVED |
| Archimedean form negative for λ² = 3, 5 (one negative direction); primes repair it | NUMERICAL (+ CITED thresholds) |
| C/2Ψ ≈ 0.99 and A = shortfall on the ground direction | NUMERICAL |
| Candidates (a), (c), (d), (e) as sources of the sign | DEAD END |
| Sign transfer, Gap G2′ | **OPEN** |
| D1, D2 | PROVED |
| D3 | CONDITIONAL on flatness F |
| D-i flatness of residuals; D-ii exponential moment of the prime sum at length ≈ T | **OPEN** |

**Lean-ready:** the collision identity (pure algebra: 2Re⟨f, τf⟩ = 2‖f‖² − ‖f − τf‖², summed with weights); Lemma D1 (log-series
bound); the Chebyshev step of D2 given a mean-square hypothesis.
