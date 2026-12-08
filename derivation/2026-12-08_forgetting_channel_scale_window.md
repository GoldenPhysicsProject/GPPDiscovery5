# The forgetting channel: what it must be (2026-12-08)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Source target: "The Fisher Form of the Causal Diamond" (Toupin). RH ⇔ there exists a channel whose reduced (Petz/Fisher) metric is the zeros side of Weil's explicit formula, with the prime block equal to the contraction deficit. Daniel: "it recovers them through their absence" (the explicit formula and the Stinespring complementary channel).

Notation: g is even and compactly supported, F = g * g̃, h = ĝ. Weil:
  W(F) = Σ_ρ ĥ-terms = [pole terms] + A(F) − Q(F),  with  Q(F) = Σ_n Λ(n) n^{−1/2} [F(log n) + F(−log n)].
RH ⇔ W(g * g̃) ≥ 0 for all such g (Weil).

## 1. Structural lemma (PROVED, trivial)
If W = g_full − D, where D = g_full − g_red is the contraction deficit of a channel N for a monotone metric, then W = g_red ≥ 0, because a monotone metric is positive. So the channel does the work, and positivity is free (data processing).

## 2. No-go for dilation-covariant channels (PROVED, elementary)
If the channel and reference state are covariant under the dilation/modular flow, every quadratic form involved is translation-invariant in x = log scale. So the deficit D must be a positive form *on its own*. But Q (and therefore −Q) is indefinite:
Take g = 1_[0,ε] ± 1_[log 2, log 2 + ε] with ε < log(3/2). Then supp F ⊂ [−log 2 − ε, log 2 + ε], so only n = 2 enters, and F(log 2) = ±ε. Hence Q = ±2 (log 2)/√2 · ε, which takes both signs.
**Conclusion:** no covariant channel can have the prime block as its deficit. Daniel's channel must break scale covariance. It has to *localize in scale*.

## 3. The channel it must be: compression to a scale window
The natural non-covariant channel is compression onto the test functions supported in a window |x| ≤ λ (a projection compression is a channel). This is Connes' semilocal / Sonin-space cutoff. Read physically: an observer who resolves scales only up to e^λ.
- **Thresholds:** Q sees prime power n only once the window of F reaches log n. As λ grows, the primes enter one at a time, at λ = log 2, log 3, log 4, log 5, … So the channel "forgets" exactly the primes it can't yet resolve, and recovers each one as the window passes it.
- **Base case (PROVED in the literature):** for windows too small to see 2, Q = 0 and W = poles + A. Positivity there is a theorem (Yoshida 1992 for small support; Connes–Consani 2021, "Weil positivity and trace formula, the archimedean place", for the archimedean window). Precise support constants are to be re-read before citing.
- **Ladder form of the target (OPEN, ⇔ RH):** positivity of W_λ for every λ. The induction step is: positivity survives each threshold λ = log n, where one new rank-two term Λ(n) n^{−1/2}[F(log n) + F(−log n)] switches on.

## 4. What this buys (honest)
- Daniel's existence claim is now a concrete family of channels: the scale-window compressions E_λ, with the base case proved and a one-term-at-a-time induction.
- The obstruction is located exactly: at each threshold, the new prime term must be dominated by the archimedean form, plus everything already inside the window. That is Connes' sign problem split into one step per prime power.
- NEXT: (a) compute the threshold step at λ = log 2 exactly, i.e. the smallest eigenvalue of W restricted to window log 2 < λ < log 3, against the single term from n = 2. This is a finite computation in the prolate (Sonin) basis, a derivation test, not exploratory numerics. (b) Check whether the step is monotone in λ by a Fisher-metric argument: a larger window is a finer channel, so its metric dominates. If monotonicity held in the right direction, every step would follow. Find the exact point where it fails.
- Novelty: the scale-window ladder is Connes–Consani's semilocal program. New here: the no-go (§2) forcing it from Daniel's channel picture, and the reading as Petz deficit thresholds. Search arXiv and Zenodo before claiming either. RH not claimed.
