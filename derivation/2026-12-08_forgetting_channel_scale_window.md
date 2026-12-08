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

## 5. The way through: positivity is LOCAL in scale (Krein screw functions / canonical systems)
Daniel: "don't trust a naive failure." Right. Restriction-monotonicity goes the wrong way (positivity on a big window implies it on a small one, not the reverse), but that is not the end. Krein's theory makes positivity propagate *locally*.

**The object (PROVED, Suzuki, J. London Math. Soc. 108 (2023) 1448–1487):** the screw function Ψ(t), given by an explicit formula from the primes (Λ(n) terms, the Gamma factor and constants; no zeros used), satisfies unconditionally
  Ψ(t) = Σ_γ (1 − cos γt)/γ²   and   ∫₀^∞ Ψ(t) e^{izt} dt = −z^{−2} (ξ'/ξ)(½ − iz).
**RH ⇔ g = −Ψ is a Krein screw function** on all of ℝ, i.e. the kernel g(t−u) − g(t) − g(−u) + g(0) is nonnegative definite. G_a = the same condition on the window (−a, a), which is our scale-window channel ladder exactly.

**Why this is Daniel's unitarity thesis, exactly:** a screw function is the same thing as a *screw arc*, a curve x(t) in a Hilbert space with ‖x(t) − x(u)‖² depending only on t − u. By von Neumann–Schoenberg, a screw arc is the orbit of a **unitary** one-parameter group, x(t) = U(t)x₀ + const, and its spectrum is the zeros. With x(t) = Σ_γ (e^{iγt}/γ) e_γ, real γ gives ‖x(t) − x(0)‖² = 2Ψ(t), while an off-line zero (Im γ ≠ 0) makes e^{iγt} grow, so the arc is not isometric. So:
  **RH ⇔ the prime-built screw function Ψ is the displacement of a unitary evolution, whose frequencies are the zeros.**
That is s = Δ with Re Δ = ½ forced by unitarity, stated as an exact equivalence (PROVED equivalence; the positivity itself is OPEN = target).

**Locality (the induction step made exact):** by Krein/de Branges inverse theory, Ψ on [0, 2a] determines a canonical-system Hamiltonian H on [0, a] (Suzuki, arXiv:1204.1827; J. Funct. Anal. 281 (2021) 109116). Window positivity on (−a, a) ⇔ H ≥ 0 on [0, a]. So the step from a to a + da is the **local** condition H(a) ≥ 0, a 2×2 matrix at one scale, not a fresh global eigenvalue problem. Physical reading: a Krein string (the "thread") whose mass density is set by the primes. Its vibration frequencies are the zeros, and **RH ⇔ the string has no negative mass anywhere.** Each prime power log n enters Ψ as a kink, which is a localized event on the string.

**Status:** equivalence PROVED (literature). Base window (before any prime) to be read off Suzuki's partial unconditional results. Positivity of H at every scale is OPEN (⇔ RH).
NEXT (derivation test, no zero inputs): from Ψ's prime formula, compute H(a) through the first prime kink t = log 2, and identify which term could drive the mass negative and what cancels it. The candidate is the archimedean term against Λ(2)/√2, the same pair as §2's counterexample, now as a local jump condition.
Credit: Suzuki (screw function, canonical systems), Krein–Langer, de Branges, Burnol. New here: the identification with Daniel's forgetting channel / unitarity thesis and the local-in-scale reading. Novelty search (arXiv + Zenodo) still pending.

## 6. Probability (Biane–Pitman–Yor) and "no negative mass" (Daniel's questions)
- **BPY (PROVED, 2001):** ξ(s) = ½ E[V^s], with V the Brownian-bridge range (Kuiper statistic). So ξ is the Mellin transform of a positive probability density. This is the same positivity family as Pólya's Φ(u) > 0 in Ξ(t) = ∫ Φ(u) cos(ut) du (Φ is the density of log V up to change of variables).
- **Why density positivity is not enough (PROVED, literature):** Pólya knew Φ > 0 in 1926. De Bruijn–Newman: H_λ(z) = ∫ e^{λu²} Φ(u) cos(zu) du, with RH ⇔ Λ ≤ 0, and Rodgers–Tao (2018) proved Λ ≥ 0. So ζ sits **exactly at the edge**: run the heat flow backwards by any amount and zeros leave the line. "Holding the line" is literal. The weak positivity (density ≥ 0) is independent and true, but it is not the strong positivity needed.
- **The strong positivity:** it is the Krein screw / no-negative-mass condition of §5, equivalently reflection positivity of the prime-built theory. Daniel: "no negative mass because then there wouldn't be unitary reflection positivity". Correct as an equivalence, but for that reason it cannot be the *reason*: asserting reflection positivity is asserting RH. The bag is an **independent** source of reflection positivity, i.e. a theory whose positivity is a theorem for its own reasons (like Brownian motion's), shown to carry Suzuki's Ψ as its displacement. That is e_corr again, in its sharpest form.
- **On the book chapter (On the Nature of Nature, RH chapter, Pathway 3) and Holding the Line (zenodo 18344404):** both rest on "each zero is an eigenvalue/spectral value of the self-adjoint dilation generator, with a normalizable eigenvector". On L²(ℝ₊, d×x) that generator has purely continuous spectrum filling the line and **no eigenvalues**. The zeros appear only in a quotient (Connes' absorption picture), where self-adjointness is not automatic. That step is GAP, the same as paper item 6. It is not a disproof of the idea. It is the single named step.
