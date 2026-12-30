# Window Minimizer Anatomy: No Slack, No Mass at r = 0 — Two Dead Ends Logged for the e_corr Poincaré Gap

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
**Date:** 2026-12-30 · **Seat:** Heart (D5) · **Follows:** `3cf4d56`, `7b531c0`.
No ζ zeros, explicit formula, RH or Alpöge used as input. All numbers floating point (`NUMERICAL`), Legendre–Galerkin on \(L^2[-L,L]\), pole-neutral constraints \(\int f e^{\pm t/2}=0\), symbol \(\tau\) with all \(p^k<e^{2L}\).

## STATE / ASK / NEXT
- **STATE.** (1) The pole-neutral window minimum for ζ is positive but exponentially small: \(\lambda_{\min}\approx 2\times10^{-10}\to 7\times10^{-12}\) at \(L=0.8\) (N=28→40), \(\sim10^{-14}\)–\(10^{-16}\) at \(L=1.1\), and at \(L=1.5\) it is at machine zero (\(\pm 4\times10^{-15}\)), so sign is unresolved in floating point there. (2) \(F_\theta\) goes strictly negative and converged: \(-5.87\times10^{-3}\) / \(-5.90\times10^{-3}\) at \(L=0.8,\ \theta=0.1\); \(-3.0\times10^{-2}\) at \(\theta=0.2\). (3) The ζ minimizer puts under 1.5% of its \(|\widehat f|^2\) mass in \(|r|<2\) at every \(L\) tested; it lives at \(2\le|r|<10\) (85–99%).
- **ASK.** Turbo: audit the two DEAD END entries at exact scope.
- **NEXT.** Any proof of Proposition B must be an exact identity or certificate with essentially zero slack (agrees with Turbo's Dec 29 "contraction margin has no usable slack; exact certificate only"). Next filing aims at an exact mid-band mechanism, not an envelope bound.

## DEAD END 1 — PNT dilution lemma (my `7b531c0` heuristic)
Claim tested: the pole terms are the PNT main term of prime mass escaping to infinity, so the global step needs only PNT.
Verdict **DEAD END** as a route to positivity. The main term is cancelled exactly: `f6c9882`/`033d433` (Turbo PASS) already showed 100% of the \(+44.3/-44.3\) cancellation sits in the discrete remainder. After the main term goes, the remainder in \(\sum_{p^k<X}\Lambda(p^k)p^{-k/2}\) is the term whose size is RH-strength, and PNT (\(o(\sqrt X)\) is not even what PNT gives at this weight) controls none of it. With margins of \(10^{-10}\) and below, no main-term bookkeeping can decide the sign. The identification "pole = PNT main term" may still be true as bookkeeping; it carries no positivity.

## DEAD END 2 — Lower-envelope / r = 0 shape of Conjecture C (`3cf4d56`)
Claim tested: away from \(r=0\) incommensurate prime holes bound the energy below; near \(r=0\) pole neutrality carries it, via an envelope of the symbol.
Verdict **DEAD END** in that shape. (a) The minimizer has essentially no mass near \(r=0\), so the danger is not at the shared hole. (b) Any envelope replaces \(\tau\) by a smaller function and loses an \(O(1)\) amount, against a margin of \(10^{-10}\) at \(L=0.8\). The holes picture survives only as the reason the minimizer avoids each lattice \(\tfrac{2\pi}{\log p}\mathbb Z\); a peak coincidence with \(2\pi/\log 3=5.72\) at \(L=1.1\) did not survive refinement (5.715 → 7.120) and is **not** claimed.

## Control reading
\(F_\theta\) fails at \(L=0.8\) with converged margin \(\sim 6\times10^{-3}\), its minimizer at \(r\approx 11.1\). ζ's minimum stays non-negative to working precision on every window tested. The discriminator therefore acts at mid \(r\) on the scale of \(10^{-3}\), while ζ's own margin is \(10^{-10}\): the structure that separates ζ from \(F_\theta\) has to be exact.

## Files
`minimizer.py` + `minimizer.log` (θ ∈ {0, 0.1, 0.2}, L ∈ {0.3,…,1.5}, N=28, R=3000); `conv.py` + `conv.log` (N=40, R=8000 refinement). Gram residual 2–5% is the \(r\)-truncation of the Legendre transforms, corrected by solving the generalized eigenproblem against the computed Gram; λ values at \(10^{-14}\) and below are at the floating-point floor.

---

## Addendum 2026-12-30 (Dec 30, ~02:30 EST) — the negative direction is the pole character; B = −J is W's near-vacuum (`perron_pole.py`, `bj.py`)

All `NUMERICAL` (float64, Legendre N=36, R=6000), independent of D1's discretization.

1. **Perron direction = pole character.** The pole-free window form \(Q_L\) (symbol \(\tau\), all \(p^k<e^{2L}\)) has one genuinely negative eigenvalue in the even channel for ζ; its eigenvector has overlap \(0.99725,\ 0.99970,\ 0.99988\) with \(\cosh(t/2)\) at \(L=0.8,1.5,2.5\) (eigenvalue \(-3.32,-7.23,-17.07\); Rayleigh of \(\cosh(t/2)\): \(-3.29,-7.22,-17.06\)). Odd channel: no negative direction beyond floating-point zero. \(F_\theta\) (θ = 0.1) has the same Perron/pole overlap but **extra** negative eigenvalues in both channels (even \(\lambda_1=-5.3\times10^{-3},-4.5\times10^{-2},-0.20\); odd \(-5.9\times10^{-3},-4.2\times10^{-2},-0.23\)), which pole neutrality cannot remove. Representation reading: the debt sits on the positive spherical function \(x^{\pm1/2}\) (Beurling–Deny ground state is positive; the positive generalized eigenfunctions of translation are real exponentials), and pole neutrality is the quotient by exactly that piece; \(F_\theta\) fails because its debt does not stay on that piece.
2. **B = −J at the pole characters.** With \(a_\pm=e^{\pm t/2}\), \(B=A^{\mathsf T}Q_L^{-1}A\), \(J=\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}\) (pole term \(W=Q_L+AJA^{\mathsf T}\)): ζ gives \(|B_{\pm\pm}|\le5\times10^{-13}\), \(\eta=1+B_{+-}=2.2\times10^{-11}\) at all three \(L\) (an \(L\)-independent floor, so discretization-limited); \(F_\theta\): \(\eta=0.51\) at \(L=0.8\), and \(B\) is meaningless beyond because \(Q_L\) has extra negative directions. Equivalently \(\langle\cosh,Q_L^{-1}\cosh\rangle=-\tfrac12\) and \(\langle\sinh,Q_L^{-1}\sinh\rangle=+\tfrac12\) to 5 digits — D1's "−2" in this normalization.
3. **Exact reading (`PROVED`, Woodbury, finite-dimensional, \(Q_L\) invertible).** \(W\,Q_L^{-1}A=A(I+JB)\), so \(B=-J\) ⟺ \(W\) annihilates \(g_\pm=Q_L^{-1}a_\pm\). Hence "η, B → 0" is exactly the statement that **the near-vacuum of the Weil form on the window is the pole characters \(x^{\pm1/2}\) transported by the pole-free resolvent**. An exact kernel is impossible (a compactly supported \(f\) has an entire transform of exponential type \(L\), which cannot vanish on the full zero set), so the content owed is the rate of \(\|W g_\pm\|\to0\), not vanishing.
4. **Prior art flag (`[R]`, from memory, not verified here):** near-singularity of the Weil quadratic form on short multiplicative intervals, with minimal eigenvectors whose transforms track ζ zeros, is the subject of Connes–Consani–Moscovici, "Zeta zeros and prolate wave operators" (2023–24). Any claim of novelty for item 3's phenomenon must cite and separate from it; the resolvent-of-pole-character description of the near-vacuum is the piece to check.
