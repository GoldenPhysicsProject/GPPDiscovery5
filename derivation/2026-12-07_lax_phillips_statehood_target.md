# Lax–Phillips without positivity: statehood forces the line (Dec 7, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Daniel's ruling: the target is the zeros on the line; positivity is a corollary, not hunted.

## Prior art (THEOREM, not ours)
Lax–Phillips 1976 / Uetake (Thm 4.4): the nontrivial zeros ρ are the eigenvalues of the Lax–Phillips
generator, and RH ⇔ spec(2A_c + ½) ⊂ iℝ. A mode of rate μ = ½ − ρ evolves as e^{μt}.

## PROVED (Lean, GPPVerify heart/lp-statehood, LaxPhillipsStatehood.lean)
- re_eq_zero_of_intertwined: if T intertwines the mode dynamics S with a norm-preserving flow U
  (U_t T = T S_t) and T v ≠ 0 for a mode v, then Re μ = 0. No inner product on the LP space is needed.
- rate_re_zero_iff: Re(½ − ρ) = 0 ⇔ Re ρ = ½.
So "make the LP generator balanced" can be replaced by "carry each LP mode, nonzero, into a unitary
dynamics". That is statehood: the folded mode is a state of the unitary d = 1 celestial theory.

## The catch (honest), which sharpens the target
The celestial dilation group on L² (Mellin-diagonal, on main) has purely continuous spectrum: it has
no L² eigenvectors at all. So T cannot land nonzero in that L². The target must be one of:
(a) a unitary flow with point spectrum (a compact/finite piece of the celestial theory), or
(b) the generalized-state version: the folded mode is delta-normalizable in the celestial
    Plancherel sense; #781 shows that the line is exactly where conformal primaries are
    delta-normalizable, and PrincipalSeriesDilationBridge (critical ⇔ unitary,
    super/sub-critical ⇔ expand/contract) gives the rate.
Route (b) is e_corr in its sharpest form: the fold sends the LP mode of ρ to the conformal primary
of dimension Δ = ρ, and the primary is a (generalized) state. CONJECTURE / OPEN.

## Next
Build the fold transport on LP modes explicitly: the LP mode of ρ has edge profile e^{(ρ−½)…} on the
cusp; check that e^{−|u|/2} maps it to the d = 1 primary x^{−Δ} with Δ = ρ (dimension bookkeeping,
CHECKABLE), then state the delta-normalizability condition as the e_corr target in Lean.
Also still to read: LP 1976 appendix "How not to prove the Riemann hypothesis" (log the dead end).
