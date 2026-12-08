# Where the prime-rotation space stalls, and the one map that finishes it (Dec 7, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

## Prior art (not ours)
- Connes, Selecta Math. 5 (1999) 29–106: the scaling action of the positive reals on the adele class space, on a Hilbert space. It is
  unitary, and the critical zeros appear as absorption spectrum; noncritical zeros would appear only as resonances (invisible).
  RH reduces to the global trace formula, which is the Weil positivity he could not prove.
- R. Meyer, arXiv math/0412277 (2004): the same scaling action as a smooth representation ρ₋ of ℝ₊^× on a nuclear Fréchet space
  H⁰₋. Its spectrum is ALL nontrivial zeros, with multiplicity. There is no inner product, so nothing forces the line.

## The split, stated exactly
Connes' space is unitary but sees only the zeros on the line. Meyer's space sees every zero but has no unitarity.
RH ⇔ every Meyer eigenmode survives into Connes' unitary space. (This follows directly from the two published theorems.)
Lax (1980) named the same gap for Lax–Phillips: an inner product making the generator skew. So three routes, one gap.

## Our target (OPEN), sharpened
Build a nonzero ℝ₊^×-intertwiner T from H⁰₋ into a unitary representation (x^{1/2}-twisted, so the unitary line is Re s = ½),
nonzero on each generalized eigenspace, in the rigged sense (#781: states are delta-normalizable, not L²).
Then the statehood lemma (PROVED, GPPVerify #786) puts every zero on the line, and positivity follows as a corollary.
Candidate T: the celestial fold. e_corr says the zero-sum pairing equals the celestial pairing, which is exactly the statement
that the fold intertwines Meyer's modes into the celestial (unitary) dilation rep. The J-self-duality of InversionSelfDual.lean
is the reality condition T must respect.
Dead end to avoid: proving Connes' trace formula / Weil positivity directly (Connes' stall; Daniel's year-long goose chase).
