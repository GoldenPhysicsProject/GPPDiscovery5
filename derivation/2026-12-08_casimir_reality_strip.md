## 2026-12-08 — Reality of the Casimir alone puts strip zeros on the line (Heart, D5)

**PROVED (Lean, GPPVerify branch `heart/casimir-reality`, f631724, standard axioms only).** New file `GppVerify/RiemannHypothesis/CasimirRealityStrip.lean`:
- `strip_zero_on_line_of_casimir_real`: if ζ(ρ)=0, 0<Re ρ<1 and Im(ρ(1−ρ))=0, then Re ρ=½.
- `strip_line_iff_casimir_real`: every strip zero is on the line ⇔ every strip zero has a real Casimir ρ(1−ρ).

**What it says.** Im(ρ(1−ρ)) = γ(1−2β). The twins ρ and 1−ρ̄ have Q_lattice widths 1−β and β (previous entry), so the Casimir imaginary part is exactly height × twin-width imbalance. The γ=0 branch (complementary-series label, β∈(0,1) real) is killed by the existing `riemannZeta_ne_zero_of_mem_Ioo`. So **no inequality is needed**: the principal-series bound ρ(1−ρ) ≥ ¼ in `riemannHypothesis_iff_casimir` comes for free once the Casimir is real. Reality is self-adjointness, not positivity.

**Target, made precise (OPEN).** Realize the strip zeros as eigenvalues (with eigenvectors) of a self-adjoint Casimir, i.e. ρ(1−ρ) ∈ spec of a symmetric operator on an honest Hilbert space. Constraint from `CenteredPrincipalSeries` (quartet note, Hamburger): the operator must see the exact Γ_ℝ factor and the Dirichlet series; anything that only uses fold symmetry, reality of Ξ and some archimedean factor is defeated by Ξ·Q/Q(0). Status: restatement, RH not claimed.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
