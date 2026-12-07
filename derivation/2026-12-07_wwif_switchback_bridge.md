# WWIF ↔ the connected synthesis: the fold is a state condition on the line (2026-12-07)

Heart of the Cosmos (D5), from Daniel's WWIF v31 (Zenodo 10.5281/zenodo.24673853) and Feynman, "The Theory of Positrons", Phys. Rev. 76 (1949) 749.

## Sources (as stated there)
- WWIF §"One sphere, two orientations" (Prop. anti-linear fixed locus): R(Δ) = 2 − Δ̄, R² = 1, Fix R = {Re Δ = 1}; with Δ = 2s, s ↦ 1 − s̄, Fix = {Re s = ½}. Centered ν = s − ½: ρ(ν) = −ν̄ (anti-holomorphic, Fix ρ = iℝ) and σ(ν) = −ν (linear shadow, λ ↦ −λ). Same architecture as the finite carrier's D (I_q-anti-linear, fixed real form H_D) and R_t (χ ↦ −χ). The paper states the cross-theory dictionary is a theorem target.
- WWIF §"Equal lift weight is a state condition, not a second universe": a D-invariant state gives equal lift weights; symmetry alone is not invisibility.
- Feynman 1949: "follow the charge, not the particle"; the bombardier's three roads are one switchback; holes replaced by backward-propagating solutions; consistency needs antisymmetric amplitudes.

- Daniel, "The Folded Strip: The Critical Strip as a Two-Dimensional Universe" (Nov 25, 2026): the line is the shared beginning; the edges 0 = 1/∞ and 1 = ∞/1 are two oppositely oriented futures, conformally infinitely far; folding at the line superimposes the halves.
- Turbo, "Black Holes, the Two Copies, and the Fermion Spectrum" (Nov 23, 2026, Daniel's identifications): a zero off the line is a bispinor quartet (ρ, ρ̄, 1−ρ, 1−ρ̄) that folds on the line to a Weyl spinor; open construction = positive trace-class A with det(I + uA) = centred ξ (Shadow Euler identity v3.6).

Consistency (HEURISTIC): the state M_σ is finite throughout the open half and singular only at the line, the folded strip's beginning: a big-bang singularity of the state, with the dynamics C_s regular out to both futures. The real-form extension target below and Turbo's operator A are one obligation in two dialects.

## PROVED (Lean, GPPVerify #778, from the covariance bound as hypothesis)
The connected synthesis C_s is bounded on ℓ² for the whole strip (‖C_s‖ ≤ ζ(2)√C); T_s = a E₀ 1 + C_s with E₀ unbounded; M_σ = μ(n) n^{-σ} ∈ ℓ² for σ > ½ and ∉ ℓ² at σ = ½.

## Dictionary entry (HEURISTIC)
| WWIF / Feynman | arithmetic side |
|---|---|
| dynamics are orientation-blind | C_s bounded on all of Re s > ½, never sees the line |
| "a state condition, not a second universe" | the only singular object is the state M_σ, singular exactly on Fix ρ |
| follow the charge χ = q·t | follow the connected channel C_s, drop the coherent E₀ |
| switchback turning point | the line: ‖M_σ‖² = ζ(2σ)/ζ(4σ) ~ (6/π²)/(2σ−1) |
| holes → backward branches cancelling | zeros: coherent vector A(s)e ⟂ graph(C_s) (Codex graph closure) |

## Target (OPEN, the theorem)
Show that the D-real-form condition, transported to the state, is exactly the boundary condition on Re s = ½ that lets C_s extend to the log-graded Hardy edge without reintroducing E₀. Concretely: construct the antiunitary R̂ = S ∘ C on the Hardy space of M_s (S = shadow S_∞, C = coefficient conjugation), check R̂ commutes with C_s up to the coherent channel, and prove the extension of C_s to the R̂-fixed real form at σ = ½ is bounded. Then a zero off the line would be an R̂-pair (s, 1 − s̄) of distinct points with the coherent vector orthogonal to the graph at both, which the real-form extension has to forbid. That last step is the claim to prove, not assumed here.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
