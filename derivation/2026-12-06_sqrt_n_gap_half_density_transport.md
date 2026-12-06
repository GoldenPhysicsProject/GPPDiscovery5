# The √n gap: half-density transport from d = 2 to d = 1 (2026-12-06)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

**Question (Flint).** The lattice prime delay (GPPVerify #776, `GppLatticeShadow`) weights the primes by Λ(n)/n. e_corr weights them by Λ(n)/√n. Can a half-density transport e^{v/2} bridge the two?

**Already in GPPVerify (PROVED).**
- `OneDimensionalMellinWeight`: putting back e^{x/2} gives Δ₁ = s (no factor 2).
- `HalfDensityDilation`: U_a f = a^{d/2} f(ax) is unitary in every d; |λ_a(Δ)| = 1 ⇔ Re Δ = d/2. Its scope note: no S¹ (d = 1) → S² (d = 2) intertwiner is constructed.
- `PrincipalSeriesDilationBridge`: d = 2 convention Δ = 2s, Re Δ = 1 ⇔ Re s = ½.

So the factor is canonical: a^{2/2}/a^{1/2} = e^{v/2} (CHECKED).

**Why it can't be a term-by-term reweighting (PROVED by Codex; not in Lean).** Codex's critical-split no-go: the synthesis n^{−α}T_{log n}φ has subexponential norms only for α ≥ ½. Multiplying each prime term by √n is the α = −½ case, below the threshold, so it is unbounded and cannot be unitary. (Correction from Turbo, adopted by Flint: e_corr itself at α = ½ is the allowed edge; the failure is the reweighting.)

**Target (OPEN).** The transport must be one connected map, e.g. the connected intertwiner of `GPPDiscovery/discovery/arithmetic_holography/ARITHMETIC_HOLOGRAPHY_RIGOROUS.md` Theorem 8, T_s M_s = A_∞(s)·1 + C_s M_s: a coherent mode A_∞ plus a bounded remainder C_s. It should keep ρ fixed while moving the unitary axis from Re = 1 to Re = ½ (consistent with ModularResonanceDepth). HEURISTIC.

**Formalization candidates.** (1) Codex's no-go as a Lean lemma. (2) The connected S¹ → S² intertwiner once its form is fixed.
