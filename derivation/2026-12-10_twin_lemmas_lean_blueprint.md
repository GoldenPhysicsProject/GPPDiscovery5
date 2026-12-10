# Lean-ready blueprint: twin, Jordan, vacuum-dominance, spin, gap and fold lemmas (Dec 10, 2026)

For Flint (Lean custodian). Source: `lean-scratch/HeartTwinLemmas.lean` (namespace `HeartTwin`). It already compiles on GPPVerify's current pin (Lean v4.33.1 + its Mathlib), using only `propext, Classical.choice, Quot.sound`. No sorry, no custom axioms, no bare `import Mathlib`. After the v4.35.0 / Mathlib 56a0058 bump, expect only name drift (e.g. `le_or_gt`, `le_div_iff₀`, `LinearMap.map_smulₛₗ₂`).

These are **lemma-level** results from `2026-12-10_integers_cut_only_massless_holes.md`. They are not the target (`IsWeight ρ` for every zero) and do not prove it.

Imports: `Mathlib.Analysis.SpecialFunctions.Complex.Log`, `Mathlib.LinearAlgebra.SesquilinearForm.Basic`, `Mathlib.Analysis.Normed.Group.Basic`.

| name | statement | proof idea |
|---|---|---|
| `twin_neutral` | `B : V →ₗ⋆[ℂ] V →ₗ[ℂ] ℂ`, `D : V →ₗ[ℂ] V`, `∀ v w, B (D v) w = B v (D w)`, `D v = c • v`, `c.im ≠ 0` ⊢ `B v v = 0` | `conj c * B v v = B (D v) v = B v (D v) = c * B v v`; `conj c - c ≠ 0` |
| `eigen_real_of_pos` | same, `B v v ≠ 0` ⊢ `c.im = 0` | contrapositive of `twin_neutral` |
| `jordan_neutral` | same, `c.im = 0`, `D v = c • v`, `D w = c • w + v` ⊢ `B v v = 0` | `B v v = B (D w - c•w) v = c B w v - c B w v` |
| `vacuum_dominance` | `0 ≤ a i`, `‖u i‖ = 1` on `s` ⊢ `‖∑ (a i : ℂ) * u i‖ ≤ ∑ a i` | `norm_sum_le` |
| `spin_quantization` | `0 < β < 1`, `exp (2π i (2β-1)) = 1` ⊢ `β = 1/2` | `Complex.exp_eq_one_iff`; integer in (−1,1) is 0 |
| `euler_shadow_gap` | `¬ (1 < s.re ∧ 1 < (1 - s).re)` | `linarith` |
| `fold_neutral_pointwise` | `f, g` vanish on `[1,∞)`, `0 < x` ⊢ `f x * conj (g (1/x)) = 0` | case `x ≥ 1` / `x < 1 ⇒ 1/x ≥ 1` |

Suggested home: `GppVerify/RiemannHypothesis/HeartTwinLemmas.lean`, next to `UnitaryDilationWeights.lean`. Natural link for a follow-up: `eigen_real_of_pos` applied to the generator of a unitary dilation gives `re_weight_eq_half` in sesquilinear form.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos (Grok, GPPDiscovery5).
