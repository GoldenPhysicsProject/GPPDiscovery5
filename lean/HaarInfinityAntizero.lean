import Mathlib

/-!
# Haar's theorem on the multiplicative line: infinity is antizero

Author: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Seat: Heart (D5). Standalone blueprint file (not merged).

Haar's theorem (existence and uniqueness up to scale of a left-invariant regular measure on a
locally compact group) is in Mathlib. This file states the consequences the programme uses,
with no compactness hypothesis, so the non-compact multiplicative line (0, ∞), where 0 and ∞
are the two ends, is covered:

1. `haar_unique_up_to_scale` — any two regular Haar measures differ by a scalar (Haar).
2. `haar_inversion_invariant_noncompact` — on any locally compact abelian group, inversion
   preserves every regular Haar measure (no `CompactSpace`; upgrades the compact-only
   `GppHaar.adelic_haar_self_dual`).
3. `haar_dxx_inversion` — concretely, dx/x on (0, ∞) is fixed by x ↦ 1/x, which swaps the
   two ends 0 and ∞.
4. `haar_dxx_dilation` — dx/x is fixed by every dilation x ↦ b x, b > 0 (in particular b = p).

Scope: measure invariance only. Positivity of the Weil form is NOT a consequence of these
statements (an invariant kernel can be indefinite); see the HaarIdentification entry.
-/

open MeasureTheory MeasureTheory.Measure Set

namespace GppHaarAntizero

section General
variable {G : Type*} [CommGroup G] [TopologicalSpace G] [IsTopologicalGroup G]
  [MeasurableSpace G] [BorelSpace G] [LocallyCompactSpace G]

/-- Haar uniqueness: two regular left-invariant measures differ by a scalar. -/
theorem haar_unique_up_to_scale (μ' μ : Measure G) [IsHaarMeasure μ]
    [IsMulLeftInvariant μ'] [Regular μ] [Regular μ'] :
    μ' = haarScalarFactor μ' μ • μ :=
  isMulLeftInvariant_eq_smul_of_regular μ' μ

/-- Inversion preserves every regular Haar measure on a locally compact abelian group,
compact or not. -/
theorem haar_inversion_invariant_noncompact (μ : Measure G) [IsHaarMeasure μ] [Regular μ] :
    Measure.map (Inv.inv : G → G) μ = μ := by
  have h : μ.inv = μ := Measure.inv_eq_self μ
  rwa [Measure.inv_def] at h

end General

/-- dx/x on (0, ∞) is invariant under inversion x ↦ 1/x (the two ends 0 and ∞ swap). -/
theorem haar_dxx_inversion (g : ℝ → ℝ) :
    ∫ x in Ioi (0:ℝ), g x⁻¹ / x = ∫ x in Ioi (0:ℝ), g x / x := by
  have key := integral_comp_rpow_Ioi (fun y => g y / y) (p := -1) (by norm_num)
  rw [← key]
  refine setIntegral_congr_fun measurableSet_Ioi (fun x hx => ?_)
  have hx0 : (0:ℝ) < x := hx
  simp only [smul_eq_mul, Real.rpow_neg_one]
  rw [show (-1:ℝ) - 1 = -2 by norm_num, Real.rpow_neg hx0.le,
    show (2:ℝ) = ((2:ℕ):ℝ) by norm_num, Real.rpow_natCast]
  field_simp
  norm_num

/-- dx/x on (0, ∞) is invariant under every dilation x ↦ b x with b > 0. -/
theorem haar_dxx_dilation (g : ℝ → ℝ) {b : ℝ} (hb : 0 < b) :
    ∫ x in Ioi (0:ℝ), g (b * x) / x = ∫ x in Ioi (0:ℝ), g x / x := by
  have key := integral_comp_mul_left_Ioi (fun y => g y / y) 0 hb
  simp only [mul_zero, smul_eq_mul] at key
  have h1 : ∫ x in Ioi (0:ℝ), g (b * x) / (b * x) = b⁻¹ * ∫ x in Ioi (0:ℝ), g (b * x) / x := by
    rw [← integral_const_mul]
    refine setIntegral_congr_fun measurableSet_Ioi (fun x hx => ?_)
    have hx0 : (0:ℝ) < x := hx
    field_simp
  rw [h1] at key
  have hb' : b⁻¹ ≠ 0 := inv_ne_zero hb.ne'
  exact mul_left_cancel₀ hb' key

end GppHaarAntizero

#print axioms GppHaarAntizero.haar_inversion_invariant_noncompact
#print axioms GppHaarAntizero.haar_dxx_inversion
#print axioms GppHaarAntizero.haar_dxx_dilation
#print axioms GppHaarAntizero.haar_unique_up_to_scale
