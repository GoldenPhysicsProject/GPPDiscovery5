import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-!
# Casimir dictionary (Heart, 2026-12-10)

`c = s(1−s)`. Imaginary part of the Casimir, the circle chart `w = s/(1−s)`, the
kissing-disk chart `v = 1/(s−½)`, and the `Cl(K) ≅ ℤ/3` group determinant
(the circulant whose determinant is `ζ_H` at `D = 23`).
-/

namespace HeartCasimir

open Complex

/-- `Im (s(1−s)) = t(1−2σ)`: the two halves of the strip fold onto the two half-planes. -/
theorem casimir_im (σ t : ℝ) :
    ((⟨σ, t⟩ : ℂ) * (1 - ⟨σ, t⟩)).im = t * (1 - 2 * σ) := by
  simp [Complex.mul_im]; ring

/-- Real part: `Re (s(1−s)) = σ(1−σ) + t²`; on the line it is `¼ + t²`. -/
theorem casimir_re (σ t : ℝ) :
    ((⟨σ, t⟩ : ℂ) * (1 - ⟨σ, t⟩)).re = σ * (1 - σ) + t ^ 2 := by
  simp [Complex.mul_re]; ring

/-- Circle chart: with `w = s/(1−s)`, `s(1−s) = w/(1+w)²`. -/
theorem casimir_circle (s : ℂ) (hs : s ≠ 1) :
    s * (1 - s) = (s / (1 - s)) / (1 + s / (1 - s)) ^ 2 := by
  have h : (1 : ℂ) - s ≠ 0 := sub_ne_zero.mpr (Ne.symm hs)
  have h2 : (1 : ℂ) + s / (1 - s) = 1 / (1 - s) := by field_simp; ring
  rw [h2]; field_simp

/-- Kissing-disk chart: with `v = 1/(s−½)`, `s(1−s) = ¼ − 1/v²`; the mirror `v ↦ −v` is invisible. -/
theorem casimir_kissing (s : ℂ) (hs : s ≠ 1 / 2) :
    s * (1 - s) = 1 / 4 - 1 / (1 / (s - 1 / 2)) ^ 2 := by
  have h : s - 1 / 2 ≠ 0 := sub_ne_zero.mpr hs
  field_simp; ring

/-- The `ℤ/3` group determinant: `det [[a,b,b],[b,a,b],[b,b,a]] = (a+2b)(a−b)²`
(trivial channel `ζ_K`, two equal cubic channels `L_K(s,ψ) = L_K(s,ψ̄)`). -/
theorem circulant3_det {R : Type*} [CommRing R] (a b : R) :
    Matrix.det !![a, b, b; b, a, b; b, b, a] = (a + 2 * b) * (a - b) ^ 2 := by
  rw [Matrix.det_fin_three]; simp; ring

end HeartCasimir

#print axioms HeartCasimir.casimir_im
#print axioms HeartCasimir.casimir_re
#print axioms HeartCasimir.casimir_circle
#print axioms HeartCasimir.casimir_kissing
#print axioms HeartCasimir.circulant3_det
