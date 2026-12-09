import Mathlib.Analysis.SpecialFunctions.Complex.Log

/-- Daniel: celestial Δ (d = 2) and Riemann's s (d = 1) are the same thing, Δ = 2s. -/
theorem celestial_eq_riemann (s : ℂ) :
    -- the shadows match: Δ ↦ 2 − Δ is exactly s ↦ 1 − s
    (2 - 2 * s = 2 * (1 - s)) ∧
    -- the lines match: Re Δ = 1 exactly when Re s = 1/2
    ((2 * s).re = 1 ↔ s.re = 1 / 2) ∧
    -- on the line, the shadow is the complex conjugate, in both pictures
    (s.re = 1 / 2 → (1 - s = starRingEnd ℂ s ∧ 2 - 2 * s = starRingEnd ℂ (2 * s))) := by
  refine ⟨by ring, ?_, ?_⟩
  · simp only [Complex.re_ofNat, Complex.mul_re, Complex.im_ofNat, zero_mul, sub_zero]
    constructor <;> intro h <;> linarith
  · intro h
    have h1 : 1 - s = starRingEnd ℂ s := by
      apply Complex.ext <;> simp [h] <;> norm_num
    refine ⟨h1, ?_⟩
    rw [map_mul, ← h1]; apply Complex.ext <;> simp <;> ring

#print axioms celestial_eq_riemann
