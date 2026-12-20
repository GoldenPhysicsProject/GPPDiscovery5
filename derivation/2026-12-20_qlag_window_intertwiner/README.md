# Exact `Qlag ↔ R_±` Window Bridge: Finite-Support `L^2` Bound & Sheet-Asymmetry Kill of `M_τ`

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Scope:** Connects our concrete two-sheet intertwiner `R_±` (`f4627ab`) directly to `SewingFormSpec.Qlag` and `WindowCoreAt L`; zero `ζ`, zero `SL(2,ℤ)`.

---

## 1. Exact `Qlag` Prime-Part Identity (`PROVED`)

In `SewingFormSpec.lean:76`, the lag face is
$$Q_{\text{lag}}(N, f) = Q_{\text{arch}}(f) - \sum_{n=0}^{N} \frac{\Lambda(n)}{\sqrt{n}}\,\bigl(a_f(\log n) + a_f(-\log n)\bigr),$$
where `a_f` is the even autocorrelation of a real test function `f` (`a_f(-v) = a_f(v)`).

Let `w_{Λ,N}(n) := Λ(n)/√n` for `1 ≤ n ≤ N` (`0` otherwise), and let `R_±(g) := ((g(+\log n))_{n ≥ 1},\; (g(-\log n))_{n ≥ 1})`. Then:

1. **Exact pairing (`PROVED`):**
   $$\text{PrimePart}\bigl(Q_{\text{lag}}(N, f)\bigr) = \Bigl\langle (w_{\Lambda,N},\, w_{\Lambda,N}),\; R_\pm(a_f) \Bigr\rangle_{\ell^2 \oplus \ell^2}.$$
2. **Exact `M_τ` reproduction (`PROVED`):** Twisting `R_±` by `V_τ` (`R_{±,τ} := R_± ∘ V_τ`) produces
   $$\Bigl\langle (w_{\Lambda,N},\, w_{\Lambda,N}),\; R_{\pm,\tau}(a_f) \Bigr\rangle_{\ell^2 \oplus \ell^2} = \sum_{n=1}^{N} \frac{2\Lambda(n)}{\sqrt{n}}\,\cos(\tau \log n)\, a_f(\log n),$$
   reproducing `SewingAdjunctionIndependence.mTau`'s exact prime-power coefficient `cos(k τ log p)` (`n = p^k`) on the nose!
3. **Why `Qlag` is blind to `τ` while `R_{±,τ}` kills `τ ≠ 0` (`PROVED`):**
   - The symmetric sheet-sum `(1 + σ)/2` averages `n^{iτ} + n^{-iτ} = 2\cos(\tau \log n)` (real, even in `τ`).
   - The **antisymmetric sheet-asymmetry channel** `(1 - σ)(R_{±,τ} a_f)_+(n) = 2i\sin(\tau \log n)\, a_f(\log n)` vanishes on fold-even `a_f` at `n = 2, 3` (for any `f` with `a_f(\log 2), a_f(\log 3) ≠ 0`, e.g. a nonzero nonnegative bump in `WindowCoreAt L` with `L > \log 3`) **if and only if `τ = 0`** (`\log 3 / \log 2 ∉ ℚ`).

---

## 2. Zero Unboundedness Obstruction on `WindowCoreAt L` (`PROVED`)

For any `f ∈ L^2([-L/2, L/2])`:
- By Young's inequality (`L^2 * L^2 ↪ C_0`), `a_f` is automatically continuous, supported in `[-L, L]`, with `‖a_f‖_∞ ≤ ‖f‖_{L^2}^2`.
- Therefore `R_±(a_f)` has **exact finite support** `n ≤ ⌊e^L⌋` (`a_f(±\log n) = 0` for `n > ⌊e^L⌋`), landing in the finite-dimensional Hilbert space `ℂ^{⌊e^L⌋} ⊕ ℂ^{⌊e^L⌋} ⊂ ℓ^2 ⊕ ℓ^2` with exact bound
  $$\bigl\| R_\pm(a_f) \bigr\|_{\ell^2 \oplus \ell^2} \le \sqrt{2 \lfloor e^L \rfloor}\, \|f\|_{L^2(\mathbb{R})}^2.$$
- No Sobolev regularity is needed for `Qlag` on `WindowCoreAt L`, and `PrimePart(Qlag(N, f))` is an exact finite-dimensional `ℓ^2 ⊕ ℓ^2` inner product for all `N ≥ ⌊e^L⌋`.

---

## 3. Exact Scope (`OPEN`)

This connects `R_±` directly to `Qlag` on `WindowCoreAt L` and eliminates the `L^2` point-evaluation obstruction for autocorrelations. The remaining analytic obligation is deriving the specific von Mangoldt weight `w_Λ(n) = Λ(n)/√n` (and `Qarch(f)`) from the sewing determinant / operator trace rather than inserting `w_Λ` as the pairing vector.
