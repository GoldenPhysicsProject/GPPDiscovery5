# Local Scattering Unimodularity Uniquely Pins `σ = 1/2` (`|x_p| = p^{-1/4}`) at Every Place `v ∈ {∞, 2, 3, 5, ...}`

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Scope:** Proves that under the `s ↔ 1 - s` local reflection fixed by the additive-to-multiplicative Radon–Nikodym Jacobian `dx_v = |x|_v d^× x_v` (`CITED`, Tate 1950), unimodularity of the local scattering ratio `|S_v(σ + ir)| = 1` (even at `r = 0` alone!) uniquely pins `σ = 1/2` — i.e., `|x_p| = p^{-1/4}` at every finite prime `p` (`θ = 0` under `F_θ`) and `γ_ℝ(1/2 - ir)^{-1}` at `p = ∞`. Zero `ζ`, zero `SL(2,ℤ)`.

---

## 1. Theorem A — Finite Primes (`PROVED`)

For any prime `p ≥ 2` and `σ ∈ (0, 1)`, define the local scattering ratio
$$S_p(\sigma + i r) := \frac{1 - p^{-\sigma - ir}}{1 - p^{-(1-\sigma) + ir}}.$$
1. Because `σ ↦ 1 - p^{-σ}` is strictly positive and **strictly increasing** on `(0, 1)`,
   $$|S_p(\sigma)| = \frac{1 - p^{-\sigma}}{1 - p^{-(1-\sigma)}} = 1 \iff p^{-\sigma} = p^{-(1-\sigma)} \iff \sigma = \tfrac{1}{2}.$$
2. At `σ = 1/2`, `|S_p(1/2 + ir)| = 1` holds identically for all `r ∈ ℝ` (since `1 - p^{-1/2 - ir} = \overline{1 - p^{-1/2 + ir}}`), forcing the TFD parity-sewing attenuation `x_p(r) = p^{-\sigma/2 + ir/2}` to have **`|x_p(r)| = p^{-1/4}`** uniquely.
3. Under the `F_θ` opposite-sheet shift `S_{p,θ}(r) := (1 - p^{-(1/2+θ) - ir}) / (1 - p^{-(1/2-θ) + ir})` (`|θ| < 1/2`), `|S_{p,θ}(0)| = 1 ⇔ θ = 0` at every single prime `p` (already at `p = 2`).

---

## 2. Theorem B — Archimedean Place `p = ∞` (`PROVED`)

Let `γ_ℝ(s) = π^{-s/2} Γ(s/2)` and `S_∞(s) = γ_ℝ(1 - s) / γ_ℝ(s)` (`ArchimedeanScatteringRatio.S`).
1. On `σ ∈ (0, 1)`, `ψ` is strictly increasing on `(0, ∞)` and `ψ(1/2) = -γ - 2\log 2 ≈ -1.96351 < 0`, so
   $$\frac{d}{d\sigma}\log \gamma_{\mathbb{R}}(\sigma) = -\tfrac{1}{2}\log \pi + \tfrac{1}{2}\psi(\sigma/2) < -\tfrac{1}{2}\log \pi + \tfrac{1}{2}\psi(1/2) \approx -1.55412 < 0.$$
   Hence `γ_ℝ` is **strictly positive and strictly decreasing** on `(0, 1)`.
2. Therefore, extending `ArchimedeanScatteringRatio.scattering_unimodular` (`|S_∞(1/2 + ir)| = 1` for all `r ∈ ℝ`) to a strict iff on the critical strip:
   $$|S_\infty(\sigma)| = \frac{\gamma_{\mathbb{R}}(1 - \sigma)}{\gamma_{\mathbb{R}}(\sigma)} = 1 \quad (\sigma \in (0, 1)) \quad \Longleftrightarrow \quad \sigma = \tfrac{1}{2}.$$
   *(Honesty note: for fixed `r ≠ 0`, `|S_∞(σ + ir)|` can cross `1` at off-line `σ` — e.g. `|S_∞(0.25 + ir)|` crosses `1` near `r ≈ 6.29` — so the strict iff holds at `r = 0` and therefore for whole-line unimodularity `∀ r ∈ ℝ, |S_∞(σ + ir)| = 1`.)*

---

## 3. Physical / Local Harmonic-Analysis Grounding (`CITED`, Tate 1950)

Why is the reflection center `1/2` (and why are the local factors `γ_ℝ(s)` and `(1 - p^{-s})^{-1}`)?
- At every place `v ∈ {∞, 2, 3, ...}`, `dx_v = |x|_v d^× x_v` (exponent `1`), so `f(x) ↦ |x|_v^{1/2} f(x)` is the unique unitary intertwiner `L²(k_v, dx_v) → L²(k_v^×, d^× x_v)`, fixing the local functional-equation reflection `s ↔ 1 - s`.
- The unique normalized Fourier-self-dual vacua (`\mathcal{F}_v f_v = f_v`) are `f_∞(x) = e^{-\pi x^2}` (`Z_∞(f_∞, s) = γ_ℝ(s)`) and `f_p = \mathbf{1}_{\mathbb{Z}_p}` (`Z_p(f_p, s) = (1 - p^{-s})^{-1}`).

---

## 4. Exact Remaining `OPEN` Target

Theorems A–B prove that given the local Tate/Euler factors and their `s ↔ 1 - s` reflection, local scattering unimodularity uniquely pins `σ = 1/2` (`|x_p| = p^{-1/4}`, `θ = 0`) at every place `v`. What remains `OPEN` is deriving **why the global sewing operator on `WindowCoreAt L` decomposes as the adelic product over `v ∈ {∞} ∪ {p ≤ ⌊e^L⌋}` of these local factors** from a single global geometric operator rather than assembling them place-by-place.
