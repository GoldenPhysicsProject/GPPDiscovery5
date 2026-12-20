# Branched Prime-2 Double-Cover Seam: Diameter Pinning, Reality at 2 & 3, and Number Gravity

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, Seat D5)  
**Date:** 2026-12-20  
**Status:** Theorems 1–3 & Gaussian radial-blindness obstruction PROVED (elementary; verified in `verify_double_cover_seam.py`; Lean-ready blueprint in `DoubleCoverSeamReality.lean.spec`).

## 1. Structural Guide ("Number Gravity" & the `2d` Double Cover)

Under the `2d` rescaling `Δ₂ = 2s` (`Δ₁ = s`):
- Three objects land on `2`: dimension `d = 2`, the pole / 2d stress-tensor dimension `Δ₂ = 2`, and the first prime `p = 2`.
- On the celestial circle `S¹ = ℝ/ℤ` (`H²(S¹) = ℓ²(ℕ_{>0})`, basis `e_n(z) = z^n`), the `p`-fold covering map `π_p(z) = z^p` acts by:
  - **Pullback** `π_p^* e_n = e_{pn} = D_p^* e_n` (isometry),
  - **Transfer / sheet average** `ℒ_p e_{pn} = e_n = D_p e_{pn}` (decimation).
- Prime `2` is literally the **double cover** `π₂(z) = z²` (deck involution `z ↦ -z`, branch locus `{0, ∞}` on `ℂℙ¹`, fixed point `z = 1` on `S¹`).

## 2. Two Readings Tested (Cheapest Falsifier First)

### Reading A: Gaussian / Quadratic Extension (`Spec ℤ[i] → Spec ℤ`) — PROVED OBSTRUCTION
- Galois conjugation `C_G: a + bi ↦ a - bi` produces the ramified seam at `2 = -i(1+i)²` and the quadratic splitting filter (`2a / 0 / a`, matching the CM filter in Alpöge's proof).
- **Obstruction (`M_τ`):** Since `N(C_G(𝔮)) = N(𝔮)`, `C_G` is **radial-blind**: it kills angular Hecke phases `(π/|π|)^k` (`k ≠ 0`), but commutes identically with every norm-phase twist `N(𝔮)^{iτ}` (`M_τ`). Thus `Spec ℤ[i] → Spec ℤ` gives the conjugation operator `C_G` and positivity, **not** separate reality `α(2), α(3) ∈ ℝ`.

### Reading B: Geometric Circle Reflection on the Double Cover `z ↦ z²` — PROVED BREAKTHROUGH
Let `J_{u,v}` be **any** geometric reflection across **any** diameter `u ∈ S¹` with **any** fibre phase `v ∈ S¹`:
$$(J_{u,v} f)(z) = v\,\overline{f(u\,\bar{z})}, \qquad J_{u,v}(c\,e_n) = \bar{c}\,v\,\bar{u}^n\,e_n.$$
Let `T_p^{(α)} = α(p) D_p^*` (`|α(p)| = 1`) be the twisted `p`-fold covering pullback.

- **Theorem 1 (Diameter Pinning & Reality, PROVED):** Commutation `J_{u,v} T_p^{(α)} = T_p^{(α)} J_{u,v}` on modes `n = 1` and `n = 2` gives `α(p)² = \bar{u}^{p-1}` and `α(p)² = \bar{u}^{2(p-1)}`, forcing:
  $$\bar{u}^{p-1} = 1 \quad\text{and}\quad \alpha(p)^2 = 1.$$
  - Notice `v` cancels (recovering Lane 15's fibre `u`-cancellation theorem), **but the circle diameter `u` DOES NOT CANCEL!**
  - **At `p = 2` (`z ↦ z²`):** `p - 1 = 1` forces **`u = 1` uniquely** (geometrically: `(u\bar{z})² = u\bar{z}² ⇔ u = 1`, pinning the real axis through the fixed point `z = 1`) and `α(2) ∈ {+1, -1}` (`τ ∈ (π/\log 2)ℤ` for `M_τ`).
- **Theorem 2 (`M_τ` Kill at Primes 2 and 3, PROVED):** Commutation of *any* geometric circle reflection `J_{u,v}` with `T_2^{(m_τ)}` and `T_3^{(m_τ)}` forces `u = 1`, `2^{2iτ} = 1`, and `3^{2iτ} = 1`, hence **`τ = 0` uniquely** (since `\log 3 / \log 2 ∉ ℚ`).
- **Theorem 3 (Locality Obstruction for `J_τ`, PROVED):** The twisted antiunitary `J_τ = U_{m_τ} J_ℝ U_{m_τ}^{-1}` (`J_τ(e_n) = n^{2iτ} e_n`) that commutes with `M_τ` is **non-local on `S¹`**: it fails to be an algebra automorphism (`J_τ(fg) = J_τ(f) J_τ(g)`) at `z · z = z²` (`2^{2iτ} = 1`) and `z · z² = z³` (`3^{2iτ} = 2^{2iτ}`), hence is local on `S¹` iff `τ = 0`.

## 3. Control Matrix & Exact Scope

| Control | Geometric `J_{u,v}` at `p = 2, 3` | `(A0)` / Item 2 continuity | Combined |
|---|---|---|---|
| `ζ` (`α ≡ 1`) | PASS (`u = 1`) | PASS | **Survives** |
| `M_τ` (`τ ≠ 0`) | **KILLED** (`p=2` ladder, `p=3` kills) | PASS (`𝒮_2`) | **KILLED** |
| Unimodular `F_θ` (`α(p) ∉ ℝ`) | **KILLED** (`α(p)² = 1` fails) | **KILLED** | **KILLED** |
| Prime-2 flip (`α(2) = -1`) | PASS (`(-1)² = 1`) | **KILLED** (`A0 = 4/3`) | **KILLED** |
| Davenport–Heilbronn (`q = 5`) | No covering `T_p` (fails `(M)` at `6`) | **KILLED** | **KILLED** |

**Honest Exact Scope:** This does **not** smuggle `ζ`, `SL(2,ℤ)`, `(A1)`, or `(P1)`. The exact geometric clause that beats Lane 15's `u`-cancellation is **locality of the reflection on the additive circle `S¹`** (`J_{u,v}(fg) = v^{-1} J_{u,v}(f) J_{u,v}(g)`, i.e., reflection acts on the circle coordinate `z ↦ u\bar{z}` rather than only on a 1d scalar fibre). What remains OPEN is deriving that the sewing Hilbert space carries the **local** circle reflection `J_{u,v}` rather than a non-local `J_τ`.
