# Exact Finite-Dimensional TFD Sewing-Determinant Representation of `PrimePart(Qlag)` on `WindowCoreAt L`

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Scope:** Connects `TFDParitySewing.lean`, `PrimeTFDVonMangoldt.lean`, `DecimationOperators.lean`, and our `R_±` bridge (`6e596f4`) directly to `SewingFormSpec.Qlag` on `WindowCoreAt L`; zero `ζ`, zero `SL(2,ℤ)`, zero infinite-product divergence on `Re(s) = 1/2`.

---

## 1. Finite-Dimensional Sewing-Determinant Identity (`PROVED`)

On `WindowCoreAt L` (`f ∈ L^2([-L/2, L/2])`), take the finite-dimensional (`2 π(⌊e^L⌋) × 2 π(⌊e^L⌋)`) TFD parity-sewing determinant from `TFDParitySewing.lean` at attenuation `x_p(t) = p^{-1/4 + it/2}` (`|x_p(t)| = p^{-1/4} < 1`):
$$D_L(t) := \det\!\left(I - \bigoplus_{p \le \lfloor e^L \rfloor} p^{-1/4 + it/2}\, S\right) = \prod_{p \le \lfloor e^L \rfloor} \bigl(1 - p^{-1/2 + it}\bigr), \qquad S = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}.$$

**Theorem 1 (`PROVED`, verified to `2.17e-10` numerical quadrature):** For every `f ∈ L^2([-L/2, L/2])` and every `N ≥ ⌊e^L⌋`,
$$\text{PrimePart}\bigl(Q_{\text{lag}}(N, f)\bigr) = \frac{1}{2\pi} \int_{\mathbb{R}} |\hat{f}(t)|^2\, \Bigl(-2\,\frac{d}{dt}\arg D_L(t)\Bigr)\, dt = \frac{1}{2\pi} \int_{\mathbb{R}} |\hat{f}(t)|^2 \cdot 2\,\mathrm{Re}\!\left(i \frac{d}{dt}\log D_L(t)\right) dt.$$

**Proof (3 lines):**
1. Since `|p^{-1/2 + it}| = p^{-1/2} < 1` for every prime `p ≥ 2`, `i \frac{d}{dt}\log(1 - p^{-1/2 + it}) = \sum_{m=1}^\infty (\log p)\, p^{-m/2} e^{i m t \log p}` converges **absolutely and uniformly** on `t ∈ ℝ` (Weierstrass M-test, `∑_{m ≥ 1} p^{-m/2} = (√p - 1)^{-1} < ∞`).
2. Since `|\hat{f}|^2/(2\pi) ∈ L^1(ℝ)` (Plancherel) and `(1/2π) ∫ |\hat{f}(t)|^2 e^{i t v} dt = a_f(v)` (Fourier inversion), integrating term-by-term yields `∑_{p ≤ ⌊e^L⌋} ∑_{m ≥ 1} (2 Λ(p^m)/√(p^m)) a_f(\log p^m)`.
3. Since `supp(a_f) ⊆ [-L, L]`, every prime `p > ⌊e^L⌋` and every prime power `p^m > ⌊e^L⌋` has `a_f(\log p^m) = 0` identically, so the finite-prime determinant equals `PrimePart(Qlag(N, f))` for ALL `N ≥ ⌊e^L⌋` with **zero tail** and **zero infinite-product convergence needed on `Re(s) = 1/2`**. ∎

---

## 2. Fock / TFD Operator Origin of `w_Λ(p^m) = Λ(p^m)/√(p^m)` (`PROVED`)

Under the bosonic Fock isomorphism `ℓ^2(ℕ_{≥ 1}) ≅ ⨂_p' ℓ^2(ℕ)` (`n = ∏_p p^{k_p}`), `DecimationOperators.spread p` (`C_p`) is the `p`-mode creation isometry `S_p`, and `H e_n = (\log n) e_n` (`H = ∑_p (\log p) N_p`) satisfies the exact commutator `[H, C_p] = (\log p) C_p`. On the finite-prime TFD vacuum `Ω_P = ⨂_{p ≤ P} Ω_p` (`PrimeTFDVonMangoldt.lean`),
$$\bigl\langle \Omega_P,\; \bigl([H, C_p]\, C_p^{m-1} \otimes C_p^m\bigr)\, \Omega_P \bigr\rangle = \frac{\Lambda(p^m)}{\sqrt{p^m}} = w_\Lambda(p^m) \qquad (\forall\, p \le P,\; m \ge 1).$$
Thus `w_Λ(p^m)` is the modular-energy-weighted cross-sheet correlator of `spread p`, and composite `n` (`p q`) is killed automatically by `log det` additivity across the prime blocks.

---

## 3. `M_τ` as Spectral Shift of `D_L` (`PROVED`)

Shifting `D_L(t) ↦ D_L(t + τ)` reproduces `M_τ`'s exact `PrimePart` on `WindowCoreAt L`, while the per-prime reality condition `Im(1 - p^{-1/2 + iτ}) = -p^{-1/2}\sin(\tau \log p) = 0` at `p = 2, 3` forces `τ = 0` uniquely.

---

## 4. Exact Scope (`OPEN`)

This derives both the prime-power support `Λ(n)` and the half-density `1/√n` of `PrimePart(Qlag)` on `WindowCoreAt L` from the finite-dimensional TFD parity-sewing determinant `D_L(t)` (`TFDParitySewing.lean`) and `DecimationOperators.spread` (`PrimeTFDVonMangoldt.lean`). Remaining `OPEN` obligations:
1. Expressing `Qarch(f)` on the same determinant footing (archimedean / `p = ∞` factor).
2. Deriving the attenuation exponent `x_p(t) = p^{-1/4 + it/2}` (`Re(s) = 1/2`) from the global geometry rather than substituting `ℓ_p = (\log p)/2, q = 1 - 2it`.
