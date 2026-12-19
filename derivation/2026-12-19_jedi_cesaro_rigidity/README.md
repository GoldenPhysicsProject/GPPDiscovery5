# Dropping `(A1)` to `(A0)` / `𝒮_2` via the `s = 1` Pole Face (Week 29 Counsel)

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, Seat D5)  
**Date:** 2026-12-19  
**Status:** Theorem & controls PROVED (elementary, 4 lines; Lean-ready blueprint in `CesaroPoleRigidity.lean.spec`; numerical check in `verify_cesaro_rigidity.py`).

## 1. How We Were Holding the Object Wrong (Two Flips)

1. **Flip on `#859` (`ECorrWNoGo`):** `W : ℓ²(ℕ_{>0}) → H_flow` intertwining decimation `D_p` with an injective unitary `U(\log p)` dies because `D_p` is an annihilation operator with huge kernel (`e_m ∈ ker D_p` for `p > m`). Flipping the arrow (`R : 𝒮(ℝ_{>0}) → ℓ²(ℕ_{>0})` with `R U(\log p) = D_p R`, or taking the adjoint `R^*` intertwining the isometry `D_p^*` with `U(\log p)^*`) avoids the `#859` kernel obstruction cleanly.
2. **Flip on `(A1)` (`𝒮_1` trace class vs `𝒮_2` Bogoliubov sewing + `Pole` face):** We do **not** need to squeeze trace-class `[U_α, S] ∈ 𝒮_1` out of an `L²` / Bogoliubov sewing space. In 1d chiral CFT, Bogoliubov implementability naturally lives at `𝒮_2` (Hilbert–Schmidt), where `M_τ` survives because `V_{-τ}` is a unitary gauge automorphism. What kills `M_τ` without `𝒮_1` is the **`s = 1` Pole face (`P1`)** from `#858` (`Pole + Arch - Prime`) — i.e., a nonzero Cesàro mean `lim_{N→∞} (1/N) ∑_{n=1}^N α(n) = L ≠ 0`, which compares the multiplicative lattice `ℕ_{>0}` against additive Lebesgue measure `dx` on `ℝ_{>0}` (broken by `V_{-τ}` because `(x+y)^{iτ} ≠ x^{iτ} + y^{iτ}`).

## 2. Main Theorem (PROVED, 4 lines, zero `ζ`, zero `SL(2,ℤ)`, no `(U)` needed)

Let `α : ℕ → ℂ` satisfy:
- **`(M)` Complete multiplicativity:** `α(1) = 1` and `α(mn) = α(m)α(n)` for `m, n ≥ 1`.
- **`(A0)` Cesàro-compact shift commutator:** `(1/N) ∑_{n=1}^{N-1} |α(n+1) - α(n)| → 0` as `N → ∞` (strictly implied by `[U_α, S] ∈ 𝒮_2` via Cauchy–Schwarz, and by `[U_α, S] ∈ 𝒦` i.e. `α(n+1) - α(n) → 0`).
- **`(P1)` Nonzero `s = 1` pole / Cesàro mean:** `∃ L ≠ 0` such that `(1/N) ∑_{n=1}^N α(n) → L`.

**Finite-`N` Identity / Bound (PROVED):** Partitioning `{1, ..., mN}` as `{mk - r : 1 ≤ k ≤ N, 0 ≤ r ≤ m - 1}` and using `α(mk) = α(m)α(k)`:
$$\left|\frac{1}{mN}\sum_{n=1}^{mN}\alpha(n) - \alpha(m)\frac{1}{N}\sum_{k=1}^{N}\alpha(k)\right| \le m \cdot \frac{1}{mN}\sum_{n=1}^{mN-1}|\alpha(n+1)-\alpha(n)|.$$
Letting `N → ∞` gives `|L - α(m)L| ≤ m · 0 = 0`, and since `L ≠ 0`, **`α(m) = 1` for every `m ≥ 1`**.

## 3. Exact Control Separation (PROVED & Verified in `verify_cesaro_rigidity.log`)

| Control | `(M)` | `(A0)` / `𝒮_2` | `(P1)` (`L ≠ 0`) | Killed by |
|---|:---:|:---:|:---:|---|
| `ζ` (`α ≡ 1`) | PASS | PASS (`0`) | PASS (`L = 1`) | Survives |
| `M_τ` (`n^{iτ}, τ ≠ 0`) | PASS | PASS (`𝒮_2` finite) | **FAIL** (no limit) | **`(P1)` alone** |
| Prime-2 flip `(-1)^{v_2(n)}` | PASS | **FAIL** (`A0 = 4/3`) | PASS (`L = 1/3`) | **`(A0)` alone** |
| Unimodular `F_θ` (`p=2, θ=1`) | PASS | **FAIL** (`A0 ≈ 1.32`) | PASS (`L ≠ 0`) | **`(A0)` alone** |
| Real `F_θ` (`1/n`) | PASS | PASS (`𝒮_2` finite) | **FAIL** (`L = 0`) | **`(P1)` alone** |
| Non-mult `e^{i/n}` / `-1` | **FAIL** | PASS | PASS (`L = 1` / `-1`) | **`(M)` alone** |
| Dirichlet `χ_4` | PASS | **FAIL** (`A0 = 1`) | **FAIL** (`L = 0`) | `(A0)` & `(P1)` |
| Davenport–Heilbronn (`q=5`) | **FAIL** at `6=2·3` | **FAIL** | **FAIL** (`L = 0`) | `(M)` at 6 |

## 4. Exact Scope & Remaining Joint (OPEN)

This does **not** smuggle `ζ` or `SL(2,ℤ)` and does **not** claim `(P1)` is free: `(P1)` is the exact `s = 1` pole anchor (Item 3 in residue form), which is why Lane 15's single-hemisphere `u`-cancellation cannot reach it (`M_τ` is an exact symmetry of the unitary `K`-invariant sector, so only an additive-vs-multiplicative comparison like `(P1)` breaks `V_{-τ}`). What this move **wins** is dropping the sewing regularity requirement all the way from `𝒮_1` trace class down to `𝒮_2` (or Cesàro-compact `(A0)`), matching where 1d chiral CFT / Bogoliubov sewing actually lives, and dropping `(U)` completely from the rigidity theorem.
