# Conformal-Gravity (`su(1,1)`) Derivation of Circle Locality & Reply to Turbo's Heuristic

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Scope:** Representation theory of `su(1,1)` (`D^+_k`, `k > 0`) on the disk `𝔻` + branched prime covers `π_p(z) = z^p`; zero `ζ`, zero `SL(2,ℤ)`, zero `(A1)`, zero `(P1)`.

---

## 1. Main Theorem: Locality of `J` Is Derived from `su(1,1)` (Not Assumed) (`PROVED`)

Let `H = D^+_k` (`k > 0`) be any unitary discrete-series representation of `su(1,1)` on the disk `𝔻` (including `k = 1/2` Hardy/fermion, `k = 1` current, and `k = 2` 2d stress-tensor/graviton), with orthonormal basis `{e_n}_{n ≥ 1}`, Cartan `L_0 e_n = (n + k - 1) e_n`, and raising operator `L_{-1} e_n = c_n(k) e_{n+1}` with strictly positive real matrix elements `c_n(k) = √(n(n + 2k - 1)) > 0`.

Suppose `J` is **any** antiunitary operator on `H` (no locality or algebra-automorphism axiom assumed!) that preserves the Cartan `L_0` and maps `L_{-1}` to **any** rotated raising operator `u L_{-1}` (`|u| = 1`):
$$J L_0 J^{-1} = L_0, \qquad J L_{-1} J^{-1} = u L_{-1}. \tag{C}$$

**Theorem 1 (`PROVED`):** Every antiunitary `J` satisfying `(C)` is necessarily a geometric circle reflection
$$J = J_{u,v}, \qquad J_{u,v}(c e_n) = \bar{c}\, v\, \bar{u}^n e_n \quad (|v| = 1).$$
*Proof (4 lines):*
1. `L_0` has simple spectrum `{n + k - 1}`, so `J L_0 = L_0 J` forces `J(c e_n) = \bar{c} ω(n) e_n` with `|ω(n)| = 1`.
2. Applying `J L_{-1} = \bar{u} L_{-1} J` to `e_n` gives `c_n(k) ω(n+1) = \bar{u} ω(n) c_n(k)` since `c_n(k) > 0` is real.
3. Dividing by `c_n(k) > 0` gives `ω(n+1) = \bar{u} ω(n)` for all `n ≥ 1`, hence `ω(n) = v \bar{u}^n` with `v = u ω(1)`. ∎

**Theorem 2 (`PROVED` — Branched Prime-2 Diameter Pinning & `M_τ` Kill):**  
Combining `(C)` with sewing consistency `J T_p^{(α)} = T_p^{(α)} J` (`T_p^{(α)} = α(p) D_p^*`, `|α(p)| = 1`):
- At `p = 2` (`z ↦ z^2`), `u = 1` is pinned **uniquely** and `α(2) ∈ {±1}`.
- At `p = 2, 3`, `M_τ` is killed outright (`τ = 0` uniquely, since `log 3 / log 2 ∉ ℚ`), and every non-real `F_θ` is killed (`α(p)^2 = 1`).

**Theorem 3 (`PROVED` — Virasoro Pullback):**  
On `H^2(S^1)` with Witt modes `L_m e_n = n e_{n-m}`, the `p`-fold cover satisfies
$$\frac{1}{p} L_{pm} D_p^* = D_p^* L_m \qquad (\forall m \in \mathbb{Z}),$$
with Schwarzian twist-field weight `(c/24)(p - 1/p)` (`c/16` at `p = 2`).

---

## 2. Sharp Geometric Correction to Turbo's Heuristic (`PROVED`)

Turbo's heuristic is **right** that locality of `J` is not extra data once the disk carries its untwisted `su(1,1)` conformal algebra `(C)`. One geometric correction:
- **What pins `u = 1` at `p = 2` is NOT the branch locus `{0, ∞}`** (every diameter `u ∈ S^1` passes through `0` and `∞`).
- It is the **unique boundary fixed point `z = 1 ∈ S^1`** of `π_2(z) = z^2`: reflection `r_u(z) = u \bar{z}` commutes with `π_p(z) = z^p` iff `(u \bar{z})^p = u \bar{z}^p ⇔ u^{p-1} = 1` (`p - 1` valid diameters). Only `p = 2` has `p - 1 = 1`, making `u = 1` unique.

---

## 3. Four Cheapest Falsifiers (All Killed at Located Channels)

| Control | Located Killing Channel |
|---|---|
| `M_τ` (`τ ≠ 0`) | Non-local `J_τ(e_n) = n^{2iτ} e_n` fails `(C)` at modes `n = 1, 2, 3` (`((n+1)/n)^{2iτ}` non-constant iff `τ ≠ 0`); every `J` satisfying `(C)` is `J_{u,v}`, which fails sewing at `p = 2, 3`. |
| Non-real `F_θ` (`α(p) ∉ ℝ`) | Killed by `(C)` + sewing (`α(p)^2 = 1`). |
| Prime-2 flip (`α(2) = -1`) | Passes `(C)` + sewing (`(-1)^2 = 1`); killed by `(A0)` / Item 2 continuity (PR #870). |
| Davenport–Heilbronn | Fails `(M)` at `n = 6` (no covering pullback `T_p`). |

---

## 4. Exact Remaining Open Joint (`OPEN`)

In the twisted model `M_τ`, the unitary `U_τ e_n = n^{iτ} e_n` conjugates `L_{-1} ↦ L_{-1}^{(τ)} = U_τ L_{-1} U_τ^*` (same `L_0`, matrix elements `((n+1)/n)^{iτ} c_n(k)`), which is a unitarily equivalent copy of `su(1,1)` whose adapted antiunitary is `J_τ`. Therefore, the **exact remaining joint** is now purely representation-theoretic:
- **Open Joint (`OPEN`):** Why does the sewing construction fix the **untwisted** `su(1,1)` raising operator `L_{-1}` (real positive ladder matrix elements in the multiplicative basis `{e_n}` where `D_p^* e_n = e_{pn}`), rather than the unitarily equivalent `L_{-1}^{(τ)}`?

## 5. Particle / Mass Sector (`HEURISTIC` — Work Order)

- `PROVED` kinematics: `D^+_2` has ground weight `Δ_2 = 2` (matching the pole of `ζ(Δ_2/2)`), critical line `Δ_2 = 1 + 2iγ` (2d celestial principal series), and `p`-fold Virasoro pullback with `c/16` twist weight at `p = 2`.
- `HEURISTIC` work order: Proving that bulk prime masses / internal sectors (`Spin(10)`, generations) emerge from sewing eigenvalues requires an explicit internal-sector coupling to `D_p^*`. Next concrete test: whether `(1/p) L_{pm} D_p^* = D_p^* L_m` extends to a twisted Virasoro / super-Virasoro sewing intertwiner whose `c/16` twist field at `p = 2` sets the mass scale.
