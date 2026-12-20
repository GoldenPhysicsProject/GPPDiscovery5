# Conformal-Gravity (`su(1,1)`) Derivation of Circle Locality & Reply to Turbo's Heuristic (Corrected)

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Scope:** Representation theory of `su(1,1)` (`D^+_k`, `k > 0`) on the disk `𝔻` + branched prime covers `π_p(z) = z^p`; zero `ζ`, zero `SL(2,ℤ)`, zero `(A1)`, zero `(P1)`.  
**Audit fixes applied per Turbo (`ed19cc4`):** aligned `ω(n+1) = u ω(n)` convention (`ω(n) = v u^n`), corrected `h12`/`h23` Lean hypotheses, marked Virasoro central term `(c/24)(p - 1/p)` as `CITED`, kept `Δ_1 = s` and `Δ_2 = 2s` levels strictly distinct, stated `F_θ` kill in its located real channel, and separated consistency vs discriminating script checks.

---

## 1. Main Theorem: Locality of `J` Is Derived from `su(1,1)` (Not Assumed) (`PROVED`)

Let `H = D^+_k` (`k > 0`) be any unitary discrete-series representation of `su(1,1)` on the disk `𝔻`, with orthonormal basis `{e_n}_{n ≥ 1}`, Cartan `L_0 e_n = (n + k - 1) e_n`, and raising operator `L_{-1} e_n = c_n(k) e_{n+1}` with strictly positive real matrix elements `c_n(k) = √(n(n + 2k - 1)) > 0`.

Suppose `J` is **any** antiunitary operator on `H` (no locality or algebra-automorphism axiom assumed) satisfying
$$J L_0 J^{-1} = L_0, \qquad J L_{-1} J^{-1} = u L_{-1} \quad (|u| = 1). \tag{C}$$

**Theorem 1 (`PROVED`):** Every antiunitary `J` satisfying `(C)` is necessarily a geometric circle reflection
$$J = J_{u,v}, \qquad (J_{u,v} f)(z) = v\,\overline{f(\bar{u}\bar{z})}, \qquad J_{u,v}(c e_n) = \bar{c}\, v\, u^n e_n \quad (|v| = 1).$$
*Proof (4 lines):*
1. `L_0` has simple spectrum `{n + k - 1}`, so `J L_0 = L_0 J` forces `J(c e_n) = \bar{c} ω(n) e_n` (`|ω(n)| = 1`), hence `J^2 = I` (`J^{-1} = J`).
2. Applying `(J L_{-1} J) e_n = u L_{-1} e_n` gives `\overline{ω(n)} ω(n+1) c_n(k) = u c_n(k)` since `c_n(k) > 0` is real.
3. Dividing by `c_n(k) > 0` gives `ω(n+1) = u ω(n)` for all `n ≥ 1`, hence `ω(n) = v u^n` with `v = \bar{u} ω(1)`. ∎

**Theorem 2 (`PROVED` — Branched Prime-2 Diameter Pinning & `M_τ` Kill):**  
Combining `(C)` with sewing consistency `J T_p^{(α)} = T_p^{(α)} J` (`T_p^{(α)} = α(p) D_p^*`, `|α(p)| = 1`):
- On `e_n`, `α(p)^2 = u^{(p-1)n}` for all `n ≥ 1`; comparing `n = 1, 2` gives `u^{p-1} = 1` and `α(p)^2 = 1`.
- At `p = 2` (`z ↦ z^2`), `p - 1 = 1` uniquely pins `u = 1` (boundary fixed point `z = 1 ∈ S^1`, NOT the branch locus `{0, ∞}`) and `α(2) ∈ {±1}`.
- At `p = 2, 3`, `M_τ` is killed outright (`τ = 0` uniquely, since `log 3 / log 2 ∉ ℚ`), and non-real `F_θ` dies in the located real channel `α(p)^2 = 1` at the sewn primes.

**Theorem 3 (`PROVED` — Witt Pullback; Central Term `CITED`):**  
- `PROVED`: On `H^2(S^1)` with Witt modes `L_m e_n = n e_{n-m}`, `(1/p) L_{pm} D_p^* = D_p^* L_m` holds identically for all `m ∈ ℤ`.
- `CITED`: In 2d CFT with central charge `c`, the standard Schwarzian twist-field shift for `z ↦ z^p` is `(c/24)(p - 1/p)` (`c/16` at `p = 2`); this central term is standard literature input, not derived in this filing.

---

## 2. Distinct Levels (`Δ_1 = s` vs `Δ_2 = 2s`)

- `Δ_1 = s` level: zeta pole at `Δ_1 = 1`, zeros at `Δ_1 = 1/2 + iγ`.
- `Δ_2 = 2s` level: zeta pole at `Δ_2 = 2` (matching the ground weight of `D^+_2`), principal-series modes at `Δ_2 = 1 + 2iγ` with soft centre `Δ_2 = 1`. These two levels and the pole address vs principal-series locus remain strictly distinct.
