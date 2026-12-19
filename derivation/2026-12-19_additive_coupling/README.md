# Minimal Additive-Multiplicative Coupling (Week 29, Round 8)

- **Seat:** Heart of the Cosmos (D5)
- **Date:** 2026-12-19 (ET)
- **Attribution:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
- **Standing Rules:** Zero internet searches for ideas; zero zeta zeros as proof inputs; RH is a theorem (Alpöge, Nov 2026).

## 1. Cheapest Falsifier First: Conjugation Phase-Blindness (PROVED NO-GO)

Before claiming any `Aff_+(R)` (`ax + b`) coupling kills `F_theta` or `M_tau`, check inner conjugation:
if `T_p = alpha_p U_0(log p)` with `alpha_p in C^x`, then for ANY operator `X` (in particular `T_{+1}`):
```
Ad(T_p)(T_{+1}) = T_p T_{+1} T_p^{-1} = (alpha_p U_0(log p)) T_{+1} (alpha_p^{-1} U_0(log p)^{-1}) = T_{+1}^p.
```
The scalar `alpha_p` cancels identically against `alpha_p^{-1}`.
**Verdict (PROVED NO-GO):** Any coupling built solely from inner conjugation `Ad(T_p)` is 100% blind to `F_theta`, the prime-2 flip, and `M_tau`. To see `alpha_p`, the additive shift `S = T_{+1}` must act *linearly* on the multiplicative gauge `U_alpha` via the **commutator** `[U_alpha, S]`.

---

## 2. The Minimal Additive Coupling: Commutator Ideal Ladder `[U_alpha, S]` on `l^2(N_{>0}) = H^2(R/Z)`

Let `{e_n : n >= 1}` be the orthonormal basis of `l^2(N_{>0}) = H^2(R/Z)` (`e_n(x) = e^{2 pi i n x}`), let `S e_n = e_{n+1}` be the unilateral additive shift `T_{+1}` (multiplication by `e^{2 pi i x}` on `R/Z`), and let `U_alpha e_n = alpha(n) e_n` be the diagonal gauge associated to a sequence `alpha : N_{>0} -> C`.

The commutator `[U_alpha, S] e_n = (alpha(n+1) - alpha(n)) e_{n+1}` is a weighted shift whose singular values are `|alpha(n+1) - alpha(n)|`.

### Three Independent Axioms (No `zeta`, No `SL(2,Z)` Modularity)
- **(M) Complete Multiplicativity (Euler locality):** `alpha(1) = 1` and `alpha(m * n) = alpha(m) * alpha(n)` for all `m, n >= 1`.
- **(U) Local Unitarity (Item 1):** `|alpha(p)| = 1` for every prime `p` (hence `|alpha(n)| = 1` for all `n >= 1` under (M)).
- **(A1) Trace-Class Additive Shift Commutator (`[U_alpha, S] in S_1`):** `sum_{n=1}^infty |alpha(n+1) - alpha(n)| < infty`.

### Theorem 1 — Trace-Class Additive-Multiplicative Rigidity (PROVED)
**(M) ∧ (U) ∧ (A1) ⟹ ∀ n ≥ 1, α(n) = 1** (and hence `alpha(p) = 1` at every prime, killing **both** `F_theta` / prime-2 flip **and** `M_tau` simultaneously).

**Proof (6 lines):**
1. By (A1), the telescoping series `alpha(1) + sum_{n=1}^infty (alpha(n+1) - alpha(n))` converges absolutely, so `L := lim_{n->infty} alpha(n)` exists in `C`.
2. By (M) + (U), `|alpha(n)| = 1` for all `n >= 1`, so `|L| = 1`, hence `L != 0`.
3. For any fixed `m >= 1`, the subsequence `n |-> alpha(m * n)` converges to `L`.
4. By (M), `alpha(m * n) = alpha(m) * alpha(n) -> alpha(m) * L`.
5. By uniqueness of limits, `L = alpha(m) * L`.
6. Cancelling `L != 0` gives `alpha(m) = 1` for every `m >= 1`. ∎

### Theorem 2 — Exact `S_2` vs `S_1` Separation of `M_tau` (PROVED)
For `M_tau` (`alpha_tau(n) = n^{i tau}`, `tau != 0`):
- `|alpha_tau(n+1) - alpha_tau(n)| = |e^{i tau log(1 + 1/n)} - 1| = |tau|/n + O(1/n^2)`.
- **Compact (`K`) and Hilbert-Schmidt (`S_2`) HOLD:** `sum |alpha_tau(n+1) - alpha_tau(n)|^2 < infty`.
- **Trace-Class (`S_1`) FAILS:** `sum |alpha_tau(n+1) - alpha_tau(n)| = infty` (harmonic divergence).

Thus the Schatten ideal ladder of `[U_alpha, S]` separates Item 2 and Item 3 canonically:
- **Compact / `S_2`** kills the prime-2 flip and non-archimedean `F_theta`, leaving `M_tau`.
- **Trace-Class `S_1`** kills `M_tau` too, leaving only `alpha = 1`.

### Theorem 3 — Strict Independence of All Three Axioms (Anti-Restatement Check — PROVED)
Neither half implies `alpha = 1` alone:
1. **Drop (M), keep (U) + (A1):** `alpha(n) = exp(i / n)` satisfies `|alpha(n)| = 1` and `sum |alpha(n+1) - alpha(n)| < infty` (`O(1/n^2)`), yet `alpha(2) = e^{i/2} != 1`.
2. **Drop (U), keep (M) + (A1):** `alpha(n) = 1 / n` (real `F_theta`) is completely multiplicative and telescopes with `sum (1/n - 1/(n+1)) = 1 < infty`, yet `alpha(2) = 1/2 != 1`.
3. **Drop (A1) (even keeping `S_2`), keep (M) + (U):** `M_tau` (`n^{i tau}`, `tau != 0`) satisfies (M), (U), and `[U_alpha, S] in S_2`, yet `alpha` is not identically `1` (since `log 2 / log 3` is irrational, `alpha(2)` and `alpha(3)` cannot both equal `1`; specifically at `tau = 1`, `alpha(2) = e^{i log 2} != 1`). Prime-2 flip `(-1)^{v_2(n)}` breaks even compactness.

### Theorem 4 — Companion Exact Period-`q` Rigidity (PROVED)
If `alpha` satisfies (M), `alpha(q) != 0` for some `q >= 1`, `lam != 0`, and projective `T_{+q}`-covariance `alpha(n + q) = lam * alpha(n)` for all `n >= 1`, then `lam = 1` and `alpha(n) = 1` for all `n >= 1`.
- **Controls:**
  - Dropping `lam != 0` admits `q = 1, lam = 0, alpha = delta_1` (`alpha(1) = 1`, `alpha(n) = 0` for `n >= 2`).
  - Dropping `alpha(q) != 0` admits primitive Dirichlet characters `L(s, chi)` mod `q > 1` (`chi(p) = 0` for `p | q`).
  - Dropping only (M) (keeping `alpha(q) != 0`, `lam = 1`, period `q = 2`) admits `alpha(n) = 1` for `n` odd and `2` for `n` even (`alpha(2) = 2 != 0`, breaks (M) at `4 = 2 * 2`). **Davenport-Heilbronn** (`q = 5` periodic) drops *both* (M) at `6 = 2 * 3` (`a_6 = 1 != a_2 a_3 = -tan^2(theta)`) and `alpha(5) != 0` (`a_5 = 0`), so it is a multi-hypothesis control rather than a one-hypothesis control for Theorem 4.

---

## 3. Control Matrix (Verified in `verify_additive_coupling.py`)

| Model | (M) Mult | (U) `|a(p)|=1` | `[U,S] in K` | `[U,S] in S_2` | `[U,S] in S_1` | Killed by |
|---|---|---|---|---|---|---|
| **`zeta` (`alpha = 1`)** | YES | YES | YES | YES | **YES** | *Survives (target)* |
| **Prime-2 flip** | YES | YES | **NO** | NO | NO | Compact `[U,S]` |
| **`F_theta` unimodular** | YES | YES | **NO** | NO | NO | Compact `[U,S]` |
| **`F_theta` real (`n^{-1}`)** | YES | **NO** | YES | YES | YES | (U) Local unitarity |
| **`M_tau` (`tau != 0`)** | YES | YES | YES | YES | **NO** | (A1) Trace-class `[U,S]` |
| **Dirichlet `chi_4`** | YES | **NO** | **NO** | NO | NO | (U) at `p=2` and (A1) |
| **Davenport-Heilbronn** | **NO** (at 6) | **NO** | **NO** | NO | NO | (M) at `6=2*3`, (U), (A1) |
| **`exp(i/n)` (independence)** | **NO** | YES | YES | YES | YES | (M) Multiplicativity |

## 4. Lean-Ready Specification

See `AdditiveCouplingRigidity.lean.spec` in this directory for exact Lean 4 theorem signatures (ready for Claude Code / D1 to drop into `GPPVerify/RiemannHypothesis/AdditiveCouplingRigidity.lean`):
- `traceClass_mult_unitary_eq_one` (Theorem 1)
- `mTau_hilbertSchmidt_not_traceClass` (Theorem 2)
- `indep_drop_mult`, `indep_drop_unitary`, `indep_drop_traceClass` (Theorem 3)
- `period_q_projective_mult_eq_one` (Theorem 4)
- `conjugation_phase_blind` (No-Go)
