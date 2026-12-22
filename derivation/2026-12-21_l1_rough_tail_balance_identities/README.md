# Exact \(L_1 = \log p_{M+1} - L\) Rough-Tail Balance Identities (`L^2` and `U`-Weighted)

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `687c340` + `8b01733` + `69d3812` + `7568ff7` + `76df44e` (completed-scattering involution `\mathcal{J}_M`, `\mathbb{Z}`-Poisson rough-integer intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`, Möbius left-tail transfer `\mathcal{T}_M`).  
**Verification script:** `verify_l1_rough_tail_balance.py` (log in `verify_l1_rough_tail_balance.log`; all checks and both falsifiers pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Setup & Exact Notation
Let `\mathcal{D} := \{f \in C_c^3(\mathbb{R}) : \hat{f}(\pm i/2) = 0\}`, let `M \ge 0`, `P_M = \prod_{p \le M} p`, and suppose `f \in \mathcal{D} \cap V_0(2L)` (`\mathrm{supp}(f) \subset [-L, L]`, even or non-even) satisfies the support-separation threshold
$$2L \;<\; \log p_{M+1} \qquad \Longleftrightarrow \qquad L_1 \;:=\; \log p_{M+1} - L \;>\; L.$$
Set `\psi := \mathcal{J}_M f`, and split `\psi` at `u = -L` and `u = L_1`:
$$\psi_- := \psi\,\mathbf{1}_{(-\infty, -L)}, \qquad \psi_{\mathrm{mid}} := \psi\,\mathbf{1}_{[-L, L_1)}, \qquad \psi^{(>)} := \psi\,\mathbf{1}_{[L_1, \infty)}.$$
Recall `(R_M g)(u) = \sum_{\substack{n > 1 \\ \gcd(n, P_M) = 1}} n^{-1/2} g(u + \log n)`, `(R_M^{\log} g)(u) = \sum_{\substack{n > 1 \\ \gcd(n, P_M) = 1}} (\log n)\, n^{-1/2} g(u + \log n)`, `R_M^* J = J R_M`, `(R_M^{\log})^* J = J R_M^{\log}`, and `[U, R_M] = -R_M^{\log}`.

Because `2L < \log p_{M+1}`, the core window `[-L, L]` and the rough-shifted support `\mathrm{supp}(J R_M f) \subset [L_1, \infty)` are strictly disjoint, separated by the dead zone `(L, L_1)`. Moreover, for every `u \ge -L` and every `M`-rough `n \ge p_{M+1}`, `u + \log n \ge -L + \log p_{M+1} = L_1`, so `(R_M \psi)(u) = (R_M \psi^{(>)})(u)` for all `u \ge -L`. Hence the exact `\mathbb{Z}`-Poisson intertwining `(I + R_M)\psi = J\mathcal{Z}_M f = Jf + J R_M f` gives:
- On `[-L, L]`: `\psi(u) = (Jf)(u) - (R_M \psi^{(>)})(u)`.
- On the dead zone `(L, L_1)`: `\psi(u) = -(R_M \psi^{(>)})(u)`.
- On `[L_1, \infty)`: `(I + R_M)\psi^{(>)} = J R_M f`.

---

## Theorem 1 (Exact `L^2` Rough-Tail Balance Identity & Left-Tail Mass Bound) — **PROVED**
For every `M \ge 0`, `2L < \log p_{M+1}`, and every `f \in \mathcal{D} \cap V_0(2L)` (even or non-even):
$$\|\psi_-\|_2^2 \;+\; \|P_{[-L, \infty)} R_M \psi^{(>)}\|_2^2 \;=\; \|R_M f\|_2^2 \;=\; \|\mathcal{Z}_M f\|_2^2 - \|f\|_2^2.$$

### Corollary 1 (Unconditional `f`-Only Left-Tail `L^2` Bound) — **PROVED**
$$\|\psi_-\|_2^2 \;\le\; \|R_M f\|_2^2 \;=\; \|\mathcal{Z}_M f\|_2^2 - \|f\|_2^2,$$
with exact nonnegative slack `\|P_{[-L, \infty)} R_M \psi^{(>)}\|_2^2`.

*Proof.* By unitarity of `\mathcal{J}_M` (`\|\psi\|_2^2 = \|f\|_2^2 = \|Jf\|_2^2`) and the three-region split `(-\infty, -L) \cup [-L, L_1) \cup [L_1, \infty)`:
$$\|\psi_-\|_2^2 + \|Jf - P_{[-L, L_1)} R_M \psi^{(>)}\|_2^2 + \|\psi^{(>)}\|_2^2 = \|Jf\|_2^2.$$
Expanding the middle norm and cancelling `\|Jf\|_2^2` gives
$$\|\psi_-\|_2^2 + \|P_{[-L, L_1)} R_M \psi^{(>)}\|_2^2 + \|\psi^{(>)}\|_2^2 = 2\,\mathrm{Re}\langle Jf, R_M \psi^{(>)}\rangle = 2\,\mathrm{Re}\langle R_M^* J f, \psi^{(>)}\rangle = 2\,\mathrm{Re}\langle J R_M f, \psi^{(>)}\rangle.$$
Since `J R_M f = P_{[L_1, \infty)}(I + R_M)\psi^{(>)}`, we have `2\,\mathrm{Re}\langle J R_M f, \psi^{(>)}\rangle = 2\|\psi^{(>)}\|_2^2 + 2\,\mathrm{Re}\langle R_M \psi^{(>)}, \psi^{(>)}\rangle`. Meanwhile,
$$\|J R_M f\|_2^2 = \|P_{[L_1, \infty)}(I + R_M)\psi^{(>)}\|_2^2 = \|\psi^{(>)}\|_2^2 + 2\,\mathrm{Re}\langle R_M \psi^{(>)}, \psi^{(>)}\rangle + \|P_{[L_1, \infty)} R_M \psi^{(>)}\|_2^2.$$
Adding `\|P_{[L_1, \infty)} R_M \psi^{(>)}\|_2^2 - \|\psi^{(>)}\|_2^2` to both sides and noting `\|J R_M f\|_2^2 = \|R_M f\|_2^2` yields Theorem 1. `\square`

---

## Theorem 2 (Exact `U`-Weighted Rough-Tail Balance Identity) — **PROVED**
Under the exact same hypotheses (`2L < \log p_{M+1}`, `f \in \mathcal{D} \cap V_0(2L)`, even or non-even):
$$Q_{\mathrm{lag}}^{(M)}(f) \;+\; \langle J R_M f,\; U J R_M f\rangle \;=\; \langle \psi_-,\; U \psi_-\rangle \;+\; \langle P_{[-L, \infty)} R_M \psi^{(>)},\; U P_{[-L, \infty)} R_M \psi^{(>)}\rangle \;+\; 2\,\mathrm{Re}\langle J R_M^{\log} f,\; \psi^{(>)}\rangle.$$

*Proof.* By Theorem 1 of `687c340`, `Q_{\mathrm{lag}}^{(M)}(f) = \langle f, Uf\rangle + \langle \psi, U\psi\rangle`. On `[-L, L_1)`, `\psi = Jf - R_M \psi^{(>)}`, and `\langle f, Uf\rangle + \langle Jf, UJf\rangle = 0`, so
$$Q_{\mathrm{lag}}^{(M)}(f) = \langle \psi_-, U\psi_-\rangle - 2\,\mathrm{Re}\langle Jf, U R_M \psi^{(>)}\rangle + \langle P_{[-L, L_1)} R_M \psi^{(>)}, U P_{[-L, L_1)} R_M \psi^{(>)}\rangle + \langle \psi^{(>)}, U\psi^{(>)}\rangle.$$
Using the commutator `[U, R_M] = -R_M^{\log}` and `R_M^* J = J R_M`, `(R_M^{\log})^* J = J R_M^{\log}`:
$$\langle Jf, U R_M \psi^{(>)}\rangle = \langle J R_M f, U \psi^{(>)}\rangle - \langle J R_M^{\log} f, \psi^{(>)}\rangle = \langle \psi^{(>)}, U\psi^{(>)}\rangle + \langle R_M \psi^{(>)}, U\psi^{(>)}\rangle - \langle J R_M^{\log} f, \psi^{(>)}\rangle.$$
Expanding `\langle J R_M f, U J R_M f\rangle = \langle \psi^{(>)}, U\psi^{(>)}\rangle + 2\,\mathrm{Re}\langle R_M \psi^{(>)}, U\psi^{(>)}\rangle + \langle P_{[L_1, \infty)} R_M \psi^{(>)}, U P_{[L_1, \infty)} R_M \psi^{(>)}\rangle` and adding it to `Q_{\mathrm{lag}}^{(M)}(f)` cancels both `\langle \psi^{(>)}, U\psi^{(>)}\rangle` (`1 + 1 - 2 = 0`) and `2\,\mathrm{Re}\langle R_M \psi^{(>)}, U\psi^{(>)}\rangle` (`2 - 2 = 0`) identically. `\square`

---

## Theorem 3 (Extended `L_1`-Möbius Decomposition on `(-\infty, L_1)`) — **PROVED**
Splitting `(I + R_M)\psi = Jf + J R_M f` at `u = L_1 = \log p_{M+1} - L` gives `(I + P_1 R_M P_1)\psi^{(<)} = Jf - P_1 R_M \psi^{(>)}` on `(-\infty, L_1)` (`P_1 := \mathbf{1}_{(-\infty, L_1)}`). Because `P_1 R_M P_1` is locally nilpotent on `(-\infty, L_1)`, inverting pointwise gives, for every `u < L_1` (setting `X := e^{L_1 - u} = p_{M+1} e^{-L - u} > 1`):
$\psi(u) \;=\; \sum_{\substack{d \ge 1 \\ \gcd(d, P_M) = 1}} \mu(d)\, d^{-1/2}\, f(-u - \log d) \;-\; \sum_{\substack{N \ge X \\ \gcd(N, P_M) = 1}} c_M(N; X)\, N^{-1/2}\, \psi(u + \log N),$
where the **truncated Möbius coefficient** is explicitly
$c_M(N; X) \;:=\; \sum_{\substack{d \mid N \\ d < X}} \mu(d) \;=\; -\sum_{\substack{d \mid N \\ d \ge X}} \mu(d) \qquad (N \ge X > 1,\; \gcd(N, P_M) = 1),$
and the first sum is finite at every `u < L_1` and reduces identically to `f(-u)` on `[-L, L]` and to `0` on the dead zone `(L, L_1)`.

*Proof of the `c_M(N; X)` formula (amended 2026-12-21 per Turbo audit `e809636`):* Expanding `(I + P_1 R_M P_1)^{-1} = \sum_{k=0}^\infty (-1)^k (P_1 R_M P_1)^k` pointwise at `u < L_1`, a `k`-step path `n_1, \dots, n_k > 1` (`\gcd(n_j, P_M) = 1`) stays in `(-\infty, L_1)` iff `d := n_1 \cdots n_k < e^{L_1 - u} = X`, since every intermediate product satisfies `n_1 \cdots n_j \le d < X` automatically. For each fixed `M`-rough `d < X`, the signed count `\sum (-1)^k` over all ordered factorizations `d = n_1 \cdots n_k` (`n_j > 1`) is the Dirichlet coefficient of `d^{-s}` in `(1 + (\zeta_M(s) - 1))^{-1} = \zeta_M(s)^{-1}`, namely `\mu(d)`. Applying `P_1 R_M \psi^{(>)}` adds one final `M`-rough factor `m > 1` with `N = d m \ge X`. Since `N \ge X`, every divisor `d \mid N` with `d < X` automatically satisfies `m = N/d > 1` and `\gcd(d, P_M) = \gcd(m, P_M) = 1`, giving `c_M(N; X) = \sum_{d \mid N,\, d < X} \mu(d)` (and `= -\sum_{d \mid N,\, d \ge X} \mu(d)` since `N > 1 \implies \sum_{d \mid N} \mu(d) = 0`); absolute convergence of the second sum as `N \to \infty` follows from `|c_M(N; X)| \le \tau(N)` together with the rapid right-tail decay of `\psi = \mathcal{J}_M f` established in the earlier filings. `\square`

---

## Numerical Verification & Falsifiers (`verify_l1_rough_tail_balance.log`)
- **7 in-regime witnesses** (`M = 2, 3, 5`; smooth even `f_{\mathrm{pn},6}`, oscillatory `f_{\mathrm{cos},\omega}` at `\omega = 30, 60`, and non-even mixed `f_{\mathrm{mixed}}`):
  - Theorem 1 (`ID1_rel`): `7.21e-07` to `3.34e-04`; Corollary 1 ratio `\|\psi_-\|_2^2 / \|R_M f\|_2^2 \in [0.0186, 0.8866] < 1`.
  - Theorem 2 (`ID2_rel`): `8.04e-16` (`M=2, \omega=60`) and `4.94e-14` (`M=3, \omega=30`) up to `5.20e-04` (`M=5`, `v_{\max} = 10.5` tail truncation).
  - Direct non-tautological `u`-space core & dead-zone locks: `core_rel \in [4.39e-06, 1.25e-03]`, `dz_rel \in [1.10e-05, 3.24e-02]`.
  - Direct pointwise Theorem 3 evaluation with explicit `c_M(N; X) = \sum_{d \mid N,\, d < X} \mu(d)` at 10 `u < -L` points (`U_{\mathrm{grid}} = 24, N = 2^{18}, v_{\mathrm{cut}} = 8.0`, exercising `c_M \in \{-3, -2, -1, 0, +2\}`): `M=2` (`u \in \{-0.8, -1.6, -2.5, -3.4\}`) `rel \in [6.76e-07, 4.61e-06]`, `M=3` (`u \in \{-1.0, -1.9, -2.9\}`) `rel \in [1.00e-06, 2.82e-06]`, `M=5` (`u \in \{-1.2, -2.2, -3.1\}`) `rel \in [5.36e-06, 5.30e-05]`.
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` with `R_3`, `a = 0.75 < \tfrac{1}{2}\log 5`):** `Q_{\mathrm{lag}}^{\mathcal{B}} = -19.220339` (`spec diff = 3.42e-07`), dead-zone lock breaks by `2.3414`, and **Corollary 1 is directly violated** (`\|\psi_{\mathcal{B},-}\|_2^2 = 44.4902 > \|R_3 f\|_2^2 = 25.7376`, ratio `1.729 > 1`).
- **Out-of-regime real-prime falsifier (`M = 2, a = 1.50 > \tfrac{1}{2}\log 3`):** `Q_{\mathrm{lag}}^{(2)} = -3.0631 < 0`, overlap `2\langle f, J R_2 f\rangle = -5.1480 \neq 0`.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem — equivalently proving from Theorem 2 that
$$\langle P_{[-L,\infty)} R_M \psi^{(>)}, U P_{[-L,\infty)} R_M \psi^{(>)}\rangle + 2\,\mathrm{Re}\langle J R_M^{\log} f, \psi^{(>)}\rangle \;\ge\; \langle J R_M f, U J R_M f\rangle + \int_{-\infty}^{-L} (-u)|\psi_-(u)|^2\,du$$
— and constructing `s = \Delta` remain strictly **`OPEN`**.
