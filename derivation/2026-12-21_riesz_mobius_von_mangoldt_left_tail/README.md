# Exact Riesz-1 Möbius–von Mangoldt Left-Tail Identity & Blowup Elimination

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `c4f2092` (exact `c_M(N; X)` laws, `\int c_M(N; X) dX/X = \Lambda(N)`, and sharp-cutoff `>500x` blowup obstruction), `30f1fff` + `8ab03b8` (`L_1` rough-tail balance), `d5b663c` (number-wavefunction Gram & Cayley-log balance).  
**Verification script:** `verify_riesz_von_mangoldt_tail.py` (log in `verify_riesz_von_mangoldt_tail.log`; exit code 0, all checks and Beurling falsifier pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Theorem 1 (General Weighted Möbius Left-Tail Identity on `(-\infty, L_1)`) — **PROVED**
Let `M \ge 0`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L > L`, and `f \in \mathcal{D} \cap V_0(2L)` (even or non-even), with `\psi := \mathcal{J}_M f`. For any `u < L_1`, set `Y(u) := e^{L_1 - u} = p_{M+1} e^{-L - u} > 1`, and let `\lambda_d(u)` be **any** arithmetic weight on `M`-rough integers `d \ge 1` supported on `1 \le d < Y(u)` (not necessarily `\lambda_1 = 1`). Define
$$(M_M^{(\lambda)} g)(u) := \sum_{\substack{1 \le d < Y(u) \\ \gcd(d, P_M) = 1}} \lambda_d(u)\, d^{-1/2}\, g(u + \log d).$$
Because `u + \log d < u + (L_1 - u) = L_1` for every `d < Y(u)` and `\mathrm{supp}(J R_M f) \subset [L_1, \infty)`, we have **`(M_M^{(\lambda)} J R_M f)(u) = 0` identically for all `u < L_1`**. Applying `M_M^{(\lambda)}` to the exact `\mathbb{Z}`-Poisson intertwining `(I + R_M)\psi = Jf + J R_M f` gives, for every `u < L_1`:
$$\lambda_1(u)\,\psi(u) \;+\; \sum_{\substack{1 < N < Y(u) \\ \gcd(N, P_M) = 1}} (\lambda * 1)(N; u)\, N^{-1/2}\, \psi(u + \log N) \;=\; \sum_{\substack{1 \le d < Y(u) \\ \gcd(d, P_M) = 1}} \lambda_d(u)\, d^{-1/2}\, f(-u - \log d) \;-\; \sum_{\substack{N \ge Y(u) \\ \gcd(N, P_M) = 1}} (\lambda * 1)(N; u)\, N^{-1/2}\, \psi(u + \log N),$$
where `(\lambda * 1)(N; u) := \sum_{d \mid N,\, d < Y(u)} \lambda_d(u)`.

---

## Theorem 2 (Exact Riesz-1 Möbius–von Mangoldt Identity & `U`-Moment Pairing) — **PROVED**
Specializing Theorem 1 to the linear Riesz-1 Möbius weight `\lambda_d^{(1)}(u) := \mu(d)\,(L_1 - u - \log d)_+` (so `\lambda_1^{(1)}(u) = L_1 - u > 0` for all `u < L_1`):
1. **Exact prime-power collapse below `Y(u)`:** For every `1 < N < Y(u)`,
   $$(\lambda^{(1)} * 1)(N; u) \;=\; (L_1 - u)\sum_{d \mid N} \mu(d) \;-\; \sum_{d \mid N} \mu(d)\log d \;=\; \Lambda(N)$$
   (the von Mangoldt function). Every composite `1 < N < Y(u)` with `\omega(N) \ge 2` vanishes identically.
2. **Exact Riesz-1 Möbius–von Mangoldt left-tail identity on `(-\infty, L_1)`:**
   $$(L_1 - u)\,\psi(u) \;+\; \sum_{\substack{1 < N < e^{L_1 - u} \\ \gcd(N, P_M) = 1}} \Lambda(N)\, N^{-1/2}\, \psi(u + \log N) \;=\; \sum_{\substack{1 \le d < e^{L_1 - u} \\ \gcd(d, P_M) = 1}} \mu(d)\,(L_1 - u - \log d)\, d^{-1/2}\, f(-u - \log d) \;-\; \sum_{\substack{N \ge e^{L_1 - u} \\ \gcd(N, P_M) = 1}} \tilde{c}_M^{(1)}\!\big(N;\, e^{L_1 - u}\big)\, N^{-1/2}\, \psi(u + \log N),$$
   where the smoothed tail coefficient
   $$\tilde{c}_M^{(1)}(N; X) := \sum_{\substack{d \mid N \\ d < X}} \mu(d)\,(\log X - \log d) \;=\; \int_1^X c_M(N; t)\,\frac{dt}{t}$$
   satisfies **exact radical collapse** `\tilde{c}_M^{(1)}(N; X) = \Lambda(N)` for all `X \ge \mathrm{rad}(N)` (since `c_M(N; t) = 0` for `t > \mathrm{rad}(N)` and `\int_1^{\mathrm{rad}(N)} c_M(N; t)\,dt/t = \Lambda(N)` by `c4f2092`).
3. **Exact `U`-moment pairing on `(-\infty, -L)`:** Pairing with `\psi_- = \psi\,\mathbf{1}_{(-\infty, -L)}` places `-\langle \psi_-, U\psi_-\rangle` directly on the LHS:
   $$L_1 \|\psi_-\|_2^2 \;-\; \langle \psi_-,\; U\psi_-\rangle \;+\; \langle \psi_-,\; \Lambda_M^{<} \psi\rangle \;=\; \langle \psi_-,\; \tilde{A}_M^{(1)} f\rangle \;-\; \langle \psi_-,\; \tilde{B}_M^{(1)} \psi^{(>)}\rangle.$$

---

## Numerical Verification, Blowup Elimination & Falsifier (`verify_riesz_von_mangoldt_tail.log`)
- **Algebraic laws (`N \le 400`):** `\max|\tilde{c}_M^{(1)}(N; \mathrm{rad}(N)+0.5) - \Lambda(N)| = 1.78 \times 10^{-15}`, `\max|\text{sum} - \int_1^X c_M\,dt/t| = 2.22 \times 10^{-16}`.
- **6 real-prime witnesses (`M = 2, 3, 5`; `U_{\mathrm{grid}} = 48.0`, `u \in (-3.5, -L)`):**
  - Identity relative error `rel_id`: `2.50e-06` to `9.85e-05`.
  - Pairing relative error `rel_pair`: `3.69e-11` (`M = 2, f_{\mathrm{pn},6}`), `5.98e-10` (`M = 5, f_{\mathrm{pn},6}`), up to `1.94e-06` (`M = 2, \omega = 60`).
  - **Blowup elimination vs sharp cutoff (`c4f2092`):**
    - `\|\tilde{A}_M^{(1)} f\| / \|(L_1 - U)\psi_-\|` drops by `~3x–3.5x` across every witness (`2.53x -> 0.72x`, `6.83x -> 2.01x`, `1.19x -> 0.38x`, `3.75x -> 1.37x`, `1.01x -> 0.38x`).
    - On the oscillatory killer witnesses (`M = 2, \omega = 60` and `M = 3, \omega = 30`), where the sharp-cutoff split suffered **`>500x` `U`-moment blowup and `99.91%` cancellation**, the Riesz-1 pairings `P_{A_1}` and `P_{B_1}` have the **same sign** and add constructively (`+1243.7 + 73555.9 = 74799.6` vs `70737.8 + 4061.7 = 74799.5` on `M=2, \omega=60`; `+1243.6 + 15170.1 = 16413.7` vs `16818.5 - 404.8 = 16413.7` on `M=3, \omega=30`).
  - **Honest sign note:** `P_\Lambda = \langle \psi_-, \Lambda_M^{<} \psi\rangle` is **indefinite in sign** (`-99.6` on `M=2 pn6`, `-36.4` on `M=3 pn6`, `-404.8` on `M=3 cos30`, vs `+4061.7` on `M=2 cos60` over `(-3.5, -0.5)`).
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` + `R_3`, `a = 0.75`):** fails at `O(1)` (`rel_id = 1.04`, `rel_pair = 0.569`).

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
