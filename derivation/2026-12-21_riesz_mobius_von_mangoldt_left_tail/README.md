# Exact Riesz-1 Möbius–von Mangoldt Left-Tail Identity & U-Moment Pairing

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026 (amended per Turbo audit `0f373318` + addendum `06f6ae52`)  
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
   where for every `M`-rough `N > 1` (`\gcd(N, P_M) = 1`), the smoothed tail coefficient
   $$\tilde{c}_M^{(1)}(N; X) := \sum_{\substack{d \mid N \\ d < X}} \mu(d)\,(\log X - \log d) \;=\; \int_1^X c_M(N; t)\,\frac{dt}{t}$$
   satisfies **exact radical collapse** `\tilde{c}_M^{(1)}(N; X) = \Lambda(N)` for all `X \ge \mathrm{rad}(N)` (note: `N > 1` is required, since at `N = 1` the LHS is `\log X`). At the exact endpoint `X = \mathrm{rad}(N)`, both strict (`d < X`) and non-strict (`d \le X`) conventions agree identically because the term `d = X` carries weight `\log X - \log d = 0` and jump points of `c_M` have measure zero in `\int_1^X c_M(N; t)\,dt/t` (confirmed firsthand by Turbo in bridge `06f6ae52` and verified directly in `verify_riesz_von_mangoldt_tail.py`; for contrast, `X = \mathrm{rad}(N) - 0.5` fails to collapse).
3. **Exact `U`-moment pairing on `(-\infty, -L)`:** Pairing with `\psi_- = \psi\,\mathbf{1}_{(-\infty, -L)}` (under the finite `U`-moment hypothesis of the `Q_{\mathrm{lag}}` setup, and on any truncated subwindow `(u_{\min}, -L)`) places `-\langle \psi_-, U\psi_-\rangle` directly on the LHS:
   $$L_1 \|\psi_-\|_2^2 \;-\; \langle \psi_-,\; U\psi_-\rangle \;+\; \langle \psi_-,\; \Lambda_M^{<} \psi\rangle \;=\; \langle \psi_-,\; \tilde{A}_M^{(1)} f\rangle \;-\; \langle \psi_-,\; \tilde{B}_M^{(1)} \psi^{(>)}\rangle.$$

---

## Numerical Verification, Exact Scope & Falsifier (`verify_riesz_von_mangoldt_tail.log`)
- **Algebraic laws (`2 \le N \le 400`):** `X = \mathrm{rad}(N)` strict and non-strict both match `\Lambda(N)` to `\le 2.2 \times 10^{-15}`, `X = \mathrm{rad}(N) + 0.5` to `1.78 \times 10^{-15}`, integral identity to `2.22 \times 10^{-16}`, and contrast `X = \mathrm{rad}(N) - 0.5` fails on `399/399` integers.
- **6 real-prime witnesses (`M = 2, 3, 5`; `U_{\mathrm{grid}} = 48.0`, truncated window `u \in (-3.5, -L)`):**
  - Identity relative error `rel_id`: `2.50e-06` to `9.85e-05`.
  - Truncated-window pairing relative error `rel_pair`: `3.69e-11` (`M = 2, f_{\mathrm{pn},6}`), `5.98e-10` (`M = 5, f_{\mathrm{pn},6}`), up to `1.94e-06` (`M = 2, \omega = 60`).
- **Scope correction on separate-term blowup (per Turbo audit `0f373318`):** The Riesz-1 weight `L_1 - u - \log d = L_1 + t` (for `t = -u - \log d \in [-L, L]`) is a bounded positive weight on `[-L, L]`, so `\tilde{A}_M^{(1)} f(u)` is the same order as sharp `A_M f(u)` on the far left tail (constant-factor ratio `0.61–0.87` same-denominator; non-decaying at `u = -6, \dots, -10`). Same-sign constructive addition of `P_{A_1}` and `P_{B_1}` holds on the truncated window `(-3.5, -L)`, but **does not eliminate** the separate-term `L^2`/`U`-moment growth obstruction of `c4f2092`. Joint cancellation among `\tilde{A}_M^{(1)}`, `\tilde{B}_M^{(1)}`, and `\Lambda_M^{<}` remains strictly required.
- **Honest sign note:** `P_\Lambda = \langle \psi_-, \Lambda_M^{<} \psi\rangle` is **indefinite in sign** (`-99.6` on `M=2 pn6`, `-36.4` on `M=3 pn6`, `-404.8` on `M=3 cos30`, vs `+4061.7` on `M=2 cos60` over `(-3.5, -0.5)`), so it cannot be dropped or signed alone.
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` + `R_3`, `a = 0.75`):** fails at `O(1)` (`rel_id = 1.04`, `rel_pair = 0.569`).

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
