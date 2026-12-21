# Exact Möbius Left-Tail Transfer Operator `\mathcal{T}_M` and In-Regime Falsification of `T_{\mathrm{cross}}^{(M)} > 0`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `687c340` + `8b01733` + `69d3812` + `7568ff7` (completed-scattering involution `\mathcal{J}_M`, `\mathbb{Z}`-Poisson rough-integer intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`, complement-lock identity) and Turbo's audit `4cc91e4`.  
**Verification script:** `verify_mobius_transfer_and_tcross.py` (all checks pass; zero `\zeta`, zero explicit formula, zero RH).

---

## 1. Exact Möbius Left-Tail Transfer Theorem (`PROVED`)

### Theorem (Exact Möbius Left-Tail Transfer Operator `\mathcal{T}_M`) — **PROVED**
Let `\mathcal{D} := \{f \in C_c^3(\mathbb{R}) : \hat{f}(\pm i/2) = 0\}`, let `f \in \mathcal{D} \cap V_0(2L)` (`\mathrm{supp}(f) \subset [-L, L]`), and let `M \ge 0`, `P_M = \prod_{p \le M} p`, `\psi := \mathcal{J}_M f`. Split `\psi = \psi_- + \psi_+` at `u = -L`:
$$\psi_- := \psi\,\mathbf{1}_{(-\infty, -L)}, \qquad \psi_+ := \psi\,\mathbf{1}_{[-L, \infty)},$$
and let `P_- := \mathbf{1}_{(-\infty, -L)}`, `P_+ := \mathbf{1}_{[-L, \infty)}`. Then:

1. **Local nilpotency & exact finite `M`-rough Möbius inverse:** On `(-\infty, -L)`, the restricted rough-shift operator `(P_- R_M P_- h)(u) = \sum_{\substack{n > 1,\, \gcd(n, P_M) = 1 \\ u + \log n < -L}} n^{-1/2} h(u + \log n)` is a finite sum for every fixed `u < -L` and is locally nilpotent: `((P_- R_M P_-)^k h)(u) = 0` once `k > (-L - u)/\log p_{M+1}`. Hence `(I + P_- R_M P_-)^{-1}` exists pointwise as the exact finite `M`-rough Möbius sum
   $$\big((I + P_- R_M P_-)^{-1} h\big)(u) \;=\; \sum_{\substack{d \ge 1,\; \gcd(d, P_M) = 1 \\ d < e^{-L - u}}} \mu(d)\, d^{-1/2}\, h(u + \log d) \qquad (u < -L).$$

2. **Exact Möbius Left-Tail Transfer Identity:** Applying `(I + P_- R_M P_-)^{-1}` to the left-half-line complement-lock equation `(I + P_- R_M P_-)\psi_- = -P_- R_M \psi_+` yields, for **every** `u < -L` (with `X(u) := e^{-L - u} > 1`):
   $$(\mathcal{J}_M f)(u) \;=\; (\mathcal{T}_M \psi_+)(u) \;:=\; -\sum_{\substack{N \ge X(u) \\ \gcd(N, P_M) = 1}} c_M(N; X(u))\, N^{-1/2}\, (\mathcal{J}_M f)(u + \log N),$$
   where the **Möbius-sieved transfer coefficients** are
   $$c_M(N; X) \;:=\; \sum_{\substack{d \mid N \\ d < X}} \mu(d) \;=\; -\sum_{\substack{d \mid N \\ d \ge X}} \mu(d).$$
   For every fixed `u < -L`, `|c_M(N; X)| \le \tau(N) = O_\varepsilon(N^\varepsilon)` and `|(\mathcal{J}_M f)(u + \log N)| = O(N^{-3/2})` (Theorem 2(1) on `C_c^3`), so the series converges **absolutely** like `\sum N^{-2 + \varepsilon}`.

3. **Exact elimination of the left tail in `Q_{\mathrm{lag}}^{(M)}`:** For every even `f \in \mathcal{D} \cap V_0(2L)`,
   $$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \int_{-L}^\infty u\,|\psi_+(u)|^2\,du \;-\; \int_{-\infty}^{-L} (-u)\,|(\mathcal{T}_M \psi_+)(u)|^2\,du.$$

*Proof.* By Theorem 2(3), `(\mathcal{Z}_M \psi)(u) = 0` for all `u < -L`, i.e., `P_-(I + R_M)(\psi_- + \psi_+) = 0`, or `(I + P_- R_M P_-)\psi_- = -P_- R_M \psi_+`. For any `h` and `u < -L`, set `g(u) = \sum_{\gcd(d, P_M)=1,\, d < e^{-L-u}} \mu(d) d^{-1/2} h(u + \log d)`. Then
$$((I + P_- R_M P_-)g)(u) = \sum_{\substack{m, d \ge 1,\; \gcd(md, P_M)=1 \\ md < e^{-L-u}}} \mu(d)(md)^{-1/2} h(u + \log(md)) = \sum_{\substack{N < e^{-L-u} \\ \gcd(N, P_M)=1}} \Big(\sum_{d \mid N}\mu(d)\Big) N^{-1/2} h(u + \log N) = h(u).$$
Substituting `h = -P_- R_M \psi_+` (whose terms have `m > 1`, `\gcd(m, P_M) = 1`, and `u + \log(dm) \ge -L`, i.e., `N = dm \ge X(u)` with `d < X(u)`) gives the exact series with coefficient `c_M(N; X(u)) = \sum_{d \mid N,\, d < X(u)} \mu(d)`. Since `N \ge X(u) > 1`, `\sum_{d \mid N}\mu(d) = 0`, so `c_M(N; X) = -\sum_{d \mid N,\, d \ge X} \mu(d)`. `\square`

### Structural Scope Note (`PROVED`)
The identity `\psi_- = \mathcal{T}_M \psi_+` holds for **all** `L > 0`, not only when `2L < \log p_{M+1}` (because `(\mathcal{Z}_M f)(u) \equiv 0` for `u > L` holds for every `L > 0`). In particular, it holds identically on the out-of-regime counterexample `M = 2, L = 1.50` where `Q_{\mathrm{lag}}^{(2)}(f_{\mathrm{pn},6}) = -3.064271 < 0` (verified to `1.27 \times 10^{-8}` in `verify_mobius_transfer_and_tcross.py`). Consequently, **`\mathcal{T}_M` alone cannot force `Q_{\mathrm{lag}}^{(M)} \ge 0`** (its weighted norm cannot be `\le 1` on arbitrary `\psi_+` for large `L`): the additional `2L < \log p_{M+1}` gap locks `R_M \psi_+(u) = -\psi_+(u)` on `W_M(L)^c \cap [-L, \infty)` — starting with the dead zone `(L, \log p_{M+1} - L)` — are strictly load-bearing alongside `\mathcal{T}_M`.

---

## 2. Explicit In-Regime Falsification of `T_{\mathrm{cross}}^{(M)} > 0` (`PROVED` by Counterexample)

Testing the oscillatory `C^3` pole-neutral even witnesses `f_{\mathrm{cos},\omega}(u; a) := (\partial_u^2 - \tfrac{1}{4})[\cos(\omega u)(1 - (u/a)^2)_+^6] \in \mathcal{D} \cap V_0(2a)` strictly inside the support-separation regime `2a < \log p_{M+1}` **falsifies** the tentative observation `T_{\mathrm{cross}}^{(M)} > 0`:

- **`M = 2, a = 0.467` (`2a / \log 3 = 0.850 < 1`), `\omega = 60`:** `Q_{\mathrm{lag}}^{(2)} = +3{,}613{,}210.97` (spectral-vs-FFT rel diff `1.4 \times 10^{-14}`), `Z_{\mathrm{mom}} = +4{,}494{,}588.74`, `T_{\mathrm{self}}^{(2)} = +954{,}651.49`, **`T_{\mathrm{cross}}^{(2)} = -73{,}273.71 < 0`**.
- **`M = 3, a = 0.684` (`2a / \log 5 = 0.850 < 1`), `\omega = 30`:** `Q_{\mathrm{lag}}^{(3)} = +247{,}859.48` (spectral-vs-FFT rel diff `3.7 \times 10^{-14}`), `Z_{\mathrm{mom}} = +270{,}327.07`, `T_{\mathrm{self}}^{(3)} = +27{,}298.69`, **`T_{\mathrm{cross}}^{(3)} = -4{,}831.10 < 0`**.

Both cases pass spectral-vs-FFT checks for `Q_{\mathrm{lag}}^{(M)}` to `< 10^{-13}` and `u_{\min}`-truncation stability checks (`-8.5` vs `-10.0`) to machine precision (`0.0 \times 10^0`). Thus **none** of `T_{\mathrm{self}}^{(M)}`, `T_{\mathrm{cross}}^{(M)}`, or `\Delta_M` has a fixed sign in-regime; there is no hidden `T_{\mathrm{cross}}^{(M)} \ge 0` identity.

---

## 3. Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem — equivalently bounding `\int_{-\infty}^{-L}(-u)|(\mathcal{T}_M \psi_+)(u)|^2\,du \le \int_{-L}^\infty u|\psi_+(u)|^2\,du` using the `W_M(L)^c \cap [-L, \infty)` gap locks — and constructing `s = \Delta` remain strictly **`OPEN`**.
