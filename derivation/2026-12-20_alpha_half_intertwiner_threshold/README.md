# Sharp `\alpha = 1/2` Boundedness Threshold for Spread-to-Flow Intertwiners `W : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `derivation/2026-12-20_bounded_injective_spread_intertwiner/` (`8f6222f`, audited PASS by Turbo in `d3e5091`).  
**Verification script:** `verify_alpha_half_threshold.py` (all checks pass; exact Gram-vs-Plancherel agreement to `3.23e-27`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Setup and Exact Statement

Let `C_p : \ell^2(\mathbb{N}_+) \to \ell^2(\mathbb{N}_+)` be the prime spread isometry (`C_p e_m = e_{pm}` on the orthonormal basis `\{e_n\}_{n \ge 1}` of `\ell^2(\mathbb{N}_+)`). For any real exponent `\alpha \in \mathbb{R}` and any prime `p \ge 2`, define the scaled translation operator `T_{p,\alpha} : L^2(\mathbb{R}) \to L^2(\mathbb{R})` by
$$(T_{p,\alpha} f)(u) := p^{-\alpha}\, f(u + \log p).$$
(The case `\alpha = 0` is unitary translation; the case `\alpha = 1/2` is the exact dilation-conjugated action `V U_p V^{-1}` realized by `W = V \circ \Phi_{g_1}` in `8f6222f`.)

We consider **bounded** linear operators `W : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` satisfying the full-prime intertwining relation
$$W \circ C_p = T_{p,\alpha} \circ W \qquad \text{for every prime } p \ge 2. \tag{1}$$

### Theorem 1 (Sharp `\alpha = 1/2` Boundedness Trichotomy) — **PROVED**

1. **Subcritical no-go (`\alpha < 1/2`, including unitary `\alpha = 0`):** Every bounded linear operator `W : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` satisfying `(1)` for all primes `p \ge 2` is identically **`W = 0`**.
2. **Critical threshold (`\alpha = 1/2`):** There exists a **bounded, strictly injective, non-Hilbert–Schmidt** linear operator `W : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` satisfying `(1)` for all primes `p \ge 2`, namely `W = V \circ \Phi_{g_1}` (`(W a)(u) = \sum_{n \ge 1} a(n)\, e^{u/2} e^{-\pi n^2 e^{2u}}`) from `8f6222f`, with `\|W\| \le \bigl(\frac{\Gamma(1/4)^2}{4\sqrt{\pi}}\bigr)^{1/2} \approx 1.361644`, `\ker W = \{0\}`, and `\sum_{n=1}^\infty \|W e_n\|_2^2 = \|g_1\|_2^2 \sum_{n=1}^\infty \frac{1}{n} = \infty`.
3. **Supercritical regime (`\alpha > 1/2`):** For **every** `h \in L^2(\mathbb{R})`, the operator `W_h e_n := n^{-\alpha} h(\cdot + \log n)` extends uniquely to a **Hilbert–Schmidt** (hence bounded and compact) operator `W_h : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` satisfying `(1)` for all primes `p \ge 2`, with `\|W_h\|_{\mathrm{HS}}^2 = \|h\|_{L^2(\mathbb{R})}^2 \sum_{n=1}^\infty n^{-2\alpha} < \infty`.

*Sign-convention remark:* The proof of (1)–(3) holds verbatim if `f(u + \log p)` is replaced by `f(u - \log p)` (replacing `n^{i r}` by `n^{-i r}` and `a_n = n^{-\alpha - i r_0}` by `a_n = n^{-\alpha + i r_0}`).

---

## 2. Proof of Theorem 1

### Proof of (1) (`\alpha < 1/2 \implies W = 0`)

Let `h := W e_1 \in L^2(\mathbb{R})`. For every integer `n \ge 1` with prime factorization `n = \prod_j p_j^{k_j}`, `e_n = \bigl(\prod_j C_{p_j}^{k_j}\bigr) e_1`. Applying `(1)` inductively gives
$$(W e_n)(u) = n^{-\alpha}\, h(u + \log n) \qquad (\forall\, n \ge 1).$$
If `h = 0` in `L^2(\mathbb{R})`, then `W e_n = 0` for all `n \ge 1`, and by boundedness of `W` and density of `c_{00}(\mathbb{N}_+)` in `\ell^2(\mathbb{N}_+)`, `W = 0`.

Suppose for contradiction that `h \ne 0` in `L^2(\mathbb{R})`. Let `\hat{h}(r) := \int_{\mathbb{R}} h(u) e^{-i r u}\,du` be the `L^2` Fourier transform (Plancherel: `\|f\|_{L^2(\mathbb{R})}^2 = \frac{1}{2\pi}\int_{\mathbb{R}} |\hat{f}(r)|^2\,dr`). Then
$$\widehat{W e_n}(r) = n^{-\alpha} e^{i r \log n}\, \hat{h}(r) = n^{-\alpha + i r}\, \hat{h}(r).$$
For any finite sequence `a = \sum_{n=1}^{N} a_n e_n \in c_{00}(\mathbb{N}_+)`, Plancherel gives
$$\|W a\|_{L^2(\mathbb{R})}^2 = \frac{1}{2\pi} \int_{\mathbb{R}} |\hat{h}(r)|^2 \left|\sum_{n=1}^{N} a_n\, n^{-\alpha + i r}\right|^2 dr. \tag{2}$$

Since `h \ne 0`, `|\hat{h}|^2 \in L^1(\mathbb{R})` is nonnegative and `\int_{\mathbb{R}} |\hat{h}(r)|^2\,dr = 2\pi \|h\|_2^2 > 0`. By the Lebesgue Differentiation Theorem, there exists a Lebesgue point `r_0 \in \mathbb{R}` with `c := |\hat{h}(r_0)|^2 > 0` such that
$$\lim_{\delta \to 0^+} \frac{1}{2\delta} \int_{r_0 - \delta}^{r_0 + \delta} |\hat{h}(r)|^2\,dr = c > 0. \tag{3}$$

For each integer `N \ge 3`, define the test vector `a^{(N)} := \sum_{n=1}^{N} n^{-\alpha - i r_0} e_n \in \ell^2(\mathbb{N}_+)`, whose squared `\ell^2` norm is
$$S_N(\alpha) := \|a^{(N)}\|_{\ell^2(\mathbb{N}_+)}^2 = \sum_{n=1}^{N} n^{-2\alpha}.$$
Since `2\alpha < 1`, comparing the sum with the integral of `t^{-2\alpha}` yields
- for `0 \le \alpha < 1/2`: `S_N(\alpha) \ge \int_1^{N+1} t^{-2\alpha}\,dt = \frac{(N+1)^{1-2\alpha} - 1}{1 - 2\alpha} \ge \frac{N^{1-2\alpha} - 1}{1 - 2\alpha}`,
- for `\alpha < 0`: `S_N(\alpha) \ge \int_0^N t^{-2\alpha}\,dt = \frac{N^{1-2\alpha}}{1 - 2\alpha}`.

In both cases,
$$\frac{S_N(\alpha)}{\log N} \xrightarrow{N \to \infty} +\infty. \tag{4}$$

Set `\delta_N := \frac{1}{2\log N} > 0` (`N \ge 3`). For every `r \in [r_0 - \delta_N, r_0 + \delta_N]` and every `1 \le n \le N`, we have `|(r - r_0)\log n| \le \delta_N \log N = \frac{1}{2}`, hence `\cos((r - r_0)\log n) \ge \cos(1/2) > 0`. Therefore, on `[r_0 - \delta_N, r_0 + \delta_N]`,
$$\left|\sum_{n=1}^{N} a_n^{(N)}\, n^{-\alpha + i r}\right| = \left|\sum_{n=1}^{N} n^{-2\alpha} e^{i(r - r_0)\log n}\right| \ge \sum_{n=1}^{N} n^{-2\alpha}\cos((r - r_0)\log n) \ge \cos\!\left(\tfrac{1}{2}\right) S_N(\alpha).$$
Substituting this into `(2)`, restricting the integral to `[r_0 - \delta_N, r_0 + \delta_N]`, and dividing by `\|a^{(N)}\|_{\ell^2}^2 = S_N(\alpha)` gives
$$\frac{\|W a^{(N)}\|_{L^2(\mathbb{R})}^2}{\|a^{(N)}\|_{\ell^2(\mathbb{N}_+)}^2} \ge \frac{\cos^2(1/2)}{2\pi} \cdot \frac{S_N(\alpha)}{\log N} \cdot \left(\frac{1}{2\delta_N}\int_{r_0 - \delta_N}^{r_0 + \delta_N} |\hat{h}(r)|^2\,dr\right). \tag{5}$$
By `(3)` and `(4)`, the right-hand side of `(5)` diverges to `+\infty` as `N \to \infty`, contradicting boundedness of `W`. Hence `h = 0`, and therefore `W = 0`. `\square`

### Proof of (2) (`\alpha = 1/2`)
Proved in `derivation/2026-12-20_bounded_injective_spread_intertwiner/` (`8f6222f`, audited PASS in `d3e5091`). Notice that in `(5)` at `\alpha = 1/2`, `S_N(1/2) / \log N = (\sum_{n=1}^N 1/n)/\log N \to 1`, so the lower bound stays bounded rather than diverging. Also, `\|W e_n\|_2^2 = n^{-1}\|g_1\|_2^2` is not summable, so `W` is bounded without being Hilbert–Schmidt. `\square`

### Proof of (3) (`\alpha > 1/2`)
For any `h \in L^2(\mathbb{R})`, `\|W_h e_n\|_{L^2(\mathbb{R})}^2 = n^{-2\alpha}\|h\|_{L^2(\mathbb{R})}^2`. Since `2\alpha > 1`, `\sum_{n=1}^\infty n^{-2\alpha} < \infty` by the `p`-series test. By Cauchy–Schwarz, `W_h` extends uniquely from `c_{00}(\mathbb{N}_+)` to a bounded Hilbert–Schmidt operator on `\ell^2(\mathbb{N}_+)` with `\|W_h\|_{\mathrm{HS}}^2 = \|h\|_2^2 \sum_{n=1}^\infty n^{-2\alpha} < \infty`, and `W_h C_p e_m = W_h e_{pm} = (pm)^{-\alpha} h(\cdot + \log(pm)) = T_{p,\alpha}(W_h e_m)` extends to all of `\ell^2(\mathbb{N}_+)` by continuity. `\square`

---

## 3. Scope and Honest Boundaries

- **All-primes scope:** Part (1) uses `(1)` for **all primes** `p \ge 2` (so every `n \ge 1` is reached from `e_1`). For a single prime `p` (`k = 1`), bounded nonzero unitary intertwiners (`\alpha = 0`) do exist.
- **Exact meaning for the Week 29 `s = \Delta` spine:**
  - `ECorrWNoGo` (`GPPVerify`) already ruled out unitary intertwiners on the `s = 1/2` / `e_corr` side by its own obstruction; Theorem 1 shows a purely operator-theoretic, `\zeta`-free obstruction for the entire subcritical range `\alpha < 1/2`: **no** bounded nonzero operator `W : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` can intertwine prime spread `C_p` with `p^{-\alpha} f(\cdot + \log p)` below `\alpha = 1/2`.
  - The critical exponent `\alpha = 1/2` is therefore not an arbitrary normalization choice of `V \circ \Phi_{g_1}`: it is the **exact sharp threshold** at which bounded spread-to-flow intertwiners first become possible, and `V \circ \Phi_{g_1}` achieves strict injectivity (`\ker W = \{0\}`) right on that threshold.
- **What remains `OPEN` (not claimed here):**
  - This theorem does **not** prove `s = \Delta`, Weil positivity, or pole-address `\tau`.
  - It does **not** construct a sewing-operator `e_corr` weight or link `V \circ \Phi_{g_1}` to `ECorrOperatorWeight` / `SewingOperatorData` yet — that next step (whether the `\alpha = 1/2` critical intertwiner and its Gram operator `G_{m,n} = \frac{1}{2\sqrt{m^2+n^2}}` / smooth heat trace `T_{S_M} g_1` feed a canonical non-unitary or Krein/quadratic-form sewing mechanism) remains `OPEN`.

---

## 4. Numerical Check (`verify_alpha_half_threshold.py`)

With `h = V g_1` (`|\hat{h}(0)|^2 = \frac{\Gamma(1/4)^2}{4\sqrt{\pi}} \approx 1.854075`, matching the exact Schur bound at `\alpha = 1/2`):

| `\alpha` | Regime | `R_N` at `N = 10, 50, 200, 800` | Theoretical lower bound `(5)` |
|---|---|---|---|
| `0.00` | Subcritical no-go | `3.0134, 14.4053, 56.9556, 227.0694` | `0.9270, 2.8392, 8.4714, 26.9828` |
| `0.25` | Subcritical no-go | `1.4549, 3.2757, 6.4517, 12.7240` | `0.4654, 0.7241, 1.1377, 1.8593` |
| `0.40` | Subcritical no-go | `1.0229, 1.5858, 2.1465, 2.8222` | `0.3305, 0.3701, 0.4234, 0.4925` |
| **`0.50`** | **Critical bounded (`< 1.8541`)** | **`0.8421, 1.0863, 1.2316, 1.3361`** | `0.2715, 0.2555, 0.2490, 0.2450` |
| `0.75` | Hilbert–Schmidt (`< 0.9236`) | `0.5925, 0.6148, 0.6090, 0.6013` | `0.1850, 0.1324, 0.1047, 0.0857` |
