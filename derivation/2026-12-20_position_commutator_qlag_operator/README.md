# Position–Dilation Commutator Representation of `Q_{\mathrm{lag}}` and Finite-Step Stabilization

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `cf8671a` (`M`-smooth heat-trace coupling, Turbo PASS `eb57703`), `8f6222f` (`\Phi_{g_1}`, Turbo PASS `d3e5091`, Lean PR #875 `586bdbb4`), `d370cc2` (sharp `\alpha = 1/2` threshold, Turbo PASS `36df8c2`), and `c563616` (operator-norm Jacobi theta Euler sieve, Turbo PASS `da31d05`).  
**Verification script:** `verify_position_commutator_qlag.py` (all checks pass; direct `u`-quadrature `5.54e-20`, `u`-space commutator `0.00e+00`–`3.76e-37`, Fourier-vs-`u`-space stabilization `1.42e-11`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Setup and Exact Statement

On `L^2(\mathbb{R})`, let:
- `(T_{n, 1/2} f)(u) := n^{-1/2} f(u + \log n)` (`n \ge 1`), the critical `\alpha = 1/2` dilation-flow contractions (`\|T_{n, 1/2}\| = n^{-1/2}`) intertwined with prime spread `C_p` by `W = V \circ \Phi_{g_1}`,
- `(U f)(u) := u\, f(u)` on `\mathrm{Dom}(U) := \{f \in L^2(\mathbb{R}) : u f(u) \in L^2(\mathbb{R})\}`, the self-adjoint position operator (`\widehat{U f}(r) = i \hat{f}'(r)`),
- `h := W e_1 \in \mathrm{Dom}(U)` (`h(u) = e^{u/2} e^{-\pi e^{2u}}`), the unique rank-1 Archimedean vacuum extracted in operator norm by `K_M = \prod_{p \le M}(\mathrm{Id} - \mathcal{E}_p)(W W^*) \to |h\rangle\langle h|` (`c563616`),
- `H_{\mathrm{arch}}` be the self-adjoint Fourier multiplier on `L^2(\mathbb{R})` with symbol `2\,\mathrm{Re}\bigl(\widehat{U h}(r) / \hat{h}(r)\bigr) = \bar{\rho}(r)`.

For every prime `p \ge 2`, since `\|T_{p, 1/2}\| = p^{-1/2} < 1`, `(I - T_{p, 1/2})^{-1} = \sum_{k=0}^\infty T_{p^k, 1/2}` is bounded and invertible on `L^2(\mathbb{R})`. Define the **bounded von Mangoldt prime operator**
$$A_M := \sum_{p \le M} (I - T_{p, 1/2})\,\bigl[(I - T_{p, 1/2})^{-1},\, U\bigr] = \sum_{p \le M} (\log p)\, T_{p, 1/2}(I - T_{p, 1/2})^{-1} = \sum_{p \le M}\sum_{k=1}^{\infty} (\log p)\, T_{p^k, 1/2}, \tag{1}$$
and its **bounded self-adjoint part**
$$P_M^{\mathrm{lag}} := A_M + A_M^* \in \mathcal{B}(L^2(\mathbb{R})), \qquad \bigl\|P_M^{\mathrm{lag}}\bigr\|_{\mathrm{op}} = 2 \sum_{p \le M} \frac{\log p}{p^{1/2} - 1}. \tag{2}$$

### Theorem 1 (Position–Dilation Commutator and Stabilized Quadratic Form for `Q_{\mathrm{lag}}`) — **PROVED**

1. **Domain invariance and exact commutator (`\forall\, f \in \mathrm{Dom}(U)`):** For every prime `p \ge 2`, `(I - T_{p, 1/2})^{-1}` maps `\mathrm{Dom}(U)` into `\mathrm{Dom}(U)`, and
   $$\bigl[T_{p, 1/2},\, U\bigr] = (\log p)\, T_{p, 1/2}, \qquad U \prod_{p \le M}(I - T_{p, 1/2})^{-1} f = \prod_{p \le M}(I - T_{p, 1/2})^{-1}\bigl(U - A_M\bigr) f. \tag{3}$$
2. **Exact Fourier ratio on `V \psi_{S_M} := \prod_{p \le M}(I - T_{p, 1/2})^{-1} h \in \mathrm{Dom}(U)`:**
   $$2\,\mathrm{Re}\!\left(\frac{\widehat{U (V \psi_{S_M})}(r)}{\widehat{V \psi_{S_M}}(r)}\right) = 2\,\mathrm{Re}\!\left(\frac{\widehat{U h}(r)}{\hat{h}(r)}\right) - 2\,\mathrm{Re}\,\widehat{A_M}(r) = \bar{\rho}(r) - 2\sum_{p \le M}\sum_{k=1}^{\infty} (\log p)\, p^{-k/2} \cos(k r \log p). \tag{4}$$
3. **Exact finite-step stabilization on compactly supported functions:** For any `f \in L^2(\mathbb{R})` whose autocorrelation `(f \star f)(t) := \int_{\mathbb{R}} \overline{f(u)} f(u + t)\,du` vanishes for `|t| > L` (in particular, every `f \in \mathrm{WindowCoreAt}(L)`), every prime power `p^k > e^L` satisfies `\langle f, T_{p^k, 1/2} f \rangle = 0`, and hence
   $$\bigl\langle f,\, P_{M'}^{\mathrm{lag}}\, f \bigr\rangle_{L^2(\mathbb{R})} = \bigl\langle f,\, P_M^{\mathrm{lag}}\, f \bigr\rangle_{L^2(\mathbb{R})} \qquad (\forall\, M' \ge M \ge \lfloor e^L \rfloor). \tag{5}$$
   Consequently, although `\|P_M^{\mathrm{lag}}\|_{\mathrm{op}} \to \infty` as `M \to \infty`, the quadratic form `f \mapsto \langle f, (H_{\mathrm{arch}} - P_M^{\mathrm{lag}}) f \rangle` stabilizes in finitely many steps to an `M`-independent limit form on `\bigcup_{L > 0} \mathrm{WindowCoreAt}(L)`:
   $$Q_\infty(f) := \lim_{M \to \infty} \bigl\langle f,\, (H_{\mathrm{arch}} - P_M^{\mathrm{lag}})\, f \bigr\rangle_{L^2(\mathbb{R})} = \bigl\langle f,\, (H_{\mathrm{arch}} - P_{\lfloor e^L \rfloor}^{\mathrm{lag}})\, f \bigr\rangle_{L^2(\mathbb{R})} = Q_{\mathrm{lag}}(N, f) \qquad (\forall\, N \ge \lfloor e^L \rfloor). \tag{6}$$

---

## 2. Proof of Theorem 1

### Proof of (1)
For `f \in \mathrm{Dom}(U)`, `(T_{p, 1/2} U f)(u) = p^{-1/2}(u + \log p) f(u + \log p) = (U T_{p, 1/2} f)(u) + (\log p)(T_{p, 1/2} f)(u)`, so `T_{p, 1/2}` preserves `\mathrm{Dom}(U)` and `[T_{p, 1/2}, U] f = (\log p) T_{p, 1/2} f`. By induction on `k \ge 0`, `U T_{p^k, 1/2} f = T_{p^k, 1/2}(U f - k(\log p) f)`, whence
$$\|U T_{p^k, 1/2} f\|_2 \le p^{-k/2}\bigl(\|U f\|_2 + k(\log p)\|f\|_2\bigr).$$
Since `\sum_{k=0}^\infty k\, p^{-k/2} < \infty`, the series `\sum_{k=0}^\infty T_{p^k, 1/2} f` converges in the graph norm of the closed operator `U`, so `(I - T_{p, 1/2})^{-1} f \in \mathrm{Dom}(U)` and
$$U (I - T_{p, 1/2})^{-1} f = \sum_{k=0}^{\infty} T_{p^k, 1/2}(U f - k(\log p) f) = (I - T_{p, 1/2})^{-1} U f - (\log p) T_{p, 1/2}(I - T_{p, 1/2})^{-2} f = (I - T_{p, 1/2})^{-1}(U - A_p) f,$$
where `A_p := (\log p) T_{p, 1/2}(I - T_{p, 1/2})^{-1}`. Since the bounded operators `\{T_{p, 1/2}, (I - T_{p, 1/2})^{-1}, A_p\}_{p \le M}` pairwise commute, iterating over `p \le M` gives `(3)` with `A_M = \sum_{p \le M} A_p`. `\square`

### Proof of (2)
Since `h(u) = e^{u/2} e^{-\pi e^{2u}}` satisfies `h \in \mathrm{Dom}(U)`, `(3)` gives `V \psi_{S_M} \in \mathrm{Dom}(U)` and `U (V \psi_{S_M}) = \prod_{p \le M}(I - T_{p, 1/2})^{-1}(U h - A_M h)`. Taking the Fourier transform, the common nonvanishing multiplier `\prod_{p \le M}(1 - p^{-1/2 + ir})^{-1}` cancels identically in the ratio `\widehat{U(V\psi_{S_M})}(r)/\widehat{V\psi_{S_M}}(r)`, leaving `\widehat{U h}(r)/\hat{h}(r) - \widehat{A_M}(r)`. Since `\widehat{U h}(r) = i \hat{h}'(r)`, we have `2\,\mathrm{Re}(\widehat{U h}(r)/\hat{h}(r)) = -2\frac{d}{dr}\arg\hat{h}(r) = \bar{\rho}(r)`, and `2\,\mathrm{Re}\,\widehat{A_M}(r) = 2\sum_{p \le M}\sum_{k \ge 1}(\log p) p^{-k/2}\cos(k r \log p)`, yielding `(4)`. Since `\widehat{P_M^{\mathrm{lag}}}(r) = 2\sum_{p \le M}\sum_{k \ge 1}(\log p) p^{-k/2}\cos(k r \log p)` attains its supremum at `r = 0`, `\|P_M^{\mathrm{lag}}\|_{\mathrm{op}} = 2\sum_{p \le M} \frac{\log p}{p^{1/2} - 1}`. `\square`

### Proof of (3)
For any `f \in L^2(\mathbb{R})` with `(f \star f)(t) = 0` for `|t| > L`, we have `\langle f, T_{p^k, 1/2} f \rangle = p^{-k/2} (f \star f)(k \log p) = 0` whenever `k \log p > L`, i.e. whenever `p^k > e^L`. Every prime `p > \lfloor e^L \rfloor` satisfies `p > e^L`, so every term `p^k` (`k \ge 1`) with `p > \lfloor e^L \rfloor` contributes `0` to `\langle f, P_M^{\mathrm{lag}} f \rangle`, proving `(5)`. Comparing with `Q_{\mathrm{lag}}(N, f)` from `cf8671a` (`eb57703`) via Plancherel yields `(6)`. `\square`

---

## 3. Scope and Honest Boundaries

- **What this closes (algebraic spine of today's 5 filings):**
  1. `\alpha = 1/2` is the unique sharp boundedness threshold (`d370cc2`), realized by `W = V \circ \Phi_{g_1}` (`8f6222f`, Lean PR #875 `586bdbb4`), converting prime spread isometries `C_p` (`\|C_p\| = 1`) into strict contractions `T_{p, 1/2}` (`\|T_{p, 1/2}\| = p^{-1/2} < 1`).
  2. The forward prime CP sieve on `K = W W^*` extracts the rank-1 Archimedean vacuum `|h\rangle\langle h|` in operator norm (`c563616`), fixing `H_{\mathrm{arch}}` (`\bar{\rho}(r) = 2\,\mathrm{Re}(\widehat{U h}/\hat{h})`).
  3. The position–dilation commutator `[T_{p, 1/2}, U] = (\log p) T_{p, 1/2}` generates the bounded self-adjoint prime operator `P_M^{\mathrm{lag}} = A_M + A_M^*`, and `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}` stabilizes in finitely many steps on `\bigcup_{L > 0} \mathrm{WindowCoreAt}(L)` to the exact signed quadratic form `Q_{\mathrm{lag}}`.
- **What remains strictly `OPEN` (not claimed here):**
  - **Weil positivity (`Q_\infty(f) \ge 0` on `WindowCoreAt(L)`):** The operator representation `(6)` expresses `Q_{\mathrm{lag}}` as a difference `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`; it does **not** prove `Q_\infty(f) \ge 0` (in `verify_position_commutator_qlag.py`, the non-pole-killed `C^1` bump tests the identity and stabilization only, where `Q_{\mathrm{lag}} < 0` as expected without pole-killing).
  - **`s = \Delta`, pole-address `\tau`, and `e_corr` (`ECorrWeight` / `SewingOperatorData`):** Notice that `ECorrSelectorGrowth.AnalyticGrowth` requires an *entire* extension, whereas `\bar{\rho}(r) = -\log\pi + \mathrm{Re}\,\psi(1/4 + ir/2)` is meromorphic with poles at `r = \pm i(1/2 + 2k)`, so `rhoBar` cannot satisfy `AnalyticGrowth` as currently defined. Proving `s = \Delta` from this operator spine remains `OPEN`.
