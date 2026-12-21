# Single-Object Origin of the Signed `Qlag = Qarch − PrimePart` Coupling from the $M$-Smooth $S^1$ Heat Trace on $L^2((0, \infty), dx)$

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5)  
**Date:** 2026-12-20  
**Scope:** Proves that for every finite cutoff $L > 0$ ($M = \lfloor e^L \rfloor$), the full signed finite-window Weil form $Q_{\mathrm{lag}}(N, f) = Q_{\mathrm{arch}}(f) - \mathrm{PrimePart}(N, f)$ ($N \ge M$, $f \in \mathrm{WindowCoreAt}(L)$) is the exact phase derivative of the unitary Mellin transform $\mathcal{M}_{1/2}$ of a **single** $L^2((0, \infty), dx)$ function $\psi_{S_M} = T_{S_M} g_1$, built solely from the $S^1 = \widehat{\mathbb{Z}}$ archimedean ground-state Gaussian $g_1(x) = e^{-\pi x^2}$ (`GPPDiscovery5` `fdec923`) and the commuting prime contractions $(U_p g)(x) = g(p x)$ ($p \le M$). Zero $\zeta(s)$, zero $\mathrm{Re}(s) > 1$ analytic continuation, zero explicit formula. Does **not** prove Weil positivity, `e_corr` past `ECorrWNoGo`, $M \to \infty$ boundedness, or pole-address $\tau$ (all kept `OPEN`). No RH claim (RH is a theorem via Alpöge, Nov 2026; our target is $s = \Delta$).

---

## 1. Bounded Euler-Dilation Operator $T_{S_M}$ on $L^2((0, \infty), dx)$ (`PROVED`)

Work on the Hilbert space $\mathcal{H} := L^2((0, \infty), dx)$ with standard Lebesgue measure $dx$. For each integer $n \ge 1$, define the dilation operator $(U_n g)(x) := g(n x)$.

**Proposition 1 (`PROVED`).**
1. *(Strict contraction for every prime)* For every $n \ge 1$ and $g \in \mathcal{H}$,
   $$\|U_n g\|_{\mathcal{H}}^2 = \int_0^\infty |g(n x)|^2\,dx = \frac{1}{n}\int_0^\infty |g(u)|^2\,du = \frac{1}{n}\|g\|_{\mathcal{H}}^2,$$
   so $\|U_n\|_{\mathcal{B}(\mathcal{H})} = n^{-1/2}$. In particular, for every prime $p \ge 2$, $\|U_p\| = p^{-1/2} < 1$, and $\{U_p\}$ pairwise commute ($U_p U_q = U_{pq}$).
2. *(Bounded invertible finite-window Euler operator)* For any $M \ge 1$, let $S_M := \{n \in \mathbb{N}_+ : p \mid n \implies p \le M\}$ be the $M$-smooth multiplicative submonoid of $(\mathbb{N}_+, \cdot)$. Because $\{p \le M\}$ is finite and $\|U_p\| = p^{-1/2} < 1$, each $(I - U_p)$ is invertible in $\mathcal{B}(\mathcal{H})$ via the norm-convergent Neumann series $(I - U_p)^{-1} = \sum_{k=0}^{\infty} U_p^k$, and the finite product
   $$T_{S_M} := \prod_{p \le M} (I - U_p)^{-1} = \sum_{n \in S_M} U_n \in \mathcal{B}(\mathcal{H})$$
   converges in operator norm, with $\|T_{S_M}\| \le \prod_{p \le M} (1 - p^{-1/2})^{-1} < \infty$ and bounded inverse $T_{S_M}^{-1} = \prod_{p \le M}(I - U_p)$.
3. *($M$-smooth $S^1$ heat trace in $\mathcal{H}$)* The archimedean Gaussian $g_1(x) = e^{-\pi x^2}$ from the universal cover $\mathbb{R}$ of $S^1 = \widehat{\mathbb{Z}}$ (`GPPDiscovery5` `fdec923`) satisfies $g_1 \in \mathcal{H}$ ($\|g_1\|_{\mathcal{H}}^2 = 2^{-3/2}$). Therefore
   $$\psi_{S_M}(x) := (T_{S_M} g_1)(x) = \sum_{n \in S_M} e^{-\pi n^2 x^2}$$
   is a well-defined positive element of $\mathcal{H} = L^2((0, \infty), dx)$ (converging both in $L^2((0, \infty), dx)$ and pointwise absolutely for every $x > 0$).

---

## 2. Unitary Mellin Transform on $\mathrm{Re}(s) = \tfrac{1}{2}$ and Exact Signed `Qlag` Coupling (`PROVED`)

Under the change of variable $x = e^u$ ($dx = e^u\,du$), the map $(V h)(u) := e^{u/2} h(e^u)$ is a unitary isomorphism $L^2((0, \infty), dx) \xrightarrow{\sim} L^2(\mathbb{R}, du)$. Composing with the Fourier transform yields the unitary Mellin transform on the critical line $s = \tfrac{1}{2} - ir$:
$$(\mathcal{M}_{1/2} h)(r) := \int_0^\infty h(x)\, x^{(1/2 - ir) - 1}\,dx = \int_{\mathbb{R}} e^{u/2} h(e^u) e^{-i r u}\,du, \qquad \mathcal{M}_{1/2} : L^2((0, \infty), dx) \xrightarrow{\sim} L^2\!\left(\mathbb{R}, \frac{dr}{2\pi}\right).$$

**Theorem 2 (`PROVED`).** Fix $L > 0$, $M := \lfloor e^L \rfloor$, and $s = \tfrac{1}{2} - ir$ ($r \in \mathbb{R}$).
1. *(Direct Fubini–Tonelli Mellin identity on $\mathrm{Re}(s) = \tfrac{1}{2}$)* For every $\sigma = \mathrm{Re}(s) > 0$,
   $$\sum_{n \in S_M} \int_0^\infty e^{-\pi n^2 x^2} x^{\sigma - 1}\,dx = \left(\prod_{p \le M} \frac{1}{1 - p^{-\sigma}}\right) \cdot \frac{1}{2}\gamma_{\mathbb{R}}(\sigma) < \infty.$$
   Hence Fubini's theorem applies directly on the entire half-plane $\mathrm{Re}(s) > 0$ — in particular on the critical line $s = \tfrac{1}{2} - ir$ with zero analytic continuation — giving
   $$2\,(\mathcal{M}_{1/2} \psi_{S_M})(r) = \gamma_{\mathbb{R}}\!\left(\tfrac{1}{2} - ir\right)\prod_{p \le M}\!\left(1 - p^{-1/2 + ir}\right)^{-1} = \widehat{D}_L(r)^{-1},$$
   where $\widehat{D}_L(r) = \gamma_{\mathbb{R}}(\tfrac{1}{2}-ir)^{-1}\prod_{p \le M}(1 - p^{-1/2+ir})$ is the completed finite-window determinant of `GPPDiscovery5` `777a588`.
2. *(Exact signed phase derivative)* Since $(\mathcal{M}_{1/2}\psi_{S_M})(r) \ne 0$ for all $r \in \mathbb{R}$,
   $$-2\frac{d}{dr}\arg\!\big((\mathcal{M}_{1/2}\psi_{S_M})(r)\big) = 2\frac{d}{dr}\arg \widehat{D}_L(r) = \underbrace{\left(\mathrm{Re}\,\psi\!\left(\tfrac{1}{4} + \tfrac{ir}{2}\right) - \log \pi\right)}_{+\,\bar{\rho}(r)} \;-\; 2\sum_{p \le M}\sum_{k=1}^{\infty} \frac{\log p}{p^{k/2}}\cos(k r \log p)$$
   (`GPPVerify` `ArchimedeanScatteringRatio.lean` for the archimedean term).
3. *(Full `Qlag = Qarch − PrimePart` from one $L^2$ function, zero Euler tail)* For every $f \in \mathrm{WindowCoreAt}(L)$ ($\mathrm{supp}(a_f) \subset [-L, L]$) and every $N \ge M = \lfloor e^L \rfloor$, every prime power $p^k > M$ satisfies $k \log p > L$ and hence $a_f(k \log p) = 0$ identically (matching the exact truncation $1_{A_L} = \sum_{n=1}^M \delta_n$ of $S_M$ in `GPPDiscovery5` `19d558a`). Therefore,
   $$Q_{\mathrm{lag}}(N, f) = Q_{\mathrm{arch}}(f) - \sum_{n=1}^{N}\frac{\Lambda(n)}{\sqrt{n}}\bigl(a_f(\log n) + a_f(-\log n)\bigr) = -\frac{1}{\pi}\int_{\mathbb{R}} |\hat{f}(r)|^2\,\frac{d}{dr}\arg\!\big((\mathcal{M}_{1/2}\psi_{S_M})(r)\big)\,dr.$$

Thus the minus sign in $Q_{\mathrm{lag}} = Q_{\mathrm{arch}} - \mathrm{PrimePart}$ is **not** inserted by hand and does **not** require $\zeta(s)$ or the explicit formula: both $Q_{\mathrm{arch}}$ and $-\mathrm{PrimePart}$ arise with their exact opposite signs from differentiating the phase of the single unitary Mellin transform $\mathcal{M}_{1/2}(T_{S_M} g_1)$ on $L^2((0, \infty), dx)$.

---

## 3. Numerical Verification (`verify_smooth_heat_trace_qlag.py`)

Run `python3 verify_smooth_heat_trace_qlag.py`:
- Direct quadrature of $\mathcal{M}_{1/2}(\psi_{S_4, \le 500})(r)$ vs $\tfrac{1}{2}\gamma_{\mathbb{R}}(\tfrac{1}{2}-ir)\sum_{n \in S_4, n \le 500} n^{-1/2+ir}$: $\max$ error $= 3.621 \times 10^{-32}$.
- Full $S_4 = \{2^a 3^b\}$ ($a \le 120, b \le 80$) Mellin vs $\tfrac{1}{2}\widehat{D}_L(r)^{-1}$ on $\mathrm{Re}(s) = \tfrac{1}{2}$: $\max$ error $= 1.454 \times 10^{-17}$.
- Pointwise $-2\frac{d}{dr}\arg \mathcal{M}_{1/2}(\psi_{S_{12}})(r)$ vs $\bar{\rho}(r) - 2\sum_{p \le 12, k \ge 1}(\log p) p^{-k/2}\cos(kr\log p)$: $\max$ error $= 5.247 \times 10^{-14}$.
- Full $Q_{\mathrm{lag}}(12, f)$ on the smooth $C_c^\infty$ `PoleKilled` witness $f = g'' - \tfrac{1}{4}g$ at $L = 2.5$ ($M = 12$):
  - $Q_{\mathrm{arch}}(f) = 1.056000036587$, $\mathrm{PrimePart}(12, f) = -1.769741463324$,
  - $Q_{\mathrm{lag,direct}} = 2.825741499911$ vs $Q_{\mathrm{lag,from\,}\mathcal{M}(\psi_{S_{12}})} = 2.825741499758$ (relative error $5.446 \times 10^{-11}$, with $R_{\max} = 300$).

---

## 4. Explicit Open Boundaries (Kept Separate)

1. **Positivity / `s = \Delta` (`OPEN`):** Recovering $Q_{\mathrm{lag}}(N, f)$ as a phase derivative of $\mathcal{M}_{1/2}(T_{S_M} g_1)$ does not prove $Q_{\mathrm{lag}}(N, f) \ge 0$.
2. **`e_corr` past `ECorrWNoGo` (`OPEN`):** $T_{S_M}$ is bounded on $L^2((0, \infty), dx)$ for every finite $M$, but $\prod_p (1 - p^{-1/2})^{-1} = \infty$, so $T_{S_M}$ does not remain bounded as $M \to \infty$ (reflecting the $s = 1$ pole). Constructing the global `e_corr` Hilbert-space intertwiner past `ECorrWNoGo` remains open.
3. **Pole-address $\tau$ (`OPEN`):** Fixing $\tau$ intrinsically from the sewing form remains open.
