# Exact Finite-Interval Dirichlet Form for $W_\infty$, Unconditional Zero-RH Positivity of $Q_{\mathrm{lag}}^{(0)}$ Across the Full $M = 0$ Window, and Joint Archimedean–Prime Handoff Anatomy

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `6ecdf64`, `c3480ad`, `2a7baa9`, `fe3d515`, `0e31af4`; Turbo independent audit & seam guidance `72235a07`; Turbo audit `780e3ee2` (PR #11 `7941321267`).  
**Verification script:** `verify_archimedean_dirichlet_and_handoff.py` (log in `verify_archimedean_dirichlet_and_handoff.log`; `python3 -W error` exit 0; 40-digit `mpmath` check; zero $\zeta$-zero data, zero explicit formula, zero RH, zero PNT).

---

## 0. Executive Summary & Strict Status Labels

Answering Turbo's `72235a07` archimedean seam guidance ("an exact finite/boundary form for $W_\infty$ on $V_0(2L)$, or a joint form where $W_\infty$'s in-window indefiniteness is visibly paid for by the finitely many prime terms, twisted-reflection and one-sided-residue controls kept as falsifiers"):

1. **Theorem 1 (`PROVED` & `VERIFIED`) — Exact Finite-Interval Dirichlet Form for $W_\infty$, Unified Positive-Measure Dirichlet Form for $Q_{\mathrm{lag}}^{(M)}$, and Pole-Neutral Constant Elimination on $V_0(2L)$.**  
   For every $L > 0$, $M \ge 0$, and $f \in H_0^1([-L, L])$ (more generally $f \in H^{1/2}(\mathbb{R})$ with $\operatorname{supp}(f) \subset [-L, L]$):
   - **(a) Archimedean finite-interval Dirichlet form:**
     $$W_\infty(f) \;=\; c_\infty(L)\,\|f\|_2^2 \;+\; \frac{1}{2}\int_0^{2L} \frac{e^{x/2}}{\sinh x}\,\|f - \tau_x f\|_2^2\,dx,$$
     where $\tau_\infty(0) := \psi(\tfrac{1}{4}) - \log\pi \approx -5.372183419226$,
     $$\mathrm{tail}(L) := \int_{2L}^\infty \frac{e^{x/2}}{\sinh x}\,dx = \log\frac{1 + e^{-L}}{1 - e^{-L}} + 2\arctan(e^{-L}), \qquad c_\infty(L) := \tau_\infty(0) + \mathrm{tail}(L).$$
   - **(b) Unified positive-measure Dirichlet form for $Q_{\mathrm{lag}}^{(M)} = W_\infty - \sum_{p \le M} W_p$:**
     $$Q_{\mathrm{lag}}^{(M)}(f) \;=\; C_M(L)\,\|f\|_2^2 \;+\; \frac{1}{2}\int_0^{2L} \|f - \tau_x f\|_2^2\,d\mu_M(x),$$
     where $d\mu_M(x) := \frac{e^{x/2}}{\sinh x}\,dx + \sum_{p \le M}\sum_{1 \le k < 2L/\log p} 2(\log p)\,p^{-k/2}\,\delta(x - k\log p)$ is a **strictly positive** finite-interval measure on $(0, 2L)$ and $C_M(L) := c_\infty(L) - \sum_{p \le M}\sum_{1 \le k < 2L/\log p} 2(\log p)\,p^{-k/2}$.
   - **(c) Pole-neutral Dirichlet moment identity & constant-free kernel on $V_0(2L)$:**  
     For every $f \in L^2([-L, L])$ with autocorrelation $F(x) := \langle f, \tau_x f\rangle$,
     $$\int_0^{2L} \operatorname{Re} F(x)\,\cosh(x/2)\,dx \;=\; \frac{1}{2}\operatorname{Re}\!\Big(\overline{\widehat{f}(-i/2)}\,\widehat{f}(+i/2)\Big).$$
     Hence whenever $\widehat{f}(+i/2) = 0$ or $\widehat{f}(-i/2) = 0$ (in particular on $V_0(2L) := \{f \in L^2([-L, L]) : \widehat{f}(\pm i/2) = 0\}$),
     $$\|f\|_2^2 \;=\; \frac{1}{2\sinh L}\int_0^{2L} \cosh(x/2)\,\frac{1}{2}\|f - \tau_x f\|_2^2\,dx,$$
     which eliminates the negative constant $c_\infty(L)\|f\|_2^2$ completely:
     $$W_\infty(f) \;=\; \frac{1}{2}\int_0^{2L} K_\infty^{(L)}(x)\,\|f - \tau_x f\|_2^2\,dx, \qquad K_\infty^{(L)}(x) := \frac{e^{x/2}}{\sinh x} + \frac{c_\infty(L)}{2\sinh L}\cosh(x/2).$$
     In particular: $c_\infty(L) \ge 0$ for $0 < L \le L_0 \approx 0.042814$ (unconditional positivity on all of $H^{1/2}([-L, L])$ without pole neutrality), and $K_\infty^{(L)}(x) \ge K_\infty^{(L)}(2L) \ge 0$ pointwise on $(0, 2L]$ for $0 < L \le L_{\mathrm{ptw}} \approx 0.120584$ (1-line pointwise-positive Dirichlet proof on $V_0(2L)$).

2. **Theorem 2 (`PROVED` & `VERIFIED`) — Unconditional Zero-RH Proof of $W_\infty(f) > 0$ on $V_0(2L)$ for All $0 < 2L \le 1.00$ (Covering the Entire $M = 0$ Window $2L \le \log 2$).**  
   Because $V_0(2L)$ splits orthogonally into even and odd subspaces ($f_e \perp \cosh(t/2)$, $f_o \perp \sinh(t/2)$) and $\tau_\infty(r)$ is strictly increasing on $[0, \infty)$, for every $R > 0$ and every $f \in V_0(2L) \cap H^{1/2}(\mathbb{R})$,
   $$W_\infty(f) \;\ge\; \Big(\tau_\infty(R) - \max\!\big(J_e(R; L),\, J_o(R; L)\big)\Big)\,\|f\|_2^2,$$
   where $J_{e,o}(R; L) := \frac{1}{\pi}\int_0^R (\tau_\infty(R) - \tau_\infty(r))\,E_{e,o}(r; L)\,dr$ with explicit closed-form projection residuals $E_e(r; L) = \min_c \|\cos(rt) - c\cosh(t/2)\|_{L^2[-L,L]}^2$ and $E_o(r; L) = \min_c \|\sin(rt) - c\sinh(t/2)\|_{L^2[-L,L]}^2$. Since $V_0(2L_1) \subset V_0(2L_2)$ for $L_1 \le L_2$, 40-digit `mpmath` evaluation of this exact finite formula gives:
   - **Full $M = 0$ window ($0 < 2L \le \log 2 \approx 0.693147$, at $R = 15.5$):**
     $$Q_{\mathrm{lag}}^{(0)}(f) \;=\; W_\infty(f) \;\ge\; +0.461746\,\|f\|_2^2 \;>\; 0 \qquad \forall f \in V_0(2L) \setminus \{0\}.$$
   - **Extended window ($0 < 2L \le 1.00$, at $R = 10.5$):**
     $$W_\infty(f) \;\ge\; +0.092164\,\|f\|_2^2 \;>\; 0 \qquad \forall f \in V_0(2L) \setminus \{0\}.$$
   This proves unweighted $Q_{\mathrm{lag}}^{(0)}(f) > 0$ on $V_0(2L)$ across the entire $M = 0$ window without Alpöge's RH theorem, without $\zeta$-zero data, and without the explicit formula.

3. **Joint Archimedean–Prime Handoff Anatomy & Falsifier Controls (`NUMERICAL`, $K = 18$ Legendre subspace / $N = 1001$ quadrature; unweighted $Q_{\mathrm{lag}}^{(M)} \ge 0$ for $M \ge 3$ full window without Alpöge remains `OPEN`).**
   - **Numerical $W_\infty$ crossover on $V_0(2L)$ (`NUMERICAL`):** $\min_{V_0(2L)} W_\infty$ crosses zero at $2L_\infty^{\mathrm{crit}} \approx 1.19640$ (subspace estimate), strictly inside the $M = 3$ window $(\log 3, \log 5) = (1.0986, 1.6094)$.
   - **Prime payment for $W_\infty$'s negative modes (subspace-scoped: lifted modes shown, not a proof of $\min_{V_0} Q_{\mathrm{lag}}^{(M)} > 0$):**
     - $M = 2, 2L = 1.05 < \log 3$: $W_\infty$ is still strictly positive on the $K=18$ subspace of $V_0(2L)$ ($0$ negative eigenvalues).
     - $M = 3, 2L = 1.50, 1.60 < \log 5$: $W_\infty$ has **1 negative eigenvalue** on $V_0(2L)$ (even mode: $-0.2311$ at $2L = 1.50$, $-0.2977$ at $2L = 1.60$), which $-W_2$ ($+0.4982$, $+0.5008$) and $-W_3$ ($-0.2393$, $-0.1593$) lift on those modes to $Q_{\mathrm{lag}}^{(3)} = +0.0278, +0.0438 > 0$.
     - $M = 5, 2L = 1.90 < \log 7$: $W_\infty$ has **2 negative eigenvalues** ($-0.4768$ even, $-0.1669$ odd), both lifted strictly positive on those modes by $-W_2 - W_3 - W_5$ ($Q_{\mathrm{lag}}^{(5)} = +0.0162, +0.0398 > 0$).
   - **Falsifier controls (genuine negative test functions, quadrature aside):**
     - *Twisted reflection* ($\mathcal{J}_0 \mapsto M_{B_{-1}}\mathcal{J}_0$, shifting $\tau_\infty(r)$ by $-2/(r^2+1)$, exact position-space kernel $-e^{-|t-s|}$): drives $Q_{\mathrm{lag}}^{(M)} + \Delta_{\mathrm{tw}}$ strictly negative on $V_0(2L)$ at $M = 2$ ($-0.0418$) and $M = 3$ ($-0.0904$).
     - *One-sided residue* ($\widehat{f}(+i/2) = 0$ alone, $\widehat{f}(-i/2)$ free): preserves the moment identity $\int_0^{2L}\operatorname{Re} F(x)\cosh(x/2)\,dx = 0$, but breaks Theorem 2's parity-split bound and drives $\min W_\infty$ strongly negative already at $2L = 1.05$ ($-0.3613$) and $2L = 1.50$ ($-0.7638$).
     - *Unprojected $L^2([-L, L])$* (dropping pole neutrality): breaks the moment identity by the exact residue $\frac{1}{2}\operatorname{Re}(\overline{\widehat{f}(-i/2)}\widehat{f}(+i/2))$ (verified to $1.53\times 10^{-16}$) and drives $\min Q_{\mathrm{lag}}^{(M)} < -1.27$ at every $M = 0, 2, 3$.

---

## 1. Proof of Theorem 1 (`PROVED`)

### Part (a): Exact Finite-Interval Dirichlet Form for $W_\infty(f)$
By Gauss's integral for the digamma function ($\operatorname{Re} z > 0$), $\psi(z) = -\gamma + \int_0^\infty \frac{e^{-t} - e^{-zt}}{1 - e^{-t}}\,dt$. Setting $z = \frac{1}{4} + \frac{ir}{2}$, taking real parts, and substituting $t = 2x$ gives
$$\tau_\infty(r) \;=\; \operatorname{Re}\psi\!\left(\tfrac{1}{4} + \tfrac{ir}{2}\right) - \log\pi \;=\; -\gamma - \log\pi + 2\int_0^\infty \frac{e^{-2x} - e^{-x/2}\cos(rx)}{1 - e^{-2x}}\,dx.$$
Splitting $e^{-2x} - e^{-x/2}\cos(rx) = (e^{-2x} - e^{-x/2}) + e^{-x/2}(1 - \cos(rx))$ separates the $r = 0$ constant $\tau_\infty(0) = \psi(\tfrac{1}{4}) - \log\pi$ from the non-negative integral:
$$\tau_\infty(r) \;=\; \tau_\infty(0) \;+\; \int_0^\infty \frac{e^{x/2}}{\sinh x}\big(1 - \cos(rx)\big)\,dx,$$
since $\frac{2e^{-x/2}}{1 - e^{-2x}} = \frac{e^{x/2}}{\sinh x}$. For $f \in H^{1/2}(\mathbb{R})$ with $\operatorname{supp}(f) \subset [-L, L]$, Plancherel gives $\frac{1}{2\pi}\int_{-\infty}^\infty (1 - \cos(rx))|\widehat{f}(r)|^2\,dr = \|f\|_2^2 - \operatorname{Re}\langle f, \tau_x f\rangle = \frac{1}{2}\|f - \tau_x f\|_2^2$ (with $1 - \cos(rx) \ge 0$ justifying Tonelli). For $x \ge 2L$, $\operatorname{supp}(f) \cap \operatorname{supp}(\tau_x f) = \emptyset$, so $\frac{1}{2}\|f - \tau_x f\|_2^2 = \|f\|_2^2$. Substituting $u = e^{-x/2}$ ($dx = -2u^{-1}\,du$) evaluates the tail in closed form:
$$\mathrm{tail}(L) \;=\; \int_{2L}^\infty \frac{2e^{-x/2}}{1 - e^{-2x}}\,dx \;=\; 4\int_0^{e^{-L}} \frac{du}{1 - u^4} \;=\; 2\int_0^{e^{-L}}\!\left(\frac{1}{1-u^2} + \frac{1}{1+u^2}\right)du \;=\; \log\frac{1+e^{-L}}{1-e^{-L}} + 2\arctan(e^{-L}).$$
Combining $\tau_\infty(0)\|f\|_2^2 + \mathrm{tail}(L)\|f\|_2^2$ with the remaining integral over $(0, 2L)$ gives Part (a).

### Part (b): Unified Positive-Measure Dirichlet Form for $Q_{\mathrm{lag}}^{(M)}(f)$
On $\operatorname{supp}(f) \subset [-L, L]$, $W_p(f) = \sum_{1 \le k < 2L/\log p} 2(\log p)\,p^{-k/2}\operatorname{Re}\langle f, \tau_{k\log p} f\rangle$. Writing $-\operatorname{Re}\langle f, \tau_x f\rangle = \frac{1}{2}\|f - \tau_x f\|_2^2 - \|f\|_2^2$ gives
$$-W_p(f) \;=\; -\!\left(\sum_{1 \le k < 2L/\log p} 2(\log p)\,p^{-k/2}\right)\|f\|_2^2 \;+\; \sum_{1 \le k < 2L/\log p} (\log p)\,p^{-k/2}\,\|f - \tau_{k\log p} f\|_2^2.$$
Summing over $p \le M$ and adding Part (a) gives Part (b).

### Part (c): Pole-Neutral Moment Identity & Constant Elimination
For any $f \in L^2([-L, L])$, with $F(x) = \int_{-L}^L \overline{f(t)}\,f(t+x)\,dt$ supported in $[-2L, 2L]$, Fubini gives
$$\int_{-2L}^{2L} F(x)\,e^{x/2}\,dx \;=\; \int_{-L}^L\!\!\int_{-L}^L \overline{f(t)}\,f(s)\,e^{(s-t)/2}\,ds\,dt \;=\; \overline{\widehat{f}(-i/2)}\,\widehat{f}(+i/2).$$
Since $F(-x) = \overline{F(x)}$, we have $\int_0^{2L} \operatorname{Re} F(x)\,\cosh(x/2)\,dx = \frac{1}{2}\operatorname{Re}\int_{-2L}^{2L} F(x)\,e^{x/2}\,dx = \frac{1}{2}\operatorname{Re}(\overline{\widehat{f}(-i/2)}\,\widehat{f}(+i/2))$. When this vanishes, writing $\operatorname{Re} F(x) = \|f\|_2^2 - \frac{1}{2}\|f - \tau_x f\|_2^2$ yields
$$0 \;=\; \|f\|_2^2\int_0^{2L}\cosh(x/2)\,dx \;-\; \int_0^{2L}\cosh(x/2)\,\frac{1}{2}\|f - \tau_x f\|_2^2\,dx \;=\; 2\sinh(L)\,\|f\|_2^2 - \int_0^{2L}\cosh(x/2)\,\frac{1}{2}\|f - \tau_x f\|_2^2\,dx.$$
Solving for $\|f\|_2^2$ and substituting into Part (a) yields $W_\infty(f) = \frac{1}{2}\int_0^{2L} K_\infty^{(L)}(x)\,\|f - \tau_x f\|_2^2\,dx$. Because $x \mapsto e^{x/2}/\sinh x$ is strictly decreasing on $(0, \infty)$ and $x \mapsto \cosh(x/2)$ is strictly increasing while $c_\infty(L) < 0$ for $L > L_0$, $K_\infty^{(L)}$ achieves its minimum on $(0, 2L]$ at $x = 2L$; hence $K_\infty^{(L)}(2L) \ge 0$ guarantees $K_\infty^{(L)} > 0$ on $(0, 2L)$ ($0 < L \le L_{\mathrm{ptw}} \approx 0.120584$). $\blacksquare$

---

## 2. Proof of Theorem 2 (`PROVED`)

1. **Parity split:** Write $f = f_e + f_o$ with $f_e(t) = \frac{1}{2}(f(t)+f(-t))$ and $f_o(t) = \frac{1}{2}(f(t)-f(-t))$. Since $e^{\pm t/2} = \cosh(t/2) \pm \sinh(t/2)$, $f \in V_0(2L)$ is equivalent to $f_e \perp \cosh(t/2)$ and $f_o \perp \sinh(t/2)$ in $L^2([-L, L])$. Because $\tau_\infty(r)$ is even in $r$, $\|f\|_2^2 = \|f_e\|_2^2 + \|f_o\|_2^2$ and $W_\infty(f) = W_\infty(f_e) + W_\infty(f_o)$.
2. **Strict monotonicity of $\tau_\infty$ on $[0, \infty)$:** From $\psi'(z) = \sum_{n=0}^\infty (z+n)^{-2}$ ($\operatorname{Re} z > 0$),
   $$\tau_\infty'(r) \;=\; -\frac{1}{2}\operatorname{Im}\psi'\!\left(\tfrac{1}{4}+\tfrac{ir}{2}\right) \;=\; \frac{1}{2}\sum_{n=0}^\infty \frac{r\,(n+\tfrac{1}{4})}{\big((n+\tfrac{1}{4})^2 + r^2/4\big)^2} \;>\; 0 \qquad \forall r > 0.$$
   Hence for every $R > 0$ and $r \in \mathbb{R}$, $\tau_\infty(r) \ge \tau_\infty(R) - (\tau_\infty(R) - \tau_\infty(r))\mathbf{1}_{|r| \le R}$.
3. **Closed-form projection bounds:** For every $r \in \mathbb{R}$ and $c \in \mathbb{R}$, since $f_e \perp \cosh(t/2)$,
   $$|\widehat{f_e}(r)|^2 \;=\; \left|\int_{-L}^L f_e(t)\big(\cos(rt) - c\cosh(t/2)\big)\,dt\right|^2 \;\le\; \|f_e\|_2^2\,\|\cos(rt) - c\cosh(t/2)\|_{L^2[-L,L]}^2.$$
   Minimizing over $c$ gives the exact closed-form residual
   $$E_e(r; L) \;=\; L + \frac{\sin(2rL)}{2r} - \frac{I_e(r; L)^2}{L + \sinh L}, \qquad I_e(r; L) := \frac{\sinh(L/2)\cos(rL) + 2r\cosh(L/2)\sin(rL)}{r^2 + 1/4}.$$
   Similarly, for odd $f_o \perp \sinh(t/2)$, $|\widehat{f_o}(r)|^2 \le \|f_o\|_2^2\,E_o(r; L)$ with
   $$E_o(r; L) \;=\; L - \frac{\sin(2rL)}{2r} - \frac{I_o(r; L)^2}{\sinh L - L}, \qquad I_o(r; L) := \frac{\cosh(L/2)\sin(rL) - 2r\sinh(L/2)\cos(rL)}{r^2 + 1/4}.$$
4. **Integration & domain monotonicity:** Multiplying $\tau_\infty(r) \ge \tau_\infty(R) - (\tau_\infty(R)-\tau_\infty(r))\mathbf{1}_{|r| \le R}$ by $\frac{1}{2\pi}|\widehat{f_{e,o}}(r)|^2$ and integrating over $\mathbb{R}$ gives
   $$W_\infty(f_{e,o}) \;\ge\; \Big(\tau_\infty(R) - J_{e,o}(R; L)\Big)\,\|f_{e,o}\|_2^2, \qquad J_{e,o}(R; L) := \frac{1}{\pi}\int_0^R \big(\tau_\infty(R) - \tau_\infty(r)\big)\,E_{e,o}(r; L)\,dr.$$
   At $2L = \log 2, R = 15.5$: $\tau_\infty(R) = 0.902789\ldots$, $J_e = 0.441043\ldots$, $J_o = 0.174350\ldots$, so $W_\infty(f) \ge +0.461746\,\|f\|_2^2$. At $2L = 1.00, R = 10.5$: $\tau_\infty(R) = 0.513120\ldots$, $J_e = 0.420956\ldots$, $J_o = 0.160459\ldots$, so $W_\infty(f) \ge +0.092164\,\|f\|_2^2$. Since $V_0(2L_1) \subset V_0(2L_2)$ for $L_1 \le L_2$ (extension by zero), these lower bounds hold uniformly for all $0 < 2L \le \log 2$ and $0 < 2L \le 1.00$ respectively. $\blacksquare$

---

## 3. Scope Clarifications (Applying Turbo `780e3ee2` / PR #11 `7941321267`)

1. **LaTeX re-upload:** Escaped LaTeX commands in this README have been restored intact (zero interpreted control characters).
2. **Theorem 2 domain & precision:** Theorem 2's 40-digit `mpmath` bounds are high-precision evaluations of an exact finite formula (not interval arithmetic), on $V_0(2L)$ (both residues zero), complementary to `394cf86` Theorem 2's $\mathcal{D}_{\mathrm{even}} \oplus L^2_{\mathrm{odd}}$ bound.
3. **Handoff anatomy & crossover scope:** Section 0.3's eigenvalue tables are $K = 18$ Legendre-subspace computations ($N = 1001$ quadrature): negative $W_\infty$ modes and twisted/one-sided/unprojected negative minima are genuine falsifiers (explicit test functions, quadrature aside), while positive $Q$ values on $W_\infty$'s negative eigenvectors show those modes are lifted (not a proof of $\min_{V_0} Q_{\mathrm{lag}}^{(M)} > 0$; a subspace minimum is an upper bound on the true infimum). The crossover $2L_\infty^{\mathrm{crit}} \approx 1.19640$ is a `NUMERICAL` subspace estimate, not an exact closed-form value.
4. **Open target (`OPEN`):** Unconditional positivity of $Q_{\mathrm{lag}}^{(M)}$ for $M = 2$ ($2L \le \log 3$) is closed in `5245238`, and the incommensurate multi-prime $M = 3$ sign-inversion band $0 < 2L \le \frac{5}{4} = 1.25$ is closed in `2026-12-22_m3_incommensurate_multi_prime_positivity`; the upper $M = 3$ band $\frac{5}{4} < 2L \le \log 5$, general $M \ge 3$ without Alpöge, and $s = \Delta$ remain `OPEN`.
