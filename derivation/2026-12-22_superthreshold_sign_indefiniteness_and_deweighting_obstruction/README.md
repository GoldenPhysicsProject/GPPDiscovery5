# Unconditional Super-Threshold Sign-Indefiniteness of $\mathcal{W}_M(f)$, $\mathbb{Z}$-Additive Poisson Check, and Exact De-Weighting Obstruction

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `6ecdf64` / `c013e5d` (global self-adjoint von Mangoldt law, sub-threshold $|\zeta_M|^2$-weighted Weil positivity, general-$L$ overlap identity, single-prime cancellation law, Rayleigh diagnostic); Turbo audit `f3ef2fb5`.

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in this note.

Answering Turbo's `f3ef2fb5` razor ("whether $2\operatorname{Re}\langle f_\pm, R_M^{\log} f_\pm \rangle$ has a sign or a bound against the diagonal $U$-terms once $\mathbb{Z}$-additive Poisson/sewing locality is imposed on $g = J(I+R_M)f$"):

1. **Theorem 1 (`PROVED` & `VERIFIED`) — Unconditional Super-Threshold Sign-Indefiniteness of $\mathcal{W}_M(f)$ (and $Q_{\mathrm{lag}}^{(M)}(f)$).**  
   For every $M \ge 0$, set $w_M(r) := |\zeta_M(\tfrac{1}{2}+ir)|^2\,\tau_M(r)$. Then $w_M(0) < 0$ unconditionally, and there exists an explicit real-even pole-neutral family $f_L = h_L - \alpha_L \chi_L \in \mathcal{D} \cap C_c^\infty((-L, L))$ with $\|f_L\|_2 \to 1$ such that
   $$\lim_{L \to \infty} \mathcal{W}_M(f_L) \;=\; w_M(0) \;=\; \left|\zeta_M\!\left(\tfrac{1}{2}\right)\right|^2 \tau_M(0) \;<\; 0, \qquad \lim_{L \to \infty} Q_{\mathrm{lag}}^{(M)}(f_L) \;=\; \tau_M(0) \;<\; 0.$$
   (Modulating $h_L$ by $\cos(r_0 t)$ yields limit $w_M(r_0)$ for every $r_0 \in \mathbb{R}$.) Consequently, for every $M \ge 0$ there exists $L_*(M) < \infty$ such that $\inf_{f \in \mathcal{D} \cap C_c^\infty([-L, L]),\, \|f\|_2 = 1} \mathcal{W}_M(f) < 0$ for all $L \ge L_*(M)$.

2. **Corollary 1 (`PROVED` & `VERIFIED`) — Negative Answer to the Super-Threshold Overlap / $\mathbb{Z}$-Additive Poisson Razor (`DEAD END` for extending $\mathcal{W}_M \ge 0$ past $2L = \log q_M$).**  
   - **Overlap beats diagonal $U$:** In the general-$L$ overlap identity $\mathcal{W}_M(f) = \mathcal{O}_M(f) + \mathcal{U}_M(f)$ for $f \in \mathcal{D} \cap C_c^r([-L, L])$, $r \ge 3$, where
     $$\mathcal{O}_M(f) := 2\operatorname{Re}\langle f_+, R_M^{\log} f_+ \rangle + 2\operatorname{Re}\langle f_-, R_M^{\log} f_- \rangle \;=\; 2\operatorname{Re}\langle f, R_M^{\log} f \rangle,$$
     $$\mathcal{U}_M(f) := 2\langle J R_M f_+, U J R_M f_+ \rangle + 2\langle J R_M f_-, U J R_M f_- \rangle,$$
     the overlap term $\mathcal{O}_M(f)$ is **witnessed negative and overwhelms** $\mathcal{U}_M(f)$ at named super-threshold points (and for all $L \ge L_*(M)$ by Theorem 1; failure at every individual $L$ in the intermediate band $\frac{1}{2}\log q_M < L < L_*(M)$ beyond named witnesses remains `OPEN`, and two-signedness of $\mathcal{O}_M$ is witnessed rather than proved at every single super-threshold $L$) — even in the intermediate window $\frac{1}{2}\log q_M < L < \log q_M$ where $L_1 = \log q_M - L > 0$ and $\mathcal{U}_M(f) > 0$ still holds unconditionally. Explicit verified witnesses:
     - $M = 3, L = 1.30$ ($2L = 2.60 > \log 5 = 1.6094$, **$L_1 = +0.3094 > 0$**): $\mathcal{O}_3 = -0.612677$, $\mathcal{U}_3 = +0.593724 > 0$, $\mathcal{W}_3 = -0.018929 < 0$.
     - $M = 0, L = 1.00$ ($2L = 2.00 > \log 2 = 0.6931$, $L_1 = -0.3069$): $\mathcal{O}_0 = -0.303857$, $\mathcal{U}_0 = +0.156378 > 0$, $\mathcal{W}_0 = -0.147474 < 0$.
   - **$\mathbb{Z}$-additive Poisson identity already holds on negative-$\mathcal{W}_0$ witnesses (`PROVED` & `VERIFIED`):** For $M = 0$ and **every** $L > 0$, $f \in \mathcal{D} \cap C_c^r([-L, L])$, defining the even compactly supported function $\phi(y) := |y|^{-1/2} f(\log|y|)$ on $\mathbb{R} \setminus \{0\}$ gives $\widehat{\phi}_{\mathrm{add}}(0) = 2\widehat{f}(+i/2) = 0$ and by Poisson summation on $\mathbb{Z}$:
     $$g(v) \;=\; J(I + R_0)f(v) \;=\; e^{v/2}\sum_{k=1}^{\infty} \widehat{\phi}_{\mathrm{add}}(k e^v) \qquad \forall v \in \mathbb{R}.$$
     Verified directly to $\le 1.25 \times 10^{-6}$ on the strictly negative-$\mathcal{W}_0$ witness at $M = 0, L = 1.00$. Hence imposing $\mathbb{Z}$-additive Poisson locality on $g = J(I + R_M)f$ **cannot** bound $\mathcal{O}_M(f)$ against $\mathcal{U}_M(f)$ or keep $\mathcal{W}_M(f) \ge 0$ above threshold.

3. **Lemma 1 (`PROVED` + `NUMERICAL`) — Exact Pole-Neutrality & Overlap Behavior of Truncated Möbius De-Weighting $f_X$.**  
   For $f \in \mathcal{D} \cap C_c^r([-L, L])$ and $f_X := \sum_{n \in \mathcal{R}_M, n \le X} \mu(n) n^{-1/2} T_{\log n} f$ ($(T_{\log n}f)(t) := f(t + \log n)$), $\widehat{f_X}(z) = M_X(\tfrac{1}{2}-iz)\widehat{f}(z)$ with entire $M_X(\tfrac{1}{2}-iz) = \sum_{n \in \mathcal{R}_M, n \le X}\mu(n) n^{-1/2+iz}$. Hence $f_X \in \mathcal{D} \cap C_c^r([-L-\log X, L])$ automatically. On the $M = 3$ near-null Rayleigh minimizer $f_*$ ($Q_{\mathrm{lag}}^{(3)}(f_*) = +3.605 \times 10^{-7}$), $\mathcal{O}_3(f_X)$ turns strongly negative at the very first shift ($-0.428$ at $X = 5$, $-0.707$ at $X = 50$), cancelling $\mathcal{U}_3(f_X) = +0.716$ down to $\mathcal{W}_3(f_X) = +9.5 \times 10^{-3}$.

4. **Structural Diagnosis (`PROVED` / `OPEN`):**  
   Why can $\mathcal{W}_M(f) > 0$ be proved for $2L < \log q_M$ without RH, yet fail for $2L > \log q_M$? Because for $g = J(I+R_M)f$, $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}+ir)\widehat{f}(-r)$ **vanishes at every critical-line zero of $\zeta$**: $\mathcal{W}_M(f) = \langle g, (\Lambda_M + \Lambda_M^*)g\rangle$ kills the Weil zero sum and lives purely on the $p > M$ prime tail, which is positive for $2L < \log q_M$ solely by disjoint support ($L_1 > 0$) and sign-indefinite once $2L > \log q_M$. Therefore, any proof of unweighted $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ for $2L < \log q_M$ (and $s = \Delta$, both still **`OPEN`** without Alpöge) **cannot** pass through super-threshold positivity of $\mathcal{W}_M$; it must act directly inside the sub-threshold window $2L < \log q_M$ without multiplying $\widehat{f}(-r)$ by $\zeta_M(\tfrac{1}{2}+ir)$.

---

## 1. Proof of Theorem 1 (`PROVED`)

**Step 1 ($w_M(0) < 0$ unconditionally for every $M \ge 0$).**  
For $\sigma \in (0, 1)$, the alternating Dirichlet eta series $\eta(\sigma) = (1 - 2^{1-\sigma})\zeta(\sigma) = \sum_{n=1}^{\infty} (-1)^{n-1} n^{-\sigma} > 1 - 2^{-\sigma} > 0$, while $1 - 2^{1-1/2} = 1 - \sqrt{2} < 0$; hence $\zeta(\tfrac{1}{2}) < 0$ and $|\zeta_M(\tfrac{1}{2})|^2 = |\zeta(\tfrac{1}{2})|^2 \prod_{p \le M}(1 - p^{-1/2})^2 > 0$. Meanwhile $\tau_0(0) = \psi(\tfrac{1}{4}) - \log\pi = -\gamma - 3\log 2 - \frac{\pi}{2} - \log\pi < 0$, and each prime contribution $\tau_p(0) = -2(\log p)\frac{p^{-1/2}}{1 - p^{-1/2}} < 0$, so $\tau_M(0) \le \tau_0(0) < 0$ and $w_M(0) = |\zeta_M(\tfrac{1}{2})|^2 \tau_M(0) < 0$.

**Step 2 (Explicit pole-neutral family $f_L \in \mathcal{D} \cap C_c^\infty((-L, L))$).**  
Fix nonzero real-even $\varphi \in C_c^\infty((-1/2, 1/2))$ with $\|\varphi\|_2 = 1$, and real-even $\eta \in C_c^\infty((-1, 1))$ with $\eta \ge 0$, $\int_{-1}^1 \eta = 1$. For $L > 4$, set
$$h_L(t) := L^{-1/2}\varphi(t/L), \qquad \chi_L(t) := \eta(t - (L - 1)) + \eta(t + (L - 1)).$$
Both $h_L$ and $\chi_L$ are real-even and supported in $(-L, L)$ (with $\operatorname{supp}(h_L) \subset (-L/2, L/2)$ and $\operatorname{supp}(\chi_L) \subset (-L, -L+2) \cup (L-2, L)$). Thus $\widehat{h_L}(+i/2) = \widehat{h_L}(-i/2)$ and $\widehat{\chi_L}(+i/2) = \widehat{\chi_L}(-i/2)$. Moreover:
$$|\widehat{h_L}(+i/2)| = \left|\int_{-L/2}^{L/2} L^{-1/2}\varphi(t/L)\cosh(t/2)\,dt\right| \le L^{1/2}\|\varphi\|_\infty \cdot 2\cosh(L/4) = O\!\left(L^{1/2} e^{L/4}\right),$$
$$\widehat{\chi_L}(+i/2) = 2\int_{-1}^{1} \eta(s)\cosh\!\left(\tfrac{L - 1 + s}{2}\right) ds \ge e^{(L - 2)/2}.$$
Defining $\alpha_L := \widehat{h_L}(+i/2) / \widehat{\chi_L}(+i/2)$ and $f_L := h_L - \alpha_L \chi_L$, we have $f_L \in \mathcal{D} \cap C_c^\infty((-L, L))$, $|\alpha_L| = O(L^{1/2} e^{-L/4})$, and $\|f_L\|_2 \to 1$.

**Step 3 (Limit as $L \to \infty$).**  
On $\mathbb{R}$, $|\widehat{\chi_L}(-r)| = 2|\cos((L-1)r)|\,|\widehat{\eta}(-r)| \le 2|\widehat{\eta}(-r)|$ is uniformly Schwartz-decaying independent of $L$. By the classical convexity bound $|\zeta(\tfrac{1}{2}+ir)| \ll (1+|r|)^{1/4+\varepsilon}$ and $|\tau_M(r)| \ll \log(2+|r|) + C_M$, we have $|w_M(r)| \le C_M'(1+|r|)^2$, so $C_1 := \frac{1}{2\pi}\int |w_M(r)|\,|\widehat{\chi_L}(-r)|^2\,dr \le \frac{2}{\pi}\int |w_M(r)|\,|\widehat{\eta}(-r)|^2\,dr < \infty$ uniformly in $L$. Changing variables $u = Lr$ in $\mathcal{W}_M(h_L)$ gives
$$\mathcal{W}_M(h_L) = \frac{1}{2\pi}\int_{-\infty}^{\infty} w_M(u/L)\,|\widehat{\varphi}(-u)|^2\,du \;\xrightarrow{L \to \infty}\; w_M(0)\,\|\varphi\|_2^2 = w_M(0) < 0$$
by dominated convergence (since $|w_M(u/L)| \le C_M'(1+|u|)^2$ for $L \ge 1$ and $(1+|u|)^2|\widehat{\varphi}(-u)|^2 \in L^1$). By Cauchy–Schwarz, $|\mathcal{W}_M(f_L) - \mathcal{W}_M(h_L)| = O(|\alpha_L|) = O(L^{1/2}e^{-L/4}) \to 0$. The identical argument with $w_M$ replaced by $\tau_M$ gives $\lim_{L \to \infty} Q_{\mathrm{lag}}^{(M)}(f_L) = \tau_M(0) < 0$. $\blacksquare$

---

## 2. Proof of the Overlap Simplification & $\mathbb{Z}$-Additive Poisson Identity (`PROVED`)

**Overlap simplification.** For any $f \in \mathcal{D} \cap C_c^r([-L, L])$, $R_M^{\log} f = \sum_{n \in \mathcal{R}_M, 1 < n < e^{2L}} \frac{\log n}{\sqrt{n}} T_{\log n} f$ on $[-L, L]$ is a convolution with multiplier $m(r) := \sum_{n \in \mathcal{R}_M, 1 < n < e^{2L}} \frac{\log n}{\sqrt{n}} e^{-ir\log n}$. By Plancherel,
$$2\operatorname{Re}\langle f, R_M^{\log} f \rangle = \frac{1}{2\pi}\int_{-\infty}^{\infty} |\widehat{f}(-r)|^2 \cdot 2\operatorname{Re} m(r)\,dr = \frac{1}{2\pi}\int_{-\infty}^{\infty} \big(|\widehat{f_+}(-r)|^2 + |\widehat{f_-}(-r)|^2\big) \cdot 2\operatorname{Re} m(r)\,dr = 2\operatorname{Re}\langle f_+, R_M^{\log} f_+ \rangle + 2\operatorname{Re}\langle f_-, R_M^{\log} f_- \rangle.$$

**$\mathbb{Z}$-additive Poisson identity ($M = 0$).** For $f \in \mathcal{D} \cap C_c^r([-L, L])$ ($r \ge 3$), define $\phi(y) := |y|^{-1/2} f(\log|y|)$ for $y \neq 0$ and $\phi(0) := 0$. Then $\phi \in C_c^r(\mathbb{R})$ is even, supported on $[-e^L, -e^{-L}] \cup [e^{-L}, e^L]$, and $\widehat{\phi}_{\mathrm{add}}(\xi) = \int_{\mathbb{R}} \phi(y) e^{-2\pi i \xi y}\,dy$ satisfies $\widehat{\phi}_{\mathrm{add}}(0) = 2\int_0^\infty y^{-1/2} f(\log y)\,dy = 2\int_{-L}^L e^{t/2} f(t)\,dt = 2\widehat{f}(+i/2) = 0$. Applying Poisson summation $\sum_{n \in \mathbb{Z}} \phi(ny) = y^{-1}\sum_{k \in \mathbb{Z}} \widehat{\phi}_{\mathrm{add}}(k/y)$ at $y = e^{-v} > 0$ (using $\phi(0) = 0$, $\widehat{\phi}_{\mathrm{add}}(0) = 0$, and evenness of $\phi, \widehat{\phi}_{\mathrm{add}}$) yields
$$2 e^{v/2} g(v) = 2\sum_{n=1}^{\infty} (n e^{-v})^{-1/2} f(\log n - v) = 2\sum_{n=1}^{\infty} \phi(n e^{-v}) = 2 e^v \sum_{k=1}^{\infty} \widehat{\phi}_{\mathrm{add}}(k e^v) \implies g(v) = e^{v/2}\sum_{k=1}^{\infty} \widehat{\phi}_{\mathrm{add}}(k e^v). \qquad \blacksquare$$

---

## 3. Verification Summary (`VERIFIED` via `verify_superthreshold_obstruction.py`)

Command: `set -o pipefail && python3 -W error verify_superthreshold_obstruction.py | tee verify_superthreshold_obstruction.log` (zero warnings, exit 0; zero $\zeta$ zeros, zero RH).

- **Check 1 (Theorem 1 witness $f_L$):** For $M = 0$ ($w_0(0) = -11.4569$) and $M = 3$ ($w_3(0) = -0.38304$), $\alpha_L$ decays exponentially ($4.37\times 10^{-1} \to 3.70\times 10^{-3}$ across $L = 4..16$), $|\widehat{f_L}(\pm i/2)| \le 2.22\times 10^{-16}$, and $\mathcal{W}_3(f_L) = -0.204 \to -0.3824$ (converging onto $-0.3830$).
- **Check 2 (Sharp low-$L$ negative witnesses + physical overlap identity):** $M = 0, L = 1.00$: $\mathcal{W}_0 = -0.147474$, $\mathcal{O}_0 = -0.303857$, $\mathcal{U}_0 = +0.156378$, $|\mathcal{W} - (\mathcal{O}+\mathcal{U})| = 5.46\times 10^{-6}$. $M = 3, L = 1.30$ ($L_1 = +0.3094 > 0$): $\mathcal{W}_3 = -0.018929$, $\mathcal{O}_3 = -0.612677$, $\mathcal{U}_3 = +0.593724 > 0$, $|\mathcal{W} - (\mathcal{O}+\mathcal{U})| = 2.38\times 10^{-5}$.
- **Check 3 ($\mathbb{Z}$-additive Poisson identity on negative-$\mathcal{W}_0$ witness):** Across $v \in \{-0.5, 0.0, 0.5, 1.0, 1.5\}$, $|g_{\mathrm{direct}}(v) - g_{\mathrm{poisson}}(v)| \le 1.25\times 10^{-6}$ (with $|\widehat{\phi}_{\mathrm{add}}(0)| = 1.56\times 10^{-12}$).
- **Check 4 (Mixed complex overlap simplification & Möbius $f_X$):** Mixed complex $f \in \mathcal{D}$ ($M=3, L=1.2$): $|\mathcal{O}_{\mathrm{split}} - \mathcal{O}_{\mathrm{direct}}| = 0.00$. Möbius $f_X$ on $M=3$ Rayleigh minimizer $f_*$: $|\widehat{f_X}(\pm i/2)| \le 3.33\times 10^{-15}$, $\mathcal{O}_3(f_X) = -0.428$ ($X=5$) down to $-0.707$ ($X=50$).
- **Check 5 (Controls at super-threshold $M=0, L=1.00$):** One-sided pole-neutrality gap $+2.220082$ matches $2\delta_0\zeta_0(0)\operatorname{Re}[\overline{\widehat{f}(-i/2)}\widehat{Uf}(+i/2)] = +2.220079$ to `2.86e-06`; twisted reflection $B_{0.7}$ shifts $\mathcal{W}_0$ by `+0.042591`.
