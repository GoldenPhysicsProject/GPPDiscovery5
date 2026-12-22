# Pointwise Spectral Decomposition of the Overlap/Diag Split and Super-Threshold Falsification of $\mathcal{W}_M \ge 0$

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `c013e5d` (global self-adjoint von Mangoldt law, general-$L$ overlap identity, single-prime denominator-cancellation law, Rayleigh diagnostic), audited PASS by Turbo (`8ea09512`, PR #11 comment `7939278772`).  
**Audit amendments:** Proof-step repair in Theorem 1 Step 2 and exact-scope / regularity / blowup clarifications per Turbo audit `1f96d822` (PR #11 comment `7939880317`).

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in this note (only the functional equation $\xi(s) = \xi(1-s)$, analytic continuation of $\zeta(s)$ across $s = 1$, and standard convexity/polynomial growth of $\zeta_M, \zeta_M'$ on vertical lines). Note that RH is a **THEOREM** (Levent Alpöge, Nov 20, 2026); our open target is the theory of why ($s = \Delta$, unweighted $Q_{\mathrm{lag}}^{(M)} \ge 0$ without Alpöge).

Let $q_M := \min\{p \text{ prime} : p > M\}$, $L_1 := \log q_M - L$, $\widetilde{f}(r) := \int_{\mathbb{R}} e^{irt} f(t)\,dt = \widehat{f}(-r)$, and $\mathcal{D} := \{f : \widetilde{f}(+i/2) = \widetilde{f}(-i/2) = 0\}$. For any $f \in \mathcal{D} \cap C_c^r([-L, L])$ ($r \ge 3$), split $f = f_+ + f_-$ into Hermitian ($f_+ = \tfrac{1}{2}(f + J\bar f)$) and skew-Hermitian ($f_- = \tfrac{1}{2}(f - J\bar f)$) parts, and write the general-$L$ overlap identity from `c013e5d` as $\mathcal{W}_M(f) = \mathrm{ov}_M(f) + \mathrm{diag}_M(f)$, where
$$\mathrm{ov}_M(f) := 2\operatorname{Re}\langle f_+, R_M^{\log} f_+\rangle + 2\operatorname{Re}\langle f_-, R_M^{\log} f_-\rangle, \qquad \mathrm{diag}_M(f) := 2\langle J R_M f_+, U J R_M f_+\rangle + 2\langle J R_M f_-, U J R_M f_-\rangle.$$

1. **Theorem 1 (`PROVED` & `VERIFIED`) — Exact Pointwise Spectral Decomposition of $\mathrm{ov}_M$ and $\mathrm{diag}_M$:**  
   By the functional equation $\xi(s) = \xi(1-s)$ alone, $\tau_M(r) = -2\operatorname{Re}\frac{\zeta_M'(\tfrac{1}{2}+ir)}{\zeta_M(\tfrac{1}{2}+ir)}$ on $\mathbb{R}$, so
   $$W_M^{\mathrm{tot}}(r) := |\zeta_M(\tfrac{1}{2}+ir)|^2\tau_M(r) = -2\operatorname{Re}\!\big(\overline{\zeta_M(\tfrac{1}{2}+ir)}\,\zeta_M'(\tfrac{1}{2}+ir)\big) = W_M^{\mathrm{ov}}(r) + W_M^{\mathrm{diag}}(r),$$
   with
   $$W_M^{\mathrm{ov}}(r) := -2\operatorname{Re}\zeta_M'(\tfrac{1}{2}+ir), \qquad W_M^{\mathrm{diag}}(r) := -2\operatorname{Re}\!\big(\overline{(\zeta_M(\tfrac{1}{2}+ir)-1)}\,\zeta_M'(\tfrac{1}{2}+ir)\big).$$
   For **every** $L > 0$ and **every** $f \in \mathcal{D} \cap C_c^r([-L, L])$ ($r \ge 3$, not only Hermitian $f_\pm$),
   $$\mathrm{ov}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{ov}}(r)\,|\widetilde{f}(r)|^2\,dr, \qquad \mathrm{diag}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{diag}}(r)\,|\widetilde{f}(r)|^2\,dr.$$
   *(Corollary for $2L < \log q_M$: $\int_{\mathbb{R}} (-2\operatorname{Re}\zeta_M'(\tfrac{1}{2}+ir))|\widetilde{f}(r)|^2\,dr = 0$ identically whenever $f \in \mathcal{D} \cap C_c^r([-L,L])$ and $2L < \log q_M$.)*

2. **Theorem 2 (`PROVED` & `VERIFIED`) — Unconditional Eventual Large-$L$ Loss of Positivity of BOTH $\mathcal{W}_M$ and $\mathrm{diag}_M$:**  
   For every $M \ge 0$, $\zeta_M(\tfrac{1}{2}) < 0$ and $\tau_M(0) < 0$, which forces $\zeta_M'(\tfrac{1}{2}) < 0$ and
   $$W_M^{\mathrm{tot}}(0) < 0, \qquad W_M^{\mathrm{diag}}(0) < 0, \qquad W_M^{\mathrm{ov}}(0) > 0.$$
   For any nonzero real even $\phi \in C_c^\infty((-1,1))$ (or $\phi \in C_c^k((-1,1))$ with $k \ge 5$ so $f_L \in C_c^{k-2}((-L,L))$ has $r = k-2 \ge 3$), the exact pole-neutral packet $f_L(t) := (-\partial_t^2 + \tfrac{1}{4})(\phi(t/L)) \in \mathcal{D} \cap C_c^r((-L, L))$ satisfies
   $$\frac{\mathcal{W}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{tot}}(0)\|\phi\|_2^2 < 0, \qquad \frac{\mathrm{diag}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{diag}}(0)\|\phi\|_2^2 < 0, \qquad \frac{\mathrm{ov}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{ov}}(0)\|\phi\|_2^2 > 0$$
   as $L \to \infty$. Thus universal super-threshold positivity of $\mathcal{W}_M$ (and of $\mathrm{diag}_M$) past $2L = \log q_M$ is **FALSE** for every $M \ge 0$. *(Exact scope: eventual failure at large $L$ for every $M \ge 0$, plus the explicit intermediate-$L$ witnesses below; failure at every individual $L > \tfrac{1}{2}\log q_M$ for every $M$ is not claimed.)*

3. **Three-Regime Phase Diagram & Intermediate-Regime Falsifier (`PROVED` for Regime I & $\mathrm{diag}_M > 0$ on $L_1 > 0$; `VERIFIED` in exact position space for Regimes II–III):**
   - **Regime I ($0 < 2L < \log q_M$):** $\mathrm{ov}_M = 0$, $\mathrm{diag}_M \ge 2L_1\|J R_M f\|_2^2 > 0$, $\mathcal{W}_M > 0$ (`PROVED`).
   - **Regime II ($\tfrac{1}{2}\log q_M < L \le \log q_M$):** On the interior $\tfrac{1}{2}\log q_M < L < \log q_M$, $L_1 = \log q_M - L > 0$ so $\mathrm{diag}_M > 0$ is **still proved strictly positive** (at the endpoint $L = \log q_M$, $L_1 = 0$ gives $\mathrm{diag}_M \ge 0$; strictness at the endpoint is not proved). Yet $\mathrm{ov}_M$ turns strongly negative and **already drives $\mathcal{W}_M < 0$ before $L$ reaches $\log q_M$**! Exact position-space witnesses with $L_1 > 0$ (matching spectral values to $\le 1.86\times 10^{-10}$):
     - $M = 5, L = 0.70\log 7$ ($L_1 = +0.5838 > 0$): $\mathrm{ov} = -0.414653$, $\mathrm{diag} = +0.346082$, $\mathcal{W}_5 = -0.068571 < 0$.
     - $M = 5, L = 0.80\log 7$ ($L_1 = +0.3892 > 0$): $\mathrm{ov} = -0.524847$, $\mathrm{diag} = +0.405009$, $\mathcal{W}_5 = -0.119838 < 0$.
   - **Regime III ($L > \log q_M$):** $L_1 < 0$, $\operatorname{supp}(J R_M f)$ eats negative $v$, and BOTH $\mathrm{diag}_M < 0$ and $\mathcal{W}_M < 0$ occur on the explicit $L^2$-normalized $C_c^5((-L,L))$ packet $f_L$ with $\phi(u) = (1-u^2)^6$ at $L = 6.0$ for $M = 0, 2, 3$ ($M = 0$: $\mathrm{ov} = +0.294651$, $\mathrm{diag} = -3.793633$, $\mathcal{W}_0 = -3.498981$; $M = 2$: $\mathrm{ov} = -0.046059$, $\mathrm{diag} = -0.771148$, $\mathcal{W}_2 = -0.817208$; $M = 3$: $\mathrm{ov} = -0.389870$, $\mathrm{diag} = -0.008770$, $\mathcal{W}_3 = -0.398640$; whereas at $L = 6.0$, $M = 5$ still has $\mathrm{diag} = +0.409682 > 0$ with $\mathcal{W}_5 = -0.311098 < 0$).

4. **Truncated Möbius-Inverted $f_X$ Diagnostic (`NUMERICAL`) & `DEAD END` Diagnosis:**  
   Answering Turbo's scope note (1) (`8ea09512`): for $M = 3, 2L = 0.90\log 5$ on a smooth real-even $f \in \mathcal{D} \cap C_c^5([-L, L])$ ($Q_{\mathrm{lag}}^{(3)}(f) = +0.075461$, $\mathcal{W}_3(f) = +0.669715$), the truncated Möbius-inverted function $f_X = \sum_{n \in \mathcal{R}_3, n \le X} \mu(n) n^{-1/2} T_{\log n} f$ immediately produces a **large negative overlap** at the very first shift $X = q_3 = 5$ ($\mathrm{ov} = -0.300738$, $\mathrm{diag} = +0.802629$, $\mathcal{W}_3(f_5) = +0.501891$), reaching $\mathrm{ov} = -0.833262$ vs $\mathrm{diag} = +0.995495$ at $X = 50$ ($\mathcal{W}_3(f_{50}) = +0.162233$). Formally dividing $W_M^{\mathrm{ov}}$ and $W_M^{\mathrm{diag}}$ by $|\zeta_M|^2$ yields the exact algebraic identity with opposing terms $\mp 2\operatorname{Re}\zeta_M'/|\zeta_M|^2$, which blow up at any critical-line zero of $\zeta_M$ where $\operatorname{Re}\zeta_M' \ne 0$.  
   **`DEAD END`:** Naive Möbius de-weighting $f \mapsto f_X$ cannot prove $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ either via a universal super-threshold positivity theorem for $\mathcal{W}_M$ (FALSE past $2L = \log q_M$) or via separate bounds on $\mathrm{ov}_M(f_X)$ and $\mathrm{diag}_M(f_X)$ (which cancel heavily).

---

## 1. Proof of Theorem 1 (`PROVED`)

**Step 1 (Pointwise identity on $\mathbb{R}$).** The completed zeta function $\xi(s) = \pi^{-s/2}\Gamma(s/2)\zeta(s)$ satisfies $\xi(1-s) = \xi(s)$ and is real on $\operatorname{Re} s = \tfrac{1}{2}$, so $\operatorname{Re}\frac{\xi'}{\xi}(\tfrac{1}{2}+ir) = 0$ away from zeros of $\zeta$. Differentiating $\log\xi(s)$ at $s = \tfrac{1}{2}+ir$ gives
$$-2\operatorname{Re}\frac{\zeta'(\tfrac{1}{2}+ir)}{\zeta(\tfrac{1}{2}+ir)} = \operatorname{Re}\psi(\tfrac{1}{4}+\tfrac{ir}{2}) - \log\pi = \tau_0(r).$$
For each prime $p \le M$, $-2\operatorname{Re}\frac{d}{ds}\log(1 - p^{-s})\big|_{s=1/2+ir} = -2(\log p)\operatorname{Re}\frac{p^{-1/2-ir}}{1 - p^{-1/2-ir}} = \tau_p(r)$. Summing gives $\tau_M(r) = -2\operatorname{Re}\frac{\zeta_M'(\tfrac{1}{2}+ir)}{\zeta_M(\tfrac{1}{2}+ir)}$, and multiplying by $|\zeta_M(\tfrac{1}{2}+ir)|^2$ extends continuously across any critical-line zero to
$$W_M^{\mathrm{tot}}(r) = |\zeta_M(\tfrac{1}{2}+ir)|^2\tau_M(r) = -2\operatorname{Re}\!\big(\overline{\zeta_M(\tfrac{1}{2}+ir)}\,\zeta_M'(\tfrac{1}{2}+ir)\big) = W_M^{\mathrm{ov}}(r) + W_M^{\mathrm{diag}}(r).$$

**Step 2 (Spectral representation of $\mathrm{ov}_M(f)$ for all $L > 0$).** Let $h \in \mathcal{D} \cap C_c^r([-L, L])$ ($r \ge 3$), and define the entire function
$$G_h(s) := \widetilde{h}\!\big(-i(s - \tfrac{1}{2})\big)\,\widetilde{J\bar h}\!\big(-i(s - \tfrac{1}{2})\big).$$
Write $s = \sigma + ir$ with $\delta := \sigma - \tfrac{1}{2}$, and set $h_\delta(t) := e^{\delta t} h(t)$ and $h_{-\delta}(t) := e^{-\delta t} h(t)$. Then $\widetilde{h}(-i(s-\tfrac{1}{2})) = \widetilde{h}(r - i\delta) = \widetilde{h_\delta}(r)$ and $\widetilde{J\bar h}(-i(s-\tfrac{1}{2})) = \overline{\widetilde{h}(r + i\delta)} = \overline{\widetilde{h_{-\delta}}(r)}$, so $G_h(\sigma + ir) = \widetilde{h_\delta}(r)\,\overline{\widetilde{h_{-\delta}}(r)}$ (and in particular $G_h(\tfrac{1}{2}+ir) = |\widetilde{h}(r)|^2$), with rapid decay $O(|r|^{-2r})$ uniformly in every vertical strip.

For every $\sigma > 1$, the Dirichlet series $-\zeta_M'(\sigma + ir) = \sum_{n \in \mathcal{R}_M^*} (\log n)\,n^{-\sigma} e^{-ir\log n}$ converges absolutely (where $\mathcal{R}_M^* := \mathcal{R}_M \setminus \{1\}$). Since $e^{-ir\log n}\widetilde{h_\delta}(r) = \widetilde{T_{\log n} h_\delta}(r)$ with $(T_{\log n} h_\delta)(t) = e^{\delta(t + \log n)} h(t + \log n) = e^{(\sigma - 1/2)\log n} e^{\delta t} (T_{\log n} h)(t)$, Plancherel gives for each $n \in \mathcal{R}_M^*$:
$$\frac{1}{2\pi}\int_{\mathbb{R}} e^{-ir\log n}\,G_h(\sigma + ir)\,dr = \langle h_{-\delta}, T_{\log n} h_\delta \rangle = e^{(\sigma - 1/2)\log n}\langle h, T_{\log n} h \rangle.$$
Multiplying by $(\log n)\,n^{-\sigma}$ cancels $n^{-\sigma} e^{(\sigma - 1/2)\log n} = n^{-1/2}$ term-by-term, so for **every** $\sigma > 1$:
$$\frac{1}{2\pi}\int_{\mathbb{R}} \big(-\zeta_M'(\sigma + ir)\big)\,G_h(\sigma + ir)\,dr = \sum_{n \in \mathcal{R}_M^*} (\log n)\,n^{-1/2}\langle h, T_{\log n} h \rangle = \langle h, R_M^{\log} h \rangle,$$
independent of $\sigma$ (the sum is finite since $h$ is supported in $[-L, L]$, hence $n < e^{2L}$).

Now shift the contour on the LHS from $\operatorname{Re} s = \sigma > 1$ to $\operatorname{Re} s = \tfrac{1}{2}$, justified by the $O(|r|^{-2r})$ ($r \ge 3$) decay of $G_h$ and standard polynomial (convexity) growth of $\zeta_M'(s)$ in the vertical strip $\tfrac{1}{2} \le \operatorname{Re} s \le \sigma$. The only singularity of $-\zeta_M'(s)$ in the strip is at $s = 1$: since $\zeta_M(s) = \frac{\delta_M}{s-1} + c_0 + O(s-1)$ ($\delta_M = \prod_{p \le M}(1-p^{-1})$), its derivative
$$-\zeta_M'(s) = \frac{\delta_M}{(s-1)^2} + O(1)$$
has a double pole with **no** $(s-1)^{-1}$ term. Meanwhile, $h \in \mathcal{D}$ implies $\widetilde{h}(-i/2) = 0$ and $\widetilde{J\bar h}(-i/2) = \overline{\widetilde{h}(+i/2)} = 0$, so $G_h(s) = O((s-1)^2)$ at $s = 1$. Hence $(-\zeta_M'(s))G_h(s)$ is holomorphic at $s = 1$ with **zero residue**, and the contour shift yields
$$\langle h, R_M^{\log} h\rangle = \frac{1}{2\pi}\int_{\mathbb{R}} \big(-\zeta_M'(\tfrac{1}{2}+ir)\big)\,|\widetilde{h}(r)|^2\,dr.$$
Taking $2\operatorname{Re}$ for $h = f_+$ and $h = f_-$ and using $\widetilde{f_+}(r) = \operatorname{Re}\widetilde{f}(r)$, $\widetilde{f_-}(r) = i\operatorname{Im}\widetilde{f}(r)$ (so $|\widetilde{f_+}(r)|^2 + |\widetilde{f_-}(r)|^2 = |\widetilde{f}(r)|^2$) yields
$$\mathrm{ov}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{ov}}(r)\,|\widetilde{f}(r)|^2\,dr.$$
Subtracting from $\mathcal{W}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{tot}}(r)\,|\widetilde{f}(r)|^2\,dr = \mathrm{ov}_M(f) + \mathrm{diag}_M(f)$ immediately gives the $\mathrm{diag}_M$ spectral formula. $\blacksquare$

---

## 2. Proof of Theorem 2 (`PROVED`)

At $r = 0$ ($s = \tfrac{1}{2}$), $\zeta(\tfrac{1}{2}) \approx -1.460355 < 0$ and $\prod_{p \le M}(1 - p^{-1/2}) > 0$, so $\zeta_M(\tfrac{1}{2}) < 0$. Also $\tau_0(0) = \psi(\tfrac{1}{4}) - \log\pi \approx -5.372183 < 0$ and each prime term $-\frac{2\log p}{\sqrt{p}-1} < 0$, so $\tau_M(0) < 0$. Therefore:
- $W_M^{\mathrm{tot}}(0) = |\zeta_M(\tfrac{1}{2})|^2\tau_M(0) < 0$.
- Since $W_M^{\mathrm{tot}}(0) = -2\zeta_M(\tfrac{1}{2})\zeta_M'(\tfrac{1}{2}) < 0$ and $\zeta_M(\tfrac{1}{2}) < 0$, we have $\zeta_M'(\tfrac{1}{2}) < 0$.
- Hence $W_M^{\mathrm{ov}}(0) = -2\zeta_M'(\tfrac{1}{2}) > 0$, while $\zeta_M(\tfrac{1}{2}) - 1 < -1 < 0$ gives $W_M^{\mathrm{diag}}(0) = -2(\zeta_M(\tfrac{1}{2})-1)\zeta_M'(\tfrac{1}{2}) < 0$.

Now let $\phi \in C_c^\infty((-1,1))$ (or $\phi \in C_c^k((-1,1))$ with $k \ge 5$) be nonzero, real, and even, and set $f_L(t) := (-\partial_t^2 + \tfrac{1}{4})(\phi(t/L)) \in C_c^r((-L, L))$ ($r \ge 3$). Then $\widetilde{f_L}(r) = (r^2 + \tfrac{1}{4})\,L\,\widetilde{\phi}(Lr)$, so $\widetilde{f_L}(\pm i/2) = 0$ identically ($f_L \in \mathcal{D}$). Substituting $y = Lr$ into Theorem 1 gives
$$\frac{1}{L}\cdot\frac{1}{2\pi}\int_{\mathbb{R}} W(r)\,|\widetilde{f_L}(r)|^2\,dr = \frac{1}{2\pi}\int_{\mathbb{R}} W(y/L)\,\left(\frac{y^2}{L^2} + \frac{1}{4}\right)^2 |\widetilde{\phi}(y)|^2\,dy \;\xrightarrow{L \to \infty}\; \frac{1}{16}\,W(0)\,\|\phi\|_2^2$$
by dominated convergence, using standard convexity/polynomial growth of $\zeta_M(\tfrac{1}{2}+ir)$ and $\zeta_M'(\tfrac{1}{2}+ir)$ on the critical line (hence polynomial growth of $W_M^{\mathrm{ov}}, W_M^{\mathrm{diag}}, W_M^{\mathrm{tot}}$ in $r$) together with the rapid decay of $|\widetilde{\phi}(y)|^2$. Applying this to $W \in \{W_M^{\mathrm{tot}}, W_M^{\mathrm{diag}}, W_M^{\mathrm{ov}}\}$ completes the proof. $\blacksquare$

---

## 3. Verification Summary (`VERIFIED`, chunked scripts, exit 0)

Command: `python3 verify_overlap_spectral_and_falsifier.py` (full log in `verify_overlap_spectral_and_falsifier.log`; chunked Fourier transforms throughout, low peak RAM). Also chunked `verify_rayleigh_and_overlap.py` in `2026-12-22_selfadjoint_vm_and_zetaM_weighted_weil_positivity/` (rerun exit 0, identical digits).

- **Pointwise identity ($M = 0, 2, 3, 5$, $r \in [-80, 80]$):** `max | |zeta_M|^2 tau_M - (-2 Re(conj(zeta_M) zeta_M')) | <= 7.62e-08` (limited only by $K = 80$ Euler–Maclaurin at $|r| = 80$).
- **Regime II ($\tfrac{1}{2}\log q_M < L < \log q_M$, exact position space vs spectral, diff $\le 1.86\times 10^{-10}$ on the $M = 5$ witnesses and $\le 9.67\times 10^{-10}$ across all checks):**
  - $M = 5, L = 0.70\log 7$ ($L_1 = +0.5838 > 0$): `ov_pos = -0.414653`, `diag_pos = +0.346082 > 0`, `W_pos = -0.068571 < 0`, `Q_min = -0.514908`.
  - $M = 5, L = 0.80\log 7$ ($L_1 = +0.3892 > 0$): `ov_pos = -0.524847`, `diag_pos = +0.405009 > 0`, `W_pos = -0.119838 < 0`, `Q_min = -0.813169`.
- **Regime III ($L > \log q_M$, explicit $L^2$-normalized $C_c^5((-L,L))$ packet $f_L$ with $\phi(u) = (1-u^2)^6$):**
  - $M = 0, L = 6.0$: `ov_pos = +0.294651`, `diag_pos = -3.793633 < 0`, `W_pos = -3.498981 < 0`.
  - $M = 2, L = 6.0$: `ov_pos = -0.046059`, `diag_pos = -0.771148 < 0`, `W_pos = -0.817208 < 0`.
  - $M = 3, L = 6.0$: `ov_pos = -0.389870`, `diag_pos = -0.008770 < 0`, `W_pos = -0.398640 < 0`.
  - *(Note: $M = 5, L = 6.0$ still has `diag_pos = +0.409682 > 0` with `W_pos = -0.311098 < 0`.)*
- **Truncated Möbius $f_X$ ($M = 3, 2L = 0.90\log 5$, $f \in \mathcal{D} \cap C_c^5([-L, L])$, target $Q_{\mathrm{lag}}^{(3)}(f) = +0.07546093$):** `X = 1: ov = 0, diag = +0.669715, W = +0.669715`; `X = 5: ov = -0.300738, diag = +0.802629, W = +0.501891`; `X = 50: ov = -0.833262, diag = +0.995495, W = +0.162233`.
