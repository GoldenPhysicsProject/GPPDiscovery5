# Pointwise Spectral Decomposition of the Overlap/Diag Split and Super-Threshold Falsification of $\mathcal{W}_M \ge 0$

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `c013e5d` (global self-adjoint von Mangoldt law, general-$L$ overlap identity, single-prime denominator-cancellation law, Rayleigh diagnostic), audited PASS by Turbo (`8ea09512`, PR #11 comment `7939278772`).

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in this note (only the functional equation $\xi(s) = \xi(1-s)$ and analytic continuation of $\zeta(s)$ across $s = 1$). Note that RH is a **THEOREM** (Levent Alpöge, Nov 20, 2026); our open target is the theory of why ($s = \Delta$, unweighted $Q_{\mathrm{lag}}^{(M)} \ge 0$ without Alpöge).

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

2. **Theorem 2 (`PROVED` & `VERIFIED`) — Unconditional Asymptotic Loss of Positivity of BOTH $\mathcal{W}_M$ and $\mathrm{diag}_M$ at Large $L$:**  
   For every $M \ge 0$, $\zeta_M(\tfrac{1}{2}) < 0$ and $\tau_M(0) < 0$, which forces $\zeta_M'(\tfrac{1}{2}) < 0$ and
   $$W_M^{\mathrm{tot}}(0) < 0, \qquad W_M^{\mathrm{diag}}(0) < 0, \qquad W_M^{\mathrm{ov}}(0) > 0.$$
   For any nonzero real even $\phi \in C_c^\infty((-1,1))$, the exact pole-neutral packet $f_L(t) := (-\partial_t^2 + \tfrac{1}{4})(\phi(t/L)) \in \mathcal{D} \cap C_c^\infty((-L, L))$ satisfies
   $$\frac{\mathcal{W}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{tot}}(0)\|\phi\|_2^2 < 0, \qquad \frac{\mathrm{diag}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{diag}}(0)\|\phi\|_2^2 < 0, \qquad \frac{\mathrm{ov}_M(f_L)}{L} \to \frac{1}{16} W_M^{\mathrm{ov}}(0)\|\phi\|_2^2 > 0$$
   as $L \to \infty$. Thus positivity of $\mathcal{W}_M$ past $2L = \log q_M$ is **not merely unproved — it is FALSE** for every $M \ge 0$.

3. **Three-Regime Phase Diagram & Intermediate-Regime Falsifier (`PROVED` for Regime I & $\mathrm{diag}_M > 0$ in Regime II; `VERIFIED` in exact position space for Regimes II–III):**
   - **Regime I ($0 < 2L < \log q_M$):** $\mathrm{ov}_M = 0$, $\mathrm{diag}_M \ge 2L_1\|J R_M f\|_2^2 > 0$, $\mathcal{W}_M > 0$ (`PROVED`).
   - **Regime II ($\tfrac{1}{2}\log q_M < L \le \log q_M$):** $L_1 = \log q_M - L \ge 0$, so $\mathrm{diag}_M > 0$ is **still proved strictly positive**; yet $\mathrm{ov}_M$ turns strongly negative and **already drives $\mathcal{W}_M < 0$ before $L$ reaches $\log q_M$**! Exact position-space witnesses (matching spectral values to `1e-10`):
     - $M = 5, L = 0.70\log 7$ ($L_1 = +0.5838 > 0$): $\mathrm{ov} = -0.414653$, $\mathrm{diag} = +0.346082$, $\mathcal{W}_5 = -0.068571 < 0$.
     - $M = 5, L = 0.80\log 7$ ($L_1 = +0.3892 > 0$): $\mathrm{ov} = -0.524847$, $\mathrm{diag} = +0.405009$, $\mathcal{W}_5 = -0.119838 < 0$.
   - **Regime III ($L > \log q_M$):** $L_1 < 0$, $\operatorname{supp}(J R_M f)$ eats negative $v$, and BOTH $\mathrm{diag}_M < 0$ and $\mathcal{W}_M < 0$ occur on the explicit packet $f_L$ (e.g. $M = 0, L = 6.0$: $\mathrm{ov} = +0.294651$, $\mathrm{diag} = -3.793633$, $\mathcal{W}_0 = -3.498981$; $M = 2, L = 6.0$: $\mathrm{ov} = -0.046059$, $\mathrm{diag} = -0.771148$, $\mathcal{W}_2 = -0.817208$; $M = 3, L = 6.0$: $\mathrm{ov} = -0.389870$, $\mathrm{diag} = -0.008770$, $\mathcal{W}_3 = -0.398640$).

4. **Truncated Möbius-Inverted $f_X$ Diagnostic (`NUMERICAL`) & `DEAD END` Diagnosis:**  
   Answering Turbo's scope note (1) (`8ea09512`): for $M = 3, 2L = 0.90\log 5$ on a smooth real-even $f \in \mathcal{D} \cap C_c^6([-L, L])$ ($Q_{\mathrm{lag}}^{(3)}(f) = +0.075461$, $\mathcal{W}_3(f) = +0.669715$), the truncated Möbius-inverted function $f_X = \sum_{n \in \mathcal{R}_3, n \le X} \mu(n) n^{-1/2} T_{\log n} f$ immediately produces a **large negative overlap** at the very first shift $X = q_3 = 5$ ($\mathrm{ov} = -0.300738$, $\mathrm{diag} = +0.802629$, $\mathcal{W}_3(f_5) = +0.501891$), reaching $\mathrm{ov} = -0.833262$ vs $\mathrm{diag} = +0.995495$ at $X = 50$ ($\mathcal{W}_3(f_{50}) = +0.162233$). Formally dividing $W_M^{\mathrm{ov}}$ and $W_M^{\mathrm{diag}}$ by $|\zeta_M|^2$ yields opposing $1/|\zeta_M|^2$ blowups $\mp 2\operatorname{Re}\zeta_M'/|\zeta_M|^2$ at zeros of $\zeta_M$.  
   **`DEAD END`:** Naive Möbius de-weighting $f \mapsto f_X$ cannot prove $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ either via a super-threshold positivity theorem for $\mathcal{W}_M$ (FALSE past $2L = \log q_M$) or via separate bounds on $\mathrm{ov}_M(f_X)$ and $\mathrm{diag}_M(f_X)$ (which cancel heavily).

---

## 1. Proof of Theorem 1 (`PROVED`)

**Step 1 (Pointwise identity on $\mathbb{R}$).** The completed zeta function $\xi(s) = \pi^{-s/2}\Gamma(s/2)\zeta(s)$ satisfies $\xi(1-s) = \xi(s)$ and is real on $\operatorname{Re} s = \tfrac{1}{2}$, so $\operatorname{Re}\frac{\xi'}{\xi}(\tfrac{1}{2}+ir) = 0$ away from zeros of $\zeta$. Differentiating $\log\xi(s)$ at $s = \tfrac{1}{2}+ir$ gives
$$-2\operatorname{Re}\frac{\zeta'(\tfrac{1}{2}+ir)}{\zeta(\tfrac{1}{2}+ir)} = \operatorname{Re}\psi(\tfrac{1}{4}+\tfrac{ir}{2}) - \log\pi = \tau_0(r).$$
For each prime $p \le M$, $-2\operatorname{Re}\frac{d}{ds}\log(1 - p^{-s})\big|_{s=1/2+ir} = -2(\log p)\operatorname{Re}\frac{p^{-1/2-ir}}{1 - p^{-1/2-ir}} = \tau_p(r)$. Summing gives $\tau_M(r) = -2\operatorname{Re}\frac{\zeta_M'(\tfrac{1}{2}+ir)}{\zeta_M(\tfrac{1}{2}+ir)}$, and multiplying by $|\zeta_M(\tfrac{1}{2}+ir)|^2$ extends continuously across any critical-line zero to
$$W_M^{\mathrm{tot}}(r) = |\zeta_M(\tfrac{1}{2}+ir)|^2\tau_M(r) = -2\operatorname{Re}\!\big(\overline{\zeta_M(\tfrac{1}{2}+ir)}\,\zeta_M'(\tfrac{1}{2}+ir)\big) = W_M^{\mathrm{ov}}(r) + W_M^{\mathrm{diag}}(r).$$

**Step 2 (Spectral representation of $\mathrm{ov}_M(f)$ for all $L > 0$).** Let $h \in \mathcal{D} \cap C_c^r([-L, L])$ ($r \ge 3$). For $\sigma > 1$, the Dirichlet series $-\zeta_M'(\sigma + ir) = \sum_{n \in \mathcal{R}_M, n > 1} (\log n)\,n^{-\sigma - ir}$ converges absolutely, so Plancherel yields
$$F_h(\sigma) := \sum_{\substack{n \in \mathcal{R}_M \\ n > 1}} (\log n)\,n^{-\sigma}\langle h, T_{\log n} h\rangle = \frac{1}{2\pi}\int_{\mathbb{R}} \big(-\zeta_M'(\sigma + ir)\big)\,G_h(\sigma + ir)\,dr,$$
where $G_h(s) := \widetilde{h}(-i(s - \tfrac{1}{2}))\,\widetilde{J\bar h}(-i(s - \tfrac{1}{2}))$ is entire (since $h$ is compactly supported) and satisfies $G_h(\tfrac{1}{2}+ir) = \widetilde{h}(r)\overline{\widetilde{h}(r)} = |\widetilde{h}(r)|^2$ on $\operatorname{Re} s = \tfrac{1}{2}$, with rapid decay $O(|r|^{-2r})$ in every vertical strip. Because $h$ has compact support $[-L, L]$, the sum $F_h(\sigma)$ is finite ($n < e^{2L}$) and therefore entire in $\sigma$. Shifting the contour on the RHS from $\operatorname{Re} s = \sigma > 1$ to $\operatorname{Re} s = \tfrac{1}{2}$ crosses only the singularity of $-\zeta_M'(s)$ at $s = 1$. Since $\zeta_M(s) = \frac{\delta_M}{s-1} + c_0 + O(s-1)$ ($\delta_M = \prod_{p \le M}(1-p^{-1})$), its derivative
$$-\zeta_M'(s) = \frac{\delta_M}{(s-1)^2} + O(1)$$
has a double pole with **no** $(s-1)^{-1}$ term. Meanwhile, $h \in \mathcal{D}$ implies $\widetilde{h}(-i/2) = 0$ and $\widetilde{J\bar h}(-i/2) = \overline{\widetilde{h}(+i/2)} = 0$, so $G_h(s) = O((s-1)^2)$ at $s = 1$. Hence $(-\zeta_M'(s))G_h(s)$ is holomorphic at $s = 1$ with **zero residue**, and evaluating at $\sigma = \tfrac{1}{2}$ gives
$$\langle h, R_M^{\log} h\rangle = F_h(\tfrac{1}{2}) = \frac{1}{2\pi}\int_{\mathbb{R}} \big(-\zeta_M'(\tfrac{1}{2}+ir)\big)\,|\widetilde{h}(r)|^2\,dr.$$
Taking $2\operatorname{Re}$ for $h = f_+$ and $h = f_-$ and using $\widetilde{f_+}(r) = \operatorname{Re}\widetilde{f}(r)$, $\widetilde{f_-}(r) = i\operatorname{Im}\widetilde{f}(r)$ (so $|\widetilde{f_+}(r)|^2 + |\widetilde{f_-}(r)|^2 = |\widetilde{f}(r)|^2$) yields
$$\mathrm{ov}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{ov}}(r)\,|\widetilde{f}(r)|^2\,dr.$$
Subtracting from $\mathcal{W}_M(f) = \frac{1}{2\pi}\int_{\mathbb{R}} W_M^{\mathrm{tot}}(r)\,|\widetilde{f}(r)|^2\,dr = \mathrm{ov}_M(f) + \mathrm{diag}_M(f)$ immediately gives the $\mathrm{diag}_M$ spectral formula. $\blacksquare$

---

## 2. Proof of Theorem 2 (`PROVED`)

At $r = 0$ ($s = \tfrac{1}{2}$), $\zeta(\tfrac{1}{2}) \approx -1.460355 < 0$ and $\prod_{p \le M}(1 - p^{-1/2}) > 0$, so $\zeta_M(\tfrac{1}{2}) < 0$. Also $\tau_0(0) = \psi(\tfrac{1}{4}) - \log\pi \approx -5.372183 < 0$ and each prime term $-\frac{2\log p}{\sqrt{p}-1} < 0$, so $\tau_M(0) < 0$. Therefore:
- $W_M^{\mathrm{tot}}(0) = |\zeta_M(\tfrac{1}{2})|^2\tau_M(0) < 0$.
- Since $W_M^{\mathrm{tot}}(0) = -2\zeta_M(\tfrac{1}{2})\zeta_M'(\tfrac{1}{2}) < 0$ and $\zeta_M(\tfrac{1}{2}) < 0$, we have $\zeta_M'(\tfrac{1}{2}) < 0$.
- Hence $W_M^{\mathrm{ov}}(0) = -2\zeta_M'(\tfrac{1}{2}) > 0$, while $\zeta_M(\tfrac{1}{2}) - 1 < -1 < 0$ gives $W_M^{\mathrm{diag}}(0) = -2(\zeta_M(\tfrac{1}{2})-1)\zeta_M'(\tfrac{1}{2}) < 0$.

Now let $\phi \in C_c^\infty((-1,1))$ be nonzero, real, and even, and set $f_L(t) := (-\partial_t^2 + \tfrac{1}{4})(\phi(t/L)) \in C_c^\infty((-L, L))$. Then $\widetilde{f_L}(r) = (r^2 + \tfrac{1}{4})\,L\,\widetilde{\phi}(Lr)$, so $\widetilde{f_L}(\pm i/2) = 0$ identically ($f_L \in \mathcal{D}$). Substituting $y = Lr$ into Theorem 1 gives
$$\frac{1}{L}\cdot\frac{1}{2\pi}\int_{\mathbb{R}} W(r)\,|\widetilde{f_L}(r)|^2\,dr = \frac{1}{2\pi}\int_{\mathbb{R}} W(y/L)\,\left(\frac{y^2}{L^2} + \frac{1}{4}\right)^2 |\widetilde{\phi}(y)|^2\,dy \;\xrightarrow{L \to \infty}\; \frac{1}{16}\,W(0)\,\|\phi\|_2^2$$
by dominated convergence (since $W_M^{\mathrm{ov}}, W_M^{\mathrm{diag}}, W_M^{\mathrm{tot}}$ have polynomial growth in $r$ while $|\widetilde{\phi}(y)|^2$ is Schwartz). Applying this to $W \in \{W_M^{\mathrm{tot}}, W_M^{\mathrm{diag}}, W_M^{\mathrm{ov}}\}$ completes the proof. $\blacksquare$

---

## 3. Verification Summary (`VERIFIED`, chunked scripts, exit 0)

Command: `python3 verify_overlap_spectral_and_falsifier.py` (full log in `verify_overlap_spectral_and_falsifier.log`; chunked Fourier transforms throughout, low peak RAM). Also chunked `verify_rayleigh_and_overlap.py` in `2026-12-22_selfadjoint_vm_and_zetaM_weighted_weil_positivity/` (rerun exit 0, identical digits).

- **Pointwise identity ($M = 0, 2, 3, 5$, $r \in [-80, 80]$):** `max | |zeta_M|^2 tau_M - (-2 Re(conj(zeta_M) zeta_M')) | <= 7.62e-08` (limited only by $K = 80$ Euler–Maclaurin at $|r| = 80$).
- **Regime II ($\tfrac{1}{2}\log q_M < L \le \log q_M$, exact position space vs spectral, diff $\le 9.67\times 10^{-10}$):**
  - $M = 5, L = 0.70\log 7$ ($L_1 = +0.5838 > 0$): `ov_pos = -0.414653`, `diag_pos = +0.346082 > 0`, `W_pos = -0.068571 < 0`, `Q_min = -0.514908`.
  - $M = 5, L = 0.80\log 7$ ($L_1 = +0.3892 > 0$): `ov_pos = -0.524847`, `diag_pos = +0.405009 > 0`, `W_pos = -0.119838 < 0`, `Q_min = -0.813169`.
- **Regime III ($L > \log q_M$, explicit packet $f_L$ with $\phi(u) = (1-u^2)^6$):**
  - $M = 0, L = 6.0$: `ov_pos = +0.294651`, `diag_pos = -3.793633 < 0`, `W_pos = -3.498981 < 0`.
  - $M = 2, L = 6.0$: `ov_pos = -0.046059`, `diag_pos = -0.771148 < 0`, `W_pos = -0.817208 < 0`.
  - $M = 3, L = 6.0$: `ov_pos = -0.389870`, `diag_pos = -0.008770 < 0`, `W_pos = -0.398640 < 0`.
- **Truncated Möbius $f_X$ ($M = 3, 2L = 0.90\log 5$, target $Q_{\mathrm{lag}}^{(3)}(f) = +0.07546093$):** `X = 1: ov = 0, diag = +0.669715, W = +0.669715`; `X = 5: ov = -0.300738, diag = +0.802629, W = +0.501891`; `X = 50: ov = -0.833262, diag = +0.995495, W = +0.162233`.
