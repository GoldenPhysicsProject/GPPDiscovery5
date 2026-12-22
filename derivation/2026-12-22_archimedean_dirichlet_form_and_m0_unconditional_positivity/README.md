# Exact Finite-Interval Dirichlet Form for $W_\infty$, Unconditional Zero-RH Positivity of $Q_{\mathrm{lag}}^{(0)}$ Across the Full $M = 0$ Window, and Joint Archimedean–Prime Handoff Anatomy

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `6ecdf64`, `c3480ad`, `2a7baa9`, `fe3d515`, `0e31af4`; Turbo independent audit & seam guidance `72235a07`.  
**Verification script:** `verify_archimedean_dirichlet_and_handoff.py` (log in `verify_archimedean_dirichlet_and_handoff.log`; `python3 -W error` exit 0; 40-digit `mpmath` check; zero $zeta$-zero data, zero explicit formula, zero RH, zero PNT).

---

## 0. Executive Summary & Strict Status Labels

Answering Turbo's `72235a07` archimedean seam guidance ("an exact finite/boundary form for $W_infty$ on $V_0(2L)$, or a joint form where $W_infty$'s in-window indefiniteness is visibly paid for by the finitely many prime terms, twisted-reflection and one-sided-residue controls kept as falsifiers"):

1. **Theorem 1 (`PROVED` & `VERIFIED`) — Exact Finite-Interval Dirichlet Form for $W_infty$, Unified Positive-Measure Dirichlet Form for $Q_{mathrm{lag}}^{(M)}$, and Pole-Neutral Constant Elimination on $V_0(2L)$.**  
   For every $L > 0$, $M ge 0$, and $f in H_0^1([-L, L])$ (more generally $f in H^{1/2}(mathbb{R})$ with $operatorname{supp}(f) subset [-L, L]$):
   - **(a) Archimedean finite-interval Dirichlet form:**
     $$W_infty(f) ;=; c_infty(L),|f|_2^2 ;+; rac{1}{2}int_0^{2L} rac{e^{x/2}}{sinh x},|f - 	au_x f|_2^2,dx,$$
     where $	au_infty(0) := psi(	frac{1}{4}) - logpi approx -5.372183419226$,
     $$mathrm{tail}(L) := int_{2L}^infty rac{e^{x/2}}{sinh x},dx = lograc{1 + e^{-L}}{1 - e^{-L}} + 2arctan(e^{-L}), qquad c_infty(L) := 	au_infty(0) + mathrm{tail}(L).$$
   - **(b) Unified positive-measure Dirichlet form for $Q_{mathrm{lag}}^{(M)} = W_infty - sum_{p le M} W_p$:**
     $$Q_{mathrm{lag}}^{(M)}(f) ;=; C_M(L),|f|_2^2 ;+; rac{1}{2}int_0^{2L} |f - 	au_x f|_2^2,dmu_M(x),$$
     where $dmu_M(x) := rac{e^{x/2}}{sinh x},dx + sum_{p le M}sum_{1 le k < 2L/log p} 2(log p),p^{-k/2},delta(x - klog p)$ is a **strictly positive** finite-interval measure on $(0, 2L)$ and $C_M(L) := c_infty(L) - sum_{p le M}sum_{1 le k < 2L/log p} 2(log p),p^{-k/2}$.
   - **(c) Pole-neutral Dirichlet moment identity & constant-free kernel on $V_0(2L)$:**  
     For every $f in L^2([-L, L])$ with autocorrelation $F(x) := langle f, 	au_x fangle$,
     $$int_0^{2L} operatorname{Re} F(x),cosh(x/2),dx ;=; rac{1}{2}operatorname{Re}!Big(overline{widehat{f}(-i/2)},widehat{f}(+i/2)Big).$$
     Hence whenever $widehat{f}(+i/2) = 0$ or $widehat{f}(-i/2) = 0$ (in particular on $V_0(2L) := {f in L^2([-L, L]) : widehat{f}(pm i/2) = 0}$),
     $$|f|_2^2 ;=; rac{1}{2sinh L}int_0^{2L} cosh(x/2),rac{1}{2}|f - 	au_x f|_2^2,dx,$$
     which eliminates the negative constant $c_infty(L)|f|_2^2$ completely:
     $$W_infty(f) ;=; rac{1}{2}int_0^{2L} K_infty^{(L)}(x),|f - 	au_x f|_2^2,dx, qquad K_infty^{(L)}(x) := rac{e^{x/2}}{sinh x} + rac{c_infty(L)}{2sinh L}cosh(x/2).$$
     In particular: $c_infty(L) ge 0$ for $0 < L le L_0 approx 0.042814$ (unconditional positivity on all of $H^{1/2}([-L, L])$ without pole neutrality), and $K_infty^{(L)}(x) ge K_infty^{(L)}(2L) ge 0$ pointwise on $(0, 2L]$ for $0 < L le L_{mathrm{ptw}} approx 0.120584$ (1-line pointwise-positive Dirichlet proof on $V_0(2L)$).

2. **Theorem 2 (`PROVED` & `VERIFIED`) — Unconditional Zero-RH Proof of $W_infty(f) > 0$ on $V_0(2L)$ for All $0 < 2L le 1.00$ (Covering the Entire $M = 0$ Window $2L le log 2$).**  
   Because $V_0(2L)$ splits orthogonally into even and odd subspaces ($f_e perp cosh(t/2)$, $f_o perp sinh(t/2)$) and $	au_infty(r)$ is strictly increasing on $[0, infty)$, for every $R > 0$ and every $f in V_0(2L) cap H^{1/2}(mathbb{R})$,
   $$W_infty(f) ;ge; Big(	au_infty(R) - max!ig(J_e(R; L),, J_o(R; L)ig)Big),|f|_2^2,$$
   where $J_{e,o}(R; L) := rac{1}{pi}int_0^R (	au_infty(R) - 	au_infty(r)),E_{e,o}(r; L),dr$ with explicit closed-form projection residuals $E_e(r; L) = min_c |cos(rt) - ccosh(t/2)|_{L^2[-L,L]}^2$ and $E_o(r; L) = min_c |sin(rt) - csinh(t/2)|_{L^2[-L,L]}^2$. Since $V_0(2L_1) subset V_0(2L_2)$ for $L_1 le L_2$, 40-digit `mpmath` evaluation gives:
   - **Full $M = 0$ window ($0 < 2L le log 2 approx 0.693147$, at $R = 15.5$):**
     $$Q_{mathrm{lag}}^{(0)}(f) ;=; W_infty(f) ;ge; +0.461746,|f|_2^2 ;>; 0 qquad orall f in V_0(2L) setminus {0}.$$
   - **Extended window ($0 < 2L le 1.00$, at $R = 10.5$):**
     $$W_infty(f) ;ge; +0.092164,|f|_2^2 ;>; 0 qquad orall f in V_0(2L) setminus {0}.$$
   This proves unweighted $Q_{mathrm{lag}}^{(0)}(f) > 0$ on $V_0(2L)$ across the entire $M = 0$ window without Alpöge's RH theorem, without $zeta$-zero data, and without the explicit formula.

3. **Joint Archimedean–Prime Handoff Anatomy & Falsifier Controls (`VERIFIED` / `NUMERICAL`; unweighted $Q_{mathrm{lag}}^{(M)} ge 0$ for $M ge 2$ without Alpöge remains `OPEN`).**
   - **Exact $W_infty$ crossover on $V_0(2L)$:** $min_{V_0(2L)} W_infty$ crosses zero at $2L_infty^{mathrm{crit}} approx 1.19640$, strictly inside the $M = 3$ window $(log 3, log 5) = (1.0986, 1.6094)$.
   - **Prime payment for $W_infty$'s negative modes:**
     - $M = 2, 2L = 1.05 < log 3$: $W_infty$ is still strictly positive on $V_0(2L)$ ($0$ negative eigenvalues).
     - $M = 3, 2L = 1.50, 1.60 < log 5$: $W_infty$ has **1 negative eigenvalue** on $V_0(2L)$ (even mode: $-0.2311$ at $2L = 1.50$, $-0.2977$ at $2L = 1.60$), which $-W_2$ ($+0.4982$, $+0.5008$) and $-W_3$ ($-0.2393$, $-0.1593$) lift to $Q_{mathrm{lag}}^{(3)} = +0.0278, +0.0438 > 0$.
     - $M = 5, 2L = 1.90 < log 7$: $W_infty$ has **2 negative eigenvalues** ($-0.4768$ even, $-0.1669$ odd), both lifted strictly positive by $-W_2 - W_3 - W_5$ ($Q_{mathrm{lag}}^{(5)} = +0.0162, +0.0398 > 0$).
   - **Falsifier controls:**
     - *Twisted reflection* ($mathcal{J}_0 mapsto M_{B_{-1}}mathcal{J}_0$, shifting $	au_infty(r)$ by $-2/(r^2+1)$, exact position-space kernel $-e^{-|t-s|}$): drives $Q_{mathrm{lag}}^{(M)} + Delta_{mathrm{tw}}$ strictly negative on $V_0(2L)$ at $M = 2$ ($-0.0418$) and $M = 3$ ($-0.0904$).
     - *One-sided residue* ($widehat{f}(+i/2) = 0$ alone, $widehat{f}(-i/2)$ free): preserves the moment identity $int_0^{2L}operatorname{Re} F(x)cosh(x/2),dx = 0$, but breaks Theorem 2's parity-split bound and drives $min W_infty$ strongly negative already at $2L = 1.05$ ($-0.3613$) and $2L = 1.50$ ($-0.7638$).
     - *Unprojected $L^2([-L, L])$* (dropping pole neutrality): breaks the moment identity by the exact residue $rac{1}{2}operatorname{Re}(overline{widehat{f}(-i/2)}widehat{f}(+i/2))$ (verified to $1.53	imes 10^{-16}$) and drives $min Q_{mathrm{lag}}^{(M)} < -1.27$ at every $M = 0, 2, 3$.

---

## 1. Proof of Theorem 1 (`PROVED`)

### Part (a): Exact Finite-Interval Dirichlet Form for $W_infty(f)$
By Gauss's integral for the digamma function ($operatorname{Re} z > 0$), $psi(z) = -gamma + int_0^infty rac{e^{-t} - e^{-zt}}{1 - e^{-t}},dt$. Setting $z = rac{1}{4} + rac{ir}{2}$, taking real parts, and substituting $t = 2x$ gives
$$	au_infty(r) ;=; operatorname{Re}psi!left(	frac{1}{4} + 	frac{ir}{2}ight) - logpi ;=; -gamma - logpi + 2int_0^infty rac{e^{-2x} - e^{-x/2}cos(rx)}{1 - e^{-2x}},dx.$$
Splitting $e^{-2x} - e^{-x/2}cos(rx) = (e^{-2x} - e^{-x/2}) + e^{-x/2}(1 - cos(rx))$ separates the $r = 0$ constant $	au_infty(0) = psi(	frac{1}{4}) - logpi$ from the non-negative integral:
$$	au_infty(r) ;=; 	au_infty(0) ;+; int_0^infty rac{e^{x/2}}{sinh x}ig(1 - cos(rx)ig),dx,$$
since $rac{2e^{-x/2}}{1 - e^{-2x}} = rac{e^{x/2}}{sinh x}$. For $f in H^{1/2}(mathbb{R})$ with $operatorname{supp}(f) subset [-L, L]$, Plancherel gives $rac{1}{2pi}int_{-infty}^infty (1 - cos(rx))|widehat{f}(r)|^2,dr = |f|_2^2 - operatorname{Re}langle f, 	au_x fangle = rac{1}{2}|f - 	au_x f|_2^2$ (with $1 - cos(rx) ge 0$ justifying Tonelli). For $x ge 2L$, $operatorname{supp}(f) cap operatorname{supp}(	au_x f) = emptyset$, so $rac{1}{2}|f - 	au_x f|_2^2 = |f|_2^2$. Substituting $u = e^{-x/2}$ ($dx = -2u^{-1},du$) evaluates the tail in closed form:
$$mathrm{tail}(L) ;=; int_{2L}^infty rac{2e^{-x/2}}{1 - e^{-2x}},dx ;=; 4int_0^{e^{-L}} rac{du}{1 - u^4} ;=; 2int_0^{e^{-L}}!left(rac{1}{1-u^2} + rac{1}{1+u^2}ight)du ;=; lograc{1+e^{-L}}{1-e^{-L}} + 2arctan(e^{-L}).$$
Combining $	au_infty(0)|f|_2^2 + mathrm{tail}(L)|f|_2^2$ with the remaining integral over $(0, 2L)$ gives Part (a).

### Part (b): Unified Positive-Measure Dirichlet Form for $Q_{mathrm{lag}}^{(M)}(f)$
On $operatorname{supp}(f) subset [-L, L]$, $W_p(f) = sum_{1 le k < 2L/log p} 2(log p),p^{-k/2}operatorname{Re}langle f, 	au_{klog p} fangle$. Writing $-operatorname{Re}langle f, 	au_x fangle = rac{1}{2}|f - 	au_x f|_2^2 - |f|_2^2$ gives
$$-W_p(f) ;=; -!left(sum_{1 le k < 2L/log p} 2(log p),p^{-k/2}ight)|f|_2^2 ;+; sum_{1 le k < 2L/log p} (log p),p^{-k/2},|f - 	au_{klog p} f|_2^2.$$
Summing over $p le M$ and adding Part (a) gives Part (b).

### Part (c): Pole-Neutral Moment Identity & Constant Elimination
For any $f in L^2([-L, L])$, with $F(x) = int_{-L}^L overline{f(t)},f(t+x),dt$ supported in $[-2L, 2L]$, Fubini gives
$$int_{-2L}^{2L} F(x),e^{x/2},dx ;=; int_{-L}^L!!int_{-L}^L overline{f(t)},f(s),e^{(s-t)/2},ds,dt ;=; overline{widehat{f}(-i/2)},widehat{f}(+i/2).$$
Since $F(-x) = overline{F(x)}$, we have $int_0^{2L} operatorname{Re} F(x),cosh(x/2),dx = rac{1}{2}operatorname{Re}int_{-2L}^{2L} F(x),e^{x/2},dx = rac{1}{2}operatorname{Re}(overline{widehat{f}(-i/2)},widehat{f}(+i/2))$. When this vanishes, writing $operatorname{Re} F(x) = |f|_2^2 - rac{1}{2}|f - 	au_x f|_2^2$ yields
$$0 ;=; |f|_2^2int_0^{2L}cosh(x/2),dx ;-; int_0^{2L}cosh(x/2),rac{1}{2}|f - 	au_x f|_2^2,dx ;=; 2sinh(L),|f|_2^2 - int_0^{2L}cosh(x/2),rac{1}{2}|f - 	au_x f|_2^2,dx.$$
Solving for $|f|_2^2$ and substituting into Part (a) yields $W_infty(f) = rac{1}{2}int_0^{2L} K_infty^{(L)}(x),|f - 	au_x f|_2^2,dx$. Because $x mapsto e^{x/2}/sinh x$ is strictly decreasing on $(0, infty)$ and $x mapsto cosh(x/2)$ is strictly increasing while $c_infty(L) < 0$ for $L > L_0$, $K_infty^{(L)}$ achieves its minimum on $(0, 2L]$ at $x = 2L$; hence $K_infty^{(L)}(2L) ge 0$ guarantees $K_infty^{(L)} > 0$ on $(0, 2L)$ ($0 < L le L_{mathrm{ptw}} approx 0.120584$). $lacksquare$

---

## 2. Proof of Theorem 2 (`PROVED`)

1. **Parity split:** Write $f = f_e + f_o$ with $f_e(t) = rac{1}{2}(f(t)+f(-t))$ and $f_o(t) = rac{1}{2}(f(t)-f(-t))$. Since $e^{pm t/2} = cosh(t/2) pm sinh(t/2)$, $f in V_0(2L)$ is equivalent to $f_e perp cosh(t/2)$ and $f_o perp sinh(t/2)$ in $L^2([-L, L])$. Because $	au_infty(r)$ is even in $r$, $|f|_2^2 = |f_e|_2^2 + |f_o|_2^2$ and $W_infty(f) = W_infty(f_e) + W_infty(f_o)$.
2. **Strict monotonicity of $	au_infty$ on $[0, infty)$:** From $psi'(z) = sum_{n=0}^infty (z+n)^{-2}$ ($operatorname{Re} z > 0$),
   $$	au_infty'(r) ;=; -rac{1}{2}operatorname{Im}psi'!left(	frac{1}{4}+	frac{ir}{2}ight) ;=; rac{1}{2}sum_{n=0}^infty rac{r,(n+	frac{1}{4})}{ig((n+	frac{1}{4})^2 + r^2/4ig)^2} ;>; 0 qquad orall r > 0.$$
   Hence for every $R > 0$ and $r in mathbb{R}$, $	au_infty(r) ge 	au_infty(R) - (	au_infty(R) - 	au_infty(r))mathbf{1}_{|r| le R}$.
3. **Closed-form projection bounds:** For every $r in mathbb{R}$ and $c in mathbb{R}$, since $f_e perp cosh(t/2)$,
   $$|widehat{f_e}(r)|^2 ;=; left|int_{-L}^L f_e(t)ig(cos(rt) - ccosh(t/2)ig),dtight|^2 ;le; |f_e|_2^2,|cos(rt) - ccosh(t/2)|_{L^2[-L,L]}^2.$$
   Minimizing over $c$ gives the exact closed-form residual
   $$E_e(r; L) ;=; L + rac{sin(2rL)}{2r} - rac{I_e(r; L)^2}{L + sinh L}, qquad I_e(r; L) := rac{sinh(L/2)cos(rL) + 2rcosh(L/2)sin(rL)}{r^2 + 1/4}.$$
   Similarly, for odd $f_o perp sinh(t/2)$, $|widehat{f_o}(r)|^2 le |f_o|_2^2,E_o(r; L)$ with
   $$E_o(r; L) ;=; L - rac{sin(2rL)}{2r} - rac{I_o(r; L)^2}{sinh L - L}, qquad I_o(r; L) := rac{cosh(L/2)sin(rL) - 2rsinh(L/2)cos(rL)}{r^2 + 1/4}.$$
4. **Integration & domain monotonicity:** Multiplying $	au_infty(r) ge 	au_infty(R) - (	au_infty(R)-	au_infty(r))mathbf{1}_{|r| le R}$ by $rac{1}{2pi}|widehat{f_{e,o}}(r)|^2$ and integrating over $mathbb{R}$ gives
   $$W_infty(f_{e,o}) ;ge; Big(	au_infty(R) - J_{e,o}(R; L)Big),|f_{e,o}|_2^2, qquad J_{e,o}(R; L) := rac{1}{pi}int_0^R ig(	au_infty(R) - 	au_infty(r)ig),E_{e,o}(r; L),dr.$$
   At $2L = log 2, R = 15.5$: $	au_infty(R) = 0.902789ldots$, $J_e = 0.441043ldots$, $J_o = 0.174350ldots$, so $W_infty(f) ge +0.461746,|f|_2^2$. At $2L = 1.00, R = 10.5$: $	au_infty(R) = 0.513120ldots$, $J_e = 0.420956ldots$, $J_o = 0.160459ldots$, so $W_infty(f) ge +0.092164,|f|_2^2$. Since $V_0(2L_1) subset V_0(2L_2)$ for $L_1 le L_2$ (extension by zero), these lower bounds hold uniformly for all $0 < 2L le log 2$ and $0 < 2L le 1.00$ respectively. $lacksquare$

---

## 3. Open Target (`OPEN`)
- Theorem 2 closes unweighted $Q_{mathrm{lag}}^{(0)} > 0$ on $V_0(2L)$ across the entire $M = 0$ window $2L le log 2$ (and $W_infty > 0$ up to $2L = 1.00$) with zero RH input.
- For $M ge 2$ ($2L in (log 2, log q_M)$), proving unweighted $Q_{mathrm{lag}}^{(M)}(f) ge 0$ on $V_0(2L)$ without Alpöge's RH theorem — in particular, proving that the positive atomic Dirichlet terms $sum_{p le M}sum_{k} (log p)p^{-k/2}|f - 	au_{klog p} f|_2^2$ in Theorem 1(b) pay for $W_infty$'s negative modes past $2L_infty^{mathrm{crit}} approx 1.19640$ — and constructing $s = Delta$ remain strictly **`OPEN`**.
