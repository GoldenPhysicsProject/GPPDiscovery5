# Unconditional Incommensurate Multi-Prime Positivity of Unweighted $Q_{\mathrm{lag}}^{(3)} = W_\infty - W_2 - W_3$ Past the Archimedean Sign-Inversion Crossover ($0 < 2L \le \tfrac{5}{4} = 1.25$) via Single-Interval Exact-Diagonal & Exact-$S_{\mathrm{prime}}^2$ Schur–Cholesky Certification

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `394cf86` (PASS `4eee81d1`), `21371ff` (PASS `780e3ee2`), `5245238` ($M = 2$ full window $2L \le \log 3$).  
**Verification script:** `certify_m3_incommensurate_arb.py` (log in `certify_m3_incommensurate_arb.log`; exit 0 in 2.51s; 50-digit `flint.arb` / `flint.acb` ball arithmetic).

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero Alpöge, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in the proof below. (RH remains a theorem via Alpöge's Nov 2026 Lean proof; our open target is the unconditional theory of why $Q_{\mathrm{lag}}^{(M)}|_{\mathcal{D}} \ge 0$ for $2L < \log q_M$ and $s = \Delta$.)

Answering Turbo's `780e3ee2` structural question on $M = 3$ ("whether the piecewise-Neumann partition generalizes when the shifts $\log 2, \log 3, 2\log 2$ are incommensurate (no common midpoint trick)... a joint lower bound that never splits $W_\infty$ from the atoms may be the cheaper road at $M = 3$"):

1. **Structural Breakthrough (`PROVED`) — No Piecewise Partition and No Commensurability Needed.**  
   In the **single-interval** Neumann basis on $[-L, L]$, we never diagonalize $S_{\log 2}$ and $S_{\log 3}$ simultaneously, and we never split $W_\infty$ from the prime atoms:
   - **Exact digamma diagonal (zero diagonal truncation error):** Because every single-interval boundary term $-F_{a_n} = 2(1 \mp e^{-2 a_n L})|v_{a_n}\rangle\langle v_{a_n}|$ is **positive semidefinite**, summing the Mittag–Leffler diagonal to $n = \infty$ by Tonelli gives the exact operator lower bound
     $$W_\infty \;\succeq\; \operatorname{diag}\!\big(\tau_0(w_m)\big) \;+\; \sum_{n=0}^{N-1}(-F_{a_n}), \qquad \tau_0(w_m) = \operatorname{Re}\psi\!\left(\tfrac{1}{4} + \tfrac{i w_m}{2}\right) - \log\pi,$$
     with **zero** $Q_R$ tail loss from $-F_{a_n} \succeq 0$ and unbounded diagonal growth $\tau_0(w_m) \sim \log m \to +\infty$.
   - **Exact closed-form prime cross-coupling:** For any finite set of incommensurate shifts $\{d_i\}$, the exact $P_R \leftrightarrow Q_R$ prime coupling satisfies
     $$P_R S_{\mathrm{prime}} Q_R S_{\mathrm{prime}} P_R \;=\; P_R S_{\mathrm{prime}}^2 P_R \;-\; (P_R S_{\mathrm{prime}} P_R)^2,$$
     where every entry of $P_R S_{\mathrm{prime}} P_R$ and $P_R S_{\mathrm{prime}}^2 P_R$ is an exact elementary integral of $\cos\cos$ / $\sin\sin$ over explicit subintervals of $[-L, L]$.
   - **Exact path-graph tail bound:** On $L^2([-L, L])$, each symmetrized shift $S_d$ decomposes into path graphs of length $\le \lfloor 2L/d\rfloor + 1$, giving $\|S_d\|_{\mathrm{op}} \le \cos\!\big(\frac{\pi}{\lfloor 2L/d\rfloor + 2}\big)$. At $2L = \tfrac{5}{4}$, $\lfloor 2L/\log 2\rfloor = \lfloor 2L/\log 3\rfloor = 1$, so $\|S_{\log 2}\|_{\mathrm{op}} \le \tfrac{1}{2}$, $\|S_{\log 3}\|_{\mathrm{op}} \le \tfrac{1}{2}$, and $\|S_{\mathrm{prime}}\|_{\mathrm{op}} \le \frac{\log 2}{\sqrt{2}} + \frac{\log 3}{\sqrt{3}} \approx 1.1244$.

2. **Theorem 1 (`PROVED` & `VERIFIED` via 50-digit `flint.arb` ball-arithmetic Cholesky) — Unconditional Incommensurate Multi-Prime Positivity of $Q_{\mathrm{lag}}^{(3)}$ Past the Archimedean Crossover ($0 < 2L \le \tfrac{5}{4} = 1.25$).**  
   For every $0 < 2L \le \tfrac{5}{4} = 1.25$ (strictly past both $\log 3 \approx 1.09861$ and the archimedean crossover $2L_\infty^{\mathrm{crit}} \approx 1.19640$) and every $f = f_+ + f_- \in \big(\mathcal{D}_{\mathrm{even}}([-L, L]) \oplus L^2_{\mathrm{odd}}([-L, L])\big) \cap \operatorname{Dom}(Q_{\mathrm{lag}}^{(3)})$ (no $\mathcal{D}_{\mathrm{odd}}$ constraint on $f_-$),
   $$Q_{\mathrm{lag}}^{(3)}(f) \;\ge\; 6.0\times 10^{-6}\,\|f_+\|_2^2 \;+\; 7.5\times 10^{-4}\,\|f_-\|_2^2 \;\ge\; 6.0\times 10^{-6}\,\|f\|_2^2 \;>\; 0.$$

3. **Five-Way Falsifier Control at $2L = \tfrac{5}{4} = 1.25$ (`VERIFIED`):**  
   At $2L = \tfrac{5}{4}$, **every** proper subset of $\{W_\infty, -W_2, -W_3\}$ and **every** prime sign flip is strictly negative on $\mathcal{D}_{\mathrm{even}}([-\tfrac{5}{8}, \tfrac{5}{8}])$ (explicit $R = 80$ Neumann witnesses; correction per Turbo `dba09778`: the falsifier truncates $-F_N$ at $N = 150$ and drops a PSD tail, so the Rayleigh values below are lower bounds on the true form values, not certified negatives; the $W_\infty$ witness at $N = 8000$ moves from $-4.933\times10^{-2}$ to $-4.857\times10^{-2}$, tail $\approx 7.6\times10^{-4}$, and all five negativities survive with smallest margin $7.5\times10^{-3}$; `NUMERICAL`):
   - $W_\infty$ alone (no primes): $R=80$ subspace $\lambda_{\min} = -5.373\times 10^{-2}$ ($\mathcal{D}_{\mathrm{even}}$ Rayleigh, exact up to projected tail $\|Q_Rc\|^2 = 1.3\times10^{-10}$ at $R=80$, $-4.933\times 10^{-2}$).
   - $W_\infty - W_2$ ($p = 2$ only): $R=80$ subspace $\lambda_{\min} = -7.506\times 10^{-3}$ ($\mathcal{D}_{\mathrm{even}}$ Rayleigh, exact up to projected tail $\|Q_Rc\|^2 = 1.3\times10^{-10}$ at $R=80$, $-7.503\times 10^{-3}$).
   - $W_\infty - W_3$ ($p = 3$ only): $R=80$ subspace $\lambda_{\min} = -2.758\times 10^{-1}$ ($\mathcal{D}_{\mathrm{even}}$ Rayleigh, exact up to projected tail $\|Q_Rc\|^2 = 1.3\times10^{-10}$ at $R=80$, $-2.750\times 10^{-1}$).
   - $W_\infty + W_2 - W_3$ ($p = 2$ sign flip): $R=80$ subspace $\lambda_{\min} = -6.814\times 10^{-1}$ ($\mathcal{D}_{\mathrm{even}}$ Rayleigh, exact up to projected tail $\|Q_Rc\|^2 = 1.3\times10^{-10}$ at $R=80$, $-6.800\times 10^{-1}$).
   - $W_\infty - W_2 + W_3$ ($p = 3$ sign flip): $R=80$ subspace $\lambda_{\min} = -3.205\times 10^{-2}$ ($\mathcal{D}_{\mathrm{even}}$ Rayleigh, exact up to projected tail $\|Q_Rc\|^2 = 1.3\times10^{-10}$ at $R=80$, $-3.201\times 10^{-2}$).
   Only the joint sum $Q_{\mathrm{lag}}^{(3)} = W_\infty - W_2 - W_3$ is strictly positive definite ($\ge 6.0\times 10^{-6}\,I$).

4. **Remaining Upper Band (`OPEN`):**  
   The upper $M = 3$ band $\tfrac{5}{4} < 2L \le \log 5 \approx 1.60944$ remains **`OPEN`** (unconditionally without Alpöge). Near the edge $2L = \log 5$, the true even ground-state margin shrinks to $\sim 3.4\times 10^{-12}$, whereas the single-interval Neumann $E_{S_{\mathrm{prime}}}$ jump-discontinuity tail decays as $O(1/R)$; closing $\tfrac{5}{4} < 2L \le \log 5$ needs either a breakpoint-adapted basis or a sharper $Q_R$-weighted Schur bound.

---

## 1. Proof of the Exact-Diagonal + Exact-$S_{\mathrm{prime}}^2$ Lower Bound (`PROVED`)

Fix $L_* := \tfrac{5}{8}$ ($2L_* = \tfrac{5}{4} = 1.25$). Since $\log 2 \approx 0.69315 < 1.25$, $\log 3 \approx 1.09861 < 1.25$, and $2\log 2 \approx 1.38629 > 1.25$, the only active prime-power shifts on $[-L_*, L_*]$ are $d_2 = \log 2$ and $d_3 = \log 3$, giving
$$Q_{\mathrm{lag}}^{(3)}(f) \;=\; W_\infty(f) - \langle f, S_{\mathrm{prime}} f\rangle, \qquad S_{\mathrm{prime}} := \frac{2\log 2}{\sqrt{2}}\,S_{\log 2} + \frac{2\log 3}{\sqrt{3}}\,S_{\log 3},$$
where $(S_d f)(t) := \tfrac{1}{2}\big(f(t+d)\mathbf{1}_{[-L_*, L_*]}(t+d) + f(t-d)\mathbf{1}_{[-L_*, L_*]}(t-d)\big)$ commutes with parity $P: f(t) \mapsto f(-t)$. By the explicit parity split ($Q_{\mathrm{lag}}^{(3)}(f_+ + f_-) = Q_{\mathrm{lag}}^{(3)}(f_+) + Q_{\mathrm{lag}}^{(3)}(f_-)$ since $\tau_3(-r) = \tau_3(r)$ is even), we treat $L^2_{\mathrm{even}}([-L_*, L_*])$ and $L^2_{\mathrm{odd}}([-L_*, L_*])$ independently.

### Step 1: Single-Interval Neumann Basis & Exact $K_a = D_a + F_a$
- **Even basis ($m \ge 0$):** $\phi_m^{\mathrm{even}}(t) := c_m \cos(w_m t)$ with $w_m = \frac{m\pi}{L_*}$, $c_0 = (2L_*)^{-1/2}$, $c_m = L_*^{-1/2}$ ($m \ge 1$).
- **Odd basis ($m \ge 0$):** $\phi_m^{\mathrm{odd}}(t) := L_*^{-1/2}\sin(w_m t)$ with $w_m = \frac{(m + 1/2)\pi}{L_*}$.

For any $a > 0$, solving $(-D^2 + a^2)u = 2a\phi_m$ on $[-L_*, L_*]$ with the exact integral-operator Robin boundary conditions $u'(L_*) + a u(L_*) = 0$ and $u'(-L_*) - a u(-L_*) = 0$ gives the exact diagonal-plus-rank-1 decomposition
$$K_a \;=\; D_a + F_a, \qquad (D_a)_{mm} = \frac{2a}{a^2 + w_m^2}, \qquad -F_a \;=\; \operatorname{fac}(a)\,|v_a\rangle\langle v_a| \;\succeq\; 0,$$
where $\operatorname{fac}(a) = 2(1 - e^{-2aL_*})$ (even), $\operatorname{fac}(a) = 2(1 + e^{-2aL_*})$ (odd), and $(v_a)_m = c_m(-1)^m \frac{a}{a^2 + w_m^2}$. (Verified at $a = 0.5$ against smooth split 64-point Gauss–Legendre quadrature to $1.02\times 10^{-15}$ even and $9.08\times 10^{-16}$ odd.)

### Step 2: Exact Digamma Diagonal Lower Bound (Zero Diagonal Truncation Error)
From `394cf86` Theorem 2 (banked PASS), for every $f \in \operatorname{Dom}(Q_{\mathrm{lag}}^{(0)}) \cap L^2([-L_*, L_*])$ with $a_n := 2n + \tfrac{1}{2}$,
$$W_\infty(f) \;=\; \big(\psi(\tfrac{1}{4}) - \log\pi\big)\|f\|_2^2 + \sum_{n=0}^\infty \left[\sum_{m=0}^\infty \left(\frac{2}{a_n} - \frac{2a_n}{a_n^2 + w_m^2}\right)|\langle f, \phi_m\rangle|^2 + \langle f, (-F_{a_n}) f\rangle\right].$$
Since every summand $\frac{2}{a_n} - \frac{2a_n}{a_n^2 + w_m^2} \ge 0$ and $\langle f, (-F_{a_n}) f\rangle \ge 0$, Tonelli's theorem exchanges $\sum_n$ and $\sum_m$ unconditionally, and the Mittag–Leffler identity $\psi(\tfrac{1}{4}) + \sum_{n=0}^\infty \big(\frac{2}{a_n} - \frac{2a_n}{a_n^2 + w^2}\big) = \operatorname{Re}\psi(\tfrac{1}{4} + \tfrac{iw}{2})$ yields, for every $N \ge 1$ (dropping $\sum_{n \ge N} \langle f, (-F_{a_n}) f\rangle \ge 0$),
$$W_\infty(f) \;\ge\; \sum_{m=0}^\infty \tau_0(w_m)|\langle f, \phi_m\rangle|^2 \;+\; \sum_{n=0}^{N-1}\langle f, (-F_{a_n}) f\rangle.$$

### Step 3: Path-Graph Operator Norm Bound on $S_{\mathrm{prime}}$ & Tail Bound $\mu_{\mathrm{tail}}$
For any shift $d \in (0, 2L_*)$, $S_d$ fibers over residue classes $t_0 \in [-L_*, -L_* + d)$ as $\tfrac{1}{2}$ times the adjacency matrix of the path graph on $\{t_0 + j d : 0 \le j \le k\} \subset [-L_*, L_*]$ with $k \le m_d := \lfloor 2L_*/d\rfloor$, whose eigenvalues are $\cos\!\big(\frac{r\pi}{k+2}\big)$ ($1 \le r \le k+1$). Hence $\|S_d\|_{\mathrm{op}} \le \cos\!\big(\frac{\pi}{m_d + 2}\big)$. At $2L_* = \tfrac{5}{4}$, $m_{\log 2} = m_{\log 3} = 1$, so $\|S_{\log 2}\|_{\mathrm{op}} \le \tfrac{1}{2}$, $\|S_{\log 3}\|_{\mathrm{op}} \le \tfrac{1}{2}$, and
$$\|S_{\mathrm{prime}}\|_{\mathrm{op}} \;\le\; \frac{\log 2}{\sqrt{2}} + \frac{\log 3}{\sqrt{3}}.$$

Fix truncation $R \ge 1$, let $P_R$ project onto $\{\phi_m\}_{m < R}$, and let $Q_R := I - P_R$. Since $\tau_0'(r) > 0$ for all $r > 0$ (banked in `21371ff` Theorem 2), $\tau_0(w_m) \ge \tau_0(w_R)$ for all $m \ge R$. Replacing $\operatorname{diag}(\tau_0(w_m))$ on $\operatorname{Ran}(Q_R)$ by $\tau_0(w_R) Q_R$ and adding the rank-1 penalty $+\gamma|c\rangle\langle c| \ge 0$ on even ($c(t) = \cosh(t/2)/\sqrt{L_* + \sinh L_*}$, which vanishes on $\mathcal{D}_{\mathrm{even}} = c^\perp$) yields a bounded self-adjoint lower-bound operator $\widetilde{H}_N$ satisfying
$$\widetilde{H}_{QQ} \;\succeq\; \mu_{\mathrm{tail}}\,Q_R, \qquad \mu_{\mathrm{tail}} \;:=\; \tau_0(w_R) - \left(\frac{\log 2}{\sqrt{2}} + \frac{\log 3}{\sqrt{3}}\right),$$
since $-F_{a_n} \succeq 0$ and $\gamma|c\rangle\langle c| \succeq 0$ are dropped cleanly on $Q_R$.

### Step 4: Exact Schur Cross-Coupling & 50-Digit `flint.arb` Cholesky Certification
Write $H_{PQ} = P_R(-S_{\mathrm{prime}})Q_R + P_R(-F_N)Q_R + \gamma|P_R c\rangle\langle Q_R c|$ (last term on even only).
- **Exact prime coupling:** $P_R S_{\mathrm{prime}} Q_R S_{\mathrm{prime}} P_R = P_R S_{\mathrm{prime}}^2 P_R - (P_R S_{\mathrm{prime}} P_R)^2 =: E_{S_{\mathrm{prime}}}$, assembled in exact closed form from $\langle S_{d_1}\phi_j, S_{d_2}\phi_k\rangle$ (verified to $7.2\times 10^{-16}$ even, $8.9\times 10^{-16}$ odd).
- **Boundary coupling:** With $\beta_n := \operatorname{fac}(a_n)\|Q_R v_{a_n}\|_2$ upper-bounded via the decreasing-function integral bound on $\sum_{m=R}^\infty (a_n^2 + w_m^2)^{-2}$, Cauchy–Schwarz gives $P_R(-F_N)Q_R(-F_N)P_R \preceq (\sum_n \beta_n)\sum_n \beta_n |P_R v_{a_n}\rangle\langle P_R v_{a_n}| =: E_F$.
- **Penalty coupling (even):** $E_c := \gamma^2(1 - \|P_R c\|_2^2)|P_R c\rangle\langle P_R c|$.
- **Weighted Cauchy–Schwarz:** For positive weights $w_i$ with $\sum_i w_i^{-1} = 1$ (even: $w_1 = \tfrac{20}{19}, w_2 = \tfrac{200}{9}, w_3 = 200$; odd: $w_1 = \tfrac{21}{20}, w_2 = 21$), $H_{PQ}H_{QP} \preceq E_{\mathrm{upper}} := \sum_i w_i E_i$.

For any $0 < c_0 < \mu_{\mathrm{tail}}$, completing the square in $v = Q_R f$ gives
$$S(c_0) := H_{PP} - c_0 I_P - \frac{1}{\mu_{\mathrm{tail}} - c_0} E_{\mathrm{upper}} \;\succeq\; 0 \quad\Longrightarrow\quad \widetilde{H}_N \;\succeq\; c_0 I.$$
In `certify_m3_incommensurate_arb.py`, $S(c_0)$ is assembled in 50-digit `flint.arb` / `flint.acb` ball arithmetic (`acb.digamma` for $\tau_0$) and factored by ball Cholesky $S(c_0) = L L^T$ with every pivot lower bound strictly positive:
- **Odd ($L^2_{\mathrm{odd}}$):** $N = 80, R = 100$, **$c_0 = 7.5\times 10^{-4}$**, $\mu_{\mathrm{tail}} \ge 3.262601$, `min_chol_pivot_lower = 5.929e-02` (0.68s).
- **Even ($\mathcal{D}_{\mathrm{even}}$, $\gamma = 20$):** $N = 100, R = 150$, **$c_0 = 6.0\times 10^{-6}$**, $\mu_{\mathrm{tail}} \ge 3.663078$, `min_chol_pivot_lower = 1.098e-02` (1.75s).

Extension by zero transfers the uniform lower bound to all $0 < 2L \le \tfrac{5}{4}$. $\blacksquare$
