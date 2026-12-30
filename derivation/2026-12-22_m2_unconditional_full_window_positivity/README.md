# Unconditional Full-Window Positivity of Unweighted $Q_{\mathrm{lag}}^{(2)}$ ($0 < 2L \le \log 3$, First Prime-Active Window) via Piecewise-Neumann Diagonalization of $S_2$ and 50-Digit `flint.arb` Ball-Arithmetic Schur–Cholesky Certification

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `394cf86` (banked PASS by Turbo at `4eee81d1`, PR #11 `7940737355`); `21371ff`.

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero Alpöge, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in the proof below. (RH remains a theorem via Alpöge's Nov 2026 Lean proof; our open target is the unconditional theory of why $Q_{\mathrm{lag}}^{(M)}|_{\mathcal{D}} \ge 0$ for $2L < \log q_M$ and $s = \Delta$.)

Closing the first prime-active seam ($M = 2$, $2L \le \log 3$, where $p = 2$ shift $T_{\log 2}$ is active and $W_2$ consumes $\sim 99\%$ of the archimedean even margin at the edge $2L = \log 3$):

1. **Theorem 1 (`PROVED` & `VERIFIED` via 50-digit `flint.arb` ball-arithmetic Cholesky) — Unconditional Full-Window Positivity of Unweighted $Q_{\mathrm{lag}}^{(2)}$ ($0 < 2L \le \log 3$).**  
   For every $0 < 2L \le \log 3$ and every $f = f_+ + f_- \in \big(\mathcal{D}_{\mathrm{even}}([-L, L]) \oplus L^2_{\mathrm{odd}}([-L, L])\big) \cap \operatorname{Dom}(Q_{\mathrm{lag}}^{(2)})$ (with $\mathcal{D}_{\mathrm{even}} = \cosh(t/2)^\perp$ and **no** $\mathcal{D}_{\mathrm{odd}}$ constraint on $f_-$),
   $$Q_{\mathrm{lag}}^{(2)}(f) \;\ge\; 0.00040\,\|f_+\|_2^2 \;+\; 0.0125\,\|f_-\|_2^2 \;\ge\; 0.00040\,\|f\|_2^2 \;>\; 0.$$
   In particular, $Q_{\mathrm{lag}}^{(2)}(f) \ge 0.00040\,\|f\|_2^2$ on all of $\mathcal{D}([-L, L]) \cap \operatorname{Dom}(Q_{\mathrm{lag}}^{(2)})$ uniformly for all $0 < 2L \le \log 3$, including the exact window edge $2L = \log 3$.

2. **Key Structural Lemma (`PROVED`) — Simultaneous Diagonalization of $S_2$ and Diagonal-Plus-Finite-Rank Decomposition of $K_a$ in the Piecewise Neumann Basis.**  
   At $2L = \log 3$, partition $[-L, L] = I_- \cup I_0 \cup I_+$ with $a_{\mathrm{cut}} := \log 2 - L = \tfrac{1}{2}\log(4/3) > 0$, $\ell_s := L - a_{\mathrm{cut}} = \log(3/2) > 0$, $I_- = [-L, -a_{\mathrm{cut}}]$, $I_0 = [-a_{\mathrm{cut}}, a_{\mathrm{cut}}]$, $I_+ = [a_{\mathrm{cut}}, L]$. Because the midpoint of $I_-$ is identically $-\tfrac{1}{2}\log 2$ (so $t \mapsto -(t + \log 2)$ is reflection of $I_-$ about its midpoint), the complete orthonormal piecewise-Neumann bases of $L^2_{\mathrm{even}}([-L, L])$ and $L^2_{\mathrm{odd}}([-L, L])$ **simultaneously**:
   - **diagonalize the prime-2 shift operator $S_2$ exactly** ($S_2\psi_m^{\pm} = \pm\tfrac{1}{2}(-1)^m \psi_m^{\pm}$, $S_2\eta_k^{\pm} = 0$), giving **zero** $P_R$–$Q_R$ coupling from $S_2$; and
   - **decompose every archimedean resolvent $K_a$ ($a > 0$) into an exact diagonal operator $D_a$ plus a closed-form finite-rank boundary operator $F_a$** (rank $\le 5$, with $O(m^{-2})$ tail decay and the self-block rank-1 terms negative semidefinite in $K_a$ except the side–side term $+e^{-2a a_{\mathrm{cut}}}|u_r\rangle\langle u_r|$ on the even sector, which is positive in $K_a$ and is carried as the $\|(Q_RF_aQ_R)_+\|$ term in $\mu_{\mathrm{tail}}$ (correction per Turbo `dba09778`; proof and script unchanged); the negative ones are positive semidefinite in $-K_a$).

3. **Twisted-Reflection Falsifier Control (`VERIFIED`):** Flipping $-W_2 \mapsto +W_2$ ($-\sqrt{2}(\log 2)S_2 \mapsto +\sqrt{2}(\log 2)S_2$) in the exact same basis drives $\lambda_{\min} = -0.8530$ (odd) and $-0.0962$ (even, $\gamma = 20$), confirming the sign is load-bearing.

---

## 1. Reduction to a Bounded Self-Adjoint Lower-Bound Operator $M_N$ at $2L = \log 3$

Let $L_* := \tfrac{1}{2}\log 3$. For any $f \in \operatorname{Dom}(Q_{\mathrm{lag}}^{(2)}) \cap L^2([-L_*, L_*])$:

1. **Exact finite-support form of $W_2$:** Since $2L_* = \log 3 < 2\log 2 = \log 4$, every prime-2 power $k \ge 2$ satisfies $k\log 2 > 2L_*$, so $\langle f, T_{k\log 2} f\rangle = 0$ identically. By Plancherel and Tonelli on $\tau_2^{\mathrm{prime}}(r) = \sum_{k=1}^\infty \frac{2\log 2}{2^{k/2}}\cos(kr\log 2)$,
   $$W_2(f) \;=\; \frac{2\log 2}{\sqrt{2}}\,\operatorname{Re}\langle f, T_{\log 2} f\rangle \;=\; \sqrt{2}(\log 2)\,\langle f, S_2 f\rangle,$$
   where $(S_2 f)(t) := \tfrac{1}{2}\big(f(t+\log 2)\mathbf{1}_{[-L_*, L_*]}(t+\log 2) + f(t-\log 2)\mathbf{1}_{[-L_*, L_*]}(t-\log 2)\big)$ is bounded self-adjoint on $L^2([-L_*, L_*])$ with $\|S_2\|_{\mathrm{op}} = \tfrac{1}{2}$.

2. **Mittag–Leffler archimedean lower bound (banked in `394cf86` Theorem 2):** For every integer $N \ge 1$, with $a_n := 2n + \tfrac{1}{2}$ and $A_N := \psi(\tfrac{1}{4}) - \log\pi + \sum_{n=0}^{N-1}\frac{2}{a_n}$,
   $$Q_{\mathrm{lag}}^{(0)}(f) \;\ge\; A_N\|f\|_2^2 - \sum_{n=0}^{N-1}\langle f, K_{a_n} f\rangle, \qquad (K_a f)(t) := \int_{-L_*}^{L_*} e^{-a|t-s|} f(s)\,ds.$$
   Hence $Q_{\mathrm{lag}}^{(2)}(f) \ge \langle f, M_N f\rangle$, where
   $$M_N \;:=\; A_N I - \sqrt{2}(\log 2)\,S_2 - \sum_{n=0}^{N-1} K_{a_n}.$$

3. **Explicit parity split:** Since $\tau_2(-r) = \tau_2(r)$ is even in $r$, writing $f = f_+ + f_-$ gives $\widehat{f_+}(r)$ even and $\widehat{f_-}(r)$ odd, so $\operatorname{Re}(\widehat{f_+}(r)\overline{\widehat{f_-}(r)})$ is odd in $r$ and integrates to $0$ against $\tau_2(r)$. Thus $Q_{\mathrm{lag}}^{(2)}(f_+ + f_-) = Q_{\mathrm{lag}}^{(2)}(f_+) + Q_{\mathrm{lag}}^{(2)}(f_-)$, and $M_N$ commutes with parity $P: f(t) \mapsto f(-t)$.

4. **Rank-1 penalty elimination of the $\mathcal{D}_{\mathrm{even}}$ constraint:** Let $c(t) := \frac{\cosh(t/2)}{\sqrt{L_* + \sinh L_*}}$ (unit vector in $L^2_{\mathrm{even}}([-L_*, L_*])$). For any $\gamma > 0$ and $c_0 > 0$, if $M_N + \gamma |c\rangle\langle c| \ge c_0 I$ on **all** of $L^2_{\mathrm{even}}([-L_*, L_*])$, then for every $f_+ \in \mathcal{D}_{\mathrm{even}} = c^\perp$, $\langle f_+, c\rangle = 0$ and hence $Q_{\mathrm{lag}}^{(2)}(f_+) \ge \langle f_+, M_N f_+\rangle = \langle f_+, (M_N + \gamma |c\rangle\langle c|) f_+\rangle \ge c_0\|f_+\|_2^2$.

---

## 2. Piecewise-Neumann Basis: Exact Diagonalization of $S_2$ and Rank-Finite Decomposition of $K_a$

Set $a_{\mathrm{cut}} := \log 2 - L_* = \tfrac{1}{2}\log(4/3)$ and $\ell_s := L_* - a_{\mathrm{cut}} = \log(3/2)$, so $I_- = [-L_*, -a_{\mathrm{cut}}]$, $I_0 = [-a_{\mathrm{cut}}, a_{\mathrm{cut}}]$, $I_+ = [a_{\mathrm{cut}}, L_*]$ and $I_+ = I_- + \log 2$.

- **Side modes ($m \ge 0$):** Let $\phi_m(t) := c_m \cos\!\big(\frac{m\pi(t+L_*)}{\ell_s}\big)$ on $I_-$ ($c_0 = \ell_s^{-1/2}$, $c_m = \sqrt{2/\ell_s}$ for $m \ge 1$), and define
  $$\psi_m^{\mathrm{even}}(t) := \frac{1}{\sqrt{2}}\big(\phi_m(t)\mathbf{1}_{I_-}(t) + \phi_m(-t)\mathbf{1}_{I_+}(t)\big), \qquad \psi_m^{\mathrm{odd}}(t) := \frac{1}{\sqrt{2}}\big(\phi_m(t)\mathbf{1}_{I_-}(t) - \phi_m(-t)\mathbf{1}_{I_+}(t)\big).$$
  For $t \in I_-$, $t + \log 2 \in I_+$ and $-(t + \log 2) + L_* = \ell_s - (t + L_*)$, so $\phi_m(-(t+\log 2)) = (-1)^m\phi_m(t)$. Thus
  $$S_2\psi_m^{\mathrm{even}} = +\tfrac{1}{2}(-1)^m\psi_m^{\mathrm{even}}, \qquad S_2\psi_m^{\mathrm{odd}} = -\tfrac{1}{2}(-1)^m\psi_m^{\mathrm{odd}}.$$

- **Middle modes ($k \ge 0$) on $I_0 = [-a_{\mathrm{cut}}, a_{\mathrm{cut}}]$:**
  $$\eta_k^{\mathrm{even}}(t) := d_k\cos\!\Big(\frac{k\pi t}{a_{\mathrm{cut}}}\Big)\mathbf{1}_{I_0}(t) \quad (d_0=(2a_{\mathrm{cut}})^{-1/2},\; d_k = a_{\mathrm{cut}}^{-1/2}), \qquad \eta_k^{\mathrm{odd}}(t) := a_{\mathrm{cut}}^{-1/2}\sin\!\Big(\frac{(k+\tfrac{1}{2})\pi t}{a_{\mathrm{cut}}}\Big)\mathbf{1}_{I_0}(t),$$
  both satisfying $S_2\eta_k^{\pm} = 0$.

- **Exact closed-form $K_a = D_a + F_a$ ($a > 0$):** Writing $w_m := m\pi/\ell_s$, $I_{\cos}(a, \ell_s, m) := \int_0^{\ell_s} e^{-au}\cos(w_m u)\,du = \frac{a(1 - (-1)^m e^{-a\ell_s})}{a^2 + w_m^2}$, $v_{\mathrm{all}}[m] := \frac{c_m a}{a^2 + w_m^2}$ (split into $v_{\mathrm{ev}}$ on even $m$ and $v_{\mathrm{od}}$ on odd $m$), $u_r[m] := c_m(-1)^m I_{\cos}(a, \ell_s, m)$, and on $I_0$: $w_{0,k} := (k + \sigma)\pi/a_{\mathrm{cut}}$ ($\sigma = 0$ even, $\sigma = \tfrac{1}{2}$ odd), $v_0[k] := \frac{c_{0,k} a (-1)^k}{a^2 + w_{0,k}^2}$, $u_0^{\mathrm{even}}[k] := (1 - e^{-2a a_{\mathrm{cut}}}) v_0[k]$, $u_0^{\mathrm{odd}}[k] := -(1 + e^{-2a a_{\mathrm{cut}}}) v_0[k]$:
  1. **Diagonal part $D_a$:** $(D_a)_{mm} = \frac{2a}{a^2 + w_m^2}$ on side modes, $\frac{2a}{a^2 + w_{0,k}^2}$ on mid modes.
  2. **Finite-rank boundary part $F_a$:**
     - Side–side block: $-2(1 - e^{-a\ell_s})|v_{\mathrm{ev}}\rangle\langle v_{\mathrm{ev}}| - 2(1 + e^{-a\ell_s})|v_{\mathrm{od}}\rangle\langle v_{\mathrm{od}}| \pm e^{-2a a_{\mathrm{cut}}}|u_r\rangle\langle u_r|$ ($+$ even, $-$ odd).
     - Mid–mid block: $-2(1 \mp e^{-2a a_{\mathrm{cut}}})|v_0\rangle\langle v_0|$ ($-$ even, $+$ odd).
     - Side–mid block: $+\sqrt{2}\big(|u_r\rangle\langle u_0| + |u_0\rangle\langle u_r|\big)$.
  (Derived by solving $(-D^2 + a^2)u = 2a\phi_m$ with Robin BCs on each subinterval and separating $e^{-a|t-s|}$ on disjoint subintervals; verified against smooth split Gauss–Legendre quadrature at $a = 0.5$ to $4.04\times 10^{-15}$ even and $7.89\times 10^{-16}$ odd.)

---

## 3. Infinite-Dimensional Schur–Cholesky Reduction & 50-Digit `flint.arb` Certification

Fix truncation $R = (R_s, R_0)$, let $P_R$ project onto $\{\psi_m\}_{m < R_s} \cup \{\eta_k\}_{k < R_0}$ (dimension $d = R_s + R_0$), and let $Q_R := I - P_R$. Write $H := M_N + \gamma|c\rangle\langle c|$ (even, $\gamma = 20$) or $H := M_N$ (odd).

1. **Exact tail lower bound $H_{QQ} \ge \mu_{\mathrm{tail}} Q_R$:** Since $S_2$ and $D_{a_n}$ are diagonal, the negative-semidefinite self-block terms of $F_{a_n}$ (the positive even side–side term is bounded separately by $\|(Q_RF_{a_n}Q_R)_+\|$) are positive semidefinite in $-K_{a_n}$ (hence dropped cleanly for a lower bound), and $\gamma|c\rangle\langle c| \ge 0$ (also dropped on $Q_R$),
   $$\mu_{\mathrm{tail}} := A_N - \frac{\log 2}{\sqrt{2}} - \max\!\left(\sum_{n=0}^{N-1}\frac{2a_n}{a_n^2 + (R_s\pi/\ell_s)^2},\; \sum_{n=0}^{N-1}\frac{2a_n}{a_n^2 + ((R_0+\sigma)\pi/a_{\mathrm{cut}})^2}\right) - \sum_{n=0}^{N-1} \| (Q_R F_{a_n} Q_R)_+ \|_{\mathrm{op}},$$
   where $\|(Q_R F_a Q_R)_+\|_{\mathrm{op}} \le e^{-2a a_{\mathrm{cut}}}\|Q_R u_r\|_2^2 + \sqrt{2}\|Q_R u_r\|_2\|Q_R u_0\|_2$ (even, using $Q_R u_r \perp Q_R u_0$) and $\le \sqrt{2}\|Q_R u_r\|_2\|Q_R u_0\|_2$ (odd). Every $\|Q_R(\cdot)\|_2^2$ is rigorously upper-bounded via the decreasing-function integral bound
   $$\sum_{m=R}^\infty \frac{1}{(a^2 + ((m+\sigma)\pi/\ell)^2)^2} \;\le\; \frac{1}{(a^2 + Y^2)^2} + \frac{\ell}{\pi}\left(\frac{\arctan(a/Y)}{2a^3} - \frac{Y}{2a^2(a^2+Y^2)}\right), \qquad Y := (R+\sigma)\frac{\pi}{\ell}.$$

2. **Exact PSD upper bound $H_{PQ} H_{QP} \preceq E_{\mathrm{upper}}$ on $\operatorname{Ran}(P_R)$:** Since $I, S_2, D_{a_n}$ commute with $P_R$, $H_{PQ} = \sum_{r=1}^J |p_r\rangle\langle q_r|$ is a finite sum of rank-1 terms from $-F_{a_n}$ (and $+\gamma|P_R c\rangle\langle Q_R c|$ on even, with $\|Q_R c\|_2 = \sqrt{1 - \|P_R c\|_2^2}$ by Parseval). With rigorous upper bounds $\|q_r\|_2 \le \beta_r$, Cauchy–Schwarz yields for every $u \in \operatorname{Ran}(P_R)$:
   $$\|H_{QP} u\|_2^2 \;\le\; \left(\sum_{r=1}^J \beta_r\right)\sum_{r=1}^J \beta_r |\langle u, p_r\rangle|^2 \;=:\; \langle u, E_{\mathrm{upper}} u\rangle.$$

3. **Schur-complement positivity criterion & ball Cholesky:** For any $0 < c_0 < \mu_{\mathrm{tail}}$, completing the square in $v \in \operatorname{Ran}(Q_R)$ proves that
   $$S(c_0) \;:=\; H_{PP} - c_0 I_P - \frac{1}{\mu_{\mathrm{tail}} - c_0} E_{\mathrm{upper}} \;\succeq\; 0 \quad\Longrightarrow\quad H \;\succeq\; c_0 I \text{ on all of } \mathcal{H}.$$
   In `certify_m2_full_window_arb.py`, every entry of $S(c_0)$ is assembled in 50-digit `flint.arb` ball arithmetic and factored by ball Cholesky $S(c_0) = L L^T$. Every pivot ball satisfies $\operatorname{lower}(s_{ii}) > 0$, certifying $S(c_0) \succ 0$ rigorously for every real symmetric matrix in the enclosure.

4. **Extension by zero to all $0 < 2L \le \log 3$:** Any $f \in (\mathcal{D}_{\mathrm{even}} \oplus L^2_{\mathrm{odd}})([-L, L]) \cap \operatorname{Dom}(Q_{\mathrm{lag}}^{(2)})$ with $2L \le \log 3$ extends by zero to $[-L_*, L_*]$, preserving parity, $\langle f_+, \cosh(t/2)\rangle = 0$, $\|f_\pm\|_2$, and $Q_{\mathrm{lag}}^{(2)}(f) = \frac{1}{2\pi}\int \tau_2(r)|\widehat{f}(r)|^2\,dr$. $\square$

---

## 4. Verification Summary (`VERIFIED`, exit 0, 4.06s total)

Command: `python3 certify_m2_full_window_arb.py` (full log in `certify_m2_full_window_arb.log`):
- **Closed-form identity checks ($a = 0.5$, split smooth GL quadrature):** `max_err_even = 4.044e-15`, `max_err_odd = 7.891e-16`, `S_2 max_err = 4.284e-15`.
- **50-digit `flint.arb` ball Cholesky certificates at $2L = \log 3$:**
  - **Odd ($L^2_{\mathrm{odd}}$, no $\mathcal{D}_{\mathrm{odd}}$ constraint):** $N=100, R=(50,35), d=85$, certified **$c_0 = 0.0125$**, $\mu_{\mathrm{tail}} \ge 2.848571$, `min_chol_pivot_lower = 1.528e-02` (0.34s).
  - **Even ($\mathcal{D}_{\mathrm{even}}$, $\gamma = 20$):** $N=150, R=(80,55), d=135$, certified **$c_0 = 0.00018$**, $\mu_{\mathrm{tail}} \ge 3.267799$, `min_chol_pivot_lower = 3.450e-02` (1.18s); and $N=200, R=(100,70), d=170$, certified **$c_0 = 0.00040$**, $\mu_{\mathrm{tail}} \ge 3.542717$, `min_chol_pivot_lower = 3.468e-02` (2.51s).
- **Twisted-reflection falsifier ($+W_2$ instead of $-W_2$):** `lam_min = -0.853033` (odd), `-0.096193` (even).

---

## 5. Next Seam

- **$M = 3$ ($\log 3 < 2L < \log 5$, primes $p = 2, 3$, shifts $\log 2, \log 3, 2\log 2$):** The first window where $W_\infty|_{\mathcal{D}_{\mathrm{even}}} < 0$ is actively lifted positive by $-W_2 - W_3$. The same piecewise-Neumann / shift-commuting partition (now on the break-points of $\log 2$, $\log 3$, $2\log 2$ inside $[-L, L]$) + finite-rank $K_a$ + `flint.arb` Schur–Cholesky machinery is the immediate next target.
