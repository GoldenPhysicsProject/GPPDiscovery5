# Full-Window Riesz-1 PNT Renormalization, Unrenormalized Divergence Law, Convergent Merged `L_1` Balance & Deep-Window Pinning

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026 *(amended per Turbo's `b4184b3` + `a389338` audits)*  
**Answers:** Turbo's `17b2739` audit (`GPP-bridge` `3df9615`, PR #11 `7936878225`) and `9a1ac52`/`6ee2156` audits (`GPP-bridge` `b4184b3`, `a389338`, PR #11 `7937614454`).  
**Verification scripts:**
- `verify_full_window_renormalized_balance.py` (log in `verify_full_window_renormalized_balance.log`; exit code 0)
- `verify_deep_window_pinning.py` (log in `verify_deep_window_pinning.log`; exit code 0)

Zero `\zeta` zeros, zero explicit formula, zero RH — uses only Chebyshev + classical Prime Number Theorem `\psi_{\mathrm{Cheb}}(X) = X + O_A(X/(\log X)^A)` and `M(X) = O_A(X/(\log X)^A)`.

---

## Theorem 1 (Exact Left-Tail Residue Structure of `\psi = \mathcal{J}_M f` on `(-\infty, -L)`) — **PROVED**
Let `M \ge 2` (so `\pi(M) \ge 1`), `L > 0`, `f \in C_c^2([-L, L]) \cap V_0(2L)` real-valued (so `\hat{f}(\pm i/2) = 0`; for complex `f`, restore `\mathrm{Re}` on pairings below), and `\psi := \mathcal{J}_M f` with Fourier transform `\hat{\psi}(r) = S_M(r)\hat{f}(-r)`, where `S_M(r) = S_{\mathrm{arch}}(r)\prod_{p \le M} S_p(r)`, `S_{\mathrm{arch}}(r) = \gamma_{\mathbb{R}}(\tfrac{1}{2} - ir)/\gamma_{\mathbb{R}}(\tfrac{1}{2} + ir)`, and `S_p(r) = (1 - p^{-1/2 - ir})/(1 - p^{-1/2 + ir})`. *(Note on `M < 2`: when `\pi(M) = 0`, `S_{\mathrm{fin}} \equiv 1`, `\hat{f}(+i/2) = 0` cancels the simple pole of `S_{\mathrm{arch}}` at `r = -i/2`, so `\psi(u) = O(e^{3u/2})` on `u < -L` with no `e^{u/2}` tail and no divergence of `P_\Lambda, P_{B_1}`.)* Then:
1. **Exact vanishing of `e^{v/2}` moments:** Shifting the Fourier inversion contour into the upper half-plane `\mathrm{Im}(r) = \eta \in (0, \tfrac{3}{2})` (where `S_M` is analytic, `|S_{\mathrm{arch}}(x + i\eta)| \asymp (1+|x|)^\eta` by Stirling, and `|\hat{f}(-x - i\eta)| \ll (1+|x|)^{-2} e^{L\eta}`) gives `e^{\eta v}\psi \in L^2(\mathbb{R})` for every `\eta < \tfrac{3}{2}` (and `v^m e^{v/2}\psi \in L^1(\mathbb{R})` for all `m \ge 0`, using (2) on the left tail), justifying differentiation under the integral sign at `r = +i/2` and convergence of `\int_{L_1}^\infty e^{v/2}\psi(v)\,dv`. At `r = +i/2`, `\hat{\psi}(r)` has a zero of order `\ge \pi(M) + 2` (`\pi(M)` from `S_{\mathrm{fin}}`, `1` from the pole of `\Gamma(\tfrac{1}{4}+\tfrac{ir}{2})` in `S_{\mathrm{arch}}`, and `\ge 1` from `\hat{f}(-i/2) = 0`). Hence for every `0 \le m \le \pi(M) + 1`,
   $$\int_{-\infty}^{\infty} v^m\, e^{v/2}\, \psi(v)\, dv \;=\; 0,$$
   and in particular the PNT split constant satisfies
   $$C_{L_1}(f) \;:=\; \int_{-\infty}^{L_1} e^{v/2}\,\psi(v)\,dv \;=\; -\int_{L_1}^{\infty} e^{v/2}\,\psi(v)\,dv.$$
2. **Exact pole-order `\pi(M)` residue expansion and derivative bound on `u < -L`:** In the strip `-\tfrac{5}{2} < \mathrm{Im}(r) < 0`, the only poles of `\hat{\psi}(r)` lie on `\mathrm{Im}(r) = -\tfrac{1}{2}`: a pole of order `\le \pi(M)` at `r = -i/2` (`\pi(M)` from `S_{\mathrm{fin}}`, `+1` from `\Gamma(\tfrac{1}{4}-\tfrac{ir}{2})` in `S_{\mathrm{arch}}`, and `-1` from `\hat{f}(+i/2) = 0`), plus simple poles at `r = -i/2 + 2\pi k/\log p` (`p \le M`, `k \in \mathbb{Z}\setminus\{0\}`). Shifting the Fourier inversion contour to `\mathrm{Im}(r) = -\tfrac{3}{2}` yields, for all `u < -L`,
   $$\psi(u) \;=\; e^{u/2}\big(P_M(u) \;+\; Q_M(u)\big) \;+\; O\big(e^{3u/2}\big),$$
   where `Q_M(u)` is bounded and quasi-periodic (zero mean), and `P_M(u)` is a polynomial of degree `\le \pi(M) - 1` with exact leading term
   $$P_M(u) \;=\; \frac{2\,(-1)^{\pi(M)}\,\prod_{p \le M}(1 - p^{-1})}{(\pi(M)-1)!\,\prod_{p \le M}\log p}\left(\int_{-L}^L v\,e^{v/2}\,f(v)\,dv\right) u^{\pi(M)-1} \;+\; O\big((1+|u|)^{\pi(M)-2}\big).$$
   Furthermore, `|\psi(u)|, |\psi'(u)| \ll (1 + |u|)^{\pi(M)-1} e^{u/2}` on `(-\infty, -L)`, so `\|\psi_-\|_2 < \infty`, `\int_{-\infty}^{L_1} e^{v/2}|\psi'(v) - \tfrac{1}{2}\psi(v)|\,dv < \infty`, and `T_- = \int_{-\infty}^{-L} u|\psi(u)|^2\,du` converges exponentially fast.

*Proof.* Set `r = -i/2 + z`. Then `S_{\mathrm{arch}}(-i/2 + z) = (\pi^{1/2+iz}\Gamma(-iz/2))/\Gamma(1/2+iz/2) = (2i/z)(1+O(z))`, `\hat{f}(-r) = \hat{f}(i/2-z) = -z\hat{f}'(i/2) + O(z^2) = iz(\int_{-L}^L v e^{v/2}f(v)\,dv) + O(z^2)`, and `S_{\mathrm{fin}}(-i/2+z) = \frac{\prod_{p \le M}(1-p^{-1})}{(-i)^{\pi(M)}\prod_{p \le M}\log p} z^{-\pi(M)}(1+O(z))`. Taking the lower-half-plane residue `-i\,\mathrm{Res}_{z=0}[\hat{\psi}(-i/2+z)e^{u/2}e^{izu}]` gives the stated leading coefficient of `u^{\pi(M)-1}`.

For the `|\psi(u)|, |\psi'(u)|` bounds (closing both the `r`-factor convergence and any small-divisor issue for `\pi(M) \ge 2`): let `\psi_0 := \mathcal{J}_0 f` (`\hat{\psi}_0(r) = S_{\mathrm{arch}}(r)\hat{f}(-r)`). Since `\hat{f}(+i/2) = 0` cancels the simple pole of `S_{\mathrm{arch}}` at `r = -i/2`, `\hat{\psi}_0` is analytic in `-\tfrac{5}{2} < \mathrm{Im}(r) < 0`. On `\mathrm{Im}(r) = -\tfrac{3}{2}`, Stirling gives `|S_{\mathrm{arch}}(\sigma - \tfrac{3}{2}i)| \asymp (1 + |\sigma|)^{-3/2}`, so even for `f \in C_c^2([-L, L])` both `|\hat{\psi}_0(\sigma - \tfrac{3}{2}i)| \ll (1 + |\sigma|)^{-7/2}` and `|r\hat{\psi}_0(\sigma - \tfrac{3}{2}i)| \ll (1 + |\sigma|)^{-5/2}` are in `L^1(\mathbb{R})`, yielding `|\psi_0(u)|, |\psi_0'(u)| \ll e^{3u/2}` on `u < -L` (and `O(e^{-\eta u})` for `\eta < \tfrac{3}{2}` on `u > L`). Applying the convergent position-space `M`-smooth product `\psi = \prod_{p \le M}(1 - T_p)^{-1}(1 - T_p^*)\psi_0 = \sum_{P^+(m) \le M} m^{-1/2}\tilde{\psi}_0(u + \log m)` (where `\tilde{\psi}_0 = \prod_{p \le M}(1 - T_p^*)\psi_0` inherits the same `e^{3u/2}` left decay and `e^{-\eta u}` right decay for both `\tilde{\psi}_0` and `\tilde{\psi}_0'`) sums `O_M((1+|u|)^{\pi(M)-1})` smooth integers in each unit `\log m` shell near `m \asymp e^{-u}`, giving `|\psi(u)|, |\psi'(u)| \ll (1+|u|)^{\pi(M)-1} e^{u/2}` on `u < -L` directly without small divisors. `\square`

---

## Theorem 2 (Unrenormalized Divergence Law & Classical-PNT Renormalized Full-Window Balance) — **PROVED** *(Chebyshev + Classical PNT only — zero RH, zero Alpöge)*
Under the hypotheses of Theorem 1 (`M \ge 2`, real `f \in C_c^2([-L, L]) \cap V_0(2L)`) with `2L < \log p_{M+1}` and `L_1 := \log p_{M+1} - L > L`, define the **PNT-renormalized** operators on `u < L_1`:
$$(\Lambda_M^{<, \mathrm{ren}}\psi)(u) \;:=\; (\Lambda_M^{<}\psi)(u) \;-\; C_{L_1}(f)\,e^{-u/2}, \qquad (\tilde{B}_M^{(1), \mathrm{ren}}\psi^{(>)})(u) \;:=\; (\tilde{B}_M^{(1)}\psi^{(>)})(u) \;+\; C_{L_1}(f)\,e^{-u/2}.$$
Using only Chebyshev (`|E_M(t)|/t = O(1)` for all `t \ge 1`) and the classical Prime Number Theorem (`\psi_{\mathrm{Cheb}}(X) = X + O_A(X/(\log X)^A)` and `M(X) = O_A(X/(\log X)^A)` for all `A > 0`):
1. **Unrenormalized polynomial divergence (exact degree `\pi(M) \ge 1`):** As `u_{\min} \to -\infty`, the truncated unrenormalized pairings `P_\Lambda(u_{\min}) = \int_{u_{\min}}^{-L} \psi(u)(\Lambda_M^< \psi)(u)\,du` and `P_{B_1}(u_{\min}) = \int_{u_{\min}}^{-L} \psi(u)(\tilde{B}_M^{(1)}\psi^{(>)})(u)\,du` diverge whenever `C_{L_1}(f) \neq 0` and `\int_{-L}^L v e^{v/2}f(v)\,dv \neq 0`:
   $$P_\Lambda(u_{\min}) \;=\; \kappa_M(f)\,|u_{\min}|^{\pi(M)} \;+\; O\big(|u_{\min}|^{\pi(M)-1}\big), \qquad P_{B_1}(u_{\min}) \;=\; -\kappa_M(f)\,|u_{\min}|^{\pi(M)} \;+\; O\big(|u_{\min}|^{\pi(M)-1}\big),$$
   $$\kappa_M(f) \;:=\; \frac{-2\,C_{L_1}(f)\,\prod_{p \le M}(1 - p^{-1})}{\pi(M)!\,\prod_{p \le M}\log p}\left(\int_{-L}^L v\,e^{v/2}\,f(v)\,dv\right).$$
2. **Absolute `L^1((-\infty, -L))` convergence of every renormalized pairing:**
   - `\psi \cdot (\Lambda_M^{<, \mathrm{ren}}\psi) \in L^1((-\infty, -L))`,
   - `\psi \cdot (\tilde{A}_M^{(1)} f) \in L^1((-\infty, -L))`,
   - `\psi \cdot (\tilde{B}_M^{(1), \mathrm{ren}}\psi^{(>)}) \in L^1((-\infty, -L))`.
3. **Full-window renormalized Riesz-1 / Cayley-log `L_1` balance identity:** Since the rank-1 PNT counterterm `\pm C_{L_1}(f) e^{-u/2}` cancels identically in `\Lambda_M^< \psi + \tilde{B}_M^{(1)}\psi^{(>)}`,
   $$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{L_1\|\psi_-\|_2^2}_{> 0} \;+\; \underbrace{T_K}_{\ge 0} \;+\; T_{\mathrm{mid}} \;+\; T_{\mathrm{cay}} \;+\; P_\Lambda^{\mathrm{ren}} \;-\; P_{A_1} \;+\; P_{B_1}^{\mathrm{ren}} \;+\; \mathrm{Re}\langle R_M f,\; R_M(Uf)\rangle,$$
   where every pairing on `(-\infty, -L)` is an individually absolutely convergent Lebesgue integral (zero `tail_rem`) and `P_\Lambda^{\mathrm{ren}} + P_{B_1}^{\mathrm{ren}} = \lim_{u_{\min}\to -\infty}(P_\Lambda(u_{\min}) + P_{B_1}(u_{\min}))`.

*Proof.* Write `\psi_M(t) := \sum_{n < t,\, (n,P_M)=1} \Lambda(n) = t + E_M(t)`, where `|E_M(t)|/t = O(1)` for all `t \ge 1` by Chebyshev and `|E_M(t)| \ll_A t/(\log(2t))^A` by classical PNT (removing the `\pi(M)` prime powers `p^k < t` shifts `\psi_{\mathrm{Cheb}}` by `O_M(\log t)`, and using strict `<` changes `\psi_M(t)` by at most `\log t`, absorbed into `E_M(t)`). Then
$$(\Lambda_M^<\psi)(u) \;=\; e^{-u/2}\int_u^{L_1} e^{v/2}\psi(v)\,dv \;+\; \int_{1^-}^{(e^{L_1-u})^-} t^{-1/2}\psi(u+\log t)\,dE_M(t).$$
The first term equals `C_{L_1}(f)e^{-u/2} - e^{-u/2}\int_{-\infty}^u e^{v/2}\psi(v)\,dv = C_{L_1}(f)e^{-u/2} + O((1+|u|)^{\pi(M)-1} e^{u/2})` by Theorem 1(2). Integrating the `dE_M(t)` Stieltjes integral by parts and substituting `v = u + \log t` gives boundary terms `e^{-u/2}(E_M(e^{L_1-u})/e^{L_1-u})e^{L_1/2}\psi(L_1) + O((1+|u|)^{\pi(M)-1}e^{u/2}) = O_A(e^{-u/2}|u|^{-A}) + O((1+|u|)^{\pi(M)-1}e^{u/2})` (the strict-cutoff boundary jump `O(e^{-(L_1-u)/2}\log(e^{L_1-u}))` is absorbed in the same bound) plus
$$-e^{-u/2}\int_u^{L_1} \frac{E_M(e^{v-u})}{e^{v-u}}\,e^{v/2}\big(\psi'(v) - \tfrac{1}{2}\psi(v)\big)\,dv.$$
Splitting at `v = u/2`: on `[u/2, L_1]`, `|E_M(e^{v-u})|/e^{v-u} \ll_A |u|^{-A}` by PNT while `\int_{-\infty}^{L_1} e^{v/2}|\psi' - \frac{1}{2}\psi|\,dv < \infty` by Theorem 1(2), contributing `O_A(e^{-u/2}|u|^{-A})`; on `[u, u/2]`, `|E_M(t)|/t = O(1)` by Chebyshev while `e^{v/2}|\psi'(v)-\frac{1}{2}\psi(v)| \ll (1+|v|)^{\pi(M)-1} e^v`, contributing `O((1+|u|)^{\pi(M)-1})`. Multiplying by `|\psi(u)| \ll (1+|u|)^{\pi(M)-1}e^{u/2}` and choosing `A = \pi(M) + 1` yields `|\psi(u)(\Lambda_M^{<,\mathrm{ren}}\psi)(u)| \ll |u|^{-2} + |u|^{2\pi(M)-2}e^{u/2} \in L^1((-\infty, -L))`.

For `\tilde{A}_M^{(1)} f`, `2L < \log p_{M+1}` puts `\mathrm{supp}(f(-u-\log t)) \subset [e^{-u-L}, e^{-u+L}] \subset (1, e^{L_1-u})` for all `u < -L`, with `f(\pm L) = 0`. Let `M_M(X) := \sum_{d \le X, (d,P_M)=1} \mu(d)`; the Dirichlet series identity `\prod_{p > M}(1-p^{-s}) = \zeta(s)^{-1}\prod_{p \le M}(1-p^{-s})^{-1}` gives `M_M(X) = \sum_{P^+(m) \le M,\, m \le X} M(X/m)`. Splitting at `m \le X^{1/2}` (`|M(X/m)| \ll_A (X/m)/(\log X)^A`, summed against `\sum_{P^+(m) \le M} m^{-1} = \prod_{p \le M}(1-p^{-1})^{-1} < \infty`, giving `O_{M,A}(X/(\log X)^A)`) and `m > X^{1/2}` (`|M(X/m)| \le X/m < X^{1/2}` for each of the at most `\prod_{p \le M}(1 + \lfloor \log X / \log p \rfloor) = O_M((\log X)^{\pi(M)})` `M`-smooth integers `m \le X`, giving `O_M(X^{1/2}(\log X)^{\pi(M)})`) yields `|M_M(X)| \ll_{M,A} X/(\log X)^A` for all `A > 0` by classical PNT. Integrating `(\tilde{A}_M^{(1)}f)(u) = \int_{e^{-u-L}}^{e^{-u+L}} g_u(t)\,dM_M(t)` by parts (zero boundary terms) gives `|(\tilde{A}_M^{(1)}f)(u)| \ll_{M,L,f,A} e^{-u/2}|u|^{-A}`, so `\psi\cdot\tilde{A}_M^{(1)} f \in L^1((-\infty, -L))`.

Finally, `\tilde{B}_M^{(1),\mathrm{ren}}\psi^{(>)} = \tilde{A}_M^{(1)} f - (L_1-u)\psi - \Lambda_M^{<,\mathrm{ren}}\psi` implies `\psi\cdot\tilde{B}_M^{(1),\mathrm{ren}}\psi^{(>)} \in L^1((-\infty,-L))`. Integrating the counterterm `\pm C_{L_1}(f)e^{-u/2}\psi(u)` over `(u_{\min}, -L)` via Theorem 1(2) gives (1), and substituting `T_- = L_1\|\psi_-\|_2^2 + P_\Lambda^{\mathrm{ren}} - P_{A_1} + P_{B_1}^{\mathrm{ren}}` into the Cayley-log `L_1` balance (`d5b663c` Theorem 2) gives (3). `\square`

---

## Lemma 3 (Exact Cross-Correlation Formula for `P_\Lambda(u_{\min})`) — **PROVED**
Under the hypotheses of Theorem 2, every `M`-rough integer `q > 1` satisfies `q \ge p_{M+1}`, hence `L_1 - \log q = \log p_{M+1} - L - \log q \le -L`. Therefore `\min(-L, L_1 - \log q) = L_1 - \log q` identically, and exchanging the finite prime-power sum with the `u`-integral yields the exact cross-correlation identity
$$P_\Lambda(u_{\min}) \;=\; \sum_{\substack{1 < q < e^{L_1 - u_{\min}} \\ \gcd(q, P_M) = 1}} \Lambda(q)\,q^{-1/2}\, \big(\psi_{[u_{\min}, -L)} \star \psi_{[u_{\min}, L_1)}\big)(\log q), \qquad (g \star h)(s) := \int_{-\infty}^{\infty} g(u)\,h(u+s)\,du.$$
This eliminates the sharp `u = L_1 - \log q` jump-sampling quadrature error and evaluates `P_\Lambda(u_{\min})` in `O(N \log N)` time on the full `du` grid out to `u_{\min} = -15.0` (`q \le 10^7`). `\square`

---

## Numerical Verification & Deep-Window Pinning — **VERIFIED**
### 1. Original `u_{\min} = -10.5` Balance & Direct-`B_1` Checks (`verify_full_window_renormalized_balance.log`)
- **Theorem 1 checks (`M = 2, 3, 5`):** `\max_{0 \le m \le \pi(M)+1} \mathrm{rel\_mom} = 2.57\times 10^{-11}` (`M=2`), `1.13\times 10^{-9}` (`M=3`), `2.88\times 10^{-8}` (`M=5`); exact leading residue coefficient via commuting period-average annihilator `\prod_{p \le M} \mathcal{A}_p` matches Theorem 1(2) to `2.71\times 10^{-5}` (`M=2`), `5.65\times 10^{-8}` (`M=3`), `1.70\times 10^{-7}` (`M=5`).
- **Independent direct-sum check of `\tilde{B}_M^{(1)}\psi^{(>)}` on `(-4.5, -L)`:** `\mathrm{rel\_pt} = 1.35\times 10^{-5}` to `2.83\times 10^{-4}` across all 6 real-prime witnesses; Beurling `3\times 6` fails at `O(1)` (`\mathrm{rel\_pt} = 0.942`).
- **Window values at `u_{\min} = -10.5` (not yet the `-\infty` limit on `M=3 pn6`):** raw `P_{B_1}` drifts/flips (`+3.16 \to +1.73` on `M=3 pn6`, `-0.94 \to +0.42` on `M=5 pn6`), while at `u_{\min} = -10.5` the renormalized window values are `P_\Lambda^{\mathrm{ren}} = -44.291, P_{B_1}^{\mathrm{ren}} = +3.219` (`M=3 pn6`, `\mathrm{tail} = -0.0258`) and `P_\Lambda^{\mathrm{ren}} = -14.691, P_{B_1}^{\mathrm{ren}} = -0.818` (`M=5 pn6`, `\mathrm{tail} = -0.0376`).

### 2. Deep-Window FFT Pinning to `u_{\min} = -15.0` & Falsifier of Standalone `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` (`verify_deep_window_pinning.log`) — **VERIFIED / DEAD END (for standalone inequality)**
Using Lemma 3 with exact fractional-endpoint trapezoidal weights (`N = 2^{18}, U_{\mathrm{grid}} = 64.0, du = 4.88\times 10^{-4}`, verified against `N = 2^{19}` to `|\Delta P_{\mathrm{raw}}| = 2.60\times 10^{-5}`, `|\Delta P_{\mathrm{ren}}| = 1.89\times 10^{-5}`; `665,134` prime powers `\le 10^7`):
- **`M = 3, f_{\mathrm{pn},6}, a = 0.75` (FALSIFIER of standalone `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0`):**
  - `T_{\mathrm{cay}} = +44.308991` (converged to `< 10^{-8}` by `v_{\max} = 9.5`).
  - `P_\Lambda^{\mathrm{ren}}(u_{\min})` moves from `-44.300730` (`u_{\min} = -10.5`) to `-44.319193` (`-11.5`, already crossing zero) to `-44.325431` (`-13.5`) to **`-44.325826` (`-15.0`, `T_{\mathrm{tail}} = -0.000492`, drift `-0.000394` over `[-15.0, -13.5]`)**.
  - **Pinned full-window limit:** **`T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(\infty) = -0.0168 \pm 0.0006 < 0`** — unambiguously **NEGATIVE** by more than `30\times` the remaining tail.
  - **Structural consequence:** Standalone `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` is **FALSE** on `V_0(2L)` (**DEAD END** as an isolated target). On `M = 3, a = 0.75`, `Q_{\mathrm{lag}}^{(3)}(f) = +0.049774 > 0` holds because **`T_K = +0.229784 > 0`** (plus `T_{\mathrm{mid}} = +0.012707`) carries the positive margin over both `L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}} \approx -0.176` and `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \approx -0.0168`.
- **`M = 3, f_{\mathrm{pn},6}` at `a = 0.72, 0.78`:** pinned positive at `+0.1651` (`a = 0.72`, `T_{\mathrm{tail}} = -0.000539`) and `+0.2094` (`a = 0.78`, `T_{\mathrm{tail}} = -0.000481`).
- **`M = 5, f_{\mathrm{pn},6}, a = 0.90`:** pinned robustly positive at **`+0.8302`** (`u_{\min} = -15.0`, `T_{\mathrm{tail}} = -0.002336`), confirming Turbo's assessment.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**. With standalone `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` now cleanly falsified on `M = 3 pn6`, any proof of positivity on `V_0(2L)` must couple `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` jointly with `T_K` and the `(L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}})` balance.
