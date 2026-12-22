# Full-Window Riesz-1 PNT Renormalization, Unrenormalized Divergence Law, and Convergent Merged `L_1` Balance

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026  
**Answers:** Turbo's `17b2739` audit (`GPP-bridge` `3df9615`, PR #11 `7936878225`) — pinning the full-window (`u_{\min} \to -\infty`) pairings of the merged Riesz-1 / Cayley-log `L_1` balance jointly and resolving the truncated-window `tail_rem` omission.  
**Verification script:** `verify_full_window_renormalized_balance.py` (log in `verify_full_window_renormalized_balance.log`; exit code 0; zero `\zeta` zeros, zero explicit formula, zero RH — uses only classical Prime Number Theorem `\psi_{\mathrm{Cheb}}(X) = X + O_A(X/(\log X)^A)` and `M(X) = O_A(X/(\log X)^A)`).

---

## Theorem 1 (Exact Left-Tail Residue Structure of `\psi = \mathcal{J}_M f` on `(-\infty, -L)`) — **PROVED**
Let `M \ge 0`, `L > 0`, `f \in C_c^2([-L, L]) \cap V_0(2L)` (so `\hat{f}(\pm i/2) = 0`), and `\psi := \mathcal{J}_M f` with Fourier transform `\hat{\psi}(r) = S_M(r)\hat{f}(-r)`, where `S_M(r) = S_{\mathrm{arch}}(r)\prod_{p \le M} S_p(r)`, `S_{\mathrm{arch}}(r) = \gamma_{\mathbb{R}}(\tfrac{1}{2} - ir)/\gamma_{\mathbb{R}}(\tfrac{1}{2} + ir)`, and `S_p(r) = (1 - p^{-1/2 - ir})/(1 - p^{-1/2 + ir})`. Then:
1. **Exact vanishing of `e^{v/2}` moments:** At `r = +i/2`, `\hat{\psi}(r)` has a zero of order `\ge \pi(M) + 2` (`\pi(M)` from `S_{\mathrm{fin}}`, `1` from the pole of `\Gamma(\tfrac{1}{4}+\tfrac{ir}{2})` in `S_{\mathrm{arch}}`, and `\ge 1` from `\hat{f}(-i/2) = 0`). Hence for every `0 \le m \le \pi(M) + 1`,
   $$\int_{-\infty}^{\infty} v^m\, e^{v/2}\, \psi(v)\, dv \;=\; 0,$$
   and in particular the PNT split constant satisfies
   $$C_{L_1}(f) \;:=\; \int_{-\infty}^{L_1} e^{v/2}\,\psi(v)\,dv \;=\; -\int_{L_1}^{\infty} e^{v/2}\,\psi(v)\,dv.$$
2. **Exact pole-order `\pi(M)` residue expansion on `u < -L`:** In the strip `-\tfrac{5}{2} < \mathrm{Im}(r) < 0`, the only poles of `\hat{\psi}(r)` lie on `\mathrm{Im}(r) = -\tfrac{1}{2}`: a pole of order `\le \pi(M)` at `r = -i/2` (`\pi(M)` from `S_{\mathrm{fin}}`, `+1` from `\Gamma(\tfrac{1}{4}-\tfrac{ir}{2})` in `S_{\mathrm{arch}}`, and `-1` from `\hat{f}(+i/2) = 0`), plus simple poles at `r = -i/2 + 2\pi k/\log p` (`p \le M`, `k \in \mathbb{Z}\setminus\{0\}`). Shifting the Fourier inversion contour to `\mathrm{Im}(r) = -\tfrac{3}{2}` yields, for all `u < -L`,
   $$\psi(u) \;=\; e^{u/2}\big(P_M(u) \;+\; Q_M(u)\big) \;+\; O\big(e^{3u/2}\big),$$
   where `Q_M(u) = \sum_{p \le M}\sum_{k \neq 0} a_{p,k}\, e^{2\pi i k u / \log p}` is bounded and quasi-periodic (zero mean), and `P_M(u)` is a polynomial of degree `\le \pi(M) - 1` with exact leading term
   $$P_M(u) \;=\; \frac{2\,(-1)^{\pi(M)}\,\prod_{p \le M}(1 - p^{-1})}{(\pi(M)-1)!\,\prod_{p \le M}\log p}\left(\int_{-L}^L v\,e^{v/2}\,f(v)\,dv\right) u^{\pi(M)-1} \;+\; O\big((1+|u|)^{\pi(M)-2}\big).$$
   Consequently `|\psi(u)|, |\psi'(u)| \ll (1 + |u|)^{\pi(M)-1} e^{u/2}` on `(-\infty, -L)`, so `\|\psi_-\|_2 < \infty` and `T_- = \int_{-\infty}^{-L} u|\psi(u)|^2\,du` converges exponentially fast.

*Proof.* Set `r = -i/2 + z`. Then `S_{\mathrm{arch}}(-i/2 + z) = (\pi^{1/2+iz}\Gamma(-iz/2))/\Gamma(1/2+iz/2) = (2i/z)(1+O(z))`, `\hat{f}(-r) = \hat{f}(i/2-z) = -z\hat{f}'(i/2) + O(z^2) = iz(\int_{-L}^L v e^{v/2}f(v)\,dv) + O(z^2)`, and `S_{\mathrm{fin}}(-i/2+z) = \frac{\prod_{p \le M}(1-p^{-1})}{(-i)^{\pi(M)}\prod_{p \le M}\log p} z^{-\pi(M)}(1+O(z))`. Taking the lower-half-plane residue `-i\,\mathrm{Res}_{z=0}[\hat{\psi}(-i/2+z)e^{u/2}e^{izu}]` gives the stated leading coefficient of `u^{\pi(M)-1}`. Since `f \in C_c^2([-L,L])`, `|\hat{f}(-r)| \ll (1+|\mathrm{Re}\,r|)^{-2} e^{L|\mathrm{Im}\,r|}` guarantees absolute convergence of the `\mathrm{Im}(r) = -3/2` contour integral and the quasi-periodic residue sum for `u < -L`. `\square`

---

## Theorem 2 (Unrenormalized Divergence Law & Classical-PNT Renormalized Full-Window Balance) — **PROVED** *(Classical PNT only — zero RH, zero Alpöge)*
Under the hypotheses of Theorem 1 with `2L < \log p_{M+1}` and `L_1 := \log p_{M+1} - L > L`, define the **PNT-renormalized** operators on `u < L_1`:
$$(\Lambda_M^{<, \mathrm{ren}}\psi)(u) \;:=\; (\Lambda_M^{<}\psi)(u) \;-\; C_{L_1}(f)\,e^{-u/2}, \qquad (\tilde{B}_M^{(1), \mathrm{ren}}\psi^{(>)})(u) \;:=\; (\tilde{B}_M^{(1)}\psi^{(>)})(u) \;+\; C_{L_1}(f)\,e^{-u/2}.$$
Using only the classical Prime Number Theorem (`\psi_{\mathrm{Cheb}}(X) = X + O_A(X/(\log X)^A)` and `M(X) = O_A(X/(\log X)^A)` for all `A > 0`):
1. **Unrenormalized polynomial divergence (exact degree `\pi(M)`):** As `u_{\min} \to -\infty`, the truncated unrenormalized pairings `P_\Lambda(u_{\min}) = \int_{u_{\min}}^{-L} \psi(u)(\Lambda_M^< \psi)(u)\,du` and `P_{B_1}(u_{\min}) = \int_{u_{\min}}^{-L} \psi(u)(\tilde{B}_M^{(1)}\psi^{(>)})(u)\,du` diverge whenever `C_{L_1}(f) \neq 0` and `\int_{-L}^L v e^{v/2}f(v)\,dv \neq 0`:
   $$P_\Lambda(u_{\min}) \;=\; \kappa_M(f)\,|u_{\min}|^{\pi(M)} \;+\; O\big(|u_{\min}|^{\pi(M)-1}\big), \qquad P_{B_1}(u_{\min}) \;=\; -\kappa_M(f)\,|u_{\min}|^{\pi(M)} \;+\; O\big(|u_{\min}|^{\pi(M)-1}\big),$$
   $$\kappa_M(f) \;:=\; \frac{-2\,C_{L_1}(f)\,\prod_{p \le M}(1 - p^{-1})}{\pi(M)!\,\prod_{p \le M}\log p}\left(\int_{-L}^L v\,e^{v/2}\,f(v)\,dv\right).$$
2. **Absolute `L^1((-\infty, -L))` convergence of every renormalized pairing:**
   - `\psi \cdot (\Lambda_M^{<, \mathrm{ren}}\psi) \in L^1((-\infty, -L))`,
   - `\psi \cdot (\tilde{A}_M^{(1)} f) \in L^1((-\infty, -L))`,
   - `\psi \cdot (\tilde{B}_M^{(1), \mathrm{ren}}\psi^{(>)}) \in L^1((-\infty, -L))`.
3. **Full-window renormalized Riesz-1 / Cayley-log `L_1` balance identity:** Since the rank-1 PNT counterterm `\pm C_{L_1}(f) e^{-u/2}` cancels identically in `\Lambda_M^< \psi + \tilde{B}_M^{(1)}\psi^{(>)}`,
   $$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{L_1\|\psi_-\|_2^2}_{> 0} \;+\; \underbrace{T_K}_{\ge 0} \;+\; T_{\mathrm{mid}} \;+\; T_{\mathrm{cay}} \;+\; P_\Lambda^{\mathrm{ren}} \;-\; P_{A_1} \;+\; P_{B_1}^{\mathrm{ren}} \;+\; \mathrm{Re}\langle R_M f,\; R_M(Uf)\rangle,$$
   where every pairing on `(-\infty, -L)` is an individually absolutely convergent Lebesgue integral (zero `tail_rem`) and `P_\Lambda^{\mathrm{ren}} + P_{B_1}^{\mathrm{ren}} = \lim_{u_{\min}\to -\infty}(P_\Lambda(u_{\min}) + P_{B_1}(u_{\min}))`.

*Proof.* Write `\psi_M(t) := \sum_{n \le t, (n,P_M)=1} \Lambda(n) = t + E_M(t)`, where `|E_M(t)| \ll_A t/(\log(2t))^A` by classical PNT (removing the `\pi(M)` prime powers `p^k \le t` shifts `\psi_{\mathrm{Cheb}}(t)` by `O_M(\log t)`). Then
$$(\Lambda_M^<\psi)(u) \;=\; e^{-u/2}\int_u^{L_1} e^{v/2}\psi(v)\,dv \;+\; \int_{1^-}^{e^{L_1-u}} t^{-1/2}\psi(u+\log t)\,dE_M(t).$$
The first term equals `C_{L_1}(f)e^{-u/2} - e^{-u/2}\int_{-\infty}^u e^{v/2}\psi(v)\,dv = C_{L_1}(f)e^{-u/2} + O((1+|u|)^{\pi(M)-1} e^{u/2})` by Theorem 1(2). Integrating the `dE_M(t)` integral by parts and substituting `v = u + \log t` gives boundary terms `O_A(e^{-u/2}|u|^{-A}) + O((1+|u|)^{\pi(M)-1}e^{u/2})` plus
$$-e^{-u/2}\int_u^{L_1} \frac{E_M(e^{v-u})}{e^{v-u}}\,e^{v/2}\big(\psi'(v) - \tfrac{1}{2}\psi(v)\big)\,dv.$$
Splitting at `v = u/2`: on `[u/2, L_1]`, `|E_M(e^{v-u})|/e^{v-u} \ll_A |u|^{-A}` while `\int_{-\infty}^{L_1} e^{v/2}|\psi' - \frac{1}{2}\psi|\,dv < \infty`, contributing `O_A(e^{-u/2}|u|^{-A})`; on `[u, u/2]`, `|E_M(t)|/t = O(1)` while `e^{v/2}|\psi'(v)-\frac{1}{2}\psi(v)| \ll (1+|v|)^{\pi(M)-1} e^v`, contributing `O((1+|u|)^{\pi(M)-1})`. Multiplying by `|\psi(u)| \ll (1+|u|)^{\pi(M)-1}e^{u/2}` and choosing `A = \pi(M) + 1` yields `|\psi(u)(\Lambda_M^{<,\mathrm{ren}}\psi)(u)| \ll |u|^{-2} + |u|^{2\pi(M)-2}e^{u/2} \in L^1((-\infty, -L))`.

For `\tilde{A}_M^{(1)} f`, `2L < \log p_{M+1}` puts `\mathrm{supp}(f(-u-\log t)) \subset [e^{-u-L}, e^{-u+L}] \subset (1, e^{L_1-u})` for all `u < -L`, with `f(\pm L) = 0`. Let `M_M(X) := \sum_{d \le X, (d,P_M)=1} \mu(d)`; the Dirichlet series identity `\prod_{p > M}(1-p^{-s}) = \zeta(s)^{-1}\prod_{p \le M}(1-p^{-s})^{-1}` gives `M_M(X) = \sum_{P^+(m) \le M, m \le X} M(X/m)`. Splitting at `m \le X^{1/2}` (`\ll_{M,A} X/(\log X)^A`) and `m > X^{1/2}` (`\le X\sum_{m > X^{1/2}} m^{-1} \ll_M X^{3/4}`) yields `|M_M(X)| \ll_{M,A} X/(\log X)^A` by classical PNT. Integrating `(\tilde{A}_M^{(1)}f)(u) = \int_{e^{-u-L}}^{e^{-u+L}} g_u(t)\,dM_M(t)` by parts (zero boundary terms) gives `|(\tilde{A}_M^{(1)}f)(u)| \ll_{M,L,f,A} e^{-u/2}|u|^{-A}`, so `\psi\cdot\tilde{A}_M^{(1)} f \in L^1((-\infty, -L))`.

Finally, `\tilde{B}_M^{(1),\mathrm{ren}}\psi^{(>)} = \tilde{A}_M^{(1)} f - (L_1-u)\psi - \Lambda_M^{<,\mathrm{ren}}\psi` implies `\psi\cdot\tilde{B}_M^{(1),\mathrm{ren}}\psi^{(>)} \in L^1((-\infty,-L))`. Integrating the counterterm `\pm C_{L_1}(f)e^{-u/2}\psi(u)` over `(u_{\min}, -L)` via Theorem 1(2) gives (1), and substituting `T_- = L_1\|\psi_-\|_2^2 + P_\Lambda^{\mathrm{ren}} - P_{A_1} + P_{B_1}^{\mathrm{ren}}` into the Cayley-log `L_1` balance (`d5b663c` Theorem 2) gives (3). `\square`

---

## Numerical Verification & Full-Window Structural Finding (`verify_full_window_renormalized_balance.log`) — **VERIFIED**
- **Theorem 1 checks (`M = 2, 3, 5`):** `\max_{0 \le m \le \pi(M)+1} \mathrm{rel\_mom} = 2.57\times 10^{-11}` (`M=2`), `1.13\times 10^{-9}` (`M=3`), `2.88\times 10^{-8}` (`M=5`); exact leading residue coefficient via commuting period-average annihilator `\prod_{p \le M} \mathcal{A}_p` matches Theorem 1(2) to `2.71\times 10^{-5}` (`M=2`), `5.65\times 10^{-8}` (`M=3`), `1.70\times 10^{-7}` (`M=5`).
- **Independent direct-sum check of `\tilde{B}_M^{(1)}\psi^{(>)}` on `(-4.5, -L)` (no subtraction shortcut):** `\mathrm{rel\_pt} = 1.35\times 10^{-5}` to `2.83\times 10^{-4}` across all 6 real-prime witnesses; Beurling `3\times 6` fails at `O(1)` (`\mathrm{rel\_pt} = 0.942`).
- **Unrenormalized divergence vs renormalized convergence (`u_{\min} = -3.5 \to -10.5`):** On `M=3\text{ pn6}`, raw `P_{B_1}` drifts from `+3.16` to `+1.73` while `P_{B_1}^{\mathrm{ren}}` locks at `+3.219` and `P_\Lambda^{\mathrm{ren}}` locks at `-44.291`. On `M=5\text{ pn6}`, raw `P_{B_1}` flips sign (`-0.94 \to +0.42`) while `P_{B_1}^{\mathrm{ren}}` locks at `-0.818` and `P_\Lambda^{\mathrm{ren}}` locks at `-14.691`.
- **Full-window balance on `(-10.5, -L)` with ZERO `tail_rem` added to `Q_{\mathrm{pure}}`:**
  - `M=3\text{ pn6}`: `Q_{\mathrm{cay}} = +0.0498`, `Q_{\mathrm{pure}} = +0.0756` (`\mathrm{tail} = -0.0258`, down from `-7.96` at `u_{\min}=-3.5`); **`T_{\mathrm{cay}} = +44.309` and `P_\Lambda^{\mathrm{ren}} = -44.291` cancel to `+0.018` (`99.96\%`)**; `L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}} = -0.186`, `T_K = +0.230`.
  - `M=5\text{ pn6}`: `Q_{\mathrm{cay}} = +0.2083`, `Q_{\mathrm{pure}} = +0.2459` (`\mathrm{tail} = -0.0376`, down from `-3.91` at `u_{\min}=-3.5`); `T_{\mathrm{cay}} = +15.545`, `P_\Lambda^{\mathrm{ren}} = -14.691` (`T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = +0.854`), `L_1\|\psi_-\|_2^2 - P_{A_1} = -0.018`, `P_{B_1}^{\mathrm{ren}} = -0.818`, `T_K = +0.210`.
  - Oscillatory witnesses: `M=2\text{ cos60}` has `T_{\mathrm{cay}}/|P_{B_1}^{\mathrm{ren}}| = 43.4\times`, `T_K/|P_{B_1}^{\mathrm{ren}}| = 16.8\times`; `M=3\text{ cos30}` has `T_{\mathrm{cay}}/|P_{B_1}^{\mathrm{ren}}| = 16.3\times`, `T_K/|P_{B_1}^{\mathrm{ren}}| = 2.21\times`.
  - Beurling `3\times 6` falsifier: `Q_{\mathrm{cay}} = -358.66`.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**. With the full-window target now pinned (`T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = +0.018` on `M=3\text{ pn6}`, `+0.854` on `M=5\text{ pn6}`), the direct attack on the joint `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` cancellation is well-posed.
