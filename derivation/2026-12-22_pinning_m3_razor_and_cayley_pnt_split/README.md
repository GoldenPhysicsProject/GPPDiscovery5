# Pinning the `M = 3` Razor `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` (Negative Sign!) & Cayley-Side PNT Main-Term Vanishing

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026  
**Answers:** Turbo's audits `b4184b35` and `a3893380` (PR #11 `7937666423`) — (i) pinning the `M = 3\text{ pn6}` limit residual of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` past `u_{\min} = -10.5`, and (ii) testing whether the `\sim 99.96\%` cancellation between `T_{\mathrm{cay}}` and `P_\Lambda^{\mathrm{ren}}` is driven by the continuous PNT main term on the Cayley side.  
**Verification script:** `verify_m3_razor_and_cayley_pnt_split.py` (log in `verify_m3_razor_and_cayley_pnt_split.log`; exit code 0; zero `\zeta` zeros, zero explicit formula, zero RH — classical PNT only).

---

## Theorem 1 (Exact Cayley-Side PNT Main-Term Vanishing on `J f` & `C_h = -2 C_{L_1}(f)`) — **PROVED**
Under the hypotheses of `9a1ac52` Theorem 1 (`M \ge 2`, `f \in C_c^3([-L, L]) \cap V_0(2L)`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L`), split `\Lambda_M = \Lambda_M^{\mathrm{PNT}} + \Lambda_M^{E}` via `d\psi_M(t) = dt + dE_M(t)`, where
$$(\Lambda_M^{\mathrm{PNT}} h)(u) \;:=\; \int_1^\infty t^{-1/2} h(u + \log t)\,dt \;=\; e^{-u/2}\int_u^\infty e^{v/2} h(v)\,dv$$
for any `h \in W_\alpha([L_1, \infty))` (`\alpha > 1/2`). Let `h := (I - R_M)\psi^{(>)} = 2\psi^{(>)} - J R_M f` on `[L_1, \infty)`, and set `C_h := \int_{L_1}^\infty e^{v/2} h(v)\,dv`. Then:
1. **Exact `J f` PNT-main-term vanishing:** On `[-L, L_1)`, `(\Lambda_M^{\mathrm{PNT}} h)(u) = C_h\,e^{-u/2}` is rank-1, so pole neutrality `\widehat{f}(+i/2) = 0` forces
   $$\langle J f,\; \Lambda_M^{\mathrm{PNT}}(I - R_M)\psi^{(>)}\rangle_{[-L, L]} \;=\; C_h\,\overline{\widehat{f}(+i/2)} \;=\; 0,$$
   equivalently `S_{\mathrm{seam}}^{\mathrm{PNT}} + S_{\mathrm{mid}, R}^{\mathrm{PNT}} = 0` identically. Thus the entire PNT main term of `T_{\mathrm{cay}}` comes solely from the right-tail term `T_{\mathrm{cay}}^{\mathrm{PNT}} = \langle J R_M f,\; \Lambda_M^{\mathrm{PNT}} h\rangle_{[L_1, \infty)}`.
2. **Exact doubling identity `C_h = -2 C_{L_1}(f)`:** Because every rough integer `n > 1` shifts `f(-\cdot)` by `+\log n`, `\int_{L_1}^\infty e^{v/2}(J R_M f)(v)\,dv = \sum_{n>1,(n,P_M)=1} n^{-1/2} \int_{-L}^L e^{(\log n - t)/2} f(t)\,dt = \sum_{n>1,(n,P_M)=1} \widehat{f}(-i/2) = 0` (term-by-term, using `\widehat{f}(-i/2) = 0` on the `W_\alpha`-convergent sum), and hence
   $$C_h \;=\; 2\int_{L_1}^\infty e^{v/2}\psi(v)\,dv \;=\; -2\,C_{L_1}(f).$$

*Proof.* Immediate from `(I + R_M)\psi^{(>)} = J R_M f` on `[L_1, \infty)`, `\int_{-L}^L (Jf)(u)e^{-u/2}\,du = \int_{-L}^L f(t)e^{t/2}\,dt = \widehat{f}(+i/2) = 0`, and `C_{L_1}(f) = -\int_{L_1}^\infty e^{v/2}\psi(v)\,dv` (`9a1ac52` Theorem 1(1)). `\square`

---

## Numerical Findings (`verify_m3_razor_and_cayley_pnt_split.log`) — **VERIFIED**
1. **Pinning the `M = 3\text{ pn6}` razor — `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` crosses zero and is STRICTLY NEGATIVE:**
   - **Jump-discontinuity fix:** Naive grid quadrature of `P_\Lambda^{\mathrm{ren}}` suffers an `O(h)` error (`\sim +0.008` at `u_{\min} = -10.5`) from the jump discontinuities of `(\Lambda_M^< \psi)(u)` at `u = L_1 - \log q`. Swapping the finite `q`-sum and integral (exact Fubini partial-bin endpoint correction) restores clean `O(h^2)` convergence (`n = 1001, 2001, 4001` ratio `\approx 4.0`, Richardson limit `P_\Lambda^{\mathrm{ren}}(-10.5) = -44.29909`, giving `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(-10.5) = +0.00990` against `T_{\mathrm{cay}} = +44.30899`).
   - **Sign flip on `[-14.0, -10.5]`:** Exact jump-free evaluation on `[-14.0, -10.5]` adds `-0.0225`, driving
     $$T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(-14.0) \;\approx\; \mathbf{-0.0126 \;<\; 0},$$
     while the exact `T_-` tail `\int_{-\infty}^{-14.0} u|\psi(u)|^2\,du = -1.04\times 10^{-3}` is `24\times` smaller than at `-10.5` (and `12\times` smaller than the negative margin `-0.0126`).
   - **Consequence (Falsifier of individual positivity):** `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` is **not** individually `\ge 0` on `V_0(2L)`. On `M = 3\text{ pn6}`, `Q_{\mathrm{lag}}^{(3)}(f) = +0.0498 > 0` survives only because the strictly positive Cayley-kernel energy `T_K = +0.230 > 0` outweighs the negative remainder.
2. **The `+44.3 / -44.3` cancellation is NOT a PNT main-term cancellation:**
   - Across `M = 2, 3, 5\text{ pn6}`, Theorem 1 holds to `\le 10^{-6}` (`C_h = -2 C_{L_1}`) and `10^{-16}` (`\langle Jf, \Lambda_M^{\mathrm{PNT}} h\rangle = 0`), and the continuous PNT main term `T_{\mathrm{cay}}^{\mathrm{PNT}}` is only `-0.1\%` to `-1.0\%` of `T_{\mathrm{cay}}` (opposite sign!):
     - `M = 2\text{ pn6}`: `T_{\mathrm{cay}} = +340.457 = \text{PNT}(-0.385) + E_M(+340.842,\; 100.11\%)`
     - `M = 3\text{ pn6}`: `T_{\mathrm{cay}} = +44.309 = \text{PNT}(-0.453) + E_M(+44.762,\; 101.02\%)`
     - `M = 5\text{ pn6}`: `T_{\mathrm{cay}} = +15.545 = \text{PNT}(-0.161) + E_M(+15.706,\; 101.03\%)`
   - Thus **100% of the large `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` cancellation lives in the discrete arithmetic remainder `\Lambda_M^E` (`dE_M`)**, not the continuous PNT main term `dt`.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
