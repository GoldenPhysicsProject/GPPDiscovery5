# Pinning the `M = 3` Razor `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` (Negative Sign!) & Cayley-Side PNT Main-Term Vanishing

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026 *(amended per Turbo's `5076a490` audit)*  
**Answers:** Turbo's audits `b4184b35`, `a3893380`, and `5076a490` — (i) pinning the `M = 3\text{ pn6}` limit residual of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` past `u_{\min} = -10.5`, and (ii) proving that the Cayley-side PNT main term vanishes identically on `J f` and contributes only `-0.1\%` to `-1.0\%` (opposite sign) to `T_{\mathrm{cay}}`.  
**Cross-reference on razor values:** With the `C_{L_1}` fractional-endpoint bias fixed below, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(-14.0) = -0.01619`, consistent with `-0.01683` at `u_{\min} = -15.0` in `../2026-12-22_full_window_riesz1_renormalized_balance/` (`667766c`) and `-0.01742` at `u_{\min} = -15.5` in `../2026-12-22_sewing_axioms_and_razor_limit_pinning/` (Turbo refined limit `-0.0177 \pm 0.0005`).  
**Verification script:** `verify_m3_razor_and_cayley_pnt_split.py` (log in `verify_m3_razor_and_cayley_pnt_split.log`; exit code 0; portable across NumPy 1.x/2.x; zero `\zeta` zeros, zero explicit formula, zero RH — classical PNT only).

---

## Theorem 1 (Exact Cayley-Side PNT Main-Term Vanishing on `J f` & `C_h = -2 C_{L_1}(f)`) — **PROVED**
Under the hypotheses of restored `9a1ac52` Theorem 1 (`M \ge 2`, `f \in C_c^2([-L, L]) \cap V_0(2L)`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L`, so `\psi \in W_\alpha` for some `\alpha > 1/2`), define `h := (I - R_M)\psi^{(>)} = 2\psi^{(>)} - J R_M f` on `[L_1, \infty)`, extended by zero to `h(v) := 0` for `v < L_1`. Assume `h \in W_\alpha([L_1, \infty))` (`\alpha > 1/2`) so that `C_h := \int_{L_1}^\infty e^{v/2} h(v)\,dv` converges absolutely, and split `\Lambda_M = \Lambda_M^{\mathrm{PNT}} + \Lambda_M^{E}` via `d\psi_M(t) = dt + dE_M(t)`, where
$$(\Lambda_M^{\mathrm{PNT}} h)(u) \;:=\; \int_1^\infty t^{-1/2} h(u + \log t)\,dt \;=\; e^{-u/2}\int_{\max(u, L_1)}^\infty e^{v/2} h(v)\,dv.$$
Then:
1. **Exact `J f` PNT-main-term vanishing:** For every `u \in [-L, L_1)`, `(\Lambda_M^{\mathrm{PNT}} h)(u) = C_h\,e^{-u/2}` is rank-1, so pole neutrality `\widehat{f}(+i/2) = 0` forces
   $$\langle J f,\; \Lambda_M^{\mathrm{PNT}} h\rangle_{[-L, L]} \;=\; C_h\,\overline{\widehat{f}(+i/2)} \;=\; 0,$$
   equivalently `S_{\mathrm{seam}}^{\mathrm{PNT}} + S_{\mathrm{mid}, R}^{\mathrm{PNT}} = 0` identically. Thus the entire PNT main term of `T_{\mathrm{cay}}` comes solely from the right-tail term `T_{\mathrm{cay}}^{\mathrm{PNT}} = \langle J R_M f,\; \Lambda_M^{\mathrm{PNT}} h\rangle_{[L_1, \infty)}`.
2. **Exact doubling identity `C_h = -2 C_{L_1}(f)`:** Via analytic continuation of the Mellin/Laplace integral from `\mathrm{Re}(s) > 1` to `s = 0`,
   $$C_h \;=\; 2\int_{L_1}^\infty e^{v/2}\psi(v)\,dv \;-\; (\zeta_M(0) - 1)\,\widehat{f}(-i/2) \;=\; -2\,C_{L_1}(f).$$

*Proof.*
- **(1)** Since `h(v) = 0` for `v < L_1`, `\max(u, L_1) = L_1` on `[-L, L_1)`, giving `(\Lambda_M^{\mathrm{PNT}} h)(u) = C_h e^{-u/2}`. Pairing with `J f` on `[-L, L]` yields `C_h \int_{-L}^L f(-u) e^{-u/2}\,du = C_h \int_{-L}^L f(t) e^{t/2}\,dt = C_h \overline{\widehat{f}(+i/2)} = 0`.
- **(2)** For `\mathrm{Re}(s) > 1`, `\sum_{n > 1, (n, P_M) = 1} n^{-\mathrm{Re}(s)} < \infty`, so Fubini's theorem applies **absolutely** to `J R_M f` on `[L_1, \infty)` (every rough `n > 1` has `\log n - L \ge \log p_{M+1} - L = L_1`):
  $$\int_{L_1}^\infty e^{(1/2 - s)v}(J R_M f)(v)\,dv \;=\; \sum_{\substack{n > 1 \\ (n, P_M) = 1}} n^{-1/2} \int_{-L}^L e^{(1/2 - s)(\log n - t)} f(t)\,dt \;=\; (\zeta_M(s) - 1)\,\widehat{f}(i(s - 1/2)).$$
  Since `h = 2\psi^{(>)} - J R_M f` on `[L_1, \infty)`, for `\mathrm{Re}(s) > 1` we have
  $$\int_{L_1}^\infty e^{(1/2 - s)v} h(v)\,dv \;=\; 2\int_{L_1}^\infty e^{(1/2 - s)v}\psi(v)\,dv \;-\; (\zeta_M(s) - 1)\,\widehat{f}(i(s - 1/2)).$$
  Because `\psi, h \in W_\alpha([L_1, \infty))` (`\alpha > 1/2`), both integrals are holomorphic on `\mathrm{Re}(s) > 1/2 - \alpha` (which contains `s = 0`), and `(\zeta_M(s) - 1)\widehat{f}(i(s - 1/2))` is entire (the simple pole of `\zeta_M(s)` at `s = 1` is cancelled by `\widehat{f}(+i/2) = 0`). By analytic continuation to `s = 0`, using `C_{L_1}(f) = -\int_{L_1}^\infty e^{v/2}\psi(v)\,dv` (`9a1ac52` Theorem 1(1)) and `\widehat{f}(-i/2) = 0` (note `\zeta_M(0) - 1 = -1 \neq 0` for `M \ge 2`, so `\widehat{f}(-i/2) = 0` is genuinely used), we obtain `C_h = -2 C_{L_1}(f)`. `\square`

---

## Numerical Findings (`verify_m3_razor_and_cayley_pnt_split.log`) — **NUMERICAL / VERIFIED** *(Tail convergence is empirical here; see `../2026-12-22_sewing_axioms_and_razor_limit_pinning/` Theorem 1 for the qualitative PNT IBP proof)*
1. **Pinning the `M = 3\text{ pn6}` razor — `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` crosses zero and is STRICTLY NEGATIVE:**
   - **Jump-free `O(h^2)` Fubini + exact `C_{L_1}` endpoint:** Swapping the finite `q`-sum and integral with exact partial-bin endpoint correction restores clean `O(h^2)` convergence (`n = 1001, 2001, 4001` ratio `= 4.15`, Richardson limit `P_\Lambda^{\mathrm{ren}}(-10.5) = -44.30065`, giving `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(-10.5) = +0.00834` against `T_{\mathrm{cay}} = +44.30899`).
   - **Sign flip on `[-14.0, -10.5]`:** Exact jump-free evaluation on `[-14.0, -10.5]` adds `-0.02453`, driving
     $$T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(-14.0) \;=\; \mathbf{-0.01619 \;<\; 0},$$
     while the exact `T_-` tail `\int_{-\infty}^{-14.0} u|\psi(u)|^2\,du = -1.04\times 10^{-3}` is `24\times` smaller than at `-10.5` (and `15\times` smaller than the negative margin `-0.01619`).
   - **Consequence (Numerical falsifier of individual positivity):** `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` is **not** individually `\ge 0` on `V_0(2L)`. On `M = 3\text{ pn6}`, `Q_{\mathrm{lag}}^{(3)}(f) = +0.0498 > 0` survives only because the strictly positive Cayley-kernel energy `T_K = +0.230 > 0` outweighs the negative remainder.
2. **The `+44.3 / -44.3` cancellation is NOT a PNT main-term cancellation:**
   - Across `M = 2, 3, 5\text{ pn6}`, Theorem 1 holds to `\le 4.1\times 10^{-10}` (`C_h = -2 C_{L_1}`) and `1.95\times 10^{-16}` (`\langle Jf, \Lambda_M^{\mathrm{PNT}} h\rangle = 0`), and the continuous PNT main term `T_{\mathrm{cay}}^{\mathrm{PNT}}` is only `-0.1\%` to `-1.0\%` of `T_{\mathrm{cay}}` (opposite sign!):
     - `M = 2\text{ pn6}`: `T_{\mathrm{cay}} = +340.457 = \text{PNT}(-0.385) + E_M(+340.842,\; 100.11\%)`
     - `M = 3\text{ pn6}`: `T_{\mathrm{cay}} = +44.309 = \text{PNT}(-0.453) + E_M(+44.762,\; 101.02\%)`
     - `M = 5\text{ pn6}`: `T_{\mathrm{cay}} = +15.545 = \text{PNT}(-0.161) + E_M(+15.706,\; 101.03\%)`
   - Thus **over 100% (`100.1\%`–`101.0\%`) of the large `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` cancellation lives in the discrete arithmetic remainder `\Lambda_M^E` (`dE_M`)**, since the continuous PNT main term `dt` contributes `-0.1\%` to `-1.0\%` with opposite sign.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
