# Exact von Mangoldt Factorization of `J R_M^{log} f`, Middle-Seam Coupling of `T_{cay} + P_Lambda`, and Truncated-Window Numerics

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026 *(amended December 22, 2026 per Turbo audit `a3893380`)*  
**Builds on:** `250e898` (Riesz-1 Möbius–von Mangoldt left-tail identity, audited in bridge `0f373318` + endpoint addendum `06f6ae52`), `17b2739` (general Riesz-`k` sieve & merged Riesz-1/Cayley-log `L_1` balance, audited in bridge `3df9615`), `d5b663c` (Cayley-log `L_1` balance), `4691e16` (`W_\alpha / W_{-\alpha}` pairing regularity).  
**Verification script:** `verify_von_mangoldt_tcay_plam.py` (log in `verify_von_mangoldt_tcay_plam.log`; exit code 0, all algebraic, middle-seam, truncated-window, and Beurling falsifier checks pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Theorem 1 (Exact Finite-Sum Pointwise von Mangoldt Factorization of `J R_M^{\log} f`) — **PROVED**
Let `M \ge 0`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L > L`, and `f \in \mathcal{D} \cap V_0(2L)` (even, odd, or mixed), with `\psi := \mathcal{J}_M f`. Define the right-shifting von Mangoldt operator
$$(\Lambda_M^* g)(u) := \sum_{\substack{q > 1 \\ \gcd(q, P_M) = 1}} \Lambda(q)\, q^{-1/2}\, g(u - \log q).$$
Then for **every `u \in \mathbb{R}`**, as an exact finite sum (only `q \le e^{u+L}` contribute, since `\mathrm{supp}(J f + J R_M f) \subset [-L, \infty)`):
$$(J R_M^{\log} f)(u) \;=\; \big(\Lambda_M^*(J f + J R_M f)\big)(u) \;=\; \big(\Lambda_M^*(I + R_M)\psi\big)(u).$$

*Proof.* Write `(J R_M^{\log} f)(u) = \sum_{n > 1,\, \gcd(n, P_M) = 1} (\log n)\, n^{-1/2}\, f(\log n - u)`. Because `\mathrm{supp}(f) \subset [-L, L]`, only finitely many `n \in [e^{u-L}, e^{u+L}]` enter at each `u`. Substituting `\log n = (\Lambda * 1)(n) = \sum_{q m = n,\, q > 1} \Lambda(q)` on the `M`-rough semigroup (every divisor of an `M`-rough integer is `M`-rough) factors the finite sum identically into `\sum_{q > 1} \Lambda(q)\, q^{-1/2} \sum_{m \ge 1} m^{-1/2}\, f(\log m - (u - \log q)) = (\Lambda_M^*(J f + J R_M f))(u)`. The second equality is the exact `\mathbb{Z}`-Poisson intertwining `(I + R_M)\psi = J f + J R_M f`. `\square`

---

## Theorem 2 (Cutoff-Free Unified `\Lambda_M` Form & Middle-Seam Coupling of `T_{\mathrm{cay}} + P_\Lambda(u_{\min})`) — **PROVED** *(Finite-Window / `W_\alpha`-Premise Scope)*
Under the hypotheses of Theorem 1, let `\psi_< := \psi\,\mathbf{1}_{(-\infty, L_1)} = \psi_- + \psi_{\mathrm{mid}}`, `\psi_{\mathrm{mid}} := \psi\,\mathbf{1}_{[-L, L_1)}`, `\psi^{(>)} := \psi\,\mathbf{1}_{[L_1, \infty)}`, and for any finite left cutoff `u_{\min} < -L` set `\psi_{-, u_{\min}} := \psi\,\mathbf{1}_{(u_{\min}, -L)}`.
1. **Pure `\Lambda_M` form of `T_{\mathrm{cay}}` (finite-window / `W_\alpha`-premise scope):** Assuming the `W_\alpha / W_{-\alpha}` pairing regularity of `4691e16` Theorem 1A (so that `J R_M f, \psi^{(>)} \in W_\alpha` for `\alpha < r - 1/2`, or equivalently on any finite right cutoff `v \le v_{\max}` with `q \le e^{v_{\max}+L}`), Theorem 1 and the adjoint move between `\Lambda_M^*` and `\Lambda_M` (`(\Lambda_M h)(u) = \sum_{q > 1,\, \gcd(q, P_M) = 1} \Lambda(q)\, q^{-1/2}\, h(u + \log q)`) yield (as a conditionally convergent / `W_\alpha`-regularized identity, not an unconditional `L^2` identity):
   $$T_{\mathrm{cay}} \;=\; \langle J R_M^{\log} f,\; (I - R_M)\psi^{(>)}\rangle \;=\; \langle J f,\; \Lambda_M(I - R_M)\psi^{(>)}\rangle_{[-L, L]} \;+\; \langle (I + R_M)\psi^{(>)},\; \Lambda_M(I - R_M)\psi^{(>)}\rangle_{[L_1, \infty)}.$$
2. **Cutoff-free `\Lambda_M` form of `P_\Lambda(u_{\min})` (unconditional finite-window identity):** For `u < -L`, the Riesz-1 bulk cutoff `1 < N < e^{L_1 - u}` is equivalent to `u + \log N < L_1`, so the arithmetic cutoff disappears identically:
   $$P_\Lambda(u_{\min}) \;:=\; \langle \psi_{-, u_{\min}},\; \Lambda_M^< \psi\rangle \;=\; \langle \psi_{-, u_{\min}},\; \Lambda_M \psi_<\rangle \;=\; \langle \psi_{-, u_{\min}},\; \Lambda_M \psi_{-, u_{\min}}\rangle \;+\; \langle \psi_{\mathrm{mid}},\; \Lambda_M^* \psi_{-, u_{\min}}\rangle.$$
3. **Exact 4-term middle-seam decomposition of `T_{\mathrm{cay}} + P_\Lambda(u_{\min})` (finite-window / `W_\alpha`-premise scope):** On `[-L, L_1)`, `(I + R_M)\psi = J f` gives the exact gap lock `J f = \psi_{\mathrm{mid}} + (R_M \psi^{(>)})|_{[-L, L_1)}` (since `R_M \psi_< = 0` on `[-L, L_1)` and `J f = 0` on `(L, L_1)`). Substituting into (1) and adding (2) couples the right-tail and left-tail prime-power shifts directly on the middle seam `[-L, L_1)`:
   $$T_{\mathrm{cay}} + P_\Lambda(u_{\min}) \;=\; \underbrace{\langle \psi_{\mathrm{mid}},\; \Lambda_M(I - R_M)\psi^{(>)} + \Lambda_M^* \psi_{-, u_{\min}}\rangle}_{S_{\mathrm{seam}}} \;+\; \underbrace{\langle (R_M \psi^{(>)})|_{[-L, L_1)},\; \Lambda_M(I - R_M)\psi^{(>)}\rangle}_{S_{\mathrm{mid}, R}} \;+\; \underbrace{\langle (I + R_M)\psi^{(>)},\; \Lambda_M(I - R_M)\psi^{(>)}\rangle}_{S_>} \;+\; \underbrace{\langle \psi_{-, u_{\min}},\; \Lambda_M \psi_{-, u_{\min}}\rangle}_{S_{--}},$$
   with `S_>` and `S_{\mathrm{mid}, R}` banked at finite-window (`v \le v_{\max}`) / `W_\alpha`-premise scope.

---

## Numerical Verification, Truncated-Window Convergence & Falsifier (`verify_von_mangoldt_tcay_plam.log`)
- **Theorem 1 (zero interpolation, `M = 2, 3, 5`):** `rel_err = 1.149e-14` (`M = 2`), `6.001e-15` (`M = 3`), `4.218e-15` (`M = 5`).
- **Theorem 2 middle-seam identity (`N = 2^{17}`, `U_{\mathrm{grid}} = 48.0`, windowed right cutoff `v_{\max} = 9.5`, `q \le e^{v_{\max}+L}`):** `rel_dec = 1.96e-07` (`M = 3 pn6`), `1.21e-06` (`M = 5 pn6`), `6.74e-06` (`M = 2 pn6`), `4.64e-05` (`M = 3 cos30`), `7.35e-07` (`M = 3 pn6 a=0.80`), `1.81e-06` (`M = 5 odd` in `V_0(2a)`).
- **Truncated-window numerics (`u_{\min} = -3.5 \to -9.0`; superseded as a `u_{\min} \to -\infty` statement by `9a1ac52` PNT renormalization):**
  *Scope note:* `tail_rem \to 0` measures convergence of the `T_-` tail only; the unrenormalized pairing `P_\Lambda(u_{\min})` diverges as `\kappa_M(f)|u_{\min}|^{\pi(M)}` (`9a1ac52` Theorem 2), so raw `T_{\mathrm{cay}} + P_\Lambda(-9.0) > 0` holds at `u_{\min} = -9.0` **witness scope only** and does not persist as `u_{\min} \to -\infty` (e.g. on `M = 5\text{ pn6}`, `\kappa_5 < 0` drives raw `T_{\mathrm{cay}} + P_\Lambda(u_{\min}) \to -\infty`). The renormalized pair `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` (analyzed in `9a1ac52`, `288542f`, and `2026-12-22_pinning_m3_razor_and_cayley_pnt_split`) is the true full-window object.
  - `M = 3, f_{\mathrm{pn},6}`: `tail_rem` drops from `-7.9324` to `-0.0248`; `P_\Lambda(u_{\min})` shifts from `-36.3039` to `-43.1642`; `T_{\mathrm{cay}} + P_\Lambda(-9.0) = +44.3090 - 43.1642 = +1.1447 > 0` (window value), with middle-seam residual `S_{\mathrm{seam}} = -0.1557` (`99.65\%` cancellation relative to `T_{\mathrm{cay}} = +44.3090`).
  - `M = 5, f_{\mathrm{pn},6}`: `tail_rem` drops from `-3.8418` to `-0.0024` (`99.94\%` reduction); `P_\Lambda(u_{\min})` shifts from `-11.2835` to `-15.1501`; `T_{\mathrm{cay}} + P_\Lambda(-9.0) = +15.5451 - 15.1501 = +0.3950 > 0` (window value).
  - `M = 2, f_{\mathrm{pn},6}`: `tail_rem` drops `-18.6553 \to -0.0706`, `P_\Lambda` shifts `-99.2017 \to -118.7220`, `T_{\mathrm{cay}} + P_\Lambda(-9.0) = +221.7351`.
  - `M = 3, \omega = 30`: `tail_rem` drops `-1944.01 \to -8.7046`, `P_\Lambda` shifts `-377.83 \to -2308.32`, `T_{\mathrm{cay}} + P_\Lambda(-9.0) = +237357.51`.
  - All 8 real-prime witnesses give `T_{\mathrm{cay}} + P_\Lambda(-9.0) > 0` at the `u_{\min} = -9.0` window (witness scope only).
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` + `R_3`, `a = 0.75`):** fails at `O(1)` on both the middle-seam intertwining (`rel_mid = 0.770`) and the 4-term decomposition (`rel_dec = 0.847`). (Honest note: `T_{\mathrm{cay}} + P_\Lambda = +16.90 > 0` even on this Beurling witness where `Q_{\mathrm{cay}} = -29.58 < 0`, because the Riesz-1 intertwining itself fails at `O(1)` on Beurling.)

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
