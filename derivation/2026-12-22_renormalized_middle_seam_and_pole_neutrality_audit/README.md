# PNT-Renormalized 4-Term Middle-Seam Decomposition, Pole-Neutrality Consumption Audit & Twisted-Reflection Obstruction

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026  
**Answers:** Turbo's PASS audit `ac602c94` of `4691e16` (PR #11 `7937224298`) — applying minor corrections (a)–(d) to `2026-12-21_number_wavefunction_gram_factorization/README.md`, upgrading the `6ee2156` 4-term middle-seam decomposition of `T_{\mathrm{cay}} + P_\Lambda` to the full-window PNT-renormalized target `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` from `9a1ac52`, and explicitly auditing where pole neutrality (`\widehat{f}(+i/2) = 0` vs `\widehat{f}(-i/2) = 0`) is consumed as a test-function hypothesis versus forced by the untwisted sewing `S_M`.  
**Verification script:** `verify_renormalized_middle_seam_and_pole_audit.py` (log in `verify_renormalized_middle_seam_and_pole_audit.log`; exit code 0; zero `\zeta`-zero data, zero explicit formula, zero RH — classical PNT only).

---

## Theorem 1 (Exact PNT-Renormalized 4-Term Middle-Seam Decomposition of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}`) — **PROVED** *(Classical PNT only — zero RH, zero Alpöge)*
Let `M \ge 0`, `r \ge 3`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L > L`, and let `f \in C_c^r([-L, L])` satisfy **one-sided pole neutrality** `\widehat{f}(+i/2) = \int_{-L}^L f(t) e^{t/2}\,dt = 0` (note: `\widehat{f}(-i/2) = 0` is **not** required). Set `\psi := \mathcal{J}_M f`, `\psi_- := \psi\mathbf{1}_{(-\infty, -L)}`, `\psi_{\mathrm{mid}} := \psi\mathbf{1}_{[-L, L_1)}`, `\psi^{(>)} := \psi\mathbf{1}_{[L_1, \infty)}`, and split the PNT constant `C_{L_1}(f) = C_{-L}(f) + C_{\mathrm{mid}}(f)` with
$$C_{-L}(f) := \int_{-\infty}^{-L} e^{v/2}\psi(v)\,dv, \qquad C_{\mathrm{mid}}(f) := \int_{-L}^{L_1} e^{v/2}\psi(v)\,dv.$$
Then:
1. **Individual `L^1((-\infty, -L))` convergence & exact middle-seam adjoint:** Both
   $$S_{--}^{\mathrm{ren}} := \int_{-\infty}^{-L} \overline{\psi(u)}\Big((\Lambda_M \psi_-)(u) - C_{-L}(f) e^{-u/2}\Big)du, \qquad S_{\mathrm{cross}}^{\mathrm{ren}} := \int_{-\infty}^{-L} \overline{\psi(u)}\Big((\Lambda_M \psi_{\mathrm{mid}})(u) - C_{\mathrm{mid}}(f) e^{-u/2}\Big)du$$
   converge absolutely in `L^1((-\infty, -L))` by classical PNT (`\psi_M(t) = t + E_M(t)`, `|E_M(t)| \ll_A t/(\log 2t)^A`). Moreover, `S_{\mathrm{cross}}^{\mathrm{ren}}` admits the exact middle-seam adjoint representation on `[-L, L_1)`:
   $$S_{\mathrm{cross}}^{\mathrm{ren}} = \langle \psi_{\mathrm{mid}},\; \Lambda_M^{*,\mathrm{ren}} \psi_-\rangle_{[-L, L_1)}, \qquad (\Lambda_M^{*,\mathrm{ren}}\psi_-)(v) := \lim_{u_{\min} \to -\infty}\left[(\Lambda_M^* \psi_{-, u_{\min}})(v) - e^{v/2}\int_{u_{\min}}^{-L} e^{-u/2}\psi(u)\,du\right].$$
2. **Cutoff-free 4-term middle-seam decomposition:** Setting `S_{\mathrm{seam}}^{\mathrm{ren}} := \langle \psi_{\mathrm{mid}},\; \Lambda_M(I - R_M)\psi^{(>)} + \Lambda_M^{*,\mathrm{ren}}\psi_-\rangle_{[-L, L_1)}`,
   $$T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \;=\; S_{\mathrm{seam}}^{\mathrm{ren}} \;+\; \underbrace{\langle (R_M\psi^{(>)})|_{[-L, L_1)},\; \Lambda_M(I - R_M)\psi^{(>)}\rangle}_{S_{\mathrm{mid}, R}} \;+\; \underbrace{\langle (I + R_M)\psi^{(>)},\; \Lambda_M(I - R_M)\psi^{(>)}\rangle}_{S_>} \;+\; S_{--}^{\mathrm{ren}},$$
   where every term is an individually convergent, cutoff-free Lebesgue integral.

*Proof.* Split `P_\Lambda^{\mathrm{ren}} = \langle \psi_-, \Lambda_M\psi_- - C_{-L}e^{-u/2}\rangle + \langle \psi_-, \Lambda_M\psi_{\mathrm{mid}} - C_{\mathrm{mid}}e^{-u/2}\rangle`. Writing `\psi_M(t) = t + E_M(t)`, the linear main term `dt` produces exactly `C_{-L}e^{-u/2}` and `C_{\mathrm{mid}}e^{-u/2}` (up to exponentially small tails `O(e^{u/2})` from `(-\infty, u)`), while `|\psi(u)| \ll (1+|u|)^{\pi(M)-1}e^{u/2}` and `|E_M(t)| \ll_A t/(\log 2t)^A` (with `A > \pi(M) + 2`) guarantee absolute `L^1((-\infty, -L))` integrability of both remainders. For every finite `u_{\min} < -L`, Fubini on `(u_{\min}, -L) \times [-L, L_1)` gives
$$\int_{u_{\min}}^{-L} \overline{\psi(u)}\Big((\Lambda_M\psi_{\mathrm{mid}})(u) - C_{\mathrm{mid}}e^{-u/2}\Big)du = \int_{-L}^{L_1} \psi_{\mathrm{mid}}(v)\overline{\left((\Lambda_M^*\psi_{-, u_{\min}})(v) - e^{v/2}\int_{u_{\min}}^{-L} e^{-u/2}\psi(u)\,du\right)}dv,$$
whose limit as `u_{\min} \to -\infty` yields `S_{\mathrm{cross}}^{\mathrm{ren}} = \langle \psi_{\mathrm{mid}}, \Lambda_M^{*,\mathrm{ren}}\psi_-\rangle_{[-L, L_1)}`. Combining with Theorem 2(1) of `6ee2156` (justified in `W_\alpha / W_{-\alpha}` by `4691e16` Theorem 1A using only `\widehat{f}(+i/2) = 0`) and `J f = \psi_{\mathrm{mid}} + (R_M\psi^{(>)})|_{[-L, L_1)}` proves (2). `\square`

---

## Theorem 2 (Exact Pole-Neutrality Consumption Audit: `\widehat{f}(+i/2) = 0` vs `\widehat{f}(-i/2) = 0` vs Sewing) — **PROVED**
In the combined `4691e16` + `6ee2156` + `9a1ac52` + Theorem 1 chain, the two halves of pole neutrality and the untwisted sewing `S_M` separate cleanly:

| Mechanism / Step | Requires `\widehat{f}(+i/2) = 0`? | Requires `\widehat{f}(-i/2) = 0`? | Forced by untwisted sewing `S_M`? |
| :--- | :---: | :---: | :---: |
| Right-tail `\mathbb{Z}`-Poisson decay `|(J R_M f)(v)| \le C e^{(1/2-r)v}` & `W_\alpha` membership of `J R_M f, \psi^{(>)}` (`4691e16` Thm 1A) | **YES** *(external hypothesis)* | No | No |
| Left-tail pole-order reduction at `r = -i/2` from `\pi(M)+1` to `\pi(M)` (`9a1ac52` Thm 1(2)) | **YES** *(external hypothesis)* | No | No |
| Exact `e^{v/2}` moment vanishing `\int v^m e^{v/2}\psi = 0` for `0 \le m \le \pi(M)` & `C_{L_1} = -\int_{L_1}^\infty e^{v/2}\psi` | No | No | **YES** *(zero of order `\pi(M)+1` of `S_M` at `r = +i/2`)* |
| Extra moment vanishing `m = \pi(M) + 1` | No | **YES** | No *(not consumed by PNT renorm)* |
| Exact intertwining `(I+R_M)\psi = J(I+R_M)f` & Theorem 1 (4-term `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}`) | **YES** *(for `W_\alpha` convergence)* | No | **YES** *(algebraic intertwining)* |
| Vanishing of `z = -i/2` residue `\delta_M Z_M(0)\overline{\widehat{f}(-i/2)}\widehat{Uf}(+i/2)` in `\langle R_M f, R_M(Uf)\rangle` (`4691e16` Thm 1'(2)) | No | **YES** *(or Hermitian-even + `\widehat{f}(+i/2)=0`)* | No |

In particular, **sewing does not force `\widehat{f}(+i/2) = 0`**: dropping `\widehat{f}(+i/2) = 0` while keeping `\widehat{f}(-i/2) = 0` immediately causes `J R_M f(v) \sim \delta_M e^{v/2}\widehat{f}(+i/2)` to blow up out of `L^2` and breaks `(I + K_M)\psi^{(>)} = J R_M f` at `O(1)`. Conversely, dropping `\widehat{f}(-i/2) = 0` while keeping `\widehat{f}(+i/2) = 0` leaves the entire `W_\alpha / W_{-\alpha}` pairing, PNT renormalization, and Theorem 1 intact.

---

## Theorem 3 (Twisted-Reflection Obstruction / Falsifier) — **PROVED**
Let `B(r)` be any non-trivial inner function (`|B(r)| = 1` on `\mathbb{R}`) satisfying boundary CPT (`B(-r) = \overline{B(r)} = B(r)^{-1}`), such as the sign twist `B \equiv -1` or any Blaschke factor `B_\beta(r) = (r - i\beta)/(r + i\beta)` (`\beta \in \mathbb{R}\setminus\{0\}`), and define the twisted reflection `S_M^{\mathrm{tw}}(r) := B(r) S_M(r)`, `\widehat{\psi_{\mathrm{tw}}}(r) := S_M^{\mathrm{tw}}(r)\widehat{f}(-r)`. Then:
1. `S_M^{\mathrm{tw}}` preserves **unitarity**, **boundary CPT**, and (for `f \in \mathcal{D}`) **exponential right-tail decay of `J R_M f`** as well as **`e^{v/2}` moment vanishing** (for `B \equiv -1`, `B_\beta` with `\beta \neq -\frac{1}{2}`, and for `B_{\mathrm{pole}}(r) = (r+i/2)/(r-i/2)` whenever `M \ge 1`).
2. **Yet `(I + R_M)\psi_{\mathrm{tw}} = J(I + R_M)f` fails identically for every `B \not\equiv 1`:** taking Fourier transforms on `\mathbb{R}`, `(1 + Z_M(\frac{1}{2} + ir))\widehat{\psi_{\mathrm{tw}}}(r) = (1 + Z_M(\frac{1}{2} - ir))\widehat{f}(-r)` forces `(B(r) - 1) S_M(r)\widehat{f}(-r) = 0` a.e. on `\mathbb{R}`, hence `B \equiv 1` since `|S_M| = 1` and `\widehat{f}` is entire and non-zero.

Thus **unitarity + boundary CPT + pole neutrality of `f` do not force the untwisted reflection `S_M`**: it is specifically the `\mathbb{Z}`-Poisson intertwining `(I + R_M)\psi = J(I + R_M)f` (product-preservation of rough modes at the seam) that pins `B \equiv 1`.

---

## Numerical Verification & Structural Finding (`verify_renormalized_middle_seam_and_pole_audit.log`) — **VERIFIED**
- **Theorem 1 (5 real-prime witnesses, `u_{\min} = -8.5, v_{\max} = 8.0`):**
  - Exact middle-seam adjoint `S_{\mathrm{cross}}^{\mathrm{ren}} = \langle \psi_{\mathrm{mid}}, \Lambda_M^{*,\mathrm{ren}}\psi_-\rangle` verified to **machine precision**: `adj_err = 8.57e-15` to `5.21e-13`.
  - 4-term decomposition verified to `rel = 6.67e-09` (`M=3 pn6`), `1.35e-07` (`M=5 pn6`), `1.05e-05` (`M=2 pn6`), `5.59e-06` (`M=5 odd V_0`), `1.26e-04` (`M=3 cos30`).
  - **Where the 99.96% cancellation on `M=3 pn6` lives (`u_{\min} = -10.0`):**
    - `S_{\mathrm{seam}}^{\mathrm{ren}} = +36.3332 - 37.0837 = -0.7505` (**98.0%** of `T_{\mathrm{cay}} = +44.3088` cancels directly on `[-L, L_1)` against `S_{\mathrm{cross}}^{\mathrm{ren}}`!).
    - The remaining bulk pair `S_{\mathrm{mid}, R} = +7.3779` and `S_{--}^{\mathrm{ren}} = -7.2166` cancel to `+0.1613`, leaving `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = +0.0085` (with `S_> = +0.5978`).
- **Theorem 2 (One-sided pole-neutrality witnesses on `M=3`):**
  - `1side(+i/2=0)`: `tailJRf = 1.37e-05`, `err_mid = 2.00e-04`, `err_R = 1.32e-05`, `rel = 1.51e-06`, moments `m = 0, 1, 2` vanish to `\le 1.15e-10` (forced by `S_3` alone) while `m = 3` is `0.147 \neq 0`.
  - `1side(-i/2=0)`: `tailJRf = 22.3` (blowup), `err_R = 0.996`, `err_mid = 0.123`, `rel = 1.25e-02`.
- **Theorem 3 (Twisted-reflection falsifiers on `M=3 pn6`):**
  - All three twists preserve unitarity (`\le 4.4e-16`), boundary CPT (`0.0`), `J R_3 f` decay (`7.33e-05`), and `m=0` moment vanishing (`\le 2.55e-13`), yet fail intertwining at `O(1)` and **flip `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` negative**:
    - Sign twist `-S_3`: `err_mid = 2.000, err_R = 2.000`, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = -88.507`, `rel = 1.00`.
    - Blaschke `B_{0.7} S_3`: `err_mid = 0.240, err_R = 0.231`, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = -0.717`, `rel = 1.06e-02`.
    - Pole-shift Blaschke `B_{\mathrm{pole}} S_3`: `err_mid = 0.172, err_R = 0.175`, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = -0.724`, `rel = 9.70e-03`.

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**. The immediate analytic target is now sharply localized: explain the **`S_{\mathrm{seam}}^{\mathrm{ren}}`** cancellation (`+36.333` vs `-37.084`) on `[-L, L_1)` and the companion **`S_{\mathrm{mid}, R} + S_{--}^{\mathrm{ren}}`** cancellation (`+7.378` vs `-7.217`).
