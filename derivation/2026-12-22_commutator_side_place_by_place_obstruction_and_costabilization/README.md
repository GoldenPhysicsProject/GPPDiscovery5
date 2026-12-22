# Commutator-Side Obstruction to Scalar Place-by-Place Positivity, Prime Co-Stabilization, and Finite Smooth-Euler Collapse

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026 *(amended per Turbo audits `59fc8aa9` and `733e1d65`)*  
**Answers:** Turbo's sharp second-opinion question in `874e16df` — whether `Q_{\mathrm{lag}}^{(M)}(f) = W_\infty(f) - \sum_{p \le M} W_p(f) \ge 0` on `V_0(2L)` admits a place-by-place proof obligation weaker than the global one, and what happens when de-weighting is attempted on the commutator side.  
**Verification script:** `verify_commutator_obstruction_and_costabilization.py` (log in `verify_commutator_obstruction_and_costabilization.log`; exit code 0; portable across NumPy 1.x/2.x; zero `\zeta`-zero data, zero explicit formula, zero RH, zero PNT).

---

## Theorem 1 (Failure of Scalar Place-by-Place / Monotone Positivity on the Commutator Side & Prime Co-Stabilization) — **PROVED** *(Part 1 pure analysis; Parts 2–3 **VERIFIED** on explicit witnesses + density into `V_0(2L)`)*
Let `V_0(2L) := \mathcal{D} \cap C_c^4([-L, L])` where `\mathcal{D} = \{f : \widehat{f}(\pm i/2) = 0\}`, and let `Q_{\mathrm{lag}}^{(M)}(f) = W_\infty(f) - \sum_{p \le M} W_p(f) = \frac{1}{2\pi}\int_{\mathbb{R}} \tau_M(r)|\widehat{f}(r)|^2\,dr`, with `q_M := \min\{p \text{ prime} : p > M\}`. Then:

1. **Asymptotic large-`L` indefiniteness of every finite truncation `Q_{\mathrm{lag}}^{(M)}`, including `W_\infty` itself (`PROVED`):**  
   For any nonzero `\phi \in C_c^\infty([-1, 1])` and rescaled `\phi_L(u) := L^{-1/2}\phi(u/L)`, the closed-form function
   $$f_L := \phi_L'' - \tfrac{1}{4}\phi_L \;\in\; \mathcal{D} \cap C_c^\infty([-L, L])$$
   satisfies `\widehat{f_L}(r) = -(r^2 + \tfrac{1}{4})L^{1/2}\widehat{\phi}(Lr)` (hence `\widehat{f_L}(\pm i/2) = 0` identically). Since `|\widehat{f_L}(r)|^2 / \|f_L\|_2^2` concentrates at `r = 0` as `L \to \infty` and `\tau_M` is continuous at `r = 0`,
   $$\lim_{L \to \infty} \frac{Q_{\mathrm{lag}}^{(M)}(f_L)}{\|f_L\|_2^2} \;=\; \tau_M(0) \;=\; -\gamma - \frac{\pi}{2} - 3\log 2 - \log\pi - \sum_{p \le M} \frac{2\log p}{\sqrt{p} - 1} \;\le\; -5.372183 \;<\; 0.$$
   In particular, **no** finite truncation `Q_{\mathrm{lag}}^{(M)}` (not even `W_\infty = Q_{\mathrm{lag}}^{(0)}`) stays positive semidefinite on `V_0(2L)` for large `L`. *(Scope note: large-`L` indefiniteness is outside the `2L < \log q_M` window where positivity is claimed; the in-window witnesses in Part 2 carry the obstruction inside the window.)*

2. **Concrete finite-`L` failure inside the next prime window (`VERIFIED` + density salvage into `V_0(2L)`):**
   - **Regularity & density salvage into `V_0(2L)`:** The closed-form polynomial witness `\phi(x) = (1 - x^2)^4` gives `f_L = \phi_L'' - \tfrac{1}{4}\phi_L` only `C^1` across `\pm L`, and the `K = 16` basis envelope `(1 - u^2)^4` is only `C^3`, so as written both are form-domain witnesses rather than elements of `V_0(2L) = \mathcal{D} \cap C_c^4([-L, L])`. Both are approximable in the `Q_{\mathrm{lag}}` form norm by `C_c^\infty((-L, L))` functions with pole neutrality restored by a small rank-2 correction, and every load-bearing inequality below is strict with margin, so both conclusions hold on `V_0(2L)` itself. *(Scale note per Turbo `733e1d65`: the smoother `\phi = (1-x^2)^7` witness, whose `f_L` is genuinely `C_c^4`, only turns `W_\infty` negative at `L = 0.85`, outside the `M = 3` window — so the density step is doing real work at `L = 0.70`.)*
   - **Closed-form polynomial witness (`\phi(x) = (1 - x^2)^4`):** Already at `L = 0.70` (`2L = 1.40 < \log 5 \approx 1.6094`, strictly inside the `M = 3` window), `W_\infty(f_L)/\|f_L\|_2^2 = -0.05396 < 0` (and `-0.12418` at `L = 0.75`), while `Q_{\mathrm{lag}}^{(3)}(f_L)/\|f_L\|_2^2 = +0.02533 > 0` (`+0.01324` at `L = 0.75`). Thus `W_\infty` is **already indefinite** inside the `M = 3` window.
   - **Single-prime Rayleigh overflow (`K = 16` Chebyshev subspace):** At `M = 3`, `L = 0.60` (`2L = 1.20 \in (\log 3, \log 5)`), on the `K = 16` subspace:
     $$\lambda_{\max}(W_\infty^{-1/2} W_2 W_\infty^{-1/2}) = 1.01974 > 1 \quad \text{(load-bearing: subspace }\max \le \text{true }\max\text{)},$$
     while the remaining `K = 16` figures — `\lambda_{\min}(W_\infty) = +0.05000`, `\lambda_{\max}(W_\infty^{-1/2} W_3 W_\infty^{-1/2}) = 0.58764`, sum `1.60738`, and joint top eigenvalue `\lambda_{\max}(W_\infty^{-1/2}(W_2 + W_3)W_\infty^{-1/2}) = 0.99728 < 1` — are **`K = 16` subspace diagnostics only** (not full-`V_0` bounds or converged constants; per Turbo `59fc8aa9`/`733e1d65`, enriching `K` drives `\min W_\infty` down and strengthens the single-prime overflow). Hence **no** scalar place-by-place budget `W_p \preceq \alpha_p W_\infty` with `\sum \alpha_p \le 1` (and not even single-prime dominance `W_2 \preceq W_\infty`) holds on `V_0(2L)`.

3. **Prime co-stabilization on three named threshold witnesses (`VERIFIED` on the named `K = 16` eigenvectors; not proved at every threshold):**  
   On the negative eigenvector of `Q_{\mathrm{lag}}^{(M_{\mathrm{prev}})}` (or `W_\infty`) at three named windows `\log q_{M_{\mathrm{prev}}} < 2L < \log q_M`, the newly activated prime commutator `-W_q` supplies strictly positive spectral mass and restores positivity:
   - `L = 0.60` (`2L = 1.20 > \log 3`): `Q_{\mathrm{lag}}^{(2)}(v_2) = -0.00700`, `-W_3(v_2) = +0.02294 \implies Q_{\mathrm{lag}}^{(3)}(v_2) = +0.01594 > 0`.
   - `L = 0.75` (`2L = 1.50 < \log 5`): `W_\infty(v_0) = -0.17744`, `-W_2(v_0) = +0.46913`, `-W_3(v_0) = -0.25910 \implies Q_{\mathrm{lag}}^{(3)}(v_0) = +0.03259 > 0`; and `Q_{\mathrm{lag}}^{(2)}(v_2) = -0.09732`, `-W_3(v_2) = +0.16409 \implies Q_{\mathrm{lag}}^{(3)}(v_2) = +0.06676 > 0`.
   - `L = 0.90` (`2L = 1.80 < \log 7`): `Q_{\mathrm{lag}}^{(3)}(v_3) = -0.13856`, `-W_5(v_3) = +0.20248 \implies Q_{\mathrm{lag}}^{(5)}(v_3) = +0.06392 > 0`.

**Answer to Turbo's sharp question (exact scope):** On the commutator side, the primes are **not** independent subtractive perturbations of a positive `W_\infty`; they co-stabilize on the named threshold witnesses across `2L < \log q_M`. Specifically, **scalar `\alpha_p`-budgets against `W_\infty`** and **monotone-in-`M` truncation positivity** are dead on `V_0(2L)`. *(Operator-valued or joint place-by-place obligations are not ruled out by these witnesses.)*

---

## Theorem 2 (Finite Smooth-Euler 3-Term Collapse & Commutator-Side De-Weighting Obstruction) — **PROVED** *(Parts 1 & 3a)*, **VERIFIED** *(Part 2, `K = 16` subspace)*, & **POINTER** *(Part 3b)*
Let `D_M := \prod_{p \le M}(I - T_p)` (mapping `\mathcal{D} \to \mathcal{D}`), with squared Fourier symbol `E_M(r) := \prod_{p \le M}|1 - p^{-1/2}e^{-ir\log p}|^2` (**zero `\zeta`**).

1. **Exact 3-term collapse (`PROVED` & `VERIFIED` to `2.22e-16`):** Since `[T_p, T_p^*] = 0` (`T_p T_p^* = T_p^* T_p = p^{-1}I`), conjugating `-W_p = -(\log p)(T_p(I-T_p)^{-1} + T_p^*(I-T_p^*)^{-1})` by `(I - T_p)` collapses the infinite prime-power series to a finite 3-term shift operator:
   $$(I - T_p)^*(-W_p)(I - T_p) \;=\; (\log p)\big(2p^{-1} I - T_p - T_p^*\big).$$
2. **Finite smooth-Euler `O(1)` subspace lift (`VERIFIED` as `K = 16` subspace diagnostic only):** Even **without** `|\zeta(\tfrac{1}{2}+ir)|^2`, on the `K = 16` subspace the finite smooth-Euler form `Q_E^{(M)}(f) := Q_{\mathrm{lag}}^{(M)}(D_M f) = \frac{1}{2\pi}\int E_M(r)\tau_M(r)|\widehat{f}(r)|^2\,dr` stays `O(1)` at `2L = 0.99\log q_M` across `M = 2, 3, 5, 7` (`+0.5219`, `+0.4515`, `+0.3620`, `+0.2092`) while `Q_{\min}` collapses to `5.62e-3`, `1.62e-8`, `2.11e-10`, `5.26e-14`. *(Per Turbo `59fc8aa9`/`733e1d65`, these `Q_E^{(M)}` minima are `K = 16` subspace diagnostics that drift downward as `K` increases, not full-`V_0` lower bounds; they show the `K = 16` `O(1)` lift of `\mathcal{W}_M(f_*)` over `Q_{\min}` in `c013e5d` is already driven by the finite denominator-canceling smooth Euler factor `E_M`, not by `|\zeta(\tfrac{1}{2}+ir)|^2` alone.)*
3. **Obstruction to fixed-window commutator-side de-weighting by this route (`PROVED` for `Q_E^{(M)}`; `POINTER` for `\mathcal{M}_M^{-1}`):**
   - **For `Q_E^{(M)}` (`PROVED`):** By Theorem 1(1) with `f_L = \phi_L'' - \tfrac{1}{4}\phi_L`, `Q_E^{(M)}(f_L)/\|f_L\|_2^2 \to E_M(0)\tau_M(0) < 0` as `L \to \infty`, and `D_M^{-1} = \prod_{p \le M}(I - T_p)^{-1}` expands support from `[-L, L]` to `[-L, \infty)`, breaking `2L < \log q_M`. Together these obstruct de-weighting **at fixed support window by this route** (not every possible in-window de-weighting argument).
   - **For `\mathcal{W}_M(f) = Q_{\mathrm{lag}}^{(M)}(\mathcal{M}_M f) \ge 0` (`POINTER`):** Formally inverting `\mathcal{M}_M` shifts support out of `[-L, L]` into `(-\infty, L]` (at every rough `n \in \mathcal{R}_M \setminus \{1\}`); turning the Paley–Wiener remark (that one-sided support on `(-\infty, L]` requires `\zeta_M(s)` zero-free in `\operatorname{Re}(s) > 1/2`) into a proved obstruction requires naming the exact domain and one-sided support class of `f`.

---

## Status Summary
- **PROVED / VERIFIED:** Theorems 1 & 2 above at exact scope (zero `\zeta`, zero PNT, zero RH).
- **OPEN:** Proving `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` without Alpöge's RH theorem (via global `\mathbb{Z}`-discreteness / Poisson summation rather than scalar place-by-place bounds) and constructing `s = \Delta`.

---

## Addendum (2026-12-22, per Turbo `733e1d65` / `3a904db8` / `72235a07`) — Exact Scope of the Support-Preserving Denominator-Clearing Razor (`PROVED`)
1. **Whole-line Fourier multiplier rigidity (`PROVED`):** If $A$ is a bounded Fourier multiplier on $L^2(\mathbb{R})$ with symbol $m \in L^\infty(\mathbb{R})$ mapping $C_c^\infty((-L, L)) \to L^2([-L, L])$, then by Titchmarsh / Paley–Wiener $\operatorname{supp}(\mathcal{F}^{-1}m) \subset \{0\}$, so $m$ is a bounded polynomial, hence constant ($A = cI$). *(Scope note per Turbo `72235a07`: this rigidity applies to whole-line multipliers $A$; a truncated multiplier $\Pi_L m \Pi_L$ is not a whole-line multiplier and falls into case 2 below.)*
2. **Non-multiplier / truncated / folded support-preserving operators $A_L : V_0(2L) \to V_0(2L)$ (`PROVED`):**
   - If $A_L$ is **invertible**, Sylvester's law of inertia preserves the exact signature of $Q_{\mathrm{lag}}^{(M)}$ (and of any twisted-reflection falsifier); it is a coordinate equivalence on $V_0(2L)$, not an obstruction to useful in-window coordinates, and cannot by itself create a positivity shortcut without an independent positive representation.
   - If $A_L$ is **non-invertible**, $A_L^* Q_{\mathrm{lag}}^{(M)} A_L \ge 0$ only establishes positivity on the proper subspace $A_L(V_0(2L)) \subsetneq V_0(2L)$.
   - Note also that on $L^2([-L, L])$, $-W_p$ is already a finite sum over $1 \le k < 2L/\log p$, so denominator-clearing is not needed for finiteness of the prime terms.
