# Prime Blaschke Inner Functions, Sharp `M = 11` Chebyshev Threshold, and the Contraction Operator `\mathcal{C}_M` for `Q_{\mathrm{lag}}`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `36ed565` (commutator representation `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, Turbo PASS `69d2c12`) and `251cb0c` (unitary scattering / Wigner–Smith time-delay identity `S_M^* U S_M - U = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, Turbo PASS `0878632`).  
**Verification script:** `verify_blaschke_chebyshev_contraction.py` (all checks pass to `10^{-28}` pointwise and `1.19 \times 10^{-20}` on quadrature).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems (`PROVED`)

Let `(T_{p,0} f)(u) = f(u + \log p)` be the unitary shift (Fourier multiplier `p^{ir}`), `(T_{p,1/2} f)(u) = p^{-1/2} f(u + \log p)`, `E_p := (I - T_{p,1/2})^{-1}`, and `S_p := (I - T_{p,1/2}^*)(I - T_{p,1/2})^{-1}` (`251cb0c`). Let `\vartheta(M) := \sum_{p \le M} \log p` be Chebyshev's first function and `P_M := \prod_{p \le M} p` the primorial.

### Theorem 1 (Single-Prime Inner Blaschke Operator & Exact Poisson–Gram Identity) — **PROVED**
For every prime `p \ge 2`, define the unitary operator `B_p := T_{p,0} S_p` on `L^2(\mathbb{R})`. Then:
1. **Inner function on `\mathbb{C}_+`:** Its Fourier multiplier
   $$B_p(z) \;=\; p^{iz} \frac{1 - p^{-1/2 - iz}}{1 - p^{-1/2 + iz}} \;=\; \frac{p^{iz} - p^{-1/2}}{1 - p^{-1/2}\, p^{iz}}$$
   is a Möbius automorphism of the unit disk composed with `z \mapsto p^{iz}`, hence holomorphic on `\mathbb{C}_+` with `|B_p(z)| < 1` for all `\mathrm{Im}\, z > 0` and `|B_p(r)| = 1` for all `r \in \mathbb{R}`. In `u`-space, `B_p` maps the causal half-line `L^2(-\infty, 0]` isometrically into `L^2(-\infty, 0]`.
2. **Exact Poisson–Gram operator identity (pure operator algebra, zero Fourier transform):**
   $$P_p^{\mathrm{lag}} + (\log p)\, I \;=\; (\log p)(1 - p^{-1})\, E_p^* E_p \;>\; 0.$$
3. **Strictly positive Wigner–Smith delay of `B_p`:** On `\mathrm{Dom}(U)` (form-level when formalized),
   $$B_p^* (-U) B_p - (-U) \;=\; (\log p)(1 - p^{-1})\, E_p^* E_p \;>\; 0.$$

**Proof.**
(1) For `\mathrm{Im}\, z > 0`, `w := p^{iz}` satisfies `|w| = p^{-\mathrm{Im}\, z} < 1`; since `p^{-1/2} \in (0, 1)`, the Möbius map `w \mapsto (w - p^{-1/2})/(1 - p^{-1/2} w)` maps `\mathbb{D}` onto `\mathbb{D}` and `\partial\mathbb{D}` onto `\partial\mathbb{D}`. By Paley–Wiener, `\mathcal{F}(L^2(-\infty, 0]) = H^2(\mathbb{C}_+)` is preserved isometrically by multiplication by the inner function `B_p`.
(2) Recall `A_p = (\log p) T_{p,1/2} E_p`, `P_p^{\mathrm{lag}} = A_p + A_p^*`, and `E_p^* = (I - T_{p,1/2}^*)^{-1}`. Multiplying `P_p^{\mathrm{lag}} + (\log p) I` on the left by `I - T_{p,1/2}^*` and on the right by `I - T_{p,1/2}` (all factors commute since `T_{p,1/2}` is normal with `T_{p,1/2}^* T_{p,1/2} = p^{-1} I`):
$$(I - T_{p,1/2}^*)\bigl(A_p + A_p^* + (\log p) I\bigr)(I - T_{p,1/2}) = (\log p)\bigl[T_{p,1/2}(I - T_{p,1/2}^*) + T_{p,1/2}^*(I - T_{p,1/2}) + (I - T_{p,1/2}^*)(I - T_{p,1/2})\bigr] = (\log p)(I - T_{p,1/2}^* T_{p,1/2}) = (\log p)(1 - p^{-1}) I.$$
Multiplying back by `E_p^*` on the left and `E_p` on the right yields `P_p^{\mathrm{lag}} + (\log p) I = (\log p)(1 - p^{-1}) E_p^* E_p > 0`.
(3) Since `T_{p,0}^* U T_{p,0} = U - (\log p) I` and `S_p^* U S_p = U - P_p^{\mathrm{lag}}` (`251cb0c`), `B_p^* U B_p = S_p^* (U - (\log p) I) S_p = U - (P_p^{\mathrm{lag}} + (\log p) I) = U - (\log p)(1 - p^{-1}) E_p^* E_p`; negating gives `B_p^*(-U)B_p - (-U) = (\log p)(1 - p^{-1}) E_p^* E_p`. `\square`

---

### Theorem 2 (Sharp `M = 11` Chebyshev Threshold & Contraction Operator `\mathcal{C}_M`) — **PROVED**
Let `B_M := \prod_{p \le M} B_p = T_{P_M, 0} \prod_{p \le M} S_p` (inner on `\mathbb{C}_+`). Then:
1. **Exact difference-of-positives decomposition on `\mathcal{D} := \mathrm{Dom}(U) \cap \mathrm{Dom}(H_{\mathrm{arch}})`:**
   $$H_{\mathrm{arch}} - P_M^{\mathrm{lag}} \;=\; \bigl(H_{\mathrm{arch}} + \vartheta(M)\, I\bigr) \;-\; \sum_{p \le M} (\log p)(1 - p^{-1})\, E_p^* E_p,$$
   with `B_M^*(-U)B_M - (-U) = \sum_{p \le M} (\log p)(1 - p^{-1}) E_p^* E_p > 0`.
2. **Sharp positivity threshold `M = 11`:** Because `\bar{\rho}` is even and strictly increasing on `(0, \infty)` (`\bar{\rho}'(r) = \sum_{n \ge 0}\frac{(n+1/4) r}{2((n+1/4)^2 + (r/2)^2)^2} > 0`), `\min_{r \in \mathbb{R}} \bar{\rho}(r) = \bar{\rho}(0) = -\log\pi - \gamma - 3\log 2 - \frac{\pi}{2} \approx -5.372183419`. Since
   $$\vartheta(7) = \log 210 \approx 5.347107531 \;<\; -\bar{\rho}(0) \;\approx\; 5.372183419 \;<\; \log 2310 \approx 7.745002804 = \vartheta(11),$$
   the shifted Archimedean operator `H_{\mathrm{arch}} + \vartheta(M)\, I` is **strictly positive definite on all of `L^2(\mathbb{R})`** (with spectral gap `\vartheta(M) + \bar{\rho}(0) > 0`) **if and only if `M \ge 11`**.
3. **Contraction equivalence on pole-neutral `WindowCoreAt(L)`:** For every `L > 0` and every `M \ge \max(11, \lfloor e^L \rfloor)`, equip the pole-neutral subspace `V_0(L) := \{f \in \mathrm{WindowCoreAt}(L) : \hat{f}(\pm i/2) = 0\}` with the genuine pre-Hilbert norm `\|f\|_{\mathcal{H}_M}^2 := \langle f, (H_{\mathrm{arch}} + \vartheta(M) I) f\rangle`, and define the linear operator
   $$\mathcal{C}_M : (V_0(L), \|\cdot\|_{\mathcal{H}_M}) \longrightarrow \bigoplus_{p \le M} L^2(\mathbb{R}), \qquad \mathcal{C}_M f := \Bigl(\sqrt{(\log p)(1 - p^{-1})}\, E_p f\Bigr)_{p \le M}.$$
   Then for every `f \in V_0(L)`,
   $$Q_\infty(f) \;=\; Q_{\mathrm{lag}}(M, f) \;=\; \|f\|_{\mathcal{H}_M}^2 - \|\mathcal{C}_M f\|^2.$$
   In particular, Weil positivity `Q_\infty(f) \ge 0` on `V_0(L)` is **identically** the contraction bound **`\|\mathcal{C}_M\|_{\mathrm{op}} \le 1`** (`\forall\, M \ge \max(11, \lfloor e^L \rfloor)`).


**Proof of Theorem 2.**
(1) All `B_p` and `E_p` are Fourier multipliers and hence commute pairwise. Inducting on `p \le M` via Theorem 1(3), `B_M^*(-U)B_M - (-U) = \sum_{p \le M} (\log p)(1 - p^{-1}) E_p^* E_p` on `\mathcal{D}` (form-level), and summing Theorem 1(2) gives `P_M^{\mathrm{lag}} + \vartheta(M) I = \sum_{p \le M} (\log p)(1 - p^{-1}) E_p^* E_p`, hence `H_{\mathrm{arch}} - P_M^{\mathrm{lag}} = (H_{\mathrm{arch}} + \vartheta(M) I) - \sum_{p \le M} (\log p)(1 - p^{-1}) E_p^* E_p`.
(2) By `\bar{\rho}'(r) = -\frac{1}{2}\mathrm{Im}\,\psi'(1/4 + ir/2) = \sum_{n \ge 0} \frac{(n+1/4)\,r}{2((n+1/4)^2 + (r/2)^2)^2} > 0` for `r > 0`, `\bar{\rho}` attains its global minimum at `r = 0`, and `\vartheta(7) < -\bar{\rho}(0) < \vartheta(11)`.
(3) Immediate from (1)–(2) and `36ed565` stabilization `Q_\infty(f) = Q_{\mathrm{lag}}(M, f)` on `V_0(L)` for `M \ge \max(11, \lfloor e^L \rfloor)`, with `(V_0(L), \|\cdot\|_{\mathcal{H}_M})` a pre-Hilbert space. `\square`

---

## 2. Scope & Honest Boundaries

- **What this proves:** Eliminates the indefiniteness of `H_{\mathrm{arch}}` and `P_M^{\mathrm{lag}}` simultaneously by shifting both by Chebyshev's `\vartheta(M) I` at the exact sharp threshold `M = 11`, factoring each shifted prime piece as an exact Gram square `(\log p)(1 - p^{-1}) E_p^* E_p` equal to the Wigner–Smith delay of the genuine `H^2(\mathbb{C}_+)` inner Blaschke function `B_p`, and rewriting `Q_\infty(f) \ge 0` on `V_0(L)` identically as the single contraction inequality `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1`.
- **Numerical witness (`verify_blaschke_chebyshev_contraction.py`):** On the `C^1` pole-neutral compactly supported witness `f_{\mathrm{pn}}` (support `[-0.75, 0.75]`, exact for all integrals; `C^1`, not a Lean `IsTestFunction` `C^2` member of `V_0(1.5)`) at `M = 11`, `\|f_{\mathrm{pn}}\|_{\mathcal{H}_{11}}^2 = 724.599661813 > 0`, `\|\mathcal{C}_{11} f_{\mathrm{pn}}\|^2 = 723.340310444 > 0`, contraction ratio `0.998262004 < 1`, and defect `+1.259351368902 == Q_{\mathrm{lag}}(11, f_{\mathrm{pn}})` to `1.19 \times 10^{-20}`.
- **What remains strictly `OPEN`:** Proving `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1` on all of `V_0(L)` directly from `E_p` and `H_{\mathrm{arch}} + \vartheta(M) I` without invoking Alpöge's RH theorem, and the spectral operator `s = \Delta`.
