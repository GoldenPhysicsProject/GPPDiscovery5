# Closing the `e_corr` Weight-Selection Wall: `SelectorData` Obstruction for `\bar{\rho}` and Unconditional Selection from the Full Lag Transform

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `c563616` (operator-norm Jacobi theta Euler sieve to `|h\rangle\langle h|`, Turbo PASS `da31d05`), `36ed565` (position–dilation commutator `H_{\mathrm{arch}}`, Turbo PASS `69d2c12`), and `GPPVerify` `ECorrConcretePackets.lean` / `ECorrSelectorGrowth.lean`.  
**Verification script:** `verify_ecorr_full_lag_selection.py` (all checks pass).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems

Recall from `GPPVerify`:
- `rhoBar (r : ℝ) : ℝ := (Complex.digamma (1/4 + i r / 2)).re - Real.log Real.pi` (`PacketPairingWeilForm.lean`).
- `SelectorData w n` (`ECorrSelectorGrowth.lean`) requires `w` even and an **entire** extension `W : ℂ → ℂ` (`Differentiable ℂ W`) agreeing with `w` on `ℝ` with polynomial strip growth.
- `concretePacket (f : WindowCore) (a : ℝ) (w : ℝ → ℝ) : ℝ := ∫ r : ℝ, w r * ‖hline f.1 r‖ ^ 2 * Real.cos (a * r)` (`ECorrConcretePackets.lean`).

### Theorem 1 (Obstruction: `\bar{\rho}` Cannot Carry `SelectorData`) — **PROVED**
For every `n \in \mathbb{N}`, `\neg\,\mathrm{SelectorData}\,\bar{\rho}\, n`. In particular, `\bar{\rho}` cannot be an instance of `SewingOperatorData.weight` while `SewingOperatorData` carries the field `analytic : ∃ n, SelectorData weight n`.

**Proof.** Suppose `W : \mathbb{C} \to \mathbb{C}` is entire and satisfies `W(r) = \bar{\rho}(r)` for all `r \in \mathbb{R}`. Define on the connected strip `\Omega := \{z \in \mathbb{C} : |\mathrm{Im}\, z| < 1/2\}`:
$$F(z) := -\log\pi + \frac{1}{2}\left[\psi\!\left(\frac{1}{4} + \frac{i z}{2}\right) + \psi\!\left(\frac{1}{4} - \frac{i z}{2}\right)\right].$$
On `\Omega`, `\mathrm{Re}(1/4 \pm i z / 2) = 1/4 \mp \frac{1}{2}\mathrm{Im}\,z > 0`, so `F` is holomorphic on `\Omega`; on `\mathbb{R} \subset \Omega`, `F(r) = -\log\pi + \mathrm{Re}\,\psi(1/4 + ir/2) = \bar{\rho}(r) = W(r)`. By the identity theorem on the connected open set `\Omega`, `W(z) = F(z)` for all `z \in \Omega`. For `z_t := i(\frac{1}{2} - t) \in \Omega` (`0 < t < 1/2`), we have `\frac{1}{4} + \frac{i z_t}{2} = \frac{t}{2} \to 0^+` and `\frac{1}{4} - \frac{i z_t}{2} = \frac{1}{2} - \frac{t}{2} \to \frac{1}{2}`. Since `\psi(s) = -1/s + O(1)` as `s \to 0`,
$$W(z_t) = F(z_t) = -\frac{1}{t} + O(1) \xrightarrow{t \to 0^+} -\infty,$$
contradicting continuity of the entire function `W` at `z = i/2`. `\square`

---

### Theorem 2 (Unconditional Full-Lag Selection of `\bar{\rho}`, Dropping Both `SelectorData` and `htriv`) — **PROVED**
Let `f \in \mathrm{WindowCore}` be any **nonzero** core function (`\exists\, r_0 \in \mathbb{R},\; \mathrm{hline}\, f.1\, r_0 \ne 0`). Let `w_1, w_2 : \mathbb{R} \to \mathbb{R}` be **even** measurable weights such that `g(r) := (w_1(r) - w_2(r)) \|\mathrm{hline}\, f.1\, r\|^2 \in L^1(\mathbb{R})`, and suppose
$$\mathrm{concretePacket}\, f\, a\, w_1 = \mathrm{concretePacket}\, f\, a\, w_2 \qquad (\forall\, a \in \mathbb{R}). \tag{1}$$
Then:
1. **`w_1(r) = w_2(r)` for almost every `r \in \mathbb{R}`.**
2. **If `w_1` and `w_2` are continuous on `\mathbb{R}`, then `w_1(r) = w_2(r)` for EVERY `r \in \mathbb{R}`.**
3. **Vacuum selection (`w_2 = w_{\mathrm{vac}} = \bar{\rho}`):** With `H_{\mathrm{arch}}` the self-adjoint Fourier multiplier `w_{\mathrm{vac}}(r) = 2\,\mathrm{Re}(\widehat{U h}(r)/\hat{h}(r)) = \bar{\rho}(r)` determined by the operator-norm Euler-sieved vacuum `|h\rangle\langle h| = \lim_{M \to \infty} K_M` (`c563616`, `36ed565`), any even continuous weight `w` with `(w - \bar{\rho})\|\mathrm{hline}\, f.1\|^2 \in L^1(\mathbb{R})` satisfying
   $$\mathrm{concretePacket}\, f\, a\, w = \pi\Bigl(\bigl\langle f,\, H_{\mathrm{arch}} T_a f \bigr\rangle + \bigl\langle f,\, H_{\mathrm{arch}} T_{-a} f \bigr\rangle\Bigr) \qquad (\forall\, a \in \mathbb{R})$$
   satisfies **`w(r) = \bar{\rho}(r)` for every `r \in \mathbb{R}`** and **`ECorrWeight w`** (via `eCorrWeight_rhoBar`), with **no `SelectorData`**, **no `AnalyticGrowth`**, and **no `htriv` hypothesis**.

**Proof.**
1. Since `f.1` is real-valued, `\|\mathrm{hline}\, f.1\, (-r)\| = \|\mathrm{hline}\, f.1\, r\|` (`profile_even`), and `w_1, w_2` are even, so `g \in L^1(\mathbb{R})` is even. Hence for every `a \in \mathbb{R}`, `\int_{\mathbb{R}} g(r)\sin(a r)\,dr = 0`, and
   $$\hat{g}(a) = \int_{\mathbb{R}} g(r) e^{-i a r}\,dr = \int_{\mathbb{R}} g(r)\cos(a r)\,dr = \mathrm{concretePacket}\, f\, a\, w_1 - \mathrm{concretePacket}\, f\, a\, w_2 = 0.$$
   By injectivity of the `L^1(\mathbb{R})` Fourier transform, `g(r) = 0` for a.e. `r \in \mathbb{R}`.
2. Since `f \in \mathrm{WindowCore}` is compactly supported and `L^1`, `H_f(z) := \mathrm{spectralTransform}\, f.1(1/2 + i z)` is **entire** on `\mathbb{C}` and agrees with `\mathrm{hline}\, f.1` on `\mathbb{R}`. Because `H_f(r_0) \ne 0`, `H_f` is not identically zero; by the identity theorem, its real zero set `Z := \{r \in \mathbb{R} : \mathrm{hline}\, f.1\, r = 0\}` is discrete, hence at most countable, hence of Lebesgue measure zero. On `\mathbb{R} \setminus Z`, `\|\mathrm{hline}\, f.1\, r\|^2 > 0`, so `g(r) = 0` a.e. gives `w_1(r) = w_2(r)` a.e.
3. If `w_1, w_2` are continuous, `\{r \in \mathbb{R} : w_1(r) \ne w_2(r)\}` is open and of measure zero, hence empty.
4. For `w_2 = w_{\mathrm{vac}} = \bar{\rho}` (even and continuous), Plancherel gives `\pi(\langle f, H_{\mathrm{arch}} T_a f \rangle + \langle f, H_{\mathrm{arch}} T_{-a} f \rangle) = \int_{\mathbb{R}} \bar{\rho}(r)\|\mathrm{hline}\, f.1\, r\|^2 \cos(a r)\,dr = \mathrm{concretePacket}\, f\, a\, \bar{\rho}`, so (2) forces `w = \bar{\rho}` everywhere and `eCorrWeight_rhoBar` yields `ECorrWeight w`. `\square`

---

## 2. Scope and Honest Boundaries

- **What this closes:** Inside `GPPVerify`'s `ECorr` stack, this closes the weight-selection wall:
  1. It proves why `SelectorData` / `AnalyticGrowth` cannot hold for `\bar{\rho}` (simple pole at `z = i/2`), so `SewingOperatorData` must drop `analytic : ∃ n, SelectorData weight n` (or replace it with meromorphic/strip regularity) to admit `\bar{\rho}`.
  2. It proves that the **full lag transform** `a \mapsto \mathrm{concretePacket}\, f\, a\, w` (`\forall a \in \mathbb{R}`) against even **one** nonzero `f \in \mathrm{WindowCore}` already selects `w = \bar{\rho}` unconditionally among even continuous weights — **eliminating both `SelectorData` and the unproved `htriv` hypothesis** of `sewingData_unique_of_trivial_intersection`.
  3. It connects `e_corr` directly to the operator-norm Euler-sieved vacuum `|h\rangle\langle h|` (`c563616`) via `H_{\mathrm{arch}}` (`36ed565`).
- **What remains strictly `OPEN` (not claimed here):**
  - **Weil positivity (`Q_\infty(f) \ge 0` on `WindowCoreAt(L)`):** Logically equivalent to RH (known true as a theorem via Alpöge's Nov 2026 Lean proof + Weil's criterion, but an independent operator-positivity proof directly from `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}` remains `OPEN`).
  - **Pole-address `\tau` and `s = \Delta`:** Identifying the nontrivial zeros as spectral addresses/eigenvalues of a self-adjoint operator `\Delta` remains `OPEN`.
