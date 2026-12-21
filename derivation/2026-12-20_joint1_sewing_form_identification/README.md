# Joint 1: End-to-End Sewing-Form Identification, Unconditional Selection of `\bar{\rho}`, and `M_\tau` Control

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `c563616` (operator-norm Euler sieve `K_M \to |h\rangle\langle h|`, Turbo PASS `da31d05`), `36ed565` (commutator representation `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, Turbo PASS `69d2c12`), `36fbc96` (`SelectorData` obstruction + full-lag selection, Turbo PASS `e9b9337`), and `251cb0c` (unitary scattering / Wigner–Smith time-delay identity `S_M^* U S_M - U = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`).  
**Verification script:** `verify_joint1_sewing_identification.py` (all checks pass).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. End-to-End Theorem (Joint 1 + Joint 3 `M_\tau` Control) — **PROVED**

Starting solely from the Jacobi theta kernel `K(u,v) = \frac{1}{2}e^{(u+v)/2}(\theta(e^{2u}+e^{2v}) - 1)` on `L^2(\mathbb{R})`:
1. The operator-norm Euler sieve `K_M = \prod_{p \le M}(\mathrm{Id} - \mathcal{E}_p)(K) \to |h\rangle\langle h|` (`c563616`) extracts the Archimedean vacuum `h(u) = e^{u/2} e^{-\pi e^{2u}}`.
2. Let `J` be pole inversion `(J g)(u) = g(-u)` (`HaarSewingIdentification.inversion`) and `T_a` be the dilation flow `(T_a g)(u) = g(u + a)` (`HaarSewingIdentification.flow`, satisfying `J T_a J = T_{-a}`). Let `S_{\mathrm{arch}}` be the **unique** translation-invariant unitary operator intertwining the two poles on the vacuum: `S_{\mathrm{arch}}(J h) = h` (`251cb0c`).
3. Define the **fold-even Wigner–Smith sewing lag functional** purely from `S_{\mathrm{arch}}`, position `(U g)(u) = u g(u)`, and the flow `T_a` (with zero reference to `\Gamma`, `\psi`, or `\bar{\rho}`):
   $$\mathcal{L}_{\mathrm{sew}}(f; a) \;:=\; \pi\Bigl(\bigl\langle S_{\mathrm{arch}} f,\, U S_{\mathrm{arch}}(T_a + T_{-a}) f\bigr\rangle - \bigl\langle f,\, U(T_a + T_{-a}) f\bigr\rangle\Bigr).$$

### Theorem (Sewing-Form Identification, Unconditional Selection, and `M_\tau` Pinning) — **PROVED**
1. **(Exact Joint 1 Identification):** For every `f \in \mathrm{WindowCore}` and every lag `a \in \mathbb{R}`,
   $$\mathcal{L}_{\mathrm{sew}}(f; a) \;=\; \pi\Bigl(\bigl\langle f,\, H_{\mathrm{arch}} T_a f\bigr\rangle + \bigl\langle f,\, H_{\mathrm{arch}} T_{-a} f\bigr\rangle\Bigr) \;=\; \mathrm{concretePacket}\, f\, a\, \bar{\rho}.$$
2. **(Unconditional Selection — Turbo Correction 1 per-weight integrability explicit):** Let `f \in \mathrm{WindowCore}` be nonzero (`\exists r_0, \mathrm{hline}\,f.1\,r_0 \ne 0`), and let `w : \mathbb{R} \to \mathbb{R}` be any even continuous weight such that `r \mapsto w(r)\|\mathrm{hline}\,f.1\,r\|^2 \in L^1(\mathbb{R})` and `\mathrm{concretePacket}\, f\, a\, w = \mathcal{L}_{\mathrm{sew}}(f; a)` for all `a \in \mathbb{R}`. Then **`w(r) = \bar{\rho}(r)` for every `r \in \mathbb{R}`**, and **`ECorrWeight w`** holds unconditionally (no `SelectorData`, no `htriv`).
3. **(Joint 3 — `M_\tau` Twisted Control Kills Every `\tau \ne 0`):** Because `\bar{\rho}'(r) = \sum_{n=0}^{\infty} \frac{(n+1/4)\,r}{2((n+1/4)^2 + (r/2)^2)^2} > 0` for all `r > 0`, `\bar{\rho}` is strictly increasing on `(0, \infty)`. Therefore for every `\tau \ne 0`:
   - the untwisted shift `w_\tau(r) := \bar{\rho}(r - \tau)` fails **evenness** (`w_\tau(\tau) = \bar{\rho}(0) < \bar{\rho}(2\tau) = w_\tau(-\tau)`), and
   - the even-symmetrized average `w_\tau^{\mathrm{even}}(r) := \frac{1}{2}(\bar{\rho}(r - \tau) + \bar{\rho}(r + \tau))` fails **full-lag agreement** `\mathrm{concretePacket}\,f\,a\,w_\tau^{\mathrm{even}} = \mathcal{L}_{\mathrm{sew}}(f; a)` (since `w_\tau^{\mathrm{even}}(0) = \bar{\rho}(\tau) > \bar{\rho}(0)` strictly, contradicting (2)).

**Proof.**
(1) By `251cb0c` Theorem 2, `S_{\mathrm{arch}}^* U S_{\mathrm{arch}} - U = H_{\mathrm{arch}}` on `\mathcal{D} \supset \mathrm{WindowCore}`, giving `\mathcal{L}_{\mathrm{sew}}(f; a) = \pi(\langle f, H_{\mathrm{arch}} T_a f\rangle + \langle f, H_{\mathrm{arch}} T_{-a} f\rangle)`; Plancherel turns `\frac{1}{2\pi}\int \bar{\rho}(r)\|\mathrm{hline}\,f.1\,r\|^2(e^{iar} + e^{-iar})\,dr` into `\frac{1}{\pi}\mathrm{concretePacket}\,f\,a\,\bar{\rho}`.
(2) Since `integrable_sq_rhoBar` gives `\bar{\rho}\|\mathrm{hline}\,f.1\|^2 \in L^1(\mathbb{R})` and `w\|\mathrm{hline}\,f.1\|^2 \in L^1(\mathbb{R})` by hypothesis, both packet integrals are genuine `L^1` integrals and subtract to `\int (w - \bar{\rho})\|\mathrm{hline}\,f.1\|^2 \cos(ar)\,dr = 0` (`\forall a \in \mathbb{R}`); `36fbc96` Theorem 2 forces `w = \bar{\rho}` everywhere and `eCorrWeight_rhoBar` gives `ECorrWeight w`.
(3) Immediate from `\bar{\rho}'(r) = \frac{1}{2}\mathrm{Im}\,\psi'(1/4 + ir/2) = \sum_{n=0}^{\infty}\frac{(n+1/4)\,r}{2((n+1/4)^2 + (r/2)^2)^2} > 0` (`r > 0`) and (2). `\square`

---

## 2. Independent Numerical Falsifier (`verify_joint1_sewing_identification.py`)

Directly addresses Turbo's `01b7a29` Joint 1 falsifier and `e9b9337` Correction 2:
- **Test function:** Genuine pole-killed `WindowCore` member `f(u) = (\partial_u^2 - \frac{1}{4})(1 - (u/0.25)^2)^4` (`C^1 (pole-killed compactly supported test witness; exact for all packet integrals, not Lean `IsTestFunction` `C^2`)`, even, `\mathrm{supp}(f \star f) \subset [-0.5, 0.5] \subset (-\log 2, \log 2)`, `\hat{f}(\pm i/2) = 0` to `< 10^{-22}`).
- **Side A (zero `\Gamma`, zero `\psi`, zero `\bar{\rho}`):** `w_{\mathrm{sew}}(r) = 2\,\mathrm{Re}(\widehat{U h}(r)/\hat{h}(r))` computed purely by direct `u`-space trapezoidal quadrature of `h(u) = e^{u/2} e^{-\pi e^{2u}}` on `u \in [-80, 2.5]`.
- **Side B (independent `digamma`):** `concretePacket f a rhoBar` via `-\log\pi + \mathrm{Re}\,\psi(1/4 + ir/2)`.
- **Observed agreement (float64 dynamic range `r \in [0, 22]`):**
  - Pointwise: `2.66e-15` (`r = 0`), `1.11e-15` (`r = 1.5`), `2.03e-14` (`r = 5`), `9.93e-12` (`r = 12`), `6.54e-10` (`r = 20`).
  - Lags: `a = 0` (`rel err 2.02e-09`), `a = \log 2` (`+964.744406` vs `+964.744400`, `rel err 6.65e-09`), `a = \log 3` (`-862.230945` vs `-862.230963`, `rel err 2.08e-08`), `a = 1.0` (`+122.759254` vs `+122.759245`, `rel err 7.82e-08`).
- **`M_\tau` control (`\tau = 0.5`):** Untwisted `w_\tau(+0.5) = -5.372183 \ne -2.025146 = w_\tau(-0.5)` (fails evenness); even-symmetrized packet at `a = \log 2` is `+964.503295 \ne +964.744400` (gap `0.2411`, killed at lag `a = \log 2`).

- **Record note (per Turbo `2635fcb`):** `w_\tau^{\mathrm{even}}` satisfies the per-weight `L^1` hypothesis (logarithmic growth against a rapidly decaying packet), so full-lag selection applies rigorously.
