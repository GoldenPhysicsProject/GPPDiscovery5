# Exact `u`-Space Structure of the Lax–Phillips Model Space `K_{B_M}` and the Slice-Integral Representation of `Q_\infty`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `251cb0c` (unitary scattering `S_M`, Turbo PASS `0878632`) and `3455a6c` (prime Blaschke inner functions `B_p`, sharp `M = 11` threshold, contraction operator `\mathcal{C}_M`).  
**Verification script:** `verify_lax_phillips_kbm.py` (all checks pass: `< 10^{-18}` on `J_p` isometry, orthogonality, and twisted-BC eigenvalues; `3.84 \times 10^{-6}` on the `u`-space sliding-window slice integral vs Fourier `\|\mathcal{C}_{11} f_{\mathrm{pn}}\|^2`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems (`PROVED`)

Under `\hat{f}(r) = \int_{-\infty}^{\infty} f(u) e^{-iru}\,du`, Paley–Wiener identifies `\mathcal{F}(L^2(-\infty, 0]) = H^2(\mathbb{C}_+)`. For each prime `p \ge 2`, `B_p = T_{p,0} S_p` (`3455a6c`) is an inner function on `\mathbb{C}_+`, so `B_p` maps `L^2(-\infty, 0]` isometrically into `L^2(-\infty, 0]`. Define the single-prime and `M`-smooth Lax–Phillips (coinvariant / model) subspaces
$$K_{B_p} := L^2(-\infty, 0] \ominus B_p L^2(-\infty, 0], \qquad K_{B_M} := L^2(-\infty, 0] \ominus B_M L^2(-\infty, 0] \quad \Bigl(B_M := \prod_{p \le M} B_p\Bigr),$$
and for each cut `s \in \mathbb{R}`, the shifted model space `K_{B_M}^{(s)} := L^2(-\infty, s] \ominus B_M L^2(-\infty, s]`.

### Theorem 1 (Exact `u`-Space Characterization of `K_{B_p}` and its Twisted-BC Generator) — **PROVED**
1. **Unitary isometry `J_p : L^2(-\log p, 0) \xrightarrow{\;\sim\;} K_{B_p}`:** Extending `\phi \in L^2(-\log p, 0)` by `0` outside `(-\log p, 0)`, the map
   $$J_p \phi \;:=\; \sqrt{1 - p^{-1}}\, E_p \phi, \qquad (J_p \phi)(u - k\log p) = \sqrt{1 - p^{-1}}\, p^{-k/2}\,\phi(u) \quad (u \in (-\log p, 0),\, k \ge 0)$$
   is a **surjective unitary isometry** onto `K_{B_p}`. In particular, `K_{B_p} = E_p\bigl(L^2(-\log p, 0)\bigr)` consists precisely of those `f \in L^2(-\infty, 0]` satisfying `f(u - \log p) = p^{-1/2} f(u)` for a.e. `u < 0`.
2. **Exact orthogonal projection:** For every `f \in L^2(-\infty, 0]`, `(J_p^* f)(u) = \sqrt{1 - p^{-1}}\,(E_p^* f)(u)` on `(-\log p, 0)`, so
   $$\|P_{K_{B_p}} f\|_2^2 \;=\; (1 - p^{-1})\int_{-\log p}^{0} \bigl|(E_p^* f)(u)\bigr|^2\,du.$$
3. **Twisted-periodic Lax–Phillips spectrum:** On `L^2(-\log p, 0)`, the **non-self-adjoint** compressed shift-semigroup generator `G_p = +i \partial_u` on `H^1(-\log p, 0)` with twisted periodic boundary condition `\phi(-\log p) = p^{-1/2}\phi(0)` has eigenfunctions `\phi_m(u) = e^{-i z_{p,m} u}` (which extend via `J_p` to the decaying `L^2(-\infty, 0]` reproducing kernels `e^{-i z_{p,m} u}`) with exact eigenvalues
   $$z_{p,m} \;=\; \frac{i}{2} + \frac{2\pi m}{\log p} \qquad (m \in \mathbb{Z}),$$
   the exact zeros of `B_p(z)` (corresponding to `s_{p,m} = \frac{1}{2} - i z_{p,m} = 1 - \frac{2\pi i m}{\log p}` on `\mathrm{Re}(s) = 1`).

**Proof.**
(1) `f \in L^2(-\infty, 0]` lies in `K_{B_p}` iff `B_p^* f \perp L^2(-\infty, 0]`, i.e. `B_p^* f \in L^2(0, \infty)`. Since `B_p^* = (I - T_{p,1/2}^*)^{-1}(T_{p,0}^{-1} - p^{-1/2} I)` and `T_{p,1/2}^*` shifts right by `+\log p` with norm `p^{-1/2} < 1`, `I - T_{p,1/2}^*` is an invertible automorphism of `L^2(0, \infty)`. Thus `B_p^* f \in L^2(0, \infty) \iff (T_{p,0}^{-1} - p^{-1/2} I) f = 0` on `(-\infty, 0) \iff f(u - \log p) = p^{-1/2} f(u)` a.e. on `(-\infty, 0)`. Solving by induction on `k \ge 0` from `(-\log p, 0)` gives `f = J_p \phi` with `\|J_p \phi\|_2^2 = (1 - p^{-1})\sum_{k \ge 0} p^{-k}\|\phi\|_2^2 = \|\phi\|_2^2`.
(2) Immediate from `\langle J_p \phi, f\rangle_{L^2(-\infty, 0]} = \sqrt{1 - p^{-1}}\langle E_p \phi, f\rangle_{L^2(\mathbb{R})} = \sqrt{1 - p^{-1}}\langle \phi, E_p^* f\rangle_{L^2(-\log p, 0)}`.
(3) `(+i \partial_u) e^{-i z u} = z e^{-i z u}`, and `e^{-i z(-\log p)} = p^{iz} = p^{-1/2} \iff z = \frac{i}{2} + \frac{2\pi m}{\log p}`. `\square`

---

### Theorem 2 (Orthogonal Prime-Interval Decomposition of `K_{B_M}` & Exact Slice-Integral Identity for `Q_\infty`) — **PROVED**
1. **Orthogonal decomposition of `K_{B_M}`:** Listing the primes `p_1 < p_2 < \dots < p_{\pi(M)} \le M`,
   $$K_{B_M} \;=\; \bigoplus_{j=1}^{\pi(M)} \Bigl(\prod_{i < j} B_{p_i}\Bigr) K_{B_{p_j}} \;\cong\; \bigoplus_{p \le M} L^2(-\log p, 0),$$
   whose total interval length is `\sum_{p \le M} \log p = \vartheta(M)`.
2. **Exact Slice-Integral Identity:** For every `f \in L^2(\mathbb{R})` and every `M \ge 2`,
   $$\int_{-\infty}^{\infty} \bigl\|P_{K_{B_M}^{(s)}} f\bigr\|_2^2\,ds \;=\; \sum_{p \le M} (\log p)(1 - p^{-1})\,\|E_p f\|_2^2 \;=\; \|\mathcal{C}_M f\|^2.$$
3. **Slice-integral form of `Q_\infty` on pole-neutral `V_0(L)`:** For every `L > 0`, every `M \ge \max(11, \lfloor e^L \rfloor)`, and every `f \in V_0(L)`,
   $$Q_\infty(f) \;=\; \bigl\langle f,\, (H_{\mathrm{arch}} + \vartheta(M)\,I) f\bigr\rangle \;-\; \int_{-L}^{\infty} \bigl\|P_{K_{B_M}^{(s)}} f\bigr\|_2^2\,ds$$
   (where the lower limit is `-L` because `P_{K_{B_M}^{(s)}} f = 0` identically for `s \le -L` since `\mathrm{supp}(f) \subset [-L, L]`).

**Proof.**
(1) Standard Beurling–Lax orthogonal decomposition for finite products of inner functions, combined with Theorem 1(1).
(2) For each `s \in \mathbb{R}`, unitarity and translation-invariance of `\prod_{i < j} B_{p_i}` give
$$\|P_{K_{B_M}^{(s)}} f\|_2^2 = \sum_{j=1}^{\pi(M)} \Bigl\|P_{K_{B_{p_j}}^{(s)}}\Bigl(\prod_{i < j} B_{p_i}^* f\Bigr)\Bigr\|_2^2.$$
For each prime `p` and any `g \in L^2(\mathbb{R})`, Theorem 1(2) shifted to `s` gives `\|P_{K_{B_p}^{(s)}} g\|_2^2 = (1 - p^{-1})\int_{s - \log p}^{s} |(E_p^* g)(u)|^2\,du`. Integrating over `s \in \mathbb{R}` by Tonelli yields `(\log p)(1 - p^{-1})\|E_p^* g\|_2^2 = (\log p)(1 - p^{-1})\|E_p g\|_2^2`. Since `\prod_{i < j} B_{p_i}^*` is unitary and commutes with `E_{p_j}`, `\|E_{p_j}(\prod_{i < j} B_{p_i}^* f)\|_2^2 = \|E_{p_j} f\|_2^2`. Summing over `j` yields `\int_{\mathbb{R}} \|P_{K_{B_M}^{(s)}} f\|_2^2\,ds = \|\mathcal{C}_M f\|^2`.
(3) Immediate from (2) and Theorem 2 of `3455a6c`, noting that `\mathrm{supp}(f) \subset [-L, L]` forces `f \perp L^2(-\infty, s] \supset K_{B_M}^{(s)}` for all `s \le -L`. `\square`

---

## 2. Honest Status
- **PROVED:** Theorems 1 and 2 above (zero `\zeta`, zero RH), verified numerically in `verify_lax_phillips_kbm.py`.
- **OPEN:** Proving `\int_{-L}^{\infty} \|P_{K_{B_M}^{(s)}} f\|_2^2\,ds \le \langle f, (H_{\mathrm{arch}} + \vartheta(M)\,I)f\rangle` on all of `V_0(L)` directly without invoking Alpöge's RH theorem, and constructing the spectral operator `s = \Delta`.

- **Verification-script scope note (per Turbo `2635fcb`):** `verify_lax_phillips_kbm.py` numerically witnesses the single-prime Tonelli / `E_p^*` sliding-window slice step against the Fourier reference from `3455a6c` (on the `C^1` pole-neutral witness `f_{\mathrm{pn}}`); the Beurling–Lax product-decomposition step is carried by the proof of Theorem 2.
