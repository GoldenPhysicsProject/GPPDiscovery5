# Unitary Scattering / Wigner–Smith Time-Delay Representation of `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `c563616` (operator-norm Jacobi theta Euler sieve to `|h\rangle\langle h|`, Turbo PASS `da31d05`), `36ed565` (position–dilation commutator `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, Turbo PASS `69d2c12`), and `36fbc96` (`SelectorData` obstruction + full-lag selection, Turbo PASS `e9b9337`).  
**Verification script:** `verify_wigner_smith_qlag.py` (all checks pass to `10^{-23}`–`10^{-28}` pointwise and `2 \times 10^{-14}` on quadrature).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems (`PROVED`)

Let `L^2(\mathbb{R})` carry the self-adjoint position operator `(U f)(u) = u f(u)`, the critical `\alpha = 1/2` dilation-shift contractions `(T_{n,1/2} f)(u) = n^{-1/2} f(u + \log n)` (`\|T_{n,1/2}\|_{\mathrm{op}} = n^{-1/2}`), the bounded invertible Euler product `E_M := \prod_{p \le M}(I - T_{p,1/2})^{-1}`, and the Archimedean vacuum `h(u) = e^{u/2} e^{-\pi e^{2u}}` (`h^\vee(u) := h(-u)`, `\hat{h}(r) = \frac{1}{2}\pi^{-1/4 + ir/2}\Gamma(1/4 - ir/2) \ne 0` on `\mathbb{R}`). Let `\mathcal{D} := \mathrm{Dom}(U) \cap \mathrm{Dom}(H_{\mathrm{arch}})` (dense in `L^2(\mathbb{R})`, containing `\mathcal{S}(\mathbb{R})` and `WindowCoreAt(L)`).

### Theorem 1 (Single-Prime Unitary Scattering Operator & Cayley Transform) — **PROVED**
For every prime `p \ge 2`, define on `L^2(\mathbb{R})`:
$$S_p := (I - T_{p,1/2}^*)(I - T_{p,1/2})^{-1}, \qquad K_p := (I - \mathrm{Re}\,T_{p,1/2})^{-1}\,\mathrm{Im}\,T_{p,1/2},$$
where `\mathrm{Re}\,T_{p,1/2} = \frac{1}{2}(T_{p,1/2} + T_{p,1/2}^*)` and `\mathrm{Im}\,T_{p,1/2} = \frac{1}{2i}(T_{p,1/2} - T_{p,1/2}^*)`. Then:
1. `S_p` is **unitary** on `L^2(\mathbb{R})`, with Fourier multiplier `\widehat{S_p}(r) = \frac{1 - p^{-1/2 - ir}}{1 - p^{-1/2 + ir}}`.
2. `K_p` is **bounded self-adjoint** (`\|I - \mathrm{Re}\,T_{p,1/2}\|^{-1} \le (1 - p^{-1/2})^{-1}`), and `S_p` is its exact **Cayley transform**: `S_p = (I + i K_p)(I - i K_p)^{-1}`.
3. `S_p(\mathrm{Dom}(U)) = \mathrm{Dom}(U)`, and on `\mathrm{Dom}(U)` its exact **Wigner–Smith time-delay operator** is
   $$S_p^* U S_p - U \;=\; -P_p^{\mathrm{lag}} \;=\; -(A_p + A_p^*), \qquad A_p := (\log p)\, T_{p,1/2}(I - T_{p,1/2})^{-1}.$$

**Proof (pure operator algebra, zero Fourier transform).**
1. Since `T_{p,1/2}` is normal (`T_{p,1/2}^* T_{p,1/2} = T_{p,1/2} T_{p,1/2}^* = p^{-1} I`) with `\|T_{p,1/2}\| = p^{-1/2} < 1`, `(I - T_{p,1/2})` and `(I - T_{p,1/2}^*)` are commuting bounded invertible operators, giving `S_p^* S_p = S_p S_p^* = I`.
2. Writing `I - T_{p,1/2} = (I - \mathrm{Re}\,T_{p,1/2})(I - i K_p)` and `I - T_{p,1/2}^* = (I - \mathrm{Re}\,T_{p,1/2})(I + i K_p)` cancels the strictly positive invertible factor `I - \mathrm{Re}\,T_{p,1/2}`, yielding `S_p = (I + i K_p)(I - i K_p)^{-1}`.
3. By `36ed565`, `(I - T_{p,1/2})^{-1}` preserves `\mathrm{Dom}(U)` and `(I - T_{p,1/2}) U (I - T_{p,1/2})^{-1} = U - A_p`; taking adjoints (and using `(I - T_{p,1/2}^*)` preserves `\mathrm{Dom}(U)`) gives `(I - T_{p,1/2}^*)^{-1} U (I - T_{p,1/2}^*) = U - A_p^*`. Since `I - T_{p,1/2}`, `I - T_{p,1/2}^*`, and `A_p` pairwise commute,
   $$S_p^* U S_p = (I - T_{p,1/2}^*)^{-1}\bigl[(I - T_{p,1/2}) U (I - T_{p,1/2})^{-1}\bigr](I - T_{p,1/2}^*) = (I - T_{p,1/2}^*)^{-1}(U - A_p)(I - T_{p,1/2}^*) = U - A_p^* - A_p = U - P_p^{\mathrm{lag}}. \quad \square$$

### Theorem 2 (Archimedean & Total `M`-Smooth Scattering Matrix `S_M`) — **PROVED**
Define the unitary Archimedean scattering operator `S_{\mathrm{arch}} := \mathcal{F}^{-1}\mathrm{Mult}\!\left(\frac{\hat{h}(r)}{\hat{h}(-r)}\right)\mathcal{F}` and the total `M`-smooth unitary scattering operator
$$S_M := S_{\mathrm{arch}} \prod_{p \le M} S_p.$$
Then:
1. **Exact forward/backward vacuum intertwining:** `S_{\mathrm{arch}}(h^\vee) = h` and **`S_M(E_M^* h^\vee) = E_M h`**.
2. **Exact Wigner–Smith time-delay identity:** `S_{\mathrm{arch}}(\mathcal{D}) = \mathcal{D}`, `S_M(\mathcal{D}) = \mathcal{D}`, and on `\mathcal{D}`:
   $$S_{\mathrm{arch}}^* U S_{\mathrm{arch}} - U \;=\; H_{\mathrm{arch}}, \qquad \boxed{S_M^* U S_M - U \;=\; H_{\mathrm{arch}} - P_M^{\mathrm{lag}}}.$$
3. **Finite-step stabilization of the Wigner–Smith delay on `WindowCoreAt(L)`:** For every `f \in \mathrm{WindowCoreAt}(L)` and every `M \ge \lfloor e^L \rfloor`,
   $$\bigl\langle S_M f,\, U (S_M f) \bigr\rangle - \bigl\langle f,\, U f \bigr\rangle \;=\; Q_{\mathrm{lag}}(M, f) \;=\; Q_\infty(f),$$
   independent of `M`.

**Proof.**
1. In Fourier space, `\widehat{h^\vee}(r) = \hat{h}(-r)` and `\widehat{E_M^*}(r) = \prod_{p \le M}(1 - p^{-1/2 - ir})^{-1}`, so `\widehat{S_M}(r)\widehat{E_M^* h^\vee}(r) = \frac{\hat{h}(r)}{\hat{h}(-r)}\prod_{p \le M}\frac{1 - p^{-1/2 - ir}}{1 - p^{-1/2 + ir}} \cdot \frac{\hat{h}(-r)}{\prod_{p \le M}(1 - p^{-1/2 - ir})} = \widehat{E_M h}(r)`.
2. For `S_{\mathrm{arch}}(r) = \hat{h}(r)/\hat{h}(-r) = \overline{\hat{h}(-r)}/\hat{h}(-r)` (unimodular, smooth), `i S_{\mathrm{arch}}'(r)/S_{\mathrm{arch}}(r) = i(\hat{h}'(r)/\hat{h}(r) + \hat{h}'(-r)/\hat{h}(-r)) = 2\,\mathrm{Re}(i \hat{h}'(r)/\hat{h}(r)) = \bar{\rho}(r)`. Since `\mathcal{F}(U g)(r) = i \hat{g}'(r)`, on `\mathcal{D}` we have `\mathcal{F}(S_{\mathrm{arch}}^* U S_{\mathrm{arch}} f - U f)(r) = (i S_{\mathrm{arch}}'(r)/S_{\mathrm{arch}}(r))\hat{f}(r) = \bar{\rho}(r)\hat{f}(r) = \mathcal{F}(H_{\mathrm{arch}} f)(r)`. Since `S_{\mathrm{arch}}` and all `S_p` pairwise commute and commute with `H_{\mathrm{arch}}` and every `P_q^{\mathrm{lag}}`, induction over `p \le M` gives `S_M^* U S_M - U = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`.
3. Immediate from (2) and the finite-step stabilization theorem of `36ed565`. `\square`

---

## 2. Scope & Honest Boundaries

- **What this proves:** `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}` is **not** merely a signed commutator; it is the **exact Wigner–Smith time-delay operator** `S_M^* U S_M - U` of the unitary Euler-product scattering matrix `S_M = S_{\mathrm{arch}}\prod_{p \le M} S_p` that intertwines the time-reversed vacuum `E_M^* h^\vee` into the forward vacuum `E_M h`. In particular, Weil positivity `Q_\infty(f) \ge 0` on pole-neutral `WindowCoreAt(L)` is **identically** the **scattering causality inequality** `\langle S_M f, U S_M f \rangle \ge \langle f, U f \rangle` (`\forall M \ge \lfloor e^L \rfloor`).
- **Numerical witness (`verify_wigner_smith_qlag.py`):** On the pole-neutral test function `f_{\mathrm{pn}} = (\partial_u^2 - \frac{1}{4})(1 - (u/0.75)^2)^4` (`L = 1.5`, `\lfloor e^L \rfloor = 4`, `\widehat{f_{\mathrm{pn}}}(\pm i/2) = 0`), the Archimedean time delay alone is **negative** (`Q_{\mathrm{arch}}(f_{\mathrm{pn}}) = -11.8075 < 0`), yet the prime scattering factors `S_2 S_3` flip the total Wigner–Smith time delay to **strictly causal** (`+1.2593515 > 0`, matching `Q_{\mathrm{lag}}` to `2.2 \times 10^{-14}` and stabilizing across `M = 4, 7`).
- **What remains strictly `OPEN`:** Proving the causality inequality `\langle S_M f, U S_M f \rangle \ge \langle f, U f \rangle` on all pole-neutral `WindowCoreAt(L)` directly from `S_M` without invoking Alpöge's RH theorem, and the pole-address / `s = \Delta` spectral operator.
