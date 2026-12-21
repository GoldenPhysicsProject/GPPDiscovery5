# Exact Completed-Scattering Involution `\mathcal{J}_M` for `Q_{\mathrm{lag}}^{(M)}` and `\mathbb{Z}`-Poisson Rough-Integer Intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `251cb0c` (unitary scattering `S_M`, Turbo PASS `0878632`), `3455a6c` (contraction `\mathcal{C}_M`), `69f9d9c` + `891a41b` (Beurling `\{3 \times 6\}` obstruction on genuine `C^3` witness `f_{\mathrm{pn},6} \in V_0(1.5)` and `\mathbb{Z}`-Poisson Schwartz invariant `\Psi_M`), and `a234501` (finite-prime fold scattering `S_{\mathrm{fin},M}\widetilde{g}_M = \widetilde{g}_M^\vee`).  
**Verification script:** `verify_rough_poisson_intertwining.py` (all checks pass; zero `\zeta`, zero explicit formula, zero RH).

**Conventions:** Throughout this note, `V_0(2L) := \{f \in L^2(\mathbb{R}, du) : \mathrm{supp}(f) \subset [-L, L],\, \hat{f}(\pm i/2) = 0\}` denotes pole-neutral functions supported in `[-L, L]` (total width `2L`), and `\mathcal{D} := \{f \in C_c^3(\mathbb{R}) : \hat{f}(\pm i/2) = 0\}` denotes the `C^3` pole-neutral core. The witness `f_{\mathrm{pn},6}(u; a) := (\partial_u^2 - \tfrac{1}{4})(1 - (u/a)^2)_+^6 \in \mathcal{D} \cap V_0(2a)` is the same `C^3` formula evaluated at half-width `a = 0.5` (`V_0(1.0)`) or `a = 0.75` (`V_0(1.5)`).

---

## 1. Exact Theorems (`PROVED`)

### Theorem 1 (Exact Completed-Scattering Involution Representation of `Q_{\mathrm{lag}}^{(M)}`) — **PROVED**
Let `W : L^2(\mathbb{R}, du) \to L^2(\mathbb{R}_+, dx)` be the unitary Mellin isometry `(W f)(x) := x^{-1/2} f(\log x)`, let `(\mathcal{F}_{\mathrm{cos}} g)(y) := 2\int_0^\infty g(x)\cos(2\pi x y)\,dx` be the unitary cosine transform on `L^2(\mathbb{R}_+, dx)`, and let `(J f)(u) := f(-u)`. Define:
$$\mathcal{J}_\infty \;:=\; W^* \mathcal{F}_{\mathrm{cos}} W \;=\; S_{\mathrm{arch}} J \;=\; J S_{\mathrm{arch}}^*, \qquad \mathcal{J}_M \;:=\; S_M J \;=\; J S_M^* \;=\; S_{\mathrm{fin}, M} \mathcal{J}_\infty,$$
where `S_{\mathrm{arch}}(r) = \Gamma_{\mathbb{R}}(\tfrac{1}{2} - ir)/\Gamma_{\mathbb{R}}(\tfrac{1}{2} + ir)` has `i S_{\mathrm{arch}}'(r)/S_{\mathrm{arch}}(r) = +\bar{\rho}(r)` and `S_{\mathrm{fin},M}(r) = \prod_{p \le M} \frac{1 - p^{-1/2 - ir}}{1 - p^{-1/2 + ir}}` (symbol of `(E_M^*)^{-1} E_M`) has `i S_{\mathrm{fin},M}'(r)/S_{\mathrm{fin},M}(r) = -P_M^{\mathrm{lag}}(r)`.

Then `\mathcal{J}_\infty` and `\mathcal{J}_M` are **unitary self-adjoint involutions** (`\mathcal{J}_M^* = \mathcal{J}_M`, `\mathcal{J}_M^2 = I`), `\mathcal{J}_M(\mathcal{D}) \subset \mathrm{Dom}(U)`, and for every `f \in \mathcal{D}` and every `M \ge 0`:
$$\mathcal{J}_M U \mathcal{J}_M f + U f \;=\; (H_{\mathrm{arch}} - P_M^{\mathrm{lag}}) f,$$
hence
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \langle f, (H_{\mathrm{arch}} - P_M^{\mathrm{lag}}) f\rangle \;=\; \langle f, U f\rangle + \langle \mathcal{J}_M f, U \mathcal{J}_M f\rangle.$$
When `M \ge 11` (so `\theta_M > -\bar{\rho}(0)` and `H_M = H_{\mathrm{arch}} + \theta_M I > 0` defines a genuine norm `\|\cdot\|_{H_M}`), `Q_{\mathrm{lag}}^{(M)}(f) = \|f\|_{H_M}^2 - \|\mathcal{C}_M f\|^2`; for all `M \ge 0` the algebraic identity `Q_{\mathrm{lag}}^{(M)}(f) = \langle f, U f\rangle + \langle \mathcal{J}_M f, U \mathcal{J}_M f\rangle` holds unconditionally. In particular, for every **even** `f \in \mathcal{D} \cap V_0(2L)` (`\langle f, U f\rangle = 0`), nonnegativity `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` (and for `M \ge 11`, the contraction bound `\|\mathcal{C}_M f\|^2 \le \|f\|_{H_M}^2`) is **identically equivalent** to nonnegative mean position of the completed-scattered state:
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \langle \mathcal{J}_M f, U \mathcal{J}_M f\rangle \;=\; \int_{\mathbb{R}} u\,|(\mathcal{J}_M f)(u)|^2\,du.$$

*Proof.* For `f \in \mathcal{D} \subset C_c^3(\mathbb{R})`, `\hat{f}(r) = O((1 + |r|)^{-3})` and `\hat{f}'(r) = O((1 + |r|)^{-3})`, while `|S_M'(r)| = |\bar{\rho}(r) - P_M^{\mathrm{lag}}(r)| = O(\log(2 + |r|))`; thus `(S_M(r)\hat{f}(-r))' \in L^2(\mathbb{R})`, giving `\mathcal{J}_M f \in \mathrm{Dom}(U)` (and `f \in \mathrm{Dom}(U)` trivially by compact support). By `251cb0c`, `S_M^* U S_M - U = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}` on `\mathcal{D}`, and since `S_M` commutes with `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, `S_M U S_M^* = U - (H_{\mathrm{arch}} - P_M^{\mathrm{lag}})`. Conjugating by `J` (using `J U J = -U` and evenness `J(H_{\mathrm{arch}} - P_M^{\mathrm{lag}})J = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`) gives `\mathcal{J}_M U \mathcal{J}_M = S_M J U J S_M^* = -S_M U S_M^* = -U + (H_{\mathrm{arch}} - P_M^{\mathrm{lag}})`. `\square`

*Verification:* Checked to `2.84 \times 10^{-14}`–`5.23 \times 10^{-12}` for `M = 0, 2, 3, 5` on `f_{\mathrm{pn},6}(\cdot; 0.5) \in V_0(1.0)` (even), `f_{\mathrm{asym}} \in V_0(1.0)` (non-even, `\langle f_{\mathrm{asym}}, U f_{\mathrm{asym}}\rangle = +142.3839`), and the wider even witness `f_{\mathrm{pn},6}(\cdot; 0.75) \in V_0(1.5)` where `2a = 1.5 > \log 3` genuinely separates `M = 0` (`+8.288429`), `M = 2` (`+4.634549`), and `M = 3, 5` (`+0.049754`, max diff `8.63 	imes 10^{-12}`).

---

### Theorem 2 (Exact `\mathbb{Z}`-Poisson Rough-Integer Intertwining & Unconditional Rough-Sieved Positivity) — **PROVED**
Let `(\mathcal{Z} f)(u) := \sum_{n=1}^\infty n^{-1/2} f(u + \log n)` be the `\mathbb{Z}`-lattice sum, and let
$$\mathcal{Z}_M \;:=\; E_M^{-1} \mathcal{Z} \;=\; \sum_{\substack{n \ge 1 \\ \gcd(n, P_M) = 1}} T_{n, 1/2}$$
be the **`M`-rough integer lattice sum** (`P_M = \prod_{p \le M} p`, summing over `n = 1` and `M`-rough integers `n \ge p_{M+1}`). Then for every `f \in \mathcal{D} \cap V_0(2L)` (`C^3`, `\mathrm{supp}(f) \subset [-L, L]`, `\hat{f}(\pm i/2) = 0`):

1. **Convergence & Domain Regularity:**
   - **Absolute convergence of `\mathcal{Z}_M(\mathcal{J}_M f)`:** Shifting the inverse Fourier contour of `(\mathcal{J}_M f)(u) = \frac{1}{2\pi}\int_{\mathbb{R}} S_{\mathrm{fin},M}(r) S_{\mathrm{arch}}(r) \hat{f}(-r) e^{iru}\,dr` upward into `\mathrm{Im}\, r = 3/2` crosses no poles of `S_{\mathrm{fin},M}(r)` (all poles lie at `\mathrm{Im}\, r = -1/2`), no poles of `S_{\mathrm{arch}}(r)` (all poles lie at `\mathrm{Im}\, r \le -1/2`), and no poles of entire `\hat{f}(-r)` (with `|\hat{f}(-r)| = O((1 + |r|)^{-3})` on horizontal strips against `|S_{\mathrm{arch}}(r)| \asymp |r|^{3/2}` on `\mathrm{Im}\,r = 3/2`, so the shifted integrand is `O((1 + |r|)^{-3/2}) \in L^1(\mathbb{R})`), giving `|(\mathcal{J}_M f)(u)| = O(e^{-3u/2})` as `u \to +\infty`. Hence `\sum_{\gcd(n, P_M)=1} n^{-1/2} (\mathcal{J}_M f)(u + \log n)` converges absolutely like `\sum n^{-2}`.
   - **`\mathcal{Z}_M f \in \mathrm{Dom}(U)` and finite moment:** For `g = W f \in C_c^2(\mathbb{R}_+)`, pole-neutrality `\int_0^\infty g(x)\,dx = \hat{f}(i/2) = 0` and Euler–Maclaurin summation give `(\mathcal{Z} f)(u) = e^{u/2}\sum_{n=1}^\infty g(n e^u) = e^{-u/2}(\int_0^\infty g + O(e^{2u})) = O(e^{3u/2})` as `u \to -\infty`. Applying the finite linear combination of shifts `E_M^{-1}` preserves `O(e^{3u/2})` as `u \to -\infty` (while `(\mathcal{Z}_M f)(u) \equiv 0` for `u > L`), so `\mathcal{Z}_M f \in \mathrm{Dom}(U)` and `\langle \mathcal{Z}_M f, U \mathcal{Z}_M f\rangle` is finite; by intertwining below, `\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f) \in \mathrm{Dom}(U)` as well.

2. **Exact `\mathbb{Z}`-Poisson Intertwining of `\mathcal{J}_M` with `J`:**
   $$\mathcal{Z}_M(\mathcal{J}_M f) \;=\; J(\mathcal{Z}_M f) \qquad (\text{identically on } \mathbb{R}).$$
   *Proof.* For `g = W f \in C_c^2(\mathbb{R}_+)`, pole-neutrality `\int_0^\infty g(x)\,dx = \hat{f}(i/2) = 0` gives `g(0) = (\mathcal{F}_{\mathrm{cos}} g)(0) = 0`, so Poisson summation on `\mathbb{Z}` reads `\mathcal{Z}(\mathcal{J}_\infty f) = J(\mathcal{Z} f)` (the `k=0` term vanishes by support and the pole term `-e^{u/2}\int_0^\infty g` vanishes by pole-neutrality). Substituting `\mathcal{J}_\infty = S_{\mathrm{fin}, M}^* \mathcal{J}_M = E_M^{-1} E_M^* \mathcal{J}_M` gives `\mathcal{Z}(E_M^{-1} E_M^* \mathcal{J}_M f) = J(\mathcal{Z} f)`. Applying `(E_M^*)^{-1}` to both sides and using `(E_M^*)^{-1} J = J E_M^{-1}` and commutativity of `E_M^{-1}, (E_M^*)^{-1}, \mathcal{Z}` yields `E_M^{-1}\mathcal{Z}(\mathcal{J}_M f) = J(E_M^{-1}\mathcal{Z} f)`, i.e., `\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f)`. `\square`

3. **Exact Left Half-Line Support Vanishing:** Since `(\mathcal{Z}_M f)(u) \equiv 0` for all `u > L`, intertwining forces
   $$\big(\mathcal{Z}_M(\mathcal{J}_M f)\big)(u) \;\equiv\; 0 \qquad (\forall\, u < -L),$$
   even though `\mathcal{J}_M f` itself is globally supported on `\mathbb{R}`.

4. **Unconditional Rough-Sieved Positivity (when `f \neq 0` and `2L < \log p_{M+1}`):** Write `\mathcal{Z}_M f = f + R_M f`, where `R_M := \sum_{n > 1,\, \gcd(n, P_M) = 1} T_{n, 1/2}`. When `2L < \log p_{M+1}`, `\mathrm{supp}(f) \subset [-L, L]` and `\mathrm{supp}(R_M f) \subset (-\infty, L - \log p_{M+1}] \subset (-\infty, -L)` are **disjoint**. For `f \neq 0`, let `L^* := \max\mathrm{supp}(f) \le L`; then `R_M f \neq 0` because the top `M`-rough shift `n = p_{M+1}` is uncancelled on the top slice near `L^* - \log p_{M+1}` (every larger `M`-rough integer `n' > p_{M+1}` has `\max\mathrm{supp}(T_{n',1/2}f) = L^* - \log n' < L^* - \log p_{M+1}`). Since `\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f)` and `J U J = -U`,
   $$\langle f, U f\rangle + \langle \mathcal{Z}_M(\mathcal{J}_M f), U\,\mathcal{Z}_M(\mathcal{J}_M f)\rangle \;=\; -\langle R_M f, U R_M f\rangle \;=\; \int_{-\infty}^{L - \log p_{M+1}} (-u)\,|R_M f(u)|^2\,du \;\ge\; (\log p_{M+1} - L)\,\|R_M f\|_2^2 \;>\; 0.$$
   *Verification (for `f_{\mathrm{pn},6}(\cdot; 0.5) \in V_0(1.0)`, `L = 0.5`, `2L = 1.0 < \log 3`; LHS evaluated via the algebraic reduction `(E_M^*)^{-1}\mathcal{Z}\mathcal{J}_\infty`, positivity integral truncated at `u = -6`):*
   - `M = 2`: intertwining max error `1.73 \times 10^{-8}`, left-vanishing `8.74 \times 10^{-9}`, rough-sieved moment `+337.771490 \ge +163.423449 > 0`.
   - `M = 3`: intertwining max error `1.67 \times 10^{-8}`, left-vanishing `6.96 \times 10^{-9}`, rough-sieved moment `+314.651292 \ge +171.503236 > 0`.
   - `M = 5`: intertwining max error `1.66 \times 10^{-8}`, left-vanishing `6.66 \times 10^{-9}`, rough-sieved moment `+443.362168 \ge +261.557329 > 0`.

5. **Beurling `\{3 \times 6\}` Falsifier Contrast (at computed scope):**
   - Theorem 1 **still holds** for `\mathcal{B} = \{3 \times 6\}` on `f_{\mathrm{pn},6}(\cdot; 0.75) \in V_0(1.5)`: `\langle \mathcal{J}_{\mathcal{B}} f_{\mathrm{pn},6}, U\,\mathcal{J}_{\mathcal{B}} f_{\mathrm{pn},6}\rangle = Q_{\mathrm{lag}}^{\mathcal{B}}(f_{\mathrm{pn},6}) = -19.220339 < 0` (verified to `3.84 \times 10^{-13}`, ratio `1.018539 > 1`).
   - Theorem 2 **fails by `O(1)`**: on `f_{\mathrm{pn},6}(\cdot; 0.5) \in V_0(1.0)`, the Beurling monoid sum `\mathcal{Z}_{\mathcal{B}}^{\mathrm{mon}} = \sum_{k \ge 0} \binom{k+5}{5} T_{3^k, 1/2}` fails `\mathcal{J}_\infty`-intertwining (`-175.064709 \ne +18.074523` at `u = \pm 0.2`). (See `derivation/2026-12-21_threshold_beurling_rough_tail_falsifiers/` for the direct `u`-space `\mathcal{Z}_3(\mathcal{J}_{\mathcal{B}} f)` vs `J(\mathcal{Z}_3 f)` falsifier on `f_{\mathrm{pn},6}(\cdot; 0.75) \in V_0(1.5)` with support separation intact.)

---

## 2. Exact Isolation of the Remaining Open Gap (`OPEN`)
For nonzero even `f \in \mathcal{D} \cap V_0(2L)` with `2L < \log p_{M+1}`, Theorems 1 and 2 sit side by side as:
- **Open target (`Q_{\mathrm{lag}}^{(M)}(f) \ge 0`, and for `M \ge 11`, `\|\mathcal{C}_M f\|^2 \le \|f\|_{H_M}^2`):** `Q_{\mathrm{lag}}^{(M)}(f) = \langle \mathcal{J}_M f, U\,\mathcal{J}_M f\rangle \stackrel{?}{\ge} 0`.
- **Unconditionally proved via `\mathbb{Z}`-Poisson summation (zero `\zeta`, zero RH):** `\langle (I + R_M)\mathcal{J}_M f, U\,(I + R_M)\mathcal{J}_M f\rangle = \int_{-\infty}^{L - \log p_{M+1}} (-u)\,|R_M f(u)|^2\,du > 0`.

Controlling the difference — the rough-tail moment `\Delta_M(f) = \langle R_M(\mathcal{J}_M f), U\,R_M(\mathcal{J}_M f)\rangle + 2\mathrm{Re}\langle \mathcal{J}_M f, U\,R_M(\mathcal{J}_M f)\rangle` — without Alpöge's RH theorem, and constructing `s = \Delta`, remain strictly **`OPEN`**.
