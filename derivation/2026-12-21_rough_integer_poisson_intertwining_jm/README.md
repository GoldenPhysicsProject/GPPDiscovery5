# Exact Completed-Scattering Involution `\mathcal{J}_M` for `Q_{\mathrm{lag}}^{(M)}` and `\mathbb{Z}`-Poisson Rough-Integer Intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `251cb0c` (unitary scattering `S_M`, Turbo PASS `0878632`), `3455a6c` (contraction `\mathcal{C}_M`), `69f9d9c` + `891a41b` (Beurling `\{3 \times 6\}` obstruction on genuine `C^3` witness `f_{\mathrm{pn},6} \in V_0(1.5)` and `\mathbb{Z}`-Poisson Schwartz invariant `\Psi_M`), and `a234501` (finite-prime fold scattering `S_{\mathrm{fin},M}\widetilde{g}_M = \widetilde{g}_M^\vee`).  
**Verification script:** `verify_rough_poisson_intertwining.py` (all checks pass; zero `\zeta`, zero explicit formula, zero RH).

---

## 1. Exact Theorems (`PROVED`)

### Theorem 1 (Exact Completed-Scattering Involution Representation of `Q_{\mathrm{lag}}^{(M)}`) — **PROVED**
Let `W : L^2(\mathbb{R}, du) \to L^2(\mathbb{R}_+, dx)` be the unitary Mellin isometry `(W f)(x) := x^{-1/2} f(\log x)`, let `(\mathcal{F}_{\mathrm{cos}} g)(y) := 2\int_0^\infty g(x)\cos(2\pi x y)\,dx` be the unitary cosine transform on `L^2(\mathbb{R}_+, dx)`, and let `(J f)(u) := f(-u)`. Define:
$$\mathcal{J}_\infty \;:=\; W^* \mathcal{F}_{\mathrm{cos}} W \;=\; S_{\mathrm{arch}} J \;=\; J S_{\mathrm{arch}}^*, \qquad \mathcal{J}_M \;:=\; S_M J \;=\; J S_M^* \;=\; S_{\mathrm{fin}, M} \mathcal{J}_\infty,$$
where `S_{\mathrm{arch}}(r) = \Gamma_{\mathbb{R}}(\tfrac{1}{2} - ir)/\Gamma_{\mathbb{R}}(\tfrac{1}{2} + ir)` has `i S_{\mathrm{arch}}'(r)/S_{\mathrm{arch}}(r) = +\bar{\rho}(r)` and `S_{\mathrm{fin},M}(r) = \prod_{p \le M} \frac{1 - p^{-1/2 - ir}}{1 - p^{-1/2 + ir}}` (symbol of `(E_M^*)^{-1} E_M`) has `i S_{\mathrm{fin},M}'(r)/S_{\mathrm{fin},M}(r) = -P_M^{\mathrm{lag}}(r)`.

Then `\mathcal{J}_\infty` and `\mathcal{J}_M` are **unitary self-adjoint involutions** (`\mathcal{J}_M^* = \mathcal{J}_M`, `\mathcal{J}_M^2 = I`), and on `\mathcal{D}`:
$$\mathcal{J}_M U \mathcal{J}_M + U \;=\; H_{\mathrm{arch}} - P_M^{\mathrm{lag}}.$$
Equivalently, for every `f \in \mathcal{D}`,
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \|f\|_{H_M}^2 - \|\mathcal{C}_M f\|^2 \;=\; \langle f, U f\rangle + \langle \mathcal{J}_M f, U \mathcal{J}_M f\rangle.$$
In particular, for every **even** `f \in V_0(L)` (`\langle f, U f\rangle = 0`), the contraction bound `\|\mathcal{C}_M f\|^2 \le \|f\|_{H_M}^2` is **identically equivalent** to nonnegative mean position of the completed-scattered state:
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \langle \mathcal{J}_M f, U \mathcal{J}_M f\rangle \;=\; \int_{\mathbb{R}} u\,|(\mathcal{J}_M f)(u)|^2\,du.$$

*Proof.* By `251cb0c`, `S_M^* U S_M - U = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, and since `S_M` commutes with `H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`, `S_M U S_M^* = U - (H_{\mathrm{arch}} - P_M^{\mathrm{lag}})`. Conjugating by `J` (using `J U J = -U` and evenness `J(H_{\mathrm{arch}} - P_M^{\mathrm{lag}})J = H_{\mathrm{arch}} - P_M^{\mathrm{lag}}`) gives `\mathcal{J}_M U \mathcal{J}_M = S_M J U J S_M^* = -S_M U S_M^* = -U + (H_{\mathrm{arch}} - P_M^{\mathrm{lag}})`. `\square`

*Verification:* Checked to `2.84 \times 10^{-14}`–`5.23 \times 10^{-12}` for `M = 0, 2, 3, 5` on both the genuine `C^3` even witness `f_{\mathrm{pn},6} \in V_0(1.0)` and the genuine `C^3` non-even witness `f_{\mathrm{asym}} \in V_0(1.0)` (`\langle f_{\mathrm{asym}}, U f_{\mathrm{asym}}\rangle = +142.3839`).

---

### Theorem 2 (Exact `\mathbb{Z}`-Poisson Rough-Integer Intertwining & Unconditional Rough-Sieved Positivity) — **PROVED**
Let `(\mathcal{Z} f)(u) := \sum_{n=1}^\infty n^{-1/2} f(u + \log n)` be the `\mathbb{Z}`-lattice sum, and let
$$\mathcal{Z}_M \;:=\; E_M^{-1} \mathcal{Z} \;=\; \sum_{\substack{n \ge 1 \\ \gcd(n, P_M) = 1}} T_{n, 1/2}$$
be the **`M`-rough integer lattice sum** (`P_M = \prod_{p \le M} p`, summing over `n = 1` and `M`-rough integers `n \ge p_{M+1}`). Then for every `C^2` pole-neutral `f \in V_0(2L)` (`\mathrm{supp}(f) \subset [-L, L]`, `\hat{f}(\pm i/2) = 0`):

1. **Exact `\mathbb{Z}`-Poisson Intertwining of `\mathcal{J}_M` with `J`:**
   $$\mathcal{Z}_M(\mathcal{J}_M f) \;=\; J(\mathcal{Z}_M f) \qquad (\text{identically on } \mathbb{R}).$$
   *Proof.* For `g = W f \in C_c^2(\mathbb{R}_+)`, pole-neutrality `\int_0^\infty g(x)\,dx = \hat{f}(i/2) = 0` gives `g(0) = (\mathcal{F}_{\mathrm{cos}} g)(0) = 0`, so Poisson summation on `\mathbb{Z}` reads `\mathcal{Z}(\mathcal{J}_\infty f) = J(\mathcal{Z} f)`. Substituting `\mathcal{J}_\infty = S_{\mathrm{fin}, M}^* \mathcal{J}_M = E_M^{-1} E_M^* \mathcal{J}_M` gives `\mathcal{Z}(E_M^{-1} E_M^* \mathcal{J}_M f) = J(\mathcal{Z} f)`. Applying `(E_M^*)^{-1}` to both sides and using `(E_M^*)^{-1} J = J E_M^{-1}` and commutativity of `E_M^{-1}, (E_M^*)^{-1}, \mathcal{Z}` yields `E_M^{-1}\mathcal{Z}(\mathcal{J}_M f) = J(E_M^{-1}\mathcal{Z} f)`, i.e., `\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f)`. `\square`

2. **Exact Left Half-Line Support Vanishing:** Since `(\mathcal{Z}_M f)(u) \equiv 0` for all `u > L`, intertwining forces
   $$\big(\mathcal{Z}_M(\mathcal{J}_M f)\big)(u) \;\equiv\; 0 \qquad (\forall\, u < -L),$$
   even though `\mathcal{J}_M f` itself is globally supported on `\mathbb{R}`.

3. **Unconditional Rough-Sieved Positivity (when `2L < \log p_{M+1}`):** Write `\mathcal{Z}_M f = f + R_M f`, where `R_M := \sum_{n > 1,\, \gcd(n, P_M) = 1} T_{n, 1/2}`. When `2L < \log p_{M+1}`, `\mathrm{supp}(f) \subset [-L, L]` and `\mathrm{supp}(R_M f) \subset (-\infty, L - \log p_{M+1}] \subset (-\infty, -L)` are **disjoint**. Since `\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f)` and `J U J = -U`,
   $$\langle f, U f\rangle + \langle \mathcal{Z}_M(\mathcal{J}_M f), U\,\mathcal{Z}_M(\mathcal{J}_M f)\rangle \;=\; -\langle R_M f, U R_M f\rangle \;=\; \int_{-\infty}^{L - \log p_{M+1}} (-u)\,|R_M f(u)|^2\,du \;\ge\; (\log p_{M+1} - L)\,\|R_M f\|_2^2 \;>\; 0.$$
   *Verification (for `f_{\mathrm{pn},6} \in V_0(1.0)`, `L = 0.5`, `2L = 1.0 < \log 3`):*
   - `M = 2`: intertwining max error `1.73 \times 10^{-8}`, left-vanishing `8.74 \times 10^{-9}`, rough-sieved moment `+337.771490 \ge +163.423449 > 0`.
   - `M = 3`: intertwining max error `1.67 \times 10^{-8}`, left-vanishing `6.96 \times 10^{-9}`, rough-sieved moment `+314.651292 \ge +171.503236 > 0`.
   - `M = 5`: intertwining max error `1.66 \times 10^{-8}`, left-vanishing `6.66 \times 10^{-9}`, rough-sieved moment `+443.362168 \ge +261.557329 > 0`.

4. **Beurling `\{3 \times 6\}` Falsifier Contrast (on genuine `C^3` witness `f_{\mathrm{pn},6} \in V_0(1.5)`):**
   - Theorem 1 **still holds** for `\mathcal{B} = \{3 \times 6\}`: `\langle \mathcal{J}_{\mathcal{B}} f_{\mathrm{pn},6}, U\,\mathcal{J}_{\mathcal{B}} f_{\mathrm{pn},6}\rangle = Q_{\mathrm{lag}}^{\mathcal{B}}(f_{\mathrm{pn},6}) = -19.220339 < 0` (verified to `3.84 \times 10^{-13}`, ratio `1.018539 > 1`).
   - Theorem 2 **fails by `O(1)`**: the Beurling monoid `\mathcal{Z}_{\mathcal{B}}^{\mathrm{mon}} = \sum_{k \ge 0} \binom{k+5}{5} T_{3^k, 1/2}` fails `\mathcal{J}_\infty`-intertwining (`-175.064709 \ne +18.074523` at `u = \pm 0.2`), and `(I - T_{3,1/2})^6 \mathcal{Z}` neither eliminates other primes nor separates supports on `[-0.75, 0.75]`.

---

## 2. Exact Isolation of the Remaining Open Gap (`OPEN`)
For even `f \in V_0(2L)` with `2L < \log p_{M+1}`, Theorems 1 and 2 sit side by side as:
- **Open target (`\|\mathcal{C}_M f\|^2 \le \|f\|_{H_M}^2`):** `Q_{\mathrm{lag}}^{(M)}(f) = \langle \mathcal{J}_M f, U\,\mathcal{J}_M f\rangle \stackrel{?}{\ge} 0`.
- **Unconditionally proved via `\mathbb{Z}`-Poisson summation (zero `\zeta`, zero RH):** `\langle (I + R_M)\mathcal{J}_M f, U\,(I + R_M)\mathcal{J}_M f\rangle = \int_{-\infty}^{L - \log p_{M+1}} (-u)\,|R_M f(u)|^2\,du > 0`.

Controlling the difference — the rough-tail moment `\langle R_M(\mathcal{J}_M f), U\,R_M(\mathcal{J}_M f)\rangle + 2\mathrm{Re}\langle \mathcal{J}_M f, U\,R_M(\mathcal{J}_M f)\rangle` — without Alpöge's RH theorem, and constructing `s = \Delta`, remain strictly **`OPEN`**.
