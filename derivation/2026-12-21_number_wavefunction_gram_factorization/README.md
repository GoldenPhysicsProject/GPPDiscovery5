# Number-Wavefunction Gram Factorization & Exact Cayley-Log Balance Identity

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `30f1fff` + `8ab03b8` (exact `L_1 = \log p_{M+1} - L` rough-tail balance identities) and `89ef562` (co-anchoring rigidity, Theorem 3 spectral-measure-class obstruction on `L^2(\mathbb{R}, du)`).  
**Verification script:** `verify_number_wavefunction_gram.py` (log in `verify_number_wavefunction_gram.log`; all checks and falsifiers pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Setup: The Number-Wavefunction Space `\mathcal{H}_{\mathbb{N}_M}^{(N)}`
Let `\mathbb{N}_M := \{n \ge 1 : \gcd(n, P_M) = 1\}` be the multiplicative monoid of `M`-rough integers, and for `N \ge p_{M+1}` define the truncated number-wavefunction Hilbert space
$$\mathcal{H}_{\mathbb{N}_M}^{(N)} := \ell^2\!\big(\mathbb{N}_M \cap [2, N]\big), \qquad H_{\mathrm{num}} |n\rangle := (\log n)\,|n\rangle, \qquad |\mathbf{1}_N\rangle := \sum_{\substack{2 \le n \le N \\ n \in \mathbb{N}_M}} |n\rangle.$$
For any `f \in \mathcal{D} \cap V_0(2L)` with `2L < \log p_{M+1}`, the real-line shifts `J T_{n,1/2} f(u) = n^{-1/2} f(\log n - u)` define the **real-line overlap Gram matrix** on `\mathcal{H}_{\mathbb{N}_M}^{(N)}`:
$$G_{n, m}(f) := \langle T_{n,1/2} f,\; T_{m,1/2} f\rangle_{L^2(\mathbb{R})} = (nm)^{-1/2}\,\Phi_f\!\left(\log \frac{m}{n}\right), \qquad \Phi_f(\tau) := \int_{\mathbb{R}} \overline{f(u)}\, f(u + \tau)\, du.$$
Because `\mathrm{supp}(f) \subset [-L, L]`, `G(f)` is positive semidefinite and band-limited to `|\log(m/n)| < 2L`, with `n = 1` strictly decoupled from `n \ge p_{M+1}` when `2L < \log p_{M+1}`.

---

## Theorem 1 (Exact Number-Wavefunction Gram & Anticommutator Representation) — **PROVED**
For every `M \ge 0`, `N \ge p_{M+1}`, and every `f \in \mathcal{D} \cap V_0(2L)` (even or non-even), with `(R_M^{(N)} f)(u) := \sum_{2 \le n \le N,\, n \in \mathbb{N}_M} n^{-1/2} f(u + \log n)`:
1. **Gram norm:** `\|R_M^{(N)} f\|_2^2 = \langle \mathbf{1}_N,\; G(f)\, \mathbf{1}_N\rangle_{\ell^2(\mathbb{N}_M)} \ge 0`.
2. **Exact anticommutator `U`-moment:**
   $$\langle J R_M^{(N)} f,\; U J R_M^{(N)} f\rangle \;=\; \left\langle \mathbf{1}_N,\; \tfrac{1}{2}\{H_{\mathrm{num}},\, G(f)\}\, \mathbf{1}_N\right\rangle_{\ell^2(\mathbb{N}_M)} \;-\; \mathrm{Re}\langle R_M^{(N)} f,\; R_M^{(N)}(U f)\rangle,$$
   and passing to `N \to \infty` (for `f \in \mathcal{D}`):
   $$\langle J R_M f,\; U J R_M f\rangle \;=\; \mathrm{Re}\langle J R_M^{\log} f,\; J R_M f\rangle \;-\; \mathrm{Re}\langle R_M f,\; R_M(U f)\rangle.$$
3. **Even-witness vanishing:** For every real even (or Hermitian-even `Jf = \bar{f}`) `f`, `\mathrm{Re}\langle R_M^{(N)} f, R_M^{(N)}(Uf)\rangle = 0` identically for every `N` and in the `N \to \infty` limit, so
   $$\langle J R_M f,\; U J R_M f\rangle \;=\; \mathrm{Re}\langle J R_M^{\log} f,\; J R_M f\rangle.$$
4. **Double-commutator split & indefinite sign (negative finding):**
   $$\tfrac{1}{2}\{H_{\mathrm{num}},\, G(f)\} \;=\; H_{\mathrm{num}}^{1/2}\, G(f)\, H_{\mathrm{num}}^{1/2} \;+\; \tfrac{1}{2}\big[H_{\mathrm{num}}^{1/2},\; [H_{\mathrm{num}}^{1/2},\, G(f)]\big].$$
   While `H_{\mathrm{num}}^{1/2} G(f) H_{\mathrm{num}}^{1/2} \ge 0` is manifestly positive semidefinite, the double-commutator defect `\langle \mathbf{1}_N, \tfrac{1}{2}[H_{\mathrm{num}}^{1/2}, [H_{\mathrm{num}}^{1/2}, G(f)]] \mathbf{1}_N\rangle` is **indefinite in sign** (negative on `M = 2, 3` `f_{\mathrm{pn},6}`: `-0.0783`, `-0.4007`; positive on `M = 3, \omega = 30`: `+77.5693`), so `E_{\mathrm{ac}}` does not satisfy a one-sided bound against `E_{\mathrm{psd}}`.

*Proof.* Using `J U J = -U` and `[U, R_M^{(N)}] = -R_M^{(N), \log}` gives
$$\langle J R_M^{(N)} f, U J R_M^{(N)} f\rangle = -\langle R_M^{(N)} f, U R_M^{(N)} f\rangle = \langle R_M^{(N)} f, R_M^{(N),\log} f\rangle - \langle R_M^{(N)} f, R_M^{(N)}(Uf)\rangle.$$
Taking real parts yields (2), since `\mathrm{Re}\langle R_M^{(N)} f, R_M^{(N),\log} f\rangle = \sum_{n,m} \frac{\log n + \log m}{2} G_{n,m}(f) = \langle \mathbf{1}_N, \frac{1}{2}\{H_{\mathrm{num}}, G(f)\} \mathbf{1}_N\rangle`. For real even `f`, substituting `u \mapsto -u - \log(nm)` shows `2\langle T_{n,1/2} f, T_{m,1/2}(Uf)\rangle = (\log m - \log n) G_{n,m}(f)`, which is antisymmetric in `(n, m)` and sums to `0`, proving (3). The operator identity `\frac{1}{2}(A^2 B + B A^2) = A B A + \frac{1}{2}[A, [A, B]]` with `A = H_{\mathrm{num}}^{1/2}` and `B = G(f)` gives (4). `\square`

---

## Theorem 2 (Exact Cayley-Log Form of the `L_1` Balance Identity & Necessity of `T_K`) — **PROVED**
Under the hypotheses of `30f1fff` (`2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L > L`, `f \in \mathcal{D} \cap V_0(2L)`, even or non-even), let `K_M := P_{[L_1,\infty)} R_M P_{[L_1,\infty)}` so that `(I + K_M)\psi^{(>)} = J R_M f` on `[L_1, \infty)`. Substituting Theorem 1(2) into Theorem 2 of `30f1fff` yields:
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{\langle \psi_-,\; U\psi_-\rangle}_{T_- \le 0} \;+\; \underbrace{\langle P_{[-L, L_1)} R_M \psi^{(>)},\; U P_{[-L, L_1)} R_M \psi^{(>)}\rangle}_{T_{\mathrm{mid}}} \;+\; \underbrace{\langle K_M \psi^{(>)},\; U K_M \psi^{(>)}\rangle}_{T_K \ge 0} \;+\; \underbrace{\mathrm{Re}\langle J R_M^{\log} f,\; (I - K_M)\psi^{(>)}\rangle}_{T_{\mathrm{cay}}} \;+\; \mathrm{Re}\langle R_M f,\; R_M(U f)\rangle.$$

*Proof.* From Theorem 2 of `30f1fff` and Theorem 1(2),
$$2\,\mathrm{Re}\langle J R_M^{\log} f, \psi^{(>)}\rangle - \langle J R_M f, U J R_M f\rangle = \mathrm{Re}\langle J R_M^{\log} f,\, 2\psi^{(>)} - J R_M f\rangle + \mathrm{Re}\langle R_M f, R_M(Uf)\rangle.$$
Since `J R_M f = (I + K_M)\psi^{(>)}` on `[L_1, \infty)`, `2\psi^{(>)} - J R_M f = (I - K_M)\psi^{(>)}`. Splitting `P_{[-L,\infty)} = P_{[-L, L_1)} + P_{[L_1,\infty)}` gives the stated identity. `\square`

### Negative Structural Finding (`PROVED` by in-regime witness)
- On the real-prime witness **`M = 3, L = 0.75, f_{\mathrm{pn},6}`** (`2L = 1.50 < \log 5`), **`T_- + T_{\mathrm{cay}} = -44.4764 + 44.3108 = -0.1655 < 0`**, while `Q_{\mathrm{lag}}^{(3)}(f) = +0.0498 > 0` (`+0.0751` on `[-10.5, 10.5]`) is rescued strictly by the positive rough-tail self-energy **`T_K = +0.2300`** (plus `T_{\mathrm{mid}} = +0.0132`).
- Likewise on `M = 3` non-even `f_{\mathrm{mixed}}`: `T_- + T_{\mathrm{cay}} = -0.7663 < 0`, rescued by `T_K + \mathrm{Re}\langle R_3 f, R_3(Uf)\rangle`.
- **Consequence:** Any proof of `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` via the `L_1` balance identity **cannot** drop `T_K = \langle K_M \psi^{(>)}, U K_M \psi^{(>)}\rangle`; the right-tail rough-shift self-energy is strictly required to keep `Q_{\mathrm{lag}}^{(M)} > 0`.

---

## Numerical Verification & Falsifiers (`verify_number_wavefunction_gram.log`)
- **Finite-`N` Gram checks (`N = 60`, `M = 2, 3`; `f_{\mathrm{pn},6}`, `f_{\mathrm{mixed}}`, `f_{\cos, 30}`):** `min_eig(G) > 0`, `rel_norm = 1.19e-16` to `2.98e-16`, `rel_U = 1.68e-16` to `3.92e-16`, `odd = 0` to `3.07e-13` on even witnesses, and indefinite double-commutator defect (`-0.0783`, `-0.4007` vs `+77.5693`).
- **7 real-prime Cayley-log witnesses (`M = 2, 3, 5`):** `rel_U = 1.56e-16` to `3.92e-16`; `rec = 1.35e-06` to `4.17e-04`; `T_- + T_{\mathrm{cay}} < 0` on `M = 3` `f_{\mathrm{pn},6}` and `f_{\mathrm{mixed}}`, rescued by `T_K > 0`.
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` + `R_3`, `a = 0.75`, `U_{\mathrm{grid}} = 48.0`):** `rel_U = 1.56e-16` (Theorem 1 is a pure `R_3`/`f` identity), `Q_{\mathrm{lag}}^{\mathcal{B}} = -19.2203`, Cayley-log balance fails with `rec = 0.982` (`O(1)`), and `T_- + T_{\mathrm{cay}} = -74.1548` (reconstructed RHS `-39.31 < 0`).

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
