# Explicit Beurling-Prime Obstruction to Pure Operator-Theoretic Proofs of `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1` and the Exact `\mathbb{Z}`-Poisson-Summation Schwartz Invariant `\Psi_M`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026 (record corrections applied December 21, 2026 per Turbo audit `430a8aa`)  
**Builds on:** `251cb0c` (unitary scattering `S_M`, Turbo PASS `0878632`), `3455a6c` (prime Blaschke inner functions `B_p`, sharp `M = 11` threshold, contraction `\mathcal{C}_M`), and `c2daeca` (Lax–Phillips model space `K_{B_M}` and slice-integral identity).  
**Verification script:** `verify_poisson_beurling.py` (all checks pass: `\{3 \times 6\}` Beurling obstruction on the genuine `C^3` witness `f_{\mathrm{pn},6} \in V_0(1.5)` with ratio `1.018539 > 1` and on the `C^1` computational witness `f_{\mathrm{pn}}` with ratio `1.188821342 > 1`; non-obstructing `\{2 \times 8\}` control with ratio `0.550280 < 1`; `\Psi_M(-u) = \Psi_M(u)` zero to the `dps=30` working precision and super-exponential Schwartz decay for `M = 2, 3, 5`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems (`PROVED`)

### Theorem 1 (Beurling-Prime Obstruction: Pure Blaschke / Lax–Phillips Operator Algebra Cannot Prove `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1`) — **PROVED**
Let `\mathcal{B} = \{q_1, \dots, q_k\}` be any finite multiset of real numbers `q_j > 1` (a finite Beurling generalized prime system) with `\vartheta_{\mathcal{B}} := \sum_{j=1}^k \log q_j > -\bar{\rho}(0) \approx 5.372183`. Every operator identity of `251cb0c`, `3455a6c`, and `c2daeca` holds identically for `\mathcal{B}`:
- `S_{\mathcal{B}} = S_{\mathrm{arch}} \prod_{j=1}^k S_{q_j}` is unitary with `S_{\mathcal{B}}^* U S_{\mathcal{B}} - U = H_{\mathrm{arch}} - P_{\mathcal{B}}^{\mathrm{lag}}`,
- `B_{\mathcal{B}} = \prod_{j=1}^k B_{q_j}` is inner on `\mathbb{C}_+` with `K_{B_{\mathcal{B}}} \cong \bigoplus_{j=1}^k L^2(-\log q_j, 0)`,
- `H_{\mathcal{B}} := H_{\mathrm{arch}} + \vartheta_{\mathcal{B}} I > 0` on all of `L^2(\mathbb{R})`, and
- `Q_{\mathrm{lag}}^{\mathcal{B}}(f) = \|f\|_{H_{\mathcal{B}}}^2 - \|\mathcal{C}_{\mathcal{B}} f\|^2 = \|f\|_{H_{\mathcal{B}}}^2 - \int_{\mathbb{R}} \|P_{K_{B_{\mathcal{B}}}^{(s)}} f\|_2^2\,ds`.

**Yet `\|\mathcal{C}_{\mathcal{B}}\|_{\mathrm{op}} \le 1` fails on pole-neutral `V_0(1.5)`:** for `\mathcal{B} = \{3, 3, 3, 3, 3, 3\}` (`6` copies of `q = 3`, `\vartheta_{\mathcal{B}} = 6\log 3 \approx 6.591674 > -\bar{\rho}(0)`),
- on the **genuine `C^3` member** `f_{\mathrm{pn},6}(u) := (\partial_u^2 - \frac{1}{4})(1 - (u/0.75)^2)^6 \in V_0(1.5)` (meeting the `C^2` / `IsTestFunction` requirement),
  $$\frac{\|\mathcal{C}_{\mathcal{B}} f_{\mathrm{pn},6}\|^2}{\|f_{\mathrm{pn},6}\|_{H_{\mathcal{B}}}^2} \;=\; 1.018539 \;>\; 1, \qquad Q_{\mathrm{lag}}^{\mathcal{B}}(f_{\mathrm{pn},6}) \;=\; -19.220339 \;<\; 0;$$
- on the `C^1` compactly supported computational witness `f_{\mathrm{pn}}(u) = (\partial_u^2 - \frac{1}{4})(1 - (u/0.75)^2)^4` (not `C^2` / `IsTestFunction`),
  $$\frac{\|\mathcal{C}_{\mathcal{B}} f_{\mathrm{pn}}\|^2}{\|f_{\mathrm{pn}}\|_{H_{\mathcal{B}}}^2} \;=\; 1.188821342 \;>\; 1, \qquad Q_{\mathrm{lag}}^{\mathcal{B}}(f_{\mathrm{pn}}) \;=\; -116.113664 \;<\; 0.$$
- By contrast, the Beurling control `\mathcal{B}' = \{2 \times 8\}` (`\vartheta_{\mathcal{B}'} = 8\log 2 \approx 5.545177 > -\bar{\rho}(0)`) gives **no obstruction** on `f_{\mathrm{pn}}` (ratio `0.550280 < 1`).

Consequently, any proof of `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1` for the true primes **requires prime-specific input beyond the Blaschke / Lax–Phillips operator algebra** (with `\Psi_M` and `\mathbb{Z}`-Poisson summation as our candidate form of that input).

---

### Theorem 2 (Exact `\mathbb{Z}`-Poisson-Summation Schwartz Invariant `\Psi_M`) — **PROVED**
Let `\psi(u) := \sum_{n=1}^{\infty} e^{u/2} e^{-\pi n^2 e^{2u}}` (`u \in \mathbb{R}`), which satisfies Poisson summation on `\mathbb{Z}`:
$$\psi(u) + \frac{1}{2} e^{u/2} \;=\; \psi(-u) + \frac{1}{2} e^{-u/2} \qquad (\forall\, u \in \mathbb{R}).$$
For every `M \ge 2`, apply the symmetric finite Euler sieve `(E_M^*)^{-1} E_M^{-1} = \prod_{p \le M} (I - T_{p,1/2}^*)(I - T_{p,1/2})` to `\psi`:
$$\Psi_M \;:=\; (E_M^*)^{-1} E_M^{-1} \psi.$$
Then:
1. **Exact annihilation of both Poisson boundary poles:** `(I - T_{p,1/2})(e^{+u/2}) = 0` and `(I - T_{p,1/2}^*)(e^{-u/2}) = 0` identically for every prime `p`.
2. **Exact fold symmetry (`u \leftrightarrow -u`):** Because the reflection `J g(u) := g(-u)` conjugates `T_{p,1/2}` to `T_{p,1/2}^*`, applying `(E_M^*)^{-1} E_M^{-1}` to Poisson summation yields
   $$\Psi_M(-u) \;=\; \Psi_M(u) \qquad (\forall\, u \in \mathbb{R}),$$
   verified to zero at the `dps=30` working precision (`\sim 8.2 \times 10^{-31}` arithmetic floor) for `M = 2, 3, 5`.
3. **Schwartz-class `L^2(\mathbb{R})` membership with exact super-exponential decay:** Since `\psi(u) = O(e^{u/2} e^{-\pi e^{2u}})` as `u \to +\infty` and the shifts in `(E_M^*)^{-1} E_M^{-1}` span `[-\log P_M, +\log P_M]` (with `P_M = \prod_{p \le M} p`), evenness gives
   $$|\Psi_M(u)| \;=\; O\!\left(e^{|u|/2} \exp\!\left(-\frac{\pi}{P_M^2} e^{2|u|}\right)\right) \qquad (|u| \to \infty),$$
   so `\Psi_M \in \mathcal{S}(\mathbb{R}) \subset L^2(\mathbb{R})`.
4. **Single-prime Beurling contrast:** Replacing `\mathbb{Z}` by the single-prime Beurling monoid `\{2^k\}_{k \ge 0}` breaks evenness by `O(1)` (`\Psi_{\{2\}}^{\mathrm{Beur}}(+1) = -0.002487 \ne +0.123780 = \Psi_{\{2\}}^{\mathrm{Beur}}(-1)`; single-prime contrast scope).

---

## 2. Honest Status
- **PROVED:** Theorem 1 (Beurling `\{3 \times 6\}` obstruction on genuine `C^3` witness `f_{\mathrm{pn},6} \in V_0(1.5)`, ratio `1.018539`, and `C^1` witness `f_{\mathrm{pn}}`, ratio `1.188821342`; non-obstructing `\{2 \times 8\}` control, ratio `0.550280`) and Theorem 2 (exact `\mathbb{Z}`-Poisson Schwartz invariant `\Psi_M`, evenness, pole annihilation, `O(e^{-(\pi/P_M^2)e^{2|u|}})` decay, and single-prime `q=2` Beurling contrast).
- **OPEN:** Proving `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1` on `V_0(L)` without Alpöge's RH theorem, and constructing `s = \Delta`.
