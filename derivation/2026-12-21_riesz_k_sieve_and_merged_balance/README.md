# General Riesz-k Möbius–Log-Moment Sieve & Merged Riesz-1 / Cayley-Log L₁ Balance

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `c4f2092` (audited PASS by Turbo on PR #11 `7936472265`: `c_M(N; X)` vanishing moments & fixed-cutoff `M_M^{(Y)}(I+R_M) = I + E_M^{(Y)}`), `d5b663c` (number-wavefunction Gram & Cayley-log `L_1` balance), and `250e898` (Riesz-1 Möbius–von Mangoldt left-tail identity).  
**Verification script:** `verify_riesz_k_and_merged_balance.py` (log in `verify_riesz_k_and_merged_balance.log`; exit code 0, all algebraic laws, Riesz-2 pointwise checks, merged-balance checks, and Beurling falsifier pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Theorem 1 (General Riesz-`k` Möbius–Log-Moment Sieve, `k \ge 1`) — **PROVED**
Let `M \ge 0`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L > L`, and `f \in \mathcal{D} \cap V_0(2L)` (even or non-even), with `\psi := \mathcal{J}_M f`. For any integer `k \ge 1` and `X > 1`, define the Riesz-`k` Möbius tail kernel
$$\tilde{c}_M^{(k)}(N; X) := \sum_{\substack{d \mid N \\ d < X}} \mu(d)\,\left(\log \frac{X}{d}\right)^k \qquad (N \ge 1,\; \gcd(N, P_M) = 1).$$
Then:
1. **Exact integral representation against `c_M`:**
   $$\tilde{c}_M^{(k)}(N; X) \;=\; k \int_1^X c_M(N; t)\,\left(\log \frac{X}{t}\right)^{k-1}\,\frac{dt}{t} \qquad (k \ge 1,\; X > 1).$$
2. **Exact `\omega(N) > k` annihilation & radical collapse for all `X \ge \mathrm{rad}(N)`:** For every `N \ge 2` and every `X \ge \mathrm{rad}(N)`:
   - If `\omega(N) > k`: **`\tilde{c}_M^{(k)}(N; X) = 0` identically** (every composite with more than `k` distinct prime factors is annihilated, both in the bulk `1 < N < X` and in the non-squarefree right tail `\mathrm{rad}(N) \le X \le N`).
   - If `\omega(N) = k`: `\tilde{c}_M^{(k)}(N; X)` is **constant in `X`**, equal to
     $$\tilde{c}_M^{(k)}(N; X) \;=\; k!\,\prod_{p \mid N} \log p.$$
   - If `1 \le \omega(N) \le k`: `\tilde{c}_M^{(k)}(N; X)` is an exact polynomial of degree `k - \omega(N)` in `\log X`:
     $$\tilde{c}_M^{(k)}(N; X) \;=\; \sum_{j = \omega(N)}^{k} \binom{k}{j} (\log X)^{k - j}\,\Lambda_j^{\mathrm{sqf}}(N), \qquad \Lambda_j^{\mathrm{sqf}}(N) := (-1)^j \sum_{d \mid N} \mu(d)\,(\log d)^j = \left.\frac{d^j}{ds^j}\prod_{p \mid N}(1 - p^{-s})\right|_{s=0}.$$
3. **Exact fixed-cutoff Riesz-`k` operator identity (generalizing `c4f2092` Theorem 2(3)):** For every fixed `Y > 1`, `M_M^{(Y, k)} := \sum_{1 \le d < Y,\, \gcd(d, P_M) = 1} \mu(d)\,(\log(Y/d))^k\, T_{d, 1/2}` satisfies
   $$M_M^{(Y, k)}(I + R_M) \;=\; (\log Y)^k\, I \;+\; \sum_{\substack{1 < N < Y \\ \gcd(N, P_M) = 1 \\ \omega(N) \le k}} \tilde{c}_M^{(k)}(N; Y)\, T_{N, 1/2} \;+\; E_M^{(Y, k)}, \qquad E_M^{(Y, k)} := \sum_{\substack{N \ge Y \\ \gcd(N, P_M) = 1}} \tilde{c}_M^{(k)}(N; Y)\, T_{N, 1/2}.$$
4. **Exact Riesz-`k` left-tail identity on `(-\infty, L_1)`:** Evaluating (3) at `Y(u) := e^{L_1 - u}` and applying it to `(I + R_M)\psi = Jf + J R_M f` (where `(M_M^{(Y(u), k)} J R_M f)(u) = 0` identically on `u < L_1` by `250e898` Theorem 1) gives, for all `u < L_1`:
   $$(L_1 - u)^k\,\psi(u) \;+\; \sum_{\substack{1 < N < e^{L_1 - u} \\ \gcd(N, P_M) = 1 \\ \omega(N) \le k}} \tilde{c}_M^{(k)}\!\big(N;\, e^{L_1 - u}\big)\, N^{-1/2}\,\psi(u + \log N) \;=\; (\tilde{A}_M^{(k)} f)(u) \;-\; (\tilde{B}_M^{(k)} \psi^{(>)})(u).$$

*Proof.* (1) Differentiating `\tilde{c}_M^{(k)}(N; X)` in `\log X` gives `k\,\tilde{c}_M^{(k-1)}(N; X)` with `\tilde{c}_M^{(0)} = c_M` and boundary value `0` at `X = 1^+`; integrating `k` times yields (1). (2) For `X \ge \mathrm{rad}(N)`, every squarefree divisor `d \mid N` satisfies `d \le \mathrm{rad}(N) \le X`, so the sum runs over all `d \mid N`. Expanding `(\log X - \log d)^k = \sum_{j=0}^k \binom{k}{j} (\log X)^{k-j} (-1)^j (\log d)^j` and using `\sum_{d \mid N} \mu(d) d^{-s} = \prod_{p \mid N}(1 - p^{-s}) = s^{\omega(N)}\prod_{p \mid N} \log p + O(s^{\omega(N)+1})\,` gives `\Lambda_j^{\mathrm{sqf}}(N) = 0` for `0 \le j < \omega(N)` and `\Lambda_{\omega(N)}^{\mathrm{sqf}}(N) = \omega(N)!\prod_{p \mid N}\log p`. (3)–(4) Multiply `M_M^{(Y, k)}` by `I + R_M` and evaluate at `Y = e^{L_1 - u}` using `\mathrm{supp}(J R_M f) \subset [L_1, \infty)`. `\square`

---

## Theorem 2 (Exact Merged Riesz-1 / Cayley-Log `L_1` Balance Identity) — **PROVED**
Under the hypotheses of Theorem 1, substituting the `k = 1` Riesz-1 `U`-moment pairing (`250e898` Theorem 2(3)),
$$T_- := \langle \psi_-,\; U\psi_-\rangle \;=\; L_1\|\psi_-\|_2^2 \;+\; P_\Lambda \;-\; P_{A_1} \;+\; P_{B_1},$$
into the Cayley-log `L_1` balance identity (`d5b663c` Theorem 2) eliminates `T_-` completely and yields the exact identity:
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{L_1\|\psi_-\|_2^2}_{> 0} \;+\; \underbrace{T_K}_{\ge 0} \;+\; T_{\mathrm{mid}} \;+\; T_{\mathrm{cay}} \;+\; P_\Lambda \;-\; P_{A_1} \;+\; P_{B_1} \;+\; \mathrm{Re}\langle R_M f,\; R_M(U f)\rangle,$$
where `P_\Lambda := \mathrm{Re}\langle \psi_-, \Lambda_M^{<}\psi\rangle`, `P_{A_1} := \mathrm{Re}\langle \psi_-, \tilde{A}_M^{(1)} f\rangle`, and `P_{B_1} := \mathrm{Re}\langle \psi_-, \tilde{B}_M^{(1)}\psi^{(>)}\rangle`.

### Quantitative Structural Finding (Truncated-Window Witness Scope `u \in (-3.5, -L)` — **VERIFIED**; full-window PNT-renormalized balance in `../2026-12-22_full_window_riesz1_renormalized_balance/`)
Across all 6 real-prime in-regime witnesses (`M = 2, 3, 5`; smooth, oscillatory `\omega = 30, 60`, and non-even `f_{\mathrm{mixed}}`, `U_{\mathrm{grid}} = 48.0`, `v_{\max} = 9.5`, truncated window `u \in (-3.5, -L)` with the omitted tail carried in `tail_rem = T_-^{\mathrm{full}} - T_-^{\mathrm{trunc}}`):
- **Razor-thin smooth witnesses (`M = 3, f_{\mathrm{pn},6}` with `Q_{\mathrm{lag}} = +0.1029`; `M = 5, f_{\mathrm{pn},6}` with `Q_{\mathrm{lag}} = +0.2808`):** `L_1\|\psi_-\|_2^2 - P_{A_1}` nearly cancels (`+16.74 - 19.62 = -2.88` on `M=3`; `+5.92 - 5.50 = +0.41` on `M=5`), `P_{B_1}` is small (`+2.66` and `-0.78`), and the **pure prime-power von Mangoldt shift `P_\Lambda`** (`-36.35` on `M=3`, `-11.29` on `M=5`) carries the bulk of the negative weight directly against `T_{\mathrm{cay}}` (`+44.31` and `+15.55`).
- **Oscillatory witnesses (`M = 2, \omega = 60` and `M = 3, \omega = 30`):** `T_{\mathrm{cay}}` (`+2.82 \times 10^6`, `+2.40 \times 10^5`) dominates `P_{B_1}` (`-7.36 \times 10^4`, `-1.51 \times 10^4`) by `38.3\times` and `15.8\times`, while `T_K` (`+1.09 \times 10^6`, `+3.25 \times 10^4`) exceeds `|P_{B_1}|` by `14.8\times` (`M=2, \omega=60`) and `2.15\times` (`M=3, \omega=30`); `P_{A_1}` and `P_\Lambda` are smaller still.

---

## Numerical Verification & Falsifier Summary (`verify_riesz_k_and_merged_balance.log`)
- **Theorem 1 algebraic laws (`k = 1..4`, `N \le 400`):** `max_int = 2.27e-13`, `max_vanish(\omega > k, 782 cases) = 5.64e-14`, `max_const(\omega = k, 798 cases) = 8.24e-13`, `max_poly(\omega < k, 1612 cases) = 2.73e-12`.
- **Theorem 1 Riesz-2 (`k = 2`) pointwise identity on `(-3.5, -L)`:** `rel_r2 = 1.81e-05` to `4.39e-04` across all 6 real-prime witnesses.
- **Theorem 2 merged Riesz-1 / Cayley-log `L_1` balance:** `rel_r1 = 2.90e-08` to `3.68e-05`, `rel_merge = 3.77e-08` to `4.73e-05` across all 6 real-prime witnesses.
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` + `R_3`, `a = 0.75`):** fails at `O(1)` on both Theorem 1 (`rel_r2 = 0.874`) and Theorem 2 (`rel_r1 = 0.987`, `rel_merge = 0.349`, `Q_{\mathrm{cay}} = -29.58`).

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
