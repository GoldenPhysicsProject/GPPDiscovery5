# Threshold-Crossing Failure Past `2L = \log p_{M+1}`, Support-Separated Beurling Falsifier, and Complement-Lock Decomposition of the Rough-Tail Moment Difference

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `687c340` + cleanup `8b01733` (completed-scattering involution `\mathcal{J}_M` and `\mathbb{Z}`-Poisson rough-integer intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`) and Turbo's audit `5ddf6ca` (three suggested falsifiers).  
**Verification script:** `verify_threshold_and_falsifiers.py` (all checks pass with zero warnings; zero `\zeta`, zero explicit formula, zero RH).

---

## 1. Threshold-Crossing Falsifier: `Q_{\mathrm{lag}}^{(M)} \ge 0` Fails for Real Primes Past `2L = \log p_{M+1}` (`PROVED` / `NUMERICAL`)

On `V_0(2L)` (`\mathrm{supp}(f) \subset [-L, L]`, `\hat{f}(\pm i/2) = 0`), the support-separation threshold of Theorem 2 (`687c340`) is `L_{\mathrm{crit}}(M) := \tfrac{1}{2}\log p_{M+1}`. Widening `L` past `L_{\mathrm{crit}}(M)` on the genuine `C^3` pole-neutral even witness `f_{\mathrm{pn},6}(u; L) = (\partial_u^2 - \tfrac{1}{4})(1 - (u/L)^2)_+^6 \in \mathcal{D} \cap V_0(2L)` establishes:

1. **Exact failure of `Q_{\mathrm{lag}}^{(M)} \ge 0` for finite `M` on real primes (`PROVED` by explicit counterexample, verified to `10^{-14}`):**
   - **`M = 2` (`p_{\mathrm{next}} = 3`, `L_{\mathrm{crit}} = 0.5493`):**
     - `L = 1.50` (`2L / \log 3 = 2.731`): `Q_{\mathrm{lag}}^{(2)}(f_{\mathrm{pn},6}) = -3.064271 < 0` (spectral vs FFT diff `8.5 \times 10^{-14}`), while `Z_{\mathrm{mom}} := -\langle \mathcal{Z}_2 f, U \mathcal{Z}_2 f\rangle = +0.2996 > 0` is still positive.
     - `L = 1.80` (`2L / \log 3 = 3.277`): `Q_{\mathrm{lag}}^{(2)} = -4.8002 < 0`, and `Z_{\mathrm{mom}} = -0.7506 < 0` turns negative second, driven by the negative overlap term `-2\langle f, U R_2 f\rangle = -1.7461` overpowering `-\langle R_2 f, U R_2 f\rangle = +0.9955`.
     - `L = 2.20` (`2L / \log 3 = 4.005`): `Q_{\mathrm{lag}}^{(2)} = -4.9514 < 0`, `Z_{\mathrm{mom}} = -0.8130 < 0`.
   - **`M = 3` (`p_{\mathrm{next}} = 5`, `L_{\mathrm{crit}} = 0.8047`):**
     - `L = 2.20` (`2L / \log 5 = 2.734`): `Q_{\mathrm{lag}}^{(3)}(f_{\mathrm{pn},6}) = -0.2551 < 0` (diff `1.5 \times 10^{-14}`), while `Z_{\mathrm{mom}} = +1.1655 > 0`.

2. **Sampled break order as `L` widens past `L_{\mathrm{crit}}(M)` (`NUMERICAL`):**
   (i) support separation breaks at `L = L_{\mathrm{crit}} = \tfrac{1}{2}\log p_{M+1}` (with an intermediate positive window where `Q_{\mathrm{lag}}^{(M)} > 0` past `L_{\mathrm{crit}}`, e.g. `+9.2669` at `M=2, L=0.80` and `+4.0670` at `L=1.20`); (ii) at the sampled grid points, **`Q_{\mathrm{lag}}^{(M)}` turns negative first** (crossing in `(1.20, 1.50]` for `M = 2` while `Z_{\mathrm{mom}} > 0` at `1.50`); (iii) **`Z_{\mathrm{mom}}` turns negative second** (by `L = 1.80` for `M = 2`).

3. **Structural diagnosis (`DIAGNOSIS` / `NUMERICAL`):** Because `\bar{\rho}(0) = \psi(1/4) - \log\pi \approx -5.3722 < 0`, `H_{\mathrm{arch}}(f)` can be negative on wide low-frequency witnesses (`H_{\mathrm{arch}} = -13.539388` at `L = 1.50`); in the full Weil form, primes `p \in (M, e^{2L}]` supply positive compensation `-P_p^{\mathrm{lag}}(f) > 0` (at `L = 1.50`, including all primes `p \le 19 < e^{3.0}` restores `Q_{\mathrm{lag}}^{(19)} = +0.000023 > 0`, confirming the dropped primes account for the entire compensation to five decimals). Thus `2L = \log p_{M+1}` is the exact threshold for support separation and for `Q_{\mathrm{lag}}^{(M)} = W_{\mathrm{Weil}}` on `V_0(2L)` (not where positivity itself first fails).

---

## 2. Support-Separated Beurling Falsifier: Poisson Intertwining Is Strictly Load-Bearing (`PROVED` / `NUMERICAL`)

On the genuine `C^3` pole-neutral even witness `f_{\mathrm{pn},6}(\cdot; 0.75) \in V_0(1.5)` (`L = 0.75`), pair the Beurling finite primes `\mathcal{B} = \{3 \times 6\}` with the rough-integer operator `R_3 = \sum_{n > 1,\, \gcd(n, 6) = 1} T_{n, 1/2}` (next prime `5`):

- **Support separation holds identically:** `2L = 1.50 < \log 5 = 1.6094`, so `\mathrm{supp}(f) \cap \mathrm{supp}(R_3 f) = \emptyset` (overlap `0.0 \times 10^0`).
- **Rough-sieved RHS positivity holds unconditionally:** `-\langle \mathcal{Z}_3 f, U \mathcal{Z}_3 f\rangle = -\langle R_3 f, U R_3 f\rangle = +45.504549 \ge (\log 5 - L)\|R_3 f\|_2^2 = +22.119858 > 0`.
- **Yet `Q_{\mathrm{lag}}^{\mathcal{B}}` fails:** `\langle \mathcal{J}_{\mathcal{B}} f, U \mathcal{J}_{\mathcal{B}} f\rangle = Q_{\mathrm{lag}}^{\mathcal{B}}(f) = -19.220339 < 0` (spectral diff `5.0 \times 10^{-13}`).
- **Direct `u`-space Poisson intertwining fails by `O(1)`:** evaluating `\mathcal{Z}_3(\mathcal{J}_{\mathcal{B}} f)` directly as the rough sum (over `n \le 5000`, `\gcd(n, 6) = 1`) against `J(\mathcal{Z}_3 f)` on `[-5, 5]` gives `\max |\mathcal{Z}_3(\mathcal{J}_{\mathcal{B}} f) - J(\mathcal{Z}_3 f)| = 46.115329`, and left half-line vanishing on `u < -0.75` fails with the same `46.115329` peak.

This confirms that support separation alone does not control `Q_{\mathrm{lag}}`: `\mathbb{Z}`-Poisson intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M` is the load-bearing bridge linking `\mathcal{J}_M f` to the positive rough-sieved RHS.

---

## 3. Exact Complement-Lock Identity & Rough-Tail Moment Sign Structure (`PROVED LEMMA` / `NUMERICAL`)

### Lemma (Exact Complement-Lock Identity) — **PROVED LEMMA**
For any `f \in \mathcal{D} \cap V_0(2L)`, let
$$W_M(L) \;:=\; \bigcup_{\substack{n \ge 1 \\ \gcd(n, P_M) = 1}} [\log n - L,\, \log n + L].$$
Then `\mathrm{supp}(J \mathcal{Z}_M f) \subset W_M(L)`, and its complement `\mathbb{R} \setminus W_M(L)` contains both `(-\infty, -L)` and (when `2L < \log p_{M+1}`) the dead zone `(L, \log p_{M+1} - L)`. By Theorem 2 (`\mathcal{Z}_M(\mathcal{J}_M f) = J(\mathcal{Z}_M f)`),
$$R_M(\mathcal{J}_M f)(u) \;=\; -(\mathcal{J}_M f)(u) \qquad (\forall\, u \notin W_M(L)).$$
In particular, splitting `T_{\mathrm{self}}^{(M)} := \langle R_M(\mathcal{J}_M f), U R_M(\mathcal{J}_M f)\rangle`, `T_{\mathrm{cross}}^{(M)} := 2\mathrm{Re}\langle \mathcal{J}_M f, U R_M(\mathcal{J}_M f)\rangle`, and `\Delta_M := Z_{\mathrm{mom}} - Q_{\mathrm{lag}}^{(M)} = T_{\mathrm{self}}^{(M)} + T_{\mathrm{cross}}^{(M)}` at `u = -L` gives the **exact left-half-line lock**:
$$T_{\mathrm{self}}^{(M)}\big|_{u < -L} = Q_{\mathrm{lag}}^{(M)}\big|_{u < -L} < 0, \qquad T_{\mathrm{cross}}^{(M)}\big|_{u < -L} = -2\,Q_{\mathrm{lag}}^{(M)}\big|_{u < -L} > 0, \qquad \Delta_M\big|_{u < -L} = -Q_{\mathrm{lag}}^{(M)}\big|_{u < -L} > 0.$$

### Sign Structure Across `M = 2, 3, 5, 7, 11` and Four Even `C^3` Pole-Neutral Witnesses (`NUMERICAL`)
Tested on `f_{\mathrm{pn},6}(a=0.5)`, `f_{\mathrm{pn},6}(a=0.75)`, two-bump `f_{\mathrm{2bump}}(a=0.5)`, and oscillatory `f_{\mathrm{osc},15}(a=0.5)` (19 of 20 pairs are in the `2L < \log p_{M+1}` regime; `f_{\mathrm{pn},6}(a=0.75)` at `M = 2` has `2L = 1.50 > \log 3`, where the `u < -L` lock still holds while the dead zone does not; integrals of `\mathcal{Z}_M f` truncated at `u = -11.0`, where `O(e^{3u/2})` decay makes tail error `< 10^{-6}`). Direct `u`-space rough-sum evaluation of `R_M(\mathcal{J}_M f)` on the true primes (`M = 3, a = 0.5`) independently confirms `R_3(\mathcal{J}_3 f)(u) + (\mathcal{J}_3 f)(u) = 0` on `u < -0.5` and on the dead zone `(0.5, \log 5 - 0.5)` to `< 10^{-6}`:
- **`T_{\mathrm{self}}^{(M)}` has NO fixed sign:** e.g. on `f_{\mathrm{2bump}}`, `+2065.45` (`M=2`) to `-2450.73` (`M=7`); on `f_{\mathrm{osc},15}`, `+712.17` (`M=2`) to `-2382.82` (`M=11`).
- **`\Delta_M = Z_{\mathrm{mom}} - Q_{\mathrm{lag}}^{(M)}` has NO fixed sign:** on `f_{\mathrm{2bump}}` at `M=7`, `\Delta_7 = -502.27 < 0` (so `Q_{\mathrm{lag}}^{(7)} = 27053.85 > Z_{\mathrm{mom}} = 26551.59 > 0`).
- **`T_{\mathrm{cross}}^{(M)}|_{u \ge -L}` oscillates in sign** (e.g. `-31.88` at `M=3`, `+6.54` at `M=5`, `-65.58` at `M=7` on `f_{\mathrm{pn},6}(a=0.5)`), while **total `T_{\mathrm{cross}}^{(M)}` stayed strictly positive on all 20 tested `(\text{witness}, M)` pairs** (note: this is an observation on those 20 witnesses, not a general property — see `derivation/2026-12-21_mobius_left_tail_transfer_and_tcross_falsifier/` for explicit in-regime counterexamples with `T_{\mathrm{cross}}^{(M)} < 0`).
- **Direction of the remaining open bound (`OPEN`):** Because `Q_{\mathrm{lag}}^{(M)} = Z_{\mathrm{mom}} - \Delta_M = Z_{\mathrm{mom}} - (T_{\mathrm{self}}^{(M)} + T_{\mathrm{cross}}^{(M)})`, positivity of `T_{\mathrm{cross}}^{(M)}` works *against* the naive lower bound; closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem requires an **upper** bound `\Delta_M \le Z_{\mathrm{mom}}`, equivalently `\int_{-\infty}^{-L}(-u)|(\mathcal{J}_M f)(u)|^2\,du \le \int_{-L}^\infty u|(\mathcal{J}_M f)(u)|^2\,du`. Constructing that bound (and `s = \Delta`) remains strictly **`OPEN`**.
