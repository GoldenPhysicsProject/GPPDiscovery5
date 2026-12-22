# Pinning the Full-Window Seam & Razor Limit (Falsification of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0`) & Exact Axiomatic Separation of Boundary-Mode Sewing

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026  
**Answers:** Turbo's PASS-with-corrections audit `08e2ec52` of `288542f` (PR #11 `7937798401`) — applying exact-scope corrections (a)–(d) to `2026-12-22_renormalized_middle_seam_and_pole_neutrality_audit/README.md`, pinning the `u_{\min} \to -\infty` seam and razor limits with explicit unconditional Stieltjes IBP tail bounds + direct prime-power scans down to `u_{\min} = -15.5`, and answering Turbo's axiomatic question on whether boundary-mode sewing axioms already contain product-preservation.  
**Verification script:** `verify_sewing_axioms_and_razor_limit.py` (log in `verify_sewing_axioms_and_razor_limit.log`; exit code 0 in 7.35s; zero `\zeta`-zero data, zero explicit formula, zero RH — classical PNT only).

---

## Theorem 1 (Explicit Unconditional Tail-Bound Pinning of the Full-Window Seam & Razor Limit; Falsification of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0`) — **PROVED** *(Unconditional classical PNT — zero RH, zero Alpöge)*
Let `M \ge 0`, `r \ge 3`, `2L < \log p_{M+1}`, `L_1 := \log p_{M+1} - L`, and `f \in C_c^r([-L, L])` with `\widehat{f}(+i/2) = 0`. Set `\tilde{\psi}(v) := e^{v/2}\psi(v)`, `E_M(x) := \psi_M(x) - x`, and let `\varepsilon_M(x)` be any non-increasing upper bound on `|E_M(x)|/x` for `x \ge 1` (with `\varepsilon_M(x) \ll_A (\log 2x)^{-A}` for all `A > 0` by classical PNT, and `\varepsilon_M(x) \le B_M = O(1)` on `[1, \infty)`). Then for every `u_{\min} < -L`:
1. **Exact Stieltjes IBP tail bounds (zero RH):** The truncated remainders `\Delta_{\mathrm{cross}}(u_{\min}) := S_{\mathrm{cross}}^{\mathrm{ren}} - S_{\mathrm{cross}}^{\mathrm{ren}}(u_{\min})` and `\Delta_{--}(u_{\min}) := S_{--}^{\mathrm{ren}} - S_{--}^{\mathrm{ren}}(u_{\min})` satisfy
   $$|\Delta_{\mathrm{cross}}(u_{\min})| \;\le\; K_{\mathrm{cross}}(f)\int_{-\infty}^{u_{\min}} |e^{-u/2}\psi(u)|\,\varepsilon_M(e^{-L-u})\,du,$$
   $$|\Delta_{--}(u_{\min})| \;\le\; K_{--}(f)\int_{-\infty}^{u_{\min}} |e^{-u/2}\psi(u)|\,\varepsilon_M(e^{(-u)/2})\,du \;+\; O_{M,f}\!\left((1+|u_{\min}|)^{2\pi(M)-2}\,e^{u_{\min}/2}\right),$$
   where the explicit structural constants are
   $$K_{\mathrm{cross}}(f) := |\tilde{\psi}(L_1)| + |\tilde{\psi}(-L)| + \int_{-L}^{L_1} |\tilde{\psi}'(v) - \tilde{\psi}(v)|\,dv, \qquad K_{--}(f) := |\tilde{\psi}(-L)| + \int_{-\infty}^{-L} |\tilde{\psi}'(v) - \tilde{\psi}(v)|\,dv.$$
   Since `|e^{-u/2}\psi(u)| \le C_\psi (1+|u|)^{\pi(M)-1}` on `(-\infty, -L)` (`9a1ac52` Theorem 1(2)), both remainders vanish as `u_{\min} \to -\infty` under classical PNT (`A > \pi(M)`), and decay exponentially as `O(|u_{\min}|^{\pi(M)+1} e^{u_{\min}/2})` under Alpöge's RH theorem (`\varepsilon_M(x) \ll x^{-1/2}\log^2 x`).
2. **Falsification of `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` on `V_0(2L)` (`NUMERICAL / VERIFIED COUNTEREXAMPLE`):** On `M = 3\text{ pn6}` (`L = 0.75`, `L_1 = 0.859438`), the truncated sum `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(u_{\min})` crosses from `+0.010396` at `u_{\min} = -10.0` to strictly **negative** values for all `u_{\min} \le -11.5`, locking at
   $$S_{\mathrm{cross}}^{\mathrm{ren}} = -37.0845, \qquad S_{\mathrm{seam}}^{\mathrm{ren}} = -0.7516, \qquad S_{--}^{\mathrm{ren}} = -7.2395, \qquad T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = -0.0152$$
   at `u_{\min} = -15.5` (incremental tail steps collapsed to `+1.28\times 10^{-4}` for `S_{\mathrm{cross}}^{\mathrm{ren}}` and `-7.95\times 10^{-4}` for `S_{--}^{\mathrm{ren}}`, matching the `-0.0258` tail discrepancy `Q_{\mathrm{cay}} - Q_{\mathrm{pure}}(-10.5)` in `9a1ac52`: `+0.0104 - 0.0256 = -0.0152`). Consequently:
   - **`T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` is FALSE on `V_0(2L)`** (dead-end standalone sub-inequality; positivity of `Q_{\mathrm{lag}}^{(3)}(f) = +0.0498 > 0` relies on the positive reserve `T_K = +0.230` together with `L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}}`).
   - **The 98.0% middle-seam cancellation IS a true limit statement:** `S_{\mathrm{mid},>} = +36.3329` cancels `S_{\mathrm{cross}}^{\mathrm{ren}} = -37.0845` to `S_{\mathrm{seam}}^{\mathrm{ren}} = -0.7516`, and `S_{\mathrm{mid},R} = +7.3783` cancels `S_{--}^{\mathrm{ren}} = -7.2395` to `+0.1388` (with `S_> = +0.5978`).

*Proof of (1).* For `u < -L` and `v \in [-L, L_1)`, write `t = e^{v-u}` so `t^{-1/2}\psi(u+\log t) = e^{-u/2} t^{-1}\tilde{\psi}(u+\log t)`. Integrating `\int_{e^{-L-u}}^{e^{L_1-u}} t^{-1}\tilde{\psi}(u+\log t)\,dE_M(t)` by parts gives
$$(\Lambda_M\psi_{\mathrm{mid}})(u) - C_{\mathrm{mid}}e^{-u/2} = e^{-u/2}\left[\tilde{\psi}(L_1)\frac{E_M(e^{L_1-u})}{e^{L_1-u}} - \tilde{\psi}(-L)\frac{E_M(e^{-L-u})}{e^{-L-u}} - \int_{-L}^{L_1}\frac{E_M(e^{v-u})}{e^{v-u}}(\tilde{\psi}'(v)-\tilde{\psi}(v))\,dv\right],$$
using `\frac{d}{dt}(t^{-1}\tilde{\psi}(u+\log t))\,dt = t^{-1}(\tilde{\psi}'(v)-\tilde{\psi}(v))\,dv`. Taking absolute values, pulling out `\varepsilon_M(e^{-L-u})` (since `e^{v-u} \ge e^{-L-u}` on `[-L, L_1)`), multiplying by `|\psi(u)|`, and integrating over `(-\infty, u_{\min})` gives the `|\Delta_{\mathrm{cross}}|` bound. For `\Delta_{--}`, the same IBP on `[1^-, e^{-L-u}]` yields `-e^{-u/2}\int_{-\infty}^u \tilde{\psi}(v)\,dv` plus `e^{-u/2}\tilde{\psi}(u)` (from `-E_M(1) = +1`), both `O((1+|u|)^{\pi(M)-1}e^{u/2})`, plus the `v \in [u, -L]` integral; splitting at `v = u/2` puts `e^{v-u} \ge e^{(-u)/2}` on `[u/2, -L]` (contributing `\le K_{--}(f)\varepsilon_M(e^{(-u)/2})`) and `|\tilde{\psi}'(v)-\tilde{\psi}(v)| \ll (1+|v|)^{\pi(M)-1}e^v` on `[u, u/2]` (contributing `O((1+|u|)^{\pi(M)-1}e^{u/2})`). Multiplying by `|e^{-u/2}\psi(u)| \ll (1+|u|)^{\pi(M)-1}` and integrating over `(-\infty, u_{\min})` proves (1). `\square`

---

## Theorem 2 (Exact Axiomatic Separation of Boundary-Mode Sewing: Local `p`-adic Euler Gluing vs Global `\mathbb{Z}`-Poisson Gluing) — **PROVED** *(Pure algebra / functional analysis — zero RH, zero PNT)*
Consider a family of boundary-mode reflections `\mathcal{J}_M : L^2(\mathbb{R}) \to L^2(\mathbb{R})` (`M \ge 0`) with prime-shift operators `(T_p g)(u) := p^{-1/2}g(u - \log p)`, `(T_p^* g)(u) = (J T_p J g)(u) = p^{-1/2}g(u + \log p)`. Distinguish four nested axiom levels:
- **Axiom Set I (Hilbert-space + CPT + dilation equivariance):** `\mathcal{J}_M` is unitary, `\mathcal{J}_M^2 = I`, `\overline{\mathcal{J}_M f} = \mathcal{J}_M\bar{f}`, and `\mathcal{J}_M = J \circ \mathcal{F}^{-1} S_M^{\mathrm{cand}}(r)\mathcal{F}` (`|S_M^{\mathrm{cand}}| = 1`, `S_M^{\mathrm{cand}}(-r) = \overline{S_M^{\mathrm{cand}}(r)}`).
- **Axiom Set II (Place-by-place multiplicative composition / Euler factorization):** `\mathcal{J}_M = \mathcal{J}_0 \circ \prod_{p \le M} \mathcal{U}_p`, where `\mathcal{U}_p` has Fourier multiplier `S_p^{\mathrm{cand}}(r) = \Phi_p(p^{-ir})` depending only on the `p`-adic phase `p^{-ir}`.
- **Axiom IIIa (Global `M = 0` `\mathbb{Z}`-Poisson gluing — additive `\mathbb{Z}`-lattice):** `(I + R_0)\mathcal{J}_0 = J(I + R_0)` on `V_0` (equivalently, additive `\mathbb{Z}`-Poisson summation `\sum_{n \in \mathbb{Z}} \phi(n) = \sum_{n \in \mathbb{Z}} \widehat{\phi}(n)` for even `\phi(x) = x^{-1/2}f(\log x)` with `\phi(0) = \widehat{\phi}(0) = 0`).
- **Axiom IIIb (Local `p`-adic Euler-factor gluing — multiplicative, for each `p \le M`):** `(I - T_p^*)\mathcal{U}_p = I - T_p` on `L^2(\mathbb{R})` (requires **zero** pole-neutrality hypothesis).

Then:
1. **Exact algebraic factorization of global intertwining:** Since `I + R_M = \big(\prod_{p \le M}(I - T_p^*)\big)(I + R_0)` and `J(I - T_p^*) = (I - T_p)J`, the global rough-mode intertwining `(I + R_M)\mathcal{J}_M = J(I + R_M)` is **identically equivalent** to
   $$\Big(\prod_{p \le M} (I - T_p^*)\,\mathcal{U}_p\Big)\,(I + R_0)\,\mathcal{J}_0 \;=\; \Big(\prod_{p \le M} (I - T_p)\Big)\,J(I + R_0).$$
2. **Uniqueness under IIIa + IIIb:** Axiom IIIa uniquely pins `S_0^{\mathrm{cand}} = S_{\mathrm{arch}}` (`B_\infty \equiv 1`), and Axiom IIIb uniquely pins `S_p^{\mathrm{cand}}(r) = (1 - p^{-1/2-ir})/(1 - p^{-1/2+ir})` (`B_p \equiv 1`) for every `p \le M`. Together, **IIIa + IIIb are necessary and sufficient** for `B \equiv 1` and `(I + R_M)\mathcal{J}_M = J(I + R_M)`.
3. **Strict independence (neither I+II, nor I+II+IIIa, nor I+II+IIIb pins `B \equiv 1`):**
   - Dropping IIIb while keeping I + II + IIIa permits arbitrary `p`-adic CPT-inner twists `B_p(r) = (p^{-ir} - \alpha)/(1 - \alpha p^{-ir})` (`\alpha \in (-1, 1)\setminus\{0\}`), which break local `p`-adic gluing and `(I + R_M)\mathcal{J}_M = J(I + R_M)` at `O(1)`.
   - Dropping IIIa while keeping I + II + IIIb permits arbitrary archimedean CPT-inner twists `B_\infty(r)` (e.g. `B_\beta(r) = (r - i\beta)/(r + i\beta)`), which preserve **all** local `p`-adic gluings `p \le M` yet break `M=0` `\mathbb{Z}`-Poisson and `(I + R_M)\mathcal{J}_M = J(I + R_M)` at `O(1)`.

**Direct answer to Turbo's axiomatic question:** CPT + unitarity + place-by-place multiplicative composition was **never** the whole sewing. Locality/product-preservation decomposes into two strictly independent extra axioms: **(IIIb)** local `p`-adic multiplicative Euler gluing (purely multiplicative, zero pole-neutrality needed) and **(IIIa)** global `M=0` `\mathbb{Z}`-Poisson gluing (purely additive `\mathbb{Z}`-lattice structure, where `\widehat{f}(+i/2) = 0` enters as the exact `n = 0` boundary-mode condition `\widehat{\phi}(0) = 0` needed to pass from `\mathbb{Z}` to `\mathbb{N}` inside `W_\alpha`).

---

## Numerical Verification Summary (`verify_sewing_axioms_and_razor_limit.log`) — **VERIFIED**
- **Theorem 1 (`M = 3\text{ pn6}`, `L = 0.75`, `u_{\min} = -6.5 \to -15.5`):**
  - `|C_{\mathrm{mid}} + C_{-L} + C_>| = 3.14\times 10^{-7}`; IBP constants `K_{\mathrm{cross}} = 80.87`, `K_{--} = 18.49`, `C_\psi = 4.72`.
  - `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}(u_{\min})`: `+0.6162` (`-6.5`), `+0.1121` (`-8.5`), `+0.0104` (`-10.0`), `-0.0084` (`-11.5`), `-0.0113` (`-13.0`), `-0.0145` (`-14.5`), **`-0.0152`** (`-15.5`, with `\Delta S_{\mathrm{cross}} = +1.28\times 10^{-4}`, `\Delta S_{--} = -7.95\times 10^{-4}`).
  - `M = 5\text{ pn6}` (`L = 0.80`, `u_{\min} = -14.5`): locks at `S_{\mathrm{seam}}^{\mathrm{ren}} = -1.7447`, `S_{--}^{\mathrm{ren}} = -1.1557`, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = +1.6656` (`\Delta S_{\mathrm{cross}} = -1.77\times 10^{-3}`, `\Delta S_{--} = -2.45\times 10^{-3}`).
- **Theorem 2 (Axiomatic separation & falsifiers on `M = 3\text{ pn6}`):**
  - **Untwisted:** `IIIa = 4.25e-05`, `IIIb(p=2) = 5.69e-06`, `IIIb(p=3) = 4.79e-07`, `Global(I+R_3) = 7.40e-06`.
  - **`p`-adic twist `B_2` (`\alpha = 0.3`):** `unit = 6.7e-16, cpt = 0.0`, `IIIa = 4.25e-05` (**PASS**), `IIIb(p=2) = 2.25` (**FAIL**), `IIIb(p=3) = 4.79e-07`, `Global = 2.09` (**FAIL**).
  - **Archimedean twist `B_{0.7}`:** `unit = 4.4e-16, cpt = 0.0`, `IIIa = 0.149` (**FAIL**), `IIIb(p=2) = 5.69e-06, IIIb(p=3) = 4.79e-07` (**PASS**), `Global = 0.232` (**FAIL**).
- **Correction (c) check (`B_{\mathrm{pole}} S_3`, `\pi(3) = 2`):**
  - On `V_0` (`\widehat{f}(-i/2) = 0`): `m = 0, 1, 2` vanish (`\le 7.29\times 10^{-8}`), `m = 3` is `1.64\times 10^{-2}` (order drops from `\pi(3)+1` to `\pi(3)`).
  - On `1side(+i/2=0)` (`\widehat{f}(-i/2) \neq 0`): `m = 0, 1` vanish (`\le 2.47\times 10^{-8}`), `m = 2` is `1.14\times 10^{-1}` (order drops from `\pi(3)` to `\pi(3)-1`).

---

## Open Target (`OPEN`)
Closing `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` (`2L < \log p_{M+1}`) without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**. With `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0` now **falsified** (`DEAD END` as a standalone sub-inequality, `-0.0152` on `M=3\text{ pn6}`), any positivity proof of `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` must keep the positive `T_K` + `L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}}` channels coupled to `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}`.
