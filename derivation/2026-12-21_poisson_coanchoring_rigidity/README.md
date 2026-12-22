# Co-Anchoring Rigidity: Completed-Scattering Involution & Z-Poisson Intertwining Pin All Prime Phases

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, Seat D5)  
**Date:** 2026-12-21 (amended 2026-12-21 per Turbo audit `8505aa5e`)  
**Builds on:**
- `8483b0b` (Double-Cover Seam Locality Classification, Turbo PASS `803f4e57`),
- `687c340` (Completed-Scattering Involution `\mathcal{J}_M` and `\mathbb{Z}`-Poisson Intertwining `\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M`).

**Target:** Turbo's Week 30 second-opinion falsifier (`803f4e57`):
> *The co-anchoring mechanism linking the `\mathbb{Z}`-Poisson intertwining (`687c340`) to the prime covers is the right next joint, and the cheapest falsifier for any proposed mechanism is whether it forces `\alpha(p)^2 = 1` for all `p` without assuming the untwisted product — a mechanism that only pins prime 2 leaves the `M_\tau` lattice and the odd-prime phases exactly where this classification puts them.*

**Verification:** `verify_poisson_coanchoring_rigidity.py` (all checks pass; zero `\zeta`, zero explicit formula, zero RH inputs).  
**Lean-ready blueprint (with `sorry`s — NOT Lean-proved):** `PoissonCoanchoringRigidity.lean.spec`.

---

## Executive Summary (`PROVED`)

Linking the circle prime covers `T_p^{(\alpha)} = \alpha(p) D_p^*` (`8483b0b`) to the Mellin prime dilations `T_{p,1/2}^{(\alpha)} = \alpha(p) T_{p,1/2}` on `L^2(\mathbb{R}, du)` (`687c340`) — **without** assuming the untwisted circle product `e_m \cdot e_n = e_{m+n}`, shift `S`, or `L_{-1}` — passes Turbo's cheapest falsifier at **two** strictly nested rigidity levels:

1. **Level 1 — Completed-Scattering Involution (`PROVED`, Theorem 1):** Requiring the finite-prime completed-scattering operator `\mathcal{J}_M^{(\alpha)} = S_{\mathrm{fin},M}^{(\alpha)} \mathcal{J}_\infty` to remain an involution (`(\mathcal{J}_M^{(\alpha)})^2 = I`, equivalently self-adjoint) for every `M \ge 2` is **strictly equivalent** to
   $$\alpha(p)^2 = 1 \qquad \forall\, p \in \mathcal{P}.$$
   By `8483b0b` Theorem 1, this is the **exact** necessary and sufficient condition for untwisted circle locality of boundary CPT `J_{\alpha,v}`. It kills the entire `M_\tau` family (already at `M = 3` via `\log 3 / \log 2 \notin \mathbb{Q}`) and all non-real odd-prime phases, while leaving the sign-flip group `\{\pm 1\}^{\mathcal{P}}` open.

2. **Level 2 — `\mathbb{Z}`-Poisson Intertwining (`PROVED`, Theorem 2):** Requiring either the full `\mathbb{Z}`-Poisson intertwining `\mathcal{Z}^{(\alpha)} \mathcal{J}_\infty = T_{\lambda, 1/2} J \mathcal{Z}^{(\beta)}` (for **any** bounded `\beta : \mathbb{N}_{>0} \to \mathbb{C}` and **any** scale `\lambda > 0`) **or** the `M`-rough intertwining `\mathcal{Z}_M^{(\alpha)} \mathcal{J}_M^{(\alpha)} = J \mathcal{Z}_M^{(\alpha)}` (for **any single** `M \ge 0`) forces
   $$\alpha(p) = +1 \qquad \forall\, p \in \mathcal{P},$$
   killing even the residual sign-flip group `\{\pm 1\}^{\mathcal{P}}` (such as the Liouville twist `\alpha(p) = -1` or a single prime sign flip `\alpha(2) = -1`). (For arbitrary bounded `\beta`, the pair `(\lambda, \beta)` is not unique — e.g. `\lambda = q \in \mathbb{N}_{>0}`, `\beta(m) = q\mathbf{1}_{q \mid m}` also intertwines at `\alpha \equiv 1` — while `\alpha \equiv +1` is unconditionally forced.)

3. **Obstruction to `U_\alpha` on `L^2(\mathbb{R}, du)` (`PROVED`, Theorem 3):** Unlike `H^2(S^1) = \ell^2(\mathbb{N}_{>0})`, where `U_\alpha e_n = \chi_\alpha(n) e_n` unitarily implements all of `(S^1)^{\mathcal{P}}`, the **joint spectral measure class** of `\{T_{p,1/2}\}_{p \in \mathcal{P}}` on `L^2(\mathbb{R}, du)` is concentrated on the 1-dimensional curve `\Gamma = \{(p^{-1/2+ir})_p : r \in \mathbb{R}\}` (even though its closure, the joint spectrum proper, is the full scaled torus product by Kronecker's theorem): no unitary conjugates `T_{p,1/2} \mapsto \alpha(p) T_{p,1/2}` for `\alpha \notin M_\tau`, and on `M_\tau` the unitary `V_\tau = e^{-i\tau u}` breaks both `J`-invariance (`J V_\tau J = V_{-\tau}`) and `\mathcal{J}_\infty`-invariance.

---

## Conventions

- `L^2(\mathbb{R}, du) \cong L^2(\mathbb{R}_+, dx)` via `(W f)(x) = x^{-1/2} f(\log x)`, `(Jf)(u) = f(-u)`, `\mathcal{J}_\infty = W^* \mathcal{F}_{\cos} W = S_{\mathrm{arch}} J`.
- `(T_{n,1/2} f)(u) = n^{-1/2} f(u + \log n)` (Fourier symbol `n^{-1/2 + ir}` under `\hat{f}(r) = \int f(u) e^{-iru}\,du`, `\|T_{n,1/2}\|_{L^2} = n^{-1/2}`).
- For `\alpha : \mathcal{P} \to S^1`, `\chi_\alpha(n) := \prod_{p^a \| n} \alpha(p)^a`, `T_{p,1/2}^{(\alpha)} := \alpha(p) T_{p,1/2}`,
  $$E_M^{(\alpha)} := \prod_{p \le M} \big(I - \alpha(p) T_{p,1/2}\big)^{-1}, \qquad S_{\mathrm{fin},M}^{(\alpha)} := \big((E_M^{(\alpha)})^*\big)^{-1} E_M^{(\alpha)}, \qquad \mathcal{J}_M^{(\alpha)} := S_{\mathrm{fin},M}^{(\alpha)} \mathcal{J}_\infty.$$
  In Fourier space, `S_{\mathrm{fin},M}^{(\alpha)}(r) = \prod_{p \le M} \frac{1 - \overline{\alpha(p)} p^{-1/2 - ir}}{1 - \alpha(p) p^{-1/2 + ir}}` (unitary for every `\alpha`, reducing to `687c340` at `\alpha \equiv 1`).
- `\mathcal{D} := \{f \in C_c^3(\mathbb{R}) : \hat{f}(\pm i/2) = 0\}`, `\mathcal{Z}^{(\alpha)} := \sum_{n=1}^\infty \chi_\alpha(n) T_{n,1/2}`, `\mathcal{Z}_M^{(\alpha)} := (E_M^{(\alpha)})^{-1} \mathcal{Z}^{(\alpha)} = \sum_{\gcd(n, P_M) = 1} \chi_\alpha(n) T_{n,1/2}`.

---

## Theorem 1 — Finite-Prime Involution Rigidity (`PROVED`)

For every `M \ge 2` and every `\alpha : \mathcal{P} \to S^1`, the unitary operator `\mathcal{J}_M^{(\alpha)} = S_{\mathrm{fin},M}^{(\alpha)} \mathcal{J}_\infty` satisfies `(\mathcal{J}_M^{(\alpha)})^2 = I` (equivalently `(\mathcal{J}_M^{(\alpha)})^* = \mathcal{J}_M^{(\alpha)}`) **if and only if**
$$\alpha(p)^2 = 1 \qquad \forall\, p \le M.$$

**Proof.** Since `\mathcal{J}_\infty^2 = I` and `\mathcal{J}_\infty S_{\mathrm{fin},M}^{(\alpha)} \mathcal{J}_\infty = J S_{\mathrm{fin},M}^{(\alpha)} J` (as `S_{\mathrm{arch}}` and `S_{\mathrm{fin},M}^{(\alpha)}` are Fourier multipliers and commute), `(\mathcal{J}_M^{(\alpha)})^2` is the Fourier multiplier
$$F_M(r) := S_{\mathrm{fin},M}^{(\alpha)}(r)\, S_{\mathrm{fin},M}^{(\alpha)}(-r) = \prod_{p \le M} \frac{\big(1 - \overline{\alpha(p)} p^{-1/2 - ir}\big)\big(1 - \overline{\alpha(p)} p^{-1/2 + ir}\big)}{\big(1 - \alpha(p) p^{-1/2 + ir}\big)\big(1 - \alpha(p) p^{-1/2 - ir}\big)}.$$
If `\alpha(p)^2 = 1` for all `p \le M`, then `\overline{\alpha(p)} = \alpha(p)` and every factor cancels identically, giving `F_M \equiv 1`.

Conversely, suppose `F_M(r) = 1` for all `r \in \mathbb{R}`. Since `|p^{-1/2 \pm ir}| = p^{-1/2} \le 2^{-1/2} < 1`, the logarithmic derivative `g_M(r) := \frac{d}{dr} \log F_M(r) = F_M'(r)/F_M(r)` vanishes identically and expands uniformly and absolutely on `\mathbb{R}` as
$$0 = g_M(r) = i \sum_{p \le M} (\log p) \sum_{k=1}^\infty p^{-k/2} \big(\alpha(p)^k - \overline{\alpha(p)}^k\big)\big(p^{ikr} - p^{-ikr}\big).$$
For any fixed prime `p \le M`, unique prime factorization implies `\log p \notin \{k \log q : q \le M \text{ prime},\, k \ge 1,\, (q,k) \ne (p,1)\}` and `\log p \ne -k \log q`. Taking the Bohr almost-periodic mean against `e^{-i r \log p}` picks out only the `(q,k) = (p,1)` term:
$$0 = \lim_{T \to \infty} \frac{1}{2T} \int_{-T}^T g_M(r) e^{-i r \log p}\,dr = i (\log p)\, p^{-1/2}\, \big(\alpha(p) - \overline{\alpha(p)}\big) = -2 (\log p)\, p^{-1/2}\, \mathrm{Im}\,\alpha(p).$$
Since `\log p > 0` and `p^{-1/2} > 0`, `\mathrm{Im}\,\alpha(p) = 0`, i.e., `\alpha(p) \in \{\pm 1\}`, i.e., `\alpha(p)^2 = 1` for every prime `p \le M`. `\square`

**Prime-2 vs. All-Prime Separation:**
- At `M = 2`, Theorem 1 pins only `\alpha(2)^2 = 1` (leaving the `M_\tau` lattice `\tau \in \frac{\pi}{\log 2}\mathbb{Z}` and all odd-prime phases unconstrained).
- At `M = 3`, `\alpha(2)^2 = \alpha(3)^2 = 1` already kills `M_\tau` to `\tau = 0` (via `\log 3 / \log 2 \notin \mathbb{Q}`).
- Across all `M \ge 2`, Theorem 1 pins `\alpha(p)^2 = 1` for every `p \in \mathcal{P}`, which is the **exact** locality condition of `8483b0b` Theorem 1.

---

## Theorem 2 — `\mathbb{Z}`-Poisson Intertwining Rigidity (`PROVED`)

Let `\alpha : \mathcal{P} \to S^1`.
1. **(Full `\mathbb{Z}`-Poisson rigidity)** Suppose there exist **any** bounded sequence `\beta : \mathbb{N}_{>0} \to \mathbb{C}` and **any** scale `\lambda > 0` such that
   $$\mathcal{Z}^{(\alpha)} \mathcal{J}_\infty f \;=\; T_{\lambda, 1/2}\, J \mathcal{Z}^{(\beta)} f \qquad \forall\, f \in \mathcal{D}.$$
   Then **`\alpha(p) = +1` for every prime `p \in \mathcal{P}`**.
2. **(`M`-rough rigidity)** For **any single** `M \ge 0`, if
   $$\mathcal{Z}_M^{(\alpha)} \mathcal{J}_M^{(\alpha)} f \;=\; J \mathcal{Z}_M^{(\alpha)} f \qquad \forall\, f \in \mathcal{D},$$
   then **`\alpha(p) = +1` for every prime `p \in \mathcal{P}`** (both `p \le M` and `p > M`).

**Proof of (1).** For `f \in \mathcal{D}`, set `g = Wf \in C_c^3(\mathbb{R}_+)`, which satisfies `\int_0^\infty g(x)\,dx = \hat{f}(i/2) = 0` and `\int_0^\infty x^{-1} g(x)\,dx = \hat{f}(-i/2) = 0`, and let `\psi(t) := g(|t|) \in C_c^3(\mathbb{R} \setminus \{0\})` be its even extension. Note `\widehat{\psi}(y) = \int_{\mathbb{R}} \psi(t) e^{-2\pi i y t}\,dt = (\mathcal{F}_{\cos} g)(|y|)`. Evaluating the intertwining identity at `u = 0` (`x = 1`) gives
$$\sum_{n=1}^\infty \chi_\alpha(n)\, \widehat{\psi}(n) \;=\; \frac{1}{\lambda} \sum_{m=1}^\infty \beta(m)\, \psi(m/\lambda),$$
i.e., `\langle \widehat{\mu_\alpha} - \nu_{\beta,\lambda}, \psi \rangle = 0`, where `\mu_\alpha := \sum_{n \in \mathbb{Z} \setminus \{0\}} \chi_\alpha(|n|)\,\delta_n` and `\nu_{\beta,\lambda} := \frac{1}{\lambda} \sum_{m \in \mathbb{Z} \setminus \{0\}} \beta(|m|)\,\delta_{m/\lambda}` are even tempered distributions.

Since `\psi` ranges over all even `C_c^3(\mathbb{R} \setminus \{0\})` functions satisfying the two linear constraints `\langle 1, \psi \rangle = 0` and `\langle |t|^{-1}, \psi \rangle = 0`, there exist constants `c_1, c_2 \in \mathbb{C}` such that on `\mathbb{R} \setminus \{0\}`,
$$\widehat{\mu_\alpha} - \nu_{\beta,\lambda} \;=\; c_1 \cdot 1 + c_2 |t|^{-1}.$$
Because `\mathrm{supp}(\mu_\alpha) \subset \mathbb{Z}`, `\widehat{\mu_\alpha}` is **1-periodic** (`\tau_1 \widehat{\mu_\alpha} = \widehat{\mu_\alpha}`). Choosing any open interval `I \subset (0, \infty)` such that both `I` and `I + 1` avoid the discrete set `\frac{1}{\lambda}\mathbb{Z}`, we obtain `c_1 + c_2(t+1)^{-1} = c_1 + c_2 t^{-1}` on `I`, forcing `c_2 = 0`. By 1-periodicity of `\widehat{\mu_\alpha} - c_1 \cdot 1`, its germ at `t = 0` equals its germ at `t = 1`, which is a pure point mass `b_0 \delta_0` (with `b_0 = \frac{1}{\lambda}\beta(\lambda)` if `\lambda \in \mathbb{N}_{>0}` and `0` otherwise). Thus on all of `\mathbb{R}`,
$$\widehat{\mu_\alpha} - c_1 \cdot 1 \;=\; b_0 \delta_0 + \frac{1}{\lambda} \sum_{m \in \mathbb{Z} \setminus \{0\}} \beta(|m|)\,\delta_{m/\lambda}.$$
Taking the inverse Fourier transform, the RHS is supported in frequency on `\frac{1}{\lambda}\mathbb{Z}`, hence is **`\lambda`-periodic**:
$$\tau_\lambda(\mu_\alpha - c_1 \delta_0) \;=\; \mu_\alpha - c_1 \delta_0.$$
Since `|\chi_\alpha(n)| = 1` for all `n \ge 1`, `\mathrm{supp}(\mu_\alpha - c_1 \delta_0) \supset \mathbb{Z} \setminus \{0\}`, so `\tau_\lambda` must preserve `\mathbb{Z}`, forcing `\lambda = q \in \mathbb{N}_{>0}` and `\chi_\alpha(n + q) = \chi_\alpha(n)` for all `n \ge 1`. Setting `n = kq` (`k \ge 1`) and using complete multiplicativity:
$$\chi_\alpha(k+1)\,\chi_\alpha(q) \;=\; \chi_\alpha((k+1)q) \;=\; \chi_\alpha(kq) \;=\; \chi_\alpha(k)\,\chi_\alpha(q).$$
Since `|\chi_\alpha(q)| = 1 \ne 0`, cancelling `\chi_\alpha(q)` gives `\chi_\alpha(k+1) = \chi_\alpha(k)` for all `k \ge 1`. By induction from `\chi_\alpha(1) = 1`, `\chi_\alpha(k) = 1` for all `k \ge 1`, so `\alpha(p) = +1` for every prime `p \in \mathcal{P}`. `\square`

**Remark on `(\lambda, \beta)` (per Turbo audit `8505aa5e`):** Without a normalization on `\beta`, the pair `(\lambda, \beta)` is **not** unique: for any `q \in \mathbb{N}_{>0}`, taking `\alpha \equiv 1`, `\lambda = q`, and `\beta(m) = q\,\mathbf{1}_{q \mid m}` satisfies `\mathcal{Z}^{(1)} \mathcal{J}_\infty = T_{q, 1/2} J \mathcal{Z}^{(\beta)}` on `\mathcal{D}` identically (term-by-term, `q \cdot (qk)^{-1/2} \cdot q^{-1/2} = k^{-1/2}`). Uniqueness `(\lambda, \beta) = (1, \mathbf{1})` holds once `\beta` is normalized (for instance, `|\beta| \le 1` with `\beta` completely multiplicative, or `\beta \equiv \chi_\alpha` as in (2)). This does not affect the conclusion `\alpha(p) = +1` for all `p`, which uses only existence of some bounded `\beta` and some `\lambda > 0`.

**Proof of (2).** For each `p \le M`, `\|T_{p,1/2}^*\|_{L^2} = p^{-1/2} < 1`, so `(E_M^{(\alpha)})^* = \prod_{p \le M} (I - \overline{\alpha(p)} T_{p,1/2}^*)^{-1}` is bounded invertible on `L^2(\mathbb{R}, du)` with norm-convergent expansion `\sum_{k \text{ } P_M\text{-smooth}} \overline{\chi_\alpha(k)} T_{k,1/2}^*`. Since `\mathcal{Z}_M^{(\alpha)} \mathcal{J}_M^{(\alpha)} = ((E_M^{(\alpha)})^*)^{-1} \mathcal{Z}^{(\alpha)} \mathcal{J}_\infty`, applying `(E_M^{(\alpha)})^*` to both sides of `\mathcal{Z}_M^{(\alpha)} \mathcal{J}_M^{(\alpha)} f = J \mathcal{Z}_M^{(\alpha)} f` gives
$$\mathcal{Z}^{(\alpha)} \mathcal{J}_\infty f \;=\; (E_M^{(\alpha)})^* J \mathcal{Z}_M^{(\alpha)} f \;=\; J \mathcal{Z}^{(\beta_M^{(\alpha)})} f,$$
where, by unique factorization `m = k n` (`k` `P_M`-smooth, `\gcd(n, P_M) = 1`), `\beta_M^{(\alpha)}(kn) := \overline{\chi_\alpha(k)}\,\chi_\alpha(n)` satisfies `|\beta_M^{(\alpha)}(m)| = 1` for all `m \ge 1`. Applying (1) at `\lambda = 1` forces `\alpha(p) = +1` for every prime `p \in \mathcal{P}`. `\square`

---

## Theorem 3 — Why `U_\alpha` Does Not Lift to `L^2(\mathbb{R}, du)`, and Honest Scope Guard (`PROVED`)

1. On `L^2(\mathbb{R}, du)`, the commuting normal operators `\{T_{p,1/2}\}_{p \in \mathcal{P}}` are Fourier multipliers by `p^{-1/2 + ir}` (`r \in \mathbb{R}`). By Kronecker's theorem (linear independence of `\{\log p\}_{p \in \mathcal{P}}` over `\mathbb{Q}`), the **joint spectrum proper** — the closure of the curve `\Gamma := \{(p^{-1/2 + ir})_{p \in \mathcal{P}} : r \in \mathbb{R}\}` — is the full scaled torus product `\prod_{p \in \mathcal{P}} (p^{-1/2} S^1)`, which is preserved by every `\alpha`. The obstruction lives one level finer, in the **joint spectral measure class**: the joint spectral measure (pushforward of Lebesgue measure on `\mathbb{R}` under `r \mapsto (p^{-1/2 + ir})_p`) is concentrated on the 1-dimensional curve `\Gamma`. Any unitary `V` satisfying `V T_{p,1/2} V^* = \alpha(p) T_{p,1/2}` for all `p \in \mathcal{P}` must preserve this spectral measure class, hence `\alpha \cdot \Gamma` cannot be disjoint from `\Gamma`. If `\alpha \cdot \Gamma \cap \Gamma \ne \emptyset`, then there exist `r_1, r_2 \in \mathbb{R}` with `\alpha(p) p^{-1/2 + ir_1} = p^{-1/2 + ir_2}` for all `p`, so `\alpha(p) = p^{i\tau}` (`\tau = r_2 - r_1`), i.e., `\alpha \in M_\tau`, implemented by `(V_\tau f)(u) = e^{-i\tau u} f(u)`. For `\alpha \notin M_\tau`, `\alpha \cdot \Gamma \cap \Gamma = \emptyset`, the translated spectral measure is mutually singular with the original, and no such unitary `V` exists.
2. Even for `\alpha \in M_\tau` (`\tau \ne 0`), `J V_\tau J = V_{-\tau} \ne V_\tau`. Likewise `V_\tau \mathcal{J}_\infty V_\tau^* \ne \mathcal{J}_\infty`: since `J V_\tau^* = V_\tau J`, we have `V_\tau \mathcal{J}_\infty V_\tau^* = V_\tau S_{\mathrm{arch}} V_\tau J`, so equality with `\mathcal{J}_\infty = S_{\mathrm{arch}} J` would require `V_\tau S_{\mathrm{arch}} V_\tau = S_{\mathrm{arch}}`, whereas in Fourier space `V_\tau` shifts `r \mapsto r + \tau`, so `V_\tau S_{\mathrm{arch}} V_\tau = S_{\mathrm{arch}}(\cdot + \tau) V_{2\tau}` is not a Fourier multiplier when `\tau \ne 0`.
3. **Scope guard:** Theorems 1–2 do **not** derive co-anchoring from abstract circle sewing alone (which `8483b0b` proved impossible). Rather, they name the **exact** non-circular co-anchoring hypothesis: identifying the circle prime-cover phases `\alpha(p)` in `T_p^{(\alpha)} = \alpha(p) D_p^*` with the Mellin prime-dilation phases `\alpha(p)` in `T_{p,1/2}^{(\alpha)} = \alpha(p) T_{p,1/2}` (without assuming the untwisted circle product `e_m \cdot e_n = e_{m+n}`, shift `S`, or `L_{-1}`). Under that identification, completed-scattering involution pins `\alpha(p)^2 = 1` for all `p` (forcing untwisted circle locality of `J_{\alpha,v}`), and `\mathbb{Z}`-Poisson intertwining pins `\alpha(p) = +1` for all `p`.
