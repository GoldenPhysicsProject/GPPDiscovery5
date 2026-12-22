# Global Self-Adjoint von Mangoldt Wigner-Delay Equation and Exact $|\zeta_M(\tfrac{1}{2}+ir)|^2$-Weighted Weil Positivity

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22 (amended per Turbo audits `8b9e7c91` and `f3ef2fb5`)  
**Seat:** Heart (D5)  
**Predecessors:** `6ee2156` (exact von Mangoldt factorization $J R_M^{\log} f = \Lambda_M^*(I+R_M)\psi$), `4691e16` ($W_\alpha / W_{-\alpha}$ pairing & critical-line spectral identity), `667766c` (deep-window falsifier of standalone $T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0$).

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in this note.

Let $q_M := \min\{p \text{ prime} : p > M\}$ (the smallest prime strictly greater than $M$, e.g. $q_0 = 2, q_2 = 3, q_3 = q_4 = 5, q_5 = 7$; note this avoids the standard $(M+1)$-th prime notation $p_{M+1}$ which would collide for e.g. $M = 4$), and set $L_1 := \log q_M - L$. Let $\mathcal{M}_M := \mathcal{F}^{-1}\,\zeta_M(\tfrac{1}{2} - ir)\,\mathcal{F}$ denote the **Fourier-multiplier / analytic-continuation extension** of $(I + R_M)$ (which coincides with the literal rough sum $\sum_{n \in \mathcal{R}_M} n^{-1/2} h(u + \log n)$ on compactly supported $h$ and on $W_\alpha$, $\alpha > 1/2$, while on $U\psi$ and $\mathcal{J}_M(Uf)$ literal rough-sum convergence is **not** established without zero-location input).

1. **Theorem 1 (`PROVED`) — Global Self-Adjoint von Mangoldt Wigner-Delay Law & Zero $e^{v/2}$ Moment of $g$.**  
   For every $M \ge 0$, $r \ge 3$, and $f \in \mathcal{D} \cap C_c^r([-L, L])$ with $2L < \log q_M$ (where $\mathcal{D} = \{f : \widehat{f}(+i/2) = \widehat{f}(-i/2) = 0\}$), set $\psi := \mathcal{J}_M f$ and $g := \mathcal{M}_M\psi = J(I + R_M)f$ (so $\operatorname{supp}(g) \subset [-L, \infty)$ and $|g(v)| \ll e^{(1/2 - r)v}$). Then:
   - **(a) Exact zero $e^{v/2}$ moment:**
     $$\int_{-L}^{\infty} e^{v/2} g(v)\,dv = 0 \qquad \text{(identically for every } f \in \mathcal{D}\text{)}.$$
     Consequently the literal rough sum $(\Lambda_M g)(u)$ has **zero** $e^{-u/2}$ PNT divergence on $u < -L$; its tail on $u < -L$ decays strictly exponentially.
   - **(b) Global pointwise self-adjoint von Mangoldt equation (at Fourier-multiplier-extension scope on $U\psi$, zero residue for all $u \in \mathbb{R}$):**
     $$\mathcal{M}_M(U\psi)(u) \;+\; J(I + R_M)(Uf)(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \qquad \forall u \in \mathbb{R},$$
     where $(Uf)(t) = t f(t)$, and the literal sums $(\Lambda_M h)(u) = \sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2} h(u + \log d)$, $(\Lambda_M^* h)(u) = \sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2} h(u - \log d)$, and $J(I+R_M)(Uf)$ all converge absolutely. *(Scope note: an off-line zero $\rho = \beta + i\gamma$, $\beta > 1/2$, produces a pole of $S_M(z)$ at $z = -\gamma + i(\beta - 1/2)$ and a tail $\psi(v) \sim e^{-(\beta - 1/2)v}$ whose literal rough sum for $(I+R_M)(U\psi)$ has summands $\sim (\log n)n^{-\beta - i\gamma}$ and diverges for $\beta < 1$; thus (b) and (c) are proved unconditionally for the multiplier extension $\mathcal{M}_M$, whereas literal rough-sum convergence on $U\psi$ and $\mathcal{J}_M(Uf)$ is not established without zero-location input.)*
   - **(c) Wigner time-delay operator form (at Fourier-multiplier-extension scope):** For the Wigner-delay vector $h := U\psi + \mathcal{J}_M(Uf)$ — which by unitarity of $\mathcal{J}_M$ satisfies the **exact** pairing $\langle \psi, h \rangle = \langle \psi, U\psi \rangle + \langle \mathcal{J}_M f, \mathcal{J}_M(Uf) \rangle = Q_{\mathrm{lag}}^{(M)}(f)$ —
     $$\mathcal{M}_M h(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \;-\; \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2} \qquad \forall u \in \mathbb{R},$$
     where $\delta_M := \prod_{p \le M}(1 - p^{-1})$ is the rough-number density.

2. **Theorem 2 (`PROVED`) — Exact $|\zeta_M(\tfrac{1}{2}+ir)|^2$-Weighted Weil Positivity Identity.**  
   For every $M \ge 0$, $r \ge 3$, and every nonzero $f \in \mathcal{D} \cap C_c^r([-L, L])$ (real or complex, even or non-even) with $2L < \log q_M$ (including $M = 0$ with $2L < \log 2$), write $f = f_+ + f_-$ with Hermitian-even $f_+ := \tfrac{1}{2}(f + J\bar f)$ ($J f_+ = \overline{f_+}$) and Hermitian-odd $f_- := \tfrac{1}{2}(f - J\bar f)$ ($J f_- = -\overline{f_-}$), and let
   $$\tau_M(r) \;:=\; +i\,\frac{S_M'(r)}{S_M(r)} \;=\; \operatorname{Re}\psi_{\mathrm{dig}}\!\left(\tfrac{1}{4}+\tfrac{ir}{2}\right) - \log\pi - 2\sum_{p \le M}\sum_{k \ge 1}(\log p)\,p^{-k/2}\cos(kr\log p) \;=\; -2\,\operatorname{Re}\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right).$$
   Then every integral and pairing converges absolutely and:
   $$\mathcal{W}_M(f) \;:=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}+ir\right)\right|^2 \tau_M(r)\,|\widehat{f}(-r)|^2\,dr \;=\; \langle g,\; (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}}$$
   $$=\; 2\,\langle J R_M f,\; U J R_M f \rangle_{L^2} \;+\; 2\,\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}}$$
   $$=\; 2\,\langle J R_M f_+,\; U J R_M f_+ \rangle_{L^2} \;+\; 2\,\langle J R_M f_-,\; U J R_M f_- \rangle_{L^2} \;\ge\; 2 L_1\big(\|R_M f_+\|_2^2 + \|R_M f_-\|_2^2\big) \;>\; 0,$$
   where $L_1 := \log q_M - L > L > 0$.  
   *(One-sided pole-neutrality check: if $\widehat{f}(+i/2) = 0$ but $\widehat{f}(-i/2) \neq 0$, the physical-minus-spectral gap is $2\,\delta_M\,\zeta_M(0)\operatorname{Re}[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)]$, which is $-\operatorname{Re}[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)]$ at $M = 0$ and $0$ for $M \ge 2$.)*

3. **Corollary (`PROVED`) — Exact Even/Odd Cross-Term Law.**  
   Under the same hypotheses,
   $$\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}} \;=\; -2\,\operatorname{Re}\langle J R_M f_+,\; U J R_M f_- \rangle_{L^2}.$$
   In particular, $\operatorname{Re}\langle R_M f, R_M(Uf)\rangle = 0$ identically whenever $f$ is Hermitian-even ($J f = \bar f$, e.g. real even) or Hermitian-odd ($J f = -\bar f$, e.g. real odd).

4. **General-$L$ Overlap Identity & Single-Prime Mechanism (`PROVED` + `VERIFIED`, Section 5).**  
   For **every** $L > 0$ and every $f \in \mathcal{D} \cap C_c^r([-L, L])$, $r \ge 3$ (dropping $2L < \log q_M$; pole neutrality $f \in \mathcal{D}$ remains load-bearing, since without it contour residues return),
   $$\mathcal{W}_M(f) \;=\; 2\operatorname{Re}\langle f_+, R_M^{\log} f_+ \rangle + 2\operatorname{Re}\langle f_-, R_M^{\log} f_- \rangle + 2\langle J R_M f_+, U J R_M f_+ \rangle + 2\langle J R_M f_-, U J R_M f_- \rangle.$$
   *(Qualitative mechanism pointer:)* Inverting $(I + R_M)$ via truncated Möbius shifts ($n \in \mathcal{R}_M^*$, $n \ge q_M$) expands support width by $\ge \log q_M$ (and shifts the support centre), exiting the disjoint-support proof regime $2L < \log q_M$ (quantitative analysis of $f_X \in \mathcal{D}$ and the super-threshold sign-indefiniteness of $\mathcal{W}_M$ is proved in the companion note `2026-12-22_superthreshold_sign_indefiniteness_and_deweighting_obstruction`). On the spectral side, defining the $p$-contribution $\tau_p(r) := -2(\log p)\operatorname{Re}[z/(1-z)]$ ($z = p^{-1/2-ir}$, $a = p^{-1/2}$, $c = \cos(r\log p)$), $|1 - a e^{-ir\log p}|^2 \tau_p(r) = 2(\log p)(a^2 - a c)$ cancels the denominator $(1 + a^2 - 2ac)$, giving the per-prime local factor of the mechanism behind $\mathcal{W}_M(f_*) = O(1)$ at the near-zero unweighted Rayleigh minimizer $f_*$ (scripted in `verify_rayleigh_and_overlap.py`).

5. **Status of Unweighted Positivity & $s = \Delta$ (`OPEN` without Alpöge).**  
   Unweighted $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ without Alpöge's theorem and the structural $s = \Delta$ sewing mechanism remain `OPEN`.

---

## 1. Conventions & Standing Ingredients

- **Fourier transform:** $\widehat{h}(z) := \int_{\mathbb{R}} h(t)\,e^{-izt}\,dt$ (entire for $h \in C_c^r([-L, L])$, with $|\widehat{h}(r + i\sigma)| \ll_{h, r} (1 + |r|)^{-r} e^{L|\sigma|}$). Note $\widehat{U h}(z) = i\,\widehat{h}'(z)$ and $\widehat{J h}(z) = \widehat{h}(-z)$, where $(J h)(u) = h(-u)$ and $(U h)(u) = u h(u)$.
- **Rough numbers & Dirichlet series:** $\mathcal{R}_M := \{n \ge 1 : p \mid n \implies p > M\}$, $\mathcal{R}_M^* := \mathcal{R}_M \setminus \{1\}$, $q_M := \min\{p \text{ prime} : p > M\}$, $L_1 := \log q_M - L$, $\delta_M := \prod_{p \le M}(1 - p^{-1})$, and $\zeta_M(s) := \prod_{p \le M}(1 - p^{-s})\,\zeta(s) = \sum_{n \in \mathcal{R}_M} n^{-s}$ for $\operatorname{Re} s > 1$, meromorphic on $\mathbb{C}$ with a single simple pole at $s = 1$ of residue $\delta_M$.
- **Rough tail & intertwiner:** $(R_M h)(u) := \sum_{n \in \mathcal{R}_M^*} n^{-1/2} h(u + \log n)$, multiplier extension $\mathcal{M}_M := \mathcal{F}^{-1}\zeta_M(\tfrac{1}{2}-ir)\mathcal{F}$, and $\widehat{\mathcal{J}_M f}(r) = S_M(r)\widehat{f}(-r)$ with $S_M(r) = \zeta_M(\tfrac{1}{2}+ir)/\zeta_M(\tfrac{1}{2}-ir)$ ($|S_M(r)| = 1$ on $\mathbb{R}$, $S_M(-r) = \overline{S_M(r)} = S_M(r)^{-1}$, and $\tau_M(r) := +i S_M'(r)/S_M(r) = -2\operatorname{Re}\frac{\zeta_M'}{\zeta_M}(\tfrac{1}{2}+ir)$).
- **Standing proved facts from prior banked filings (`4691e16`, `6ee2156`):**
  - For $f \in \mathcal{D} \cap C_c^r([-L, L])$, $r \ge 3$:
    1. **Support & decay of $g = \mathcal{M}_M\psi = J(I+R_M)f$:** $\operatorname{supp}(g) \subset [-L, \infty)$, and by Euler–Maclaurin on $R_M f$ (since $\widehat{f}(+i/2) = 0$), $|g(v)| \ll e^{(1/2 - r)v}$ as $v \to +\infty$, so $g \in W_\alpha$ for every $\alpha \in (1/2, r - 1/2)$, where $\|h\|_{W_\alpha}^2 := \int_{\mathbb{R}} e^{2\alpha |u|} |h(u)|^2\,du$.
    2. **Fourier transform of $g$:** On the strip $-\tfrac{1}{2} < \operatorname{Im} z < r - \tfrac{1}{2}$ (and meromorphically on $\mathbb{C}$),
       $$\widehat{g}(z) = \zeta_M\!\left(\tfrac{1}{2} + iz\right) \widehat{f}(-z),$$
       which is **entire** in the open strip $|\operatorname{Im} z| < r - \tfrac{1}{2}$: the simple pole of $\zeta_M(\tfrac{1}{2}+iz)$ at $z = -i/2$ is cancelled by $\widehat{f}(+i/2) = 0$.
    3. **Exact adjoint von Mangoldt factorization (`6ee2156`):**
       $$J R_M^{\log} f = \Lambda_M^* g \qquad \text{pointwise on } \mathbb{R},$$
       where $(R_M^{\log} f)(u) := \sum_{n \in \mathcal{R}_M^*} (\log n)\,n^{-1/2} f(u + \log n)$ (supported on $(-\infty, -L_1]$, so $J R_M^{\log} f$ is supported on $[L_1, \infty)$).
    4. **Commutator identity (`6ee2156`):** Directly from the definition of $R_M$,
       $$(U R_M f)(u) - (R_M(Uf))(u) = \sum_{n \in \mathcal{R}_M^*} n^{-1/2}\big(u - (u + \log n)\big) f(u + \log n) = -(R_M^{\log} f)(u).$$
       Applying $J$ ($J U = -U J$) and adding $J(Uf) = -U(Jf)$ gives the exact literal identity
       $$J(I + R_M)(Uf) \;=\; J R_M^{\log} f \;-\; U g \;=\; \Lambda_M^* g \;-\; U g.$$

---

## 2. Proof of Theorem 1 (`PROVED`)

**Step 1 (Zero $e^{v/2}$ moment of $g$).**  
For $\operatorname{Im} z < -1/2$ (so $\operatorname{Re}(\tfrac{1}{2} + iz) > 1$), substituting $t = -v + \log n$ ($v = \log n - t$) gives
$$\widehat{g}(z) = \int_{\mathbb{R}} \sum_{n \in \mathcal{R}_M} n^{-1/2} f(-v + \log n)\,e^{-izv}\,dv = \sum_{n \in \mathcal{R}_M} n^{-1/2 - iz} \int_{\mathbb{R}} f(t)\,e^{izt}\,dt = \zeta_M\!\left(\tfrac{1}{2} + iz\right)\widehat{f}(-z).$$
Since $g \in W_\alpha$ for $\alpha \in (1/2, r - 1/2)$, $\widehat{g}(z)$ is analytic on $|\operatorname{Im} z| < r - \tfrac{1}{2}$ and equals $\zeta_M(\tfrac{1}{2}+iz)\widehat{f}(-z)$ throughout the strip:
- At $z = -i/2$: simple pole of $\zeta_M(1)$ cancelled by $\widehat{f}(+i/2) = 0$.
- At $z = +i/2$: $\zeta_M(0)$ is finite ($-1/2$ for $M = 0$, $0$ for $M \ge 2$) and $\widehat{f}(-i/2) = 0$.
Therefore:
$$\int_{-L}^{\infty} e^{v/2} g(v)\,dv \;=\; \widehat{g}(+i/2) \;=\; \zeta_M(0)\,\widehat{f}(-i/2) \;=\; 0 \qquad \forall M \ge 0.$$

**Step 2 (Pointwise global identity at Fourier-multiplier-extension scope).**  
We have the literal identity $J(I + R_M)(Uf) = \Lambda_M^* g - U g$. On the Fourier side, $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}-ir)\widehat{\psi}(r)$ on $\mathbb{R}$ with $\widehat{\psi}(r) = S_M(r)\widehat{f}(-r)$. For $\operatorname{Im} z > 1/2$, the literal rough sum $\Lambda_M g$ has $\widehat{\Lambda_M g}(z) = -\frac{\zeta_M'}{\zeta_M}(\tfrac{1}{2}-iz)\widehat{g}(z)$, which is holomorphic at $z = +i/2$ because $\widehat{g}(+i/2) = 0$ by Step 1 (removing the $e^{-u/2}$ PNT term on $u < -L$). Differentiating $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}-ir)\widehat{\psi}(r)$ in $r$ gives:
$$\widehat{Ug}(r) = i\,\widehat{g}'(r) = \frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-ir\right)\widehat{g}(r) + \zeta_M\!\left(\tfrac{1}{2}-ir\right)\widehat{U\psi}(r).$$
Rearranging and taking inverse Fourier transforms defines the multiplier extension $\mathcal{M}_M(U\psi) := \mathcal{F}^{-1}[\zeta_M(\tfrac{1}{2}-ir)\widehat{U\psi}(r)]$, yielding pointwise for **every** $u \in \mathbb{R}$:
$$\mathcal{M}_M(U\psi)(u) \;=\; (U g)(u) \;+\; (\Lambda_M g)(u).$$
Adding $J(I+R_M)(Uf)(u) = (\Lambda_M^* g)(u) - (U g)(u)$ cancels $Ug$ identically:
$$\mathcal{M}_M(U\psi)(u) \;+\; J(I + R_M)(Uf)(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \qquad \forall u \in \mathbb{R}. \qquad \blacksquare$$

**Step 3 (Wigner time-delay operator form, part (c)).**  
For $Uf \in C_c^r([-L, L])$, $\widehat{\mathcal{M}_M \mathcal{J}_M(Uf)}(r) = \zeta_M(\tfrac{1}{2}+ir)\widehat{Uf}(-r)$ on $\mathbb{R}$, while $J(I+R_M)(Uf)$ is the inverse Fourier transform of the same meromorphic function on $\operatorname{Im} z = -\sigma$ ($\sigma > 1/2$). Shifting the contour $\frac{1}{2\pi}\int e^{izu}\,\zeta_M(\tfrac{1}{2}+iz)\widehat{Uf}(-z)\,dz$ up from $\operatorname{Im} z = -\sigma$ to $\operatorname{Im} z = 0$ crosses a single simple pole at $z = -i/2$ with
$$\operatorname{Res}_{z=-i/2}\Big[e^{izu}\,\zeta_M\!\left(\tfrac{1}{2}+iz\right)\widehat{Uf}(-z)\Big] = -i\,\delta_M\,\widehat{Uf}(+i/2)\,e^{u/2}.$$
By Cauchy's theorem ($\frac{1}{2\pi}\int_{\operatorname{Im} z = -\sigma} - \frac{1}{2\pi}\int_{\operatorname{Im} z = 0} = +i\,\operatorname{Res}_{z=-i/2}$),
$$\mathcal{M}_M\mathcal{J}_M(Uf)(u) = J(I+R_M)(Uf)(u) - i\,\operatorname{Res}_{z=-i/2} = J(I+R_M)(Uf)(u) - \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2}$$
for all $u \in \mathbb{R}$. Adding $\mathcal{M}_M(U\psi)(u)$ gives, for $h := U\psi + \mathcal{J}_M(Uf)$ (with $\langle \psi, h \rangle = \langle \psi, U\psi \rangle + \langle \mathcal{J}_M f, \mathcal{J}_M(Uf) \rangle = Q_{\mathrm{lag}}^{(M)}(f)$ by unitarity of $\mathcal{J}_M$):
$$\mathcal{M}_M h(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \;-\; \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2} \qquad \forall u \in \mathbb{R}. \qquad \blacksquare$$

---

## 3. Proof of Theorem 2 & Cross-Term Corollary (`PROVED`)

**Step 1 (Spectral side via Plancherel — zero residue, valid for all $L > 0$).**  
Since $g \in W_\alpha$ for $\alpha \in (1/2, r - 1/2)$, $\Lambda_M^* g \in W_\alpha$ and $\Lambda_M g \in W_{-\alpha}$ (by Step 1 of Theorem 1). By Fubini,
$$\langle g, (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}} = 2\,\operatorname{Re}\langle g, \Lambda_M^* g \rangle_{W_\alpha, W_{-\alpha}}.$$
Shifting the Parseval contour for $\langle g, \Lambda_M^* g \rangle$ from $\operatorname{Im} z = -\sigma$ ($\sigma \in (1/2, r - 1/2)$) up to $\operatorname{Im} z = 0$:
$$\langle g, \Lambda_M^* g \rangle = \frac{1}{2\pi}\int_{\operatorname{Im} z = -\sigma} \zeta_M\!\left(\tfrac{1}{2}-iz\right)\overline{\widehat{f}(-\bar z)}\,\big(-\zeta_M'\!\left(\tfrac{1}{2}+iz\right)\big)\widehat{f}(-z)\,dz.$$
The only singularity in $-\sigma \le \operatorname{Im} z \le 0$ is the double pole of $-\zeta_M'(\tfrac{1}{2}+iz)$ at $z = -i/2$, which is cancelled completely by the double zero $\widehat{f}(+i/2) = 0$ and $\overline{\widehat{f}(-i/2)} = 0$. Taking $2\operatorname{Re}$ gives
$$\langle g, (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}+ir\right)\right|^2 \tau_M(r)\,|\widehat{f}(-r)|^2\,dr \;=:\; \mathcal{W}_M(f).$$
*(One-sided residue check: if $\widehat{f}(+i/2) = 0$ but $\widehat{f}(-i/2) \neq 0$, then at $z = -i/2 + w$, $\operatorname{Res}_{z=-i/2} = -i\,\delta_M\,\zeta_M(0)\,\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)$, and shifting up yields $\text{RHS}_{\mathrm{phys}} - \text{LHS}_{\mathrm{spec}} = 2\,\delta_M\,\zeta_M(0)\operatorname{Re}[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)]$.)*

**Step 2 (Physical side via $J R_M^{\log} f = \Lambda_M^* g$).**  
For any $L > 0$, substituting $g = J f + J R_M f$ and $\Lambda_M^* g = J R_M^{\log} f = U J R_M f + J R_M(Uf)$ gives
$$\langle g, \Lambda_M^* g \rangle = \langle f, R_M^{\log} f \rangle + \langle J R_M f, U J R_M f \rangle + \langle R_M f, R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}}.$$
When $2L < \log q_M$, $\operatorname{supp}(Jf) \subset [-L, L]$ and $\operatorname{supp}(J R_M^{\log} f) \subset [L_1, \infty)$ ($L_1 = \log q_M - L > L$) are strictly disjoint, so $\langle f, R_M^{\log} f \rangle = 0$ and:
$$\mathcal{W}_M(f) \;=\; 2\,\langle J R_M f,\; U J R_M f \rangle_{L^2} \;+\; 2\,\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}}.$$

**Step 3 (Exact Hermitian-even / Hermitian-odd splitting & strict positivity).**  
Split $f = f_+ + f_-$ with $f_+ := \tfrac{1}{2}(f + J\bar f)$ and $f_- := \tfrac{1}{2}(f - J\bar f)$. Since
$$\widehat{J\bar f}(z) = \int \overline{f(-t)}\,e^{-izt}\,dt = \int \overline{f(s)}\,e^{izs}\,ds = \overline{\widehat{f}(\bar z)} \qquad (\text{equivalently } \widehat{J\bar f}(-z) = \overline{\widehat{f}(-\bar z)}),$$
the two pole-neutrality zeros pair crosswise: $\widehat{J\bar f}(\pm i/2) = \overline{\widehat{f}(\mp i/2)} = 0$, so $f_\pm \in \mathcal{D} \cap C_c^r([-L, L])$. On $\mathbb{R}$, $\widehat{f_+}(-r) = \operatorname{Re}\widehat{f}(-r)$ and $\widehat{f_-}(-r) = i\operatorname{Im}\widehat{f}(-r)$, so $|\widehat{f}(-r)|^2 = |\widehat{f_+}(-r)|^2 + |\widehat{f_-}(-r)|^2$ pointwise and $\mathcal{W}_M(f) = \mathcal{W}_M(f_+) + \mathcal{W}_M(f_-)$.

For any $h \in \mathcal{D}$ with $J h = \varepsilon \bar h$ ($\varepsilon \in \{+1, -1\}$), $\overline{\widehat{h}(r)}\,\widehat{Uh}(r) = i\overline{\widehat{h}(r)}\widehat{h}'(r) = \tfrac{i}{2}\frac{d}{dr}|\widehat{h}(r)|^2$ is purely imaginary on $\mathbb{R}$. Shifting the Parseval contour for $\langle R_M h, R_M(Uh) \rangle_{W_\alpha, W_{-\alpha}}$ from $\operatorname{Im} z = +\sigma$ down to $\operatorname{Im} z = 0$ crosses $z = +i/2$ with zero residue (the simple pole of $\zeta_M(\tfrac{1}{2}-iz) - 1$ is cancelled by $\overline{\widehat{h}(-i/2)} = 0$), leaving
$$\langle R_M h, R_M(Uh)\rangle = \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}-ir\right) - 1\right|^2 \overline{\widehat{h}(r)}\,\big(i\,\widehat{h}'(r)\big)\,dr \in i\mathbb{R},$$
so $\operatorname{Re}\langle R_M f_\pm, R_M(Uf_\pm)\rangle = 0$ identically (for **all** $L > 0$). When $2L < \log q_M$, $\operatorname{supp}(J R_M f_\pm) \subset [L_1, \infty)$ with $L_1 = \log q_M - L > L > 0$, hence
$$\mathcal{W}_M(f) = 2\,\langle J R_M f_+, U J R_M f_+ \rangle_{L^2} + 2\,\langle J R_M f_-, U J R_M f_- \rangle_{L^2} \;\ge\; 2 L_1\big(\|R_M f_+\|_2^2 + \|R_M f_-\|_2^2\big) \;>\; 0.$$
*(Strict positivity: since $\zeta_M(\tfrac{1}{2}-ir) - 1$ is meromorphic and not identically zero, its zeros on $\mathbb{R}$ are isolated, while $\widehat{f_\pm}$ is continuous (entire); hence $R_M f_\pm = 0 \iff (\zeta_M(\tfrac{1}{2}-ir)-1)\widehat{f_\pm}(r) \equiv 0 \implies f_\pm \equiv 0$.)*

Comparing the two expressions for $\mathcal{W}_M(f)$ and expanding $\langle J R_M(f_+ + f_-), U J R_M(f_+ + f_-)\rangle$ yields the **Cross-Term Corollary**:
$$\operatorname{Re}\langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} \;=\; -2\,\operatorname{Re}\langle J R_M f_+,\; U J R_M f_- \rangle_{L^2}. \qquad \blacksquare$$

---

## 4. Verification Summary (`VERIFIED` via `verify_selfadjoint_vm_and_weighted_weil.py`)

Command: `python3 verify_selfadjoint_vm_and_weighted_weil.py` (requires `numpy` — uses `np.trapezoid` on `numpy>=2.0` with `np.trapz` fallback — and `scipy`; zero $\zeta$ zeros, zero RH). Full log saved in `verify_selfadjoint_vm_and_weighted_weil.log` (exit 0, all assertions passed).

- **Theorem 1:** Zero $e^{v/2}$ moment $|\widehat{g}(+i/2)| < 10^{-14}$ across $M = 0, 2, 3, 5$; pointwise global equation residual $\sim 10^{-7}$–$10^{-6}$ across $u \in [-2, +4]$; exact $\langle \psi, h \rangle = Q_{\mathrm{lag}}^{(M)}(f)$ verified (independently confirmed by Turbo `8b9e7c91` on `mixed_C`: $\langle \psi, h \rangle = Q_{\mathrm{lag}} = 0.0132503796$).
- **Theorem 2 & Corollary:** Spectral = physical agreement to `4.17e-14`–`1.22e-10` across $M = 0, 2, 3, 5$ (`pn6`, `herm_C`, `mixed_C`), split identity to `< 1e-13`, cross-term corollary to `< 1e-14`, strict lower bound satisfied throughout.
- **Falsifiers:** Twisted reflection $B_{0.7} S_3$ breaks identity by `5.8%`; one-sided pole-neutrality gap matches $2\delta_M\zeta_M(0)\operatorname{Re}[\overline{\widehat{f}(-i/2)}\widehat{Uf}(+i/2)]$ to `4.34e-09` ($M=0$) and `4.88e-13` ($M=3$).

---

## 5. General-$L$ Overlap Identity, Single-Prime Mechanism & Scripted Rayleigh Diagnostic

Command: `python3 verify_rayleigh_and_overlap.py` (full log in `verify_rayleigh_and_overlap.log`, exit 0).

1. **General-$L$ Overlap Identity (`PROVED` & `VERIFIED`):** Because Steps 1 and 3 of Theorem 2 do not use $2L < \log q_M$, for **every** $L > 0$ and every $f \in \mathcal{D} \cap C_c^r([-L, L])$, $r \ge 3$ (pole neutrality $f \in \mathcal{D}$ is load-bearing; without it residue terms return):
   $$\mathcal{W}_M(f) \;=\; 2\operatorname{Re}\langle f_+, R_M^{\log} f_+ \rangle + 2\operatorname{Re}\langle f_-, R_M^{\log} f_- \rangle + 2\langle J R_M f_+, U J R_M f_+ \rangle + 2\langle J R_M f_-, U J R_M f_- \rangle.$$
   Verified at $M = 3, L = 1.2$ ($2L = 2.40 > \log 5 = 1.6094$): `W_spec = +0.2433465518`, `overlap = +0.0088786997`, `diag_U = +0.2344678521`, `rel_err = 4.79e-15`.  
   *Qualitative mechanism pointer for de-weighting:* Inverting $(I + R_M)$ via truncated Möbius shifts $f_X = \sum_{n \in \mathcal{R}_M, n \le X} \mu(n) n^{-1/2} T_{\log n} f$ (where $(T_{\log n}f)(t) := f(t + \log n)$) shifts the support to $[-L - \log X, L]$ of width $2L + \log X$. The very first nontrivial shift ($n = q_M$) exits the disjoint-support proof regime $2L < \log q_M$. (That $f_X \in \mathcal{D}$ automatically and that $\mathcal{O}_M(f_X)$ is indeed strongly negative — and in fact $\mathcal{W}_M$ is sign-indefinite above threshold — is proved in `2026-12-22_superthreshold_sign_indefiniteness_and_deweighting_obstruction`.)

2. **Single-Prime Denominator-Cancellation Law (`PROVED` & `VERIFIED` to `2.22e-16`):** For each prime $p \le M$, define its contribution to $\tau_M(r)$ by $\tau_p(r) := -2(\log p)\operatorname{Re}[z/(1 - z)]$ with $z = p^{-1/2-ir}$, $a = p^{-1/2}$, and $c = \cos(r\log p)$. Then:
   $$|1 - a e^{-ir\log p}|^2\,\tau_p(r) \;=\; (1 + a^2 - 2ac)\cdot\left(-2(\log p)\frac{ac - a^2}{1 + a^2 - 2ac}\right) \;=\; 2(\log p)(a^2 - ac).$$
   Thus $|\zeta_M(\tfrac{1}{2}+ir)|^2$ systematically suppresses the negative prime spikes ($c = +1$, by $(1 - p^{-1/2})^2$) and amplifies the positive lobes ($c = -1$, by $(1 + p^{-1/2})^2$).

3. **Scripted Rayleigh-Minimizer Diagnostic (`NUMERICAL`, $\mathcal{D} \cap C_c^4([-L, L])$, $2L = 0.90\log q_M$, $K = 16$ Chebyshev basis):**

| $M$ | $q_M$ | $Q_{\min}/\|f_*\|_2^2$ | $\mathcal{W}_M(f_*)/\|f_*\|_2^2$ | $\mathcal{W}_M(f_*)/\|g_*\|_2^2$ | $\mathcal{W}_{\min}$ | eff $|\zeta_M|^2$ on $\tau_M < 0$ | eff $|\zeta_M|^2$ on $\tau_M \ge 0$ | pos/neg ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $2$ | `+6.773e-01` | `+1.378114` | `+0.780801` | `+1.121015` | `0.4623` | `2.0151` | `4.36x` |
| $2$ | $3$ | `+4.016e-02` | `+0.727584` | `+0.555696` | `+0.719141` | `0.2743` | `1.9933` | `7.27x` |
| $3$ | $5$ | `+3.605e-07` | `+0.584611` | `+0.502510` | `+0.577685` | `0.4547` | `1.6946` | `3.73x` |
| $5$ | $7$ | `+2.999e-10` | `+0.483852` | `+0.438732` | `+0.370785` | `0.6417` | `1.7066` | `2.66x` |

At $M = 3$ and $M = 5$, $Q_{\mathrm{neg}}$ and $Q_{\mathrm{pos}}$ cancel to $10^{-7}$ and $10^{-10}$, while $|\zeta_M|^2$ weights $\tau_M \ge 0$ by $2.66\times$–$7.27\times$ more than $\tau_M < 0$, keeping $\mathcal{W}_M(f_*)$ strictly $O(1)$.
