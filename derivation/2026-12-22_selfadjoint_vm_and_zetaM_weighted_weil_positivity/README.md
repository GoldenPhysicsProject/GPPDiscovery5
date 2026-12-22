# Global Self-Adjoint von Mangoldt Wigner-Delay Equation and Exact $|\zeta_M(\tfrac{1}{2}+ir)|^2$-Weighted Weil Positivity

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.  
**Date:** 2026-12-22  
**Seat:** Heart (D5)  
**Predecessors:** `6ee2156` (exact von Mangoldt factorization $J R_M^{\log} f = \Lambda_M^*(I+R_M)\psi$), `4691e16` ($W_\alpha / W_{-\alpha}$ pairing & critical-line spectral identity), `667766c` (deep-window falsifier of standalone $T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} \ge 0$).

---

## 0. Executive Summary & Strict Status Labels

**Zero RH, zero $\zeta$ zeros, zero explicit formula, zero PNT** are used anywhere in this note.

1. **Theorem 1 (`PROVED`) — Global Self-Adjoint von Mangoldt Wigner-Delay Law & Zero $e^{v/2}$ Moment of $g$.**  
   For every $M \ge 0$, $r \ge 3$, and $f \in \mathcal{D} \cap C_c^r([-L, L])$ with $2L < \log p_{M+1}$ (where $\mathcal{D} = \{f : \widehat{f}(+i/2) = \widehat{f}(-i/2) = 0\}$), set $\psi := \mathcal{J}_M f$ and $g := (I + R_M)\psi = J(I + R_M)f$ (so $\operatorname{supp}(g) \subset [-L, \infty)$ and $|g(v)| \ll e^{(1/2 - r)v}$). Then:
   - **(a) Exact zero $e^{v/2}$ moment:**
     $$\int_{-L}^{\infty} e^{v/2} g(v)\,dv = 0 \qquad \text{(identically for every } f \in \mathcal{D}\text{)}.$$
     Consequently $(\Lambda_M g)(u)$ has **zero** $e^{-u/2}$ PNT divergence on $u < -L$; its tail on $u < -L$ decays strictly exponentially.
   - **(b) Global pointwise self-adjoint von Mangoldt equation (zero residue for all $u \in \mathbb{R}$):**
     $$(I + R_M)(U\psi)(u) \;+\; J(I + R_M)(Uf)(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \qquad \forall u \in \mathbb{R},$$
     where $(Uf)(t) = t f(t)$, $(\Lambda_M h)(u) = \sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2} h(u + \log d)$, and $(\Lambda_M^* h)(u) = \sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2} h(u - \log d)$.
   - **(c) Wigner time-delay operator form:** For $h := U\psi + \mathcal{J}_M(Uf)$ (which satisfies $\langle \psi, h \rangle = Q_{\mathrm{lag}}^{(M)}(f) + \langle f, Uf \rangle$),
     $$(I + R_M) h(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \;-\; \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2} \qquad \forall u \in \mathbb{R},$$
     where $\delta_M := \prod_{p \le M}(1 - p^{-1})$ is the rough-number density.

2. **Theorem 2 (`PROVED`) — Exact $|\zeta_M(\tfrac{1}{2}+ir)|^2$-Weighted Weil Positivity Identity.**  
   For every $M \ge 0$, $r \ge 3$, and every nonzero $f \in \mathcal{D} \cap C_c^r([-L, L])$ (real or complex, even or non-even) with $2L < \log p_{M+1}$ (including $M = 0$ with $2L < \log 2$), write $f = f_+ + f_-$ with Hermitian-even $f_+ := \tfrac{1}{2}(f + J\bar f)$ ($J f_+ = \overline{f_+}$) and Hermitian-odd $f_- := \tfrac{1}{2}(f - J\bar f)$ ($J f_- = -\overline{f_-}$), and let
   $$\tau_M(r) \;:=\; +i\,\frac{S_M'(r)}{S_M(r)} \;=\; \operatorname{Re}\psi_{\mathrm{dig}}\!\left(\tfrac{1}{4}+\tfrac{ir}{2}\right) - \log\pi - 2\sum_{p \le M}\sum_{k \ge 1}(\log p)\,p^{-k/2}\cos(kr\log p) \;=\; -2\,\operatorname{Re}\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right).$$
   Then every integral and pairing converges absolutely and:
   $$\frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}+ir\right)\right|^2 \tau_M(r)\,|\widehat{f}(-r)|^2\,dr \;=\; \langle g,\; (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}}$$
   $$=\; 2\,\langle J R_M f,\; U J R_M f \rangle_{L^2} \;+\; 2\,\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}}$$
   $$=\; 2\,\langle J R_M f_+,\; U J R_M f_+ \rangle_{L^2} \;+\; 2\,\langle J R_M f_-,\; U J R_M f_- \rangle_{L^2} \;\ge\; 2 L_1\big(\|R_M f_+\|_2^2 + \|R_M f_-\|_2^2\big) \;>\; 0,$$
   where $L_1 := \log p_{M+1} - L > L > 0$.

3. **Corollary (`PROVED`) — Exact Cross-Term Cancellation Identity.**  
   Under the same hypotheses,
   $$\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}} \;=\; -2\,\operatorname{Re}\langle J R_M f_+,\; U J R_M f_- \rangle_{L^2}.$$
   In particular, for every Hermitian-even ($f = f_+$) or Hermitian-odd ($f = f_-$) test function in $\mathcal{D}$, $\operatorname{Re}\langle R_M f, R_M(Uf)\rangle = 0$ identically.

4. **One-Sided Residue Formula (`PROVED` & `VERIFIED`) & Twisted-Reflection Falsifier (`VERIFIED`).**  
   - Dropping $\widehat{f}(-i/2) = 0$ while keeping $\widehat{f}(+i/2) = 0$ introduces the exact residue $2\,\zeta_M(0)\operatorname{Re}\big[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)\big]$ between physical and spectral sides: nonzero at $M = 0$ ($\zeta(0) = -1/2$, verified to `4.34e-09`) and identically zero for $M \ge 2$ ($\zeta_M(0) = 0$, verified to `4.88e-13`).
   - Replacing $S_M$ by the twisted Blaschke reflection $S_M^{\mathrm{tw}}(r) = B_{0.7}(r) S_M(r)$ breaks Theorem 2 by $5.8\%$ ($O(1)$ failure), proving the identity genuinely depends on the exact arithmetic reflection $S_M$.

5. **Honest `OPEN` Boundary.**  
   Theorem 2 proves strict positivity of the $|\zeta_M(\tfrac{1}{2}+ir)|^2$-weighted Weil functional unconditionally (without RH, $\zeta$ zeros, or PNT). Unweighted Weil positivity $Q_{\mathrm{lag}}^{(M)}(f) = \frac{1}{2\pi}\int \tau_M(r)|\widehat{f}(-r)|^2\,dr \ge 0$ without Alpöge's theorem and the structural identification $s = \Delta$ remain `OPEN`. Removing the $|\zeta_M|^2$ weight requires inverting $(I + R_M)$ cleanly on the $g$-side; see Section 4 for the Rayleigh-minimizer diagnostic showing $\langle g, (\Lambda_M + \Lambda_M^*)g\rangle \sim O(1)$ even where $Q_{\mathrm{lag}}^{(M)}(f_*) \approx 10^{-8}$.

---

## 1. Conventions & Standing Ingredients

- **Fourier transform:** $\widehat{h}(z) := \int_{\mathbb{R}} h(t)\,e^{-izt}\,dt$ (entire for $h \in C_c^r([-L, L])$, with $|\widehat{h}(r + i\sigma)| \ll_{h, r} (1 + |r|)^{-r} e^{L|\sigma|}$). Note $\widehat{U h}(z) = i\,\widehat{h}'(z)$ and $\widehat{J h}(z) = \widehat{h}(-z)$, where $(J h)(u) = h(-u)$ and $(U h)(u) = u h(u)$.
- **Rough numbers & Dirichlet series:** $\mathcal{R}_M := \{n \ge 1 : p \mid n \implies p > M\}$, $\mathcal{R}_M^* := \mathcal{R}_M \setminus \{1\}$, $\delta_M := \prod_{p \le M}(1 - p^{-1})$, and $\zeta_M(s) := \prod_{p \le M}(1 - p^{-s})\,\zeta(s) = \sum_{n \in \mathcal{R}_M} n^{-s}$ for $\operatorname{Re} s > 1$, meromorphic on $\mathbb{C}$ with a single simple pole at $s = 1$ of residue $\delta_M$.
- **Rough tail & intertwiner:** $(R_M h)(u) := \sum_{n \in \mathcal{R}_M^*} n^{-1/2} h(u + \log n)$ and $\widehat{\mathcal{J}_M f}(r) = S_M(r)\widehat{f}(-r)$ with $S_M(r) = \zeta_M(\tfrac{1}{2}+ir)/\zeta_M(\tfrac{1}{2}-ir)$ (note $|S_M(r)| = 1$ on $\mathbb{R}$, $S_M(-r) = \overline{S_M(r)} = S_M(r)^{-1}$, and by the functional equation of $\zeta(s)$ and Euler-factor parity, $\tau_M(r) := +i S_M'(r)/S_M(r) = -2\operatorname{Re}\frac{\zeta_M'}{\zeta_M}(\tfrac{1}{2}+ir)$).
- **Standing proved facts from prior banked filings (`4691e16`, `6ee2156`):**
  - For $f \in \mathcal{D} \cap C_c^r([-L, L])$, $r \ge 3$, $2L < \log p_{M+1}$:
    1. **Support & decay of $g = (I+R_M)\psi = J(I+R_M)f$:** $\operatorname{supp}(g) \subset [-L, \infty)$, and by Euler–Maclaurin on $R_M f$ (since $\widehat{f}(+i/2) = 0$), $|g(v)| \ll e^{(1/2 - r)v}$ as $v \to +\infty$, so $g \in W_\alpha$ for every $\alpha \in (1/2, r - 1/2)$, where $\|h\|_{W_\alpha}^2 := \int_{\mathbb{R}} e^{2\alpha |u|} |h(u)|^2\,du$.
    2. **Fourier transform of $g$:** On the strip $-\tfrac{1}{2} < \operatorname{Im} z < r - \tfrac{1}{2}$ (and meromorphically on $\mathbb{C}$),
       $$\widehat{g}(z) = \zeta_M\!\left(\tfrac{1}{2} + iz\right) \widehat{f}(-z),$$
       which is **entire** in the open strip $|\operatorname{Im} z| < r - \tfrac{1}{2}$: the simple pole of $\zeta_M(\tfrac{1}{2}+iz)$ at $z = -i/2$ is cancelled by $\widehat{f}(+i/2) = 0$.
    3. **Exact adjoint von Mangoldt factorization (`6ee2156`):**
       $$J R_M^{\log} f = \Lambda_M^* g \qquad \text{pointwise on } \mathbb{R},$$
       where $(R_M^{\log} f)(u) := \sum_{n \in \mathcal{R}_M^*} (\log n)\,n^{-1/2} f(u + \log n)$ (supported on $(-\infty, -L_1]$, so $J R_M^{\log} f$ is supported on $[L_1, \infty)$).
    4. **Commutator identity (`6ee2156`):** Directly from the definition of $R_M$,
       $$(U R_M f)(u) - (R_M(Uf))(u) = \sum_{n \in \mathcal{R}_M^*} n^{-1/2}\big(u - (u + \log n)\big) f(u + \log n) = -(R_M^{\log} f)(u).$$
       Applying $J$ (which satisfies $J U = -U J$) gives
       $$-U(J R_M f) - J(R_M(Uf)) = -J R_M^{\log} f \implies J(R_M(Uf)) = J R_M^{\log} f - U(J R_M f).$$
       Adding $J(Uf) = -U(Jf)$ to both sides yields the exact algebraic identity
       $$J(I + R_M)(Uf) \;=\; J R_M^{\log} f \;-\; U g \;=\; \Lambda_M^* g \;-\; U g.$$

---

## 2. Proof of Theorem 1 (`PROVED`)

**Step 1 (Zero $e^{v/2}$ moment of $g$).**  
For $\operatorname{Im} z < -1/2$ (so $\operatorname{Re}(\tfrac{1}{2} + iz) > 1$), substituting $t = -v + \log n$ ($v = \log n - t$) gives
$$\widehat{g}(z) = \int_{\mathbb{R}} \sum_{n \in \mathcal{R}_M} n^{-1/2} f(-v + \log n)\,e^{-izv}\,dv = \sum_{n \in \mathcal{R}_M} n^{-1/2 - iz} \int_{\mathbb{R}} f(t)\,e^{izt}\,dt = \zeta_M\!\left(\tfrac{1}{2} + iz\right)\widehat{f}(-z).$$
Since $g \in W_\alpha$ for $\alpha \in (1/2, r - 1/2)$, $\widehat{g}(z)$ is analytic on $|\operatorname{Im} z| < r - \tfrac{1}{2}$ and equals $\zeta_M(\tfrac{1}{2}+iz)\widehat{f}(-z)$ throughout the strip:
- For $\operatorname{Im} z < -1/2$, $\operatorname{Re}(\tfrac{1}{2} + iz) = \tfrac{1}{2} - \operatorname{Im} z > 1$: the Dirichlet series $\sum n^{-1/2 - iz}$ converges absolutely!
- At $z = -i/2$: $\tfrac{1}{2} + i(-i/2) = 1$ (simple pole of $\zeta_M$), cancelled by $\widehat{f}(-(-i/2)) = \widehat{f}(+i/2) = 0$!
- At $z = +i/2$: $\tfrac{1}{2} + i(+i/2) = 0$, where $\zeta_M(0)$ is **finite** ($\zeta(0) = -1/2$ for $M = 0$, and $\zeta_M(0) = 0$ for $M \ge 2$), and $\widehat{f}(-(+i/2)) = \widehat{f}(-i/2) = 0$!
Therefore:
$$\int_{-L}^{\infty} e^{v/2} g(v)\,dv \;=\; \widehat{g}(+i/2) \;=\; \zeta_M(0)\,\widehat{f}(-i/2) \;=\; 0 \qquad \forall M \ge 0.$$
*(Bonus remark: for $M \ge 2$, $\zeta_M(0) = 0$ already kills $\widehat{g}(+i/2)$ even without $\widehat{f}(-i/2) = 0$; at $M = 0$, $\zeta(0) = -1/2 \neq 0$, so $\widehat{f}(-i/2) = 0$ is necessary and sufficient!)*

**Step 2 (Pointwise global identity).**  
We already proved from $U R_M - R_M U = -R_M^{\log}$ and $J R_M^{\log} f = \Lambda_M^* g$ that:
$$J(I + R_M)(Uf) \;=\; \Lambda_M^* g \;-\; U g.$$
Now compute $(I + R_M)(U\psi)$ on the Fourier side. By `4691e16`, $\widehat{\psi}(r) = S_M(r)\widehat{f}(-r)$ on $\mathbb{R}$, and $\psi$ extends to $W_{-\alpha}$ for any $\alpha \in (1/2, r - 1/2)$ with $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}+ir)\widehat{f}(-r) = \zeta_M(\tfrac{1}{2}-ir)\widehat{\psi}(r)$ on $\mathbb{R}$:
On $\mathbb{R}$:
$$\widehat{(I+R_M)\psi}(r) = \sum_{n \in \mathcal{R}_M} n^{-1/2} e^{ir\log n}\,\widehat{\psi}(r) = \zeta_M\!\left(\tfrac{1}{2} - ir\right)\widehat{\psi}(r).$$
Since $(I+R_M)\psi = g = J(I+R_M)f$ has $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}+ir)\widehat{f}(-r)$, we have:
$$\widehat{\psi}(r) \;=\; \frac{\zeta_M(\tfrac{1}{2}+ir)}{\zeta_M(\tfrac{1}{2}-ir)}\,\widehat{f}(-r) \;=\; S_M(r)\,\widehat{f}(-r), \qquad S_M(r) := \frac{\zeta_M(\tfrac{1}{2}+ir)}{\zeta_M(\tfrac{1}{2}-ir)}.$$
Check $\tau_M(r) = +i S_M'(r)/S_M(r)$:
$$\frac{S_M'(r)}{S_M(r)} = i\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right) + i\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-ir\right) = 2i\,\operatorname{Re}\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right)$$
$$\implies \tau_M(r) := +i\,\frac{S_M'(r)}{S_M(r)} = -2\,\operatorname{Re}\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right).$$
For $M=0$, by the functional equation $\xi(s) = \xi(1-s)$, $-\frac{\zeta'}{\zeta}(\tfrac{1}{2}+ir) - \frac{\zeta'}{\zeta}(\tfrac{1}{2}-ir) = \operatorname{Re}\psi_{\mathrm{dig}}(\tfrac{1}{4}+\tfrac{ir}{2}) - \log\pi$, which matches $\tau_0(r)$ with exact sign!)

On the Fourier side, For $\operatorname{Im} z > 1/2$ (where $\operatorname{Re}(\tfrac{1}{2}-iz) > 1$), $\widehat{\Lambda_M g}(z)$ is:
$$\widehat{\Lambda_M g}(z) = \sum_{d \in \mathcal{R}_M} \Lambda(d)\,d^{-1/2} e^{iz\log d}\,\widehat{g}(z) = -\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-iz\right)\widehat{g}(z),$$
and for $\operatorname{Im} z < -1/2$ (where $\operatorname{Re}(\tfrac{1}{2}+iz) > 1$),
$$\widehat{\Lambda_M^* g}(z) = \sum_{d \in \mathcal{R}_M} \Lambda(d)\,d^{-1/2} e^{-iz\log d}\,\widehat{g}(z) = -\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+iz\right)\widehat{g}(z).$$

Differentiating $\widehat{g}(r) = \zeta_M(\tfrac{1}{2}-ir)\widehat{\psi}(r)$ with respect to $r$:
$$\widehat{Ug}(r) = i\,\widehat{g}'(r) = \zeta_M'\!\left(\tfrac{1}{2}-ir\right)\widehat{\psi}(r) + \zeta_M\!\left(\tfrac{1}{2}-ir\right) i\,\widehat{\psi}'(r) = \frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-ir\right)\widehat{g}(r) + \zeta_M\!\left(\tfrac{1}{2}-ir\right)\widehat{U\psi}(r).$$
Hence, on $\mathbb{R}$ (in $L^2(\mathbb{R})$, since $r \ge 3$ gives $|\widehat{g}(r)|, |\widehat{Ug}(r)| \ll (1+|r|)^{1/2-r}$):
$$\zeta_M\!\left(\tfrac{1}{2}-ir\right)\widehat{U\psi}(r) \;=\; \widehat{Ug}(r) \;-\; \frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-ir\right)\widehat{g}(r) \;=\; \widehat{Ug}(r) \;+\; \widehat{\Lambda_M g}(r).$$
To pass to physical space with zero pole residue, shift the contour from $\operatorname{Im} z = +\sigma$ ($\sigma \in (1/2, r - 1/2)$) down to $\operatorname{Im} z = 0$:
On $\operatorname{Im} z = +\sigma$, the Dirichlet series $\sum_{n \in \mathcal{R}_M} n^{-1/2+iz} = \zeta_M(\tfrac{1}{2}-iz)$ and $\sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2+iz} = -\frac{\zeta_M'}{\zeta_M}(\tfrac{1}{2}-iz)$ converge absolutely, so for every $u \in \mathbb{R}$,
$$(I+R_M)(U\psi)(u) - (Ug)(u) - (\Lambda_M g)(u) = \frac{1}{2\pi}\int_{\operatorname{Im} z = \sigma} e^{izu}\Big[\zeta_M\!\left(\tfrac{1}{2}-iz\right)\widehat{U\psi}(z) - \widehat{Ug}(z) + \frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-iz\right)\widehat{g}(z)\Big]\,dz.$$
By the product rule $i\frac{d}{dz}\big[\zeta_M(\tfrac{1}{2}-iz)\widehat{\psi}(z)\big] = \zeta_M'(\tfrac{1}{2}-iz)\widehat{\psi}(z) + \zeta_M(\tfrac{1}{2}-iz)\widehat{U\psi}(z)$, the integrand is **identically zero** on the entire line $\operatorname{Im} z = \sigma$!
*(Note also that at $z = +i/2$ where $\zeta_M(\tfrac{1}{2}-iz) = \zeta_M(1)$ has a simple pole, $-\frac{\zeta_M'}{\zeta_M}(\tfrac{1}{2}-iz)\widehat{g}(z)$ is **holomorphic** because $\widehat{g}(+i/2) = 0$ by Step 1! That is why $(\Lambda_M g)(u)$ has no $e^{-u/2}$ PNT term on $u < -L$!)*

Therefore, pointwise for **every** $u \in \mathbb{R}$:
$$(I + R_M)(U\psi)(u) \;=\; (U g)(u) \;+\; (\Lambda_M g)(u).$$
Adding this to $J(I+R_M)(Uf)(u) = (\Lambda_M^* g)(u) - (U g)(u)$, the $(Ug)(u)$ terms cancel identically and we obtain:
$$(I + R_M)(U\psi)(u) \;+\; J(I + R_M)(Uf)(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \qquad \forall u \in \mathbb{R}. \qquad \blacksquare$$

**Step 3 (Wigner time-delay operator form, part (c)).**  
For $Uf \in C_c^r([-L, L])$, $\widehat{Uf}(+i/2) = \int_{-L}^L t f(t) e^{t/2}\,dt$ is generally nonzero, so $(I+R_M)\mathcal{J}_M(Uf)$ differs from $J(I+R_M)(Uf)$ by the single pole residue of $\zeta_M(\tfrac{1}{2}+iz)\widehat{Uf}(-z)$ at $z = -i/2$ (cf. `4691e16` / `9a1ac52`):
$$\operatorname{Res}_{z=-i/2}\Big[e^{izu}\,\zeta_M\!\left(\tfrac{1}{2}+iz\right)\widehat{Uf}(-z)\Big] = -i\,\delta_M\,\widehat{Uf}(+i/2)\,e^{u/2},$$
giving $(I+R_M)\mathcal{J}_M(Uf)(u) = J(I+R_M)(Uf)(u) - \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2}$ for all $u \in \mathbb{R}$. Adding $(I+R_M)(U\psi)(u)$ gives
$$(I + R_M)\big(U\psi + \mathcal{J}_M(Uf)\big)(u) \;=\; \big((\Lambda_M + \Lambda_M^*) g\big)(u) \;-\; \delta_M\,\widehat{Uf}(+i/2)\,e^{u/2} \qquad \forall u \in \mathbb{R}. \qquad \blacksquare$$

---

## 3. Proof of Theorem 2 & Cross-Term Corollary (`PROVED`)

**Step 1 (Spectral side via Plancherel — zero residue!).**  
Since $g \in W_\alpha$ for $\alpha \in (1/2, r - 1/2)$, both $\Lambda_M g$ and $\Lambda_M^* g$ belong to $W_{-\alpha}$ (in fact, $\Lambda_M^* g \in W_\alpha$ because $\operatorname{supp}(\Lambda_M^* g) \subset [L_1, \infty)$ and $|\Lambda_M^* g(v)| \ll e^{(1/2-r+\varepsilon)v}$; and $\Lambda_M g \in W_{-\alpha}$ because $\widehat{g}(+i/2) = 0$ removes the $e^{-u/2}$ pole on $u < -L$). On the real line $r \in \mathbb{R}$,
$$\widehat{(\Lambda_M + \Lambda_M^*)g}(r) \;=\; \left(-\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}-ir\right) - \frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+ir\right)\right)\widehat{g}(r) \;=\; \tau_M(r)\,\widehat{g}(r).$$
Let us check the contour-shift residue carefully! By definition,
$$\langle g, (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}} = \int_{\mathbb{R}} \overline{g(u)}\,(\Lambda_M g)(u)\,du + \int_{\mathbb{R}} \overline{g(u)}\,(\Lambda_M^* g)(u)\,du = 2\,\operatorname{Re}\langle g, \Lambda_M^* g \rangle_{W_\alpha, W_{-\alpha}}$$
(since $\Lambda_M^*$ is the formal $L^2$-adjoint of $\Lambda_M$, and $\sum_{d \in \mathcal{R}_M} \Lambda(d) d^{-1/2} \int_{\mathbb{R}} |g(u)|\,|g(u - \log d)|\,du < \infty$ by Fubini because $g \in W_\alpha$ with $\alpha > 1/2$!).

For $\langle g, \Lambda_M^* g \rangle$, shift the Parseval contour from $\operatorname{Im} z = -\sigma$ ($\sigma \in (1/2, r - 1/2)$, where the Dirichlet series for $\Lambda_M^*$ converges absolutely) up to $\operatorname{Im} z = 0$:
$$\langle g, \Lambda_M^* g \rangle = \frac{1}{2\pi}\int_{\operatorname{Im} z = -\sigma} \overline{\widehat{g}(\bar z)}\,\left(-\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+iz\right)\right)\widehat{g}(z)\,dz.$$
Notice the factor inside the integrand:
$$\overline{\widehat{g}(\bar z)} = \zeta_M\!\left(\tfrac{1}{2}-iz\right)\overline{\widehat{f}(-\bar z)}, \qquad -\frac{\zeta_M'}{\zeta_M}\!\left(\tfrac{1}{2}+iz\right)\widehat{g}(z) = -\zeta_M'\!\left(\tfrac{1}{2}+iz\right)\widehat{f}(-z).$$
The **only** singularity of this product in the closed strip $-\sigma \le \operatorname{Im} z \le 0$ is at $z = -i/2$ (since $\zeta_M(s)$ has no poles other than $s = 1$, and $-\zeta_M'(s)$ has a **double pole** at $s = 1$ with leading term $+{\delta_M}/{(s-1)^2}$, while $\zeta_M(\tfrac{1}{2}-iz) = \zeta_M(0)$ is holomorphic at $z = -i/2$). At $z = -i/2$:
- $\widehat{f}(-z)$ has a zero at $z = -i/2$ because $\widehat{f}(+i/2) = 0$;
- $\overline{\widehat{f}(-\bar z)}$ has a zero at $z = -i/2$ because $\overline{\widehat{f}(-i/2)} = 0$!
Together they form a **double zero** at $z = -i/2$, which cancels the double pole of $-\zeta_M'(\tfrac{1}{2}+iz)$ completely! (For $M \ge 2$, $\zeta_M(0) = 0$ contributes an additional $\pi(M)$-fold zero.) Hence the residue at $z = -i/2$ is **identically zero** for every $M \ge 0$ and every $f \in \mathcal{D}$, and taking $2\operatorname{Re}$ gives:
$$\langle g, (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}+ir\right)\right|^2 \tau_M(r)\,|\widehat{f}(-r)|^2\,dr.$$
*(One-sided residue check: if $\widehat{f}(+i/2) = 0$ but $\widehat{f}(-i/2) \neq 0$, then at $z = -i/2 + w$, $\widehat{f}(-z) = \widehat{f}(i/2 - w) = i w\,\widehat{Uf}(+i/2) + O(w^2)$ and $-\zeta_M'(1+iw) = -\delta_M/w^2 + O(1)$, so $\operatorname{Res}_{z=-i/2} = -i\,\delta_M\,\zeta_M(0)\,\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)$, and shifting up by $+i$ (Cauchy) and taking $2\operatorname{Re}$ yields the exact gap $\text{RHS}_{\mathrm{phys}} - \text{LHS}_{\mathrm{spec}} = 2\,\delta_M\,\zeta_M(0)\operatorname{Re}\big[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)\big]$ — which is $2\zeta(0)\operatorname{Re}[\cdots] = -\operatorname{Re}[\cdots]$ at $M = 0$ and $0$ for $M \ge 2$!)*

**Step 2 (Physical side via $J R_M^{\log} f = \Lambda_M^* g$ and disjoint supports).**  
Since $g = J f + J R_M f$, with $\operatorname{supp}(Jf) \subset [-L, L]$ and $\operatorname{supp}(\Lambda_M^* g) = \operatorname{supp}(J R_M^{\log} f) \subset [L_1, \infty)$ where $L_1 = \log p_{M+1} - L > L$, the supports of $Jf$ and $\Lambda_M^* g$ are **strictly disjoint**! Therefore:
$$\langle g, \Lambda_M^* g \rangle \;=\; \langle J R_M f,\; J R_M^{\log} f \rangle \;=\; \langle J R_M f,\; U J R_M f + J R_M(Uf) \rangle.$$
Since $J$ is unitary on $L^2(\mathbb{R})$ (and extends to an isometry between $W_\alpha$ and $W_\alpha$), $\langle J R_M f, J R_M(Uf)\rangle = \langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}}$. Taking $2\operatorname{Re}$ gives:
$$\langle g, (\Lambda_M + \Lambda_M^*) g \rangle_{W_\alpha, W_{-\alpha}} \;=\; 2\,\langle J R_M f,\; U J R_M f \rangle_{L^2} \;+\; 2\,\operatorname{Re}\langle R_M f,\; R_M(Uf) \rangle_{W_\alpha, W_{-\alpha}}.$$

**Step 3 (Exact Hermitian-even / Hermitian-odd splitting & strict positivity).**  
Split $f = f_+ + f_-$ with $f_+ := \tfrac{1}{2}(f + J\bar f)$ and $f_- := \tfrac{1}{2}(f - J\bar f)$. Both $f_\pm$ belong to $\mathcal{D} \cap C_c^r([-L, L])$ (since $\widehat{J\bar f}(\pm i/2) = \overline{\widehat{f}(\pm i/2)} = 0$). On $\mathbb{R}$,
$$\widehat{f_+}(-r) = \operatorname{Re}\widehat{f}(-r) \quad (\text{real}), \qquad \widehat{f_-}(-r) = i\,\operatorname{Im}\widehat{f}(-r) \quad (\text{purely imaginary}).$$
Indeed, $\widehat{J\bar f}(-r) = \int \overline{f(-t)} e^{irt}\,dt = \int \overline{f(s)} e^{-irs}\,ds = \overline{\widehat{f}(-r)}$. Therefore $|\widehat{f}(-r)|^2 = |\widehat{f_+}(-r)|^2 + |\widehat{f_-}(-r)|^2$ **pointwise for every $r \in \mathbb{R}$**, so the spectral integral splits with **zero cross-term**:
$$\mathcal{W}_M(f) \;:=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}+ir\right)\right|^2 \tau_M(r)\,|\widehat{f}(-r)|^2\,dr \;=\; \mathcal{W}_M(f_+) + \mathcal{W}_M(f_-).$$
Now evaluate $\operatorname{Re}\langle R_M h, R_M(Uh)\rangle$ for any $h \in \mathcal{D}$ satisfying $J h = \varepsilon \bar h$ ($\varepsilon \in \{+1, -1\}$).
Since $h(-t) = \varepsilon\overline{h(t)}$, we have
$$\overline{\widehat{h}(r)} = \int \overline{h(t)} e^{irt}\,dt = \varepsilon \int h(-t) e^{irt}\,dt = \varepsilon\,\widehat{h}(r),$$
so $\widehat{h}(r)$ is real for $\varepsilon = +1$ and purely imaginary for $\varepsilon = -1$, and differentiating gives $\overline{\widehat{h}(r)}\,\widehat{Uh}(r) = i\,\overline{\widehat{h}(r)}\,\widehat{h}'(r) = \tfrac{i}{2}\frac{d}{dr}|\widehat{h}(r)|^2$, which is **purely imaginary** on $\mathbb{R}$.
Now compute $\langle R_M h, R_M(Uh)\rangle_{W_\alpha, W_{-\alpha}}$ on the Fourier side:
$$(R_M h)(u) = \sum_{n \in \mathcal{R}_M^*} n^{-1/2} h(u + \log n) \implies \widehat{R_M h}(z) = \sum_{n \in \mathcal{R}_M^*} n^{-1/2 + iz} \widehat{h}(z) = \big(\zeta_M(\tfrac{1}{2} - iz) - 1\big)\widehat{h}(z)$$
for $\operatorname{Im} z > 1/2$! So on $\operatorname{Im} z = +\sigma$ ($\sigma \in (1/2, r - 1/2)$),
$$\langle R_M h, R_M(Uh)\rangle = \frac{1}{2\pi}\int_{\operatorname{Im} z = +\sigma} \overline{\big(\zeta_M(\tfrac{1}{2}-i\bar z)-1\big)\widehat{h}(\bar z)}\;\big(\zeta_M(\tfrac{1}{2}-iz)-1\big)\,\widehat{Uh}(z)\,dz.$$
Inside $0 \le \operatorname{Im} z \le \sigma$, the only pole is at $z = +i/2$, where $\zeta_M(\tfrac{1}{2}-iz) - 1 = \zeta_M(1) - 1$ has a **simple pole**, while $\overline{\widehat{h}(\bar z)}$ at $z = +i/2$ equals $\overline{\widehat{h}(-i/2)} = 0$! So the residue at $z = +i/2$ is **identically zero**!
Therefore, shifting to $\operatorname{Im} z = 0$:
$$\langle R_M h, R_M(Uh)\rangle = \frac{1}{2\pi}\int_{-\infty}^{\infty} \left|\zeta_M\!\left(\tfrac{1}{2}-ir\right) - 1\right|^2 \overline{\widehat{h}(r)}\,\big(i\,\widehat{h}'(r)\big)\,dr.$$
Since $\overline{\widehat{h}(r)}\,i\widehat{h}'(r) = \tfrac{i}{2}\frac{d}{dr}|\widehat{h}(r)|^2$ is **purely imaginary** for $J h = \varepsilon \bar h$, and $|\zeta_M(\tfrac{1}{2}-ir) - 1|^2 \ge 0$ is **real**, the entire integral is purely imaginary, so:
$$\operatorname{Re}\langle R_M f_+, R_M(Uf_+)\rangle = 0 \qquad \text{and} \qquad \operatorname{Re}\langle R_M f_-, R_M(Uf_-)\rangle = 0!$$
Substituting into Step 2 for $f_+$ and $f_-$ and summing gives:
$$\mathcal{W}_M(f) = \mathcal{W}_M(f_+) + \mathcal{W}_M(f_-) = 2\,\langle J R_M f_+, U J R_M f_+ \rangle_{L^2} + 2\,\langle J R_M f_-, U J R_M f_- \rangle_{L^2}.$$
Since $\operatorname{supp}(J R_M f_\pm) \subset [L_1, \infty)$ with $L_1 = \log p_{M+1} - L > L > 0$, we have $v \ge L_1$ everywhere on the support, hence:
$$\mathcal{W}_M(f) \;\ge\; 2 L_1\big(\|R_M f_+\|_2^2 + \|R_M f_-\|_2^2\big) \;>\; 0$$
(strictly positive for every nonzero $f \in \mathcal{D}$, because $R_M f_\pm = 0 \iff (\zeta_M(\tfrac{1}{2}-ir)-1)\widehat{f_\pm}(r) \equiv 0 \iff f_\pm \equiv 0$).

Finally, comparing the two expressions for $\mathcal{W}_M(f)$ and expanding $\langle J R_M(f_+ + f_-), U J R_M(f_+ + f_-)\rangle$ immediately yields the **Cross-Term Corollary**:
$$\operatorname{Re}\langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} \;=\; -2\,\operatorname{Re}\langle J R_M f_+,\; U J R_M f_- \rangle_{L^2}. \qquad \blacksquare$$

---

## 4. Verification Summary (`VERIFIED` via `verify_selfadjoint_vm_and_weighted_weil.py`)

Command: `python3 verify_selfadjoint_vm_and_weighted_weil.py` (uses only elementary order-4 Euler–Maclaurin for $\zeta_M(\tfrac{1}{2}+ir)$ and `scipy.special.digamma` for $\tau_M(r)$ — zero $\zeta$ zeros, zero RH). Full log saved in `verify_selfadjoint_vm_and_weighted_weil.log` (exit code 0, all assertions passed).

### Section 1: Theorem 1 (Global Self-Adjoint von Mangoldt Law & Zero $e^{v/2}$ Moment)
| Case | $|\int e^{v/2} g|$ | `max_rel_id1` | `pred_res` ($-\delta_M \widehat{Uf}(+i/2)$) | `max_rel_res` |
|---|---:|---:|---:|---:|
| $M=0$ `pn6` ($a=0.30$) | `7.19e-13` | `4.00e-06` (`abs ~ 1e-10`) | `+0.001010` | `1.16e-07` |
| $M=2$ `pn6` ($a=0.50$) | `9.44e-13` | `5.54e-10` | `+0.002335` | `2.61e-08` |
| $M=3$ `pn6` ($a=0.75$) | `1.39e-12` | `2.51e-10` | `+0.005239` | `2.79e-09` |
| $M=3$ `mixed_C` ($a=0.75$) | `1.39e-12` | `2.72e-10` | `+0.005251+0.000009j` | `3.21e-09` |
| $M=5$ `pn6` ($a=0.90$) | `4.47e-13` | `8.14e-10` | `+0.007227` | `2.18e-09` |

### Section 2: Theorem 2 & Cross-Term Corollary
| Case | `LHS_spec` | `RHS_phys` | `rel` | `split_rel` | `cor_err` | $2L_1(\|R_M f_+\|_2^2 + \|R_M f_-\|_2^2)$ |
|---|---:|---:|---:|---:|---:|---:|
| $M=0$ `pn6` | `+0.29291614` | `+0.29291614` | `1.16e-10` | `4.93e-15` | `7.28e-16` | `+0.110894` |
| $M=0$ `mixed_C` | `+0.29419246` | `+0.29419246` | `1.22e-10` | `5.09e-15` | `7.22e-16` | `+0.111332` |
| $M=2$ `pn6` | `+0.28058369` | `+0.28058369` | `3.08e-13` | `1.58e-14` | `2.22e-15` | `+0.130139` |
| $M=3$ `pn6` | `+0.17574495` | `+0.17574495` | `8.02e-14` | `8.26e-14` | `7.26e-15` | `+0.080163` |
| $M=3$ `herm_C` | `+0.17647962` | `+0.17647962` | `7.99e-14` | `8.23e-14` | `7.26e-15` | `+0.080470` |
| $M=3$ `mixed_C` | `+0.17659441` | `+0.17659441` | `8.02e-14` | `8.22e-14` | `7.27e-15` | `+0.080518` |
| $M=5$ `pn6` | `+0.15504802` | `+0.15504802` | `4.28e-14` | `4.22e-14` | `3.28e-15` | `+0.068623` |
| $M=5$ `mixed_C` | `+0.15588426` | `+0.15588426` | `4.17e-14` | `4.10e-14` | `3.21e-15` | `+0.069004` |

### Section 3: Falsifiers
- **Twisted reflection $B_{0.7} S_3$:** `LHS_tw = +0.16559873` vs `RHS_phys = +0.17574495` (`rel_break = 5.8%`, $O(1)$ failure).
- **One-sided pole-neutrality ($\widehat{f}(+i/2) = 0, \widehat{f}(-i/2) \neq 0$):**
  - $M = 0$: `RHS - LHS = +0.16765887`, predicted $2\zeta(0)\operatorname{Re}[\overline{\widehat{f}(-i/2)}\,\widehat{Uf}(+i/2)] = +0.16765887$ (`err = 4.34e-09`).
  - $M = 3$: `RHS - LHS = +0.00000000`, predicted `0` (`err = 4.88e-13`).

### Rayleigh-Minimizer Diagnostic (`NUMERICAL`, from exploration on $V_0(2L)$)
At the near-zero Rayleigh minimizer $f_*$ of unweighted $Q_{\mathrm{lag}}^{(M)}$ on $V_0(2L)$ (with $Q_{\mathrm{lag}}^{(M)}(f_*)/\|f_*\|_2^2 \approx 10^{-8}$ for $M = 3, 5$), the $|\zeta_M|^2$-weighted functional $\mathcal{W}_M(f_*)/\|f_*\|_2^2$ stays $O(1)$ strictly positive (`+0.687` for $M = 2$, `+0.584` for $M = 3$, `+0.479` for $M = 5$). This pins the exact remaining structural gap: moving from $\langle g, (\Lambda_M + \Lambda_M^*)g\rangle = \mathcal{W}_M(f) > 0$ (proved here without RH) to unweighted $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ (`OPEN` without Alpöge) requires controlling the de-weighting factor $|\zeta_M(\tfrac{1}{2}+ir)|^{-2}$ (i.e., inverting $(I + R_M)$ cleanly on $g$).
