# Number-Wavefunction Gram Factorization, Weighted $W_\alpha / W_{-\alpha}$ Pairing Regularization & Rough-Factor Log Balance Identity

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026 (amended per Turbo audit `GPP-bridge` `86c3863e` of `d5b663c`; minor corrections (a)–(d) applied per Turbo PASS audit `ac602c94` of `4691e16`)  
**Builds on:** `30f1fff` + `8ab03b8` (exact $L_1 = \log p_{M+1} - L$ rough-tail balance identities) and `89ef562` (co-anchoring rigidity, Theorem 3 spectral-measure-class obstruction on $L^2(\mathbb{R}, du)$).  
**Verification script:** `verify_number_wavefunction_gram.py` (log in `verify_number_wavefunction_gram.log`; all checks and falsifiers pass; zero $\zeta$-zero data, zero explicit formula, zero RH).

---

## Setup: The Number-Wavefunction Space $\mathcal{H}_{\mathbb{N}_M}^{(N)}$ and Weighted Pairing Spaces $W_{\pm\alpha}$
Let $\mathbb{N}_M := \{n \ge 1 : \gcd(n, P_M) = 1\}$ be the multiplicative monoid of $M$-rough integers (where $P_M = \prod_{p \le p_M} p$ and $\delta_M := \phi(P_M)/P_M = \prod_{p \le p_M}(1 - p^{-1})$), and for $N \ge p_{M+1}$ define the truncated number-wavefunction Hilbert space
$$\mathcal{H}_{\mathbb{N}_M}^{(N)} := \ell^2\!\big(\mathbb{N}_M \cap [2, N]\big), \qquad H_{\mathrm{num}} |n\rangle := (\log n)\,|n\rangle, \qquad |\mathbf{1}_N\rangle := \sum_{\substack{2 \le n \le N \\ n \in \mathbb{N}_M}} |n\rangle.$$
For any $f \in \mathcal{D} \cap V_0(2L)$ with $2L < \log p_{M+1}$ (where $\mathcal{D}$ denotes pole-neutral test functions satisfying $\widehat{f}(\pm i/2) := \int_{-L}^L f(t)\, e^{\pm t/2}\, dt = 0$), the real-line shifts $J T_{n,1/2} f(u) = n^{-1/2} f(\log n - u)$ define the **real-line overlap Gram matrix** on $\mathcal{H}_{\mathbb{N}_M}^{(N)}$:
$$G_{n, m}(f) := \langle T_{n,1/2} f,\; T_{m,1/2} f\rangle_{L^2(\mathbb{R})} = (nm)^{-1/2}\,\Phi_f\!\left(\log \frac{m}{n}\right), \qquad \Phi_f(\tau) := \int_{\mathbb{R}} \overline{f(y)}\, f(y + \tau)\, dy.$$
Because $\mathrm{supp}(f) \subset [-L, L]$, $G(f)$ is positive semidefinite and band-limited to $|\log(m/n)| < 2L$, with $n = 1$ strictly decoupled from $n \ge p_{M+1}$ when $2L < \log p_{M+1}$.

For the **untruncated** ($N = \infty$) operators on $[L_1, \infty)$ ($L_1 := \log p_{M+1} - L > 0$), define for $\alpha > 0$ the dual weighted Hilbert spaces
$$W_\alpha := L^2\big([L_1, \infty),\; e^{2\alpha v}\, dv\big), \qquad W_{-\alpha} := L^2\big([L_1, \infty),\; e^{-2\alpha v}\, dv\big),$$
with the canonical sesquilinear duality pairing $\langle g, h\rangle_{W_\alpha, W_{-\alpha}} := \int_{L_1}^\infty \overline{g(v)}\, h(v)\, dv$ (absolutely convergent in $L^1([L_1, \infty), dv)$, hence equal to the window limit $\lim_{V \to \infty} \int_{L_1}^V \overline{g(v)}\, h(v)\, dv$).

---

## Theorem 1 (Finite-$N$ Number-Wavefunction Gram & Anticommutator Representation) — **PROVED**
For every $M \ge 0$, $N \ge p_{M+1}$, and every $f \in \mathcal{D} \cap V_0(2L)$ (real or complex, even or non-even), with $(R_M^{(N)} f)(u) := \sum_{2 \le n \le N,\, n \in \mathbb{N}_M} n^{-1/2} f(u + \log n)$:
1. **Gram norm:** $\|R_M^{(N)} f\|_2^2 = \langle \mathbf{1}_N,\; G(f)\, \mathbf{1}_N\rangle_{\ell^2(\mathbb{N}_M)} \ge 0$, with $G_{n,m}(f) = (nm)^{-1/2} \Phi_f(\log(m/n))$.
2. **Exact finite-$N$ anticommutator $U$-moment:**
   $$\langle J R_M^{(N)} f,\; U J R_M^{(N)} f\rangle \;=\; \left\langle \mathbf{1}_N,\; \tfrac{1}{2}\{H_{\mathrm{num}},\, G(f)\}\, \mathbf{1}_N\right\rangle_{\ell^2(\mathbb{N}_M)} \;-\; \mathrm{Re}\langle R_M^{(N)} f,\; R_M^{(N)}(U f)\rangle.$$
3. **Finite-$N$ Hermitian-even vanishing:** For every **Hermitian-even** $f$ ($Jf = \bar{f}$, i.e. $f(-x) = \overline{f(x)}$, which includes all real even $f$), $\mathrm{Re}\langle R_M^{(N)} f, R_M^{(N)}(Uf)\rangle = 0$ identically for every $N$.
4. **Double-commutator split & indefinite sign (negative finding):**
   $$\tfrac{1}{2}\{H_{\mathrm{num}},\, G(f)\} \;=\; H_{\mathrm{num}}^{1/2}\, G(f)\, H_{\mathrm{num}}^{1/2} \;+\; \tfrac{1}{2}\big[H_{\mathrm{num}}^{1/2},\; [H_{\mathrm{num}}^{1/2},\, G(f)]\big].$$
   While $H_{\mathrm{num}}^{1/2} G(f) H_{\mathrm{num}}^{1/2} \ge 0$ is manifestly PSD, the double-commutator defect $\langle \mathbf{1}_N, \tfrac{1}{2}[H_{\mathrm{num}}^{1/2}, [H_{\mathrm{num}}^{1/2}, G(f)]] \mathbf{1}_N\rangle$ is **indefinite in sign** (`-0.0783`, `-0.4007` on $M = 2, 3$ $f_{\mathrm{pn},6}$ vs `+77.5693` on $M = 3, \omega = 30$), so $E_{\mathrm{ac}}$ admits no one-sided bound against $E_{\mathrm{psd}}$.

*Proof.* (1)–(2) follow from $J U J = -U$ and $[U, R_M^{(N)}] = -R_M^{(N),\log}$, giving $\langle J R_M^{(N)} f, U J R_M^{(N)} f\rangle = \mathrm{Re}\langle R_M^{(N)} f, R_M^{(N),\log} f\rangle - \mathrm{Re}\langle R_M^{(N)} f, R_M^{(N)}(Uf)\rangle$. For (3), the $(n, m)$ term is $(nm)^{-1/2} I_{n,m}(f)$ with $I_{n,m}(f) := \int_{\mathbb{R}} \overline{f(y)}\, (y + \tau)\, f(y + \tau)\, dy$ ($\tau = \log(m/n)$). Substituting $y = -z$ and using $f(-x) = \overline{f(x)}$ yields $I_{m,n}(f) = \int \overline{f(-z)}(-z-\tau) f(-z-\tau)\, dz = -\int f(z)(z+\tau)\overline{f(z+\tau)}\, dz = -\overline{I_{n,m}(f)}$, so $\mathrm{Re}(I_{n,m} + I_{m,n}) = 0$ (and $\mathrm{Re}\, I_{n,n} = 0$). $\square$

### Why Naive $N \to \infty$ Truncation Fails (per Turbo audit `86c3863e`)
The finite-$N$ quadratic forms $\|R_M^{(N)} f\|_2^2 = \langle \mathbf{1}_N, G(f)\mathbf{1}_N\rangle$ and $\langle \mathbf{1}_N, \frac12\{H_{\mathrm{num}}, G(f)\}\mathbf{1}_N\rangle$ **diverge linearly in $N$** as $N \to \infty$ (e.g. on $M = 3, f_{\mathrm{pn},6}$: `56.14, 87.00, 148.47, 271.31` at $N = 60, 120, 240, 480$), because sharp truncation at $N$ destroys pole-neutral cancellation in the boundary layer $v \sim \log N$. Moreover, $Uf$ breaks pole neutrality ($\widehat{Uf}(+i/2) \ne 0$ generically), so $J R_M(Uf)$ and $J R_M^{\log} f$ carry an uncancelled $O(e^{v/2})$ tail and are **not in $L^2(\mathbb{R})$** in general. The correct infinite-range statement is the weighted $W_\alpha / W_{-\alpha}$ duality formulation below.

---

## Theorem 1A (Exponential Decay via $\mathbb{Z}$-Poisson Summation & $W_\alpha$ Contraction of $K_M$) — **PROVED**
Let $M \ge 0$, $2L < \log p_{M+1}$, and $L_1 := \log p_{M+1} - L > 0$.
1. **$\mathbb{Z}$-Poisson decay of $J R_M f$:** For every $r \ge 2$ and $f \in C_c^r([-L, L])$ with $\widehat{f}(+i/2) = \int_{-L}^L f(t) e^{t/2}\, dt = 0$:
   $$|(J R_M f)(v)| \;\le\; C_{f, M, r}\, e^{(1/2 - r)v} \qquad \forall\, v \ge L_1.$$
   Hence $J R_M f,\; U J R_M f \in W_\alpha$ for every $\alpha < r - \frac{1}{2}$ (and in particular $J R_M f \in \mathrm{Dom}(U) \subset L^2(\mathbb{R})$).
2. **Tail bound for $J R_M(Uf)$ and $J R_M^{\log} f$:** For every $f \in C_c^1([-L, L])$, $\mathrm{supp}(J R_M(Uf)),\; \mathrm{supp}(J R_M^{\log} f) \subset [L_1, \infty)$ with $|(J R_M(Uf))(v)| = O(e^{v/2})$ and $|(J R_M^{\log} f)(v)| = O(e^{v/2})$ as $v \to +\infty$. Hence $J R_M(Uf),\; J R_M^{\log} f \in W_{-\alpha}$ for every $\alpha > \frac{1}{2}$.
3. **$W_\alpha$ contraction of $K_M$ and regularity of $\psi^{(>)}$:** Let $K_M := P_{[L_1, \infty)} R_M P_{[L_1, \infty)}$ and $Z_M(s) := \sum_{n \in \mathbb{N}_M,\, n \ge 2} n^{-s}$. For every $\alpha > \frac{1}{2}$,
   $$\|K_M\|_{W_\alpha \to W_\alpha} \;\le\; Z_M\!\left(\tfrac{1}{2} + \alpha\right) < \infty.$$
   Choosing $\alpha \in (\alpha_0(M),\, r - \frac{1}{2})$ so that $Z_M(\frac{1}{2} + \alpha) < 1$ while $J R_M f \in W_\alpha$ (e.g. for $r \ge 3$, $r - \frac{1}{2} \ge 2.5 > 1.3$, so $\alpha = 1.3$ works uniformly for all $M \ge 0$, since $Z_0(1.8) = \zeta(1.8) - 1 \approx 0.8822 < 1$), $(I + K_M)^{-1}$ is bounded on $W_\alpha$ by Neumann series. Consequently, for every $f \in \mathcal{D} \cap C_c^r([-L, L])$ with $r \ge 3$, $\psi^{(>)} = (I + K_M)^{-1}(J R_M f)$, $K_M\psi^{(>)}$, and $(I - K_M)\psi^{(>)}$ all belong to $W_\alpha$.

*Proof.* (1) Write $\mathbf{1}_{\mathbb{N}_M}(n) = \sum_{d \mid P_M} \mu(d)\mathbf{1}_{d \mid n}$ and apply Poisson summation on $\mathbb{Z}$ to $\phi_v(x) := x^{-1/2} f(\log x - v)$ (supported in $[e^{v-L}, e^{v+L}] \subset (1, \infty)$ for $v > L$):
$$(J R_M f)(v) = \delta_M e^{v/2} \widehat{f}(+i/2) + \sum_{d \mid P_M} \frac{\mu(d)}{d} \sum_{m \in \mathbb{Z} \setminus \{0\}} \int_0^\infty \phi_v(x)\, e^{-2\pi i m x / d}\, dx.$$
The main term vanishes by $\widehat{f}(+i/2) = 0$. Integrating each Fourier mode by parts $r$ times using $\phi_v^{(r)}(x) = x^{-1/2 - r}(D_r f)(\log x - v)$ ($D_r = \prod_{j=0}^{r-1}(\partial_t - \frac{1}{2} - j)$) gives
$$\left|\int_0^\infty \phi_v(x)\, e^{-2\pi i m x / d}\, dx\right| \le \left(\frac{d}{2\pi |m|}\right)^r e^{(1/2 - r)v} \int_{-L}^L e^{(1/2 - r)t} |(D_r f)(t)|\, dt,$$
which sums over $m \neq 0$ since $r \ge 2$. (2) follows from the trivial direct-sum estimate on $J R_M(Uf)$: at each $v \ge L_1$, only $n \in [e^{v-L}, e^{v+L}]$ (at most $O(e^{v+L})$ terms, each $O(n^{-1/2}) = O(e^{-v/2})$) contribute, giving $|(J R_M(Uf))(v)| = O(e^{v/2})$ already for $f \in C_c^1([-L, L])$ (without requiring Poisson summation with $r \ge 2$); the same bound for $J R_M^{\log} f$ follows from $(J R_M^{\log} f)(v) = v (J R_M f)(v) + (J R_M(Uf))(v)$. (3) For $g \in W_\alpha$ and $\tilde{g}(v) := e^{\alpha v} g(v) \in L^2([L_1, \infty))$, $e^{\alpha v}(K_M g)(v) = \sum_{n \in \mathbb{N}_M, n \ge 2} n^{-1/2 - \alpha} \tilde{g}(v + \log n)$; Minkowski's inequality and contractivity of left-translation on $L^2([L_1, \infty))$ yield $\|K_M g\|_{W_\alpha} \le Z_M(\frac{1}{2} + \alpha)\|g\|_{W_\alpha}$. $\square$

---

## Theorem 1' (Infinite-Range $W_\alpha / W_{-\alpha}$ Pairing Identity & Critical-Line Spectral Formula) — **PROVED**
1. **Exact $W_\alpha / W_{-\alpha}$ ($L^1$ / window-limit) $U$-moment identity (`Theorem 1(2')`):** For every $M \ge 0$, $r \ge 2$, $f \in \mathcal{D} \cap C_c^r([-L, L])$, and every $\alpha \in (\frac{1}{2}, r - \frac{1}{2})$, the pairings
   $$\langle J R_M^{\log} f,\; J R_M f\rangle_{W_{-\alpha}, W_\alpha} = \lim_{V \to \infty} \int_{L_1}^V \overline{(J R_M^{\log} f)(v)}\, (J R_M f)(v)\, dv,$$
   $$\langle R_M f,\; R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} := \int_{L_1}^\infty \overline{(J R_M f)(v)}\, (J R_M(Uf))(v)\, dv = \lim_{V \to \infty} \int_{L_1}^V \overline{(J R_M f)(v)}\, (J R_M(Uf))(v)\, dv$$
   converge absolutely in $L^1([L_1, \infty), dv)$ with exponential tail $O(e^{(1-r)V})$, and satisfy
   $$\langle J R_M f,\; U J R_M f\rangle_{L^2} \;=\; \mathrm{Re}\langle J R_M^{\log} f,\; J R_M f\rangle_{W_{-\alpha}, W_\alpha} \;-\; \mathrm{Re}\langle R_M f,\; R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}}.$$
2. **Critical-line spectral formula & Hermitian-even vanishing (`Theorem 1(3')`):** For every $M \ge 0$, $r \ge 3$, every $\alpha \in (\frac{1}{2}, r - \frac{1}{2})$ (the pairing is $\alpha$-independent on this range; the contour-shift proof uses $\alpha \in (\frac{1}{2}, 1)$), and every $f \in C_c^r([-L, L])$ with $\widehat{f}(+i/2) = 0$:
   $$\langle R_M f,\; R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} \;=\; \frac{1}{2\pi} \int_{-\infty}^\infty \left|Z_M\!\left(\tfrac{1}{2} + i\omega\right)\right|^2 \overline{\widehat{f}(-\omega)}\, \widehat{Uf}(-\omega)\, d\omega \;+\; \delta_M\, Z_M(0)\, \overline{\widehat{f}(-i/2)}\, \widehat{Uf}(+i/2),$$
   where $Z_M(0) = -1$ for $M \ge 1$ ($-\frac{3}{2}$ for $M = 0$) denotes the analytically continued value of $Z_M(s)$ (defined by its Dirichlet series for $\mathrm{Re}\, s > 1$). In particular:
   - Whenever $f \in \mathcal{D} \cap C_c^r([-L, L])$ ($\widehat{f}(\pm i/2) = 0$), the residue term vanishes identically.
   - Whenever $f \in C_c^r([-L, L])$ is **Hermitian-even** ($Jf = \bar{f}$) with $\widehat{f}(+i/2) = 0$, Hermitian-evenness already forces $\widehat{f}(-i/2) = \overline{\widehat{f}(+i/2)} = 0$ (killing the residue under the one-sided hypothesis too), and $\widehat{f}(-\omega) \in \mathbb{R}$, $\widehat{Uf}(-\omega) = -i\partial_\omega \widehat{f}(-\omega) \in i\mathbb{R}$ for all $\omega \in \mathbb{R}$, so $\mathrm{Re}\langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} = 0$ identically and
     $$\langle J R_M f,\; U J R_M f\rangle_{L^2} \;=\; \mathrm{Re}\langle J R_M^{\log} f,\; J R_M f\rangle_{W_{-\alpha}, W_\alpha}.$$

*Proof.* (1) integrates the pointwise real-part identity $v |J R_M f(v)|^2 = \mathrm{Re}[\overline{(J R_M^{\log} f)(v)}(J R_M f)(v)] - \mathrm{Re}[\overline{(J R_M f)(v)}(J R_M(Uf))(v)]$ over $[L_1, \infty)$ (without $\mathrm{Re}$, the two sides differ by $2i\,\mathrm{Im}[\overline{(J R_M f)(v)}(J R_M^{\log} f)(v)]$, which vanishes for real $f$); absolute integrability is guaranteed by Theorem 1A(1)–(2) since $|(J R_M f)(v)| \cdot |(J R_M(Uf))(v)| = O(e^{(1-r)v}) \in L^1$ for $r \ge 2$. (2) Set $g_\alpha(v) := e^{\alpha v}(J R_M f)(v) \in L^2$ and $h_{-\alpha}(v) := e^{-\alpha v}(J R_M(Uf))(v) \in L^2$ for $\alpha \in (\frac{1}{2}, 1)$. By Plancherel, $\langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}} = \frac{1}{2\pi} \int_{\mathrm{Im}(z) = -\alpha} \mathcal{I}_f(z)\, dz$ where $\mathcal{I}_f(z) := Z_M(\frac{1}{2} - iz)\, Z_M(\frac{1}{2} + iz)\, \widehat{\bar{f}}(z)\, \widehat{Uf}(-z)$ is meromorphic on the strip $-\alpha \le \mathrm{Im}(z) \le 0$ with at most a simple pole at $z = -i/2$ (from $Z_M(\frac{1}{2} + iz)$ at $s = 1$, residue $-i\delta_M$). By elementary order-2 Euler–Maclaurin summation on $\mathbb{N}_M$ (zero RH), $|Z_M(\sigma \pm i\omega)| = O_M((1 + |\omega|)^2)$ uniformly on $\sigma \in [\frac{1}{2} - \alpha, \frac{1}{2} + \alpha]$, while $|\widehat{\bar{f}}(z)|, |\widehat{Uf}(-z)| = O((1+|\omega|)^{-r})$ for $f \in C_c^r$, so $|\mathcal{I}_f(z)| = O((1+|\omega|)^{4 - 2r}) \in L^1$ for $r \ge 3$. Shifting the contour from $\mathrm{Im}(z) = -\alpha$ to $\mathrm{Im}(z) = 0$ picks up $+i\,\mathrm{Res}_{z=-i/2}\mathcal{I}_f(z) = +\delta_M Z_M(0)\, \overline{\widehat{f}(-i/2)}\, \widehat{Uf}(+i/2)$ and yields the stated formula. $\square$

---

## Theorem 2 (Exact $(I - K_M)$ Rough-Factor Log Balance Identity) — **PROVED**
*(Naming note per Turbo audit `86c3863e`: the shorthand $T_{\mathrm{cay}}$ below labels the $(I - K_M)$ rough-factor log pairing $\mathrm{Re}\langle J R_M^{\log} f, (I - K_M)\psi^{(>)}\rangle_{W_{-\alpha}, W_\alpha}$; it does **not** assert a Cayley transform $(I - K_M)(I + K_M)^{-1}$.)*

For every $M \ge 0$, $r \ge 3$, and $f \in \mathcal{D} \cap C_c^r([-L, L])$ with $2L < \log p_{M+1}$, choosing $\alpha \in (\alpha_0(M), r - \frac{1}{2})$ (e.g. $\alpha = 1.3$): every pairing below is absolutely convergent in $L^1([L_1, \infty), dv)$ (via Theorem 1A), and
$$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{\langle \psi_-,\; U\psi_-\rangle}_{T_- \le 0} \;+\; \underbrace{\langle P_{[-L, L_1)} R_M \psi^{(>)},\; U P_{[-L, L_1)} R_M \psi^{(>)}\rangle}_{T_{\mathrm{mid}}} \;+\; \underbrace{\langle K_M \psi^{(>)},\; U K_M \psi^{(>)}\rangle}_{T_K \ge 0} \;+\; \underbrace{\mathrm{Re}\langle J R_M^{\log} f,\; (I - K_M)\psi^{(>)}\rangle_{W_{-\alpha}, W_\alpha}}_{T_{\mathrm{cay}}} \;+\; \mathrm{Re}\langle R_M f,\; R_M(U f)\rangle_{W_\alpha, W_{-\alpha}}.$$

*Proof.* By Theorem 1A, $\psi^{(>)}, K_M\psi^{(>)}, J R_M f \in W_\alpha$ and $J R_M^{\log} f, J R_M(Uf) \in W_{-\alpha}$, so all pairings are finite $L^1$ integrals. From Theorem 2 of `30f1fff` and Theorem 1'(1),
$$2\,\mathrm{Re}\langle J R_M^{\log} f, \psi^{(>)}\rangle_{W_{-\alpha}, W_\alpha} - \langle J R_M f, U J R_M f\rangle_{L^2} = \mathrm{Re}\langle J R_M^{\log} f,\; 2\psi^{(>)} - J R_M f\rangle_{W_{-\alpha}, W_\alpha} + \mathrm{Re}\langle R_M f, R_M(Uf)\rangle_{W_\alpha, W_{-\alpha}}.$$
Since $\mathrm{supp}(J R_M^{\log} f) \subset [L_1, \infty)$ (Theorem 1A(2)) and $J R_M f = (I + K_M)\psi^{(>)}$ holds on $[L_1, \infty)$, replacing $2\psi^{(>)} - J R_M f$ by $(I - K_M)\psi^{(>)}$ inside $\langle J R_M^{\log} f, \cdot\rangle_{W_{-\alpha}, W_\alpha}$ is exact. Splitting $P_{[-L,\infty)} = P_{[-L, L_1)} + P_{[L_1,\infty)}$ completes the proof. $\square$

### Negative Structural Finding (`NUMERICAL` witness)
- On the load-bearing real-prime witness **$M = 3, L = 0.75, f_{\mathrm{pn},6}$** ($2L = 1.50 < \log 5$): **`T_- + T_{\mathrm{cay}} = -44.4764 + 44.3108 = -0.1655 < 0`** on $[-10.5, 10.5]$ (and adding $T_{\mathrm{mid}} = +0.0132$ still leaves $-0.1523 < 0$; the left tail of $T_-$ beyond $[-10.5, 10.5]$ adds roughly a further $-0.025$, making the full-line $T_- + T_{\mathrm{cay}} \approx -0.19$ even more negative), while $Q_{\mathrm{lag}}^{(3)}(f) = +0.0498 > 0$ (`+0.0751` on $[-10.5, 10.5]$, `abs_err = 2.56e-03`, scaled `rec = abs_err / (|Q_v| + |<JR_M f, U JR_M f>|) = 5.62e-05`) is rescued strictly by **`T_K = +0.2300`**.
- (On the non-even witness $M = 3$ $f_{\mathrm{mixed}}$, $T_- + T_{\mathrm{cay}} = -0.7663 < 0$ is already rescued by its odd term `+0.956` alone, so $f_{\mathrm{pn},6}$ is the load-bearing $T_K$-necessity witness.)
- **Consequence:** Within this decomposition, $T_K = \langle K_M \psi^{(>)}, U K_M \psi^{(>)}\rangle$ cannot be dropped.

---

## Numerical Verification & Falsifiers (`verify_number_wavefunction_gram.log`)
- **Section 1 (Finite-$N$ Gram, closed form & Hermitian-even, $N = 60$):** `min_eig(G) > 0`; direct closed-form $G_{n,m} = (nm)^{-1/2}\Phi_f(\log(m/n))$ verified (`cf_err = 3.29e-14` to `1.77e-08`, relative `< 1e-9`); `rel_norm = 1.19e-16` to `2.98e-16`, `rel_U = 0.00e+00` to `3.92e-16`; complex Hermitian-even $M = 3$ `f_herm` has `Re(odd) = +0.00e+00` with `Im(odd) = +5.70e-04`; indefinite double-commutator defect (`-0.0783`, `-0.4007` vs `+77.5693`).
- **Section 2 (7 real-prime rough-factor log witnesses + Beurling falsifier):** `rel_U = 1.56e-16` to `3.92e-16`; `rec = abs_err / (|Q_v| + |<JR_M f, U JR_M f>|) = 1.35e-06` to `4.17e-04` (both `abs_err` and `rec` logged); Beurling falsifier $\mathcal{B} = \{3 \times 6\} + R_3$ ($a = 0.75, U_{\mathrm{grid}} = 48.0$) gives $Q_{\mathrm{lag}}^{\mathcal{B}} = -19.2203$ and `rec = 9.82e-01` ($O(1)$ failure).
- **Section 3 (Weighted $W_\alpha / W_{-\alpha}$ regularity & spectral identity):**
  - Truncated linear blowup reproduced: $\|R_3^{(N)} f_{\mathrm{pn},6}\|_2^2 = 56.14, 87.00, 148.47, 271.31$ at $N = 60, 120, 240, 480$.
  - $W_\alpha$ contraction at $\alpha = 1.3$: $Z_M(1.8) = 0.8822, 0.3417, 0.1560, 0.0922 < 1$ for $M = 0, 2, 3, 5$.
  - Critical-line spectral identity (elementary Euler–Maclaurin $Z_M$, zero $\zeta$-zero data) on $M = 3, a = 0.75, V = 8.5$:
    - `f_even`: `err = 6.57e-16`, `Re = -6.56e-16`, `tail|JRf| = 1.06e-14`.
    - `f_herm` ($Jf = \bar{f}$): `phys = -6.56e-16 - 2.077641e-03j`, `err = 9.52e-15` (real part vanishes, imaginary part matches spectral integral).
    - `f_mixed` (non-even): `phys = +2.658449e-03`, `err = 9.83e-14`.
    - `f_onesided` ($\widehat{f}(+i/2) = 0, \widehat{f}(-i/2) \ne 0$ falsifier): `phys = +3.786429e-05` matches `spec + res` to **`err = 1.19e-16`** (confirming the exact residue $-\delta_M \overline{\widehat{f}(-i/2)}\, \widehat{Uf}(+i/2)$).

---

## Open Target (`OPEN`)
Closing $Q_{\mathrm{lag}}^{(M)}(f) \ge 0$ on $V_0(2L)$ ($2L < \log p_{M+1}$) without Alpöge's RH theorem and constructing $s = \Delta$ remain strictly **`OPEN`**.
