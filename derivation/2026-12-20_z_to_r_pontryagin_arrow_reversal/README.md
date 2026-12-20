# Arrow Reversal: Scale-Invariance Obstruction on $\mathbb{R}$ vs $\mathbb{Z} \to \widehat{\mathbb{Z}} = S^1 \to \mathbb{R}$ Construction of Scale-1 Embedding and $Q_{\mathrm{arch}}$

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5)  
**Date:** 2026-12-20 (amended 2026-12-20 per Turbo audits `76daf8f`, `2951c81`)  
**Scope:** Exact scale-invariance obstruction for the unlabeled additive/analytic operator data $(\{\mathrm{flow}(t)\}_{t \in \mathbb{R}}, J, \mathcal{F}_\infty)$ on $L^2(\mathbb{R})$ (without the ring structure of $\mathbb{R}$ or a distinguished unit step $\mathrm{flow}(1)$), and exact Pontryagin/Ostrowski/heat-kernel construction for $\mathbb{Z} \to \widehat{\mathbb{Z}} = S^1 \to \mathbb{R}$. No claim is made about `e_corr` past `ECorrWNoGo`, pole-address $\tau$, or RH (RH is a theorem via Alpöge, Nov 2026; our target is $s = \Delta$).

---

## 1. Scale-Invariance Obstruction on $\mathbb{R}$ and Minimal-Input Uniqueness (`PROVED LEMMA`)

On $L^2(\mathbb{R})$, let:
- $(U_\lambda f)(x) = \lambda^{1/2} f(\lambda x)$ ($\lambda > 0$) be the unitary dilation (scaling) group,
- $(\mathrm{flow}(t)\,f)(x) = f(x - t)$ ($t \in \mathbb{R}$) be translation,
- $(J f)(x) = f(-x)$ be inversion, and
- $(\mathcal{F}_\infty f)(y) = \int_{\mathbb{R}} f(x) e^{-2\pi i x y}\,dx$ be the unitary Fourier transform.

**Scope restriction.** The obstruction below is strictly relative to the additive/analytic operator data on $L^2(\mathbb{R})$ consisting of the *unlabeled* translation family $\{\mathrm{flow}(t) : t \in \mathbb{R}\}$ and $J$ (with or without $\mathcal{F}_\infty$), **without** the multiplicative ring structure of $\mathbb{R}$ and **without** singling out a preferred unit step $\mathrm{flow}(1)$. (With the ring structure of $\mathbb{R}$ available, $1$ is the multiplicative identity and $\mathbb{Z} = \{n \cdot 1 : n \in \mathbb{Z}\}$ is immediate; likewise, selecting $\mathrm{flow}(1)$ already spends the unit $1$.)

**Proposition 1 (`PROVED LEMMA`).**
1. *(Dilation-invariance obstruction on unlabeled $(\{\mathrm{flow}(t)\}, J)$)* For every $\lambda > 0$, the unitary dilation $U_\lambda$ conjugates the unlabeled translation family onto itself via $U_\lambda\,\mathrm{flow}(t)\,U_\lambda^{-1} = \mathrm{flow}(\lambda^{-1} t)$, commutes with inversion ($U_\lambda J = J U_\lambda$), scales Lebesgue measure $dx \mapsto \lambda^{-1} dx$, and acts transitively on the set of rank-1 lattices $\{\alpha\mathbb{Z} : \alpha > 0\}$ via $x \mapsto \lambda^{-1} x$ (sending $\alpha\mathbb{Z}$ to $\lambda^{-1}\alpha\mathbb{Z}$). (By contrast, $J$ fixes every $\alpha\mathbb{Z}$, and $\mathrm{flow}(t)$ maps $\alpha\mathbb{Z}$ to the coset $\alpha\mathbb{Z} - t$, which is a lattice iff $t \in \alpha\mathbb{Z}$.) Consequently, any invariant or selection rule depending only on the $U_\lambda$-equivariant structure of $(\{\mathrm{flow}(t) : t \in \mathbb{R}\}, J)$ on $L^2(\mathbb{R})$ identifies all scales $\alpha > 0$ and cannot canonically single out $\alpha = 1$ ($\mathbb{Z}$).
2. *(Non-uniqueness of $\mathcal{F}_\infty$ fixed points)* Adjoining $\mathcal{F}_\infty$ breaks dilation symmetry ($\mathcal{F}_\infty U_\lambda = U_{\lambda^{-1}}\mathcal{F}_\infty$), because the Fourier kernel $e^{-2\pi i xy}$ fixes the normalization constant $2\pi$. However:
   - In $L^2(\mathbb{R})$, the $+1$-eigenspace $\ker_{L^2}(\mathcal{F}_\infty - I)$ is the infinite-dimensional space $\overline{\mathrm{span}}\{h_{4k} : k \ge 0\}$ of normalized Hermite functions ($\mathcal{F}_\infty h_n = (-i)^n h_n$); moreover, a discrete Dirac comb $\Delta_{\mathbb{Z}} = \sum_{n \in \mathbb{Z}} \delta_n$ does not belong to $L^2(\mathbb{R})$ at all.
   - In the tempered distribution space $\mathcal{S}'(\mathbb{R})$ (where $\Delta_{\mathbb{Z}}$ lives and satisfies $\mathcal{F}_\infty \Delta_{\mathbb{Z}} = \Delta_{\mathbb{Z}}$), $\ker_{\mathcal{S}'}(\mathcal{F}_\infty - I)$ remains infinite-dimensional (containing $\overline{\mathrm{span}}\{h_{4k}\}$, $\Delta_{\mathbb{Z}}$, and every $\mu + \mathcal{F}_\infty \mu + \mathcal{F}_\infty^2 \mu + \mathcal{F}_\infty^3 \mu$ for $\mu \in \mathcal{S}'(\mathbb{R})$, since $\mathcal{F}_\infty^2 = J$ and $\mathcal{F}_\infty^4 = I$; in particular $\mu + \mathcal{F}_\infty \mu$ for even $\mu$). Hence $\mathcal{F}_\infty$-invariance alone does not uniquely pin $\Delta_{\mathbb{Z}}$ without an additional discrete/lattice hypothesis.
3. *(Minimal-input uniqueness on $\mathbb{R}$ once a lattice is added)* Among rank-1 lattices $L = \alpha\mathbb{Z} \subset \mathbb{R}$ ($\alpha > 0$) with dual lattice $L^* = \{y \in \mathbb{R} : xy \in \mathbb{Z}\ \forall x \in L\} = \alpha^{-1}\mathbb{Z}$, self-duality $L = L^*$ holds **iff $\alpha = 1$** ($L = \mathbb{Z}$). Likewise, for centered Gaussians $g_\lambda(x) = e^{-\pi\lambda^2 x^2}$, $\mathcal{F}_\infty g_\lambda = \lambda^{-1} g_{\lambda^{-1}}$, so $\mathcal{F}_\infty g_\lambda = g_\lambda$ **iff $\lambda = 1$** ($g_1(x) = e^{-\pi x^2}$).

---

## 2. Arrow Reversal: Conjuring $S^1$, $\mathbb{R}$, $\mathbb{Z} \subset \mathbb{R}$ (Scale 1), and $Q_{\mathrm{arch}}$ from $\mathbb{Z}$ (`PROVED` + `CITED`)

Reversing the arrow — taking the discrete group $(\mathbb{Z}, +)$ as the primitive object rather than the continuum $\mathbb{R}$ — removes the dilation symmetry completely:

**Theorem 2 (`PROVED` / `CITED` as marked).**
1. *(Group rigidity, `PROVED`)* $\mathrm{Aut}_{\mathrm{Grp}}(\mathbb{Z}, +) = \{\pm \mathrm{id}\}$. There is no continuous scaling symmetry to break.
2. *(Pontryagin dual $= S^1$, `CITED` / elementary)* Every character $\chi \in \widehat{\mathbb{Z}} = \mathrm{Hom}(\mathbb{Z}, U(1))$ is uniquely determined by $z = \chi(1) \in U(1)$ via $\chi_z(n) = z^n$. Thus $\widehat{\mathbb{Z}} \cong S^1$ canonically (with normalized Haar measure $d\theta$).
3. *(Universal cover $= \mathbb{R}$ with canonical scale-1 embedding, `PROVED`)* The universal covering homomorphism $e : (\mathbb{R}, +) \to S^1 = \widehat{\mathbb{Z}}$, $e(x) = e^{2\pi i x}$, has kernel $\ker(e) = \mathbb{Z}$ and identifies $S^1 \cong \mathbb{R}/\mathbb{Z}$. Under the Pontryagin pairing $\langle n, x \rangle = e^{2\pi i n x}$, $\mathbb{Z} \subset \mathbb{R}$ is automatically self-dual ($\mathbb{Z}^* = \mathbb{Z}$, scale $\alpha = 1$) with **zero free parameters**.
4. *(Ostrowski & Product Formula, `CITED`)* On $\mathbb{Q} = \mathrm{Frac}(\mathbb{Z})$, every nontrivial absolute value is equivalent to either a $p$-adic norm $|\cdot|_p$ (completing to $\mathbb{Q}_p$) or the archimedean norm $|\cdot|_\infty$ (completing to $\mathbb{R}$), and $|q|_\infty = \prod_p |q|_p^{-1}$ ($q \in \mathbb{Q}^\times$) uniquely forces the archimedean valuation from the finite primes.
5. *(Heat kernel on $S^1 = \widehat{\mathbb{Z}}$ $\to$ Jacobi theta $\to$ $\gamma_{\mathbb{R}}(s)$ $\to$ $Q_{\mathrm{arch}}$, `PROVED`)* On $S^1 = \widehat{\mathbb{Z}}$ with Fourier basis $\{e^{2\pi i n\theta} : n \in \mathbb{Z}\}$, the canonical Laplacian $\Delta_{S^1} = -(4\pi)^{-1}\partial_\theta^2$ has eigenvalues $\pi n^2$ and heat trace
   $$K_t(0) = \mathrm{Tr}(e^{-t\Delta_{S^1}}) = \sum_{n \in \mathbb{Z}} e^{-\pi t n^2} = t^{-1/2} K_{1/t}(0) \qquad (t > 0)$$
   (Poisson summation on $S^1 = \mathbb{R}/\mathbb{Z}$). For the single archimedean Gaussian $g_1(x) = e^{-\pi x^2}$ on the universal cover $\mathbb{R}$, its Mellin transform is identically
   $$\int_0^\infty e^{-\pi x^2} x^{s-1}\,dx = \frac{1}{2}\pi^{-s/2}\Gamma\!\left(\frac{s}{2}\right) = \frac{1}{2}\gamma_{\mathbb{R}}(s) \qquad (\mathrm{Re}(s) > 0),$$
   and on the critical line $s = \tfrac{1}{2} - ir$,
   $$2\frac{d}{dr}\arg\!\left(\gamma_{\mathbb{R}}(\tfrac{1}{2} - ir)^{-1}\right) = \mathrm{Re}\,\psi\!\left(\tfrac{1}{4} + \tfrac{ir}{2}\right) - \log\pi = \bar{\rho}(r),$$
   recovering the exact $Q_{\mathrm{arch}}$ spectral density (`GPPVerify` `ArchimedeanScatteringRatio.lean`, `GPPDiscovery5` `777a588`). (On $\mathrm{Re}(s) > 1$, the full heat trace satisfies the classical Riemann 1859 / Tate 1950 Mellin identity $\int_0^\infty \psi_\theta(t)\,t^{s/2-1}\,dt = \tfrac{1}{2}\gamma_{\mathbb{R}}(s)\zeta(s)$, `CITED`.)

---

## 3. Numerical Verification (`verify_z_to_r.py`)

Run `python3 verify_z_to_r.py`:
- Hermite $+1$-eigenspace ($h_0, h_4, h_8$): $\max |\mathcal{F}_\infty h_{4k} - h_{4k}| = 5.670 \times 10^{-31}$, $\max$ orthonormality error $= 3.719 \times 10^{-38}$.
- Gaussian Fourier scaling $\mathcal{F}_\infty g_\lambda = \lambda^{-1} g_{\lambda^{-1}}$: $\max$ error $= 1.581 \times 10^{-24}$ (fixed iff $\lambda = 1$).
- $S^1 = \widehat{\mathbb{Z}}$ heat-kernel modular identity $K_t(0) = t^{-1/2} K_{1/t}(0)$: $\max$ error $= 1.972 \times 10^{-31}$.
- Mellin transform $\int_0^\infty e^{-\pi x^2} x^{s-1}\,dx = \tfrac{1}{2}\gamma_{\mathbb{R}}(s)$ on $s = \tfrac{1}{2} - ir$: $\max$ error $= 1.413 \times 10^{-17}$.
- $Q_{\mathrm{arch}}$ density $2\frac{d}{dr}\arg(\gamma_{\mathbb{R}}(\tfrac{1}{2}-ir)^{-1}) = \mathrm{Re}\,\psi(\tfrac{1}{4}+\tfrac{ir}{2}) - \log\pi$: $\max$ error $= 5.389 \times 10^{-16}$.
- Product formula factorization arithmetic $|q|_\infty = \prod_p |q|_p^{-1}$: exact on 5 sample rationals (Ostrowski classification itself is `CITED`).

---

## 4. Explicit Open Boundaries (Kept Separate)

This note settles the direction of construction (dilation-invariance obstruction on unlabeled $(\{\mathrm{flow}(t)\}, J)$ vs $\mathbb{Z} \to S^1 \to \mathbb{R}$ scale-1 embedding and $Q_{\mathrm{arch}}$ recovery). It does **not** settle:
1. The global `e_corr` Hilbert-space intertwiner past `ECorrWNoGo` (`OPEN`);
2. The pole-address parameter $\tau$ (`OPEN`);
3. Deriving the signed coupling `Qlag = Qarch - PrimePart` without invoking the explicit formula / Riemann–Tate Mellin identity (`OPEN`).
