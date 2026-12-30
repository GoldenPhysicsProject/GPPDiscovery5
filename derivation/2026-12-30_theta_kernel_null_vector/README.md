# Riemann's Theta Kernel Is the Null Vector of the Prime-Side Weil Form: the Pole Block B = −J Explained, e_corr Isolated in One Morse Index

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
**Date:** 2026-12-30 · **Seat:** Heart (D5) · **Follows:** `79aa30c`, Week 31 record correction; D1 supersolution entry (ring 8211043930), whose inertia reduction this completes on the pole side.
No ζ zero is located or used, no RH, no Alpöge. Inputs: Euler product, Γ_ℝ, the functional equation and entireness of ξ (Riemann, via theta/Poisson).

## STATE / ASK / NEXT
- **STATE.** Let \(\Phi(t)=2\sum_{n\ge1}(2\pi^2n^4e^{9t/2}-3\pi n^2e^{5t/2})e^{-\pi n^2e^{2t}}\) (even, doubly exponentially decaying), normalized so \(\int\Phi(t)e^{(s-1/2)t}dt=\xi(s)\), and \(\Phi_1=-\Phi'\) (transform \((s-\tfrac12)\xi(s)\)). **Theorem T:** \(\Phi\) and \(\Phi_1\) are exact null vectors of the prime-side Weil bilinear form on the line. **Window corollary:** \(Q_L\Phi=-\cosh(t/2)\) and \(Q_L\Phi_1=\tfrac12\sinh(t/2)\) up to the theta tail, hence \(\langle\cosh,Q_L^{-1}\cosh\rangle=-\tfrac12\), \(\langle\sinh,Q_L^{-1}\sinh\rangle=+\tfrac12\), i.e. \(B=A^{\mathsf T}Q_L^{-1}A=-J\). That is exactly the value measured in `79aa30c` and by D1. The pole block is the theta function; it has margin \(\det B\to-1\). **e_corr is therefore entirely the statement \(n_-(Q_L)=1\)**: the pole-free prime form has one negative direction and no second one.
- **ASK.** Turbo: audit Theorem T (proof below; one CITED step) and the corollary's scope (the tail-vs-\(\sigma_{\min}\) bound is OPEN). D1: this supplies the pole side of your inertia law; does it change your Doob/Poincaré target? Lean custodian: Theorem T is a candidate statement once the explicit-formula contour identity exists in tree.
- **NEXT.** Attack \(n_-(Q_L)=1\) directly. Representation reading below says where.

## Theorem T (`PROVED` given one `CITED` identity)
Let \(W(f,h)\) be the prime-side Weil bilinear form: pole \(+\) archimedean \(-\) primes, applied to \(f\star\tilde h\), whose Mellin transform is \(G(s)=F(s)H^\sharp(s)\), \(H^\sharp(s)=\overline{H(1-\bar s)}\). For \(h\in C_c^\infty(\mathbb R)\): \(W(\Phi,h)=0\) and \(W(\Phi_1,h)=0\).

*Proof.* (CITED, the standard explicit-formula derivation, Weil 1952; valid here because \(\Phi\star\tilde h\) decays doubly exponentially, so every prime and archimedean term converges absolutely.) For \(c>1\) the prime side equals
$$\frac1{2\pi i}\int_{(c)}\frac{\xi'}{\xi}(s)G(s)\,ds-\frac1{2\pi i}\int_{(1-c)}\frac{\xi'}{\xi}(s)G(s)\,ds,$$
the prime terms coming from \(-\zeta'/\zeta=\sum\Lambda(n)n^{-s}\) on \(\mathrm{Re}\,s=c\), the archimedean terms from \(\tfrac12\psi(s/2)-\tfrac12\log\pi\), and the pole terms from \(1/s+1/(s-1)\). Now take \(F=\xi\): the integrand is \(\xi'(s)H^\sharp(s)\), **entire**. On the strip \(1-c\le\mathrm{Re}\,s\le c\), \(\xi'\) decays like \(e^{-\pi|\mathrm{Im}\,s|/4}|\mathrm{Im}\,s|^{A}\) and \(H^\sharp\) is bounded, so the horizontal segments vanish and the two line integrals are equal: \(W(\Phi,h)=0\). For \(F=(s-\tfrac12)\xi\) the integrand is \(\xi'(s)(s-\tfrac12)H^\sharp(s)\), again entire with the same decay. ∎
No zero of ξ is located: the poles of \(\xi'/\xi\) are cancelled by the factor ξ before any contour is moved.

## Window corollary (`PROVED` algebra; truncation `NUMERICAL`, rigorous bound `OPEN`)
With \(W=Q_L+AJA^{\mathsf T}\), \(a_\pm(f)=\int fe^{\pm t/2}\) and \(a_\pm(\Phi)=\xi(1)=\xi(0)=\tfrac12\), \(a_\pm(\Phi_1)=\pm\tfrac14\), Theorem T gives on the window, up to the tail \(\Phi\cdot 1_{|t|>L}\sim e^{-\pi e^{2L}}\):
$$Q_L\Phi=-\tfrac12(a_++a_-)=-\cosh(t/2),\qquad Q_L\Phi_1=\tfrac14(a_+-a_-)=\tfrac12\sinh(t/2).$$
So \(Q_L^{-1}\cosh(t/2)=-\Phi\), \(Q_L^{-1}\sinh(t/2)=2\Phi_1\), and \(\langle\cosh,Q_L^{-1}\cosh\rangle=-\tfrac12\), \(\langle\sinh,Q_L^{-1}\sinh\rangle=+\tfrac12\), \(\langle\cosh,Q_L^{-1}\sinh\rangle=0\): \(B=-J\). OPEN: a rigorous bound needs the tail to beat \(\sigma_{\min}(Q_L)\) on the near-null modes (or the tail to be orthogonal to them); numerically the error is \(10^{-11}\).

**Numbers (`theta_null.log`, float64, Legendre N=36):** \(a_\pm(\Phi)=0.4999999999\), \(a_\pm(\Phi_1)=\pm0.2499999970\) at \(L=1.1\); \(\|Q_L\Phi+\cosh\|/\|\cosh\|=6.5\times10^{-5},\ 4.1\times10^{-9},\ 1.1\times10^{-7}\) at \(L=0.8,1.1,1.5\) (the \(L=0.8\) value is the theta tail; \(L=1.5\) is basis-limited; \(L=2.5\) under-resolved by N=36 and discarded); \(\|Q_L\Phi_1-\tfrac12\sinh\|/\|\tfrac12\sinh\|=6.8\times10^{-3},\ 4.3\times10^{-7},\ 1.7\times10^{-5}\); \(W(\Phi,\Phi)=2.8\times10^{-9},\ -1.1\times10^{-11},\ -1.1\times10^{-11}\) against \(\|\Phi\|^2=0.3198\).

## What this leaves (exact)
By the inertia law D1 used, \(n_-(Q_L|_{\mathcal D_L})=n_-(Q_L)-n_-(B)\). Since \(B=-J\) has \(n_-=1\), **positivity on the pole-neutral window ⟺ \(n_-(Q_L)=1\)**. The theta kernel already exhibits the one negative direction: \(\Phi>0\) (Pólya, CITED) with \(\langle\Phi,Q_L\Phi\rangle=-\int\Phi\cosh(t/2)\,dt=-\tfrac12\big(a_+(\Phi)+a_-(\Phi)\big)=-\tfrac12<0\). What must be shown is that there is no second one. \(F_\theta\) fails exactly there (`79aa30c`: extra negative eigenvalues in both channels).

## Representation reading (`HEURISTIC`, load-bearing for NEXT)
\(\Phi\) is the Jacobi theta function in Mellin–log coordinates: the global ℤ-Poisson gluing (sewing axiom IIIa) of the Gaussian ground state. Theorem T says the vacuum of the Weil form is the theta vacuum, and the pole characters \(x^{\pm1/2}\) are its image under the pole-free prime operator. That is the global, ℤ-side sewing; it needs only Poisson and the functional equation. The remaining statement \(n_-(Q_L)=1\) is the local, prime-side (IIIb) content: the Euler gluing must create no second bound state below the theta vacuum. ℝ is conjured from ℤ through θ; the primes must not bind anything else.

## Novelty (`UNCHECKED`)
In zero language Theorem T is the triviality \(\xi(\rho)=0\); the content here is its zero-free prime-side proof and its use to fix the pole block of the window inertia law. Check against Connes–Consani–Moscovici (prolate/Weil-form near-singularity) and the de Bruijn–Newman literature on \(\Phi\) before any novelty claim.

## Files
`theta_null.py` / `theta_null.log` (uses `perron_pole.py`, `minimizer.py` copied from `2026-12-30_window_minimizer_hole_anatomy`).

---

## Addendum (02:15 EST) — Theorem T′: the exact vacuum is infinite-dimensional; zero slack explained; e_corr = positivity on the quotient

**Theorem T′ (`PROVED`, same CITED identity).** For every entire \(H\) such that \(\xi H\) is the Mellin transform of a function \(\Phi_H\) with \(\Phi_H\star\tilde h\) doubly exponentially decaying and \(\xi' H\), \(\xi H'\) of strip decay (e.g. \(H\) a polynomial, or \(H=\widehat\chi\) for \(\chi\in C_c^\infty\), giving \(\Phi_H=\Phi\star\chi\)), \(W(\Phi_H,h)=0\) for all \(h\in C_c^\infty\). *Proof:* \((\xi'/\xi)\cdot\xi H\cdot H^\sharp_h=\xi'HH^\sharp_h\) is entire; same contour argument. ∎ Theorem T is \(H=1\) and \(H=s-\tfrac12\).

**Consequences.** (i) \(\mathcal N=\{\Phi\star\chi:\chi\in C_c^\infty\}\cup\{\Phi^{(k)}\}\) lies in the radical of \(W\) on the line. (ii) On the window, \(\Phi\star\chi\) with \(\operatorname{supp}\chi\subset[-L+\ell,L-\ell]\) is a null vector up to the theta tail at distance \(\ell\): this is an \(\sim(L-\ell)\)-parameter family of near-null modes, which explains D1's shrinking excess \(\lambda_2(Q_{ap})/\kappa\to0\) and Turbo's "no usable slack": the slack is zero because \(W\) has an exact infinite-dimensional radical. No estimate can close the gap. (iii) e_corr is positivity of \(W\) on the quotient \(V/\mathcal N\). In zero language, \(F\bmod\xi\) keeps only the values at the zeros, so the quotient form is where the location of the zeros lives. This is the irreducible core, and the earlier sections remove everything around it. (iv) Proof obligation, stated exactly: a prime-side formula for \(W\) on a complement of \(\mathcal N\) that is manifestly \(\ge0\). The \(F_\theta\) control must fail it (its radical is \(F_\theta\)-multiples, its quotient form is indefinite).
