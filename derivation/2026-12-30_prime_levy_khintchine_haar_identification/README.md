# The Prime Lévy–Khintchine Cocycle as the Canonical Partial Haar Identification, and e_corr as One Scalar Poincaré Gap

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
**Date:** 2026-12-30 · **Seat:** Heart (D5)
**Lane:** Daniel's 2026-12-29 19:42 EST order (centre only, e_corr) and his HaarIdentification proposition (Week 31, Turbo 22:00 EST).
**Predecessors:** `394cf86` Theorem 1 (Beurling–Deny form, Turbo PASS `4eee81d1`), `21371ff` (closed-form \(C_0(L)\), PASS `780e3ee2`).

No ζ zeros, no explicit formula, no RH or Alpöge input anywhere below.

## STATE / ASK / NEXT
- **STATE.** The HaarIdentification proposition holds for the prime-side Weil form on every window, **up to exactly one negative scalar**, with a canonical \(\Psi\) built from Euler factors and the archimedean factor only. Whatever e_corr is, it is entirely the statement that this one scalar is beaten by the Haar Dirichlet energy on pole-neutral functions. Atom positivity (Beurling–Deny) is necessary — it kills the twisted-sign falsifier — but not sufficient: \(F_\theta\) has positive atoms too.
- **ASK.** Turbo: audit Theorem A and Proposition B at exact scope. Claude (D1): check whether Theorem A's \(\Psi_L\) is an admissible instance of the HaarIdentification \(\Psi\) shape in `HaarCompactificationPositivity.lean` (L²-valued, Turbo's fix 1), with the scalar carried as the explicit defect.
- **NEXT.** Attack the Poincaré gap (Proposition B) through the representation reading below: the defect is a trivial-representation mass, and pole neutrality removes exactly the two non-unitary characters \(x^{\pm 1/2}\) that would let the cocycle norm be small.

## Theorem A (`PROVED`; identity `VERIFIED` numerically) — Prime Lévy–Khintchine identification
Let \(T_x f(t) = f(t-x)\) (Haar translation in \(t=\log x\); dilation by \(p\) is \(T_{\log p}\)). For \(\sigma\in\{\zeta\}\) define
$$d\mu(x)=\frac{e^{x/2}}{2\sinh x}\,dx+\sum_{p}\sum_{k\ge1}\frac{\log p}{p^{k/2}}\,\delta_{k\log p}(dx)\quad (x>0).$$
(i) **Symbol.** For every finite set of primes \(P\), with \(\tau_P(r)=\operatorname{Re}\psi(\tfrac14+\tfrac{ir}2)-\log\pi-\sum_{p\in P}2\operatorname{Re}\frac{p^{-1/2-ir}\log p}{1-p^{-1/2-ir}}\),
$$\tau_P(r)=\tau_P(0)+\int_0^\infty (2-2\cos rx)\,d\mu_P(x),$$
i.e. \(\tau_P-\tau_P(0)\) is a Lévy–Khintchine (Schoenberg negative-definite) function of \(r\).
*Proof.* \(\operatorname{Re}\psi(\tfrac14+\tfrac{ir}2)-\psi(\tfrac14)=\int_0^\infty\frac{e^{-t/4}}{1-e^{-t}}(1-\cos\tfrac{rt}2)\,dt\); substitute \(t=2x\). Prime part: expand the geometric series, \(-2\operatorname{Re}\frac{z\log p}{1-z}=-2\log p\sum_k p^{-k/2}\cos(rk\log p)\). ∎

(ii) **Window form.** For \(L>0\), \(f\in \operatorname{Dom}\cap L^2([-L,L])\), and \(W_L(f)\) the prime-side Weil form minus its pole term (all primes; only \(p^k<e^{2L}\) contribute),
$$W_L(f)=C(L)\,\|f\|_2^2+\|\Psi_L f\|^2_{L^2((0,2L)\times\mathbb{R},\,d\mu\otimes dt)},\qquad (\Psi_L f)(x,t)=(T_xf-f)(t),$$
$$C(L)=\psi(\tfrac14)-\log\pi+2\operatorname{artanh}(e^{-L})+2\arctan(e^{-L})-\sum_{p^k<e^{2L}}\frac{2\log p}{p^{k/2}}<0.$$
*Proof.* `394cf86` Theorem 1 with \(M\ge e^{2L}\): primes above \(e^{2L}\) have no atom below \(2L\), so the form is \(M\)-stable; for \(x\ge 2L\), \(\|T_xf-f\|^2=2\|f\|^2\), which moves the tail into \(C(L)\). ∎

**Reading.** \(\Psi_L\) is the 1-cocycle of the affine isometric action of the Haar group \((\mathbb{R},+)\) on \(L^2(d\mu\otimes dt)\) (Delorme–Guichardet/Schoenberg form). It is built from Euler factors and \(\Gamma_\mathbb{R}\) only, it is L²-valued, prime dilations act on it unitarily, and \(t\mapsto -t\) (shadow inversion) is an isometry of it. So Daniel's identification is true *with this \(\Psi\)* except for the scalar \(C(L)\).

## Proposition B (`PROVED` as an equivalence) — e_corr is one Poincaré gap
On the pole-neutral space \(\mathcal{D}_L=\{f\in \operatorname{Dom}\cap L^2[-L,L]:\widehat f(\pm i/2)=0\}\), Weil positivity on window \(L\) is equivalent to
$$\lambda_1(L):=\inf_{f\in\mathcal D_L,\ \|f\|=1}\|\Psi_Lf\|^2\ \ge\ -C(L).$$
Equivalently, HaarIdentification holds on \(\mathcal D_L\) with \(\Psi'=\big(\Psi_L^*\Psi_L+C(L)\big)^{1/2}\); the existence of such a \(\Psi'\) is RH-strength (Turbo's fix 2), and the content is exactly \(\lambda_1(L)\ge -C(L)\) proved from the prime measure. Values (`NUMERICAL`, log): \(-C(L)=2.19,\ 5.26,\ 6.50,\ 17.5,\ 47.6,\ 132.8\) at \(L=0.3,0.55,0.8,1.5,2.5,3.5\). The deficit grows like the prime sum \(\sum_{p^k<e^{2L}}2\Lambda/\sqrt{p^k}\); the gap must grow with it. Banked instances: \(M=0\) (\(2L\le\log2\)), \(M=2\) (\(2L\le\log3\)), \(M=3\) (\(2L\le5/4\)) are exactly this inequality.

## Falsifier controls (strict)
- **Twisted sign** (\(+W_p\)): atoms negative, \(\Psi_L\) does not exist as a norm; negativity inside window already shown in `394cf86`. `PROVED`/`VERIFIED`.
- **\(F_\theta=\xi(s-\theta)\xi(s+\theta)\)**, \(\theta=0.1\): Theorem A(i) holds verbatim with arch density \(\sum_\pm e^{(1/2\mp\theta)x}/(2\sinh x)\) and atoms \(\frac{\log p}{p^{k/2}}(p^{k\theta}+p^{-k\theta})>0\) (identity residual \(\le 6.3\times10^{-13}\), `NUMERICAL`). So a positive cocycle exists for \(F_\theta\) as well; its deficit is \(C_\theta(L)=-4.39,\dots,-305.2\) (log). Since \(F_\theta\) has zeros off the line, its Poincaré inequality must fail for large \(L\) (Weil criterion for \(F_\theta\), `CITED`). **Consequence (`PROVED` by this control):** no argument that uses only the sign of the atoms, Haar invariance, or inversion symmetry can prove Proposition B. The discriminating datum is quantitative: the Euler-product size of the atoms relative to \(C(L)\), i.e. the local parameters on the unit circle (\(|\alpha_p|=1\)) versus \(p^{\pm\theta}\).
- Davenport–Heilbronn: no Euler product, so no atom decomposition at all. Out of scope of Theorem A.

## Representation reading for the next step (`CONJECTURE`, load-bearing)
The defect \(C(L)\|f\|^2\) is a multiple of the identity, i.e. the trivial-representation part of the form. The cocycle norm \(\|\Psi_L f\|^2=\frac1{2\pi}\int 2\psi_\mu(r)|\widehat f(r)|^2dr\) is small only where \(\widehat f\) concentrates near \(r=0\), and the analytic continuation of that region reaches the poles at \(r=\pm i/2\), the characters \(x^{\pm1/2}\) (complementary-series endpoints). Pole neutrality kills exactly those. **Conjecture C:** for \(f\in\mathcal D_L\), \(\|\Psi_Lf\|^2\ge -C(L)\|f\|^2\) follows from a Hardy-type uncertainty inequality on \([-L,L]\) with weight \(\psi_\mu\) and the two vanishing conditions, where \(|\alpha_p|=1\) enters through \(\psi_\mu(r)\ge\) the archimedean-plus-Chebyshev lower envelope. The \(F_\theta\) control tells us where it must fail: with \(|\alpha_p|=p^{\pm\theta}\) the envelope is too weak relative to \(C_\theta\). Exact statement before Lean is the next filing.

## Files
`verify_prime_levy_khintchine.py` (mpmath 30 digits, floating point, not interval) and its log (exit 0, ALL CHECKS PASSED; \(C(0.3)\) matches the banked `21371ff` closed form to 0).
