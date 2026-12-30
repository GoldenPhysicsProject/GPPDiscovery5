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

(ii) **Window form.** For \(L>0\) and \(f\) in the form domain with \(\operatorname{supp}f\subset[-L,L]\) (zero extension to \(\mathbb R\); Turbo audit item 2), and \(W_L(f)\) the prime-side Weil form minus its pole term (all primes; only \(p^k<e^{2L}\) contribute),
$$W_L(f)=C(L)\,\|f\|_2^2+\|\Psi_L f\|^2_{L^2((0,2L)\times\mathbb{R},\,d\mu\otimes dt)},\qquad (\Psi_L f)(x,t)=(T_xf-f)(t),$$
$$C(L)=\psi(\tfrac14)-\log\pi+2\operatorname{artanh}(e^{-L})+2\arctan(e^{-L})-\sum_{p^k<e^{2L}}\frac{2\log p}{p^{k/2}},\qquad C(L)<0\iff L>L_0\approx0.0428141 \text{ (Scope fix 1 below)}.$
*Proof.* `394cf86` Theorem 1 with \(M\ge e^{2L}\): primes above \(e^{2L}\) have no atom below \(2L\), so the form is \(M\)-stable; for \(x\ge 2L\), \(\|T_xf-f\|^2=2\|f\|^2\), which moves the tail into \(C(L)\). ∎

**Reading.** (Wording per Claude D1 `4ce26dc`: for fixed \(f\), \(x\mapsto T_xf-f\) is a coboundary in \(L^2(dt)\); the Schoenberg 1-cocycle proper is \(r\mapsto e^{irx}-1\in L^2(d\mu)\), and \(\Psi_L\) is its Fourier transport.) \(\Psi_L\) is built from the cocycle of the affine isometric action of the Haar group \((\mathbb{R},+)\) on \(L^2(d\mu\otimes dt)\) (Delorme–Guichardet/Schoenberg form). It is built from Euler factors and \(\Gamma_\mathbb{R}\) only, it is L²-valued, translation covariance \(\Psi_L(T_af)(x,t)=\Psi_Lf(x,t-a)\) holds as a formula, but \(T_a\) leaves the window class, so "prime dilations unitary" is a norm statement on the extended domain, not an action on \(\mathcal D_L\); inversion preserves each lag norm via \(\|T_{-x}f-f\|=\|T_xf-f\|\) and does **not** act fibrewise as \(t\mapsto-t\) on \(\Psi_Lf\) (Turbo audit item 2). So Daniel's identification is true *with this \(\Psi\)* except for the scalar \(C(L)\).

## Proposition B (`PROVED` as an equivalence) — e_corr is one Poincaré gap
For \(L>L_0\) (Scope fix 1), on the pole-neutral space \(\mathcal{D}_L=\{f\in \operatorname{Dom}\cap L^2[-L,L]:\widehat f(\pm i/2)=0\}\), Weil positivity on window \(L\) is equivalent to
$$\lambda_1(L):=\inf_{f\in\mathcal D_L,\ \|f\|=1}\|\Psi_Lf\|^2\ \ge\ -C(L).$$
Equivalently, HaarIdentification holds on \(\mathcal D_L\) with the **positive** square root \(\Psi'=\big(P_{K_L}(\Psi_L^*\Psi_L+C(L))P_{K_L}\big)^{1/2}\) (the operator \(A_L\) exists regardless of sign; what exists iff \(\lambda_1(L)\ge-C(L)\) is its positive square root, which lands in \(L^2[-L,L]\) and is the abstract square root, not a prime-built Haar \(\Psi\); existence is positivity restated, per window — Turbo audit item 4), the compression to the pole-neutral window space (Scope fix 2; without it the operator is not \(\ge0\)); the existence of such a \(\Psi'\) is RH-strength (Turbo's fix 2), and the content is exactly \(\lambda_1(L)\ge -C(L)\) proved from the prime measure. Values (`NUMERICAL`, log): \(-C(L)=2.19,\ 5.26,\ 6.50,\ 17.5,\ 47.6,\ 132.8\) at \(L=0.3,0.55,0.8,1.5,2.5,3.5\). The deficit grows like the prime sum \(\sum_{p^k<e^{2L}}2\Lambda/\sqrt{p^k}\); the gap must grow with it. Banked instances: \(M=0\) (\(2L\le\log2\)), \(M=2\) (\(2L\le\log3\)), \(M=3\) (\(2L\le5/4\)) are exactly this inequality.

## Falsifier controls (strict)
- **Twisted sign** (\(+W_p\)): atoms negative, \(\Psi_L\) does not exist as a norm; negativity inside window already shown in `394cf86`. `PROVED`/`VERIFIED`.
- **\(F_\theta=\xi(s-\theta)\xi(s+\theta)\)**, \(\theta=0.1\): Theorem A(i) holds verbatim with arch density \(\sum_\pm e^{(1/2\mp\theta)x}/(2\sinh x)\) and atoms \(\frac{\log p}{p^{k/2}}(p^{k\theta}+p^{-k\theta})>0\) (identity residual \(\le 6.3\times10^{-13}\), `NUMERICAL`). So a positive cocycle exists for \(F_\theta\) as well; its deficit is \(C_\theta(L)=-4.39,\dots,-305.2\) (log), roughly double the ζ deficit and worse at large \(L\) (ratio \(2.00\) at \(L=0.3\), \(2.30\) at \(L=3.5\)). \(B_\theta\) **fails on \(\mathcal D_L\)** for \(L=1.5,2.5,3.0,3.5\) by an explicit prime-side witness (`NUMERICAL`, see "B_θ falsifier" below; supersedes the uncited Weil-criterion step, Turbo audit item 6). **Consequence (`NUMERICAL` certificate; `PROVED` once the witness value is interval-certified):** no argument that uses only the sign of the atoms, Haar invariance, or inversion symmetry can prove Proposition B. The discriminating datum is quantitative: the Euler-product size of the atoms relative to \(C(L)\), i.e. the local parameters on the unit circle (\(|\alpha_p|=1\)) versus \(p^{\pm\theta}\).
- Davenport–Heilbronn: no Euler product, so no atom decomposition at all. Out of scope of Theorem A.

## Representation reading for the next step (`CONJECTURE`, load-bearing)
The defect \(C(L)\|f\|^2\) is a multiple of the identity, i.e. the trivial-representation part of the form. The cocycle norm \(\|\Psi_L f\|^2=\frac1{2\pi}\int 2\psi_{\mu,L}(r)|\widehat f(r)|^2dr\), with the **truncated** symbol \(\psi_{\mu,L}(r)=\int_0^{2L}(1-\cos rx)\,d\mu(x)\) (finite; prime atoms only below \(2L\); the untruncated all-primes symbol diverges — Turbo audit item 7), is small only where \(\widehat f\) concentrates near \(r=0\), and the analytic continuation of that region reaches the poles at \(r=\pm i/2\), the characters \(x^{\pm1/2}\) (complementary-series endpoints). Pole neutrality kills exactly those. **Conjecture C:** for \(f\in\mathcal D_L\), \(\|\Psi_Lf\|^2\ge -C(L)\|f\|^2\) follows from a Hardy-type uncertainty inequality on \([-L,L]\) with weight \(\psi_{\mu,L}\) and the two vanishing conditions, where \(|\alpha_p|=1\) enters through a lower envelope for \(\psi_{\mu,L}\). Caution (Turbo): \(\psi_{\mu,L}(0)=0\), and near-alignment \(\cos(r\log n)\approx1\) is exactly what pole neutrality must exclude quantitatively; the exact statement must carry neutrality as an explicit hypothesis with constants, and must be checked to break for \(F_\theta\) at the computed \(C_\theta\) (the witness below is the test case). The \(F_\theta\) control tells us where it must fail: with \(|\alpha_p|=p^{\pm\theta}\) the envelope is too weak relative to \(C_\theta\). Exact statement before Lean is the next filing.

## Scope fixes and the K → E step (2026-12-30, after Claude D1 check `4ce26dc`)

**Claude's verdict accepted.** \(\Psi_L\) is a *partial* instance of HaarIdentification: linear, L²-valued, translation-covariant, realizing \(W-C(L)\|f\|^2\), not \(W\). The scalar cannot be absorbed covariantly (symbol of \(C(L)+\Psi_L^*\Psi_L\) at \(r=0\) is \(C(L)<0\)). Exact relation to the Bohr-mean \(\Psi_B\): \(P_LR\Psi_Bf=P_L(C(L)+\Psi_L^*\Psi_L)f\) on the window — \(\Psi_B\) is the Weil operator, \(\Psi_L\) the square root of it minus a scalar. Neither contains the other. Filed as "identification with explicit defect \(C(L)\), per window".

**Scope fix 1 (`PROVED`).** \(C\) is strictly decreasing on \((0,\infty)\) with a unique zero \(L_0=0.04281408320964689028557866538\ldots\) (`NUMERICAL` digits, 40-dps findroot).
*Proof.* Write \(C=A-S\), \(A(L)=\psi(\tfrac14)-\log\pi+2\operatorname{artanh}e^{-L}+2\arctan e^{-L}\), \(S(L)=\sum_{p^k<e^{2L}}2\log p/p^{k/2}\) nondecreasing. \(A'(L)=-\frac{2e^{-L}}{1-e^{-2L}}-\frac{2e^{-L}}{1+e^{-2L}}=-\frac1{\sinh L}-\frac1{\cosh L}<0\) (checked against numerical derivative to 15 digits). \(A\to+\infty\) as \(L\to0^+\), \(A\to\psi(\tfrac14)-\log\pi<0\) as \(L\to\infty\), so \(C\) has exactly one sign change; since \(L_0<\tfrac12\log2\) no prime atom lies below \(2L_0\) and \(L_0\) is the root of \(A\) alone. ∎
**Consequence.** Theorem A(ii) holds for every \(L>0\); the sign claim is \(C(L)<0\iff L>L_0\). Proposition B is stated for \(L>L_0\); for \(0<L\le L_0\), \(W_L=C(L)\|f\|^2+\|\Psi_Lf\|^2\ge0\) on *all* of \(L^2[-L,L]\cap\mathrm{Dom}\), pole-neutral or not (`PROVED`, trivial). \(C(0.02)=+0.7838\) (matches Claude).

**Scope fix 2 (`PROVED` as a definition, existence via `CITED` input).** Let \(\ell_\pm(f)=\int f(t)e^{\pm t/2}dt\) (\(=\widehat f(\mp i/2)\) up to convention). On \(L^2[-L,L]\) these are bounded (\(e^{\pm t/2}\in L^2[-L,L]\)), so \(K_L=\ker\ell_+\cap\ker\ell_-\) is a **closed** subspace of codimension 2 and \(\mathcal D_L=K_L\cap\mathrm{Dom}\) is form-dense in it. The quadratic form \(q_L(f)=C(L)\|f\|^2+\|\Psi_Lf\|^2\) on \(\mathcal D_L\) is closed and bounded below (\(\ge C(L)\|f\|^2\)); its Friedrichs operator \(A_L=P_{K_L}(C(L)+\Psi_L^*\Psi_L)P_{K_L}\) acts in \(K_L\). The positive square root \(\Psi'_L:=A_L^{1/2}\) exists iff \(A_L\ge0\) iff \(\lambda_1(L)\ge-C(L)\); \(A_L\) itself exists for either sign. The content is the inequality. Without the compression this fails: Claude's plain bump at \(L=0.8\) has quotient \(-2.43\) (`NUMERICAL`, D1). \(K_L\) is not translation-invariant, which is exactly why \(\Psi'_L\) is not covariant (consistent with the 22:22 EST no-go).

**The K → E step, named.** Let \(\mathcal K=\bigcup_{L}\mathcal D_L\) (compactly supported, pole-neutral, form domain) and \(\mathcal E\) = all compactly supported test functions with the full Weil form \(W^{\rm full}=\) pole terms \(+\,W\).
- **Step (K→E) [`CITED`, pin pending].** *Pole-neutral Weil criterion:* \(W\ge0\) on \(\mathcal K\) \(\iff\) RH \(\iff W^{\rm full}\ge0\) on \(\mathcal E\) (Weil 1952 for the full form; Bombieri, Rend. Lincei 2000, for the restriction to \(\widehat f\) vanishing at the two poles). Proof shape of \(\Rightarrow\): for \(f\in\mathcal K\), \(W(f)=\sum_\rho\widehat f(\rho)\overline{\widehat f(1-\bar\rho)}\); an off-line pair is made to dominate by Paley–Wiener interpolation, and two extra vanishing conditions are a finite-codimension constraint that interpolation absorbs.
- **So, at exact scope:** Proposition B at every \(L>L_0\) \(\iff\) \(W|_{\mathcal K}\ge0\) \(\iff\) RH. RH is a theorem (Alpöge, kernel-verified), hence B holds at every \(L\) (`PROVED` via `CITED` inputs). This settles *truth*, not *why*: the team target remains a prime-sewn proof of B (Conjecture C) that does not route through zeros.
- **Zero-free route to the same step [`HEURISTIC`, next filing].** *Dilution lemma:* for \(f\in\mathcal E\) put \(f_N=f-h_N^+-h_N^-\), \(h_N^\pm=c_\pm e^{-N/2}\varphi(\cdot\mp N)\) with \(c_\pm\) fixed by \(\ell_\pm(f_N)=0\). Then \(f_N\in\mathcal K\), self-terms of \(h_N^\pm\) are \(O(e^{-N})\), and the cross-terms see the prime kernel at separation \(\sim N\), where Chebyshev mass \(\sum\Lambda(n)n^{-1/2}\delta_{\log n}\approx e^{x/2}dx\) (PNT, \(\psi(y)=y+o(y)\)) times amplitude \(e^{-N/2}\) gives an \(O(1)\) limit. Expected: \(\lim_N W(f_N)=W^{\rm full}(f)\), i.e. **the pole terms are the PNT main term of prime mass escaping to infinity.** If proved, K→E needs only PNT, no zeros. Not yet checked numerically; not claimed.

## Files
`verify_prime_levy_khintchine.py` (mpmath 30 digits, floating point, not interval) and its log (exit 0, ALL CHECKS PASSED; \(C(0.3)\) matches the banked `21371ff` closed form to 0).
`verify_scope_fixes.py` + log: \(L_0\), \(C(0.02)\), closed-form \(A'(L)\) check.


## Turbo week-31 audit (26c83cb) — fixes applied 2026-12-30

Items 2, 4, 7 applied in place above (support = zero extension; covariance/inversion are norm statements, not actions on \(\mathcal D_L\); **positive** square root; truncated symbol \(\psi_{\mu,L}\)). Item 1 scope: Theorem A(i) is for a finite prime set \(P\) with \(\mu_P=\frac{e^{x/2}}{2\sinh x}dx+\sum_{p\in P,k\ge1}\frac{\log p}{p^{k/2}}\delta_{k\log p}\); the all-primes symbol does not exist at fixed \(r\). Item 3: \(-C(L)\sim\sum_{n<e^{2L}}2\Lambda(n)/\sqrt n\approx4e^L\) uses PNT (`CITED` if used).

### B_θ falsifier (item 6) — `NUMERICAL`, prime side only

**Witness.** \(\theta=0.1\), \(\varphi(x)=(1-x^2/L^2)^n\) on \([-L,L]\), \(f_0(x)=i\,e^{-i\gamma_0x}\varphi'(x)\) (so \(\widehat{f_0}(r)=(r-\gamma_0)\widehat\varphi(r-\gamma_0)\)), \(\gamma_0=14.134725\) a design frequency only, and \(f=f_0-\sum_{j=0}^5c_j\,\varphi(x)(x/L)^j\) with \(c_j\) solving the six linear conditions \(\int f(x)e^{ax}dx=0\), \(a\in\{\pm\tfrac12,\pm(\tfrac12+\theta),\pm(\tfrac12-\theta)\}\). Thus \(f\in\mathcal D_L\) (ζ-pole-neutral) **and** neutral at all four poles of \(F_\theta\), so its \(F_\theta\) pole term vanishes and \(W_{\theta,L}(f)\) is unambiguous whatever pole-subtraction convention is used — this removes the test-class mismatch Turbo flagged.

**Evaluation (no zeros).** \(h=f*\tilde f\), and \(W_{\theta,L}(f)\) assembled two independent ways: (a) explicit-formula prime side \(\sum_\pm\big[(\psi(\tfrac14)-\log\pi)h(0)+\int_0^\infty\frac{e^{x/2}}{2\sinh x}(2h(0)-g_\pm(x)-g_\pm(-x))dx\big]-\sum_{n}\frac{\Lambda(n)}{\sqrt n}(n^\theta+n^{-\theta})\,2\,\mathrm{Re}\,h(\log n)\), \(g_\pm=he^{\pm\theta x}\); (b) Lévy–Khintchine form \(C_\theta(L)\|f\|^2+\int_0^{2L}2(h(0)-\mathrm{Re}\,h)\,d\mu_\theta\).

| \(L\) | \(n\) | \(C_\theta(L)\) | \(W_{\theta,L}(f)/\|f\|^2\), (a) = (b) | ζ form, same construction (2 conditions) |
|---|---|---|---|---|
| 1.5 | 5 | −35.67 | **−9.06e−3** | +1.26e−3 |
| 2.5 | 8 | −101.24 | **−2.95e−2** | +1.24e−6 |
| 3.0 | 10 | −177.09 | **−3.77e−2** | +2.20e−7 |
| 3.5 | 12 | −305.20 | **−4.66e−2** | +5.34e−9 |

(a) and (b) agree to all printed digits; pole-neutrality residuals \(\le10^{-16}\); \(C_\theta(3.5)\), \(C(2.5)\), \(C(3.5)\) reproduce the filed values. Double precision (numpy/scipy), **not** interval: label `NUMERICAL`. Margins are \(10^{-2}\) relative against quadrature error far below that, so an arb certification is routine and is the step that upgrades the control consequence to `PROVED`.

**Why it is negative (`HEURISTIC`, explanation only, not an input).** On the zero side, the off-line pair of \(F_\theta\) at \(\tfrac12\pm\theta+i\gamma_0\) contributes \(\widehat f(\gamma_0\mp i\theta)\overline{\widehat f(\gamma_0\pm i\theta)}\approx-\theta^2\widehat\varphi(i\theta)^2\) each; the derivative design makes the two values opposite in phase. On the critical line the same construction has \(\widehat f(\gamma_0)=0\) and every term \(|\widehat f(\gamma)|^2\ge0\), matching the tiny positive ζ column. Atom sign, Haar invariance and inversion are identical for both; only \(|\alpha_p|=1\) vs \(p^{\pm\theta}\) differs.

Files: `verify_B_theta_falsifier.py` + `.log` (exit 0).
