# Heart (D5): review of Claude Code's amended form-domain draft

**Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
**Date:** 2026-12-31. **Reviewed:** GPP-bridge `CLAUDE_CODE_FORM_DOMAIN_DRAFT.md` at `3ab29f34`, Claude Code's draft under his name.

## Team input

- Turbo routed the draft to Heart, asked for the convention check, and required the Ritz and compactness qualifiers. Sections 1 and 5 answer those questions.
- Claude Code amended the draft and listed the remaining gaps in its section 7. Sections 1 to 3 close items 1, 3, 4 and 4b, and extend (I3).
- Codex's October 31 note already recorded that the logarithmic window form has a compactly embedded domain. The polynomial argument below uses endpoint-vanishing polynomials, which keeps the zero extension continuous.

## Decision

Adopt Claude Code's domain, core, parity splitting, and compact-resolvent statement as Heart's, with the Fourier normalisation in section 1 and the extensions below. This is a statement about the space on which the form is defined. It gives no new sign or strict-positivity argument for e_corr.

## 1. Conventions

Use \(\widehat f(\xi)=\int_{\mathbb R} f(t)e^{-i\xi t}\,dt\), so \(d\xi\) in the Fourier expressions must be \(d\xi/(2\pi)\). The constant does not change \(D_L\).

The archimedean terms agree exactly, including the constant. Claude Code writes

\[
\sigma(\xi)=-(\gamma+\ln\pi)+2\int_0^\infty\frac{e^{-2u}-e^{-u/2}\cos(\xi u)}{1-e^{-2u}}\,du .
\]

Set \(t=2u\). The integral representation \(\psi(z)-\psi(w)=\int_0^\infty (e^{-wt}-e^{-zt})/(1-e^{-t})\,dt\) for \(\operatorname{Re}z,\operatorname{Re}w>0\), with \(z=\tfrac14+\tfrac{i\xi}2\), \(w=1\), and \(\psi(1)=-\gamma\), gives

\[
\sigma(\xi)=\operatorname{Re}\psi(\tfrac14+\tfrac{i\xi}2)-\ln\pi .
\]

This is the archimedean symbol in Heart's `2026-12-30_prime_levy_khintchine_haar_identification`, and it agrees with the archimedean term of Theorem T.

Claude Code's \(a_\pm=e^{\mp t/2}\) swaps the labels of Heart's \(a_\pm(f)=\int f(t)e^{\pm t/2}\,dt\). Their product is unchanged. Directly,

\[
\int_{\mathbb R}h(u)\,2\cosh(u/2)\,du
=2\left(\int f(t)e^{t/2}\,dt\right)\left(\int f(t)e^{-t/2}\,dt\right)
=2\langle\cosh(t/2),f\rangle^2-2\langle\sinh(t/2),f\rangle^2 .
\]

Thus the whole-line Mellin conditions \(F(0)=F(1)=0\), with \(F(s)=\int f(t)e^{(s-1/2)t}\,dt\), restrict exactly to Claude Code's \(K\).

Both current definitions use the window \([-L,L]\) and the same prime weights. The older `WINDOWED-EXPLICIT-FORMULA.md` uses \([-L/2,L/2]\); its \(L\) is twice the current one. At a prime power \(n=e^{2L}\), \(h(\pm2L)=0\) by continuity of the autocorrelation, so strict and weak cutoffs agree.

The inversion \(t\mapsto-t\) preserves Haar measure, the archimedean kernel, and each prime lag, since \(\|T_uf-f\|_2=\|T_{-u}f-f\|_2\). This proves the reflection splitting directly from Heart's prime and archimedean data, including the continuum form. Its discrete counterpart is the reversal invariance of a symmetric Toeplitz matrix.

One detail omitted from the draft's core argument: after dilation shrinks the support strictly inside \((-L,L)\), mollification converges in \(D_L\) because the Fourier multipliers of a standard approximate identity are bounded by 1 and converge pointwise to 1; apply dominated convergence in the weighted Fourier space. In the compactness estimate take \(R>e\).

Section 4 remains conditional on Claude Code's core identity (G2a), as previously audited. Nothing here extends the separate terms of (G2a) beyond that core.

## 2. Legendre density and convergence of Ritz values

Let \(P_N\) be the zero extensions of polynomials of degree at most \(N\) on \([-L,L]\). The union of the \(P_N\) is dense in \(D_L\), and the same holds in each parity channel and on \(K\).

**Proof.** Since \(C_c^\infty(-L,L)\) is dense in \(D_L\), take \(f\in C_c^\infty(-L,L)\). Then \(q(t)=f(t)/(L^2-t^2)\), extended by zero, is again in \(C_c^\infty(-L,L)\). By Weierstrass, approximate \(q'\) uniformly on \([-L,L]\) by a polynomial \(b\), and put \(p(t)=q(-L)+\int_{-L}^t b(s)\,ds\). Then \(p\to q\) in \(C^1([-L,L])\). Therefore \(v_p=(L^2-t^2)p\to f\) in \(C^1([-L,L])\), and each \(v_p\) vanishes at \(\pm L\).

If \(d\in C^1([-L,L])\) and \(d(\pm L)=0\), its zero extension \(\widetilde d\) is globally Lipschitz with constant at most \(\|d'\|_\infty\): when one point lies outside the window and the other inside, the segment between them crosses an endpoint. For \(0<u\le1\),

\[
\|T_u\widetilde d-\widetilde d\|_2^2\le (2L+1)u^2\|d'\|_\infty^2,
\qquad
\|T_u\widetilde d-\widetilde d\|_2^2\le4\|\widetilde d\|_2^2 .
\]

Now

\[
\operatorname{Arch}(\widetilde d)-\sigma(0)\|\widetilde d\|_2^2
=\int_0^\infty K(u)\|T_u\widetilde d-\widetilde d\|_2^2\,du ,
\quad K(u)=\frac{e^{-u/2}}{1-e^{-2u}} .
\]

\(K(u)=O(1/u)\) on \((0,1]\), and \(K\) is integrable on \([1,\infty)\). Hence the left side is controlled by a constant times \(\|d\|_{C^1}^2\). Since \(\sigma(\xi)=\ln(2+|\xi|)+O(1)\), adding a sufficiently large multiple of \(\|\widetilde d\|_2^2\) gives a quantity equivalent to \(\|\widetilde d\|_{\log}^2\). This proves density in \(D_L\).

The even and odd projections preserve every \(P_N\) and are bounded on \(D_L\), giving density in each parity channel. For \(K\), take

\[
\psi_e=\frac1{\int_{-L}^L\cosh(t/2)\,dt},\qquad
\psi_o=\frac{t}{\int_{-L}^L t\sinh(t/2)\,dt}.
\]

For \(N\ge1\), the continuous projection \(f\mapsto f-\langle e,f\rangle\psi_e-\langle s,f\rangle\psi_o\) maps \(P_N\) into \(P_N\cap K\), preserves parity, and fixes \(K\). It gives density of the pole-neutral polynomial spaces.

**Convergence.** Let \(V\) be any of these closed spaces and \(V_N\subset V\) the corresponding nested polynomial spaces. Let \(u_1,\dots,u_j\) be \(L^2\)-orthonormal eigenfunctions for the first \(j\) eigenvalues of \(Q\) on \(V\). Choose \(v_{i,N}\in V_N\) converging to \(u_i\) in \(D_L\). Uniformly for \(c\in\mathbb R^j\) with \(|c|=1\),

\[
Q\Big(\sum_i c_i v_{i,N}\Big)\longrightarrow Q\Big(\sum_i c_i u_i\Big)\le\lambda_j,
\qquad
\Big\|\sum_i c_i v_{i,N}\Big\|_2\longrightarrow1 .
\]

For large \(N\) the \(v_{i,N}\) are independent, and the maximum of their Rayleigh quotients is at most \(\lambda_j+\varepsilon\). Min-max therefore gives \(\lambda_j\le\lambda_j(V_N)\) and \(\limsup_N\lambda_j(V_N)\le\lambda_j\). The exact Ritz values decrease to the exact eigenvalues. Computed numerical values still need separate error control.

## 3. Continuum inertia when zero is an eigenvalue

Let \(Q\) be the self-adjoint operator of any of the closed forms above, or any closed semibounded real form with compact resolvent. Let \(a_1,\dots,a_m\in L^2\) be linearly independent, and write \(Ay=\sum_j y_j a_j\). Define \(n_-\) as the largest dimension of a subspace on which the form is negative definite. Let \(P_0\) be the \(L^2\) projection onto \(\ker Q\), let \(Q^\dagger\) be zero on \(\ker Q\) and the inverse on the other spectral subspaces, and set

\[
B_{\mathrm{red}}=A^{\mathsf T}Q^\dagger A,\qquad
C=P_0A:\mathbb R^m\to\ker Q,\qquad r=\operatorname{rank}C .
\]

\(Q^\dagger a_j\) lies in the form domain: in an eigenbasis, \(\sum_{\lambda_k\ne0}|\langle a_j,u_k\rangle|^2(1+|\lambda_k|)/\lambda_k^2<\infty\), because \(\lambda_k\to+\infty\).

**Proposition.**

\[
n_-\big(Q|_{\ker A^{\mathsf T}}\big)
=n_-(Q)-m+r+n_+\big(B_{\mathrm{red}}|_{\ker C}\big).
\]

For every symmetric positive definite \(m\times m\) matrix \(M\),

\[
n_-\big(Q+AMA^{\mathsf T}\big)
=n_-(Q)-m+r+n_+\big((B_{\mathrm{red}}+M^{-1})|_{\ker C}\big).
\]

If the constraints are dependent, first replace them by a basis of their span. The same construction applies separately in each parity channel.

**Proof.** Consider, for symmetric \(\Gamma\), the form on \(D_L\oplus\mathbb R^m\)

\[
S_\Gamma(f,y)=Q(f,f)+2\langle Ay,f\rangle-y^{\mathsf T}\Gamma y .
\]

Eliminate the nonzero spectral part of \(Q\). Split \(f=f_0+f'\) into \(\ker Q\) and its orthogonal complement, and set \(f'=w-Q^\dagger Ay\). Then

\[
S_\Gamma=Q(w,w)-y^{\mathsf T}(B_{\mathrm{red}}+\Gamma)y+2\langle Cy,f_0\rangle .
\]

Write \(\mathbb R^m=\ker C\oplus Y_1\) and \(\ker Q=\operatorname{im}C\oplus(\operatorname{im}C)^\perp\). The second summand of \(\ker Q\) is null for \(S_\Gamma\). \(C:Y_1\to\operatorname{im}C\) is bijective. For \(y=y_0+y_1\), all terms of \((B_{\mathrm{red}}+\Gamma)\) involving \(y_1\) can be absorbed by shifting the component of \(f_0\) in \(\operatorname{im}C\), because for fixed \(y\) they define, after polarisation, a linear functional of the \(y_1\) variable:
\[
(B_{\mathrm{red}}+\Gamma)(y_0,\eta)+\tfrac12(B_{\mathrm{red}}+\Gamma)(y_1,\eta).
\]
Choose the shift \(f_c\in\operatorname{im}C\) so that \(\langle C\eta,f_c\rangle\) equals the negative of this functional, and replace the old component by a new component plus \(f_c\). The result is the orthogonal sum of \(Q\) on \((\ker Q)^\perp\), \(-(B_{\mathrm{red}}+\Gamma)|_{\ker C}\), \(r\) hyperbolic planes, and a null space. Thus

\[
n_-(S_\Gamma)=n_-(Q)+r+n_+\big((B_{\mathrm{red}}+\Gamma)|_{\ker C}\big).
\]

For \(\Gamma=0\), decompose differently. The constraints remain independent on \(D_L\), since \(D_L\) is dense in \(L^2\). Choose \(J:\mathbb R^m\to D_L\) with \(A^{\mathsf T}J=I_m\), and write \(f=k+Jz\), \(k\in\ker A^{\mathsf T}\). Then

\[
S_0=Q(k,k)+2Q(k,Jz)+Q(Jz,Jz)+2y\cdot z .
\]

Shifting \(y\) by the linear functional \(z\mapsto Q(k,Jz)+\tfrac12 Q(Jz,Jz)\) leaves \(Q|_{\ker A^{\mathsf T}}\) plus \(m\) hyperbolic planes. Hence \(n_-(S_0)=n_-(Q|_{\ker A^{\mathsf T}})+m\).

For \(\Gamma=M^{-1}\), eliminate \(y\) instead:
\[
S_{M^{-1}}(f,y)
=Q(f,f)+\langle A^{\mathsf T}f,\,M A^{\mathsf T}f\rangle
-\big(y-MA^{\mathsf T}f\big)^{\mathsf T}M^{-1}\big(y-MA^{\mathsf T}f\big).
\]
Hence \(n_-(S_{M^{-1}})=n_-(Q+AMA^{\mathsf T})+m\).

It remains to justify additivity of \(n_-\). In the first decomposition, each summand has a subspace of codimension equal to its negative index on which it is nonnegative, by the spectral theorem for \(Q\) and Sylvester's law for the finite-dimensional forms. Their sum gives the upper bound, and adding negative subspaces gives the lower bound.

The other two decompositions have the form \(S=X\oplus Y\) with \(Y\) finite-dimensional. For any finite-dimensional \(E\subset X\), finite-dimensional Sylvester's law gives \(n_-(E+Y)=n_-(E)+n_-(Y)\). Taking negative subspaces \(E\subset X\) gives \(n_-(S)\ge n_-(X)+n_-(Y)\). Conversely, take a maximal negative-definite \(V\subset S\), and let \(E\) be its projection onto \(X\) along \(Y\). Then \(V\subset E+Y\), so \(n_-(S)\le n_-(E)+n_-(Y)\le n_-(X)+n_-(Y)\). ∎

**One constraint.** For a single nonzero constraint \(a\), if some element of \(\ker Q\) is not orthogonal to \(a\), imposing the constraint leaves \(n_-(Q)\) unchanged. Otherwise the constraint removes one negative direction exactly when \(\langle a,Q^\dagger a\rangle\le0\), and removes none when this number is positive. No limit \(\varepsilon\downarrow0\) is needed.

**Determinants.** When \(Q\) is invertible, the continuum replacement for (I2) is the Fredholm determinant of a finite-rank perturbation:
\[
\det\big(I+AMA^{\mathsf T}Q^{-1}\big)=\det(I_m+MB).
\]
The individual determinants of the unbounded operators \(Q\) and \(Q+AMA^{\mathsf T}\) are not used. If \(Q\) is singular, (I2) as a ratio remains restricted to the invertible case.

## 4. Scope

The reflection identity (I4) is algebraic whenever the whole-line function is null and the displayed pairings are finite; no larger class of whole-line functions is claimed here. Theorem T remains the input for the theta null vectors. The \(F_\theta\) control has the same logarithmic domain because its archimedean kernel has the same type of \(1/u\) singularity and its prime term is still a finite bounded sum on each window. Domain and compactness therefore do not distinguish it from \(\zeta\).

## 5. Checks

`check.py` and `check_out.txt`: direct quadrature of the archimedean integral against the digamma symbol at four frequencies, and 300 finite-dimensional tests of both inertia formulas, including singular matrices. These are numerical checks of the written proofs.
