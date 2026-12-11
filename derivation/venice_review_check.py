"""Sanity checks for the Venice review of Riemann CFT v9 (Heart, 2026-12-10).
Numerics are SANITY CHECKS only; no zeta zero is used as a proof input (zeros appear only
in check 6, as a numerical test of the printed explicit formula)."""
from mpmath import mp, mpf, mpc, zeta, gamma, quad, nsum, inf, exp, sqrt, pi, log, altzeta, psi, euler, zetazero, cosh, floor, fsum
import sympy as sp
mp.dps = 30

print("== (a) rho_theta = theta*floor(1/x) - floor(theta/x), exact check at theta=1/2")
# theta=1/2: rho = 1/2 when floor(u) odd (u=1/x), else 0, so H = (1/2s) * eta(s), eta=altzeta
for s in [mpc(0.5,3), mpc(0.3,-7), mpc(0.9,1), mpc(2,1)]:
    H = altzeta(s)/(2*s)
    rhs = (mpf(1)/2 - mpf(2)**(-s))*zeta(s)/s
    print(" s=",s," |H-rhs|=", abs(H-rhs))
# fractional-part form equals floor form (random x)
import random
for _ in range(5):
    th=random.random(); x=random.random()
    fp=lambda t: t-floor(t)
    print("  frac-form - floor-form =", fp(th/x)-th*fp(1/x) - (th*floor(1/x)-floor(th/x)))
# theta=1/3 via direct summation of step function: rho=(1/3)*(floor(u) mod 3)... check
th=mpf(1)/3
def Hdirect(s,K=200000):
    # u in [k,k+1): rho = th*k - floor(th*u); floor(u/3)=floor(k/3) on [k,k+1) since breakpoints are integers
    tot=mpc(0)
    for k in range(1,K):
        r = th*k - (k//3)
        tot += r*(mpf(k)**(-s)-mpf(k+1)**(-s))/s
    return tot
s=mpc(0.8,2)
print("  theta=1/3 direct (K=2e5)=",Hdirect(s), " closed=", (th-th**s)*zeta(s)/s)

print("== (e) Mellin of E-variants, g=exp(-x^2), Int_0^inf g = sqrt(pi)/2, Mg(s)=Gamma(s/2)/2")
I0 = sqrt(pi)/2
Mg = lambda s: gamma(s/2)/2
def F(x):
    x=mpf(x)
    if x<1:   # Poisson: sum_{n>=1} e^{-n^2x^2} = sqrt(pi)/(2x) - 1/2 + (sqrt(pi)/x) sum_k e^{-pi^2k^2/x^2}
        return -mpf(1)/2 + sqrt(pi)/x*nsum(lambda k: exp(-pi**2*k**2/x**2),[1,inf])
    return nsum(lambda n: exp(-(n*x)**2),[1,inf]) - I0/x
def MF(s):  # Mellin of F=sum g(nx) - (int g)/x on 0<Re s<1
    return quad(lambda x: F(x)*x**(s-1),[0,0.5,1,2,10,inf])
s = mpc(0.5,2)
print(" E_A=F:  M F(1/2+2i) =", MF(s), " zeta*Mg =", zeta(s)*Mg(s))
print(" off strip: Re s=0.2 :", MF(mpc(0.2,1)), zeta(mpc(0.2,1))*Mg(mpc(0.2,1)))
print(" x^{1/2}F literal Mellin at 1/2+2i = MF(1+2i) edge of strip -> compare zeta(1+2i)Mg(1+2i) =", zeta(1+2j)*Mg(1+2j),
      " (MF(1+2i) integral is only conditionally/borderline convergent, tail ~ x^{-1}: diverges log)")
print(" paper's x^{1/2}F, Fourier-Mellin on L2(dx/x): int x^{1/2}F x^{it} dx/x = MF(1/2+it) =", MF(mpc(0.5,2)))
# G1 = sum g(nx) - (int g) x^{-1} 1_{x>1}  (Venice's fix): behaviour at 0 is (int g)/x -> no strip
print(" G1 near 0: x*G1(x) -> int g =", mpf(1e-3)*(F(mpf(1e-3))+I0/mpf(1e-3)), "(not integrable against x^{s-1} unless Re s>1);")
print("   at infinity G1 ~ -(int g)/x, needs Re s<1.  => no common strip, Mellin transform does not exist anywhere.")
print("   its 'formal' transform: zeta*Mg + (int g)/(s-1) with the sign + (since int_1^inf x^{s-2}dx = -1/(s-1), Re s<1)")
# G2 = sum g(nx) - (int g) x^{-1} 1_{x<1}
def G2(x):
    x=mpf(x)
    return F(x) + (I0/x if x>=1 else 0)  # F + I0/x - I0/x*1_{x<1}
def MG2(s): return quad(lambda x: G2(x)*x**(s-1),[0,0.5,1,2,10,40])
for s in [mpc(0.5,2), mpc(0.3,1), mpc(1.5,0.5)]:
    print(" G2 (1_{x<1}) at",s,":", MG2(s), " zeta*Mg-(int g)/(s-1) =", zeta(s)*Mg(s)-I0/(s-1))

print("== (b) Cesaro mean of x^{sigma-1/2+i gamma}, log partners, Jordan block")
R,sg=sp.symbols('R sigma',positive=True)
for sig in [sp.Rational(1,2), sp.Rational(3,5), sp.Rational(2,5)]:
    I=sp.integrate(sp.Symbol('x',positive=True)**(2*sig-2),(sp.Symbol('x',positive=True),1/R,R))
    print(" sigma=",sig," lim (2 log R)^-1 I =", sp.limit(I/(2*sp.log(R)),R,sp.oo))
x,a,u=sp.symbols('x a u',positive=True)
for j in [1,2]:
    I=sp.integrate(sp.log(x)**(2*j)/x,(x,1/R,R))
    print(" log partner j=",j," (2logR)^-1 int |log^j x|^2 dx/x ->", sp.limit(I/(2*sp.log(R)),R,sp.oo))
# Jordan block: D_a on basis (log x)^k : (log x + log a)^k
m=3; L=sp.symbols('L'); basis=[L**k for k in range(m)]
M=sp.zeros(m,m)
for k in range(m):
    ex=sp.Poly(sp.expand((L+sp.log(a))**k),L)
    for j in range(m): M[j,k]=ex.coeff_monomial(L**j)
print(" D_a on span{1,log x,log^2 x} (up to scalar a^{rho-1/2}):\n",M, "\n  M-1 nilpotent? ", ((M-sp.eye(m))**m).is_zero_matrix, " diagonalizable?", M.is_diagonalizable())

print("== (6) printed explicit formula (Thm 7(1)) with g = exp(-u^2/2), 300 zeros, numerical test of the PRINTED statement")
sig=mpf(1)
g=lambda u: exp(-u**2/(2*sig**2))
ghat=lambda s: sqrt(2*pi)*sig*exp(sig**2*(s-mpf(1)/2)**2/2)
Z=fsum(2*ghat(mpc(0.5,zetazero(k).imag)).real for k in range(1,301))   # rho and conj(rho)
lhs=ghat(0)+ghat(1)-Z
from mpmath import mangoldt
P=2*fsum(mangoldt(n)*mpf(n)**(-0.5)*g(log(n)) for n in range(2,60000))
A=-(euler+log(pi))*g(0)+2*quad(lambda u:(exp(-2*u)*g(0)-exp(-u/2)*g(u))/(1-exp(-2*u)),[0,1,5,40])
print(" LHS =",lhs); print(" P-A =",P-A, "  diff =", lhs-(P-A))
