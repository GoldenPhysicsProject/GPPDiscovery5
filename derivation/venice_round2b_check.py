"""Round 2b: sharper numerics for C (positivity form for complex f) and D (theta Mellin)."""
from mpmath import mp, mpf, mpc, zeta, gamma, quad, nsum, inf, exp, sqrt, pi, zetazero
mp.dps=25
print("== C with narrow Gaussians (sigma=0.1), 150 zeros, as a numerical illustration")
sig=mpf('0.1')
G=lambda z: sqrt(2*pi)*sig*exp(sig**2*z**2/2)       # int e^{-u^2/(2 sig^2)+zu}du
def fhat_c(s):   # f(u)=e^{-u^2/(2sig^2)}(1+i u^2/sig^2)   (complex)
    z=s-mpf(1)/2; return G(z)*(1+1j*(1+sig**2*z**2))
def fhat_r(s):   # real f=e^{-u^2/2sig^2}(1+u)
    z=s-mpf(1)/2; return G(z)*(1+sig**2*z)
zs=[zetazero(k).imag for k in range(1,151)]
def form(fhat, conj):
    t=mpc(0)
    for g in zs:
        for rho in (mpc(0.5,g),mpc(0.5,-g)):
            t+= fhat(rho)*((fhat(1-rho.conjugate())).conjugate() if conj else fhat(1-rho))
    return t
print(" complex f, printed f~(x)=f(-x):  ",form(fhat_c,False))
print(" complex f, f~=conj f(-x):         ",form(fhat_c,True))
print(" real f, printed f~:               ",form(fhat_r,False))
print("== D: theta Mellin with Jacobi for x<1")
def th2(x):  # theta(x^2)=sum_{n in Z} e^{-pi n^2 x^2}
    if x>=1: return 1+2*nsum(lambda n: exp(-pi*n**2*x**2),[1,inf])
    return (1+2*nsum(lambda n: exp(-pi*n**2/x**2),[1,inf]))/x
for s in [mpc(2,1),mpc(3,0),mpc(1.5,-2)]:
    M=quad(lambda x:(th2(x)-1)*x**(s-1),[0,0.25,0.5,1,2,4,8])
    ex=pi**(-s/2)*gamma(s/2)*zeta(s)
    print(" s=",s," M=",M," pi^(-s/2)G(s/2)zeta=",ex," ratio M/ex=",M/ex)
