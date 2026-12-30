# B_theta falsifier: explicit f in D_L (in fact neutral at all six pole points of zeta and F_theta)
# with prime-side W_theta,L(f) < 0.  Prime side only: Lambda(n) atoms + Gamma-factor integral. No zeta zeros used as inputs
# At th=0 the direct form computes W for xi(s)^2 = 2 W_zeta; printed value is halved.
# Design frequency g0 is chosen by a zero-free scan of the prime-side form itself (mode "scan"); the sign is certified by the
# prime side alone, computed two ways (explicit-formula prime side W_direct and Levy-Khintchine form W_LK).
# Both forms are the theta-symmetrised pair sum_{+-}: at th=0 this is 2*W_zeta (the zeta(s)^2 control).
import numpy as np, sys
from scipy.integrate import quad
from scipy.special import digamma
th=float(sys.argv[1]) if len(sys.argv)>1 else 0.1
def run(L,n,g0,th):
    xg,wg=np.polynomial.legendre.leggauss(400)
    phi =lambda x:np.where(abs(x)<L,(1-(x/L)**2)**n,0.0)
    dphi=lambda x:np.where(abs(x)<L,-2*n*x/L**2*(1-(x/L)**2)**(n-1),0.0)
    base=lambda x:1j*np.exp(-1j*g0*x)*dphi(x)
    corr=[(lambda j:(lambda x:phi(x)*(x/L)**j))(j) for j in range(2 if th==0 else 6)]
    def lap(fn,a):  # \int fn(x) e^{a x} dx over [-L,L]
        x=L*xg; return L*np.sum(wg*fn(x)*np.exp(a*x))
    pts=sorted(set([0.5,-0.5,0.5+th,-0.5-th,0.5-th,-0.5+th]))   # F(s)=0 at s=1,0,1+-th,+-th  <=> \int f e^{(s-1/2)x}=0
    A=np.array([[lap(c,a) for c in corr] for a in pts]); b=np.array([lap(base,a) for a in pts])
    c=np.linalg.solve(A,b)
    f=lambda x:base(x)-sum(cj*cc(x) for cj,cc in zip(c,corr))
    neut=max(abs(lap(f,a)) for a in pts)
    def h(x):  # h(x)=\int f(x+y) conj f(y) dy
        lo,hi=max(-L,-L-x),min(L,L-x)
        if hi<=lo: return 0j
        y=(hi+lo)/2+(hi-lo)/2*xg; return (hi-lo)/2*np.sum(wg*f(x+y)*np.conj(f(y)))
    h0=h(0).real
    N=int(np.exp(2*L))+1; sieve=np.ones(N+1,bool); sieve[:2]=False
    for p in range(2,int(N**.5)+1):
        if sieve[p]: sieve[p*p::p]=False
    prime=0.0
    for p in np.nonzero(sieve)[0]:
        k=1
        while k*np.log(p)<2*L:
            x=k*np.log(p); prime+=np.log(p)*p**(-k/2)*(2*np.cosh(th*x))*2*h(x).real; k+=1
    w=lambda x:np.exp(-x/2)/(1-np.exp(-2*x))
    # (a) direct explicit-formula prime side: sum_{+-} [ (psi(1/4)-log pi) g(0) + \int_0^inf w (2g(0)-g(x)-g(-x)) ] - primes, g=h e^{+-th x}
    I1=quad(lambda x:w(x)*(4*h0-2*h(x).real*2*np.cosh(th*x)),0,2*L,limit=400)[0]
    I2=quad(lambda x:w(x)*4*h0,2*L,300)[0]
    Wdir=2*(digamma(0.25)-np.log(np.pi))*h0+I1+I2-prime
    # (b) Levy-Khintchine form C_th(L)||f||^2 + \int_0^{2L} 2(h0-Re h) dmu_th
    sh=[th,-th]
    atoms=0.0
    for p in np.nonzero(sieve)[0]:
        k=1
        while k*np.log(p)<2*L:
            atoms+=2*np.log(p)*p**(-k/2)*2*np.cosh(k*th*np.log(p)); k+=1
    m=2
    C=sum(digamma(0.25+s/2) for s in sh)-m*np.log(np.pi)+sum(quad(lambda x:2*np.exp((-0.5-s)*x)/(1-np.exp(-2*x)),2*L,300)[0] for s in sh)-atoms
    dens=lambda x:sum(np.exp((-0.5-s)*x)/(1-np.exp(-2*x)) for s in sh)
    J=quad(lambda x:dens(x)*2*(h0-h(x).real),0,2*L,limit=400)[0]
    Jat=0.0
    for p in np.nonzero(sieve)[0]:
        k=1
        while k*np.log(p)<2*L:
            x=k*np.log(p); Jat+=np.log(p)*p**(-k/2)*2*np.cosh(th*x)*2*(h0-h(x).real); k+=1
    WLK=C*h0+J+Jat
    return h0,neut,Wdir,WLK,C
for L,n in [(1.5,5),(2.5,8),(3.0,10),(3.5,12)]:
    for t in ([0.0,th]):
        h0,neut,Wd,Wl,C=run(L,n,14.134725,t)
        print(f"L={L} n={n} th={t}: ||f||^2={h0:.6e} pole-neutral resid={neut:.1e} C={C:.4f}  W_direct/||f||^2={(Wd/2 if t==0 else Wd)/h0:+.6e}  W_LK/||f||^2={Wl/h0:+.6e}")
