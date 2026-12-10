# Step checks for 2026-12-10_bb_unitarity_renormalizability_bulk_boundary.md. No zeta zeros are used.
import numpy as np, mpmath as mp
from sympy import primerange
N=10**6
Lam=np.zeros(N+1)
for p in primerange(2,N+1):
    q=p
    while q<=N: Lam[q]=np.log(p); q*=p
n=np.arange(N+1)
def P(h,x):  # sum_n Lam(n) h(x/n)
    m=np.arange(1,int(x)+1); return float(np.sum(Lam[m]*h(x,m)))
cheb=lambda x,m: (x//m)-2*(x//(2*m))       # integer weight in {0,1}: zeta-multiple (D(s)=1-2^{1-s})
psi =lambda x,m: (m<=x).astype(float)      # psi(x): weight 1_{n<=x}, NOT a zeta-multiple
print("x, Chebyshev-weight sum - x log2 (zero-blind, expect O(log x)), psi(x)-x (zero-sensitive)")
for x in [1e3,1e4,1e5,3e5,1e6]:
    x=int(x); print(x, round(P(cheb,x)-x*np.log(2),3), round(P(psi,x)-x,3), " log x=",round(np.log(x),2), " sqrt x=",round(x**.5,1))
# Chebyshev identity: sum Lam(n) floor(x/n) = log x!
x=1000; print("identity:", P(lambda x,m: x//m, x), float(mp.loggamma(x+1)))
# Eisenstein scattering phi(s)=xi(2s-1)/xi(2s) is unimodular on Re s=1/2 (bulk unitarity <-> FE)
xi=lambda s: s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
for t in (0.7,3.3,11.0):
    s=mp.mpc(0.5,t); print("t",t,"|phi|",mp.nstr(abs(xi(2*s-1)/xi(2*s)),12))
# local half-density channel K_p = p^{-1/2} U_p: norm p^{-1/2}; sup over p
print("max local half-density norm 2^-1/2 =",2**-0.5, " log 2 =",np.log(2))
