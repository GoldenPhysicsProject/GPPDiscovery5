# Theta kernel Phi (Fourier transform = xi) as null vector of the prime-side window Weil form. NUMERICAL, float64.
# Q = pole-free window form (arch - primes, p^k<e^{2L}); W = Q + A J A^T. Predictions:
#  a_+(Phi)=a_-(Phi)=xi(1)=1/2 ; Q Phi = -cosh(t/2) functional ; Q Phi1 = +sinh(t/2)/2 with Phi1=-Phi' ; W Phi ~ 0.
import numpy as np, scipy.special as sp
from perron_pole import mats
def Phi(t):
    s=0*t
    for n in range(1,12):
        s+= (2*np.pi**2*n**4*np.exp(4.5*t)-3*np.pi*n**2*np.exp(2.5*t))*np.exp(-np.pi*n**2*np.exp(2*t))
    return 2*s  # normalization: int Phi e^{(s-1/2)t} dt = xi(s), so a_pm(Phi)=xi(1)=xi(0)=1/2
def dPhi(t,h=1e-5): return (Phi(t+h)-Phi(t-h))/(2*h)
for L in [0.8,1.1,1.5]:  # N=36 Legendre under-resolves Phi beyond L~1.5 (L=2.5 tried, discarded)
    N=36; Q,G,ce,so=mats(L,0.0,N)
    u,wq=np.polynomial.legendre.leggauss(400)
    coef=lambda g: np.array([np.sum(wq*L*sp.eval_legendre(n,u)*g(L*u))/np.sqrt(2*L/(2*n+1)) for n in range(N)])
    # expansion coefficients in the (approximately orthonormal) basis: solve G c = <basis, g>
    cP=np.linalg.solve(G,coef(Phi)); cP1=np.linalg.solve(G,coef(lambda t:-dPhi(t)))
    aP=(cP@(ce+so), cP@(ce-so)); aP1=(cP1@(ce+so), cP1@(ce-so))
    r0=Q@cP+ce; r1=Q@cP1-so/2
    A=np.stack([ce+so,ce-so],1); J=np.array([[0,1],[1,0]])
    WP=Q@cP+A@J@A.T@cP
    nrm=lambda v: np.sqrt(v@np.linalg.solve(G,v))
    print(f"L={L}: a+(Phi)={aP[0]:.10f} a-(Phi)={aP[1]:.10f} | a+(Phi1)={aP1[0]:+.10f} a-(Phi1)={aP1[1]:+.10f} | "
          f"|Q Phi + cosh|/|cosh|={nrm(r0)/nrm(ce):.2e} |Q Phi1 - sinh/2|/|sinh/2|={nrm(r1)/nrm(so/2):.2e} | W(Phi,Phi)={cP@WP:+.2e} |Phi|^2={cP@G@cP:.4f}",flush=True)
