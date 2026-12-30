# Is the single negative direction of the window form the pole character cosh(t/2) / sinh(t/2)? NUMERICAL, no zeros.
import numpy as np, scipy.special as sp
from scipy.linalg import eigh
from minimizer import tau
def mats(L,th,N=36,R=6000.0,nr=800001):
    r=np.linspace(-R,R,nr); dr=r[1]-r[0]
    F=np.array([2*L*(-1j)**n*sp.spherical_jn(n,L*r)/np.sqrt(2*L/(2*n+1)) for n in range(N)])
    t=tau(r,L,th)
    Q=np.real((F*t)@F.conj().T)*dr/(2*np.pi); Q=(Q+Q.T)/2
    G=np.real(F@F.conj().T)*dr/(2*np.pi); G=(G+G.T)/2
    u,wq=np.polynomial.legendre.leggauss(200)
    a=lambda g: np.array([np.sum(wq*L*sp.eval_legendre(n,u)*g(L*u))/np.sqrt(2*L/(2*n+1)) for n in range(N)])
    return Q,G,a(lambda x:np.cosh(x/2)),a(lambda x:np.sinh(x/2))
if __name__=="__main__":
 for th in [0.0,0.1]:
   for L in [0.8,1.5,2.5]:
     Q,G,ce,so=mats(L,th)
     for name,par,phi in [("even",0,ce),("odd",1,so)]:
         idx=[n for n in range(Q.shape[0]) if n%2==par]
         Qp,Gp,ph=Q[np.ix_(idx,idx)],G[np.ix_(idx,idx)],phi[idx]
         ev,V=eigh(Qp,Gp); v0=V[:,0]
         ov=abs(v0@Gp@np.linalg.solve(Gp,ph))/np.sqrt(v0@Gp@v0)/np.sqrt(ph@np.linalg.solve(Gp,ph))
         # Finsler test: <phi, Q^{-1} phi> (phi as functional)
         qi=ph@np.linalg.solve(Qp,ph)
         x=np.linalg.solve(Gp,ph); ray=(x@Qp@x)/(x@Gp@x)
         print(f"th={th} L={L} {name}: neg_eigs={int((ev<0).sum())} lam0={ev[0]:+.4e} lam1={ev[1]:+.4e} overlap(Perron,pole)={ov:.6f} Rayleigh(pole)={ray:+.4e} <pole,Q^-1 pole>={qi:+.4e}",flush=True)
