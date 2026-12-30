# Window minimizer anatomy: Q(f)=(1/2pi) int tau(r)|fhat(r)|^2 dr on L^2[-L,L], pole-neutral (int f e^{+-t/2}=0).
# Legendre Galerkin, fhat via spherical Bessel. Floating point (NUMERICAL). No zeta zeros used.
import numpy as np, scipy.special as sp, sys
from scipy.linalg import eigh, null_space
def primes(n): return [p for p in range(2,n+1) if all(p%q for q in range(2,int(p**.5)+1))]
def tau(r,L,th=0.0):
    P=primes(int(np.exp(2*L))+1); out=np.zeros_like(r)
    shifts=[0.0] if th==0 else [th,-th]
    for s in shifts:
        out+=np.real(sp.digamma(0.25+s/2+0.5j*r))-np.log(np.pi)
        for p in P:
            k=1
            while k*np.log(p)<2*L:
                out-=2*np.log(p)*p**(-k/2+k*s)*np.cos(r*k*np.log(p)); k+=1
    return out
def run(L,th=0.0,N=28,R=3000.0,nr=400001):
    r=np.linspace(-R,R,nr); dr=r[1]-r[0]; w=L*r
    F=np.array([2*L*(-1j)**n*sp.spherical_jn(n,w)/np.sqrt(2*L/(2*n+1)) for n in range(N)])  # orthonormal basis fhat
    t=tau(r,L,th)
    Q=(F*t)@F.conj().T*dr/(2*np.pi); Q=np.real(Q+Q.conj().T)/2
    G=(F)@F.conj().T*dr/(2*np.pi); G=np.real(G+G.conj().T)/2   # Gram check (should be ~I minus tail)
    # pole-neutral constraints: int P_n(u/L) e^{+-u/2} du, normalized
    u,wq=np.polynomial.legendre.leggauss(200); 
    A=np.array([[np.sum(wq*L*sp.eval_legendre(n,u)*np.exp(sgn*L*u/2))/np.sqrt(2*L/(2*n+1)) for n in range(N)] for sgn in (1,-1)])
    Z=null_space(A); ev,V=eigh(Z.T@Q@Z, Z.T@G@Z)
    c=Z@V[:,0]; fh=c@F; dens=np.abs(fh)**2; dens/=dens.sum()
    return ev[0], r, dens, np.linalg.norm(G-np.eye(N),2)
if __name__=="__main__":
    for th in [0.0,0.1,0.2]:
        for L in [0.3,0.55,0.8,1.1,1.5]:
            lam,r,d,gerr=run(L,th)
            a=np.abs(r); m1=d[a<2].sum(); m2=d[(a>=2)&(a<10)].sum(); m3=d[a>=10].sum()
            pk=a[np.argmax(d*(r>0))]
            print(f"th={th} L={L} lam_min={lam:+.5f} gram_err={gerr:.1e} mass|r|<2={m1:.3f} 2-10={m2:.3f} >10={m3:.3f} peak_r={pk:.3f}",flush=True)
