# Step checks for 2026-12-10_integers_cut_only_massless_holes.md (no zeros used anywhere)
import mpmath as mp, numpy as np, sympy as sp
mp.mp.dps=30
# (1) Twin lemma: Hermitian B, B-symmetric D with a nonreal eigenvalue -> eigenvector is B-neutral
J=np.diag([1,-1]); D=np.array([[0,1],[-1,0]],dtype=complex)  # J D symmetric? check J@D hermitian
print("JD hermitian:",np.allclose(J@D,(J@D).conj().T))
w,v=np.linalg.eig(D); print("eigs",w,"[v,v]_J",[complex(v[:,i].conj()@J@v[:,i]) for i in range(2)])
# (2) Jordan lemma: real eigenvalue with Jordan chain -> neutral eigenvector
D2=np.array([[0,1],[0,0]],dtype=complex); B2=np.array([[0,1],[1,0]],dtype=complex)
print("B2 D2 hermitian:",np.allclose(B2@D2,(B2@D2).conj().T),"[e1,e1]=",B2[0,0])
# (3) zeta(x)<0 on (0,1) (ghost norm of coherent states beyond the boundary)
print("zeta(2sigma), sigma=.1..,.45:",[float(mp.zeta(2*s)) for s in (0.1,0.25,0.4,0.45)])
# (4) local gamma factor unimodular on the line
for p in (2,3,5):
  for t in (0.7,3.1):
    s=mp.mpc(0.5,t); g=(1-p**(-s))/(1-p**(s-1)); print("p",p,"t",t,"|gamma_p|",mp.nstr(abs(g),12))
# (5) Selberg variance step: mean_t (sum_{p<=X} p^-1/2 cos(t log p))^2 vs 1/2 sum 1/p
ps=list(sp.primerange(2,200)); T=np.linspace(1e4,1e4+2e5,400001)
S=sum(p**-0.5*np.cos(T*np.log(p)) for p in ps)
print("mean square",S.var()+S.mean()**2,"half sum 1/p",0.5*sum(1/p for p in ps))
# (6) nonneg trig polynomial: |b_k|<=b_0  (example 3+4cos+cos2 = 2(1+cos)^2)
th=np.linspace(0,2*np.pi,10001); T3=3+4*np.cos(th)+np.cos(2*th); print("min 3+4cos+cos2",T3.min())
# (7) twin lift z^{rho-1} zbar^{-conj rho}: radial exponent and spin (symbolic rho)
b,g,r,t=sp.symbols('beta gamma r theta',real=True,positive=True)
rho=b+sp.I*g; z=r*sp.exp(sp.I*t); zb=r*sp.exp(-sp.I*t)
h,hb=rho,1-sp.conjugate(rho)
print("Delta2=h+hb:",sp.simplify(h+hb),"  J=h-hb:",sp.simplify(h-hb))
