"""NUMERICAL check of the CITED Slepian/Fuchs plunge asymptotics for the S={inf} pair (classical prolate / sinc kernel).
Kernel K_c(x,y)=sin(c(x-y))/(pi(x-y)) on [-1,1]; eigenvalues mu_n(c) (n=0,1,..) ; prolate parameter c = 2*pi*lam^2 (ACL gamma).
Slepian 1965 (Bell Syst Tech J 43, eq. on c->inf, fixed n):  1-mu_n ~ sqrt(pi) 2^(3n+2) c^(n+1/2) e^(-2c) / n!   (also Fuchs 1964)."""
import numpy as np, math
from numpy.polynomial.legendre import leggauss
def mus(c,N=90):
    x,w=leggauss(N); X=x[:,None]-x[None,:]
    with np.errstate(all='ignore'):
        K=np.where(np.abs(X)<1e-14, c/np.pi, np.sin(c*X)/(np.pi*X))
    sw=np.sqrt(w); A=sw[:,None]*K*sw[None,:]
    return np.sort(np.linalg.eigvalsh(A))[::-1]
print(" c     n   1-mu_n(num)    Slepian asympt   ratio     delta_{n+1}/delta_n  (8c/(n+1) predicted)")
for c in [4,6,8,10]:
    m=mus(c)
    for n in range(4):
        d=1-m[n]; a=math.sqrt(math.pi)*2**(3*n+2)*c**(n+0.5)*math.exp(-2*c)/math.factorial(n)
        r=(1-m[n+1])/(1-m[n])
        print(f"{c:4.0f} {n:3d}  {d:12.4e}  {a:12.4e}  {d/a:8.4f}   {r:10.3f}   {8*c/(n+1):8.2f}")
# count of eigenvalues above 1/2 vs 2c/pi
print("N(1/2) vs 2c/pi:",[(c,int((mus(c)>0.5).sum()),round(2*c/math.pi,2)) for c in [4,6,8,10]])
