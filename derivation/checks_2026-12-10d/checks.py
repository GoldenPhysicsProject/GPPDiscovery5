# Step checks for 2026-12-10_casimir_hilbert_class_field_door.md. No zeta zeros are used.
import numpy as np, mpmath as mp
mp.mp.dps=25
# (1) Casimir dictionary c = s(1-s)
for (sg,t) in ((0.3,2.0),(0.8,-1.5),(0.5,7.0)):
    s=mp.mpc(sg,t); c=s*(1-s); w=s/(1-s); v=1/(s-0.5)
    print("s",s," Im c - t(1-2sig):",mp.nstr(mp.im(c)-t*(1-2*sg),3)," c - w/(1+w)^2:",mp.nstr(abs(c-w/(1+w)**2),3)," c-(1/4-v^-2):",mp.nstr(abs(c-(0.25-v**-2)),3))
for th in (0.4,2.0,3.0):
    w=mp.expj(th); print("|w|=1 theta",th," c =",mp.nstr(w/(1+w)**2,12)," 1/(4cos^2(th/2)) =",mp.nstr(1/(4*mp.cos(th/2)**2),12))
# black pole in c: Lambda(s)=pi^{-s/2}Gamma(s/2)zeta(s) = -2 xi(s)/c  (xi = s(s-1)Lambda/2); residue in c at c=0 is -2 xi(0) = -1
for s in (mp.mpf('1e-6'), 1-mp.mpf('1e-6')):
    L=mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s); c=s*(1-s); print("c*Lambda at c->0:",mp.nstr(c*L,8))
print("zeta(sigma)<0 on (0,1):",[mp.nstr(mp.zeta(x),5) for x in (0.1,0.5,0.9)])
# (2) D=23, h=3. Forms Q0=(1,1,6), Q1=(2,1,3) (Q2=(2,-1,3) has the same values). 
N=400
def reps(a,b,c):
    r=np.zeros(N+1,int); R=int(np.sqrt(4*N))+3
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            v=a*x*x+b*x*y+c*y*y
            if 0<v<=N: r[v]+=1
    return r
r0=reps(1,1,6); r1=reps(2,1,3)
a=(r0-r1)//2   # cubic-character channel psi=omega (L_K(s,psi)=L_K(s,psibar), real coefficients)
# eta(z)eta(23z) q-expansion
P=np.zeros(N+1,dtype=object); P[0]=1
def mulprod(P,step):
    for n in range(1,N//step+1):
        Q=P.copy(); 
        for k in range(n*step,N+1): Q[k]-=P[k-n*step]
        P=Q
    return P
P=mulprod(P,1); P=mulprod(P,23)
eta=np.zeros(N+1,dtype=object); eta[1:]=P[:N]   # times q
print("eta(z)eta(23z) = (theta_Q0 - theta_Q1)/2 up to q^%d:"%N, all(int(eta[n])==a[n] for n in range(1,N+1)))
print("first coeffs a(1..30):",list(a[1:31]))
ok=all(a[m*n]==a[m]*a[n] for m in range(1,21) for n in range(1,21) if m*n<=N and np.gcd(m,n)==1)
print("multiplicative (coprime m,n<=20):",ok, "  signs present:",min(a[1:]),max(a[1:]))
# positivity of the channel theta on the imaginary axis (eta product is positive)
def f(y):
    q=mp.e**(-2*mp.pi*y); return sum(int(a[n])*q**n for n in range(1,N+1))
for y in (0.05,0.2,1.0):
    yy=mp.mpf(y); val=f(yy) if y>=0.2 else f(1/(23*yy))/(mp.sqrt(23)*yy)
    print("f(iy) at y=",y,":",mp.nstr(val,6))
# completed Lambda*(s)=23^{s/2}(2pi)^{-s}Gamma(s)L(s,f): real on the line (FE), via split integral at y0=1/sqrt(23)
y0=1/mp.sqrt(23)
def Lam(s):
    I1=mp.quad(lambda y: f(y)*y**(s-1),[y0,1,mp.inf]); I2=mp.quad(lambda y: f(y)*y**(-s),[y0,1,mp.inf])
    return 23**(s/2)*(I1+ I2*23**(mp.mpf(0.5)-s))
for t in (0.0,3.0,8.0):
    z=Lam(mp.mpc(0.5,t)); print("Lambda*_psi(1/2+i%s) ="%t, mp.nstr(z,8))
# (3) group determinant: G_{Q,Q'} = zeta_{Q Q'^{-1}}(sigma) circulant on Cl = Z/3; eigenvalues = (w/2)L_K(s,psi), det ~ zeta_H
sig=2.0; n=np.arange(1,N+1)
z0=np.sum(r0[1:]/2*n**-sig); z1=np.sum(r1[1:]/2*n**-sig)   # truncated Epstein (half reps)
G=np.array([[z0,z1,z1],[z1,z0,z1],[z1,z1,z0]])
ev=np.linalg.eigvalsh(G)
LK1=np.sum((r0[1:]+2*r1[1:])/2*n**-sig); Lpsi=np.sum(a[1:]*n**-sig)
print("eig G(2):",ev,"  zeta_K-part z0+2z1:",z0+2*z1,"  psi-part z0-z1:",z0-z1," = sum a_n n^-2:",Lpsi)
print("det G = (z0+2z1)(z0-z1)^2 :",np.linalg.det(G),(z0+2*z1)*(z0-z1)**2,"  positive definite:",ev.min()>0)
