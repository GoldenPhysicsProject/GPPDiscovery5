
import numpy as np
rng=np.random.default_rng(1)
def rc(n,m): return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
bad=0
# piece 1 & 3
for _ in range(2000):
    n=6; r=rng.integers(1,n)
    A=rc(n,r); T=A@A.conj().T; Tp=np.linalg.pinv(T,hermitian=True)
    w=T@rc(n,1); x=rc(n,1)
    lhs=abs((w.conj().T@x)[0,0])**2
    rhs=((x.conj().T@T@x)[0,0]).real*((w.conj().T@Tp@w)[0,0]).real
    if lhs>rhs*(1+1e-9)+1e-9: bad+=1
    # any u with Tu=w: <u,Tu> = <w,T+ w>
    u=Tp@w + (np.eye(n)-Tp@T)@rc(n,1)
    if abs(((u.conj().T@T@u)[0,0]).real-((w.conj().T@Tp@w)[0,0]).real)>1e-7*(1+abs(rhs)): bad+=1
print("p1 bad",bad)
# piece 3: E = span of eigenvectors subset, positive def on E
bad=0
for _ in range(500):
    n=7; Q,_=np.linalg.qr(rc(n,n)); ev=np.array([0,0,0.3,1,2,5,7.]); T=Q@np.diag(ev)@Q.conj().T
    idx=[1,3,4]; E=Q[:,[2,3,4,5]][:, :3] # eigvals .3,1,2
    Tp=np.linalg.pinv(T,hermitian=True)
    best=0
    for _ in range(50):
        c=rc(3,1); w=E@c; w/=np.linalg.norm(w); best=max(best,((w.conj().T@Tp@w)[0,0]).real)
    if best>1/0.3+1e-9: bad+=1
    w=Q[:,[2]]; 
    if abs(((w.conj().T@Tp@w)[0,0]).real-1/0.3)>1e-9: bad+=1
print("p3 bad",bad)
# piece 2
bad=0
for _ in range(200):
    n=8; k=3; B=rc(n,k); Qp,_=np.linalg.qr(B); P=Qp@Qp.conj().T
    U,_=np.linalg.qr(rc(n,n)); I=np.eye(n); Ph=U.conj().T@(I-P)@U
    H=(I-P)@U@P; T=P@U@P
    for a,b in [(P@Ph@P,H.conj().T@H),(P@(I-Ph)@P,T.conj().T@T),(T.conj().T@T+H.conj().T@H,P),(I-P-Ph,U.conj().T@P@U-P)]:
        if np.abs(a-b).max()>1e-10: bad+=1
print("p2 bad",bad)
# piece 4
for a in [0.3,0.7+0.2j,-1.5j]:
    ph=np.linspace(0,2*np.pi,20001)[:-1]
    print(a, np.mean(abs(1-a*np.exp(1j*ph))**2), 1+abs(a)**2)
# piece 5: sorted eigenvalues of P_K P_Lperp P_K on K
def proj(B): Q,_=np.linalg.qr(B); return Q@Q.conj().T
bad=0; worst=0
for _ in range(500):
    n=8; k=4; l=3
    BK=rc(n,k); PK=proj(BK); PL=proj(rc(n,l))
    # invertible M with MK=K : M = block in basis adapted to K
    Qk,_=np.linalg.qr(BK,mode='complete')   # first k cols span K
    G=rc(n,n)+3*np.eye(n)*0; G[k:,:k]=0     # block upper triangular => preserves K
    M=Qk@G@Qk.conj().T
    kap=np.linalg.norm(M,2)*np.linalg.norm(np.linalg.inv(M),2)
    PL2=proj(M@rc(n,0+1)) if False else None
    # L' = M L: basis M*BL
    BL=rc(n,l); PL=proj(BL); PL2=proj(M@BL)
    def mus(PL):
        Qm=PK@(np.eye(n)-PL)@PK
        W=Qk[:,:k]; Mk=W.conj().T@Qm@W
        return np.sort(np.linalg.eigvalsh(Mk))
    m1=mus(PL); m2=mus(PL2)
    for a,b in zip(m1,m2):
        if b>kap**2*a*(1+1e-8)+1e-12 or b<a/kap**2*(1-1e-8)-1e-12: bad+=1
        if a>1e-8: worst=max(worst,max(b/a,a/b)/kap**2)
print("p5 bad",bad,"max ratio/kappa^2",worst)

