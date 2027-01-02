import numpy as np
L=1.3; N=3200; t=np.linspace(-L,L,N+1); h=t[1]-t[0]; wq=np.full(N+1,h); wq[0]=wq[-1]=h/2
a=0.7 # an atom lag (like log p): form term <f(.-a),f>+<f(.+a),f>
def T_of(K):
    ks=np.arange(-K,K+1); d=np.pi*ks/L
    E=np.exp(1j*np.outer(d,t))
    W=np.exp(-(t[:,None]-t[None,:])**2)+0.3/(1+(t[:,None]-t[None,:])**2)
    T=(E*wq)@W@(E.conj()*wq).T
    # atom: int f(s)conj f(s-a) over window with both in window, + reverse
    for sgn in (1,-1):
        m=(t-sgn*a>=-L)&(t-sgn*a<=L)
        Es=np.exp(1j*np.outer(d,t-sgn*a))
        T+= (E*wq*m)@(Es.conj()*m).T*1.0
    return d,T
d,T=T_of(6)
i0=len(d)//2
beta=d*T[:,i0]
D=d[:,None]-d[None,:]
lhs=D*T; rhs=beta[:,None]-beta[None,:]
print("max |lhs|",abs(lhs).max()," max|lhs-rhs|",abs(lhs-rhs).max())
print("Hermitian?",abs(T-T.conj().T).max())
S=np.diag((-1.0)**np.arange(len(d)))
Ts=S@T@S
lhs=D*Ts
print("sv of D*T :",np.round(np.linalg.svd(D*T,compute_uv=False)[:5],4))
# fit lhs_jk = u_k - v_j
u=lhs[i0,:]+0; v=-lhs[:,i0]+u[i0]
res=lhs-(u[None,:]-v[:,None])
print("fit u_k - v_j resid",abs(res).max(), " u vs v:",abs(u-v).max(), " u vs -conj v", abs(u+np.conj(v)).max())
