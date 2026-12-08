import numpy as np
from scipy.special import digamma
from scipy.linalg import eigh
Cinf=digamma(0.25)-np.log(np.pi)
J=400000; c=2*np.arange(J)+0.5; tailc=1/(4*J)  # sum_{j>=J} 1/c^2 ~ 1/(4J)
def lam(n):
    # von Mangoldt
    for p in range(2,n+1):
        if n%p==0:
            m=n
            while m%p==0: m//=p
            return np.log(p) if m==1 else 0.0
    return 0.0
L=[(np.log(n),lam(n)/np.sqrt(n)) for n in range(2,200) if lam(n)>0]
def Psi(t, primes=True):
    t=np.abs(np.asarray(t,float)); out=np.empty_like(t)
    for i,x in np.ndenumerate(t):
        s=4*(np.exp(x/2)+np.exp(-x/2)-2)+Cinf/2*x+np.sum((1-np.exp(-c*x))/c**2)+(tailc if x>0 else 0)
        if primes: s-=sum(w*(x-l) for l,w in L if l<x)
        out[i]=s
    return out
print('Psi check', Psi([0.05,0.2,0.4,np.log(2)]))
import sys
for a in [0.05,0.1,0.2,0.3,np.log(2)/2,0.4,0.5,0.6,0.8,1.0,1.2]:
    N=120; t=(np.arange(N)+0.5)/N*2*a-a
    D=np.abs(t[:,None]-t[None,:])
    vals={}
    grid=np.unique(np.round(np.concatenate([np.abs(t),D.ravel()]),12))
    P=dict(zip(grid,Psi(grid)))
    f=np.vectorize(lambda x:P[np.round(x,12)])
    G=f(np.abs(t))[:,None]+f(np.abs(t))[None,:]-f(D)
    K=np.abs(t)[:,None]+np.abs(t)[None,:]-D
    w=eigh(G,K,eigvals_only=True)
    print(f"a={a:.4f} 2a={2*a:.4f} min eig G={np.linalg.eigvalsh(G)[0]:.2e}  lambda_min(G vs Brownian K)={w[0]:.4f}",flush=True)
