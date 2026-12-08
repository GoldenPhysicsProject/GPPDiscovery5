exec(open('gk.py').read().split("import sys")[0])
for a in [0.2,np.log(2)/2,0.5]:
  for N in [60,120,240]:
    t=(np.arange(N)+0.5)/N*2*a-a; D=np.abs(t[:,None]-t[None,:])
    grid=np.unique(np.round(np.concatenate([np.abs(t),D.ravel()]),12)); P=dict(zip(grid,Psi(grid))); f=np.vectorize(lambda x:P[np.round(x,12)])
    G=f(np.abs(t))[:,None]+f(np.abs(t))[None,:]-f(D); K=np.abs(t)[:,None]+np.abs(t)[None,:]-D
    w,v=eigh(G,K); x=v[:,0]
    print(f"a={a:.4f} N={N} lam={w[0]:.5f} sign changes of minimizer={np.sum(np.diff(np.sign(x))!=0)}",flush=True)
