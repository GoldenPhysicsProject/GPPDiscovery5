import mpmath as mp, numpy as np
mp.mp.dps=15
g=np.load("z.npy") if __import__("os").path.exists("z.npy") else np.array([float(mp.zetazero(k).imag) for k in range(1,320)]); np.save("z.npy",g)
g=np.array(g); print("max gamma",g[-1])
fh=lambda w,l: np.sqrt(np.pi)/2*(np.exp(-(w-l)**2/4)+np.exp(-(w+l)**2/4))
w=np.linspace(0,800,400001)
for l in [0,20,50,100,200,400]:
    lhs=2*np.sum(fh(g,l)**2)
    rhs=(2*np.pi)**2*np.trapezoid(fh(w,l)**2,w)
    print(f"lambda={l:4d}  zero-sum={lhs:8.4f}  flat KG norm={rhs:8.4f}  ratio={lhs/rhs:.4f}  log(l/2pi)/(2pi)/(2pi)^2*... ")
