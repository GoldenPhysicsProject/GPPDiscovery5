from minimizer import run
import numpy as np
for th in [0.0,0.1]:
  for L in [0.8,1.1,1.5]:
    for N,R,nr in [(28,3000.,400001),(40,8000.,1200001)]:
        lam,r,d,g=run(L,th,N,R,nr); pk=abs(r)[np.argmax(d*(r>0))]
        print(f"th={th} L={L} N={N} R={R:.0f} lam_min={lam:+.4e} gram_err={g:.1e} peak_r={pk:.3f}",flush=True)
