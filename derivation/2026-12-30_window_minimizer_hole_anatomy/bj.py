# B = A^T Q^{-1} A at the pole characters a_pm = e^{pm t/2}; test B = -J (eta=1+B+-=0, B++=B--=0). NUMERICAL.
import numpy as np, scipy.special as sp
from perron_pole import mats
for th in [0.0,0.1]:
  for L in [0.8,1.5,2.5]:
    Q,G,ce,so=mats(L,th)
    ap,am=ce+so,ce-so
    A=np.stack([ap,am],1); B=A.T@np.linalg.solve(Q,A)
    print(f"th={th} L={L}: B++={B[0,0]:+.3e} B--={B[1,1]:+.3e} eta=1+B+-={1+B[0,1]:+.3e} cond(Q)={np.linalg.cond(Q):.1e}",flush=True)
