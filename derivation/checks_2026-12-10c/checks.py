# Step checks for 2026-12-10_unit_circle_heegner_door.md. No zeta zeros are used.
import numpy as np, mpmath as mp, sympy
mp.mp.dps=20
# (1) w=s/(1-s) and v=1/(s-1/2)
for t in (0.3,5.0):
    s=mp.mpc(0.5,t); w=s/(1-s); v=1/(s-0.5)
    print("t",t,"|w|",mp.nstr(abs(w),12),"|1/w-conj w|",mp.nstr(abs(1/w-mp.conj(w)),3),"Cayley err",mp.nstr(abs((1+2j*t)/(1-2j*t)-w),3),"| v",mp.nstr(v,6),"Re v",mp.nstr(mp.re(v),3))
for t in (0.0,0.7,4.0):
    v1=1/(mp.mpc(1,t)-0.5); v0=1/(mp.mpc(0,t)-0.5); print("Re s=1 -> |v-1|",mp.nstr(abs(v1-1),12),"  Re s=0 -> |v+1|",mp.nstr(abs(v0+1),12))
print("s=0,1 -> v=",1/(0-0.5),1/(1-0.5),"; s=2 -> |v-1|=",abs(1/(2-0.5)-1))
# second-order offset: point s=1/2+delta+i*gamma has Re v/(Im v)^2 -> delta exactly
for d,g in ((0.1,50.0),(0.3,1000.0)):
    v=1/(d+1j*g); print("delta",d,"gamma",g," Re v/(Im v)^2 =",v.real/v.imag**2)
# (2) D=23 (h=3): sum of Epstein zetas over classes = (w_K/2) zeta(s) L(s,chi_-23) with w_K=2 [CITED]
forms=[(1,1,6),(2,1,3),(2,-1,3)]
R=500; m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1)); mask=(m!=0)|(n!=0)
def eps(Q,s): a,b,c=Q; v=(a*m*m+b*m*n+c*n*n)[mask].astype(float); return 0.5*np.sum(v**(-s))
lhs=sum(eps(Q,2.0) for Q in forms)
L=sum(sympy.jacobi_symbol(k,23)*k**-2.0 for k in range(1,100000) if k%23)
print("sum_Q eps_Q(2) =",lhs,"  zeta(2)L(2,chi) =",float(mp.zeta(2))*L)
# (3) one CM defect alone: coefficients not multiplicative
def r(Q,N): a,b,c=Q; return int(np.sum((a*m*m+b*m*n+c*n*n)==N))
Q=(2,1,3); print("form 2x^2+xy+3y^2: r(2),r(3),r(6) =",r(Q,2),r(Q,3),r(Q,6))
Q=(1,1,6); print("form x^2+xy+6y^2: r(2),r(3),r(6) =",r(Q,2),r(Q,3),r(Q,6))
