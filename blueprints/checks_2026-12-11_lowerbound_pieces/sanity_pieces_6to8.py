
import numpy as np, math
from sympy import primerange, factorint
def vonM(n):
    f=factorint(n)
    return math.log(list(f)[0]) if len(f)==1 else 0.0
rng=np.random.default_rng(3)
# Piece 6: collision identity on a cyclic grid (translation = unitary)
N=256; bad=0
for y in [3,5,50,300]:
    cs={n:vonM(n)/math.sqrt(n) for n in range(1,y+1)}
    Psi=sum(cs.values())
    for _ in range(50):
        f=rng.normal(size=N)
        lhs=0;C=0
        for n,c in cs.items():
            s=int(round(math.log(n)*N/20)) # shift by rounded log n steps
            tf=np.roll(f,s)
            lhs+=-c*2*np.dot(f,tf)
            C+=c*np.sum((f-tf)**2)
        rhs=C-2*Psi*np.dot(f,f)
        if abs(lhs-rhs)>1e-7*(1+abs(lhs)): bad+=1
        if C<-1e-12: bad+=1
print("p6 bad",bad,"2Psi(3)=",2*sum(vonM(n)/math.sqrt(n) for n in range(1,4)),"2Psi(5)=",2*sum(vonM(n)/math.sqrt(n) for n in range(1,6)))
# Piece 7: Lemma D1 explicit form
C0=2.0
for y in [3,10,100,1000,10000]:
    ps=list(primerange(2,y+1)); R=sum(1/p for p in ps)
    ts=np.concatenate([np.linspace(-2*np.pi*y,2*np.pi*y,4001), rng.normal(size=200)*5])
    lp=np.log(np.array(ps,float))
    worst=0; 
    for t in ts:
        z=np.exp(-(0.5+1j*t)*lp)
        X=z.real.sum(); lh=np.log(np.abs(1-z)).sum()
        worst=max(worst,abs(lh+X))
    print("y",y,"max|log|h|+X|",round(worst,4),"bound 0.5R+2 =",round(0.5*R+C0,4),"0.5 loglog y=",round(0.5*math.log(math.log(y)),4))
# explicit remainder constant
r=np.array([p**-0.5 for p in primerange(2,10**6)])
print("sum_p r^3/(3(1-r))",(r**3/(3*(1-r))).sum())
# Piece 8: Chebyshev
for y in [10,100,1000]:
    ps=np.array(list(primerange(2,y+1)),float); lp=np.log(ps); T=2*np.pi*y
    ts=np.linspace(-T,T,200001); X=np.zeros_like(ts)
    for p,l in zip(ps,lp): X+=p**-0.5*np.cos(ts*l)
    V=np.mean(X**2)
    for A in [1,2,3]:
        meas=np.mean(np.abs(X)>A*math.sqrt(V))*2*T
        assert meas<=2*T/A**2+1e-9
    print("y",y,"V",round(V,4),"0.5*sum1/p",round(0.5*sum(1/ps),4))
print("p8 ok")

