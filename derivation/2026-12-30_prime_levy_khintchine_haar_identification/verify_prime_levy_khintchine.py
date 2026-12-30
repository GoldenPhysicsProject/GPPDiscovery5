# Prime Levy-Khintchine identification: checks (floating point, mpmath 30 digits). No zeta zeros used.
import mpmath as mp
mp.mp.dps=30
def primes(n): return [p for p in range(2,n+1) if all(p%q for q in range(2,int(p**.5)+1))]
def tau(r,P,th=0):
    # th=0: zeta_M; th>0: F_theta local factors (shifted Gamma, atoms n^{-1/2}(n^th+n^-th))
    a=sum(mp.re(mp.digamma(mp.mpf(1)/4+s/2+1j*r/2)) for s in ([0] if th==0 else [th,-th]))
    a-= (1 if th==0 else 2)*mp.log(mp.pi)
    for p in P:
        for s in ([0] if th==0 else [th,-th]):
            z=p**(-mp.mpf(1)/2+s-1j*r); a-=2*mp.re(z*mp.log(p)/(1-z))
    return a
def lk(r,P,th=0):
    arch=sum(mp.quad(lambda x: mp.exp((mp.mpf(1)/2-s)*x)/mp.sinh(x)*(1-mp.cos(r*x)),mp.linspace(0,60,int(60*abs(r)/mp.pi)+40)+[mp.inf]) for s in ([0] if th==0 else [th,-th]))
    pr=sum(2*mp.log(p)*mp.nsum(lambda k: p**(-k/2)*(p**(k*th)+(p**(-k*th) if th else 0))*(1-mp.cos(r*k*mp.log(p))),[1,mp.inf]) for p in P)
    return tau(0,P,th)+arch+pr
worst=0
for th in [0,mp.mpf('0.1')]:
  for P in [[],[2],[2,3],[2,3,5,7]]:
    for r in [0.3,1.7,5.0,14.1]:
        e=abs(tau(r,P,th)-lk(r,P,th)); worst=max(worst,e)
        print(f"th={float(th)} P={P} r={r} tau={mp.nstr(tau(r,P,th),12)} LK-resid={mp.nstr(e,3)}")
assert worst<1e-11, worst  # quadrature of the oscillatory arch integral at r=14.1 limits this; identity is analytic
print("LK identity max resid",mp.nstr(worst,3))
# deficit C(L): primes p^k<e^{2L}; required Poincare gap is -C(L)
def C(L,th=0):
    X=mp.e**(2*L); P=primes(int(X)+1)
    s=0
    for p in P:
        k=1
        while k*mp.log(p)<2*L:
            s+=2*mp.log(p)*p**(-mp.mpf(k)/2)*((p**(k*th)+p**(-k*th)) if th else 1); k+=1
    arch=sum(mp.re(mp.digamma(mp.mpf(1)/4+sh/2)) for sh in ([0] if th==0 else [th,-th]))-(1 if th==0 else 2)*mp.log(mp.pi)
    tail=sum(mp.quad(lambda x: mp.exp((mp.mpf(1)/2-sh)*x)/mp.sinh(x),[2*L,mp.inf]) for sh in ([0] if th==0 else [th,-th]))
    return arch+tail-s
for L in [0.3,0.55,0.8,1.5,2.5,3.5]:
    print(f"L={L}  C(L)={mp.nstr(C(L),10)}  C_theta0.1(L)={mp.nstr(C(L,mp.mpf('0.1')),10)}")
# consistency with banked closed form at M=0: psi(1/4)-log pi+2artanh(e^-L)+2arctan(e^-L)
L=mp.mpf('0.3'); cf=mp.digamma(0.25)-mp.log(mp.pi)+2*mp.atanh(mp.e**-L)+2*mp.atan(mp.e**-L)
print("C(0.3) vs banked closed form resid",mp.nstr(abs(C(L)-cf),3)); assert abs(C(L)-cf)<1e-20
print("ALL CHECKS PASSED")
