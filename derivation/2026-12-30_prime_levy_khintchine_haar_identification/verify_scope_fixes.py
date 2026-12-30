# Heart D5 scope fixes to Theorem A / Prop B (Claude D1 check, bridge 4ce26dc). mpmath, no zeros.
import mpmath as mp
mp.mp.dps=40
arch=lambda L: mp.digamma(mp.mpf(1)/4)-mp.log(mp.pi)+2*mp.atanh(mp.e**-L)+2*mp.atan(mp.e**-L)
def lam(n):
    for p in range(2,n+1):
        if n%p==0:
            m=n
            while m%p==0: m//=p
            return mp.log(p) if m==1 else mp.mpf(0)
def C(L):
    s=mp.mpf(0); n=2
    while mp.log(n)<2*L:
        s+=2*lam(n)/mp.sqrt(n); n+=1
    return arch(L)-s
L0=mp.findroot(arch,mp.mpf('0.043'))
print("L0 =",mp.nstr(L0,30)," < log2/2 =",mp.nstr(mp.log(2)/2,10)," (no prime atom below 2L0)")
print("C(0.02) =",mp.nstr(C(mp.mpf('0.02')),12))
# derivative of arch part, analytic: -2e^{-L}/(1-e^{-2L}) - 2e^{-L}/(1+e^{-2L}) = -2/sinh(L)... check
for L in ['0.01','0.0428','0.3','1.5','3.5']:
    L=mp.mpf(L); d=mp.diff(arch,L); a=-1/mp.sinh(L)-1/mp.cosh(L)
    print("L=",mp.nstr(L,4)," arch'=",mp.nstr(d,15)," closed -1/sinh-1/cosh=",mp.nstr(a,15)," C=",mp.nstr(C(L),10))
