"""(1) Table: crude quasi-isometry constant kappa_S^2 = prod_{p<=y}((1+p^-1/2)/(1-p^-1/2))^2 (Theorem A) versus the Fuchs/Slepian rung ratio 8c/(n+1), c = 2*pi*lam^2, S={p<=lam^2}.
   (2) Mellin check for the E(g) normalization discussed in the Venice review: with g=e^{-x}, int_0^inf (1/(e^x-1) - 1/x) x^{s-1} dx = Gamma(s) zeta(s) for 0<Re s<1."""
import mpmath as mp, math
from sympy import primerange
print("lam^2   #S  log kappa_S^2   kappa_S^2      c=2pi lam^2   rung ratio 8c/(n+1) at n=0, n=c/4   index slack n_s = log(k^2)/log(8c/n) at n=1,10")
for y in [2,3,5,10,30,100,1000,10**4]:
    ps=list(primerange(2,y+1)); lk=sum(2*math.log((1+p**-.5)/(1-p**-.5)) for p in ps); c=2*math.pi*y
    rr0=8*c; rr1=8*c/(c/4+1); s1=lk/math.log(8*c/2); s10=lk/math.log(8*c/11)
    print(f"{y:6d} {len(ps):4d}  {lk:10.3f}  {math.exp(lk):12.4g}  {c:10.2f}   {rr0:9.1f} {rr1:6.1f}   {s1:7.2f} {s10:7.2f}")
mp.mp.dps=40
def mell(s):
    # u = log x ; integrand (1/(e^x-1)-1/x) x^s dx/x -> (1/(e^x-1)-1/x) x^s du
    f=lambda u: (mp.mpf(1)/mp.expm1(mp.e**u)-mp.e**(-u))*mp.e**(s*u)
    return mp.quad(f,mp.linspace(-60,-5,12)+mp.linspace(-5,6,23)+[10,20,40,80,160])
for s in [mp.mpf('0.5')+3j, mp.mpf('0.3')+10j, mp.mpf('0.8')+1j]:
    print("s=",s," Mellin of (F - 1/x):",mp.nstr(mell(s),10)," Gamma(s)zeta(s):",mp.nstr(mp.gamma(s)*mp.zeta(s),10))
