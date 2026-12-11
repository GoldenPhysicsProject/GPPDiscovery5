"""PROVED identity check (numerical sanity): u_S(it) := u_inf * prod_{p in S} u_p equals zeta^{(S)}(1/2+it)/zeta^{(S)}(1/2-it),
zeta^{(S)}(s) = zeta(s) prod_{p in S}(1-p^-s) (Euler factors at S removed); and u_inf = exp(-2 i theta(t)) (Riemann-Siegel angle).
u_inf(it) = Gamma_R(1/2-it)/Gamma_R(1/2+it), Gamma_R(s)=pi^{-s/2}Gamma(s/2); u_p(it) = (1-p^{-1/2-it})/(1-p^{-1/2+it})."""
import mpmath as mp
mp.mp.dps=25
GR=lambda s: mp.pi**(-s/2)*mp.gamma(s/2)
S=[2,3,5,7]
for t in [mp.mpf(1.3), mp.mpf(14.1347), mp.mpf(50.7), mp.mpf(200.3)]:
    s=mp.mpf(1)/2+1j*t; sb=mp.mpf(1)/2-1j*t
    uinf=GR(sb)/GR(s)
    up=mp.mpf(1)
    for p in S: up*= (1-mp.mpf(p)**(-s))/(1-mp.mpf(p)**(-sb))
    uS=uinf*up
    zS=lambda x: mp.zeta(x)*mp.fprod([1-mp.mpf(p)**(-x) for p in S])
    print("t=",mp.nstr(t,6),
          " |u_S|=",mp.nstr(abs(uS),8),
          " u_S - zS(s)/zS(1-s) =",mp.nstr(abs(uS-zS(s)/zS(sb)),3),
          " u_inf - exp(-2i theta) =",mp.nstr(abs(uinf-mp.exp(-2j*mp.siegeltheta(t))),3))
