"""Round-2 checks of Venice's word-by-word claims on Riemann CFT v9 (Heart, 2026-12-11)."""
from mpmath import mp, mpf, mpc, zeta, gamma, quad, nsum, inf, exp, sqrt, pi, zetazero, fsum, jtheta, log, euler
import sympy as sp, itertools, random
mp.dps = 25

print("== A / Thm 2: generators and relations as printed (sympy)")
x,D=sp.symbols('x Delta'); f=sp.Function('f')
Lm1=lambda u: sp.diff(u,x); L0=lambda u: x*sp.diff(u,x)+D*u; L1=lambda u: x**2*sp.diff(u,x)+2*D*x*u
comm=lambda A,B,u: sp.simplify(A(B(u))-B(A(u)))
u=f(x)
print(" [L0,L-1]+L-1 =", sp.simplify(comm(L0,Lm1,u)+Lm1(u)))
print(" [L1,L0]+L1   =", sp.simplify(comm(L1,L0,u)+L1(u)))
print(" [L1,L-1]+2L0 =", sp.simplify(comm(L1,Lm1,u)+2*L0(u)))
# primary x^(Delta-1)
prim=x**(D-1)
print(" L0 x^(D-1) / x^(D-1) =", sp.simplify(L0(prim)/prim), "   (printed: weight Delta)")
print(" L0 on constant 1 =", L0(sp.Integer(1)), " (constant is the weight-Delta lowest-weight vector, L_{-1}1=0)")
print(" L0 on x^(-Delta) =", sp.simplify(L0(x**(-D))/x**(-D)))
a=sp.symbols('a',positive=True)
print(" Thm1 D_a x^(D-1) = a^(D-1/2) x^(D-1);  Thm2 D^D_a x^(D-1) =", sp.simplify(a**D*(a*x)**(D-1)/x**(D-1)))
k=sp.symbols('kappa')
print(" repair: weight kappa, D^kappa_a x^(D-1) ->", sp.simplify(a**k*(a*x)**(D-1)/x**(D-1)), "; kappa=1/2 reproduces Thm 1; L0^(kappa) x^(D-1) =", sp.simplify((x*sp.diff(prim,x)+k*prim)/prim))
print(" Venice fix 1 (L0=x d+1): D_a f=a f(ax) isometric on L2(dx)? int|a f(ax)|^2dx = a int|f|^2 -> only a=1: NOT unitary.")

print("== Thm 2 identities numerically (complex Delta, test f)")
Dl=mpc(0.5,1.3)
F=lambda y: 1/(1+y**2+0.3*y) * exp(-0.1*y**2) if True else 0
Dop=lambda a,g: (lambda y: a**Dl*g(a*y))
T=lambda b,g: (lambda y: g(y+b))
W=lambda g: (lambda y: abs(y)**(-2*Dl)*g(-1/y))
for y in [mpf('0.7'),mpf('-1.9'),mpf('2.3')]:
    a_=mpf('1.7'); b_=mpf('0.6')
    print(" x=",y," |WW f-f|=",abs(W(W(F))(y)-F(y)),
      " |W D_a W f - D_{1/a} f|=",abs(W(Dop(a_,W(F)))(y)-Dop(1/a_,F)(y)),
      " |D_aT_b f - T_{b/a}D_a f|=",abs(Dop(a_,T(b_,F))(y)-T(b_/a_,Dop(a_,F))(y)),
      " |(T_1W)^3 f - f|=",abs(T(1,W(T(1,W(T(1,W(F))))))(y)-F(y)))
y=mpf('0.35'); b_=mpf('0.4')
sc=lambda g: abs(1-b_*y)**(-2*Dl)*g(y/(1-b_*y))
print(" |W T_b W f - special conformal| =", abs(W(T(b_,W(F)))(y)-sc(F)))
print(" unitarity: int|D^D_a f|^2 = a^(2ReD-1) int|f|^2 ; ReD=1/2 -> 1.")

print("== B / C: Thm 7(2)")
print(" B: v9 prints h(log n)+h(-log n) with h=f*f~ in 7(2) (checked by grep: no \\hat h(\\log n) anywhere in v8/v9).")
zs=[zetazero(k).imag for k in range(1,121)]
fh=lambda f_hat_s: f_hat_s
G=lambda z: sqrt(2*pi)*exp(z**2/2)          # int e^{-u^2/2+zu}du
def fhat_c(s):   # f(u)=e^{-u^2/2}(1+i u^2): int u^2 e^{..}=(1+z^2)G
    z=s-mpf(1)/2; return G(z)*(1+1j*(1+z**2))
def fhat_r(s):   # f(u)=e^{-u^2/2}(1+u) real
    z=s-mpf(1)/2; return G(z)*(1+z)
def form(fhat, tilde_conj):
    tot=mpc(0)
    for g in zs:
        for rho in (mpc(0.5,g), mpc(0.5,-g)):
            if tilde_conj:  # \hat{conj f(-.)}(s)=conj(fhat(1-conj(s)))
                tot+= fhat(rho)*(fhat(1-rho.conjugate())).conjugate()
            else:
                tot+= fhat(rho)*fhat(1-rho)
    return tot
print(" complex f, printed f~(x)=f(-x):   sum m f^(rho)f^(1-rho) =", form(fhat_c,False))
print(" complex f, f~(x)=conj f(-x):      sum m |f^(rho)|^2     =", form(fhat_c,True))
print(" real f,    printed f~:            sum                    =", form(fhat_r,False))

print("== D: theta Mellin identity (v9 theta(x)=sum_{n in Z} exp(-pi n^2 x))")
for s in [mpc(2,1), mpc(3,0), mpc(1.5,-2)]:
    th = lambda x: 1+2*nsum(lambda n: exp(-pi*n**2*x**2),[1,inf])
    M = quad(lambda x:(th(x)-1)*x**(s-1),[0,0.3,1,3,12])
    print(" s=",s,"  M(theta(x^2)-1) =",M,"   pi^(-s/2)G(s/2)zeta =",pi**(-s/2)*gamma(s/2)*zeta(s),"   half of it =",pi**(-s/2)*gamma(s/2)*zeta(s)/2)
s=mpc(2,1); print(" M(e^{-pi x^2})(s) =", quad(lambda x:exp(-pi*x**2)*x**(s-1),[0,1,10]), " 1/2 Gamma_R(s) =", pi**(-s/2)*gamma(s/2)/2)

print("== I: Prop 4 clauses, 'four images'")
Dsym=sp.symbols('Delta'); d=sp.symbols('d',real=True)
xr,yr=sp.symbols('xr yr',real=True); De=xr+sp.I*yr
c1=sp.simplify(sp.re(d-De-sp.conjugate(De))); c2=sp.simplify(sp.re(d-sp.conjugate(De)-De))
print(" clause1: d-Delta = conj(Delta)  <=>  Re part:", c1, " Im part:", sp.simplify(sp.im(d-De-sp.conjugate(De))))
print(" clause2: d-conj(Delta) = Delta  <=>  Re part:", c2, " Im part:", sp.simplify(sp.im(d-sp.conjugate(De)-De)), " (identical equations)")
def images(z): 
    s={complex(round(w.real,12),round(w.imag,12)) for w in [z,z.conjugate(),1-z,1-z.conjugate()]}; return len(s)
for z in [0.3+0.7j,0.5+0.7j,0.5+0j,0.3+0j]:
    print(" Delta=",z," number of distinct images of {D, conj D, 1-D, 1-conj D}:",images(z))
print("== I: Jordan block with a positive inner product but non-unitary dilation")
import numpy as np
M=np.array([[1,0.7],[0,1]]); print(" M^*M =\n",M.T@M," unitary?",np.allclose(M.T@M,np.eye(2)),"  diagonalizable?", sp.Matrix([[1,sp.Rational(7,10)],[0,1]]).is_diagonalizable())
