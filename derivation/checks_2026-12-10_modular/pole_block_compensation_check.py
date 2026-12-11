"""HOTC-26 fallback check: the two pole directions of ACL Prop 8.18's block V' = V_tr + C rho_ev + C rho_odd.
rho_ev = u^{1/2}+u^{-1/2}, rho_odd = u^{1/2}-u^{-1/2} on the window [1/lam, lam].
For each we compute, with h = rho * rho^* (h(x) = int rho(u) rho(ux) d*u), the three pieces of
QW_lam(rho,rho) = W02(h) - W_R(h) - sum_p W_p(h)     (ACL eqs (6)-(8))
i.e. the 'diagonal mass' (pole term W02) versus the prime ('off-diagonal') and archimedean terms
(Daniel 9d28: compensate locally, complete the diagonal globally).  Also the 2x2 pole block
[QW(rho_a, rho_b)] and its Rayleigh quotients.  Reproduces ACL's quoted numbers at lam^2 = 50, 250.
No zeta zeros used.  Double precision is enough: these are O(1)-Rayleigh directions, not minuscule.
"""
import numpy as np
from scipy.integrate import quad
from sympy import primerange

EG = 0.5772156649015329

def make(lam, sa, sb):
    L = np.log(lam)
    ra = lambda y: np.exp(y/2) + sa*np.exp(-y/2)
    rb = lambda y: np.exp(y/2) + sb*np.exp(-y/2)
    def H(s):   # h(e^s) = int rho_a(e^y) rho_b(e^{y+s}) dy over |y|<=L, |y+s|<=L ; symmetrised
        def one(f, g, s):
            lo, hi = max(-L, -L-s), min(L, L-s)
            return quad(lambda y: f(y)*g(y+s), lo, hi, limit=200)[0] if hi > lo else 0.0
        return 0.5*(one(ra, rb, s) + one(rb, ra, s))
    return L, H

def QW_pieces(lam, sa, sb):
    L, H = make(lam, sa, sb)
    W02 = quad(lambda s: H(s)*2*np.cosh(s/2), -2*L, 2*L, limit=400, points=[0])[0]
    H0 = H(0.0)
    integrand = lambda x: (H(x)+H(-x)-2*np.exp(-x/2)*H0)*np.exp(x/2)/(np.exp(x)-np.exp(-x)) if x > 1e-9 else 0.0
    WR = (np.log(4*np.pi)+EG)*H0 + quad(integrand, 0, 2*L, limit=400)[0] - H0*(-np.log(np.tanh(L)))
    Wp = 0.0
    for p in primerange(2, int(lam**2)+1):
        m = 1
        while m*np.log(p) <= 2*L + 1e-12:
            Wp += np.log(p)*p**(-m/2)*(H(m*np.log(p)) + H(-m*np.log(p))); m += 1
    return W02, WR, Wp, H0

print("lam^2 | sector | pole W02 | arch W_R | primes sum W_p | QW(rho,rho) | ||rho||^2 | Rayleigh")
for l2 in [2, 3, 5, 50, 250]:
    lam = np.sqrt(l2)
    for name, s in [("even", 1), ("odd", -1)]:
        W02, WR, Wp, H0 = QW_pieces(lam, s, s)
        Q = W02 - WR - Wp
        print(f"{l2:5d} | {name:4s} | {W02:9.3f} | {WR:8.3f} | {Wp:9.3f} | {Q:9.4f} | {H0:8.3f} | {Q/H0:8.4f}")
    # cross term (pole block is diagonal by iota-parity; check)
    W02, WR, Wp, H0 = QW_pieces(lam, 1, -1)
    print(f"      cross even/odd QW = {W02-WR-Wp:.2e} (should vanish by iota-parity)")
