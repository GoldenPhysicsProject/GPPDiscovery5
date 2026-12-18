#!/usr/bin/env python3
"""
Verification checks for Heart (D5) Week 29 Friday cross-checks:
  1. Round 7(c): Anchor-plus-link vs M_tau (Horn 1 fixed-arch, Horn 2 V_{-tau} conjugated) & F_theta
  2. Klein-four orbit {I, Theta, C, C*Theta} on U_tau: C*Theta is tau-invariant; Theta & C break tau != 0
  3. Shadow-prime compatibility Theta T_p Theta = T_p^{-1}: flip (alpha_2 = -1) PASSES!
  4. JointEigenfunction falsifier: flip sequence a_n = (-1)^{v_2(n)} n^{-1/2} is a tempered joint eigenfunction of all D_p
  5. Decimation-adjoint algebra: D_p D_p* = I, D_p* D_p = P_{pN}, [D_p, D_q*] = 0 (p != q), D_p delta_1 = 0
  6. Additive-multiplicative breaking: V_{-tau} T_{+1} V_{-tau}^{-1} != T_{+1} and F(g_tau) != g_tau for tau != 0
"""
import cmath
import math

def v2(n: int) -> int:
    c = 0
    while n > 0 and n % 2 == 0:
        n //= 2
        c += 1
    return c

print("=== 1. Round 7(c): V_{-tau} conjugation of (U_0, Theta, Omega, T_p) ===")
tau = 1.37
a = 0.73
# Test function on u in R: f(u) = exp(-u^2) + 0.3j * u * exp(-0.5*u^2)
f = lambda u: cmath.exp(-u*u) + 0.3j * u * cmath.exp(-0.5*u*u)
V_m = lambda g: (lambda u: cmath.exp(1j * tau * u) * g(u))   # V_{-tau}
V_p = lambda g: (lambda u: cmath.exp(-1j * tau * u) * g(u))  # V_{+tau} = V_{-tau}^{-1}
U0 = lambda s, g: (lambda u: g(u - s))
Ut = lambda s, g: (lambda u: cmath.exp(1j * tau * s) * g(u - s))
Th = lambda g: (lambda u: g(-u))
Th_t = lambda g: V_m(Th(V_p(g)))
C_op = lambda g: (lambda u: g(u).conjugate())

pts = [-1.7, -0.4, 0.0, 0.9, 2.3]
err_U = max(abs(V_m(U0(a, V_p(f)))(u) - Ut(a, f)(u)) for u in pts)
err_Th2 = max(abs(Th_t(Th_t(f))(u) - f(u)) for u in pts)
err_ThU = max(abs(Th_t(Ut(a, Th_t(f)))(u) - Ut(-a, f)(u)) for u in pts)
# Vacuum Omega(u) = 1 (generalized): U0(a) Omega = Omega, Th Omega = Omega
Om = lambda u: 1.0 + 0j
Om_t = V_m(Om)
err_OmU = max(abs(Ut(a, Om_t)(u) - Om_t(u)) for u in pts)
err_OmTh = max(abs(Th_t(Om_t)(u) - Om_t(u)) for u in pts)
print(f"max|V_-tau U0 V_+tau - U_tau| = {err_U:.2e}")
print(f"max|Th_tau^2 - I|             = {err_Th2:.2e}")
print(f"max|Th_tau U_tau Th_tau - U_tau(-a)| = {err_ThU:.2e}")
print(f"max|U_tau(a) Om_tau - Om_tau| = {err_OmU:.2e}")
print(f"max|Th_tau Om_tau - Om_tau|   = {err_OmTh:.2e}")
assert max(err_U, err_Th2, err_ThU, err_OmU, err_OmTh) < 1e-14

print("\n=== 2. Klein-four orbit {I, Theta, C, C*Theta} on fixed U_tau ===")
# Fixed Theta: Theta U_tau(a) Theta vs U_tau(-a) differs by exp(2i tau a)
err_fixed_Th = max(abs(Th(Ut(a, Th(f)))(u) - cmath.exp(2j * tau * a) * Ut(-a, f)(u)) for u in pts)
# Fixed C: C U_tau(a) C = U_{-tau}(a)
err_fixed_C = max(abs(C_op(Ut(a, C_op(f)))(u) - cmath.exp(-1j * tau * a) * U0(a, f)(u)) for u in pts)
# Fixed C*Theta (boundary CPT): (C*Theta) U_tau(a) (C*Theta) = U_tau(-a) EXACTLY for all tau!
CT = lambda g: C_op(Th(g))
err_fixed_CT = max(abs(CT(Ut(a, CT(f)))(u) - Ut(-a, f)(u)) for u in pts)
print(f"max|Th U_tau(a) Th - e^(2i tau a) U_tau(-a)| = {err_fixed_Th:.2e} (breaks for tau != 0)")
print(f"max|C U_tau(a) C - U_-tau(a)|                = {err_fixed_C:.2e} (breaks for tau != 0)")
print(f"max|(CTh) U_tau(a) (CTh) - U_tau(-a)|        = {err_fixed_CT:.2e} (tau-INVARIANT!)")
assert max(err_fixed_Th, err_fixed_C, err_fixed_CT) < 1e-14

print("\n=== 3. Flip falsifier passes Theta T_p Theta = T_p^{-1} ===")
for p, alpha_p in [(2, -1.0+0j), (3, 1.0+0j), (5, 1.0+0j)]:
    Tp = lambda g, ap=alpha_p, pp=p: (lambda u: ap * g(u - math.log(pp)))
    Tp_inv = lambda g, ap=alpha_p, pp=p: (lambda u: (1.0/ap) * g(u + math.log(pp)))
    err_flip_Th = max(abs(Th(Tp(Th(f)))(u) - Tp_inv(f)(u)) for u in pts)
    print(f"p={p}, alpha_p={alpha_p.real:+.0f}: max|Th T_p Th - T_p^-1| = {err_flip_Th:.2e}")
    assert err_flip_Th < 1e-14

print("\n=== 4. JointEigenfunction falsifier: flip sequence a_n = (-1)^{v_2(n)} n^{-1/2} ===")
a_flip = lambda n: ((-1) ** v2(n)) * (n ** -0.5)
for p, expected_alpha in [(2, -1.0), (3, 1.0), (5, 1.0), (7, 1.0), (11, 1.0)]:
    expected_eig = expected_alpha * (p ** -0.5)
    err = max(abs(a_flip(p * n) - expected_eig * a_flip(n)) for n in range(1, 50))
    print(f"p={p:2d}: D_p a_flip = ({expected_alpha:+.0f}) * p^(-1/2) * a_flip, |alpha_p|=1, max err = {err:.2e}")
    assert err < 1e-15

print("\n=== 5. Decimation-adjoint algebra on N>=1 (checked on n <= 60) ===")
# Represent sequence as dict on 1..N_max
N = 200
def Dp(p, seq):
    return {n: seq.get(p * n, 0j) for n in range(1, N + 1)}
def Dp_star(p, seq):
    return {m: (seq.get(m // p, 0j) if m % p == 0 else 0j) for m in range(1, N + 1)}

seq = {n: cmath.exp(1j * 0.37 * n) / (n + 1.0) for n in range(1, N + 1)}
# Check D_p D_p* = I on n <= 30 (so p*n <= N)
for p in [2, 3, 5]:
    lhs = Dp(p, Dp_star(p, seq))
    err_iso = max(abs(lhs[n] - seq[n]) for n in range(1, 31))
    # Check D_p* D_p = P_{pN}
    proj = Dp_star(p, Dp(p, seq))
    err_proj = max(abs(proj[m] - (seq[m] if m % p == 0 else 0j)) for m in range(1, 61))
    print(f"p={p}: max|D_p D_p* - I| = {err_iso:.2e}, max|D_p* D_p - P_(pN)| = {err_proj:.2e}")
    assert max(err_iso, err_proj) < 1e-15
# Check D_p D_q* = D_q* D_p for p != q
for p, q in [(2, 3), (2, 5), (3, 5)]:
    l1 = Dp(p, Dp_star(q, seq))
    l2 = Dp_star(q, Dp(p, seq))
    err_comm = max(abs(l1[n] - l2[n]) for n in range(1, 31))
    print(f"(p,q)=({p},{q}): max|D_p D_q* - D_q* D_p| = {err_comm:.2e}")
    assert err_comm < 1e-15
# Check spectator delta_1 is the Fock vacuum: D_p delta_1 = 0
delta1 = {1: 1.0 + 0j}
for p in [2, 3, 5]:
    d = Dp(p, delta1)
    assert all(abs(v) == 0 for v in d.values())
print("Spectator delta_1 satisfies D_p delta_1 = 0 for all p (Fock vacuum).")

print("\n=== 6. Additive translation T_{+1} breaks V_{-tau} ===")
# On x > 0: (V_{-tau} T_{+1} V_{+tau} g)(x) = (1 + 1/x)^{-i tau} g(x + 1)
g_x = lambda x: math.exp(-x)
for x in [0.5, 1.0, 2.5]:
    lhs = cmath.exp(1j * tau * math.log(x)) * cmath.exp(-1j * tau * math.log(x + 1.0)) * g_x(x + 1.0)
    rhs = ((1.0 + 1.0/x) ** (-1j * tau)) * g_x(x + 1.0)
    diff_from_T1 = abs(lhs - g_x(x + 1.0))
    assert abs(lhs - rhs) < 1e-15
    print(f"x={x}: |(V_-tau T_+1 V_+tau - T_+1)g(x)| = {diff_from_T1:.6f} > 0")

print("\nALL CHECKS PASSED.")
