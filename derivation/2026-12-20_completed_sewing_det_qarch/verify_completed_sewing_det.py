import math
import cmath
import mpmath as mp
import numpy as np

mp.mp.dps = 30

def is_prime(n):
    if n < 2:
        return False
    for d in range(2, int(n**0.5) + 1):
        if n % d == 0:
            return False
    return True

def von_mangoldt(n):
    if n < 2:
        return 0.0
    for p in range(2, n + 1):
        if is_prime(p):
            m = n
            while m % p == 0:
                m //= p
            if m == 1:
                return math.log(p)
    return 0.0

# 1. Genuine C_c^infty((-L/2, L/2)) PoleKilled witness in WindowCoreAt L:
#    g(x) = exp(-1 / (1 - (2x/L)^2)) for |x| < L/2, 0 otherwise (ContDiff R infty!)
#    f(x) = g''(x) - (1/4) g(x)  =>  PoleKilled f holds identically by integration by parts twice.
L = 2.5
P_cut = int(math.floor(math.exp(L)))  # 12
primes_L = [p for p in range(2, P_cut + 1) if is_prime(p)]

def eval_f_smooth(x_arr):
    res = np.zeros_like(x_arr, dtype=np.float64)
    u = 2.0 * x_arr / L
    mask = np.abs(u) < 1.0 - 1e-12
    um = u[mask]
    w = 1.0 - um * um  # > 0
    g = np.exp(-1.0 / w)
    # dg/du = g * (-2 u / w^2)
    # d^2g/du^2 = g * ((4 u^2 / w^4) + (-2 w^2 - 8 u^2 w) / w^4) = g * (4 u^2 - 2 w^2 - 8 u^2 w) / w^4
    # Wait: d/du(-2 u w^{-2}) = -2 w^{-2} + 4 u w^{-3} (-2 u) = (-2 w - 8 u^2) / w^3
    # Let's check: (w^{-2})' = -2 w^{-3} (-2 u) = +4 u w^{-3}, so (-2 u w^{-2})' = -2 w^{-2} - 8 u^2 w^{-3}
    # So d^2g/du^2 = g * [ (-2 u / w^2)^2 + (-2 / w^2 - 8 u^2 / w^3) ]
    #              = g * [ 4 u^2 - 2 w^2 - 8 u^2 w ] / w^4
    d2g_du2 = g * (4.0 * um**2 - 2.0 * w**2 - 8.0 * (um**2) * w) / (w**4)
    gpp = (4.0 / (L * L)) * d2g_du2
    res[mask] = gpp - 0.25 * g
    return res

# Verify PoleKilled moments and nonzero a_f(log 2), a_f(log 3)
xs = np.linspace(-L/2, L/2, 20001)
fs = eval_f_smooth(xs)
mom_plus = float(np.trapezoid(fs * np.exp(0.5 * xs), xs))
mom_minus = float(np.trapezoid(fs * np.exp(-0.5 * xs), xs))

def a_f(v):
    av = abs(v)
    if av >= L:
        return 0.0
    grid = np.linspace(-L/2 + av, L/2, 8001)
    return float(np.trapezoid(eval_f_smooth(grid) * eval_f_smooth(grid - av), grid))

af_log2 = a_f(math.log(2))
af_log3 = a_f(math.log(3))

# 2. Pointwise verification of archimedean phase-derivative identity:
#    rhoBar(r) = Re(digamma(1/4 + i r/2)) - log(pi)
#              = 2 * d/dr arg(D_infty(r))   where D_infty(r) = Gamma_R(1/2 - i r)^{-1}
#              = i * d/dr log(S_infty(1/2 - i r)^{-1})
def gamma_R(s):
    return mp.power(mp.pi, -s / 2) * mp.gamma(s / 2)

def D_infty(r):
    return 1 / gamma_R(mp.mpf('0.5') - mp.j * r)

def D_L(r):
    prod = mp.mpc(1)
    for p in primes_L:
        prod *= (1 - mp.power(p, -mp.mpf('0.5') + mp.j * r))
    return prod

def D_hat_L(r):
    return D_infty(r) * D_L(r)

def S_hat_L(r):
    return D_hat_L(-r) / D_hat_L(r)

def rho_bar(r):
    return float(mp.re(mp.psi(0, mp.mpf('0.25') + mp.j * mp.mpf(r) / 2)) - mp.log(mp.pi))

# Check pointwise archimedean identity & unimodularity of S_hat_L(r)
h = mp.mpf('1e-9')
max_arch_err = 0.0
max_unimod_err = 0.0
for r_val in [0.0, 0.5, 1.7, 4.2, 12.3]:
    r_mp = mp.mpf(r_val)
    # 2 * d/dr arg D_infty(r) = 2 * Im((D_infty'(r) / D_infty(r)))
    dlog_Dinf = (mp.log(D_infty(r_mp + h)) - mp.log(D_infty(r_mp - h))) / (2 * h)
    two_darg_Dinf = float(2 * mp.im(dlog_Dinf))
    max_arch_err = max(max_arch_err, abs(two_darg_Dinf - rho_bar(r_val)))
    max_unimod_err = max(max_unimod_err, abs(float(abs(S_hat_L(r_mp))) - 1.0))

# 3. Full Qlag(N, f) vs Unified Birman-Krein phase-derivative integral:
#    Qlag(N, f) = Qarch(f) - sum_{n<=N} (Lambda(n)/sqrt(n)) (a_f(log n) + a_f(-log n))
#               = (1 / 2pi) int |f_hat(r)|^2 * (i d/dr log S_hat_L(r)) dr
#               = (1 / pi)  int |f_hat(r)|^2 * (d/dr arg D_hat_L(r)) dr
N = 50
signed_prime_sum = -sum(
    (von_mangoldt(n) / math.sqrt(n)) * (a_f(math.log(n)) + a_f(-math.log(n)))
    for n in range(1, N + 1)
)

# Compute f_hat(r) = int_{-L/2}^{L/2} f(x) e^{-i r x} dx on frequency grid
# Since f is C_c^infty, f_hat(r) decays faster than any polynomial!
T = 120.0
M_r = 12001
rs = np.linspace(-T, T, M_r)
# Vectorized Fourier transform using xs_ft (4001 points on [-L/2, L/2])
xs_ft = np.linspace(-L/2, L/2, 4001)
fs_ft = eval_f_smooth(xs_ft)
# f is even, so f_hat(r) = int f(x) cos(r x) dx (real!)
cos_mat = np.cos(np.outer(rs, xs_ft))
f_hat_r = np.trapezoid(cos_mat * fs_ft[None, :], xs_ft, axis=1)
fh2 = f_hat_r ** 2

# Qarch(f) = (1 / 2pi) int rhoBar(r) |f_hat(r)|^2 dr
rho_vals = np.array([rho_bar(float(r)) for r in rs])
qarch_val = float(np.trapezoid(fh2 * rho_vals, rs) / (2.0 * math.pi))
qlag_direct = qarch_val + signed_prime_sum

# Unified completed determinant phase derivative:
# 2 * d/dr arg D_hat_L(r) = rhoBar(r) - 2 Re sum_{p <= floor(e^L)} (log p) p^{-1/2+ir} / (1 - p^{-1/2+ir})
# Also compute directly via finite-difference of log S_hat_L(r) on a coarse check!
prime_phase_vals = np.zeros_like(rs)
for p in primes_L:
    z = (p ** (-0.5)) * np.exp(1j * rs * math.log(p))
    prime_phase_vals += -2.0 * math.log(p) * np.real(z / (1.0 - z))
unified_density = rho_vals + prime_phase_vals
qlag_from_Dhat = float(np.trapezoid(fh2 * unified_density, rs) / (2.0 * math.pi))

# Cross-check unified_density == i * d/dr log S_hat_L(r) directly from S_hat_L(r) at 5 points
max_Shat_err = 0.0
for idx in [500, 1200, 2000, 2800, 3500]:
    r_mp = mp.mpf(float(rs[idx]))
    # i * (S_hat_L'(r) / S_hat_L(r))
    dlog_S = (S_hat_L(r_mp + h) - S_hat_L(r_mp - h)) / (2 * h * S_hat_L(r_mp))
    val_S = float(mp.re(mp.j * dlog_S))
    max_Shat_err = max(max_Shat_err, abs(val_S - unified_density[idx]))

print(f"=== Smooth C_c^infty PoleKilled Witness (L={L}, primes_L={primes_L}) ===")
print(f"PoleKilled moments: +x/2 -> {mom_plus:.3e}, -x/2 -> {mom_minus:.3e}")
print(f"a_f(log 2) = {af_log2:.12f}, a_f(log 3) = {af_log3:.12f}")
print(f"=== Archimedean & Completed Determinant Identities ===")
print(f"1. Pointwise |2 d/dr arg D_infty(r) - rhoBar(r)| max err = {max_arch_err:.3e}")
print(f"2. Unimodularity ||S_hat_L(r)| - 1| max err              = {max_unimod_err:.3e}")
print(f"3. Pointwise |i d/dr log S_hat_L(r) - w_L(r)| max err    = {max_Shat_err:.3e}")
print(f"4. Qarch(f)                                              = {qarch_val:.12f}")
print(f"   Signed PrimePart (-sum pc (a_f(+log n)+a_f(-log n)))  = {signed_prime_sum:.12f}")
print(f"   Qlag(N={N}, f) direct                                 = {qlag_direct:.12f}")
print(f"   Qlag via (1/2pi) int |f_hat|^2 (i d/dr log S_hat_L)   = {qlag_from_Dhat:.12f}")
print(f"   Exact discrepancy                                     = {abs(qlag_direct - qlag_from_Dhat):.3e}")
