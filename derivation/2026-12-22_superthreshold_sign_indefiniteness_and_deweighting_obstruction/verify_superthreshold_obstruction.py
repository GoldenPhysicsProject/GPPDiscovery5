#!/usr/bin/env python3
"""
Verification of Super-Threshold Sign-Indefiniteness of W_M(f), Exact Z-Additive Poisson
Identity on Negative-W_0 Witnesses, Quantitative Mobius De-Weighting f_X in D,
and Twisted-Reflection / One-Sided-Residue Controls.

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Zero zeta zeros, zero explicit formula, zero RH, zero PNT.
"""
import numpy as np
from scipy.special import digamma
from scipy.linalg import eigh

TRAPZ = getattr(np, "trapezoid", getattr(np, "trapz", None))

N_MAX = 80000
is_prime = np.ones(N_MAX + 1, dtype=bool)
is_prime[:2] = False
for p in range(2, int(N_MAX**0.5) + 1):
    if is_prime[p]:
        is_prime[p * p :: p] = False
PRIMES = np.nonzero(is_prime)[0]

mu = np.ones(N_MAX + 1, dtype=np.int8)
for p in PRIMES:
    mu[p::p] *= -1
    p2 = p * p
    if p2 <= N_MAX:
        mu[p2::p2] = 0


def get_rough(M, N):
    mask = np.ones(N + 1, dtype=bool)
    mask[0] = False
    for p in PRIMES:
        if p > M:
            break
        mask[p::p] = False
    return np.nonzero(mask)[0]


def zeta_em(s_arr, K=80):
    s = np.asarray(s_arr, dtype=np.complex128)
    ns = np.arange(1, K, dtype=np.float64)[:, None]
    out = np.sum(ns ** (-s[None, :]), axis=0)
    Kf = float(K)
    Km = Kf ** (-s)
    out = out + (Kf ** (1.0 - s)) / (s - 1.0) + 0.5 * Km
    for m, B_m in [(2, 1.0 / 6.0), (4, -1.0 / 30.0), (6, 1.0 / 42.0), (8, -1.0 / 30.0)]:
        fact = 1.0
        for j in range(2, m + 1):
            fact *= j
        poch = np.ones_like(s)
        for j in range(m - 1):
            poch *= (s + j)
        out = out + (B_m / fact) * poch * (Kf ** (-s - (m - 1)))
    return out


def zeta_M_crit(r_arr, M):
    s = 0.5 + 1j * np.asarray(r_arr, dtype=np.float64)
    val = zeta_em(s, K=80)
    for p in PRIMES:
        if p > M:
            break
        val = val * (1.0 - (float(p) ** (-s)))
    return val


def tau_M(r, M):
    out = np.real(digamma(0.25 + 0.5j * r)) - np.log(np.pi)
    for p in PRIMES:
        if p > M:
            break
        z = float(p) ** (-0.5 - 1j * r)
        out = out - 2.0 * np.log(float(p)) * np.real(z / (1.0 - z))
    return out


print("=== 1. ASYMPTOTIC WITNESS f_L = h_L - alpha_L chi_L -> w_M(0) < 0 ===")
rs_fine = np.linspace(-40.0, 40.0, 8001)
for M in [0, 3]:
    w0 = float((np.abs(zeta_M_crit(np.array([0.0]), M))[0] ** 2) * tau_M(np.array([0.0]), M)[0])
    t0 = float(tau_M(np.array([0.0]), M)[0])
    zm2_f = np.abs(zeta_M_crit(rs_fine, M)) ** 2
    tm_f = tau_M(rs_fine, M)
    print(f"M={M}: exact w_M(0) = {w0:+.8f}, tau_M(0) = {t0:+.8f}")
    for L in [4.0, 8.0, 12.0, 16.0]:
        ts = np.linspace(-L, L, 4001)
        # h_L supported in [-L/2, L/2]
        h = np.zeros_like(ts)
        mh = np.abs(ts) < 0.5 * L
        uh = ts[mh] / (0.5 * L)
        h[mh] = (1.0 - uh**2) ** 6
        h = h / np.sqrt(TRAPZ(h**2, ts))

        # chi_L supported in [-L, -L+2] U [L-2, L]
        chi = np.zeros_like(ts)
        for center in [-(L - 1.0), +(L - 1.0)]:
            mc = np.abs(ts - center) < 1.0
            uc = ts[mc] - center
            chi[mc] += (1.0 - uc**2) ** 6
        alpha = TRAPZ(h * np.cosh(0.5 * ts), ts) / TRAPZ(chi * np.cosh(0.5 * ts), ts)
        fL = h - alpha * chi
        pn = abs(TRAPZ(fL * np.cosh(0.5 * ts), ts))
        norm2 = float(TRAPZ(fL**2, ts))
        fhat_neg = TRAPZ(np.exp(1j * np.outer(rs_fine, ts)) * fL[None, :], ts, axis=1)
        W_val = float(TRAPZ(zm2_f * tm_f * (np.abs(fhat_neg) ** 2), rs_fine) / (2.0 * np.pi))
        Q_val = float(TRAPZ(tm_f * (np.abs(fhat_neg) ** 2), rs_fine) / (2.0 * np.pi))
        print(f"  L={L:4.1f}: alpha={alpha:.3e}, |fhat(+-i/2)|={pn:.2e}, ||f_L||^2={norm2:.6f}, W_M={W_val:+.6f}, Q_lag={Q_val:+.6f}")
        assert pn < 1e-12
        assert W_val < 0.0 and Q_val < 0.0


print("\n=== 2. SHARP LOW-L NEGATIVE WITNESSES & PHYSICAL OVERLAP IDENTITY ===")
rs_wide = np.linspace(-120.0, 120.0, 12001)
neg_witness_M0 = None
for M, q_M, L in [(0, 2, 1.00), (3, 5, 1.30)]:
    ns = get_rough(M, N_MAX)
    ns_star = ns[1:]
    log_ns_star = np.log(ns_star)
    w_ns_star = ns_star ** (-0.5)

    ts = np.linspace(-L, L, 1201)
    u = ts / L
    env = (1.0 - u**2) ** 5
    raw = np.array([env * np.cos(2 * k * np.arccos(np.clip(u, -1.0, 1.0))) for k in range(10)])
    c_even = TRAPZ(raw * np.cosh(0.5 * ts)[None, :], ts, axis=1)
    _, _, Vt = np.linalg.svd(c_even[None, :], full_matrices=True)
    B = Vt[1:, :] @ raw
    G = np.array([[TRAPZ(B[i] * B[j], ts) for j in range(B.shape[0])] for i in range(B.shape[0])])
    evG, evecG = eigh(G)
    B_orth = (evecG * (evG ** -0.5)[None, :]).T @ B
    nB = B_orth.shape[0]

    tm = tau_M(rs_wide, M)
    zm2 = np.abs(zeta_M_crit(rs_wide, M)) ** 2
    W_mat = np.zeros((nB, nB))
    dr = rs_wide[1] - rs_wide[0]
    for i0 in range(0, len(rs_wide), 1000):
        i1 = min(len(rs_wide), i0 + 1000)
        rc = rs_wide[i0:i1]
        Fc = TRAPZ(B_orth[:, None, :] * np.exp(1j * np.outer(rc, ts))[None, :, :], ts, axis=2)
        w_r = np.full(i1 - i0, dr)
        if i0 == 0:
            w_r[0] *= 0.5
        if i1 == len(rs_wide):
            w_r[-1] *= 0.5
        W_mat += np.real(np.einsum("ir,jr,r->ij", Fc.conj(), Fc, (zm2[i0:i1] * tm[i0:i1]) * w_r)) / (2.0 * np.pi)

    w_vals, w_vecs = eigh(W_mat)
    f_vals = w_vecs[:, 0] @ B_orth
    pn_e = abs(TRAPZ(f_vals * np.cosh(0.5 * ts), ts))

    fhat_neg = TRAPZ(np.exp(1j * np.outer(rs_wide, ts)) * f_vals[None, :], ts, axis=1)
    W_spec = float(TRAPZ(zm2 * tm * (np.abs(fhat_neg) ** 2), rs_wide) / (2.0 * np.pi))

    RMlog_f = np.zeros_like(ts)
    for ln, w in zip(log_ns_star, w_ns_star):
        if ln >= 2.0 * L:
            break
        RMlog_f += ln * w * np.interp(ts + ln, ts, f_vals, left=0.0, right=0.0)
    O_phys = 2.0 * float(TRAPZ(f_vals * RMlog_f, ts))

    L1 = np.log(q_M) - L
    vs = np.linspace(L1, np.log(N_MAX) - L - 0.1, 16001)
    JRf = np.zeros_like(vs)
    for ln, w in zip(log_ns_star, w_ns_star):
        mask = np.abs(-vs + ln) < L
        if np.any(mask):
            JRf[mask] += w * np.interp(-vs[mask] + ln, ts, f_vals, left=0.0, right=0.0)
    U_phys = 2.0 * float(TRAPZ(vs * (JRf**2), vs))
    diff = abs(W_spec - (O_phys + U_phys))
    print(f"M={M}, q_M={q_M}, L={L:.2f} (L1={L1:+.4f}):")
    print(f"  |fhat(+-i/2)|={pn_e:.2e}, W_spec={W_spec:+.8f}, O_phys={O_phys:+.8f}, U_phys={U_phys:+.8f}, |W-(O+U)|={diff:.2e}")
    assert W_spec < -0.01 and U_phys > 0.0 and diff < 5e-5
    if M == 0:
        # Store Chebyshev coefficients of f_vals so we can evaluate f0 smoothly on any fine grid
        c_raw = (w_vecs[:, 0] @ (evecG * (evG ** -0.5)[None, :]).T @ Vt[1:, :])
        neg_witness_M0 = (ts, f_vals, L, c_raw)


print("\n=== 3. EXACT Z-ADDITIVE POISSON IDENTITY ON NEGATIVE-W_0 WITNESS (M=0, L=1.00) ===")
ts0, f0, L0, c_raw0 = neg_witness_M0
def eval_f0(t_arr):
    t_arr = np.asarray(t_arr, dtype=np.float64)
    out = np.zeros_like(t_arr)
    m = np.abs(t_arr) < L0
    u = t_arr[m] / L0
    env = (1.0 - u**2) ** 5
    ang = np.arccos(np.clip(u, -1.0, 1.0))
    val = np.zeros_like(u)
    for k, ck in enumerate(c_raw0):
        val += ck * env * np.cos(2 * k * ang)
    out[m] = val
    return out

# Fine y-grid on [e^{-L0}, e^{L0}] for alias-free additive Fourier transform phi_hat_add(xi)
ys_p = np.linspace(np.exp(-L0), np.exp(L0), 16001)
phi_y = (ys_p ** -0.5) * eval_f0(np.log(ys_p))
phi_hat_0 = 2.0 * float(TRAPZ(phi_y, ys_p))
print(f"  phi_hat_add(0) = 2 fhat(+i/2) = {phi_hat_0:+.3e}")
assert abs(phi_hat_0) < 1e-11

v_grid = np.array([-0.5, 0.0, 0.5, 1.0, 1.5])
max_pois_err = 0.0
for v in v_grid:
    n_lo = max(1, int(np.floor(np.exp(v - L0))))
    n_hi = int(np.ceil(np.exp(v + L0))) + 1
    ns_v = np.arange(n_lo, n_hi + 1, dtype=np.float64)
    g_dir = float(np.sum((ns_v ** -0.5) * eval_f0(np.log(ns_v) - v)))

    # Poisson side: e^{v/2} sum_{k=1}^{K_p} phi_hat_add(k e^v), K_p scaled so max xi <= 120
    K_p = max(50, int(np.ceil(140.0 * np.exp(-v))))
    ks = np.arange(1, K_p + 1, dtype=np.float64)
    xis = ks * np.exp(v)
    phi_hats = 2.0 * TRAPZ(phi_y[None, :] * np.cos(2.0 * np.pi * np.outer(xis, ys_p)), ys_p, axis=1)
    g_pois = float(np.exp(0.5 * v) * np.sum(phi_hats))
    err = abs(g_dir - g_pois)
    max_pois_err = max(max_pois_err, err)
    print(f"  v={v:+.1f} (K_p={K_p:3d}): g_direct={g_dir:+.10f}, g_poisson={g_pois:+.10f}, err={err:.2e}")
assert max_pois_err < 5e-6


print("\n=== 4. MIXED COMPLEX OVERLAP SIMPLIFICATION & QUANTITATIVE MOBIUS f_X (M=3) ===")
# 4a: Mixed complex f in D at M=3, L=1.2: verify 2 Re<f_+, R log f_+> + 2 Re<f_-, R log f_-> == 2 Re<f, R log f>
M = 3
q_M = 5
L_mc = 1.2
ts_mc = np.linspace(-L_mc, L_mc, 2001)
u_mc = ts_mc / L_mc
b0 = (1.0 - u_mc**2) ** 5
b1 = b0 * (u_mc**2)
b2 = b0 * u_mc
b3 = b0 * (u_mc**3)
ce = TRAPZ(b0 * np.cosh(0.5 * ts_mc), ts_mc) / TRAPZ(b1 * np.cosh(0.5 * ts_mc), ts_mc)
co = TRAPZ(b2 * np.sinh(0.5 * ts_mc), ts_mc) / TRAPZ(b3 * np.sinh(0.5 * ts_mc), ts_mc)
f_even_mc = b0 - ce * b1
f_odd_mc = b2 - co * b3
# Mixed complex: f = (1 + 0.4j) f_even + (0.7 - 0.5j) f_odd -> non-Hermitian
f_mc = (1.0 + 0.4j) * f_even_mc + (0.7 - 0.5j) * f_odd_mc
f_plus = 0.5 * (f_mc + np.conj(f_mc[::-1]))
f_minus = 0.5 * (f_mc - np.conj(f_mc[::-1]))
ns3 = get_rough(3, N_MAX)[1:]
def apply_RMlog(h_arr, ts_arr):
    out = np.zeros_like(h_arr, dtype=np.complex128)
    for n in ns3:
        ln = np.log(float(n))
        if ln >= 2.0 * ts_arr[-1]:
            break
        re_s = np.interp(ts_arr + ln, ts_arr, np.real(h_arr), left=0.0, right=0.0)
        im_s = np.interp(ts_arr + ln, ts_arr, np.imag(h_arr), left=0.0, right=0.0)
        out += ln * (float(n) ** -0.5) * (re_s + 1j * im_s)
    return out
O_split = 2.0 * float(np.real(TRAPZ(np.conj(f_plus) * apply_RMlog(f_plus, ts_mc), ts_mc))) + \
          2.0 * float(np.real(TRAPZ(np.conj(f_minus) * apply_RMlog(f_minus, ts_mc), ts_mc)))
O_direct = 2.0 * float(np.real(TRAPZ(np.conj(f_mc) * apply_RMlog(f_mc, ts_mc), ts_mc)))
print(f"Mixed complex f in D (M=3, L=1.2): O_split={O_split:+.10f}, O_direct={O_direct:+.10f}, diff={abs(O_split-O_direct):.2e}")
assert abs(O_split - O_direct) < 1e-13

# 4b: Mobius de-weighting f_X on M=3 Rayleigh minimizer f_*
L_r = 0.45 * np.log(5.0)
ts_r = np.linspace(-L_r, L_r, 1001)
u_r = ts_r / L_r
env_r = (1.0 - u_r**2) ** 4
raw_r = np.array([env_r * np.cos(k * np.arccos(np.clip(u_r, -1.0, 1.0))) for k in range(16)])
c_e = TRAPZ(raw_r * np.cosh(0.5 * ts_r)[None, :], ts_r, axis=1)
c_o = TRAPZ(raw_r * np.sinh(0.5 * ts_r)[None, :], ts_r, axis=1)
_, _, Vt_r = np.linalg.svd(np.vstack([c_e, c_o]), full_matrices=True)
B_r = Vt_r[2:, :] @ raw_r
G_r = np.array([[TRAPZ(B_r[i] * B_r[j], ts_r) for j in range(B_r.shape[0])] for i in range(B_r.shape[0])])
evG_r, evecG_r = eigh(G_r)
B_orth_r = (evecG_r * (evG_r ** -0.5)[None, :]).T @ B_r
nB_r = B_orth_r.shape[0]
rs_r = np.linspace(-80.0, 80.0, 8001)
tm_r = tau_M(rs_r, 3)
zm2_r = np.abs(zeta_M_crit(rs_r, 3)) ** 2
Q_r = np.zeros((nB_r, nB_r))
dr_r = rs_r[1] - rs_r[0]
for i0 in range(0, len(rs_r), 1000):
    i1 = min(len(rs_r), i0 + 1000)
    rc = rs_r[i0:i1]
    Fc = TRAPZ(B_orth_r[:, None, :] * np.exp(1j * np.outer(rc, ts_r))[None, :, :], ts_r, axis=2)
    w_r = np.full(i1 - i0, dr_r)
    if i0 == 0: w_r[0] *= 0.5
    if i1 == len(rs_r): w_r[-1] *= 0.5
    Q_r += np.real(np.einsum("ir,jr,r->ij", Fc.conj(), Fc, tm_r[i0:i1] * w_r)) / (2.0 * np.pi)
q_vals_r, q_vecs_r = eigh(Q_r)
f_star = q_vecs_r[:, 0] @ B_orth_r
fhat_star_neg = TRAPZ(np.exp(1j * np.outer(rs_r, ts_r)) * f_star[None, :], ts_r, axis=1)
ns_all3 = get_rough(3, N_MAX)
for X in [1, 5, 10, 20, 50, 100]:
    ns_X = ns_all3[ns_all3 <= X]
    MX = np.sum((mu[ns_X] * (ns_X ** -0.5))[:, None] * np.exp(-1j * np.outer(np.log(ns_X), rs_r)), axis=0)
    # Verify f_X in D: f_X_hat(+-i/2) = M_X(1/2 -+ 1/2) * f_star_hat(+-i/2)
    pn_plus = abs(np.sum(mu[ns_X] * (ns_X ** -1.0)) * TRAPZ(f_star * np.exp(0.5 * ts_r), ts_r))
    pn_minus = abs(np.sum(mu[ns_X]) * TRAPZ(f_star * np.exp(-0.5 * ts_r), ts_r))
    fX_hat_neg = MX * fhat_star_neg
    W_fX = float(TRAPZ(zm2_r * tm_r * (np.abs(fX_hat_neg) ** 2), rs_r) / (2.0 * np.pi))
    ns_ov = ns3[np.log(ns3) < 2.0 * L_r + np.log(max(X, 1))]
    if len(ns_ov) > 0:
        ker = 2.0 * np.sum(((np.log(ns_ov) * (ns_ov ** -0.5))[:, None]) * np.cos(np.outer(np.log(ns_ov), rs_r)), axis=0)
        O_fX = float(TRAPZ(ker * (np.abs(fX_hat_neg) ** 2), rs_r) / (2.0 * np.pi))
    else:
        O_fX = 0.0
    U_fX = W_fX - O_fX
    print(f"  X={X:3d}: W_3(f_X)={W_fX:+.6e}, O_3(f_X)={O_fX:+.6e}, U_3(f_X)={U_fX:+.6e}, |fX_hat(+-i/2)|<= {max(pn_plus, pn_minus):.2e}")
    assert max(pn_plus, pn_minus) < 1e-12


print("\n=== 5. CONTROLS AT SUPER-THRESHOLD (M=0, L=1.00): ONE-SIDED RESIDUE & TWISTED REFLECTION ===")
# One-sided pole-neutrality control: f_1s has fhat(+i/2) = 0, fhat(-i/2) != 0
L_c = 1.30
ts_c = np.linspace(-L_c, L_c, 2001)
u_c = ts_c / L_c
e0 = (1.0 - u_c**2) ** 5
e1 = e0 * u_c
c_1s = TRAPZ(e0 * np.exp(0.5 * ts_c), ts_c) / TRAPZ(e1 * np.exp(0.5 * ts_c), ts_c)
f_1s = e0 - c_1s * e1
fhat_p = float(TRAPZ(f_1s * np.exp(0.5 * ts_c), ts_c))
fhat_m = float(TRAPZ(f_1s * np.exp(-0.5 * ts_c), ts_c))
Ufhat_p = float(TRAPZ((ts_c * f_1s) * np.exp(0.5 * ts_c), ts_c))
delta_3 = (1.0 - 0.5) * (1.0 - 1.0 / 3.0)
zeta3_0 = float(np.real(zeta_em(np.array([0.0]), K=80)[0] * (1.0 - 1.0) * (1.0 - 1.0)))  # 0 for M>=2!
# Use M=0 (zeta_0(0) = -1/2, delta_0 = 1) at super-threshold L=1.00 so residue is NONZERO!
L_c0 = 1.00
ts_c0 = np.linspace(-L_c0, L_c0, 2001)
u_c0 = ts_c0 / L_c0
e0 = (1.0 - u_c0**2) ** 5
e1 = e0 * u_c0
c_1s0 = TRAPZ(e0 * np.exp(0.5 * ts_c0), ts_c0) / TRAPZ(e1 * np.exp(0.5 * ts_c0), ts_c0)
f_1s0 = e0 - c_1s0 * e1
fhat_m0 = float(TRAPZ(f_1s0 * np.exp(-0.5 * ts_c0), ts_c0))
Ufhat_p0 = float(TRAPZ((ts_c0 * f_1s0) * np.exp(0.5 * ts_c0), ts_c0))
pred_res = 2.0 * 1.0 * (-0.5) * fhat_m0 * Ufhat_p0  # 2 * delta_0 * zeta_0(0) * Re[conj(fhat(-i/2)) Ufhat(+i/2)]
fhat_1s_neg = TRAPZ(np.exp(1j * np.outer(rs_r, ts_c0)) * f_1s0[None, :], ts_c0, axis=1)
W_1s_spec = float(TRAPZ((np.abs(zeta_M_crit(rs_r, 0)) ** 2) * tau_M(rs_r, 0) * (np.abs(fhat_1s_neg) ** 2), rs_r) / (2.0 * np.pi))
# Physical side: <g, (Lambda_0 + Lambda_0^*) g> = 2 Re <g, Lambda_0^* g> = 2 Re[<f, R_0^log f> + <JR_0 f, U JR_0 f> + <R_0 f, R_0(Uf)>]
# Wait: easier to compute 2 Re<g, JR_0^log f> directly on v in [-L_c0, log N_MAX - L_c0]!
ns0 = get_rough(0, N_MAX)
ns0_star = ns0[1:]
vs0 = np.linspace(-L_c0, np.log(N_MAX) - L_c0 - 0.1, 16001)
g0 = np.interp(-vs0, ts_c0, f_1s0, left=0.0, right=0.0)
JR0_log = np.zeros_like(vs0)
for n in ns0_star:
    ln = np.log(float(n))
    mask = np.abs(-vs0 + ln) < L_c0
    if np.any(mask):
        val = (float(n) ** -0.5) * np.interp(-vs0[mask] + ln, ts_c0, f_1s0, left=0.0, right=0.0)
        g0[mask] += val
        JR0_log[mask] += ln * val
RHS_1s_phys = 2.0 * float(TRAPZ(g0 * JR0_log, vs0))
gap_1s = RHS_1s_phys - W_1s_spec
print(f"One-sided residue control (M=0, L=1.00): gap={gap_1s:+.8f}, predicted={pred_res:+.8f}, err={abs(gap_1s - pred_res):.2e}")
assert abs(gap_1s - pred_res) < 1e-4

# Twisted-reflection control: B_alpha(r) = (r - i alpha)/(r + i alpha) with alpha=0.7 alters tau_M -> tau_M + 2 alpha/(r^2 + alpha^2)
B_delay = 2.0 * 0.7 / (rs_r**2 + 0.7**2)
fhat_0_neg = TRAPZ(np.exp(1j * np.outer(rs_r, ts0)) * f0[None, :], ts0, axis=1)
W_orig = float(TRAPZ((np.abs(zeta_M_crit(rs_r, 0)) ** 2) * tau_M(rs_r, 0) * (np.abs(fhat_0_neg) ** 2), rs_r) / (2.0 * np.pi))
W_twist = float(TRAPZ((np.abs(zeta_M_crit(rs_r, 0)) ** 2) * (tau_M(rs_r, 0) + B_delay) * (np.abs(fhat_0_neg) ** 2), rs_r) / (2.0 * np.pi))
print(f"Twisted-reflection control (M=0, L=1.00, alpha=0.7): W_orig={W_orig:+.6f}, W_twist={W_twist:+.6f}, shift={W_twist - W_orig:+.6f}")
assert abs(W_twist - W_orig) > 0.01

print("\nALL SUPER-THRESHOLD OBSTRUCTION, POISSON, MOBIUS, AND CONTROL CHECKS PASSED.")
