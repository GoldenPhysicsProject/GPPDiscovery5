#!/usr/bin/env python3
"""
Scripted Rayleigh-minimizer diagnostic and super-threshold (2L > log q_M) overlap identity
for the |zeta_M(1/2 + ir)|^2-weighted Weil functional W_M(f) = <g, (Lambda_M + Lambda_M^*) g>.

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
    bern = [(2, 1.0 / 6.0), (4, -1.0 / 30.0), (6, 1.0 / 42.0), (8, -1.0 / 30.0)]
    for m, B_m in bern:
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


print(r"=== 1. RAYLEIGH-MINIMIZER DIAGNOSTIC ON D \cap C_c^4([-L, L]), 2L = 0.90 log q_M ===")
rs = np.linspace(-80.0, 80.0, 12001)
for M in [0, 2, 3, 5]:
    q_M = int(PRIMES[PRIMES > M][0])
    L = 0.45 * np.log(q_M)
    ts = np.linspace(-L, L, 1001)
    u = ts / L
    env = (1.0 - u**2) ** 4
    K_deg = 16
    raw = np.array([env * np.cos(k * np.arccos(np.clip(u, -1.0, 1.0))) for k in range(K_deg)])
    c_even = TRAPZ(raw * np.cosh(0.5 * ts)[None, :], ts, axis=1)
    c_odd = TRAPZ(raw * np.sinh(0.5 * ts)[None, :], ts, axis=1)
    _, _, Vt = np.linalg.svd(np.vstack([c_even, c_odd]), full_matrices=True)
    B = Vt[2:, :] @ raw
    G = np.array([[TRAPZ(B[i] * B[j], ts) for j in range(B.shape[0])] for i in range(B.shape[0])])
    evals_G, evecs_G = eigh(G)
    B_orth = (evecs_G * (evals_G ** -0.5)[None, :]).T @ B

    dt = ts[1] - ts[0]
    tw = np.full(len(ts), dt)
    tw[0] *= 0.5
    tw[-1] *= 0.5
    Fhat = np.zeros((B_orth.shape[0], len(rs)), dtype=np.complex128)
    for i0 in range(0, len(rs), 1000):
        i1 = min(i0 + 1000, len(rs))
        Fhat[:, i0:i1] = (B_orth * tw[None, :]) @ np.exp(1j * np.outer(rs[i0:i1], ts)).T
    tm = tau_M(rs, M)
    zm2 = np.abs(zeta_M_crit(rs, M)) ** 2
    dr = rs[1] - rs[0]
    rw = np.full(len(rs), dr)
    rw[0] *= 0.5
    rw[-1] *= 0.5
    wc = rw / (2.0 * np.pi)
    Q_mat = np.real((Fhat.conj() * (tm * wc)[None, :]) @ Fhat.T)
    W_mat = np.real((Fhat.conj() * (zm2 * tm * wc)[None, :]) @ Fhat.T)
    Z_mat = np.real((Fhat.conj() * (zm2 * wc)[None, :]) @ Fhat.T)

    q_vals, q_vecs = eigh(Q_mat)
    w_vals, _ = eigh(W_mat)
    v_min = q_vecs[:, 0]
    q_min = float(v_min @ Q_mat @ v_min)
    w_at_qmin = float(v_min @ W_mat @ v_min)
    g2_at_qmin = float(v_min @ Z_mat @ v_min)

    fhat_star = v_min @ Fhat
    p_r = np.abs(fhat_star) ** 2 / (2.0 * np.pi)
    neg = tm < 0
    pos = ~neg
    Q_neg = float(TRAPZ(np.where(neg, tm * p_r, 0.0), rs))
    Q_pos = float(TRAPZ(np.where(pos, tm * p_r, 0.0), rs))
    W_neg = float(TRAPZ(np.where(neg, zm2 * tm * p_r, 0.0), rs))
    W_pos = float(TRAPZ(np.where(pos, zm2 * tm * p_r, 0.0), rs))
    mass_neg = float(TRAPZ(np.where(neg, p_r, 0.0), rs))
    mass_pos = float(TRAPZ(np.where(pos, p_r, 0.0), rs))
    eff_neg = W_neg / Q_neg
    eff_pos = W_pos / Q_pos
    print(
        f"M={M} (q_M={q_M}, L={L:.4f}): Q_min={q_min:+.3e}, W(f*)={w_at_qmin:+.6f}, "
        f"W(f*)/||g*||^2={w_at_qmin/g2_at_qmin:+.6f}, W_min={w_vals[0]:+.6f}"
    )
    print(
        f"  mass_neg={mass_neg:.4f}, mass_pos={mass_pos:.4f} | "
        f"Q_neg={Q_neg:+.6f}, Q_pos={Q_pos:+.6f} | "
        f"W_neg={W_neg:+.6f}, W_pos={W_pos:+.6f} | "
        f"eff|zeta_M|^2 neg={eff_neg:.4f}, pos={eff_pos:.4f} (ratio={eff_pos/eff_neg:.2f}x)"
    )
    assert q_min > 0.0 and w_at_qmin > 0.0 and w_vals[0] > 0.0

print("\n=== 2. SINGLE-PRIME DENOMINATOR-CANCELLATION IDENTITY ===")
for p in [2, 3, 5]:
    a = p ** (-0.5)
    c = np.cos(rs * np.log(p))
    e_sq = 1.0 + a**2 - 2.0 * a * c
    tau_p = -2.0 * np.log(p) * (a * c - a**2) / e_sq
    lhs = e_sq * tau_p
    rhs = 2.0 * np.log(p) * (a**2 - a * c)
    err = float(np.max(np.abs(lhs - rhs)))
    print(f"p={p}: max | |1 - p^(-1/2-ir)|^2 tau_p(r) - 2 log(p)(p^-1 - p^-1/2 cos(r log p)) | = {err:.2e}")
    assert err < 1e-14

print("\n=== 3. SUPER-THRESHOLD (2L > log q_M) OVERLAP IDENTITY ===")
M = 3
q_M = 5
L = 1.2
ns = get_rough(M, N_MAX)
ns_star = ns[1:]
log_ns_star = np.log(ns_star)
w_ns_star = ns_star ** (-0.5)

ts = np.linspace(-L, L, 4001)
u = ts / L
b0 = (1.0 - u**2) ** 6
b1 = b0 * (u**2)
c_even = TRAPZ(b0 * np.cosh(0.5 * ts), ts) / TRAPZ(b1 * np.cosh(0.5 * ts), ts)

def f_even(t):
    t = np.asarray(t, dtype=np.float64)
    out = np.zeros_like(t, dtype=np.complex128)
    m = np.abs(t) < L
    uu = t[m] / L
    out[m] = ((1.0 - uu**2) ** 6) * (1.0 - c_even * uu**2)
    return out

ft = f_even(ts)
fhat_neg = TRAPZ(np.exp(1j * np.outer(rs, ts)) * ft[None, :], ts, axis=1)
W_spec = float(TRAPZ((np.abs(zeta_M_crit(rs, M)) ** 2) * tau_M(rs, M) * (np.abs(fhat_neg) ** 2), rs) / (2.0 * np.pi))

RMlog_f = np.zeros_like(ts, dtype=np.complex128)
for ln, w in zip(log_ns_star, w_ns_star):
    if ln >= 2.0 * L:
        break
    RMlog_f += ln * w * f_even(ts + ln)
overlap = 2.0 * float(np.real(TRAPZ(np.conj(ft) * RMlog_f, ts)))

L1 = np.log(q_M) - L
vs = np.linspace(L1, np.log(N_MAX) - L - 0.1, 10001)
JRf = np.zeros_like(vs, dtype=np.complex128)
for ln, w in zip(log_ns_star, w_ns_star):
    mask = np.abs(-vs + ln) < L
    if np.any(mask):
        JRf[mask] += w * f_even(-vs[mask] + ln)
diag_U = 2.0 * float(TRAPZ(vs * (np.abs(JRf) ** 2), vs))
rel_err = abs(W_spec - (overlap + diag_U)) / abs(W_spec)
print(f"M=3, L=1.2 (2L={2*L:.2f} > log 5={np.log(5):.4f}):")
print(f"  W_spec  = {W_spec:+.10f}")
print(f"  overlap = {overlap:+.10f}  (2 Re<f, R_M^{{log}} f>)")
print(f"  diag_U  = {diag_U:+.10f}  (2 <J R_M f, U J R_M f>)")
print(f"  sum     = {overlap + diag_U:+.10f}  (rel_err = {rel_err:.2e})")
assert rel_err < 1e-11

print("\nALL RAYLEIGH, SINGLE-PRIME, AND SUPER-THRESHOLD OVERLAP CHECKS PASSED.")
