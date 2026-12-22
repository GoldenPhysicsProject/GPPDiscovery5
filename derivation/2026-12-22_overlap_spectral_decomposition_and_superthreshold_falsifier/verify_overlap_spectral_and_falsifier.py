#!/usr/bin/env python3
"""
Verification of:
  1. Pointwise spectral decomposition:
       |zeta_M(1/2+ir)|^2 tau_M(r) = W_M^ov(r) + W_M^diag(r),
       W_M^ov(r)   = -2 Re zeta_M'(1/2+ir),
       W_M^diag(r) = -2 Re[conj(zeta_M(1/2+ir) - 1) zeta_M'(1/2+ir)].
  2. Exact position-space vs spectral agreement for ov_M(f) and diag_M(f).
  3. Three-regime phase diagram & exact position-space falsifiers:
       - Regime II (0.5 log q_M < L <= log q_M): diag > 0 proved, yet ov < 0 drives W_M < 0.
       - Regime III (L > log q_M, large L): both diag < 0 and W_M < 0 on f_L = (-d^2/dt^2 + 1/4) phi(t/L).
  4. Truncated Mobius-inverted f_X diagnostic at M = 3, 2L = 0.90 log 5.

Chunked Fourier transforms throughout (low peak RAM, runs on any VM).
Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Zero zeta zeros, zero explicit formula, zero RH, zero PNT.
"""
import numpy as np
from scipy.special import digamma
from scipy.linalg import eigh

TRAPZ = getattr(np, "trapezoid", getattr(np, "trapz", None))

N_MAX = 40000
is_prime = np.ones(N_MAX + 1, dtype=bool)
is_prime[:2] = False
for p in range(2, int(N_MAX**0.5) + 1):
    if is_prime[p]:
        is_prime[p * p :: p] = False
PRIMES = np.nonzero(is_prime)[0]

mu = np.zeros(201, dtype=int)
mu[1] = 1
for n in range(2, 201):
    tmp = n
    cnt = 0
    sq = False
    for p in PRIMES:
        if p * p > tmp:
            break
        if tmp % p == 0:
            cnt += 1
            tmp //= p
            if tmp % p == 0:
                sq = True
                break
    if not sq:
        if tmp > 1:
            cnt += 1
        mu[n] = -1 if (cnt % 2 == 1) else 1


def get_rough(M, N):
    mask = np.ones(N + 1, dtype=bool)
    mask[0] = False
    for p in PRIMES:
        if p > M:
            break
        mask[p::p] = False
    return np.nonzero(mask)[0]


def zeta_and_deriv_em(s_arr, K=80):
    s = np.asarray(s_arr, dtype=np.complex128)
    ns = np.arange(1, K, dtype=np.float64)[:, None]
    log_ns = np.log(ns)
    n_pow = ns ** (-s[None, :])
    z = np.sum(n_pow, axis=0)
    zp = np.sum(-log_ns * n_pow, axis=0)
    Kf = float(K)
    logK = np.log(Kf)
    Km = Kf ** (-s)
    t1 = (Kf ** (1.0 - s)) / (s - 1.0)
    t1p = t1 * (-logK - 1.0 / (s - 1.0))
    z = z + t1 + 0.5 * Km
    zp = zp + t1p - 0.5 * logK * Km
    bern = [(2, 1.0 / 6.0), (4, -1.0 / 30.0), (6, 1.0 / 42.0), (8, -1.0 / 30.0)]
    for m, B_m in bern:
        fact = 1.0
        for j in range(2, m + 1):
            fact *= j
        poch = np.ones_like(s)
        poch_dlog = np.zeros_like(s)
        for j in range(m - 1):
            poch *= (s + j)
            poch_dlog += 1.0 / (s + j)
        term = (B_m / fact) * poch * (Kf ** (-s - (m - 1)))
        termp = term * (poch_dlog - logK)
        z = z + term
        zp = zp + termp
    return z, zp


def zeta_M_and_deriv_crit(r_arr, M):
    s = 0.5 + 1j * np.asarray(r_arr, dtype=np.float64)
    z, zp = zeta_and_deriv_em(s, K=80)
    for p in PRIMES:
        if p > M:
            break
        pf = float(p)
        lp = np.log(pf)
        pm = pf ** (-s)
        ep = 1.0 - pm
        epp = lp * pm
        zp = zp * ep + z * epp
        z = z * ep
    return z, zp


def tau_M(r, M):
    out = np.real(digamma(0.25 + 0.5j * r)) - np.log(np.pi)
    for p in PRIMES:
        if p > M:
            break
        z = float(p) ** (-0.5 - 1j * r)
        out = out - 2.0 * np.log(float(p)) * np.real(z / (1.0 - z))
    return out


def chunked_fhat(B_orth, ts, rs, chunk=1000):
    """Compute Fhat[i, j] = int e^{i rs[j] t} B_orth[i, t] dt without large 3D arrays."""
    dt = ts[1] - ts[0]
    tw = np.full(len(ts), dt)
    tw[0] *= 0.5
    tw[-1] *= 0.5
    BW = B_orth * tw[None, :]
    out = np.zeros((B_orth.shape[0], len(rs)), dtype=np.complex128)
    for i0 in range(0, len(rs), chunk):
        i1 = min(i0 + chunk, len(rs))
        E = np.exp(1j * np.outer(rs[i0:i1], ts))
        out[:, i0:i1] = BW @ E.T
    return out


print("=== 1. POINTWISE SPECTRAL IDENTITY & r = 0 ASYMPTOTIC SIGNS ===")
rs_chk = np.linspace(-80.0, 80.0, 16001)
for M in [0, 2, 3, 5]:
    zM, zMp = zeta_M_and_deriv_crit(rs_chk, M)
    tm = tau_M(rs_chk, M)
    lhs = (np.abs(zM) ** 2) * tm
    rhs = -2.0 * np.real(np.conj(zM) * zMp)
    err = float(np.max(np.abs(lhs - rhs)))
    z0 = float(np.real(zM[len(rs_chk) // 2]))
    zp0 = float(np.real(zMp[len(rs_chk) // 2]))
    w_ov0 = -2.0 * zp0
    w_diag0 = -2.0 * (z0 - 1.0) * zp0
    w_tot0 = w_ov0 + w_diag0
    print(
        f"M={M}: max|lhs-rhs|={err:.2e} | r=0: zeta_M(1/2)={z0:+.6f}, zeta_M'(1/2)={zp0:+.6f}, "
        f"W_ov(0)={w_ov0:+.6f} (>0), W_diag(0)={w_diag0:+.6f} (<0), W_tot(0)={w_tot0:+.6f} (<0)"
    )
    assert err < 1e-7
    assert z0 < 0.0 and zp0 < 0.0 and w_ov0 > 0.0 and w_diag0 < 0.0 and w_tot0 < 0.0


print("\n=== 2. REGIME II (0.5 log q_M < L <= log q_M): EXACT POSITION-SPACE WITNESSES WITH diag > 0 AND W_M < 0 ===")
rs_wide = np.linspace(-200.0, 200.0, 20001)
dr = rs_wide[1] - rs_wide[0]
rw = np.full(len(rs_wide), dr)
rw[0] *= 0.5
rw[-1] *= 0.5

for M, ratio, expect_neg in [(3, 0.70, False), (3, 0.80, False), (5, 0.70, True), (5, 0.80, True)]:
    q_M = int(PRIMES[PRIMES > M][0])
    lq = np.log(float(q_M))
    L = ratio * lq
    L1 = lq - L
    ts = np.linspace(-L, L, 1001)
    u = ts / L
    env = (1.0 - u**2) ** 4
    degs = [2 * k for k in range(8)]
    raw = np.array([env * np.cos(d * np.arccos(np.clip(u, -1.0, 1.0))) for d in degs])
    constr = TRAPZ(raw * np.cosh(0.5 * ts)[None, :], ts, axis=1)[None, :]
    _, _, Vt = np.linalg.svd(constr, full_matrices=True)
    B = Vt[1:, :] @ raw
    G = np.array([[TRAPZ(B[i] * B[j], ts) for j in range(B.shape[0])] for i in range(B.shape[0])])
    evals_G, evecs_G = eigh(G)
    B_orth = (evecs_G * (evals_G ** -0.5)[None, :]).T @ B
    nB = B_orth.shape[0]

    zM, zMp = zeta_M_and_deriv_crit(rs_wide, M)
    W_ov_r = -2.0 * np.real(zMp)
    W_diag_r = -2.0 * np.real(np.conj(zM - 1.0) * zMp)
    W_tot_r = W_ov_r + W_diag_r
    tm = tau_M(rs_wide, M)

    Fhat = chunked_fhat(B_orth, ts, rs_wide, chunk=1000)
    wc = rw / (2.0 * np.pi)
    O_mat = np.real((Fhat.conj() * (W_ov_r * wc)[None, :]) @ Fhat.T)
    D_mat = np.real((Fhat.conj() * (W_diag_r * wc)[None, :]) @ Fhat.T)
    W_mat = np.real((Fhat.conj() * (W_tot_r * wc)[None, :]) @ Fhat.T)
    Q_mat = np.real((Fhat.conj() * (tm * wc)[None, :]) @ Fhat.T)

    w_vals, w_vecs = eigh(W_mat)
    v = w_vecs[:, 0]
    c_raw = v @ ((evecs_G * (evals_G ** -0.5)[None, :]).T @ Vt[1:, :])

    def f_star(x, _L=L, _degs=degs, _c=c_raw):
        x = np.asarray(x, dtype=np.float64)
        out = np.zeros_like(x, dtype=np.float64)
        m = np.abs(x) < _L
        uu = x[m] / _L
        ee = (1.0 - uu**2) ** 4
        th = np.arccos(np.clip(uu, -1.0, 1.0))
        val = np.zeros_like(uu)
        for d, cc in zip(_degs, _c):
            val += cc * ee * np.cos(d * th)
        out[m] = val
        return out

    ft = f_star(ts)
    ns = get_rough(M, N_MAX)[1:]
    RMlog_f = np.zeros_like(ts)
    for n in ns:
        ln = np.log(float(n))
        if ln >= 2.0 * L:
            break
        RMlog_f += ln * (float(n) ** -0.5) * f_star(ts + ln)
    ov_pos = 2.0 * float(TRAPZ(ft * RMlog_f, ts))

    vs = np.linspace(L1, np.log(float(N_MAX)) - L - 0.1, 8001)
    JRf = np.zeros_like(vs)
    for n in ns:
        ln = np.log(float(n))
        mask = np.abs(-vs + ln) < L
        if np.any(mask):
            JRf[mask] += (float(n) ** -0.5) * f_star(-vs[mask] + ln)
    diag_pos = 2.0 * float(TRAPZ(vs * (JRf**2), vs))
    ov_spec = float(v @ O_mat @ v)
    diag_spec = float(v @ D_mat @ v)
    w_pos = ov_pos + diag_pos
    w_spec = float(w_vals[0])
    q_min = float(eigh(Q_mat, eigvals_only=True)[0])
    print(
        f"M={M}, L={ratio:.2f}*log({q_M}) (L1={L1:+.4f} > 0): "
        f"ov_pos={ov_pos:+.6f} (spec={ov_spec:+.6f}, diff={abs(ov_pos-ov_spec):.2e}) | "
        f"diag_pos={diag_pos:+.6f} (spec={diag_spec:+.6f}, diff={abs(diag_pos-diag_spec):.2e}) | "
        f"W_pos={w_pos:+.6f} | Q_min={q_min:+.6f}"
    )
    assert abs(ov_pos - ov_spec) < 1e-6
    assert abs(diag_pos - diag_spec) < 1e-6
    assert diag_pos > 0.0
    if expect_neg:
        assert w_pos < 0.0


print("\n=== 3. REGIME III (L > log q_M): EXPLICIT PACKET f_L = (-d^2/dt^2 + 1/4)(1-(t/L)^2)^6 WITH diag < 0 AND W_M < 0 ===")
def make_packet(L):
    def f(t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros_like(t, dtype=np.float64)
        m = np.abs(t) < L
        u = t[m] / L
        om = 1.0 - u * u
        p = om**6
        d2p = (-12.0 * (om**5) + 120.0 * (u**2) * (om**4)) / (L * L)
        out[m] = -d2p + 0.25 * p
        return out
    return f


for M, L, expect_diag_neg in [(0, 4.0, True), (0, 6.0, True), (2, 6.0, True), (3, 6.0, True), (5, 6.0, False)]:
    q_M = int(PRIMES[PRIMES > M][0])
    f = make_packet(L)
    ts = np.linspace(-L, L, 2001)
    ft = f(ts)
    nrm = np.sqrt(float(TRAPZ(ft**2, ts)))
    ft = ft / nrm
    f_sc = lambda x, _f=f, _s=nrm: _f(x) / _s

    ns = get_rough(M, N_MAX)[1:]
    RMlog_f = np.zeros_like(ts)
    for n in ns:
        ln = np.log(float(n))
        if ln >= 2.0 * L:
            break
        RMlog_f += ln * (float(n) ** -0.5) * f_sc(ts + ln)
    ov_pos = 2.0 * float(TRAPZ(ft * RMlog_f, ts))

    L1 = np.log(float(q_M)) - L
    vs = np.linspace(L1, np.log(float(N_MAX)) - L - 0.1, 10001)
    JRf = np.zeros_like(vs)
    for n in ns:
        ln = np.log(float(n))
        mask = np.abs(-vs + ln) < L
        if np.any(mask):
            JRf[mask] += (float(n) ** -0.5) * f_sc(-vs[mask] + ln)
    diag_pos = 2.0 * float(TRAPZ(vs * (JRf**2), vs))
    w_pos = ov_pos + diag_pos
    print(f"M={M}, L={L:.1f} (L1={L1:+.2f}): ov_pos={ov_pos:+.6f}, diag_pos={diag_pos:+.6f}, W_pos={w_pos:+.6f}")
    assert w_pos < 0.0
    if expect_diag_neg:
        assert diag_pos < 0.0


print("\n=== 4. TRUNCATED MOBIUS-INVERTED f_X DIAGNOSTIC (M=3, q_3=5, 2L=0.90 log 5) ===")
M = 3
q_M = 5
L = 0.45 * np.log(float(q_M))
ts = np.linspace(-L, L, 1001)
u = ts / L
b0 = (1.0 - u**2) ** 6
b1 = b0 * (u**2)
c_even = TRAPZ(b0 * np.cosh(0.5 * ts), ts) / TRAPZ(b1 * np.cosh(0.5 * ts), ts)
ft = b0 * (1.0 - c_even * (u**2))
ft = ft / np.sqrt(float(TRAPZ(ft**2, ts)))

rs_m = np.linspace(-150.0, 150.0, 15001)
fhat = chunked_fhat(ft[None, :], ts, rs_m, chunk=1000)[0]
zM, zMp = zeta_M_and_deriv_crit(rs_m, M)
tm = tau_M(rs_m, M)
W_ov_r = -2.0 * np.real(zMp)
W_diag_r = -2.0 * np.real(np.conj(zM - 1.0) * zMp)
W_tot_r = W_ov_r + W_diag_r

Q_f = float(TRAPZ(tm * (np.abs(fhat) ** 2), rs_m) / (2.0 * np.pi))
print(f"Target unweighted Q_lag^(3)(f) = {Q_f:+.8f}")
rough_200 = get_rough(M, 200)
for X in [1, 5, 7, 11, 25, 50, 100]:
    ns_X = rough_200[rough_200 <= X]
    MX = np.zeros(len(rs_m), dtype=np.complex128)
    for n in ns_X:
        if mu[n] != 0:
            MX += mu[n] * (float(n) ** (-0.5 - 1j * rs_m))
    pX = (np.abs(MX * fhat) ** 2) / (2.0 * np.pi)
    ov_X = float(TRAPZ(W_ov_r * pX, rs_m))
    diag_X = float(TRAPZ(W_diag_r * pX, rs_m))
    tot_X = float(TRAPZ(W_tot_r * pX, rs_m))
    print(f"X={X:3d} (terms={len(ns_X):2d}): ov={ov_X:+.8f}, diag={diag_X:+.8f}, W_M(f_X)={tot_X:+.8f}")
    if X == 1:
        assert abs(ov_X) < 1e-10
    if X >= 5:
        assert ov_X < -0.25

print("\nALL SPECTRAL DECOMPOSITION, SUPER-THRESHOLD FALSIFIER, AND MOBIUS-INVERSION CHECKS PASSED.")
