#!/usr/bin/env python3
"""
Verification of:
  Theorem 1: Global Self-Adjoint von Mangoldt Wigner-Delay Law & Zero e^{v/2} Moment of g = J(I + R_M)f
  Theorem 2: Exact |zeta_M(1/2 + ir)|^2-Weighted Weil Positivity Identity (M >= 0, even & non-even, zero RH)
  Corollary: Exact Even/Odd Cross-Term Law Re<R_M f, R_M(Uf)> = -2 Re<J R_M f_+, U J R_M f_->
  Falsifiers: Twisted reflection (S_3^{tw} = B_{0.7} S_3) & M=0 one-sided pole-neutrality residue test.

Zero zeta zeros, zero explicit formula, zero RH, zero PNT.
Uses elementary order-4 Euler-Maclaurin summation for zeta(s) on Re(s) = 1/2.
"""
import numpy as np
from scipy.special import loggamma, digamma
from scipy.linalg import eigh
from scipy.interpolate import CubicSpline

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


def get_rough_lambda(M, N):
    lam = np.zeros(N + 1, dtype=float)
    for p in PRIMES:
        if p <= M:
            continue
        pk = int(p)
        lp = np.log(p)
        while pk <= N:
            lam[pk] = lp
            pk *= int(p)
    idx = np.nonzero(lam > 0)[0]
    return idx, lam[idx]


def zeta_em(s_arr, K=64):
    """Elementary order-4 Euler-Maclaurin summation for zeta(s), valid for Re(s) > -7."""
    s = np.asarray(s_arr, dtype=np.complex128)
    ns = np.arange(1, K, dtype=np.float64)[:, None]
    out = np.sum(ns ** (-s[None, :]), axis=0)
    Kf = float(K)
    Km = Kf ** (-s)
    out = out + (Kf ** (1.0 - s)) / (s - 1.0) + 0.5 * Km
    # Bernoulli numbers B_2=1/6, B_4=-1/30, B_6=1/42, B_8=-1/30
    # Term B_{2j}/(2j)! * s(s+1)...(s+2j-2) * K^{-s-(2j-1)}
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


def S_M(r, M):
    z = 0.25 - 0.5j * r
    log_arch = 1j * r * np.log(np.pi) + loggamma(z) - loggamma(np.conj(z))
    S = np.exp(log_arch)
    for p in PRIMES:
        if p > M:
            break
        zm = float(p) ** (-0.5 - 1j * r)
        S = S * (1.0 - zm) / (1.0 - np.conj(zm))
    return S


def tau_M(r, M):
    out = np.real(digamma(0.25 + 0.5j * r)) - np.log(np.pi)
    for p in PRIMES:
        if p > M:
            break
        z = float(p) ** (-0.5 - 1j * r)
        out = out - 2.0 * np.log(float(p)) * np.real(z / (1.0 - z))
    return out


def make_even_pn(a, power=6):
    ts = np.linspace(-a, a, 20001)
    u = ts / a
    b0 = (1.0 - u**2) ** power
    b1 = b0 * (u**2)
    w = np.cosh(0.5 * ts)
    c = np.trapezoid(b0 * w, ts) / np.trapezoid(b1 * w, ts)

    def f(t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros_like(t, dtype=np.complex128)
        m = np.abs(t) < a
        uu = t[m] / a
        out[m] = ((1.0 - uu**2) ** power) * (1.0 - c * uu**2)
        return out

    return f


def make_odd_pn(a, power=6):
    ts = np.linspace(-a, a, 20001)
    u = ts / a
    b0 = ((1.0 - u**2) ** power) * u
    b1 = b0 * (u**2)
    w = np.sinh(0.5 * ts)
    c = np.trapezoid(b0 * w, ts) / np.trapezoid(b1 * w, ts)

    def f(t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros_like(t, dtype=np.complex128)
        m = np.abs(t) < a
        uu = t[m] / a
        out[m] = ((1.0 - uu**2) ** power) * uu * (1.0 - c * uu**2)
        return out

    return f


def make_mixed_complex(a, alpha_odd=0.35 + 0.25j, power=6):
    fe = make_even_pn(a, power=power)
    fo = make_odd_pn(a, power=power)
    return lambda t: fe(t) + alpha_odd * fo(t)


def make_hermitian_even(a, beta=0.4, power=6):
    # J f = conj(f) => even real part + i * odd real part
    fe = make_even_pn(a, power=power)
    fo = make_odd_pn(a, power=power)
    return lambda t: fe(t) + 1j * beta * fo(t)


def make_one_sided_plus(a, power=6):
    # Satisfies f_hat(+i/2) = int f(t) e^{t/2} dt = 0, but f_hat(-i/2) = int f(t) e^{-t/2} dt != 0
    ts = np.linspace(-a, a, 20001)
    u = ts / a
    b0 = (1.0 - u**2) ** power
    b1 = b0 * u
    c = np.trapezoid(b0 * np.exp(0.5 * ts), ts) / np.trapezoid(b1 * np.exp(0.5 * ts), ts)

    def f(t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros_like(t, dtype=np.complex128)
        m = np.abs(t) < a
        uu = t[m] / a
        out[m] = ((1.0 - uu**2) ** power) * (1.0 - c * uu)
        return out

    return f


def eval_JIR(func, v_arr, a, log_ns, inv_sqrt_ns):
    v_arr = np.asarray(v_arr, dtype=np.float64)
    out = np.zeros(len(v_arr), dtype=np.complex128)
    for k, v in enumerate(v_arr):
        lo = np.searchsorted(log_ns, v - a)
        hi = np.searchsorted(log_ns, v + a)
        if hi > lo:
            out[k] = np.sum(inv_sqrt_ns[lo:hi] * func(log_ns[lo:hi] - v))
    return out


print("=== SECTION 1: THEOREM 1 — GLOBAL SELF-ADJOINT VON MANGOLDT LAW & ZERO e^{v/2} MOMENT OF g ===")
U_grid = 48.0
N_fft = 1 << 16
du = 2.0 * U_grid / N_fft
u_grid = -U_grid + du * np.arange(N_fft)
r_grid = 2.0 * np.pi * np.fft.fftfreq(N_fft, d=du)
idx_neg = (-np.arange(N_fft)) % N_fft

thm1_cases = [
    ("M=0 pn6", 0, 0.30, make_even_pn(0.30)),
    ("M=2 pn6", 2, 0.50, make_even_pn(0.50)),
    ("M=3 pn6", 3, 0.75, make_even_pn(0.75)),
    ("M=3 mixed_C", 3, 0.75, make_mixed_complex(0.75)),
    ("M=5 pn6", 5, 0.90, make_even_pn(0.90)),
]

for label, M, a, f in thm1_cases:
    ns_M = get_rough(M, N_MAX)
    log_ns = np.log(ns_M)
    inv_sqrt_ns = ns_M ** (-0.5)
    d_idx, lam_d = get_rough_lambda(M, N_MAX)
    log_d = np.log(d_idx)
    w_d = lam_d * (d_idx ** (-0.5))
    V_safe = np.log(N_MAX) - a - 0.15

    # Zero e^{v/2} moment of g
    vs_m = np.linspace(-a, V_safe, 16001)
    g_m = eval_JIR(f, vs_m, a, log_ns, inv_sqrt_ns)
    mom_g = np.trapezoid(np.exp(0.5 * vs_m) * g_m, vs_m)

    # FFT for psi and J_M(Uf)
    f_u = f(u_grid)
    Uf_u = u_grid * f_u
    f_hat = np.fft.fft(np.fft.ifftshift(f_u)) * du
    Uf_hat = np.fft.fft(np.fft.ifftshift(Uf_u)) * du
    SM = S_M(r_grid, M)
    psi_u = np.fft.fftshift(np.fft.ifft(SM * f_hat[idx_neg]) / du)
    JMUf_u = np.fft.fftshift(np.fft.ifft(SM * Uf_hat[idx_neg]) / du)

    delta_M = float(np.prod([1.0 - 1.0 / p for p in PRIMES if p <= M])) if M >= 2 else 1.0
    ts_q = np.linspace(-a, a, 16001)
    Uf_hat_p = np.trapezoid(ts_q * f(ts_q) * np.exp(0.5 * ts_q), ts_q)
    pred_res = -delta_M * Uf_hat_p

    cs_upsi_r = CubicSpline(u_grid, np.real(u_grid * psi_u))
    cs_upsi_i = CubicSpline(u_grid, np.imag(u_grid * psi_u))
    cs_jm_r = CubicSpline(u_grid, np.real(JMUf_u))
    cs_jm_i = CubicSpline(u_grid, np.imag(JMUf_u))
    test_us = np.array([-2.0, -1.0, -0.2, 0.4, 1.2, 2.2, 3.0])
    max_rel_id1 = 0.0
    max_rel_res = 0.0
    for ut in test_us:
        m_lhs = ut + log_ns <= V_safe
        pts = ut + log_ns[m_lhs]
        lhs1 = np.sum(inv_sqrt_ns[m_lhs] * (cs_upsi_r(pts) + 1j * cs_upsi_i(pts)))
        lhs2 = eval_JIR(lambda t: t * f(t), [ut], a, log_ns, inv_sqrt_ns)[0]
        lhs = lhs1 + lhs2
        m_fwd = (ut + log_d >= -a) & (ut + log_d <= V_safe)
        m_adj = ut - log_d >= -a
        rhs = (np.sum(w_d[m_fwd] * eval_JIR(f, ut + log_d[m_fwd], a, log_ns, inv_sqrt_ns)) if np.any(m_fwd) else 0.0) + (
            np.sum(w_d[m_adj] * eval_JIR(f, ut - log_d[m_adj], a, log_ns, inv_sqrt_ns)) if np.any(m_adj) else 0.0
        )
        rel1 = abs(lhs - rhs) / max(1e-12, abs(lhs) + abs(rhs))
        max_rel_id1 = max(max_rel_id1, rel1)

        lhs_j = np.sum(inv_sqrt_ns[m_lhs] * (cs_jm_r(pts) + 1j * cs_jm_i(pts)))
        res_est = (lhs_j - lhs2) * np.exp(-0.5 * ut)
        rel_r = abs(res_est - pred_res) / max(1e-12, abs(pred_res))
        max_rel_res = max(max_rel_res, rel_r)

    print(
        f"  {label:12s} | |int e^(v/2)g|={abs(mom_g):.2e} | max_rel_id1={max_rel_id1:.2e} | "
        f"pred_res={pred_res.real:+.6f}{pred_res.imag:+.6f}j, max_rel_res={max_rel_res:.2e}"
    )
    assert abs(mom_g) < 1e-10
    assert max_rel_id1 < 1e-4
    assert max_rel_res < 1e-3

print("\n=== SECTION 2: THEOREM 2 — EXACT |zeta_M(1/2+ir)|^2-WEIGHTED WEIL POSITIVITY & CROSS-TERM COROLLARY ===")
thm2_cases = [
    ("M=0 pn6", 0, 0.30, make_even_pn(0.30)),
    ("M=0 mixed_C", 0, 0.30, make_mixed_complex(0.30)),
    ("M=2 pn6", 2, 0.50, make_even_pn(0.50)),
    ("M=3 pn6", 3, 0.75, make_even_pn(0.75)),
    ("M=3 herm_C", 3, 0.75, make_hermitian_even(0.75)),
    ("M=3 mixed_C", 3, 0.75, make_mixed_complex(0.75)),
    ("M=5 pn6", 5, 0.90, make_even_pn(0.90)),
    ("M=5 mixed_C", 5, 0.90, make_mixed_complex(0.90)),
]

for label, M, a, f in thm2_cases:
    ns_M = get_rough(M, N_MAX)
    ns_gt1 = ns_M[1:]
    log_ns = np.log(ns_gt1)
    inv_sqrt_ns = ns_gt1 ** (-0.5)
    p_next = int(PRIMES[np.searchsorted(PRIMES, M, side="right")])
    L1 = np.log(p_next) - a
    V_safe = np.log(N_MAX) - a - 0.15

    # Split f = f_+ + f_- where f_+(t) = (f(t) + conj(f(-t)))/2, f_-(t) = (f(t) - conj(f(-t)))/2
    fp = lambda t: 0.5 * (f(t) + np.conj(f(-t)))
    fm = lambda t: 0.5 * (f(t) - np.conj(f(-t)))

    vs = np.linspace(L1, V_safe, 8001)
    JRf = eval_JIR(f, vs, a, log_ns, inv_sqrt_ns)
    JRUf = eval_JIR(lambda t: t * f(t), vs, a, log_ns, inv_sqrt_ns)
    JRfp = eval_JIR(fp, vs, a, log_ns, inv_sqrt_ns)
    JRfm = eval_JIR(fm, vs, a, log_ns, inv_sqrt_ns)

    phys_U = float(np.trapezoid(vs * (np.abs(JRf) ** 2), vs))
    phys_cross = float(np.real(np.trapezoid(np.conj(JRf) * JRUf, vs)))
    rhs_total = 2.0 * phys_U + 2.0 * phys_cross

    phys_U_p = float(np.trapezoid(vs * (np.abs(JRfp) ** 2), vs))
    phys_U_m = float(np.trapezoid(vs * (np.abs(JRfm) ** 2), vs))
    rhs_split = 2.0 * (phys_U_p + phys_U_m)
    lower_bnd = 2.0 * L1 * float(np.trapezoid(np.abs(JRfp) ** 2 + np.abs(JRfm) ** 2, vs))

    # Corollary check: Re<R_M f, R_M(Uf)> == -2 Re<J R_M f_+, U J R_M f_->
    cor_rhs = -2.0 * float(np.real(np.trapezoid(vs * np.conj(JRfp) * JRfm, vs)))
    cor_err = abs(phys_cross - cor_rhs)

    # Spectral LHS via elementary Euler-Maclaurin zeta_M
    rs = np.linspace(-140.0, 140.0, 5601)
    ts = np.linspace(-a, a, 2001)
    ft = f(ts)
    # f_hat(-r) = int f(t) e^{+irt} dt
    exp_irt = np.exp(1j * np.outer(rs, ts))
    fhat_neg = np.trapezoid(exp_irt * ft[None, :], ts, axis=1)
    zm = zeta_M_crit(rs, M)
    tm = tau_M(rs, M)
    lhs_spec = float(np.trapezoid((np.abs(zm) ** 2) * tm * (np.abs(fhat_neg) ** 2), rs) / (2.0 * np.pi))

    rel_spec = abs(lhs_spec - rhs_total) / abs(rhs_total)
    rel_split = abs(rhs_total - rhs_split) / abs(rhs_total)
    print(
        f"  {label:12s} | LHS_spec={lhs_spec:+.8f} RHS={rhs_total:+.8f} (rel={rel_spec:.2e}) | "
        f"split_rel={rel_split:.2e} | cor_err={cor_err:.2e} | >=2L1||R||^2={lower_bnd:+.6f}"
    )
    assert rel_spec < 1e-8
    assert rel_split < 1e-12
    assert cor_err < 1e-12
    assert lhs_spec >= lower_bnd - 1e-10

print("\n=== SECTION 3: FALSIFIERS (TWISTED REFLECTION & M=0 ONE-SIDED RESIDUE) ===")
# Falsifier 1: Twisted reflection S_3^{tw}(r) = B_{0.7}(r) S_3(r) with B_b(r) = (r - ib)/(r + ib)
M = 3
a = 0.75
f = make_even_pn(a)
rs = np.linspace(-140.0, 140.0, 5601)
ts = np.linspace(-a, a, 2001)
ft = f(ts)
fhat_neg = np.trapezoid(np.exp(1j * np.outer(rs, ts)) * ft[None, :], ts, axis=1)
zm = zeta_M_crit(rs, M)
b_tw = 0.7
# +i B_b'(r)/B_b(r) = -2b / (r^2 + b^2)
tau_tw = tau_M(rs, M) - 2.0 * b_tw / (rs**2 + b_tw**2)
lhs_tw = float(np.trapezoid((np.abs(zm) ** 2) * tau_tw * (np.abs(fhat_neg) ** 2), rs) / (2.0 * np.pi))
ns_3 = get_rough(3, N_MAX)[1:]
vs3 = np.linspace(np.log(5.0) - a, np.log(N_MAX) - a - 0.15, 6001)
JRf3 = eval_JIR(f, vs3, a, np.log(ns_3), ns_3 ** (-0.5))
rhs_3 = 2.0 * float(np.trapezoid(vs3 * (np.abs(JRf3) ** 2), vs3))
print(f"  Twisted B_0.7 S_3: LHS_tw={lhs_tw:+.8f} vs RHS_phys={rhs_3:+.8f} | rel_break={abs(lhs_tw-rhs_3)/abs(rhs_3):.3f} (O(1) failure!)")
assert abs(lhs_tw - rhs_3) / abs(rhs_3) > 0.05

# Falsifier 2: One-sided pole-neutrality f_hat(+i/2) = 0, f_hat(-i/2) != 0 at M=0 vs M=3
for M_test, a_test in [(0, 0.30), (3, 0.75)]:
    f1 = make_one_sided_plus(a_test)
    ns_t = get_rough(M_test, N_MAX)[1:]
    p_next = int(PRIMES[np.searchsorted(PRIMES, M_test, side="right")])
    L1_t = np.log(p_next) - a_test
    vs_t = np.linspace(L1_t, np.log(N_MAX) - a_test - 0.15, 8001)
    JRf_t = eval_JIR(f1, vs_t, a_test, np.log(ns_t), ns_t ** (-0.5))
    JRUf_t = eval_JIR(lambda t: t * f1(t), vs_t, a_test, np.log(ns_t), ns_t ** (-0.5))
    rhs_t = 2.0 * float(np.trapezoid(vs_t * (np.abs(JRf_t) ** 2), vs_t) + np.real(np.trapezoid(np.conj(JRf_t) * JRUf_t, vs_t)))

    ts_t = np.linspace(-a_test, a_test, 2001)
    ft_t = f1(ts_t)
    fhat_neg_t = np.trapezoid(np.exp(1j * np.outer(rs, ts_t)) * ft_t[None, :], ts_t, axis=1)
    zm_t = zeta_M_crit(rs, M_test)
    tm_t = tau_M(rs, M_test)
    lhs_t = float(np.trapezoid((np.abs(zm_t) ** 2) * tm_t * (np.abs(fhat_neg_t) ** 2), rs) / (2.0 * np.pi))

    # Exact residue at z = -i/2 for <g, Lambda_M^* g>:
    # 2 Re [ +i Res_{z=-i/2} zeta_M(1/2 - iz) f_bar_hat(z) (-zeta_M'(1/2 + iz) f_hat(-z)) ]
    # At M=0: zeta(0) = -1/2; -zeta'(1+w) = 1/w^2; f_hat(i/2 - w) = -w f_hat'(i/2) = i w Uf_hat(+i/2)
    # Wait: f_hat(-z) at z = -i/2 + w is f_hat(i/2 - w) = int f(t) e^{(1/2 + iw)t} dt = i w Uf_hat(+i/2)
    # and -zeta'(1/2 + iz) = -zeta'(1 + iw) = 1/(iw)^2 = -1/w^2 => product = -i Uf_hat(+i/2) / w
    # Multiply by +i * zeta_M(0) * conj(f_hat(-i/2)): +zeta_M(0) * conj(f_hat(-i/2)) * Uf_hat(+i/2)
    # Taking 2 Re gives 2 * zeta_M(0) * Re[conj(f_hat(-i/2)) * Uf_hat(+i/2)]!
    f_hat_m = np.trapezoid(ft_t * np.exp(-0.5 * ts_t), ts_t)
    Uf_hat_p = np.trapezoid(ts_t * ft_t * np.exp(0.5 * ts_t), ts_t)
    zetaM_0 = -0.5 if M_test == 0 else 0.0
    pred_gap = 2.0 * zetaM_0 * float(np.real(np.conj(f_hat_m) * Uf_hat_p))
    # Note: phys = spec + res => spec - phys = -res
    print(
        f"  One-sided M={M_test}: LHS_spec={lhs_t:+.8f}, RHS_phys={rhs_t:+.8f}, "
        f"RHS-LHS={rhs_t-lhs_t:+.8f}, pred_res={pred_gap:+.8f} (err={abs((rhs_t-lhs_t)-pred_gap):.2e})"
    )
    assert abs((rhs_t - lhs_t) - pred_gap) < 1e-6

print("\nALL THEOREM 1, THEOREM 2, COROLLARY, AND FALSIFIER CHECKS PASSED.")
