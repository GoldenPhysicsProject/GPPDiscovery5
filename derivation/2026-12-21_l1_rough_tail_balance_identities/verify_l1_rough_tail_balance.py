#!/usr/bin/env python3
"""
Numerical verification of the exact L1 = log(p_{M+1}) - L rough-tail balance
identities (Theorems 1, 2, 3) on D ∩ V_0(2L) for 2L < log(p_{M+1}), plus
falsifiers on (a) the support-separated Beurling set B = {3 x 6} with R_3
and (b) out-of-regime real primes (M = 2, L = 1.50 > (1/2) log 3).

Zero zeta zeros, zero explicit formula, zero RH inputs.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026
"""

import math
import os
import sys
import numpy as np

sys.path.insert(
    0,
    os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "2026-12-21_mobius_left_tail_transfer_and_tcross_falsifier",
    ),
)
import verify_mobius_transfer_and_tcross as V


def rough_ints(M, Nmax):
    ps = V.primes_up_to(M)
    arr = np.arange(1, Nmax + 1, dtype=np.int64)
    mask = np.ones_like(arr, dtype=bool)
    for p in ps:
        mask &= (arr % p != 0)
    return arr[mask]


def f_mixed_pn6(u, a):
    """Non-even C^3 pole-neutral witness in D ∩ V_0(2a)."""
    t = u / a
    m = np.abs(t) < 1.0
    res = V.f_pn6(u, a).copy()
    tm = t[m]
    h = u[m] * (1.0 - tm**2) ** 6
    h2 = (1.0 / a) * tm * (1.0 - tm**2) ** 4 * (156.0 * tm**2 - 36.0)
    res[m] += 0.5 * (h2 - 0.25 * h)
    return res


def compute_JM_beurling(f_vals, beurling_primes, r_grid, du):
    """Compute J_B f = S_B J f for a Beurling prime multiset."""
    f_shifted = np.fft.ifftshift(f_vals)
    f_hat = du * np.fft.fft(f_shifted)
    f_hat_neg = np.empty_like(f_hat)
    f_hat_neg[0] = f_hat[0]
    f_hat_neg[1:] = f_hat[:0:-1]
    SB = V.S_fin(r_grid, beurling_primes) * V.S_arch(r_grid)
    JB_hat = SB * f_hat_neg
    JB_shifted = (1.0 / du) * np.fft.ifft(JB_hat)
    return np.real(np.fft.fftshift(JB_shifted))


def build_rough_rhs(u, a, func, ns_gt1, v_max):
    """Compute (J R_M f)(u) and (J R_M^{log} f)(u) on u <= v_max."""
    L = a
    JRM_f = np.zeros_like(u)
    JRMlog_f = np.zeros_like(u)
    log_ns = np.log(ns_gt1)
    inv_sqrt_ns = 1.0 / np.sqrt(ns_gt1)
    for ln, w in zip(log_ns, inv_sqrt_ns):
        lo = ln - L
        hi = ln + L
        if lo > v_max:
            break
        idx = np.where((u >= lo) & (u <= min(hi, v_max)))[0]
        if len(idx):
            vals = func(-u[idx] + ln, a)
            JRM_f[idx] += w * vals
            JRMlog_f[idx] += (ln * w) * vals
    return JRM_f, JRMlog_f


def run_in_regime_case(label, M, a, func, N=1 << 17, U_grid=18.0, v_max=10.5):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    assert 2.0 * L < math.log(p_next), f"{label}: must satisfy 2L < log p_{{M+1}}"

    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid, N, endpoint=False)
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N, d=du)

    f = func(u, a)
    Jf = func(-u, a)
    psi, _ = V.compute_JM(f, M, r_grid, du)

    Nmax = int(math.exp(v_max + L)) + 5
    ns = rough_ints(M, Nmax)
    ns_gt1 = ns[ns > 1]
    JRM_f, JRMlog_f = build_rough_rhs(u, a, func, ns_gt1, v_max)

    m_neg = (u < -L) & (u > -v_max)
    m_mid = (u >= -L) & (u < L1)
    m_gt = (u >= L1) & (u <= v_max)
    m_all = (u > -v_max) & (u <= v_max)

    # Exact relations on [-L, L1) and [L1, inf):
    # (R_M psi^{(>)})(u) = Jf(u) - psi(u) on [-L, L1), and JRM_f(u) - psi(u) on [L1, inf)
    RM_mid = Jf[m_mid] - psi[m_mid]
    RM_gt = JRM_f[m_gt] - psi[m_gt]

    norm_psi_minus = float(np.sum(psi[m_neg] ** 2) * du)
    norm_RM_pos = float((np.sum(RM_mid**2) + np.sum(RM_gt**2)) * du)
    norm_JRM_f = float(np.sum(JRM_f[m_gt] ** 2) * du)

    Q_lag = float(np.sum(u[m_all] * (f[m_all] ** 2 + psi[m_all] ** 2)) * du)
    Z_tail_mom = float(np.sum(u[m_gt] * JRM_f[m_gt] ** 2) * du)
    U_psi_minus = float(np.sum(u[m_neg] * psi[m_neg] ** 2) * du)
    U_RM_pos = float((np.sum(u[m_mid] * RM_mid**2) + np.sum(u[m_gt] * RM_gt**2)) * du)
    cross_log = float(2.0 * np.sum(JRMlog_f[m_gt] * psi[m_gt]) * du)

    id1_lhs = norm_psi_minus + norm_RM_pos
    id1_rel = abs(id1_lhs - norm_JRM_f) / norm_JRM_f
    id2_lhs = Q_lag + Z_tail_mom
    id2_rhs = U_psi_minus + U_RM_pos + cross_log
    id2_rel = abs(id2_lhs - id2_rhs) / abs(id2_lhs)

    # Non-tautological direct u-space check of Theorem 3 at core midpoint u=0 and dead-zone midpoint
    log_ns = np.log(ns_gt1)
    u_core = 0.0
    ns_c = ns_gt1[u_core + log_ns <= U_grid - 0.5]
    rm_core = float(np.sum((1.0 / np.sqrt(ns_c)) * np.interp(u_core + np.log(ns_c), u, psi)))
    psi_core = float(np.interp(u_core, u, psi))
    jf_core = float(func(np.array([-u_core]), a)[0])
    core_rel = abs((psi_core + rm_core) - jf_core) / max(1.0, abs(jf_core))

    u_dz = 0.5 * (L + L1)
    ns_d = ns_gt1[u_dz + log_ns <= U_grid - 0.5]
    rm_dz = float(np.sum((1.0 / np.sqrt(ns_d)) * np.interp(u_dz + np.log(ns_d), u, psi)))
    psi_dz = float(np.interp(u_dz, u, psi))
    dz_rel = abs(psi_dz + rm_dz) / max(1.0, abs(psi_dz))

    print(
        f"{label:24s} | ID1_rel={id1_rel:.2e} | ID2_rel={id2_rel:.2e} | "
        f"core_rel={core_rel:.2e} | dz_rel={dz_rel:.2e} | "
        f"||psi_-||^2/||R_Mf||^2={norm_psi_minus/norm_JRM_f:.4f} | Q_lag={Q_lag:.4f}"
    )
    assert id1_rel < 5e-4, f"ID1 failed on {label}: {id1_rel}"
    assert id2_rel < 1e-3, f"ID2 failed on {label}: {id2_rel}"
    assert core_rel < 1e-2, f"Core direct u-space lock failed on {label}: {core_rel}"
    assert dz_rel < 5e-2, f"Dead-zone direct u-space lock failed on {label}: {dz_rel}"


def run_beurling_falsifier():
    """Support-separated Beurling falsifier: B = {3 x 6} paired with R_3 at a = 0.75 < (1/2) log 5."""
    M = 3
    a = 0.75
    L = a
    L1 = math.log(5) - L  # > L since 2*0.75 = 1.50 < 1.6094
    assert 2.0 * L < math.log(5)
    N = 1 << 18
    U_grid = 48.0
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid, N, endpoint=False)
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N, d=du)
    dr = r_grid[1] - r_grid[0]

    f = V.f_pn6(u, a)
    B36 = [3, 3, 3, 3, 3, 3]
    psi_B = compute_JM_beurling(f, B36, r_grid, du)
    fhat = du * np.fft.fft(np.fft.ifftshift(f))
    Q_lag_B_spec = float((1.0 / (2.0 * np.pi)) * np.sum((V.rho_bar(r_grid) - V.P_lag_symbol(r_grid, B36)) * (np.abs(fhat) ** 2)) * dr)
    Q_lag_B = float(np.sum(u * psi_B**2) * du)

    v_max = 10.0
    Nmax = int(math.exp(v_max + L)) + 5
    ns = rough_ints(M, Nmax)
    ns_gt1 = ns[ns > 1]
    JRM_f, _ = build_rough_rhs(u, a, V.f_pn6, ns_gt1, v_max)

    # Direct u-space evaluation of R_3 psi_B at dead-zone midpoint
    u_dz = 0.5 * (L + L1)
    log_ns = np.log(ns_gt1)
    ns_d = ns_gt1[u_dz + log_ns <= 16.0]
    rm_dz = float(np.sum((1.0 / np.sqrt(ns_d)) * np.interp(u_dz + np.log(ns_d), u, psi_B)))
    psi_dz = float(np.interp(u_dz, u, psi_B))
    dz_violation = abs(psi_dz + rm_dz)

    # Check Corollary 1 violation: ||psi_B,-||^2 vs ||R_3 f||^2
    m_neg = (u < -L)
    m_gt = (u >= L1) & (u <= v_max)
    norm_psi_minus = float(np.sum(psi_B[m_neg] ** 2) * du)
    norm_R3f = float(np.sum(JRM_f[m_gt] ** 2) * du)
    print(
        f"BEURLING B={{3x6}} a=0.75 | Q_lag^B={Q_lag_B:.6f} (spec={Q_lag_B_spec:.6f}, diff={abs(Q_lag_B-Q_lag_B_spec):.2e}) | "
        f"dead-zone |psi_B+R_3 psi_B|={dz_violation:.4f} (O(1) fail) | "
        f"||psi_B,-||^2={norm_psi_minus:.4f} > ||R_3 f||^2={norm_R3f:.4f} (COROLLARY 1 VIOLATED: ratio={norm_psi_minus/norm_R3f:.3f})"
    )
    assert abs(Q_lag_B - Q_lag_B_spec) < 1e-6 and Q_lag_B < -19.0
    assert dz_violation > 0.5
    assert norm_psi_minus > norm_R3f


def run_out_of_regime_falsifier():
    """Out-of-regime real primes: M = 2, a = 1.50 > (1/2) log 3."""
    M = 2
    a = 1.50
    L = a
    assert 2.0 * L > math.log(3)
    N = 1 << 17
    U_grid = 18.0
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid, N, endpoint=False)
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N, d=du)

    f = V.f_pn6(u, a)
    psi, _ = V.compute_JM(f, M, r_grid, du)
    v_max = 10.0
    Nmax = int(math.exp(v_max + L)) + 5
    ns = rough_ints(M, Nmax)
    ns_gt1 = ns[ns > 1]
    JRM_f, _ = build_rough_rhs(u, a, V.f_pn6, ns_gt1, v_max)

    m_neg = (u < -L) & (u > -v_max)
    m_all = (u > -v_max) & (u <= v_max)
    overlap = float(2.0 * np.sum(f[m_all] * JRM_f[m_all]) * du)
    norm_psi_minus = float(np.sum(psi[m_neg] ** 2) * du)
    norm_R2f = float(np.sum(JRM_f[m_all] ** 2) * du)
    Q_lag = float(np.sum(u[m_all] * (f[m_all] ** 2 + psi[m_all] ** 2)) * du)
    print(
        f"OUT-OF-REGIME M=2 a=1.50 | Q_lag={Q_lag:.4f} (<0) | "
        f"2<f, J R_2 f>={overlap:.4f} (!=0) | ||psi_-||^2={norm_psi_minus:.4f}, ||R_2 f||^2={norm_R2f:.4f}"
    )
    assert Q_lag < -2.0
    assert abs(overlap) > 1e-2



def mobius_sieve(nmax):
    mu = np.ones(nmax + 1, dtype=np.int64)
    is_prime = np.ones(nmax + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, nmax + 1):
        if is_prime[p]:
            mu[p::p] *= -1
            p2 = p * p
            if p2 <= nmax:
                is_prime[p2::p] = False
                mu[p2::p2] = 0
    return mu


def c_M_coeff(N, X, mu):
    """Exact truncated Mobius coefficient c_M(N; X) = sum_{d | N, d < X} mu(d)."""
    s = 0
    # Enumerate divisors of N
    r = int(math.isqrt(N))
    for d in range(1, r + 1):
        if N % d == 0:
            if d < X:
                s += int(mu[d])
            q = N // d
            if q != d and q < X:
                s += int(mu[q])
    return s


def verify_theorem3_explicit_cM():
    """Direct pointwise evaluation of Theorem 3's explicit c_M(N; X) formula at u < -L."""
    print("\n=== DIRECT THEOREM 3 EVALUATION (explicit c_M(N; X) = sum_{d|N, d<X} mu(d)) ===")
    N_grid = 1 << 18
    U_grid = 24.0
    du = 2.0 * U_grid / N_grid
    u = np.linspace(-U_grid, U_grid, N_grid, endpoint=False)
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N_grid, d=du)

    test_cases = [
        ("M=2 pn6 a=0.467", 2, 3, 0.467, V.f_pn6, [-0.80, -1.60, -2.50, -3.40]),
        ("M=3 pn6 a=0.684", 3, 5, 0.684, V.f_pn6, [-1.00, -1.90, -2.90]),
        ("M=5 pn6 a=0.850", 5, 7, 0.850, V.f_pn6, [-1.20, -2.20, -3.10]),
    ]
    v_cut = 8.0
    N_lim = int(math.exp(v_cut + 3.5)) + 10
    mu = mobius_sieve(N_lim)

    for label, M, p_next, a, func, u_pts in test_cases:
        L = a
        L1 = math.log(p_next) - L
        f = func(u, a)
        psi, _ = V.compute_JM(f, M, r_grid, du)
        ns = rough_ints(M, N_lim)

        max_rel = 0.0
        nontriv_counts = set()
        for u0 in u_pts:
            assert u0 < -L
            X = p_next * math.exp(-L - u0)
            # First sum: sum_{d >= 1, gcd(d, P_M) = 1} mu(d) d^{-1/2} f(-u0 - log d)
            # Nonzero only when -L <= -u0 - log d <= L <=> exp(-u0 - L) <= d <= exp(-u0 + L)
            d_lo = max(1, int(math.floor(math.exp(-u0 - L))))
            d_hi = int(math.ceil(math.exp(-u0 + L)))
            d_slice = ns[(ns >= d_lo) & (ns <= d_hi)]
            first_sum = 0.0
            for d in d_slice:
                if mu[d] != 0:
                    first_sum += int(mu[d]) * (float(d) ** -0.5) * float(func(np.array([-u0 - math.log(d)]), a)[0])

            # Second sum: sum_{N >= X, gcd(N, P_M) = 1} c_M(N; X) N^{-1/2} psi(u0 + log N)
            N_max_u = int(math.exp(v_cut - u0))
            N_slice = ns[(ns >= X) & (ns <= N_max_u)]
            second_sum = 0.0
            for Nval in N_slice:
                c = c_M_coeff(int(Nval), X, mu)
                if c != 0:
                    if c < 0 or abs(c) > 1:
                        nontriv_counts.add(c)
                    val_psi = float(np.interp(u0 + math.log(Nval), u, psi))
                    second_sum += c * (float(Nval) ** -0.5) * val_psi
                else:
                    nontriv_counts.add(0)

            lhs = float(np.interp(u0, u, psi))
            rhs = first_sum - second_sum
            rel = abs(lhs - rhs) / max(abs(lhs), 1e-12)
            max_rel = max(max_rel, rel)
            print(
                f"  {label:16s} u={u0:6.2f} X={X:7.2f} | "
                f"psi(u)={lhs:+.6e} rhs={rhs:+.6e} (core={first_sum:+.4e}, tail={second_sum:+.4e}) | rel={rel:.3e}"
            )
            assert rel < 1e-3, f"Theorem 3 mismatch at {label} u={u0}: rel={rel}"
        print(f"  [PASS] {label}: max_rel={max_rel:.3e}, non-1 c_M values exercised={sorted(nontriv_counts)}")


def main():
    print("=== IN-REGIME VERIFICATION (Theorems 1, 2, 3) ===")
    cases = [
        ("M=2 pn6 a=0.467", 2, 0.467, V.f_pn6),
        ("M=2 cos w=60 a=0.467", 2, 0.467, lambda u, a: V.f_cos_pn(u, a, 60.0)),
        ("M=2 mixed a=0.450", 2, 0.450, f_mixed_pn6),
        ("M=3 pn6 a=0.684", 3, 0.684, V.f_pn6),
        ("M=3 cos w=30 a=0.684", 3, 0.684, lambda u, a: V.f_cos_pn(u, a, 30.0)),
        ("M=3 mixed a=0.650", 3, 0.650, f_mixed_pn6),
        ("M=5 pn6 a=0.850", 5, 0.850, V.f_pn6),
    ]
    for c in cases:
        run_in_regime_case(*c)

    verify_theorem3_explicit_cM()

    print("\n=== FALSIFIERS ===")
    run_beurling_falsifier()
    run_out_of_regime_falsifier()
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
