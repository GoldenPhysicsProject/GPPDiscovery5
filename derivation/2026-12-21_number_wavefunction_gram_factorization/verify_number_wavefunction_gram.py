#!/usr/bin/env python3
"""
Verification of:
  - Theorem 1: Exact number-wavefunction Gram & anticommutator identities on
    l^2(N_M ∩ [2, N]) and in the N -> inf limit:
      ||R_M^(N) f||^2 = <1_N, G(f) 1_N>,
      <J R_M^(N) f, U J R_M^(N) f> = <1_N, 1/2 {H_num, G(f)} 1_N> - Re<R_M^(N) f, R_M^(N)(U f)>,
      <J R_M f, U J R_M f> = Re<J R_M^{log} f, J R_M f> - Re<R_M f, R_M(U f)>,
    with even-witness vanishing Re<R_M f, R_M(U f)> = 0 and indefinite sign of
    the double-commutator defect 1/2 <1_N, [H_num^{1/2}, [H_num^{1/2}, G(f)]] 1_N>.
  - Theorem 2: Exact Cayley-log form of the L_1 rough-tail balance identity:
      Q_lag^(M)(f) = T_- + T_mid + T_K + T_cay + Re<R_M f, R_M(U f)>,
    plus the in-regime negative finding T_- + T_cay < 0 on M=3, a=0.75, f_pn6
    (showing T_K is strictly required for Q_lag^(3) > 0) and the support-separated
    Beurling falsifier B = {3 x 6} + R_3 at a = 0.75 (U_grid = 80.0).

Zero zeta zeros, zero explicit formula, zero RH inputs.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PREV_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_l1_rough_tail_balance_identities")
)
sys.path.insert(0, PREV_DIR)
import verify_l1_rough_tail_balance as vlb

V = vlb.V


def verify_finite_N_gram(label, M, a, func, N_cut=60):
    """Direct matrix check of G(f), 1/2{H_num, G(f)}, and H_num^{1/2} G H_num^{1/2} on l^2(N_M ∩ [2, N_cut])."""
    ns = vlb.rough_ints(M, N_cut)
    ns_gt1 = ns[ns > 1]
    ln = np.log(ns_gt1)
    inv_sqrt = 1.0 / np.sqrt(ns_gt1)

    # Fine grid covering all shifts up to log(N_cut) + a
    u_hi = math.log(N_cut) + a + 0.5
    u_lo = -a - 0.5
    n_pts = 40001
    u = np.linspace(u_lo, u_hi, n_pts)
    du = u[1] - u[0]

    # Build shifted wavefunctions J T_{n,1/2} f(u) = n^{-1/2} f(log n - u)
    K = len(ns_gt1)
    B = np.zeros((K, n_pts))
    for i, (l_i, w_i) in enumerate(zip(ln, inv_sqrt)):
        B[i] = w_i * func(l_i - u, a)

    # Exact Gram matrix G_{n,m} = <J T_n f, J T_m f> = <T_n f, T_m f>
    G = (B @ B.T) * du
    # Verify PSD (min eigenvalue >= -1e-12)
    min_eig = float(np.min(np.linalg.eigvalsh(G)))
    assert min_eig >= -1e-10, f"{label}: Gram matrix not PSD: min_eig={min_eig}"

    # Direct J R_M^(N) f and J R_M^(N)(U f)
    JR_N = np.sum(B, axis=0)
    B_Uf = np.zeros((K, n_pts))
    for i, (l_i, w_i) in enumerate(zip(ln, inv_sqrt)):
        x = l_i - u
        B_Uf[i] = w_i * x * func(x, a)
    JRU_N = np.sum(B_Uf, axis=0)

    norm2_direct = float(np.sum(JR_N**2) * du)
    norm2_gram = float(np.sum(G))
    rel_norm = abs(norm2_direct - norm2_gram) / max(1e-12, norm2_direct)

    U_direct = float(np.sum(u * JR_N**2) * du)
    H_half = np.sqrt(ln)
    anticomm = 0.5 * (ln[:, None] + ln[None, :]) * G
    psd_mat = (H_half[:, None] * H_half[None, :]) * G
    odd_corr = float(np.sum(JR_N * JRU_N) * du)
    U_gram = float(np.sum(anticomm)) - odd_corr
    rel_U = abs(U_direct - U_gram) / max(1e-12, abs(U_direct))

    E_ac = float(np.sum(anticomm))
    E_psd = float(np.sum(psd_mat))
    comm_defect = E_ac - E_psd
    assert rel_norm < 1e-12, f"{label}: finite-N Gram norm failed: {rel_norm}"
    assert rel_U < 1e-12, f"{label}: finite-N Gram U-moment failed: {rel_U}"
    print(
        f"FINITE-N GRAM {label:12s} (K={K:2d}) | min_eig={min_eig:+.2e} | "
        f"rel_norm={rel_norm:.2e} rel_U={rel_U:.2e} | odd={odd_corr:+.2e} | "
        f"E_ac={E_ac:+.4f} E_psd={E_psd:+.4f} comm_def={comm_defect:+.4f}"
    )
    return comm_defect


def analyze_cayley_case(label, M, a, func, beurling_primes=None, N=1 << 16, U_grid=18.0, v_max=10.5):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    assert 2.0 * L < math.log(p_next)
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid - du, N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    f_vals = func(u, a)
    ps = V.primes_up_to(M) if beurling_primes is None else beurling_primes
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

    ns = vlb.rough_ints(M, int(math.exp(v_max + L)) + 5)
    ns_gt1 = ns[ns > 1]
    JRM_f, JRMlog_f = vlb.build_rough_rhs(u, a, func, ns_gt1, v_max)
    JRM_Uf, _ = vlb.build_rough_rhs(u, a, lambda x, aa: x * func(x, aa), ns_gt1, v_max)

    mask_v = (u >= -v_max) & (u <= v_max)
    lhs_U = float(np.sum(u[mask_v] * JRM_f[mask_v] ** 2) * du)
    term_log = float(np.sum(JRMlog_f[mask_v] * JRM_f[mask_v]) * du)
    term_odd = float(np.sum(JRM_f[mask_v] * JRM_Uf[mask_v]) * du)
    rel_U = abs(lhs_U - (term_log - term_odd)) / max(1e-12, abs(lhs_U))

    psi_minus = np.where((u >= -v_max) & (u < -L), psi, 0.0)
    psi_gt = np.where((u >= L1) & (u <= v_max), psi, 0.0)

    # Direct R_M psi^(>) on [-L, v_max]
    R_psi_gt = np.zeros_like(u)
    log_ns = np.log(ns_gt1)
    inv_sqrt = 1.0 / np.sqrt(ns_gt1)
    idx_base = np.where((u >= -L) & (u <= v_max))[0]
    u_base = u[idx_base]
    u0 = u[0]
    for ln_i, w_i in zip(log_ns, inv_sqrt):
        if -L + ln_i > v_max:
            break
        pos = (u_base + ln_i - u0) / du
        i0 = np.floor(pos).astype(int)
        frac = pos - i0
        valid = (i0 >= 0) & (i0 + 1 < N) & ((u_base + ln_i) <= v_max)
        if np.any(valid):
            R_psi_gt[idx_base[valid]] += w_i * (
                (1.0 - frac[valid]) * psi_gt[i0[valid]]
                + frac[valid] * psi_gt[i0[valid] + 1]
            )

    P_mid_R = np.where((u >= -L) & (u < L1), R_psi_gt, 0.0)
    K_psi = np.where((u >= L1) & (u <= v_max), R_psi_gt, 0.0)

    Q_lag = float(np.sum(u * (f_vals**2 + psi**2)) * du)
    Q_lag_v = float(np.sum(u[mask_v] * (f_vals[mask_v] ** 2 + psi[mask_v] ** 2)) * du)
    T_minus = float(np.sum(u * psi_minus**2) * du)
    T_mid = float(np.sum(u * P_mid_R**2) * du)
    T_K = float(np.sum(u * K_psi**2) * du)
    T_cay = float(np.sum(JRMlog_f[mask_v] * (psi_gt[mask_v] - K_psi[mask_v])) * du)
    Q_rec = T_minus + T_mid + T_K + T_cay + term_odd
    rel_Q = abs(Q_lag_v - Q_rec) / max(1e-12, abs(Q_lag_v) + abs(lhs_U))

    print(
        f"CAYLEY {label:14s} | rel_U={rel_U:.2e} odd={term_odd:+.2e} | "
        f"Q={Q_lag:+10.4f} rec={rel_Q:.2e} | T-={T_minus:+9.4f} "
        f"Tmid={T_mid:+8.4f} TK={T_K:+9.4f} Tcay={T_cay:+10.4f} | T-+Tcay={T_minus+T_cay:+9.4f}"
    )

    assert rel_U < 1e-14, f"{label}: exact U-moment identity failed: {rel_U}"
    if beurling_primes is None:
        assert rel_Q < 1e-3, f"{label}: Cayley-log balance failed: {rel_Q}"
    else:
        assert Q_lag < -15.0, f"{label}: expected negative Beurling Q_lag, got {Q_lag}"
        assert rel_Q > 0.5, f"{label}: expected O(1) Cayley-log failure on Beurling, got {rel_Q}"
        assert Q_rec < -30.0, f"{label}: expected negative Cayley RHS on Beurling, got {Q_rec}"
    return Q_lag, T_minus, T_mid, T_K, T_cay


def main():
    print("=== 1. FINITE-N NUMBER-WAVEFUNCTION GRAM & DOUBLE-COMMUTATOR CHECKS ===")
    d1 = verify_finite_N_gram("M=2 pn6", 2, 0.50, V.f_pn6, N_cut=60)
    d2 = verify_finite_N_gram("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, N_cut=60)
    d3 = verify_finite_N_gram("M=3 pn6", 3, 0.75, V.f_pn6, N_cut=60)
    d4 = verify_finite_N_gram("M=3 cos w=30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), N_cut=60)
    assert d1 < 0.0 and d4 > 0.0, f"Expected indefinite double-commutator sign: d1={d1}, d4={d4}"
    print("  [PASS] Finite-N Gram PSD, exact anticommutator U-moment (<1e-12), and indefinite double-commutator sign verified.\n")

    print("=== 2. EXACT CAYLEY-LOG DECOMPOSITION (7 REAL-PRIME WITNESSES + BEURLING FALSIFIER) ===")
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=2 cos w=60", 2, 0.50, lambda u, a: V.f_cos_pn(u, a, 60.0), None, 1 << 16, 18.0, 10.5),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=3 cos w=30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), None, 1 << 16, 18.0, 10.5),
        ("M=3 mixed", 3, 0.75, vlb.f_mixed_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3], 1 << 18, 48.0, 10.5),
    ]
    res_m3 = None
    for c in cases:
        out = analyze_cayley_case(*c)
        if c[0] == "M=3 pn6":
            res_m3 = out
    # Confirm negative structural finding on M=3 pn6: T_- + T_cay < 0 while Q_lag > 0 via T_K
    Q3, Tm3, Tmid3, TK3, Tcay3 = res_m3
    assert Tm3 + Tcay3 < 0.0 and Q3 > 0.0 and TK3 > 0.0
    print(
        f"\n  [PASS] Negative structural finding verified on M=3 pn6: "
        f"T_- + T_cay = {Tm3 + Tcay3:+.4f} < 0, rescued to Q_lag = {Q3:+.4f} > 0 by T_K + T_mid = {TK3 + Tmid3:+.4f}."
    )
    print("ALL CHECKS AND FALSIFIERS PASSED.")


if __name__ == "__main__":
    main()
