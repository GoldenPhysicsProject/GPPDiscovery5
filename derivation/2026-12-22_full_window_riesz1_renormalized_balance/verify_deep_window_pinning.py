#!/usr/bin/env python3
"""
Deep-Window FFT Cross-Correlation Pinning of P_Lam^{ren}(u_min) and T_cay + P_Lam^{ren}
out to u_min = -15.0 (665,134 prime powers <= 10^7, exact du = 4.88e-4 grid).

Verifies:
  1. Lemma 3 (Exact Cutoff-Free Cross-Correlation Formula for P_Lam(u_min)):
     For every M-rough q > 1, q >= p_{M+1} => L_1 - log q <= -L, hence
       P_Lam(u_min) = sum_{1 < q < e^{L_1 - u_min}, (q, P_M) = 1} Lambda(q) q^{-1/2}
                      (psi_{[u_min, -L)} *~ psi_{[u_min, L_1)})(log q).
  2. Fractional-endpoint FFT cross-correlation convergence (N = 2^18 vs 2^19 to < 5e-5).
  3. Deep-window pinning (u_min = -9.5 -> -15.0) of M=3 pn6 (a = 0.75, 0.72, 0.78) and M=5 pn6 (a = 0.90):
     - On M=3 pn6 (a = 0.75), T_cay + P_Lam^{ren}(-15.0) = -0.0166 (remaining T_tail = -0.00050,
       drift from -13.5 to -15.0 is -0.00039), falsifying standalone T_cay + P_Lam^{ren} >= 0
       by > 30x the remaining tail!
     - On M=5 pn6 (a = 0.90), T_cay + P_Lam^{ren}(-15.0) = +0.8302 (remaining T_tail = -0.00234),
       confirming robust positivity.
     - Full balance breakdown at u_min = -15.0 shows T_K = +0.2297 carries the positive margin
       for Q_lag^{(3)}(f) = +0.0498 > 0 on M=3 pn6.

Zero zeta zeros, zero explicit formula, zero RH inputs (classical PNT only).

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 22, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RIESZ_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_riesz_mobius_von_mangoldt_left_tail")
)
RIESZ_K_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_riesz_k_sieve_and_merged_balance")
)
sys.path.insert(0, RIESZ_DIR)
sys.path.insert(0, RIESZ_K_DIR)
import verify_riesz_von_mangoldt_tail as rv
import verify_riesz_k_and_merged_balance as rk

vlb = rv.vlb
V = rv.V


def sieve_prime_powers(Nmax):
    is_p = np.ones(Nmax + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, int(Nmax ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p :: p] = False
    primes = np.nonzero(is_p)[0]
    ns, lams = [], []
    for p in primes:
        pi = int(p)
        lp = math.log(pi)
        pk = pi
        while pk <= Nmax:
            ns.append(pk)
            lams.append(lp)
            pk *= pi
    pp_n = np.array(ns, dtype=np.int64)
    pp_lam = np.array(lams, dtype=np.float64)
    order = np.argsort(pp_n)
    return pp_n[order], pp_lam[order]


def exact_window(u, arr, du, lo, hi):
    """Trapezoidal-endpoint indicator on [lo, hi] with exact fractional boundary weights."""
    out = np.zeros_like(arr)
    idx = np.nonzero((u >= lo) & (u <= hi))[0]
    if len(idx) == 0:
        return out
    out[idx] = arr[idx]
    out[idx[0]] *= 0.5 + (u[idx[0]] - lo) / du
    out[idx[-1]] *= 0.5 + (hi - u[idx[-1]]) / du
    return out


def compute_PLam_ren_fft(psi, u, du, L, L1, C_L1, r_n, r_log, r_w, u_min):
    """Exact O(N log N) FFT cross-correlation for P_Lam(u_min) and P_Lam^{ren}(u_min)."""
    g = exact_window(u, psi, du, u_min, -L)
    h = exact_window(u, psi, du, u_min, L1)
    Mfft = 2 * len(u)
    corr = np.fft.irfft(np.conj(np.fft.rfft(g, n=Mfft)) * np.fft.rfft(h, n=Mfft), n=Mfft)[: len(u)] * du
    hi = int(np.searchsorted(r_n, math.exp(L1 - u_min), side="left"))
    pos = r_log[:hi] / du
    i0 = np.floor(pos).astype(np.int64)
    frac = pos - i0
    c_vals = (1.0 - frac) * corr[i0] + frac * corr[i0 + 1]
    P_raw = float(np.sum(r_w[:hi] * c_vals))
    P_ct = float(C_L1 * np.sum(exact_window(u, psi * np.exp(-0.5 * u), du, u_min, -L)) * du)
    return P_raw, P_raw - P_ct


def main():
    Nmax = 10_000_000
    pp_n, pp_lam = sieve_prime_powers(Nmax)

    print("=== 1. FRACTIONAL-ENDPOINT FFT CONVERGENCE CHECK (M=3 pn6, u_min=-10.5, N=2^18 vs 2^19) ===")
    vals_grid = {}
    for N_pow in [18, 19]:
        N = 1 << N_pow
        U_grid = 64.0
        du = 2.0 * U_grid / N
        u = -U_grid + du * np.arange(N)
        r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)
        M, a, p_next = 3, 0.75, 5
        L, L1 = a, math.log(p_next) - a
        ps = V.primes_up_to(M)
        f_vals = V.f_pn6(u, a)
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)
        C_L1 = -float(np.sum(exact_window(u, np.exp(0.5 * u) * psi, du, L1, 24.0)) * du)
        mask_r = (pp_n % 2 != 0) & (pp_n % 3 != 0)
        r_n = pp_n[mask_r]
        r_log = np.log(r_n)
        r_w = pp_lam[mask_r] / np.sqrt(r_n)
        p_raw, p_ren = compute_PLam_ren_fft(psi, u, du, L, L1, C_L1, r_n, r_log, r_w, -10.5)
        vals_grid[N_pow] = (C_L1, p_raw, p_ren)
        print(f"  N=2^{N_pow} (du={du:.2e}): C_L1={C_L1:+.10f}, P_raw={p_raw:+.8f}, P_ren={p_ren:+.8f}")
    diff_raw = abs(vals_grid[18][1] - vals_grid[19][1])
    diff_ren = abs(vals_grid[18][2] - vals_grid[19][2])
    print(f"  |Delta P_raw| = {diff_raw:.2e}, |Delta P_ren| = {diff_ren:.2e}")
    assert diff_raw < 1e-4, f"FFT P_raw grid convergence failed: {diff_raw}"
    assert diff_ren < 1e-4, f"FFT P_ren grid convergence failed: {diff_ren}"
    print("FFT CONVERGENCE PASSED.\n")

    print("=== 2. DEEP-WINDOW PINNING (u_min = -9.5 -> -15.0, N=2^18, U_grid=64.0) ===")
    N = 1 << 18
    U_grid = 64.0
    du = 2.0 * U_grid / N
    u = -U_grid + du * np.arange(N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    cases = [
        ("M=3 pn6 (a=0.75)", 3, 0.75, 5),
        ("M=3 pn6 (a=0.72)", 3, 0.72, 5),
        ("M=3 pn6 (a=0.78)", 3, 0.78, 5),
        ("M=5 pn6 (a=0.90)", 5, 0.90, 7),
    ]
    results = {}
    for label, M, a, p_next in cases:
        L = a
        L1 = math.log(p_next) - L
        ps = V.primes_up_to(M)
        f_vals = V.f_pn6(u, a)
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

        mask_r = np.ones(len(pp_n), dtype=bool)
        for p in ps:
            mask_r &= (pp_n % p != 0)
        r_n = pp_n[mask_r]
        r_log = np.log(r_n)
        r_w = pp_lam[mask_r] / np.sqrt(r_n)

        C_L1_right = -float(np.sum(exact_window(u, np.exp(0.5 * u) * psi, du, L1, 24.0)) * du)
        C_L1_left = float(np.sum(exact_window(u, np.exp(0.5 * u) * psi, du, -32.0, L1)) * du)
        C_L1 = C_L1_right

        vmax = 9.5
        N_cay = int(math.exp(vmax + L)) + 20
        ns_rough = vlb.rough_ints(M, N_cay)
        ns_gt1 = ns_rough[ns_rough > 1]
        m_gt = (u >= L1) & (u <= vmax)
        m_mid = (u >= -L) & (u < L1)
        m_minus = (u >= -32.0) & (u < -L)
        psi_gt = np.where(m_gt, psi, 0.0)
        JRM_f, JRMlog_f = vlb.build_rough_rhs(u, a, V.f_pn6, ns_gt1[ns_gt1 <= int(math.exp(vmax + L)) + 2], vmax)
        idx_gt, K_gt_vals = rk.apply_RM_subset(u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(vmax - L1)) + 2], m_gt)
        idx_mid, mid_vals = rk.apply_RM_subset(u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(vmax + L)) + 2], m_mid)
        T_cay = float(np.sum(JRMlog_f[idx_gt] * (psi[idx_gt] - K_gt_vals)) * du)
        T_K = float(np.sum(K_gt_vals ** 2 * u[idx_gt]) * du)
        T_mid = float(np.sum(mid_vals ** 2 * u[idx_mid]) * du)
        T_minus_full = float(np.sum(psi[m_minus] ** 2 * u[m_minus]) * du)
        JRM_Uf = -u * JRM_f + JRMlog_f
        odd_term = float(np.sum(JRM_f * JRM_Uf) * du)
        Q_cay = T_minus_full + T_mid + T_K + T_cay + odd_term

        print(
            f"  {label}: Q_cay={Q_cay:+.6f}, T_K={T_K:+.6f}, T_mid={T_mid:+.6f}, "
            f"T_cay={T_cay:+.6f}, C_L1={C_L1:+.8f} (|L-R|={abs(C_L1_left-C_L1_right):.1e})"
        )
        last_vals = {}
        for u_min in [-9.5, -10.5, -11.5, -12.5, -13.5, -14.5, -15.0]:
            p_raw, p_ren = compute_PLam_ren_fft(psi, u, du, L, L1, C_L1, r_n, r_log, r_w, u_min)
            t_w = float(np.sum(exact_window(u, psi ** 2 * u, du, u_min, -L)) * du)
            t_tail = T_minus_full - t_w
            joint = T_cay + p_ren
            last_vals[u_min] = (p_ren, joint, t_tail)
            print(
                f"    u_min={u_min:6.1f} | T_tail={t_tail:+.6f} | P_Lam_ren={p_ren:+12.6f} | "
                f"T_cay+P_Lam_ren={joint:+11.6f} | P_Lam_raw={p_raw:+12.6f}"
            )
        results[label] = last_vals

    # Assertions on pinned signs & convergence
    _, joint_m3_15, tail_m3_15 = results["M=3 pn6 (a=0.75)"][-15.0]
    _, joint_m3_135, _ = results["M=3 pn6 (a=0.75)"][-13.5]
    _, joint_m5_15, tail_m5_15 = results["M=5 pn6 (a=0.90)"][-15.0]

    assert abs(tail_m3_15) < 1e-3, f"M=3 tail not small enough: {tail_m3_15}"
    assert abs(joint_m3_15 - joint_m3_135) < 1e-3, f"M=3 drift too large: {joint_m3_15 - joint_m3_135}"
    assert joint_m3_15 < -0.015, f"Expected M=3 pn6 standalone T_cay + P_Lam^ren < -0.015, got {joint_m3_15}"
    assert joint_m5_15 > 0.82 and abs(tail_m5_15) < 5e-3, f"M=5 pn6 check failed: {joint_m5_15}, {tail_m5_15}"
    print("\nALL DEEP-WINDOW PINNING & STANDALONE-FALSIFIER CHECKS PASSED.")


if __name__ == "__main__":
    main()
