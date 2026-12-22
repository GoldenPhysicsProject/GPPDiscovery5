#!/usr/bin/env python3
"""
Exact verification of:
  Theorem 1 (Exact Finite-Sum Pointwise von Mangoldt Factorization of J R_M^log f):
      (J R_M^log f)(u) = (Lambda_M^* (J f + J R_M f))(u) = (Lambda_M^* (I + R_M) psi)(u)
    for every u in R, as a finite sum at every point (zero interpolation check to ~1e-14).
  Theorem 2 (Cutoff-Free Unified Lambda_M Form & Middle-Seam Coupling of T_cay + P_Lambda(u_min)):
      T_cay = <J f, Lambda_M (I - R_M) psi^(>)>_{[-L,L]}
              + <(I + R_M) psi^(>), Lambda_M (I - R_M) psi^(>)>_{[L_1, inf)},
      P_Lambda(u_min) = <psi 1_{(u_min,-L)}, Lambda_M^< psi> = <psi 1_{(u_min,-L)}, Lambda_M psi_<>,
      T_cay + P_Lambda(u_min) = S_seam + S_midR + S_gt + S_mm,
    where S_seam = <psi_mid, Lambda_M (I - R_M) psi^(>) + Lambda_M^* (psi 1_{(u_min,-L)})>
    directly couples right-tail and left-tail prime-power shifts across the middle seam [-L, L_1).
  Full-Window Convergence (addressing Turbo audit 3df9615):
    Tracks P_Lambda(u_min), tail_rem(u_min), and T_cay + P_Lambda(u_min) across
    u_min in {-3.5, -5.0, -7.0, -9.0}, plus odd / near-boundary witnesses and the
    support-separated Beurling falsifier B = {3 x 6} + R_3.

Zero zeta zeros, zero explicit formula, zero RH inputs.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RIESZ_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_riesz_mobius_von_mangoldt_left_tail")
)
sys.path.insert(0, RIESZ_DIR)
import verify_riesz_von_mangoldt_tail as rv

vlb = rv.vlb
V = rv.V


def exact_JRM_sum(u_pts, a, func, ns, weight_fn):
    out = np.zeros_like(u_pts, dtype=np.float64)
    for n in ns:
        ln = math.log(n)
        arg = ln - u_pts
        m = np.abs(arg) < a
        if np.any(m):
            out[m] += weight_fn(n) * (n ** -0.5) * func(arg[m], a)
    return out


def test_theorem1_exact_pointwise():
    """Zero-interpolation verification of (J R_M^log f)(u) = (Lam_M^* (Jf + J R_M f))(u)."""
    print("=== THEOREM 1: EXACT POINTWISE FINITE-SUM FACTORIZATION (ZERO INTERPOLATION) ===")
    for M, a in [(2, 0.50), (3, 0.75), (5, 0.90)]:
        p_next = {2: 3, 3: 5, 5: 7}[M]
        L1 = math.log(p_next) - a
        u_pts = np.linspace(L1 + 0.05, 6.0, 200)
        Nmax = int(math.exp(6.0 + a)) + 5
        _, lam, _ = rv.sieve_arith(Nmax)
        ns_rough = vlb.rough_ints(M, Nmax)
        ns_gt1 = ns_rough[ns_rough > 1]
        qs = ns_gt1[lam[ns_gt1] > 0]

        lhs = exact_JRM_sum(u_pts, a, V.f_pn6, ns_gt1, math.log)
        rhs = np.zeros_like(u_pts, dtype=np.float64)
        for q in qs:
            lq = lam[q]
            v = u_pts - math.log(q)
            m_lim = int(math.exp(6.0 + a) / q) + 2
            rhs += (lq * (q ** -0.5)) * exact_JRM_sum(
                v, a, V.f_pn6, ns_rough[ns_rough <= m_lim], lambda m: 1.0
            )
        rel = float(np.linalg.norm(lhs - rhs) / np.linalg.norm(lhs))
        assert rel < 1e-13, f"Theorem 1 failed on M={M}: {rel}"
        print(f"M={M} a={a:.2f} | rel_err((J R_M^log f) - Lam_M^*(Jf + J R_M f)) = {rel:.3e} [PASS]")


def apply_shift_sum(u, arr, ns, weights, mask_out, sign=+1):
    """Evaluate sum_n weights[n] * n^{-1/2} * arr(u + sign * log n) on mask_out."""
    du = u[1] - u[0]
    u0 = u[0]
    Ng = len(u)
    idx = np.where(mask_out)[0]
    u_out = u[idx]
    out = np.zeros(len(idx), dtype=np.float64)
    for n, w in zip(ns, weights):
        pos = (u_out + sign * math.log(n) - u0) / du
        i0 = np.floor(pos).astype(int)
        valid = (i0 >= 0) & (i0 + 1 < Ng)
        if not np.any(valid):
            continue
        frac = pos[valid] - i0[valid]
        out[valid] += (w / math.sqrt(n)) * (
            (1.0 - frac) * arr[i0[valid]] + frac * arr[i0[valid] + 1]
        )
    return idx, out


def f_odd(u, a):
    """Smooth odd witness strictly in V_0(2a): int e^{+/- u/2} f(u) du = 0."""
    m = np.abs(u) < a
    x = np.where(m, u / a, 0.0)
    g1 = np.where(m, x * (1.0 - x * x) ** 4, 0.0)
    g2 = np.where(m, (x ** 3) * (1.0 - x * x) ** 4, 0.0)
    # Enforce int sinh(u/2) (g1 - c g2) du = 0 (cosh integral is 0 by oddness)
    s = np.sinh(0.5 * u[m])
    c = float(np.sum(s * g1[m]) / np.sum(s * g2[m]))
    return g1 - c * g2


def run_seam_and_convergence():
    N = 1 << 17
    U_grid = 48.0
    v_max = 9.5
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid - du, N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    print("\n=== THEOREM 2: MIDDLE-SEAM DECOMPOSITION & FULL-WINDOW CONVERGENCE (u_min -> -9.0) ===")
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None),
        ("M=2 odd", 2, 0.50, f_odd, None),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None),
        ("M=3 cos30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), None),
        ("M=3 pn6 a=.8", 3, 0.80, V.f_pn6, None),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None),
        ("M=5 odd", 5, 0.90, f_odd, None),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3]),
    ]

    for label, M, a, func, bp in cases:
        p_next = {2: 3, 3: 5, 5: 7}[M]
        L = a
        L1 = math.log(p_next) - L
        f_vals = func(u, a)
        Jf = func(-u, a)
        ps = V.primes_up_to(M) if bp is None else bp
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

        Nmax = int(math.exp(max(v_max + L, L1 + 9.0))) + 20
        _, lam, _ = rv.sieve_arith(Nmax)
        ns_rough = vlb.rough_ints(M, Nmax)
        ns_gt1 = ns_rough[ns_rough > 1]
        qs = ns_gt1[lam[ns_gt1] > 0]
        lam_q = lam[qs]

        m_gt = (u >= L1) & (u <= v_max)
        m_mid = (u >= -L) & (u < L1)
        psi_gt = np.where(m_gt, psi, 0.0)
        psi_mid = np.where(m_mid, psi, 0.0)

        ns_rhs = ns_gt1[ns_gt1 <= int(math.exp(v_max + L)) + 2]
        JRM_f, JRMlog_f = vlb.build_rough_rhs(u, a, func, ns_rhs, v_max)
        ns_gt_shift = ns_gt1[ns_gt1 <= int(math.exp(v_max - L1)) + 2]
        idx_gt, K_gt = apply_shift_sum(u, psi_gt, ns_gt_shift, np.ones(len(ns_gt_shift)), m_gt, sign=+1)
        cay_vec_full = np.zeros_like(u)
        cay_vec_full[idx_gt] = psi[idx_gt] - K_gt  # (I - R_M) psi^(>) on [L_1, v_max]
        T_cay = float(np.sum(JRMlog_f[idx_gt] * cay_vec_full[idx_gt]) * du)

        # Compute Lam_M (I - R_M) psi^(>) on [-L, L_1) and [L_1, v_max]
        q_mid_mask = qs <= int(math.exp(v_max + L)) + 2
        idx_mid, lam_cay_on_mid = apply_shift_sum(
            u, cay_vec_full, qs[q_mid_mask], lam_q[q_mid_mask], m_mid, sign=+1
        )
        q_gt_mask = qs <= int(math.exp(v_max - L1)) + 2
        _, lam_cay_on_gt = apply_shift_sum(
            u, cay_vec_full, qs[q_gt_mask], lam_q[q_gt_mask], m_gt, sign=+1
        )
        # R_M psi^(>) on [-L, L_1)
        _, RM_gt_on_mid = apply_shift_sum(
            u, psi_gt, ns_rhs, np.ones(len(ns_rhs)), m_mid, sign=+1
        )
        # Verify Jf = psi_mid + R_M psi^(>) on [-L, L_1)
        rel_mid_eq = float(
            np.linalg.norm(Jf[idx_mid] - (psi[idx_mid] + RM_gt_on_mid))
            / max(1e-12, np.linalg.norm(Jf[idx_mid]))
        )

        S_midR = float(np.sum(RM_gt_on_mid * lam_cay_on_mid) * du)
        S_gt = float(np.sum((psi[idx_gt] + K_gt) * lam_cay_on_gt) * du)

        T_minus_full = float(
            np.sum(psi[(u >= -v_max) & (u < -L)] ** 2 * u[(u >= -v_max) & (u < -L)]) * du
        )

        # Full-window convergence at u_min = -3.5, -5.0, -7.0, -9.0 (full table for key smooth/osc; -9.0 for all)
        u_mins = (-3.5, -5.0, -7.0, -9.0) if label in ("M=2 pn6", "M=3 pn6", "M=5 pn6", "M=3 cos30") else (-9.0,)
        for u_min in u_mins:
            m_minus = (u >= u_min) & (u < -L)
            m_lt = (u >= u_min) & (u < L1)
            psi_m_win = np.where(m_minus, psi, 0.0)
            psi_lt = np.where(m_lt, psi, 0.0)
            q_cut = qs <= int(math.exp(L1 - u_min)) + 2

            idx_m, lam_lt = apply_shift_sum(u, psi_lt, qs[q_cut], lam_q[q_cut], m_minus, sign=+1)
            P_Lam = float(np.sum(psi[idx_m] * lam_lt) * du)

            # S_mm = <psi_m, Lam_M psi_m> and Lam_M^* psi_m on [-L, L_1)
            _, lam_mm = apply_shift_sum(u, psi_m_win, qs[q_cut], lam_q[q_cut], m_minus, sign=+1)
            S_mm = float(np.sum(psi[idx_m] * lam_mm) * du)
            _, lamstar_m_on_mid = apply_shift_sum(
                u, psi_m_win, qs[q_cut], lam_q[q_cut], m_mid, sign=-1
            )
            S_seam = float(np.sum(psi[idx_mid] * (lam_cay_on_mid + lamstar_m_on_mid)) * du)

            decomp_sum = S_seam + S_midR + S_gt + S_mm
            rel_decomp = abs(decomp_sum - (T_cay + P_Lam)) / max(1e-12, abs(T_cay) + abs(P_Lam))

            T_m_win = float(np.sum(psi[m_minus] ** 2 * u[m_minus]) * du)
            tail_rem = T_minus_full - T_m_win

            print(
                f"{label:12s} u_min={u_min:4.1f} | rel_mid={rel_mid_eq:.2e} rel_dec={rel_decomp:.2e} | "
                f"T_cay={T_cay:+10.4f} P_Lam={P_Lam:+10.4f} sum={T_cay+P_Lam:+10.4f} rem={tail_rem:+8.4f} | "
                f"seam={S_seam:+9.4f} midR={S_midR:+9.4f} gt={S_gt:+9.4f} mm={S_mm:+8.4f}"
            )

            if bp is None:
                assert rel_mid_eq < 5e-3, f"{label}: mid eq failed: {rel_mid_eq}"
                assert rel_decomp < 1e-4, f"{label}: seam decomp failed: {rel_decomp}"
            else:
                assert rel_mid_eq > 0.3, f"{label}: expected Beurling O(1) failure on mid eq"

    print("ALL VON MANGOLDT FACTORIZATION, SEAM DECOMPOSITION, CONVERGENCE, AND BEURLING CHECKS PASSED.")


def main():
    test_theorem1_exact_pointwise()
    run_seam_and_convergence()


if __name__ == "__main__":
    main()
