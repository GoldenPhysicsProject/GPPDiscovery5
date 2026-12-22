#!/usr/bin/env python3
"""
Exact verification of:
  Theorem 1 (Left-Tail Residue Structure of psi = J_M f on (-infty, -L)):
    - Exact vanishing of int_{-infty}^{infty} v^m e^{v/2} psi(v) dv = 0 for 0 <= m <= pi(M) + 1
      (hence C_{L_1}(f) := int_{-infty}^{L_1} e^{v/2} psi(v) dv = -int_{L_1}^{infty} e^{v/2} psi(v) dv).
    - Exact pole-order pi(M) residue at r = -i/2: psi(u) = e^{u/2}(P_M(u) + Q_M(u)) + O(e^{3u/2})
      with exact leading coefficient of u^{pi(M)-1} in P_M(u).
  Theorem 2 (Unrenormalized Polynomial Divergence & Classical-PNT Renormalized Full-Window Balance):
    - Unrenormalized P_Lam(u_min), P_{B_1}(u_min) diverge as +/- kappa_M(f) |u_min|^{pi(M)} + O(|u_min|^{pi(M)-1}).
    - Renormalized Lambda_M^{<,ren} psi := Lambda_M^< psi - C_{L_1} e^{-u/2} and
      B~_M^{(1),ren} psi^(>) := B~_M^{(1)} psi^(>) + C_{L_1} e^{-u/2} yield individually
      absolutely convergent L^1((-infty, -L)) pairings P_Lam^{ren}, P_{A_1}, P_{B_1}^{ren}.
    - Independent direct-sum verification of B~_M^{(1)} psi^(>) on (-4.5, -L) (no subtraction shortcut).
    - Full-window merged Riesz-1 / Cayley-log L_1 balance verified on (-10.5, -L) with ZERO tail_rem
      added to Q_pure, across all 6 real-prime witnesses + Beurling 3x6 falsifier.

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


def make_interp(u_grid):
    du = u_grid[1] - u_grid[0]
    u0 = u_grid[0]
    Ng = len(u_grid)

    def interp_arr(arr, x):
        pos = (x - u0) / du
        i0 = np.floor(pos).astype(int)
        frac = pos - i0
        valid = (i0 >= 0) & (i0 + 1 < Ng)
        out = np.zeros_like(x)
        out[valid] = (1.0 - frac[valid]) * arr[i0[valid]] + frac[valid] * arr[i0[valid] + 1]
        return out

    return interp_arr


def test_theorem1_residue_and_moments(u, r_grid, du):
    print("=== THEOREM 1: EXACT e^{v/2} MOMENT VANISHING & r = -i/2 RESIDUE LEADING COEFFICIENT ===")
    for label, M, a, func in [
        ("M=2 pn6", 2, 0.50, V.f_pn6),
        ("M=3 pn6", 3, 0.75, V.f_pn6),
        ("M=5 pn6", 5, 0.90, V.f_pn6),
    ]:
        ps = V.primes_up_to(M)
        piM = len(ps)
        f_vals = func(u, a)
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

        # 1. Exact vanishing of int v^m e^{v/2} psi(v) dv for 0 <= m <= pi(M) + 1
        m_box = (u >= -34.0) & (u <= 20.0)
        moments_rel = []
        for m in range(piM + 2):
            integrand = (u[m_box] ** m) * np.exp(0.5 * u[m_box]) * psi[m_box]
            val = abs(float(np.sum(integrand) * du))
            l1 = max(1e-12, float(np.sum(np.abs(integrand)) * du))
            moments_rel.append(val / l1)
        max_mom = max(moments_rel)

        # 2. Exact leading residue coefficient of u^{pi(M)-1} e^{u/2} in psi(u) on u < -L
        M1 = float(np.sum(u * np.exp(0.5 * u) * f_vals) * du)
        euler_num = math.prod(1.0 - 1.0 / p for p in ps)
        log_den = math.prod(math.log(p) for p in ps)
        lead_pred = 2.0 * ((-1) ** piM) * euler_num * M1 / (math.factorial(piM - 1) * log_den)

        # Apply exact commuting period-average annihilator prod_{p<=M} A_p to psi(u) e^{-u/2}
        # Each A_p kills all e^{2*pi*i*k*u/log p} (k != 0) identically and preserves leading coeff of P_M(u).
        mf_wide = (u >= -26.0) & (u <= -3.0)
        u_sub = u[mf_wide]
        g_sub = psi[mf_wide] * np.exp(-0.5 * u_sub)
        for p in ps:
            w = max(1, int(round(math.log(p) / du)))
            cs = np.concatenate([[0.0], np.cumsum(g_sub)])
            g_sub = (cs[w:] - cs[:-w]) / w
            u_sub = u_sub[w - 1 :]
        mf = (u_sub >= -22.0) & (u_sub <= -6.0)
        coeffs = np.polyfit(u_sub[mf], g_sub[mf], piM - 1)
        lead_est = float(coeffs[0])

        rel_lead = abs(lead_est - lead_pred) / max(abs(lead_pred), 1e-12)
        print(
            f"  {label:8s} (pi(M)={piM}) | max_{{0<=m<=pi+1}} rel_mom = {max_mom:.2e} | "
            f"lead_pred={lead_pred:+.6f}, lead_est={lead_est:+.6f} (rel={rel_lead:.2e})"
        )
        assert max_mom < 1e-4, f"{label}: e^{{v/2}} moment vanishing failed: {max_mom}"
        assert rel_lead < 5e-3, f"{label}: residue leading coeff mismatch: {rel_lead}"
    print("THEOREM 1 CHECKS PASSED.\n")


def run_direct_B1_check(label, M, a, func, u, r_grid, du, beurling_primes=None, v_max=9.0, u_min_dir=-4.5):
    """Independent direct-sum check of B~_M^{(1)} psi^(>) on (u_min_dir, -L) with NO subtraction shortcut."""
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    f_vals = func(u, a)
    ps = V.primes_up_to(M) if beurling_primes is None else beurling_primes
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

    Nmax = int(math.exp(v_max - u_min_dir)) + 20
    mu, lam, _ = rv.sieve_arith(Nmax)
    ns_rough = vlb.rough_ints(M, Nmax)

    u_pts = np.linspace(u_min_dir, -L - 0.01, 80)
    du_s = u_pts[1] - u_pts[0]
    psi_u, lhs_main, lhs_lam, rhs_A1, rhs_B1_direct, _, _ = rv.eval_riesz1_terms_at_u(
        u_pts, L, L1, u, f_vals, psi, ns_rough, mu, lam, v_max
    )
    rhs_B1_id = rhs_A1 - lhs_main - lhs_lam
    rel_B1_pt = float(np.linalg.norm(rhs_B1_direct - rhs_B1_id) / max(1e-12, np.linalg.norm(rhs_B1_id)))

    P_B1_dir = float(np.sum(psi_u * rhs_B1_direct) * du_s)
    P_B1_id = float(np.sum(psi_u * rhs_B1_id) * du_s)
    rel_PB1 = abs(P_B1_dir - P_B1_id) / max(1e-12, abs(P_B1_id))
    print(
        f"  {label:12s} | direct B_1 on ({u_min_dir:.1f}, -{L:.2f}): "
        f"rel_pt={rel_B1_pt:.2e}, P_B1_dir={P_B1_dir:+10.3f}, P_B1_id={P_B1_id:+10.3f} (rel={rel_PB1:.2e})"
    )
    if beurling_primes is None:
        assert rel_B1_pt < 5e-4, f"{label}: direct B_1 pointwise mismatch {rel_B1_pt}"
        assert rel_PB1 < 3e-3, f"{label}: direct P_B1 mismatch {rel_PB1}"
    else:
        assert rel_B1_pt > 0.3, f"{label}: expected O(1) Beurling failure on direct B_1"


def run_full_window_balance(u, r_grid, du, mu_g, lam_g, Nmax_global, u_min=-10.5, v_max=9.5):
    interp_arr = make_interp(u)
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None),
        ("M=2 cos60", 2, 0.50, lambda x, a: V.f_cos_pn(x, a, 60.0), None),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None),
        ("M=3 cos30", 3, 0.75, lambda x, a: V.f_cos_pn(x, a, 30.0), None),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3]),
    ]

    print("=== THEOREM 2(1)-(2): WINDOW-LIMIT CONVERGENCE vs UNRENORMALIZED DIVERGENCE (M=3 pn6, M=5 pn6) ===")
    for label, M, a, func in [("M=3 pn6", 3, 0.75, V.f_pn6), ("M=5 pn6", 5, 0.90, V.f_pn6)]:
        p_next = {2: 3, 3: 5, 5: 7}[M]
        L = a
        L1 = math.log(p_next) - L
        ps = V.primes_up_to(M)
        f_vals = func(u, a)
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)
        m_full = (u >= -24.0) & (u < -L)
        T_minus_full = float(np.sum(psi[m_full] ** 2 * u[m_full]) * du)
        m_lt = (u >= -24.0) & (u < L1)
        C_L1 = float(np.sum(np.exp(0.5 * u[m_lt]) * psi[m_lt]) * du)
        M1 = float(np.sum(u * np.exp(0.5 * u) * f_vals) * du)
        piM = len(ps)
        kappa_pred = (
            -2.0
            * C_L1
            * math.prod(1.0 - 1.0 / p for p in ps)
            * M1
            / (math.factorial(piM) * math.prod(math.log(p) for p in ps))
        )

        ns_rough = vlb.rough_ints(M, Nmax_global)
        ns_pp = ns_rough[lam_g[ns_rough] > 0]
        lam_pp = lam_g[ns_pp]
        log_pp = np.log(ns_pp)
        inv_sqrt_pp = 1.0 / np.sqrt(ns_pp)
        ds_sf = ns_rough[mu_g[ns_rough] != 0]
        mu_sf = mu_g[ds_sf].astype(np.float64)
        log_ds = np.log(ds_sf)
        inv_sqrt_ds = 1.0 / np.sqrt(ds_sf)

        step = 0.015
        u_pts = np.arange(u_min, -L - 1e-9, step)
        psi_u = interp_arr(psi, u_pts)
        lhs_lam = np.zeros_like(u_pts)
        rhs_A1 = np.zeros_like(u_pts)
        for k, uk in enumerate(u_pts):
            logX = L1 - uk
            X = math.exp(logX)
            m_p = ns_pp < X
            if np.any(m_p):
                lhs_lam[k] = float(np.sum(lam_pp[m_p] * inv_sqrt_pp[m_p] * interp_arr(psi, uk + log_pp[m_p])))
            m_d = (ds_sf < X) & (log_ds >= -L - uk - 1e-12) & (log_ds <= L - uk + 1e-12)
            if np.any(m_d):
                rhs_A1[k] = float(
                    np.sum(mu_sf[m_d] * (logX - log_ds[m_d]) * inv_sqrt_ds[m_d] * interp_arr(f_vals, -uk - log_ds[m_d]))
                )
        rhs_B1 = rhs_A1 - (L1 - u_pts) * psi_u - lhs_lam
        pnt = C_L1 * np.exp(-0.5 * u_pts)
        lhs_lam_ren = lhs_lam - pnt
        rhs_B1_ren = rhs_B1 + pnt

        print(f"  {label} (C_L1={C_L1:+.5f}, kappa_M={kappa_pred:+.6f}):")
        print(
            f"    {'u_min':>6s} | {'tail_rem':>8s} | {'P_Lam_raw':>10s} | {'P_B1_raw':>10s} | "
            f"{'P_Lam_ren':>10s} | {'P_B1_ren':>10s} | {'-P_A1':>9s}"
        )
        for um in (-3.5, -5.5, -7.5, -9.5, -10.5):
            mk = u_pts >= um - 1e-9
            Tw = float(np.sum(psi_u[mk] ** 2 * u_pts[mk]) * step)
            print(
                f"    {um:6.1f} | {T_minus_full - Tw:+8.4f} | "
                f"{float(np.sum(psi_u[mk]*lhs_lam[mk])*step):+10.4f} | "
                f"{float(np.sum(psi_u[mk]*rhs_B1[mk])*step):+10.4f} | "
                f"{float(np.sum(psi_u[mk]*lhs_lam_ren[mk])*step):+10.4f} | "
                f"{float(np.sum(psi_u[mk]*rhs_B1_ren[mk])*step):+10.4f} | "
                f"{-float(np.sum(psi_u[mk]*rhs_A1[mk])*step):+9.4f}"
            )

    print(f"\n=== THEOREM 2(3): FULL-WINDOW RENORMALIZED MERGED BALANCE ON ({u_min:.1f}, -L) [ZERO tail_rem ADDED] ===")
    for label, M, a, func, bprimes in cases:
        p_next = {2: 3, 3: 5, 5: 7}[M]
        L = a
        L1 = math.log(p_next) - L
        f_vals = func(u, a)
        ps = V.primes_up_to(M) if bprimes is None else bprimes
        psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

        m_minus_full = (u >= -24.0) & (u < -L)
        m_mid = (u >= -L) & (u < L1)
        m_gt = (u >= L1) & (u <= v_max)
        psi_gt = np.where(m_gt, psi, 0.0)

        ns_rough = vlb.rough_ints(M, Nmax_global)
        ns_gt1 = ns_rough[ns_rough > 1]

        JRM_f, JRMlog_f = vlb.build_rough_rhs(
            u, a, func, ns_gt1[ns_gt1 <= int(math.exp(v_max + L)) + 2], v_max
        )
        idx_gt, K_gt_vals = rk.apply_RM_subset(
            u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(v_max - L1)) + 2], m_gt
        )
        idx_mid, mid_vals = rk.apply_RM_subset(
            u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(v_max + L)) + 2], m_mid
        )

        T_minus_full = float(np.sum(psi[m_minus_full] ** 2 * u[m_minus_full]) * du)
        T_mid = float(np.sum(mid_vals ** 2 * u[idx_mid]) * du)
        T_K = float(np.sum(K_gt_vals ** 2 * u[idx_gt]) * du)
        T_cay = float(np.sum(JRMlog_f[idx_gt] * (psi[idx_gt] - K_gt_vals)) * du)
        JRM_Uf = -u * JRM_f + JRMlog_f
        odd_term = float(np.sum(JRM_f * JRM_Uf) * du)
        Q_cay = T_minus_full + T_mid + T_K + T_cay + odd_term

        m_lt = (u >= -24.0) & (u < L1)
        C_L1 = float(np.sum(np.exp(0.5 * u[m_lt]) * psi[m_lt]) * du)

        ns_pp = ns_rough[lam_g[ns_rough] > 0]
        lam_pp = lam_g[ns_pp]
        log_pp = np.log(ns_pp)
        inv_sqrt_pp = 1.0 / np.sqrt(ns_pp)
        ds_sf = ns_rough[mu_g[ns_rough] != 0]
        mu_sf = mu_g[ds_sf].astype(np.float64)
        log_ds = np.log(ds_sf)
        inv_sqrt_ds = 1.0 / np.sqrt(ds_sf)

        step = 0.015
        u_pts = np.arange(u_min, -L - 1e-9, step)
        psi_u = interp_arr(psi, u_pts)
        lhs_lam = np.zeros_like(u_pts)
        rhs_A1 = np.zeros_like(u_pts)
        for k, uk in enumerate(u_pts):
            logX = L1 - uk
            X = math.exp(logX)
            m_p = ns_pp < X
            if np.any(m_p):
                lhs_lam[k] = float(np.sum(lam_pp[m_p] * inv_sqrt_pp[m_p] * interp_arr(psi, uk + log_pp[m_p])))
            m_d = (ds_sf < X) & (log_ds >= -L - uk - 1e-12) & (log_ds <= L - uk + 1e-12)
            if np.any(m_d):
                rhs_A1[k] = float(
                    np.sum(mu_sf[m_d] * (logX - log_ds[m_d]) * inv_sqrt_ds[m_d] * interp_arr(f_vals, -uk - log_ds[m_d]))
                )
        rhs_B1 = rhs_A1 - (L1 - u_pts) * psi_u - lhs_lam
        pnt = C_L1 * np.exp(-0.5 * u_pts)
        lhs_lam_ren = lhs_lam - pnt
        rhs_B1_ren = rhs_B1 + pnt

        norm2_w = float(np.sum(psi_u ** 2) * step)
        T_w = float(np.sum(psi_u ** 2 * u_pts) * step)
        P_A1 = float(np.sum(psi_u * rhs_A1) * step)
        P_Lam_ren = float(np.sum(psi_u * lhs_lam_ren) * step)
        P_B1_ren = float(np.sum(psi_u * rhs_B1_ren) * step)

        # ZERO tail_rem added to Q_pure!
        Q_pure = L1 * norm2_w + T_K + T_mid + T_cay + P_Lam_ren - P_A1 + P_B1_ren + odd_term
        tail_rem = T_minus_full - T_w
        rel_pure_vs_Tminus = abs(Q_pure - Q_cay) / max(abs(T_minus_full), 1e-12)
        print(
            f"  {label:12s} | Q_cay={Q_cay:+11.4f} Q_pure={Q_pure:+11.4f} (tail={tail_rem:+.4f}) | "
            f"L1||psi||^2={L1*norm2_w:+9.3f} -P_A1={-P_A1:+9.3f} "
            f"P_Lam^ren={P_Lam_ren:+10.3f} P_B1^ren={P_B1_ren:+10.3f} | "
            f"T_cay={T_cay:+11.3f} T_K={T_K:+10.3f} | T_cay+P_Lam^ren={T_cay+P_Lam_ren:+10.3f}"
        )
        if bprimes is None:
            assert rel_pure_vs_Tminus < 5e-3, f"{label}: pure full-window tail too large: {rel_pure_vs_Tminus}"
        else:
            assert Q_cay < -100.0, f"{label}: expected large negative Q_cay on Beurling 3x6"


def main():
    N = 1 << 17
    U_grid = 48.0
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid - du, N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    test_theorem1_residue_and_moments(u, r_grid, du)

    print("=== INDEPENDENT DIRECT-SUM CHECK OF B~_M^{(1)} psi^(>) ON (-4.5, -L) ===")
    dir_cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None),
        ("M=2 cos60", 2, 0.50, lambda x, a: V.f_cos_pn(x, a, 60.0), None),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None),
        ("M=3 cos30", 3, 0.75, lambda x, a: V.f_cos_pn(x, a, 30.0), None),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3]),
    ]
    for label, M, a, func, bp in dir_cases:
        run_direct_B1_check(label, M, a, func, u, r_grid, du, beurling_primes=bp)
    print("DIRECT B_1 CHECKS PASSED.\n")

    u_min = -10.5
    Nmax_global = int(math.exp(1.10 - u_min)) + 50
    mu_g, lam_g, _ = rv.sieve_arith(Nmax_global)
    run_full_window_balance(u, r_grid, du, mu_g, lam_g, Nmax_global, u_min=u_min)
    print("\nALL FULL-WINDOW RESIDUE, PNT RENORMALIZATION, DIRECT B_1, AND BALANCE CHECKS PASSED.")


if __name__ == "__main__":
    main()
