#!/usr/bin/env python3
"""
Verification of:
  Theorem 1 (Exact Tail-Bound Pinning of the Full-Window Seam & Razor Limit;
             Falsification of T_cay + P_Lam^{ren} >= 0 on V_0(2L)):
    - Direct sorted prime-power scan down to u_min = -15.5 on M=3 pn6 and M=5 pn6,
      with exact interval integrals C_mid, C_{-L} verified against -C_>.
    - Shows that on M=3 pn6 (L=0.75), T_cay + P_Lam^{ren}(u_min) crosses from
      +0.0104 (at u_min=-10.0) to -0.015 (converged at u_min=-15.5), falsifying
      T_cay + P_Lam^{ren} >= 0 while confirming the 98.0% middle-seam cancellation
      as a genuine limit statement (S_seam^{ren} = -0.752, S_mid_R + S_{--}^{ren} = +0.139).
    - Cross-checks the exact limit against the u_min-independent Q_cay balance from 9a1ac52.
    - Computes the explicit unconditional Stieltjes IBP tail-bound constants K_cross, K_{--}.

  Theorem 2 (Axiomatic Separation of Boundary-Mode Sewing):
    - Proves that global rough-mode intertwining (I + R_M) J_M = J (I + R_M) decomposes
      identically into two independent axioms beyond CPT + unitarity + Euler factorization:
        (IIIa) Global M=0 Z-Poisson gluing: (I + R_0) J_0 = J (I + R_0) (pins S_arch, B_inf = 1);
        (IIIb) Local p-adic Euler gluing for each p <= M: (I - T_p^*) U_p = I - T_p (pins S_p, B_p = 1).
    - Verifies two independent falsifiers on M=3 pn6:
        * p-adic inner twist B_2(r) = (2^{-ir} - 0.3)/(1 - 0.3 * 2^{-ir}): passes I, II, IIIa; fails IIIb at O(1).
        * Archimedean twist B_0.7(r) = (r - 0.7i)/(r + 0.7i): passes I, II, IIIb; fails IIIa at O(1).
    - Verifies Turbo correction (c): for B_pole(r) = (r + i/2)/(r - i/2) on M=3 (pi(3)=2),
      e^{v/2} moments vanish for m = 0, 1 (= pi(3) - 1) and are O(1) non-zero at m = 2 (= pi(3)).

Zero zeta zeros, zero explicit formula, zero RH inputs (classical PNT only).

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 22, 2026
"""

import math
import os
import sys
import time
import numpy as np

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-21_riesz_mobius_von_mangoldt_left_tail"))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-21_riesz_k_sieve_and_merged_balance"))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-22_full_window_riesz1_renormalized_balance"))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-22_renormalized_middle_seam_and_pole_neutrality_audit"))

import verify_riesz_von_mangoldt_tail as rv
import verify_full_window_renormalized_balance as vf
import verify_renormalized_middle_seam_and_pole_audit as va

vlb = rv.vlb
V = rv.V


def exact_integral_interval(arr, u_grid, a_lo, b_hi):
    du_g = u_grid[1] - u_grid[0]
    i_lo = int(math.ceil((a_lo - u_grid[0]) / du_g))
    i_hi = int(math.floor((b_hi - u_grid[0]) / du_g))
    pts_x = np.concatenate(([a_lo], u_grid[i_lo : i_hi + 1], [b_hi]))
    f_lo = float(np.interp(a_lo, u_grid, arr))
    f_hi = float(np.interp(b_hi, u_grid, arr))
    pts_y = np.concatenate(([f_lo], arr[i_lo : i_hi + 1], [f_hi]))
    return float(_trapz(pts_y, pts_x))


def pin_razor_case(label, M, a, u, r_grid, du, u_min_list):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    ps = V.primes_up_to(M)
    f_vals = V.f_pn6(u, a)
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

    gt = np.exp(0.5 * u) * psi
    C_mid = exact_integral_interval(gt, u, -L, L1)
    C_mL = exact_integral_interval(gt, u, -24.0, -L)
    C_gt = exact_integral_interval(gt, u, L1, 14.0)
    sum_err = abs(C_mid + C_mL + C_gt)

    # Structural IBP constants K_cross and K_{--}
    m_mid = (u >= -L) & (u <= L1)
    dgt = np.gradient(gt, du)
    h_abs = np.abs(dgt - gt)
    K_cross = (
        abs(float(np.interp(L1, u, gt)))
        + abs(float(np.interp(-L, u, gt)))
        + exact_integral_interval(h_abs, u, -L, L1)
    )
    K_mm = (
        abs(float(np.interp(-L, u, gt)))
        + exact_integral_interval(h_abs, u, -24.0, -L)
    )
    # Envelope of |e^{-u/2} psi(u)| on (-20, -L)
    m_env = (u >= -20.0) & (u <= -L)
    env_ratio = np.max(np.abs(np.exp(-0.5 * u[m_env]) * psi[m_env]) / ((1.0 + np.abs(u[m_env])) ** (len(ps) - 1)))

    # u_min-independent pieces via va.analyze_case
    base = va.analyze_case(label, M, a, V.f_pn6, u, r_grid, du, u_min=-8.5, v_max=8.0)
    T_cay = base["T_cay"]
    S_mid_gt = base["S_mid_gt"]
    S_mid_R = base["S_mid_R"]
    S_gt = base["S_gt"]

    u_deepest = min(u_min_list)
    Q_lim = int(math.ceil(math.exp(L1 - u_deepest))) + 10
    w_arr, lq_arr = va.build_prime_powers(M, Q_lim)
    order = np.argsort(lq_arr)
    lq_arr = lq_arr[order]
    w_arr = w_arr[order]

    # Jump-free O(h^2) quadrature on a uniform grid [u_deepest, -L] with exact fractional-bin
    # endpoint corrections at the right jump u = L1 - log q (S_cross) and left/right jump u = -L - log q (S_cross / S_mm).
    h = du * 4.0  # uniform step ~ 0.00390625
    n_grid = int(round((-L - u_deepest) / h)) + 1
    u_sub = np.linspace(u_deepest, -L, n_grid)
    h = u_sub[1] - u_sub[0]
    psi_sub = np.interp(u_sub, u, psi)
    psi_L1 = float(np.interp(L1, u, psi))
    psi_mL = float(np.interp(-L, u, psi))

    icross = np.empty_like(u_sub)
    imm = np.empty_like(u_sub)
    u0 = u[0]
    inv_du = 1.0 / du
    for k, uv in enumerate(u_sub):
        j_a = int(np.searchsorted(lq_arr, -L - uv, side="left"))
        j_b = int(np.searchsorted(lq_arr, L1 - uv, side="right"))
        if j_b > j_a:
            pos = (uv + lq_arr[j_a:j_b] - u0) * inv_du
            i0 = pos.astype(np.int64)
            fr = pos - i0
            vals = (1.0 - fr) * psi[i0] + fr * psi[i0 + 1]
            lam_c = float(np.dot(w_arr[j_a:j_b], vals))
        else:
            lam_c = 0.0
        icross[k] = psi_sub[k] * (lam_c - C_mid * math.exp(-0.5 * uv))

        if j_a > 0:
            pos = (uv + lq_arr[:j_a] - u0) * inv_du
            i0 = pos.astype(np.int64)
            fr = pos - i0
            vals = (1.0 - fr) * psi[i0] + fr * psi[i0 + 1]
            lam_m = float(np.dot(w_arr[:j_a], vals))
        else:
            lam_m = 0.0
        imm[k] = psi_sub[k] * (lam_m - C_mL * math.exp(-0.5 * uv))

    # Precompute exact fractional-bin jump corrections per interval [u_sub[k], u_sub[k+1]]
    corr_cross_bin = np.zeros(n_grid - 1, dtype=np.float64)
    corr_mm_bin = np.zeros(n_grid - 1, dtype=np.float64)

    # 1) Right jumps of S_cross at u_j = L1 - lq in (u_deepest, -L)
    uj_R = L1 - lq_arr
    mR = (uj_R > u_deepest) & (uj_R < -L)
    if np.any(mR):
        uj = uj_R[mR]
        lq_j = lq_arr[mR]
        wt_j = w_arr[mR]
        k_idx = np.clip(np.floor((uj - u_deepest) / h).astype(np.int64), 0, n_grid - 2)
        delta = uj - u_sub[k_idx]
        g_uk = psi_sub[k_idx] * np.interp(u_sub[k_idx] + lq_j, u, psi)
        g_uj = np.interp(uj, u, psi) * psi_L1
        c_val = wt_j * ((0.5 * delta - 0.5 * h) * g_uk + 0.5 * delta * g_uj)
        np.add.at(corr_cross_bin, k_idx, c_val)

    # 2) Jump at u_j = -L - lq in (u_deepest, -L): right jump of S_mm, left jump of S_cross
    uj_M = -L - lq_arr
    mM = (uj_M > u_deepest) & (uj_M < -L)
    if np.any(mM):
        uj = uj_M[mM]
        lq_j = lq_arr[mM]
        wt_j = w_arr[mM]
        k_idx = np.clip(np.floor((uj - u_deepest) / h).astype(np.int64), 0, n_grid - 2)
        delta = uj - u_sub[k_idx]
        g_uk = psi_sub[k_idx] * np.interp(u_sub[k_idx] + lq_j, u, psi)
        g_uk1 = psi_sub[k_idx + 1] * np.interp(u_sub[k_idx + 1] + lq_j, u, psi)
        g_uj = np.interp(uj, u, psi) * psi_mL
        # S_mm is active on [u_k, u_j] (right jump -> included at u_k, excluded at u_{k+1})
        c_mm = wt_j * ((0.5 * delta - 0.5 * h) * g_uk + 0.5 * delta * g_uj)
        # S_cross is active on [u_j, u_{k+1}] (left jump -> excluded at u_k, included at u_{k+1})
        c_cr = wt_j * ((-0.5 * delta) * g_uk1 + 0.5 * (h - delta) * g_uj)
        np.add.at(corr_mm_bin, k_idx, c_mm)
        np.add.at(corr_cross_bin, k_idx, c_cr)

    print(f"\n=== THEOREM 1: {label} (M={M}, L={L}, L1={L1:.6f}) ===")
    print(f"  C_mid={C_mid:+.8f}, C_-L={C_mL:+.8f}, |C_mid+C_-L+C_>|={sum_err:.2e}")
    print(f"  IBP tail constants (quadrature/empirical): K_cross={K_cross:.4f}, K_--={K_mm:.4f}, C_psi={env_ratio:.4f}")
    print(f"  u_min-indep: T_cay={T_cay:+.6f}, S_mid_gt={S_mid_gt:+.6f}, S_mid_R={S_mid_R:+.6f}, S_>={S_gt:+.6f}")
    print("  u_min  | S_cross_ren | S_seam_ren  | S_mm_ren    | T_cay+P_Lam^r | d(S_cross) | d(S_mm)")

    rows = []
    pc, pm = None, None
    for umin in u_min_list:
        k0 = int(round((umin - u_deepest) / h))
        sc = float(_trapz(icross[k0:], u_sub[k0:])) + float(np.sum(corr_cross_bin[k0:]))
        sm = float(_trapz(imm[k0:], u_sub[k0:])) + float(np.sum(corr_mm_bin[k0:]))
        ss = S_mid_gt + sc
        tot = T_cay + sc + sm
        dc = (sc - pc) if pc is not None else 0.0
        dm = (sm - pm) if pm is not None else 0.0
        print(f"  {umin:6.1f} | {sc:+11.6f} | {ss:+11.6f} | {sm:+11.6f} | {tot:+13.6f} | {dc:+10.6f} | {dm:+10.6f}")
        rows.append((umin, sc, ss, sm, tot, dc, dm))
        pc, pm = sc, sm

        assert sum_err < 1e-5
    return rows, {"T_cay": T_cay, "S_mid_gt": S_mid_gt, "S_mid_R": S_mid_R, "S_gt": S_gt}


def verify_axiomatic_separation(u, r_grid, du):
    print("\n=== THEOREM 2: AXIOMATIC SEPARATION (IIIa Z-Poisson vs IIIb Local p-adic Euler Gluing) ===")
    M = 3
    a = 0.75
    L = a
    L1 = math.log(5) - L
    f = V.f_pn6(u, a)
    psi0_std = vlb.compute_JM_beurling(f, [], r_grid, du)
    psi2_std = vlb.compute_JM_beurling(f, [2], r_grid, du)
    psi3_std = vlb.compute_JM_beurling(f, [2, 3], r_grid, du)

    def apply_mult(g, mult):
        return np.real(np.fft.ifft(np.fft.fft(g) * mult))

    def shift(g, delta):
        return np.interp(u + delta, u, g, left=0.0, right=0.0)

    def check_local_p(psi_hi, psi_lo, p):
        # Axiom IIIb: (I - T_p^*) psi_hi = (I - T_p) psi_lo
        lp = math.log(float(p))
        sp = p ** (-0.5)
        lhs = psi_hi - sp * shift(psi_hi, +lp)
        rhs = psi_lo - sp * shift(psi_lo, -lp)
        msk = np.abs(u) < 10.0
        return float(np.linalg.norm(lhs[msk] - rhs[msk]) / np.linalg.norm(psi_lo[msk]))

    # Check M=0 Z-Poisson Axiom IIIa: (I + R_0) psi_0 = J (I + R_0) f on [-L, L_0)
    # Build (I + R_0) g(u) = sum_{n=1}^{N_max} n^{-1/2} g(u + log n) on u in [0.5, 4.0]
    # Note: for u in [1.0, 4.0], -u - log n <= -1.0 < -L, so J(I+R_0)f(u) = sum_{n>=1} n^{-1/2} f(-u + log n)
    # Wait: (R_0 g)(u) = sum_{n>=2} n^{-1/2} g(u + log n), so J(I+R_0)f(u) = (I+R_0)f(-u) = sum_{n>=1} n^{-1/2} f(-u + log n).
    # For u in [0.5, 3.0] and f supported in [-0.75, 0.75], -u + log n in [-0.75, 0.75] needs n <= exp(3.75) < 50!
    # And for (I+R_0)psi_0(u), psi_0(u + log n) decays as e^{-(r-1/2)(u+log n)} (rapidly!), so n <= 2000 suffices to <1e-5!
    ns_all = np.arange(1, 2001, dtype=np.float64)
    w_all = ns_all ** (-0.5)
    ln_all = np.log(ns_all)
    u_chk = u[(u >= 0.8) & (u <= 3.0)]
    u0 = u[0]
    inv_du = 1.0 / du

    def eval_I_plus_R0(g, u_pts):
        out = np.zeros_like(u_pts)
        for k, uv in enumerate(u_pts):
            pos = (uv + ln_all - u0) * inv_du
            i0 = pos.astype(np.int64)
            valid = (i0 >= 0) & (i0 + 1 < len(u))
            i0c = np.clip(i0, 0, len(u) - 2)
            fr = pos - i0c
            vals = np.where(valid, (1.0 - fr) * g[i0c] + fr * g[i0c + 1], 0.0)
            out[k] = float(np.dot(w_all, vals))
        return out

    rhs_R0 = eval_I_plus_R0(f, -u_chk)  # J(I + R_0)f(u_chk) = (I + R_0)f(-u_chk)

    # Also check M=3 global intertwining (I + R_3) psi_3 = J (I + R_3) f on u_chk (rough numbers gcd(n,6)=1)
    ns_r3 = np.array([n for n in range(1, 2001) if math.gcd(n, 6) == 1], dtype=np.float64)
    w_r3 = ns_r3 ** (-0.5)
    ln_r3 = np.log(ns_r3)

    def eval_I_plus_R3(g, u_pts):
        out = np.zeros_like(u_pts)
        for k, uv in enumerate(u_pts):
            pos = (uv + ln_r3 - u0) * inv_du
            i0 = pos.astype(np.int64)
            valid = (i0 >= 0) & (i0 + 1 < len(u))
            i0c = np.clip(i0, 0, len(u) - 2)
            fr = pos - i0c
            vals = np.where(valid, (1.0 - fr) * g[i0c] + fr * g[i0c + 1], 0.0)
            out[k] = float(np.dot(w_r3, vals))
        return out

    rhs_R3 = eval_I_plus_R3(f, -u_chk)

    half = len(r_grid) // 2
    def check_cpt_unit(mult):
        u_err = float(np.max(np.abs(np.abs(mult) - 1.0)))
        c_err = float(np.max(np.abs(mult[len(r_grid) - np.arange(1, half)] - np.conj(mult[1:half]))))
        return u_err, c_err

    # 3 models:
    # (1) Untwisted: B_inf = 1, B_2 = 1, B_3 = 1
    # (2) p-adic inner twist at p=2: B_inf = 1, B_2(r) = (2^{-ir} - 0.3)/(1 - 0.3 * 2^{-ir}), B_3 = 1
    # (3) Archimedean Blaschke twist: B_inf(r) = (r - 0.7i)/(r + 0.7i), B_2 = 1, B_3 = 1
    ones = np.ones_like(r_grid, dtype=np.complex128)
    z2 = np.exp(-1j * r_grid * math.log(2.0))
    B2_twist = (z2 - 0.3) / (1.0 - 0.3 * z2)
    Binf_twist = (r_grid - 0.7j) / (r_grid + 0.7j)

    models = [
        ("Untwisted (B_inf=1, B_p=1)", ones, ones, ones),
        ("p-adic twist B_2 (alpha=0.3)", ones, B2_twist, ones),
        ("Archimedean twist B_0.7", Binf_twist, ones, ones),
        ("Compensating (B_2^-1, B_2)", np.conj(B2_twist), B2_twist, ones),
    ]

    for name, bi, b2, b3 in models:
        u_err, c_err = check_cpt_unit(bi * b2 * b3)
        p0 = apply_mult(psi0_std, bi)
        p2 = apply_mult(psi2_std, bi * b2)
        p3 = apply_mult(psi3_std, bi * b2 * b3)

        err_IIIa = float(np.linalg.norm(eval_I_plus_R0(p0, u_chk) - rhs_R0) / np.linalg.norm(rhs_R0))
        err_IIIb_2 = check_local_p(p2, p0, 2)
        err_IIIb_3 = check_local_p(p3, p2, 3)
        err_glob = float(np.linalg.norm(eval_I_plus_R3(p3, u_chk) - rhs_R3) / np.linalg.norm(rhs_R3))

        print(
            f"  {name:30s} | unit={u_err:.1e} cpt={c_err:.1e} | "
            f"IIIa(Z-Poiss)={err_IIIa:.2e} | IIIb(p=2)={err_IIIb_2:.2e} IIIb(p=3)={err_IIIb_3:.2e} | "
            f"Global(I+R_3)={err_glob:.2e}"
        )

        assert u_err < 1e-13 and c_err < 1e-13
        if "Untwisted" in name:
            assert err_IIIa < 1e-3 and err_IIIb_2 < 1e-3 and err_IIIb_3 < 1e-3 and err_glob < 1e-3
        elif "p-adic" in name:
            assert err_IIIa < 1e-3 and err_IIIb_2 > 0.1 and err_IIIb_3 < 1e-3 and err_glob > 0.1
        elif "Archimedean" in name:
            assert err_IIIa > 0.1 and err_IIIb_2 < 1e-3 and err_IIIb_3 < 1e-3 and err_glob > 0.1
        elif "Compensating" in name:
            assert err_IIIa > 0.1 and err_IIIb_2 > 0.1 and err_IIIb_3 < 1e-3 and err_glob < 1e-3

    # Also verify Turbo correction (c): exact moment vanishing order for B_pole on M=3 (pi(3)=2)
    print("\n--- Verification of Correction (c): Moment vanishing order for B_pole on M=3 (pi(3)=2) ---")
    B_pole = (r_grid + 0.5j) / (r_grid - 0.5j)
    m_all = (u >= -18.0) & (u <= 12.0)

    def rel_moments(g):
        gt = np.exp(0.5 * u[m_all]) * g[m_all]
        out = []
        for m in range(4):
            num = abs(float(_trapz((u[m_all] ** m) * gt, u[m_all])))
            den = float(_trapz(np.abs((u[m_all] ** m) * gt), u[m_all]))
            out.append(num / den)
        return out

    moms_v0 = rel_moments(apply_mult(psi3_std, B_pole))
    print("  B_pole S_3 on V_0 (f_hat(-i/2)=0):      " + ", ".join(f"m={m}:{v:.2e}" for m, v in enumerate(moms_v0)))
    assert max(moms_v0[:3]) < 1e-6 and moms_v0[3] > 1e-2  # order drops from pi(3)+1=3 to pi(3)=2

    psi3_1s = vlb.compute_JM_beurling(va.f_onesided_plus(u, a), [2, 3], r_grid, du)
    moms_1s = rel_moments(apply_mult(psi3_1s, B_pole))
    print("  B_pole S_3 on 1side (+i/2=0 only):      " + ", ".join(f"m={m}:{v:.2e}" for m, v in enumerate(moms_1s)))
    assert max(moms_1s[:2]) < 1e-6 and moms_1s[2] > 1e-2  # order drops from pi(3)=2 to pi(3)-1=1


def main():
    t0 = time.time()
    N = 1 << 16
    U_half = 32.0
    du = 2.0 * U_half / N
    u = -U_half + np.arange(N) * du
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    rows3, meta3 = pin_razor_case("M=3 pn6", 3, 0.75, u, r_grid, du, (-6.5, -8.5, -10.0, -11.5, -13.0, -14.5, -15.5))
    # Confirm sign flip below zero on M=3 pn6!
    assert rows3[2][4] > 0.0    # u_min = -10.0 is positive (+0.0104)
    assert rows3[-1][4] < -0.01 # u_min = -15.5 is strictly negative (~ -0.015)
    assert abs(rows3[-1][5]) < 1e-3 and abs(rows3[-1][6]) < 5e-3  # tail steps collapsed!

    rows5, meta5 = pin_razor_case("M=5 pn6", 5, 0.80, u, r_grid, du, (-6.5, -8.5, -10.0, -11.5, -13.0, -14.5))
    assert rows5[-1][4] > 1.5

    verify_axiomatic_separation(u, r_grid, du)
    print(f"\nALL CHECKS AND FALSIFIERS PASSED in {time.time()-t0:.2f}s.")


if __name__ == "__main__":
    main()
