#!/usr/bin/env python3
"""
Verification of:
  Theorem 1 (PNT-Renormalized 4-Term Middle-Seam Decomposition of T_cay + P_Lam^{ren}):
    T_cay + P_Lam^{ren} = S_seam^{ren} + S_{mid,R} + S_> + S_{--}^{ren},
    with exact middle-seam adjoint representation S_cross^{ren} = <psi_mid, Lambda_M^{*,ren} psi_->.
  Theorem 2 (Exact Pole-Neutrality Consumption Audit: f_hat(+i/2)=0 vs f_hat(-i/2)=0 vs Sewing):
    - One-sided f_hat(+i/2)=0 (f_hat(-i/2)!=0) preserves right-tail decay, e^{v/2} moment vanishing
      for 0<=m<=pi(M) (forced by S_M alone), intertwining, and Theorem 1.
    - Reversed one-sided f_hat(-i/2)=0 (f_hat(+i/2)!=0) blows up J R_M f as O(e^{v/2}) and breaks
      right-tail/middle-seam intertwining at O(1).
  Theorem 3 (Twisted-Reflection Obstruction / Falsifiers):
    - Sign twist (-S_M), Blaschke twist B_{0.7} S_M, and pole-shift Blaschke twist B_{pole} S_M
      all preserve unitarity, boundary CPT, right-tail J R_M f decay, and e^{v/2} moment vanishing,
      yet fail Z-Poisson intertwining at O(1) and flip T_cay + P_Lam^{ren} negative.

Zero zeta zeros, zero explicit formula, zero RH inputs (classical PNT only).

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 22, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-21_riesz_mobius_von_mangoldt_left_tail"))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-21_riesz_k_sieve_and_merged_balance"))
sys.path.insert(0, os.path.join(BASE_DIR, "2026-12-22_full_window_riesz1_renormalized_balance"))

import verify_riesz_von_mangoldt_tail as rv
import verify_full_window_renormalized_balance as vf

vlb = rv.vlb
V = rv.V


def f_onesided_plus(u, a):
    """C_c^3([-a, a]) witness with f_hat(+i/2) = 0 and f_hat(-i/2) != 0."""
    m = np.abs(u) < a
    x = np.where(m, u / a, 0.0)
    b0 = np.where(m, (1.0 - x**2) ** 4, 0.0)
    b1 = np.where(m, x * (1.0 - x**2) ** 4, 0.0)
    du = u[1] - u[0]
    i0 = float(np.sum(b0 * np.exp(0.5 * u)) * du)
    i1 = float(np.sum(b1 * np.exp(0.5 * u)) * du)
    return b0 - (i0 / i1) * b1


def f_onesided_minus(u, a):
    """C_c^3([-a, a]) witness with f_hat(-i/2) = 0 and f_hat(+i/2) != 0."""
    return f_onesided_plus(-u, a)


def f_cos_pn(u, a, omega):
    """Even oscillatory C_c^3([-a, a]) witness in V_0(2a) (f_hat(+/-i/2) = 0)."""
    m = np.abs(u) < a
    x = np.where(m, u / a, 0.0)
    env = np.where(m, (1.0 - x**2) ** 4, 0.0)
    c_osc = env * np.cos(omega * u)
    du = u[1] - u[0]
    i_osc = float(np.sum(c_osc * np.cosh(0.5 * u)) * du)
    i_env = float(np.sum(env * np.cosh(0.5 * u)) * du)
    return c_osc - (i_osc / i_env) * env


def f_odd_v0(u, a):
    """Odd C_c^3([-a, a]) witness in V_0(2a) (f_hat(+/-i/2) = 0)."""
    m = np.abs(u) < a
    x = np.where(m, u / a, 0.0)
    b1 = np.where(m, x * (1.0 - x**2) ** 4, 0.0)
    b3 = np.where(m, (x**3) * (1.0 - x**2) ** 4, 0.0)
    du = u[1] - u[0]
    i1 = float(np.sum(b1 * np.sinh(0.5 * u)) * du)
    i3 = float(np.sum(b3 * np.sinh(0.5 * u)) * du)
    return b1 - (i1 / i3) * b3


def build_prime_powers(M, Q_lim):
    is_prime = np.ones(Q_lim + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(Q_lim**0.5) + 1):
        if is_prime[p]:
            is_prime[p * p : Q_lim + 1 : p] = False
    q_list, lam_list, logq_list = [], [], []
    for p in np.nonzero(is_prime)[0]:
        if p <= M:
            continue
        lp = math.log(p)
        pk = int(p)
        while pk <= Q_lim:
            q_list.append(pk)
            lam_list.append(lp)
            logq_list.append(math.log(pk))
            pk *= int(p)
    q_arr = np.array(q_list, dtype=np.float64)
    w_arr = np.array(lam_list, dtype=np.float64) / np.sqrt(q_arr)
    lq_arr = np.array(logq_list, dtype=np.float64)
    return w_arr, lq_arr


def build_rough_integers(ps, N_lim):
    n_rough = np.arange(2, N_lim + 1)
    for p in ps:
        n_rough = n_rough[n_rough % p != 0]
    rn_w = 1.0 / np.sqrt(n_rough.astype(np.float64))
    rn_l = np.log(n_rough.astype(np.float64))
    return rn_w, rn_l


def apply_shift_sum(u, du, arr, mask, weights, shifts, sign=+1, max_s=None):
    idx = np.nonzero(mask)[0]
    ux = u[idx]
    if max_s is not None:
        sel = shifts <= max_s
        weights = weights[sel]
        shifts = shifts[sel]
    out = np.zeros_like(ux)
    u0 = u[0]
    Ng = len(u)
    chunk = 256
    for k in range(0, len(shifts), chunk):
        sh = shifts[k : k + chunk, None]
        wt = weights[k : k + chunk, None]
        pos = (ux[None, :] + sign * sh - u0) / du
        i0 = np.floor(pos).astype(np.int32)
        frac = pos - i0
        valid = (i0 >= 0) & (i0 + 1 < Ng)
        i0c = np.clip(i0, 0, Ng - 2)
        vals = np.where(valid, (1.0 - frac) * arr[i0c] + frac * arr[i0c + 1], 0.0)
        out += np.sum(wt * vals, axis=0)
    return out


def analyze_case(label, M, a, func, u, r_grid, du, u_min=-8.5, v_max=8.0, twist=None):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    f_vals = func(u, a)
    ps = V.primes_up_to(M)
    interp = vf.make_interp(u)

    psi_std = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)
    unitarity_err = 0.0
    cpt_err = 0.0
    if twist is None:
        psi = psi_std
    else:
        if twist == "sign":
            mult = -np.ones_like(r_grid, dtype=np.complex128)
        elif twist == "blaschke_0.7":
            beta = 0.7
            mult = (r_grid - 1j * beta) / (r_grid + 1j * beta)
        elif twist == "blaschke_pole":
            mult = (r_grid + 0.5j) / (r_grid - 0.5j)
        else:
            raise ValueError(twist)
        unitarity_err = float(np.max(np.abs(np.abs(mult) - 1.0)))
        # Check B(-r) = conj(B(r)) on all paired non-Nyquist FFT frequencies k = 1 .. N/2 - 1
        half = len(r_grid) // 2
        cpt_err = float(np.max(np.abs(mult[len(r_grid) - np.arange(1, half)] - np.conj(mult[1:half]))))
        psi = np.real(np.fft.ifft(np.fft.fft(psi_std) * mult))

    m_minus = (u > u_min) & (u < -L)
    m_mid = (u >= -L) & (u < L1)
    m_gt = (u >= L1) & (u <= v_max)
    m_lt = (u > u_min) & (u < L1)
    m_mid_gt = m_mid | m_gt

    psi_minus = np.where(m_minus, psi, 0.0)
    psi_mid = np.where(m_mid, psi, 0.0)
    psi_gt = np.where(m_gt, psi, 0.0)
    psi_lt = np.where(m_lt, psi, 0.0)

    max_shift = max(v_max + L, L1 - u_min)
    Q_lim = int(math.ceil(math.exp(max_shift)))
    w_arr, lq_arr = build_prime_powers(M, Q_lim)
    N_lim = int(math.ceil(math.exp(v_max + L)))
    rn_w, rn_l = build_rough_integers(ps, N_lim)

    RM_psigt_full = np.zeros_like(u)
    RM_psigt_full[m_mid_gt] = apply_shift_sum(u, du, psi_gt, m_mid_gt, rn_w, rn_l, sign=+1)

    ImR_psigt = np.where(m_gt, psi_gt - RM_psigt_full, 0.0)
    IpR_psigt = np.where(m_gt, psi_gt + RM_psigt_full, 0.0)

    Lam_ImR = np.zeros_like(u)
    Lam_ImR[m_mid_gt] = apply_shift_sum(u, du, ImR_psigt, m_mid_gt, w_arr, lq_arr, sign=+1, max_s=v_max + L)

    # Direct J R_M f and J R_M^log f on [L1, v_max]
    idx_gt = np.nonzero(m_gt)[0]
    u_gt = u[idx_gt]
    JRf_gt = np.zeros_like(u_gt)
    JRlog_gt = np.zeros_like(u_gt)
    u0 = u[0]
    Ng = len(u)
    for k in range(0, len(rn_l), 256):
        sh = rn_l[k : k + 256, None]
        wt = rn_w[k : k + 256, None]
        pos = (sh - u_gt[None, :] - u0) / du
        i0 = np.floor(pos).astype(np.int32)
        frac = pos - i0
        valid = (i0 >= 0) & (i0 + 1 < Ng)
        i0c = np.clip(i0, 0, Ng - 2)
        vals = np.where(valid, (1.0 - frac) * f_vals[i0c] + frac * f_vals[i0c + 1], 0.0)
        JRf_gt += np.sum(wt * vals, axis=0)
        JRlog_gt += np.sum((sh * wt) * vals, axis=0)

    T_cay = float(np.sum(JRlog_gt * ImR_psigt[m_gt]) * du)

    m_neg_wide = (u >= -30.0) & (u < -L)
    C_negL = float(np.sum(np.exp(0.5 * u[m_neg_wide]) * psi[m_neg_wide]) * du)
    C_mid = float(np.sum(np.exp(0.5 * u[m_mid]) * psi[m_mid]) * du)
    C_L1 = C_negL + C_mid
    C_gt = float(np.sum(np.exp(0.5 * u[m_gt]) * psi[m_gt]) * du)

    Lam_psi_lt = apply_shift_sum(u, du, psi_lt, m_minus, w_arr, lq_arr, sign=+1, max_s=L1 - u_min)
    Lam_psi_minus = apply_shift_sum(u, du, psi_minus, m_minus, w_arr, lq_arr, sign=+1, max_s=-L - u_min)
    Lam_psi_mid = apply_shift_sum(u, du, psi_mid, m_minus, w_arr, lq_arr, sign=+1, max_s=L1 - u_min)

    u_m = u[m_minus]
    psi_m = psi[m_minus]
    P_Lam_ren = float(np.sum(psi_m * (Lam_psi_lt - C_L1 * np.exp(-0.5 * u_m))) * du)
    S_mm_ren = float(np.sum(psi_m * (Lam_psi_minus - C_negL * np.exp(-0.5 * u_m))) * du)
    S_cross_ren = float(np.sum(psi_m * (Lam_psi_mid - C_mid * np.exp(-0.5 * u_m))) * du)

    # Independent middle-seam adjoint check: <psi_mid, Lambda_M^{*,ren} psi_-> on [-L, L1)
    Lam_star_minus = apply_shift_sum(u, du, psi_minus, m_mid, w_arr, lq_arr, sign=-1, max_s=L1 - u_min)
    I_neg = float(np.sum(np.exp(-0.5 * u_m) * psi_m) * du)
    u_mid = u[m_mid]
    Lam_star_ren = Lam_star_minus - np.exp(0.5 * u_mid) * I_neg
    S_cross_adj = float(np.sum(psi_mid[m_mid] * Lam_star_ren) * du)
    rel_adj = abs(S_cross_ren - S_cross_adj) / max(1e-12, abs(S_cross_ren))

    S_mid_gt = float(np.sum(psi_mid[m_mid] * Lam_ImR[m_mid]) * du)
    S_seam_ren = S_mid_gt + S_cross_ren
    S_mid_R = float(np.sum(RM_psigt_full[m_mid] * Lam_ImR[m_mid]) * du)
    S_gt = float(np.sum(IpR_psigt[m_gt] * Lam_ImR[m_gt]) * du)

    Jf_mid = interp(f_vals, -u_mid)
    err_mid = float(np.linalg.norm(Jf_mid - (psi_mid[m_mid] + RM_psigt_full[m_mid])) / max(1e-12, np.linalg.norm(Jf_mid)))
    err_R = float(np.linalg.norm(JRf_gt - IpR_psigt[m_gt]) / max(1e-12, np.linalg.norm(JRf_gt)))
    tail_JRf = float(np.max(np.abs(JRf_gt[u_gt >= 6.0])))

    # e^{v/2} moment check for m = 0..pi(M)+1
    m_box = (u >= -30.0) & (u <= v_max)
    mom_rel = []
    for m_ord in range(len(ps) + 2):
        ig = (u[m_box] ** m_ord) * np.exp(0.5 * u[m_box]) * psi[m_box]
        mom_rel.append(abs(float(np.sum(ig) * du)) / max(1e-12, float(np.sum(np.abs(ig)) * du)))

    lhs = T_cay + P_Lam_ren
    rhs = S_seam_ren + S_mid_R + S_gt + S_mm_ren
    rel = abs(lhs - rhs) / max(1e-12, abs(T_cay) + abs(P_Lam_ren))

    return {
        "label": label,
        "err_mid": err_mid,
        "err_R": err_R,
        "tail_JRf": tail_JRf,
        "T_cay": T_cay,
        "P_Lam_ren": P_Lam_ren,
        "sum": lhs,
        "S_seam_ren": S_seam_ren,
        "S_mid_gt": S_mid_gt,
        "S_cross_ren": S_cross_ren,
        "S_cross_adj": S_cross_adj,
        "rel_adj": rel_adj,
        "S_mid_R": S_mid_R,
        "S_gt": S_gt,
        "S_mm_ren": S_mm_ren,
        "rel": rel,
        "mom_rel": mom_rel,
        "unitarity_err": unitarity_err,
        "cpt_err": cpt_err,
    }


def main():
    N_grid = 1 << 16
    U_grid = 48.0
    u = np.linspace(-U_grid, U_grid, N_grid, endpoint=False)
    du = u[1] - u[0]
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N_grid, d=du)

    print("=== THEOREM 1: PNT-RENORMALIZED 4-TERM MIDDLE-SEAM DECOMPOSITION & ADJOINT CHECK ===")
    thm1_cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6),
        ("M=3 pn6", 3, 0.75, V.f_pn6),
        ("M=5 pn6", 5, 0.90, V.f_pn6),
        ("M=3 cos30", 3, 0.75, lambda x, aa: f_cos_pn(x, aa, 30.0)),
        ("M=5 odd V0", 5, 0.90, f_odd_v0),
    ]
    for lbl, M, a, fn in thm1_cases:
        res = analyze_case(lbl, M, a, fn, u, r_grid, du, u_min=-8.5, v_max=8.0)
        print(
            f"  {lbl:12s} | T_cay={res['T_cay']:+10.4f} P_Lam^r={res['P_Lam_ren']:+10.4f} sum={res['sum']:+10.4f} | "
            f"S_seam^r={res['S_seam_ren']:+9.4f} (mid={res['S_mid_gt']:+9.4f}, cr={res['S_cross_ren']:+9.4f}, adj_err={res['rel_adj']:.2e}) | "
            f"S_mR={res['S_mid_R']:+9.4f} S_>={res['S_gt']:+8.4f} S_--^r={res['S_mm_ren']:+9.4f} | rel={res['rel']:.2e}"
        )
        assert res["rel"] < 5e-4, f"{lbl}: 4-term decomposition mismatch {res['rel']}"
        assert res["rel_adj"] < 5e-4, f"{lbl}: adjoint mismatch {res['rel_adj']}"

    print("\n--- Convergence of renormalized 4 terms on M=3 pn6 as u_min -> -infty ---")
    for u_min in (-6.5, -8.5, -10.0):
        res = analyze_case(f"u_min={u_min}", 3, 0.75, V.f_pn6, u, r_grid, du, u_min=u_min, v_max=8.0)
        print(
            f"  u_min={u_min:5.1f} | T_cay+P_Lam^r={res['sum']:+8.4f} | "
            f"S_seam^r={res['S_seam_ren']:+8.4f} (cr={res['S_cross_ren']:+8.4f}) "
            f"S_mR={res['S_mid_R']:+8.4f} S_>={res['S_gt']:+7.4f} S_--^r={res['S_mm_ren']:+8.4f} | rel={res['rel']:.2e}"
        )
        assert res["rel"] < 1e-6

    print("\n=== THEOREM 2: POLE-NEUTRALITY CONSUMPTION AUDIT (f_hat(+i/2)=0 vs f_hat(-i/2)=0) ===")
    r_plus = analyze_case("1side(+i/2=0)", 3, 0.75, f_onesided_plus, u, r_grid, du, u_min=-8.5, v_max=8.0)
    r_minus = analyze_case("1side(-i/2=0)", 3, 0.75, f_onesided_minus, u, r_grid, du, u_min=-8.5, v_max=8.0)
    for res in (r_plus, r_minus):
        moms = ", ".join(f"m={i}:{v:.2e}" for i, v in enumerate(res["mom_rel"]))
        print(
            f"  {res['label']:14s} | tailJRf={res['tail_JRf']:.2e} err_mid={res['err_mid']:.2e} err_R={res['err_R']:.2e} | "
            f"T_cay+P_Lam^r={res['sum']:+8.4f} rel={res['rel']:.2e} | moms=[{moms}]"
        )
    # One-sided (+i/2=0) MUST pass decay, intertwining, m=0..pi(M) moment vanishing, and 4-term identity
    assert r_plus["tail_JRf"] < 1e-3
    assert r_plus["err_mid"] < 1e-3 and r_plus["err_R"] < 1e-3
    assert r_plus["rel"] < 1e-4
    assert max(r_plus["mom_rel"][:3]) < 1e-4  # m = 0, 1, 2 (pi(3)=2) forced by S_3 alone!
    assert r_plus["mom_rel"][3] > 1e-2        # m = pi(3)+1 = 3 does NOT vanish when f_hat(-i/2) != 0!
    # Reversed one-sided (-i/2=0) MUST blow up J R_M f and fail right-tail intertwining at O(1)
    assert r_minus["tail_JRf"] > 10.0
    assert r_minus["err_R"] > 0.5 and r_minus["err_mid"] > 0.05

    print("\n=== THEOREM 3: TWISTED-REFLECTION OBSTRUCTION / FALSIFIERS (M=3 pn6) ===")
    for tw_lbl, tw in [
        ("sign-twist (-S_3)", "sign"),
        ("Blaschke B_0.7 S_3", "blaschke_0.7"),
        ("Blaschke B_pole S_3", "blaschke_pole"),
    ]:
        rt = analyze_case(tw_lbl, 3, 0.75, V.f_pn6, u, r_grid, du, u_min=-8.5, v_max=8.0, twist=tw)
        print(
            f"  {tw_lbl:20s} | unit_err={rt['unitarity_err']:.1e} cpt_err={rt['cpt_err']:.1e} "
            f"tailJRf={rt['tail_JRf']:.2e} mom0={rt['mom_rel'][0]:.2e} | "
            f"err_mid={rt['err_mid']:.3f} err_R={rt['err_R']:.3f} | "
            f"T_cay+P_Lam^r={rt['sum']:+8.3f} rel={rt['rel']:.2e}"
        )
        assert rt["unitarity_err"] < 1e-13 and rt["cpt_err"] < 1e-13
        assert rt["tail_JRf"] < 1e-3
        assert rt["mom_rel"][0] < 1e-4
        assert rt["err_mid"] > 0.1 and rt["err_R"] > 0.1
        assert rt["sum"] < 0.0  # Flips sign negative!

    print("\nALL CHECKS AND FALSIFIERS PASSED.")


if __name__ == "__main__":
    main()
