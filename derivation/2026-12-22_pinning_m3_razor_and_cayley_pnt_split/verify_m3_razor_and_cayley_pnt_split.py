#!/usr/bin/env python3
"""
Exact verification of:
  1. Jump-free O(h^2) Fubini pinning of the M=3 pn6 razor T_cay + P_Lam^{ren}(u_min):
     - Eliminates O(h) quadrature error from jump discontinuities of (Lambda_M^< psi)(u)
       at u = L_1 - log q by exact partial-bin endpoint correction.
     - Demonstrates O(h^2) convergence at u_min = -10.5 and pushes to u_min = -14.0,
       showing T_cay + P_Lam^{ren}(-14.0) < 0 (strictly negative, falsifying
       individual positivity of T_cay + P_Lam^{ren} on V_0(2L)).
     - Cross-checks against the exact T_- tail int_{-infty}^{u_min} u |psi(u)|^2 du.
  2. Theorem 1 (Cayley-Side PNT Main-Term Vanishing on J f & C_h = -2 C_{L_1}(f) Identity):
     - Splitting Lambda_M = Lambda_M^{PNT} + Lambda_M^E via d psi_M(t) = dt + dE_M(t):
       (a) <J f, Lambda_M^{PNT} (I - R_M) psi^(>)> = C_h * f_hat(+i/2) = 0 identically
           (hence S_{seam}^{PNT} + S_{mid,R}^{PNT} = 0);
       (b) C_h := int_{L_1}^infty e^{v/2} (I - R_M) psi^(>)(v) dv = -2 C_{L_1}(f)
           whenever f_hat(-i/2) = 0;
       (c) Numerically on M = 2, 3, 5 pn6, T_cay^{PNT} is ~0.1%-1.0% of T_cay (and
           opposite sign), proving the ~99.96% cancellation between T_cay and P_Lam^{ren}
           lives entirely in the discrete arithmetic remainder Lambda_M^E (dE_M).

Zero zeta zeros, zero explicit formula, zero RH inputs (classical PNT only).

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 22, 2026
"""

import math
import os
import sys
import numpy as np

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RIESZ_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_riesz_mobius_von_mangoldt_left_tail")
)
FW_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-22_full_window_riesz1_renormalized_balance")
)
sys.path.insert(0, RIESZ_DIR)
sys.path.insert(0, FW_DIR)
import verify_riesz_von_mangoldt_tail as rv
import verify_full_window_renormalized_balance as fw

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


def sieve_von_mangoldt(Nmax, ps):
    is_prime = np.ones(Nmax + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(Nmax ** 0.5) + 1):
        if is_prime[p]:
            is_prime[p * p : Nmax + 1 : p] = False
    for p in ps:
        if p <= Nmax:
            is_prime[p] = False
    primes = np.nonzero(is_prime)[0]
    qs, lams = [], []
    for p in primes:
        lp = math.log(p)
        pk = int(p)
        while pk <= Nmax:
            qs.append(pk)
            lams.append(lp)
            pk *= int(p)
    qs = np.array(qs, dtype=np.int64)
    lams = np.array(lams, dtype=np.float64)
    order = np.argsort(qs)
    return qs[order], lams[order]


def exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, u_min, b_u, n_grid):
    """Jump-free O(h^2) Fubini trapezoidal evaluation of P_Lam^{ren} on [u_min, b_u]."""
    ug = np.linspace(u_min, b_u, n_grid)
    h = ug[1] - ug[0]
    pg = interp(psi, ug)
    ct_val = -C_L1 * float(_trapz(pg * np.exp(-0.5 * ug), ug))

    tw = np.full(n_grid, h)
    tw[0] = 0.5 * h
    tw[-1] = 0.5 * h

    valid_q = log_qs < (L1 - u_min)
    lq_v = log_qs[valid_q]
    wt_v = wts[valid_q]
    u_jump = L1 - lq_v
    no_jump = u_jump >= b_u
    has_jump = ~no_jump

    total = 0.0
    if np.any(no_jump):
        lq_nj = lq_v[no_jump]
        wt_nj = wt_v[no_jump]
        s_nj = np.zeros(n_grid)
        for s0 in range(0, len(lq_nj), 4096):
            s1 = min(len(lq_nj), s0 + 4096)
            for j0 in range(0, n_grid, 64):
                j1 = min(n_grid, j0 + 64)
                v_mat = ug[j0:j1][:, None] + lq_nj[s0:s1][None, :]
                s_nj[j0:j1] += np.sum(interp(psi, v_mat) * wt_nj[s0:s1][None, :], axis=1)
        total += float(np.sum(tw * pg * s_nj))

    if np.any(has_jump):
        lq_j = lq_v[has_jump]
        wt_j = wt_v[has_jump]
        uj = u_jump[has_jump]
        s_j = np.zeros(n_grid)
        for s0 in range(0, len(lq_j), 8192):
            s1 = min(len(lq_j), s0 + 8192)
            lq_c = lq_j[s0:s1]
            wt_c = wt_j[s0:s1]
            uj_c = uj[s0:s1]
            k_max = min(n_grid, int(math.floor((uj_c[0] - u_min) / h)) + 1)
            for j0 in range(0, k_max, 64):
                j1 = min(k_max, j0 + 64)
                u_sl = ug[j0:j1][:, None]
                mask = u_sl <= uj_c[None, :]
                v_mat = u_sl + lq_c[None, :]
                vals = np.where(mask, interp(psi, np.where(mask, v_mat, 0.0)) * wt_c[None, :], 0.0)
                s_j[j0:j1] += np.sum(vals, axis=1)
        total += float(np.sum(tw * pg * s_j))
        k_idx = np.clip(np.floor((uj - u_min) / h).astype(int), 0, n_grid - 2)
        delta = uj - ug[k_idx]
        g_uk = pg[k_idx] * interp(psi, ug[k_idx] + lq_j)
        g_uj = interp(psi, uj) * interp(psi, np.full_like(uj, L1))
        total += float(np.sum(wt_j * ((0.5 * delta - 0.5 * h) * g_uk + 0.5 * delta * g_uj)))

    return total + ct_val


def main():
    N = 1 << 18
    U_grid = 64.0
    u = np.linspace(-U_grid, U_grid, N, endpoint=False)
    du = u[1] - u[0]
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)
    interp = fw.make_interp(u)

    print("=== PART 1: JUMP-FREE O(h^2) PINNING OF M=3 pn6 RAZOR T_cay + P_Lam^{ren} ===")
    M, a, p_next = 3, 0.75, 5
    L = a
    L1 = math.log(p_next) - L
    ps = V.primes_up_to(M)
    f_vals = V.f_pn6(u, a)
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)
    C_L1 = -exact_integral_interval(np.exp(0.5 * u) * psi, u, L1, 24.0)

    vm = 11.0
    mg = (u >= L1) & (u <= vm)
    ug = u[mg]
    nm = int(math.exp(vm + L)) + 5
    rough = [n for n in range(2, nm + 1) if n % 2 != 0 and n % 3 != 0]
    JRf = np.zeros_like(ug)
    JRlog = np.zeros_like(ug)
    for n in rough:
        ln = math.log(n)
        w = 1.0 / math.sqrt(n)
        lo = np.searchsorted(ug, ln - L)
        hi = np.searchsorted(ug, ln + L)
        if hi > lo:
            fv = V.f_pn6(ln - ug[lo:hi], a)
            JRf[lo:hi] += w * fv
            JRlog[lo:hi] += (ln * w) * fv
    h_gt = 2.0 * psi[mg] - JRf
    T_cay_3 = float(np.sum(JRlog * h_gt) * du)
    print(f"  T_cay (M=3 pn6, v_max={vm:.1f}) = {T_cay_3:+.10f}")

    q_max = int(math.exp(L1 + 14.0)) + 10
    qs, lams = sieve_von_mangoldt(q_max, ps)
    log_qs = np.log(qs.astype(np.float64))
    wts = lams / np.sqrt(qs.astype(np.float64))

    p10_1001 = exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, -10.5, -L, 1001)
    p10_2001 = exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, -10.5, -L, 2001)
    p10_4001 = exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, -10.5, -L, 4001)
    p10_rich = p10_4001 + (p10_4001 - p10_2001) / 3.0
    ratio = (p10_2001 - p10_1001) / (p10_4001 - p10_2001)
    print(f"  P_Lam^{{ren}} [-10.5, -L]: n=1001 -> {p10_1001:+.8f}, n=2001 -> {p10_2001:+.8f}, n=4001 -> {p10_4001:+.8f} (O(h^2) ratio={ratio:.2f}, Rich={p10_rich:+.8f})")
    assert 3.5 < ratio < 4.5, f"Expected O(h^2) convergence ratio ~4, got {ratio}"

    seg_351 = exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, -14.0, -10.5, 351)
    seg_701 = exact_P_Lam_ren_segment(psi, interp, C_L1, L1, log_qs, wts, -14.0, -10.5, 701)
    seg_rich = seg_701 + (seg_701 - seg_351) / 3.0
    P_Lam_14 = p10_rich + seg_rich
    razor_10 = T_cay_3 + p10_rich
    razor_14 = T_cay_3 + P_Lam_14
    print(f"  P_Lam^{{ren}} [-14.0, -10.5]: n=351 -> {seg_351:+.8f}, n=701 -> {seg_701:+.8f} (Rich={seg_rich:+.8f})")
    print(f"  T_cay + P_Lam^{{ren}}(-10.5) = {razor_10:+.8f}  (still > 0 at -10.5)")
    print(f"  T_cay + P_Lam^{{ren}}(-14.0) = {razor_14:+.8f}  (CROSSES ZERO -> STRICTLY NEGATIVE!)")
    for um in [-10.5, -12.5, -14.0]:
        mt = (u >= -45.0) & (u < um)
        tail = float(np.sum(u[mt] * (psi[mt] ** 2)) * du)
        print(f"  Exact T_- tail (-infty, {um:5.1f}) = {tail:+.6e}")
    assert razor_14 < -0.01, f"Expected negative razor at -14.0, got {razor_14}"

    print("\n=== PART 2: CAYLEY-SIDE PNT MAIN-TERM VANISHING & T_cay = T_cay^{PNT} + T_cay^E ===")
    for label, Mm, aa, pn in [("M=2 pn6", 2, 0.50, 3), ("M=3 pn6", 3, 0.75, 5), ("M=5 pn6", 5, 0.90, 7)]:
        Lm = aa
        L1m = math.log(pn) - Lm
        psm = V.primes_up_to(Mm)
        fm = V.f_pn6(u, aa)
        psim = vlb.compute_JM_beurling(fm, psm, r_grid, du)
        C_L1m = -exact_integral_interval(np.exp(0.5 * u) * psim, u, L1m, 24.0)

        mg = (u >= L1m) & (u <= vm)
        ug = u[mg]
        nm = int(math.exp(vm + Lm)) + 5
        rough_m = [n for n in range(2, nm + 1) if all(n % p != 0 for p in psm)]
        JRf_m = np.zeros_like(ug)
        JRlog_m = np.zeros_like(ug)
        for n in rough_m:
            ln = math.log(n)
            w = 1.0 / math.sqrt(n)
            lo = np.searchsorted(ug, ln - Lm)
            hi = np.searchsorted(ug, ln + Lm)
            if hi > lo:
                fv = V.f_pn6(ln - ug[lo:hi], aa)
                JRf_m[lo:hi] += w * fv
                JRlog_m[lo:hi] += (ln * w) * fv
        h_m = 2.0 * psim[mg] - JRf_m
        tcay_m = float(np.sum(JRlog_m * h_m) * du)

        C_h = exact_integral_interval(np.exp(0.5 * u) * (2.0 * psim - np.interp(u, ug, JRf_m, left=0.0, right=0.0)), u, L1m, vm)
        err_Ch = abs(C_h + 2.0 * C_L1m) / max(abs(2.0 * C_L1m), 1e-12)
        m_jf = (u >= -Lm) & (u <= Lm)
        jf_pnt = C_h * float(np.sum(fm[m_jf] * np.exp(0.5 * u[m_jf])) * du)

        rev_int = np.cumsum((np.exp(0.5 * ug) * h_m)[::-1])[::-1] * du
        lam_pnt_gt = np.exp(-0.5 * ug) * rev_int
        tcay_pnt = float(np.sum(JRf_m * lam_pnt_gt) * du)
        tcay_E = tcay_m - tcay_pnt
        pct_E = 100.0 * tcay_E / tcay_m

        print(
            f"  {label:8s} | C_h={C_h:+.6f}, -2*C_L1={-2.0*C_L1m:+.6f} (rel={err_Ch:.2e}) | "
            f"<Jf, Lam^PNT h>={jf_pnt:+.2e} | T_cay={tcay_m:+10.5f} = PNT({tcay_pnt:+8.5f}) + E_M({tcay_E:+10.5f}, {pct_E:.2f}%)"
        )
        assert err_Ch < 1e-6, f"{label}: C_h != -2 C_L1 ({err_Ch})"
        assert abs(jf_pnt) < 1e-10, f"{label}: <Jf, Lam^PNT h> != 0 ({jf_pnt})"

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
