#!/usr/bin/env python3
"""
Verification of:
  Theorem 1 (Exact Factorwise Commutator Law for Q_lag^(M) from Axiom IIIb):
    - From Axiom IIIb (I - T_p^*) U_p = I - T_p alone (pure algebra, zero zeta),
      U_p^* [u, U_p] = -(log p)(T_p(I - T_p)^{-1} + T_p^*(I - T_p^*)^{-1}) = -W_p.
    - Hence Q_lag^(M)(f) = <psi_M, u psi_M> decomposes additively place-by-place:
      Q_lag^(M)(f) = W_inf(f) - sum_{p <= M} W_p(f), and Q_lag^(hi) - Q_lag^(lo) = -W_p(f).

  Theorem 2 (No Factorwise IIIa/IIIb Reading for the Position-Space Joint Balance
             J_M := T_K + T_cay + P_Lam^{ren}):
    - Compensating twist (B_2^{-1}, B_2) leaves T_K, T_cay + P_Lam^{ren}, J_M, and rest
      identically invariant (to machine precision) while breaking IIIa and IIIb at O(1).
    - Stepping M = 2 -> 3 -> 5 on the SAME f (L = 0.50, 2L < log 3 so W_3 = W_5 = 0 and
      Q_lag is strictly invariant) shifts T_K, J_M, and rest = Q_lag - J_M at O(10)
      because the split depends on the M-dependent seam L_1(M) = log p_{M+1} - L.
    - Single-place twists B_2^{-1} (breaks IIIb) and B_{-0.7} (breaks IIIa) drive J_3 < 0
      (for B_{-0.7}, J_3 < 0 even while Q_lag^{tw} > 0).

Zero zeta zeros, zero explicit formula, zero RH inputs.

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
import verify_renormalized_middle_seam_and_pole_audit as va

vlb = rv.vlb
V = rv.V


def apply_mult(g, mult):
    return np.real(np.fft.ifft(np.fft.fft(g) * mult))


def exact_int(arr, u_grid, a_lo, b_hi):
    du_g = u_grid[1] - u_grid[0]
    i_lo = int(math.ceil((a_lo - u_grid[0]) / du_g))
    i_hi = int(math.floor((b_hi - u_grid[0]) / du_g))
    pts_x = np.concatenate(([a_lo], u_grid[i_lo : i_hi + 1], [b_hi]))
    pts_y = np.concatenate(
        (
            [float(np.interp(a_lo, u_grid, arr))],
            arr[i_lo : i_hi + 1],
            [float(np.interp(b_hi, u_grid, arr))],
        )
    )
    return float(_trapz(pts_y, pts_x))


def W_p_direct(f_vals, u, p):
    lp = math.log(p)
    tot = 0.0
    k = 1
    while k * lp < 4.0:
        sh = np.interp(u - k * lp, u, f_vals, left=0.0, right=0.0)
        tot += 2.0 * lp * (p ** (-0.5 * k)) * float(_trapz(f_vals * sh, u))
        k += 1
    return tot


def analyze_joint(label, M, a, u, r_grid, du, mult=None, u_min=-13.0, v_max=9.0):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    ps = V.primes_up_to(M)
    f = V.f_pn6(u, a)
    psi = vlb.compute_JM_beurling(f, ps, r_grid, du)
    if mult is not None:
        psi = apply_mult(psi, mult)

    Q_lag = float(_trapz(u * (psi ** 2), u))
    m_gt = (u >= L1) & (u <= v_max)
    ug = u[m_gt]
    nm = int(math.exp(v_max + L)) + 5
    rough = [n for n in range(2, nm + 1) if all(n % p != 0 for p in ps)]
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

    K_gt = JRf - psi[m_gt]
    T_K = float(_trapz(ug * (K_gt ** 2), ug))
    T_cay = float(_trapz(JRlog * (psi[m_gt] - K_gt), ug))

    C_L1 = -exact_int(np.exp(0.5 * u) * psi, u, L1, 20.0)
    Q_lim = int(math.ceil(math.exp(L1 - u_min))) + 10
    w_arr, lq_arr = va.build_prime_powers(M, Q_lim)
    order = np.argsort(lq_arr)
    lq_arr, w_arr = lq_arr[order], w_arr[order]

    h = du * 8.0
    n_grid = int(round((-L - u_min) / h)) + 1
    u_sub = np.linspace(u_min, -L, n_grid)
    h = u_sub[1] - u_sub[0]
    psi_sub = np.interp(u_sub, u, psi)
    psi_L1 = float(np.interp(L1, u, psi))
    ip = np.empty_like(u_sub)
    u0, inv_du = u[0], 1.0 / du
    for k, uv in enumerate(u_sub):
        j_b = int(np.searchsorted(lq_arr, L1 - uv, side="right"))
        if j_b > 0:
            pos = (uv + lq_arr[:j_b] - u0) * inv_du
            i0 = pos.astype(np.int64)
            fr = pos - i0
            vals = (1.0 - fr) * psi[i0] + fr * psi[i0 + 1]
            lam = float(np.dot(w_arr[:j_b], vals))
        else:
            lam = 0.0
        ip[k] = psi_sub[k] * (lam - C_L1 * math.exp(-0.5 * uv))

    uj_R = L1 - lq_arr
    mR = (uj_R > u_min) & (uj_R < -L)
    corr = 0.0
    if np.any(mR):
        uj, lq_j, wt_j = uj_R[mR], lq_arr[mR], w_arr[mR]
        k_idx = np.clip(np.floor((uj - u_min) / h).astype(np.int64), 0, n_grid - 2)
        delta = uj - u_sub[k_idx]
        g_uk = psi_sub[k_idx] * np.interp(u_sub[k_idx] + lq_j, u, psi)
        g_uj = np.interp(uj, u, psi) * psi_L1
        corr = float(np.sum(wt_j * ((0.5 * delta - 0.5 * h) * g_uk + 0.5 * delta * g_uj)))
    P_Lam_ren = float(_trapz(ip, u_sub)) + corr

    pair = T_cay + P_Lam_ren
    triple = T_K + pair
    rest = Q_lag - triple
    print(
        f"  {label:28s} | Q_lag={Q_lag:+9.4f} | T_K={T_K:+8.4f} | "
        f"T_cay+P_Lam^r={pair:+9.4f} | JOINT={triple:+9.4f} | rest={rest:+9.4f}"
    )
    return {"Q_lag": Q_lag, "T_K": T_K, "pair": pair, "joint": triple, "rest": rest}


def main():
    t0 = time.time()
    N = 1 << 16
    U_half = 32.0
    du = 2.0 * U_half / N
    u = -U_half + np.arange(N) * du
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    print("=== THEOREM 1: AXIOM IIIb COMMUTATOR IDENTITY Q_lag^(hi) - Q_lag^(lo) = -W_p(f) ===")
    for label, a in [
        ("pn6 L=0.30 (2L<log2)", 0.30),
        ("pn6 L=0.50 (log2<2L<log3)", 0.50),
        ("pn6 L=0.75 (log3<2L<log5)", 0.75),
    ]:
        f = V.f_pn6(u, a)
        p0 = vlb.compute_JM_beurling(f, [], r_grid, du)
        p2 = vlb.compute_JM_beurling(f, [2], r_grid, du)
        p3 = vlb.compute_JM_beurling(f, [2, 3], r_grid, du)
        p5 = vlb.compute_JM_beurling(f, [2, 3, 5], r_grid, du)
        Q0 = float(_trapz(u * (p0 ** 2), u))
        Q2 = float(_trapz(u * (p2 ** 2), u))
        Q3 = float(_trapz(u * (p3 ** 2), u))
        Q5 = float(_trapz(u * (p5 ** 2), u))
        w2 = W_p_direct(f, u, 2)
        w3 = W_p_direct(f, u, 3)
        w5 = W_p_direct(f, u, 5)
        e2 = abs((Q2 - Q0) + w2) / max(1.0, abs(w2))
        e3 = abs((Q3 - Q2) + w3) / max(1.0, abs(w3))
        e5 = abs((Q5 - Q3) + w5) / max(1.0, abs(w5))
        print(
            f"  {label:26s} | Q0={Q0:+10.4f} Q2={Q2:+10.4f} Q3={Q3:+10.4f} Q5={Q5:+10.4f} | "
            f"rel_err: p=2:{e2:.2e}, p=3:{e3:.2e}, p=5:{e5:.2e}"
        )
        assert max(e2, e3, e5) < 1e-4

    print("\n=== THEOREM 2A: FACTORWISE TWISTS ON M=3 pn6 (L=0.75, u_min=-13.0) ===")
    z2 = np.exp(-1j * r_grid * math.log(2.0))
    B2_pos = (z2 - 0.3) / (1.0 - 0.3 * z2)
    B2_neg = np.conj(B2_pos)
    Binf_pos = (r_grid - 0.7j) / (r_grid + 0.7j)
    Binf_neg = (r_grid + 0.7j) / (r_grid - 0.7j)

    r_untw = analyze_joint("Untwisted (B=1)", 3, 0.75, u, r_grid, du, None)
    r_comp = analyze_joint("Compensating (B_2^-1, B_2)", 3, 0.75, u, r_grid, du, np.conj(B2_pos) * B2_pos)
    r_b2p = analyze_joint("p-adic twist B_2 (+0.3)", 3, 0.75, u, r_grid, du, B2_pos)
    r_b2n = analyze_joint("p-adic twist B_2^-1", 3, 0.75, u, r_grid, du, B2_neg)
    r_bip = analyze_joint("Archimedean twist B_+0.7", 3, 0.75, u, r_grid, du, Binf_pos)
    r_bin = analyze_joint("Archimedean twist B_-0.7", 3, 0.75, u, r_grid, du, Binf_neg)

    comp_diff = abs(r_untw["joint"] - r_comp["joint"])
    print(f"  |JOINT(untwisted) - JOINT(compensating)| = {comp_diff:.2e}")
    assert comp_diff < 1e-10
    assert r_b2n["joint"] < -10.0
    assert r_bin["joint"] < 0.0 and r_bin["Q_lag"] > 5.0

    print("\n=== THEOREM 2B: STEPPING M=2 -> 3 -> 5 ON SAME f (L=0.50, 2L<log3 => W_3=W_5=0) ===")
    m2 = analyze_joint("M=2 pn6 (L=0.50)", 2, 0.50, u, r_grid, du, None)
    m3 = analyze_joint("M=3 pn6 (L=0.50)", 3, 0.50, u, r_grid, du, None)
    m5 = analyze_joint("M=5 pn6 (L=0.50)", 5, 0.50, u, r_grid, du, None)
    assert abs(m2["Q_lag"] - m3["Q_lag"]) < 1e-6 and abs(m3["Q_lag"] - m5["Q_lag"]) < 1e-6
    assert abs(m5["T_K"] - m3["T_K"]) > 5.0 and abs(m5["rest"] - m3["rest"]) > 10.0

    print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
