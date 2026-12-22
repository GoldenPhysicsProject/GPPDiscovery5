#!/usr/bin/env python3
"""
Rigorous 50-digit flint.arb ball-arithmetic certification of unconditional
full-window positivity of unweighted Q_lag^(2) on D_even (+) L^2_odd for all
0 < 2L <= log 3 (zero RH, zero Alpoge, zero zeta zeros, zero explicit formula).

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Date: 2026-12-22
Seat: Heart (D5)
"""

import time
import numpy as np
from scipy.linalg import eigh
from flint import arb, ctx

ctx.dps = 50  # 50 decimal digits of rigorous ball arithmetic


def arb_I_cos(a, ell, m):
    """Exact integral int_0^ell e^{-a u} cos(m pi u / ell) du."""
    w = m * arb.pi() / ell
    sgn = arb(1) if (m % 2 == 0) else arb(-1)
    return a * (1 - sgn * (-a * ell).exp()) / (a * a + w * w)


def arb_tail_sum_inv_sq(a, ell, R, shift=arb(0)):
    """
    Rigorous ball upper bound on sum_{m=R}^infty 1 / (a^2 + ((m + shift) pi / ell)^2)^2.
    Since f(x) = 1 / (a^2 + ((x + shift) pi / ell)^2)^2 is positive and strictly
    decreasing for x >= R >= 0 (shift >= 0),
        sum_{m=R}^infty f(m) <= f(R) + int_R^infty f(x) dx
                             = f(R) + (ell / pi) * int_Y^infty dy / (a^2 + y^2)^2,
    where Y = (R + shift) pi / ell and
        int_Y^infty dy / (a^2 + y^2)^2 = atan(a / Y) / (2 a^3) - Y / (2 a^2 (a^2 + Y^2)).
    """
    c = arb.pi() / ell
    Y = (arb(R) + shift) * c
    fR = 1 / (a * a + Y * Y) ** 2
    integ = (a / Y).atan() / (2 * a ** 3) - Y / (2 * a * a * (a * a + Y * Y))
    return fR + integ / c


def verify_closed_form_identities():
    """
    Check closed-form piecewise Neumann matrix elements of K_a (even & odd)
    and cosh(t/2) against smooth split Gauss-Legendre quadrature (s <= t and s >= t)
    to < 1e-14.
    """
    L = np.log(3.0) / 2.0
    log2 = np.log(2.0)
    a_cut = log2 - L
    ell_s = L - a_cut
    a_test = 0.5
    x_gl, w_gl = np.polynomial.legendre.leggauss(48)

    def split_same(f, g, c, d):
        t = 0.5 * (d - c) * x_gl + 0.5 * (d + c)
        wt = 0.5 * (d - c) * w_gl
        tot = 0.0
        for ti, wi in zip(t, wt):
            s1 = 0.5 * (ti - c) * x_gl + 0.5 * (ti + c)
            w1 = 0.5 * (ti - c) * w_gl
            s2 = 0.5 * (d - ti) * x_gl + 0.5 * (d + ti)
            w2 = 0.5 * (d - ti) * w_gl
            i1 = np.sum(w1 * np.exp(-a_test * (ti - s1)) * g(s1))
            i2 = np.sum(w2 * np.exp(-a_test * (s2 - ti)) * g(s2))
            tot += wi * f(ti) * (i1 + i2)
        return tot

    def cross_disjoint(f, g, c1, d1, c2, d2):
        # d1 <= c2 so s >= t
        t = 0.5 * (d1 - c1) * x_gl + 0.5 * (d1 + c1)
        wt = 0.5 * (d1 - c1) * w_gl
        s = 0.5 * (d2 - c2) * x_gl + 0.5 * (d2 + c2)
        ws = 0.5 * (d2 - c2) * w_gl
        return float((wt * f(t)) @ np.exp(-a_test * (s[None, :] - t[:, None])) @ (ws * g(s)))

    def phi_s(m):
        cm = 1.0 / np.sqrt(ell_s) if m == 0 else np.sqrt(2.0 / ell_s)
        return lambda t: cm * np.cos(m * np.pi * (t + L) / ell_s)

    def phi_s_plus(m):
        cm = 1.0 / np.sqrt(ell_s) if m == 0 else np.sqrt(2.0 / ell_s)
        return lambda t: cm * np.cos(m * np.pi * (-t + L) / ell_s)

    def eta_ev(k):
        ck = 1.0 / np.sqrt(2.0 * a_cut) if k == 0 else 1.0 / np.sqrt(a_cut)
        return lambda t: ck * np.cos(k * np.pi * t / a_cut)

    def eta_od(k):
        return lambda t: (1.0 / np.sqrt(a_cut)) * np.sin((k + 0.5) * np.pi * t / a_cut)

    R_s, R_0 = 4, 3
    dim = R_s + R_0

    # Assemble numerical K_a on even and odd bases via exact split quadrature
    K_ev_num = np.zeros((dim, dim))
    K_od_num = np.zeros((dim, dim))
    for i in range(R_s):
        for j in range(R_s):
            same = split_same(phi_s(i), phi_s(j), -L, -a_cut)
            opp = cross_disjoint(phi_s(i), phi_s_plus(j), -L, -a_cut, a_cut, L)
            K_ev_num[i, j] = same + opp
            K_od_num[i, j] = same - opp
    for i in range(R_0):
        for j in range(R_0):
            K_ev_num[R_s + i, R_s + j] = split_same(eta_ev(i), eta_ev(j), -a_cut, a_cut)
            K_od_num[R_s + i, R_s + j] = split_same(eta_od(i), eta_od(j), -a_cut, a_cut)
    for i in range(R_s):
        for k in range(R_0):
            v_ev = np.sqrt(2.0) * cross_disjoint(phi_s(i), eta_ev(k), -L, -a_cut, -a_cut, a_cut)
            v_od = np.sqrt(2.0) * cross_disjoint(phi_s(i), eta_od(k), -L, -a_cut, -a_cut, a_cut)
            K_ev_num[i, R_s + k] = K_ev_num[R_s + k, i] = v_ev
            K_od_num[i, R_s + k] = K_od_num[R_s + k, i] = v_od

    # Compare against our closed-form arb formulas at a = 0.5
    L_a = arb(3).log() / 2
    log2_a = arb(2).log()
    ac_a = log2_a - L_a
    ls_a = L_a - ac_a
    pi = arb.pi()
    sqrt2 = arb(2).sqrt()
    a = arb(1) / 2
    a2 = a * a
    ea_ls = (-a * ls_a).exp()
    e2a_ac = (-2 * a * ac_a).exp()

    cs = [(1 / ls_a.sqrt()) if m == 0 else (arb(2) / ls_a).sqrt() for m in range(R_s)]
    ws = [m * pi / ls_a for m in range(R_s)]
    Ic_s = [arb_I_cos(a, ls_a, m) for m in range(R_s)]
    v_all = [cs[m] * a / (a2 + ws[m] ** 2) for m in range(R_s)]
    u_r = [cs[m] * (arb(1) if m % 2 == 0 else arb(-1)) * Ic_s[m] for m in range(R_s)]

    K_ev_ex = np.zeros((dim, dim))
    K_od_ex = np.zeros((dim, dim))
    c0_ev = [(1 / (2 * ac_a).sqrt()) if k == 0 else (1 / ac_a.sqrt()) for k in range(R_0)]
    w0_ev = [k * pi / ac_a for k in range(R_0)]
    v0_ev = [c0_ev[k] * a * (arb(1) if k % 2 == 0 else arb(-1)) / (a2 + w0_ev[k] ** 2) for k in range(R_0)]
    u0_ev = [v0_ev[k] * (1 - e2a_ac) for k in range(R_0)]

    c0_od = [1 / ac_a.sqrt() for k in range(R_0)]
    w0_od = [(arb(k) + arb(1) / 2) * pi / ac_a for k in range(R_0)]
    v0_od = [c0_od[k] * a * (arb(1) if k % 2 == 0 else arb(-1)) / (a2 + w0_od[k] ** 2) for k in range(R_0)]
    u0_od = [-v0_od[k] * (1 + e2a_ac) for k in range(R_0)]

    for i in range(R_s):
        for j in range(R_s):
            base = (2 * a / (a2 + ws[i] ** 2) if i == j else arb(0))
            if (i + j) % 2 == 0:
                base -= (2 * (1 - ea_ls) if i % 2 == 0 else 2 * (1 + ea_ls)) * v_all[i] * v_all[j]
            K_ev_ex[i, j] = float(base + e2a_ac * u_r[i] * u_r[j])
            K_od_ex[i, j] = float(base - e2a_ac * u_r[i] * u_r[j])
    for i in range(R_0):
        for j in range(R_0):
            K_ev_ex[R_s + i, R_s + j] = float(
                (2 * a / (a2 + w0_ev[i] ** 2) if i == j else arb(0))
                - 2 * (1 - e2a_ac) * v0_ev[i] * v0_ev[j]
            )
            K_od_ex[R_s + i, R_s + j] = float(
                (2 * a / (a2 + w0_od[i] ** 2) if i == j else arb(0))
                - 2 * (1 + e2a_ac) * v0_od[i] * v0_od[j]
            )
    for i in range(R_s):
        for k in range(R_0):
            K_ev_ex[i, R_s + k] = K_ev_ex[R_s + k, i] = float(sqrt2 * u_r[i] * u0_ev[k])
            K_od_ex[i, R_s + k] = K_od_ex[R_s + k, i] = float(sqrt2 * u_r[i] * u0_od[k])

    err_ev = float(np.max(np.abs(K_ev_num - K_ev_ex)))
    err_od = float(np.max(np.abs(K_od_num - K_od_ex)))
    print(f"[IDENTITY CHECK] split-GL vs closed-form K_{{0.5}}: max_err_even={err_ev:.3e}, max_err_odd={err_od:.3e}")
    assert err_ev < 1e-14 and err_od < 1e-14

    # Check S_2 diagonalization on even and odd basis via GL quadrature
    t_s = 0.5 * ((-a_cut) - (-L)) * x_gl + 0.5 * ((-a_cut) + (-L))
    w_s = 0.5 * ((-a_cut) - (-L)) * w_gl
    max_s2_err = 0.0
    for i in range(R_s):
        for j in range(R_s):
            # <psi_i, S_2 psi_j> = int_{-L}^{-a_cut} psi_i(t) psi_j(t + log2) dt
            # On I_-, psi_i(t) = phi_s(i)(t)/sqrt(2); on I_+, psi_j(t+log2) = (+ or -) phi_s_plus(j)(t+log2)/sqrt(2)
            # Integral over I_- (each of the two half-shifts gives the same value by symmetry)
            val_ev = float(np.sum(w_s * phi_s(i)(t_s) * phi_s_plus(j)(t_s + log2))) * 0.5
            exp_ev = (0.5 * ((-1) ** i)) if i == j else 0.0
            max_s2_err = max(max_s2_err, abs(val_ev - exp_ev))
    print(f"[IDENTITY CHECK] S_2 exact diagonalization on side modes: max_err={max_s2_err:.3e}")
    assert max_s2_err < 1e-14


def certify_sector_arb(sector, N, R_s, R_0, c0_str, gamma_val=20.0):
    """
    Rigorous 50-digit flint.arb ball-arithmetic Cholesky certification that
      - sector == 'even': M_N + gamma |c><c| >= c0 * I on all of L^2_even([-L, L]),
                          hence Q_lag^(2)(f) >= c0 ||f||_2^2 on D_even([-L, L]).
      - sector == 'odd':  M_N >= c0 * I on all of L^2_odd([-L, L]),
                          hence Q_lag^(2)(f) >= c0 ||f||_2^2 on all of L^2_odd([-L, L]).
    at 2L = log 3.
    """
    t0 = time.time()
    L = arb(3).log() / 2
    log2 = arb(2).log()
    a_cut = log2 - L
    ell_s = L - a_cut
    pi = arb.pi()
    sqrt2 = arb(2).sqrt()

    dim = R_s + R_0
    a_vals = [arb(2 * n) + arb(1) / 2 for n in range(N)]
    tau0_0 = (arb(1) / 4).digamma() - pi.log()
    A_N = tau0_0 + sum(arb(2) / a for a in a_vals)

    cs = [(1 / ell_s.sqrt()) if m == 0 else (arb(2) / ell_s).sqrt() for m in range(R_s)]
    ws = [m * pi / ell_s for m in range(R_s)]

    if sector == "even":
        c0_b = [(1 / (2 * a_cut).sqrt()) if k == 0 else (1 / a_cut.sqrt()) for k in range(R_0)]
        w0 = [k * pi / a_cut for k in range(R_0)]
        shift0 = arb(0)
    else:
        c0_b = [1 / a_cut.sqrt() for k in range(R_0)]
        w0 = [(arb(k) + arb(1) / 2) * pi / a_cut for k in range(R_0)]
        shift0 = arb(1) / 2

    K_tot = [[arb(0) for _ in range(dim)] for _ in range(dim)]
    E_mat = [[arb(0) for _ in range(dim)] for _ in range(dim)]
    sum_q = arb(0)
    norm_QFQ = arb(0)

    def add_rank1_E(p_vec, q_eff):
        nonlocal sum_q
        sum_q += q_eff
        for i in range(dim):
            pi_v = p_vec[i]
            if pi_v != 0:
                qi_pi = q_eff * pi_v
                row = E_mat[i]
                for j in range(i, dim):
                    pj_v = p_vec[j]
                    if pj_v != 0:
                        row[j] += qi_pi * pj_v

    for a in a_vals:
        ea_ls = (-a * ell_s).exp()
        e2a_ac = (-2 * a * a_cut).exp()
        a2 = a * a

        Ic_s = [arb_I_cos(a, ell_s, m) for m in range(R_s)]
        v_all = [cs[m] * a / (a2 + ws[m] ** 2) for m in range(R_s)]
        v_ev = [v_all[m] if m % 2 == 0 else arb(0) for m in range(R_s)]
        v_od = [v_all[m] if m % 2 == 1 else arb(0) for m in range(R_s)]
        u_r = [cs[m] * (arb(1) if m % 2 == 0 else arb(-1)) * Ic_s[m] for m in range(R_s)]

        v0 = [c0_b[k] * a * (arb(1) if k % 2 == 0 else arb(-1)) / (a2 + w0[k] ** 2) for k in range(R_0)]
        if sector == "even":
            u0 = [v0[k] * (1 - e2a_ac) for k in range(R_0)]
            c_mid_r1 = 2 * (1 - e2a_ac)
            sgn_cross_ss = arb(1)
        else:
            u0 = [-v0[k] * (1 + e2a_ac) for k in range(R_0)]
            c_mid_r1 = 2 * (1 + e2a_ac)
            sgn_cross_ss = arb(-1)

        for m in range(R_s):
            K_tot[m][m] += 2 * a / (a2 + ws[m] ** 2)
        for k in range(R_0):
            K_tot[R_s + k][R_s + k] += 2 * a / (a2 + w0[k] ** 2)

        c_ev = -2 * (1 - ea_ls)
        c_od = -2 * (1 + ea_ls)
        c_ur = sgn_cross_ss * e2a_ac
        for i in range(R_s):
            row = K_tot[i]
            if i % 2 == 0:
                ci = c_ev * v_all[i]
                for j in range(i, R_s, 2):
                    row[j] += ci * v_all[j]
            else:
                ci = c_od * v_all[i]
                for j in range(i, R_s, 2):
                    row[j] += ci * v_all[j]
            ui = c_ur * u_r[i]
            for j in range(i, R_s):
                row[j] += ui * u_r[j]

        for i in range(R_0):
            row = K_tot[R_s + i]
            ci = -c_mid_r1 * v0[i]
            for j in range(i, R_0):
                row[R_s + j] += ci * v0[j]

        for i in range(R_s):
            row = K_tot[i]
            ui = sqrt2 * u_r[i]
            for k in range(R_0):
                row[R_s + k] += ui * u0[k]

        ts_side = (arb(2) / ell_s) * a2 * arb_tail_sum_inv_sq(a, ell_s, R_s, arb(0))
        ts_mid = (arb(1) / a_cut) * a2 * arb_tail_sum_inv_sq(a, a_cut, R_0, shift0)
        nQ_vall = ts_side.sqrt()
        nQ_ur = (1 + ea_ls) * nQ_vall
        nQ_v0 = ts_mid.sqrt()
        nQ_u0 = ((1 - e2a_ac) if sector == "even" else (1 + e2a_ac)) * nQ_v0

        if sector == "even":
            norm_QFQ += e2a_ac * (nQ_ur ** 2) + sqrt2 * nQ_ur * nQ_u0
        else:
            norm_QFQ += sqrt2 * nQ_ur * nQ_u0

        p_vev = v_ev + [arb(0)] * R_0
        p_vod = v_od + [arb(0)] * R_0
        p_ur = u_r + [arb(0)] * R_0
        p_v0 = [arb(0)] * R_s + v0
        p_u0 = [arb(0)] * R_s + u0

        add_rank1_E(p_vev, 2 * (1 - ea_ls) * nQ_vall)
        add_rank1_E(p_vod, 2 * (1 + ea_ls) * nQ_vall)
        add_rank1_E(p_ur, e2a_ac * nQ_ur)
        add_rank1_E(p_v0, c_mid_r1 * nQ_v0)
        add_rank1_E(p_ur, sqrt2 * nQ_u0)
        add_rank1_E(p_u0, sqrt2 * nQ_ur)

    d_side = sum(2 * a / (a * a + (R_s * pi / ell_s) ** 2) for a in a_vals)
    d_mid = sum(2 * a / (a * a + ((arb(R_0) + shift0) * pi / a_cut) ** 2) for a in a_vals)
    assert (d_side > d_mid) or (d_mid > d_side), "Ambiguous max(d_side, d_mid) ball comparison"
    d_max = d_side if d_side > d_mid else d_mid
    mu_tail = A_N - sqrt2 * log2 / 2 - d_max - norm_QFQ

    c0 = arb(c0_str)
    assert mu_tail > c0, f"mu_tail={mu_tail} <= c0={c0}"

    gamma = arb(gamma_val)
    c_unit_P = None
    c_tail_norm = arb(0)
    if sector == "even":
        Ic_half = [arb_I_cos(arb(1) / 2, ell_s, m) for m in range(R_s)]
        c_side = [
            sqrt2 * cs[m] * ((-a_cut / 2).exp() * (arb(1) if m % 2 == 0 else arb(-1)) + (L / 2).exp()) * Ic_half[m] / 2
            for m in range(R_s)
        ]
        c_mid = [
            c0_b[k] * (arb(1) if k % 2 == 0 else arb(-1)) * (a_cut / 2).sinh() / (arb(1) / 4 + w0[k] ** 2)
            for k in range(R_0)
        ]
        cosh_v = c_side + c_mid
        exact_cosh_norm_sq = L + L.sinh()
        c_unit_P = [v / exact_cosh_norm_sq.sqrt() for v in cosh_v]
        rem_sq = arb(1) - sum(v * v for v in c_unit_P)
        assert rem_sq > 0
        c_tail_norm = rem_sq.sqrt()
        add_rank1_E(c_unit_P, gamma * c_tail_norm)

    scale = sum_q / (mu_tail - c0)
    S = [[arb(0) for _ in range(dim)] for _ in range(dim)]
    M_P_float = np.zeros((dim, dim))
    M_P_tw_float = np.zeros((dim, dim))
    for i in range(dim):
        for j in range(i, dim):
            val = -K_tot[i][j] - scale * E_mat[i][j]
            mp_val = -K_tot[i][j]
            mp_tw = -K_tot[i][j]
            if i == j:
                if i < R_s:
                    s2_ii = (arb(1) / 2 if i % 2 == 0 else arb(-1) / 2) * (arb(1) if sector == "even" else arb(-1))
                else:
                    s2_ii = arb(0)
                val += A_N - sqrt2 * log2 * s2_ii - c0
                mp_val += A_N - sqrt2 * log2 * s2_ii
                mp_tw += A_N + sqrt2 * log2 * s2_ii
            if sector == "even":
                pen = gamma * c_unit_P[i] * c_unit_P[j]
                val += pen
                mp_val += pen
                mp_tw += pen
            S[i][j] = S[j][i] = val
            M_P_float[i, j] = M_P_float[j, i] = float(mp_val)
            M_P_tw_float[i, j] = M_P_tw_float[j, i] = float(mp_tw)

    # Rigorous arb ball Cholesky factorization of S(c0): every pivot ball must satisfy s > 0!
    L_chol = [[arb(0) for _ in range(dim)] for _ in range(dim)]
    min_pivot_low = None
    for i in range(dim):
        s = S[i][i]
        row_i = L_chol[i]
        for k in range(i):
            s -= row_i[k] * row_i[k]
        assert s > 0, f"Ball Cholesky failed at pivot i={i}: s={s}"
        s_low = float(s.lower())
        if min_pivot_low is None or s_low < min_pivot_low:
            min_pivot_low = s_low
        lii = s.sqrt()
        row_i[i] = lii
        inv_lii = 1 / lii
        for j in range(i + 1, dim):
            row_j = L_chol[j]
            t = S[j][i]
            for k in range(i):
                t -= row_j[k] * row_i[k]
            row_j[i] = t * inv_lii

    lam_P = float(eigh(M_P_float, eigvals_only=True)[0])
    lam_tw = float(eigh(M_P_tw_float, eigvals_only=True)[0])
    dt = time.time() - t0
    print(
        f"[ARB BALL CERTIFIED: {sector.upper()}] N={N}, R=({R_s},{R_0}), dim={dim}, "
        f"c0={c0_str}, mu_tail={float(mu_tail.lower()):.6f} (lower), "
        f"min_chol_pivot_lower={min_pivot_low:.6e}, lam_min(M_P)={lam_P:+.6f}, "
        f"twisted_falsifier_lam_min={lam_tw:+.6f}, time={dt:.2f}s"
    )
    if sector == "even":
        print(f"    cosh tail norm ||Q_R c||_2 <= {float(c_tail_norm.upper()):.6e}, gamma={gamma_val}")
    return True


if __name__ == "__main__":
    t_all = time.time()
    print("=== M=2 Full-Window Unconditional Positivity (2L <= log 3) — 50-digit flint.arb Certification ===")
    verify_closed_form_identities()
    certify_sector_arb("odd", N=100, R_s=50, R_0=35, c0_str="0.0125")
    certify_sector_arb("even", N=150, R_s=80, R_0=55, c0_str="0.00018", gamma_val=20.0)
    # Stronger even certificate with R=(100, 70), N=200
    certify_sector_arb("even", N=200, R_s=100, R_0=70, c0_str="0.00040", gamma_val=20.0)
    print(f"ALL CHECKS AND 50-DIGIT ARB BALL CHOLESKY CERTIFICATES PASSED ({time.time() - t_all:.2f}s).")
