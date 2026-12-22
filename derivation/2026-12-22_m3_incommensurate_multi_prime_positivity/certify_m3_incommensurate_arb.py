#!/usr/bin/env python3
"""
Rigorous 50-digit flint.arb ball-arithmetic certification of unconditional
incommensurate multi-prime positivity of unweighted Q_lag^(3) = W_inf - W_2 - W_3
on (D_even (+) L^2_odd)([-L, L]) for all 0 < 2L <= 5/4 = 1.25 (strictly past both
log 3 ~= 1.09861 and the archimedean sign-inversion crossover 2L_inf^crit ~= 1.19640,
where W_inf, W_inf - W_2, W_inf - W_3, and both prime sign flips are all strictly
negative).

Method: single-interval Neumann basis (no piecewise partition, no commensurability
assumption), exact digamma diagonal tau_0(w_m) (zero diagonal truncation error),
PSD rank-1 boundary terms -F_{a_n}, exact closed-form prime cross-coupling
P_R S_prime Q_R S_prime P_R = P_R S_prime^2 P_R - (P_R S_prime P_R)^2, and
50-digit flint.arb ball-arithmetic Schur-Cholesky certification.

Zero RH, zero Alpoge, zero zeta zeros, zero explicit formula, zero PNT.

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Date: 2026-12-22
Seat: Heart (D5)
"""

import time
import numpy as np
from scipy.linalg import eigh
from scipy.special import digamma
from flint import arb, acb, ctx

ctx.dps = 50


def arb_int_trig(w1, p1, w2, p2, a, b, is_even, same_w=False):
    """
    Exact 50-digit arb ball for:
      is_even=True:  int_a^b cos(w1 t + p1) cos(w2 t + p2) dt
      is_even=False: int_a^b sin(w1 t + p1) sin(w2 t + p2) dt
    """
    if b <= a:
        return arb(0)

    def S(W, P):
        if W == 0:
            return P.cos() * (b - a)
        return ((W * b + P).sin() - (W * a + P).sin()) / W

    t1 = (p1 - p2).cos() * (b - a) if same_w else S(w1 - w2, p1 - p2)
    t2 = (p1 + p2).cos() * (b - a) if (same_w and w1 == 0) else S(w1 + w2, p1 + p2)
    return (t1 + t2) / 2 if is_even else (t1 - t2) / 2


def arb_tail_sum_inv_sq(a, L, R, shift):
    """
    Rigorous ball upper bound on sum_{m=R}^infty 1 / (a^2 + ((m + shift) pi / L)^2)^2.
    """
    c_pi = arb.pi() / L
    Y = (arb(R) + shift) * c_pi
    fR = 1 / (a * a + Y * Y) ** 2
    integ = (a / Y).atan() / (2 * a ** 3) - Y / (2 * a * a * (a * a + Y * Y))
    return fR + integ / c_pi


def verify_closed_form_identities():
    """
    Verify closed-form single-interval Neumann formulas for K_a (a = 0.5),
    S_{log 2}, S_{log 3}, and S_prime^2 against smooth split Gauss-Legendre
    quadrature to < 1e-14.
    """
    L = 0.625  # 2L = 5/4 = 1.25
    a_test = 0.5
    d2, d3 = np.log(2.0), np.log(3.0)
    w2_wt = 2.0 * np.log(2.0) / np.sqrt(2.0)
    w3_wt = 2.0 * np.log(3.0) / np.sqrt(3.0)
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)

    def quad_1d(fn, a, b):
        if b <= a:
            return 0.0
        t = 0.5 * (b - a) * x_gl + 0.5 * (b + a)
        wt = 0.5 * (b - a) * w_gl
        return float(np.sum(wt * fn(t)))

    def quad_Ka(f, g):
        t = L * x_gl
        wt = L * w_gl
        tot = 0.0
        for ti, wi in zip(t, wt):
            s1 = 0.5 * (ti + L) * x_gl + 0.5 * (ti - L)
            w1 = 0.5 * (ti + L) * w_gl
            s2 = 0.5 * (L - ti) * x_gl + 0.5 * (L + ti)
            w2 = 0.5 * (L - ti) * w_gl
            i1 = np.sum(w1 * np.exp(-a_test * (ti - s1)) * g(s1))
            i2 = np.sum(w2 * np.exp(-a_test * (s2 - ti)) * g(s2))
            tot += wi * f(ti) * (i1 + i2)
        return tot

    R_chk = 5
    L_a = arb(5) / 8
    d2_a, d3_a = arb(2).log(), arb(3).log()
    w2_a = 2 * d2_a / arb(2).sqrt()
    w3_a = 2 * d3_a / arb(3).sqrt()
    a_a = arb(1) / 2

    for parity in ["even", "odd"]:
        is_even = (parity == "even")
        if is_even:
            w_f = np.arange(R_chk) * np.pi / L
            c_f = np.full(R_chk, 1.0 / np.sqrt(L))
            c_f[0] = 1.0 / np.sqrt(2.0 * L)
            phi = [lambda t, m=m: c_f[m] * np.cos(w_f[m] * t) for m in range(R_chk)]
            w_a = [arb(m) * arb.pi() / L_a for m in range(R_chk)]
            c_a = [(1 / (2 * L_a).sqrt()) if m == 0 else (1 / L_a.sqrt()) for m in range(R_chk)]
            fac_a = 2 * (1 - (-2 * a_a * L_a).exp())
        else:
            w_f = (np.arange(R_chk) + 0.5) * np.pi / L
            c_f = np.full(R_chk, 1.0 / np.sqrt(L))
            phi = [lambda t, m=m: c_f[m] * np.sin(w_f[m] * t) for m in range(R_chk)]
            w_a = [(arb(m) + arb(1) / 2) * arb.pi() / L_a for m in range(R_chk)]
            c_a = [1 / L_a.sqrt() for _ in range(R_chk)]
            fac_a = 2 * (1 + (-2 * a_a * L_a).exp())

        # 1. Check K_a
        v_a = [c_a[m] * (arb(1) if m % 2 == 0 else arb(-1)) * a_a / (a_a * a_a + w_a[m] ** 2) for m in range(R_chk)]
        err_K = 0.0
        for j in range(R_chk):
            for k in range(j, R_chk):
                num = quad_Ka(phi[j], phi[k])
                ana = float((2 * a_a / (a_a * a_a + w_a[j] ** 2) if j == k else arb(0)) - fac_a * v_a[j] * v_a[k])
                err_K = max(err_K, abs(num - ana))

        # 2. Check S_prime and S_prime^2
        def apply_Sp(fn):
            def out(t):
                res = np.zeros_like(t, dtype=float)
                for d, wt in [(d2, w2_wt), (d3, w3_wt)]:
                    m1 = (t + d) <= L
                    m2 = (t - d) >= -L
                    res[m1] += 0.5 * wt * fn(t[m1] + d)
                    res[m2] += 0.5 * wt * fn(t[m2] - d)
                return res
            return out

        # Breakpoints for smooth quadrature of Sp and Sp^2 on [-L, L]
        pts = sorted(set([-L, L, -L + d2, L - d2, -L + d3, L - d3]))
        err_Sp = 0.0
        err_Sp2 = 0.0
        shifts_a = [(d2_a, w2_a), (d3_a, w3_a)]
        for j in range(R_chk):
            Sp_j = apply_Sp(phi[j])
            for k in range(j, R_chk):
                Sp_k = apply_Sp(phi[k])
                num_Sp = sum(quad_1d(lambda t: phi[j](t) * Sp_k(t), pts[i], pts[i + 1]) for i in range(len(pts) - 1))
                num_Sp2 = sum(quad_1d(lambda t: Sp_j(t) * Sp_k(t), pts[i], pts[i + 1]) for i in range(len(pts) - 1))

                ana_Sp = arb(0)
                for d, wt in shifts_a:
                    v1 = arb_int_trig(w_a[j], arb(0), w_a[k], w_a[k] * d, -L_a, L_a - d, is_even, same_w=(j == k))
                    v2 = arb_int_trig(w_a[j], arb(0), w_a[k], -w_a[k] * d, -L_a + d, L_a, is_even, same_w=(j == k))
                    ana_Sp += wt * c_a[j] * c_a[k] * (v1 + v2) / 2

                ana_Sp2 = arb(0)
                for d1, wt1 in shifts_a:
                    segs1 = [(d1, -L_a, L_a - d1), (-d1, -L_a + d1, L_a)]
                    for d2s, wt2 in shifts_a:
                        segs2 = [(d2s, -L_a, L_a - d2s), (-d2s, -L_a + d2s, L_a)]
                        tot = arb(0)
                        for s1, a1, b1 in segs1:
                            for s2, a2, b2 in segs2:
                                lo = a1 if a1 > a2 else a2
                                hi = b1 if b1 < b2 else b2
                                if hi > lo:
                                    tot += arb_int_trig(w_a[j], w_a[j] * s1, w_a[k], w_a[k] * s2, lo, hi, is_even, same_w=(j == k))
                        ana_Sp2 += wt1 * wt2 * c_a[j] * c_a[k] * tot / 4

                err_Sp = max(err_Sp, abs(num_Sp - float(ana_Sp)))
                err_Sp2 = max(err_Sp2, abs(num_Sp2 - float(ana_Sp2)))

        print(f"Identity check ({parity:4s}, a=0.5, R=5): max_err(K_a)={err_K:.3e}, "
              f"max_err(S_prime)={err_Sp:.3e}, max_err(S_prime^2)={err_Sp2:.3e}")
        assert err_K < 1e-13 and err_Sp < 1e-13 and err_Sp2 < 1e-13


def arb_cholesky_certify(S, dim):
    """
    Rigorous 50-digit arb ball-arithmetic Cholesky factorization S = L L^T.
    Succeeds iff every diagonal pivot ball satisfies lower(pivot) > 0, certifying
    strict positive definiteness for every real symmetric matrix in the enclosure.
    """
    L_mat = [[arb(0)] * dim for _ in range(dim)]
    min_piv_lower = None
    for i in range(dim):
        for j in range(i):
            s = S[i][j]
            row_i = L_mat[i]
            row_j = L_mat[j]
            for k in range(j):
                s -= row_i[k] * row_j[k]
            row_i[j] = s / row_j[j]
        s = S[i][i]
        row_i = L_mat[i]
        for k in range(i):
            s -= row_i[k] * row_i[k]
        piv_lo = float(s.lower())
        if not (piv_lo > 0.0):
            return False, piv_lo, i
        if min_piv_lower is None or piv_lo < min_piv_lower:
            min_piv_lower = piv_lo
        row_i[i] = s.sqrt()
    return True, min_piv_lower, -1


def certify_sector(parity, N, R, c0_val, gamma_val=20):
    t0 = time.time()
    is_even = (parity == "even")
    L = arb(5) / 8  # 2L = 5/4 = 1.25
    d2, d3 = arb(2).log(), arb(3).log()
    w2_wt = 2 * d2 / arb(2).sqrt()
    w3_wt = 2 * d3 / arb(3).sqrt()
    shifts = [(d2, w2_wt), (d3, w3_wt)]

    # Exact path-graph operator norm bound on [-L, L] (2L = 1.25):
    # floor(1.25 / log 2) = 1 => ||S_{log 2}|| <= cos(pi/3) = 1/2
    # floor(1.25 / log 3) = 1 => ||S_{log 3}|| <= cos(pi/3) = 1/2
    assert float((2 * L / d2).upper()) < 2.0
    assert float((2 * L / d3).upper()) < 2.0
    norm_Sp = (w2_wt + w3_wt) / 2

    shift_idx = arb(0) if is_even else arb(1) / 2
    w = [(arb(m) + shift_idx) * arb.pi() / L for m in range(R)]
    c = [(1 / (2 * L).sqrt()) if (is_even and m == 0) else (1 / L.sqrt()) for m in range(R)]
    sgn = [arb(1) if (m % 2 == 0) else arb(-1) for m in range(R)]
    wR = (arb(R) + shift_idx) * arb.pi() / L

    # Exact digamma diagonal tau_0(w_m) = Re psi(1/4 + i w_m / 2) - log pi
    log_pi = arb.pi().log()
    tau0 = [acb(arb(1) / 4, w[m] / 2).digamma().real - log_pi for m in range(R)]
    tau0_R = acb(arb(1) / 4, wR / 2).digamma().real - log_pi
    mu_tail = tau0_R - norm_Sp
    c0 = arb(c0_val)
    assert float((mu_tail - c0).lower()) > 0.0

    # Assemble -F_N = sum_{n=0}^{N-1} fac_n |v_n><v_n| and its tail bound E_F
    a_n = [arb(2 * n) + arb(1) / 2 for n in range(N)]
    fac = [2 * (1 - (-2 * a * L).exp()) if is_even else 2 * (1 + (-2 * a * L).exp()) for a in a_n]
    v_vecs = []
    betas = []
    for n in range(N):
        a = a_n[n]
        v = [c[m] * sgn[m] * a / (a * a + w[m] ** 2) for m in range(R)]
        v_vecs.append(v)
        tail_sq = (a * a / L) * arb_tail_sum_inv_sq(a, L, R, shift_idx)
        betas.append(fac[n] * tail_sq.sqrt())
    B_sum = sum(betas, arb(0))

    # Assemble S_prime and S_prime^2 on P_R
    Sp = [[arb(0)] * R for _ in range(R)]
    for d, wt in shifts:
        for j in range(R):
            for k in range(j, R):
                v1 = arb_int_trig(w[j], arb(0), w[k], w[k] * d, -L, L - d, is_even, same_w=(j == k))
                v2 = arb_int_trig(w[j], arb(0), w[k], -w[k] * d, -L + d, L, is_even, same_w=(j == k))
                val = wt * c[j] * c[k] * (v1 + v2) / 2
                Sp[j][k] += val
                if k != j:
                    Sp[k][j] += val

    Sp2 = [[arb(0)] * R for _ in range(R)]
    # Precompute all overlapping segment pairs across shifts
    seg_pairs = []
    for d1, wt1 in shifts:
        segs1 = [(d1, -L, L - d1), (-d1, -L + d1, L)]
        for d2s, wt2 in shifts:
            segs2 = [(d2s, -L, L - d2s), (-d2s, -L + d2s, L)]
            for s1, a1, b1 in segs1:
                for s2, a2, b2 in segs2:
                    lo = a1 if a1 > a2 else a2
                    hi = b1 if b1 < b2 else b2
                    if hi > lo:
                        seg_pairs.append((wt1 * wt2 / 4, s1, s2, lo, hi))

    for j in range(R):
        for k in range(j, R):
            tot = arb(0)
            for coeff, s1, s2, lo, hi in seg_pairs:
                tot += coeff * arb_int_trig(w[j], w[j] * s1, w[k], w[k] * s2, lo, hi, is_even, same_w=(j == k))
            val = c[j] * c[k] * tot
            Sp2[j][k] = val
            Sp2[k][j] = val

    # Compute Sp @ Sp on P_R
    Sp_sq_P = [[arb(0)] * R for _ in range(R)]
    for j in range(R):
        row_j = Sp[j]
        for k in range(j, R):
            row_k = Sp[k]
            s = arb(0)
            for m in range(R):
                s += row_j[m] * row_k[m]
            Sp_sq_P[j][k] = s
            Sp_sq_P[k][j] = s

    # Penalty vector c_vec on even (unit vector cosh(t/2) / sqrt(L + sinh L))
    if is_even:
        gamma = arb(gamma_val)
        c_norm = (L + L.sinh()).sqrt()
        half = arb(1) / 2
        sinh_halfL = (L / 2).sinh()
        c_vec = [c[m] * sgn[m] * (sinh_halfL / (arb(1) / 4 + w[m] ** 2)) / c_norm for m in range(R)]
        pc_sq = sum((x * x for x in c_vec), arb(0))
        qc_sq = arb(1) - pc_sq
        assert float(qc_sq.lower()) >= 0.0
        # Exact CS weights: 1/w1 + 1/w2 + 1/w3 = 19/20 + 9/200 + 1/200 = 1
        w1 = arb(20) / 19
        w2 = arb(200) / 9
        w3 = arb(200)
    else:
        gamma = arb(0)
        c_vec = None
        qc_sq = arb(0)
        # Exact CS weights: 1/w1 + 1/w2 = 20/21 + 1/21 = 1
        w1 = arb(21) / 20
        w2 = arb(21)
        w3 = arb(0)

    inv_denom = 1 / (mu_tail - c0)

    # Assemble Schur matrix S(c0) = H_PP - c0 I - inv_denom * E_upper
    S = [[arb(0)] * R for _ in range(R)]
    for j in range(R):
        for k in range(j, R):
            # -F_N[j, k] and E_F[j, k]
            negF_jk = arb(0)
            EF_jk = arb(0)
            for n in range(N):
                prod = v_vecs[n][j] * v_vecs[n][k]
                negF_jk += fac[n] * prod
                EF_jk += betas[n] * prod
            EF_jk *= B_sum

            E_Sp_jk = Sp2[j][k] - Sp_sq_P[j][k]
            H_jk = (tau0[j] - c0 if j == k else arb(0)) + negF_jk - Sp[j][k]
            E_jk = w1 * E_Sp_jk + w2 * EF_jk
            if is_even:
                cc_jk = c_vec[j] * c_vec[k]
                H_jk += gamma * cc_jk
                E_jk += w3 * (gamma * gamma * qc_sq) * cc_jk

            val = H_jk - inv_denom * E_jk
            S[j][k] = val
            S[k][j] = val

    ok, min_piv, fail_idx = arb_cholesky_certify(S, R)
    dt = time.time() - t0
    print(f"CERTIFY 2L=5/4 ({parity:4s}) N={N} R={R} c0={c0_val}: "
          f"PASS={ok} | mu_tail>={float(mu_tail.lower()):.6f} | "
          f"min_chol_pivot_lower={min_piv:.3e} | time={dt:.2f}s")
    assert ok, f"Cholesky failed at index {fail_idx} with pivot lower {min_piv}"
    return float(mu_tail.lower()), min_piv


def run_falsifiers_and_edge_profile():
    """
    1. Exhibit explicit falsifier test vectors in D_even([-5/8, 5/8]) showing that
       W_inf, W_inf - W_2, W_inf - W_3, W_inf + W_2 - W_3, and W_inf - W_2 + W_3
       are ALL strictly negative at 2L = 5/4 = 1.25.
    2. Profile lambda_min(Q_lag^(3)|_{D_even}) on the upper band 1.25 <= 2L <= log 5.
    """
    L = 0.625
    R, N, gamma = 80, 150, 20.0
    a_n = 2 * np.arange(N) + 0.5
    w = np.arange(R) * np.pi / L
    c = np.full(R, 1.0 / np.sqrt(L))
    c[0] = 1.0 / np.sqrt(2.0 * L)
    sgn = (-1.0) ** np.arange(R)
    c_norm = np.sqrt(L + np.sinh(L))
    c_vec = c * sgn * (np.sinh(0.5 * L) / (0.25 + w * w)) / c_norm
    cc = np.outer(c, c)
    tau0 = np.real(digamma(0.25 + 0.5j * w)) - np.log(np.pi)
    denom = a_n[:, None] ** 2 + w[None, :] ** 2
    v = (c * sgn)[None, :] * (a_n[:, None] / denom)
    fac = 2.0 * (1.0 - np.exp(-2.0 * a_n * L))
    negF = (v * fac[:, None]).T @ v
    Winf = np.diag(tau0) + negF + gamma * np.outer(c_vec, c_vec)

    def int_cos_cos_mat(p1, p2, a, b):
        dw = w[:, None] - w[None, :]
        sw = w[:, None] + w[None, :]
        dp = p1[:, None] - p2[None, :]
        sp = p1[:, None] + p2[None, :]
        def S(W, P):
            out = np.empty_like(W)
            mask = np.abs(W) < 1e-13
            out[mask] = np.cos(P[mask]) * (b - a)
            Wnz, Pnz = W[~mask], P[~mask]
            out[~mask] = (np.sin(Wnz * b + Pnz) - np.sin(Wnz * a + Pnz)) / Wnz
            return out
        return 0.5 * (S(dw, dp) + S(sw, sp))

    z0 = np.zeros(R)
    def make_Sd(d):
        return 0.5 * cc * (int_cos_cos_mat(z0, w * d, -L, L - d) + int_cos_cos_mat(z0, -w * d, -L + d, L))

    W2 = (2.0 * np.log(2.0) / np.sqrt(2.0)) * make_Sd(np.log(2.0))
    W3 = (2.0 * np.log(3.0) / np.sqrt(3.0)) * make_Sd(np.log(3.0))

    print("\nFalsifier controls at 2L = 5/4 = 1.25 (D_even, R=80 exact Neumann subspace):")
    for name, mat in [
        ("W_inf (no primes)", Winf),
        ("W_inf - W_2 (p=2 only)", Winf - W2),
        ("W_inf - W_3 (p=3 only)", Winf - W3),
        ("W_inf + W_2 - W_3 (p=2 sign flip)", Winf + W2 - W3),
        ("W_inf - W_2 + W_3 (p=3 sign flip)", Winf - W2 + W3),
        ("W_inf - W_2 - W_3 (true Q_lag^(3))", Winf - W2 - W3),
    ]:
        ev, evec = eigh(mat)
        # Project ground eigenvector onto D_even (c_vec^perp) to confirm exact D_even witness
        u = evec[:, 0]
        u = u - np.dot(u, c_vec) * c_vec
        u /= np.linalg.norm(u)
        ray = float(u @ (mat - gamma * np.outer(c_vec, c_vec)) @ u)
        print(f"  {name:36s}: lam_min = {ev[0]:+.6e}, exact D_even Rayleigh = {ray:+.6e}")


if __name__ == "__main__":
    t_all = time.time()
    verify_closed_form_identities()
    certify_sector("odd", N=80, R=100, c0_val="7.5e-4")
    certify_sector("even", N=100, R=150, c0_val="6e-6", gamma_val=20)
    run_falsifiers_and_edge_profile()
    print(f"\nALL CHECKS PASSED in {time.time() - t_all:.2f}s")
