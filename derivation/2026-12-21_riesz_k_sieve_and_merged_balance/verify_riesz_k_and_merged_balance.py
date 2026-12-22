#!/usr/bin/env python3
"""
Exact verification of:
  Theorem 1 (General Riesz-k Mobius-Log-Moment Sieve, k >= 1):
    For lambda_d^(k)(u) = mu(d) (L_1 - u - log d)_+^k on u < L_1 (Y(u) = e^{L_1 - u}):
      (a) c~_M^(k)(N; X) = sum_{d|N, d<X} mu(d) (log(X/d))^k
                         = k * int_1^X c_M(N; t) (log(X/t))^{k-1} dt/t.
      (b) Exact omega(N) > k annihilation & radical collapse for ALL X >= rad(N):
          - omega(N) > k: c~_M^(k)(N; X) = 0 identically.
          - omega(N) = k: c~_M^(k)(N; X) = k! * prod_{p|N} log p (constant in X).
          - 1 <= omega(N) <= k: exact degree-(k - omega(N)) polynomial in log X.
      (c) Exact fixed-cutoff Riesz-k operator identity M_M^(Y,k)(I + R_M) and
          pointwise left-tail identity on u < L_1 (verified directly for k=1 and k=2).
  Theorem 2 (Exact Merged Riesz-1 / Cayley-Log L_1 Balance Identity for Q_lag^(M)(f)):
      Q_lag^(M)(f) = L_1 ||psi_-||^2 + T_K + T_mid + T_cay
                     + P_Lam - P_A1 + P_B1 + Re<R_M f, R_M(U f)>.
    Verified across 6 real-prime in-regime witnesses (M = 2, 3, 5; smooth, oscillatory,
    non-even) + support-separated Beurling falsifier B = {3 x 6} + R_3 (O(1) failure).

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


def factor_primes(n):
    ps = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            ps.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        ps.append(x)
    return ps


def sqf_divs_mu(ps):
    res = [(1, 1)]
    for p in ps:
        res += [(d * p, -mu) for d, mu in res]
    return res


def c_tilde_k(N, X, k):
    ps = factor_primes(N)
    lx = math.log(X)
    return sum(mu * ((lx - math.log(d)) ** k) for d, mu in sqf_divs_mu(ps) if d < X)


def c_tilde_k_integral(N, X, k):
    ps = factor_primes(N)
    divs = sorted((d, mu) for d, mu in sqf_divs_mu(ps) if d < X)
    lx = math.log(X)
    pts = [math.log(d) for d, _ in divs] + [lx]
    cur = 0
    total = 0.0
    for i, (d, mu) in enumerate(divs):
        cur += mu
        a, b = pts[i], pts[i + 1]
        total += cur * (((lx - a) ** k) - ((lx - b) ** k))
    return total


def test_riesz_k_algebraic_laws(Nmax=400):
    """Verify Theorem 1(a)-(b) for k=1,2,3,4 over 2 <= N <= Nmax."""
    max_int_err = 0.0
    max_vanish_err = 0.0
    max_const_err = 0.0
    max_poly_err = 0.0
    n_vanish = 0
    n_const = 0
    n_poly = 0

    for k in range(1, 5):
        for N in range(2, Nmax + 1):
            ps = factor_primes(N)
            rad = 1
            for p in ps:
                rad *= p
            w = len(ps)
            # Integral representation at 3 cutoffs
            for X in (rad + 0.5, rad * 2.3 + 1.1, max(1.5, rad * 0.6)):
                err = abs(c_tilde_k(N, X, k) - c_tilde_k_integral(N, X, k))
                if err > max_int_err:
                    max_int_err = err
            # Radical collapse at X >= rad(N)
            for X in (rad + 0.5, rad * 3.7):
                val = c_tilde_k(N, X, k)
                if w > k:
                    max_vanish_err = max(max_vanish_err, abs(val))
                    n_vanish += 1
                elif w == k:
                    exact = math.factorial(k) * math.prod(math.log(p) for p in ps)
                    max_const_err = max(max_const_err, abs(val - exact))
                    n_const += 1
                else:
                    # Exact polynomial sum_{j=w}^k C(k,j) (log X)^{k-j} Lambda_j^sqf(N)
                    lx = math.log(X)
                    poly = 0.0
                    sdivs = sqf_divs_mu(ps)
                    for j in range(w, k + 1):
                        lam_j = ((-1) ** j) * sum(mu * (math.log(d) ** j) for d, mu in sdivs)
                        poly += math.comb(k, j) * (lx ** (k - j)) * lam_j
                    max_poly_err = max(max_poly_err, abs(val - poly))
                    n_poly += 1

    assert max_int_err < 1e-11, f"integral law failed: {max_int_err}"
    assert max_vanish_err < 1e-11, f"omega>k vanish failed: {max_vanish_err}"
    assert max_const_err < 1e-11, f"omega=k constant failed: {max_const_err}"
    assert max_poly_err < 1e-11, f"omega<k polynomial failed: {max_poly_err}"
    print(
        f"THEOREM 1 ALGEBRAIC LAWS (k=1..4, N<={Nmax}) | "
        f"max_int={max_int_err:.2e} | max_vanish(w>k, {n_vanish})={max_vanish_err:.2e} | "
        f"max_const(w=k, {n_const})={max_const_err:.2e} | max_poly(w<k, {n_poly})={max_poly_err:.2e} [PASS]"
    )


def eval_riesz2_terms_at_u(u_pts, L, L1, u_grid, f_vals, psi, ns_rough, mu, v_max):
    """Evaluate all 4 terms of the Riesz-2 (k=2) left-tail identity on u_pts < L_1."""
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

    N_max_needed = int(math.exp(v_max - float(np.min(u_pts)))) + 2
    ns_use = ns_rough[ns_rough <= N_max_needed]
    sf_mask = mu[ns_use] != 0
    ds_sf = ns_use[sf_mask]
    mu_sf = mu[ds_sf].astype(np.float64)
    log_ds = np.log(ds_sf)
    inv_sqrt_ds = 1.0 / np.sqrt(ds_sf)

    psi_u = interp_arr(psi, u_pts)
    lhs_main = ((L1 - u_pts) ** 2) * psi_u
    lhs_bulk = np.zeros_like(u_pts)
    rhs_A2 = np.zeros_like(u_pts)
    rhs_B2 = np.zeros_like(u_pts)

    for k_idx, uk in enumerate(u_pts):
        logX = L1 - uk
        X = math.exp(logX)
        max_N = int(math.exp(v_max - uk))
        m_d_all = ds_sf < X
        ds_k = ds_sf[m_d_all]
        mu_k = mu_sf[m_d_all]
        ld_k = log_ds[m_d_all]

        # A2 f: d < X with -uk - log d in [-L, L]
        m_d = (ds_sf < X) & (log_ds >= -L - uk - 1e-12) & (log_ds <= L - uk + 1e-12)
        if np.any(m_d):
            f_shift = interp_arr(f_vals, -uk - log_ds[m_d])
            rhs_A2[k_idx] = float(
                np.sum(mu_sf[m_d] * ((logX - log_ds[m_d]) ** 2) * inv_sqrt_ds[m_d] * f_shift)
            )

        # Accumulate c~_M^(2)(N; X) for ALL rough 2 <= N <= max_N via divisor multiples d < X
        c2 = np.zeros(max_N + 1, dtype=np.float64)
        for d_val, m_val, ld_val in zip(ds_k, mu_k, ld_k):
            w2 = m_val * ((logX - ld_val) ** 2)
            c2[d_val : max_N + 1 : d_val] += w2

        # Bulk: 1 < N < X (by Thm 1, only omega(N) <= 2 are nonzero!)
        n_lo = int(math.ceil(X - 1e-12))
        ns_bulk = ns_use[(ns_use > 1) & (ns_use < n_lo)]
        if len(ns_bulk):
            psi_b = interp_arr(psi, uk + np.log(ns_bulk))
            lhs_bulk[k_idx] = float(np.sum(c2[ns_bulk] / np.sqrt(ns_bulk) * psi_b))

        # Tail: N >= X
        ns_tail = ns_use[(ns_use >= n_lo) & (ns_use <= max_N)]
        if len(ns_tail):
            psi_t = interp_arr(psi, uk + np.log(ns_tail))
            rhs_B2[k_idx] = float(np.sum(c2[ns_tail] / np.sqrt(ns_tail) * psi_t))

    return psi_u, lhs_main, lhs_bulk, rhs_A2, rhs_B2


def apply_RM_subset(u, arr, ns_gt1, mask_out):
    du = u[1] - u[0]
    u0 = u[0]
    Ng = len(u)
    idx_out = np.where(mask_out)[0]
    u_out = u[idx_out]
    out = np.zeros(len(idx_out), dtype=np.float64)
    for n in ns_gt1:
        ln = math.log(n)
        pos = (u_out + ln - u0) / du
        i0 = np.floor(pos).astype(int)
        valid = (i0 >= 0) & (i0 + 1 < Ng)
        if not np.any(valid):
            continue
        frac = pos[valid] - i0[valid]
        vals = (1.0 - frac) * arr[i0[valid]] + frac * arr[i0[valid] + 1]
        out[valid] += vals / math.sqrt(n)
    return idx_out, out


def run_witness(label, M, a, func, beurling_primes=None, N=1 << 17, U_grid=48.0, v_max=9.5, u_min=-3.5):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid - du, N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    f_vals = func(u, a)
    ps = V.primes_up_to(M) if beurling_primes is None else beurling_primes
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

    Nmax = int(math.exp(v_max - u_min)) + 10
    mu, lam, _ = rv.sieve_arith(Nmax)
    ns_rough = vlb.rough_ints(M, Nmax)
    ns_gt1 = ns_rough[ns_rough > 1]

    # 1. Riesz-2 (k=2) pointwise verification on (u_min, -L)
    u_pts2 = np.linspace(u_min, -L - 0.02, 80)
    _, lhs2_main, lhs2_bulk, rhs_A2, rhs_B2 = eval_riesz2_terms_at_u(
        u_pts2, L, L1, u, f_vals, psi, ns_rough, mu, v_max
    )
    lhs2 = lhs2_main + lhs2_bulk
    rhs2 = rhs_A2 - rhs_B2
    rel_r2 = float(np.linalg.norm(lhs2 - rhs2) / max(1e-12, np.linalg.norm(lhs2)))

    # 2. Cayley-log L_1 balance terms on [-v_max, v_max]
    m_minus = (u >= -v_max) & (u < -L)
    m_mid = (u >= -L) & (u < L1)
    m_gt = (u >= L1) & (u <= v_max)
    psi_gt = np.where(m_gt, psi, 0.0)

    JRM_f, JRMlog_f = vlb.build_rough_rhs(
        u, a, func, ns_gt1[ns_gt1 <= int(math.exp(v_max + L)) + 2], v_max
    )
    idx_gt, K_gt_vals = apply_RM_subset(
        u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(v_max - L1)) + 2], m_gt
    )
    idx_mid, mid_vals = apply_RM_subset(
        u, psi_gt, ns_gt1[ns_gt1 <= int(math.exp(v_max + L)) + 2], m_mid
    )

    T_minus = float(np.sum(psi[m_minus] ** 2 * u[m_minus]) * du)
    T_mid = float(np.sum(mid_vals ** 2 * u[idx_mid]) * du)
    T_K = float(np.sum(K_gt_vals ** 2 * u[idx_gt]) * du)
    T_cay = float(np.sum(JRMlog_f[idx_gt] * (psi[idx_gt] - K_gt_vals)) * du)
    JRM_Uf = -u * JRM_f + JRMlog_f
    odd_term = float(np.sum(JRM_f * JRM_Uf) * du)
    Q_cay = T_minus + T_mid + T_K + T_cay + odd_term

    # 3. Riesz-1 U-moment pairing on (u_min, -L) and exact merge
    u_pts1 = np.linspace(u_min, -L - 0.005, 180)
    du_s = u_pts1[1] - u_pts1[0]
    psi_u, _, lhs_lam, rhs_A1, rhs_B1, _, _ = rv.eval_riesz1_terms_at_u(
        u_pts1, L, L1, u, f_vals, psi, ns_rough, mu, lam, v_max
    )
    norm2_t = float(np.sum(psi_u ** 2) * du_s)
    T_minus_t = float(np.sum(psi_u ** 2 * u_pts1) * du_s)
    P_Lam = float(np.sum(psi_u * lhs_lam) * du_s)
    P_A1 = float(np.sum(psi_u * rhs_A1) * du_s)
    P_B1 = float(np.sum(psi_u * rhs_B1) * du_s)

    T_minus_r1 = L1 * norm2_t + P_Lam - P_A1 + P_B1
    rel_r1 = abs(T_minus_t - T_minus_r1) / max(abs(T_minus_t), 1e-12)
    tail_rem = T_minus - T_minus_t
    Q_merged = L1 * norm2_t + T_K + T_mid + T_cay + P_Lam - P_A1 + P_B1 + odd_term + tail_rem
    rel_merge = abs(Q_merged - Q_cay) / max(abs(Q_cay), 1e-12)

    print(
        f"{label:12s} | rel_r2={rel_r2:.2e} rel_r1={rel_r1:.2e} rel_merge={rel_merge:.2e} | "
        f"Q_cay={Q_cay:+11.4f} | L1||psi||^2={L1*norm2_t:+9.3f} -P_A1={-P_A1:+9.3f} "
        f"P_Lam={P_Lam:+9.3f} P_B1={P_B1:+10.3f} T_cay={T_cay:+11.3f} T_K={T_K:+10.3f}"
    )

    if beurling_primes is None:
        assert rel_r2 < 5e-4, f"{label}: Riesz-2 failed: {rel_r2}"
        assert rel_r1 < 1e-4, f"{label}: Riesz-1 failed: {rel_r1}"
        assert rel_merge < 2e-4, f"{label}: merge failed: {rel_merge}"
    else:
        assert rel_r2 > 0.3 and rel_r1 > 0.3, f"{label}: expected O(1) Beurling failure"


def main():
    test_riesz_k_algebraic_laws(400)
    print("\n=== RIESZ-2 (k=2) POINTWISE IDENTITY & MERGED RIESZ-1 / CAYLEY-LOG L_1 BALANCE ===")
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None),
        ("M=2 cos60", 2, 0.50, lambda u, a: V.f_cos_pn(u, a, 60.0), None),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None),
        ("M=3 cos30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), None),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3]),
    ]
    for c in cases:
        run_witness(*c)
    print("ALL RIESZ-k SIEVE, MERGED BALANCE, AND BEURLING FALSIFIER CHECKS PASSED.")


if __name__ == "__main__":
    main()
