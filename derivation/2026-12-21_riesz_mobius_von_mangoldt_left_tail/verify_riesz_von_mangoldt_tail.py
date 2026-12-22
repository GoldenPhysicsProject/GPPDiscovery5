#!/usr/bin/env python3
"""
Exact verification of the Riesz-1 Mobius-von Mangoldt left-tail identity on (-inf, L_1):
  (L_1 - u) psi(u) + sum_{1 < N < e^{L_1 - u}, gcd(N,P_M)=1} Lambda(N) N^{-1/2} psi(u + log N)
    = sum_{1 <= d < e^{L_1 - u}, gcd(d,P_M)=1} mu(d) (L_1 - u - log d) d^{-1/2} f(-u - log d)
      - sum_{N >= e^{L_1 - u}, gcd(N,P_M)=1} c~_M^(1)(N; e^{L_1 - u}) N^{-1/2} psi(u + log N),
where c~_M^(1)(N; X) = sum_{d|N, d<X} mu(d) (log X - log d) = int_1^X c_M(N; t) dt/t.

Also tests:
  1. Exact algebraic law: c~_M^(1)(N; X) = Lambda(N) for all X >= rad(N) (in particular all X > N).
  2. Pointwise verification on u < L_1 across M = 2, 3, 5 (smooth, oscillatory w=60, non-even).
  3. Cancellation / blowup comparison vs sharp cutoff (c4f2092) on (-v_max, -L).
  4. Exact U-moment pairing with psi_-:
       L_1 ||psi_-||^2 - <psi_-, U psi_-> + <psi_-, Lambda_M^< psi> = <psi_-, A~_M^(1) f> - <psi_-, B~_M^(1) psi^(>)>.
  5. Support-separated Beurling falsifier B = {3 x 6} + R_3 at a = 0.75.

Zero zeta zeros, zero explicit formula, zero RH inputs.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PREV_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_l1_rough_tail_balance_identities")
)
sys.path.insert(0, PREV_DIR)
import verify_l1_rough_tail_balance as vlb

V = vlb.V


def sieve_arith(Nmax):
    """Compute mu[n], Lambda[n], rad[n] for 1 <= n <= Nmax."""
    mu = np.ones(Nmax + 1, dtype=np.int64)
    mu[0] = 0
    lam = np.zeros(Nmax + 1, dtype=np.float64)
    rad = np.ones(Nmax + 1, dtype=np.int64)
    rad[0] = 0
    is_prime = np.ones(Nmax + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, Nmax + 1):
        if is_prime[p]:
            if p * p <= Nmax:
                is_prime[p * p :: p] = False
            lp = math.log(p)
            pk = p
            while pk <= Nmax:
                lam[pk] = lp
                pk *= p
            mu[p::p] *= -1
            if p * p <= Nmax:
                mu[p * p :: p * p] = 0
            rad[p::p] *= p
    return mu, lam, rad


def test_ctilde1_algebraic_laws(Nmax=400):
    """Verify exact c~_M^(1)(N; X) = sum_{d|N, d<X} mu(d)(log X - log d) laws for N > 1,
    including the exact endpoint X = rad(N) under both strict (d < X) and non-strict (d <= X)
    conventions plus contrast X = rad(N) - 0.5 failure (per Turbo addendum 06f6ae52)."""
    mu, lam, rad = sieve_arith(Nmax)
    max_err_rad_strict = 0.0
    max_err_rad_nonstrict = 0.0
    max_err_rad_plus = 0.0
    max_err_int = 0.0
    below_rad_fail_count = 0
    for N in range(2, Nmax + 1):
        # Exact endpoint X = rad(N) under both d < X and d <= X (N > 1)
        Xr = float(rad[N])
        s_strict = sum(mu[d] * (math.log(Xr) - math.log(d)) for d in range(1, N + 1) if N % d == 0 and d < Xr and mu[d] != 0)
        s_nonstrict = sum(mu[d] * (math.log(Xr) - math.log(d)) for d in range(1, N + 1) if N % d == 0 and d <= Xr and mu[d] != 0)
        max_err_rad_strict = max(max_err_rad_strict, abs(s_strict - lam[N]))
        max_err_rad_nonstrict = max(max_err_rad_nonstrict, abs(s_nonstrict - lam[N]))
        # Contrast: X = rad(N) - 0.5 fails to collapse
        Xb = max(1.0 + 1e-9, Xr - 0.5)
        s_below = sum(mu[d] * (math.log(Xb) - math.log(d)) for d in range(1, N + 1) if N % d == 0 and d < Xb and mu[d] != 0)
        if abs(s_below - lam[N]) > 1e-3:
            below_rad_fail_count += 1
        # Exact value at X = rad(N) + 0.5 must equal Lambda(N)
        X = rad[N] + 0.5
        s = sum(mu[d] * (math.log(X) - math.log(d)) for d in range(1, N + 1) if N % d == 0 and d < X and mu[d] != 0)
        max_err_rad_plus = max(max_err_rad_plus, abs(s - lam[N]))
        # Exact integral int_1^X c_M(N; t) dt/t at X = sqrt(N) + 0.3
        X2 = math.sqrt(N) + 0.3
        divs = [d for d in range(1, N + 1) if N % d == 0 and d < X2]
        s2 = sum(mu[d] * (math.log(X2) - math.log(d)) for d in divs if mu[d] != 0)
        pts = sorted(set(divs + [X2]))
        integ = 0.0
        cur_c = 0
        for i in range(len(pts) - 1):
            if pts[i] in divs:
                cur_c += int(mu[int(pts[i])])
            integ += cur_c * (math.log(pts[i + 1]) - math.log(pts[i]))
        max_err_int = max(max_err_int, abs(s2 - integ))
    assert max_err_rad_strict < 1e-12, f"rad strict endpoint failed: {max_err_rad_strict}"
    assert max_err_rad_nonstrict < 1e-12, f"rad non-strict endpoint failed: {max_err_rad_nonstrict}"
    assert max_err_rad_plus < 1e-12, f"rad+0.5 collapse failed: {max_err_rad_plus}"
    assert max_err_int < 1e-12, f"integral identity failed: {max_err_int}"
    assert below_rad_fail_count > 390, f"expected contrast failure below rad(N), got {below_rad_fail_count}"
    print(
        f"ALGEBRAIC LAWS (2<=N<={Nmax}) | rad(N) strict={max_err_rad_strict:.2e} non-strict={max_err_rad_nonstrict:.2e} "
        f"| rad(N)+0.5={max_err_rad_plus:.2e} | int={max_err_int:.2e} | rad(N)-0.5 fails={below_rad_fail_count}/{Nmax-1} [PASS]"
    )


def eval_riesz1_terms_at_u(u_pts, L, L1, u_grid, f_vals, psi, ns_rough, mu, lam, v_max):
    """Evaluate all 4 terms of the Riesz-1 identity AND sharp-cutoff A_M f, B_M psi^(>) at u_pts < L_1."""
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

    # Precompute rough divisors for all rough N up to max N needed
    N_max_needed = int(math.exp(v_max - float(np.min(u_pts)))) + 2
    ns_use = ns_rough[ns_rough <= N_max_needed]
    ns_gt1 = ns_use[ns_use > 1]
    log_ns = np.log(ns_use)
    inv_sqrt_ns = 1.0 / np.sqrt(ns_use)

    # For speed, evaluate via fixed-u loop over u_pts (say 120 points on (-6, -L))
    psi_u = interp_arr(psi, u_pts)
    lhs_main = (L1 - u_pts) * psi_u
    lhs_lam = np.zeros_like(u_pts)
    rhs_A1 = np.zeros_like(u_pts)
    rhs_B1 = np.zeros_like(u_pts)
    sharp_A = np.zeros_like(u_pts)
    sharp_B = np.zeros_like(u_pts)

    # Precompute squarefree rough d with mu(d) != 0
    sf_mask = mu[ns_use] != 0
    ds_sf = ns_use[sf_mask]
    mu_sf = mu[ds_sf].astype(np.float64)
    log_ds = np.log(ds_sf)
    inv_sqrt_ds = 1.0 / np.sqrt(ds_sf)

    # Precompute prime-power rough N with Lambda(N) > 0
    pp_mask = lam[ns_gt1] > 0
    ns_pp = ns_gt1[pp_mask]
    lam_pp = lam[ns_pp]
    log_pp = np.log(ns_pp)
    inv_sqrt_pp = 1.0 / np.sqrt(ns_pp)

    for k, uk in enumerate(u_pts):
        logX = L1 - uk
        X = math.exp(logX)

        # 1. Prime-power von Mangoldt sum: 1 < N < X
        m_pp = ns_pp < X
        if np.any(m_pp):
            vals = interp_arr(psi, uk + log_pp[m_pp])
            lhs_lam[k] = float(np.sum(lam_pp[m_pp] * inv_sqrt_pp[m_pp] * vals))

        # 2. RHS A~^(1) f and sharp A f: d < X with -uk - log d in [-L, L]
        # Note -uk - log d >= -L <=> log d <= L - uk; and <= L <=> log d >= -L - uk
        m_d = (ds_sf < X) & (log_ds >= -L - uk - 1e-12) & (log_ds <= L - uk + 1e-12)
        if np.any(m_d):
            f_shift = interp_arr(f_vals, -uk - log_ds[m_d])
            rhs_A1[k] = float(np.sum(mu_sf[m_d] * (logX - log_ds[m_d]) * inv_sqrt_ds[m_d] * f_shift))
            sharp_A[k] = float(np.sum(mu_sf[m_d] * inv_sqrt_ds[m_d] * f_shift))

        # 3. RHS B~^(1) psi^(>) and sharp B psi^(>): N >= X, u + log N <= v_max
        # Use Dirichlet convolution directly: sum_{d < X} mu(d) w(d) d^{-1/2} (R_M psi^(>))(u + log d) ...
        # WAIT: (M_M^(w) (I+R_M) psi)(u) = sum_{d < X} mu(d) w(d) d^{-1/2} (sum_{m >= 1} m^{-1/2} psi(u + log(dm)))
        # Separating dm < X vs dm >= X gives B~^(1) psi^(>) = sum_{d < X} mu(d) (log X - log d) d^{-1/2} sum_{m >= X/d} m^{-1/2} psi(u + log(dm))!
        # That computes B~^(1) AND sharp B in O(X * (N_max/X)) without factoring N!
        max_N = int(math.exp(v_max - uk))
        m_d_all = ds_sf < X
        ds_k = ds_sf[m_d_all]
        mu_k = mu_sf[m_d_all]
        ld_k = log_ds[m_d_all]
        wd_k = inv_sqrt_ds[m_d_all]

        # Vectorize over rough N >= ceil(X) up to max_N by accumulating c_M(N; X) and c~^(1)(N; X) via divisors d < X
        n_lo = int(math.ceil(X - 1e-12))
        if n_lo <= max_N:
            c0 = np.zeros(max_N + 1, dtype=np.float64)
            c1 = np.zeros(max_N + 1, dtype=np.float64)
            for d_val, m_val, ld_val in zip(ds_k, mu_k, ld_k):
                # Multiples of d_val in [n_lo, max_N]
                start = ((n_lo + d_val - 1) // d_val) * d_val
                if start <= max_N:
                    c0[start : max_N + 1 : d_val] += m_val
                    c1[start : max_N + 1 : d_val] += m_val * (logX - ld_val)
            # Restrict to M-rough N in [n_lo, max_N]
            ns_tail = ns_use[(ns_use >= n_lo) & (ns_use <= max_N)]
            if len(ns_tail):
                psi_tail = interp_arr(psi, uk + np.log(ns_tail))
                inv_tail = 1.0 / np.sqrt(ns_tail)
                rhs_B1[k] = float(np.sum(c1[ns_tail] * inv_tail * psi_tail))
                sharp_B[k] = float(np.sum(c0[ns_tail] * inv_tail * psi_tail))

    return psi_u, lhs_main, lhs_lam, rhs_A1, rhs_B1, sharp_A, sharp_B


def run_case(label, M, a, func, beurling_primes=None, N=1 << 16, U_grid=18.0, v_max=10.5, u_min=-5.5):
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
    mu, lam, _ = sieve_arith(Nmax)
    ns_rough = vlb.rough_ints(M, Nmax)

    # Sample grid on (u_min, -L) for L^2, U-moment, and cancellation checks
    u_pts = np.linspace(u_min, -L - 0.02, 180)
    du_s = u_pts[1] - u_pts[0]
    psi_u, lhs_main, lhs_lam, rhs_A1, rhs_B1, sharp_A, sharp_B = eval_riesz1_terms_at_u(
        u_pts, L, L1, u, f_vals, psi, ns_rough, mu, lam, v_max
    )

    lhs_tot = lhs_main + lhs_lam
    rhs_tot = rhs_A1 - rhs_B1
    rel_riesz = float(np.linalg.norm(lhs_tot - rhs_tot) / max(1e-12, np.linalg.norm(lhs_tot)))

    # Compare blowup ratios: sharp ||A||/||psi|| vs Riesz-1 ||A~^(1)||/||lhs_main||
    norm_psi = float(np.sqrt(np.sum(psi_u**2) * du_s))
    norm_sharp_A = float(np.sqrt(np.sum(sharp_A**2) * du_s))
    norm_sharp_B = float(np.sqrt(np.sum(sharp_B**2) * du_s))
    norm_main = float(np.sqrt(np.sum(lhs_main**2) * du_s))
    norm_lam = float(np.sqrt(np.sum(lhs_lam**2) * du_s))
    norm_A1 = float(np.sqrt(np.sum(rhs_A1**2) * du_s))
    norm_B1 = float(np.sqrt(np.sum(rhs_B1**2) * du_s))

    # Pairing with psi_- on (u_min, -L):
    # P_main = int (L_1 - u) psi^2 du > 0, P_lam = <psi_-, Lambda_M^< psi>, P_A1 = <psi_-, A~^(1) f>, P_B1 = -<psi_-, B~^(1) psi^(>)>
    P_main = float(np.sum(psi_u * lhs_main) * du_s)
    P_lam = float(np.sum(psi_u * lhs_lam) * du_s)
    P_A1 = float(np.sum(psi_u * rhs_A1) * du_s)
    P_B1 = float(-np.sum(psi_u * rhs_B1) * du_s)
    rel_pair = abs((P_main + P_lam) - (P_A1 + P_B1)) / max(1e-12, abs(P_main) + abs(P_lam))

    sharp_blow = norm_sharp_A / max(1e-12, norm_psi)
    riesz_blow = norm_A1 / max(1e-12, norm_main)

    print(
        f"{label:14s} | rel_id={rel_riesz:.2e} rel_pair={rel_pair:.2e} | "
        f"sharp_A/psi={sharp_blow:6.2f}x -> riesz_A1/main={riesz_blow:6.2f}x (lam/main={norm_lam/max(1e-12,norm_main):.2f}) | "
        f"P_main={P_main:+8.3f} P_lam={P_lam:+8.3f} | P_A1={P_A1:+8.3f} P_B1={P_B1:+8.3f}"
    )

    if beurling_primes is None:
        assert rel_riesz < 1e-4, f"{label}: Riesz-1 identity failed: {rel_riesz}"
        assert rel_pair < 5e-6, f"{label}: Riesz-1 pairing failed: {rel_pair}"
    else:
        assert rel_riesz > 0.3, f"{label}: expected O(1) Beurling failure, got {rel_riesz}"


def main():
    test_ctilde1_algebraic_laws(400)
    print("\n=== RIESZ-1 MOBIUS-VON MANGOLDT LEFT-TAIL IDENTITY & BOUNDED-WEIGHT COMPARISON ===")
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None, 1 << 18, 48.0, 10.5, -3.5),
        ("M=2 cos w=60", 2, 0.50, lambda u, a: V.f_cos_pn(u, a, 60.0), None, 1 << 18, 48.0, 10.5, -3.5),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None, 1 << 18, 48.0, 10.5, -3.5),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None, 1 << 18, 48.0, 10.5, -3.5),
        ("M=3 cos w=30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), None, 1 << 18, 48.0, 10.5, -3.5),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None, 1 << 18, 48.0, 10.5, -3.5),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3], 1 << 18, 48.0, 10.5, -3.5),
    ]
    for c in cases:
        run_case(*c)
    print("ALL RIESZ-1 MOBIUS-VON MANGOLDT CHECKS AND BEURLING FALSIFIER PASSED.")


if __name__ == "__main__":
    main()
