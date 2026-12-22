#!/usr/bin/env python3
"""
Verification script for:
  Exact Sign Structure & Mellin/Von Mangoldt Moment Laws of c_M(N; X),
  Left-Dead-Zone Reduction, Fixed-Cutoff Mobius Operator Identity,
  and Left-Tail Separate-Term Divergence Obstruction (with Beurling Falsifier).

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Zero zeta, zero explicit formula, zero RH used anywhere.
"""
import math
import os
import sys
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
L1_DIR = os.path.normpath(os.path.join(THIS_DIR, "..", "2026-12-21_l1_rough_tail_balance_identities"))
sys.path.insert(0, L1_DIR)
import verify_l1_rough_tail_balance as L1


def rad_and_primes(n: int):
    ps = []
    t = n
    d = 2
    while d * d <= t:
        if t % d == 0:
            ps.append(d)
            while t % d == 0:
                t //= d
        d += 1
    if t > 1:
        ps.append(t)
    r = 1
    for p in ps:
        r *= p
    return r, ps


def exact_log_moment(N: int, j: int, mu_arr) -> float:
    """Exact int_1^N (log X)^j c_M(N; X) dX/X = sum_{d|N} mu(d) ((log N)^{j+1} - (log d)^{j+1})/(j+1)."""
    lnN = math.log(N)
    s = 0.0
    d = 1
    while d * d <= N:
        if N % d == 0:
            m = int(mu_arr[d])
            if m != 0:
                s += m * (lnN ** (j + 1) - math.log(d) ** (j + 1)) / (j + 1)
            if d * d != N:
                d2 = N // d
                m2 = int(mu_arr[d2])
                if m2 != 0:
                    s += m2 * (lnN ** (j + 1) - math.log(d2) ** (j + 1)) / (j + 1)
        d += 1
    return s


def exact_mellin_c(N: int, s: complex, mu_arr) -> complex:
    """Exact int_1^N X^{-s} c_M(N; X) dX/X = sum_{d|N} mu(d) (d^{-s} - N^{-s}) / s."""
    tot = 0j
    d = 1
    while d * d <= N:
        if N % d == 0:
            m = int(mu_arr[d])
            if m != 0:
                tot += m * (d ** (-s) - N ** (-s)) / s
            if d * d != N:
                d2 = N // d
                m2 = int(mu_arr[d2])
                if m2 != 0:
                    tot += m2 * (d2 ** (-s) - N ** (-s)) / s
        d += 1
    return tot


def check_theorem1():
    print("=== 1. Theorem 1: Radical Collapse, Vanishing Zone, Palindromic Symmetry & Mellin/Von Mangoldt Moments ===")
    Nmax = 300
    mu_arr = L1.mobius_sieve(Nmax)

    max_err_rad = 0
    max_err_vanish = 0
    max_err_sym = 0
    max_err_mellin = 0.0
    max_err_mom = 0.0
    max_err_lambda = 0.0
    rad_cases = 0
    sym_cases = 0
    mom_cases = 0

    s_tests = [0.7 + 1.3j, -0.4 + 2.1j, 1.5 - 0.8j]

    for N in range(2, Nmax + 1):
        r, ps = rad_and_primes(N)
        w = len(ps)

        # (a) Radical collapse & vanishing on (rad(N), N]
        xs = [1.01, 1.7, 2.5, r - 0.05, r + 0.05, 0.5 * (r + N), float(N)]
        for X in xs:
            if 1.0 < X <= N:
                cN = L1.c_M_coeff(N, X, mu_arr)
                if X <= r:
                    cr = L1.c_M_coeff(r, X, mu_arr)
                    max_err_rad = max(max_err_rad, abs(cN - cr))
                else:
                    max_err_vanish = max(max_err_vanish, abs(cN))
                rad_cases += 1

        # (b) Palindromic/antipalindromic symmetry for squarefree r
        if r == N:
            for frac in [0.05, 0.21, 0.49, 0.51, 0.77, 0.96]:
                X = 1.0 + frac * (r - 1.0)
                if abs(r / X - round(r / X)) < 1e-7 or abs(X - round(X)) < 1e-7:
                    X += 1.3e-4
                if 1.0 < X < r:
                    lhs = L1.c_M_coeff(r, X, mu_arr)
                    rhs = ((-1) ** (w - 1)) * L1.c_M_coeff(r, (r / X) + 1e-9, mu_arr)
                    max_err_sym = max(max_err_sym, abs(lhs - rhs))
                    sym_cases += 1

        # (c) Exact Mellin transform: (1/s) * prod_{p|N} (1 - p^{-s})
        for s in s_tests:
            lhs = exact_mellin_c(N, s, mu_arr)
            prod = 1.0 + 0j
            for p in ps:
                prod *= (1.0 - p ** (-s))
            rhs = prod / s
            max_err_mellin = max(max_err_mellin, abs(lhs - rhs))

        # (d) Vanishing moments 0 <= j <= w - 2 and leading moment j = w - 1
        for j in range(w):
            val = exact_log_moment(N, j, mu_arr)
            if j < w - 1:
                exp_val = 0.0
            else:
                prod_log = 1.0
                for p in ps:
                    prod_log *= math.log(p)
                exp_val = ((-1) ** (w - 1)) * math.factorial(w - 1) * prod_log
            max_err_mom = max(max_err_mom, abs(val - exp_val))
            mom_cases += 1

        # Von Mangoldt j=0 check
        lam_expected = math.log(ps[0]) if w == 1 else 0.0
        max_err_lambda = max(max_err_lambda, abs(exact_log_moment(N, 0, mu_arr) - lam_expected))

    print(f"  Radical collapse ({rad_cases} cases): max_err={max_err_rad}, vanishing_on_(rad,N]_max_err={max_err_vanish}")
    print(f"  Squarefree palindromic symmetry ({sym_cases} cases): max_err={max_err_sym}")
    print(f"  Mellin transform (N<=300, 3 complex s): max_err={max_err_mellin:.3e}")
    print(f"  Log-moments 0..w-1 ({mom_cases} cases): max_err={max_err_mom:.3e}, von_Mangoldt_j0_max_err={max_err_lambda:.3e}")
    assert max_err_rad == 0 and max_err_vanish == 0 and max_err_sym == 0
    assert max_err_mellin < 1e-12 and max_err_mom < 1e-11 and max_err_lambda < 1e-12


def check_theorem2():
    print("\n=== 2. Theorem 2: Left-Dead-Zone Formula & Fixed-Cutoff Mobius Operator Identity ===")
    mu_arr = L1.mobius_sieve(2000)

    # (a) Left dead zone formula: for p_{M+1} < X < p_{M+1}^2 and gcd(N, P_M)=1, N >= X
    ldz_err = 0
    ldz_cases = 0
    for M, p_next in [(2, 3), (3, 5), (5, 7)]:
        ns = L1.rough_ints(M, 1500)
        ns = ns[ns > 1]
        for X in np.linspace(p_next + 0.05, p_next ** 2 - 0.05, 8):
            for N in ns[ns >= X]:
                _, ps = rad_and_primes(int(N))
                c_exact = L1.c_M_coeff(int(N), float(X), mu_arr)
                c_ldz = 1 - sum(1 for p in ps if p < X)
                ldz_err = max(ldz_err, abs(c_exact - c_ldz))
                ldz_cases += 1

    # (b) Fixed-cutoff operator identity: M_M^(Y)(I + R_M) = I + E_M^(Y)
    op_err = 0
    op_cases = 0
    for M in [2, 3, 5]:
        ns_set = set(int(x) for x in L1.rough_ints(M, 400))
        for Y in [1, 3, 5, 7, 11, 25, 49]:
            for N in sorted(ns_set):
                lhs = sum(int(mu_arr[d]) for d in range(1, min(N, Y) + 1) if N % d == 0 and d in ns_set)
                if N == 1:
                    rhs = 1
                elif N <= Y:
                    rhs = 0
                else:
                    rhs = L1.c_M_coeff(N, Y + 1e-9, mu_arr)
                op_err = max(op_err, abs(lhs - rhs))
                op_cases += 1

    # (c) Divisor-truncation identity for c_M(N; N e^{-y})
    trunc_err = 0
    trunc_cases = 0
    for y in [0.0, 0.5, 1.2, 2.0, 3.1, 4.5]:
        ey = math.exp(y)
        for N in range(1, 501):
            lhs = 0
            d = 1
            while d * d <= N:
                if N % d == 0:
                    m = N // d
                    if m <= ey:
                        lhs -= int(mu_arr[d])
                    if d * d != N:
                        if d <= ey:
                            lhs -= int(mu_arr[m])
                d += 1
            if N == 1:
                rhs = -1
            elif N < ey:
                rhs = 0
            else:
                rhs = L1.c_M_coeff(N, N / ey, mu_arr)
            trunc_err = max(trunc_err, abs(lhs - rhs))
            trunc_cases += 1

    print(f"  Left-dead-zone c_M = 1 - #{{p|N: p<X}} ({ldz_cases} cases): max_err={ldz_err}")
    print(f"  Fixed-cutoff M_M^(Y)(I+R_M)=I+E_M^(Y) ({op_cases} cases): max_err={op_err}")
    print(f"  Divisor-truncation c_M(N; N e^{{-y}}) ({trunc_cases} cases): max_err={trunc_err}")
    assert ldz_err == 0 and op_err == 0 and trunc_err == 0


def check_theorem3_and_falsifier():
    print("\n=== 3. Theorem 3: Separate-Term Blowup vs Joint Cancellation on In-Regime Witnesses ===")
    cases = [
        ("M2_pn6",   2, 0.500, L1.V.f_pn6),
        ("M2_cos60", 2, 0.467, lambda u, a: L1.V.f_cos_pn(u, a, 60.0)),
        ("M3_pn6",   3, 0.750, L1.V.f_pn6),
        ("M3_cos30", 3, 0.684, lambda u, a: L1.V.f_cos_pn(u, a, 30.0)),
        ("M3_mixed", 3, 0.750, L1.f_mixed_pn6),
        ("M5_pn6",   5, 0.850, L1.V.f_pn6),
    ]
    N = 1 << 17
    U_grid = 18.0
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid, N, endpoint=False)
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N, d=du)
    v_max = 9.0

    for label, M, a, func in cases:
        p_next = {2: 3, 3: 5, 5: 7}[M]
        L = a
        L1_val = math.log(p_next) - L
        f = func(u, a)
        psi, _ = L1.V.compute_JM(f, M, r_grid, du)

        m_neg = (u < -L) & (u > -v_max)
        u_neg = u[m_neg]
        psi_neg = psi[m_neg]

        Nmax = int(math.exp(v_max + L)) + 5
        mu_big = L1.mobius_sieve(Nmax)
        ns = L1.rough_ints(M, Nmax)
        ns_gt1 = ns[ns > 1]
        A_neg = np.zeros_like(u_neg)
        for d in ns_gt1:
            md = int(mu_big[d])
            if md == 0:
                continue
            arg = -u_neg - math.log(d)
            mask = (arg > -L) & (arg < L)
            if np.any(mask):
                A_neg[mask] += md * (d ** -0.5) * func(arg[mask], a)
        B_neg = A_neg - psi_neg

        m_ldz = u_neg > -L1_val
        max_A_ldz = float(np.max(np.abs(A_neg[m_ldz])))
        assert max_A_ldz == 0.0

        n_psi = float(np.sum(psi_neg ** 2) * du)
        n_A = float(np.sum(A_neg ** 2) * du)
        n_B = float(np.sum(B_neg ** 2) * du)
        u_psi = float(np.sum(u_neg * psi_neg ** 2) * du)
        u_A = float(np.sum(u_neg * A_neg ** 2) * du)
        u_B = float(np.sum(u_neg * B_neg ** 2) * du)
        l2_ratio = n_psi / (n_A + n_B)
        u_ratio = abs(u_psi) / (abs(u_A) + abs(u_B))
        print(
            f"  {label:8s} (M={M}, L={L:.3f}, L1={L1_val:.3f}): max|A|_ldz={max_A_ldz:.1e} | "
            f"||psi_-||^2={n_psi:10.3f}, ||A||^2={n_A:11.3f}, ||B||^2={n_B:11.3f} (ratio={l2_ratio:.5f}) | "
            f"U(psi_-)={u_psi:11.3f}, U(A)={u_A:13.3f}, U(B)={u_B:13.3f} (ratio={u_ratio:.5f})"
        )

        # v-scaling log for M2_pn6
        if label == "M2_pn6":
            print("    [M2_pn6 v-scaling of separate-term divergence vs convergent psi_-]:")
            for vc in [2.0, 4.0, 6.0, 8.0, 9.0]:
                mk = u_neg > -vc
                print(
                    f"      v={vc:3.1f}: ||psi_-||^2={np.sum(psi_neg[mk]**2)*du:8.3f}, "
                    f"||A||^2={np.sum(A_neg[mk]**2)*du:9.3f}, ||B||^2={np.sum(B_neg[mk]**2)*du:9.3f} | "
                    f"U(psi_-)={np.sum(u_neg[mk]*psi_neg[mk]**2)*du:9.3f}, "
                    f"U(A)={np.sum(u_neg[mk]*A_neg[mk]**2)*du:10.3f}, U(B)={np.sum(u_neg[mk]*B_neg[mk]**2)*du:10.3f}"
                )

    # Prime-power vs composite split of B_M psi^(>) on M2_pn6 in [-4, -L]
    print("\n=== 4. Prime-Power (omega=1) vs Composite (omega>=2) Split of B_M psi^(>) (M=2, pn6) ===")
    M, a, func = 2, 0.500, L1.V.f_pn6
    L1_val = math.log(3) - a
    f = func(u, a)
    psi, _ = L1.V.compute_JM(f, M, r_grid, du)
    u_sub = np.linspace(-4.0, -a - 0.02, 50)
    Nsub_max = int(math.exp(4.0 + 6.5)) + 5
    mu_sub = L1.mobius_sieve(Nsub_max)
    ns_sub = L1.rough_ints(M, Nsub_max)
    ns_sub = ns_sub[ns_sub > 1]
    spf = np.arange(Nsub_max + 1)
    for i in range(2, int(Nsub_max ** 0.5) + 1):
        if spf[i] == i:
            spf[i * i :: i] = np.minimum(spf[i * i :: i], i)
    is_pp = np.zeros(Nsub_max + 1, dtype=bool)
    for n in ns_sub:
        p = spf[n]
        t = n
        while t % p == 0:
            t //= p
        if t == 1:
            is_pp[n] = True

    A_sub = np.zeros_like(u_sub)
    for d in ns_sub[ns_sub <= int(math.exp(4.0 + a)) + 5]:
        md = int(mu_sub[d])
        if md == 0:
            continue
        arg = -u_sub - math.log(d)
        mk = (arg > -a) & (arg < a)
        if np.any(mk):
            A_sub[mk] += md * (d ** -0.5) * func(arg[mk], a)
    B_exact_sub = A_sub - np.interp(u_sub, u, psi)

    B_pp = np.zeros_like(u_sub)
    B_comp = np.zeros_like(u_sub)
    for idx, uu in enumerate(u_sub):
        X = math.exp(L1_val - uu)
        n_lo = int(math.ceil(X))
        n_hi = min(Nsub_max, int(math.exp(6.5 - uu)))
        sub_ns = ns_sub[(ns_sub >= n_lo) & (ns_sub <= n_hi)]
        s_pp = 0.0
        s_comp = 0.0
        for Nn in sub_ns:
            c = L1.c_M_coeff(int(Nn), X, mu_sub)
            if c == 0:
                continue
            val = c * (Nn ** -0.5) * float(np.interp(uu + math.log(Nn), u, psi))
            if is_pp[Nn]:
                s_pp += val
            else:
                s_comp += val
        B_pp[idx] = s_pp
        B_comp[idx] = s_comp

    rec_err = float(np.linalg.norm(B_pp + B_comp - B_exact_sub) / np.linalg.norm(B_exact_sub))
    n_pp = float(np.linalg.norm(B_pp))
    n_comp = float(np.linalg.norm(B_comp))
    n_tot = float(np.linalg.norm(B_exact_sub))
    print(f"  rec_err={rec_err:.3e}, ||B_tot||={n_tot:.5f}, ||B_pp||={n_pp:.5f}, ||B_comp||={n_comp:.5f}, comp/pp={n_comp/n_pp:.4f}")
    assert rec_err < 1e-5

    # 5. Support-separated Beurling falsifier on left dead zone (-L1, -L)
    print("\n=== 5. Support-Separated Beurling Falsifier on Left Dead Zone (-L1, -L) ===")
    M_b, a_b = 3, 0.75
    L1_b = math.log(5) - a_b
    N_b = 1 << 18
    U_b = 36.0
    du_b = 2.0 * U_b / N_b
    u_b = np.linspace(-U_b, U_b, N_b, endpoint=False)
    r_b = 2.0 * np.pi * np.fft.fftfreq(N_b, d=du_b)
    f_b = L1.V.f_pn6(u_b, a_b)
    psi_real, _ = L1.V.compute_JM(f_b, M_b, r_b, du_b)
    psi_beur = L1.compute_JM_beurling(f_b, [6.0, 6.0, 6.0], r_b, du_b)

    u_ldz = np.linspace(-L1_b + 0.015, -a_b - 0.015, 5)
    Nmax_b = int(math.exp(L1_b + 7.5)) + 5
    mu_b = L1.mobius_sieve(Nmax_b)
    ns_b = L1.rough_ints(M_b, Nmax_b)
    ns_b = ns_b[ns_b > 1]

    def eval_B_ldz(psi_arr):
        out = np.zeros_like(u_ldz)
        for idx, uu in enumerate(u_ldz):
            X = math.exp(L1_b - uu)
            n_lo = int(math.ceil(X))
            n_hi = min(Nmax_b, int(math.exp(7.5 - uu)))
            s = 0.0
            for Nn in ns_b[(ns_b >= n_lo) & (ns_b <= n_hi)]:
                c = L1.c_M_coeff(int(Nn), X, mu_b)
                if c != 0:
                    s += c * (Nn ** -0.5) * float(np.interp(uu + math.log(Nn), u_b, psi_arr))
            out[idx] = s
        return out

    real_lhs = np.interp(u_ldz, u_b, psi_real)
    real_rhs = -eval_B_ldz(psi_real)
    real_rel = float(np.linalg.norm(real_lhs - real_rhs) / np.linalg.norm(real_lhs))

    beur_lhs = np.interp(u_ldz, u_b, psi_beur)
    beur_rhs = -eval_B_ldz(psi_beur)
    beur_rel = float(np.linalg.norm(beur_lhs - beur_rhs) / np.linalg.norm(beur_lhs))
    print(f"  Real primes (M=3, a=0.75) left-dead-zone lock psi_- == -B_3 psi^(>): rel_err={real_rel:.3e}")
    print(f"  Beurling B={{3x6}} with R_3 left-dead-zone lock:                      rel_err={beur_rel:.3e} (FAILS O(1))")
    assert real_rel < 1e-4 and beur_rel > 0.5
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    check_theorem1()
    check_theorem2()
    check_theorem3_and_falsifier()
