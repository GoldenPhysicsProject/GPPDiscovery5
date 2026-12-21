#!/usr/bin/env python3
r"""
Verification of three structural falsifiers & exact complement-lock identity for Q_lag^{(M)} and Z_M:
  1. Threshold-crossing falsifier (widening L past 0.5 * log(p_{M+1})):
     On genuine C^3 pole-neutral even witness f_{pn,6}(.; L) in V_0(2L):
       - Support separation breaks at L_crit = 0.5 * log(p_{M+1}).
       - Q_lag^{(M)} breaks FIRST, turning strictly negative for real primes:
         * M = 2 (L_crit = 0.5493): Q_lag^{(2)} = -3.064271 < 0 at L = 1.50 (while Z_mom = +0.2996 > 0);
           Z_mom turns negative SECOND (-0.7506 at L = 1.80) when negative overlap -2<f, U R_2 f> overpowers -<R_2 f, U R_2 f>.
         * M = 3 (L_crit = 0.8047): Q_lag^{(3)} = -0.2551 < 0 at L = 2.20 (while Z_mom = +1.1655 > 0).
  2. Support-separated Beurling falsifier:
     Pair B = {3 x 6} with R_3 (next prime 5) on f_{pn,6}(.; 0.75) in V_0(1.5):
       - Support separation 2L = 1.50 < log(5) = 1.6094 HOLDS (overlap = 0),
       - Rough-sieved RHS positivity -<Z_3 f, U Z_3 f> = +45.504549 >= +22.119858 > 0 HOLDS,
       - Yet Q_lag^B = <J_B f, U J_B f> = -19.220339 < 0 FAILS,
       - Because direct u-space Poisson intertwining Z_3(J_B f) == J(Z_3 f) FAILS by O(1) (max diff = 46.115329, including on u < -0.75).
  3. Exact Complement-Lock Identity & Sign Structure of T_self, T_cross, Delta_M:
     On R \ W_M(L) (including u < -L and the dead zone (L, log p_{M+1} - L)), R_M(J_M f) = -J_M f identically,
     locking T_self|_{u<-L} = Q_lag|_{u<-L} < 0 and T_cross|_{u<-L} = -2 Q_lag|_{u<-L} > 0.
     Across M = 2, 3, 5, 7, 11 on four even C^3 pole-neutral witnesses (f_{pn,6} at a=0.5, 0.75; f_2bump; f_osc(w=15)):
       - T_self, Delta_M = Z_mom - Q_lag, and T_cross|_{u>=-L} all change sign across (witness, M).
       - Total T_cross remains strictly positive across all 20 tested pairs (dominated by the left-half-line lock).
     Note: Z_M f integrals are truncated at u = -11.0 (or -10.0 in sweep 1), where |Z_M f(u)| = O(e^{3u/2}) makes the tail < 1e-6.

Zero-zeta / Zero-RH discipline: no zero of zeta, no explicit formula, no RH assumption anywhere.
Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import numpy as np
from scipy import special


def rho_bar(r):
    return np.real(special.digamma(0.25 + 0.5j * r)) - np.log(np.pi)


def S_arch(r):
    s = 0.25 - 0.5j * r
    ph = np.imag(special.loggamma(s) - s * np.log(np.pi))
    return np.exp(2j * ph)


def primes_up_to(M):
    res = []
    for n in range(2, M + 1):
        if all(n % p != 0 for p in res):
            res.append(n)
    return res


def next_prime(M):
    n = max(2, M + 1)
    while True:
        if all(n % d != 0 for d in range(2, int(n**0.5) + 1)):
            return n
        n += 1


def S_fin(r, primes):
    res = np.ones_like(r, dtype=complex)
    for q in primes:
        num = 1.0 - (q ** -0.5) * np.exp(-1j * r * np.log(q))
        res *= num / np.conj(num)
    return res


def P_lag_symbol(r, primes, k_max=60):
    out = np.zeros_like(r, dtype=float)
    for p in primes:
        lp = np.log(float(p))
        for k in range(1, k_max + 1):
            out += (2.0 * lp / (p ** (0.5 * k))) * np.cos(k * r * lp)
    return out


def g6_hat(r, a):
    ar = np.abs(a * r)
    out = np.empty_like(ar, dtype=float)
    small = ar < 1e-8
    out[small] = a * (2048.0 / 3003.0)
    ar_b = ar[~small]
    out[~small] = a * np.sqrt(np.pi) * special.gamma(7.0) * ((2.0 / ar_b) ** 6.5) * special.jv(6.5, ar_b)
    return out


def f6(u, a):
    u = np.asarray(u, dtype=float)
    x = u / a
    mask = np.abs(x) < 1.0
    out = np.zeros_like(u)
    xm = x[mask]
    b = 1.0 - xm * xm
    out[mask] = 12.0 * (b ** 4) * (11.0 * xm * xm - 1.0) / (a * a) - 0.25 * (b ** 6)
    return out


def f6_hat(r, a):
    return -(r * r + 0.25) * g6_hat(r, a)


def f_2bump(u, a):
    b = 0.4 * a
    c = 0.6 * a
    return f6(u - c, b) + f6(u + c, b)


def f_2bump_hat(r, a):
    b = 0.4 * a
    c = 0.6 * a
    return 2.0 * np.cos(c * r) * f6_hat(r, b)


def make_f_osc(w):
    def fn(u, a):
        u = np.asarray(u, dtype=float)
        x = u / a
        mask = np.abs(x) < 1.0
        out = np.zeros_like(u)
        um = u[mask]
        xm = x[mask]
        b = 1.0 - xm * xm
        g = b ** 6
        gp = -12.0 * (b ** 5) * xm / a
        gpp = 12.0 * (b ** 4) * (11.0 * xm * xm - 1.0) / (a * a)
        c = np.cos(w * um)
        s = np.sin(w * um)
        h_pp = gpp * c - 2.0 * w * gp * s - (w * w) * g * c
        out[mask] = h_pp - 0.25 * g * c
        return out

    def fhat(r, a):
        return -(r * r + 0.25) * 0.5 * (g6_hat(r - w, a) + g6_hat(r + w, a))

    return fn, fhat


def compute_JM_u(fhat, SM, r_grid, L_u, dr, N):
    fhat_neg = np.empty_like(fhat)
    fhat_neg[0] = fhat[0]
    fhat_neg[1:] = fhat[:0:-1]
    spec = SM * fhat_neg
    phase = np.exp(-1j * r_grid * L_u)
    return np.real(np.fft.ifft(spec * phase) * (N * dr / (2.0 * np.pi)))


def exact_ZM_f(u_grid, a, primes, f_fn, u_cut=11.0):
    mask = (u_grid >= -u_cut) & (u_grid <= a)
    ug = u_grid[mask]
    n_max = int(np.floor(np.exp(a + u_cut))) + 1
    is_rough = np.ones(n_max + 1, dtype=bool)
    is_rough[0] = False
    for p in primes:
        is_rough[p::p] = False
    ns = np.nonzero(is_rough)[0]
    out_m = np.zeros_like(ug)
    for n in ns:
        ln = np.log(n)
        i0 = np.searchsorted(ug, -a - ln)
        i1 = np.searchsorted(ug, a - ln)
        if i1 > i0:
            out_m[i0:i1] += (n ** -0.5) * f_fn(ug[i0:i1] + ln, a)
    out = np.zeros_like(u_grid)
    out[mask] = out_m
    return out


def flip_J(arr):
    out = np.zeros_like(arr)
    out[1:] = arr[:0:-1]
    return out


def main():
    N = 2 ** 16
    L_u = 100.0
    u_grid = np.linspace(-L_u, L_u, N, endpoint=False)
    du = u_grid[1] - u_grid[0]
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N, d=du)
    dr = r_grid[1] - r_grid[0]
    rb = rho_bar(r_grid)

    # --- PART 1: Threshold crossing ---
    print("=== PART 1: THRESHOLD CROSSING PAST 2L = log(p_{M+1}) ===")
    found_neg_Q2 = False
    found_neg_Z2 = False
    found_neg_Q3 = False
    for M in [2, 3]:
        ps = primes_up_to(M)
        p_next = next_prime(M)
        Plag_r = P_lag_symbol(r_grid, ps)
        SM = S_arch(r_grid) * S_fin(r_grid, ps)
        print(f"\nM = {M}, p_next = {p_next}, L_crit = 0.5*log({p_next}) = {0.5*np.log(p_next):.4f}:")
        for L in [0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.2]:
            fhat = f6_hat(r_grid, L)
            Jf = compute_JM_u(fhat, SM, r_grid, L_u, dr, N)
            Q_fft = float(np.sum(u_grid * Jf**2) * du)
            Q_spec = float((1.0 / (2.0 * np.pi)) * np.sum((rb - Plag_r) * (np.abs(fhat)**2)) * dr)
            err_Q = abs(Q_fft - Q_spec)
            assert err_Q < 1e-8, f"Q mismatch at M={M}, L={L}: {err_Q}"
            ZMf = exact_ZM_f(u_grid, L, ps, f6, u_cut=10.0)
            f_vals = f6(u_grid, L)
            RMf = ZMf - f_vals
            m = (u_grid >= -10.0) & (u_grid <= L)
            Z_mom = float(-np.sum(u_grid[m] * ZMf[m]**2) * du)
            R_mom = float(-np.sum(u_grid[m] * RMf[m]**2) * du)
            ov_mom = float(-2.0 * np.sum(u_grid[m] * f_vals[m] * RMf[m]) * du)
            if M == 2 and abs(L - 1.5) < 1e-9:
                assert Q_fft < -3.0 and Z_mom > 0.0
                found_neg_Q2 = True
            if M == 2 and abs(L - 1.8) < 1e-9:
                assert Q_fft < -4.5 and Z_mom < -0.5
                found_neg_Z2 = True
            if M == 3 and abs(L - 2.2) < 1e-9:
                assert Q_fft < -0.2 and Z_mom > 1.0
                found_neg_Q3 = True
            print(f"  L={L:4.2f} (2L/log p={2*L/np.log(p_next):.3f}): Q_lag={Q_fft:+10.4f}, Z_mom={Z_mom:+10.4f}, -<Rf,URf>={R_mom:+10.4f}, -2<f,URf>={ov_mom:+10.4f} (err_Q={err_Q:.1e})")
    assert found_neg_Q2 and found_neg_Z2 and found_neg_Q3
    # Full-prime compensation check at L = 1.50 (all primes p <= 19 < e^{3.0})
    fhat150 = f6_hat(r_grid, 1.50)
    H_arch_150 = float((1.0 / (2.0 * np.pi)) * np.sum(rb * (np.abs(fhat150)**2)) * dr)
    Q_full_150 = float((1.0 / (2.0 * np.pi)) * np.sum((rb - P_lag_symbol(r_grid, primes_up_to(19))) * (np.abs(fhat150)**2)) * dr)
    assert H_arch_150 < -13.5 and Q_full_150 > 0.0 and Q_full_150 < 1e-3
    print(f"  Full-prime check at L=1.50 (p<=19): H_arch={H_arch_150:+.6f}, Q_lag^(19)={Q_full_150:+.6f} > 0")
    print("[PASS] Part 1: Q_lag^{(M)} turns negative before Z_mom at sampled L past L_crit; restoring primes p<=19 restores positivity.")

    # --- PART 2: Support-separated Beurling falsifier ---
    print("\n=== PART 2: SUPPORT-SEPARATED BEURLING FALSIFIER (B={3x6} + R_3, L=0.75) ===")
    L = 0.75
    fhat75 = f6_hat(r_grid, L)
    B36 = [3, 3, 3, 3, 3, 3]
    SB = S_arch(r_grid) * S_fin(r_grid, B36)
    JB_u = compute_JM_u(fhat75, SB, r_grid, L_u, dr, N)
    Q_B = float(np.sum(u_grid * JB_u**2) * du)
    Q_B_spec = float((1.0 / (2.0 * np.pi)) * np.sum((rb - P_lag_symbol(r_grid, B36)) * (np.abs(fhat75)**2)) * dr)
    assert abs(Q_B - Q_B_spec) < 1e-9 and Q_B < -19.0

    Z3_f_full = exact_ZM_f(u_grid, L, [2, 3], f6, u_cut=10.0)
    m_f = (u_grid >= -10.0) & (u_grid <= L)
    ug_f = u_grid[m_f]
    Z3_f = Z3_f_full[m_f]
    f_m = f6(ug_f, L)
    R3_f = Z3_f - f_m
    ov_B = float(np.sum(np.abs(f_m * R3_f)) * du)
    Z3_f_mom = float(-np.sum(ug_f * Z3_f**2) * du)
    R3_f_norm2 = float(np.sum(R3_f**2) * du)
    lower_bd_B = (np.log(5.0) - L) * R3_f_norm2
    assert ov_B == 0.0 and Z3_f_mom >= lower_bd_B > 0.0

    is_r3 = np.ones(5001, dtype=bool)
    is_r3[0] = False
    is_r3[2::2] = False
    is_r3[3::3] = False
    ns_dir = np.nonzero(is_r3)[0]
    u_eval = np.linspace(-5.0, 5.0, 201)
    Z3_JB_eval = np.zeros_like(u_eval)
    for n in ns_dir:
        Z3_JB_eval += (n ** -0.5) * np.interp(u_eval + np.log(n), u_grid, JB_u, left=0.0, right=0.0)
    JZ3_f_eval = np.interp(-u_eval, ug_f, Z3_f, left=0.0, right=0.0)
    max_diff = float(np.max(np.abs(Z3_JB_eval - JZ3_f_eval)))
    max_left = float(np.max(np.abs(Z3_JB_eval[u_eval < -L])))
    assert max_diff > 40.0 and max_left > 40.0
    print(f"  2L = 1.50 < log(5) = 1.6094 => overlap = {ov_B:.1e}")
    print(f"  -<Z_3 f, U Z_3 f> = +{Z3_f_mom:.6f} >= (log 5 - L)||R_3 f||^2 = +{lower_bd_B:.6f} > 0")
    print(f"  Q_lag^B = <J_B f, U J_B f> = {Q_B:+.6f} < 0 (spec diff = {abs(Q_B - Q_B_spec):.1e})")
    print(f"  Direct Z_3(J_B f) vs J(Z_3 f): max |diff| = {max_diff:.6f}, max left (u<-0.75) = {max_left:.6f}")
    print("[PASS] Part 2: Support separation holds, rough-sieved RHS > 0 holds, yet Q_lag^B < 0 because Poisson fails by O(1).")

    # --- PART 3: Complement-lock identity & sign structure ---
    print("\n=== PART 3: COMPLEMENT-LOCK IDENTITY & SIGN STRUCTURE (M = 2, 3, 5, 7, 11) ===")
    f_osc15, f_osc15_hat = make_f_osc(15.0)
    saw_pos_Ts = False
    saw_neg_Ts = False
    saw_pos_Delta = False
    saw_neg_Delta = False
    saw_pos_Tc_ge = False
    saw_neg_Tc_ge = False
    all_Tc_pos = True

    for fname, f_fn, fhat_fn, a in [
        ("f_pn6(a=0.5)", f6, f6_hat, 0.5),
        ("f_pn6(a=0.75)", f6, f6_hat, 0.75),
        ("f_2bump(a=0.5)", f_2bump, f_2bump_hat, 0.5),
        ("f_osc15(a=0.5)", f_osc15, f_osc15_hat, 0.5),
    ]:
        fhat = fhat_fn(r_grid, a)
        print(f"\nWitness: {fname}")
        for M in [2, 3, 5, 7, 11]:
            ps = primes_up_to(M)
            SM = S_arch(r_grid) * S_fin(r_grid, ps)
            Jf = compute_JM_u(fhat, SM, r_grid, L_u, dr, N)
            Q_spec = float((1.0 / (2.0 * np.pi)) * np.sum((rb - P_lag_symbol(r_grid, ps)) * (np.abs(fhat)**2)) * dr)
            ZMf = exact_ZM_f(u_grid, a, ps, f_fn, u_cut=11.0)
            ZJf = flip_J(ZMf)
            RJf = ZJf - Jf
            m = (u_grid >= -60.0) & (u_grid <= 11.0)
            Q_m = float(np.sum(u_grid[m] * Jf[m]**2) * du)
            Z_m = float(np.sum(u_grid[m] * ZJf[m]**2) * du)
            Ts = float(np.sum(u_grid[m] * RJf[m]**2) * du)
            Tc = float(2.0 * np.sum(u_grid[m] * Jf[m] * RJf[m]) * du)
            Delta = Z_m - Q_m
            assert abs(Delta - (Ts + Tc)) < 1e-8

            # Verify exact complement-lock on u < -a: RJf == -Jf => Ts1 == Q1 and Tc1 == -2*Q1
            r1 = (u_grid >= -60.0) & (u_grid < -a)
            rge = (u_grid >= -a) & (u_grid <= 11.0)
            Q1 = float(np.sum(u_grid[r1] * Jf[r1]**2) * du)
            Ts1 = float(np.sum(u_grid[r1] * RJf[r1]**2) * du)
            Tc1 = float(2.0 * np.sum(u_grid[r1] * Jf[r1] * RJf[r1]) * du)
            Tc_ge = float(2.0 * np.sum(u_grid[rge] * Jf[rge] * RJf[rge]) * du)
            assert abs(Ts1 - Q1) < 1e-10 and abs(Tc1 + 2.0 * Q1) < 1e-10

            if Ts > 0: saw_pos_Ts = True
            if Ts < 0: saw_neg_Ts = True
            if Delta > 0: saw_pos_Delta = True
            if Delta < 0: saw_neg_Delta = True
            if Tc_ge > 0: saw_pos_Tc_ge = True
            if Tc_ge < 0: saw_neg_Tc_ge = True
            if Tc <= 0: all_Tc_pos = False
            print(f"  M={M:2d}: Q={Q_spec:10.3f}, Z={Z_m:10.3f}, Delta={Delta:+9.3f}, Ts={Ts:+9.3f}, Tc={Tc:+9.3f} (Tc(<-a)={Tc1:+9.3f}, Tc(>=-a)={Tc_ge:+9.3f})")

    assert saw_pos_Ts and saw_neg_Ts
    assert saw_pos_Delta and saw_neg_Delta
    assert saw_pos_Tc_ge and saw_neg_Tc_ge
    assert all_Tc_pos
    # Direct u-space rough-sum verification of complement-lock R_3(J_3 f) = -J_3 f on true primes (non-tautological)
    fhat50 = f6_hat(r_grid, 0.5)
    S3 = S_arch(r_grid) * S_fin(r_grid, [2, 3])
    J3_u = compute_JM_u(fhat50, S3, r_grid, L_u, dr, N)
    u_lock = np.array([-3.0, -2.0, -1.0, -0.6, 0.65, 0.85, 1.05]) # u < -0.5 and dead zone (0.5, log 5 - 0.5 = 1.1094)
    R3_J3_dir = np.zeros_like(u_lock)
    def _interp4(v_arr):
        idx = (v_arr + L_u) / du
        i0 = np.floor(idx).astype(int)
        t = idx - i0
        ok = (i0 >= 1) & (i0 + 2 < N)
        res = np.zeros_like(v_arr, dtype=float)
        io = i0[ok]; to = t[ok]
        res[ok] = (
            (-to * (to - 1) * (to - 2) / 6.0) * J3_u[io - 1]
            + ((to + 1) * (to - 1) * (to - 2) / 2.0) * J3_u[io]
            + (-(to + 1) * to * (to - 2) / 2.0) * J3_u[io + 1]
            + ((to + 1) * to * (to - 1) / 6.0) * J3_u[io + 2]
        )
        return res
    is_r3_lock = np.ones(15001, dtype=bool)
    is_r3_lock[0] = False
    is_r3_lock[2::2] = False
    is_r3_lock[3::3] = False
    for n in np.nonzero(is_r3_lock)[0]:
        if n == 1:
            continue
        R3_J3_dir += (n ** -0.5) * _interp4(u_lock + np.log(n))
    J3_at_lock = _interp4(u_lock)
    lock_err = float(np.max(np.abs(R3_J3_dir + J3_at_lock)))
    assert lock_err < 1e-6
    print(f"  Direct u-space true-prime complement-lock check (M=3, a=0.5, u<-0.5 & dead zone): max |R_3(J_3 f) + J_3 f| = {lock_err:.2e}")
    print("[PASS] Part 3: Complement-lock verified (algebraic + direct u-space); T_self, Delta_M, and T_cross|_{u>=-a} change sign; total T_cross > 0 on these 20 pairs (19 in-regime).")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
