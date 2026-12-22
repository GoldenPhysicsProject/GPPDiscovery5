#!/usr/bin/env python3
"""
Verification script for:
  Co-Anchoring Rigidity: Completed-Scattering Involution & Z-Poisson Intertwining
  Pin All Prime Phases.

Zero zeta, zero explicit formula, zero RH inputs.
"""
import math
import mpmath as mp
import numpy as np

mp.mp.dps = 50


def S_fin_M(r, alphas):
    """Fourier symbol S_{fin,M}^{(alpha)}(r) = prod_p (1 - conj(a_p) p^{-1/2 - ir}) / (1 - a_p p^{-1/2 + ir})."""
    val = mp.mpc(1)
    for p, a in alphas.items():
        val *= (1 - mp.conj(a) * mp.power(p, -mp.mpf("0.5") - 1j * r)) / (
            1 - a * mp.power(p, -mp.mpf("0.5") + 1j * r)
        )
    return val


def invol_prod(r, alphas):
    """Fourier symbol F_M(r) = S_{fin,M}^{(alpha)}(r) * S_{fin,M}^{(alpha)}(-r) of (J_M^{(alpha)})^2."""
    return S_fin_M(r, alphas) * S_fin_M(-r, alphas)


def log_deriv_F_M(r, alphas):
    """Exact g_M(r) = F_M'(r) / F_M(r) via logarithmic derivative of each prime factor."""
    total = mp.mpc(0)
    for p, a in alphas.items():
        lp = mp.log(p)
        pm = mp.power(p, -mp.mpf("0.5") - 1j * r)
        pp = mp.power(p, -mp.mpf("0.5") + 1j * r)
        ac = mp.conj(a)
        # d/dr log(1 - ac * p^{-1/2 - ir}) = (i lp ac pm) / (1 - ac pm)
        # d/dr log(1 - ac * p^{-1/2 + ir}) = (-i lp ac pp) / (1 - ac pp)
        # - d/dr log(1 - a * p^{-1/2 + ir}) = (i lp a pp) / (1 - a pp)
        # - d/dr log(1 - a * p^{-1/2 - ir}) = (-i lp a pm) / (1 - a pm)
        total += (
            (1j * lp * ac * pm) / (1 - ac * pm)
            + (-1j * lp * ac * pp) / (1 - ac * pp)
            + (1j * lp * a * pp) / (1 - a * pp)
            + (-1j * lp * a * pm) / (1 - a * pm)
        )
    return total


def f_pn6(u, a=0.5):
    """C^3 pole-neutral witness f_{pn,6}(u; a) = (d^2/du^2 - 1/4)(1 - (u/a)^2)_+^6 in D cap V_0(2a)."""
    u = np.asarray(u, dtype=float)
    t = u / a
    mask = np.abs(t) < 1.0
    out = np.zeros_like(u)
    tm = t[mask]
    s = 1.0 - tm**2
    d2 = (12.0 / a**2) * (s**4) * (11.0 * tm**2 - 1.0)
    out[mask] = d2 - 0.25 * (s**6)
    return out


def g_from_f(x, a=0.5):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = (x > np.exp(-a)) & (x < np.exp(a))
    out[m] = (x[m] ** (-0.5)) * f_pn6(np.log(x[m]), a)
    return out


def build_chi(alpha_fn, N):
    chi = np.ones(N + 1, dtype=complex)
    is_prime = np.ones(N + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, N + 1):
        if is_prime[p]:
            ap = alpha_fn(p)
            for m in range(p, N + 1, p):
                if m > p:
                    is_prime[m] = False
                k, c = m, 0
                while k % p == 0:
                    k //= p
                    c += 1
                chi[m] *= ap**c
    return chi


def main():
    print("=== 1. Theorem 1: Involution Rigidity of J_M^(alpha) (50 dps) ===")
    r_grid = [mp.mpf(x) for x in ["0", "0.37", "1.23", "4.19"]]

    # 1a. alpha(p) in {+1, -1} => F_M(r) = 1 identically
    for name, alphas in [
        ("untwisted (+1,+1,+1)", {2: mp.mpc(1), 3: mp.mpc(1), 5: mp.mpc(1)}),
        ("sign-flip (-1,+1,-1)", {2: mp.mpc(-1), 3: mp.mpc(1), 5: mp.mpc(-1)}),
        ("Liouville (-1,-1,-1)", {2: mp.mpc(-1), 3: mp.mpc(-1), 5: mp.mpc(-1)}),
    ]:
        err = max(abs(invol_prod(r, alphas) - 1) for r in r_grid)
        print(f"  [PASS] {name:24s}: max |F_M(r) - 1| = {mp.nstr(err, 6)}")
        assert err < mp.mpf("1e-45")

    # 1b. M_tau at tau = pi/log 2: passes M=2 only, FAILS at M=3
    tau2 = mp.pi / mp.log(2)
    a_tau2 = {2: mp.power(2, 1j * tau2), 3: mp.power(3, 1j * tau2)}
    err_m2 = max(abs(invol_prod(r, {2: a_tau2[2]}) - 1) for r in r_grid)
    err_m3 = max(abs(invol_prod(r, a_tau2) - 1) for r in r_grid)
    print(f"  [M_tau tau=pi/log2] M=2 only max |F_2-1| = {mp.nstr(err_m2, 6)}")
    print(f"  [M_tau tau=pi/log2] M=3      max |F_3-1| = {mp.nstr(err_m3, 12)}")
    assert err_m2 < mp.mpf("1e-45")
    assert err_m3 > mp.mpf("1.0")

    # 1c. Odd-prime twist p=3: alpha(2)=1, alpha(3)=exp(0.73i), alpha(5)=1
    a_p3 = {2: mp.mpc(1), 3: mp.exp(1j * mp.mpf("0.73")), 5: mp.mpc(1)}
    err_p3 = max(abs(invol_prod(r, a_p3) - 1) for r in r_grid)
    print(f"  [p=3 twist 0.73]    M=5      max |F_5-1| = {mp.nstr(err_p3, 12)}")
    assert err_p3 > mp.mpf("1.0")

    # 1d. Bohr Fourier coefficient check at omega = log p for multi-prime twist
    a_multi = {
        2: mp.exp(1j * mp.mpf("0.41")),
        3: mp.exp(1j * mp.mpf("0.73")),
        5: mp.exp(1j * mp.mpf("-1.12")),
    }
    # Verify exact logarithmic derivative matches power series expansion
    r0 = mp.mpf("0.85")
    exact_g = log_deriv_F_M(r0, a_multi)
    series_g = mp.mpc(0)
    for p, a in a_multi.items():
        lp = mp.log(p)
        for k in range(1, 200):
            series_g += 1j * lp * mp.power(p, -mp.mpf(k) / 2) * (a**k - mp.conj(a) ** k) * (
                mp.power(p, 1j * k * r0) - mp.power(p, -1j * k * r0)
            )
    g_diff = abs(exact_g - series_g)
    print(f"  [Bohr series check] |g_M(0.85) - series| = {mp.nstr(g_diff, 6)}")
    assert g_diff < mp.mpf("1e-28")

    # Check Bohr mean numerically on [-T, T] for T = 2000 (trapezoidal / Gauss)
    T = 2000.0
    N_pts = 40000
    rs = np.linspace(-T, T, N_pts, endpoint=False)
    dr = (2.0 * T) / N_pts
    a_np = {p: complex(a) for p, a in a_multi.items()}
    g_vals = np.zeros(N_pts, dtype=complex)
    for p, a in a_np.items():
        lp = math.log(p)
        pm = (p ** (-0.5)) * np.exp(-1j * rs * lp)
        pp = (p ** (-0.5)) * np.exp(1j * rs * lp)
        ac = np.conj(a)
        g_vals += (
            (1j * lp * ac * pm) / (1.0 - ac * pm)
            + (-1j * lp * ac * pp) / (1.0 - ac * pp)
            + (1j * lp * a * pp) / (1.0 - a * pp)
            + (-1j * lp * a * pm) / (1.0 - a * pm)
        )
    for p, a in a_np.items():
        bohr_num = np.sum(g_vals * np.exp(-1j * rs * math.log(p))) * dr / (2.0 * T)
        bohr_exact = -2.0 * math.log(p) * (p ** (-0.5)) * a.imag
        b_err = abs(bohr_num - bohr_exact)
        print(
            f"  [Bohr mean p={p}] num = {bohr_num.real:+.6f}{bohr_num.imag:+.6f}i, "
            f"exact = {bohr_exact:+.6f}, |diff| = {b_err:.3e}"
        )
        assert b_err < 2e-3

    print("\n=== 2. Theorem 2: Z-Poisson Intertwining Rigidity ===")
    a_w = 0.5
    x_lo, x_hi = math.exp(-a_w), math.exp(a_w)
    nodes, weights = np.polynomial.legendre.leggauss(600)
    xs = 0.5 * (x_hi - x_lo) * nodes + 0.5 * (x_hi + x_lo)
    ws = 0.5 * (x_hi - x_lo) * weights
    gxs = g_from_f(xs, a_w)

    pn1 = abs(float(np.sum(ws * gxs)))
    pn2 = abs(float(np.sum(ws * gxs / xs)))
    print(f"  [Pole-neutrality] |int g| = {pn1:.3e}, |int g/x| = {pn2:.3e}")
    assert pn1 < 1e-13 and pn2 < 1e-13

    def Fcos_g(y_arr):
        y_arr = np.asarray(y_arr, dtype=float)
        return 2.0 * (np.cos(2.0 * np.pi * np.outer(y_arr, xs)) @ (ws * gxs))

    Nmax = 80
    ns = np.arange(1, Nmax + 1, dtype=float)
    u_test = np.array([-0.2, 0.0, 0.2, 0.35])

    cases = [
        ("untwisted alpha=1", lambda p: 1.0, True),
        ("Liouville alpha=-1", lambda p: -1.0, False),
        ("prime-2 sign flip alpha(2)=-1", lambda p: -1.0 if p == 2 else 1.0, False),
        ("prime-3 sign flip alpha(3)=-1", lambda p: -1.0 if p == 3 else 1.0, False),
        ("M_tau tau=pi/log2", lambda p: p ** (1j * math.pi / math.log(2)), False),
        ("M_tau tau=0.73", lambda p: p ** (1j * 0.73), False),
        ("p=3 phase exp(0.73i)", lambda p: np.exp(1j * 0.73) if p == 3 else 1.0, False),
    ]
    for name, fn, expect_pass in cases:
        chi = build_chi(fn, Nmax)[1:]
        diffs = []
        for u in u_test:
            x = math.exp(u)
            lhs = (x**0.5) * np.sum(chi * Fcos_g(ns * x))
            rhs = (x ** (-0.5)) * np.sum(chi * g_from_f(ns / x, a_w))
            diffs.append(abs(lhs - rhs))
        md = max(diffs)
        tag = "PASS" if expect_pass else "FALSIFIED (O(10) defect)"
        print(f"  [{tag:24s}] {name:30s}: max |defect| = {md:.6e}")
        if expect_pass:
            assert md < 1e-5
        else:
            assert md > 5.0

    print("\n=== 3. Theorem 2(2): M-Rough Algebraic Reduction Check (M = 2, 3, 5) ===")
    # Verify that beta_M^(alpha)(k*n) = conj(chi_alpha(k)) * chi_alpha(n) has |beta_M| = 1
    # and matches (E_M^(alpha))* * J Z_M^(alpha) on modes up to N = 60.
    for M, primes_M in [(2, [2]), (3, [2, 3]), (5, [2, 3, 5])]:
        chi_test = build_chi(lambda p: np.exp(1j * (0.31 * p)), 60)
        beta = np.zeros(61, dtype=complex)
        for m in range(1, 61):
            k, n = 1, m
            for p in primes_M:
                while n % p == 0:
                    n //= p
                    k *= p
            beta[m] = np.conj(chi_test[k]) * chi_test[n]
            assert abs(abs(beta[m]) - 1.0) < 1e-14
        # Check Dirichlet convolution: (P_M-smooth conj chi) * (M-rough chi) == beta
        conv = np.zeros(61, dtype=complex)
        for k in range(1, 61):
            # check if k is P_M-smooth
            rem = k
            for p in primes_M:
                while rem % p == 0:
                    rem //= p
            if rem != 1:
                continue
            for n in range(1, 60 // k + 1):
                if all(n % p != 0 for p in primes_M):
                    conv[k * n] += np.conj(chi_test[k]) * chi_test[n]
        err_conv = np.max(np.abs(conv[1:] - beta[1:]))
        print(f"  [PASS] M={M}: unique smooth*rough factorization err = {err_conv:.3e}, max ||beta|-1| = 0")
        assert err_conv < 1e-14

    print("\n=== 4. Theorem 2 Remark: Non-Uniqueness of (lambda, beta) Without Normalization (Turbo 8505aa5e) ===")
    # Verify that alpha == 1, lambda = q, beta(m) = q * 1_{q|m} satisfies Z^(1) J_inf = T_{q,1/2} J Z^(beta)
    chi_1 = np.ones(Nmax, dtype=complex)
    for q in [2, 3]:
        beta_q = np.array([q if (m % q == 0) else 0.0 for m in ns], dtype=complex)
        diffs_q = []
        for u in u_test:
            x = math.exp(u)
            lhs = (x**0.5) * np.sum(chi_1 * Fcos_g(ns * x))
            # (T_{q,1/2} J Z^(beta) f)(u) = q^{-1/2} (Z^(beta) f)(-u - log q)
            # In x = exp(u): x^{-1/2} * (1/q) * sum_m beta(m) * g(m / (q*x))
            rhs = (x ** (-0.5)) * (1.0 / q) * np.sum(beta_q * g_from_f(ns / (q * x), a_w))
            diffs_q.append(abs(lhs - rhs))
        md_q = max(diffs_q)
        print(f"  [PASS] alpha=1, lambda={q}, beta(m)={q}*1_{{{q}|m}}: max |defect| = {md_q:.6e}")
        assert md_q < 1e-5

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
