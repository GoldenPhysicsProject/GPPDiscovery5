#!/usr/bin/env python3
"""
Verification of:
  1. Explicit Beurling-Prime Obstruction to Pure Operator-Theoretic Proofs of ||C_M||_op <= 1:
     - For B = {3 x 6} (6 copies of q = 3, theta_B = 6 log 3 = 6.591674 > -rho_bar(0) = 5.372183),
       H_B = H_arch + theta_B I > 0 holds, yet ||C_B f||^2 > ||f||_{H_B}^2 (Q_lag^B(f) < 0) on:
         (a) the genuine C^3 witness f_{pn,6} in V_0(1.5): ratio 1.018539 > 1,
         (b) the C^1 computational witness f_pn (not C^2 / IsTestFunction): ratio 1.188821342 > 1.
     - Non-obstructing control B' = {2 x 8} (theta_{B'} = 8 log 2 = 5.545177 > -rho_bar(0)):
       ratio 0.550280 < 1 (no obstruction).
  2. Exact Z-Poisson-Summation Schwartz Invariant Psi_M = (E_M^*)^{-1} E_M^{-1} psi:
     - Exact evenness Psi_M(-u) = Psi_M(u) verified to the dps=30 arithmetic floor for M = 2, 3, 5,
       super-exponential decay O(exp(-(pi/P_M^2) exp(2|u|))), and single-prime q=2 Beurling contrast.

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import mpmath as mp

mp.mp.dps = 30


def rho_bar(r):
    return -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))


def E_p_sq(p, r):
    return 1 / (abs(1 - p ** (mp.mpf("-0.5") + 1j * r)) ** 2)


def make_f_hat(b, k):
    """Fourier transform of f_k(u) = (d^2/du^2 - 1/4)(1 - (u/b)^2)^k on [-b, b] (C^{k-3} globally)."""
    gk = mp.gamma(k + 1)
    nu = mp.mpf(k) + mp.mpf("0.5")
    c0 = b * mp.sqrt(mp.pi) * gk / mp.gamma(k + mp.mpf("1.5"))

    def f_hat(r):
        x = b * r
        if abs(x) < mp.mpf("1e-6"):
            phi = c0
        else:
            phi = b * mp.sqrt(mp.pi) * gk * ((2 / x) ** nu) * mp.besselj(nu, x)
        return -(r ** 2 + mp.mpf("0.25")) * phi

    return f_hat


def verify_beurling_obstruction():
    mp.mp.dps = 20
    neg_rho0 = -rho_bar(mp.mpf("0"))
    b = mp.mpf("0.75")
    pts = [0, 8, 20, 45, 100, 220]

    # (a) Genuine C^3 member f_{pn,6} in V_0(1.5) on B = {3 x 6}
    k_mult, q_fake = 6, mp.mpf(3)
    theta_B = k_mult * mp.log(q_fake)
    assert theta_B > neg_rho0

    for label, k_exp, expect_obstruct in [
        ("C^3 witness f_{pn,6} in V_0(1.5)", 6, True),
        ("C^1 computational witness f_pn", 4, True),
    ]:
        fhat = make_f_hat(b, k_exp)
        norm_H_B = (1 / (2 * mp.pi)) * 2 * mp.quad(lambda r: (rho_bar(r) + theta_B) * (fhat(r) ** 2), pts)
        norm_C_B = (1 / (2 * mp.pi)) * 2 * mp.quad(
            lambda r: k_mult * mp.log(q_fake) * (1 - 1 / q_fake) * E_p_sq(q_fake, r) * (fhat(r) ** 2), pts
        )
        q_lag_B = norm_H_B - norm_C_B
        ratio_B = norm_C_B / norm_H_B
        assert norm_H_B > 0 and (ratio_B > 1) == expect_obstruct and (q_lag_B < 0) == expect_obstruct
        print(f"[PASS] B={{3x6}} ({label}): ratio = {float(ratio_B):.9f}, Q_lag^B = {float(q_lag_B):.6f}")

    # (b) Non-obstructing control B' = {2 x 8} on f_pn
    k2, q2 = 8, mp.mpf(2)
    theta_2 = k2 * mp.log(q2)
    assert theta_2 > neg_rho0
    fhat4 = make_f_hat(b, 4)
    norm_H_2 = (1 / (2 * mp.pi)) * 2 * mp.quad(lambda r: (rho_bar(r) + theta_2) * (fhat4(r) ** 2), pts)
    norm_C_2 = (1 / (2 * mp.pi)) * 2 * mp.quad(
        lambda r: k2 * mp.log(q2) * (1 - 1 / q2) * E_p_sq(q2, r) * (fhat4(r) ** 2), pts
    )
    ratio_2 = norm_C_2 / norm_H_2
    assert ratio_2 < 1
    print(f"[PASS] Non-obstructing control B'={{2x8}} (f_pn): ratio = {float(ratio_2):.6f} < 1 (no obstruction)")


def psi_Z(u):
    """Exact theta sum psi(u) = sum_{n>=1} e^{u/2} exp(-pi n^2 e^{2u}), using Poisson summation for u < 0."""
    if u >= 0:
        t = mp.exp(2 * u)
        s = mp.mpf("0")
        n = 1
        while True:
            term = mp.exp(-mp.pi * (n ** 2) * t)
            s += term
            if term < mp.mpf("1e-35"):
                break
            n += 1
        return mp.exp(u / 2) * s
    return psi_Z(-u) + mp.mpf("0.5") * (mp.exp(-u / 2) - mp.exp(u / 2))


def divisors_with_mu(primes):
    res = [(1, 1)]
    for p in primes:
        res = res + [(d * p, -mu) for d, mu in res]
    return res


def Psi_M(primes, u):
    divs = divisors_with_mu(primes)
    total = mp.mpf("0")
    for d1, mu1 in divs:
        for d2, mu2 in divs:
            total += mu1 * mu2 * ((mp.mpf(d1) * d2) ** mp.mpf("-0.5")) * psi_Z(u + mp.log(d1) - mp.log(d2))
    return total


def psi_beurling_q2(u):
    s = mp.mpf("0")
    k = 0
    while True:
        n = 2 ** k
        term = mp.exp(-mp.pi * (n ** 2) * mp.exp(2 * u))
        s += term
        if term < mp.mpf("1e-30") and k > 5:
            break
        k += 1
        if k > 200:
            break
    return mp.exp(u / 2) * s


def verify_psi_M():
    mp.mp.dps = 30
    for name, primes in [("M=2", [2]), ("M=3", [2, 3]), ("M=5", [2, 3, 5])]:
        max_asym = mp.mpf("0")
        for u_val in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("1.3"), mp.mpf("2.5")]:
            diff = abs(Psi_M(primes, u_val) - Psi_M(primes, -u_val))
            if diff > max_asym:
                max_asym = diff
        assert max_asym < mp.mpf("1e-26"), f"Asymmetry failed for {name}: {max_asym}"
        P_M = 1
        for p in primes:
            P_M *= p
        u_tail = mp.log(P_M) + mp.mpf("2.0")
        tail_val = abs(Psi_M(primes, -u_tail))
        assert tail_val < mp.mpf("1e-28"), f"Schwartz tail failed for {name}: {tail_val}"
        print(f"[PASS] {name}: evenness residual = {float(max_asym):.2e} (dps=30 floor), |Psi_M(-log P_M - 2)| = {float(tail_val):.2e}")

    # Single-prime q=2 Beurling contrast
    p = 2
    def Psi_beur_2(u):
        return (
            psi_beurling_q2(u)
            - (p ** mp.mpf("-0.5")) * psi_beurling_q2(u + mp.log(p))
            - (p ** mp.mpf("-0.5")) * psi_beurling_q2(u - mp.log(p))
            + (1 / mp.mpf(p)) * psi_beurling_q2(u)
        )
    v_pos = Psi_beur_2(mp.mpf("1.0"))
    v_neg = Psi_beur_2(mp.mpf("-1.0"))
    assert abs(v_pos - v_neg) > mp.mpf("0.1")
    print(f"[PASS] Single-prime q=2 Beurling contrast: Psi(+1) = {float(v_pos):.6f} != Psi(-1) = {float(v_neg):.6f}")


if __name__ == "__main__":
    verify_beurling_obstruction()
    verify_psi_M()
    print("ALL CHECKS PASSED.")
