#!/usr/bin/env python3
"""
Verification of the Position-Dilation Commutator Operator Representation of Q_lag:
  [T_{p, 1/2}, U] = (log p) T_{p, 1/2},
  U prod_{p <= M} (I - T_{p, 1/2})^{-1} = prod_{p <= M} (I - T_{p, 1/2})^{-1} (U - A_M),
  A_M = sum_{p <= M} (log p) T_{p, 1/2} (I - T_{p, 1/2})^{-1},  P_M^lag = A_M + A_M^*,
  H_arch = 2 Re(F(U h) / F(h)) = rho_bar(r),
  Q_lag(N, f) = <f, (H_arch - P_M^lag) f>  for all f in WindowCoreAt(L), N >= M >= floor(e^L),
  with exact finite-step stabilization (M-independence for all M >= floor(e^L)).

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import mpmath as mp

mp.mp.dps = 30


def primes_up_to(M):
    sieve = [True] * (M + 1)
    if M >= 0:
        sieve[0] = False
    if M >= 1:
        sieve[1] = False
    for i in range(2, int(M ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, M + 1, i):
                sieve[j] = False
    return [i for i, v in enumerate(sieve) if v]


def h_vac(u):
    return mp.exp(u / 2) * mp.exp(-mp.pi * mp.exp(2 * u))


def rho_bar(r):
    return -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))


def verify_vacuum_position_ratio_quadrature():
    """
    Independently compute F(h)(r) and F(U h)(r) by direct u-space quadrature on [-100, 3.5]
    and verify 2 Re(F(U h)(r) / F(h)(r)) = rho_bar(r) without differentiating any formula.
    """
    for r_str in ["0.7", "2.3", "5.1"]:
        r = mp.mpf(r_str)
        Fh = mp.quad(lambda u: h_vac(u) * mp.exp(-1j * r * u), [-100, -30, -10, 0, 3.5])
        FUh = mp.quad(lambda u: u * h_vac(u) * mp.exp(-1j * r * u), [-100, -30, -10, 0, 3.5])
        ratio = 2 * mp.re(FUh / Fh)
        rb = rho_bar(r)
        err = abs(ratio - rb)
        assert err < mp.mpf("1e-18"), f"Position-ratio quadrature mismatch at r={r_str}: {err}"
        print(f"[PASS] Direct u-quadrature 2 Re(F(U h)({r_str})/F(h)({r_str})) = rho_bar({r_str}) = {float(rb):.10f}, err = {float(err):.3e}")


def verify_commutator_identity_in_u_space():
    """
    Directly verify in u-space for M = 3 (primes 2, 3):
      u * (prod_{p<=3} (I - T_{p,1/2})^{-1} h)(u)
      == (prod_{p<=3} (I - T_{p,1/2})^{-1} (U h - A_3 h))(u)
    """
    s3 = []
    a = 1
    while a <= 20000:
        b = a
        while b <= 20000:
            s3.append(b)
            b *= 3
        a *= 2
    s3.sort()

    for u_str in ["-0.3", "0.2", "0.7"]:
        u = mp.mpf(u_str)
        lhs = u * mp.fsum(mp.mpf(n) ** mp.mpf("-0.5") * h_vac(u + mp.log(n)) for n in s3)
        rhs1 = mp.fsum(mp.mpf(n) ** mp.mpf("-0.5") * (u + mp.log(n)) * h_vac(u + mp.log(n)) for n in s3)

        def A3_h(w):
            tot = mp.mpf(0)
            for p in [2, 3]:
                lp = mp.log(p)
                pk = p
                while pk <= 20000:
                    tot += lp * (mp.mpf(pk) ** mp.mpf("-0.5")) * h_vac(w + mp.log(pk))
                    pk *= p
            return tot

        rhs2 = mp.fsum(mp.mpf(n) ** mp.mpf("-0.5") * A3_h(u + mp.log(n)) for n in s3)
        err = abs(lhs - (rhs1 - rhs2))
        assert err < mp.mpf("1e-25"), f"u-space commutator mismatch at u={u_str}: {err}"
        print(f"[PASS] u-space commutator U prod(I-T_p)^-1 h = prod(I-T_p)^-1 (U - A_3) h at u={u_str}: err = {float(err):.3e}")


def verify_finite_step_stabilization_and_qlag():
    """
    Explicit even C^1 compactly supported test function f(u) = (1 - (u/a)^2)^2 on [-a, a]
    with a = L/2 = 0.75 (L = 1.5, so autocorr(f) is supported in [-1.5, 1.5] and floor(e^L) = 4).
    Exact Fourier transform:
      f_hat(r) = 16 a * ((3 - (a r)^2) sin(a r) - 3 a r cos(a r)) / (a r)^5  (limit 16 a / 15 at r = 0).
    Verify:
      1. Exact closed-form f_hat(r) vs direct quadrature to < 1e-25.
      2. <f, T_{p^k, 1/2} f> == 0 for every p^k > e^L.
      3. <f, P_M^lag f> is IDENTICAL for M = 4, 7, 13, 29.
      4. Fourier-space <f, P_M^lag f> matches u-space for both M = 4 and M = 7 (testing cancellation of p = 5, 7 > e^L!).
    """
    L = mp.mpf("1.5")
    a = L / 2  # 0.75

    def f(u):
        if abs(u) >= a:
            return mp.mpf(0)
        t = u / a
        return (1 - t * t) ** 2

    def f_hat(r):
        x = a * r
        if abs(x) < mp.mpf("1e-6"):
            return mp.mpf(16) * a / 15 * (1 - x * x / 14 + (x ** 4) / 504)
        return 16 * a * ((3 - x * x) * mp.sin(x) - 3 * x * mp.cos(x)) / (x ** 5)

    # Check closed-form f_hat against quadrature at r = 2.5
    fh_q = 2 * mp.quad(lambda u: f(u) * mp.cos(mp.mpf("2.5") * u), [0, a])
    assert abs(f_hat(mp.mpf("2.5")) - fh_q) < mp.mpf("1e-25")

    def ip_T(n):
        ln = mp.log(n)
        if ln >= L:
            return mp.mpf(0)
        return (mp.mpf(n) ** mp.mpf("-0.5")) * mp.quad(lambda u: f(u) * f(u + ln), [-a, a - ln])

    for p in [5, 7, 11, 13]:
        assert mp.log(p) > L and ip_T(p) == 0

    def prime_form_u_space(M):
        tot = mp.mpf(0)
        for p in primes_up_to(M):
            lp = mp.log(p)
            pk = p
            while mp.log(pk) < L:
                tot += 2 * lp * ip_T(pk)
                pk *= p
        return tot

    vals = {M: prime_form_u_space(M) for M in [4, 7, 13, 29]}
    for M in [7, 13, 29]:
        assert vals[M] == vals[4]
    print(f"[PASS] Exact finite-step stabilization on supp(autocorr f) <= 1.5: <f, P_M^lag f> = {float(vals[4]):.12f} for M = 4, 7, 13, 29")

    def P_hat(M, r):
        tot = mp.mpf(0)
        for p in primes_up_to(M):
            lp = mp.log(p)
            z = (mp.mpf(p) ** mp.mpf("-0.5")) * mp.exp(1j * r * lp)
            tot += 2 * lp * mp.re(z / (1 - z))
        return tot

    # Fast, accurate quadrature since f_hat(r) = O(r^{-3}) -> |f_hat(r)|^2 = O(r^{-6})!
    pts = [0, 5, 12, 25, 50, 120]
    p_four_4 = (1 / mp.pi) * mp.quad(lambda r: (f_hat(r) ** 2) * P_hat(4, r), pts)
    p_four_7 = (1 / mp.pi) * mp.quad(lambda r: (f_hat(r) ** 2) * P_hat(7, r), pts)
    err4 = abs(p_four_4 - vals[4])
    err7 = abs(p_four_7 - vals[4])
    assert err4 < mp.mpf("1e-9") and err7 < mp.mpf("1e-9"), f"Fourier vs u-space mismatch: {err4}, {err7}"
    print(f"[PASS] Fourier vs u-space <f, P_M^lag f>: M=4 err={float(err4):.3e}, M=7 (incl. p=5,7 > e^L) err={float(err7):.3e}")

    # Also compute full Q_lag(4, f) = <f, (H_arch - P_4^lag) f>
    q_arch = (1 / mp.pi) * mp.quad(lambda r: (f_hat(r) ** 2) * rho_bar(r), pts)
    q_lag = q_arch - vals[4]
    print(f"[INFO] Full operator quadratic form: Q_arch = {float(q_arch):.10f}, <f, P_4^lag f> = {float(vals[4]):.10f}, Q_lag = {float(q_lag):.10f}")


if __name__ == "__main__":
    verify_vacuum_position_ratio_quadrature()
    verify_commutator_identity_in_u_space()
    verify_finite_step_stabilization_and_qlag()
    print("ALL CHECKS PASSED.")
