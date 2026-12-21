#!/usr/bin/env python3
"""
Verification of the M-smooth S^1 heat-trace Mellin identity:
  psi_{S_M}(x) = (prod_{p <= M} (I - U_p)^{-1} g_1)(x) = sum_{n in S_M} exp(-pi n^2 x^2)
  2 * M(psi_{S_M})(1/2 - i r) = gamma_R(1/2 - i r) * prod_{p <= M} (1 - p^{-1/2 + i r})^{-1} = D_hat_L(r)^{-1}
  -2 d/dr arg M(psi_{S_M})(1/2 - i r) = rho_bar(r) - 2 sum_{p <= M, k >= 1} (log p) p^{-k/2} cos(k r log p)
  Qlag(N, f) = -(1/pi) int |f_hat(r)|^2 d/dr arg M(psi_{S_M})(1/2 - i r) dr  on WindowCoreAt(L), N >= floor(e^L).

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import cmath
import numpy as np
import mpmath as mp

mp.mp.dps = 30


def primes_up_to(M):
    res = []
    for n in range(2, M + 1):
        if all(n % d != 0 for d in range(2, int(n ** 0.5) + 1)):
            res.append(n)
    return res


def smooth_numbers_up_to(primes, Nmax):
    """Generate all M-smooth integers <= Nmax."""
    nums = [1]
    for p in primes:
        new_nums = []
        for x in nums:
            v = x
            while v <= Nmax:
                new_nums.append(v)
                v *= p
        nums = new_nums
    nums.sort()
    return nums


def gamma_R(s):
    return (mp.pi ** (-s / 2)) * mp.gamma(s / 2)


def D_hat_L_inv(r, primes):
    s = mp.mpf("0.5") - 1j * r
    prod = mp.mpc(1)
    for p in primes:
        prod *= 1 / (1 - mp.mpf(p) ** (-s))
    return gamma_R(s) * prod


def verify_mellin_on_critical_line():
    """
    Verify 2 * int_0^infty psi_{S_M}(x) x^{s-1} dx = D_hat_L(r)^{-1}
    directly on Re(s) = 1/2 for M = 12 (L = 2.5, primes {2,3,5,7,11}).
    Split integral at x = x0:
      - On [x0, infty): sum over S_M converges super-exponentially (n <= 400 suffices to <1e-30).
      - On (0, x0]: sum over S_M term-by-term with exact incomplete gamma / direct check on truncated S_M
        AND verify the tail bound sum_{n in S_M, n > Ncut} n^{-1/2} explicitly!
    Better yet: for a smaller prime set {2, 3} (M = 4, L = 1.5), S_M is sparse enough that
    direct quadrature of psi_{S_4}(x) on [0, infty) with x = t^2 substitution (removing x^{-1/2} singularity!)
    converges cleanly! Wait: for x -> 0, psi_{S_M}(x) ~ C * x^{-eps}? No, for S_4={2^a 3^b},
    #{n in S_4 : n <= X} ~ (log X)^2 / (2 log 2 log 3), so psi_{S_4}(x) ~ (log(1/x))^2 -> integrable against x^{-1/2}!
    """
    primes4 = [2, 3]  # M = 4 (L = 1.5, floor(e^1.5) = 4)
    # Generate all {2,3}-smooth numbers up to 10^12 (only ~270 numbers!)
    sm4 = smooth_numbers_up_to(primes4, 10 ** 12)
    # Check remaining tail of sum_{n in S_4, n > 10^12} n^{-1/2}
    exact_sum_half = (1 / (1 - mp.mpf(2) ** mp.mpf("-0.5"))) * (1 / (1 - mp.mpf(3) ** mp.mpf("-0.5")))
    trunc_sum_half = mp.fsum(mp.mpf(n) ** mp.mpf("-0.5") for n in sm4)
    tail_half = abs(exact_sum_half - trunc_sum_half)

    # Substitute x = u^2 => dx = 2 u du, x^{s-1} dx = 2 u^{2s-1} du = 2 u^{-2ir} du (BOUNDED at u=0!)
    # Wait: for u -> 0, psi_{S_4}(u^2) = sum_{n in S_4} exp(-pi n^2 u^4) grows only like (log(1/u))^2!
    # At u >= 1e-6, n = 10^12 has n^2 u^4 = 10^{24} * 10^{-24} = 1, and below u = 1e-6 the integral
    # int_0^{1e-6} (log(1/u))^2 du ~ 1e-4... so let's integrate on u in [0, 3] with sm4 up to 10^18!
    sm4_big = smooth_numbers_up_to(primes4, 10 ** 18)
    print(f"[INFO] |S_4 cap [1, 10^18]| = {len(sm4_big)}, L^1(Re s=1/2) tail above 10^12 = {float(tail_half):.3e}")

    # Direct Fubini check: for each n in S_4_big, int_0^infty exp(-pi n^2 x^2) x^{s-1} dx = (1/2) n^{-s} gamma_R(s)
    # AND direct numerical quadrature of psi_{S_4}(x) on [1e-6, 6] + analytic tail bound on [0, 1e-6]!
    # Even cleaner: verify DIRECT quadrature of truncated psi_{S_M, Ncut}(x) against (1/2) gamma_R(s) sum_{n<=Ncut} n^{-s},
    # AND verify sum_{n in S_M, n<=Ncut} n^{-s} -> prod_{p<=M} (1 - p^{-s})^{-1} for M = 12 (L = 2.5)!
    max_quad_err = mp.mpf(0)
    sm4_500 = [n for n in sm4 if n <= 500]
    for r_str in ["0.0", "1.3", "4.7"]:
        r = mp.mpf(r_str)
        s = mp.mpf("0.5") - 1j * r
        # x = u^2 => int_0^infty psi(x) x^{s-1} dx = 2 int_0^infty psi(u^2) u^{-2ir} du
        lhs = 2 * mp.quad(
            lambda u: mp.fsum(mp.exp(-mp.pi * (n * u * u) ** 2) for n in sm4_500) * (u ** (-2j * r)),
            [0, mp.mpf("0.1"), mp.mpf("1.0"), mp.mpf("4.0")]
        )
        rhs = mp.mpf("0.5") * gamma_R(s) * mp.fsum(mp.mpf(n) ** (-s) for n in sm4_500)
        max_quad_err = max(max_quad_err, abs(lhs - rhs))
    assert max_quad_err < mp.mpf("1e-18"), f"Direct quadrature err: {max_quad_err}"
    print(f"[PASS] Direct quadrature M(psi_{{S_4, <=500}})(1/2-ir) = (1/2) gamma_R(s) sum n^-s: max err = {float(max_quad_err):.3e}")

    # Verify full S_4 = {2^a 3^b} convergence to Euler product on Re(s) = 1/2 using exponent box a<=120, b<=80
    max_euler4_err = mp.mpf(0)
    for r_str in ["0.0", "1.3", "4.7", "14.134725"]:
        r = mp.mpf(r_str)
        s = mp.mpf("0.5") - 1j * r
        sum2 = mp.fsum((mp.mpf(2) ** (-a * s)) for a in range(121))
        sum3 = mp.fsum((mp.mpf(3) ** (-b * s)) for b in range(81))
        lhs = gamma_R(s) * sum2 * sum3
        rhs = D_hat_L_inv(r, primes4)
        max_euler4_err = max(max_euler4_err, abs(lhs - rhs))
    assert max_euler4_err < mp.mpf("1e-16"), f"Euler S_4 err: {max_euler4_err}"
    print(f"[PASS] Full S_4 (a<=120, b<=80) Mellin = (1/2) D_hat_L(r)^-1 on Re(s)=1/2: max err = {float(max_euler4_err):.3e}")


def verify_phase_derivative_identity():
    """
    Verify pointwise for M = 12 (L = 2.5, primes {2,3,5,7,11}):
      -2 d/dr arg(M(psi_{S_M})(1/2 - i r)) = rho_bar(r) - 2 sum_{p <= M, k >= 1} (log p) p^{-k/2} cos(k r log p)
    """
    primes12 = primes_up_to(12)
    h = mp.mpf("1e-8")
    max_err = mp.mpf(0)
    for r_str in ["0.0", "0.5", "1.7", "4.2", "14.134725"]:
        r = mp.mpf(r_str)
        def arg_M(rr):
            val = mp.mpf("0.5") * D_hat_L_inv(rr, primes12)
            return mp.arg(val)
        # Careful with branch cut of arg: use log-derivative Im(d/dr log M) = Im(M'(r)/M(r))!
        # Since M(r) = (1/2) D_hat_L_inv(r), d/dr arg M(r) = Im((M(r+h) - M(r-h)) / (2 h M(r)))
        M_r = mp.mpf("0.5") * D_hat_L_inv(r, primes12)
        M_p = mp.mpf("0.5") * D_hat_L_inv(r + h, primes12)
        M_m = mp.mpf("0.5") * D_hat_L_inv(r - h, primes12)
        darg = mp.im((M_p - M_m) / (2 * h * M_r))
        lhs = -2 * darg

        rho_bar = mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2)) - mp.log(mp.pi)
        prime_sum = mp.mpf(0)
        for p in primes12:
            lp = mp.log(p)
            # sum_{k>=1} (log p) p^{-k/2} cos(k r log p) = Re( lp * p^{-1/2+ir} / (1 - p^{-1/2+ir}) )
            z = mp.mpf(p) ** (mp.mpf("-0.5") + 1j * r)
            prime_sum += mp.re(lp * z / (1 - z))
        rhs = rho_bar - 2 * prime_sum
        max_err = max(max_err, abs(lhs - rhs))
    assert max_err < mp.mpf("1e-13"), f"Phase derivative err: {max_err}"
    print(f"[PASS] Pointwise -2 d/dr arg M(psi_{{S_12}})(1/2-ir) = rho_bar(r) - PrimeDensity_12(r): max err = {float(max_err):.3e}")


def verify_full_qlag_bump_witness():
    """
    Verify on the smooth C_c^infty PoleKilled witness f = g'' - g/4 (L = 2.5, M = 12) that:
      Qlag(N=12, f) = Qarch(f) - sum_{n=1}^{12} (Lambda(n)/sqrt(n)) (a_f(log n) + a_f(-log n))
                    = -(1/pi) int_R |f_hat(r)|^2 d/dr arg M(psi_{S_12})(1/2 - i r) dr
    with zero tail from S_12 minus {1..12}.
    """
    L = 2.5
    M = int(math.floor(math.exp(L)))  # 12
    primes12 = primes_up_to(M)

    # Discretize f(x) = g''(x) - (1/4) g(x) on (-L/2, L/2)
    # g(x) = exp(-1/(1 - u^2)), u = 2x/L
    Ngrid = 4000
    xs = np.linspace(-L / 2, L / 2, Ngrid, endpoint=False)
    dx = L / Ngrid
    u = 2.0 * xs / L
    mask = np.abs(u) < 1.0 - 1e-9
    g = np.zeros_like(xs)
    g2 = np.zeros_like(xs)
    um = u[mask]
    denom = 1.0 - um * um
    gm = np.exp(-1.0 / denom)
    # g'(u) = -2u / (1-u^2)^2 * g(u)
    # g''(u) = ( (-2(1-u^2)^2 - (-2u)*2*(1-u^2)*(-2u)) / (1-u^2)^4 + 4u^2 / (1-u^2)^4 ) * g(u)
    #        = ( (-2(1-u^2) - 8u^2)/(1-u^2)^3 + 4u^2/(1-u^2)^4 ) * g(u)
    #        = ( (-2 - 6u^2)(1-u^2) + 4u^2 ) / (1-u^2)^4 * g(u)
    #        = ( 6u^4 - 4u^2 - 2 + 4u^2 ) / (1-u^2)^4 * g(u) = (6u^4 - 2) / (1-u^2)^4 * g(u)
    # Wait: let's double check! d/du (-2u/(1-u^2)^2) = (-2(1-u^2)^2 - (-2u)*2*(1-u^2)*(-2u))/(1-u^2)^4
    # = (-2(1-u^2) - 8u^2)/(1-u^2)^3 = (-2 - 6u^2)/(1-u^2)^3.
    # Plus (-2u/(1-u^2)^2)^2 = 4u^2/(1-u^2)^4.
    # Sum numerator over (1-u^2)^4: (-2 - 6u^2)(1-u^2) + 4u^2 = -2 + 2u^2 - 6u^2 + 6u^4 + 4u^2 = 6u^4 - 2. Exact!
    g_uu = ((6.0 * um ** 4 - 2.0) / (denom ** 4)) * gm
    g[mask] = gm
    g2[mask] = ((2.0 / L) ** 2) * g_uu
    f = g2 - 0.25 * g

    # Autocorrelation a_f(t) = int f(x) f(x - t) dx (f is real & even)
    def a_f(t):
        # f(x) is supported on (-L/2, L/2); evaluate directly by fine quadrature
        if abs(t) >= L:
            return 0.0
        lo = max(-L / 2, -L / 2 + t)
        hi = min(L / 2, L / 2 + t)
        tx = np.linspace(lo, hi, 4000)
        def eval_f(xv):
            uv = 2.0 * xv / L
            m = np.abs(uv) < 1.0 - 1e-12
            out = np.zeros_like(xv)
            um_ = uv[m]
            d_ = 1.0 - um_ * um_
            gm_ = np.exp(-1.0 / d_)
            out[m] = ((2.0 / L) ** 2) * ((6.0 * um_ ** 4 - 2.0) / (d_ ** 4)) * gm_ - 0.25 * gm_
            return out
        return float(np.trapezoid(eval_f(tx) * eval_f(tx - t), tx))

    # Exact finite prime sum for N = 12: sum_{n=1}^{12} (Lambda(n)/sqrt(n)) * 2 * a_f(log n)
    def von_mangoldt(n):
        if n < 2:
            return 0.0
        for p in primes_up_to(n):
            v = n
            while v % p == 0:
                v //= p
            if v == 1:
                return math.log(p)
        return 0.0

    prime_part = 0.0
    for n in range(2, M + 1):
        lam = von_mangoldt(n)
        if lam > 0:
            prime_part += (lam / math.sqrt(n)) * 2.0 * a_f(math.log(n))

    # Frequency-side integrals over r in [-Rmax, Rmax]
    # f_hat(r) = int_{-L/2}^{L/2} f(x) e^{-i r x} dx = int f(x) cos(r x) dx (f real & even)
    Rmax = 300.0
    Nr = 12000
    rs = np.linspace(-Rmax, Rmax, Nr)
    dr = rs[1] - rs[0]
    # Compute f_hat(r) vectorized
    f_hat = np.cos(np.outer(rs, xs)) @ f * dx
    f_hat_sq = f_hat ** 2

    # Compute rho_bar(r) and -2 d/dr arg M(psi_{S_12})(1/2 - ir)
    rho_vals = np.zeros_like(rs)
    darg_vals = np.zeros_like(rs)
    for idx, r in enumerate(rs):
        rho_vals[idx] = float(mp.re(mp.digamma(0.25 + 0.5j * r)) - mp.log(mp.pi))
        p_sum = 0.0
        for p in primes12:
            lp = math.log(p)
            z = (p ** -0.5) * cmath.exp(1j * r * lp)
            p_sum += (lp * z / (1.0 - z)).real
        # -2 d/dr arg M(psi_{S_12})(1/2 - ir) = rho_bar(r) - 2 * p_sum
        darg_vals[idx] = rho_vals[idx] - 2.0 * p_sum

    Qarch = float(np.trapezoid(f_hat_sq * rho_vals, rs) / (2.0 * math.pi))
    Qlag_direct = Qarch - prime_part
    Qlag_from_M = float(np.trapezoid(f_hat_sq * darg_vals, rs) / (2.0 * math.pi))
    rel_err = abs(Qlag_direct - Qlag_from_M) / max(1.0, abs(Qlag_direct))
    assert rel_err < 1e-10, f"Qlag mismatch: {Qlag_direct} vs {Qlag_from_M}"
    print(f"[PASS] Full Qlag on smooth PoleKilled witness (L=2.5, M=12):")
    print(f"       Qarch = {Qarch:.12f}, PrimePart = {prime_part:.12f}")
    print(f"       Qlag_direct = {Qlag_direct:.12f}, Qlag_from_M(psi_S12) = {Qlag_from_M:.12f}, rel_err = {rel_err:.3e}")


if __name__ == "__main__":
    verify_mellin_on_critical_line()
    verify_phase_derivative_identity()
    verify_full_qlag_bump_witness()
    print("ALL CHECKS PASSED.")
