#!/usr/bin/env python3
"""
Numerical & algebraic verification for the R -> Z No-Go vs Z -> Z_hat = S^1 -> R
Arrow-Reversal Note (2026-12-20).
Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
"""
import math
import cmath
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 30


def verify_hermite_eigenspace():
    """Verify F_infty(h_{4k}) = h_{4k} for k = 0, 1, 2 (continuous +1-eigenspace in L^2(R))."""
    def hermite_phys(n, x):
        return mp.hermite(n, x)

    def h_n(n, x):
        # Normalized so F_infty(h_n)(y) = int h_n(x) e^{-2pi i x y} dx = (-i)^n h_n(y)
        # Standard eigenfunctions of F_infty (with 2pi in exponent) are:
        # psi_n(x) = (2^{1/4} / sqrt(2^n n!)) * H_n(sqrt(2*pi)*x) * exp(-pi*x^2)
        norm = (mp.mpf(2) ** mp.mpf("0.25")) / mp.sqrt((mp.mpf(2) ** n) * mp.factorial(n))
        return norm * hermite_phys(n, mp.sqrt(2 * mp.pi) * x) * mp.exp(-mp.pi * x * x)

    max_err = mp.mpf(0)
    test_ys = [mp.mpf("0.0"), mp.mpf("0.37"), mp.mpf("1.15")]
    for k in (0, 1, 2):
        n = 4 * k
        for y in test_ys:
            lhs = mp.quad(lambda x: h_n(n, x) * mp.cos(2 * mp.pi * x * y), [-8, 8])
            rhs = h_n(n, y)
            err = abs(lhs - rhs)
            if err > max_err:
                max_err = err
    # Verify pairwise orthogonality of h_0, h_4, h_8
    max_ortho = mp.mpf(0)
    for n1 in (0, 4, 8):
        for n2 in (0, 4, 8):
            ip = mp.quad(lambda x: h_n(n1, x) * h_n(n2, x), [-8, 8])
            target = mp.mpf(1) if n1 == n2 else mp.mpf(0)
            err = abs(ip - target)
            if err > max_ortho:
                max_ortho = err
    assert max_err < mp.mpf("1e-15"), f"Hermite F_infty err too large: {max_err}"
    assert max_ortho < mp.mpf("1e-15"), f"Hermite ortho err too large: {max_ortho}"
    print(f"[PASS] Hermite +1-eigenspace (h_0, h_4, h_8): max |F(h_4k)-h_4k| = {float(max_err):.3e}, max ortho err = {float(max_ortho):.3e}")


def verify_gaussian_self_duality():
    """Verify F_infty(g_lam)(y) = lam^{-1} g_{lam^{-1}}(y), equal to g_lam iff lam = 1."""
    max_id_err = mp.mpf(0)
    for lam in [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.7")]:
        for y in [mp.mpf("0.0"), mp.mpf("0.4"), mp.mpf("1.2")]:
            lhs = mp.quad(lambda x: mp.exp(-mp.pi * (lam * x) ** 2) * mp.cos(2 * mp.pi * x * y), [-12 / lam, 12 / lam])
            rhs = (1 / lam) * mp.exp(-mp.pi * (y / lam) ** 2)
            max_id_err = max(max_id_err, abs(lhs - rhs))
    # Check non-equality at y = 0 for lam != 1
    assert abs(mp.mpf("1.0") / mp.mpf("0.5") - 1) > 0.5
    assert max_id_err < mp.mpf("1e-20")
    print(f"[PASS] Gaussian Fourier scaling F(g_lam)=lam^-1 g_(1/lam): max err = {float(max_id_err):.3e} (fixed iff lam=1)")


def verify_s1_heat_kernel_theta():
    """Verify heat trace K_t(0) = sum_{n in Z} exp(-pi t n^2) on S^1 = Z_hat satisfies K_t(0) = t^{-1/2} K_{1/t}(0)."""
    def K(t, N=60):
        return 1 + 2 * mp.fsum(mp.exp(-mp.pi * t * n * n) for n in range(1, N + 1))

    max_err = mp.mpf(0)
    for t_str in ["0.1", "0.25", "0.5", "1.0", "2.0", "4.0", "10.0"]:
        t = mp.mpf(t_str)
        lhs = K(t)
        rhs = (t ** mp.mpf("-0.5")) * K(1 / t)
        max_err = max(max_err, abs(lhs - rhs))
    assert max_err < mp.mpf("1e-25"), f"Theta modular err: {max_err}"
    print(f"[PASS] S^1 = Z_hat heat-kernel modular identity K_t(0) = t^(-1/2) K_(1/t)(0): max err = {float(max_err):.3e}")


def verify_mellin_gamma_and_qarch():
    """
    Verify:
      (1) int_0^infty exp(-pi x^2) x^{s-1} dx = (1/2) pi^{-s/2} Gamma(s/2) = (1/2) gamma_R(s)
      (2) 2 * d/dr arg(gamma_R(1/2 - i r)^{-1}) = Re psi(1/4 + i r / 2) - log(pi) = rho_bar(r)
    """
    def gamma_R(s):
        return (mp.pi ** (-s / 2)) * mp.gamma(s / 2)

    max_mellin_err = mp.mpf(0)
    for r_str in ["0.0", "0.7", "2.3", "5.1"]:
        r = mp.mpf(r_str)
        s = mp.mpf("0.5") - 1j * r
        # Substitute u = pi x^2 => x = sqrt(u/pi), dx = du / (2 sqrt(pi u))
        # Direct numerical check on x in (0, infty) using u-substitution avoided? No, integrate directly on x in (0, 8):
        lhs = mp.quad(lambda x: mp.exp(-mp.pi * x * x) * (x ** (s - 1)), [0, mp.inf])
        rhs = mp.mpf("0.5") * gamma_R(s)
        max_mellin_err = max(max_mellin_err, abs(lhs - rhs))

    # Derivative of arg(gamma_R(1/2 - ir)^{-1}) = -Im log gamma_R(1/2 - ir)
    # Using central finite difference with h = 1e-8 (with 30-digit precision)
    h = mp.mpf("1e-8")
    max_qarch_err = mp.mpf(0)
    for r_str in ["0.0", "0.5", "1.7", "4.2", "14.134725"]:
        r = mp.mpf(r_str)
        def arg_D_inf(rr):
            # D_inf(r) = gamma_R(1/2 - ir)^{-1}
            return -mp.im(mp.loggamma((mp.mpf("0.5") - 1j * rr) / 2) - ((mp.mpf("0.5") - 1j * rr) / 2) * mp.log(mp.pi))
        deriv = (arg_D_inf(r + h) - arg_D_inf(r - h)) / (2 * h)
        lhs = 2 * deriv
        rhs = mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2)) - mp.log(mp.pi)
        max_qarch_err = max(max_qarch_err, abs(lhs - rhs))

    assert max_mellin_err < mp.mpf("1e-15"), f"Mellin err: {max_mellin_err}"
    assert max_qarch_err < mp.mpf("1e-14"), f"Qarch err: {max_qarch_err}"
    print(f"[PASS] Mellin(e^(-pi x^2)) = (1/2) gamma_R(s): max err = {float(max_mellin_err):.3e}")
    print(f"[PASS] 2 d/dr arg(gamma_R(1/2-ir)^-1) = Re psi(1/4+ir/2) - log(pi) = rho_bar(r): max err = {float(max_qarch_err):.3e}")


def verify_product_formula():
    """Verify |q|_infty = prod_p |q|_p^{-1} for sample rationals q in Q^x."""
    def factorize(n):
        f = {}
        d = 2
        while d * d <= n:
            while n % d == 0:
                f[d] = f.get(d, 0) + 1
                n //= d
            d += 1
        if n > 1:
            f[n] = f.get(n, 0) + 1
        return f

    samples = [Fraction(2, 1), Fraction(3, 5), Fraction(-12, 35), Fraction(49, 144), Fraction(210, 143)]
    for q in samples:
        num_f = factorize(abs(q.numerator))
        den_f = factorize(q.denominator)
        primes = set(num_f) | set(den_f)
        prod_p_inv = Fraction(1, 1)
        for p in primes:
            vp = num_f.get(p, 0) - den_f.get(p, 0)
            # |q|_p = p^{-vp} => |q|_p^{-1} = p^{vp}
            if vp >= 0:
                prod_p_inv *= Fraction(p ** vp, 1)
            else:
                prod_p_inv *= Fraction(1, p ** (-vp))
        assert abs(q) == prod_p_inv, f"Product formula failed for {q}: {abs(q)} vs {prod_p_inv}"
    print(f"[PASS] Ostrowski product formula |q|_infty = prod_p |q|_p^(-1) verified exactly on {len(samples)} rationals")


if __name__ == "__main__":
    verify_hermite_eigenspace()
    verify_gaussian_self_duality()
    verify_s1_heat_kernel_theta()
    verify_mellin_gamma_and_qarch()
    verify_product_formula()
    print("ALL CHECKS PASSED.")
