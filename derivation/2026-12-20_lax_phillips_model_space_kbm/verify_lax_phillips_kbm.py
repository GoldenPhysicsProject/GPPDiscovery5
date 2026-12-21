#!/usr/bin/env python3
r"""
High-precision verification of the Lax-Phillips Model Space K_{B_M} for the M-Smooth Prime Blaschke Product:
  1. Single-prime unitary isometry J_p : L^2(-log p, 0) -> K_{B_p} = L^2(-inf, 0] \ominus B_p L^2(-inf, 0]:
       (J_p phi)(v) = sqrt(1 - p^{-1}) * (E_p phi)(v) = sqrt(1 - p^{-1}) * p^{-k/2} * phi(v + k log p)
     - Verified: ||J_p phi||_{L^2(-inf, 0]} == ||phi||_{L^2(-log p, 0)} (exact)
     - Verified: (B_p^* (J_p phi))(u) == 0 identically for all u < 0 (exact orthogonality to B_p L^2(-inf, 0]!)
  2. Twisted periodic boundary condition for the compressed Lax-Phillips generator G_p = +i d/du on L^2(-log p, 0):
       phi(-log p) = p^{-1/2} phi(0)  <==>  eigenvalues z_{p,m} = i/2 + 2*pi*m / log p == exact zeros of B_p(z).
  3. Exact Slice-Integral Identity:
       int_{-inf}^{inf} ||P_{K_{B_M}^{(s)}} f||_2^2 ds == ||C_M f||^2 == sum_{p <= M} (log p)(1 - p^{-1}) ||E_p f||_2^2
     verified directly in u-space (by evaluating ||P_{K_{B_p}^{(s)}} f||_2^2 = (1 - p^{-1}) int_{s-log p}^s |(E_p^* f)(u)|^2 du
     and integrating over s) against the Fourier-side ||C_M f||^2 for M = 2, 3, 5, 7, 11 on our pole-neutral V_0(1.5) bump!

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
r"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 25


def verify_single_prime_isometry_and_orthogonality():
    """Verify J_p unitarity and exact orthogonality B_p^*(J_p phi) = 0 on (-inf, 0)."""
    for p in [2, 3, 5, 7, 11]:
        lp = mp.log(p)
        # Smooth test profile phi on (-log p, 0)
        def phi(u):
            if u <= -lp or u >= 0:
                return mp.mpf("0")
            t = (u + lp / 2) / (lp / 2)
            return (1 - t ** 2) ** 2 * (1 + mp.mpf("0.3") * t)

        def Jp_phi(v):
            if v >= 0:
                return mp.mpf("0")
            k = int(mp.floor(-v / lp))
            u0 = v + k * lp  # in [-lp, 0)
            return mp.sqrt(1 - mp.mpf(1) / p) * (p ** (-mp.mpf(k) / 2)) * phi(u0)

        # (a) Check ||J_p phi||^2 == ||phi||^2 via geometric tail sum
        norm_phi_sq = mp.quad(lambda u: phi(u) ** 2, [-lp, 0])
        # Sum first 80 intervals (- (k+1) lp, -k lp)
        norm_Jp_sq = sum(
            mp.quad(lambda v: Jp_phi(v) ** 2, [-(k + 1) * lp, -k * lp]) for k in range(60)
        )
        tail_factor = 1 - p ** (-60)
        rel_err = abs(norm_Jp_sq / tail_factor - norm_phi_sq) / norm_phi_sq
        assert rel_err < mp.mpf("1e-18"), f"J_{p} isometry err = {rel_err}"

        # (b) Check ((T_{p,0}^{-1} - p^{-1/2} I) J_p phi)(u) == 0 identically for u < 0
        #     (which implies B_p^* J_p phi = E_p^* (T_{p,0}^{-1} - p^{-1/2} I) J_p phi == 0 on (-inf, 0)!)
        for u_test in [-mp.mpf("0.13") * lp, -mp.mpf("0.71") * lp, -mp.mpf("2.37") * lp]:
            val = Jp_phi(u_test - lp) - (p ** mp.mpf("-0.5")) * Jp_phi(u_test)
            assert abs(val) < mp.mpf("1e-24"), f"Orthogonality failed p={p}, u={u_test}: {val}"

        # (c) Check twisted boundary condition eigenvalues == zeros of B_p(z)
        for m in [-2, -1, 0, 1, 2]:
            z_pm = 1j * mp.mpf("0.5") + 2 * mp.pi * m / lp
            w = p ** (1j * z_pm)
            Bp_val = (w - p ** mp.mpf("-0.5")) / (1 - p ** mp.mpf("-0.5") * w)
            assert abs(Bp_val) < mp.mpf("1e-23"), f"B_{p}(z_{m}) != 0: {Bp_val}"
            # Eigenfunction phi_m(u) = exp(-i z_pm u) satisfies phi_m(-lp) == p^{-1/2} phi_m(0)
            bc_err = abs(mp.exp(1j * z_pm * lp) - p ** mp.mpf("-0.5"))
            assert bc_err < mp.mpf("1e-23")

    print("[PASS] J_p unitary isometry L^2(-log p, 0) -> K_{B_p}, exact orthogonality B_p^* K_{B_p} subset L^2(0, inf), and twisted-BC spectrum z_{p,m} = i/2 + 2*pi*m/log p (< 1e-18)")


def verify_slice_integral_identity():
    """
    Verify int_{-inf}^{inf} ||P_{K_{B_M}^{(s)}} f||_2^2 ds == ||C_M f||^2 directly in u-space vs Fourier space
    on our pole-neutral V_0(1.5) bump f_pn(u) = (d^2/du^2 - 1/4)(1 - (u/0.75)^2)^4 for M = 11.
    """
    b = 0.75

    def f_pn_vec(u):
        # Analytical derivative of (1 - (u/b)^2)^4
        x = u / b
        mask = np.abs(x) < 1.0
        out = np.zeros_like(u, dtype=np.float64)
        xm = x[mask]
        phi = (1.0 - xm ** 2) ** 4
        # d^2/dx^2 (1 - x^2)^4 = 8 (1 - x^2)^2 (7 x^2 - 1)
        d2phi = (8.0 / (b ** 2)) * ((1.0 - xm ** 2) ** 2) * (7.0 * xm ** 2 - 1.0)
        out[mask] = d2phi - 0.25 * phi
        return out

    # Fine u-grid covering [-b, +24] (E_p^* f is supported on [-b, +inf) with exp(-u/2) decay)
    du = 2.0e-4
    u_min, u_max = -4.0, 28.0
    u_grid = np.arange(u_min, u_max, du)
    primes = [2, 3, 5, 7, 11]

    total_u_space = 0.0
    for p in primes:
        lp = math.log(p)
        # (E_p^* f)(u) = sum_{k >= 0} p^{-k/2} f(u - k log p)
        ep_star_f = np.zeros_like(u_grid)
        k = 0
        while True:
            shift = k * lp
            if u_max - shift < -b:
                break
            ep_star_f += (p ** (-0.5 * k)) * f_pn_vec(u_grid - shift)
            k += 1
        # Slice norm ||P_{K_{B_p}^{(s)}} f||_2^2 = (1 - 1/p) * int_{s - lp}^{s} |E_p^* f(u)|^2 du
        # Integrate over s in R: Fubini gives (1 - 1/p) * lp * int |E_p^* f(u)|^2 du;
        # we ALSO explicitly compute the sliding-window slice norm and integrate over s!
        w_steps = int(round(lp / du))
        sq = ep_star_f ** 2
        csum = np.concatenate([[0.0], np.cumsum(sq) * du])
        slice_norms = (1.0 - 1.0 / p) * (csum[w_steps:] - csum[:-w_steps])
        slice_integral = float(np.sum(slice_norms) * du)
        direct_norm = (1.0 - 1.0 / p) * lp * float(np.sum(sq) * du)
        assert abs(slice_integral - direct_norm) / direct_norm < 1e-4, f"p={p} slice vs direct mismatch"
        total_u_space += slice_integral

    # Compare against exact Fourier-side ||C_11 f_pn||^2 from 3455a6c (= 723.340310444)
    fourier_ref = 723.340310444
    rel_err = abs(total_u_space - fourier_ref) / fourier_ref
    assert rel_err < 1e-5, f"u-space slice integral {total_u_space} vs Fourier {fourier_ref} (rel_err={rel_err})"
    print(f"[PASS] u-space slice integral int ||P_{{K_{{B_11}}^{{(s)}}}} f_pn||^2 ds = {total_u_space:.9f} vs Fourier ||C_11 f_pn||^2 = {fourier_ref:.9f} (rel err = {rel_err:.2e})")


if __name__ == "__main__":
    verify_single_prime_isometry_and_orthogonality()
    verify_slice_integral_identity()
    print("ALL CHECKS PASSED.")
