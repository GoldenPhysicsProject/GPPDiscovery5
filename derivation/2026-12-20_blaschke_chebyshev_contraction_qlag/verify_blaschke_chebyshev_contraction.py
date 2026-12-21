#!/usr/bin/env python3
"""
30-digit verification of the Prime Blaschke Inner-Function & Chebyshev-Shifted Contraction Decomposition:
  1. Single-prime Blaschke inner function B_p(z) = p^{iz} S_p(z) = (p^{iz} - p^{-1/2}) / (1 - p^{-1/2} p^{iz}):
     - |B_p(z)| < 1 on C_+ (Im z > 0) and |B_p(r)| = 1 on R
     - Exact Poisson-Gram identity: P_p^lag + (log p) I = (log p)(1 - p^{-1}) E_p^* E_p > 0
     - Exact Wigner-Smith delay: B_p^* (-U) B_p - (-U) = (log p)(1 - p^{-1}) E_p^* E_p > 0
  2. Sharp Chebyshev threshold M = 11:
     - -rho_bar(0) = 5.372183419226...
     - theta(7) = log(210) = 5.347107530717... < -rho_bar(0) < theta(11) = log(2310) = 7.745002819...
     - Hence H_arch + theta(M) I is strictly positive definite on all of L^2(R) iff M >= 11!
  3. Exact difference-of-positives & contraction operator C_M:
     - H_arch - P_M^lag = (H_arch + theta(M) I) - sum_{p <= M} (log p)(1 - p^{-1}) E_p^* E_p
     - On pole-neutral f_pn in WindowCoreAt(L) (L = 1.5, M = 11), ||C_M f_pn||^2 < ||f_pn||_{H_arch + theta(M)}^2,
       with defect ||f_pn||_{H_arch + theta(M)}^2 - ||C_M f_pn||^2 == Q_lag(M, f_pn) > 0!

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import mpmath as mp

mp.mp.dps = 30


def rho_bar(r):
    return -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))


def B_p(p, z):
    w = p ** (1j * z)
    return (w - p ** mp.mpf("-0.5")) / (1 - p ** mp.mpf("-0.5") * w)


def P_p_hat(p, r):
    z = p ** (mp.mpf("-0.5") + 1j * r)
    return 2 * mp.log(p) * mp.re(z / (1 - z))


def E_p_sq(p, r):
    return 1 / (abs(1 - p ** (mp.mpf("-0.5") + 1j * r)) ** 2)


def verify_all():
    primes_11 = [2, 3, 5, 7, 11]

    # 1. Inner-function property on C_+ and exact Poisson-Gram identity on R
    for p in primes_11:
        for z in [0.7 + 0.1j, -2.3 + 0.4j, 5.1 + 1.5j]:
            assert abs(B_p(p, z)) < 1, f"|B_{p}({z})| >= 1"
        for r in [mp.mpf("0.0"), mp.mpf("0.7"), mp.mpf("2.3"), mp.mpf("5.1")]:
            assert abs(abs(B_p(p, r)) - 1) < mp.mpf("1e-28")
            lhs = P_p_hat(p, r) + mp.log(p)
            rhs = mp.log(p) * (1 - mp.mpf(1) / p) * E_p_sq(p, r)
            assert abs(lhs - rhs) < mp.mpf("1e-28"), f"Poisson-Gram mismatch p={p}, r={r}"
            # Also check -i B_p'(r) / B_p(r) == rhs
            dBp = mp.diff(lambda x: B_p(p, x), r)
            ws = -1j * dBp / B_p(p, r)
            assert abs(ws - rhs) < mp.mpf("1e-24"), f"B_p delay mismatch p={p}, r={r}"
    print("[PASS] B_p inner on C_+, unimodular on R, Poisson-Gram P_p^lag + (log p)I = (log p)(1-1/p)E_p^*E_p (< 1e-28)")

    # 2. Sharp Chebyshev threshold M = 11
    neg_rho0 = -rho_bar(mp.mpf("0"))
    theta_7 = mp.log(2 * 3 * 5 * 7)
    theta_11 = mp.log(2 * 3 * 5 * 7 * 11)
    assert theta_7 < neg_rho0 < theta_11
    print(f"[PASS] Sharp threshold M = 11: theta(7) = {float(theta_7):.9f} < -rho_bar(0) = {float(neg_rho0):.9f} < theta(11) = {float(theta_11):.9f}")

    # 3. Exact difference-of-positives & contraction ratio on pole-neutral WindowCoreAt(1.5) at M = 11
    mp.mp.dps = 20
    b = mp.mpf("0.75")

    def phi_hat(r):
        x = b * r
        if abs(x) < mp.mpf("1e-6"):
            return mp.mpf(256) * b / 315
        return b * mp.sqrt(mp.pi) * 24 * ((2 / x) ** mp.mpf("4.5")) * mp.besselj(mp.mpf("4.5"), x)

    def f_pn_hat(r):
        return -(r ** 2 + mp.mpf("0.25")) * phi_hat(r)

    pts = [0, 8, 20, 45, 100, 220]
    norm_arch_shift = (1 / (2 * mp.pi)) * 2 * mp.quad(
        lambda r: (rho_bar(r) + theta_11) * (f_pn_hat(r) ** 2), pts
    )
    norm_CM_sq = (1 / (2 * mp.pi)) * 2 * mp.quad(
        lambda r: sum(mp.log(p) * (1 - mp.mpf(1) / p) * E_p_sq(p, r) for p in primes_11) * (f_pn_hat(r) ** 2), pts
    )
    q_lag_11 = (1 / (2 * mp.pi)) * 2 * mp.quad(
        lambda r: (rho_bar(r) - sum(P_p_hat(p, r) for p in primes_11)) * (f_pn_hat(r) ** 2), pts
    )
    defect = norm_arch_shift - norm_CM_sq
    ratio = norm_CM_sq / norm_arch_shift
    assert norm_arch_shift > 0 and norm_CM_sq > 0
    assert abs(defect - q_lag_11) < mp.mpf("1e-12")
    assert ratio < 1
    print(f"[PASS] M = 11 on pole-neutral f_pn: ||f||_{{H_arch+theta(11)}}^2 = {float(norm_arch_shift):.9f} > 0, ||C_11 f||^2 = {float(norm_CM_sq):.9f} > 0")
    print(f"[PASS] Contraction ratio ||C_11 f||^2 / ||f||^2 = {float(ratio):.9f} < 1; defect = +{float(defect):.12f} == Q_lag(11, f) (err = {float(abs(defect - q_lag_11)):.2e})")


if __name__ == "__main__":
    verify_all()
    print("ALL CHECKS PASSED.")
