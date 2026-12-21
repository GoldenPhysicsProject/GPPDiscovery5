#!/usr/bin/env python3
"""
Numerical verification of the sharp alpha = 1/2 boundedness threshold for spread-to-flow
intertwiners W : ell^2(N_+) -> L^2(R) satisfying W o C_p = T_{p, alpha} o W for all primes p,
where (T_{p, alpha} f)(u) = p^{-alpha} f(u + log p).

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 25


def gamma_R(s):
    return (mp.pi ** (-s / 2)) * mp.gamma(s / 2)


def verify_rayleigh_quotients_and_lower_bound():
    """
    Use h(u) = e^{u/2} exp(-pi e^{2u}) = (V g_1)(u), so h_hat(r) = (1/2) gamma_R(1/2 - i r).
    Then for a^(N) = sum_{n=1}^N n^{-alpha} e_n (r_0 = 0, where |h_hat(0)|^2 > 0 is continuous):
      ||W a^(N)||_{L^2(R)}^2 = (1 / 2pi) int_R |h_hat(r)|^2 |sum_{n=1}^N n^{-2 alpha + i r}|^2 dr
                             = sum_{m,n=1}^N m^{-2 alpha} n^{-2 alpha} * (m n)^{1/2} / (2 sqrt(m^2 + n^2))
    Wait: check the exact Gram matrix of W_alpha e_n = n^{-alpha} h(u + log n)!
      <W_alpha e_m, W_alpha e_n> = (m n)^{-alpha} int_R e^{(u+log m)/2} e^{(u+log n)/2} exp(-pi (m^2+n^2) e^{2u}) du
                                 = (m n)^{1/2 - alpha} int_0^inf exp(-pi (m^2+n^2) x^2) dx
                                 = (m n)^{1/2 - alpha} / (2 sqrt(m^2 + n^2))!
    EXACT CLOSED FORM! So we can compute ||W_alpha a^(N)||^2 EXACTLY without quadrature error,
    AND compare directly against the Fourier lower bound!
    """
    # First verify the closed-form Gram matrix against direct Plancherel integral for m=2, n=3, alpha=0.25
    alpha_test = mp.mpf("0.25")
    m_t, n_t = 2, 3
    gram_closed = ((mp.mpf(m_t * n_t)) ** (mp.mpf("0.5") - alpha_test)) / (2 * mp.sqrt(m_t * m_t + n_t * n_t))
    # Plancherel: (1 / 2pi) int_R |(1/2) gamma_R(1/2 - ir)|^2 (m n)^{-alpha} (m/n)^{ir} dr
    gram_planch = mp.quad(
        lambda r: (abs(mp.mpf("0.5") * gamma_R(mp.mpf("0.5") - 1j * r)) ** 2)
        * (mp.mpf(m_t * n_t) ** (-alpha_test))
        * mp.cos(r * mp.log(mp.mpf(m_t) / mp.mpf(n_t))),
        [-40, 0, 40],
    ) / (2 * mp.pi)
    assert abs(gram_closed - gram_planch) < mp.mpf("1e-14"), f"Gram/Plancherel mismatch: {gram_closed} vs {gram_planch}"
    print(f"[PASS] Exact Gram vs Plancherel for W_alpha (m=2, n=3, alpha=0.25): err = {float(abs(gram_closed - gram_planch)):.3e}")

    # Precompute |h_hat(0)|^2 = |(1/2) gamma_R(1/2)|^2 = (1/4) pi^{-1/2} Gamma(1/4)^2
    h_hat_0_sq = float(abs(mp.mpf("0.5") * gamma_R(mp.mpf("0.5"))) ** 2)
    schur_bound = float((mp.gamma(mp.mpf("0.25")) ** 2) / (4 * mp.sqrt(mp.pi)))
    cos_half_sq = math.cos(0.5) ** 2

    print(f"[INFO] |h_hat(0)|^2 = {h_hat_0_sq:.6f}, Schur bound at alpha=0.5: {schur_bound:.6f}")

    for alpha in [0.0, 0.25, 0.4, 0.5, 0.75]:
        ratios = []
        lbs = []
        for N in [10, 50, 200, 800]:
            idx = np.arange(1, N + 1, dtype=np.float64)
            # a_n = n^{-alpha}, so ||a||^2 = sum n^{-2 alpha}
            a = idx ** (-alpha)
            S_N = float(np.sum(a * a))
            # Exact ||W_alpha a||^2 = sum_{m,n} a_m a_n (m n)^{1/2 - alpha} / (2 sqrt(m^2 + n^2))
            w = a * (idx ** (0.5 - alpha))  # = n^{1/2 - 2 alpha}
            M, K = np.meshgrid(idx, idx, indexing="ij")
            G0 = 1.0 / (2.0 * np.sqrt(M * M + K * K))
            norm_sq = float(w @ (G0 @ w))
            R_N = norm_sq / S_N

            # Theoretical lower bound on [-delta_N, delta_N], delta_N = 1 / (2 log N)
            delta_N = 1.0 / (2.0 * math.log(N))
            # Average of |h_hat(r)|^2 on [-delta_N, delta_N]
            avg_h = float(
                mp.quad(lambda r: abs(mp.mpf("0.5") * gamma_R(mp.mpf("0.5") - 1j * r)) ** 2, [-delta_N, delta_N])
                / (2 * delta_N)
            )
            lb = (cos_half_sq / (2.0 * math.pi)) * (S_N / math.log(N)) * avg_h
            assert R_N >= lb - 1e-12, f"Lower bound violated at alpha={alpha}, N={N}: {R_N} < {lb}"
            ratios.append(R_N)
            lbs.append(lb)

        if alpha < 0.5:
            assert ratios[-1] > ratios[0] * 1.5, f"Expected blow-up for alpha={alpha}: {ratios}"
            assert lbs[-1] > lbs[-2] > lbs[-3] > lbs[0], f"Expected LB blow-up for alpha={alpha}: {lbs}"
            tag = "BLOW-UP (NO-GO)"
        elif alpha == 0.5:
            assert max(ratios) < schur_bound, f"Exceeded Schur bound at alpha=0.5: {ratios}"
            tag = "CRITICAL BOUNDED (< Schur)"
        else:
            hs_bound = float(mp.mpf(2) ** mp.mpf("-1.5") * mp.zeta(2 * alpha))
            assert max(ratios) < hs_bound, f"Exceeded HS bound at alpha={alpha}: {ratios}"
            tag = f"HILBERT-SCHMIDT (< {hs_bound:.4f})"

        print(f"[PASS] alpha={alpha:4.2f} [{tag}]: R_N(10,50,200,800) = {[round(x, 4) for x in ratios]}, LB = {[round(x, 4) for x in lbs]}")


if __name__ == "__main__":
    verify_rayleigh_quotients_and_lower_bound()
    print("ALL CHECKS PASSED.")
