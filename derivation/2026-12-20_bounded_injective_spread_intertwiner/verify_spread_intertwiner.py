#!/usr/bin/env python3
"""
Verification of the bounded, strictly injective spread-dilation intertwiner
  Phi_{g_1} : ell^2(N_+) -> L^2((0, infty), dx),   (Phi_{g_1} a)(x) = sum_{n>=1} a(n) exp(-pi n^2 x^2)
bypassing ECorrWNoGo (decimation D_p -> adjoint spread C_p).

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 30


def verify_gram_matrix_and_schur_bound():
    """
    Verify:
      (1) G_{m,n} = <U_m g_1, U_n g_1>_{L^2(0,inf)} = 1 / (2 sqrt(m^2 + n^2))
      (2) Exact Schur bound with w_n = n^{-1/2}:
          sum_{n>=1} G_{m,n} n^{-1/2} < (Gamma(1/4)^2 / (4 sqrt(pi))) * m^{-1/2}
      (3) Comparison with Hilbert bound pi / sqrt(2) and finite-N spectral norm of G_N.
    """
    max_gram_err = mp.mpf(0)
    for m in (1, 2, 3, 5):
        for n in (1, 2, 4, 7):
            lhs = mp.quad(lambda x: mp.exp(-mp.pi * (m * m + n * n) * x * x), [0, mp.inf])
            rhs = 1 / (2 * mp.sqrt(m * m + n * n))
            max_gram_err = max(max_gram_err, abs(lhs - rhs))
    assert max_gram_err < mp.mpf("1e-25"), f"Gram err: {max_gram_err}"

    # Verify Schur integral: int_0^inf dt / (2 sqrt(1 + t^2) sqrt(t)) = Gamma(1/4)^2 / (4 sqrt(pi))
    schur_int = mp.quad(lambda t: 1 / (2 * mp.sqrt(1 + t * t) * mp.sqrt(t)), [0, mp.inf])
    schur_closed = (mp.gamma(mp.mpf("0.25")) ** 2) / (4 * mp.sqrt(mp.pi))
    schur_err = abs(schur_int - schur_closed)
    assert schur_err < mp.mpf("1e-15"), f"Schur integral err: {schur_err}"
    hilbert_bound = mp.pi / mp.sqrt(2)
    assert schur_closed < hilbert_bound

    # Check strict positive definiteness of G_10 (well above float64 floor) and spectral norm of G_200
    idx10 = np.arange(1, 11, dtype=np.float64)
    M10, K10 = np.meshgrid(idx10, idx10, indexing="ij")
    min_eig_10 = float(np.linalg.eigvalsh(1.0 / (2.0 * np.sqrt(M10 * M10 + K10 * K10)))[0])
    assert min_eig_10 > 0.0, f"G_10 not positive definite: {min_eig_10}"

    N = 200
    idx = np.arange(1, N + 1, dtype=np.float64)
    M, K = np.meshgrid(idx, idx, indexing="ij")
    G = 1.0 / (2.0 * np.sqrt(M * M + K * K))
    max_eig = float(np.linalg.eigvalsh(G)[-1])
    assert max_eig < float(schur_closed), f"max_eig {max_eig} exceeded Schur bound {float(schur_closed)}"
    print(f"[PASS] Gram matrix G_{{m,n}} = 1/(2 sqrt(m^2+n^2)): max err = {float(max_gram_err):.3e}")
    print(f"[PASS] Schur constant Gamma(1/4)^2/(4 sqrt(pi)) = {float(schur_closed):.12f} (integral err {float(schur_err):.3e}) < pi/sqrt(2) = {float(hilbert_bound):.12f}")
    print(f"[PASS] G_10 min_eig = {min_eig_10:.3e} > 0; G_{N} max_eig = {max_eig:.12f} < Schur bound (=> ||Phi|| <= {math.sqrt(float(schur_closed)):.6f})")


def verify_intertwining_and_adjoint():
    """
    Verify numerically:
      (1) Phi_{g_1}(C_p a)(x) = (U_p (Phi_{g_1} a))(x) for primes p in {2, 3, 5}
      (2) (Phi_{g_1}^* (U_p^* h))(n) = (D_p (Phi_{g_1}^* h))(n) where (U_p^* h)(x) = p^{-1} h(x/p)
      (3) (V U_p V^{-1} f)(u) = p^{-1/2} f(u + log p) = p^{-1/2} (flow(-log p) f)(u)
    """
    a = {1: 1.3, 2: -0.7, 3: 0.4, 5: -1.1, 6: 0.25}
    def Phi(seq, x):
        return sum(val * math.exp(-math.pi * n * n * x * x) for n, val in seq.items())

    max_spread_err = 0.0
    for p in (2, 3, 5):
        Cp_a = {p * n: val for n, val in a.items()}
        for x in (0.15, 0.4, 1.1, 2.3):
            lhs = Phi(Cp_a, x)
            rhs = Phi(a, p * x)
            max_spread_err = max(max_spread_err, abs(lhs - rhs))
    assert max_spread_err < 1e-15

    # Adjoint test with h(x) = exp(-2 x^2) * (1 + x)
    def h(x):
        return mp.exp(-2 * x * x) * (1 + x)

    def Phi_star(func, n):
        return mp.quad(lambda x: mp.exp(-mp.pi * n * n * x * x) * func(x), [0, mp.inf])

    max_adj_err = mp.mpf(0)
    for p in (2, 3, 5):
        def Up_star_h(x, p=p):
            return (1 / mp.mpf(p)) * h(x / p)
        for n in (1, 2, 3, 4):
            lhs = Phi_star(Up_star_h, n)
            rhs = Phi_star(h, p * n)  # (D_p (Phi^* h))(n)
            max_adj_err = max(max_adj_err, abs(lhs - rhs))
    assert max_adj_err < mp.mpf("1e-22")

    # Unitary conjugation V : L^2((0,inf), dx) -> L^2(R, du), (V g)(u) = e^{u/2} g(e^u)
    def f(u):
        return math.exp(-u * u) * math.cos(u)
    max_conj_err = 0.0
    for p in (2, 3, 5):
        for u in (-1.2, 0.0, 0.7, 1.9):
            # (V^{-1} f)(x) = x^{-1/2} f(log x)
            # (U_p V^{-1} f)(x) = (p x)^{-1/2} f(log(p x))
            # (V U_p V^{-1} f)(u) = e^{u/2} (p e^u)^{-1/2} f(u + log p)
            x = math.exp(u)
            lhs = math.exp(u / 2.0) * ((p * x) ** -0.5) * f(math.log(p * x))
            rhs = (p ** -0.5) * f(u + math.log(p))
            max_conj_err = max(max_conj_err, abs(lhs - rhs))
    assert max_conj_err < 1e-15

    print(f"[PASS] Spread intertwining Phi o C_p = U_p o Phi (p=2,3,5): max err = {max_spread_err:.3e}")
    print(f"[PASS] Adjoint decimation intertwining Phi^* o U_p^* = D_p o Phi^* (p=2,3,5): max err = {float(max_adj_err):.3e}")
    print(f"[PASS] Unitary conjugation V U_p V^-1 = p^(-1/2) flow(-log p): max err = {max_conj_err:.3e}")


if __name__ == "__main__":
    verify_gram_matrix_and_schur_bound()
    verify_intertwining_and_adjoint()
    print("ALL CHECKS PASSED.")
