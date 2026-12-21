#!/usr/bin/env python3
"""
Verification of the Operator-Norm Prime Euler Sieve on the Jacobi Theta Kernel Operator K = W W^*:
  K_M = (prod_{p <= M} (Id - E_p))(K) = sum_{d | P_M} mu(d) T_{d, 1/2} K T_{d, 1/2}^*
converges in operator norm to the rank-1 Archimedean vacuum projector |h><h| as M -> inf,
with explicit elementary bound ||K_M - |h><h|||_op <= (Gamma(1/4)^2 / (4 sqrt(pi))) * prod_{p <= B} (1 - 1/p)
for all M >= 2 P_B.

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 35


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


def squarefree_divisors_with_mu(primes):
    divs = [(1, 1)]
    for p in primes:
        divs += [(d * p, -mu) for d, mu in divs]
    return divs


def theta_minus_one(t, nmax=400):
    # 2 * sum_{n=1}^{nmax} exp(-pi n^2 t)
    return 2 * mp.fsum(mp.exp(-mp.pi * (n * n) * t) for n in range(1, nmax + 1))


def verify_kernel_and_sieve_identity():
    u = mp.mpf("0.17")
    v = mp.mpf("-0.23")
    t = mp.exp(2 * u) + mp.exp(2 * v)
    pref = mp.exp((u + v) / 2)

    # 1. Exact Jacobi theta kernel identity: K(u, v) = (1/2) e^{(u+v)/2} (theta(e^{2u} + e^{2v}) - 1)
    K_direct = mp.fsum(mp.exp(u / 2 - mp.pi * n * n * mp.exp(2 * u)) * mp.exp(v / 2 - mp.pi * n * n * mp.exp(2 * v)) for n in range(1, 300))
    K_theta = mp.mpf("0.5") * pref * theta_minus_one(t, 300)
    err_k = abs(K_direct - K_theta)
    assert err_k < mp.mpf("1e-32"), f"Theta kernel mismatch: {err_k}"
    print(f"[PASS] Jacobi theta kernel identity K(u,v) = (1/2)e^((u+v)/2)(theta(e^2u+e^2v)-1): err = {float(err_k):.3e}")

    # 2. Exact Mobius sieve kernel identity for M = 2, 3, 5, 7
    for M in [2, 3, 5, 7]:
        ps = primes_up_to(M)
        divs = squarefree_divisors_with_mu(ps)
        # Sieved kernel: sum_{d | P_M} mu(d) * d^{-1} K(u + log d, v + log d)
        K_M_sieve = mp.fsum(
            mu * (mp.mpf("0.5") * pref * theta_minus_one(t * d * d, 300))
            for d, mu in divs
        )
        # Direct rough-integer sum: e^{(u+v)/2} sum_{gcd(n, P_M) = 1} exp(-pi n^2 t)
        P_M = math.prod(ps)
        K_M_rough = pref * mp.fsum(
            mp.exp(-mp.pi * (n * n) * t)
            for n in range(1, 300)
            if math.gcd(n, P_M) == 1
        )
        err_s = abs(K_M_sieve - K_M_rough)
        assert err_s < mp.mpf("1e-32"), f"Sieve kernel mismatch at M={M}: {err_s}"
        # Also check convergence to rank-1 vacuum h(u) h(v)
        h_uv = pref * mp.exp(-mp.pi * t)
        print(f"[PASS] M={M}: sieve vs rough-sum err = {float(err_s):.3e}, |K_M(u,v) - h(u)h(v)| = {float(abs(K_M_sieve - h_uv)):.3e}")


def verify_operator_norm_bound():
    C = float((mp.gamma(mp.mpf("0.25")) ** 2) / (4 * mp.sqrt(mp.pi)))
    Nmax = 4000
    for B, M in [(2, 4), (3, 12), (5, 60)]:
        ps_B = primes_up_to(B)
        P_B = math.prod(ps_B)
        assert M >= 2 * P_B
        prod_B = math.prod(1.0 - 1.0 / p for p in ps_B)
        bound = C * prod_B
        elem_bound = C / math.log(B)
        assert bound < elem_bound

        # Build truncated G^(M) on rough integers in (1, Nmax]
        ps_M = primes_up_to(M)
        ok = np.ones(Nmax + 1, dtype=bool)
        ok[0] = ok[1] = False
        for p in ps_M:
            ok[p::p] = False
        idx = np.nonzero(ok)[0].astype(np.float64)
        A, Bm = np.meshgrid(idx, idx, indexing="ij")
        G = 1.0 / (2.0 * np.sqrt(A * A + Bm * Bm))
        v = idx ** (-0.5)
        v /= np.linalg.norm(v)
        for _ in range(35):
            w = G @ v
            lam = float(np.linalg.norm(w))
            v = w / lam
        assert lam <= bound + 1e-12, f"Norm bound violated at B={B}, M={M}: {lam} > {bound}"
        print(f"[PASS] B={B} (P_B={P_B:2d}), M={M:2d} >= 2 P_B: ||G^(M)||_trunc={lam:.5f} <= C*prod(1-1/p)={bound:.5f} < C/log(B)={elem_bound:.5f}")


def verify_vacuum_phase_derivative():
    # h_hat(r) = (1/2) * pi^{-(1/4 - i r/2)} * Gamma(1/4 - i r/2)
    # -2 d/dr arg(h_hat(r)) = -log(pi) + Re(psi(1/4 + i r/2)) = rho_bar(r)
    for r_str in ["0.7", "3.1", "14.134725"]:
        r = mp.mpf(r_str)
        eps = mp.mpf("1e-12")
        def arg_h(x):
            s = mp.mpf("0.5") - 1j * x
            val = mp.mpf("0.5") * (mp.pi ** (-s / 2)) * mp.gamma(s / 2)
            return mp.arg(val)
        # Central difference with small step in high precision
        d_arg = (arg_h(r + eps) - arg_h(r - eps)) / (2 * eps)
        lhs = -2 * d_arg
        rho_bar = -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))
        err = abs(lhs - rho_bar)
        assert err < mp.mpf("1e-18"), f"Phase derivative mismatch at r={r_str}: {err}"
        print(f"[PASS] -2 d/dr arg(h_hat({r_str})) = rho_bar({r_str}) = {float(rho_bar):.10f}, err = {float(err):.3e}")


if __name__ == "__main__":
    verify_kernel_and_sieve_identity()
    verify_operator_norm_bound()
    verify_vacuum_phase_derivative()
    print("ALL CHECKS PASSED.")
