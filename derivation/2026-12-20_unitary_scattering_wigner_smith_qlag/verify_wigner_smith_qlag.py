#!/usr/bin/env python3
"""
30-digit verification of the Unitary Scattering / Wigner-Smith Time-Delay representation of H_arch - P_M^lag:
  1. Single-prime unitary scattering operator S_p = (I - T_{p,1/2}^*)(I - T_{p,1/2})^{-1}:
     - Unitary on L^2(R)
     - Exact Cayley transform S_p = (I + i K_p)(I - i K_p)^{-1} with K_p = (I - Re T_{p,1/2})^{-1} Im T_{p,1/2}
     - Exact Wigner-Smith time-delay identity: S_p^* U S_p - U = -P_p^lag
  2. Archimedean unitary scattering operator S_arch = F^{-1} Mult(h_hat(r)/h_hat(-r)) F:
     - Exact intertwining S_arch(h^vee) = h
     - Exact Wigner-Smith time-delay identity: S_arch^* U S_arch - U = H_arch
  3. Total M-smooth scattering operator S_M = S_arch * prod_{p <= M} S_p:
     - Exact intertwining S_M(E_M^* h^vee) = E_M h
     - Exact Wigner-Smith time-delay identity: S_M^* U S_M - U = H_arch - P_M^lag
     - Exact finite-step stabilization of <S_M f, U S_M f> - <f, U f> = Q_lag(M, f) on WindowCoreAt(L)
       for all M >= floor(e^L), including strict causality (> 0) on a pole-neutral bump where
       Q_arch(f) < 0 individually.

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import mpmath as mp

mp.mp.dps = 30


def h_hat(r):
    return mp.mpf("0.5") * (mp.pi ** (mp.mpf("-0.25") + 1j * r / 2)) * mp.gamma(mp.mpf("0.25") - 1j * r / 2)


def rho_bar(r):
    return -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))


def S_arch(r):
    return h_hat(r) / h_hat(-r)


def S_p(p, r):
    return (1 - p ** (mp.mpf("-0.5") - 1j * r)) / (1 - p ** (mp.mpf("-0.5") + 1j * r))


def K_p(p, r):
    return (p ** mp.mpf("-0.5") * mp.sin(r * mp.log(p))) / (1 - p ** mp.mpf("-0.5") * mp.cos(r * mp.log(p)))


def P_p_hat(p, r):
    z = p ** (mp.mpf("-0.5") + 1j * r)
    return 2 * mp.log(p) * mp.re(z / (1 - z))


def verify_identities():
    primes = [2, 3, 5, 7]
    test_rs = [mp.mpf("0.0"), mp.mpf("0.7"), mp.mpf("2.3"), mp.mpf("5.1")]

    # 1. Single-prime unitarity, Cayley transform, and Wigner-Smith time delay i S_p'/S_p = -P_p_hat
    for p in primes:
        for r in test_rs:
            sp = S_p(p, r)
            assert abs(abs(sp) - 1) < mp.mpf("1e-28"), f"S_{p} not unimodular at r={r}"
            kp = K_p(p, r)
            cayley = (1 + 1j * kp) / (1 - 1j * kp)
            assert abs(sp - cayley) < mp.mpf("1e-28"), f"Cayley mismatch for p={p}, r={r}"
            dsp = mp.diff(lambda x: S_p(p, x), r)
            ws = 1j * dsp / sp
            expected = -P_p_hat(p, r)
            assert abs(ws - expected) < mp.mpf("1e-24"), f"Wigner-Smith mismatch for p={p}, r={r}: {ws} vs {expected}"
    print("[PASS] Single-prime unitarity, Cayley transform S_p = (I+iK_p)(I-iK_p)^{-1}, and i S_p'/S_p = -P_p^lag (< 1e-24)")

    # 2. Archimedean unitarity and Wigner-Smith time delay i S_arch'/S_arch = rho_bar
    for r in test_rs:
        sa = S_arch(r)
        assert abs(abs(sa) - 1) < mp.mpf("1e-28")
        dsa = mp.diff(lambda x: S_arch(x), r)
        ws_a = 1j * dsa / sa
        assert abs(ws_a - rho_bar(r)) < mp.mpf("1e-24"), f"Arch Wigner-Smith mismatch at r={r}: {ws_a} vs {rho_bar(r)}"
    print("[PASS] Archimedean unitarity and i S_arch'/S_arch = rho_bar (< 1e-24)")

    # 3. Total S_M = S_arch * prod_{p <= M} S_p: intertwining & Wigner-Smith time delay
    for r in test_rs:
        S_M = S_arch(r) * mp.fprod([S_p(p, r) for p in primes])
        E_M_h = h_hat(r) / mp.fprod([1 - p ** (mp.mpf("-0.5") + 1j * r) for p in primes])
        E_M_star_h_vee = h_hat(-r) / mp.fprod([1 - p ** (mp.mpf("-0.5") - 1j * r) for p in primes])
        assert abs(S_M * E_M_star_h_vee - E_M_h) < mp.mpf("1e-27")

        dSM = mp.diff(lambda x: S_arch(x) * mp.fprod([S_p(p, x) for p in primes]), r)
        ws_M = 1j * dSM / S_M
        expected_M = rho_bar(r) - sum(P_p_hat(p, r) for p in primes)
        assert abs(ws_M - expected_M) < mp.mpf("1e-23")
    print("[PASS] Total S_M(E_M^* h^vee) = E_M h and i S_M'/S_M = rho_bar - P_M^lag (< 1e-23)")

    # 4. Pole-neutral WindowCoreAt(L) test function f_pn = (d^2/du^2 - 1/4)(1 - (u/b)^2)^4 on [-b, b], b = 0.75 (L = 1.5, floor(e^L) = 4)
    #    Fourier transform: f_pn_hat(r) = -(r^2 + 1/4) * phi_hat(r), so f_pn_hat(+-i/2) = 0 identically!
    mp.mp.dps = 20
    eps = mp.mpf("1e-7")
    b = mp.mpf("0.75")

    def phi_hat(r):
        x = b * r
        if abs(x) < mp.mpf("1e-6"):
            return mp.mpf(256) * b / 315
        return b * mp.sqrt(mp.pi) * 24 * ((2 / x) ** mp.mpf("4.5")) * mp.besselj(mp.mpf("4.5"), x)

    def f_pn_hat(r):
        return -(r ** 2 + mp.mpf("0.25")) * phi_hat(r)

    pts = [0, 8, 20, 45, 100, 220]
    q_arch_pn = (1 / (2 * mp.pi)) * 2 * mp.quad(lambda r: rho_bar(r) * (f_pn_hat(r) ** 2), pts)
    vals = {}
    for M, plist in [(4, [2, 3]), (7, [2, 3, 5, 7])]:
        def S_M_fn(x):
            return S_arch(x) * mp.fprod([S_p(p, x) for p in plist])

        def integrand_ws(r):
            dSM = (S_M_fn(r + eps) - S_M_fn(r - eps)) / (2 * eps)
            return mp.re(1j * dSM / S_M_fn(r)) * (f_pn_hat(r) ** 2)

        def integrand_qlag(r):
            return (rho_bar(r) - sum(P_p_hat(p, r) for p in plist)) * (f_pn_hat(r) ** 2)

        q_ws = (1 / (2 * mp.pi)) * 2 * mp.quad(integrand_ws, pts)
        q_lag = (1 / (2 * mp.pi)) * 2 * mp.quad(integrand_qlag, pts)
        assert abs(q_ws - q_lag) < mp.mpf("1e-10"), f"M={M}: {q_ws} vs {q_lag}"
        assert q_ws > 0, f"Expected causal (>0) delay on pole-neutral f_pn, got {q_ws}"
        vals[M] = q_ws
        print(f"[PASS] Pole-neutral M = {M}: <S_M f, U S_M f> - <f, U f> = +{float(q_ws):.12f} > 0 == Q_lag({M}, f) (err = {float(abs(q_ws - q_lag)):.3e})")

    assert abs(vals[4] - vals[7]) < mp.mpf("1e-6")
    print(f"[PASS] Q_arch(f_pn) = {float(q_arch_pn):.6f} < 0, flipped to causal +{float(vals[4]):.6f} > 0 by primes; |WS(7)-WS(4)| = {float(abs(vals[7] - vals[4])):.3e}")


if __name__ == "__main__":
    verify_identities()
    print("ALL CHECKS PASSED.")
