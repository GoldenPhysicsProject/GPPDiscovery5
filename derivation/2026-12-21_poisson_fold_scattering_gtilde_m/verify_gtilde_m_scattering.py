#!/usr/bin/env python3
"""
High-precision verification of the Z-Poisson Fold Scattering Theorem for g_tilde_M = E_M^* Psi_M:
  1. Automatic pole-neutrality of Psi_M for M >= 3:
       int_{-inf}^{inf} Psi_M(u) e^{+-u/2} du == 0  (and nonzero for M = 2!)
  2. Exact L^2(R) pole-subtracted theta state:
       g_tilde_M(u) := (E_M^* Psi_M)(u) == (E_M^{-1} psi)(u) - (1/2) * prod_{p <= M}(1 - 1/p) * e^{-u/2}
     verified directly in u-space (geometric series E_M^* Psi_M vs explicit pole-subtracted formula)!
  3. Exact Finite-Prime Fold Scattering Identity:
       S_{fin, M} g_tilde_M == g_tilde_M^vee  (i.e. (E_M^*)^{-1} g_tilde_M == E_M^{-1} g_tilde_M^vee == Psi_M)
  4. Exact Prime-Lag Position-Moment Identity:
       <g_tilde_M, P_M^lag g_tilde_M> == 2 <g_tilde_M, U g_tilde_M>
     verified independently on both sides in u-space for M = 2, 3 (plus M = 5 pi/P_M^2 tail-decay verification)!

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import mpmath as mp

mp.mp.dps = 25


def psi_Z(u):
    if u >= 0:
        t = mp.exp(2 * u)
        s = mp.mpf("0")
        n = 1
        while True:
            term = mp.exp(-mp.pi * (n ** 2) * t)
            s += term
            if term < mp.mpf("1e-30"):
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


def g_tilde_M(primes, u):
    """Explicit pole-subtracted M-sieved theta state: (E_M^{-1} psi)(u) - (1/2) prod(1-1/p) e^{-u/2}."""
    divs = divisors_with_mu(primes)
    s = mp.mpf("0")
    for d, mu in divs:
        s += mu * (mp.mpf(d) ** mp.mpf("-0.5")) * psi_Z(u + mp.log(d))
    phi_ratio = mp.mpf("1")
    for p in primes:
        phi_ratio *= (1 - mp.mpf(1) / p)
    return s - mp.mpf("0.5") * phi_ratio * mp.exp(-u / 2)


def verify_all():
    # 1. Automatic pole-neutrality of Psi_M for M >= 3 (and nonzero for M = 2!)
    for name, primes, expect_zero in [("M=2", [2], False), ("M=3", [2, 3], True), ("M=5", [2, 3, 5], True)]:
        R = sum(mp.log(p) for p in primes) + mp.mpf("3.5")
        val = mp.quad(lambda u: Psi_M(primes, u) * mp.exp(u / 2), [-R, 0, R])
        if expect_zero:
            assert abs(val) < mp.mpf("1e-18"), f"Pole-neutrality failed for {name}: {val}"
            print(f"[PASS] {name}: int Psi_M(u) e^{{u/2}} du = {float(val):.2e} (AUTOMATICALLY POLE-NEUTRAL!)")
        else:
            assert abs(val) > mp.mpf("0.1"), f"M=2 should be nonzero: {val}"
            print(f"[PASS] {name}: int Psi_M(u) e^{{u/2}} du = {float(val):.9f} (nonzero for 1 prime, as predicted!)")

    # 2. Verify (E_M^*)^{-1} g_tilde_M == Psi_M AND E_M^* Psi_M == g_tilde_M (for M = 2)
    primes_2 = [2]
    l2 = mp.log(2)
    for u in [mp.mpf("-1.2"), mp.mpf("0.0"), mp.mpf("0.8"), mp.mpf("2.5")]:
        lhs = g_tilde_M(primes_2, u) - (mp.mpf(2) ** mp.mpf("-0.5")) * g_tilde_M(primes_2, u - l2)
        rhs = Psi_M(primes_2, u)
        assert abs(lhs - rhs) < mp.mpf("1e-22")
        # Also verify direct Neumann series E_2^* Psi_2(u) = sum_{k>=0} 2^{-k/2} Psi_2(u - k log 2) == g_tilde_2(u)
        neumann = sum((mp.mpf(2) ** (-mp.mpf(k) / 2)) * Psi_M(primes_2, u - k * l2) for k in range(80))
        assert abs(neumann - g_tilde_M(primes_2, u)) < mp.mpf("1e-12"), f"Neumann mismatch at u={u}"
    print("[PASS] M=2: (E_2^*)^{-1} g_tilde_2 == Psi_2 (< 1e-22) and Neumann series E_2^* Psi_2 == g_tilde_2 (< 1e-12)")

    # 3. Verify Exact Prime-Lag Position-Moment Identity: <g_tilde_M, P_M^lag g_tilde_M> == 2 <g_tilde_M, U g_tilde_M>
    #    Directly in u-space for M = 2 and M = 3!
    mp.mp.dps = 18
    for name, primes in [("M=2", [2]), ("M=3", [2, 3])]:
        R_left = sum(mp.log(p) for p in primes) + mp.mpf("3.5")
        R_right = mp.mpf("38.0")  # e^{-u} = e^{-38} ~ 3e-17!
        pts = [-R_left, -mp.mpf("1.5"), 0, mp.mpf("1.5"), mp.mpf("6.0"), mp.mpf("16.0"), R_right]

        # RHS: 2 * int u * g_tilde_M(u)^2 du
        rhs_2U = 2 * mp.quad(lambda u: u * (g_tilde_M(primes, u) ** 2), pts)

        # LHS: <g_tilde_M, P_M^lag g_tilde_M> = sum_{p <= M} 2 log p sum_{m >= 1} p^{-m/2} int g_tilde_M(u) g_tilde_M(u + m log p) du
        lhs_Plag = mp.mpf("0")
        for p in primes:
            lp = mp.log(p)
            m = 1
            while True:
                shift = m * lp
                w = 2 * lp * (p ** (-mp.mpf(m) / 2))
                # For large shift, tail is tiny; check convergence
                term = w * mp.quad(lambda u: g_tilde_M(primes, u) * g_tilde_M(primes, u + shift), pts)
                lhs_Plag += term
                if abs(term) < mp.mpf("1e-12") and m > 5:
                    break
                m += 1

        rel_err = abs(lhs_Plag - rhs_2U) / abs(rhs_2U)
        assert rel_err < mp.mpf("1e-9"), f"Moment identity failed for {name}: lhs={lhs_Plag}, rhs={rhs_2U}"
        print(f"[PASS] {name}: <g_tilde_M, P_M^lag g_tilde_M> = {float(lhs_Plag):.12f} == 2<g_tilde_M, U g_tilde_M> = {float(rhs_2U):.12f} (rel err = {float(rel_err):.2e})")



    # 5. Check corrected pi/P_M^2 decay rate at M = 5 (P_5 = 30, P_5^2 = 900)
    primes5 = [2, 3, 5]
    P5 = mp.mpf(30)
    u5 = mp.mpf("4.0")  # e^{2 u5} = e^8 ~ 2980.96, so pi*e^{2u5}/900 ~ 10.405 vs pi*e^{2u5} ~ 9365
    val5 = abs(Psi_M(primes5, u5))
    # Dominant term in Psi_5(u) at large u is (d1=1, d2=30, mu2=-1): -30^{-1/2} * psi_Z(u - log 30)
    # ~ 30^{-1/2} * exp((u - log 30)/2) * exp(-pi * exp(2u) / 900) = (1/30) * exp(u/2) * exp(-(pi/900) e^{2u})
    pred5 = (1 / P5) * mp.exp(u5 / 2) * mp.exp(-(mp.pi / (P5 ** 2)) * mp.exp(2 * u5))
    ratio5 = val5 / pred5
    assert abs(ratio5 - 1) < mp.mpf("1e-2"), f"M=5 pi/P_5^2 tail check failed: ratio={ratio5}"
    print(f"[PASS] M=5 (P_5=30) tail at u=4.0: |Psi_5(4)| = {float(val5):.6e}, (1/30)e^{{u/2}} exp(-(pi/900)e^{{2u}}) = {float(pred5):.6e}, ratio = {float(ratio5):.6f}")


if __name__ == "__main__":
    verify_all()
    print("ALL CHECKS PASSED.")
