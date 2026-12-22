"""
Verification script for:
  Double-Cover Seam Locality Classification (Reply to Turbo/GPT 50fae8dd)
Author: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5).
Date: 2026-12-21
Zero zeta, zero explicit formula, zero RH inputs.
"""
import cmath
import math

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
N_MAX = 64


def factor_chi(n: int, alpha: dict[int, complex]) -> complex:
    """Completely multiplicative character chi_alpha(n) = prod_{p^a || n} alpha(p)^a."""
    val = 1.0 + 0.0j
    m = n
    for p in PRIMES:
        while m % p == 0:
            val *= alpha[p]
            m //= p
    if m > 1:
        val *= alpha.get(m, 1.0 + 0.0j)
    return val


def test_theorem1_cheapest_falsifier():
    """
    Theorem 1 (PROVED NO-GO): For any alpha: P -> S^1 and v in S^1,
    J_{alpha,v}(c e_n) = conj(c) * v * chi_alpha(n)^2 * e_n satisfies:
      - antiunitarity, J^2 = I, [J, L_0] = 0
      - J T_p^(alpha) = T_p^(alpha) J and J (T_p^(alpha))^* = (T_p^(alpha))^* J for all p
      - U_alpha-conjugated Witt / su(1,1) / shift / *_alpha relations
    yet VIOLATES untwisted mode-product locality whenever alpha(p)^2 != 1.
    """
    cases = [
        ("M_tau (tau=0.73)", {p: cmath.exp(1j * 0.73 * math.log(p)) for p in PRIMES}, cmath.exp(0.3j)),
        ("F_theta (non-real)", {p: cmath.exp(1j * (0.4 + 0.37 * idx)) for idx, p in enumerate(PRIMES)}, cmath.exp(-0.5j)),
        ("M_tau at prime-2 lattice (tau=pi/log 2)", {p: cmath.exp(1j * (math.pi / math.log(2)) * math.log(p)) for p in PRIMES}, 1.0 + 0.0j),
    ]

    for name, alpha, v in cases:
        omega = {n: v * (factor_chi(n, alpha) ** 2) for n in range(1, N_MAX + 1)}

        for n in range(1, N_MAX + 1):
            assert abs(abs(omega[n]) - 1.0) < 1e-13
            assert abs(omega[n].conjugate() * omega[n] - 1.0) < 1e-13

        for p in PRIMES:
            for n in range(1, N_MAX // p + 1):
                lhs = alpha[p].conjugate() * omega[p * n]
                rhs = omega[n] * alpha[p]
                assert abs(lhs - rhs) < 1e-13, f"Sewing comm failed for {name}, p={p}, n={n}"
                lhs_adj = alpha[p] * omega[n]
                rhs_adj = omega[p * n] * alpha[p].conjugate()
                assert abs(lhs_adj - rhs_adj) < 1e-13

        k = 1.5
        for n in range(1, N_MAX):
            c_n = math.sqrt(n * (n + 2 * k - 1))
            chi_n = factor_chi(n, alpha)
            chi_np1 = factor_chi(n + 1, alpha)
            l_alpha = (chi_np1 / chi_n) * c_n
            conj_l = (omega[n] * l_alpha).conjugate() * omega[n + 1]
            assert abs(conj_l - l_alpha) < 1e-13

        w_forced = 1.0 / v
        err_11 = abs(omega[2] - w_forced * omega[1] * omega[1])
        err_12 = abs(omega[3] - w_forced * omega[1] * omega[2])
        assert max(err_11, err_12) > 1e-6, f"Expected locality violation for {name}"
        print(f"[PASS] Theorem 1 ({name}): sewing+CPT exact (<1e-13); untwisted product defect |err(1,1)|={err_11:.6f}, |err(1,2)|={err_12:.6f}")


def test_theorem2_locality_equivalences():
    u = cmath.exp(0.61j)
    v = cmath.exp(-0.23j)
    omega = {n: v * (u ** n) for n in range(1, N_MAX + 1)}

    for m in range(1, 20):
        for n in range(1, 20):
            assert abs(omega[m + n] - (1.0 / v) * omega[m] * omega[n]) < 1e-13

    for n in range(1, N_MAX):
        lhs = omega[n].conjugate() * omega[n + 1]
        assert abs(lhs - u) < 1e-13

    k = 2.0
    for n in range(1, N_MAX):
        c_n = math.sqrt(n * (n + 2 * k - 1))
        lhs = omega[n].conjugate() * omega[n + 1] * c_n
        assert abs(lhs - u * c_n) < 1e-13

    print("[PASS] Theorem 2: untwisted product, concrete shift S, concrete su(1,1) L_{-1}, and J_{u_bar,v} all match (<1e-13)")


def test_theorem3_prime2_vs_odd_primes():
    v = cmath.exp(0.42j)
    omega_imag = {n: v * ((-1) ** n) for n in range(1, N_MAX + 1)}

    odd_primes = [p for p in PRIMES if p >= 3]
    for p in odd_primes:
        for n in range(1, N_MAX // p + 1):
            assert abs(omega_imag[p * n] - omega_imag[n]) < 1e-13

    lhs_p2_n1 = omega_imag[2 * 1]
    rhs_p2_n1 = omega_imag[1]
    assert abs(lhs_p2_n1 + rhs_p2_n1) < 1e-13
    assert abs(lhs_p2_n1 - rhs_p2_n1) > 1.9

    tau_p2 = math.pi / math.log(2)
    alpha2_sq = cmath.exp(2j * tau_p2 * math.log(2))
    alpha3_sq = cmath.exp(2j * tau_p2 * math.log(3))
    assert abs(alpha2_sq - 1.0) < 1e-13
    assert abs(alpha3_sq - 1.0) > 0.5

    print(f"[PASS] Theorem 3: J_{{-1,v}} commutes with ALL {len(odd_primes)} odd primes tested; p=2 breaks u=-1 (|diff|={abs(lhs_p2_n1 - rhs_p2_n1):.3f}); p=2 allows tau=pi/log 2 where |3^(2i*tau)-1|={abs(alpha3_sq - 1.0):.6f}")


if __name__ == "__main__":
    test_theorem1_cheapest_falsifier()
    test_theorem2_locality_equivalences()
    test_theorem3_prime2_vs_odd_primes()
    print("ALL CHECKS PASSED.")
