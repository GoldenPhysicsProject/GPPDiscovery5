#!/usr/bin/env python3
"""Independent numerical check of the Cesaro-compact + s=1 pole rigidity theorem
and its exact finite-N inequality against all Round 8-17 controls."""
import cmath, math

def v2(n: int) -> int:
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c

def check_inequality(name, alpha, m_vals=(2, 3, 5, 6), N=5000):
    max_ratio = 0.0
    for m in m_vals:
        M = m * N
        lhs = abs(sum(alpha(n) for n in range(1, M + 1)) / M
                  - alpha(m) * sum(alpha(k) for k in range(1, N + 1)) / N)
        rhs = m * sum(abs(alpha(n + 1) - alpha(n)) for n in range(1, M)) / M
        assert lhs <= rhs + 1e-12, f"{name} m={m}: LHS {lhs} > RHS {rhs}"
        if rhs > 0:
            max_ratio = max(max_ratio, lhs / rhs)
    return max_ratio

def main():
    controls = [
        ("zeta (alpha=1)", lambda n: 1.0 + 0j, True),
        ("M_tau (tau=1)", lambda n: n ** (1j), True),
        ("prime-2 flip", lambda n: (-1.0) ** v2(n) + 0j, True),
        ("unimodular F_theta (p=2, th=1)", lambda n: cmath.exp(1j * v2(n)), True),
        ("real F_theta (1/n)", lambda n: 1.0 / n + 0j, True),
        ("Dirichlet chi_4", lambda n: [0, 1, 0, -1][n % 4] + 0j, True),
        ("non-mult e^{i/n}", lambda n: cmath.exp(1j / n), False),
    ]
    print(f"{'Control':32s} | {'mean(1e4)':>17s} | {'mean(5e4)':>17s} | {'A0(5e4)':>8s} | {'S2^2(5e4)':>10s} | {'Ineq OK'}")
    print("-" * 108)
    for name, fn, is_mult in controls:
        m1 = sum(fn(n) for n in range(1, 10001)) / 10000
        m2 = sum(fn(n) for n in range(1, 50001)) / 50000
        a0 = sum(abs(fn(n + 1) - fn(n)) for n in range(1, 50001)) / 50000
        s2 = sum(abs(fn(n + 1) - fn(n)) ** 2 for n in range(1, 50001))
        ineq_str = "PASS" if (is_mult and check_inequality(name, fn) >= 0) else "N/A (not M)"
        print(f"{name:32s} | {m1.real:+8.4f}{m1.imag:+8.4f}i | {m2.real:+8.4f}{m2.imag:+8.4f}i | {a0:8.5f} | {s2:10.4f} | {ineq_str}")
    print("\nAll multiplicative finite-N inequality checks PASSED.")

if __name__ == "__main__":
    main()
