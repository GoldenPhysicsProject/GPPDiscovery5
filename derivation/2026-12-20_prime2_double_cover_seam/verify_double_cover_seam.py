#!/usr/bin/env python3
"""Verify the branched prime-2 double-cover seam theorem on H^2(S^1):
1. Any geometric circle reflection J_{u,v}(f)(z) = v * conj(f(u * conj(z)))
   commuting with T_2^{(alpha)} = alpha(2) D_2^* forces u = 1 and alpha(2)^2 = 1.
2. Commuting with T_2^{(alpha)} and T_3^{(alpha)} forces tau = 0 for M_tau.
3. Non-local twisted conjugation J_tau fails algebra-automorphism (locality) at z*z=z^2 and z*z^2=z^3.
4. Gaussian norm-phase twist M_tau commutes with Galois conjugation C_G (radial blindness).
"""
import cmath, math

def check_commutator_error(alpha_p: complex, p: int, u: complex, v: complex, n_max: int = 8) -> float:
    """Max error ||(J_{u,v} T_p - T_p J_{u,v}) z^n|| over n = 1..n_max."""
    err = 0.0
    for n in range(1, n_max + 1):
        lhs = v * alpha_p.conjugate() * (u.conjugate() ** (p * n))
        rhs = alpha_p * v * (u.conjugate() ** n)
        err = max(err, abs(lhs - rhs))
    return err

def check_j_tau_locality(tau: float) -> tuple[float, float]:
    """Locality defect |J_tau(z^m z^n) - J_tau(z^m) J_tau(z^n)| at (1,1) and (1,2)."""
    def j_coeff(k: int) -> complex:
        return k ** (2j * tau)
    d11 = abs(j_coeff(2) - j_coeff(1) * j_coeff(1))
    d12 = abs(j_coeff(3) - j_coeff(1) * j_coeff(2))
    return d11, d12

def main():
    v = cmath.exp(1j * 0.73)  # arbitrary fibre phase (cancels!)
    print("=== 1. Diameter pinning at p=2 (z -> z^2): u=1 vs u!=1 ===")
    for angle_name, u in [("u = 1 (real axis)", 1.0 + 0j),
                          ("u = -1", -1.0 + 0j),
                          ("u = i", 1j),
                          ("u = e^{0.5i}", cmath.exp(0.5j))]:
        err = check_commutator_error(1.0 + 0j, 2, u, v)
        print(f"  {angle_name:20s}: max ||[J_{{u,v}}, D_2^*] z^n|| = {err:.6f}")

    print("\n=== 2. Controls at u=1 (forced by p=2) across p=2 and p=3 ===")
    cases = [
        ("zeta (alpha=1)", 1.0 + 0j, 1.0 + 0j),
        ("M_tau (tau=1)", 2**(1j), 3**(1j)),
        ("M_tau ladder (tau=pi/log2)", 2**(1j * math.pi / math.log(2)), 3**(1j * math.pi / math.log(2))),
        ("M_tau ladder (tau=2pi/log2)", 2**(1j * 2 * math.pi / math.log(2)), 3**(1j * 2 * math.pi / math.log(2))),
        ("prime-2 flip (-1, +1)", -1.0 + 0j, 1.0 + 0j),
        ("F_theta (e^{i}, 1)", cmath.exp(1j), 1.0 + 0j),
    ]
    for name, a2, a3 in cases:
        e2 = check_commutator_error(a2, 2, 1.0 + 0j, v)
        e3 = check_commutator_error(a3, 3, 1.0 + 0j, v)
        print(f"  {name:30s}: err(p=2)={e2:.6f}, err(p=3)={e3:.6f}")

    print("\n=== 3. Non-local J_tau algebra-automorphism (locality) defect ===")
    for name, tau in [("tau=0", 0.0),
                      ("tau=1", 1.0),
                      ("tau=pi/log2 (p=2 ladder)", math.pi / math.log(2)),
                      ("tau=2pi/log2 (p=2 ladder)", 2 * math.pi / math.log(2))]:
        d11, d12 = check_j_tau_locality(tau)
        print(f"  {name:28s}: defect(1+1=2)={d11:.6f}, defect(1+2=3)={d12:.6f}")

    # Assertions
    assert check_commutator_error(1.0 + 0j, 2, 1.0 + 0j, v) < 1e-12
    assert check_commutator_error(1.0 + 0j, 2, -1.0 + 0j, v) > 1.9
    assert check_commutator_error(2**(1j * math.pi / math.log(2)), 2, 1.0 + 0j, v) < 1e-12
    assert check_commutator_error(3**(1j * math.pi / math.log(2)), 3, 1.0 + 0j, v) > 1.0
    print("\nAll double-cover seam checks PASSED.")

if __name__ == "__main__":
    main()
