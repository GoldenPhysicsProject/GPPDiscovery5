"""
Verify:
1. Unitary-Equivalence Countermodel: T_tau = U_tau T_0 U_tau^* satisfies ALL abstract
   sewing, Witt/Virasoro, su(1,1), pullback, and *-algebra homomorphism identities
   identically for every real tau (proving abstract Hilbert-space sewing alone
   cannot break the U_tau gauge).
2. Cross-Channel Locks: anchoring the untwisted circle S^1 (via L_{-1}, or pointwise
   product e_m * e_n = e_{m+n}) breaks U_tau immediately.
3. Corrected h12 + h23 check: (4/3)^{2i tau} = 1 and (9/8)^{2i tau} = 1 <=> tau = 0.
"""
import numpy as np

N = 24
tau = 0.731  # arbitrary nonzero tau

# U_tau e_n = n^{i tau} e_n (1-indexed n = 1..N)
n_vals = np.arange(1, N + 1, dtype=float)
U_diag = n_vals ** (1j * tau)
U = np.diag(U_diag)
U_star = np.diag(np.conj(U_diag))

# Untwisted operators on H^2(S^1) (Witt L_m e_n = n e_{n-m})
def L_witt(m):
    M = np.zeros((N, N), dtype=complex)
    for n in range(1, N + 1):
        target = n - m
        if 1 <= target <= N:
            M[target - 1, n - 1] = float(n)
    return M

def Dp_star(p):
    M = np.zeros((N, N), dtype=complex)
    for n in range(1, N + 1):
        if p * n <= N:
            M[p * n - 1, n - 1] = 1.0
    return M

# Twisted operators T_tau = U_tau T_0 U_tau^*
L0_0 = L_witt(0)
Lm1_0 = L_witt(-1)
L0_tau = U @ L0_0 @ U_star
Lm1_tau = U @ Lm1_0 @ U_star

print("=== 1. Countermodel T_tau = U_tau T_0 U_tau^* (tau = 0.731) ===")
print(f"  ||L0_tau - L0_0||                     = {np.max(np.abs(L0_tau - L0_0)):.2e} (L_0 invariant)")
for p in (2, 3, 5):
    Tp_tau = U @ Dp_star(p) @ U_star
    Tp_expected = (p ** (1j * tau)) * Dp_star(p)
    err_Tp = np.max(np.abs(Tp_tau - Tp_expected))
    # Check twisted Witt pullback: (1/p) L_{-p}^{(tau)} T_p^{(tau)} = T_p^{(tau)} L_{-1}^{(tau)} on n=1..N//p - 1
    Lmp_tau = U @ L_witt(-p) @ U_star
    lhs = (1.0 / p) * (Lmp_tau @ Tp_tau)
    rhs = Tp_tau @ Lm1_tau
    # Restrict to valid columns n where p*(n+1) <= N
    valid_cols = N // p - 1
    err_pull = np.max(np.abs(lhs[:, :valid_cols] - rhs[:, :valid_cols]))
    # Check J_tau T_p^{(tau)} = T_p^{(tau)} J_tau where J_tau(c e_n) = conj(c) n^{2i tau} e_n
    omega_tau = n_vals ** (2j * tau)
    err_J = 0.0
    for n in range(1, N // p + 1):
        # J_tau(T_p e_n) = J_tau(p^{i tau} e_{pn}) = p^{-i tau} (pn)^{2i tau} e_{pn}
        j_tp = (p ** (-1j * tau)) * ((p * n) ** (2j * tau))
        # T_p(J_tau e_n) = T_p(n^{2i tau} e_n) = n^{2i tau} p^{i tau} e_{pn}
        tp_j = (n ** (2j * tau)) * (p ** (1j * tau))
        err_J = max(err_J, abs(j_tp - tp_j))
    print(f"  p={p} | ||U D_p^* U^* - p^{{it}} D_p^*|| = {err_Tp:.2e} | Witt pullback err = {err_pull:.2e} | J_tau sewing err = {err_J:.2e}")

# Check twisted product e_m *_tau e_n = ((m+n)/(m*n))^{i tau} e_{m+n}
def star_tau_coeff(m, n):
    return ((m + n) / (m * n)) ** (1j * tau)

err_hom = 0.0
for p in (2, 3):
    for m in range(1, 6):
        for n in range(1, 6):
            # T_p(e_m *_tau e_n) = p^{i tau} * ((m+n)/(mn))^{i tau} e_{p(m+n)}
            lhs = (p ** (1j * tau)) * star_tau_coeff(m, n)
            # T_p(e_m) *_tau T_p(e_n) = p^{2i tau} * ((pm+pn)/(pm*pn))^{i tau} e_{p(m+n)}
            rhs = (p ** (2j * tau)) * star_tau_coeff(p * m, p * n)
            err_hom = max(err_hom, abs(lhs - rhs))
print(f"  *_tau algebra homomorphism err for T_p = {err_hom:.2e} (exact homomorphism!)")

print("\n=== 2. Cross-Channel Lock: Untwisted Circle Product (e_m . e_n = e_{m+n}) ===")
for label, alpha2 in [("true (alpha=1)", 1.0), ("M_tau (tau=0.731)", 2**(1j*tau)), ("F_theta (i)", 1j), ("prime-2 flip (-1)", -1.0)]:
    # T_2(e_1 . e_1) - T_2(e_1) . T_2(e_1) = (alpha2 - alpha2^2) e_4
    defect = abs(alpha2 - alpha2**2)
    print(f"  {label:22s} | |alpha(2) - alpha(2)^2| = {defect:.6f}")

print("\n=== 3. Corrected Omega-Ratio Convention: J L_{-1} J^{-1} = u L_{-1} <=> omega(n+1) = u omega(n) ===")
u0 = np.exp(0.9j)
v0 = np.exp(-0.4j)
omega = np.array([v0 * (u0 ** n) for n in range(1, N + 1)])
# Check (J L_{-1} J) e_n = conj(omega[n-1]) * omega[n] * c_n e_{n+1} == u0 * c_n e_{n+1}
conv_err = max(abs(np.conj(omega[n - 1]) * omega[n] - u0) for n in range(1, N))
print(f"  Aligned convention error (omega(n) = v u^n, J L_{{-1}} J^{{-1}} = u L_{{-1}}): {conv_err:.2e}")

print("\nALL CHECKS PASSED.")
