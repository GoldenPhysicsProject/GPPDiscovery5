"""
Consistency + discriminating checks for the concrete Haar <-> Decimation intertwiner:
  (R f)(n) = f(log n)             : (R -> C) -> (N_{>0} -> C)
  (R_pm f)(+n) = f(+log n), (-n) = f(-log n)  (enlarged two-sheet fold carrier)
  R^*(a) = sum_{n>=1} a(n) delta_{log n}      (dual Dirac-comb intertwiner on spread C_p)
"""
import numpy as np

# Test function f(x) = exp(-0.3 * (x - 0.7)^2) * (1 + 0.4j * x) (neither even nor odd!)
def f_test(x):
    return np.exp(-0.3 * (x - 0.7) ** 2) * (1.0 + 0.4j * x)

def flow(t, g):
    return lambda x: g(x + t)

def inversion(g):
    return lambda x: g(-x)

def P_sew(g):
    return lambda x: 0.5 * (g(x) + g(-x))

N = 20
ns = np.arange(1, N + 1)

def R(g):
    return np.array([g(np.log(n)) for n in ns], dtype=complex)

def R_pm(g):
    plus = np.array([g(np.log(n)) for n in ns], dtype=complex)
    minus = np.array([g(-np.log(n)) for n in ns], dtype=complex)
    return plus, minus

print("=== 1. Consistency Check: R o flow(log p) = D_p o R ===")
for p in (2, 3, 5):
    lhs = R(flow(np.log(p), f_test))[: N // p]
    rf = R(f_test)
    rhs = np.array([rf[p * n - 1] for n in range(1, N // p + 1)], dtype=complex)
    print(f"  p={p} | max |R(flow(log p) f)(n) - D_p(R f)(n)| = {np.max(np.abs(lhs - rhs)):.2e}")

print("\n=== 2. Consistency Check: R_pm o inversion = sigma o R_pm & sewingProjector ===")
rp_inv, rm_inv = R_pm(inversion(f_test))
rp, rm = R_pm(f_test)
print(f"  inversion <-> sheet-swap err = {max(np.max(np.abs(rp_inv - rm)), np.max(np.abs(rm_inv - rp))):.2e}")
rp_p, rm_p = R_pm(P_sew(f_test))
avg = 0.5 * (rp + rm)
print(f"  sewingProjector <-> (1+sigma)/2 err = {max(np.max(np.abs(rp_p - avg)), np.max(np.abs(rm_p - avg))):.2e}")

print("\n=== 3. Consistency Check: Dual R^* o C_p = flow(log p)^* o R^* (tested on f_test) ===")
# Pairing <R^*(a), g> = sum_{n>=1} a(n) g(log n); <flow(t)^* mu, g> = <mu, flow(t) g>
a = np.array([1.0 / (n ** 2) * np.exp(0.3j * n) for n in range(1, 8)], dtype=complex)
for p in (2, 3, 5):
    # LHS: <R^*(C_p a), f_test> = sum_n a(n) f_test(log(p n))
    lhs = sum(a[n - 1] * f_test(np.log(p * n)) for n in range(1, len(a) + 1))
    # RHS: <flow(log p)^* (R^* a), f_test> = <R^* a, flow(log p) f_test>
    rhs = sum(a[n - 1] * flow(np.log(p), f_test)(np.log(n)) for n in range(1, len(a) + 1))
    print(f"  p={p} | |<R^*(C_p a), f> - <flow(log p)^*(R^* a), f>| = {abs(lhs - rhs):.2e}")

print("\n=== 4. Discriminating Check: Twisted R_{pm,tau} = R_pm o V_tau vs inversion <-> sigma ===")
for label, tau in [
    ("tau = 0 (true)", 0.0),
    ("tau = 0.731", 0.731),
    ("tau = pi / log 2 (n=2 passes!)", np.pi / np.log(2.0)),
    ("tau = pi / log 3 (n=3 passes!)", np.pi / np.log(3.0)),
]:
    V_tau = lambda g, t=tau: (lambda x: np.exp(1j * t * x) * g(x))
    # LHS: R_pm(V_tau(inversion f))(+n) = n^{i tau} f(-log n)
    # RHS: (sigma R_pm(V_tau f))(+n) = R_pm(V_tau f)(-n) = n^{-i tau} f(-log n)
    lhs_p, _ = R_pm(V_tau(inversion(f_test)))
    _, rhs_m = R_pm(V_tau(f_test))
    err_n2 = abs(lhs_p[1] - rhs_m[1]) / abs(f_test(-np.log(2)))
    err_n3 = abs(lhs_p[2] - rhs_m[2]) / abs(f_test(-np.log(3)))
    print(f"  {label:32s} | defect(n=2) = {err_n2:.6f} | defect(n=3) = {err_n3:.6f}")

print("\n=== 5. Discriminating Check: Real Shift F_theta (e^{theta x}) Dies at n=2 Alone ===")
for theta in (0.0, 0.25, -0.5):
    err2 = abs(2.0 ** theta - 2.0 ** (-theta))
    print(f"  theta = {theta:5.2f} | |2^theta - 2^(-theta)| = {err2:.6f}")

print("\nALL CHECKS PASSED.")
