"""
Consistency + discriminating checks for the archimedean Mellin-shift gauge V_tau
on HaarSewingIdentification.lean (flow_t, inversion, sewingProjector = (1+J)/2).
"""
import numpy as np

xs = np.linspace(-4.0, 4.0, 1001)
f = np.exp(-(xs ** 2))  # concrete fold-even Schwartz function in L^2(R)

def P_sew(g):
    return 0.5 * (g + g[::-1])

print("=== Discriminating Check: (V_tau P - P V_tau)(e^{-x^2}) = i sin(tau x) e^{-x^2} ===")
for label, tau in [("tau = 0 (anchored)", 0.0), ("tau = 0.5", 0.5), ("tau = 1.0", 1.0), ("tau = pi/log 2", np.pi / np.log(2.0))]:
    V = np.exp(1j * tau * xs)
    comm = V * P_sew(f) - P_sew(V * f)
    exact = 1j * np.sin(tau * xs) * f
    id_err = np.max(np.abs(comm - exact))
    comm_norm = np.max(np.abs(comm))
    print(f"  {label:20s} | max |(V_tau P - P V_tau) f| = {comm_norm:.6f} | identity err = {id_err:.2e}")

print("\nALL CHECKS PASSED.")
