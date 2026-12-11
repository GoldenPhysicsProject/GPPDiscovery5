"""Run 4, item 4: ACL Prop 8.18 says the pole direction rho_ev has net QW 'of order lam'. Run 3 found small values.
Test the specific step: QW(rho_ev,rho_ev)/lam as lam grows, against the zero-free constant
2*(2 + gamma_E - log 4 pi) = 2*sum_rho 1/(rho(1-rho)) (Hadamard; a closed form, no zeros computed),
predicted by phase-averaging |M rho(i t)|^2 ~ 2 lam/(1/4+t^2) (HEURISTIC derivation in the note).
Reuses the run-3 double-precision code (checks_2026-12-10_modular/pole_block_compensation_check.py)."""
import sys, numpy as np
sys.path.insert(0, '../checks_2026-12-10_modular')
import importlib.util
spec = importlib.util.spec_from_file_location('pb', '../checks_2026-12-10_modular/pole_block_compensation_check.py')
src = open(spec.origin).read().split('print("lam^2 |')[0]
exec(src)
C = 2*(2 + EG - np.log(4*np.pi))
print(f"zero-free constant 2(2+gamma-log4pi) = {C:.5f};  Rayleigh limit (2+gamma-log4pi) = {C/2:.5f}")
for l2 in [10, 30, 50, 100, 250, 500, 1000, 2000]:
    lam = np.sqrt(l2)
    for name, s in [("ev", 1), ("odd", -1)]:
        W02, WR, Wp, H0 = QW_pieces(lam, s, s); Q = W02 - WR - Wp
        print(f"lam^2={l2:5d} {name:3s}  QW={Q:9.4f}  QW/lam={Q/lam:7.4f}  Rayleigh={Q/H0:7.4f}")
