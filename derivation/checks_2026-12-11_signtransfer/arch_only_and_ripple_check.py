"""Run 5 check of ONE derivation step in candidate (c) 'S={infty} prolate positivity + mean-zero prime ripple':
is the archimedean-only window form QW^arch_lam = W02 - W_R (prime terms removed) positive at lam^2 = 3, 5,
and how does the prime part act on the minuscule ground direction of the full form?
Reuses run-4 exact Fourier-basis code (checks_2026-12-11_lowerbound/schur_audit_mp.py). No zeta zeros used."""
import mpmath as mp, sys
sys.argv = ['x', '24', '40']
src = open('../checks_2026-12-11_lowerbound/schur_audit_mp.py').read().split("for lam2 in")[0]
exec(src)
import sympy
for lam2 in [3, 5]:
    Qfull, idx, L = QW_matrix(lam2)
    _orig = sympy.primerange
    globals()['primerange'] = lambda a, b: iter(())       # remove all prime terms
    Qarch, _, _ = QW_matrix(lam2)
    globals()['primerange'] = _orig
    Mf, B = sector(Qfull, idx, 'ev'); Ma, _ = sector(Qarch, idx, 'ev')
    ef, Vf = mp.eigsy(Mf); ea, Va = mp.eigsy(Ma)
    of = sorted(range(len(ef)), key=lambda i: ef[i]); oa = sorted(range(len(ea)), key=lambda i: ea[i])
    v = Vf[:, of[0]]
    qa = (v.T*Ma*v)[0]; qp = (v.T*(Mf-Ma)*v)[0]
    print(f"lam^2={lam2}: full lowest ev = {mp.nstr(ef[of[0]],6)};  ARCH-ONLY lowest ev = {mp.nstr(ea[oa[0]],6)}, next {mp.nstr(ea[oa[1]],6)}")
    print(f"   on full ground vector v: arch part <v,Q_arch v> = {mp.nstr(qa,8)},  prime part <v,Q_primes v> = {mp.nstr(qp,8)},  sum = {mp.nstr(qa+qp,6)}")
    # mean-zero test: prime part on the arch-only ground vector
    w = Va[:, oa[0]]
    print(f"   on arch-only ground vector w: <w,Q_primes w> = {mp.nstr((w.T*(Mf-Ma)*w)[0],8)}")
