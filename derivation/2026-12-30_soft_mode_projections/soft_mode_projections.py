"""Heart (D5) [N + P algebra]: soft-mode projections of the Theorem-T residuals on Qap.
Runs D1's gram_ground_state.py (GPP-bridge scratch/prime-machine, read-only) for Qap, a+-, delta.
r0 = Qap Phi + c/2  (c = a+ + a-, centred, = 2cosh),  r1 = Qap Phi1 - kappa1 s  (s = a- - a+ = 2sinh, Phi1 = -Phi', kappa1 fitted).
Exact identities (Qap symmetric nonsingular):
  <c,Qinv c> = -2<c,Phi> - 4<Phi,r0> + 4<r0,Qinv r0>
  <s,Qinv s> = (1/k1)<s,Phi1> - (1/k1^2)[ 2k1<Phi1,r1> ... ] -> printed directly as check.
Usage: python3 soft_mode_projections.py M N  (cwd = GPP-bridge/scratch/prime-machine)"""
import sys, os, io, contextlib, runpy, numpy as np, mpmath as mp
sys.path.insert(0, os.getcwd())
M, N = int(sys.argv[1]), int(sys.argv[2]); sys.argv = ['x', str(M), str(N)]
with contextlib.redirect_stdout(io.StringIO()): g0 = runpy.run_path('gram_ground_state.py')
Q, ap, am, d = g0['Qap'], g0['ap'], g0['am'], g0['d']
mp.mp.dps = 30
def Phi(t):
    t = abs(mp.mpf(t)); return 2*mp.fsum((2*mp.pi**2*n**4*mp.e**(4.5*t) - 3*mp.pi*n**2*mp.e**(2.5*t))*mp.e**(-mp.pi*n**2*mp.e**(2*t)) for n in range(1, 9))
def Phi1(t):  # -Phi'(t), odd
    t = mp.mpf(t); sg = 1 if t >= 0 else -1
    return -sg*mp.diff(Phi, abs(t)) if t != 0 else mp.mpf(0)
ell = N*d; tc = (np.arange(N)+0.5)*d - ell/2
ph = np.array([float(Phi(t)) for t in tc]); ph1 = np.array([float(Phi1(t)) for t in tc])
sM = M**0.25; ap, am = ap*sM, am/sM
c = ap + am; s = am - ap
QF1 = Q@ph1; k1 = (QF1@s)/(s@s)          # fitted coefficient of s in Qap Phi1 (global value 1/4)
r0 = Q@ph + c/2; r1 = QF1 - k1*s
lam, V = np.linalg.eigh(Q)
def proj(x): return V.T@x
pc, ps, p0, p1, pph, pph1 = map(proj, (c, s, r0, r1, ph, ph1))
Bcc = c@np.linalg.solve(Q, c); Bss = s@np.linalg.solve(Q, s); Bcs = c@np.linalg.solve(Q, s)
q0 = np.sum(p0**2/lam); q1 = np.sum(p1**2/lam)
idc = -2*(c@ph) - 4*(ph@r0) + 4*q0
# s-identity: Qinv s = (Phi1 - Qinv r1)/k1 ; <s,Qinv s> = <s,Phi1>/k1 - <s,Qinv r1>/k1 ; <s,Qinv r1> = (<Qinv r1... use Qinv s = (Phi1 - Qinv r1)/k1:
# <s,Qinv r1> = <Qinv s, r1> = (<Phi1,r1> - <r1,Qinv r1>)/k1
ids = (s@ph1)/k1 - ((ph1@r1) - q1)/k1**2
neg = lam < 0; n_neg = int(neg.sum())
print('M=%d N=%d L=%.3f delta=%.4e | n_-(Qap)=%d lam0/delta=%.4f | k1=%.6f (1/4) | B_cc=%.6f (id %.6f) B_ss=%.6f (id %.6f) B_cs=%.2e detB(c,s)=%.6f' % (M, N, ell/2, d, n_neg, lam[0]/d, k1, Bcc, idc, Bss, ids, Bcs, Bcc*Bss-Bcs**2))
print('  |r0|/|c/2|=%.3e |r1|/|k1 s|=%.3e | <r0,Qinv r0>: neg-mode %.3e  pos-modes %.3e | <r1,Qinv r1>: neg-mode %.3e  pos-modes %.3e' % (np.linalg.norm(r0)/np.linalg.norm(c/2), np.linalg.norm(r1)/np.linalg.norm(k1*s), np.sum(p0[neg]**2/lam[neg]), np.sum(p0[~neg]**2/lam[~neg]), np.sum(p1[neg]**2/lam[neg]), np.sum(p1[~neg]**2/lam[~neg])))
pos = np.where(~neg)[0][:6]
print('  softest positive modes k: lam/delta | c.v  s.v | r0.v  (r0.v)^2/lam | r1.v  (r1.v)^2/lam | Phi.v Phi1.v')
for k in pos:
    print('   %2d  %.3e | %+.2e %+.2e | %+.2e %.2e | %+.2e %.2e | %+.2e %+.2e' % (k, lam[k]/d, pc[k], ps[k], p0[k], p0[k]**2/lam[k], p1[k], p1[k]**2/lam[k], pph[k], pph1[k]))
k = 0
print('   ground %.3e | %+.2e %+.2e | %+.2e %.2e | %+.2e %.2e | %+.2e %+.2e' % (lam[k]/d, pc[k], ps[k], p0[k], p0[k]**2/lam[k], p1[k], p1[k]**2/lam[k], pph[k], pph1[k]))
