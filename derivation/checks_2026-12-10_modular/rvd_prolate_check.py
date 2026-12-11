"""HOTC-25 check: Rieffel-van Daele modular data of the time/band-limiting pair.
Tests ONE derivation step: for H_s = K + iL (K = time-limited, L = band-limited real even
vectors), the Tomita operator S (S(h1+ih2)=h1-ih2, h1,h2 in H_s) has
  Delta = (2-R)/R,  R = P+Q (acting on real and imaginary parts),
  per prolate block Delta in {tan^2(theta/2), cot^2(theta/2)}, cos(theta)=sqrt(eig(PQP)),
  J = S Delta^{-1/2} = sgn(P-Q) (+) -sgn(P-Q)  (i.e. sgn(P-Q) o complex conjugation),
  T = 1-P-Q satisfies J T J = -T, T<=0 on H_s, T>=0 on H_s',
  P+Q = 2 n_F(log Delta) (Fermi-Dirac at modular temperature 1).
Also: p-adic toy (Z/p^2): time- and band-limiting to the subgroup commute, PQ = |1_sub><1_sub|.
No zeta zeros used anywhere. Finite-dimensional discrete model (DFT on Z_M, even vectors).
"""
import numpy as np
from scipy.linalg import sqrtm, polar, eigh
np.set_printoptions(precision=6, suppress=True)
rng = np.random.default_rng(0)

def proj(B):
    Q_, _ = np.linalg.qr(B); return Q_ @ Q_.T

def tomita_check(PK, PL, label):
    N = PK.shape[0]
    wK, vK = eigh(PK); Kb = vK[:, wK > 0.5]
    wL, vL = eigh(PL); Lb = vL[:, wL > 0.5]
    m = Kb.shape[1] + Lb.shape[1]
    assert m == N, (Kb.shape, Lb.shape, N)
    Z = np.zeros
    B  = np.block([[Kb, Z((N, Lb.shape[1]))], [Z((N, Kb.shape[1])), Lb]])   # H_s in R^{2N}=(Re,Im)
    iB = np.block([[Z((N, Kb.shape[1])), -Lb], [Kb, Z((N, Lb.shape[1]))]])  # i*H_s
    M = np.hstack([B, iB])
    S = M @ np.diag(np.r_[np.ones(m), -np.ones(m)]) @ np.linalg.inv(M)
    Delta = S.T @ S
    R = np.block([[PK + PL, Z((N, N))], [Z((N, N)), PK + PL]])
    Dpred = (2*np.eye(2*N) - R) @ np.linalg.inv(R)
    J = S @ np.real(sqrtm(np.linalg.inv(Delta)))
    w, V = eigh(PK - PL); sg = V @ np.diag(np.sign(w)) @ V.T
    Jpred = np.block([[sg, Z((N, N))], [Z((N, N)), -sg]])
    T = np.eye(N) - PK - PL; T2 = np.block([[T, Z((N, N))], [Z((N, N)), T]])
    # principal angles between K and L
    c = np.sqrt(np.clip(np.linalg.svd(Kb.T @ Lb, compute_uv=False)**2, 0, 1))
    k = len(c); pred = np.sort(np.r_[np.repeat((1-c)/(1+c),2), np.repeat((1+c)/(1-c),2), np.ones(2*N-4*k)])  # each block doubled (Re/Im); non-generic dims have Delta=1
    got = np.sort(np.linalg.eigvalsh((Delta+Delta.T)/2))
    PHs = proj(B); PHsp = proj(np.block([[np.eye(N)-PL, Z((N,N))],[Z((N,N)), np.eye(N)-PK]]))
    nF = lambda X: np.linalg.inv(np.eye(X.shape[0]) + X)   # n_F(log D) = 1/(1+D)
    print(f"--- {label}: N={N}, dimK={Kb.shape[1]}, dimL={Lb.shape[1]}")
    print(" |Delta-(2-R)/R|/|Delta|      =", np.linalg.norm(Delta-Dpred)/np.linalg.norm(Delta))
    print(" spectrum vs tan^2,cot^2(th/2) rel err =", np.max(np.abs(np.log(got)-np.log(pred))))
    print(" |J - sgn(P-Q)(+)-sgn(P-Q)|    =", np.linalg.norm(J-Jpred))
    print(" |J T J + T|                    =", np.linalg.norm(J@T2@J + T2))
    print(" max eig of T on H_s (<=0)      =", np.max(np.linalg.eigvalsh(PHs@T2@PHs + 10*(np.eye(2*N)-PHs))) if False else np.max(np.linalg.eigvalsh(B.T@T2@B)))
    Bp = np.block([[ (np.eye(N)-PL)@np.eye(N), Z((N,N))],[Z((N,N)), (np.eye(N)-PK)]])
    print(" min eig of T on H_s' (>=0)     =", np.min(np.linalg.eigvalsh(Bp.T@T2@Bp)))
    print(" |R - 2 n_F(log Delta)|         =", np.linalg.norm(R - 2*nF(Delta)))
    return c

# 1) random generic pair in R^N
N = 10; K0 = rng.standard_normal((N, 4)); L0 = rng.standard_normal((N, 6))
tomita_check(proj(K0), proj(L0), "random generic pair")

# 2) discrete prolate pair: even vectors on Z_M, window |x|<=a, DFT band |k|<=b
M = 64
xs = np.arange(M); dist = np.minimum(xs, M - xs)
F = np.exp(2j*np.pi*np.outer(xs, xs)/M)/np.sqrt(M)
# orthonormal basis of even vectors (real)
E = []
for d in range(M//2 + 1):
    v = np.zeros(M); v[d] = 1; v[(M-d) % M] = 1; E.append(v/np.linalg.norm(v))
E = np.array(E).T                      # M x (M/2+1)
Fe = np.real(E.T @ F @ E)              # DFT on even vectors: real symmetric orthogonal involution
print("DFT on even vectors: |F^2-1| =", np.linalg.norm(Fe@Fe-np.eye(Fe.shape[0])), " |F-F^T| =", np.linalg.norm(Fe-Fe.T))
n = Fe.shape[0]
for a in [7, 10, 16]:
    win = np.array([1.0 if d <= a else 0.0 for d in range(M//2+1)])
    PK = np.diag(win); PL = Fe @ PK @ Fe
    dimK = int(win.sum()); 
    # need dimK + dimL = n for a finite model with no Sonin part: choose band so that sum = n
    b = n - dimK - 1
    winb = np.array([1.0 if d <= b else 0.0 for d in range(M//2+1)])
    PL = Fe @ np.diag(winb) @ Fe
    # finite cyclic groups have NO Benedicks uncertainty principle: exactly time+band limited vectors exist
    wK_, vK_ = eigh(PK); wL_, vL_ = eigh(PL)
    cc = np.linalg.svd(vK_[:, wK_>0.5].T @ vL_[:, wL_>0.5], compute_uv=False)
    print(f"  Z_{M} even, a={a}, b={b}: dim(K cap L) = {int(np.sum(cc>1-1e-9))}  -> pair NOT standard (like the p-adic case); RvD needs K cap L = 0")

# 3) p-adic toy: Z/p^2, subgroup pZ/p^2 (self-dual: annihilator = itself)
for p in [2, 3, 5]:
    Mq = p*p; x = np.arange(Mq)
    Fp = np.exp(2j*np.pi*np.outer(x, x)/Mq)/np.sqrt(Mq)
    ind = (x % p == 0).astype(float)
    P = np.diag(ind); Q = Fp @ P @ Fp.conj().T
    v = ind/np.linalg.norm(ind)
    print(f"p={p}: |[P,Q]| =", np.linalg.norm(P@Q-Q@P), " |PQ - |1><1|| =", np.linalg.norm(P@Q - np.outer(v, v)),
          " F(1_sub)=1_sub:", np.allclose(Fp@ind, ind))

# 4) continuous archimedean prolate blocks (lambda = 1): chi_n of the finite Fourier transform on [-1,1]
#    (kernel e^{2 pi i x y}, even functions), via Gauss-Legendre. Block n: cos(theta_n)=|chi_n|,
#    Delta_n = tan^2(theta_n/2) = (1-|chi_n|)/(1+|chi_n|) = delta_n/(2-delta_n), delta_n = 1-|chi_n| (ACL).
from numpy.polynomial.legendre import leggauss
from math import factorial, pi, sqrt, exp
lam = 1.0
xg, wg = leggauss(240); xg = lam*xg; wg = lam*wg
Kc = np.cos(2*pi*np.outer(xg, xg))           # even part of e^{2 pi i x y}
A = np.sqrt(wg)[:, None]*Kc*np.sqrt(wg)[None, :]
ev = np.sort(np.abs(np.linalg.eigvalsh((A+A.T)/2)))[::-1]
# even-function eigenvalues |chi_n| for n = 0,2,4,... are the eigenvalues of the cosine kernel
print("--- continuous prolate blocks, lambda=1 (n even):")
for j, n in enumerate([0, 2, 4, 6]):
    chi = ev[j]; d = 1-chi
    fuchs = 2*sqrt(pi)*8**n*(2*pi)**(n+0.5)/factorial(n)*lam**(2*n+1)*exp(-4*pi*lam**2)
    print(f"  n={n}: |chi|={chi:.15f}  delta={d:.4e}  Fuchs(leading)={fuchs:.4e}  Delta_n=tan^2(th/2)={d/(2-d):.4e}  log Delta_n={np.log(d/(2-d)):.4f}")
