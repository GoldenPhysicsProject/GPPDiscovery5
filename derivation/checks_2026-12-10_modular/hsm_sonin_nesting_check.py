"""HOTC-26 check (part B): is H_s(1) = K_1 + i L_1 inside H_s(lam) = K_lam + i L_lam a standard
(hence possibly half-sided modular) inclusion?  Necessary condition: both cyclic in the SAME space,
i.e. the cyclicity defects Sonin_1 = K_1^perp cap L_1^perp and Sonin_lam must coincide.
We test, in an even-Hermite Galerkin basis (Fourier exactly diagonal, F psi_{2k} = (-1)^k psi_{2k}),
for lam^2 = 2, 3, 5:
  * Sonin proxy dimension  d(a) = #{eig(U_a) > 2 - eps},  U_a = 2 - A_a - F A_a F  (A_a = compressed 1_[-a,a])
  * a witness vector w in Sonin_1 (U_1 w ~ 2 w) orthogonal to Sonin_lam, with <w, U_lam w> << 2,
    i.e. w is a direction where H_s(1) fails to be cyclic but H_s(lam) is cyclic.
Truncation robustness: N = 120 and N = 160 even modes.  No zeta zeros are used.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
np.set_printoptions(precision=4, suppress=True)

def even_hermite(x, N):
    # psi_n(x) = (2pi)^{1/4} phi_n(sqrt(2pi) x), phi_n standard Hermite functions; return even n=0,2,..,2N-2
    y = np.sqrt(2*np.pi)*x
    phi_prev = np.pi**-0.25*np.exp(-y**2/2); phi = np.sqrt(2.0)*y*phi_prev
    out = [phi_prev]
    for n in range(1, 2*N-2):
        phi_next = np.sqrt(2.0/(n+1))*y*phi - np.sqrt(n/(n+1))*phi_prev
        phi_prev, phi = phi, phi_next
        if (n+1) % 2 == 0: out.append(phi)
    return (2*np.pi)**0.25*np.array(out)          # N x len(x)

def A_matrix(a, N, nq=900):
    xg, wg = leggauss(nq); x = a*(xg+1)/2; w = a*wg/2
    Psi = even_hermite(x, N)
    return 2*(Psi*w) @ Psi.T                         # <psi_m, 1_[-a,a] psi_n>

for N in [120, 160]:
    Fd = np.diag([(-1)**k for k in range(N)])
    # sanity: A at large a ~ identity on low modes
    A1 = A_matrix(1.0, N)
    U1 = 2*np.eye(N) - A1 - Fd@A1@Fd
    w1, V1 = np.linalg.eigh(U1)
    print(f"=== N={N} even Hermite modes;  check |A_8 - 1| on first 40 modes =",
          np.linalg.norm((A_matrix(8.0, N)-np.eye(N))[:40,:40]))
    for eps in [1e-3, 1e-6]:
        print(f"  eps={eps}: Sonin proxy dim at a=1: {np.sum(w1 > 2-eps)}", end="")
        for l2 in [2, 3, 5]:
            Al = A_matrix(np.sqrt(l2), N); Ul = 2*np.eye(N) - Al - Fd@Al@Fd
            print(f" | a=sqrt{l2}: {np.sum(np.linalg.eigvalsh(Ul) > 2-eps)}", end="")
        print()
    for l2 in [2, 3, 5]:
        Al = A_matrix(np.sqrt(l2), N); Ul = 2*np.eye(N) - Al - Fd@Al@Fd
        wl, Vl = np.linalg.eigh(Ul)
        S1 = V1[:, w1 > 2-1e-6]; Sl = Vl[:, wl > 2-1e-6]
        # component of Sonin_1 orthogonal to Sonin_lam
        Pr = S1 - Sl @ (Sl.T @ S1)
        u, s, vt = np.linalg.svd(Pr, full_matrices=False)
        wv = S1 @ vt[0]; wv /= np.linalg.norm(wv)
        print(f"  lam^2={l2}: #eig(A)>1/2 at a=1,lam (truncation-dependent, not Landau): {np.sum(np.linalg.eigvalsh(A1)>.5)},{np.sum(np.linalg.eigvalsh(Al)>.5)};"
              f"  witness: <w,U_1 w>={wv@U1@wv:.8f}  <w,U_lam w>={wv@Ul@wv:.4f}  overlap with Sonin_lam={np.linalg.norm(Sl.T@wv):.2e}")
    # nesting sanity: Sonin_lam (approx) lies inside Sonin_1 (approx)
    Al = A_matrix(np.sqrt(5), N); Ul = 2*np.eye(N) - Al - Fd@Al@Fd
    wl, Vl = np.linalg.eigh(Ul); Sl = Vl[:, wl > 2-1e-6]
    print(f"  nesting: max <v,U_1 v> deficit over Sonin_sqrt5 basis: {np.max(2-np.diag(Sl.T@U1@Sl)):.2e}  (Sonin_lam subset Sonin_1)")
