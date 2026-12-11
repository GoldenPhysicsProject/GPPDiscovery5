"""Run 4 (lower bound) check: high-precision Weil form QW_lam on the window [1/lam, lam] at lam^2 = 2, 3, 5,
in the Fourier basis e_n(y) = e^{i pi n y / L}/sqrt(2L) on y = log u in [-L, L], L = log lam (ACL eqs (6)-(8)).
Exact pieces: W02 and W_p in closed form; W_R via regularized one-dimensional integrals R_k(omega) (mpmath quad).
Outputs per sector: lowest eigenvalues eps_lam(j); prolate delta_n(lam) = 1 - |chi_n| (ACL App. A, Legendre/Bouwkamp,
mpmath); ratios eps_lam(j)/delta_{4j} (even) and the ACL-Prop-8.18-type Schur data: QW on the orthogonal complement
of (minuscule eigenvectors + pole direction), and the pole-direction Schur complement.
Tests ONE derivation step: whether eps_lam(j)/delta_{4j}(lam) stays bounded below at these lam (ACL Hyp 3.4 shape).
No zeta zeros are used.
"""
import mpmath as mp, sys
from sympy import primerange
mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 50
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24

def QW_matrix(lam2):
    lam = mp.sqrt(lam2); L = mp.log(lam); twoL = 2*L
    om = lambda n: mp.pi*n/L
    def E(k, z):
        e = mp.exp(twoL*z)
        return (e-1)/z if k == 0 else e*(twoL/z - 1/z**2) + 1/z**2
    K = lambda x: mp.exp(x/2)/(2*mp.sinh(x))
    Rc = {}
    def R(k, w):
        if (k, w) not in Rc:
            if k == 0:
                f = lambda x: (mp.exp(1j*om(w)*x) - mp.exp(-x/2))*K(x) if x > 0 else (1j*om(w)+mp.mpf(1)/2)/2
            else:
                f = lambda x: x*mp.exp(1j*om(w)*x)*K(x) if x > 0 else mp.mpf(1)/2
            Rc[(k, w)] = mp.quad(f, mp.linspace(0, twoL, 8))
        return Rc[(k, w)]
    pp = []
    for p in primerange(2, int(lam2)+1):
        m = 1
        while m*mp.log(p) <= twoL + mp.mpf(10)**(-30):
            pp.append((mp.log(p)*mp.power(p, -mp.mpf(m)/2), m*mp.log(p))); m += 1
    cst = mp.log(4*mp.pi) + mp.euler + mp.log(mp.tanh(L))
    idx = list(range(-N, N+1)); Q = mp.matrix(len(idx), len(idx))
    for a, m in enumerate(idx):
        for b, n in enumerate(idx):
            if m == n:
                Fp = [(1, 0, n), (-1/twoL, 1, n)]; Fm = [(1, 0, -n), (-1/twoL, 1, -n)]
            else:
                s = (-1)**((n-m) % 2)/(2j*mp.pi*(n-m))
                Fp = [(s, 0, m), (-s, 0, n)]; Fm = [(s, 0, -n), (-s, 0, -m)]
            F0 = 1 if m == n else 0
            W02 = sum(c*(E(k, 1j*om(w)+mp.mpf(1)/2) + E(k, 1j*om(w)-mp.mpf(1)/2)) for c, k, w in Fp+Fm)
            WR = cst*F0 + sum(c*R(k, w) for c, k, w in Fp+Fm)
            ev = lambda Fl, x: sum(c*x**k*mp.exp(1j*om(w)*x) for c, k, w in Fl)
            Wp = sum(c*(ev(Fp, x) + ev(Fm, x)) for c, x in pp)
            Q[a, b] = W02 - WR - Wp
    return Q, idx, L

def sector(Q, idx, parity):
    n0 = len(idx); c = idx.index(0)
    cols = []
    if parity == 'ev':
        v = mp.matrix(n0, 1); v[c] = 1; cols.append(v)
    for k in range(1, N+1):
        v = mp.matrix(n0, 1)
        if parity == 'ev': v[idx.index(k)] = 1/mp.sqrt(2); v[idx.index(-k)] = 1/mp.sqrt(2)
        else: v[idx.index(k)] = -1j/mp.sqrt(2); v[idx.index(-k)] = 1j/mp.sqrt(2)
        cols.append(v)
    B = mp.matrix(n0, len(cols))
    for j, v in enumerate(cols):
        for i in range(n0): B[i, j] = v[i]
    S = B.H*Q*B
    M = mp.matrix(S.rows, S.cols)
    for i in range(S.rows):
        for j in range(S.cols): M[i, j] = mp.re((S[i, j]+mp.conj(S[j, i]))/2)
    return M, B

def prolate_delta(lam2, nmax=12):
    lam = mp.sqrt(lam2); g = 2*mp.pi*lam2; Kmax = int(2*g) + 80
    ks = list(range(0, Kmax+1, 2)); A = mp.matrix(len(ks), len(ks))
    for i, k in enumerate(ks):
        A[i, i] = k*(k+1) + g**2*(2*k*k+2*k-1)/((2*k-1)*(2*k+3))
        if i+1 < len(ks):
            A[i, i+1] = A[i+1, i] = g**2*(k+1)*(k+2)/((2*k+3)*mp.sqrt((2*k+1)*(2*k+5)))
    ev, V = mp.eigsy(A)
    order = sorted(range(len(ks)), key=lambda i: ev[i])
    Pb0 = [mp.sqrt((2*k+1)/mp.mpf(2))*(-1)**(k//2)*mp.fac2(k-1)/mp.fac2(k) if k > 0 else 1/mp.sqrt(2) for k in ks]
    out = {}
    for r, i in enumerate(order[:nmax//2+1]):
        n = 2*r; d = [V[j, i] for j in range(len(ks))]
        phi0 = sum(d[j]*Pb0[j] for j in range(len(ks)))
        chi = lam*mp.sqrt(2)*d[0]/phi0
        out[n] = 1 - abs(chi)
    return out

for lam2 in [int(a) for a in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['2', '3', '5'])]:
    Q, idx, L = QW_matrix(lam2)
    dl = prolate_delta(lam2)
    print(f"=== lam^2={lam2}  N={N} (basis size {2*N+1})  dps={mp.mp.dps}")
    print("  prolate delta_n:", {n: mp.nstr(v, 5) for n, v in dl.items()})
    for par in ['ev', 'odd']:
        M, B = sector(Q, idx, par)
        ev, V = mp.eigsy(M)
        evs = sorted([ev[i] for i in range(len(ev))])
        print(f"  [{par}] lowest QW eigenvalues:", [mp.nstr(x, 6) for x in evs[:6]])
        if par == 'ev':
            print("  [ev] eps(j)/delta_{4j}:", [mp.nstr(evs[j-1]/dl[4*j], 5) for j in (1, 2, 3) if 4*j in dl])
        else:
            print("  [odd] eps(j)/delta_{4j+2}:", [mp.nstr(evs[j-1]/dl[4*j+2], 5) for j in (1, 2) if 4*j+2 in dl])
        # pole direction rho = 2cosh(y/2) (ev) / 2sinh(y/2) (odd), projected on the sector basis
        f = (lambda y: 2*mp.cosh(y/2)) if par == 'ev' else (lambda y: 2*mp.sinh(y/2))
        coef = mp.matrix(M.rows, 1)
        for j in range(M.rows):
            col = [B[i, j] for i in range(B.rows)]
            g = lambda y: sum(mp.conj(col[i])*mp.exp(1j*mp.pi*idx[i]*y/L) for i in range(len(idx)))/mp.sqrt(2*L)
            coef[j] = mp.re(mp.quad(lambda y: f(y)*g(y), [-L, 0, L]))
        nr = (coef.T*coef)[0]; qr = (coef.T*M*coef)[0]
        print(f"  [{par}] pole direction (truncated): Q(rho,rho)={mp.nstr(qr,6)}  |rho|^2={mp.nstr(nr,6)}  Rayleigh={mp.nstr(qr/nr,5)}")
        # conditioned minimum: remove eigen-directions below 1e-3 (minuscule) and the pole direction
        order = sorted(range(len(ev)), key=lambda i: ev[i])
        mins = [i for i in order if ev[i] < mp.mpf('1e-3')]
        cols = [V[:, i] for i in mins] + [coef/mp.sqrt(nr)]
        # orthonormalize and project
        Qm = mp.matrix(M.rows, len(cols))
        for j, c in enumerate(cols):
            for i in range(M.rows): Qm[i, j] = c[i]
        Qo, _ = mp.qr(Qm)
        Pc = mp.eye(M.rows) - Qo[:, :len(cols)]*Qo[:, :len(cols)].T
        evc = sorted(mp.eigsy(Pc*M*Pc)[0])
        nz = [x for x in evc if abs(x) > mp.mpf('1e-20')]
        print(f"  [{par}] #minuscule(<1e-3)={len(mins)}; min QW on complement of minuscule+pole = {mp.nstr(min(nz),6)}  (ACL mu ~ 2/lam = {mp.nstr(2/mp.sqrt(lam2),4)})")
        # Schur complement of the pole direction against the rest of the sector
        Mi = mp.inverse(M)
        print(f"  [{par}] pole Schur complement 1/<rho,Q^-1 rho> * |rho|^2 = {mp.nstr(nr/((coef.T*Mi*coef)[0]),6)}")
