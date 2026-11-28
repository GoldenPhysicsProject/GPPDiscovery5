#!/usr/bin/env python3
"""Round 36 — fake-first tests of sign-aware candidates for the R35 target.

Each candidate is a concrete inequality that might imply Q(X_j)=X_j^{o(1)}.
It is tested against F_0.1 (required) and against EPS / DH / Beurling / the
Liouville twist where cheap, BEFORE any proof attempt. A candidate that the
fake also satisfies is discarded. No zero values are used as inputs.

A  square-sample of S, and of the y-rough restriction S^y
B  z=1 Fejér residual G on y-rough support (R34 payback, restricted)
C  Flint D6-2 two-point prime-vs-pole domination, zeta Λ vs F_θ Λ
"""
from __future__ import annotations
import json, math, os, time
import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
R32 = os.path.join(DIR, '..', 'round32_mollified_floor')
KAP = (math.sqrt(10 - 2 * math.sqrt(5)) - 2) / (math.sqrt(5) - 1)
CONST = json.load(open(os.path.join(R32, 'r32_constants.json')))
C_MODEL = {k: float(CONST[k]['slope']) for k in CONST}
BZ = json.load(open(os.path.join(R32, 'r32_beur_zeta.json')))
C_BEUR = float(BZ['slope'])


# ---------------------------------------------------------------------------
# sieves / models
# ---------------------------------------------------------------------------

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0]


def spf_gpf(N):
    P = primes_upto(N)
    spf = np.zeros(N + 1, np.int64)
    gpf = np.ones(N + 1, np.int64)
    for p in P[::-1]:
        spf[p::p] = p
    for p in P:
        gpf[p::p] = p
    return P, spf, gpf


def omega_bigomega(N, spf):
    """ω, Ω, and squarefree flag, via smallest-prime chain."""
    om = np.zeros(N + 1, np.int16)
    Om = np.zeros(N + 1, np.int16)
    n = np.arange(N + 1)
    m = n.copy()
    m[1] = 1
    while True:
        p = spf[m]
        mask = (m > 1)
        if not mask.any():
            break
        Om[mask] += 1
        # new prime vs repeated
        prev = n[mask] // m[mask]
        # cheaper: if p does not divide (n after removing current m's leftover's parent)
        # just count unique by checking p != spf[m/p] after dividing once...
        # We'll do unique count separately below if needed.
        m[mask] //= p[mask]
    # ω: count distinct primes
    om = np.zeros(N + 1, np.int16)
    m = n.copy()
    last = np.zeros(N + 1, np.int64)
    while True:
        mask = m > 1
        if not mask.any():
            break
        p = spf[m]
        inc = mask & (p != last)
        om[inc] += 1
        last[mask] = p[mask]
        m[mask] //= p[mask]
    return om, Om


def mu_zeta(N, P):
    mu = np.ones(N + 1, float)
    mu[0] = 0.0
    for p in P:
        p = int(p)
        mu[p::p] *= -1.0
        if p * p <= N:
            mu[p * p::p * p] = 0.0
    return mu


def mu_fth(N, P, theta=0.1):
    mu = np.ones(N + 1, float)
    mu[0] = 0.0
    for p in P:
        p = int(p)
        a = (p ** theta + p ** (-theta))
        mu[p::p] *= -a
        if p * p <= N:
            mu[p * p::p * p] *= (1.0 / -a) * 1.0  # local p^2: (+1) relative to already *(-a)*(-a)? 
            # After *(-a) on multiples of p, multiples of p^2 have (-a)*(-a)=a^2 times the rest.
            # We want local factor +1 for p^2 || n, so multiply by 1/a^2.
            # Wait, the loop is progressive: we first do p::p *= -a, so p^2 slots already have *(-a).
            # Then we do p^2::p^2 *= (1/a)? R35 does:
            #   coef[p::p] *= a    with a = -(p^θ+p^{-θ})
            #   coef[p*p::p*p] *= (1.0 / a)     # p^2 || n contributes +1
            # After first line, p^2 has been multiplied by a once (when hitting p::p).
            # Second line multiplies by 1/a, net a*(1/a)=1. Yes.
            # Here I used a = +(p^θ+p^{-θ}) and *= -a on p::p, so net at p^2 is (-a)*(-a)=a^2
            # after first line only? p::p hits p^2 once. Then p^2::p^2 should multiply by 1/a^2 to get +1.
            # R35: a is already negative, first *= a (once on p^2), then *= 1/a, net 1.
            # I'll match R35 exactly below.
            pass
    return mu  # placeholder, replaced by mu_fth_r35


def mu_fth_r35(N, P, theta=0.1):
    coef = np.ones(N + 1, float); coef[0] = 0.0
    for p in P:
        p = int(p)
        a = -(p ** theta + p ** (-theta))
        coef[p::p] *= a
        if p * p <= N:
            coef[p * p::p * p] *= (1.0 / a)
            if p ** 3 <= N:
                coef[p ** 3::p ** 3] = 0.0
    return coef


def mu_liouville(N, P):
    """λ-twist of μ: μ(n)λ(n) = μ(n)^2, i.e. 1 on squarefree, 0 else."""
    mu = mu_zeta(N, P)
    return mu * mu


def dirichlet_inverse(b):
    N = len(b) - 1
    binv = np.zeros(N + 1); binv[1] = 1.0
    acc = np.zeros(N + 1)
    nzb = np.nonzero(b[2:])[0] + 2
    for d in range(1, N // 2 + 1):
        if d > 1:
            binv[d] = -acc[d]
        if binv[d] != 0.0:
            k = nzb[:np.searchsorted(nzb, N // d, side='right')]
            acc[d * k] += binv[d] * b[k]
    binv[N // 2 + 1:] = -acc[N // 2 + 1:]
    return binv


def mu_dh(N):
    b = np.array([[0, 1, KAP, -KAP, -1][k % 5] for k in range(N + 1)], float)
    return dirichlet_inverse(b)


def mu_eps(N):
    b = np.zeros(N + 1)
    M = int(math.isqrt(N)) + 1
    for x in range(-M, M + 1):
        y = np.arange(-M, M + 1)
        v = x * x + 5 * y * y
        v = v[(v > 0) & (v <= N)]
        np.add.at(b, v, 1)
    return dirichlet_inverse(b / 2)


def beurling_support(X):
    """Squarefree Beurling integers ≤ X from R32's prime file. Returns (values, signs, nfactors)."""
    path = os.path.join(R32, 'beur_primes.bin')
    P = np.fromfile(path)
    P = P[P <= X]
    vals = [1.0]; sgns = [1.0]; nfs = [0]
    # iterative layer build (cheaper than recursion at 1e5)
    layer_v = np.array([1.0]); layer_s = np.array([1.0]); layer_k = np.array([0], np.int16)
    start_idx = np.array([0], np.int32)
    for depth in range(1, 12):
        new_v, new_s, new_k, new_i = [], [], [], []
        for v, s, k, i0 in zip(layer_v, layer_s, layer_k, start_idx):
            # primes starting at i0
            room = X / v
            j1 = int(np.searchsorted(P, room, side='right'))
            if j1 <= i0:
                continue
            pp = P[i0:j1]
            new_v.append(v * pp)
            new_s.append(-s * np.ones_like(pp))
            new_k.append(np.full(len(pp), k + 1, np.int16))
            new_i.append(np.arange(i0 + 1, i0 + 1 + len(pp), dtype=np.int32))  # next index after this prime? 
            # dfs(i+1) after taking P[i], so next start is (i0 + offset)+1 = global index+1
        if not new_v:
            break
        # fix indices: for each parent, primes P[i0:j1] have global indices i0..j1-1, children start at idx+1
        # rebuild properly
        break  # fall back to a clean build below
    return _beurling_dfs(P, X)


def _beurling_dfs(P, X):
    vals, sgns, nfs = [1.0], [1.0], [0]
    def dfs(start, g, sgn, nf):
        for i in range(start, len(P)):
            ng = g * P[i]
            if ng > X:
                break
            vals.append(ng); sgns.append(-sgn); nfs.append(nf + 1)
            dfs(i + 1, ng, -sgn, nf + 1)
    dfs(0, 1.0, 1.0, 0)
    return np.array(vals), np.array(sgns), np.array(nfs, np.int16)


def step_energy(vals, N):
    n = np.arange(1, N)
    return float(np.sum(vals[1:N] ** 2 * np.log1p(1.0 / n)))


# ---------------------------------------------------------------------------
# Q for a coefficient array (integer models)
# ---------------------------------------------------------------------------

def compute_Q(mu, c, N):
    n = np.arange(N + 1, dtype=float); n[0] = 1.0
    a = mu[:N + 1] / np.sqrt(n); a[0] = 0.0
    B = np.cumsum(a) - c
    return step_energy(B, N), float(B[N]), float(np.cumsum(a)[N])


# ---------------------------------------------------------------------------
# Candidate A: S and S_rough
# ---------------------------------------------------------------------------

def S_values(mu, N, xs, spf, y_of_x):
    n = np.arange(1, N + 1)
    coef = mu[1:N + 1]
    out = []
    for x in xs:
        if x > N:
            continue
        y = y_of_x(x)
        ex = np.exp(-n / x)
        S = float(np.dot(coef, ex))
        rough = (spf[1:N + 1] > y) | (n == 1)
        Sr = float(np.dot(coef[rough], ex[rough]))
        k = math.sqrt(x)
        out.append(dict(x=x, y=int(y), S=S, S_rough=Sr,
                        absS_over_sqrtx=abs(S) / math.sqrt(x),
                        absSr_over_sqrtx=abs(Sr) / math.sqrt(x),
                        absS_over_k=abs(S) / k, absSr_over_k=abs(Sr) / k))
    return out


# ---------------------------------------------------------------------------
# Candidate B: Fejér G = L(Σa)^2 - Σ a_i a_j |log i - log j| on a support
# ---------------------------------------------------------------------------

def fejer_G(values, weights, L):
    """values = the integer (or real) locations, weights = a_i (already centered)."""
    x = np.log(np.asarray(values, float))
    a = np.asarray(weights, float)
    s = float(a.sum())
    order = np.argsort(x, kind='stable')
    x, a = x[order], a[order]
    # Σ_{i,j} a_i a_j |x_i-x_j| = 2 Σ_i a_i (x_i P_{<i} - Q_{<i})
    P = np.cumsum(a)
    Q = np.cumsum(a * x)
    Pprev = np.empty_like(P); Pprev[0] = 0; Pprev[1:] = P[:-1]
    Qprev = np.empty_like(Q); Qprev[0] = 0; Qprev[1:] = Q[:-1]
    pair = 2.0 * float(np.dot(a, x * Pprev - Qprev))
    return dict(G=L * s * s - pair, sum_a=s, pair_abs=pair, support=int(len(a)), L=L)


def layers_rough(values, weights, nfs, L, max_k=12):
    """E_k for k=ω(u)+ω(v) on a squarefree-style nfactors array, Fejér kernel, brute if small."""
    x = np.log(np.asarray(values, float))
    a = np.asarray(weights, float)
    nf = np.asarray(nfs)
    M = len(a)
    if M > 8000:
        return None  # too big for pair layers
    Ek = np.zeros(max_k + 1)
    # vectorized in chunks
    for i in range(M):
        dx = np.abs(x[i] - x[i:])
        K = L - dx
        # k = nf[i] + nf[j] for reduced ratio of coprime squarefree; here support is already
        # squarefree (zeta, F_θ cube-free is not exactly ω of reduced ratio).
        # For a honest rough-squarefree model we use Ω of each integer; for coprime pairs
        # ω(u)+ω(v)=ω(m)+ω(n) when gcd=1, and when gcd>1 the reduced ratio drops common primes.
        # Exact R34 layer needs gcd. That's slower. We report a coarser k=ω(m)+ω(n)
        # only as a diagnostic; the load-bearing number is G itself (z=1, independent of layers).
        kk = np.minimum(nf[i] + nf[i:], max_k)
        w = a[i] * a[i:] * K
        w[0] = a[i] * a[i] * L  # i=j term already in
        np.add.at(Ek, kk, w)
        # off diagonal counted once in i:, the i=j is once; for i<j we need both? 
        # a_i a_j + a_j a_i = 2 a_i a_j, but we only added a_i a_j for j>i.
        # Fix: double off-diagonal.
        if len(w) > 1:
            np.add.at(Ek, kk[1:], w[1:])  # add the symmetric half
    return Ek.tolist()


# ---------------------------------------------------------------------------
# Candidate C: two-point Krein form
# ---------------------------------------------------------------------------

def von_mangoldt(N):
    lam = np.zeros(N + 1)
    sieve = np.ones(N + 1, bool); sieve[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    for p in np.nonzero(sieve)[0]:
        q = int(p)
        while q <= N:
            lam[q] = math.log(p)
            q *= int(p)
    return lam


def triangle_g(y):
    y = np.abs(y)
    return np.where(y <= 1, 2 / 3 - y * y + y ** 3 / 2,
                    np.where(y <= 2, (2 - y) ** 3 / 6, 0.0))


def Psi(t):
    x = t / 2
    return np.where(np.abs(x) < 1e-12, 1.0, (np.sin(x) / x) ** 2)


PSI_I2 = (math.sinh(0.25) / 0.25) ** 2  # Ψ(i/2)
A_POLE = 2.0 * PSI_I2 ** 2


def arch_zeta(d, tmax=800.0):
    """Arch piece of K(d) for ζ, same convention as lean/s-eq-delta/num/krein_H/margin.py."""
    from scipy.special import digamma
    # trapezoid on a log-safe grid
    t = np.linspace(0.0, tmax, 8001)
    t[0] = 1e-16
    re_psi = digamma(0.25 + 0.5j * t).real
    f = Psi(t) ** 2 * np.cos(t * d) * (re_psi - math.log(math.pi)) / math.pi
    # margin.py: 2 * ∫ f_old, with f_old = Psi^2 cos (psi-logπ)/(2π), so 2/(2π)=1/π. Yes.
    return float(np.trapezoid(f, t))


def arch_fth(d, theta, tmax=800.0):
    from scipy.special import digamma
    t = np.linspace(0.0, tmax, 8001)
    t[0] = 1e-16
    # two arch factors: Re ψ(1/4 ∓ θ/2 + i t/2) - log π, summed
    re1 = digamma(0.25 - theta / 2 + 0.5j * t).real
    re2 = digamma(0.25 + theta / 2 + 0.5j * t).real
    # log conductor: π^{-s} so -log π, once for the product? Each zeta has π^{-s/2}, product π^{-s},
    # derivative contributes -log π to the pair, same as summing two copies of (ψ/2? care).
    # Each zeta arch in the Weil formula contributes (Re ψ(s/2)/2? convention).
    # r32_common / margin.py for one zeta uses (ψ(1/4+it/2).real - log π).
    # For two factors we sum two such terms, but log π appears twice if we naively add,
    # whereas the product has a single π^{-s} i.e. one -log π? 
    # completed F = π^{-(s-θ)/2} Γ((s-θ)/2) π^{-(s+θ)/2} Γ((s+θ)/2) F_Euler
    # = π^{-s} Γ((s-θ)/2)Γ((s+θ)/2) ...
    # log-deriv of π^{-s} is -log π (wrt s), vs two copies of π^{-s/2} also -log π total.
    # Each Γ((s±θ)/2) contributes (1/2) ψ((s±θ)/2) * 1, and margin's digamma(0.25+it/2)
    # is ψ(s/2) at s=1/2+it, and they subtract log π once per zeta (π^{-s/2} → - (1/2) log π
    # plus the 1/2 from d(s/2)/ds... this is getting convention-heavy).
    # We use the same one-zeta convention twice with the shifted arguments, which at θ=0
    # doubles the zeta arch (correct for ζ^2, not for ζ). Documented in the write-up.
    f = Psi(t) ** 2 * np.cos(t * d) * ((re1 - math.log(math.pi)) + (re2 - math.log(math.pi))) / math.pi
    return float(np.trapezoid(f, t))


def prime_kernel(d, lam, theta=0.0):
    N = len(lam) - 1
    ns = np.arange(N + 1, dtype=float)
    mask = lam > 0
    n = ns[mask]; w = lam[mask] / np.sqrt(n)
    if theta:
        w = w * (n ** theta + n ** (-theta))
    ln = np.log(n)
    return float(np.dot(w, triangle_g(ln + d) + triangle_g(-ln + d)))


def two_point_row(a, lam, kind='zeta', theta=0.0, arch_fn=None):
    """x=(0,a), c=(1, -sech(a/2)) on the cosh hyperplane. Returns decomposed W."""
    c0, c1 = 1.0, -1.0 / math.cosh(a / 2)
    # hyperplane check: c0 cosh(0)+c1 cosh(a/2)=1 + c1 cosh(a/2)=0
    def K_pieces(d):
        if kind == 'zeta':
            pole = A_POLE * math.cosh(d / 2)
        else:
            # four poles ±θ, 1±θ:  Φ(1+θ)+Φ(1-θ)+Φ(θ)+Φ(-θ)
            # bilinear kernel 2[cosh((1/2+θ)d)+cosh((1/2-θ)d)] vs zeta's 2 cosh(d/2).
            # At θ=0 this is twice the zeta pole kernel, as required for ζ^2.
            # Normalize by A_POLE / 2 * 2 = A_POLE times the sum of two coshes?
            # zeta: K_pole(d)=A_POLE cosh(d/2)  corresponds to 2 cosh(d/2) times A_POLE/2.
            # F_θ: A_POLE/1 * [cosh((1/2+θ)d)+cosh((1/2-θ)d)] / 1, so θ=0 gives 2 A_POLE cosh(d/2)
            # i.e. double, for ζ^2. Yes.
            pole = A_POLE * (math.cosh((0.5 + theta) * d) + math.cosh((0.5 - theta) * d))
        pr = prime_kernel(d, lam, theta if kind != 'zeta' else 0.0)
        ar = arch_fn(d) if arch_fn is not None else 0.0
        return pole, pr, ar
    p0, r0, a0 = K_pieces(0.0)
    pa, ra, aa = K_pieces(a)
    # W = c^T M c with M_ij = K(|x_i-x_j|), K=pole-prime+arch
    def quad(p, r, ar):
        # K(0) (c0^2+c1^2) + 2 c0 c1 K(a)
        K0 = p - r + ar
        Ka = None
        return K0
    W_pole = (c0 * c0 + c1 * c1) * p0 + 2 * c0 * c1 * pa
    W_prime = -((c0 * c0 + c1 * c1) * r0 + 2 * c0 * c1 * ra)  # the -prime in Kpsi
    # Wait: K = pole - (Λ sum) + arch, so the prime *contribution to W* is
    # -(c0^2+c1^2) r0 - 2 c0 c1 ra. I'll call that W_prime_in_K (the term as it sits in Kpsi).
    W_prime_in_K = -((c0 * c0 + c1 * c1) * r0 + 2 * c0 * c1 * ra)
    W_arch = (c0 * c0 + c1 * c1) * a0 + 2 * c0 * c1 * aa
    # Flint: on the hyperplane, pole = -A (c0 sinh(0)+c1 sinh(a/2))^2 = -A c1^2 sinh^2(a/2)
    pole_closed = -A_POLE * (c1 * math.sinh(a / 2)) ** 2 if kind == 'zeta' else W_pole
    W = W_pole + W_prime_in_K + W_arch
    # domination: arch + (-prime contribution? ) 
    # Kpsi = pole - primeTerm + arch ≥ 0  iff  arch - primeTerm ≥ -pole
    # Our W_prime_in_K already equals -primeTerm form.
    # domination_hold = (W_arch + W_prime_in_K) >= -W_pole - eps, i.e. W>=0
    return dict(
        a=a, c0=c0, c1=c1,
        W_pole=W_pole, W_prime_in_K=W_prime_in_K, W_arch=W_arch, W=W,
        pole_closed_zeta_formula=pole_closed,
        dominates=bool(W >= -1e-9),
        arch_alone_dominates=bool((W_arch + W_pole) >= -1e-9),
        prime_plus_arch_minus_negpole=W_arch + W_prime_in_K + W_pole,
    )


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------

def main():
    t_all = time.time()
    results = dict(meta=dict(note='no zeros as inputs', theta=0.1),
                   Q={}, A={}, B={}, C={})

    # ---- Q table (target behaviour, not a candidate) ----
    # multiplicative models to 1e6; EPS/DH to 3e5; Beurling to 3e4
    jobs = [
        ('ZETA', 1_000_000, 'mult'),
        ('FTH0.1', 1_000_000, 'mult'),
        ('LIOU', 1_000_000, 'mult'),
        ('DH', 1_000_000, 'inv'),
        ('EPS', 1_000_000, 'inv'),
        ('BEUR', 30_000, 'beur'),
    ]
    caches = {}  # name -> (N, mu or beur arrays, c, P, spf)
    for name, N, typ in jobs:
        t0 = time.time()
        if typ == 'mult':
            P, spf, gpf = spf_gpf(N)
            if name == 'ZETA':
                mu, c = mu_zeta(N, P), C_MODEL['ZETA']
            elif name == 'FTH0.1':
                mu, c = mu_fth_r35(N, P, 0.1), C_MODEL['FTH0.1']
            else:
                mu, c = mu_liouville(N, P), 0.0
            caches[name] = dict(typ='int', N=N, mu=mu, c=c, P=P, spf=spf)
            # Q at a few horizons
            Qs = {}
            for X in [10**4, 10**5, 3*10**5, 10**6]:
                if X <= N:
                    Qs[str(X)] = compute_Q(mu, c, X)[0]
            results['Q'][name] = dict(c=c, Q=Qs, seconds=time.time() - t0)
        elif typ == 'inv':
            P, spf, gpf = spf_gpf(N)
            mu = mu_dh(N) if name == 'DH' else mu_eps(N)
            c = C_MODEL[name]
            caches[name] = dict(typ='int', N=N, mu=mu, c=c, P=P, spf=spf)
            Qs = {}
            for X in [10**4, 10**5, 3*10**5, 10**6]:
                if X <= N:
                    Qs[str(X)] = compute_Q(mu, c, X)[0]
            results['Q'][name] = dict(c=c, Q=Qs, seconds=time.time() - t0)
        else:
            vals, sgns, nfs = beurling_support(N)
            c = C_BEUR
            caches[name] = dict(typ='beur', N=N, vals=vals, sgns=sgns, nfs=nfs, c=c)
            # Q for Beurling: prefix on sorted values, step energy along log-horizon is awkward
            # because the 'integers' are real. Use the log-line: sort vals, B on the ordered
            # atoms with weights s/√v, energy Σ B_after_k^2 * Δlog between successive vals,
            # plus the last step to log N.
            order = np.argsort(vals)
            v, s = vals[order], sgns[order]
            a = s / np.sqrt(v)
            B = np.cumsum(a) - c
            # energy from log v_k to log v_{k+1} (B constant after each atom, like the integer step)
            logs = np.log(v)
            L = math.log(N)
            dlog = np.diff(np.concatenate([logs, [L]]))
            # B[k] lives on [v_k, v_{k+1})
            Q = float(np.dot(B ** 2, dlog))
            results['Q'][name] = dict(c=c, Q={str(N): Q}, support=int(len(v)), seconds=time.time() - t0)
        print('Q', name, results['Q'][name], flush=True)

    # ---- A: S and S_rough at square (and a few other) samples ----
    # xs include squares k^2 and a couple of non-squares
    ks = [10, 20, 30, 50, 80, 100, 200, 300, 500]
    xs = [k * k for k in ks] + [1000, 10000]
    for name, cache in caches.items():
        t0 = time.time()
        if cache['typ'] == 'int':
            N = cache['N']
            use_xs = [x for x in xs if x * 4 <= N]  # need a tail past x; 4x is a cheap cutoff
            # actually exp(-n/x) at n=N is e^{-N/x}; for x=k^2 and N>=4x this is e^{-4}, OK.
            rows = S_values(cache['mu'], N, use_xs, cache['spf'],
                            y_of_x=lambda x: int(math.log(x) ** 2))
            results['A'][name] = dict(rows=rows, seconds=time.time() - t0)
        else:
            # Beurling: S(x)=Σ signs exp(-v/x) over the support (and 'rough' = v=1 or min prime > y)
            vals, sgns = cache['vals'], cache['sgns']
            # smallest prime factor of a Beurling integer = the least prime in its factorization
            # we didn't keep it; approximate rough by v==1 or v > y (since all primes ≥ 20.8,
            # for y≥21 almost all atoms with v>y are automatically y-rough if they aren't
            # products of small Beurling primes. The first prime is 20.83, so for y≤20 all
            # v>1 are y-rough; for y= (log x)^2 ≥ (log 100)^2=21, some products of 20.8 may
            # have spf ≤ y. Keep a proper spf by rebuilding from primes.
            P = np.fromfile(os.path.join(R32, 'beur_primes.bin'))
            P = P[P <= cache['N']]
            # spf: for each value, find least P dividing it (within float tolerance)
            # For this control we use: an atom is y-rough iff it is 1 or all its (reconstructed)
            # prime factors are > y. Reconstruct by greedy division.
            spf_b = np.empty(len(vals))
            spf_b[0] = 0  # 1
            for i, v in enumerate(vals):
                if i == 0:
                    continue
                # smallest P that divides v (v / P is in the support or P itself)
                # greedy: first P ≤ sqrt(v) that divides to ~integer in the prime list? 
                # These are products of distinct P's; divide by primes in order.
                rem = v
                sp = None
                for p in P:
                    if p * p > rem + 1e-6:
                        break
                    q = rem / p
                    if abs(q - round(q) if False else 0) < 0:
                        pass
                    if abs(rem / p - np.min(np.abs(vals - rem / p)) if False else 9) < 0:
                        pass
                    ratio = rem / p
                    # if rem is almost an integer multiple — these are reals, rem should be exactly
                    # a product. Check rem % isn't available. Test closeness of rem/p to a smaller
                    # support value, or rem==p.
                    if rem <= p * 1.0000001:
                        sp = rem
                        break
                    # does p divide rem?
                    # we don't have exact factors stored. Skip precise Beurling-rough S;
                    # report only full S, and S over v=1 or v>y (a cruder 'large' cutoff).
                    break
                break
            rows = []
            for x in [k * k for k in ks if k * k <= cache['N']]:
                y = int(math.log(x) ** 2)
                ex = np.exp(-vals / x)
                S = float(np.dot(sgns, ex))
                rough = (vals == 1.0) | (vals > y)  # cruder; labelled as such
                Sr = float(np.dot(sgns[rough], ex[rough]))
                k = math.sqrt(x)
                rows.append(dict(x=x, y=y, S=S, S_rough=Sr,
                                 absS_over_sqrtx=abs(S) / math.sqrt(x),
                                 absSr_over_sqrtx=abs(Sr) / math.sqrt(x),
                                 absS_over_k=abs(S) / k, absSr_over_k=abs(Sr) / k,
                                 rough_rule='v=1 or v>y (Beurling, cruder)'))
            results['A'][name] = dict(rows=rows, seconds=time.time() - t0, note='Beurling rough uses v=1 or v>y, not exact spf')
        print('A', name, 'rows', len(results['A'][name]['rows']), flush=True)

    # ---- B: Fejér G on full support vs y-rough support ----
    for name, cache in caches.items():
        t0 = time.time()
        rows = []
        Xs = [3000, 10000, 30000, 100000, 300000]
        for X in Xs:
            if cache['typ'] == 'int':
                if X > cache['N']:
                    continue
                y = int(math.log(X) ** 2)
                mu = cache['mu']; c = cache['c']; spf = cache['spf']
                n = np.arange(1, X + 1)
                a = mu[1:X + 1] / np.sqrt(n.astype(float))
                a[0] -= c  # n=1 term centered
                L = math.log(X)
                full = fejer_G(n, a, L)
                rough_idx = np.nonzero((spf[1:X + 1] > y) | (n == 1))[0]
                # keep centering only on 1, which is in the rough support
                rough = fejer_G(n[rough_idx], a[rough_idx], L)
                rows.append(dict(X=X, y=y, full=full, rough=rough))
            else:
                if X > cache['N']:
                    continue
                y = int(math.log(X) ** 2)
                vals, sgns = cache['vals'], cache['sgns']
                m = vals <= X
                v, s = vals[m], sgns[m]
                a = s / np.sqrt(v)
                # center the 1
                a = a.copy(); a[v == 1.0] -= cache['c']
                L = math.log(X)
                full = fejer_G(v, a, L)
                rough = fejer_G(v[(v == 1.0) | (v > y)], a[(v == 1.0) | (v > y)], L)
                rows.append(dict(X=X, y=y, full=full, rough=rough,
                                 note='Beurling rough uses v=1 or v>y'))
        results['B'][name] = dict(rows=rows, seconds=time.time() - t0)
        print('B', name, [(r['X'], r['full']['G'], r['rough']['G']) for r in rows], flush=True)

    # ---- C: two-point domination ----
    # need Λ up to exp(a_max+2) ~ exp(6)~400 for a<=4; take 2000 to be safe
    t0 = time.time()
    Nlam = 3000
    lam = von_mangoldt(Nlam)
    seps = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0]
    results['C']['zeta'] = []
    results['C']['FTH0.1'] = []
    results['C']['meta'] = dict(
        A_POLE=A_POLE, PSI_I2=PSI_I2,
        arch='trapezoid t=0..800, 8001 pts, margin.py convention',
        FTH_pole='A_POLE[cosh((1/2+θ)d)+cosh((1/2-θ)d)], doubles the zeta kernel at θ=0 (ζ^2)',
        FTH_Lambda='Λ(n)(n^θ+n^{-θ})',
    )
    for a in seps:
        row_z = two_point_row(a, lam, kind='zeta', arch_fn=arch_zeta)
        row_f = two_point_row(a, lam, kind='fth', theta=0.1, arch_fn=lambda d, th=0.1: arch_fth(d, th))
        results['C']['zeta'].append(row_z)
        results['C']['FTH0.1'].append(row_f)
        print('C a', a, 'zeta W', row_z['W'], 'dom', row_z['dominates'],
              'arch_alone', row_z['arch_alone_dominates'],
              'FTH W', row_f['W'], 'dom', row_f['dominates'], flush=True)
    results['C']['seconds'] = time.time() - t0
    results['seconds_total'] = time.time() - t_all

    out = os.path.join(DIR, 'r36_results.json')
    json.dump(results, open(out, 'w'), indent=1)
    print('wrote', out, 'in', results['seconds_total'], 's', flush=True)


if __name__ == '__main__':
    main()
