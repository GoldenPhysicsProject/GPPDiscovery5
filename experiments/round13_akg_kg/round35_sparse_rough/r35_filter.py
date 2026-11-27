#!/usr/bin/env python3
"""Round 35 step tests (Heart of the Cosmos / D5). Each block tests one stated step; no exploration.

T1  exact rough-filter identity (Prop 35.3):
      U_y(x) - c V(x,y) = sum_{s<=x, s y-smooth} s^{-1/2} (M_half(x/s) - c)
    and its inverse with mu on smooth squarefree s.  Checked pointwise at sample x.
T2  the small-prime transient (Prop 35.4): Codex's uncentered rough energy is c^2 int V^2 + O(rest);
    filter inequalities  sqrt(Q_y) <= V sqrt(Q),  sqrt(Q) <= V* sqrt(Q_y)  (Prop 35.3(b)).
T3  smoothed-Mertens bound from energy (Prop 35.2(d)):
      |S(x)| <= |c| + (1/2 + 1/(2 sqrt 2)) sqrt(x) sqrt(Q(log x + 2 log log x)) + tail.
T4  F_theta control (theta = 0.1): the same filter identity and inequalities hold (fake-shared),
    and both energies grow.
Zeta zeros are not used anywhere.
"""
import json, math, sys
import numpy as np
import mpmath as mp

mp.mp.dps = 30

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]: s[p * p::p] = False
    return np.nonzero(s)[0]

def sieve(N, theta=None):
    """mu (or mu_theta), smallest and largest prime factor arrays up to N."""
    P = primes_upto(N)
    spf = np.zeros(N + 1, np.int64); gpf = np.ones(N + 1, np.int64)
    for p in P[::-1]:
        spf[p::p] = p
    for p in P:
        gpf[p::p] = p
    coef = np.ones(N + 1, float); coef[0] = 0.0
    for p in P:
        p = int(p)
        a = -(p ** theta + p ** (-theta)) if theta else -1.0
        coef[p::p] *= a
        if p * p <= N:
            if theta:
                coef[p * p::p * p] *= (1.0 / a)          # p^2 || n contributes +1
                if p ** 3 <= N: coef[p ** 3::p ** 3] = 0.0
            else:
                coef[p * p::p * p] = 0.0
    return P, spf, gpf, coef

def step_energy(vals, N):
    """int_0^{log N} f(e^u)^2 du for f constant on [n, n+1): vals[n] = f(n), n = 1..N."""
    n = np.arange(1, N)
    return float(np.sum(vals[1:N] ** 2 * np.log1p(1.0 / n)))

def smooth_weights(N, y, P, theta=None):
    """w[s] = d_theta(s) s^{-1/2} on y-smooth s <= N (d_0 = 1), via DFS; also mu on smooth squarefree."""
    ps = [int(p) for p in P if p <= y]
    w = np.zeros(N + 1); wm = np.zeros(N + 1)
    def d_local(p, k):
        if not theta: return 1.0
        return sum(p ** (theta * (2 * i - k)) for i in range(k + 1))
    stack = [(1, 0, 1.0, 1.0)]  # (s, index of next prime, d(s), mu(s) or 0)
    while stack:
        s, i, d, m = stack.pop()
        w[s] += d / math.sqrt(s); wm[s] += m / math.sqrt(s)
        for j in range(i, len(ps)):
            p = ps[j]
            if s * p > N: break
            q, k = s * p, 1
            while q <= N:
                ml = (-m if k == 1 else 0.0)
                if theta:  # inverse local factor of F_theta: 1 - a p^{-s} + p^{-2s}
                    a = p ** theta + p ** (-theta)
                    ml = {1: -a * m, 2: m}.get(k, 0.0)
                stack.append((q, j + 1, d * d_local(p, k), ml))
                q *= p; k += 1
    return w, wm

def run(N, theta=None):
    L = math.log(N); y = int(L * L)
    P, spf, gpf, coef = sieve(N, theta)
    n = np.arange(N + 1, dtype=float); n[0] = 1.0
    a = coef / np.sqrt(n); a[0] = 0.0
    if theta:
        c = float(1 / (mp.zeta(0.5 - theta) * mp.zeta(0.5 + theta)))
    else:
        c = float(1 / mp.zeta(0.5))
    M = np.cumsum(a)                      # M_half(n)
    B = M - c
    rough = (spf > y) | (np.arange(N + 1) == 1)
    Uy = np.cumsum(np.where(rough, a, 0.0))
    w, wm = smooth_weights(N, y, P, theta)
    V = np.cumsum(w); Vstar = np.cumsum(np.abs(wm))
    By = Uy - c * V
    Q = step_energy(B, N); Qy = step_energy(By, N)
    Eunc = step_energy(M, N); Eunc_y = step_energy(Uy, N); T = step_energy(c * V, N)
    # T1 pointwise identity at sample x
    smooth_idx = np.nonzero(w)[0]
    err1 = err2 = 0.0
    for x in [N // 7, N // 3, N - 1, N]:
        s = smooth_idx[smooth_idx <= x]
        rhs = float(np.sum(w[s] * B[x // s]))
        err1 = max(err1, abs(rhs - By[x]))
        sm = np.nonzero(wm)[0]; sm = sm[sm <= x]
        rhs2 = float(np.sum(wm[sm] * By[x // sm]))
        err2 = max(err2, abs(rhs2 - B[x]))
    Wy = float(np.prod([1 / (1 - p ** -0.5) for p in P if p <= y])) if not theta else None
    out = dict(N=N, y=y, theta=theta or 0.0, c=c, L=L, Q=Q, Q_y=Qy,
               E_uncentered_full=Eunc, E_uncentered_rough=Eunc_y, transient_c2_intV2=T,
               V_Xy=float(V[N]), Vstar_Xy=float(Vstar[N]), W_y_infinite=Wy,
               c_y_infinite=(c * Wy if Wy else None),
               identity_err_forward=err1, identity_err_inverse=err2,
               ineq_rough_le=bool(math.sqrt(Qy) <= V[N] * math.sqrt(Q) + 1e-9),
               ineq_full_le=bool(math.sqrt(Q) <= Vstar[N] * math.sqrt(Qy) + 1e-9),
               ratio_sqrtQy_over_VsqrtQ=math.sqrt(Qy) / (V[N] * math.sqrt(Q)),
               ratio_sqrtQ_over_VstarsqrtQy=math.sqrt(Q) / (Vstar[N] * math.sqrt(Qy)),
               transient_share_of_rough_uncentered=T / Eunc_y)
    if not theta and N >= 10 ** 6:
        # T3: S(x) = sum mu(n) e^{-n/x} vs the energy bound, x with x (log x)^2 <= N
        res = []
        for x in [1e3, 1e4, 3e4]:
            if x * math.log(x) ** 2 > N: continue
            S = float(np.sum(coef[1:] * np.exp(-np.arange(1, N + 1) / x)))
            U = math.log(x) + 2 * math.log(math.log(x)); NU = int(math.exp(U))
            QU = step_energy(B, NU)
            bound = abs(c) + (0.5 + 0.5 / math.sqrt(2)) * math.sqrt(x) * math.sqrt(QU)
            res.append(dict(x=x, S=S, Q_U=QU, bound_main=bound, holds=bool(abs(S) <= bound)))
        out['T3_smoothed'] = res
    return out

if __name__ == '__main__':
    results = []
    for N in [10 ** 5, 10 ** 6, 10 ** 7]:
        r = run(N); results.append(r); print(json.dumps(r), flush=True)
    for N in [10 ** 5, 10 ** 6, 3 * 10 ** 6]:
        r = run(N, theta=0.1); results.append(r); print(json.dumps(r), flush=True)
    json.dump(results, open('r35_filter.json', 'w'), indent=1)
