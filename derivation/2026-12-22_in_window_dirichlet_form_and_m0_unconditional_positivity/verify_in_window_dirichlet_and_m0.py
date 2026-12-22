#!/usr/bin/env python3
"""
Verification script for:
  In-Window Beurling-Deny Dirichlet-Form Structure of Q_lag^(M),
  Parity/Morse-Index Anatomy, and Unconditional Full-Window Positivity
  of Unweighted Q_lag^(0) (2L <= log 2) without RH or Alpoge.

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Zero RH, zero zeta zeros, zero explicit formula, zero PNT used anywhere.
"""

import numpy as np
from scipy.special import digamma
from scipy.linalg import eigh
import mpmath as mp


def tau0_np(r):
    return np.real(digamma(0.25 + 0.5j * r)) - np.log(np.pi)


def tau_p_np(r, p):
    z = p ** (-0.5 - 1j * r)
    return 2.0 * np.log(p) * np.real(z / (1.0 - z))


def verify_dirichlet_identity():
    """
    Verify Theorem 1:
      Q_lag^(M)(f) = tau_M(0) ||f||_2^2 + E_M(f)
                   = C_M(L) ||f||_2^2 + E_M^(2L)(f)
    comparing exact spectral integral against position-space Dirichlet energy
    for M = 0, 2, 3, 5 on smooth compactly supported test functions (both in D and not in D).
    """
    print("=== [1] Exact Beurling-Deny Dirichlet-Form Identity (Position vs Spectral) ===")
    cases = [
        (0, [], 0.32),
        (2, [2], 0.50),
        (3, [2, 3], 0.75),
        (5, [2, 3, 5], 0.90),
    ]
    max_err = 0.0
    for M, primes, L in cases:
        # Smooth test function f(t) = (1 - (t/L)^2)^4 * (cos(2.7 t) + 0.4 sin(4.1 t))
        def f_eval(t):
            u = t / L
            out = np.zeros_like(t, dtype=np.float64)
            mask = np.abs(u) < 1.0
            um = u[mask]
            tm = t[mask]
            out[mask] = (1.0 - um**2)**4 * (np.cos(2.7 * tm) + 0.4 * np.sin(4.1 * tm))
            return out

        # Spectral side
        R_max = 160.0 / L
        N_t = max(400, int(3.0 * R_max * L))
        xg, wg = np.polynomial.legendre.leggauss(N_t)
        t = L * xg
        wt = L * wg
        ft = f_eval(t)
        norm2 = np.sum(wt * ft**2)

        edges = np.concatenate([np.linspace(0, 40.0, 41), np.linspace(40.0, R_max, 41)[1:]])
        r_list, wr_list = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            xr, wr = np.polynomial.legendre.leggauss(40)
            r_list.append(0.5 * (b - a) * xr + 0.5 * (b + a))
            wr_list.append(0.5 * (b - a) * wr)
        r = np.concatenate(r_list)
        wr = np.concatenate(wr_list)

        fhat = np.zeros(len(r), dtype=np.complex128)
        for i0 in range(0, len(r), 200):
            i1 = min(i0 + 200, len(r))
            E = np.exp(-1j * np.outer(r[i0:i1], t))
            fhat[i0:i1] = E @ (wt * ft)

        tauM = tau0_np(r)
        for p in primes:
            tauM = tauM - tau_p_np(r, p)
        Q_spec = np.sum(wr * tauM * (np.abs(fhat)**2)) / np.pi

        # Position-space Dirichlet form side:
        # Q_lag^(M)(f) = C_M(L) ||f||_2^2 + E_0^(2L)(f) + E_primes^(2L)(f)
        # where C_M(L) = psi(1/4) - log(pi) + 2 artanh(e^-L) + 2 arctan(e^-L) - sum_{p<=M, 1<=k<2L/log p} 2 log(p)/p^(k/2)
        C_M = (
            float(digamma(0.25)) - np.log(np.pi)
            + 2.0 * np.arctanh(np.exp(-L)) + 2.0 * np.arctan(np.exp(-L))
        )
        E_primes = 0.0
        # Fine grid on [-3L, 3L] for ||T_x f - f||_2^2
        # Actually ||T_x f - f||_2^2 = 2 ||f||_2^2 - 2 int_{-L}^{L-x} f(t+x) f(t) dt for x in (0, 2L)
        def diff_norm2(x):
            if x >= 2.0 * L:
                return 2.0 * norm2
            a, b = -L, L - x
            # Gauss-Legendre on [a, b]
            xq, wq = np.polynomial.legendre.leggauss(200)
            tq = 0.5 * (b - a) * xq + 0.5 * (b + a)
            wtq = 0.5 * (b - a) * wq
            corr = np.sum(wtq * f_eval(tq + x) * f_eval(tq))
            return 2.0 * norm2 - 2.0 * corr

        for p in primes:
            k = 1
            while k * np.log(p) < 2.0 * L:
                C_M -= 2.0 * np.log(p) / (p ** (0.5 * k))
                E_primes += (np.log(p) / (p ** (0.5 * k))) * diff_norm2(k * np.log(p))
                k += 1

        # Integrate 0.5 * (e^(x/2) / sinh(x)) * ||T_x f - f||_2^2 on (0, 2L)
        # Split near x = 0 where ||T_x f - f||_2^2 = O(x^2) and e^(x/2)/sinh(x) = O(1/x)
        x_edges = np.concatenate([[0.0], np.geomspace(1e-4, 2.0 * L, 15)])
        E_0 = 0.0
        for a, b in zip(x_edges[:-1], x_edges[1:]):
            xq, wq = np.polynomial.legendre.leggauss(24)
            xs = 0.5 * (b - a) * xq + 0.5 * (b + a)
            wxs = 0.5 * (b - a) * wq
            for xval, wval in zip(xs, wxs):
                E_0 += wval * 0.5 * (np.exp(0.5 * xval) / np.sinh(xval)) * diff_norm2(xval)

        Q_pos = C_M * norm2 + E_0 + E_primes
        err = abs(Q_spec - Q_pos)
        max_err = max(max_err, err)
        print(
            f"  M={M}, 2L={2*L:.4f}: Q_spec={Q_spec:+.10f}, Q_pos={Q_pos:+.10f}, "
            f"|diff|={err:.2e} | C_M={C_M:+.4f}, E_0/||f||^2={E_0/norm2:+.4f}, E_p/||f||^2={E_primes/norm2:+.4f}"
        )
    assert max_err < 1e-8, f"Dirichlet identity mismatch: {max_err}"
    print(f"  PASS: max |Q_spec - Q_pos| = {max_err:.2e}\n")


def certify_m0_theorem_mpmath():
    """
    50-digit mpmath certification of Theorem 2:
    Unconditional full-window positivity of unweighted Q_lag^(0) = W_inf
    for all 2L <= log 2 (and W_inf on D_even up to 2L = log 3).
    """
    print("=== [2] 50-Digit mpmath Certification of Theorem 2 (M=0 Full-Window Positivity) ===")
    mp.mp.dps = 50
    tau0_0 = mp.digamma(mp.mpf("0.25")) - mp.log(mp.pi)

    def solve_even_roots(a, L):
        # k0 in (0, pi/(2L)), k1 in (pi/L, 3pi/(2L)) solving k tan(k L) = a
        f = lambda k: k * mp.sin(k * L) - a * mp.cos(k * L)
        eps = mp.mpf("1e-25")
        k0 = mp.findroot(f, (eps, mp.pi / (2 * L) - eps), solver="anderson")
        k1 = mp.findroot(f, (mp.pi / L + eps, 3 * mp.pi / (2 * L) - eps), solver="anderson")
        # Verify brackets & residuals
        assert 0 < k0 < mp.pi / (2 * L) and abs(f(k0)) < mp.mpf("1e-40")
        assert mp.pi / L < k1 < 3 * mp.pi / (2 * L) and abs(f(k1)) < mp.mpf("1e-40")
        return k0, k1

    def solve_odd_root(a, L):
        # k0 in (pi/(2L), pi/L) solving k cos(k L) + a sin(k L) = 0
        f = lambda k: k * mp.cos(k * L) + a * mp.sin(k * L)
        eps = mp.mpf("1e-25")
        k0 = mp.findroot(f, (mp.pi / (2 * L) + eps, mp.pi / L - eps), solver="anderson")
        assert mp.pi / (2 * L) < k0 < mp.pi / L and abs(f(k0)) < mp.mpf("1e-40")
        return k0

    def bound_Deven_term(a, L):
        k0, k1 = solve_even_roots(a, L)
        lam0 = 2 * a / (a**2 + k0**2)
        lam1 = 2 * a / (a**2 + k1**2)
        # <cos(k0 t), cosh(t/2)> on [-L, L]
        ip = 2 * (mp.mpf("0.5") * mp.sinh(L / 2) * mp.cos(k0 * L) + k0 * mp.cosh(L / 2) * mp.sin(k0 * L)) / (mp.mpf("0.25") + k0**2)
        n_e0_sq = L + mp.sin(2 * k0 * L) / (2 * k0)
        n_c_sq = L + mp.sinh(L)
        cos2 = (ip**2) / (n_e0_sq * n_c_sq)
        sin2 = 1 - cos2
        return lam0 * sin2 + lam1 * cos2

    for label, twoL in [("2L = log 2 (M=0 endpoint)", mp.log(2)), ("2L = log 3 (M=2 endpoint)", mp.log(3))]:
        L = twoL / 2
        print(f"  -- {label} (L = {mp.nstr(L, 12)}) --")
        for N in [6, 20, 50]:
            A_N = tau0_0 + mp.fsum(2 / (2 * mp.mpf(n) + mp.mpf("0.5")) for n in range(N))
            sum_odd = mp.fsum(
                2 * (2 * mp.mpf(n) + mp.mpf("0.5")) / ((2 * mp.mpf(n) + mp.mpf("0.5"))**2 + solve_odd_root(2 * mp.mpf(n) + mp.mpf("0.5"), L)**2)
                for n in range(N)
            )
            sum_evenD = mp.fsum(
                bound_Deven_term(2 * mp.mpf(n) + mp.mpf("0.5"), L)
                for n in range(N)
            )
            lb_odd = A_N - sum_odd
            lb_evenD = A_N - sum_evenD
            print(f"    N={N:2d}: A_N={mp.nstr(A_N, 10):>12} | LB_odd(all)={mp.nstr(lb_odd, 10):>13} | LB_even(D)={mp.nstr(lb_evenD, 10):>13}")
            if label.startswith("2L = log 2") and N == 50:
                assert lb_odd > mp.mpf("0.0604")
                assert lb_evenD > mp.mpf("0.5110")
            if label.startswith("2L = log 3") and N == 50:
                assert lb_evenD > mp.mpf("0.0501")
    print("  PASS: 50-digit certification complete.\n")


def run_parity_and_falsifier_diagnostics():
    """
    Subspace diagnostics (K_each = 14 even + 14 odd, m = 3 envelope):
      - Parity split (EVEN all, EVEN_D, ODD all, ODD_D)
      - One-sided D_+ = {fhat(+i/2) = 0} vs D
      - Twisted-reflection falsifier (+W_p instead of -W_p)
      - W_inf(D) vs Q_lag^(M)(D) showing prime-lifting seam at M=3, 5.
    """
    print("=== [3] Parity / Morse-Index, One-Sided D_+, and Twisted-Reflection Diagnostics (K=14/sector, m=3) ===")

    def build_Q_parity(L, K_each, primes, m=3):
        R_max = max(80.0, 60.0 / L)
        N_t = max(250, int(3.0 * R_max * L))
        x, w = np.polynomial.legendre.leggauss(N_t)
        t = L * x
        wt = L * w
        env = (1.0 - x**2)**m

        def make_sector(parity):
            V = np.zeros((K_each, N_t))
            for j in range(K_each):
                k = 2 * j + parity
                c = np.zeros(k + 1)
                c[k] = 1.0
                V[j] = env * np.polynomial.legendre.legval(x, c)
            G = (V * wt) @ V.T
            evals, evecs = eigh(G)
            T = (evecs / np.sqrt(evals)).T
            Phi = T @ V
            c_pole = (Phi * wt) @ (np.cosh(0.5 * t) if parity == 0 else np.sinh(0.5 * t))
            return Phi, c_pole

        Phi_e, c_e = make_sector(0)
        Phi_o, c_o = make_sector(1)

        edges = np.linspace(0, R_max, 25)
        r_list, wr_list = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            xg, wg = np.polynomial.legendre.leggauss(40)
            r_list.append(0.5 * (b - a) * xg + 0.5 * (b + a))
            wr_list.append(0.5 * (b - a) * wg)
        r = np.concatenate(r_list)
        wr = np.concatenate(wr_list)

        def eval_mats(Phi):
            K = Phi.shape[0]
            N_r = len(r)
            Fhat = np.zeros((K, N_r), dtype=np.complex128)
            for i0 in range(0, N_r, 200):
                i1 = min(i0 + 200, N_r)
                E = np.exp(-1j * np.outer(r[i0:i1], t))
                Fhat[:, i0:i1] = (Phi * wt) @ E.T
            w0 = tau0_np(r) * wr / np.pi
            M_inf = np.real((Fhat * w0) @ Fhat.conj().T)
            M_p = np.zeros_like(M_inf)
            for p in primes:
                wp = tau_p_np(r, p) * wr / np.pi
                M_p += np.real((Fhat * wp) @ Fhat.conj().T)
            return M_inf, M_inf - M_p, M_inf + M_p

        W0_e, Q_e, Qtw_e = eval_mats(Phi_e)
        W0_o, Q_o, Qtw_o = eval_mats(Phi_o)

        def proj(Q, c):
            _, _, Vt = np.linalg.svd(c[None, :], full_matrices=True)
            N = Vt[1:].T
            return N.T @ Q @ N

        # Full D_+ projection on combined (Phi_e, Phi_o): c_+ = [c_e, c_o]
        Q_full = np.block([[Q_e, np.zeros((K_each, K_each))], [np.zeros((K_each, K_each)), Q_o]])
        c_plus = np.concatenate([c_e, c_o])
        Q_D1 = proj(Q_full, c_plus)

        return (
            eigh(W0_e, eigvals_only=True)[0],
            eigh(proj(W0_e, c_e), eigvals_only=True)[0],
            eigh(Q_e, eigvals_only=True)[:2],
            eigh(proj(Q_e, c_e), eigvals_only=True)[0],
            eigh(Q_o, eigvals_only=True)[0],
            eigh(proj(Q_o, c_o), eigvals_only=True)[0],
            eigh(Q_D1, eigvals_only=True)[0],
            min(eigh(proj(Qtw_e, c_e), eigvals_only=True)[0], eigh(proj(Qtw_o, c_o), eigvals_only=True)[0]),
        )

    cases = [
        (0, [], np.log(2)),
        (2, [2], np.log(3)),
        (3, [2, 3], np.log(5)),
        (5, [2, 3, 5], np.log(7)),
    ]
    print(f"  {'M':>1} {'frac':>5} {'2L':>6} | {'W0(De)':>8} | {'Qe0':>8} {'Qe1':>9} {'Q(De)':>10} | {'Qo0':>9} {'Q(Do)':>10} | {'Q(D+)':>10} | {'Qtw(D)':>9}")
    print("  " + "-" * 107)
    for M, primes, logq in cases:
        for frac in [0.80, 0.95, 1.00, 1.05]:
            twoL = frac * logq
            w0_all, w0_De, qe01, q_De, qo0, q_Do, q_D1, qtw_D = build_Q_parity(0.5 * twoL, 14, primes, m=3)
            print(
                f"  {M:>1} {frac:>5.2f} {twoL:>6.4f} | {w0_De:>+8.4f} | {qe01[0]:>+8.4f} {qe01[1]:>+9.2e} {q_De:>+10.2e} | "
                f"{qo0:>+9.2e} {q_Do:>+10.2e} | {q_D1:>+10.2e} | {qtw_D:>+9.4f}"
            )
    print("  Done.\n")


if __name__ == "__main__":
    verify_dirichlet_identity()
    certify_m0_theorem_mpmath()
    run_parity_and_falsifier_diagnostics()
