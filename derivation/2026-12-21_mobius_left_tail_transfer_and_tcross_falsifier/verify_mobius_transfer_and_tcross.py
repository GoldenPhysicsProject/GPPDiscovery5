#!/usr/bin/env python3
r"""
Verification of:
  1. Exact Mobius Left-Tail Transfer Theorem (PROVED):
     For f in D \cap V_0(2L) (C^3, supp(f) subset [-L, L], f_hat(+-i/2) = 0),
     psi := J_M f satisfies for every u < -L (with X = exp(-L - u) > 1):
       psi(u) = (T_M psi_+)(u) := -sum_{N >= X, gcd(N, P_M) = 1} c_M(N; X) N^{-1/2} psi(u + log N),
     where c_M(N; X) := sum_{d | N, d < X} mu(d) = -sum_{d | N, d >= X} mu(d).
     Verified across M = 2, 3, 5 (spanning both X < p_{M+1} and X > p_{M+1} with non-trivial
     Mobius cancellation), and ALSO out-of-regime at M = 2, L = 1.50 (where Q_lag^{(2)} = -3.064 < 0),
     confirming T_M holds for all L > 0 and cannot alone enforce Q_lag^{(M)} >= 0 without the
     2L < log(p_{M+1}) gap locks on W_M(L)^c \cap [-L, inf).
  2. Explicit in-regime falsification of T_cross^{(M)} > 0 (PROVED by counterexample):
     On genuine C^3 pole-neutral even witnesses f_{cos,w}(u; a) = (d^2/du^2 - 1/4)[cos(w u)(1-(u/a)^2)_+^6]
     strictly inside 2a < log(p_{M+1}), T_cross^{(M)} < 0 at:
       - M = 2, a = 0.467 (2a < log 3), w = 60
       - M = 3, a = 0.684 (2a < log 5), w = 30
     Cross-checked spectrally for Q_lag^{(M)} and for stability under u_min truncation (-8.5 vs -10.0).

Zero-zeta / Zero-RH discipline: no zero of zeta, no explicit formula, no RH assumption anywhere.
Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import math
import numpy as np
from scipy import special


def primes_up_to(M):
    res = []
    for n in range(2, M + 1):
        if all(n % p != 0 for p in res):
            res.append(n)
    return res


def mobius_sieve(N):
    mu = [1] * (N + 1)
    is_prime = [True] * (N + 1)
    mu[0] = 0
    for i in range(2, N + 1):
        if is_prime[i]:
            for j in range(i, N + 1, i):
                is_prime[j] = False
                mu[j] = -mu[j]
            i2 = i * i
            for j in range(i2, N + 1, i2):
                mu[j] = 0
    return mu


def rho_bar(r):
    return np.real(special.digamma(0.25 + 0.5j * r)) - np.log(np.pi)


def S_arch(r):
    s = 0.25 - 0.5j * r
    ph = np.imag(special.loggamma(s) - s * np.log(np.pi))
    return np.exp(2j * ph)


def S_fin(r, primes):
    val = np.ones_like(r, dtype=np.complex128)
    for p in primes:
        num = 1.0 - (p ** -0.5) * np.exp(-1j * r * math.log(p))
        val *= num / np.conj(num)
    return val


def P_lag_symbol(r, primes, k_max=60):
    out = np.zeros_like(r, dtype=float)
    for p in primes:
        lp = math.log(float(p))
        for k in range(1, k_max + 1):
            out += (2.0 * lp / (p ** (0.5 * k))) * np.cos(k * r * lp)
    return out


def f_pn6(u, a):
    u = np.asarray(u, dtype=float)
    x = u / a
    mask = np.abs(x) < 1.0
    out = np.zeros_like(u)
    xm = x[mask]
    b = 1.0 - xm * xm
    out[mask] = 12.0 * (b ** 4) * (11.0 * xm * xm - 1.0) / (a * a) - 0.25 * (b ** 6)
    return out


def f_cos_pn(u, a, omega):
    u = np.asarray(u, dtype=float)
    x = u / a
    mask = np.abs(x) < 1.0
    out = np.zeros_like(u)
    um = u[mask]
    xm = x[mask]
    b = 1.0 - xm * xm
    w = b ** 6
    w1 = -12.0 * (b ** 5) * xm / a
    w2 = 12.0 * (b ** 4) * (11.0 * xm * xm - 1.0) / (a * a)
    c = np.cos(omega * um)
    s = np.sin(omega * um)
    h2 = (-omega * omega * c) * w - 2.0 * omega * s * w1 + c * w2
    out[mask] = h2 - 0.25 * c * w
    return out


def compute_JM(f_vals, M, r_grid, du):
    f_shifted = np.fft.ifftshift(f_vals)
    f_hat = du * np.fft.fft(f_shifted)
    f_hat_neg = np.empty_like(f_hat)
    f_hat_neg[0] = f_hat[0]
    f_hat_neg[1:] = f_hat[:0:-1]
    SM = S_fin(r_grid, primes_up_to(M)) * S_arch(r_grid)
    JM_hat = SM * f_hat_neg
    JM_shifted = (1.0 / du) * np.fft.ifft(JM_hat)
    return np.real(np.fft.fftshift(JM_shifted)), f_hat


def interp4(arr, v, U_max, du):
    idx = (v + U_max) / du
    i0 = int(math.floor(idx))
    t = idx - i0
    y = arr[i0 - 1 : i0 + 3]
    c0 = -t * (t - 1.0) * (t - 2.0) / 6.0
    c1 = (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0
    c2 = -(t + 1.0) * t * (t - 2.0) / 2.0
    c3 = (t + 1.0) * t * (t - 1.0) / 6.0
    return float(c0 * y[0] + c1 * y[1] + c2 * y[2] + c3 * y[3])


def main():
    N_grid = 2 ** 16
    U_max = 32.0
    du = 2.0 * U_max / N_grid
    u_grid = -U_max + np.arange(N_grid) * du
    r_grid = 2.0 * np.pi * np.fft.fftfreq(N_grid, d=du)
    dr = r_grid[1] - r_grid[0]
    rb = rho_bar(r_grid)

    # === PART 1: EXACT MOBIUS LEFT-TAIL TRANSFER OPERATOR T_M ===
    print("=== PART 1: EXACT MOBIUS LEFT-TAIL TRANSFER OPERATOR T_M ===")
    N_cut = 6000
    mu = mobius_sieve(N_cut)

    def check_transfer(M, a, test_us, tol, tag):
        ps = primes_up_to(M)
        rough_ns = [n for n in range(1, N_cut + 1) if all(n % p != 0 for p in ps)]
        divs = {n: [] for n in rough_ns}
        for d in rough_ns:
            if mu[d] == 0:
                continue
            for mult in range(d, N_cut + 1, d):
                if mult in divs:
                    divs[mult].append(d)
        f_vals = f_pn6(u_grid, a)
        psi, _ = compute_JM(f_vals, M, r_grid, du)
        Q_val = float(np.sum(u_grid * psi * psi) * du)
        print(f"\n[{tag}] M={M}, a={a:.2f}, Q_lag^({M})={Q_val:+.6f}")
        max_rel = 0.0
        for u0 in test_us:
            X = math.exp(-a - u0)
            rhs = 0.0
            n_cancelled = 0
            for N in rough_ns:
                if N < X:
                    continue
                cN = sum(mu[d] for d in divs[N] if d < X)
                if cN == 0:
                    n_cancelled += 1
                else:
                    rhs -= cN * (N ** -0.5) * interp4(psi, u0 + math.log(N), U_max, du)
            lhs = interp4(psi, u0, U_max, du)
            err = abs(lhs - rhs)
            rel = err / max(abs(lhs), 1e-15)
            max_rel = max(max_rel, rel)
            print(f"  u={u0:+5.2f} (X={X:6.2f}, c_M=0 count={n_cancelled:4d}): psi={lhs:+.8e}, T_M(psi_+)={rhs:+.8e}, rel_err={rel:.2e}")
        assert max_rel < tol, f"max_rel={max_rel} >= {tol}"

    check_transfer(2, 0.50, [-0.60, -1.20, -2.00, -2.60], 2e-6, "in-regime")
    check_transfer(3, 0.50, [-0.60, -1.50, -2.20, -3.00], 2e-6, "in-regime")
    check_transfer(5, 0.50, [-0.60, -1.50, -2.60], 5e-4, "in-regime")
    # Out-of-regime check: M=2, a=1.50 has Q_lag^(2) = -3.064271 < 0, yet T_2 STILL holds identically!
    check_transfer(2, 1.50, [-1.70, -2.30, -3.00], 1e-4, "out-of-regime Q<0")
    print("\n[PASS] Part 1: Exact Mobius transfer psi(u) = (T_M psi_+)(u) verified in-regime and out-of-regime.")

    # === PART 2: EXPLICIT IN-REGIME FALSIFICATION OF T_cross^(M) > 0 ===
    print("\n=== PART 2: EXPLICIT IN-REGIME FALSIFICATION OF T_cross^(M) > 0 ===")
    cases = [
        (2, 3, 0.467, 60.0),
        (3, 5, 0.684, 30.0),
    ]
    for M, p_next, a, omega in cases:
        assert 2.0 * a < math.log(p_next), "must be strictly in-regime"
        ps = primes_up_to(M)
        f_vals = f_cos_pn(u_grid, a, omega)
        psi, f_hat = compute_JM(f_vals, M, r_grid, du)
        Q_fft = float(np.sum(u_grid * psi * psi) * du)
        Q_spec = float((1.0 / (2.0 * np.pi)) * np.sum((rb - P_lag_symbol(r_grid, ps)) * (np.abs(f_hat) ** 2)) * dr)
        rel_Q = abs(Q_fft - Q_spec) / max(abs(Q_spec), 1.0)
        assert rel_Q < 1e-8, f"spectral mismatch {rel_Q}"

        tcross_vals = []
        for u_min in [-8.5, -10.0]:
            mask_Z = (u_grid >= u_min) & (u_grid <= a + 1e-9)
            u_Z = u_grid[mask_Z]
            N_need = int(math.ceil(math.exp(a - u_min))) + 2
            is_rough = np.ones(N_need + 1, dtype=bool)
            is_rough[0] = False
            for p in ps:
                is_rough[p::p] = False
            Z_vals = np.zeros_like(u_Z)
            for n in np.nonzero(is_rough)[0]:
                ln = math.log(int(n))
                i0 = np.searchsorted(u_Z, -a - ln)
                i1 = np.searchsorted(u_Z, a - ln)
                if i1 > i0:
                    Z_vals[i0:i1] += (n ** -0.5) * f_cos_pn(u_Z[i0:i1] + ln, a, omega)
            JZf = np.zeros_like(u_grid)
            idx_neg = np.round((-u_Z + U_max) / du).astype(int)
            JZf[idx_neg] = Z_vals
            Rpsi = JZf - psi
            Z_mom = float(np.sum(u_grid * JZf * JZf) * du)
            T_self = float(np.sum(u_grid * Rpsi * Rpsi) * du)
            T_cross = float(2.0 * np.sum(u_grid * psi * Rpsi) * du)
            assert abs((Z_mom - Q_fft) - (T_self + T_cross)) < 1e-6
            tcross_vals.append((u_min, Z_mom, T_self, T_cross))

        (_, Z1, Ts1, Tc1), (_, Z2, Ts2, Tc2) = tcross_vals
        rel_trunc = abs(Tc2 - Tc1) / abs(Tc2)
        assert Tc2 < -1000.0 and rel_trunc < 1e-10, f"Tc2={Tc2}, rel_trunc={rel_trunc}"
        print(
            f"  M={M:2d}, a={a:.3f} (2a/log {p_next}={2*a/math.log(p_next):.3f}<1), w={omega:4.1f}: "
            f"Q={Q_spec:+11.2f} (spec_rel={rel_Q:.1e}), Z_mom={Z2:+11.2f}, "
            f"T_self={Ts2:+11.2f}, T_cross={Tc2:+11.2f} < 0 (trunc_rel={rel_trunc:.1e})"
        )

    print("[PASS] Part 2: T_cross^(M) < 0 verified strictly inside 2L < log(p_{M+1}) with spectral and truncation checks.")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
