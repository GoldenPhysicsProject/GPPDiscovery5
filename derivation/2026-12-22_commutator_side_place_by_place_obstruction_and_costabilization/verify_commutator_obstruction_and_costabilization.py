#!/usr/bin/env python3
"""
Verification of:
1. Asymptotic and finite-L failure of place-by-place / monotone positivity on the commutator side
   Q_lag^(M)(f) = W_inf(f) - sum_{p<=M} W_p(f), including the closed-form pole-neutral witness
   f_L = phi_L'' - (1/4) phi_L, scalar Rayleigh-budget overflow (> 1), and prime co-stabilization.
2. Exact 3-term collapse of (I - T_p)^* (-W_p) (I - T_p) = (log p)(2 p^{-1} I - T_p - T_p^*)
   and diagnostic of finite smooth-Euler weighting E_M(r) * tau_M(r) on V_0(2L).

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
Zero zeta zeros, zero explicit formula, zero RH, zero PNT.
"""
import numpy as np
from scipy.special import digamma
from scipy.linalg import eigh

TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")


def primes_up_to(M):
    return [n for n in range(2, M + 1) if all(n % d != 0 for d in range(2, int(n**0.5) + 1))]


def next_prime(M):
    n = max(2, M + 1)
    while any(n % d == 0 for d in range(2, int(n**0.5) + 1)):
        n += 1
    return n


def tau_inf(r):
    return np.real(digamma(0.25 + 0.5j * r)) - np.log(np.pi)


def tau_p(r, p):
    a = p ** (-0.5)
    c = np.cos(r * np.log(p))
    return 2.0 * np.log(p) * (a * c - a * a) / (1.0 + a * a - 2.0 * a * c)


def build_basis(L, rs, K_deg=16):
    ts = np.linspace(-L, L, 801)
    u = ts / L
    env = (1.0 - u**2) ** 4
    raw = np.array([env * np.cos(k * np.arccos(np.clip(u, -1.0, 1.0))) for k in range(K_deg)])
    c_even = TRAPZ(raw * np.cosh(0.5 * ts)[None, :], ts, axis=1)
    c_odd = TRAPZ(raw * np.sinh(0.5 * ts)[None, :], ts, axis=1)
    _, _, Vt = np.linalg.svd(np.vstack([c_even, c_odd]), full_matrices=True)
    B = Vt[2:, :] @ raw
    G = np.array([[TRAPZ(B[i] * B[j], ts) for j in range(B.shape[0])] for i in range(B.shape[0])])
    evals_G, evecs_G = eigh(G)
    B_orth = (evecs_G * (evals_G ** -0.5)[None, :]).T @ B
    Fhat = TRAPZ(B_orth[:, None, :] * np.exp(1j * np.outer(rs, ts))[None, :, :], ts, axis=2)
    return Fhat


def form_mat(Fhat, weight, rs):
    return np.real(TRAPZ((Fhat.conj()[:, None, :] * Fhat[None, :, :]) * weight[None, None, :], rs, axis=2) / (2.0 * np.pi))


def main():
    rs = np.linspace(-100.0, 100.0, 5001)
    t_inf = tau_inf(rs)

    print("=== 1. Closed-form pole-neutral witness f_L = phi_L'' - (1/4)phi_L, phi(x)=(1-x^2)^4 ===")
    print(f"Exact tau_inf(0) = {float(tau_inf(np.array([0.0]))[0]):+.6f}")
    for L in [0.50, 0.65, 0.70, 0.75, 0.80, 0.90, 1.50, 5.00]:
        ts = np.linspace(-L, L, 1001)
        x = ts / L
        phi = (1.0 - x**2) ** 4
        phi2 = (48.0 * x**2 * (1.0 - x**2) ** 2 - 8.0 * (1.0 - x**2) ** 3) / (L**2)
        f = phi2 - 0.25 * phi
        norm2 = TRAPZ(f * f, ts)
        pn = max(
            abs(TRAPZ(f * np.exp(0.5 * ts), ts)),
            abs(TRAPZ(f * np.exp(-0.5 * ts), ts)),
        ) / np.sqrt(norm2)
        fhat = TRAPZ(f[None, :] * np.exp(1j * np.outer(rs, ts)), ts, axis=1)
        w0 = float(TRAPZ(t_inf * (np.abs(fhat) ** 2), rs) / (2.0 * np.pi)) / norm2
        w2 = float(TRAPZ(tau_p(rs, 2) * (np.abs(fhat) ** 2), rs) / (2.0 * np.pi)) / norm2
        w3 = float(TRAPZ(tau_p(rs, 3) * (np.abs(fhat) ** 2), rs) / (2.0 * np.pi)) / norm2
        w5 = float(TRAPZ(tau_p(rs, 5) * (np.abs(fhat) ** 2), rs) / (2.0 * np.pi)) / norm2
        print(
            f"L={L:.2f} (2L={2*L:.2f}): pn={pn:.1e} | W_inf={w0:+.5f} | "
            f"Q2={w0-w2:+.5f} | Q3={w0-w2-w3:+.5f} | Q5={w0-w2-w3-w5:+.5f}"
        )

    print("\n=== 2. Single-prime Rayleigh overflow (> 1) while W_inf > 0 and joint < 1 (M=3, L=0.60, 2L=1.20) ===")
    L_budget = 0.60
    Fhat_b = build_basis(L_budget, rs, K_deg=16)
    W0_b = form_mat(Fhat_b, t_inf, rs)
    W2_b = form_mat(Fhat_b, tau_p(rs, 2), rs)
    W3_b = form_mat(Fhat_b, tau_p(rs, 3), rs)
    ev0_b, vec0_b = eigh(W0_b)
    assert ev0_b[0] > 0.0, "Expected W_inf > 0 at L=0.60"
    Winv_h = vec0_b @ np.diag(ev0_b ** -0.5) @ vec0_b.T
    lam2 = float(eigh(Winv_h @ W2_b @ Winv_h, eigvals_only=True)[-1])
    lam3 = float(eigh(Winv_h @ W3_b @ Winv_h, eigvals_only=True)[-1])
    lam_tot = float(eigh(Winv_h @ (W2_b + W3_b) @ Winv_h, eigvals_only=True)[-1])
    print(
        f"L={L_budget:.4f}: min(W_inf)={ev0_b[0]:+.5f} | lam_max(p=2)={lam2:.5f}, "
        f"lam_max(p=3)={lam3:.5f} | sum={lam2+lam3:.5f} > 1 vs joint={lam_tot:.5f} < 1"
    )
    assert lam2 > 1.0 and lam2 + lam3 > 1.0 and lam_tot < 1.0

    print("\n=== 3. Prime co-stabilization on negative eigenvectors across windows ===")
    for L, label in [
        (0.60, "M=3 window (2L=1.20 > log 3)"),
        (0.75, "M=3 window (2L=1.50 < log 5)"),
        (0.90, "M=5 window (2L=1.80 < log 7)"),
    ]:
        Fhat = build_basis(L, rs, K_deg=16)
        W0 = form_mat(Fhat, t_inf, rs)
        W2 = form_mat(Fhat, tau_p(rs, 2), rs)
        W3 = form_mat(Fhat, tau_p(rs, 3), rs)
        W5 = form_mat(Fhat, tau_p(rs, 5), rs)
        Q2 = W0 - W2
        Q3 = Q2 - W3
        Q5 = Q3 - W5
        _, vec0 = eigh(W0)
        _, vec2 = eigh(Q2)
        _, vec3 = eigh(Q3)
        v0, v2, v3 = vec0[:, 0], vec2[:, 0], vec3[:, 0]
        print(f"[{label}]")
        print(
            f"  min(W_inf) v0: W_inf={v0@W0@v0:+.5f}, -W2={-v0@W2@v0:+.5f}, "
            f"-W3={-v0@W3@v0:+.5f}, -W5={-v0@W5@v0:+.5f} => Q3={v0@Q3@v0:+.5f}, Q5={v0@Q5@v0:+.5f}"
        )
        print(f"  min(Q2)    v2: Q2={v2@Q2@v2:+.5f}, -W3={-v2@W3@v2:+.5f} => Q3={v2@Q3@v2:+.5f}")
        print(f"  min(Q3)    v3: Q3={v3@Q3@v3:+.5f}, -W5={-v3@W5@v3:+.5f} => Q5={v3@Q5@v3:+.5f}")

    print("\n=== 4. Exact 3-term collapse & finite smooth-Euler weight E_M(r) * tau_M(r) ===")
    for p in [2, 3, 5, 7]:
        a = p ** (-0.5)
        c = np.cos(rs * np.log(p))
        lhs = (1.0 + a * a - 2.0 * a * c) * (-tau_p(rs, p))
        rhs = 2.0 * np.log(p) * (a * a - a * c)
        err = float(np.max(np.abs(lhs - rhs)))
        assert err < 1e-14
        print(f"p={p}: max |(1+a^2-2ac)(-tau_p) - 2 log(p)(a^2-ac)| = {err:.2e}")

    for M in [2, 3, 5, 7]:
        q_M = next_prime(M)
        ps = primes_up_to(M)
        t_M = t_inf - sum(tau_p(rs, p) for p in ps)
        E_M = np.ones_like(rs)
        for p in ps:
            a = p ** (-0.5)
            E_M *= 1.0 + a * a - 2.0 * a * np.cos(rs * np.log(p))
        L = 0.5 * 0.99 * np.log(q_M)
        Fhat = build_basis(L, rs, K_deg=16)
        q_min = float(eigh(form_mat(Fhat, t_M, rs), eigvals_only=True)[0])
        qe_min = float(eigh(form_mat(Fhat, E_M * t_M, rs), eigvals_only=True)[0])
        print(f"M={M} (q_M={q_M}, 2L=0.99*log q_M, L={L:.4f}): Q_min={q_min:+.3e} | QE_min={qe_min:+.5f}")


if __name__ == "__main__":
    main()
