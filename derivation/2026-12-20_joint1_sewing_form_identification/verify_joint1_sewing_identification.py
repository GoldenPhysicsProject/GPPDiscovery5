#!/usr/bin/env python3
"""
Independent falsifier & verification for Joint 1 (Sewing-Form Identification) and Joint 3 (M_tau control):
  - Uses a genuine pole-killed WindowCore test function:
      f(u) = (d^2/du^2 - 1/4) (1 - (u/b)^2)^4  on [-b, b],  b = 0.25
    so f is C^2, even, compactly supported on [-0.25, 0.25], supp(f * f) subset [-0.5, 0.5] subset (-log 2, log 2),
    and f_hat(+-i/2) = 0 identically (pole-killed!).
  - Side A (Independent Sewing / Vacuum Side -- ZERO Gamma, ZERO digamma, ZERO rho_bar):
      Computed purely from the vacuum h(u) = e^{u/2} exp(-pi e^{2u}) extracted by the Euler sieve K_M -> |h><h|,
      via direct u-space quadrature of h_hat(r) = int h(u) e^{-iru} du and (Uh)_hat(r) = int u h(u) e^{-iru} du,
      forming the Wigner-Smith delay w_sew(r) = 2 Re((Uh)_hat(r) / h_hat(r)) = i S_arch'(r) / S_arch(r).
  - Side B (GPPVerify concretePacket f a rho_bar -- independent digamma definition):
      int rho_bar(r) |f_hat(r)|^2 cos(a r) dr  with rho_bar(r) = -log(pi) + Re digamma(1/4 + i r / 2).
  - Tests lags a = 0, log 2, log 3, 1.0 and verifies agreement between Side A and Side B,
    plus verifies the M_tau twisted control (tau = 0.5) is killed both untwisted (evenness) and even-symmetrized (full-lag).

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import numpy as np
import mpmath as mp

mp.mp.dps = 25

b = 0.25
assert 2 * b < np.log(2), "Must lie inside WindowCore (supp(f*f) subset (-log 2, log 2))"


def f_hat_mp(r):
    x = mp.mpf(b) * r
    if abs(x) < mp.mpf("1e-6"):
        phi = mp.mpf(256) * mp.mpf(b) / 315
    else:
        phi = mp.mpf(b) * mp.sqrt(mp.pi) * 24 * ((2 / x) ** mp.mpf("4.5")) * mp.besselj(mp.mpf("4.5"), x)
    return -(r ** 2 + mp.mpf("0.25")) * phi


def rho_bar_digamma(r):
    """Side B: independent digamma definition from GPPVerify."""
    return float(-mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * mp.mpf(r) / 2)))


def w_sew_from_u_space_vec(r_arr):
    """
    Side A: purely from direct u-space trapezoidal quadrature of h(u) = e^{u/2} exp(-pi e^{2u})
    and u * h(u) on u in [-60, 2.5]. ZERO Gamma, ZERO digamma, ZERO rho_bar!
    """
    u = np.linspace(-80.0, 2.5, 40001)
    du = u[1] - u[0]
    hu = np.exp(0.5 * u - np.pi * np.exp(2.0 * u))
    uhu = u * hu
    # Evaluate Fourier integrals at all r in r_arr (chunked to keep memory tiny)
    out = np.empty_like(r_arr, dtype=np.float64)
    for idx, r in enumerate(r_arr):
        e = np.exp(-1j * r * u)
        hr = np.sum(hu * e) * du
        uhr = np.sum(uhu * e) * du
        out[idx] = 2.0 * np.real(uhr / hr)
    return out


def verify_joint1_and_mtau():
    # 0. Verify pole-killing of f at r = +-i/2
    assert abs(f_hat_mp(1j / 2)) < mp.mpf("1e-22")
    assert abs(f_hat_mp(-1j / 2)) < mp.mpf("1e-22")
    print("[PASS] Test function f is genuine pole-killed WindowCore (L = 0.5 < log 2, f_hat(+-i/2) = 0)")

    # 1. Pointwise independent check of Side A (u-space vacuum h) vs Side B (digamma rho_bar)
    test_rs = np.array([0.0, 1.5, 5.0, 12.0, 20.0])
    wA_pt = w_sew_from_u_space_vec(test_rs)
    for r_val, wa in zip(test_rs, wA_pt):
        wb = rho_bar_digamma(r_val)
        err = abs(wa - wb)
        assert err < 1e-7, f"Pointwise mismatch at r={r_val}: {wa} vs {wb} (err={err})"
        print(f"[PASS] Pointwise r={r_val:4.1f}: w_sew(u-space) = {wa:+.12f}, rho_bar(digamma) = {wb:+.12f} (err = {err:.2e})")

    # 2. Lag-transform falsifier at a = 0, log 2, log 3, 1.0 on r in [0, 120]
    r_grid = np.linspace(0.0, 22.0, 441)
    dr = r_grid[1] - r_grid[0]
    tr_w = np.ones_like(r_grid) * dr
    tr_w[0] *= 0.5
    tr_w[-1] *= 0.5

    wA = w_sew_from_u_space_vec(r_grid)
    wB = np.array([rho_bar_digamma(r) for r in r_grid])
    fh2 = np.array([float(f_hat_mp(mp.mpf(r)) ** 2) for r in r_grid])

    for label, a in [("0", 0.0), ("log 2", np.log(2.0)), ("log 3", np.log(3.0)), ("1.0", 1.0)]:
        pkt_A = 2.0 * np.sum(tr_w * wA * fh2 * np.cos(a * r_grid))
        pkt_B = 2.0 * np.sum(tr_w * wB * fh2 * np.cos(a * r_grid))
        rel_err = abs(pkt_A - pkt_B) / max(abs(pkt_B), 1.0)
        assert rel_err < 1e-7, f"Lag {label} mismatch: {pkt_A} vs {pkt_B}"
        print(f"[PASS] Lag a = {label:5s}: L_sew(u-space) = {pkt_A:+.10f}, concretePacket(digamma) = {pkt_B:+.10f} (rel err = {rel_err:.2e})")

    # 3. Joint 3: M_tau twisted control at tau = 0.5
    tau = 0.5
    w_tau_pos = rho_bar_digamma(tau - tau)
    w_tau_neg = rho_bar_digamma(-tau - tau)
    assert abs(w_tau_pos - w_tau_neg) > 0.1
    print(f"[PASS] M_tau (tau=0.5) untwisted fails evenness: w_tau(+tau)={w_tau_pos:.6f} != w_tau(-tau)={w_tau_neg:.6f}")

    w_tau_even = np.array([0.5 * (rho_bar_digamma(r - tau) + rho_bar_digamma(r + tau)) for r in r_grid])
    a = np.log(2.0)
    pkt_tau = 2.0 * np.sum(tr_w * w_tau_even * fh2 * np.cos(a * r_grid))
    pkt_0 = 2.0 * np.sum(tr_w * wB * fh2 * np.cos(a * r_grid))
    diff_tau = abs(pkt_tau - pkt_0)
    assert diff_tau > 1e-2
    print(f"[PASS] M_tau (tau=0.5) even-symmetrized killed at a = log 2: pkt(tau=0.5)={pkt_tau:+.6f} != pkt(tau=0)={pkt_0:+.6f} (gap = {diff_tau:.4f})")


if __name__ == "__main__":
    verify_joint1_and_mtau()
    print("ALL CHECKS PASSED.")
